//! Robustness fuzzing of `mmvt::Reader`: mutated VCFs must give records or
//! errors, never a panic, a hang or a huge allocation; and reading on
//! several threads must give the same records, values and first error as
//! reading on one.
//!
//! ```text
//! cargo build --profile fuzz --example reader_fuzz
//! reader_fuzz --seed S --iters N [--keep DIR] FILE.vcf...
//! ```
//!
//! Each iteration takes one of the FILEs, mutates it (truncation, bytes
//! changed, VCF's own separators and odd bytes put in, ranges deleted or
//! repeated, lines swapped), reads it with a random chunk size, takes
//! every field of every record through every accessor, then reads it again
//! on three threads and compares. Panics are caught and counted by where
//! they happen; with `--keep DIR` each failing input is written there. A
//! watchdog stops the run if one input takes over 20 s. Exit 1 if
//! anything failed.

use mmvt::reader::{Genotypes, RecordView};
use mmvt::{Reader, ReaderOpts};
use std::alloc::{GlobalAlloc, Layout, System};
use std::collections::BTreeMap;
use std::hash::{DefaultHasher, Hash, Hasher};
use std::io::Cursor;
use std::panic::{AssertUnwindSafe, catch_unwind};
use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};
use std::time::{Duration, Instant};

/// Counts heap use, to catch huge allocations.
struct Counting;

static NOW: AtomicUsize = AtomicUsize::new(0);
static PEAK: AtomicUsize = AtomicUsize::new(0);

unsafe impl GlobalAlloc for Counting {
    unsafe fn alloc(&self, l: Layout) -> *mut u8 {
        let p = unsafe { System.alloc(l) };
        if !p.is_null() {
            let n = NOW.fetch_add(l.size(), Ordering::Relaxed) + l.size();
            PEAK.fetch_max(n, Ordering::Relaxed);
        }
        p
    }
    unsafe fn dealloc(&self, p: *mut u8, l: Layout) {
        unsafe { System.dealloc(p, l) };
        NOW.fetch_sub(l.size(), Ordering::Relaxed);
    }
    unsafe fn realloc(&self, p: *mut u8, l: Layout, new: usize) -> *mut u8 {
        let q = unsafe { System.realloc(p, l, new) };
        if !q.is_null() {
            if new >= l.size() {
                let n = NOW.fetch_add(new - l.size(), Ordering::Relaxed) + new - l.size();
                PEAK.fetch_max(n, Ordering::Relaxed);
            } else {
                NOW.fetch_sub(l.size() - new, Ordering::Relaxed);
            }
        }
        q
    }
}

#[global_allocator]
static ALLOC: Counting = Counting;

/// More heap than this for one input is a failure.
const HUGE: usize = 512 << 20;

struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545_f491_4f6c_dd1d)
    }
    fn below(&mut self, n: usize) -> usize {
        (self.next() % n.max(1) as u64) as usize
    }
}

const BYTES: &[u8] = b"\t\t\t:::,,,;;;===|/.\n\n\r#<>0123456789-+eEnaxX%\0\xff\x80 ";

fn mutate(r: &mut Rng, src: &[u8]) -> Vec<u8> {
    let mut v = src.to_vec();
    for _ in 0..1 + r.below(6) {
        if v.is_empty() {
            v.push(b'#');
        }
        let at = r.below(v.len());
        match r.below(10) {
            0 => v.truncate(at),
            1 | 2 => v[at] = BYTES[r.below(BYTES.len())],
            3 => v[at] = r.next() as u8,
            4 => {
                for _ in 0..1 + r.below(8) {
                    v.insert(at, BYTES[r.below(BYTES.len())]);
                }
            }
            5 => {
                let end = (at + 1 + r.below(64)).min(v.len());
                v.drain(at..end);
            }
            6 => {
                // repeat a range
                let end = (at + 1 + r.below(256)).min(v.len());
                let piece = v[at..end].to_vec();
                let most = if r.below(20) == 0 { 2000 } else { 3 };
                for _ in 0..1 + r.below(most) {
                    v.splice(at..at, piece.iter().copied());
                }
            }
            7 => {
                // swap two lines
                let lines: Vec<usize> = memchr::memchr_iter(b'\n', &v).collect();
                if lines.len() > 2 {
                    let a = lines[r.below(lines.len() - 1)];
                    let b = lines[r.below(lines.len() - 1)];
                    let (a, b) = (a.min(b), a.max(b));
                    if a < b {
                        let next_a = memchr::memchr(b'\n', &v[a + 1..]).map_or(v.len(), |i| a + 1 + i);
                        let next_b = memchr::memchr(b'\n', &v[b + 1..]).map_or(v.len(), |i| b + 1 + i);
                        if next_a <= b {
                            let la = v[a + 1..next_a].to_vec();
                            let lb = v[b + 1..next_b].to_vec();
                            v.splice(b + 1..next_b, la);
                            v.splice(a + 1..next_a, lb);
                        }
                    }
                }
            }
            8 => {
                // a long run of one byte
                let c = BYTES[r.below(BYTES.len())];
                let most = if r.below(10) == 0 { 100_000 } else { 50 };
                let n = 1 + r.below(most);
                v.splice(at..at, std::iter::repeat_n(c, n));
            }
            _ => {
                // a big number
                let s = *[&b"99999999999999999999999"[..], b"-2147483649", b"1e999", b"4611686018427387904", b"1073741823"]
                    .get(r.below(5))
                    .unwrap();
                v.splice(at..at, s.iter().copied());
            }
        }
    }
    v
}

/// Everything the accessors give for one record, hashed; panics if the
/// genotype matrix and the samples disagree.
fn digest(v: &RecordView<'_>, g: &mut Genotypes, one: &mut Vec<i32>) -> u64 {
    let mut h = DefaultHasher::new();
    (v.line_no(), v.record_no(), v.chrom(), v.contig_id(), v.pos(), v.id(), v.ref_allele()).hash(&mut h);
    v.ids().for_each(|x| x.hash(&mut h));
    v.alts().for_each(|x| x.hash(&mut h));
    (v.n_alleles(), v.qual().map(f32::to_bits), v.is_pass(), v.has_filter(b"PASS"), v.alt_column()).hash(&mut h);
    v.filters().for_each(|x| x.hash(&mut h));
    for f in v.info_fields() {
        (f.name(), f.key(), f.raw(), f.str(), f.char()).hash(&mut h);
        f.ints().for_each(|x| x.hash(&mut h));
        f.floats().for_each(|x| x.map(f32::to_bits).hash(&mut h));
        f.strs().for_each(|x| x.hash(&mut h));
        (f.int(), f.float().map(f32::to_bits)).hash(&mut h);
        let again = v.info(f.name()).expect("info finds what info_fields gives");
        again.name().hash(&mut h);
    }
    for (_, d) in v.header().infos() {
        v.info(d.id.as_bytes()).map(|i| i.raw()).hash(&mut h);
    }
    let keys: Vec<_> = v.format_keys().collect();
    for k in &keys {
        (k.name, k.key, k.index, v.format_index(k.name)).hash(&mut h);
    }
    v.format_column().hash(&mut h);
    let has_gt = match v.genotypes(g) {
        Ok(b) => {
            (b, g.ploidy(), g.n_samples(), g.raw()).hash(&mut h);
            for gt in g.iter() {
                (gt.is_missing(), gt.count(0), gt.count(1)).hash(&mut h);
                gt.alleles().for_each(|a| a.hash(&mut h));
            }
            b
        }
        Err(e) => {
            e.to_string().hash(&mut h);
            false
        }
    };
    match v.samples() {
        Ok(samples) => {
            for s in samples {
                (s.index(), s.raw()).hash(&mut h);
                let one_pass: Vec<_> = s.fields().map(|f| (f.name(), f.raw())).collect();
                let by_key: Vec<_> = keys.iter().filter_map(|k| s.field(k.index)).map(|f| (f.name(), f.raw())).collect();
                assert_eq!(one_pass, by_key, "Sample::fields and Sample::field disagree");
                for k in &keys {
                    let Some(f) = s.field(k.index) else { continue };
                    (f.name(), f.raw(), f.str()).hash(&mut h);
                    for x in f.ints() {
                        x.map_err(|e| e.to_string()).hash(&mut h);
                    }
                    for x in f.floats() {
                        x.map(|y| y.map(f32::to_bits)).map_err(|e| e.to_string()).hash(&mut h);
                    }
                }
                match s.gt(one) {
                    Ok(Some(gt)) => {
                        gt.raw().hash(&mut h);
                        if has_gt && gt.raw() != g.sample(s.index()).raw() {
                            panic!("GT of sample {} differs: {:?} per sample, {:?} in the matrix", s.index(), gt.raw(), g.sample(s.index()).raw());
                        }
                        let mut o = Vec::new();
                        gt.write_vcf(true, &mut o);
                        gt.write_vcf(false, &mut o);
                        o.hash(&mut h);
                    }
                    Ok(None) => 0u8.hash(&mut h),
                    Err(e) => e.to_string().hash(&mut h),
                }
            }
        }
        Err(e) => e.to_string().hash(&mut h),
    }
    h.finish()
}

/// Reads `input` on one thread and on three; what each saw.
fn exercise(input: &[u8], chunk: usize) -> Result<(), String> {
    let opts = ReaderOpts { threads: 1, chunk };
    let Ok(mut r) = Reader::from_reader(Cursor::new(input.to_vec()), &opts) else { return Ok(()) };
    let _ = (r.header().to_bytes(), r.header_warnings().len());
    let (mut g, mut one) = (Genotypes::new(), Vec::new());
    let mut seq = Vec::new();
    let seq_err = loop {
        match r.next() {
            Ok(Some(v)) => seq.push(digest(&v, &mut g, &mut one)),
            Ok(None) => break None,
            Err(e) => break Some(format!("{e:#}")),
        }
    };
    let mut r = Reader::from_reader(Cursor::new(input.to_vec()), &opts).map_err(|e| format!("second open: {e:#}"))?;
    let mut par = Vec::new();
    let states = (0..3).map(|_| (Genotypes::new(), Vec::new())).collect();
    let par_err = r
        .par_map(states, |(g, one), v| Ok(digest(v, g, one)), |d| {
            par.push(d);
            Ok(())
        })
        .err()
        .map(|e| format!("{e:#}"));
    if seq != par || seq_err != par_err {
        return Err(format!(
            "one thread: {} records, error {seq_err:?}; three: {} records, error {par_err:?}; first differing record {:?}",
            seq.len(),
            par.len(),
            seq.iter().zip(&par).position(|(a, b)| a != b)
        ));
    }
    Ok(())
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let mut seed = 1u64;
    let mut iters = 1000usize;
    let mut keep = None;
    let mut files = Vec::new();
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--seed" => {
                seed = args[i + 1].parse().expect("--seed N");
                i += 1;
            }
            "--iters" => {
                iters = args[i + 1].parse().expect("--iters N");
                i += 1;
            }
            "--keep" => {
                keep = Some(std::path::PathBuf::from(&args[i + 1]));
                i += 1;
            }
            f => files.push(std::fs::read(f).unwrap_or_else(|e| panic!("{f}: {e}"))),
        }
        i += 1;
    }
    assert!(!files.is_empty(), "usage: reader_fuzz --seed S --iters N [--keep DIR] FILE...");

    // panics: where, how many
    let site: Arc<Mutex<String>> = Arc::default();
    {
        let site = site.clone();
        std::panic::set_hook(Box::new(move |info| {
            let loc = info.location().map_or("?".to_string(), |l| format!("{}:{}", l.file(), l.line()));
            let msg = info.payload().downcast_ref::<String>().cloned().or_else(|| info.payload().downcast_ref::<&str>().map(|s| s.to_string()));
            *site.lock().unwrap() = format!("{loc}: {}", msg.unwrap_or_default());
        }));
    }
    let started = Arc::new(AtomicU64::new(0));
    let current = Arc::new(AtomicU64::new(u64::MAX));
    {
        let (started, current) = (started.clone(), current.clone());
        let t0 = Instant::now();
        std::thread::spawn(move || {
            loop {
                std::thread::sleep(Duration::from_secs(1));
                let it = current.load(Ordering::Relaxed);
                let since = t0.elapsed().as_secs().saturating_sub(started.load(Ordering::Relaxed));
                if it != u64::MAX && since > 20 {
                    eprintln!("HANG: seed {seed} iteration {it} has run {since} s");
                    std::process::exit(2);
                }
            }
        });
    }
    let t0 = Instant::now();
    let mut rng = Rng(seed.wrapping_mul(0x9e37_79b9_7f4a_7c15) | 1);
    let mut fails: BTreeMap<String, usize> = BTreeMap::new();
    let mut bytes = 0usize;
    for it in 0..iters {
        let src = &files[rng.below(files.len())];
        let input = if rng.below(20) == 0 { src.clone() } else { mutate(&mut rng, src) };
        let chunk = [4096, 5000, 1 << 16, 1 << 20][rng.below(4)];
        bytes += input.len();
        started.store(t0.elapsed().as_secs(), Ordering::Relaxed);
        current.store(it as u64, Ordering::Relaxed);
        let base = NOW.load(Ordering::Relaxed);
        PEAK.store(base, Ordering::Relaxed);
        let out = catch_unwind(AssertUnwindSafe(|| exercise(&input, chunk)));
        let peak = PEAK.load(Ordering::Relaxed).saturating_sub(base);
        let fail = match out {
            Err(_) => Some(format!("panic at {}", site.lock().unwrap())),
            Ok(Err(e)) => Some(format!("threads disagree: {e}")),
            Ok(Ok(())) if peak > HUGE + 4 * input.len() => Some(format!("huge allocation: {} MB for {} bytes", peak >> 20, input.len())),
            Ok(Ok(())) => None,
        };
        if let Some(f) = fail {
            let key: String = f.chars().take(160).collect();
            let n = fails.entry(key).or_default();
            *n += 1;
            if *n == 1 {
                eprintln!("FAIL seed {seed} iteration {it} (chunk {chunk}): {f}");
            }
            if let Some(dir) = &keep {
                std::fs::create_dir_all(dir).unwrap();
                std::fs::write(dir.join(format!("fail_{seed}_{it}.vcf")), &input).unwrap();
            }
        }
    }
    current.store(u64::MAX, Ordering::Relaxed);
    let n_fail: usize = fails.values().sum();
    println!("seed {seed}: {iters} inputs ({} MB), {n_fail} failed, {:.1} s", bytes >> 20, t0.elapsed().as_secs_f64());
    for (k, n) in &fails {
        println!("  {n}\t{k}");
    }
    std::process::exit(i32::from(n_fail > 0));
}
