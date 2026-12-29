//! Robustness fuzzing of mmvt's region queries: corrupt and truncated
//! indexes (.tbi and .csi: absurd counts, bins, offsets and shifts), corrupt
//! BGZF data under a good index, random region strings and corrupt regions
//! files. Passing means no panic, no hang and no huge allocation; errors are
//! expected. Every record a query returns is read through the typed view.
//!
//! ```text
//! cargo build --profile fuzz --example fuzz_regions
//! target/fuzz/examples/fuzz_regions --seed 1 --iters 20000
//! ```
//!
//! Inputs are tests/data/region/{r.vcf.gz,rc.vcf.gz,r.bcf,big.bcf} with their
//! indexes, copied to a fresh directory under $TMPDIR (removed at the end).
//! Each iteration is deterministic given the seed: a panic prints its
//! location, seed and iteration, and the inputs of that iteration are kept
//! in KEEP=DIR (default: the working directory) as fuzz-SEED-ITER.*. An
//! iteration taking over 10 s counts as a hang (exit 3). Exit 1 if anything
//! panicked. Run it under `ulimit -v` or an LSF memory limit to catch huge
//! allocations, which abort.

use mmvt::region::{Overlap, Regions};
use mmvt::{Reader, ReaderOpts};
use std::collections::BTreeMap;
use std::io::Read;
use std::panic::{self, AssertUnwindSafe};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Arc, Mutex};
use std::time::{Duration, Instant};

struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        // xorshift64*
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545_f491_4f6c_dd1d)
    }
    fn below(&mut self, n: usize) -> usize {
        if n == 0 { 0 } else { (self.next() % n as u64) as usize }
    }
}

const INTERESTING: [u64; 14] = [
    0,
    1,
    2,
    14,
    29,
    0x7f,
    0x80,
    0xffff,
    0x7fff_ffff,
    0x8000_0000,
    0xffff_ffff,
    37450,
    37451,
    u64::MAX,
];

/// Corrupts decompressed index bytes: bit flips, random bytes, interesting
/// 4- and 8-byte values, truncation, cut and repeated runs.
fn mutate_index(r: &mut Rng, base: &[u8]) -> Vec<u8> {
    let mut b = base.to_vec();
    for _ in 0..1 + r.below(4) {
        if b.is_empty() {
            break;
        }
        let i = r.below(b.len());
        match r.below(7) {
            0 => b.truncate(i),
            1 => b[i] ^= 1 << r.below(8),
            2 => b[i] = r.next() as u8,
            3 if i + 4 <= b.len() => {
                let v = INTERESTING[r.below(INTERESTING.len())] as u32;
                b[i..i + 4].copy_from_slice(&v.to_le_bytes());
            }
            4 if i + 8 <= b.len() => {
                let v = if r.below(2) == 0 { INTERESTING[r.below(INTERESTING.len())] } else { r.next() };
                b[i..i + 8].copy_from_slice(&v.to_le_bytes());
            }
            5 => {
                let n = r.below(64).min(b.len() - i);
                if r.below(2) == 0 {
                    b.drain(i..i + n);
                } else {
                    let s: Vec<u8> = b[i..i + n].to_vec();
                    b.splice(i..i, s);
                }
            }
            // the header fields of a CSI (min_shift, n_lvls) or a TBI (n_ref)
            _ if b.len() >= 16 => {
                let at = 4 + 4 * r.below(3);
                let v = INTERESTING[r.below(INTERESTING.len())] as u32;
                b[at..at + 4].copy_from_slice(&v.to_le_bytes());
            }
            _ => {}
        }
    }
    b
}

/// Corrupts BGZF bytes: flips, truncation, cut runs.
fn mutate_data(r: &mut Rng, base: &[u8]) -> Vec<u8> {
    let mut b = base.to_vec();
    let i = r.below(b.len());
    match r.below(3) {
        0 => b.truncate(i),
        1 => b[i] ^= 1 << r.below(8),
        _ => {
            let n = r.below(256).min(b.len() - i);
            b.drain(i..i + n);
        }
    }
    b
}

const NAMES: [&str; 8] = ["chr1", "chr1", "chr2", "HLA:1", "{HLA:1}", "big", "chrX", "nope"];

fn region_string(r: &mut Rng) -> String {
    const BYTES: &[u8] = b"chr12:-,{}.kKmMgGeE+0123456789 \t";
    let mut s = String::new();
    for k in 0..1 + r.below(5) {
        if k > 0 {
            s.push(',');
        }
        match r.below(6) {
            0 => s.push_str(NAMES[r.below(NAMES.len())]),
            1 => {
                for _ in 0..r.below(16) {
                    s.push(BYTES[r.below(BYTES.len())] as char);
                }
            }
            _ => {
                let a = if r.below(3) == 0 { INTERESTING[r.below(INTERESTING.len())] } else { r.below(2000) as u64 };
                let b = if r.below(3) == 0 { INTERESTING[r.below(INTERESTING.len())] } else { a.saturating_add(r.below(3000) as u64) };
                let sep = ["-", "-", "", "-", ","][r.below(5)];
                s.push_str(&format!("{}:{a}{sep}{b}", NAMES[r.below(NAMES.len())]));
            }
        }
    }
    s
}

fn regions_text(r: &mut Rng) -> Vec<u8> {
    let mut t = String::new();
    let names = ["chr1", "chr1", "chr2", "HLA:1", "big", "chrX", "nope"];
    // htslib takes the columns from the first line (a two-column line
    // after three-column ones is an error), so mostly one kind per file
    let two = r.below(4) == 0;
    let mixed = r.below(8) == 0;
    for _ in 0..1 + r.below(12) {
        let k = r.below(20);
        let k = if !mixed && ((two && k > 5) || (!two && (3..=5).contains(&k))) { 3 + 3 * usize::from(!two) } else { k };
        match k {
            0 => t.push_str("# a comment\n"),
            1 => t.push('\n'),
            2 => t.push_str(&format!("{}\t{}\t{}\textra\n", names[r.below(7)], r.next() as i64, r.next() as i64)),
            3..=5 => t.push_str(&format!("{}\t{}\n", names[r.below(7)], r.below(3000))),
            _ => {
                let a = r.below(3000);
                t.push_str(&format!("{}\t{a}\t{}\n", names[r.below(7)], a as i64 + r.below(4000) as i64 - 500));
            }
        }
    }
    let mut b = t.into_bytes();
    if r.below(8) == 0 {
        let i = r.below(b.len());
        b[i] = b"\t:-x0\n\r 9"[r.below(9)];
    }
    b
}

fn read_all(path: &Path) -> Vec<u8> {
    let (mut src, _) = mmft::io::input::open(path, 1).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    let mut v = Vec::new();
    src.read_to_end(&mut v).unwrap();
    v
}

/// Reads every record of the query through the typed view.
fn drain(r: &mut Reader) -> anyhow::Result<u64> {
    let mut h = 0u64;
    while let Some(rec) = r.next()? {
        h ^= rec.pos() ^ rec.chrom().len() as u64 ^ rec.n_alleles() as u64;
        if let Some(e) = rec.info(b"END").and_then(|i| i.int()) {
            h ^= e as u64;
        }
        for a in rec.alts() {
            h ^= a.len() as u64;
        }
    }
    Ok(h)
}

struct Input {
    data: PathBuf,
    data_bytes: Vec<u8>,
    index: PathBuf,
    index_bytes: Vec<u8>,
}

fn main() {
    let mut seed = 1u64;
    let mut iters = 1000u64;
    let mut args = std::env::args().skip(1);
    while let Some(a) = args.next() {
        match a.as_str() {
            "--seed" => seed = args.next().and_then(|s| s.parse().ok()).expect("--seed N"),
            "--iters" => iters = args.next().and_then(|s| s.parse().ok()).expect("--iters N"),
            _ => panic!("usage: fuzz_regions [--seed N] [--iters N]"),
        }
    }
    let src = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/region");
    let work = std::env::temp_dir().join(format!("mmvt-fuzz-regions-{}-{seed}", std::process::id()));
    std::fs::create_dir_all(&work).unwrap();
    let mut inputs = Vec::new();
    for (data, index) in [("r.vcf.gz", "r.vcf.gz.tbi"), ("rc.vcf.gz", "rc.vcf.gz.csi"), ("r.bcf", "r.bcf.csi"), ("big.bcf", "big.bcf.csi")] {
        let data_bytes = std::fs::read(src.join(data)).unwrap();
        inputs.push(Input { data: work.join(data), data_bytes, index: work.join(index), index_bytes: read_all(&src.join(index)) });
    }

    let where_: Arc<Mutex<Option<String>>> = Arc::new(Mutex::new(None));
    let w = where_.clone();
    panic::set_hook(Box::new(move |info| {
        let loc = info.location().map(|l| format!("{}:{}", l.file(), l.line())).unwrap_or_default();
        let msg = info
            .payload()
            .downcast_ref::<String>()
            .cloned()
            .or_else(|| info.payload().downcast_ref::<&str>().map(|s| s.to_string()));
        let msg = format!("{loc}: {}", msg.unwrap_or_default());
        if std::env::var_os("FUZZ_VERBOSE").is_some() {
            eprintln!("panic: {msg}");
        }
        *w.lock().unwrap() = Some(msg);
    }));
    let beat = Arc::new(AtomicU64::new(0));
    {
        let beat = beat.clone();
        std::thread::spawn(move || {
            let (mut last, mut since) = (u64::MAX, Instant::now());
            loop {
                std::thread::sleep(Duration::from_millis(500));
                let b = beat.load(Ordering::Relaxed);
                if b != last {
                    (last, since) = (b, Instant::now());
                } else if since.elapsed() > Duration::from_secs(10) {
                    eprintln!("HANG seed={seed} iter={b}");
                    std::process::exit(3);
                }
            }
        });
    }
    let keep = std::env::var_os("KEEP").map(PathBuf::from).unwrap_or_else(|| PathBuf::from("."));
    let mut found: BTreeMap<String, (u64, u64)> = BTreeMap::new();
    let (mut ok, mut errors) = (0u64, 0u64);
    let regions_file = work.join("regions.tsv");
    for it in 0..iters {
        beat.store(it, Ordering::Relaxed);
        let mut r = Rng(seed.wrapping_mul(0x9e37_79b9_7f4a_7c15) ^ it.wrapping_add(1).wrapping_mul(0xbf58_476d_1ce4_e5b9) | 1);
        for _ in 0..4 {
            r.next();
        }
        let inp = &inputs[r.below(inputs.len())];
        // what to corrupt: the index, the data, the regions, or nothing
        let what = r.below(4);
        let index = if what == 0 { mutate_index(&mut r, &inp.index_bytes) } else { inp.index_bytes.clone() };
        let data = if what == 1 { mutate_data(&mut r, &inp.data_bytes) } else { inp.data_bytes.clone() };
        std::fs::write(&inp.data, &data).unwrap();
        std::fs::write(&inp.index, &index).unwrap();
        let from_file = r.below(3) == 0;
        let (list, text) = if from_file { (String::new(), regions_text(&mut r)) } else { (region_string(&mut r), Vec::new()) };
        if from_file {
            std::fs::write(&regions_file, &text).unwrap();
        }
        let overlap = [Overlap::Pos, Overlap::Record, Overlap::Variant][r.below(3)];
        let threads = 1 + r.below(4);
        let chunk = [256, 4096, 1 << 20][r.below(3)];
        let res = panic::catch_unwind(AssertUnwindSafe(|| -> anyhow::Result<u64> {
            let regions = if from_file { Regions::from_file(&regions_file)? } else { Regions::parse(&list)? };
            let mut rd = Reader::open(&inp.data, &ReaderOpts { threads, chunk })?;
            rd.query_regions(&regions.with_overlap(overlap))?;
            let h = drain(&mut rd)?;
            // and a second query on the same reader, in parallel
            rd.query(&region_string(&mut Rng(it | 1)))?;
            let mut n = 0u64;
            rd.par_map(vec![(); threads], |_, rec| Ok(rec.pos()), |p| {
                n ^= p;
                Ok(())
            })?;
            Ok(h ^ n)
        }));
        match res {
            Ok(Ok(_)) => ok += 1,
            Ok(Err(e)) => {
                errors += 1;
                if std::env::var_os("FUZZ_VERBOSE").is_some() {
                    let m = format!("{e:#}");
                    eprintln!("error: {}", m.chars().take(70).collect::<String>());
                }
            }
            Err(_) => {
                let msg = where_.lock().unwrap().take().unwrap_or_else(|| "?".into());
                let e = found.entry(msg.clone()).or_insert((0, it));
                e.0 += 1;
                if e.0 == 1 {
                    eprintln!("PANIC seed={seed} iter={it}: {msg} ({}, regions {list:?})", inp.data.display());
                    let stem = keep.join(format!("fuzz-{seed}-{it}"));
                    let name = inp.data.file_name().unwrap().to_string_lossy().into_owned();
                    let iname = inp.index.file_name().unwrap().to_string_lossy().into_owned();
                    let _ = std::fs::write(format!("{}.{name}", stem.display()), &data);
                    let _ = std::fs::write(format!("{}.{iname}", stem.display()), &index);
                    if from_file {
                        let _ = std::fs::write(format!("{}.regions.tsv", stem.display()), &text);
                    }
                }
            }
        }
    }
    let _ = std::fs::remove_dir_all(&work);
    println!("seed {seed}: {iters} iterations, {ok} ok, {errors} errors, {} panic sites", found.len());
    for (msg, (n, first)) in &found {
        println!("  {n}x (first at iter {first}) {msg}");
    }
    if !found.is_empty() {
        std::process::exit(1);
    }
}
