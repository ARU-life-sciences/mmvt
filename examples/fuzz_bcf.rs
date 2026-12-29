//! Robustness fuzzing of mmvt's BCF reading and writing: corrupt and
//! truncated BCF (absurd lengths, counts and types in the record bytes, a
//! broken header length), corrupt header text, and corrupt VCF lines for
//! the encoder. Passing means no panic, no hang and no huge allocation;
//! errors are expected. Every value of every record that parses is read
//! through the typed view, formatted, fixed for writing and encoded again.
//!
//! ```text
//! cargo build --profile fuzz --example fuzz_bcf
//! target/fuzz/examples/fuzz_bcf --seed 1 --iters 20000 [FILE.bcf FILE.vcf ...]
//! ```
//!
//! Inputs default to tests/data/bcf/{in,v44}.bcf and {in,v44}.vcf. Each
//! iteration is deterministic given the seed: a panic prints its location,
//! seed and iteration, and the input is written to fuzz-SEED-ITER.bin
//! (KEEP=DIR puts it there instead of the working directory). An iteration
//! taking over 10 s counts as a hang (exit 3). Exit 1 if anything panicked.
//! Memory: run it under `ulimit -v` (or an LSF memory limit) to catch huge
//! allocations, which abort.

use mmvt::bcf::{BcfHeader, BcfReader, BcfRecord, Encoder, Kind, format_record, gt_allele, records};
use std::collections::BTreeMap;
use std::io::{Cursor, Read};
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

const INTERESTING: [u32; 12] =
    [0, 1, 2, 7, 8, 24, 0x7f, 0x80, 0xffff, 0x7fff_ffff, 0x8000_0000, 0xffff_ffff];

/// The offsets at which the records of a decompressed BCF start.
fn record_starts(b: &[u8]) -> Vec<usize> {
    let mut v = Vec::new();
    if b.len() < 9 {
        return v;
    }
    let mut p = 9 + u32::from_le_bytes([b[5], b[6], b[7], b[8]]) as usize;
    while p + 8 <= b.len() {
        v.push(p);
        let l = 8 + u32::from_le_bytes([b[p], b[p + 1], b[p + 2], b[p + 3]]) as usize
            + u32::from_le_bytes([b[p + 4], b[p + 5], b[p + 6], b[p + 7]]) as usize;
        p += l;
    }
    v
}

/// A corrupt copy of `base` (decompressed BCF).
fn mutate_bcf(r: &mut Rng, base: &[u8], starts: &[usize]) -> Vec<u8> {
    let mut b = base.to_vec();
    for _ in 0..1 + r.below(4) {
        match r.below(9) {
            0 => {
                let n = r.below(b.len() + 1);
                b.truncate(n);
            }
            1 if !b.is_empty() => {
                let i = r.below(b.len());
                b[i] ^= 1 << r.below(8);
            }
            2 if !b.is_empty() => {
                let i = r.below(b.len());
                b[i] = r.next() as u8;
            }
            // a record's fixed fields or its first typed values
            3..=5 if !starts.is_empty() => {
                let s = starts[r.below(starts.len())];
                let off = s + r.below(48);
                let v = if r.below(2) == 0 { INTERESTING[r.below(INTERESTING.len())] } else { r.next() as u32 };
                if r.below(3) == 0 {
                    if off < b.len() {
                        b[off] = v as u8;
                    }
                } else if off + 4 <= b.len() {
                    b[off..off + 4].copy_from_slice(&v.to_le_bytes());
                }
            }
            // a type byte somewhere in a record: small sizes and odd types
            6 if !starts.is_empty() => {
                let s = starts[r.below(starts.len())];
                let off = s + 32 + r.below(200);
                if off < b.len() {
                    b[off] = ((r.below(16) as u8) << 4) | r.below(16) as u8;
                }
            }
            // the header length
            7 if b.len() >= 9 => {
                let v = INTERESTING[r.below(INTERESTING.len())];
                b[5..9].copy_from_slice(&v.to_le_bytes());
            }
            8 if b.len() > 10 => {
                // remove or repeat a slice
                let i = r.below(b.len());
                let n = r.below(64).min(b.len() - i);
                if r.below(2) == 0 {
                    b.drain(i..i + n);
                } else {
                    let s: Vec<u8> = b[i..i + n].to_vec();
                    b.splice(i..i, s);
                }
            }
            _ => {}
        }
    }
    b
}

/// A corrupt copy of a text (header or VCF line).
fn mutate_text(r: &mut Rng, base: &[u8]) -> Vec<u8> {
    let mut b = base.to_vec();
    const BYTES: &[u8] = b"\t:;,=|/.<>[]\n\0-+0123456789eEinfINFNaAX ";
    for _ in 0..1 + r.below(6) {
        if b.is_empty() {
            break;
        }
        let i = r.below(b.len());
        match r.below(5) {
            0 => b[i] = BYTES[r.below(BYTES.len())],
            1 => b.insert(i, BYTES[r.below(BYTES.len())]),
            2 => {
                b.remove(i);
            }
            3 => {
                let n = r.below(b.len() - i + 1);
                b.truncate(i + n);
            }
            _ => {
                let digits = format!("{}", INTERESTING[r.below(INTERESTING.len())] as i64 * if r.below(2) == 0 { 1 } else { -1 });
                b.splice(i..i, digits.bytes());
            }
        }
    }
    b
}

/// Reads everything of a record through the typed view.
fn touch(rec: &BcfRecord, hdr: &BcfHeader) -> u64 {
    let mut h = rec.rid() as u64 ^ rec.pos() as u64 ^ rec.rlen() as u64 ^ rec.qual_bits() as u64;
    h ^= rec.id().len() as u64;
    for a in rec.alleles() {
        h ^= a.len() as u64;
    }
    for f in rec.filters().ints() {
        h ^= format!("{f:?}").len() as u64;
    }
    for f in rec.info() {
        let _ = hdr.tag_name(f.key);
        let v = f.values;
        h ^= match v.kind() {
            Kind::Float => v.floats().count() as u64,
            Kind::Char => v.str().len() as u64,
            _ => v.ints().count() as u64,
        };
        let _ = (v.int(0), v.raw_int(v.len()), v.float(1), v.as_bytes().len());
    }
    for f in rec.format() {
        for j in 0..rec.n_sample() {
            let v = f.sample(j);
            match v.kind() {
                Kind::Float => h ^= v.floats().count() as u64,
                Kind::Char => h ^= v.str().len() as u64,
                _ => {
                    for i in 0..v.len() {
                        if let Some(x) = v.raw_int(i) {
                            let (a, p) = gt_allele(x);
                            h ^= a.unwrap_or(0) as u64 ^ p as u64;
                        }
                    }
                }
            }
        }
        h ^= f.values().len() as u64;
    }
    h
}

/// One BCF input, start to end. Errors are fine.
fn run_bcf(bytes: Vec<u8>, enc: &mut Encoder) -> anyhow::Result<u64> {
    let mut rd = BcfReader::from_reader(Box::new(Cursor::new(bytes)), 4096)?;
    let hdr = rd.header().dup()?;
    let mut h = 0u64;
    let (mut line, mut fixed, mut out) = (Vec::new(), Vec::new(), Vec::new());
    while let Some(chunk) = rd.next_chunk()? {
        for raw in records(&chunk) {
            let Ok(rec) = BcfRecord::parse(raw, &hdr) else { continue };
            h ^= touch(&rec, &hdr);
            fixed.clear();
            fixed.extend_from_slice(raw);
            rec.fix_for_write(&hdr, &mut fixed);
            let mut copy = raw.to_vec();
            let Ok(rec) = BcfRecord::parse_mut(&mut copy, &hdr) else { continue };
            line.clear();
            if format_record(&rec, &hdr, &mut line).is_ok() {
                out.clear();
                if enc.encode(&hdr, &line, &mut out).is_ok() {
                    // what the encoder writes must read back
                    let again = BcfRecord::parse(&out, &hdr)?;
                    h ^= touch(&again, &hdr);
                }
            }
        }
    }
    Ok(h)
}

/// One VCF line through the encoder (and back), errors are fine.
fn run_line(hdr: &BcfHeader, line: &[u8], enc: &mut Encoder) -> anyhow::Result<u64> {
    let mut out = Vec::new();
    enc.encode(hdr, line, &mut out)?;
    let rec = BcfRecord::parse(&out, hdr)?;
    let mut text = Vec::new();
    format_record(&rec, hdr, &mut text)?;
    Ok(touch(&rec, hdr) ^ text.len() as u64)
}

fn decompress(p: &Path) -> Vec<u8> {
    let (mut r, _) = mmft::io::input::open(p, 1).unwrap_or_else(|e| panic!("{}: {e}", p.display()));
    let mut v = Vec::new();
    r.read_to_end(&mut v).unwrap();
    v
}

fn main() {
    let mut seed = 1u64;
    let mut iters = 1000u64;
    let mut files: Vec<PathBuf> = Vec::new();
    let mut args = std::env::args().skip(1);
    while let Some(a) = args.next() {
        match a.as_str() {
            "--seed" => seed = args.next().and_then(|s| s.parse().ok()).expect("--seed N"),
            "--iters" => iters = args.next().and_then(|s| s.parse().ok()).expect("--iters N"),
            _ => files.push(a.into()),
        }
    }
    if files.is_empty() {
        let d = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/bcf");
        files = ["in.bcf", "v44.bcf", "in.vcf", "v44.vcf"].iter().map(|f| d.join(f)).collect();
    }
    let mut bcfs: Vec<(Vec<u8>, Vec<usize>)> = Vec::new();
    let mut vcfs: Vec<(BcfHeader, Vec<u8>, Vec<Vec<u8>>)> = Vec::new();
    for f in &files {
        let b = decompress(f);
        if b.starts_with(b"BCF") {
            let s = record_starts(&b);
            bcfs.push((b, s));
        } else {
            let text = String::from_utf8_lossy(&b).into_owned();
            let head: String = text.lines().take_while(|l| l.starts_with('#')).map(|l| format!("{l}\n")).collect();
            let lines = text.lines().filter(|l| !l.starts_with('#')).map(|l| l.as_bytes().to_vec()).collect();
            vcfs.push((BcfHeader::parse(head.as_bytes()).expect("a VCF header"), head.into_bytes(), lines));
        }
    }
    assert!(!bcfs.is_empty() && !vcfs.is_empty(), "give at least one BCF and one VCF");

    // panics: location -> (count, first seed/iteration)
    let where_: Arc<Mutex<Option<String>>> = Arc::new(Mutex::new(None));
    let w = where_.clone();
    panic::set_hook(Box::new(move |info| {
        let loc = info.location().map(|l| format!("{}:{}", l.file(), l.line())).unwrap_or_default();
        let msg = info.payload().downcast_ref::<String>().cloned().or_else(|| info.payload().downcast_ref::<&str>().map(|s| s.to_string()));
        *w.lock().unwrap() = Some(format!("{loc}: {}", msg.unwrap_or_default()));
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
    let mut enc = Encoder::new();
    for it in 0..iters {
        beat.store(it, Ordering::Relaxed);
        let mut r = Rng(seed.wrapping_mul(0x9e37_79b9_7f4a_7c15) ^ it.wrapping_add(1).wrapping_mul(0xd1b5_4a32_d192_ed03) | 1);
        for _ in 0..4 {
            r.next();
        }
        let kind = r.below(10);
        let input: Vec<u8>;
        let res = if kind < 6 {
            let (b, s) = &bcfs[r.below(bcfs.len())];
            input = mutate_bcf(&mut r, b, s);
            let i = input.clone();
            panic::catch_unwind(AssertUnwindSafe(|| run_bcf(i, &mut enc).map(|_| ())))
        } else if kind < 7 {
            // the header text
            let (_, head, _) = &vcfs[r.below(vcfs.len())];
            input = mutate_text(&mut r, head);
            let i = input.clone();
            panic::catch_unwind(AssertUnwindSafe(|| BcfHeader::parse(&i).and_then(|h| h.dup()).map(|_| ())))
        } else {
            let (hdr, _, lines) = &vcfs[r.below(vcfs.len())];
            let l = &lines[r.below(lines.len())];
            input = mutate_text(&mut r, l);
            let i = input.clone();
            panic::catch_unwind(AssertUnwindSafe(|| run_line(hdr, &i, &mut enc).map(|_| ())))
        };
        match res {
            Ok(Ok(())) => ok += 1,
            Ok(Err(_)) => errors += 1,
            Err(_) => {
                enc = Encoder::new();
                let msg = where_.lock().unwrap().take().unwrap_or_default();
                let e = found.entry(msg.clone()).or_insert((0, it));
                if e.0 == 0 {
                    let f = keep.join(format!("fuzz-{seed}-{it}.bin"));
                    let _ = std::fs::write(&f, &input);
                    eprintln!("PANIC seed={seed} iter={it} kind={kind}: {msg} (input in {})", f.display());
                }
                e.0 += 1;
            }
        }
    }
    let panics: u64 = found.values().map(|v| v.0).sum();
    println!("seed {seed}: {iters} inputs, {ok} read, {errors} errors, {panics} panics at {} places", found.len());
    for (m, (n, it)) in &found {
        println!("  {n}x (first iter {it}): {m}");
    }
    std::process::exit(if panics > 0 { 1 } else { 0 });
}
