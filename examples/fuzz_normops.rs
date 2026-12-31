//! Robustness fuzzing of `norm -m`, `-d`, `-a`, `-c s`, `-N`, `-S lex`, `-t`
//! and `--old-rec-tag` (`mmvt::normalise_ops`): VCF records and header lines
//! corrupted (alleles,
//! GT, Number=A/R/G values, field counts, types, POS, columns, bytes) and
//! BCF records with corrupt bytes, run with random options at 1 or 2
//! threads. Passing means no panic and no hang; errors are expected.
//!
//! ```text
//! cargo build --profile fuzz --example fuzz_normops
//! target/fuzz/examples/fuzz_normops --seed 1 --iters 5000 [DIR ...]
//! ```
//!
//! Each DIR holds in.vcf (or in.vcf.gz) and ref.fa (and in.bcf, used if
//! there); the default is tests/data/normops, tests/data/normops-gen7 and
//! tests/data/atomize. Each
//! iteration is deterministic given the seed: a panic prints its location,
//! seed and iteration, and keeps the input as fuzz-norm-SEED-ITER.{vcf,bcf}
//! with the options (KEEP=DIR puts them there). An iteration taking over
//! 20 s counts as a hang (exit 3). Exit 1 if anything panicked. Temporary
//! files go to $TMPDIR. SHOW_ERRORS=1 counts the errors by kind.

use mmvt::{AlleleCase, CheckRef, Collapse, Multiallelics, NormOps, NormOpts, RmDup, normalise_ops};
use std::collections::BTreeMap;
use std::io::{Read, Write};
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
    fn chance(&mut self, p: f64) -> bool {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64 * 1.0 < p
    }
    fn pick<'a, T>(&mut self, v: &'a [T]) -> &'a T {
        &v[self.below(v.len())]
    }
}

const ALLELES: [&str; 16] =
    ["A", "C", "GT", "ACGTACGT", "N", "*", ".", "<DEL>", "<DUP>", "<*>", "<NON_REF>", "a", "R", "", "A]1:5]", "AC,"];
const GTS: [&str; 14] = ["0", "1", "0/1", "1|2", "./.", ".", "3/9", "0/0/1", "|0/1", "/1", "1/", "-1/0", "0|.", "99999999999"];
const VALUES: [&str; 12] = [".", "", "0", "-1", "1.5", "x", ".,.", "1,2,3,4,5,6,7,8,9,10", "2147483647", "-2147483648", "nan", "1e40"];
const NUMBERS: [&str; 7] = ["A", "R", "G", "1", ".", "0", "2"];
const TYPES: [&str; 5] = ["Integer", "Float", "String", "Flag", "Character"];

/// One field of a tab-separated line replaced, or the line cut, or bytes
/// changed.
fn mutate_record(r: &mut Rng, line: &str) -> String {
    let mut f: Vec<String> = line.split('\t').map(str::to_string).collect();
    match r.below(12) {
        0 => {
            // an allele
            let i = if r.chance(0.3) { 3 } else { 4 };
            if i < f.len() {
                let mut a: Vec<String> = f[i].split(',').map(str::to_string).collect();
                let k = r.below(a.len() + 1);
                let v = r.pick(&ALLELES).to_string();
                if k < a.len() { a[k] = v } else { a.push(v) }
                f[i] = a.join(",");
            }
        }
        1 => {
            // a GT
            if f.len() > 9 {
                let s = 9 + r.below(f.len() - 9);
                let mut p: Vec<String> = f[s].split(':').map(str::to_string).collect();
                p[0] = r.pick(&GTS).to_string();
                f[s] = p.join(":");
            }
        }
        2 => {
            // a sample value: one value more or fewer, or odd
            if f.len() > 9 {
                let s = 9 + r.below(f.len() - 9);
                let mut p: Vec<String> = f[s].split(':').map(str::to_string).collect();
                let k = r.below(p.len());
                p[k] = match r.below(3) {
                    0 => format!("{},{}", p[k], r.pick(&VALUES)),
                    1 => p[k].rsplit_once(',').map_or(".".to_string(), |(a, _)| a.to_string()),
                    _ => r.pick(&VALUES).to_string(),
                };
                if r.chance(0.2) {
                    p.truncate(r.below(p.len()) + 1);
                }
                f[s] = p.join(":");
            }
        }
        3 => {
            // an INFO value
            if f.len() > 7 {
                let mut p: Vec<String> = f[7].split(';').map(str::to_string).collect();
                let k = r.below(p.len());
                let key = p[k].split('=').next().unwrap_or("X").to_string();
                p[k] = match r.below(3) {
                    0 => key,
                    1 => format!("{key}={}", r.pick(&VALUES)),
                    _ => format!("{}={}", r.pick(&["AC", "AN", "END", "SVLEN", "OR", "DP", "IG"]), r.pick(&VALUES)),
                };
                f[7] = p.join(";");
            }
        }
        4 => {
            if f.len() > 1 {
                f[1] = r.pick(&["0", "1", "-5", "2147483647", "99999999999", "x", "3"]).to_string();
            }
        }
        5 => {
            // FORMAT keys
            if f.len() > 8 {
                let mut p: Vec<String> = f[8].split(':').map(str::to_string).collect();
                match r.below(3) {
                    0 => p.retain(|k| k != "GT"),
                    1 => p.push(r.pick(&["GT", "PL", "AD", "ZZ", ""]).to_string()),
                    _ => {
                        let k = r.below(p.len());
                        p.swap(0, k);
                    }
                }
                f[8] = p.join(":");
            }
        }
        6 => {
            let k = r.below(f.len());
            f.remove(k);
        }
        7 => {
            if f.len() > 2 {
                f[2] = r.pick(&[".", "a;b", "rs1;rs1", ";"]).to_string();
            }
        }
        8 => {
            if f.len() > 6 {
                f[6] = r.pick(&[".", "PASS", "q10;s50", "nope", ""]).to_string();
            }
        }
        9 => {
            // REF and ALT swapped, or ALT made REF
            if f.len() > 4 {
                if r.chance(0.5) {
                    f.swap(3, 4);
                } else {
                    f[4] = format!("{},{}", f[4], f[3]);
                }
            }
        }
        10 => {
            // the samples copied from another number
            if f.len() > 9 && r.chance(0.5) {
                let s = f[9].clone();
                f.push(s);
            } else if f.len() > 9 {
                f.pop();
            }
        }
        _ => {
            let mut b = f.join("\t").into_bytes();
            if !b.is_empty() {
                let k = r.below(b.len());
                b[k] = *r.pick(&[b'\t', b',', b':', b';', b'=', b'\\', 0, 0xff, b'.', b'|']);
            }
            return String::from_utf8_lossy(&b).into_owned();
        }
    }
    f.join("\t")
}

/// A ##INFO or ##FORMAT line with its Number or Type changed, or dropped.
fn mutate_header(r: &mut Rng, line: &str) -> Option<String> {
    if r.chance(0.2) {
        return None;
    }
    let mut s = line.to_string();
    if let Some(i) = s.find("Number=") {
        let e = s[i..].find(',').map_or(s.len(), |e| i + e);
        if r.chance(0.5) {
            s.replace_range(i..e, &format!("Number={}", r.pick(&NUMBERS)));
            return Some(s);
        }
    }
    if let Some(i) = s.find("Type=") {
        let e = s[i..].find(',').map_or(s.len(), |e| i + e);
        s.replace_range(i..e, &format!("Type={}", r.pick(&TYPES)));
    }
    Some(s)
}

fn random_ops(r: &mut Rng) -> NormOps {
    let collapse = *r.pick(&[Collapse::Snps, Collapse::Indels, Collapse::Both, Collapse::Any]);
    NormOps {
        multiallelics: match r.below(3) {
            0 => Some(Multiallelics::Split(collapse)),
            1 => Some(Multiallelics::Join(collapse)),
            _ => None,
        },
        rm_dup: r.chance(0.4).then(|| *r.pick(&[RmDup::Snps, RmDup::Indels, RmDup::Both, RmDup::All, RmDup::Exact])),
        multi_overlaps_missing: r.chance(0.3),
        keep_sum_ad: r.chance(0.2),
        force: r.chance(0.3),
        strict_filter: r.chance(0.3),
        no_update_ac: r.chance(0.2),
        no_update_an: r.chance(0.2),
        // a tag the header has as other than a String is an error at once
        old_rec_tag: r.chance(0.3).then(|| if r.chance(0.05) { "DP" } else { "OR" }.to_string()),
        atomize: r.chance(0.5),
        atom_overlaps_missing: r.chance(0.3),
        fix_ref: r.chance(0.3),
        realign_below: r.chance(0.15).then(|| r.below(6) as u32),
        sort_lex: r.chance(0.2),
        regions: None,
        targets: r.chance(0.1).then(|| {
            let t = format!("{}chr1:{}-{}", if r.chance(0.3) { "^" } else { "" }, 1 + r.below(100), 50 + r.below(2000));
            let mut t = mmvt::view::Targets::parse(&t).expect("targets");
            t.overlap = *r.pick(&[mmvt::view::Overlap::Pos, mmvt::view::Overlap::Record, mmvt::view::Overlap::Variant]);
            t
        }),
    }
}

fn decompress(p: &Path) -> Vec<u8> {
    let (mut r, _) = mmft::io::input::open(p, 1).expect("open");
    let mut v = Vec::new();
    r.read_to_end(&mut v).expect("read");
    v
}

struct Input {
    head: Vec<String>,
    body: Vec<String>,
    bcf: Option<Vec<u8>>,
    reference: Arc<mmft::Indexed>,
}

fn main() {
    let mut seed = 1u64;
    let mut iters = 1000u64;
    let mut dirs: Vec<PathBuf> = Vec::new();
    let mut args = std::env::args().skip(1);
    while let Some(a) = args.next() {
        match a.as_str() {
            "--seed" => seed = args.next().and_then(|s| s.parse().ok()).expect("--seed N"),
            "--iters" => iters = args.next().and_then(|s| s.parse().ok()).expect("--iters N"),
            _ => dirs.push(a.into()),
        }
    }
    if dirs.is_empty() {
        let d = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
        dirs = vec![d.join("normops"), d.join("normops-gen7"), d.join("atomize")];
    }
    let inputs: Vec<Input> = dirs
        .iter()
        .map(|d| {
            let vcf = if d.join("in.vcf").exists() { d.join("in.vcf") } else { d.join("in.vcf.gz") };
            let text = String::from_utf8(decompress(&vcf)).expect("UTF-8 VCF");
            let head = text.lines().filter(|l| l.starts_with('#')).map(str::to_string).collect();
            let body = text.lines().filter(|l| !l.starts_with('#')).map(str::to_string).collect();
            let bcf = d.join("in.bcf").exists().then(|| decompress(&d.join("in.bcf")));
            // the index in memory: nothing is written next to the reference
            let reference = Arc::new(mmft::Indexed::open_or_build(d.join("ref.fa"), 1).expect("ref.fa").expect("plain FASTA"));
            Input { head, body, bcf, reference }
        })
        .collect();
    let tmp = std::env::temp_dir().join(format!("mmvt-fuzz-normops-{}-{seed}", std::process::id()));
    std::fs::create_dir_all(&tmp).expect("temporary directory");
    let keep = std::env::var_os("KEEP").map(PathBuf::from).unwrap_or_else(|| PathBuf::from("."));

    let where_: Arc<Mutex<Option<String>>> = Arc::new(Mutex::new(None));
    let w = where_.clone();
    panic::set_hook(Box::new(move |info| {
        let loc = info.location().map(|l| format!("{}:{}", l.file(), l.line())).unwrap_or_default();
        let msg = info.payload().downcast_ref::<String>().cloned().or_else(|| info.payload().downcast_ref::<&str>().map(|s| s.to_string()));
        *w.lock().unwrap() = Some(format!("{loc}: {}", msg.unwrap_or_default()));
    }));
    let beat = Arc::new(AtomicU64::new(0));
    let b = beat.clone();
    let tmp2 = tmp.clone();
    std::thread::spawn(move || {
        let mut last = (u64::MAX, Instant::now());
        loop {
            std::thread::sleep(Duration::from_millis(500));
            let now = b.load(Ordering::Relaxed);
            if now != last.0 {
                last = (now, Instant::now());
            } else if last.1.elapsed() > Duration::from_secs(20) {
                eprintln!("HANG seed {seed} iteration {now}");
                let _ = std::fs::remove_dir_all(&tmp2);
                std::process::exit(3);
            }
        }
    });

    let mut panics: BTreeMap<String, (u64, u64)> = BTreeMap::new();
    let (mut ok, mut errors) = (0u64, 0u64);
    // SHOW_ERRORS=1: the errors by kind (digits left out), to see what the
    // mutations reach
    let mut kinds: BTreeMap<String, u64> = BTreeMap::new();
    for it in 0..iters {
        beat.store(it, Ordering::Relaxed);
        let mut r = Rng(seed.wrapping_mul(0x9e37_79b9_7f4a_7c15) ^ it.wrapping_add(1).wrapping_mul(0xbf58_476d_1ce4_e5b9) | 1);
        for _ in 0..4 {
            r.next();
        }
        let inp = &inputs[r.below(inputs.len())];
        let ops = random_ops(&mut r);
        let threads = 1 + r.below(2);
        let check_ref = *r.pick(&[
            CheckRef::Exit,
            CheckRef::Lenient { warn: true, exclude: false },
            CheckRef::Lenient { warn: false, exclude: true },
            CheckRef::Lenient { warn: false, exclude: false },
        ]);
        let reference = r.chance(0.6).then(|| inp.reference.clone());
        let opts = NormOpts {
            threads,
            chunk: 64 + r.below(4096),
            site_window: *r.pick(&[0, 1, 5, 1000]),
            check_ref,
            allele_case: if r.chance(0.2) { AlleleCase::Upper } else { AlleleCase::Keep },
            bcf: Some(r.chance(0.3)),
            bgzf: Some(r.chance(0.2)),
            ..NormOpts::default()
        };
        // the input: VCF lines corrupted, or BCF bytes
        let use_bcf = inp.bcf.is_some() && r.chance(0.25);
        let (bytes, ext) = if use_bcf {
            let mut b = inp.bcf.clone().expect("checked");
            let n = 1 + r.below(4);
            for _ in 0..n {
                let k = r.below(b.len());
                b[k] = if r.chance(0.5) { r.next() as u8 } else { *r.pick(&[0, 1, 0x7f, 0x80, 0xff]) };
            }
            if r.chance(0.2) {
                b.truncate(r.below(b.len()));
            }
            (b, "bcf")
        } else {
            let mut head: Vec<String> = Vec::new();
            for l in &inp.head {
                if (l.starts_with("##INFO") || l.starts_with("##FORMAT")) && r.chance(0.08) {
                    if let Some(m) = mutate_header(&mut r, l) {
                        head.push(m);
                    }
                } else {
                    head.push(l.clone());
                }
            }
            let mut body = inp.body.clone();
            let n = 1 + r.below(6);
            for _ in 0..n {
                let k = r.below(body.len());
                body[k] = mutate_record(&mut r, &body[k]);
                if r.chance(0.1) {
                    let j = r.below(body.len());
                    let l = body[k].clone();
                    body.insert(j, l);
                }
            }
            let mut s = head.join("\n");
            s.push('\n');
            s.push_str(&body.join("\n"));
            if r.chance(0.9) {
                s.push('\n');
            }
            (s.into_bytes(), "vcf")
        };
        let input = tmp.join(format!("in.{ext}"));
        let output = tmp.join("out");
        std::fs::File::create(&input).and_then(|mut f| f.write_all(&bytes)).expect("write the input");
        let res = panic::catch_unwind(AssertUnwindSafe(|| normalise_ops(&input, reference.clone(), &output, &opts, &ops)));
        match res {
            Ok(Ok(_)) => ok += 1,
            Ok(Err(e)) => {
                errors += 1;
                if std::env::var_os("SHOW_ERRORS").is_some() {
                    let m = format!("{e:#}").replace(&input.display().to_string(), "IN");
                    let m: String = m.chars().filter(|c| !c.is_ascii_digit()).take(90).collect();
                    *kinds.entry(m).or_insert(0u64) += 1;
                }
            }
            Err(_) => {
                let loc = where_.lock().unwrap().take().unwrap_or_default();
                let e = panics.entry(loc.clone()).or_insert((0, it));
                e.0 += 1;
                if e.0 == 1 {
                    let keepf = keep.join(format!("fuzz-norm-{seed}-{it}.{ext}"));
                    let _ = std::fs::write(&keepf, &bytes);
                    let _ = std::fs::write(
                        keep.join(format!("fuzz-norm-{seed}-{it}.txt")),
                        format!("{ops:?}\n{opts:?}\nreference: {}\n", reference.is_some()),
                    );
                    eprintln!("PANIC seed {seed} iteration {it}: {loc} (input kept as {})", keepf.display());
                }
            }
        }
        let _ = std::fs::remove_file(&output);
    }
    let _ = std::fs::remove_dir_all(&tmp);
    println!("seed {seed}: {iters} iterations, {ok} ran, {errors} errors, {} panic sites", panics.len());
    let mut k: Vec<_> = kinds.into_iter().collect();
    k.sort_by_key(|x| std::cmp::Reverse(x.1));
    for (m, n) in k.iter().take(25) {
        println!("  error x{n}: {m}");
    }
    for (loc, (n, first)) in &panics {
        println!("  {n} panics at {loc} (first at iteration {first})");
    }
    if !panics.is_empty() {
        std::process::exit(1);
    }
}
