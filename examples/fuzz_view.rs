//! Robustness fuzzing of `mmvt view`'s subsetting and filtering: corrupt
//! VCF and BCF input run through [`mmvt::view::view_file`] with random
//! option sets. Passing means no panic, no hang and no huge allocation;
//! errors are expected. Output that was written is read back, and output
//! mmvt cannot read is counted (htslib writes some unreadable records
//! too, so these are reported, not failures).
//!
//! ```text
//! cargo build --profile fuzz --example fuzz_view
//! target/fuzz/examples/fuzz_view --seed 1 --iters 5000 IN.vcf [IN2.vcf ...]
//! ```
//!
//! The inputs are VCF files (from examples/gen_view.rs, say); each is also
//! converted to BCF for the BCF half. Each iteration is deterministic
//! given the seed and inputs: a panic prints its location, seed and
//! iteration, and keeps the input and options in fuzzview-SEED-ITER.*
//! (KEEP=DIR puts them there instead of the working directory). Scratch
//! files go to $TMPDIR. An iteration taking over 10 s counts as a hang
//! (exit 3). Exit 1 if anything panicked.

use mmvt::view::{AlleleKind, GtSelect, Keep, SampleSelect, Targets, VarTypes, ViewOpts, view_file};
use std::collections::BTreeMap;
use std::panic::{self, AssertUnwindSafe};
use std::path::PathBuf;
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
        (self.next() >> 11) as f64 / (1u64 << 53) as f64 <= p
    }
}

const INTERESTING: &[u32] = &[0, 1, 2, 3, 7, 8, 0x7f, 0x80, 0x81, 0xff, 0x7fff, 0x8000, 0xffff, 0x7fff_ffff, 0x8000_0000, 0x8000_0001, 0xffff_ffff];

/// Where the records start in decompressed BCF.
fn record_starts(b: &[u8]) -> Vec<usize> {
    let mut v = Vec::new();
    if b.len() < 9 {
        return v;
    }
    let mut p = 9 + u32::from_le_bytes(b[5..9].try_into().unwrap()) as usize;
    while p + 8 <= b.len() && v.len() < 100_000 {
        v.push(p);
        let ls = u32::from_le_bytes(b[p..p + 4].try_into().unwrap()) as usize;
        let li = u32::from_le_bytes(b[p + 4..p + 8].try_into().unwrap()) as usize;
        p += 8 + ls + li;
    }
    v
}

fn mutate_bcf(r: &mut Rng, base: &[u8], starts: &[usize]) -> Vec<u8> {
    let mut b = base.to_vec();
    for _ in 0..1 + r.below(3) {
        match r.below(7) {
            0 => {
                let n = r.below(b.len() + 1);
                b.truncate(n);
            }
            1 if !b.is_empty() => {
                let i = r.below(b.len());
                b[i] ^= 1 << r.below(8);
            }
            2..=4 if !starts.is_empty() => {
                // a record's fixed fields, or its typed values
                let s = starts[r.below(starts.len())];
                let off = s + if r.chance(0.4) { r.below(40) } else { 32 + r.below(300) };
                let v = if r.chance(0.5) { INTERESTING[r.below(INTERESTING.len())] } else { r.next() as u32 };
                if r.chance(0.6) {
                    if off < b.len() {
                        b[off] = v as u8;
                    }
                } else if off + 4 <= b.len() {
                    b[off..off + 4].copy_from_slice(&v.to_le_bytes());
                }
            }
            5 if !starts.is_empty() => {
                let s = starts[r.below(starts.len())];
                let off = s + 32 + r.below(300);
                if off < b.len() {
                    b[off] = ((r.below(16) as u8) << 4) | r.below(16) as u8;
                }
            }
            _ => {}
        }
    }
    b
}

fn mutate_vcf(r: &mut Rng, base: &[u8]) -> Vec<u8> {
    const BYTES: &[u8] = b"\t:;,=|/.<>[]\n-+0123456789eE*AX ";
    let body = base.windows(2).position(|w| w == b"\n#").map(|p| p + 1).unwrap_or(0);
    let body = body + base[body..].iter().position(|&c| c == b'\n').map(|p| p + 1).unwrap_or(0);
    let mut b = base.to_vec();
    for _ in 0..1 + r.below(3) {
        if b.len() <= body {
            break;
        }
        // mostly in the records, sometimes in the header
        let i = if r.chance(0.9) { body + r.below(b.len() - body) } else { r.below(b.len()) };
        match r.below(5) {
            0 => b[i] = BYTES[r.below(BYTES.len())],
            1 => b.insert(i, BYTES[r.below(BYTES.len())]),
            2 => {
                b.remove(i);
            }
            3 => {
                let digits = format!("{}", INTERESTING[r.below(INTERESTING.len())] as i64 * if r.chance(0.5) { 1 } else { -1 });
                b.splice(i..i, digits.bytes());
            }
            _ => {
                let n = r.below(b.len() - i + 1);
                b.truncate(i + n);
            }
        }
    }
    b
}

fn kind(r: &mut Rng) -> &'static str {
    ["", "", ":nref", ":minor", ":alt1", ":major", ":nonmajor"][r.below(7)]
}

/// Random options, and how they read as a command line.
fn options(r: &mut Rng, samples: &[String], threads: usize) -> (ViewOpts, String) {
    let mut o = ViewOpts { threads, chunk: 256 + r.below(4096), ..ViewOpts::default() };
    let mut cmd = String::new();
    if !samples.is_empty() && r.chance(0.5) {
        let mut pick: Vec<&str> = samples.iter().filter(|_| r.chance(0.5)).map(|s| s.as_str()).collect();
        if r.chance(0.1) {
            pick.push("nosuch");
        }
        if r.chance(0.03) && !pick.is_empty() {
            pick.push(pick[0]);
        }
        let list = format!("{}{}", if r.chance(0.3) { "^" } else { "" }, pick.join(","));
        cmd += &format!(" -s '{list}'");
        o.samples = Some(SampleSelect::parse(&list));
        o.force_samples = r.chance(0.5);
        o.no_update = r.chance(0.2);
    }
    o.trim_alt_alleles = r.chance(0.2);
    o.trim_unseen_allele = if r.chance(0.15) { 1 + r.below(2) as u8 } else { 0 };
    o.drop_genotypes = r.chance(0.1);
    if r.chance(0.3) {
        let t = ["snps", "indels", "mnps", "other", "bnd", "ref", "overlap"];
        let list: Vec<&str> = (0..1 + r.below(3)).map(|_| t[r.below(t.len())]).collect();
        let v = VarTypes::parse(&list.join(",")).unwrap();
        if r.chance(0.5) {
            o.include_types = Some(v);
        } else {
            o.exclude_types = Some(v);
        }
        cmd += &format!(" -v/V {}", list.join(","));
    }
    if r.chance(0.15) {
        o.min_alleles = r.below(5) as i32;
    }
    if r.chance(0.15) {
        o.max_alleles = r.below(5) as i32;
    }
    let kinds = |s: &str| match s {
        ":minor" => AlleleKind::Minor,
        ":alt1" => AlleleKind::Alt1,
        ":major" => AlleleKind::Major,
        ":nonmajor" => AlleleKind::NonMajor,
        _ => AlleleKind::NonRef,
    };
    if r.chance(0.2) {
        let k = kind(r);
        o.min_ac = Some((r.below(8) as i32 - 1, kinds(k)));
    }
    if r.chance(0.15) {
        let k = kind(r);
        o.max_ac = Some((r.below(8) as i32 - 1, kinds(k)));
    }
    if r.chance(0.15) {
        let k = kind(r);
        o.min_af = Some((r.below(11) as f32 / 10.0, kinds(k)));
    }
    if r.chance(0.15) {
        let k = kind(r);
        o.max_af = Some((r.below(11) as f32 / 10.0, kinds(k)));
    }
    o.known = r.chance(0.05);
    o.novel = r.chance(0.05);
    let keep = |r: &mut Rng| if r.chance(0.5) { Keep::Only } else { Keep::Exclude };
    if r.chance(0.1) {
        o.phased = Some(keep(r));
    }
    if r.chance(0.1) {
        o.private = Some(keep(r));
    }
    if r.chance(0.1) {
        o.uncalled = Some(keep(r));
    }
    if r.chance(0.15) {
        let g = ["hom", "het", "miss", "^hom", "^het", "^miss"][r.below(6)];
        o.genotype = Some(GtSelect::parse(g).unwrap());
    }
    if r.chance(0.1) {
        o.apply_filters = Some(["PASS", ".", "q10", "PASS,s50", "nosuch"][r.below(5)].to_string());
    }
    if r.chance(0.15) {
        let list = ["chr1:1-5000", "^chr2", "chr1,chrM:100-", "chr2:300-200", "{chr1}:50-9000,chr2:7"][r.below(5)];
        if let Ok(mut t) = Targets::parse(list) {
            t.overlap = [mmvt::view::Overlap::Pos, mmvt::view::Overlap::Record, mmvt::view::Overlap::Variant][r.below(3)];
            o.targets = Some(t);
        }
    }
    o.bcf = Some(r.chance(0.5));
    o.bgzf = Some(r.chance(0.2));
    cmd += &format!(" {o:?}");
    (o, cmd)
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
    assert!(!files.is_empty(), "usage: fuzz_view --seed N --iters N IN.vcf...");
    let scratch = std::env::temp_dir().join(format!("fuzzview.{}", std::process::id()));
    std::fs::create_dir_all(&scratch).unwrap();
    // (VCF bytes, BCF bytes, record starts, samples)
    let mut bases = Vec::new();
    for f in &files {
        let vcf = std::fs::read(f).unwrap();
        let head: Vec<u8> = vcf.split(|&c| c == b'\n').take_while(|l| l.starts_with(b"#")).flat_map(|l| l.iter().copied().chain(*b"\n")).collect();
        let samples: Vec<String> = match mmvt::bcf::BcfHeader::parse(&head) {
            Ok(h) => h.samples().iter().map(|s| String::from_utf8_lossy(s).into_owned()).collect(),
            Err(_) => Vec::new(),
        };
        let out = scratch.join("base.bcf");
        let opts = mmvt::NormOpts { bcf: Some(true), bgzf: Some(false), threads: 1, ..mmvt::NormOpts::default() };
        let bcf = match mmvt::convert_file(f, &out, &opts) {
            Ok(_) => {
                // BCF is BGZF even at level 0: mutate the BCF bytes inside
                let (mut r, _) = mmft::io::input::open(&out, 1).unwrap();
                let mut v = Vec::new();
                std::io::Read::read_to_end(&mut r, &mut v).unwrap();
                v
            }
            Err(_) => Vec::new(),
        };
        let starts = record_starts(&bcf);
        bases.push((vcf, bcf, starts, samples));
    }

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
    let (mut ok, mut errors, mut unreadable) = (0u64, 0u64, 0u64);
    let mut kinds: BTreeMap<String, u64> = BTreeMap::new();
    let input_vcf = scratch.join("in.vcf");
    let input_bcf = scratch.join("in.bcf");
    let output = scratch.join("out");
    let back = scratch.join("back.vcf");
    for it in 0..iters {
        beat.store(it, Ordering::Relaxed);
        let mut r = Rng(seed.wrapping_mul(0x9e37_79b9_7f4a_7c15) ^ it.wrapping_add(1).wrapping_mul(0xd1b5_4a32_d192_ed03) | 1);
        for _ in 0..4 {
            r.next();
        }
        let (vcf, bcf, starts, samples) = &bases[r.below(bases.len())];
        let use_bcf = !bcf.is_empty() && r.chance(0.5);
        let (input, path) = if use_bcf { (mutate_bcf(&mut r, bcf, starts), &input_bcf) } else { (mutate_vcf(&mut r, vcf), &input_vcf) };
        std::fs::write(path, &input).unwrap();
        let threads = 1 + r.below(3);
        let (opts, cmd) = options(&mut r, samples, threads);
        let res = panic::catch_unwind(AssertUnwindSafe(|| view_file(path, &output, &opts)));
        match res {
            Ok(Ok(_)) => {
                ok += 1;
                let plain = mmvt::NormOpts { threads: 1, bcf: Some(false), bgzf: Some(false), ..mmvt::NormOpts::default() };
                match panic::catch_unwind(AssertUnwindSafe(|| mmvt::convert_file(&output, &back, &plain))) {
                    Ok(Ok(_)) => {}
                    Ok(Err(e)) => {
                        unreadable += 1;
                        if unreadable <= 3 {
                            let f = keep.join(format!("fuzzview-{seed}-{it}.unreadable.{}", if use_bcf { "bcf" } else { "vcf" }));
                            let _ = std::fs::write(&f, &input);
                            let _ = std::fs::write(keep.join(format!("fuzzview-{seed}-{it}.unreadable.opts")), format!("{cmd}\n{e:#}\n"));
                        }
                    }
                    Err(_) => {
                        let msg = where_.lock().unwrap().take().unwrap_or_default();
                        found.entry(format!("reading the output: {msg}")).or_insert((0, it)).0 += 1;
                    }
                }
            }
            Ok(Err(e)) => {
                errors += 1;
                // the kinds of error, digits and quoted names left out
                let m = format!("{e:#}").replace(&*scratch.to_string_lossy(), "");
                let m: String = m.chars().filter(|c| !c.is_ascii_digit()).take(90).collect();
                *kinds.entry(m).or_insert(0u64) += 1;
            }
            Err(_) => {
                let msg = where_.lock().unwrap().take().unwrap_or_default();
                let e = found.entry(msg.clone()).or_insert((0, it));
                if e.0 == 0 {
                    let f = keep.join(format!("fuzzview-{seed}-{it}.{}", if use_bcf { "bcf" } else { "vcf" }));
                    let _ = std::fs::write(&f, &input);
                    let _ = std::fs::write(keep.join(format!("fuzzview-{seed}-{it}.opts")), &cmd);
                    eprintln!("PANIC seed={seed} iter={it}: {msg} (input in {})", f.display());
                }
                e.0 += 1;
            }
        }
    }
    let _ = std::fs::remove_dir_all(&scratch);
    let panics: u64 = found.values().map(|v| v.0).sum();
    println!(
        "seed {seed}: {iters} inputs, {ok} written ({unreadable} not readable back), {errors} errors, {panics} panics at {} places",
        found.len()
    );
    for (m, (n, it)) in &found {
        println!("  {n}x (first iter {it}): {m}");
    }
    if std::env::var_os("ERRORS").is_some() {
        let mut k: Vec<_> = kinds.into_iter().collect();
        k.sort_by_key(|a| std::cmp::Reverse(a.1));
        for (m, n) in k.iter().take(15) {
            println!("  error {n}x: {m}");
        }
    }
    std::process::exit(if panics > 0 { 1 } else { 0 });
}
