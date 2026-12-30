//! Random `bcftools query` format strings and options over the tags of
//! `examples/reader_gen.rs`, for comparing `mmvt query` with bcftools 1.25
//! (`dev/query/fuzz_diff.sh`), and a robustness fuzzer of the format
//! parser and printers.
//!
//! ```text
//! query_gen [--seed N] [--n K] [--samples M] [--no-gt] [--some-kept]
//! query_gen --run FILE [--seed N] [--n K] [--garbage]
//! ```
//!
//! The first form prints K lines of `OPTIONS<TAB>FORMAT`: options (`-H`,
//! `-HH`, `-u`, `-N`, `-s LIST`, `--force-samples`, separated by spaces)
//! and a format of fixed fields, INFO tags with and without subscripts,
//! `%INFO`, `%FORMAT`, `[...]` blocks of FORMAT tags, `%SAMPLE`, `%GT`,
//! `%TGT`, `%IUPACGT`, `%PBINOM`, the `%_..._TO_...` fields, separators,
//! escapes and now and then malformed syntax. M is the number of samples
//! (`s0`...), for `-s` lists. `--no-gt` leaves out what prints a GT
//! (`%GT`, `%TGT`, `%IUPACGT`, `%FORMAT`), whose VCFv4.4 phase mmvt
//! prints on purpose (docs/query.md). `--some-kept` makes every `-s` list
//! keep a sample (with none kept, bcftools brings the samples back after
//! a header line it adds for an undefined tag; mmvt does not: BCF-09).
//!
//! The second form runs K random formats (with `--garbage`, random bytes
//! too) through `mmvt::query_file` on FILE, on one thread and on three,
//! and reports panics (build with `--profile fuzz` so they unwind) and
//! outputs that differ between thread counts. Errors are fine.

use std::io::Write;

struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        // xorshift64*
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545_f491_4f6c_dd1d)
    }
    fn below(&mut self, n: u64) -> u64 {
        self.next() % n.max(1)
    }
    fn chance(&mut self, p: f64) -> bool {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64 <= p
    }
    fn pick<'a, T>(&mut self, v: &'a [T]) -> &'a T {
        &v[self.below(v.len() as u64) as usize]
    }
}

const FIXED: [&str; 17] = [
    "CHROM", "POS", "POS0", "END", "END0", "ID", "REF", "ALT", "FIRST_ALT", "QUAL", "FILTER", "TYPE", "IS_TS", "MASK", "LINE", "_CHROM_POS_ID", "ALT{1}",
];
const SEPS: [&str; 12] = [" ", "\\t", "\\t", ",", ":", "=", "|", "-", "@x", "\\n", " ", ";"];

fn subscript(r: &mut Rng) -> String {
    if r.chance(0.3) {
        if r.chance(0.05) { "{}".to_string() } else { format!("{{{}}}", r.below(4)) }
    } else {
        String::new()
    }
}

fn info_tag(r: &mut Rng) -> String {
    let t = match r.below(6) {
        0 => format!("I{}", r.below(6)),
        1 => format!("F{}", r.below(6)),
        2 => format!("C{}", r.below(6)),
        3 => format!("S{}", r.below(6)),
        4 => r.pick(&["FL", "FL2", "FL", "FL2", "UNDEF"]).to_string(),
        _ => r.pick(&["I3", "F2", "S5"]).to_string(),
    };
    format!("%{}{t}{}", if r.chance(0.4) { "INFO/" } else { "" }, subscript(r))
}

fn format_tag(r: &mut Rng) -> String {
    let t = match r.below(5) {
        0 => format!("FI{}", r.below(6)),
        1 => format!("FF{}", r.below(6)),
        2 => format!("FS{}", r.below(6)),
        3 => format!("FC{}", r.below(2)),
        _ => "UF".to_string(),
    };
    format!("%{t}{}", subscript(r))
}

fn block_item(r: &mut Rng, gt: bool) -> String {
    match r.below(20) {
        0..=2 => "%SAMPLE".into(),
        3..=4 if gt => "%GT".into(),
        5 if gt => "%TGT".into(),
        6 if gt => "%IUPACGT".into(),
        7 => format!("%PBINOM({})", r.pick(&["FI3", "FI3", "FI0", "FI5", "FF3"])),
        8 => format!("%/{}", r.pick(&FIXED)),
        9 => format!("%{}", r.pick(&["CHROM", "POS", "ALT{0}", "I0", "S1"])),
        10 if r.chance(0.2) => "%YY".into(),
        _ => format_tag(r),
    }
}

fn format_string(r: &mut Rng, gt: bool) -> String {
    let mut f = String::new();
    let n = 1 + r.below(7);
    for i in 0..n {
        if i > 0 || r.chance(0.2) {
            f.push_str(r.pick::<&str>(&SEPS));
        }
        match r.below(30) {
            0..=7 => f.push_str(&format!("%{}", r.pick(&FIXED))),
            8..=13 => f.push_str(&info_tag(r)),
            14 => f.push_str("%INFO"),
            15 if gt => f.push_str("%FORMAT"),
            16..=22 => {
                f.push('[');
                if r.chance(0.3) {
                    f.push_str(r.pick::<&str>(&SEPS));
                }
                for j in 0..1 + r.below(4) {
                    if j > 0 {
                        f.push_str(r.pick::<&str>(&SEPS));
                    }
                    f.push_str(&block_item(r, gt));
                }
                if r.chance(0.6) {
                    f.push_str(r.pick::<&str>(&SEPS));
                }
                f.push(']');
            }
            23 => f.push_str(r.pick::<&str>(&["%_GT_TO_PROB3", "%_GT_TO_HAP", "%_GT_TO_HAP2", "%_GP_TO_PROB3", "%_PL_TO_PROB3"])),
            24 if r.chance(0.3) => {
                let odd = ["%XX", "%%", "\\\\", "{1}", "]", "[%SAMPLE", "%POS{1}", "\\x", "%", "%INFO/", "[[%GT]]"];
                f.push_str(r.pick::<&str>(&odd[..if gt { odd.len() } else { odd.len() - 1 }]));
            }
            _ => f.push_str(&info_tag(r)),
        }
    }
    if r.chance(0.7) {
        f.push_str("\\n");
    }
    f
}

fn options(r: &mut Rng, n_samples: u64, some_kept: bool) -> String {
    let mut o = Vec::new();
    match r.below(8) {
        0 => o.push("-H".to_string()),
        1 => o.push("-HH".to_string()),
        _ => {}
    }
    if r.chance(0.15) {
        o.push("-u".into());
    }
    if r.chance(0.05) {
        o.push("-N".into());
    }
    if n_samples > 0 && r.chance(0.3) {
        let mut names: Vec<String> = (0..n_samples).filter(|_| r.chance(0.5)).map(|i| format!("s{i}")).collect();
        for i in (1..names.len()).rev() {
            let j = r.below(i as u64 + 1) as usize;
            names.swap(i, j);
        }
        let force = r.chance(0.2);
        if force {
            names.push("nosuch".into());
        }
        if names.is_empty() {
            names.push("s0".into());
        }
        let mut neg = if r.chance(0.3) { "^" } else { "" };
        let real = names.iter().filter(|n| *n != "nosuch").count() as u64;
        if some_kept && (real == 0 || !neg.is_empty() && real >= n_samples) {
            neg = "";
            if !names.iter().any(|n| n == "s0") {
                names.push("s0".into());
            }
        }
        o.push(format!("-s {neg}{}", names.join(",")));
        if force {
            o.push("--force-samples".into());
        }
    }
    o.join(" ")
}

fn garbage(r: &mut Rng) -> String {
    let alphabet = b"%[]{}\\/ntINFOGTSAMPLE_0123456789,:;=|. \tCHROMPOS";
    (0..r.below(40)).map(|_| *r.pick(alphabet) as char).collect()
}

fn run(file: &str, r: &mut Rng, n: u64, with_garbage: bool) {
    let dir = std::env::var("TMPDIR").unwrap_or_else(|_| ".".into());
    let out1 = std::path::PathBuf::from(format!("{dir}/query_gen.{}.1", std::process::id()));
    let out3 = std::path::PathBuf::from(format!("{dir}/query_gen.{}.3", std::process::id()));
    let mut panics = std::collections::BTreeMap::<String, (u64, String)>::new();
    let (mut ok, mut failed, mut differ) = (0u64, 0u64, 0u64);
    std::panic::set_hook(Box::new(|_| {}));
    for _ in 0..n {
        let format = if with_garbage && r.chance(0.5) { garbage(r) } else { format_string(r, true) };
        let header = r.below(3) as u8;
        let allow = r.chance(0.3);
        let go = |threads: usize, chunk: usize, out: &std::path::Path| {
            let opts = mmvt::QueryOpts { format: format.clone(), header, allow_undef_tags: allow, threads, chunk, ..Default::default() };
            std::panic::catch_unwind(|| mmvt::query_file(std::path::Path::new(file), out, &opts).map(|_| ()).map_err(|e| format!("{e:#}")))
        };
        match (go(1, 1 << 20, &out1), go(3, 4096, &out3)) {
            (Ok(a), Ok(b)) => {
                let same = std::fs::read(&out1).ok() == std::fs::read(&out3).ok();
                if a.is_ok() != b.is_ok() || (a.is_ok() && !same) {
                    differ += 1;
                    eprintln!("threads differ: {format:?} ({a:?} vs {b:?})");
                } else if a.is_ok() {
                    ok += 1;
                } else {
                    failed += 1;
                }
            }
            (Err(p), _) | (_, Err(p)) => {
                let msg = p.downcast_ref::<String>().cloned().or_else(|| p.downcast_ref::<&str>().map(|s| s.to_string())).unwrap_or_default();
                let e = panics.entry(msg).or_insert((0, format.clone()));
                e.0 += 1;
            }
        }
    }
    let _ = std::fs::remove_file(&out1);
    let _ = std::fs::remove_file(&out3);
    let n_panics: u64 = panics.values().map(|v| v.0).sum();
    println!("{n} formats: {ok} printed, {failed} refused, {differ} differ between 1 and 3 threads, {n_panics} panicked");
    for (msg, (k, f)) in &panics {
        println!("panic x{k}: {msg} (e.g. {f:?})");
    }
    if n_panics > 0 || differ > 0 {
        std::process::exit(1);
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let arg = |name: &str| args.iter().position(|a| a == name).and_then(|i| args.get(i + 1)).cloned();
    let num = |name: &str, default: u64| arg(name).and_then(|v| v.parse().ok()).unwrap_or(default);
    let seed = num("--seed", 1);
    let n = num("--n", 20);
    let mut r = Rng(seed.wrapping_mul(0x9e37_79b9_7f4a_7c15) | 1);
    for _ in 0..4 {
        r.next();
    }
    if let Some(file) = arg("--run") {
        run(&file, &mut r, n, args.iter().any(|a| a == "--garbage"));
        return;
    }
    let n_samples = num("--samples", 3);
    let gt = !args.iter().any(|a| a == "--no-gt");
    let some_kept = args.iter().any(|a| a == "--some-kept");
    let mut out = std::io::stdout().lock();
    for _ in 0..n {
        let o = options(&mut r, n_samples, some_kept);
        let f = format_string(&mut r, gt);
        writeln!(out, "{o}\t{f}").unwrap();
    }
}
