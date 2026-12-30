//! A seeded random VCF and random filter expressions and query formats,
//! for the expression harness (dev/expr/fuzz_diff.sh):
//!
//! ```text
//! expr_gen --seed 7 --out DIR [--records 120] [--exprs 40] [--formats 10]
//! ```
//!
//! Writes DIR/in.vcf (0 to 5 samples; INFO fields of every type and
//! Number 1, A, R and `.`, present or not; FORMAT fields of every type,
//! the same ones on every record, values missing now and then; GT of
//! ploidy 1 or 2; SNPs, MNPs, indels, `*`, `<*>`, `<DEL>`, breakends, no
//! ALT; AC/AN present, absent or undeclared), DIR/exprs.txt (one
//! expression a line), DIR/formats.txt (a query format, a tab, then the
//! options for it, a line) and DIR/ids.txt and DIR/strs.txt for `@file`.
//!
//! Expressions are typed: arithmetic and functions only on numbers. Left
//! out are the forms where bcftools 1.25 reads memory it has not set and
//! mmvt refuses or differs (docs/expressions.md): a FORMAT tag absent from
//! a record (so every record has the same FORMAT fields), arithmetic or
//! functions on strings, two per-sample strings compared, AC/AN/AF/MAF/MAC
//! on a file without samples or GT.

use anyhow::{Context, Result, bail};
use std::fmt::Write as _;
use std::path::PathBuf;

struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        // splitmix64
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }
    fn below(&mut self, n: u64) -> u64 {
        if n == 0 { 0 } else { self.next() % n }
    }
    fn range(&mut self, a: i64, b: i64) -> i64 {
        a + self.below((b - a + 1) as u64) as i64
    }
    fn chance(&mut self, p: f64) -> bool {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64 <= p
    }
    fn pick<'a, T>(&mut self, xs: &'a [T]) -> &'a T {
        &xs[self.below(xs.len() as u64) as usize]
    }
    fn bases(&mut self, n: usize) -> String {
        (0..n).map(|_| *self.pick(&['A', 'C', 'G', 'T'])).collect()
    }
}

/// INFO fields: ID, Number, Type.
const INFO: &[(&str, &str, &str)] = &[
    ("DP", "1", "Integer"),
    ("AF", "A", "Float"),
    ("RA", "R", "Integer"),
    ("FI", "1", "Float"),
    ("XI", ".", "Integer"),
    ("XF", "2", "Float"),
    ("S1", "1", "String"),
    ("SA", "A", "String"),
    ("SL", ".", "String"),
    ("FL", "0", "Flag"),
];

/// FORMAT fields after GT: ID, Number, Type.
const FORMAT: &[(&str, &str, &str)] = &[
    ("DP", "1", "Integer"),
    ("AD", "R", "Integer"),
    ("GQ", "1", "Integer"),
    ("PL", "G", "Integer"),
    ("FA", "A", "Float"),
    ("GF", "1", "Float"),
    ("FS", "1", "String"),
    ("XV", ".", "Integer"),
];

const WORDS: [&str; 6] = ["x", "ab", "Q", "ab,cd", "long_word", "z9"];

fn int(r: &mut Rng) -> String {
    match r.below(10) {
        0 => r.range(-200, 200).to_string(),
        1 => r.range(-40000, 40000).to_string(),
        _ => r.range(0, 60).to_string(),
    }
}

fn float(r: &mut Rng) -> String {
    match r.below(6) {
        0 => format!("{}", r.range(0, 100)),
        1 => format!("{:.3}", r.below(100_000) as f64 / 1000.0),
        2 => format!("{:e}", r.below(1000) as f64 / 7.0),
        3 => format!("-{:.1}", r.below(100) as f64 / 10.0),
        _ => format!("{:.2}", r.below(100) as f64 / 100.0),
    }
}

fn value(r: &mut Rng, ty: &str) -> String {
    if r.chance(0.08) {
        return ".".into();
    }
    match ty {
        "Integer" => int(r),
        "Float" => float(r),
        _ => r.pick(&WORDS[..]).replace(',', "_"),
    }
}

fn count(r: &mut Rng, n: &str, na: usize, ploidy: usize) -> usize {
    match n {
        "1" => 1,
        "2" => 2,
        "A" => (na - 1).max(1),
        "R" => na,
        "G" if ploidy == 1 => na,
        "G" => na * (na + 1) / 2,
        _ => r.range(1, 4) as usize,
    }
}

fn list(r: &mut Rng, n: usize, ty: &str) -> String {
    if r.chance(0.05) {
        return ".".into();
    }
    if ty == "String" && n == 1 {
        // a String of Number 1 may hold commas
        return if r.chance(0.08) { ".".into() } else { r.pick(&WORDS[..]).to_string() };
    }
    (0..n).map(|_| value(r, ty)).collect::<Vec<_>>().join(",")
}

fn alleles(r: &mut Rng) -> (String, Vec<String>) {
    let rl = if r.chance(0.6) { 1 } else { r.range(2, 5) as usize };
    let refa = r.bases(rl);
    let nalt = match r.below(20) {
        0 => 0,
        1..=11 => 1,
        12..=17 => 2,
        _ => 3,
    };
    let mut alts: Vec<String> = Vec::new();
    while alts.len() < nalt {
        let a = match r.below(20) {
            0..=8 => {
                let mut b = r.bases(1);
                while b.as_bytes()[0] == refa.as_bytes()[0] {
                    b = r.bases(1);
                }
                format!("{b}{}", &refa[1..])
            }
            9 | 10 => r.bases(rl),
            11..=13 => {
                let n = r.range(1, 4) as usize;
                format!("{refa}{}", r.bases(n))
            }
            14 | 15 if rl > 1 => refa[..r.range(1, rl as i64 - 1) as usize].to_string(),
            14 | 15 => format!("{refa}{}", r.bases(2)),
            16 => "*".into(),
            17 => "<*>".into(),
            18 => "<DEL>".into(),
            _ => format!("{}[chr2:{}[", r.bases(1), r.range(1, 900)),
        };
        if !alts.contains(&a) && a != refa {
            alts.push(a);
        }
    }
    (refa, alts)
}

fn gt(r: &mut Rng, na: usize, ploidy: usize) -> String {
    if r.chance(0.04) {
        return ".".into();
    }
    let mut s = String::new();
    for i in 0..ploidy {
        if i > 0 {
            s.push(if r.chance(0.3) { '|' } else { '/' });
        }
        if r.chance(0.07) {
            s.push('.');
        } else {
            let a = if r.chance(0.5) { 0 } else { r.below(na as u64) };
            write!(s, "{a}").unwrap();
        }
    }
    s
}

/// What the expressions may use in one file.
#[derive(Clone)]
struct Shape {
    ns: usize,
    gt: bool,
    fmt: Vec<(&'static str, &'static str, &'static str)>,
    acan: bool,
    /// INFO/S1, SA and SL are in every record. Only then are they compared
    /// with `@file`: bcftools compares the last record's string (or
    /// crashes) when the tag is absent, which mmvt does not copy.
    strs: bool,
    /// AC, AN, AF, MAC and MAF counted from the genotypes may be used. Not
    /// in `%N_PASS()` and functions when `-i`/`-e` skips records: bcftools
    /// can then use an earlier record's counts (BCF-58).
    counts: bool,
}

/// A value index for a tag of Number `n`, one the first record has: a value
/// that never has values stays a site value in bcftools (BCF-57).
fn vidx(r: &mut Rng, n: &str) -> u64 {
    match n {
        "1" => 0,
        "2" => r.below(2),
        _ => r.below(3),
    }
}

fn number(table: &[(&str, &str, &str)], id: &str) -> &'static str {
    match table.iter().find(|t| t.0 == id).map(|t| t.1) {
        Some("1") => "1",
        Some("2") => "2",
        _ => ".",
    }
}

/// A number-valued operand.
fn num(r: &mut Rng, s: &Shape, depth: u32) -> String {
    let fmt_num: Vec<&str> = s.fmt.iter().filter(|f| f.2 != "String").map(|f| f.0).collect();
    let k = r.below(if depth > 2 { 8 } else { 12 });
    match k {
        0 => r.pick(&["QUAL", "POS", "N_ALT", "N_SAMPLES", "ILEN", "N_MISSING", "F_MISSING"]).to_string(),
        1 | 2 => {
            let t = r.pick(&["DP", "AF", "RA", "FI", "XI", "XF"]).to_string();
            let p = if r.chance(0.5) { "INFO/" } else { "" };
            // bare DP is ambiguous when FORMAT has DP too: an error in both
            match r.below(6) {
                0 => format!("{p}{t}[{}]", vidx(r, number(INFO, &t))),
                1 => format!("{p}{t}[*]"),
                _ => format!("{p}{t}"),
            }
        }
        3 if s.acan => r.pick(&["INFO/AC", "INFO/AN", "AC[0]", "INFO/AC[1]"]).to_string(),
        3 | 4 if s.ns > 0 && s.gt && s.counts => r.pick(&["AC", "AN", "AF", "MAF", "MAC", "AC[0]", "AF[1]", "MAF[0]"]).to_string(),
        5..=7 if !fmt_num.is_empty() && s.ns > 0 => {
            let t = r.pick(&fmt_num);
            match r.below(8) {
                0 => format!("FMT/{t}[{}]", r.below(s.ns as u64 + 1)),
                1 => format!("FMT/{t}[*:{}]", vidx(r, number(FORMAT, t))),
                2 => format!("FMT/{t}[{}:{}]", r.below(s.ns as u64), vidx(r, number(FORMAT, t))),
                3 => format!("FMT/{t}[{}:*]", r.below(s.ns as u64)),
                4 => t.to_string(),
                _ => format!("FMT/{t}"),
            }
        }
        8 if depth < 3 => {
            let op = r.pick(&["+", "-", "*", "/", "+", "-"]);
            format!("{}{op}{}", num(r, s, depth + 1), num(r, s, depth + 1))
        }
        9 if depth < 3 => {
            let f = r.pick(&["MAX", "MIN", "AVG", "MEAN", "MEDIAN", "STDEV", "SUM", "ABS", "COUNT", "PHRED", "max", "sum"]);
            format!("{f}({})", operand_tag(r, s))
        }
        10 if depth < 3 && s.ns > 0 && !fmt_num.is_empty() => {
            let f = r.pick(&[
                "SMPL_MAX", "SMPL_MIN", "SMPL_AVG", "SMPL_MEAN", "SMPL_MEDIAN", "SMPL_STDEV", "SMPL_SUM", "SMPL_COUNT", "sMAX",
                "sMIN", "sAVG", "sMEDIAN", "sSTDEV", "sSUM", "sCOUNT",
            ]);
            format!("{f}(FMT/{})", r.pick(&fmt_num))
        }
        11 if s.ns > 0 && s.fmt.iter().any(|f| f.0 == "AD") => {
            if r.chance(0.5) { "binom(FMT/AD)".to_string() } else { "binom(FMT/AD[:0],FMT/AD[:1])".to_string() }
        }
        _ => match r.below(5) {
            0 => format!("{}", r.range(-3, 60)),
            1 => float(r),
            2 => format!("{}e{}", r.range(1, 9), r.range(0, 3)),
            3 => ".".to_string(),
            _ => format!("{}", r.range(0, 30)),
        },
    }
}

/// A number-valued tag for a function.
fn operand_tag(r: &mut Rng, s: &Shape) -> String {
    let fmt_num: Vec<&str> = s.fmt.iter().filter(|f| f.2 != "String").map(|f| f.0).collect();
    if s.ns > 0 && !fmt_num.is_empty() && r.chance(0.5) {
        let t = r.pick(&fmt_num);
        if r.chance(0.2) { format!("FMT/{t}[*:0]") } else { format!("FMT/{t}") }
    } else {
        format!("INFO/{}", r.pick(&["DP", "AF", "RA", "FI", "XI", "XF"]))
    }
}

/// A test: a comparison of numbers or of strings, or a flag.
fn test(r: &mut Rng, s: &Shape) -> String {
    let cmp = |r: &mut Rng| r.pick(&["=", "==", "!=", "<", "<=", ">", ">="]).to_string();
    match r.below(16) {
        0..=6 => {
            let (a, b) = (num(r, s, 0), num(r, s, 0));
            format!("{a}{}{b}", cmp(r))
        }
        7 => format!("TYPE{}\"{}\"", r.pick(&["=", "!=", "~", "!~"]), r.pick(&["snp", "indel", "mnp", "other", "ref", "bnd", "overlap", "snp,indel"])),
        8 => format!("FILTER{}\"{}\"", r.pick(&["=", "!=", "~", "!~"]), r.pick(&["PASS", ".", "q10", "s50", "q10;s50", "q10,s50"])),
        9 => format!("CHROM{}\"{}\"", r.pick(&["=", "!=", "~", "!~"]), r.pick(&["chr1", "chr2", "chr.*", "^chr1$"])),
        10 => match r.below(4) {
            0 => format!("ID{}@ids.txt", r.pick(&["=", "!="])),
            1 => format!("ID{}\".\"", r.pick(&["=", "!="])),
            _ => format!("ID{}\"rs{}\"", r.pick(&["=", "!=", "~", "!~"]), r.range(1, 20)),
        },
        11 => {
            let col = r.pick(&["REF", "ALT", "ALT[0]", "ALT[1]"]);
            let v = match r.below(5) {
                0 => r.bases(1),
                1 => format!("^{}", r.bases(1)),
                2 => "<DEL>".to_string(),
                3 => format!("{}/i", r.bases(1).to_lowercase()),
                _ => r.bases(2),
            };
            format!("{col}{}\"{v}\"", r.pick(&["=", "!=", "~", "!~"]))
        }
        12 => {
            let t = r.pick(&["S1", "SA", "SL"]);
            let v = r.pick(&WORDS[..]);
            match r.below(4) {
                0 if s.strs => format!("INFO/{t}{}@strs.txt", r.pick(&["=", "!="])),
                1 => format!("INFO/{t}[{}]=\"{v}\"", r.below(2)),
                _ => format!("INFO/{t}{}\"{v}\"", r.pick(&["=", "!=", "~", "!~"])),
            }
        }
        13 => match r.below(3) {
            0 => "INFO/FL".to_string(),
            1 => format!("FL={}", r.below(2)),
            _ => "FL!=1".to_string(),
        },
        14 if s.ns > 0 && s.gt => {
            let v = r.pick(&["het", "hom", "ref", "alt", "mis", "hap", "AA", "RA", "RR", "Aa", "A", "R", "0/1", "1", "0|1", "./.", "."]);
            format!("GT{}\"{v}\"", r.pick(&["=", "!=", "~", "!~"]))
        }
        15 if s.ns > 0 && s.fmt.iter().any(|f| f.0 == "FS") => {
            let v = r.pick(&WORDS[..]);
            match r.below(3) {
                0 => format!("FMT/FS{}@strs.txt", r.pick(&["=", "!="])),
                1 => format!("FMT/FS[{}]{}\"{v}\"", r.below(s.ns as u64), r.pick(&["=", "!="])),
                _ => format!("FMT/FS{}\"{v}\"", r.pick(&["=", "!=", "~", "!~"])),
            }
        }
        _ => format!("QUAL{}{}", cmp(r), r.range(0, 60)),
    }
}

fn expr(r: &mut Rng, s: &Shape, depth: u32) -> String {
    if depth > 2 || r.chance(0.45) {
        return test(r, s);
    }
    let op = r.pick(&["&&", "||", "&", "|", "&&", "||"]);
    let (a, b) = (expr(r, s, depth + 1), expr(r, s, depth + 1));
    if r.chance(0.3) { format!("({a}){op}({b})") } else { format!("{a} {op} {b}") }
}

/// A query format with expression functions, and its options.
fn format(r: &mut Rng, s: &Shape) -> String {
    // -i/-e. The first record (which has every tag) is always printed, so
    // that the expressions of %N_PASS() and the functions have values
    // there: bcftools makes a value computed from FORMAT fields per-sample
    // only at the first record where it has values (BCF-57)
    let main = match r.below(3) {
        0 => None,
        1 => Some(format!("-i\t({}) || POS=1", expr(r, s, 0))),
        _ => Some(format!("-e\t({}) && POS!=1", expr(r, s, 0))),
    };
    let own = Shape { counts: s.counts && main.is_none(), ..s.clone() };
    let s = &own;
    let mut f = String::from("%CHROM:%POS");
    for _ in 0..r.range(0, 2) {
        let x = format!("{}({})", r.pick(&["SUM", "MAX", "MIN", "AVG", "MEDIAN", "STDEV", "COUNT", "ABS", "PHRED"]), operand_tag(r, s));
        write!(f, " %{x}").unwrap();
    }
    // N_PASS needs an expression on FORMAT fields (bcftools 1.25 crashes
    // on one without)
    let fmt_num: Vec<&str> = s.fmt.iter().filter(|f| f.2 != "String").map(|f| f.0).collect();
    if s.ns > 0 && (s.gt || !fmt_num.is_empty()) && r.chance(0.5) {
        let t = if !fmt_num.is_empty() && (!s.gt || r.chance(0.5)) {
            format!("FMT/{}{}{}", r.pick(&fmt_num), r.pick(&[">", "<", "=", "!="]), r.range(0, 30))
        } else {
            format!("GT=\"{}\"", r.pick(&["het", "hom", "alt", "ref", "mis"]))
        };
        let e = if r.chance(0.4) { format!("{t} {} {}", r.pick(&["&&", "||", "&", "|"]), test(r, s)) } else { t };
        write!(f, " %N_PASS({e})").unwrap();
    }
    if s.ns > 0 {
        f.push_str(" [");
        let sep = *r.pick(&["%SAMPLE=", " ", "%SAMPLE:"]);
        f.push_str(sep);
        let mut items: Vec<String> = Vec::new();
        if s.gt {
            items.push("%GT".into());
        }
        for (id, _, _) in &s.fmt {
            if r.chance(0.3) {
                items.push(format!("%{id}"));
            }
        }
        if !fmt_num.is_empty() && r.chance(0.5) {
            let t = r.pick(&fmt_num);
            items.push(format!("%{}(FMT/{t})", r.pick(&["SMPL_MAX", "sSUM", "SMPL_MEAN", "sMIN", "SMPL_COUNT"])));
        }
        if items.is_empty() {
            items.push("%SAMPLE".into());
        }
        f.push_str(&items.join(":"));
        f.push(']');
    }
    f.push_str("\\n");
    let mut o: Vec<String> = main.into_iter().collect();
    if s.ns > 1 && r.chance(0.3) {
        let k = r.range(1, s.ns as i64 - 1);
        let names: Vec<String> = (0..k).map(|i| format!("S{}", (i * 7 + r.range(0, 3)) % s.ns as i64)).collect();
        let mut seen = Vec::new();
        for n in names {
            if !seen.contains(&n) {
                seen.push(n);
            }
        }
        o.push(format!("-s\t{}{}", if r.chance(0.3) { "^" } else { "" }, seen.join(",")));
    }
    if !o.is_empty() && r.chance(0.3) {
        o.push(format!("-F\t{}", r.pick(&[".", "NA", "-"])));
    }
    if r.chance(0.2) {
        o.push("-H".into());
    }
    let mut line = f;
    for x in o {
        line.push('\t');
        line.push_str(&x);
    }
    line
}

fn main() -> Result<()> {
    let mut seed = 1u64;
    let mut out = PathBuf::from(".");
    let mut records = 120u64;
    let mut nexpr = 40;
    let mut nfmt = 10;
    let mut args = std::env::args().skip(1);
    while let Some(a) = args.next() {
        match a.as_str() {
            "--seed" => seed = args.next().context("--seed N")?.parse()?,
            "--out" => out = args.next().context("--out DIR")?.into(),
            "--records" => records = args.next().context("--records N")?.parse()?,
            "--exprs" => nexpr = args.next().context("--exprs N")?.parse()?,
            "--formats" => nfmt = args.next().context("--formats N")?.parse()?,
            _ => bail!("usage: expr_gen --seed N --out DIR [--records N] [--exprs N] [--formats N]"),
        }
    }
    std::fs::create_dir_all(&out)?;
    let mut r = Rng(seed.wrapping_mul(0x2545_f491_4f6c_dd1d) ^ 0xe4e5);
    let ns = match r.below(10) {
        0 => 0,
        1 => 1,
        _ => r.range(2, 5) as usize,
    };
    let gt_on = r.chance(0.85);
    let mut fmt = Vec::new();
    for f in FORMAT {
        if r.chance(0.5) {
            fmt.push(*f);
        }
    }
    if ns > 0 && !gt_on && fmt.is_empty() {
        fmt.push(FORMAT[0]);
    }
    // AC/AN: declared and set (sometimes), or not
    let acan = r.chance(0.4);
    let strs = r.chance(0.5);
    let shape = Shape { ns, gt: gt_on && ns > 0, fmt: if ns > 0 { fmt } else { Vec::new() }, acan, strs, counts: true };
    let mut h = String::new();
    writeln!(h, "##fileformat=VCFv4.2")?;
    for c in ["chr1", "chr2"] {
        writeln!(h, "##contig=<ID={c},length=100000>")?;
    }
    writeln!(h, "##FILTER=<ID=q10,Description=\"Quality below 10\">")?;
    writeln!(h, "##FILTER=<ID=s50,Description=\"Fewer than 50% of samples\">")?;
    writeln!(h, "##ALT=<ID=DEL,Description=\"Deletion\">")?;
    for (id, n, t) in INFO {
        writeln!(h, "##INFO=<ID={id},Number={n},Type={t},Description=\"{id}\">")?;
    }
    if acan {
        writeln!(h, "##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Allele count\">")?;
        writeln!(h, "##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Allele number\">")?;
    }
    if shape.gt {
        writeln!(h, "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">")?;
    }
    for (id, n, t) in FORMAT {
        writeln!(h, "##FORMAT=<ID={id},Number={n},Type={t},Description=\"{id}\">")?;
    }
    write!(h, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO")?;
    if ns > 0 {
        write!(h, "\tFORMAT")?;
        for i in 0..ns {
            write!(h, "\tS{i}")?;
        }
    }
    h.push('\n');
    let mut body = String::new();
    let mut pos = 0i64;
    let mut chrom = "chr1";
    let mut ids = 0;
    let ploidy_mode = r.below(4);
    // A first record with every tag, each value set: bcftools makes a value
    // computed from FORMAT fields per-sample only at the first record where
    // it has values, and keeps it so (BCF-57), which mmvt does not copy
    {
        let ploidy = if ploidy_mode == 0 { 1 } else { 2 };
        // three ALTs, so that every value index expressions use exists
        let n_of = |n: &str| match n {
            "A" => 3,
            "R" => 4,
            "G" if ploidy == 1 => 4,
            "G" => 10,
            "." => 3,
            x => x.parse::<usize>().unwrap_or(1),
        };
        let val = |t: &str| match t {
            "Integer" => "5",
            "Float" => "0.5",
            _ => "ab",
        };
        let mut info: Vec<String> = Vec::new();
        for (id, n, t) in INFO {
            if *t == "Flag" {
                info.push(id.to_string());
            } else {
                info.push(format!("{id}={}", vec![val(t); n_of(n)].join(",")));
            }
        }
        if acan && ns > 0 {
            let alt = if shape.gt { ns } else { 0 };
            info.push(format!("AC={alt},0,0"));
            info.push(format!("AN={}", if shape.gt { ns * ploidy } else { 0 }));
        }
        write!(body, "chr1\t1\t.\tA\tC,G,T\t30\tPASS\t{}", info.join(";"))?;
        if ns > 0 {
            let mut keys: Vec<&str> = Vec::new();
            let mut fields: Vec<String> = Vec::new();
            if shape.gt {
                keys.push("GT");
                fields.push(if ploidy == 1 { "1".into() } else { "0/1".into() });
            }
            for (id, n, t) in &shape.fmt {
                keys.push(id);
                fields.push(vec![val(t); n_of(n)].join(","));
            }
            if keys.is_empty() {
                keys.push("GT");
                fields.push(".".into());
            }
            write!(body, "\t{}", keys.join(":"))?;
            for _ in 0..ns {
                write!(body, "\t{}", fields.join(":"))?;
            }
        }
        body.push('\n');
    }
    for _ in 0..records {
        if chrom == "chr1" && r.chance(0.02) {
            chrom = "chr2";
            pos = 0;
        }
        if !r.chance(0.05) {
            pos += r.range(1, 200);
        }
        let p = pos.max(1);
        let (refa, alts) = alleles(&mut r);
        let na = alts.len() + 1;
        let id = match r.below(10) {
            0..=5 => ".".to_string(),
            6..=8 => {
                ids += 1;
                format!("rs{ids}")
            }
            _ => {
                ids += 2;
                format!("rs{};rs{}", ids - 1, ids)
            }
        };
        let qual = match r.below(4) {
            0 => ".".to_string(),
            1 => r.range(0, 99).to_string(),
            _ => float(&mut r),
        };
        let filter = r.pick(&[".", "PASS", "PASS", "q10", "q10;s50", "s50"]).to_string();
        let mut samples = Vec::new();
        let mut ac = vec![0i64; na];
        let mut an = 0;
        for _ in 0..ns {
            let ploidy = match ploidy_mode {
                0 => 1,
                1 => r.range(1, 2) as usize,
                _ => 2,
            };
            let mut fields = Vec::new();
            if shape.gt {
                let g = gt(&mut r, na, ploidy);
                for a in g.split(['/', '|']) {
                    if let Ok(x) = a.parse::<usize>() {
                        ac[x] += 1;
                        an += 1;
                    }
                }
                fields.push(g);
            }
            for (_, n, t) in &shape.fmt {
                let c = count(&mut r, n, na, ploidy);
                fields.push(list(&mut r, c, t));
            }
            samples.push(if fields.is_empty() { ".".to_string() } else { fields.join(":") });
        }
        let mut info = Vec::new();
        for (id, n, t) in INFO {
            let always = shape.strs && matches!(*id, "S1" | "SA" | "SL");
            if !r.chance(0.55) && !always {
                continue;
            }
            if *t == "Flag" {
                info.push(id.to_string());
                continue;
            }
            let c = count(&mut r, n, na, 2);
            info.push(format!("{id}={}", list(&mut r, c, t)));
        }
        if acan && r.chance(0.7) && na > 1 {
            let acs: Vec<String> = ac[1..].iter().map(|x| x.to_string()).collect();
            info.push(format!("AC={}", acs.join(",")));
            info.push(format!("AN={an}"));
        }
        let alt = if alts.is_empty() { ".".to_string() } else { alts.join(",") };
        let info = if info.is_empty() { ".".to_string() } else { info.join(";") };
        write!(body, "{chrom}\t{p}\t{id}\t{refa}\t{alt}\t{qual}\t{filter}\t{info}")?;
        if ns > 0 {
            let keys: Vec<&str> =
                std::iter::once("GT").filter(|_| shape.gt).chain(shape.fmt.iter().map(|f| f.0)).collect();
            let keys = if keys.is_empty() { vec!["GT"] } else { keys };
            write!(body, "\t{}", keys.join(":"))?;
            for s in &samples {
                write!(body, "\t{s}")?;
            }
        }
        body.push('\n');
    }
    std::fs::write(out.join("in.vcf"), h + &body)?;
    let mut ex = String::new();
    for _ in 0..nexpr {
        writeln!(ex, "{}", expr(&mut r, &shape, 0))?;
    }
    std::fs::write(out.join("exprs.txt"), ex)?;
    let mut fm = String::new();
    for _ in 0..nfmt {
        writeln!(fm, "{}", format(&mut r, &shape))?;
    }
    std::fs::write(out.join("formats.txt"), fm)?;
    std::fs::write(out.join("ids.txt"), "rs1\nrs4\nrs9\nrs10\n")?;
    std::fs::write(out.join("strs.txt"), "ab\nx\nlong_word\n")?;
    Ok(())
}
