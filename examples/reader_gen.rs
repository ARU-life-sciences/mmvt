//! Writes a random VCF that uses much of what a VCF can hold, for
//! comparing `mmvt::Reader` with bcftools 1.25 (`dev/reader/fuzz_diff.sh`):
//! every INFO and FORMAT Type with Number 1, 2, A, R, G and `.`, flags,
//! missing values on their own and inside vectors, empty values, numbers
//! htslib reads only in part (`12abc`), extreme integers, exponents, `nan`
//! and `inf`, undefined tags, filters and contigs, several IDs and
//! filters, `;;` in INFO, mixed ploidy and phasing, missing alleles, sample
//! columns that stop early, FORMAT keys in any order, VCF 4.3 or 4.4.
//!
//! ```text
//! reader_gen [--seed N] [--records N] [--samples N] [--defined] > rand.vcf
//! ```
//!
//! `--defined` adds header lines for the tags, filter and contig the
//! records use without defining them (the same records otherwise), so
//! that bcftools can write the file as BCF.
//!
//! It leaves out what mmvt reads differently on purpose (see
//! `docs/reader.md`): empty lines, empty FORMAT Floats, and GT left off
//! the end of a sample column. With `--samples 0` there are no samples.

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

#[derive(Clone, Copy, PartialEq)]
enum Ty {
    Int,
    Float,
    Flag,
    Char,
    Str,
}

const NUMBERS: [&str; 6] = ["1", "2", "A", "R", "G", "."];

struct Def {
    id: String,
    ty: Ty,
    number: &'static str,
}

fn ty_name(t: Ty) -> &'static str {
    match t {
        Ty::Int => "Integer",
        Ty::Float => "Float",
        Ty::Flag => "Flag",
        Ty::Char => "Character",
        Ty::Str => "String",
    }
}

fn int_value(r: &mut Rng, info: bool) -> String {
    match r.below(20) {
        0 => ".".into(),
        1 if info => "".into(),
        2 if info => format!("{}abc", r.below(100)),
        3 => "2147483647".into(),
        4 => "-2147483640".into(),
        5 if info => "2147483648".into(),
        6 => format!("-{}", r.below(1000)),
        7 => format!("00{}", r.below(10)),
        8 => format!("+{}", r.below(10)),
        _ => r.below(100_000).to_string(),
    }
}

fn float_value(r: &mut Rng, info: bool) -> String {
    match r.below(24) {
        0 => ".".into(),
        1 if info => "".into(),
        2 if info => "1.5x".into(),
        3 => "nan".into(),
        4 => "inf".into(),
        5 => "-inf".into(),
        6 => format!("{}e-{}", r.below(10), r.below(12)),
        7 => format!("{}E{}", r.below(10), r.below(30)),
        8 => format!(".{}", r.below(1000)),
        9 => "0x1p3".into(),
        10 => format!("{}.", r.below(10)),
        11 => "-0".into(),
        12 => format!("{:.6}", (r.below(1_000_000) as f64) / 7.0),
        13 => "1e-40".into(),
        14 => "3.4e39".into(),
        _ => format!("{}", (r.below(10_000) as f64) / 1000.0),
    }
}

fn str_value(r: &mut Rng, ch: bool) -> String {
    let words = ["a", "xyz", "a%3Ab", "q=1", "Ab_9", "x,y", "%2C", "N", "-", "..", "a b"];
    if ch {
        return r.pick(&["A", "b", "-", "."]).to_string();
    }
    r.pick(&words).to_string()
}

fn count(r: &mut Rng, number: &str, n_alt: usize, ploidy: usize) -> usize {
    match number {
        "1" => 1,
        "2" => 2,
        "A" => n_alt.max(1),
        "R" => n_alt + 1,
        "G" => {
            let n = n_alt + 1;
            if ploidy == 1 { n } else { n * (n + 1) / 2 }
        }
        _ => 1 + r.below(4) as usize,
    }
}

fn values(r: &mut Rng, d: &Def, n_alt: usize, ploidy: usize, info: bool) -> String {
    let n = count(r, d.number, n_alt, ploidy);
    let n = if r.chance(0.05) { n + 1 } else { n };
    (0..n)
        .map(|_| match d.ty {
            Ty::Int => int_value(r, info),
            Ty::Float => float_value(r, info),
            Ty::Char => str_value(r, true),
            _ => str_value(r, false),
        })
        .collect::<Vec<_>>()
        .join(",")
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let arg = |name: &str, default: u64| -> u64 {
        args.iter().position(|a| a == name).and_then(|i| args.get(i + 1)).and_then(|v| v.parse().ok()).unwrap_or(default)
    };
    let seed = arg("--seed", 1);
    let n_records = arg("--records", 200);
    let n_samples = arg("--samples", 3) as usize;
    let defined = args.iter().any(|a| a == "--defined");
    let mut r = Rng(seed.wrapping_mul(0x9e37_79b9_7f4a_7c15) | 1);
    for _ in 0..4 {
        r.next();
    }
    let v44 = r.chance(0.3);
    let mut out = Vec::new();
    let o = &mut out;
    writeln!(o, "##fileformat=VCFv4.{}", if v44 { 4 } else { 3 }).unwrap();
    writeln!(o, "##FILTER=<ID=PASS,Description=\"All filters passed\">").unwrap();
    for f in ["q10", "s50", "LowQual"] {
        writeln!(o, "##FILTER=<ID={f},Description=\"filter {f}\">").unwrap();
    }
    let contigs = ["chr1", "chr2", "chrM"];
    for (i, c) in contigs.iter().enumerate() {
        writeln!(o, "##contig=<ID={c},length={}>", 1_000_000 * (i + 1)).unwrap();
    }
    if defined {
        writeln!(o, "##contig=<ID=chrUn>").unwrap();
        writeln!(o, "##FILTER=<ID=Undefined1,Description=\"defined after all\">").unwrap();
        writeln!(o, "##INFO=<ID=UNDEF,Number=1,Type=String,Description=\"defined after all\">").unwrap();
        writeln!(o, "##FORMAT=<ID=UF,Number=1,Type=String,Description=\"defined after all\">").unwrap();
    }
    let mut infos = Vec::new();
    for (ty, tn) in [(Ty::Int, "I"), (Ty::Float, "F"), (Ty::Char, "C"), (Ty::Str, "S")] {
        for (k, number) in NUMBERS.iter().enumerate() {
            infos.push(Def { id: format!("{tn}{k}"), ty, number });
        }
    }
    infos.push(Def { id: "FL".into(), ty: Ty::Flag, number: "0" });
    infos.push(Def { id: "FL2".into(), ty: Ty::Flag, number: "0" });
    for d in &infos {
        writeln!(o, "##INFO=<ID={},Number={},Type={},Description=\"{} {}\">", d.id, d.number, ty_name(d.ty), ty_name(d.ty), d.number).unwrap();
    }
    let mut fmts = vec![Def { id: "GT".into(), ty: Ty::Str, number: "1" }];
    for (ty, tn) in [(Ty::Int, "FI"), (Ty::Float, "FF"), (Ty::Str, "FS"), (Ty::Char, "FC")] {
        for (k, number) in NUMBERS.iter().enumerate() {
            if ty == Ty::Char && k > 1 {
                continue;
            }
            fmts.push(Def { id: format!("{tn}{k}"), ty, number });
        }
    }
    for d in &fmts {
        writeln!(o, "##FORMAT=<ID={},Number={},Type={},Description=\"{}\">", d.id, d.number, ty_name(d.ty), d.id).unwrap();
    }
    write!(o, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO").unwrap();
    if n_samples > 0 {
        write!(o, "\tFORMAT").unwrap();
        for s in 0..n_samples {
            write!(o, "\ts{s}").unwrap();
        }
    }
    writeln!(o).unwrap();

    let bases = ["A", "C", "G", "T", "N", "AC", "GTT", "ACGTACGT", "a"];
    let mut pos = 1u64;
    for _ in 0..n_records {
        pos += r.below(1000);
        let chrom = if r.chance(0.03) { "chrUn".to_string() } else { r.pick(&contigs).to_string() };
        let id = match r.below(10) {
            0 => format!("rs{};rs{}", r.below(1000), r.below(1000)),
            1..=3 => format!("rs{}", r.below(100_000)),
            _ => ".".to_string(),
        };
        let reference = r.pick(&bases).to_string();
        let n_alt = r.below(4) as usize;
        let alt = if n_alt == 0 {
            ".".to_string()
        } else {
            (0..n_alt).map(|_| r.pick(&["A", "C", "G", "T", "*", "<DEL>", "ACG", "<INS:ME>"]).to_string()).collect::<Vec<_>>().join(",")
        };
        let qual = match r.below(8) {
            0 => ".".to_string(),
            1 => format!("{}", r.below(100)),
            2 => "30x".to_string(),
            3 => format!("{}e2", r.below(9)),
            _ => format!("{:.2}", (r.below(100_000) as f64) / 100.0),
        };
        let filter = match r.below(10) {
            0 | 1 => ".".to_string(),
            2 => "q10;s50".to_string(),
            3 => "LowQual".to_string(),
            4 => "q10;".to_string(),
            5 => "Undefined1".to_string(),
            _ => "PASS".to_string(),
        };
        // INFO
        let mut fields = Vec::new();
        for d in &infos {
            if !r.chance(0.25) {
                continue;
            }
            match d.ty {
                Ty::Flag if r.chance(0.9) => fields.push(d.id.clone()),
                Ty::Flag => fields.push(format!("{}=1", d.id)),
                _ if r.chance(0.04) => fields.push(d.id.clone()),
                _ => fields.push(format!("{}={}", d.id, values(&mut r, d, n_alt, 2, true))),
            }
        }
        if r.chance(0.05) {
            fields.push(format!("UNDEF={}", r.below(10)));
        }
        if r.chance(0.03) && !fields.is_empty() {
            fields.insert(1.min(fields.len()), String::new());
        }
        let info = if fields.is_empty() { ".".to_string() } else { fields.join(";") };
        write!(o, "{chrom}\t{pos}\t{id}\t{reference}\t{alt}\t{qual}\t{filter}\t{info}").unwrap();
        if n_samples > 0 {
            // FORMAT keys: GT first most of the time, a random subset of the rest
            let mut keys: Vec<usize> = (1..fmts.len()).filter(|_| r.chance(0.3)).collect();
            for i in (1..keys.len()).rev() {
                let j = r.below(i as u64 + 1) as usize;
                keys.swap(i, j);
            }
            let has_gt = r.chance(0.9);
            if has_gt {
                if r.chance(0.85) || keys.is_empty() {
                    keys.insert(0, 0);
                } else {
                    let at = r.below(keys.len() as u64 + 1) as usize;
                    keys.insert(at, 0);
                }
            }
            if keys.is_empty() {
                keys.push(1);
            }
            if r.chance(0.03) {
                keys.push(UNDEF_FMT);
            }
            let names: Vec<&str> = keys.iter().map(|&k| if k == UNDEF_FMT { "UF" } else { fmts[k].id.as_str() }).collect();
            write!(o, "\t{}", names.join(":")).unwrap();
            let gt_at = keys.iter().position(|&k| k == 0);
            for _ in 0..n_samples {
                let ploidy = *r.pick(&[1usize, 2, 2, 2, 2, 3]);
                let mut vals = Vec::new();
                for &k in &keys {
                    if k == UNDEF_FMT {
                        vals.push(str_value(&mut r, false).replace(',', ""));
                        continue;
                    }
                    let d = &fmts[k];
                    if k == 0 {
                        let mut g = String::new();
                        if v44 && r.chance(0.1) {
                            g.push(*r.pick(&['/', '|']));
                        }
                        for a in 0..ploidy {
                            if a > 0 {
                                g.push(*r.pick(&['/', '|']));
                            }
                            if r.chance(0.1) {
                                g.push('.');
                            } else {
                                g.push_str(&r.below(n_alt as u64 + 1).to_string());
                            }
                        }
                        vals.push(g);
                        continue;
                    }
                    let mut v = match d.ty {
                        Ty::Int if r.chance(0.05) => String::new(),
                        _ => values(&mut r, d, n_alt, ploidy, false),
                    };
                    if d.ty == Ty::Str {
                        v = v.replace(':', "");
                    }
                    vals.push(v);
                }
                // stop the column early (never before GT), or write just "."
                let keep_min = gt_at.map_or(1, |g| g + 1);
                if vals.len() > keep_min && r.chance(0.1) {
                    let keep = keep_min + r.below((vals.len() - keep_min) as u64) as usize;
                    vals.truncate(keep);
                }
                if gt_at.is_none() && r.chance(0.03) {
                    vals = vec![".".to_string()];
                }
                write!(o, "\t{}", vals.join(":")).unwrap();
            }
        }
        writeln!(o).unwrap();
    }
    std::io::stdout().write_all(&out).unwrap();
}

const UNDEF_FMT: usize = usize::MAX;
