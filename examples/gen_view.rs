//! A seeded random VCF and random `view` option sets, for the view
//! harness (dev/golden/view.sh):
//!
//! ```text
//! gen_view --seed 7 --out DIR [--records 300] [--samples N] [--opts 30]
//! ```
//!
//! Writes DIR/in.vcf (samples with GT of ploidy 1 to 3, phased or not,
//! missing; INFO and FORMAT fields of Number 1, A, R, G and `.`, of every
//! type, short and missing; AC/AN right, wrong or absent; SNPs, MNPs,
//! indels, `*`, `<*>`, `<NON_REF>`, `<X>`, symbolic and breakend ALTs),
//! DIR/opts.txt (one set of bcftools view options a line) and the sample
//! files those options name (DIR/s*.txt). Options bcftools reads past the
//! samples kept with (`-g` or `-A` after `-s`, docs/divergences.md) are
//! not combined.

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
    ("GI", "G", "Integer"),
    ("SA", "A", "String"),
    ("SR", "R", "String"),
    ("GS", "G", "String"),
    ("FL", "0", "Flag"),
    ("FI", "1", "Float"),
    ("RF", "R", "Float"),
    ("CIPOS", ".", "Integer"),
    ("MEINFO", ".", "String"),
    ("XS", ".", "String"),
];

/// FORMAT fields after GT: ID, Number, Type.
const FORMAT: &[(&str, &str, &str)] = &[
    ("AD", "R", "Integer"),
    ("PL", "G", "Integer"),
    ("GQ", "1", "Integer"),
    ("DP", "1", "Integer"),
    ("FA", "A", "Float"),
    ("FS", "A", "String"),
    ("GP", "G", "Float"),
    ("FR", "R", "String"),
    ("PS", "1", "Integer"),
    ("XV", ".", "Integer"),
];

fn int(r: &mut Rng) -> String {
    match r.below(10) {
        0 => r.range(-200, 200).to_string(),
        1 => r.range(-40000, 40000).to_string(),
        2 => r.range(-3_000_000, 3_000_000).to_string(),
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
        _ => {
            let w = ["x", "ab", "Q", "long_word", "z9"];
            r.pick(&w).to_string()
        }
    }
}

/// The number of values for Number `n` with `na` alleles (sometimes
/// fewer, sometimes the haploid count for G).
fn count(r: &mut Rng, n: &str, na: usize, name: &str, odd: bool) -> usize {
    let base = match n {
        "1" => 1,
        "A" => na - 1,
        "R" => na,
        "G" => {
            if r.chance(0.15) {
                na
            } else {
                na * (na + 1) / 2
            }
        }
        _ => match name {
            "CIPOS" => 2 * (na - 1).max(1),
            "MEINFO" => 4 * (na - 1).max(1),
            _ => r.range(1, 4) as usize,
        },
    };
    if odd && base > 1 && r.chance(0.02) { r.range(1, base as i64 - 1) as usize } else { base.max(1) }
}

fn list(r: &mut Rng, n: usize, ty: &str) -> String {
    if r.chance(0.05) {
        return ".".into();
    }
    (0..n).map(|_| value(r, ty)).collect::<Vec<_>>().join(",")
}

fn alleles(r: &mut Rng, chroms: &[&str]) -> (String, Vec<String>) {
    let rl = if r.chance(0.6) { 1 } else { r.range(2, 6) as usize };
    let mut refa = r.bases(rl);
    if r.chance(0.05) {
        refa = refa.to_lowercase();
    }
    let nalt = match r.below(20) {
        0 => 0,
        1..=10 => 1,
        11..=16 => 2,
        17 | 18 => 3,
        _ => 4,
    };
    let mut alts = Vec::new();
    for _ in 0..nalt {
        let a = match r.below(24) {
            0..=7 => {
                // SNP at the first base, rest kept
                let mut b = r.bases(1);
                while b.as_bytes()[0] == refa.as_bytes()[0].to_ascii_uppercase() {
                    b = r.bases(1);
                }
                format!("{b}{}", &refa[1..])
            }
            8 | 9 => r.bases(rl),
            10..=12 => {
                let n = r.range(1, 4) as usize;
                format!("{}{}", refa, r.bases(n))
            }
            13 | 14 if rl > 1 => refa[..r.range(1, rl as i64 - 1) as usize].to_string(),
            13 | 14 => format!("{}{}", refa, r.bases(2)),
            15 => {
                let n = r.range(1, 5) as usize;
                r.bases(n)
            }
            16 => "*".into(),
            17 => "<*>".into(),
            18 => "<NON_REF>".into(),
            19 => "<X>".into(),
            20 => r.pick(&["<DEL>", "<INS>", "<DUP>", "X"]).to_string(),
            21 => format!("{}[{}:{}[", r.bases(1), r.pick(chroms), r.range(1, 900)),
            22 => format!("]{}:{}]{}", r.pick(chroms), r.range(1, 900), r.bases(1)),
            _ => r.pick(&[".A", "A.", "a", "acg"]).to_string(),
        };
        alts.push(a);
    }
    (refa, alts)
}

fn gt(r: &mut Rng, na: usize, ploidy: usize, v44: bool) -> String {
    if r.chance(0.05) {
        return ".".into();
    }
    let mut s = String::new();
    for i in 0..ploidy {
        if i > 0 {
            s.push(if r.chance(0.3) { '|' } else { '/' });
        } else if v44 && r.chance(0.03) {
            // a phased first allele: VCF 4.4 only
            s.push('|');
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

/// A `-t` list or a `-T` file (written to DIR) of random targets.
fn targets(r: &mut Rng, out: &std::path::Path, k: usize, chroms: &[&str], span: i64) -> Result<String> {
    let ex = if r.chance(0.25) { "^" } else { "" };
    let n = r.range(1, 6);
    let mut regs = Vec::new();
    for _ in 0..n {
        let c = *r.pick(chroms);
        let a = r.range(1, span);
        let b = a + r.range(-5, span / 4);
        regs.push((c, a, b));
    }
    if r.chance(0.5) {
        let items: Vec<String> = regs
            .iter()
            .map(|&(c, a, b)| match r.below(8) {
                0 => c.to_string(),
                1 => format!("{c}:{a}"),
                2 => format!("{c}:{a}-"),
                3 => format!("{{{c}}}:{a}-{b}"),
                4 => format!("{c}:{}k-{b}", a / 1000),
                _ => format!("{c}:{a}-{b}"),
            })
            .collect();
        return Ok(format!("-t {ex}{}", items.join(",")));
    }
    let bed = r.chance(0.4);
    let three = bed || r.chance(0.6);
    let mut text = String::new();
    if !three && r.chance(0.2) {
        // a comment after a data line is skipped
        regs.sort();
    }
    if three && r.chance(0.3) {
        text.push_str("# targets\n");
    }
    for (i, &(c, a, b)) in regs.iter().enumerate() {
        if three {
            write!(text, "{c}\t{}\t{b}", if bed { a - 1 } else { a })?;
        } else {
            write!(text, "{c}\t{a}")?;
        }
        if r.chance(0.1) {
            text.push_str("\textra");
        }
        text.push_str(if r.chance(0.15) { "\r\n" } else { "\n" });
        if i == 0 && r.chance(0.1) {
            text.push_str("#c\n");
        }
    }
    let f = format!("t{k}.{}", if bed { "bed" } else { "txt" });
    std::fs::write(out.join(&f), text)?;
    Ok(format!("-T {ex}{f}"))
}

fn main() -> Result<()> {
    let mut seed = 1u64;
    let mut out = PathBuf::from(".");
    let mut records = 300u64;
    let mut nsamples: Option<usize> = None;
    let mut nopts = 30;
    let mut args = std::env::args().skip(1);
    while let Some(a) = args.next() {
        match a.as_str() {
            "--seed" => seed = args.next().context("--seed N")?.parse()?,
            "--out" => out = args.next().context("--out DIR")?.into(),
            "--records" => records = args.next().context("--records N")?.parse()?,
            "--samples" => nsamples = Some(args.next().context("--samples N")?.parse()?),
            "--opts" => nopts = args.next().context("--opts N")?.parse()?,
            _ => bail!("usage: gen_view --seed N --out DIR [--records N] [--samples N] [--opts N]"),
        }
    }
    std::fs::create_dir_all(&out)?;
    let mut r = Rng(seed.wrapping_mul(0x2545_f491_4f6c_dd1d) ^ 0x5eed);
    let ns = nsamples.unwrap_or_else(|| match r.below(10) {
        0 => 0,
        1 => 1,
        _ => r.range(2, 12) as usize,
    });
    let names: Vec<String> = (0..ns).map(|i| format!("S{i}{}", if r.chance(0.1) { "_x" } else { "" })).collect();
    let chroms = ["chr1", "chr2", "chrM"];
    let has_gt = r.chance(0.9);
    // odd files: short vectors, AC and AN that disagree with GT (bcftools
    // stops on some of them, so most files are kept clean)
    let odd = r.chance(0.3);
    // AC/AN: usual definitions, absent, or odd ones
    let acan = r.below(10);
    let mut h = String::new();
    let ver = r.pick(&["VCFv4.1", "VCFv4.2", "VCFv4.2", "VCFv4.3", "VCFv4.4"]);
    writeln!(h, "##fileformat={ver}")?;
    let v44 = *ver == "VCFv4.4";
    for c in &chroms {
        writeln!(h, "##contig=<ID={c},length=100000>")?;
    }
    writeln!(h, "##FILTER=<ID=q10,Description=\"Quality below 10\">")?;
    writeln!(h, "##FILTER=<ID=s50,Description=\"Fewer than 50% of samples\">")?;
    writeln!(h, "##ALT=<ID=DEL,Description=\"Deletion\">")?;
    for (id, n, t) in INFO {
        writeln!(h, "##INFO=<ID={id},Number={n},Type={t},Description=\"{id}\">")?;
    }
    writeln!(h, "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">")?;
    writeln!(h, "##INFO=<ID=SVLEN,Number=A,Type=Integer,Description=\"SV length\">")?;
    match acan {
        0..=5 => {
            writeln!(h, "##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Allele count\">")?;
            writeln!(h, "##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Allele number\">")?;
        }
        6 => writeln!(h, "##INFO=<ID=AC,Number=.,Type=Integer,Description=\"Allele count\">")?,
        7 => writeln!(h, "##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Allele number\">")?,
        _ => {}
    }
    if has_gt {
        writeln!(h, "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">")?;
    }
    for (id, n, t) in FORMAT {
        writeln!(h, "##FORMAT=<ID={id},Number={n},Type={t},Description=\"{id}\">")?;
    }
    write!(h, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO")?;
    if ns > 0 {
        write!(h, "\tFORMAT")?;
        for n in &names {
            write!(h, "\t{n}")?;
        }
    }
    h.push('\n');
    let mut pos: Vec<i64> = vec![0; chroms.len()];
    let mut ci = 0;
    let mut body = String::new();
    let mut ids = 0;
    for _ in 0..records {
        if r.chance(0.01) && ci + 1 < chroms.len() {
            ci += 1;
        }
        if !r.chance(0.04) {
            pos[ci] += r.range(1, 300);
        }
        if r.chance(0.01) {
            pos[ci] = (pos[ci] - r.range(1, 500)).max(1);
        }
        let p = pos[ci].max(1);
        let (refa, alts) = alleles(&mut r, &chroms);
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
        // genotypes first: INFO/AC can be made to agree with them
        let mut fmt_keys: Vec<(&str, &str, &str)> = Vec::new();
        if ns > 0 {
            if has_gt && r.chance(0.92) {
                fmt_keys.push(("GT", "1", "String"));
            }
            for f in FORMAT {
                if r.chance(0.35) {
                    fmt_keys.push(*f);
                }
            }
            if fmt_keys.is_empty() && r.chance(0.7) {
                fmt_keys.push(("GQ", "1", "Integer"));
            }
        }
        let ploidy_mode = r.below(10);
        let mut samples: Vec<String> = Vec::new();
        let mut ac = vec![0i64; na];
        for _ in 0..ns {
            let ploidy = match ploidy_mode {
                0 => 1,
                1 => r.range(1, 3) as usize,
                _ => 2,
            };
            let mut fields: Vec<String> = Vec::new();
            for (k, n, t) in &fmt_keys {
                if *k == "GT" {
                    let g = gt(&mut r, na, ploidy, v44);
                    for a in g.split(['/', '|']) {
                        if let Ok(x) = a.parse::<usize>() {
                            ac[x] += 1;
                        }
                    }
                    fields.push(g);
                } else {
                    let c = count(&mut r, n, na, k, odd);
                    fields.push(list(&mut r, c, t));
                }
            }
            // trailing fields left out now and then
            if fields.len() > 1 && r.chance(0.05) {
                fields.truncate(r.range(1, fields.len() as i64 - 1) as usize);
            }
            samples.push(if fields.is_empty() { ".".into() } else { fields.join(":") });
        }
        let mut info: Vec<String> = Vec::new();
        let mut order: Vec<usize> = (0..INFO.len()).collect();
        for i in (1..order.len()).rev() {
            order.swap(i, r.below(i as u64 + 1) as usize);
        }
        for &i in &order {
            let (id, n, t) = INFO[i];
            if !r.chance(0.3) {
                continue;
            }
            if t == "Flag" {
                info.push(id.to_string());
                continue;
            }
            if n == "A" && na == 1 && !r.chance(0.2) {
                continue;
            }
            let c = count(&mut r, n, na, id, odd);
            info.push(format!("{id}={}", list(&mut r, c.max(1), t)));
        }
        if alts.iter().any(|a| a.starts_with("<DEL") || a == "<*>") && r.chance(0.6) {
            let end = p + r.range(0, 400);
            info.push(format!("END={end}"));
            if alts.iter().any(|a| a == "<DEL>") && r.chance(0.5) {
                info.push(format!("SVLEN={}", (0..na - 1).map(|_| format!("-{}", r.range(1, 300))).collect::<Vec<_>>().join(",")));
            }
        }
        if acan <= 7 {
            let gt_an: i64 = ac.iter().sum();
            let mode = if odd { r.below(10) } else { 3 };
            let ac_s: String = match mode {
                0 => ".".into(),
                1 => (0..(na - 1).max(1)).map(|_| r.range(0, 5).to_string()).collect::<Vec<_>>().join(","),
                2 if na > 2 => ac[1..2].iter().map(|x| x.to_string()).collect::<Vec<_>>().join(","),
                _ => ac[1..].iter().map(|x| x.to_string()).collect::<Vec<_>>().join(","),
            };
            let an_s = match if odd { r.below(12) } else { 2 } {
                0 => ".".into(),
                1 => (gt_an + r.range(-2, 4)).max(0).to_string(),
                _ => gt_an.to_string(),
            };
            let want_ac = acan != 7 && (na > 1 || r.chance(0.2)) && r.chance(0.7);
            let want_an = acan != 6 && r.chance(0.7);
            if want_ac && !ac_s.is_empty() {
                info.push(format!("AC={ac_s}"));
            }
            if want_an {
                info.push(format!("AN={an_s}"));
            }
            if info.len() > 2 && r.chance(0.5) {
                let n = info.len();
                info.swap(n - 1, r.below(n as u64) as usize);
            }
        }
        let info_s = if info.is_empty() { ".".to_string() } else { info.join(";") };
        write!(
            body,
            "{}\t{p}\t{id}\t{refa}\t{}\t{qual}\t{filter}\t{info_s}",
            chroms[ci],
            if alts.is_empty() { ".".to_string() } else { alts.join(",") }
        )?;
        if ns > 0 {
            let keys: Vec<&str> = fmt_keys.iter().map(|k| k.0).collect();
            write!(body, "\t{}", if keys.is_empty() { ".".to_string() } else { keys.join(":") })?;
            for s in &samples {
                write!(body, "\t{}", if keys.is_empty() { "." } else { s })?;
            }
        }
        body.push('\n');
    }
    std::fs::write(out.join("in.vcf"), format!("{h}{body}"))?;

    // option sets
    let mut opts = String::new();
    for k in 0..nopts {
        let mut o: Vec<String> = Vec::new();
        let mut subset = false;
        if ns > 0 && r.chance(0.5) {
            let mut pick: Vec<String> = names.iter().filter(|_| r.chance(0.5)).cloned().collect();
            for i in (1..pick.len()).rev() {
                pick.swap(i, r.below(i as u64 + 1) as usize);
            }
            if r.chance(0.08) {
                pick.push("nosuch".into());
                o.push("--force-samples".into());
            }
            if pick.is_empty() {
                pick.push(names[0].clone());
            }
            let exclude = r.chance(0.25);
            // fewer samples kept than the file has (what -g and -A after
            // -s go wrong on in bcftools)
            let real = pick.iter().filter(|p| *p != "nosuch").count();
            subset = if exclude { real > 0 } else { real < ns };
            if r.chance(0.3) {
                let f = format!("s{k}.txt");
                let mut text = String::new();
                for (i, p) in pick.iter().enumerate() {
                    text.push_str(p);
                    text.push_str(if i % 3 == 1 { "\r\n" } else { "\n" });
                    if i == 0 && r.chance(0.3) {
                        text.push('\n');
                    }
                }
                std::fs::write(out.join(&f), text)?;
                o.push(format!("-S {}{f}", if exclude { "^" } else { "" }));
            } else {
                o.push(format!("-s {}{}", if exclude { "^" } else { "" }, pick.join(",")));
            }
            if r.chance(0.15) {
                o.push("-I".into());
            }
        }
        if r.chance(0.15) {
            o.push("-a".into());
        }
        if !subset && r.chance(0.12) {
            o.push(r.pick(&["-A", "-AA"]).to_string());
        }
        if r.chance(0.08) {
            o.push("-G".into());
        }
        if r.chance(0.25) {
            let all = ["snps", "indels", "mnps", "other", "bnd", "ref", "overlap", "snp", "indel"];
            let n = r.range(1, 3);
            let t: Vec<&str> = (0..n).map(|_| *r.pick(&all)).collect();
            o.push(format!("{} {}", if r.chance(0.6) { "-v" } else { "-V" }, t.join(",")));
        }
        if r.chance(0.15) {
            o.push(format!("-m{}", r.range(1, 4)));
        }
        if r.chance(0.15) {
            o.push(format!("-M {}", r.range(1, 4)));
        }
        let kinds = ["", "", ":nref", ":minor", ":alt1", ":major", ":nonmajor"];
        if r.chance(0.2) {
            let v = if r.chance(0.1) { -1 } else { r.range(0, 6) };
            o.push(format!("-c {v}{}", r.pick(&kinds)));
        }
        if r.chance(0.12) {
            o.push(format!("-C {}{}", r.range(0, 8), r.pick(&kinds)));
        }
        if r.chance(0.15) {
            o.push(format!("-q {}{}", r.pick(&["0.1", "0.25", "0.5", "0", "1e-1", "0.333"]), r.pick(&kinds)));
        }
        if r.chance(0.1) {
            o.push(format!("-Q {}{}", r.pick(&["0.1", "0.5", "0.9", "1"]), r.pick(&kinds)));
        }
        if r.chance(0.06) {
            o.push("-k".into());
        } else if r.chance(0.06) {
            o.push("-n".into());
        }
        if r.chance(0.08) {
            o.push(r.pick(&["-p", "-P"]).to_string());
        }
        if subset && r.chance(0.15) {
            o.push(r.pick(&["-x", "-X"]).to_string());
        }
        if r.chance(0.08) {
            o.push(r.pick(&["-u", "-U"]).to_string());
        }
        if !subset && r.chance(0.12) {
            o.push(format!("-g {}", r.pick(&["hom", "het", "miss", "^hom", "^het", "^miss", "HET"])));
        }
        if r.chance(0.08) {
            o.push(format!("-f {}", r.pick(&["PASS", ".", "q10", "PASS,s50", ".,q10", "nosuch", "DP"])));
        }
        if r.chance(0.2) {
            o.push(targets(&mut r, &out, k, &chroms, pos[0].max(1000))?);
            if r.chance(0.6) {
                o.push(format!("--targets-overlap {}", r.pick(&["0", "1", "2", "pos", "record", "variant", "Variant"])));
            }
        }
        if o.is_empty() {
            o.push("-G".into());
        }
        for i in (1..o.len()).rev() {
            o.swap(i, r.below(i as u64 + 1) as usize);
        }
        opts.push_str(&o.join(" "));
        opts.push('\n');
    }
    std::fs::write(out.join("opts.txt"), opts)?;
    Ok(())
}
