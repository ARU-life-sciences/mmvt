//! A seeded random VCF and random regions, for comparing `mmvt view -r/-R`
//! with bcftools 1.25 (`dev/region/fuzz_diff.sh`).
//!
//! ```text
//! region_gen --seed N --out DIR [--records N] [--lists N]
//! ```
//!
//! Writes `DIR/in.vcf` (sorted; SNPs, MNPs, indels, deletions up to
//! 3 kb, `<DEL>`/`<DUP>`/`<INV>`/`<CNV>` with INFO/END and SVLEN of
//! either sign, `.` and END before POS, gVCF `<*>` with FORMAT/LEN, `*`,
//! breakends, ALT `.`, POS 0, stacks of records at one POS, records
//! clustered and spread out, a sequence named with a colon), and, from
//! one seed in four, a sequence longer than 2^29 that only a CSI index
//! can hold (`DIR/big` is then written). `DIR/regions.txt` has one `-r`
//! list per line (sequences missing from the file, boundaries at POS and
//! at record ends, open ends, whole sequences, backwards and repeated
//! regions, `k` suffixes, braces, some lists htslib refuses). `DIR/R.tsv`
//! (CHR BEG END), `DIR/R.bed` (0-based), `DIR/R2.tsv` (CHR POS) are
//! regions files in random order, `DIR/Rs.tsv` and `DIR/Rs.bed` the same
//! sorted (for tabix).

use anyhow::{Context, Result, bail};
use std::fmt::Write as _;
use std::path::PathBuf;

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
    fn range(&mut self, lo: i64, hi: i64) -> i64 {
        lo + self.below((hi - lo + 1) as u64) as i64
    }
    fn chance(&mut self, p: f64) -> bool {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64 <= p
    }
    fn pick<'a, T>(&mut self, v: &'a [T]) -> &'a T {
        &v[self.below(v.len() as u64) as usize]
    }
    fn base(&mut self) -> char {
        *self.pick(&['A', 'C', 'G', 'T'])
    }
    fn bases(&mut self, n: usize) -> String {
        (0..n).map(|_| self.base()).collect()
    }
}

struct Contig {
    name: String,
    len: i64,
}

/// A record written: where it is and how far it reaches (by END, SVLEN
/// or REF), for picking region boundaries.
struct Placed {
    contig: usize,
    pos: i64,
    reach: i64,
}

fn main() -> Result<()> {
    let mut seed = 1u64;
    let mut out = PathBuf::from(".");
    let mut records = 3000usize;
    let mut lists = 40usize;
    let mut args = std::env::args().skip(1);
    while let Some(a) = args.next() {
        match a.as_str() {
            "--seed" => seed = args.next().context("--seed N")?.parse()?,
            "--out" => out = args.next().context("--out DIR")?.into(),
            "--records" => records = args.next().context("--records N")?.parse()?,
            "--lists" => lists = args.next().context("--lists N")?.parse()?,
            _ => bail!("usage: region_gen --seed N --out DIR [--records N] [--lists N]"),
        }
    }
    let mut r = Rng(seed.wrapping_mul(0x9e37_79b9_7f4a_7c15) | 1);
    for _ in 0..4 {
        r.next();
    }
    let big = r.chance(0.25);
    let samples = if r.chance(0.5) { r.range(1, 3) as usize } else { 0 };
    let mut contigs = vec![
        Contig { name: "chr1".into(), len: r.range(200_000, 5_000_000) },
        Contig { name: "chr2".into(), len: r.range(1_000, 300_000) },
        Contig { name: "chrM".into(), len: 16_569 },
        Contig { name: "HLA:1".into(), len: r.range(1_000, 50_000) },
        Contig { name: "chr10".into(), len: r.range(10_000, 2_000_000) },
    ];
    if big {
        contigs.push(Contig { name: "big".into(), len: r.range(1 << 29, (1 << 31) - 10) });
    }
    // some sequences are in the header but have no records
    let used: Vec<usize> = (0..contigs.len()).filter(|&i| i == 0 || contigs[i].name == "big" || r.chance(0.7)).collect();

    let mut v = String::new();
    v.push_str("##fileformat=VCFv4.3\n");
    for c in &contigs {
        writeln!(v, "##contig=<ID={},length={}>", c.name, c.len)?;
    }
    v.push_str("##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n");
    v.push_str("##INFO=<ID=SVLEN,Number=.,Type=Integer,Description=\"SV length\">\n");
    v.push_str("##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n");
    v.push_str("##ALT=<ID=DEL,Description=\"Deletion\">\n");
    v.push_str("##ALT=<ID=*,Description=\"Any other allele\">\n");
    v.push_str("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n");
    v.push_str("##FORMAT=<ID=LEN,Number=1,Type=Integer,Description=\"Block length\">\n");
    v.push_str("##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n");
    v.push_str("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO");
    if samples > 0 {
        v.push_str("\tFORMAT");
        for s in 0..samples {
            write!(v, "\ts{s}")?;
        }
    }
    v.push('\n');

    let mut placed: Vec<Placed> = Vec::new();
    let per = records / used.len();
    for &ci in &used {
        let c = &contigs[ci];
        let n = if c.name == "big" { per / 2 } else { per };
        // the big sequence's records sit mostly past 2^29
        let mut pos: i64 = if c.name == "big" && r.chance(0.7) { r.range((1 << 29) - 50_000, 1 << 29) } else { r.range(0, 50) };
        if r.chance(0.05) {
            pos = 0;
        }
        let spread = (c.len / n.max(1) as i64).max(2);
        for _ in 0..n {
            if pos > c.len + 5_000 {
                break;
            }
            let (line, reach) = record(&mut r, &c.name, pos, samples);
            v.push_str(&line);
            placed.push(Placed { contig: ci, pos, reach });
            // the next POS: the same, close by, or a jump
            let step = match r.below(10) {
                0 => 0,
                1..=4 => r.range(1, 5),
                5..=7 => r.range(1, spread),
                8 => r.range(1, 2 * spread),
                _ => r.range(1, 20 * spread).min(3_000_000),
            };
            pos = pos.max(1) + step;
        }
    }
    std::fs::create_dir_all(&out)?;
    std::fs::write(out.join("in.vcf"), v)?;
    if big {
        std::fs::write(out.join("big"), "")?;
    } else {
        let _ = std::fs::remove_file(out.join("big"));
    }

    let names: Vec<&str> = contigs.iter().map(|c| c.name.as_str()).collect();
    let mut rl = String::new();
    for _ in 0..lists {
        let k = *r.pick(&[1, 1, 1, 2, 2, 3, 4, 6, 10]);
        let regs: Vec<String> = (0..k).map(|_| region(&mut r, &names, &contigs, &placed)).collect();
        writeln!(rl, "{}", regs.join(","))?;
    }
    std::fs::write(out.join("regions.txt"), rl)?;

    // regions files: (contig, beg, end) 1-based inclusive
    let mut fr: Vec<(usize, i64, i64)> = Vec::new();
    for _ in 0..r.range(1, 30) {
        let p = r.pick(&placed);
        let (b, e) = interval(&mut r, p);
        let c = if r.chance(0.05) { r.below(contigs.len() as u64) as usize } else { p.contig };
        fr.push((c, b.max(1), e.max(b.max(1))));
    }
    let line3 = |(c, b, e): &(usize, i64, i64), bed: bool| format!("{}\t{}\t{}\n", names[*c], if bed { b - 1 } else { *b }, e);
    let mut tsv = String::new();
    let mut bed = String::new();
    let mut two = String::new();
    if r.chance(0.3) {
        tsv.push_str("# a comment\n");
        two.push_str("#CHROM\tPOS\n");
    }
    for x in &fr {
        tsv.push_str(&line3(x, false));
        bed.push_str(&line3(x, true));
        writeln!(two, "{}\t{}", names[x.0], x.1)?;
    }
    std::fs::write(out.join("R.tsv"), &tsv)?;
    std::fs::write(out.join("R.bed"), &bed)?;
    std::fs::write(out.join("R2.tsv"), &two)?;
    // sorted by the sequences' order in the header, then position, for tabix
    fr.sort();
    let mut tsv = String::new();
    let mut bed = String::new();
    for x in &fr {
        tsv.push_str(&line3(x, false));
        bed.push_str(&line3(x, true));
    }
    std::fs::write(out.join("Rs.tsv"), &tsv)?;
    std::fs::write(out.join("Rs.bed"), &bed)?;
    Ok(())
}

/// One record at `pos`, and how far it reaches.
fn record(r: &mut Rng, chrom: &str, pos: i64, samples: usize) -> (String, i64) {
    let mut info = String::new();
    let mut gvcf_len: Option<i64> = None;
    let (refa, alt, reach): (String, String, i64) = match r.below(20) {
        0..=5 => {
            let a = r.base();
            (a.to_string(), r.base().to_string(), pos)
        }
        6 => {
            let n = r.range(2, 6) as usize;
            let m = r.range(1, 6) as usize;
            (r.bases(n), r.bases(m), pos + n as i64 - 1)
        }
        7 | 8 => {
            let n = if r.chance(0.2) { r.range(50, 3000) } else { r.range(2, 40) } as usize;
            let refa = r.bases(n);
            let alt = refa[..1].to_string();
            (refa, alt, pos + n as i64 - 1)
        }
        9 | 10 => {
            let a = r.base().to_string();
            let m = r.range(1, 10) as usize;
            let alt = format!("{a}{}", r.bases(m));
            let alt = if r.chance(0.3) { format!("{alt},{}", r.base()) } else { alt };
            (a, alt, pos)
        }
        11..=13 => {
            let a = r.base().to_string();
            let sv = *r.pick(&["<DEL>", "<DEL>", "<DUP>", "<INV>", "<CNV>", "<DEL:ME>", "<INS>", "<DUP:TANDEM>"]);
            let l = if r.chance(0.3) { r.range(1, 5) } else { r.range(1, 5000) };
            let alt = match r.below(5) {
                0 => format!("{},{sv}", r.base()),
                1 => format!("{sv},<DEL>"),
                _ => sv.to_string(),
            };
            let n_alt = alt.split(',').count();
            let mut reach = pos;
            match r.below(7) {
                0 => {
                    write!(info, "END={}", pos + l).unwrap();
                    reach = pos + l;
                }
                1 => {
                    let svs: Vec<String> = (0..n_alt).map(|_| format!("{}", if r.chance(0.8) { -l } else { l })).collect();
                    write!(info, "SVLEN={}", svs.join(",")).unwrap();
                    reach = pos + l;
                }
                2 => {
                    write!(info, "END={};SVLEN=-{}", pos + l, r.range(1, 6000)).unwrap();
                    reach = pos + l;
                }
                3 => info.push_str("END=."),
                4 => write!(info, "END={}", (pos - r.range(0, 10)).max(1)).unwrap(),
                5 => {
                    let svs: Vec<&str> = (0..n_alt).map(|i| if i == 0 { "." } else { "-30" }).collect();
                    write!(info, "DP=3;SVLEN={}", svs.join(",")).unwrap();
                    reach = pos + 30;
                }
                _ => write!(info, "SVLEN={};DP=5", -l).unwrap(),
            }
            (a, alt, reach)
        }
        14 | 15 => {
            let a = r.base().to_string();
            let alt = *r.pick(&["<*>", "<NON_REF>", "C,<*>"]);
            let l = r.range(1, 3000);
            let mut reach = pos;
            if r.chance(0.6) {
                write!(info, "END={}", pos + l).unwrap();
                reach = pos + l;
            }
            if samples > 0 && r.chance(0.6) {
                gvcf_len = Some(r.range(1, 3000));
                reach = reach.max(pos + gvcf_len.unwrap());
            }
            (a, alt.to_string(), reach)
        }
        16 => (r.base().to_string(), ".".into(), pos),
        17 => {
            let a = r.base().to_string();
            (a.clone(), format!("{},*", r.base()), pos)
        }
        18 => {
            let a = r.base().to_string();
            (a.clone(), format!("{a}[chr2:{}[", r.range(1, 1000)), pos)
        }
        _ => {
            let n = r.range(1, 4) as usize;
            let m = r.range(1, 4) as usize;
            (r.bases(n), format!("{},{}", r.bases(1), r.bases(m)), pos + n as i64 - 1)
        }
    };
    if info.is_empty() {
        info.push('.');
    }
    let mut line = format!("{chrom}\t{pos}\t.\t{refa}\t{alt}\t.\t.\t{info}");
    if samples > 0 {
        if gvcf_len.is_some() {
            line.push_str("\tGT:LEN");
        } else {
            line.push_str("\tGT:DP");
        }
        for _ in 0..samples {
            match gvcf_len {
                Some(l) => write!(line, "\t0/0:{}", r.range(1, l)).unwrap(),
                None => write!(line, "\t0/1:{}", r.below(50)).unwrap(),
            }
        }
    }
    line.push('\n');
    (line, reach.max(pos))
}

/// An interval near a record: at its POS or its end, around them, or
/// spanning it.
fn interval(r: &mut Rng, p: &Placed) -> (i64, i64) {
    let anchor = if r.chance(0.5) { p.pos } else { p.reach };
    let b = anchor + r.range(-3, 3);
    let e = match r.below(6) {
        0 => b,
        1 => b + r.range(0, 3),
        2 => b + r.range(0, 200),
        3 => b + r.range(0, 20_000),
        4 => p.reach + r.range(-2, 2),
        _ => b + r.range(0, 2_000_000),
    };
    (b, e)
}

/// One region of a `-r` list.
fn region(r: &mut Rng, names: &[&str], contigs: &[Contig], placed: &[Placed]) -> String {
    let p = r.pick(placed);
    let mut name = names[p.contig].to_string();
    if r.chance(0.05) {
        name = r.pick(names).to_string();
    }
    if r.chance(0.03) {
        name = "chrUn".into();
    }
    // a name with a colon needs braces for a range
    let braced = if name.contains(':') || r.chance(0.03) { format!("{{{name}}}") } else { name.clone() };
    let (b, e) = interval(r, p);
    match r.below(40) {
        0 | 1 => {
            if name.contains(':') {
                braced
            } else {
                name
            }
        }
        2 => format!("{braced}:{b}-"),
        3 => format!("{braced}:{e}-{b}"),
        4 => format!("{braced}:{}-{}", b.max(1), b.max(1)),
        5 => format!("{braced}:{}", b.max(0)),
        6 if b > 1000 => format!("{braced}:{}k-{}", b / 1000, e),
        7 if b > 1000 => format!("{braced}:{}.{}k", b / 1000, b % 1000 / 100),
        8 => {
            let c = &contigs[p.contig];
            format!("{braced}:{}-{}", c.len - r.range(0, 100), c.len + r.range(0, 1000))
        }
        9 if r.chance(0.2) => {
            let bad = [
                format!("{braced}:"),
                format!("{braced}:x"),
                format!("{braced}:1-2-3"),
                format!("{braced}:-{}", r.range(1, 5)),
                format!("{braced}:{b}-99999999999999"),
                format!("{braced}:0"),
                format!("{{{name}"),
            ];
            r.pick(&bad).clone()
        }
        _ => format!("{braced}:{}-{}", b.max(1), e.max(1)),
    }
}
