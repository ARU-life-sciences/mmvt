//! A seeded random reference and VCF for testing `norm -m`, `-d`, `-a`,
//! `-c s` and `--old-rec-tag` against bcftools (dev/golden/norm_m.sh,
//! dev/golden/norm_a.sh):
//!
//! ```text
//! gen_multi --seed 7 --out DIR [--records 300] [--odd] [--atom] [--undeclared]
//! ```
//!
//! Writes DIR/ref.fa and DIR/raw.vcf: multiallelic records whose ALTs are
//! SNPs, MNPs, indels (often in repeats, so they move when realigned),
//! complex alleles, `*` and symbolic alleles; groups of records at one
//! position (to join, or duplicates to drop); INFO and FORMAT fields of
//! Number A, R, G, 1 and `.` of every type; GT haploid and diploid, phased
//! and not, with missing alleles; 0 to 5 samples. `--odd` adds what makes
//! bcftools stop or warn: Number=A, R and G fields with the wrong number
//! of values, triploid GT, REF that does not match the reference, and
//! INFO/SVLEN declared Number=. (so not split). `--atom` is for `-a`: more
//! MNPs and complex alleles (a substitution next to an indel, several ALTs
//! sharing or overlapping changes), N in alleles, now and then an ALT equal
//! to REF, triploid and tetraploid GT, REF bases that differ from the
//! reference (for `-c s`), and INFO/AD, INFO/QS, FORMAT/QS (summed by
//! bcftools), Number=2 fields. `--undeclared` uses names the header lacks
//! now and then, each first part way through the file
//! (dev/golden/undeclared_ops.sh): INFO `UI0` to `UI2` and `GQ` (a FORMAT
//! tag), FORMAT `UG0` and `UG1`, FILTER `uf0` and `uf1`, and the contig
//! `chrU` (in ref.fa, not in the header). The two combine.

use anyhow::{Context, Result, bail};
use std::fmt::Write as _;
use std::path::PathBuf;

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
    fn chance(&mut self, p: f64) -> bool {
        ((self.next() >> 11) as f64) / ((1u64 << 53) as f64) < p
    }
    fn base(&mut self) -> u8 {
        b"ACGT"[self.below(4)]
    }
}

/// A contig with homopolymers, short tandem repeats and soft-masked
/// stretches.
fn contig(r: &mut Rng, len: usize) -> Vec<u8> {
    let mut s: Vec<u8> = Vec::with_capacity(len + 64);
    while s.len() < len {
        let start = s.len();
        match r.below(6) {
            0 => {
                let b = r.base();
                for _ in 0..2 + r.below(10) {
                    s.push(b);
                }
            }
            1 => {
                let unit: Vec<u8> = (0..1 + r.below(4)).map(|_| r.base()).collect();
                for _ in 0..2 + r.below(6) {
                    s.extend_from_slice(&unit);
                }
            }
            _ => {
                for _ in 0..5 + r.below(30) {
                    s.push(r.base());
                }
            }
        }
        if r.chance(0.15) {
            s[start..].make_ascii_lowercase();
        }
    }
    s.truncate(len);
    s
}

struct Gen {
    r: Rng,
    odd: bool,
    atom: bool,
    nsamples: usize,
    undeclared: bool,
}

/// More fields for `--atom`: those bcftools sums when it atomizes (AD and
/// QS, Number=R) and fixed-length ones.
const INFO_ATOM: &[(&str, &str, &str)] =
    &[("AD", "R", "Integer"), ("QS", "R", "Float"), ("I2", "2", "Integer"), ("S2", "2", "String")];

const FORMAT_ATOM: &[(&str, &str, &str)] = &[("QS", "R", "Integer"), ("F2", "2", "Float"), ("XS", ".", "String")];

/// A field's ID, Number and Type.
type Def = (&'static str, &'static str, &'static str);

/// The INFO and FORMAT fields of the file.
fn defs(atom: bool) -> (Vec<Def>, Vec<Def>) {
    let mut info = INFO.to_vec();
    let mut format = FORMAT.to_vec();
    if atom {
        info.extend_from_slice(INFO_ATOM);
        format.extend_from_slice(FORMAT_ATOM);
    }
    (info, format)
}

const INFO: &[(&str, &str, &str)] = &[
    ("AC", "A", "Integer"),
    ("AN", "1", "Integer"),
    ("DP", "1", "Integer"),
    ("AF", "A", "Float"),
    ("IR", "R", "Integer"),
    ("IG", "G", "Integer"),
    ("FR", "R", "Float"),
    ("SA", "A", "String"),
    ("SR", "R", "String"),
    ("SG", "G", "String"),
    ("S1", "1", "String"),
    ("IV", ".", "Integer"),
    ("FL", "0", "Flag"),
];

const FORMAT: &[(&str, &str, &str)] = &[
    ("AD", "R", "Integer"),
    ("DP", "1", "Integer"),
    ("GQ", "1", "Integer"),
    ("PL", "G", "Integer"),
    ("GL", "G", "Float"),
    ("FA", "A", "Float"),
    ("XA", "A", "String"),
    ("XR", "R", "String"),
    ("XG", "G", "String"),
    ("PS", "1", "Integer"),
];

impl Gen {
    fn int(&mut self, o: &mut String) {
        if self.r.chance(0.08) {
            o.push('.');
        } else {
            let v = self.r.below(60) as i64 - if self.r.chance(0.1) { 30 } else { 0 };
            let _ = write!(o, "{v}");
        }
    }

    fn float(&mut self, o: &mut String) {
        if self.r.chance(0.08) {
            o.push('.');
        } else {
            let v = self.r.below(10_000) as f64 / [1.0, 10.0, 1000.0][self.r.below(3)];
            let _ = write!(o, "{v}");
        }
    }

    fn word(&mut self, o: &mut String) {
        if self.r.chance(0.1) {
            o.push('.');
        } else {
            for _ in 0..1 + self.r.below(4) {
                o.push(b"abcxyz_"[self.r.below(7)] as char);
            }
        }
    }

    fn value(&mut self, ty: &str, o: &mut String) {
        match ty {
            "Integer" => self.int(o),
            "Float" => self.float(o),
            _ => self.word(o),
        }
    }

    /// How many values a field of Number `n` has, for `na` alleles and
    /// `ploidy`; now and then a wrong number under --odd.
    fn count(&mut self, n: &str, na: usize, ploidy: usize) -> usize {
        let c = match n {
            "A" => na - 1,
            "R" => na,
            "G" => {
                if ploidy == 1 {
                    na
                } else {
                    na * (na + 1) / 2
                }
            }
            "." => 1 + self.r.below(3),
            x => x.parse().unwrap_or(1),
        };
        if self.odd && self.r.chance(0.01) && c > 0 { c + 1 } else { c }
    }

    fn vector(&mut self, n: usize, ty: &str, o: &mut String) {
        for i in 0..n.max(1) {
            if i > 0 {
                o.push(',');
            }
            self.value(ty, o);
        }
    }

    fn gt(&mut self, na: usize, ploidy: usize, o: &mut String) {
        let phased = self.r.chance(0.3);
        for k in 0..ploidy {
            if k > 0 {
                o.push(if phased { '|' } else { '/' });
            }
            if self.r.chance(0.08) {
                o.push('.');
            } else {
                let a = if self.r.chance(0.4) { 0 } else { self.r.below(na) };
                let _ = write!(o, "{a}");
            }
        }
    }

    /// INFO, FORMAT and samples for a record with `na` alleles; `sym` if
    /// an ALT is symbolic (END, SVLEN).
    fn fields(&mut self, na: usize, sv: Option<(i64, i64)>, o: &mut String) {
        let mut info = Vec::new();
        if let Some((end, svlen)) = sv {
            if self.r.chance(0.6) {
                info.push(format!("END={end}"));
            }
            if self.r.chance(0.7) {
                let mut v = String::new();
                for i in 0..na - 1 {
                    if i > 0 {
                        v.push(',');
                    }
                    let _ = write!(v, "{svlen}");
                }
                info.push(format!("SVLEN={v}"));
            }
        }
        let (infos, formats) = defs(self.atom);
        for &(id, n, ty) in &infos {
            if !self.r.chance(0.45) {
                continue;
            }
            if ty == "Flag" {
                info.push(id.to_string());
                continue;
            }
            let c = self.count(n, na, 2);
            if c == 0 {
                continue;
            }
            let mut v = String::new();
            self.vector(c, ty, &mut v);
            info.push(format!("{id}={v}"));
        }
        // names the header lacks (values of any text: htslib reads them as
        // Number=1 Strings)
        if self.undeclared && self.r.chance(0.08) {
            let k = self.r.below(4);
            let mut v = String::new();
            match self.r.below(3) {
                0 => self.int(&mut v),
                1 => self.word(&mut v),
                _ => {
                    let c = 1 + self.r.below(3);
                    self.vector(c, "Integer", &mut v);
                }
            }
            info.push(if k == 3 { format!("GQ={v}") } else { format!("UI{k}={v}") });
        }
        // a random order, as callers write
        for i in (1..info.len()).rev() {
            let j = self.r.below(i + 1);
            info.swap(i, j);
        }
        o.push('\t');
        if info.is_empty() {
            o.push('.');
        } else {
            o.push_str(&info.join(";"));
        }
        if self.nsamples == 0 {
            return;
        }
        let mut keys: Vec<&(&str, &str, &str)> = formats.iter().filter(|_| self.r.chance(0.4)).collect();
        for i in (1..keys.len()).rev() {
            let j = self.r.below(i + 1);
            keys.swap(i, j);
        }
        // GT is in every record when there are 1 to 3 samples: bcftools
        // 1.25 corrupts its memory joining a record that has no GT then
        // (BCF-12)
        let gt = self.nsamples < 4 || self.r.chance(0.9);
        o.push('\t');
        let mut names: Vec<&str> = Vec::new();
        if gt {
            names.push("GT");
        }
        names.extend(keys.iter().map(|k| k.0));
        if names.is_empty() {
            names.push("DP");
            keys.push(&FORMAT[1]);
        }
        let ug = if self.undeclared && self.r.chance(0.08) { Some(self.r.below(2)) } else { None };
        let ug_name = ug.map(|k| format!("UG{k}"));
        if let Some(n) = &ug_name {
            names.push(n);
        }
        o.push_str(&names.join(":"));
        for s in 0..self.nsamples {
            o.push('\t');
            let ploidy = if (self.odd || self.atom) && self.r.chance(0.03) {
                3 + usize::from(self.atom && self.r.chance(0.3))
            } else if self.atom && !self.odd && s == 0 {
                // with all samples haploid, -a writes past bcftools' buffer
                // for Number=G fields of a record that gets '*' (BCF-67)
                2
            } else if self.r.chance(0.2) {
                1
            } else {
                2
            };
            let mut parts = Vec::new();
            if gt {
                let mut g = String::new();
                if self.r.chance(0.05) {
                    g.push('.');
                } else {
                    self.gt(na, ploidy, &mut g);
                }
                parts.push(g);
            }
            for &&(_, n, ty) in &keys {
                let mut v = String::new();
                // a Number=G field with one value in every sample makes
                // bcftools 1.25 read past its values when joining (BCF-13),
                // so the first sample has them all; and without --odd, a
                // String one with one value, which stops bcftools (neither
                // haploid nor diploid)
                let keep = n == "G" && (s == 0 || (!self.odd && ty == "String"))
                    // and with --atom, a String one of Number A or R: one
                    // value where -a needs two makes bcftools write past
                    // its buffer (BCF-65), so only --odd has them
                    || (self.atom && !self.odd && ty == "String" && (n == "A" || n == "R"));
                if !keep && self.r.chance(0.05) {
                    v.push('.');
                } else {
                    let c = self.count(n, na, ploidy);
                    self.vector(c, ty, &mut v);
                }
                parts.push(v);
            }
            if ug.is_some() {
                let mut v = String::new();
                if self.r.chance(0.1) {
                    v.push('.');
                } else {
                    self.int(&mut v);
                }
                parts.push(v);
            }
            o.push_str(&parts.join(":"));
        }
    }
}

/// An ALT for `-a`: MNPs with changes spread out, a substitution next to
/// an indel, or bases of an earlier ALT changed again (so atoms overlap).
fn atom_alt_of(r: &mut Rng, refa: &[u8], next: &[u8], alts: &[Vec<u8>]) -> Vec<u8> {
    let other = |r: &mut Rng, c: u8| loop {
        let b = r.base();
        if b != c.to_ascii_uppercase() {
            break b;
        }
    };
    let mut a: Vec<u8> = match r.below(6) {
        0 | 1 => {
            // an MNP: up to three changes
            let mut a = refa.to_vec();
            for _ in 0..1 + r.below(3) {
                let i = r.below(a.len());
                a[i] = other(r, a[i]);
            }
            a
        }
        2 => {
            // a change, then bases deleted or inserted
            let mut a = refa.to_vec();
            let i = r.below(a.len());
            a[i] = other(r, a[i]);
            if a.len() > 1 && r.chance(0.5) {
                let k = 1 + r.below(a.len() - 1);
                a.drain(a.len() - k..);
            } else {
                let n = 1 + r.below(3);
                a.extend(next.iter().take(n).map(|c| c.to_ascii_uppercase()));
            }
            a
        }
        3 if !alts.is_empty() => {
            // an earlier ALT changed in one more place
            let mut a = alts[r.below(alts.len())].clone();
            if a.first() == Some(&b'<') || a.as_slice() == b"*" || a.as_slice() == b"." {
                a = refa.to_vec();
            }
            let i = r.below(a.len());
            a[i] = other(r, a[i]);
            a
        }
        _ => alt_of(r, refa, next),
    };
    if r.chance(0.03) {
        let i = r.below(a.len());
        a[i] = b'N';
    }
    a
}

/// An ALT made from `refa` (the REF, read from the reference): a SNP or
/// MNP, a deletion or insertion after the first base, or a complex change.
fn alt_of(r: &mut Rng, refa: &[u8], next: &[u8]) -> Vec<u8> {
    let up = |c: u8| c.to_ascii_uppercase();
    let other = |r: &mut Rng, c: u8| loop {
        let b = r.base();
        if b != up(c) {
            break b;
        }
    };
    let mut a: Vec<u8>;
    match r.below(7) {
        0 | 1 => {
            // substitution at one or more places
            a = refa.to_vec();
            let i = r.below(a.len());
            a[i] = other(r, a[i]);
            if a.len() > 1 && r.chance(0.3) {
                let j = r.below(a.len());
                a[j] = other(r, a[j]);
            }
        }
        2 | 3 if refa.len() > 1 => {
            // deletion after the anchor
            let k = 1 + r.below(refa.len() - 1);
            a = vec![refa[0]];
            a.extend_from_slice(&refa[1 + k.min(refa.len() - 1)..]);
            if a == refa {
                a.truncate(1);
            }
        }
        4 | 5 => {
            // insertion after the anchor: a copy of what follows (a repeat)
            // or random bases
            a = vec![refa[0]];
            let n = 1 + r.below(4);
            if r.chance(0.6) && !next.is_empty() {
                a.extend(next.iter().take(n).map(|&c| up(c)));
            } else {
                a.extend((0..n).map(|_| r.base()));
            }
            a.extend_from_slice(&refa[1..]);
        }
        _ => {
            let n = 1 + r.below(4);
            a = (0..n).map(|_| r.base()).collect();
        }
    }
    if r.chance(0.2) {
        a.make_ascii_lowercase();
    }
    a
}

fn main() -> Result<()> {
    let mut seed = 1u64;
    let mut out = PathBuf::from(".");
    let mut records = 300usize;
    let mut odd = false;
    let mut atom = false;
    let mut undeclared = false;
    let mut args = std::env::args().skip(1);
    while let Some(a) = args.next() {
        match a.as_str() {
            "--seed" => seed = args.next().context("--seed N")?.parse()?,
            "--out" => out = args.next().context("--out DIR")?.into(),
            "--records" => records = args.next().context("--records N")?.parse()?,
            "--odd" => odd = true,
            "--atom" => atom = true,
            "--undeclared" => undeclared = true,
            _ => bail!("usage: gen_multi --seed N --out DIR [--records N] [--odd] [--atom] [--undeclared]"),
        }
    }
    std::fs::create_dir_all(&out)?;
    let mut r = Rng(seed.wrapping_mul(0x9e37_79b9_7f4a_7c15) | 1);
    for _ in 0..4 {
        r.next();
    }
    // chrU, last, is not in the header
    let names: &[&str] = if undeclared { &["chr1", "chr2", "chrU"] } else { &["chr1", "chr2"] };
    let mut seqs: Vec<Vec<u8>> = Vec::new();
    for _ in names {
        let len = 3000 + r.below(6000);
        seqs.push(contig(&mut r, len));
    }
    let mut fa = String::new();
    for (n, s) in names.iter().zip(&seqs) {
        let _ = writeln!(fa, ">{n}");
        for l in s.chunks(60) {
            fa.push_str(std::str::from_utf8(l)?);
            fa.push('\n');
        }
    }
    std::fs::write(out.join("ref.fa"), fa)?;

    let nsamples = [0, 1, 2, 3, 5][(seed % 5) as usize];
    let mut g = Gen { r, odd, atom, nsamples, undeclared };
    let (infos, formats) = defs(atom);
    let svlen_number = if odd && seed.is_multiple_of(3) { "." } else { "A" };
    let mut v = String::new();
    v.push_str("##fileformat=VCFv4.2\n");
    for &(id, n, ty) in &infos {
        let _ = writeln!(v, "##INFO=<ID={id},Number={n},Type={ty},Description=\"test\">");
    }
    let _ = writeln!(v, "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">");
    let _ = writeln!(v, "##INFO=<ID=SVLEN,Number={svlen_number},Type=Integer,Description=\"SV length\">");
    v.push_str("##FILTER=<ID=q10,Description=\"low\">\n##FILTER=<ID=s50,Description=\"few\">\n");
    v.push_str("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n");
    for &(id, n, ty) in &formats {
        let _ = writeln!(v, "##FORMAT=<ID={id},Number={n},Type={ty},Description=\"test\">");
    }
    for (n, s) in names.iter().zip(&seqs).filter(|(n, _)| **n != "chrU") {
        let _ = writeln!(v, "##contig=<ID={n},length={}>", s.len());
    }
    v.push_str("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO");
    if nsamples > 0 {
        v.push_str("\tFORMAT");
        for i in 0..nsamples {
            let _ = write!(v, "\ts{i}");
        }
    }
    v.push('\n');

    let per_contig = records.div_ceil(names.len());
    let mut id = 0;
    for (ci, s) in seqs.iter().enumerate() {
        let mut p = 1 + g.r.below(20);
        let mut written = 0;
        while written < per_contig && p + 40 < s.len() {
            // records at this position: one, or a group (to join, or duplicates)
            let group = if g.r.chance(0.3) { 2 + g.r.below(3) } else { 1 };
            let mut prev: Vec<(Vec<u8>, Vec<Vec<u8>>)> = Vec::new();
            for _ in 0..group {
                let reflen = 1 + if g.r.chance(if atom { 0.25 } else { 0.5 }) { 0 } else { g.r.below(6) };
                let mut refa = s[p..p + reflen].to_vec();
                if g.r.chance(0.5) {
                    refa.make_ascii_uppercase();
                }
                if odd && group == 1 && g.r.chance(0.02) {
                    refa[0] = g.r.base();
                }
                // REF bases that differ from the reference or are N (for -c s)
                if atom && group == 1 && g.r.chance(0.04) {
                    let i = g.r.below(refa.len());
                    refa[i] = if g.r.chance(0.3) { b'N' } else { g.r.base() };
                }
                let next = &s[p + reflen..p + reflen + 8];
                let mut alts: Vec<Vec<u8>> = Vec::new();
                let mut sv = None;
                if !prev.is_empty() && g.r.chance(0.3) {
                    // a duplicate of an earlier record here, maybe in another case
                    let (pr, pa) = prev[g.r.below(prev.len())].clone();
                    refa = pr;
                    alts = pa;
                    if g.r.chance(0.3) {
                        for a in alts.iter_mut() {
                            if a[0] != b'<' {
                                a.make_ascii_lowercase();
                            }
                        }
                    }
                } else if g.r.chance(0.04) {
                    alts.push(b".".to_vec());
                } else {
                    let nalt = if g.r.chance(0.45) { 1 } else { 2 + g.r.below(3) };
                    for _ in 0..nalt {
                        let a = if g.r.chance(0.04) && nalt > 1 {
                            b"*".to_vec()
                        } else if g.r.chance(0.04) {
                            let len = 5 + g.r.below(30) as i64;
                            sv = Some((p as i64 + len, -len));
                            g.r_pick(&[&b"<DEL>"[..], b"<DUP>", b"<INS>", b"<*>"]).to_vec()
                        } else if atom {
                            atom_alt_of(&mut g.r, &refa, next, &alts)
                        } else {
                            alt_of(&mut g.r, &refa, next)
                        };
                        // an ALT equal to REF now and then under --atom
                        let dup_ok = atom && g.r.chance(0.02);
                        if dup_ok || (!a.eq_ignore_ascii_case(&refa) && !alts.iter().any(|x| x.eq_ignore_ascii_case(&a))) {
                            alts.push(a);
                        }
                    }
                    if alts.is_empty() {
                        let mut a = refa.clone();
                        a[0] = if a[0].eq_ignore_ascii_case(&b'A') { b'C' } else { b'A' };
                        alts.push(a);
                    }
                }
                let na = 1 + alts.iter().filter(|a| a.as_slice() != b".").count();
                id += 1;
                let ids = match g.r.below(6) {
                    0 => format!("rs{id}"),
                    1 => format!("rs{id};x{}", id % 7),
                    _ => ".".to_string(),
                };
                let mut line = String::new();
                let alt_text: Vec<&str> = alts.iter().map(|a| std::str::from_utf8(a).unwrap_or("N")).collect();
                let _ = write!(line, "{}\t{}\t{ids}\t{}\t{}\t", names[ci], p + 1, std::str::from_utf8(&refa)?, alt_text.join(","));
                if g.r.chance(0.2) {
                    line.push('.');
                } else {
                    g.float(&mut line);
                }
                line.push('\t');
                if undeclared && g.r.chance(0.05) {
                    line.push_str(["uf0", "q10;uf1", "uf1;PASS"][g.r.below(3)]);
                } else {
                    line.push_str(["PASS", ".", "q10", "s50", "q10;s50", "PASS"][g.r.below(6)]);
                }
                g.fields(na, sv, &mut line);
                v.push_str(&line);
                v.push('\n');
                prev.push((refa, alts));
                written += 1;
            }
            p += 1 + g.r.below(25);
        }
    }
    std::fs::write(out.join("raw.vcf"), v)?;
    Ok(())
}

impl Gen {
    fn r_pick<'a>(&mut self, xs: &[&'a [u8]]) -> &'a [u8] {
        xs[self.r.below(xs.len())]
    }
}
