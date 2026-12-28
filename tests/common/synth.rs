//! A seeded random reference and VCF, for the golden harness (dev/golden,
//! through examples/gen_vcf.rs) and tests/golden.rs.
//!
//! Writes DIR/ref.fa (repeats, some longer than 100 bp, homopolymers,
//! soft-masked stretches, N runs, IUPAC codes), DIR/raw.vcf (records as a
//! caller might write them: indels anywhere in repeats, padded and complex
//! alleles, MNPs, multiallelics, <DEL>/<DUP>/<INV>/<CNV> with END and SVLEN
//! (or one of them), a symbolic ALT among several, breakends (single ones
//! too, and next to a sequence ALT), `*`, REF-only records, gVCF `<*>` with
//! FORMAT/LEN, lowercase alleles, records at the contig start; floats of
//! every size in QUAL, INFO and FORMAT), written by mmvt's Writer without a
//! reference, and DIR/norm.vcf, the same records written by the Writer with
//! the reference (normalised). `--bad` adds records bcftools norm -c e
//! refuses: REF mismatches, IUPAC in REF or ALT, ALT equal to REF, records
//! past the contig end; norm.vcf is then written as `-c w` would.

#![allow(dead_code)]

use anyhow::{Context, Result};
use mmvt::{CheckRef, Header, Number, Record, Type, Writer, WriterOpts};
use std::io::Write;
use std::path::Path;
use std::sync::Arc;

struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        // xorshift64*
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545_F491_4F6C_DD1D)
    }
    fn below(&mut self, n: u64) -> u64 {
        self.next() % n.max(1)
    }
    /// a..=b
    fn range(&mut self, a: u64, b: u64) -> u64 {
        a + self.below(b - a + 1)
    }
    fn chance(&mut self, p: f64) -> bool {
        ((self.next() >> 11) as f64 / (1u64 << 53) as f64) < p
    }
    fn base(&mut self) -> u8 {
        b"ACGT"[self.below(4) as usize]
    }
    fn bases(&mut self, n: u64) -> Vec<u8> {
        (0..n).map(|_| self.base()).collect()
    }
    fn pick<'a, T>(&mut self, xs: &'a [T]) -> &'a T {
        &xs[self.below(xs.len() as u64) as usize]
    }
}

fn make_contig(r: &mut Rng, len: usize, long_repeat: bool) -> Vec<u8> {
    let mut s = Vec::with_capacity(len + 64);
    while s.len() < len {
        match r.below(10) {
            0..=3 => {
                let n = r.range(1, 40);
                s.extend(r.bases(n));
            }
            4 | 5 => {
                let b = r.base();
                let n = r.range(2, 25);
                s.extend(std::iter::repeat_n(b, n as usize));
            }
            6 | 7 => {
                // a tandem repeat; now and then one longer than bcftools'
                // first 100 bp block when shifting left
                let long = r.chance(0.08);
                let u = if long { r.range(1, 4) } else { r.range(2, 6) };
                let unit = r.bases(u);
                let copies = if long { r.range(110 / u, 400 / u) } else { r.range(2, 12) };
                for _ in 0..copies {
                    s.extend_from_slice(&unit);
                }
            }
            8 => {
                if r.chance(0.3) {
                    let n = r.range(1, 20);
                    s.extend(std::iter::repeat_n(b'N', n as usize));
                }
            }
            _ => {
                if r.chance(0.3) {
                    s.push(*r.pick(b"RYKMSWBDHV"));
                } else {
                    s.push(r.base());
                }
            }
        }
    }
    s.truncate(len);
    if long_repeat && len > 3000 {
        // a homopolymer longer than the site window
        let at = r.range(500, (len - 2000) as u64) as usize;
        let b = r.base();
        for x in &mut s[at..at + 1200] {
            *x = b;
        }
    }
    // soft-masked stretches
    for _ in 0..len / 400 {
        let a = r.below(len as u64) as usize;
        let l = r.range(5, 200) as usize;
        for x in &mut s[a..(a + l).min(len)] {
            x.make_ascii_lowercase();
        }
    }
    s
}

/// A float to show off the formatting: all sizes, integers, ties.
fn float(r: &mut Rng) -> f32 {
    match r.below(8) {
        0 => r.below(1000) as f32,
        1 => (r.below(100_000) as f32) / 1000.0,
        // with num.rs's unit-test values, so bcftools checks them too
        2 => *r.pick(&[
            0.0, 0.5, 1.0, 0.1, 0.25, 99.99, 1e-5, 1e6, 123456.7, 3.4e38, 1e-30, 0.000123, 9.999999, 12.345678, 0.00001,
            1000000.0, 1234567.0, 3e-7, 1e30, -0.0, 0.0001, 100000.0, 999999.5, 1e-45,
        ]),
        3 => -((r.below(10_000) as f32) / 100.0),
        _ => {
            let m = (r.next() >> 40) as f32 / (1u64 << 24) as f32;
            let e = r.range(0, 24) as i32 - 12;
            m * 10f32.powi(e)
        }
    }
}

/// The reference base at `i`, as a caller writes it: uppercase (mostly),
/// an IUPAC code as its first base, as bcftools reads it (R as A).
fn refbase(c: u8, keep_case: bool) -> u8 {
    let b = match c.to_ascii_uppercase() {
        b'R' | b'W' | b'M' | b'D' | b'H' | b'V' => b'A',
        b'Y' | b'S' | b'B' => b'C',
        b'K' => b'G',
        u => u,
    };
    if keep_case && c.is_ascii_lowercase() { b.to_ascii_lowercase() } else { b }
}

fn refseq(s: &[u8], keep_case: bool) -> Vec<u8> {
    s.iter().map(|&c| refbase(c, keep_case)).collect()
}

/// An allele different from `a`: a deletion, insertion or substitution
/// somewhere in it.
fn mutate(r: &mut Rng, a: &[u8], next: &[u8]) -> Vec<u8> {
    for _ in 0..20 {
        let mut b = a.to_vec();
        match r.below(3) {
            0 if b.len() > 1 => {
                let at = r.range(1, b.len() as u64 - 1) as usize;
                let n = r.range(1, (b.len() - at) as u64) as usize;
                b.drain(at..at + n);
            }
            1 => {
                let at = r.range(1, b.len() as u64) as usize;
                let ins = if r.chance(0.5) && !next.is_empty() {
                    next[..r.range(1, next.len().min(6) as u64) as usize].to_vec()
                } else {
                    let n = r.range(1, 8);
                    r.bases(n)
                };
                b.splice(at..at, ins);
            }
            _ => {
                let at = r.below(b.len() as u64) as usize;
                b[at] = r.base();
            }
        }
        if !b.eq_ignore_ascii_case(a) {
            return b;
        }
    }
    let mut b = a.to_vec();
    b.push(if a[a.len() - 1] == b'A' { b'C' } else { b'A' });
    b
}

struct Keys {
    end: mmvt::InfoKey,
    svlen: mmvt::InfoKey,
    svtype: mmvt::InfoKey,
    imprecise: mmvt::InfoKey,
    mateid: mmvt::InfoKey,
    dp: mmvt::InfoKey,
    af: mmvt::InfoKey,
    xf: mmvt::InfoKey,
    xs: mmvt::InfoKey,
    gt: mmvt::FormatKey,
    fdp: mmvt::FormatKey,
    len: mmvt::FormatKey,
    q10: mmvt::FilterKey,
}

/// Writes OUT/ref.fa, OUT/raw.vcf and OUT/norm.vcf for `seed` (see the
/// module docs).
pub fn generate(seed: u64, out: &Path, records: u64, bad: bool) -> Result<()> {
    let mut r = Rng(seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1);
    for _ in 0..4 {
        r.next();
    }
    std::fs::create_dir_all(out)?;

    // the reference
    let names = ["chr1", "chr2", "scaf_3.1"];
    let ncontigs = r.range(1, 3) as usize;
    let mut contigs = Vec::new();
    let fa = out.join("ref.fa");
    {
        let mut f = std::io::BufWriter::new(std::fs::File::create(&fa)?);
        for name in &names[..ncontigs] {
            let len = r.range(800, 12_000) as usize;
            let s = make_contig(&mut r, len, seed.is_multiple_of(5));
            writeln!(f, ">{name} test contig")?;
            for line in s.chunks(60) {
                f.write_all(line)?;
                f.write_all(b"\n")?;
            }
            contigs.push(s);
        }
    }
    let reference = Arc::new(mmft::Indexed::open_or_build(&fa, 1)?.context("index the reference")?);

    // the header
    let mut h = Header::new();
    h.contigs_from(&reference)?;
    let k = Keys {
        end: h.std_info("END")?,
        svlen: h.std_info("SVLEN")?,
        svtype: h.std_info("SVTYPE")?,
        imprecise: h.std_info("IMPRECISE")?,
        mateid: h.std_info("MATEID")?,
        dp: h.std_info("DP")?,
        af: h.std_info("AF")?,
        xf: h.info("XF", Number::Count(1), Type::Float, "A float, for formatting")?,
        xs: h.info("XS", Number::Any, Type::String, "A string")?,
        gt: h.std_format("GT")?,
        fdp: h.std_format("DP")?,
        len: h.format("LEN", Number::Count(1), Type::Integer, "Length of a reference block")?,
        q10: h.filter("q10", "Quality below 10")?,
    };
    for a in ["DEL", "DUP", "INV", "CNV"] {
        h.std_alt(a)?;
    }
    h.alt("DEL:ME:ALU", "Deletion of an ALU element")?;
    h.alt("*", "Any other allele (gVCF)")?;
    h.sample("s1")?;
    h.sample("s2")?;

    let mut raw = Writer::create(out.join("raw.vcf"), h.clone(), &WriterOpts::default())?;
    let check_ref = if bad { CheckRef::Lenient { warn: true, exclude: false } } else { CheckRef::Exit };
    let nopts = WriterOpts { reference: Some(Arc::clone(&reference)), check_ref, ..WriterOpts::default() };
    let mut normed = Writer::create(out.join("norm.vcf"), h.clone(), &nopts)?;

    let per = (records / ncontigs as u64).max(1);
    let mut rec = Record::new();
    for (ci, s) in contigs.iter().enumerate() {
        let tid = h.contig_id(names[ci]).expect("added");
        let len = s.len();
        let mut p = if r.chance(0.5) { 1 } else { r.range(1, 5) as usize };
        for _ in 0..per {
            if p + 40 >= len {
                break;
            }
            rec.clear();
            if !make_record(&mut r, &k, &mut rec, tid, s, p, bad, &names[..ncontigs])? {
                p += r.range(1, 60) as usize;
                continue;
            }
            raw.write(&rec)?;
            normed.write(&rec).with_context(|| format!("{}:{p}", names[ci]))?;
            p += r.range(0, 60) as usize;
        }
    }
    raw.finish()?;
    normed.finish()?;
    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn make_record(r: &mut Rng, k: &Keys, rec: &mut Record, tid: u32, s: &[u8], p: usize, bad: bool, names: &[&str]) -> Result<bool> {
    let i = p - 1;
    let keep_case = r.chance(0.1);
    let at = |a: usize, b: usize| refseq(&s[a..b], keep_case);
    let mut alts: Vec<Vec<u8>> = Vec::new();
    let mut refa: Vec<u8>;
    let mut end: Option<i32> = None;
    let mut svlen: Option<Option<i32>> = None;
    let mut svtype: Option<&[u8]> = None;
    let mut gvcf = false;
    let mut bnd = false;
    match r.below(100) {
        0..=17 => {
            refa = at(i, i + 1);
            let mut b = r.base();
            while b == refa[0].to_ascii_uppercase() {
                b = r.base();
            }
            alts.push(vec![b]);
        }
        18..=35 => {
            // an insertion, often of the bases that follow (so it moves)
            refa = at(i, i + 1);
            let ins = if r.chance(0.6) {
                let u = r.range(1, 6) as usize;
                refseq(&s[i + 1..i + 1 + u], false)
            } else {
                let n = r.range(1, 10);
                r.bases(n)
            };
            let mut a = refa.clone();
            a.extend(ins);
            alts.push(a);
        }
        36..=53 => {
            let n = r.range(1, 12) as usize;
            refa = at(i, i + 1 + n);
            alts.push(refa[..1].to_vec());
        }
        54..=61 => {
            // padded or complex: a window and a changed copy
            let n = r.range(2, 10) as usize;
            refa = at(i, i + n);
            let next = refseq(&s[i + n..i + n + 6], false);
            alts.push(mutate(r, &refa, &next));
        }
        62..=66 => {
            let n = r.range(2, 5) as usize;
            refa = at(i, i + n);
            let mut a = refa.clone();
            for _ in 0..r.range(1, n as u64) {
                let j = r.below(n as u64) as usize;
                a[j] = r.base();
            }
            if a.eq_ignore_ascii_case(&refa) {
                return Ok(false);
            }
            alts.push(a);
        }
        67..=73 => {
            let n = r.range(1, 6) as usize;
            refa = at(i, i + n);
            let next = refseq(&s[i + n..i + n + 6], false);
            for _ in 0..r.range(2, 3) {
                let a = mutate(r, &refa, &next);
                if !alts.iter().any(|x| x.eq_ignore_ascii_case(&a)) {
                    alts.push(a);
                }
            }
        }
        74..=78 => {
            refa = at(i, i + 1);
            let n = r.range(2, 300).min((s.len() - p - 1) as u64) as i32;
            if r.chance(0.1) {
                // a sequence ALT before it: bcftools 1.25 leaves the record alone
                let mut b = r.base();
                while b == refa[0].to_ascii_uppercase() {
                    b = r.base();
                }
                alts.push(vec![b]);
            }
            alts.push(if r.chance(0.2) { b"<DEL:ME:ALU>".to_vec() } else { b"<DEL>".to_vec() });
            if r.chance(0.15) {
                alts.push(b"<DUP>".to_vec());
            }
            match r.below(4) {
                0 => svlen = Some(Some(-n)),
                1 => end = Some(p as i32 + n),
                _ => {
                    end = Some(p as i32 + n);
                    svlen = Some(Some(-n));
                }
            }
            svtype = Some(b"DEL");
        }
        79..=82 => {
            refa = at(i, i + 1);
            let n = r.range(1, 200).min((s.len() - p - 1) as u64) as i32;
            alts.push(b"<DUP>".to_vec());
            svlen = match r.below(10) {
                0 => Some(None),
                1 => Some(Some(-n)),
                // sized by END alone
                2 => None,
                _ => Some(Some(n)),
            };
            if svlen.is_none() || r.chance(0.5) {
                end = Some(p as i32 + n);
            }
            svtype = Some(b"DUP");
        }
        83 => {
            refa = at(i, i + 1);
            let n = r.range(2, 300).min((s.len() - p - 1) as u64) as i32;
            let t: &[u8] = if r.below(2) == 0 { b"INV" } else { b"CNV" };
            alts.push([&b"<"[..], t, b">"].concat());
            end = Some(p as i32 + n);
            svtype = Some(t);
            if r.chance(0.5) {
                svlen = Some(Some(n));
            }
        }
        84..=86 => {
            refa = at(i, i + 1);
            let b = refa[0];
            let mate = r.pick(names);
            let q = r.range(1, 500);
            let a = match r.below(6) {
                0 => format!("{}]{mate}:{q}]", b as char),
                1 => format!("]{mate}:{q}]{}", b as char),
                2 => format!("{}[{mate}:{q}[", b as char),
                3 => format!("[{mate}:{q}[{}", b as char),
                // single breakends
                4 => format!("{}.", b as char),
                _ => format!(".{}", b as char),
            };
            if r.chance(0.15) {
                // and a sequence ALT: bcftools 1.25 leaves the record alone
                let next = refseq(&s[i + 1..i + 7], false);
                alts.push(mutate(r, &refa, &next));
            }
            alts.push(a.into_bytes());
            svtype = Some(b"BND");
            bnd = true;
        }
        87 => {
            refa = at(i, i + r.range(1, 3) as usize);
            alts.push(mutate(r, &refa, b""));
            alts.push(b"*".to_vec());
        }
        88..=90 => {
            refa = at(i, i + r.range(1, 4) as usize);
            if r.chance(0.3) {
                end = Some(p as i32 + r.range(0, 30) as i32);
            }
        }
        91..=93 => {
            refa = at(i, i + 1);
            if r.chance(0.4) {
                let mut b = r.base();
                while b == refa[0].to_ascii_uppercase() {
                    b = r.base();
                }
                alts.push(vec![b]);
            }
            alts.push(b"<*>".to_vec());
            end = Some(p as i32 + r.range(0, 40) as i32);
            gvcf = true;
        }
        94..=96 => {
            // lowercase alleles
            let n = r.range(1, 6) as usize;
            refa = refseq(&s[i..i + 1 + n], false);
            let mut a = refa[..1].to_vec();
            if r.chance(0.5) {
                std::mem::swap(&mut refa, &mut a);
            }
            if r.chance(0.7) {
                refa.make_ascii_lowercase();
            }
            if r.chance(0.7) {
                a.make_ascii_lowercase();
            }
            alts.push(a);
        }
        _ => {
            // an indel with INFO/END, as some callers write
            let n = r.range(1, 8) as usize;
            refa = at(i, i + 1 + n);
            alts.push(refa[..1].to_vec());
            end = Some((p + n) as i32);
        }
    }
    let mut pos = p;
    if bad && r.chance(0.1) {
        match r.below(7) {
            0 => {
                let j = r.below(refa.len() as u64) as usize;
                refa[j] = if refa[j].eq_ignore_ascii_case(&b'A') { b'C' } else { b'A' };
            }
            1 => refa[0] = b'R',
            2 => alts.push(b"ACGY".to_vec()),
            3 => alts.push(refa.clone()),
            4 => alts = vec![[&refa[..1], b"."].concat()],
            5 => pos = s.len() + r.range(1, 50) as usize,
            _ => {
                pos = s.len() - 1;
                refa = refseq(&s[s.len() - 2..], false);
                refa.extend_from_slice(b"AC");
            }
        }
    }
    let alt_refs: Vec<&[u8]> = alts.iter().map(|a| a.as_slice()).collect();
    rec.set_pos(tid, pos as u64);
    if r.chance(0.2) {
        rec.add_id(format!("v{p}").as_bytes())?;
    }
    rec.set_alleles(&refa, &alt_refs)?;
    rec.set_qual(if r.chance(0.2) { None } else { Some(float(r).abs()) });
    match r.below(3) {
        0 => rec.pass(),
        1 => rec.add_filter(k.q10),
        _ => {}
    }
    if let Some(e) = end {
        rec.info_int(k.end, e);
    }
    if let Some(l) = svlen {
        match l {
            Some(v) => rec.info_int(k.svlen, v),
            None => rec.info_missing(k.svlen),
        }
    }
    if let Some(t) = svtype {
        rec.info_str(k.svtype, t)?;
        if t != b"BND" && r.chance(0.3) {
            rec.info_flag(k.imprecise);
        }
    }
    if bnd {
        rec.info_str(k.mateid, format!("m{p}").as_bytes())?;
    }
    if r.chance(0.7) {
        rec.info_int(k.dp, r.below(500) as i32);
    }
    if !alts.is_empty() && r.chance(0.6) {
        let v: Vec<f32> = alts.iter().map(|_| (r.below(1000) as f32) / 999.0).collect();
        rec.info_floats(k.af, &v);
    }
    if r.chance(0.6) {
        rec.info_float(k.xf, float(r));
    }
    if r.chance(0.2) {
        rec.info_str(k.xs, b"ab_c")?;
    }
    let na = alts.len() as u64;
    if gvcf {
        rec.set_format(&[k.gt, k.fdp, k.len]);
    } else {
        rec.set_format(&[k.gt, k.fdp]);
    }
    for _ in 0..2 {
        let ploidy = if r.chance(0.1) { 1 } else { 2 };
        let gt: Vec<Option<u32>> = (0..ploidy).map(|_| if r.chance(0.1) { None } else { Some(r.below(na + 1) as u32) }).collect();
        rec.gt(&gt, r.chance(0.5));
        if r.chance(0.1) {
            rec.fmt_missing();
        } else {
            rec.fmt_int(r.below(100) as i32);
        }
        if gvcf {
            rec.fmt_int(r.range(1, 60) as i32);
        }
    }
    Ok(true)
}
