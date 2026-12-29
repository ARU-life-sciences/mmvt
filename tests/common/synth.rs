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

/// What [`generate_with`] writes besides the default files.
#[derive(Clone, Copy, Debug, Default)]
pub struct Opts {
    /// `--rich`: many INFO and FORMAT types and numbers, 0 to 40 samples,
    /// VCF text written as a caller might (see [`generate_rich`])
    pub rich: bool,
    /// `--bcf`: also OUT/raw.bcf and OUT/norm.bcf, written by the Writer
    pub bcf: bool,
}

/// Writes OUT/ref.fa, OUT/raw.vcf and OUT/norm.vcf for `seed` (see the
/// module docs).
pub fn generate(seed: u64, out: &Path, records: u64, bad: bool) -> Result<()> {
    generate_with(seed, out, records, bad, Opts::default())
}

/// The reference: up to three contigs, written to OUT/ref.fa.
fn make_reference(r: &mut Rng, seed: u64, out: &Path) -> Result<(Vec<Vec<u8>>, Arc<mmft::Indexed>)> {
    let names = ["chr1", "chr2", "scaf_3.1"];
    let ncontigs = r.range(1, 3) as usize;
    let mut contigs = Vec::new();
    let fa = out.join("ref.fa");
    {
        let mut f = std::io::BufWriter::new(std::fs::File::create(&fa)?);
        for name in &names[..ncontigs] {
            let len = r.range(800, 12_000) as usize;
            let s = make_contig(r, len, seed.is_multiple_of(5));
            writeln!(f, ">{name} test contig")?;
            for line in s.chunks(60) {
                f.write_all(line)?;
                f.write_all(b"\n")?;
            }
            contigs.push(s);
        }
    }
    let reference = Arc::new(mmft::Indexed::open_or_build(&fa, 1)?.context("index the reference")?);
    Ok((contigs, reference))
}

const NAMES: [&str; 3] = ["chr1", "chr2", "scaf_3.1"];

/// The writers of a run: raw and normalised VCF, and BCF copies if asked.
struct Outs {
    raw: Writer,
    normed: Writer,
    bcf: Option<(Writer, Writer)>,
}

impl Outs {
    fn new(out: &Path, h: &Header, reference: &Arc<mmft::Indexed>, bad: bool, bcf: bool) -> Result<Outs> {
        let check_ref = if bad { CheckRef::Lenient { warn: true, exclude: false } } else { CheckRef::Exit };
        let nopts = WriterOpts { reference: Some(Arc::clone(reference)), check_ref, ..WriterOpts::default() };
        let raw = Writer::create(out.join("raw.vcf"), h.clone(), &WriterOpts::default())?;
        let normed = Writer::create(out.join("norm.vcf"), h.clone(), &nopts)?;
        let bcf = if bcf {
            let b = WriterOpts { bcf: Some(true), ..WriterOpts::default() };
            let nb = WriterOpts { bcf: Some(true), ..nopts };
            Some((Writer::create(out.join("raw.bcf"), h.clone(), &b)?, Writer::create(out.join("norm.bcf"), h.clone(), &nb)?))
        } else {
            None
        };
        Ok(Outs { raw, normed, bcf })
    }

    fn write(&mut self, rec: &Record, at: impl Fn() -> String) -> Result<()> {
        self.raw.write(rec)?;
        self.normed.write(rec).with_context(&at)?;
        if let Some((b, nb)) = &mut self.bcf {
            b.write(rec).with_context(&at)?;
            nb.write(rec).with_context(&at)?;
        }
        Ok(())
    }

    fn write_line(&mut self, line: &[u8], at: impl Fn() -> String) -> Result<()> {
        self.raw.write_line(line)?;
        self.normed.write_line(line).with_context(&at)?;
        if let Some((b, nb)) = &mut self.bcf {
            b.write_line(line).with_context(&at)?;
            nb.write_line(line).with_context(&at)?;
        }
        Ok(())
    }

    fn finish(self) -> Result<()> {
        self.raw.finish()?;
        self.normed.finish()?;
        if let Some((b, nb)) = self.bcf {
            b.finish()?;
            nb.finish()?;
        }
        Ok(())
    }
}

/// [`generate`], with the extras in `opts`. Without them it writes exactly
/// what [`generate`] always has.
pub fn generate_with(seed: u64, out: &Path, records: u64, bad: bool, opts: Opts) -> Result<()> {
    if opts.rich {
        return generate_rich(seed, out, records, bad, opts.bcf);
    }
    let mut r = Rng(seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1);
    for _ in 0..4 {
        r.next();
    }
    std::fs::create_dir_all(out)?;
    let (contigs, reference) = make_reference(&mut r, seed, out)?;
    let ncontigs = contigs.len();
    let names = NAMES;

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
    let mut outs = Outs::new(out, &h, &reference, bad, opts.bcf)?;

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
            outs.write(&rec, || format!("{}:{p}", names[ci]))?;
            p += r.range(0, 60) as usize;
        }
    }
    outs.finish()
}

/// INFO fields of the rich mode: ID, Number, Type.
const RICH_INFO: &[(&str, Number, Type)] = &[
    ("I1", Number::Count(1), Type::Integer),
    ("I3", Number::Count(3), Type::Integer),
    ("IA", Number::A, Type::Integer),
    ("IR", Number::R, Type::Integer),
    ("IG", Number::G, Type::Integer),
    ("IV", Number::Any, Type::Integer),
    ("F1", Number::Count(1), Type::Float),
    ("FA", Number::A, Type::Float),
    ("FV", Number::Any, Type::Float),
    ("C1", Number::Count(1), Type::Character),
    ("S1", Number::Count(1), Type::String),
    ("SV", Number::Any, Type::String),
    ("FL", Number::Count(0), Type::Flag),
];

/// FORMAT fields of the rich mode (GT and LEN come first).
const RICH_FORMAT: &[(&str, Number, Type)] = &[
    ("GT", Number::Count(1), Type::String),
    ("LEN", Number::Count(1), Type::Integer),
    ("DP", Number::Count(1), Type::Integer),
    ("AD", Number::R, Type::Integer),
    ("PL", Number::G, Type::Integer),
    ("HQ", Number::Count(2), Type::Integer),
    ("XI", Number::Any, Type::Integer),
    ("GL", Number::G, Type::Float),
    ("XF", Number::Any, Type::Float),
    ("F1", Number::Count(1), Type::Float),
    ("FT", Number::Count(1), Type::String),
    ("XS", Number::Any, Type::String),
    ("XC", Number::Count(1), Type::Character),
];

/// Integers to cross every BCF type boundary (int8's top 8 values are
/// reserved; out-of-range values become missing).
const EDGE_INTS: &[&str] = &[
    "0", "1", "-1", "127", "128", "-120", "-121", "-127", "-128", "-129", "255", "256", "32767", "32768", "-32760",
    "-32761", "-32767", "-32768", "-32769", "65535", "2147483647", "-2147483640", "-2147483641", "-2147483647",
    "-2147483648", "2147483648", "99999999999", "+5", "007", ".",
];

fn rich_int(r: &mut Rng, o: &mut Vec<u8>) {
    match r.below(4) {
        0 => o.extend_from_slice(r.pick(EDGE_INTS).as_bytes()),
        1 => mmvt::num::put_int(o, r.below(300) as i64 - 150),
        2 => mmvt::num::put_int(o, r.below(70_000) as i64 - 35_000),
        _ => mmvt::num::put_int(o, r.below(100) as i64),
    }
}

fn rich_float(r: &mut Rng, o: &mut Vec<u8>) {
    match r.below(12) {
        0 => o.push(b'.'),
        1 => o.extend_from_slice(r.pick(&["1.50", "1e3", "2.5E-3", ".5", "5.", "-0", "0.000", "1.0e+01", "3.14159265358979", "inf", "-inf", "nan", "1e40", "1e-50"]).as_bytes()),
        _ => mmvt::num::put_float(o, float(r)),
    }
}

/// A vector of `n` values, `.` now and then among them.
fn rich_vec(r: &mut Rng, o: &mut Vec<u8>, n: usize, ty: Type) {
    for i in 0..n {
        if i > 0 {
            o.push(b',');
        }
        if r.chance(0.08) {
            o.push(b'.');
            continue;
        }
        match ty {
            Type::Integer => rich_int(r, o),
            Type::Float => rich_float(r, o),
            _ => {
                let l = r.range(1, 6);
                for _ in 0..l {
                    o.push(*r.pick(b"abcXYZ019_"));
                }
            }
        }
    }
}

/// How many values a Number asks for, for a record with `na` alleles and
/// ploidy 2 (and now and then one more or less, as callers get it wrong).
fn count(r: &mut Rng, n: Number, na: usize) -> usize {
    let c = match n {
        Number::Count(c) => c as usize,
        Number::A => na - 1,
        Number::R => na,
        Number::G => na * (na + 1) / 2,
        Number::Any => r.range(1, 4) as usize,
    };
    if r.chance(0.05) { (c + 1).saturating_sub(r.below(3) as usize).max(1) } else { c.max(1) }
}

fn shuffle<T>(r: &mut Rng, v: &mut [T]) {
    for i in (1..v.len()).rev() {
        let j = r.below(i as u64 + 1) as usize;
        v.swap(i, j);
    }
}

/// The rich mode of [`generate_with`]: the same reference and alleles as
/// the default, but VCF text written field by field: integers across the
/// int8/int16/int32 boundaries (and out of range), floats with missing
/// values inside vectors and in other spellings (`1.50`, `1e3`, `.5`,
/// `inf`), Character, String and Flag fields, INFO and FORMAT fields of
/// every Number (1, 3, A, R, G, .) in random order, FORMAT fields in some
/// records only, 0 to 40 samples, haploid to tetraploid GT, phased,
/// unphased and mixed, missing alleles and whole missing GTs, per-sample
/// vectors of different lengths, samples that leave out trailing fields,
/// several FILTERs and missing QUAL. raw.vcf is that text; htslib writes
/// some of it differently (so compare through `bcftools view`).
pub fn generate_rich(seed: u64, out: &Path, records: u64, bad: bool, bcf: bool) -> Result<()> {
    let mut r = Rng(seed.wrapping_mul(0xD1B5_4A32_D192_ED03) | 1);
    for _ in 0..4 {
        r.next();
    }
    std::fs::create_dir_all(out)?;
    let (contigs, reference) = make_reference(&mut r, seed, out)?;
    let ncontigs = contigs.len();
    let names = NAMES;

    let mut h = Header::new();
    h.contigs_from(&reference)?;
    for id in ["END", "SVLEN", "SVTYPE", "IMPRECISE", "MATEID", "DP", "AF"] {
        h.std_info(id)?;
    }
    for (id, n, t) in RICH_INFO {
        h.info(id, *n, *t, "rich")?;
    }
    for (id, n, t) in RICH_FORMAT {
        if *id == "GT" {
            h.std_format("GT")?;
        } else {
            h.format(id, *n, *t, "rich")?;
        }
    }
    for f in ["q10", "s50", "lowDP"] {
        h.filter(f, "a filter")?;
    }
    for a in ["DEL", "DUP", "INV", "CNV"] {
        h.std_alt(a)?;
    }
    h.alt("DEL:ME:ALU", "Deletion of an ALU element")?;
    h.alt("*", "Any other allele (gVCF)")?;
    let nsamples = match seed % 5 {
        0 => 0,
        1 => 1,
        2 => r.range(2, 5),
        3 => r.range(6, 15),
        _ => r.range(20, 40),
    } as usize;
    for i in 0..nsamples {
        h.sample(&format!("S{i}"))?;
    }
    let mut outs = Outs::new(out, &h, &reference, bad, bcf)?;

    let per = (records / ncontigs as u64).max(1);
    let mut line = Vec::with_capacity(4096);
    for (ci, s) in contigs.iter().enumerate() {
        let len = s.len();
        let mut p = if r.chance(0.5) { 1 } else { r.range(1, 5) as usize };
        for _ in 0..per {
            if p + 40 >= len {
                break;
            }
            let Some(a) = make_alleles(&mut r, s, p, bad, &names[..ncontigs]) else {
                p += r.range(1, 60) as usize;
                continue;
            };
            line.clear();
            rich_line(&mut r, &a, names[ci], p, nsamples, &mut line);
            outs.write_line(&line, || format!("{}:{p}", names[ci]))?;
            p += r.range(0, 60) as usize;
        }
    }
    outs.finish()
}

fn rich_line(r: &mut Rng, a: &Alleles, chrom: &str, p: usize, nsamples: usize, o: &mut Vec<u8>) {
    let na = 1 + a.alts.len();
    o.extend_from_slice(chrom.as_bytes());
    o.push(b'\t');
    mmvt::num::put_int(o, a.pos as u64);
    o.push(b'\t');
    match r.below(10) {
        0 => o.extend_from_slice(format!("rs{p}").as_bytes()),
        1 => o.extend_from_slice(format!("v{p};w{p}").as_bytes()),
        _ => o.push(b'.'),
    }
    o.push(b'\t');
    o.extend_from_slice(&a.refa);
    o.push(b'\t');
    if a.alts.is_empty() {
        o.push(b'.');
    }
    for (i, alt) in a.alts.iter().enumerate() {
        if i > 0 {
            o.push(b',');
        }
        o.extend_from_slice(alt);
    }
    o.push(b'\t');
    if r.chance(0.2) {
        o.push(b'.');
    } else {
        rich_float(r, o);
        if o.last() == Some(&b'.') && o[o.len() - 2] == b'\t' {
            o.pop();
            o.extend_from_slice(b"30");
        }
    }
    o.push(b'\t');
    o.extend_from_slice(r.pick(&[".", "PASS", "q10", "q10;s50", "s50;lowDP;q10", "lowDP;"]).as_bytes());
    o.push(b'\t');

    // INFO: what the alleles need, then a random choice, in random order
    let mut info: Vec<Vec<u8>> = Vec::new();
    if let Some(e) = a.end {
        info.push(format!("END={e}").into_bytes());
    }
    match a.svlen {
        Some(Some(v)) => info.push(format!("SVLEN={v}").into_bytes()),
        Some(None) => info.push(b"SVLEN=.".to_vec()),
        None => {}
    }
    if let Some(t) = a.svtype {
        info.push([&b"SVTYPE="[..], t].concat());
    }
    if a.bnd {
        info.push(format!("MATEID=m{p}").into_bytes());
    }
    if r.chance(0.5) {
        info.push(format!("DP={}", r.below(500)).into_bytes());
    }
    for (id, n, t) in RICH_INFO {
        if !r.chance(0.3) {
            continue;
        }
        let mut f = id.as_bytes().to_vec();
        match t {
            Type::Flag => {
                if r.chance(0.05) {
                    f.extend_from_slice(b"=1");
                }
            }
            Type::Character => {
                f.push(b'=');
                f.push(*r.pick(b"AZaz09_.+"));
            }
            Type::String => {
                f.push(b'=');
                if r.chance(0.05) {
                    // an empty value: htslib writes the key alone
                } else if *n == Number::Any && r.chance(0.3) {
                    f.extend_from_slice(b"a,b,cde");
                } else {
                    rich_vec(r, &mut f, 1, Type::String);
                }
            }
            _ => {
                f.push(b'=');
                let c = count(r, *n, na.max(2));
                rich_vec(r, &mut f, c, *t);
            }
        }
        info.push(f);
    }
    shuffle(r, &mut info);
    if info.is_empty() {
        o.push(b'.');
    }
    for (i, f) in info.iter().enumerate() {
        if i > 0 {
            o.push(b';');
        }
        o.extend_from_slice(f);
    }
    if nsamples == 0 {
        return;
    }

    // FORMAT: GT first mostly, LEN for gVCF, then a random choice
    o.push(b'\t');
    if r.chance(0.03) {
        o.push(b'.');
        for _ in 0..nsamples {
            o.extend_from_slice(b"\t.");
        }
        return;
    }
    let mut keys: Vec<usize> = Vec::new();
    if r.chance(0.85) {
        keys.push(0);
    }
    if a.gvcf && r.chance(0.8) {
        keys.push(1);
    }
    let mut rest: Vec<usize> = (2..RICH_FORMAT.len()).filter(|_| r.chance(0.3)).collect();
    shuffle(r, &mut rest);
    keys.extend(rest);
    if keys.is_empty() {
        keys.push(2);
    }
    if keys[0] == 0 && keys.len() > 1 && r.chance(0.05) {
        keys.swap(0, 1);
    }
    for (i, &k) in keys.iter().enumerate() {
        if i > 0 {
            o.push(b':');
        }
        o.extend_from_slice(RICH_FORMAT[k].0.as_bytes());
    }
    for s in 0..nsamples {
        o.push(b'\t');
        // now and then a sample leaves out its trailing fields
        let upto = if keys.len() > 1 && r.chance(0.1) { r.range(1, keys.len() as u64 - 1) as usize } else { keys.len() };
        for (i, &k) in keys[..upto].iter().enumerate() {
            if i > 0 {
                o.push(b':');
            }
            let (id, n, t) = RICH_FORMAT[k];
            if id == "GT" {
                rich_gt(r, o, na);
                continue;
            }
            if r.chance(0.06) {
                o.push(b'.');
                continue;
            }
            // an empty number field (missing, or 0 for a Float). Not an empty
            // GT (an error to htslib), an empty last sample (an error too) or
            // an empty string (htslib writes a NUL into the VCF it makes)
            if i > 0 && matches!(t, Type::Integer | Type::Float) && r.chance(0.02) {
                continue;
            }
            match t {
                Type::Character => o.push(*r.pick(b"AZaz09_+")),
                Type::String => rich_vec(r, o, 1, Type::String),
                _ => {
                    let c = count(r, n, na);
                    // samples' vectors differ in length
                    let c = if n == Number::Any || r.chance(0.1) { r.range(1, c as u64 + 1) as usize } else { c };
                    rich_vec(r, o, c, t);
                }
            }
        }
        // and then ends with an empty field: htslib reads it as left out at
        // the end of the line, as empty elsewhere
        let number = matches!(RICH_FORMAT[keys[upto.min(keys.len() - 1)]].2, Type::Integer | Type::Float);
        if upto < keys.len() && (number || s + 1 == nsamples) && r.chance(0.2) {
            o.push(b':');
        }
    }
}

/// A GT: haploid to tetraploid, phased, unphased or mixed, with missing
/// alleles, or `.` alone.
fn rich_gt(r: &mut Rng, o: &mut Vec<u8>, na: usize) {
    let ploidy = match r.below(20) {
        0 => {
            o.push(b'.');
            return;
        }
        1..=2 => 1,
        3 => 3,
        4 => 4,
        _ => 2,
    };
    let style = r.below(3);
    for i in 0..ploidy {
        if i > 0 {
            o.push(match style {
                0 => b'/',
                1 => b'|',
                _ => *r.pick(b"/|"),
            });
        }
        if r.chance(0.1) {
            o.push(b'.');
        } else {
            mmvt::num::put_int(o, r.below(na as u64));
        }
    }
}

/// The alleles of a record and what goes with them (END, SVLEN, SVTYPE),
/// as [`make_record`] picks them.
struct Alleles {
    pos: usize,
    refa: Vec<u8>,
    alts: Vec<Vec<u8>>,
    end: Option<i32>,
    svlen: Option<Option<i32>>,
    svtype: Option<&'static [u8]>,
    gvcf: bool,
    bnd: bool,
}

#[allow(clippy::too_many_arguments)]
fn make_record(r: &mut Rng, k: &Keys, rec: &mut Record, tid: u32, s: &[u8], p: usize, bad: bool, names: &[&str]) -> Result<bool> {
    let Some(Alleles { pos, refa, alts, end, svlen, svtype, gvcf, bnd }) = make_alleles(r, s, p, bad, names) else {
        return Ok(false);
    };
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

/// A record's position and alleles (None: none fits here).
fn make_alleles(r: &mut Rng, s: &[u8], p: usize, bad: bool, names: &[&str]) -> Option<Alleles> {
    let i = p - 1;
    let keep_case = r.chance(0.1);
    let at = |a: usize, b: usize| refseq(&s[a..b], keep_case);
    let mut alts: Vec<Vec<u8>> = Vec::new();
    let mut refa: Vec<u8>;
    let mut end: Option<i32> = None;
    let mut svlen: Option<Option<i32>> = None;
    let mut svtype: Option<&'static [u8]> = None;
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
                return None;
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
    Some(Alleles { pos, refa, alts, end, svlen, svtype, gvcf, bnd })
}
