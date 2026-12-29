//! Two ways of printing what the reader reads, for comparing with
//! bcftools 1.25 (shared by `tests/reader.rs` and
//! `examples/reader_check.rs`):
//!
//! - `Copier` copies each record field by field, every value through its
//!   typed accessor, into a `Record`, and writes it with
//!   `Record::write_line`: the result should be `bcftools view
//!   --no-version` byte for byte.
//! - `query_line` prints the typed values the way `bcftools query -f`
//!   prints them, with the format `query_format` gives.
//!
//! Both read GT through the genotype matrix (`RecordView::genotypes`) and
//! through each sample (`Sample::gt`), and fail if the two differ; and
//! strings through `str()`, failing if that differs from `raw()`.
//! - `raw_line` prints the text accessors (`line`, the `*_column`s, each
//!   `raw`), which for BCF give the record as `bcftools view` writes it.
#![allow(dead_code)]

use anyhow::{Context, Result, anyhow, bail};
use mmvt::header::{FilterKey, FormatKey, Header, Number, Type};
use mmvt::reader::{Genotypes, RecordView};
use mmvt::{Reader, ReaderOpts, Record};
use std::collections::BTreeSet;
use std::path::Path;

fn s(b: &[u8]) -> String {
    String::from_utf8_lossy(b).into_owned()
}

/// The header to write records with: the file's, plus a `Dummy` String
/// definition for each tag or contig its records use without defining (as
/// htslib adds them, though bcftools does not print them).
pub fn writing_header(path: &Path) -> Result<Header> {
    let mut r = Reader::open(path, &ReaderOpts::default())?;
    let mut h = r.header().clone();
    let (mut infos, mut fmts, mut filters, mut contigs) = (BTreeSet::new(), BTreeSet::new(), BTreeSet::new(), Vec::new());
    while let Some(v) = r.next()? {
        if v.contig_id().is_none() && !contigs.contains(&s(v.chrom())) {
            contigs.push(s(v.chrom()));
        }
        for f in v.info_fields() {
            if f.key().is_none() {
                infos.insert(s(f.name()));
            }
        }
        for k in v.format_keys() {
            if k.key.is_none() {
                fmts.insert(s(k.name));
            }
        }
        for f in v.filters() {
            if h.filter_key(&s(f)).is_none() {
                filters.insert(s(f));
            }
        }
    }
    for c in contigs {
        h.contig(&c, None)?;
    }
    for i in infos {
        h.info(&i, Number::Count(1), Type::String, "Dummy")?;
    }
    for f in fmts {
        h.format(&f, Number::Count(1), Type::String, "Dummy")?;
    }
    for f in filters {
        h.filter(&f, "Dummy")?;
    }
    Ok(h)
}

/// Copies records into `Record`s and writes them.
pub struct Copier {
    pub header: Header,
    /// a FORMAT key for writing records with FORMAT `.`
    dot: FormatKey,
    rec: Record,
    gts: Genotypes,
    one: Vec<i32>,
    tmp: Vec<u8>,
    v44: bool,
    keys: Vec<(usize, FormatKey, Type, bool)>,
}

impl Copier {
    pub fn new(mut header: Header) -> Copier {
        let v44 = version(header.fileformat()) >= 4_004;
        let dot = header.format("MMVT_DOT", Number::Count(1), Type::String, "Dummy").expect("a FORMAT key");
        Copier { header, dot, rec: Record::new(), gts: Genotypes::new(), one: Vec::new(), tmp: Vec::new(), v44, keys: Vec::new() }
    }

    /// Appends `v` as `bcftools view` writes it (no newline).
    pub fn line(&mut self, v: &RecordView<'_>, out: &mut Vec<u8>) -> Result<()> {
        let h = &self.header;
        let rec = &mut self.rec;
        rec.clear();
        let contig = match v.contig_id() {
            Some(c) => c,
            None => h.contig_id(&s(v.chrom())).ok_or_else(|| anyhow!("no contig {}", s(v.chrom())))?,
        };
        rec.set_pos(contig, v.pos());
        for id in v.ids() {
            rec.add_id(id)?;
        }
        let alts: Vec<&[u8]> = v.alts().collect();
        rec.set_alleles(v.ref_allele(), &alts)?;
        rec.set_qual(v.qual());
        for f in v.filters() {
            let k = if f == b"PASS" { FilterKey::PASS } else { h.filter_key(&s(f)).context("no FILTER key")? };
            rec.add_filter(k);
        }
        for f in v.info_fields() {
            let key = f.key().or_else(|| h.info_key(&s(f.name()))).ok_or_else(|| anyhow!("INFO/{} has no key", s(f.name())))?;
            match (f.raw(), f.ty()) {
                (None, Type::Flag) => rec.info_flag(key),
                (None, _) => rec.info_key_only(key),
                (Some(_), Type::Integer) => rec.info_ints_opt(key, &f.ints().collect::<Vec<_>>()),
                (Some(_), Type::Float) => rec.info_floats_opt(key, &f.floats().collect::<Vec<_>>()),
                (Some(raw), _) => match info_str(&f, raw, v)? {
                    b"" => rec.info_key_only(key),
                    x => rec.info_raw(key, x)?,
                },
            }
        }
        // FORMAT: the keys htslib keeps, with this header's keys
        self.keys.clear();
        for k in v.format_keys() {
            let fk = k.key.or_else(|| h.format_key(&s(k.name))).context("no FORMAT key")?;
            self.keys.push((k.index, fk, k.ty, k.name == b"GT" && k.ty == Type::String));
        }
        let has_gt = v.genotypes(&mut self.gts)?;
        if !self.keys.is_empty() {
            let fks: Vec<FormatKey> = self.keys.iter().map(|k| k.1).collect();
            rec.set_format(&fks);
            for smp in v.samples()? {
                for &(index, _, ty, is_gt) in &self.keys {
                    if is_gt {
                        let g = smp.gt(&mut self.one)?.context("no GT")?;
                        if !has_gt || g.raw() != self.gts.sample(smp.index()).raw() {
                            bail!("line {}: sample {}: GT {:?} from the sample, {:?} from the matrix", v.line_no(), smp.index(), g.raw(), self.gts.sample(smp.index()).raw());
                        }
                        self.tmp.clear();
                        g.write_vcf(self.v44, &mut self.tmp);
                        rec.fmt_raw(&self.tmp)?;
                        continue;
                    }
                    let f = smp.field(index).context("no field")?;
                    match ty {
                        Type::Integer => rec.fmt_ints_opt(&f.ints().collect::<Result<Vec<_>>>()?),
                        Type::Float => rec.fmt_floats_opt(&f.floats().collect::<Result<Vec<_>>>()?),
                        _ => rec.fmt_raw(field_str(&f, v)?)?,
                    }
                }
            }
        }
        if self.keys.is_empty() && h.n_samples() > 0 && !v.format_column().is_empty() {
            // FORMAT `.`: htslib writes `.` for FORMAT and each sample;
            // Record writes none of that, so write a dummy key and replace it
            rec.set_format(&[self.dot]);
            for _ in 0..h.n_samples() {
                rec.fmt_missing();
            }
            let start = out.len();
            rec.write_line(h, out)?;
            let tab8 = memchr_nth(&out[start..], 8).context("8 columns")?;
            out.truncate(start + tab8);
            for _ in 0..=h.n_samples() {
                out.extend_from_slice(b"\t.");
            }
            return Ok(());
        }
        rec.write_line(h, out)
    }
}

/// An INFO value through `str()`, checked against `raw()` (a Flag's value
/// has no `str()` in BCF, where it is read through its text).
fn info_str<'a>(f: &mmvt::reader::Info<'a>, raw: &'a [u8], v: &RecordView<'_>) -> Result<&'a [u8]> {
    match f.str() {
        Some(x) if x != raw => {
            bail!("line {}: INFO/{} is {:?} by str(), {:?} by raw()", v.line_no(), s(f.name()), s(x), s(raw))
        }
        Some(x) => Ok(x),
        None if f.ty() == Type::Flag => Ok(raw),
        None => bail!("line {}: INFO/{} has no str()", v.line_no(), s(f.name())),
    }
}

/// A FORMAT value of a type other than Integer or Float through `str()`,
/// checked against `raw()`: equal but for an empty one, which ends the
/// line as `.`.
fn field_str<'a>(f: &mmvt::reader::Field<'a>, v: &RecordView<'_>) -> Result<&'a [u8]> {
    let raw = f.raw();
    match f.str() {
        Some(x) if x != raw && !(x.is_empty() && raw == b".") => {
            bail!("line {}: FORMAT/{} is {:?} by str(), {:?} by raw()", v.line_no(), s(f.name()), s(x), s(raw))
        }
        Some(x) => Ok(x),
        None => Ok(raw),
    }
}

/// Appends every text accessor of `v`, one per line: the line and record
/// numbers, the line, ALT, FILTER, INFO and FORMAT columns, each INFO
/// entry's `raw()`, each sample's `raw()`, and each field's `raw()`.
pub fn raw_line(v: &RecordView<'_>, out: &mut Vec<u8>) -> Result<()> {
    out.extend_from_slice(format!("#{} {}\n", v.line_no(), v.record_no()).as_bytes());
    for c in [v.line(), v.alt_column(), v.filter_column(), v.info_column(), v.format_column()] {
        out.extend_from_slice(c);
        out.push(b'\n');
    }
    for f in v.info_fields() {
        out.extend_from_slice(f.name());
        if let Some(x) = f.raw() {
            out.push(b'=');
            out.extend_from_slice(x);
        }
        out.push(b'|');
    }
    out.push(b'\n');
    if v.n_samples() > 0 {
        for smp in v.samples()? {
            out.extend_from_slice(smp.raw());
            out.push(b'|');
            for f in smp.fields() {
                out.extend_from_slice(f.raw());
                out.push(b'|');
            }
            out.push(b'\n');
        }
    }
    Ok(())
}

/// Where the `n`th tab is (from 1).
fn memchr_nth(b: &[u8], n: usize) -> Option<usize> {
    b.iter().enumerate().filter(|(_, c)| **c == b'\t').nth(n - 1).map(|(i, _)| i)
}

/// `VCFv4.3` as 4_003.
fn version(ff: &str) -> u32 {
    let v = ff.trim_start_matches("VCFv");
    let mut it = v.split('.');
    let major: u32 = it.next().and_then(|x| x.parse().ok()).unwrap_or(0);
    let minor: u32 = it.next().and_then(|x| x.parse().ok()).unwrap_or(0);
    major * 1000 + minor
}

/// The `bcftools query -f` format `query_line` follows: the fixed
/// columns, every INFO tag the header defines, then for each sample GT (if
/// defined) and every other FORMAT tag.
pub fn query_format(h: &Header) -> String {
    let mut f = String::from("%CHROM\t%POS\t%ID\t%REF\t%ALT\t%QUAL\t%FILTER");
    for (_, d) in h.infos() {
        f.push_str(&format!("\t%INFO/{}", d.id));
    }
    let fmts: Vec<_> = h.formats().map(|(_, d)| d.id.clone()).collect();
    if !fmts.is_empty() && h.n_samples() > 0 {
        f.push('[');
        for id in &fmts {
            f.push_str(&format!("\t%{id}"));
        }
        f.push(']');
    }
    f.push('\n');
    f
}

fn put_ints(out: &mut Vec<u8>, v: impl Iterator<Item = Option<i32>>) {
    for (i, x) in v.enumerate() {
        if i > 0 {
            out.push(b',');
        }
        match x {
            Some(x) => mmvt::num::put_int(out, x),
            None => out.push(b'.'),
        }
    }
}

fn put_floats(out: &mut Vec<u8>, v: impl Iterator<Item = Option<f32>>) {
    for (i, x) in v.enumerate() {
        if i > 0 {
            out.push(b',');
        }
        match x {
            Some(x) => mmvt::num::put_float(out, x),
            None => out.push(b'.'),
        }
    }
}

/// Appends `v` as `bcftools query -f "$(query_format h)"` prints it.
pub fn query_line(v: &RecordView<'_>, gts: &mut Genotypes, one: &mut Vec<i32>, out: &mut Vec<u8>) -> Result<()> {
    let h = v.header();
    out.extend_from_slice(v.chrom());
    out.push(b'\t');
    mmvt::num::put_int(out, v.pos());
    out.push(b'\t');
    let ids: Vec<&[u8]> = v.ids().collect();
    if ids.is_empty() {
        out.push(b'.');
    } else {
        out.extend_from_slice(&ids.join(&b';'));
    }
    out.push(b'\t');
    out.extend_from_slice(v.ref_allele());
    out.push(b'\t');
    let alts: Vec<&[u8]> = v.alts().collect();
    if alts.is_empty() {
        out.push(b'.');
    } else {
        out.extend_from_slice(&alts.join(&b','));
    }
    out.push(b'\t');
    match v.qual() {
        Some(q) => mmvt::num::put_float(out, q),
        None => out.push(b'.'),
    }
    out.push(b'\t');
    let filters: Vec<&[u8]> = v.filters().collect();
    if filters.is_empty() {
        out.push(b'.');
    } else {
        out.extend_from_slice(&filters.join(&b';'));
    }
    for (_, d) in h.infos() {
        out.push(b'\t');
        let Some(f) = v.info(d.id.as_bytes()) else {
            out.push(b'.');
            continue;
        };
        match (f.raw(), f.ty()) {
            (None, _) => out.push(b'1'),
            (Some(_), Type::Integer) => put_ints(out, f.ints()),
            (Some(_), Type::Float) => put_floats(out, f.floats()),
            (Some(raw), _) => match info_str(&f, raw, v)? {
                b"" => out.push(b'1'),
                x => out.extend_from_slice(x),
            },
        }
    }
    let fmts: Vec<_> = h.formats().map(|(_, d)| d.id.clone()).collect();
    if !fmts.is_empty() && h.n_samples() > 0 {
        let has_gt = v.genotypes(gts)?;
        for smp in v.samples()? {
            for id in &fmts {
                out.push(b'\t');
                let Some(f) = smp.get(id.as_bytes()) else {
                    out.push(b'.');
                    continue;
                };
                if id == "GT" && f.ty() == Type::String {
                    let g = smp.gt(one)?.context("no GT")?;
                    if !has_gt || g.raw() != gts.sample(smp.index()).raw() {
                        bail!("line {}: GT differs between the sample and the matrix", v.line_no());
                    }
                    // bcftools query writes GT without VCF 4.4's phasing prefix
                    g.write_vcf(false, out);
                    continue;
                }
                match f.ty() {
                    Type::Integer => put_ints(out, f.ints().collect::<Result<Vec<_>>>()?.into_iter()),
                    Type::Float => put_floats(out, f.floats().collect::<Result<Vec<_>>>()?.into_iter()),
                    _ => match field_str(&f, v)? {
                        b"" => out.push(b'.'),
                        x => out.extend_from_slice(x),
                    },
                }
            }
        }
    }
    out.push(b'\n');
    Ok(())
}
