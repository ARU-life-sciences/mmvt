//! The BCF side of the reader.
//!
//! A BCF goes through the same [`RecordView`] as VCF text and gives what
//! the reader gives for the VCF that `bcftools view` writes from it. Most
//! records are read straight from their typed values, with no text made or
//! parsed. A record holding something whose VCF text would read back as
//! something else is formatted as `bcftools view` writes it and read as
//! that text instead, so it gives what the VCF gives too: a tag the header
//! does not define as INFO or FORMAT, a value stored as another type than
//! its header line's, a FORMAT field with no values or given twice, a tab,
//! newline or separator (`;` in INFO, `:` in FORMAT, `,` in ALT) inside a
//! string, an empty FORMAT string, an ALT that prints as `.`.
//!
//! What only text has comes from the record formatted as text, made once
//! per record and only when asked for: [`RecordView::line`], the `*_column`
//! accessors, [`super::Sample::raw`], [`super::Info::raw`],
//! [`super::Field::raw`].
//!
//! A GT is copied from the record's vector; one whose values its VCF text
//! would not give back (a negative value, before VCF 4.4 a first allele
//! phased otherwise than text can say) goes through that text, sample by
//! sample.

use super::gt::{GT_END, Genotypes, GtError, parse_gt};
use super::header::VCF44;
use super::parse::MIN_INT;
use super::value::{Field, Info};
use super::{Loc, Meta, RecordView};
use crate::bcf::{
    BT_CHAR, BT_FLOAT, BT_INT8, BT_INT16, BT_INT32, BT_NULL, BcfHeader, BcfRecord, Float, INT8_END, INT16_END,
    INT32_END, Int, Values, dec_size, dec_typed_int1, fmt_gt, format_record, shift,
};
use crate::header::{FormatKey, InfoKey, Number, Type};
use anyhow::{Result, bail};
use std::sync::{Arc, Mutex, OnceLock};

/// What reading a BCF needs beside the [`Header`](crate::Header): the
/// dictionary its records refer to, and its numbers as the header's keys.
pub(crate) struct BcfMeta {
    /// the header as htslib reads it (`bcf_hdr_dup` of the file's, as
    /// bcftools works on)
    pub(crate) hdr: Arc<BcfHeader>,
    /// by dictionary number: the INFO definition of that name
    infos: Vec<Option<Tag>>,
    /// by dictionary number: the FORMAT definition of that name
    fmts: Vec<Option<Tag>>,
    /// by contig number: the header's contig id
    pub(crate) contigs: Vec<Option<u32>>,
    /// how htslib formats GT for this header (VCF 4.4's leading phase)
    v44: bool,
    /// GT's number, if htslib updates its phasing as it reads (a header
    /// before VCFv4.4)
    pub(crate) gt_phasing: Option<usize>,
    /// read every record through its text (a test hook)
    pub(crate) as_text: bool,
    /// a name VCF text would split or read otherwise: every record is read
    /// through its text
    pub(crate) odd: bool,
}

/// A header definition, by its key in the [`Header`](crate::Header).
#[derive(Clone, Copy, Debug)]
struct Tag {
    key: u32,
    ty: Type,
    number: Number,
    /// named GT
    gt: bool,
}

impl BcfMeta {
    /// The maps from `hdr`'s numbers to `m`'s keys (by name: `m` is read
    /// from the VCF text of `hdr`). A header with a name that VCF text
    /// would split or read otherwise has every record read through its
    /// text.
    pub(crate) fn new(hdr: BcfHeader, m: &Meta) -> BcfMeta {
        let n = hdr.n_tags();
        let (mut infos, mut fmts) = (vec![None; n], vec![None; n]);
        let mut odd = false;
        for (id, (info, fmt)) in infos.iter_mut().zip(fmts.iter_mut()).enumerate() {
            let Some(name) = hdr.tag_name(id) else { continue };
            if name.is_empty() || name == b"." || name.iter().any(|&c| matches!(c, b';' | b'=' | b',' | b':' | b'\t' | b'\n' | b'\r' | 0)) {
                odd = true;
            }
            if let Some(&i) = m.infos.get(name) {
                let d = &m.header.infos[i as usize];
                *info = Some(Tag { key: i, ty: d.ty, number: d.number, gt: false });
            }
            if let Some(&i) = m.formats.get(name) {
                let d = &m.header.formats[i as usize];
                *fmt = Some(Tag { key: i, ty: d.ty, number: d.number, gt: name == b"GT" });
            }
        }
        let contigs = (0..hdr.n_contigs()).map(|r| hdr.contig_name(r).and_then(|c| m.contigs.get(c).copied())).collect();
        for r in 0..hdr.n_contigs() {
            if hdr.contig_name(r).is_some_and(|c| c.is_empty() || c.iter().any(|&b| matches!(b, b'\t' | b'\n' | b'\r' | 0))) {
                odd = true;
            }
        }
        let gt_phasing = if hdr.version() < VCF44 { hdr.tag_id(b"GT") } else { None };
        BcfMeta { v44: hdr.raw_version() >= VCF44, gt_phasing, hdr: Arc::new(hdr), infos, fmts, contigs, as_text: false, odd }
    }
}

/// One INFO or FORMAT field of a record: its key, header definition and
/// where its values are in the record's bytes.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Ent {
    /// its number in the BCF dictionary
    dict: u32,
    /// its key in the header
    key: u32,
    ty: Type,
    number: Number,
    /// the BCF type of its values
    bt: u8,
    /// values (per sample, for FORMAT)
    n: usize,
    /// where the values start (all samples' for FORMAT)
    off: usize,
}

impl Ent {
    #[inline]
    fn size(&self) -> usize {
        self.n << shift(self.bt)
    }

    /// The values of an INFO field.
    #[inline]
    fn values<'a>(&self, rec: &'a [u8]) -> Values<'a> {
        Values::new(self.bt, self.n, &rec[self.off..self.off + self.size()])
    }

    /// Sample `j`'s values of a FORMAT field.
    #[inline]
    fn sample<'a>(&self, rec: &'a [u8], j: usize) -> Values<'a> {
        let s = self.size();
        let o = self.off + j * s;
        Values::new(self.bt, self.n, &rec[o..o + s])
    }
}

/// A thread's state for the BCF record it is on: where the record's INFO
/// and FORMAT values are, and its text once something asks for it.
#[derive(Default)]
pub(crate) struct BcfCtx {
    /// the record, without its bytes (the view has them)
    rec: Option<BcfRecord<'static>>,
    infos: Vec<Ent>,
    fmts: Vec<Ent>,
    /// which of `fmts` is GT, read as a genotype
    gt: Option<usize>,
    hdr: Option<Arc<BcfHeader>>,
    v44: bool,
    /// the record's samples
    ns: usize,
    /// the record as `bcftools view` writes it, made on first use
    text: OnceLock<Vec<u8>>,
    /// the buffer `text` had for the record before
    spare: Mutex<Vec<u8>>,
}

impl std::fmt::Debug for BcfCtx {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "BcfCtx({} INFO, {} FORMAT)", self.infos.len(), self.fmts.len())
    }
}

/// Up to the first NUL (htslib keeps strings NUL-terminated).
#[inline]
fn cstr(s: &[u8]) -> &[u8] {
    match memchr::memchr(0, s) {
        Some(i) => &s[..i],
        None => s,
    }
}

/// An allele as `vcf_format` writes it: `.` if empty, else up to its NUL.
#[inline]
fn allele(a: &[u8]) -> &[u8] {
    if a.is_empty() { b"." } else { cstr(a) }
}

/// Whether `s` holds `sep`, a tab or a line break: VCF text would split it.
#[inline]
fn splits(s: &[u8], sep: u8) -> bool {
    memchr::memchr3(sep, b'\t', b'\n', s).is_some() || memchr::memchr(b'\r', s).is_some()
}

/// Byte classes for [`splits_c`] (most values are short: a loop over a
/// table beats memchr's set-up).
const TAB: u8 = 1;
const COMMA: u8 = 2;
const SEMI: u8 = 4;
const COLON: u8 = 8;
const NUL: u8 = 16;
static CLASS: [u8; 256] = {
    let mut t = [0u8; 256];
    t[b'\t' as usize] = TAB;
    t[b'\n' as usize] = TAB;
    t[b'\r' as usize] = TAB;
    t[b',' as usize] = COMMA;
    t[b';' as usize] = SEMI;
    t[b':' as usize] = COLON;
    t[0] = NUL;
    t
};

/// Whether `s` up to its first NUL holds a byte of a class in `mask`.
#[inline]
fn splits_c(s: &[u8], mask: u8) -> bool {
    for &b in s {
        let c = CLASS[b as usize];
        if c & NUL != 0 {
            return false;
        }
        if c & mask != 0 {
            return true;
        }
    }
    false
}

/// Whether an allele as stored prints as `.` ([`allele`] gives `.`).
#[inline]
fn is_dot(a: &[u8]) -> bool {
    matches!(a, [] | [b'.'] | [b'.', 0, ..])
}

/// Whether an INFO value (`n` > 0) of BCF type `t` reads back from its VCF
/// text as the same values, for a tag of type `ty`.
fn info_straight(ty: Type, t: u8, v: &[u8]) -> bool {
    match ty {
        Type::Integer => matches!(t, BT_INT8 | BT_INT16 | BT_INT32),
        Type::Float => t == BT_FLOAT,
        Type::String | Type::Character => t == BT_CHAR && !splits_c(v, TAB | SEMI),
        // a Flag with a value reads as that value's text
        Type::Flag => false,
    }
}

/// The same for a FORMAT field (`n` > 0 values per sample of `ns`); an
/// empty string reads back as `.` at the end of the line, as empty before.
fn fmt_straight(ty: Type, t: u8, n: usize, d: &[u8]) -> bool {
    match ty {
        Type::Integer => matches!(t, BT_INT8 | BT_INT16 | BT_INT32),
        Type::Float => t == BT_FLOAT,
        Type::String | Type::Character if t == BT_CHAR => {
            if n == 1 {
                // written as the byte itself (a NUL too), 0x07 as `.`
                !d.iter().any(|&b| matches!(b, 0x07 | b':' | b'\t' | b'\n' | b'\r'))
            } else {
                d.chunks_exact(n).all(|s| s.first().is_some_and(|&c| c != 0) && !splits_c(s, TAB | COLON))
            }
        }
        _ => false,
    }
}

impl BcfCtx {
    /// Takes `rec` as the thread's record: finds its INFO and FORMAT
    /// values. True if it must be read through its text.
    pub(crate) fn fill(&mut self, rec: &BcfRecord<'_>, bm: &BcfMeta) -> bool {
        if let Some(v) = self.text.take() {
            *self.spare.get_mut().unwrap_or_else(|e| e.into_inner()) = v;
        }
        self.infos.clear();
        self.fmts.clear();
        self.gt = None;
        let raw = rec.raw();
        let mut text = false;
        // ID and alleles VCF text would split or read otherwise
        if splits_c(rec.id(), TAB) {
            text = true;
        }
        // no separator in the alleles' bytes (sizes included) is the
        // common case; otherwise look allele by allele
        let (a0, a1) = rec.allele_span();
        if raw[a0..a1].iter().any(|&b| CLASS[b as usize] & (TAB | COMMA) != 0) {
            for (i, a) in rec.alleles().enumerate() {
                let a = allele(a);
                if splits(a, if i == 0 { b'\t' } else { b',' }) {
                    text = true;
                }
            }
        }
        if rec.n_allele() == 2 && rec.alleles().nth(1).is_some_and(is_dot) {
            // ALT `.` is no ALT to VCF text
            text = true;
        }
        let mut p = rec.info_start();
        for _ in 0..rec.n_info() {
            let Some((k, q)) = dec_typed_int1(raw, p) else { return true };
            let Some((n, t, q)) = dec_size(raw, q) else { return true };
            let end = q + (n << shift(t));
            if end > raw.len() {
                return true;
            }
            p = end;
            let Some(tag) = usize::try_from(k).ok().and_then(|k| bm.infos.get(k).copied().flatten()) else {
                text = true;
                continue;
            };
            if n > 0 && !info_straight(tag.ty, t, &raw[q..end]) {
                text = true;
            }
            self.infos.push(Ent { dict: k as u32, key: tag.key, ty: tag.ty, number: tag.number, bt: t, n, off: q });
        }
        let ns = rec.n_sample();
        self.ns = ns;
        if ns > 0 && rec.n_fmt() > 0 {
            let d = rec.indiv();
            let base = raw.len() - d.len();
            let mut p = 0;
            for _ in 0..rec.n_fmt() {
                let Some((k, q)) = dec_typed_int1(d, p) else { return true };
                let Some((n, t, q)) = dec_size(d, q) else { return true };
                let Some(end) = (n << shift(t)).checked_mul(ns).and_then(|x| x.checked_add(q)) else { return true };
                if end > d.len() {
                    return true;
                }
                p = end;
                let k = k as u32;
                let Some(tag) = bm.fmts.get(k as usize).copied().flatten() else {
                    text = true;
                    continue;
                };
                // (a FORMAT named `.` has every record read through its text)
                if self.fmts.iter().any(|e| e.dict == k) {
                    text = true;
                } else if n == 0 {
                    // every sample's value is `.`, whatever the type
                    if tag.gt || tag.ty == Type::Flag {
                        text = true;
                    }
                } else if tag.gt {
                    // htslib formats GT as a genotype whatever its type; the
                    // reader reads it as one only if it is a String
                    if tag.ty == Type::String && matches!(t, BT_INT8 | BT_INT16 | BT_INT32) {
                        self.gt = Some(self.fmts.len());
                    } else {
                        text = true;
                    }
                } else if !fmt_straight(tag.ty, t, n, &d[q..end]) {
                    text = true;
                }
                self.fmts.push(Ent { dict: k, key: tag.key, ty: tag.ty, number: tag.number, bt: t, n, off: base + q });
            }
            // a lone number field the last sample has no value for prints
            // as an empty last column, which VCF text reads as no column
            if rec.n_fmt() == 1 && self.fmts.len() == 1 && self.gt.is_none() {
                let v = self.fmts[0].sample(raw, ns - 1);
                if matches!(v.int(0), Some(Int::End)) || matches!(v.float(0), Some(Float::End)) {
                    text = true;
                }
            }
        }
        text
    }

    /// Keeps `rec` (filled) for the views of it.
    pub(crate) fn set(&mut self, rec: &BcfRecord<'_>, bm: &BcfMeta) {
        self.rec = Some(rec.detach());
        if self.hdr.is_none() {
            self.hdr = Some(bm.hdr.clone());
            self.v44 = bm.v44;
        }
    }

    /// The record as `bcftools view` writes it (`rec`: its bytes).
    pub(crate) fn text<'a>(&'a self, rec: &'a [u8]) -> &'a [u8] {
        self.text.get_or_init(|| {
            let mut v = std::mem::take(&mut *self.spare.lock().unwrap_or_else(|e| e.into_inner()));
            v.clear();
            if let (Some(r), Some(h)) = (&self.rec, self.hdr.as_deref()) {
                // a record read from its values formats without an error
                let _ = format_record(&r.attach(rec), h, &mut v);
            }
            v
        })
    }

    #[inline]
    fn record<'a>(&self, rec: &'a [u8]) -> BcfRecord<'a> {
        self.rec.as_ref().expect("a BCF record").attach(rec)
    }
}

/// Column `i` (from 0) of a VCF line.
fn column(line: &[u8], i: usize) -> &[u8] {
    line.split(|&c| c == b'\t').nth(i).unwrap_or(b"")
}

/// An INFO entry or a FORMAT field of a BCF record, for [`Info`] and
/// [`Field`].
#[derive(Clone, Copy)]
pub(crate) struct BcfRef<'a> {
    /// the record's bytes
    rec: &'a [u8],
    ctx: &'a BcfCtx,
    /// which INFO entry or FORMAT field
    k: usize,
}

impl std::fmt::Debug for BcfRef<'_> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "BcfRef({})", self.k)
    }
}

impl<'a> BcfRef<'a> {
    /// An INFO entry's values.
    #[inline]
    pub(crate) fn info(&self) -> Values<'a> {
        self.ctx.infos[self.k].values(self.rec)
    }

    /// An INFO entry's text after `=`; None for a key alone.
    pub(crate) fn info_raw(&self) -> Option<&'a [u8]> {
        if self.ctx.infos[self.k].n == 0 {
            return None;
        }
        let col = column(self.ctx.text(self.rec), 7);
        let entry = col.split(|&c| c == b';').nth(self.k)?;
        Some(entry.splitn(2, |&c| c == b'=').nth(1).unwrap_or(b""))
    }

    /// Sample `j`'s values of a FORMAT field.
    #[inline]
    pub(crate) fn sample(&self, j: usize) -> Values<'a> {
        self.ctx.fmts[self.k].sample(self.rec, j)
    }

    /// Whether the FORMAT field is the GT read as a genotype.
    #[inline]
    pub(crate) fn is_gt(&self) -> bool {
        self.ctx.gt == Some(self.k)
    }

    /// Sample `j`'s text of a FORMAT field (`.` for an empty one that
    /// ends the line, as text reads it).
    pub(crate) fn field_raw(&self, j: usize) -> &'a [u8] {
        let col = column(self.ctx.text(self.rec), 9 + j);
        let f = col.split(|&c| c == b':').nth(self.k).unwrap_or(b"");
        if f.is_empty() && j + 1 == self.ctx.ns && self.k + 1 == self.ctx.fmts.len() { b"." } else { f }
    }
}

/// A FORMAT string as text reads it: a value of one byte is that byte
/// (htslib writes a NUL too), longer ones end at their NUL, and a field
/// with no values is `.`.
#[inline]
pub(crate) fn fmt_str<'a>(v: &Values<'a>) -> &'a [u8] {
    let d = v.as_bytes();
    match v.len() {
        0 => b".",
        1 => &d[..1],
        _ => v.str(),
    }
}

/// A FORMAT field's integers as text reads them: one missing value for a
/// field with no values (written `.`).
#[inline]
pub(crate) fn fmt_ints(v: Values<'_>) -> BcfInts<'_> {
    if v.is_empty() { BcfInts::new(Values::new(BT_INT8, 1, &[0x80])) } else { BcfInts::new(v) }
}

/// A FORMAT field's floats as text reads them (see [`fmt_ints`]).
#[inline]
pub(crate) fn fmt_floats(v: Values<'_>) -> BcfFloats<'_> {
    if v.is_empty() { BcfFloats::new(Values::new(BT_FLOAT, 1, &[0x01, 0x00, 0x80, 0x7f])) } else { BcfFloats::new(v) }
}

/// Integers as the reader reads their VCF text: vector-end padding ends
/// them (one missing value if it comes first: the text is empty), and the
/// int32 values below VCF's range (BCF's reserved ones) are missing.
#[derive(Clone, Debug)]
pub(crate) struct BcfInts<'a> {
    v: Values<'a>,
    i: usize,
}

impl<'a> BcfInts<'a> {
    pub(crate) fn new(v: Values<'a>) -> BcfInts<'a> {
        BcfInts { v, i: 0 }
    }

    pub(crate) fn none() -> BcfInts<'a> {
        BcfInts { v: Values::new(BT_NULL, 0, &[]), i: 0 }
    }
}

impl Iterator for BcfInts<'_> {
    type Item = Option<i32>;
    #[inline]
    fn next(&mut self) -> Option<Option<i32>> {
        let i = self.i;
        let x = self.v.int(i)?;
        self.i += 1;
        Some(match x {
            Int::Value(x) => (x as i64 >= MIN_INT).then_some(x),
            Int::Missing => None,
            Int::End => {
                self.i = usize::MAX;
                if i == 0 {
                    None
                } else {
                    return None;
                }
            }
        })
    }
}

/// Floats as the reader reads their VCF text (see [`BcfInts`]). A value is
/// the stored `f32`, which can hold more digits than the text's six.
#[derive(Clone, Debug)]
pub(crate) struct BcfFloats<'a> {
    v: Values<'a>,
    i: usize,
}

impl<'a> BcfFloats<'a> {
    pub(crate) fn new(v: Values<'a>) -> BcfFloats<'a> {
        BcfFloats { v, i: 0 }
    }

    pub(crate) fn none() -> BcfFloats<'a> {
        BcfFloats { v: Values::new(BT_NULL, 0, &[]), i: 0 }
    }
}

impl Iterator for BcfFloats<'_> {
    type Item = Option<f32>;
    #[inline]
    fn next(&mut self) -> Option<Option<f32>> {
        let i = self.i;
        let x = self.v.float(i)?;
        self.i += 1;
        Some(match x {
            Float::Value(x) => Some(x),
            Float::Missing => None,
            Float::End => {
                self.i = usize::MAX;
                if i == 0 {
                    None
                } else {
                    return None;
                }
            }
        })
    }
}

/// INFO entry `i` of the record.
pub(crate) fn info_at<'a>(meta: &'a Meta, rec: &'a [u8], c: &'a BcfCtx, i: usize) -> Info<'a> {
    let e = &c.infos[i];
    let name = bcf_meta(meta).hdr.tag_name(e.dict as usize).unwrap_or(b"");
    Info { name, key: Some(InfoKey(e.key)), value: None, ty: e.ty, number: e.number, bcf: Some(BcfRef { rec, ctx: c, k: i }) }
}

/// How many INFO entries the record has.
pub(crate) fn n_infos(c: &BcfCtx) -> usize {
    c.infos.len()
}

fn bcf_meta(meta: &Meta) -> &BcfMeta {
    meta.bcf.as_deref().expect("a BCF")
}

/// The BCF accessors of [`RecordView`]: `c` is the view's record.
impl<'a> RecordView<'a> {
    pub(crate) fn bcf_chrom(&self, c: &'a BcfCtx) -> &'a [u8] {
        let r = c.record(self.line);
        usize::try_from(r.rid()).ok().and_then(|i| bcf_meta(self.meta).hdr.contig_name(i)).unwrap_or(b"")
    }

    pub(crate) fn bcf_id(&self, c: &'a BcfCtx) -> &'a [u8] {
        let id = c.record(self.line).id();
        if id.is_empty() { b"." } else { cstr(id) }
    }

    pub(crate) fn bcf_alleles(&self, c: &'a BcfCtx) -> impl Iterator<Item = &'a [u8]> + use<'a> {
        c.record(self.line).alleles().map(allele)
    }

    pub(crate) fn bcf_n_alleles(&self, c: &'a BcfCtx) -> usize {
        c.record(self.line).n_allele()
    }

    pub(crate) fn bcf_qual(&self, c: &'a BcfCtx) -> Option<f32> {
        c.record(self.line).qual()
    }

    pub(crate) fn bcf_filters(&self, c: &'a BcfCtx) -> impl Iterator<Item = &'a [u8]> + use<'a> {
        let f = c.record(self.line).filters();
        let hdr: &'a BcfHeader = &bcf_meta(self.meta).hdr;
        (0..f.len()).map(move |i| f.raw_int(i).and_then(|k| usize::try_from(k).ok()).and_then(|k| hdr.tag_name(k)).unwrap_or(b""))
    }

    pub(crate) fn bcf_is_pass(&self, c: &'a BcfCtx) -> bool {
        let mut f = self.bcf_filters(c);
        f.next() == Some(b"PASS") && f.next().is_none()
    }

    /// Column `i` of the record as text.
    pub(crate) fn bcf_column(&self, c: &'a BcfCtx, i: usize) -> &'a [u8] {
        column(c.text(self.line), i)
    }

    pub(crate) fn bcf_info(&self, c: &'a BcfCtx, name: &[u8]) -> Option<Info<'a>> {
        let d = bcf_meta(self.meta).hdr.tag_id(name)? as u32;
        let i = c.infos.iter().position(|e| e.dict == d)?;
        Some(info_at(self.meta, self.line, c, i))
    }

    pub(crate) fn bcf_format_keys(&self, c: &'a BcfCtx) -> impl Iterator<Item = super::FormatField<'a>> + use<'a> {
        let hdr: &'a BcfHeader = &bcf_meta(self.meta).hdr;
        c.fmts.iter().enumerate().map(move |(i, e)| super::FormatField {
            name: hdr.tag_name(e.dict as usize).unwrap_or(b""),
            key: Some(FormatKey(e.key)),
            ty: e.ty,
            number: e.number,
            index: i,
        })
    }

    pub(crate) fn bcf_format_index(&self, c: &'a BcfCtx, name: &[u8]) -> Option<usize> {
        let d = bcf_meta(self.meta).hdr.tag_id(name)? as u32;
        c.fmts.iter().position(|e| e.dict == d)
    }

    /// FORMAT field `i` of sample `j`.
    pub(crate) fn bcf_field(&self, c: &'a BcfCtx, j: usize, i: usize) -> Option<Field<'a>> {
        let e = c.fmts.get(i)?;
        let name = bcf_meta(self.meta).hdr.tag_name(e.dict as usize).unwrap_or(b"");
        Some(Field { raw: b"", name, ty: e.ty, loc: self.loc(), sample: j, bcf: Some(BcfRef { rec: self.line, ctx: c, k: i }) })
    }

    /// Every sample's GT into `g`, as [`RecordView::genotypes`].
    pub(crate) fn bcf_genotypes(&self, c: &'a BcfCtx, g: &mut Genotypes) -> Result<bool> {
        let n = self.meta.n_samples;
        let Some(k) = c.gt.filter(|_| n > 0) else {
            g.start(0, 0);
            return Ok(false);
        };
        let e = c.fmts[k];
        let v44 = self.meta.v44;
        // the values are what their text reads as only if both use one rule
        let straight = c.v44 == v44;
        let mut width = e.n.max(1);
        g.start(n, width);
        let mut max = 1;
        for s in 0..n {
            let v = e.sample(self.line, s);
            let row = s * width;
            let p = match if straight { gt_straight(&v, v44, &mut g.data[row..row + width]) } else { None } {
                Some(p) => p,
                None => {
                    g.one.clear();
                    if let Err(err) = gt_text(&v, c.v44, v44, &mut g.text, &mut g.one) {
                        bail!(self.err(format_args!(
                            "sample {}: GT '{}': {}",
                            s + 1,
                            String::from_utf8_lossy(&g.text),
                            err.message()
                        )));
                    }
                    let p = g.one.len();
                    if p > width {
                        g.widen(p, s);
                        width = p;
                    }
                    let row = s * width;
                    g.data[row..row + p].copy_from_slice(&g.one);
                    g.data[row + p..row + width].fill(GT_END);
                    p
                }
            };
            max = max.max(p);
        }
        if max < width {
            g.narrow(max);
        }
        Ok(true)
    }

    /// Sample `s`'s GT into `buf`, as [`super::Sample::gt`].
    pub(crate) fn bcf_gt(&self, c: &'a BcfCtx, s: usize, buf: &mut Vec<i32>) -> Result<bool> {
        let Some(k) = c.gt else { return Ok(false) };
        let e = c.fmts[k];
        let v = e.sample(self.line, s);
        let v44 = self.meta.v44;
        if c.v44 == v44 {
            buf.clear();
            buf.resize(e.n.max(1), GT_END);
            if let Some(p) = gt_straight(&v, v44, buf) {
                buf.truncate(p);
                return Ok(true);
            }
        }
        buf.clear();
        let mut text = Vec::new();
        if let Err(err) = gt_text(&v, c.v44, v44, &mut text, buf) {
            bail!(self.err(format_args!("sample {}: GT '{}': {}", s + 1, String::from_utf8_lossy(&text), err.message())));
        }
        Ok(true)
    }

    /// Where the record is, for messages.
    pub(crate) fn loc(&self) -> Loc {
        if self.meta.bcf.is_some() { Loc { n: self.record_no, bcf: true } } else { Loc { n: self.line_no, bcf: false } }
    }
}

/// One sample's GT values `v` into `out` (at least `v.len()` long, and
/// 1), as the reader reads the text bcftools writes for them; the ploidy.
/// None if that text would not give these values back: a negative value
/// (htslib writes `-65` for BCF's missing int8), or before VCF 4.4 a first
/// allele phased otherwise than the others say (text has no mark for it).
#[inline]
fn gt_straight(v: &Values<'_>, v44: bool, out: &mut [i32]) -> Option<usize> {
    let n = v.len();
    let d = v.as_bytes();
    let mut p = 0;
    let mut others_phased = true;
    macro_rules! copy {
        ($get:expr, $end:expr) => {
            while p < n {
                let x: i32 = ($get)(p);
                if x == $end {
                    break;
                }
                if x < 0 {
                    return None;
                }
                others_phased &= p == 0 || x & 1 == 1;
                out[p] = x;
                p += 1;
            }
        };
    }
    match v.type_code() {
        BT_INT8 => copy!(|i: usize| d[i] as i8 as i32, INT8_END as i32),
        BT_INT16 => copy!(|i: usize| i16::from_le_bytes([d[2 * i], d[2 * i + 1]]) as i32, INT16_END as i32),
        BT_INT32 => copy!(|i: usize| i32::from_le_bytes([d[4 * i], d[4 * i + 1], d[4 * i + 2], d[4 * i + 3]]), INT32_END),
        _ => return None,
    }
    if p == 0 {
        // written `.`
        out[0] = 0;
        return Some(1);
    }
    if !v44 {
        let x0 = out[0];
        let phased = if p == 1 { x0 >> 1 != 0 } else { others_phased };
        if (x0 & 1 == 1) != phased {
            return None;
        }
    }
    Some(p)
}

/// One sample's GT values through their text: formatted as bcftools writes
/// them (`fmt_v44`: the BCF header's version), then read as the reader
/// reads GT (`v44`: the VCF header's), onto `out`.
fn gt_text(v: &Values<'_>, fmt_v44: bool, v44: bool, text: &mut Vec<u8>, out: &mut Vec<i32>) -> Result<usize, GtError> {
    text.clear();
    // an integer vector formats without an error
    let _ = fmt_gt(text, v, fmt_v44);
    parse_gt(text, v44, out)
}
