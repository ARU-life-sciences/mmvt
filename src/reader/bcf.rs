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
//! [`super::Field::raw`]. INFO text and the first eight columns need only
//! CHROM to INFO, which is formatted alone unless the whole line is made
//! already.
//!
//! A GT is copied from the record's vector; one whose values its VCF text
//! would not give back (a negative value, before VCF 4.4 a first allele
//! phased otherwise than text can say) goes through that text, sample by
//! sample.

use super::gt::{GT_END, Genotypes, GtError, parse_gt};
use super::header::VCF44;
use super::value::{Field, Info};
use super::{Loc, Meta, RecordView};
use crate::bcf::{
    BT_CHAR, BT_FLOAT, BT_INT8, BT_INT16, BT_INT32, BT_NULL, BcfHeader, BcfRecord, FIXED, Float, INT8_END,
    INT16_END, INT32_END, Int, RawField, Values, dec_size, dec_typed_int1, fmt_gt, format_record, format_samples,
    format_sites, shift, update_phasing,
};
use crate::header::{FormatKey, InfoKey, Number, Type};
use anyhow::{Result, bail};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, Mutex, OnceLock};

/// What reading a BCF needs beside the [`Header`](crate::Header): the
/// dictionary its records refer to, and its numbers as the header's keys.
pub(crate) struct BcfMeta {
    /// the header as htslib reads it (`bcf_hdr_dup` of the file's, as
    /// bcftools works on)
    pub(crate) hdr: Arc<BcfHeader>,
    /// by dictionary number: where in `tags` the INFO and FORMAT
    /// definitions of that name are (0 for neither); 4 bytes a number, as
    /// an IDX far past the others leaves millions unused
    tag_of: Vec<u32>,
    tags: Vec<(Option<Tag>, Option<Tag>)>,
    /// by contig number: the header's contig id (NO_CONTIG for none)
    contigs: Vec<u32>,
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
        let mut tag_of = vec![0; hdr.n_tags()];
        let mut tags = vec![(None, None)];
        let mut odd = false;
        for (id, t) in tag_of.iter_mut().enumerate() {
            let Some(name) = hdr.tag_name(id) else { continue };
            if name.is_empty() || name == b"." || name.iter().any(|&c| matches!(c, b';' | b'=' | b',' | b':' | b'\t' | b'\n' | b'\r' | 0)) {
                odd = true;
            }
            let info = m.infos.get(name).map(|&i| {
                let d = &m.header.infos[i as usize];
                Tag { key: i, ty: d.ty, number: d.number, gt: false }
            });
            let fmt = m.formats.get(name).map(|&i| {
                let d = &m.header.formats[i as usize];
                Tag { key: i, ty: d.ty, number: d.number, gt: name == b"GT" }
            });
            if info.is_some() || fmt.is_some() {
                *t = tags.len() as u32;
                tags.push((info, fmt));
            }
        }
        let contigs =
            (0..hdr.n_contigs()).map(|r| hdr.contig_name(r).and_then(|c| m.contigs.get(c).copied()).unwrap_or(NO_CONTIG)).collect();
        for r in 0..hdr.n_contigs() {
            if hdr.contig_name(r).is_some_and(|c| c.is_empty() || c.iter().any(|&b| matches!(b, b'\t' | b'\n' | b'\r' | 0))) {
                odd = true;
            }
        }
        let gt_phasing = if hdr.version() < VCF44 { hdr.tag_id(b"GT") } else { None };
        BcfMeta { v44: hdr.raw_version() >= VCF44, gt_phasing, hdr: Arc::new(hdr), tag_of, tags, contigs, as_text: false, odd }
    }

    /// The INFO definition of dictionary number `k`.
    #[inline]
    fn info_tag(&self, k: usize) -> Option<Tag> {
        self.tags[*self.tag_of.get(k)? as usize].0
    }

    /// The FORMAT definition of dictionary number `k`.
    #[inline]
    fn fmt_tag(&self, k: usize) -> Option<Tag> {
        self.tags[*self.tag_of.get(k)? as usize].1
    }

    /// The header's contig id of contig number `r`.
    #[inline]
    pub(crate) fn contig(&self, r: usize) -> Option<u32> {
        self.contigs.get(r).copied().filter(|&c| c != NO_CONTIG)
    }
}

/// [`BcfMeta`]'s contig id for a contig the header text does not have.
const NO_CONTIG: u32 = u32::MAX;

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
    /// every INFO and FORMAT field as the record's check found them
    raw_infos: Vec<RawField>,
    raw_fmts: Vec<RawField>,
    infos: Vec<Ent>,
    fmts: Vec<Ent>,
    /// which of `fmts` is GT, read as a genotype
    gt: Option<usize>,
    hdr: Option<Arc<BcfHeader>>,
    v44: bool,
    /// the record's samples
    ns: usize,
    /// the record as `bcftools view` writes it, made on first use
    text: OnceLock<Text>,
    /// the buffers `text` had for the record before
    spare: Mutex<Text>,
    /// CHROM to INFO alone, made on first use if `text` is not: what an
    /// INFO entry's text needs (the samples can be most of a line)
    sites: OnceLock<Text>,
    /// the buffers `sites` had for the record before
    spare_sites: Mutex<Text>,
    /// `text` or `sites` is made for the record
    made: AtomicBool,
}

/// A record's VCF text, and where its columns and INFO entries end, so a
/// sample's or an entry's text is found without a walk along the line
/// (which made reading every sample's text quadratic in the samples).
#[derive(Default)]
struct Text {
    line: Vec<u8>,
    /// where each column ends: at its tab, the last at the line's end
    cols: Vec<usize>,
    /// where each INFO entry ends in `line`: at its `;`, the last at the
    /// column's end
    infos: Vec<usize>,
}

impl Text {
    /// Finds the columns and INFO entries of `line`.
    fn index(&mut self) {
        let line = &self.line;
        self.cols.clear();
        self.cols.extend(memchr::memchr_iter(b'\t', line));
        self.cols.push(line.len());
        let (a, b) = if self.cols.len() > 7 { (self.cols[6] + 1, self.cols[7]) } else { (line.len(), line.len()) };
        self.infos.clear();
        self.infos.extend(memchr::memchr_iter(b';', &line[a..b]).map(|p| a + p));
        self.infos.push(b);
    }

    /// Column `i` (from 0), as `line.split(|&c| c == b'\t').nth(i)` gives
    /// it; empty past the last.
    #[inline]
    fn column(&self, i: usize) -> &[u8] {
        match self.cols.get(i) {
            Some(&e) => &self.line[if i == 0 { 0 } else { self.cols[i - 1] + 1 }..e],
            None => b"",
        }
    }

    /// INFO entry `k` (from 0), as splitting column 7 at `;` gives it.
    #[inline]
    fn info(&self, k: usize) -> Option<&[u8]> {
        let e = *self.infos.get(k)?;
        let s = if k > 0 {
            self.infos[k - 1] + 1
        } else if self.cols.len() > 7 {
            self.cols[6] + 1
        } else {
            self.line.len()
        };
        Some(&self.line[s..e])
    }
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
/// table beats memchr's set-up), and for the alleles' bytes in
/// [`BcfCtx::fill`].
const TAB: u8 = 1;
const COMMA: u8 = 2;
const SEMI: u8 = 4;
const COLON: u8 = 8;
const NUL: u8 = 16;
/// A byte without which no allele prints as `.`: `.` itself, and the size
/// bytes of an empty string (`0x07`) and of a long one (`0xf7`, whose
/// size follows).
const DOT: u8 = 32;
static CLASS: [u8; 256] = {
    let mut t = [0u8; 256];
    t[b'\t' as usize] = TAB;
    t[b'\n' as usize] = TAB;
    t[b'\r' as usize] = TAB;
    t[b',' as usize] = COMMA;
    t[b';' as usize] = SEMI;
    t[b':' as usize] = COLON;
    t[0] = NUL;
    t[b'.' as usize] = DOT;
    t[0x07] = DOT;
    t[0xf7] = DOT;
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

/// A typed size at `p` (the count, the type, where the values start), as
/// [`dec_size`] reads it, with the one-byte form in line.
#[inline(always)]
fn size_at(b: &[u8], p: usize) -> Option<(usize, u8, usize)> {
    let c = *b.get(p)?;
    if c < 0xf0 { Some(((c >> 4) as usize, c & 0xf, p + 1)) } else { dec_size(b, p) }
}

/// A typed integer at `p` (a dictionary number), as [`dec_typed_int1`]
/// reads it, with the int8 form in line.
#[inline(always)]
fn key_at(b: &[u8], p: usize) -> Option<(i32, usize)> {
    if b.get(p)? & 0xf == BT_INT8 {
        return Some((*b.get(p + 1)? as i8 as i32, p + 2));
    }
    dec_typed_int1(b, p)
}

/// Whether a field with no values may have BCF type `t` (as
/// `bcf_record_check` allows).
#[inline(always)]
fn valid_empty(t: u8) -> bool {
    matches!(t, BT_NULL | BT_INT8 | BT_INT16 | BT_INT32 | BT_FLOAT | BT_CHAR)
}

/// Whether alleles (`n`, from `p` in `b`, checked) make VCF text read the
/// record otherwise: a separator in one, or an ALT that prints as `.`. The
/// same test as [`BcfCtx::fill`]'s.
fn alleles_split(b: &[u8], mut p: usize, n: usize) -> bool {
    let mut text = false;
    for i in 0..n {
        let Some((len, t, q)) = dec_size(b, p) else { return true };
        let end = q + (len << shift(t));
        let Some(a) = b.get(q..end) else { return true };
        if splits(allele(a), if i == 0 { b'\t' } else { b',' }) || (n == 2 && i == 1 && is_dot(a)) {
            text = true;
        }
        p = end;
    }
    text
}

impl BcfCtx {
    /// Reads and checks `raw` (one record's bytes) as htslib does, finding
    /// its INFO and FORMAT fields as it goes ([`BcfRecord::parse_fields`]).
    #[inline]
    pub(crate) fn parse<'r>(&mut self, raw: &'r mut [u8], bm: &BcfMeta) -> Result<BcfRecord<'r>> {
        BcfRecord::parse_fields(raw, &bm.hdr, bm.gt_phasing, &mut self.raw_infos, &mut self.raw_fmts)
    }

    /// The common record in one walk: checked as [`BcfCtx::parse`] checks
    /// it, with `n_samples` samples, readable from its values as
    /// [`BcfCtx::fill`] decides it, and kept ([`BcfCtx::set`]; the view is
    /// [`BcfCtx::record`] over `raw`). Anything else (an error, a record to
    /// read through its text, a negative `rlen`, a FORMAT count to drop, a
    /// field given twice) gives None and is left untouched, for `parse` and
    /// `fill` to give what they give.
    #[inline]
    pub(crate) fn fast(&mut self, raw: &mut [u8], bm: &BcfMeta, n_samples: usize) -> Option<()> {
        if bm.as_text || bm.odd || raw.len() < FIXED {
            return None;
        }
        let u32_at = |i: usize| u32::from_le_bytes([raw[i], raw[i + 1], raw[i + 2], raw[i + 3]]);
        let (l_shared, l_indiv) = (u32_at(0) as usize, u32_at(4) as usize);
        let rid = u32_at(8) as i32;
        let pos = u32_at(12);
        let rlen_raw = u32_at(16) as i32;
        let qual = u32_at(20);
        let n_info = u16::from_le_bytes([raw[24], raw[25]]);
        let n_allele = u16::from_le_bytes([raw[26], raw[27]]);
        let n_sample = u32_at(28) & 0xff_ffff;
        let n_fmt = raw[31];
        let ns = n_sample as usize;
        if l_shared < 24
            || 8 + l_shared + l_indiv != raw.len()
            || rlen_raw < 0
            || n_allele == 0
            || ns != n_samples
            || (n_fmt > 0 && (l_indiv == 0 || ns == 0))
            || rid < 0
            || bm.hdr.contig_name(rid as usize).is_none()
        {
            return None;
        }
        let indiv = 8 + l_shared;
        let b: &[u8] = &raw[..indiv];
        // ID
        let (n, t, q) = size_at(b, FIXED)?;
        let alleles = q.checked_add(n)?;
        if t != BT_CHAR || alleles > b.len() || splits_c(&b[q..alleles], TAB) {
            return None;
        }
        let mut p = alleles;
        for _ in 0..n_allele {
            let (n, t, q) = size_at(b, p)?;
            p = q.checked_add(n)?;
            if t != BT_CHAR || p > b.len() {
                return None;
            }
        }
        let filter = p;
        if b[alleles..filter].iter().any(|&c| CLASS[c as usize] & (TAB | COMMA | DOT) != 0)
            && alleles_split(b, alleles, n_allele as usize)
        {
            return None;
        }
        let (n, t, q) = size_at(b, p)?;
        p = q;
        if n > 0 {
            let bytes = n << shift(t);
            if !matches!(t, BT_INT8 | BT_INT16 | BT_INT32) || p.checked_add(bytes)? > b.len() {
                return None;
            }
            let v = Values::new(t, n, &b[p..p + bytes]);
            for i in 0..n {
                let k = v.raw_int(i)?;
                if k < 0 || bm.hdr.tag_name(k as usize).is_none() {
                    return None;
                }
            }
            p += bytes;
        }
        let info = p;
        // a field the header defines as INFO (or FORMAT) has a dictionary
        // number htslib knows; one it does not is an error or text
        self.infos.clear();
        for _ in 0..n_info {
            let (k, q) = key_at(b, p)?;
            let (n, t, q) = size_at(b, q)?;
            let end = q.checked_add(n << shift(t))?;
            if end > b.len() {
                return None;
            }
            let tag = bm.info_tag(usize::try_from(k).ok()?)?;
            if if n > 0 { !info_straight(tag.ty, t, &b[q..end]) } else { !valid_empty(t) } {
                return None;
            }
            self.infos.push(Ent { dict: k as u32, key: tag.key, ty: tag.ty, number: tag.number, bt: t, n, off: q });
            p = end;
        }
        self.fmts.clear();
        self.gt = None;
        let d = &raw[indiv..];
        let mut p = 0;
        for _ in 0..n_fmt {
            let (k, q) = key_at(d, p)?;
            let (n, t, q) = size_at(d, q)?;
            let ndata = n as u64 * ns as u64;
            if ndata > (i32::MAX as u64 >> shift(t)) {
                return None;
            }
            let end = q + ((ndata as usize) << shift(t));
            if end > d.len() {
                return None;
            }
            let tag = bm.fmt_tag(usize::try_from(k).ok()?)?;
            if self.fmts.iter().any(|e| e.dict == k as u32) {
                return None;
            }
            if n == 0 {
                if tag.gt || tag.ty == Type::Flag || !valid_empty(t) {
                    return None;
                }
            } else if tag.gt {
                if tag.ty != Type::String || !matches!(t, BT_INT8 | BT_INT16 | BT_INT32) {
                    return None;
                }
                self.gt = Some(self.fmts.len());
            } else if !fmt_straight(tag.ty, t, n, &d[q..end]) {
                return None;
            }
            self.fmts.push(Ent { dict: k as u32, key: tag.key, ty: tag.ty, number: tag.number, bt: t, n, off: indiv + q });
            p = end;
        }
        if n_fmt == 1 && self.gt.is_none() {
            let v = self.fmts[0].sample(raw, ns - 1);
            if matches!(v.int(0), Some(Int::End)) || matches!(v.float(0), Some(Float::End)) {
                return None;
            }
        }
        // accepted: what parse changes, then what fill and set keep
        if bm.gt_phasing.is_some()
            && let Some(g) = self.gt
        {
            // the one FORMAT field named GT (a second is not accepted)
            let e = self.fmts[g];
            update_phasing(&mut raw[indiv..], e.off - indiv, ns, e.n, e.bt);
        }
        self.drop_text();
        self.ns = ns;
        self.rec = Some(BcfRecord {
            raw: &[],
            rid,
            pos: if pos == u32::MAX { -1 } else { pos as i64 },
            rlen: rlen_raw as i64,
            rlen_raw,
            qual,
            n_info,
            n_allele,
            n_sample,
            n_fmt,
            shared: FIXED,
            indiv,
            alleles,
            filter,
            info,
        });
        if self.hdr.is_none() {
            self.hdr = Some(bm.hdr.clone());
            self.v44 = bm.v44;
        }
        Some(())
    }

    /// Takes `rec` (just [`BcfCtx::parse`]d) as the thread's record: finds
    /// its INFO and FORMAT values. True if it must be read through its text.
    pub(crate) fn fill(&mut self, rec: &BcfRecord<'_>, bm: &BcfMeta) -> bool {
        self.drop_text();
        self.infos.clear();
        self.fmts.clear();
        self.gt = None;
        let raw = rec.raw();
        let mut text = false;
        // ID and alleles VCF text would split or read otherwise
        if splits_c(rec.id(), TAB) {
            text = true;
        }
        // no separator in the alleles' bytes (sizes included), and nothing
        // that could print as `.`, is the common case; otherwise look
        // allele by allele
        let (a0, a1) = rec.allele_span();
        if raw[a0..a1].iter().any(|&b| CLASS[b as usize] & (TAB | COMMA | DOT) != 0) {
            for (i, a) in rec.alleles().enumerate() {
                let a = allele(a);
                if splits(a, if i == 0 { b'\t' } else { b',' }) {
                    text = true;
                }
            }
            if rec.n_allele() == 2 && rec.alleles().nth(1).is_some_and(is_dot) {
                // ALT `.` is no ALT to VCF text
                text = true;
            }
        }
        for f in &self.raw_infos {
            let Some(tag) = usize::try_from(f.key).ok().and_then(|k| bm.info_tag(k)) else {
                text = true;
                continue;
            };
            if f.n > 0 && !info_straight(tag.ty, f.t, &raw[f.off..f.off + (f.n << shift(f.t))]) {
                text = true;
            }
            self.infos.push(Ent { dict: f.key as u32, key: tag.key, ty: tag.ty, number: tag.number, bt: f.t, n: f.n, off: f.off });
        }
        let ns = rec.n_sample();
        self.ns = ns;
        if ns > 0 && rec.n_fmt() > 0 {
            for f in &self.raw_fmts {
                let (k, n, t) = (f.key as u32, f.n, f.t);
                let Some(tag) = bm.fmt_tag(k as usize) else {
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
                } else if !fmt_straight(tag.ty, t, n, &raw[f.off..f.off + ((n << shift(t)) * ns)]) {
                    text = true;
                }
                self.fmts.push(Ent { dict: k, key: tag.key, ty: tag.ty, number: tag.number, bt: t, n, off: f.off });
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
        &self.indexed(rec).line
    }

    /// Keeps the buffers of the record before's text for the next.
    #[inline]
    fn drop_text(&mut self) {
        // most records make no text: one load
        if std::mem::take(self.made.get_mut()) {
            self.drop_made();
        }
    }

    #[cold]
    fn drop_made(&mut self) {
        if let Some(v) = self.text.take() {
            *self.spare.get_mut().unwrap_or_else(|e| e.into_inner()) = v;
        }
        if let Some(v) = self.sites.take() {
            *self.spare_sites.get_mut().unwrap_or_else(|e| e.into_inner()) = v;
        }
    }

    /// The record's first eight columns (CHROM to INFO) as text, with its
    /// columns and INFO entries found: [`BcfCtx::indexed`] if made already,
    /// else those columns alone, which read as the line's do (the samples
    /// follow them after a tab).
    fn sites<'a>(&'a self, rec: &'a [u8]) -> &'a Text {
        if let Some(t) = self.text.get() {
            return t;
        }
        self.sites.get_or_init(|| {
            let mut v = std::mem::take(&mut *self.spare_sites.lock().unwrap_or_else(|e| e.into_inner()));
            v.line.clear();
            if let (Some(r), Some(h)) = (&self.rec, self.hdr.as_deref()) {
                // a record read from its values formats without an error
                let _ = format_sites(&r.attach(rec), h, &mut v.line);
            }
            v.index();
            self.made.store(true, Ordering::Relaxed);
            v
        })
    }

    /// [`BcfCtx::text`] with its columns found.
    fn indexed<'a>(&'a self, rec: &'a [u8]) -> &'a Text {
        self.text.get_or_init(|| {
            let mut v = std::mem::take(&mut *self.spare.lock().unwrap_or_else(|e| e.into_inner()));
            v.line.clear();
            if let (Some(r), Some(h)) = (&self.rec, self.hdr.as_deref()) {
                // a record read from its values formats without an error
                let r = r.attach(rec);
                match self.sites.get() {
                    // CHROM to INFO made already: the samples follow them
                    Some(s) => {
                        v.line.extend_from_slice(&s.line);
                        let _ = format_samples(&r, h, &mut v.line);
                    }
                    None => {
                        let _ = format_record(&r, h, &mut v.line);
                    }
                }
            }
            v.index();
            self.made.store(true, Ordering::Relaxed);
            v
        })
    }

    /// Column `i` (from 0) of the record as text (`rec`: its bytes).
    #[inline]
    pub(crate) fn column<'a>(&'a self, rec: &'a [u8], i: usize) -> &'a [u8] {
        if i < 8 { self.sites(rec).column(i) } else { self.indexed(rec).column(i) }
    }

    #[inline]
    pub(crate) fn record<'a>(&self, rec: &'a [u8]) -> BcfRecord<'a> {
        self.rec.as_ref().expect("a BCF record").attach(rec)
    }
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
    #[inline]
    pub(crate) fn new(rec: &'a [u8], ctx: &'a BcfCtx, k: usize) -> BcfRef<'a> {
        BcfRef { rec, ctx, k }
    }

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
        let entry = self.ctx.sites(self.rec).info(self.k)?;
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
        // a sample's column is past the first eight: the whole line's
        let col = self.ctx.indexed(self.rec).column(9 + j);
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

/// INFO entry `i` of the record.
pub(crate) fn info_at<'a>(meta: &'a Meta, rec: &'a [u8], c: &'a BcfCtx, i: usize) -> Info<'a> {
    let e = &c.infos[i];
    let name = bcf_meta(meta).hdr.tag_name(e.dict as usize).unwrap_or(b"");
    Info { name, key: Some(InfoKey(e.key)), value: Some(rec), ty: e.ty, number: e.number, bcf: Some(c), k: i as u32 }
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
        c.column(self.line, i)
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
        Some(Field { raw: self.line, name, ty: e.ty, k: i as u16, loc: self.loc(), sample: j as u32, bcf: Some(c) })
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
        if self.meta.bcf.is_some() { Loc::record(self.record_no) } else { Loc::line(self.line_no) }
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

#[cfg(test)]
mod tests {
    use super::*;

    /// An IDX far past the header's others (a fuzzed BCF had IDX=16666665)
    /// leaves every number below it unused: they cost 4 bytes each, where
    /// two tables of `Option<Tag>` took 32 (a 4 KB file needed 635 MB).
    #[test]
    fn a_far_idx_costs_four_bytes_a_number() {
        let text = b"##fileformat=VCFv4.3\n##contig=<ID=chr1,length=1000>\n\
##INFO=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n\
##INFO=<ID=FAR,Number=1,Type=Integer,Description=\"far\",IDX=1000000>\n\
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\n";
        let hdr = BcfHeader::parse(text).unwrap();
        let parsed = super::super::header::parse(&hdr.meta_text(false), &hdr.columns_text()).unwrap();
        let bm = BcfMeta::new(hdr, &Meta::new(parsed));
        // DP, FAR and GT (the next number after FAR); PASS is no INFO or FORMAT
        assert_eq!(bm.tag_of.len(), 1_000_002);
        assert_eq!(bm.tag_of.iter().filter(|&&t| t != 0).count(), 3);
        assert_eq!(bm.tags.len(), 4);
        assert_eq!(bm.info_tag(1_000_000).map(|t| t.ty), Some(Type::Integer));
        assert!(bm.fmt_tag(1_000_000).is_none());
        assert_eq!(bm.fmt_tag(1_000_001).map(|t| t.gt), Some(true));
        assert!(bm.info_tag(999_999).is_none() && bm.info_tag(2_000_000).is_none());
    }

    /// A BCF record's columns and INFO entries come from an index of its
    /// text, made once: reading each of 3,202 samples' text by splitting
    /// the line again took 36 s for 300 records of 1000 Genomes raw calls.
    /// The index gives the slices splitting gives.
    #[test]
    fn text_index_gives_what_splitting_gives() {
        let lines: [&[u8]; 9] = [
            b"",
            b"chr1",
            b"chr1\t5\t.\tA\tC\t.\tPASS",
            b"chr1\t5\t.\tA\tC\t.\tPASS\t",
            b"chr1\t5\t.\tA\tC\t.\tPASS\tDP=3;AF=0.5;DB\tGT:AD\t0|1:1,2\t./.:.\n",
            b"chr1\t5\t.\tA\tC\t.\tPASS\t.\tGT\t0\n",
            b"c\t1\t.\tA\tC\t.\t.\t;;X=1;\tGT\t\t\t\n",
            b"\t\t\t\t\t\t\t\t\t",
            b"c\t1\t.\tA\tC\t.\t.\tA=1\tGT:DP\t0/1:3\t1/1",
        ];
        for line in lines {
            let mut t = Text { line: line.to_vec(), ..Text::default() };
            t.index();
            let split = |i: usize| line.split(|&c| c == b'\t').nth(i).unwrap_or(b"");
            for i in 0..14 {
                assert_eq!(t.column(i), split(i), "column {i} of {:?}", String::from_utf8_lossy(line));
            }
            for k in 0..6 {
                assert_eq!(t.info(k), split(7).split(|&c| c == b';').nth(k), "INFO entry {k} of {:?}", String::from_utf8_lossy(line));
            }
        }
    }

    /// What a record leaves in a [`BcfCtx`] for its views.
    fn state(c: &BcfCtx) -> String {
        format!("{:?} {:?} {:?} {:?} {} {}", c.rec, c.infos, c.fmts, c.gt, c.ns, c.v44)
    }

    /// The one walk ([`BcfCtx::fast`]) takes a record only when the general
    /// path (check, then fill) reads it from its values, and leaves what that
    /// path leaves: the same bytes (GT phasing for VCFv4.3) and the same
    /// fields. A record it does not take (an error, or one read through its
    /// text) is left as it was. Over the BCF fixtures and 80 seeded
    /// corruptions of each record.
    #[test]
    fn fast_path_takes_only_what_the_general_path_reads_from_values() {
        let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/bcf");
        let mut x = 0x9e37_79b9_7f4a_7c15u64;
        let mut rnd = move |n: usize| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            (x % n as u64) as usize
        };
        // bytes that change a size, a type, a key or a separator
        const ODD: [u8; 16] = [0, 1, 7, 0x0f, 0x10, 0x11, 0x17, 0x80, 0x81, 0xf0, 0xf1, 0xff, b'\t', b',', b'.', b':'];
        let (mut taken, mut left, mut taken_odd) = (0usize, 0usize, 0usize);
        for name in ["in.bcf", "v44.bcf", "expected.w.bcf", "expected.v44.w.bcf"] {
            let mut r = crate::bcf::BcfReader::open(&dir.join(name), 1, 1 << 16).unwrap();
            let hdr = r.header().dup().unwrap();
            let parsed = super::super::header::parse(&hdr.meta_text(false), &hdr.columns_text()).unwrap();
            let meta = Meta::new(parsed);
            let bm = BcfMeta::new(hdr, &meta);
            assert!(!bm.odd && !bm.as_text);
            let (mut fast, mut general) = (BcfCtx::default(), BcfCtx::default());
            let mut agree = |raw: &[u8], ns: usize| -> bool {
                let (mut a, mut b) = (raw.to_vec(), raw.to_vec());
                if fast.fast(&mut a, &bm, ns).is_none() {
                    assert_eq!(a, raw, "{name}: a record the one walk leaves is left as it was");
                    return false;
                }
                let rec = general.parse(&mut b, &bm).unwrap_or_else(|e| panic!("{name}: the one walk took a record htslib refuses: {e:#}"));
                assert_eq!(rec.n_sample(), ns);
                assert!(!general.fill(&rec, &bm), "{name}: the one walk took a record to read through its text");
                general.set(&rec, &bm);
                assert_eq!(a, b, "{name}: the same bytes after");
                assert_eq!(state(&fast), state(&general), "{name}");
                true
            };
            while let Some(chunk) = r.next_chunk().unwrap() {
                for rec in crate::bcf::records(&chunk) {
                    if agree(rec, meta.n_samples) { taken += 1 } else { left += 1 }
                    assert!(!agree(rec, meta.n_samples + 1), "{name}: a sample count the header lacks");
                    for i in 0..80 {
                        let mut m = rec.to_vec();
                        for _ in 0..1 + i % 2 {
                            // mostly past the lengths, where a change is not just an error
                            let p = if rnd(4) == 0 { rnd(m.len()) } else { 8 + rnd(m.len() - 8) };
                            m[p] = if rnd(2) == 0 { ODD[rnd(ODD.len())] } else { rnd(256) as u8 };
                        }
                        if agree(&m, meta.n_samples) { taken_odd += 1 } else { left += 1 }
                    }
                }
            }
        }
        // both ways are tested (the fixtures' records are all taken)
        assert!(taken >= 200 && left >= 1000 && taken_odd >= 1000, "{taken} taken, {left} left, {taken_odd} corrupted taken");
    }
    /// An INFO entry's text and the first eight columns come from CHROM to
    /// INFO formatted alone, without the samples (which made reading a
    /// String INFO of 300 records of 3,202 samples format every GT), and
    /// read as the whole line's do. Over the BCF fixtures' records.
    #[test]
    fn sites_text_reads_as_the_line() {
        let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/bcf");
        let (mut records, mut entries, mut with_samples) = (0usize, 0usize, 0usize);
        for name in ["in.bcf", "v44.bcf", "expected.w.bcf", "expected.v44.w.bcf"] {
            let mut r = crate::bcf::BcfReader::open(&dir.join(name), 1, 1 << 16).unwrap();
            let hdr = r.header().dup().unwrap();
            let parsed = super::super::header::parse(&hdr.meta_text(false), &hdr.columns_text()).unwrap();
            let meta = Meta::new(parsed);
            let bm = BcfMeta::new(hdr, &meta);
            let mut c = BcfCtx::default();
            while let Some(chunk) = r.next_chunk().unwrap() {
                for raw in crate::bcf::records(&chunk) {
                    let mut b = raw.to_vec();
                    let Ok(rec) = c.parse(&mut b, &bm) else { continue };
                    if c.fill(&rec, &bm) {
                        continue;
                    }
                    c.set(&rec, &bm);
                    let read = |c: &BcfCtx| -> (Vec<Vec<u8>>, Vec<Option<Vec<u8>>>) {
                        let cols = (0..8).map(|i| c.column(&b, i).to_vec()).collect();
                        let infos = (0..c.infos.len()).map(|k| BcfRef { rec: &b, ctx: c, k }.info_raw().map(<[u8]>::to_vec)).collect();
                        (cols, infos)
                    };
                    let alone = read(&c);
                    assert!(c.text.get().is_none() && c.sites.get().is_some(), "{name}: the samples are not formatted");
                    let sites = c.sites.get().unwrap().line.clone();
                    // the whole line, made after CHROM to INFO, is the record's
                    let line = c.text(&b).to_vec();
                    let mut whole = Vec::new();
                    format_record(&c.record(&b), &bm.hdr, &mut whole).unwrap();
                    assert_eq!(line, whole, "{name}");
                    let mut eight = Vec::new();
                    format_sites(&c.record(&b), &bm.hdr, &mut eight).unwrap();
                    assert_eq!(sites, eight, "{name}");
                    assert!(line.starts_with(&sites) && matches!(line.get(sites.len()), None | Some(b'\t')), "{name}");
                    with_samples += usize::from(line.len() > sites.len());
                    assert_eq!(alone, read(&c), "{name}: {}", String::from_utf8_lossy(&line));
                    records += 1;
                    entries += alone.1.iter().filter(|e| e.is_some()).count();
                    c.drop_text();
                }
            }
        }
        assert!(records >= 200 && entries >= 200 && with_samples >= 100, "{records} records, {entries} entries, {with_samples} with samples");
    }
}
