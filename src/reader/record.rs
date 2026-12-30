//! A record as it sits in the reader's buffer, split into columns on
//! demand; or a BCF record, read from its typed values (see `bcf.rs`).

use super::bcf::BcfCtx;
use super::gt::{GT_END, Genotypes, Gt, parse_gt};
use super::value::{Field, Info};
use super::{Fmt, Loc, Meta, NO_FMT};
use crate::header::{FormatKey, Header, InfoKey, Number, Type};
use anyhow::{Result, anyhow, bail};
use super::parse::find as memchr;

/// One of two iterators.
#[derive(Clone, Debug)]
pub(crate) enum Either<L, R> {
    L(L),
    R(R),
}

impl<L: Iterator, R: Iterator<Item = L::Item>> Iterator for Either<L, R> {
    type Item = L::Item;
    #[inline]
    fn next(&mut self) -> Option<L::Item> {
        match self {
            Either::L(l) => l.next(),
            Either::R(r) => r.next(),
        }
    }
}

/// The fixed columns, found when the record is read.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Fixed {
    /// where each of CHROM..FORMAT ends (a tab or the end of the line);
    /// `ends[8]` is 0 when there is no FORMAT column (all 0 for BCF). (No
    /// column count: RecordView is copied often, and at 144 bytes the
    /// copies stay in line.)
    pub ends: [usize; 9],
    pub pos: u64,
    pub contig: Option<u32>,
}

impl Fixed {
    /// Whether there is a FORMAT column.
    #[inline]
    pub(crate) fn has_format(&self) -> bool {
        self.ends[8] != 0
    }
}

/// One record: [`Reader::next`](super::Reader::next) or
/// [`Records::next`](super::Records::next) hands it out, borrowing the
/// reader's buffer until the next call.
///
/// CHROM, POS and the number of columns are checked when the record is
/// read; everything else is read when asked for, so a record costs only
/// what is taken from it. Values are read as bcftools 1.25 reads them
/// (see the [module docs](super) for where mmvt differs). A BCF record
/// gives what the VCF line `bcftools view` writes for it gives.
#[derive(Clone, Copy)]
pub struct RecordView<'a> {
    /// the line (VCF), or the record's bytes (BCF)
    pub(crate) line: &'a [u8],
    pub(crate) f: Fixed,
    pub(crate) meta: &'a Meta,
    pub(crate) fmt: Option<&'a Fmt>,
    /// a BCF record read from its values
    pub(crate) bcf: Option<&'a BcfCtx>,
    pub(crate) line_no: u64,
    pub(crate) record_no: u64,
}

impl std::fmt::Debug for RecordView<'_> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "RecordView({}: {})", self.loc(), String::from_utf8_lossy(self.line()))
    }
}

impl<'a> RecordView<'a> {
    fn col(&self, i: usize) -> &'a [u8] {
        let start = if i == 0 { 0 } else { self.f.ends[i - 1] + 1 };
        &self.line[start..self.f.ends[i]]
    }

    /// The header the record is read with.
    pub fn header(&self) -> &'a Header {
        &self.meta.header
    }

    /// The line number in the file (1-based, header lines counted). For
    /// BCF, the line of the VCF `bcftools view` would write.
    pub fn line_no(&self) -> u64 {
        self.line_no
    }

    /// The record number (1-based; empty lines are not records).
    pub fn record_no(&self) -> u64 {
        self.record_no
    }

    /// The whole line, without its line break. For BCF, the record as
    /// `bcftools view` writes it (made when first asked for).
    pub fn line(&self) -> &'a [u8] {
        if let Some(c) = self.bcf {
            return c.text(self.line);
        }
        self.line
    }

    /// CHROM.
    pub fn chrom(&self) -> &'a [u8] {
        if let Some(c) = self.bcf {
            return self.bcf_chrom(c);
        }
        self.col(0)
    }

    /// CHROM's id in the header (as [`Header::contig_name`]); None if the
    /// header does not define it.
    pub fn contig_id(&self) -> Option<u32> {
        self.f.contig
    }

    /// POS, 1-based as written (0 for a telomere; also 0 for an empty POS,
    /// as htslib reads it).
    pub fn pos(&self) -> u64 {
        self.f.pos
    }

    /// The ID column as it is (`.` when there is none).
    pub fn id(&self) -> &'a [u8] {
        if let Some(c) = self.bcf {
            return self.bcf_id(c);
        }
        self.col(2)
    }

    /// The IDs: the ID column split at `;`, none for `.` or empty.
    pub fn ids(&self) -> impl Iterator<Item = &'a [u8]> + use<'a> {
        let c = self.id();
        let none = c == b"." || c.is_empty();
        c.split(|&b| b == b';').filter(move |_| !none)
    }

    /// REF.
    pub fn ref_allele(&self) -> &'a [u8] {
        if let Some(c) = self.bcf {
            return self.bcf_alleles(c).next().unwrap_or(b".");
        }
        self.col(3)
    }

    /// The ALT column as it is. For BCF, as `bcftools view` writes it.
    pub fn alt_column(&self) -> &'a [u8] {
        if let Some(c) = self.bcf {
            return self.bcf_column(c, 4);
        }
        self.col(4)
    }

    /// The ALT alleles, none for `.`.
    pub fn alts(&self) -> impl Iterator<Item = &'a [u8]> + use<'a> {
        if let Some(c) = self.bcf {
            return Either::R(self.bcf_alleles(c).skip(1));
        }
        let c = self.col(4);
        let none = c == b".";
        Either::L(c.split(|&b| b == b',').filter(move |_| !none))
    }

    /// REF and the ALTs.
    pub fn n_alleles(&self) -> usize {
        if let Some(c) = self.bcf {
            return self.bcf_n_alleles(c);
        }
        let c = self.col(4);
        if c == b"." { 1 } else { 2 + memchr::memchr_iter(b',', c).count() }
    }

    /// QUAL; None for `.`. Read as htslib reads it (`atof`): `30x` is 30
    /// and text that is not a number is 0. For BCF, the stored value.
    pub fn qual(&self) -> Option<f32> {
        if let Some(c) = self.bcf {
            return self.bcf_qual(c);
        }
        let c = self.col(5);
        if c == b"." { None } else { Some(super::parse::atof(c) as f32) }
    }

    /// The FILTER column as it is. For BCF, as `bcftools view` writes it.
    pub fn filter_column(&self) -> &'a [u8] {
        if let Some(c) = self.bcf {
            return self.bcf_column(c, 6);
        }
        self.col(6)
    }

    /// The FILTERs: none for `.`; otherwise the column split at `;`,
    /// after dropping one `;` at the end (as htslib does; an empty name
    /// between two `;` is kept, as htslib keeps it).
    pub fn filters(&self) -> impl Iterator<Item = &'a [u8]> + use<'a> {
        if let Some(c) = self.bcf {
            return Either::R(self.bcf_filters(c));
        }
        let c = self.col(6);
        let none = c == b".";
        let c = c.strip_suffix(b";").unwrap_or(c);
        Either::L(c.split(|&b| b == b';').filter(move |_| !none))
    }

    /// Whether FILTER `name` is set.
    pub fn has_filter(&self, name: &[u8]) -> bool {
        self.filters().any(|f| f == name)
    }

    /// FILTER is `PASS` alone.
    pub fn is_pass(&self) -> bool {
        if let Some(c) = self.bcf {
            return self.bcf_is_pass(c);
        }
        let c = self.col(6);
        c == b"PASS" || c == b"PASS;"
    }

    /// The INFO column as it is. For BCF, as `bcftools view` writes it.
    pub fn info_column(&self) -> &'a [u8] {
        if let Some(c) = self.bcf {
            return self.bcf_column(c, 7);
        }
        self.col(7)
    }

    /// Every INFO field in order, as htslib keeps them: `.` is none, empty
    /// entries (`;;`) and entries without a key (`=5`) are passed over, and
    /// a key given twice is there twice.
    pub fn info_fields(&self) -> InfoFields<'a> {
        if let Some(c) = self.bcf {
            return InfoFields { rest: b"", meta: self.meta, bcf: Some((self.line, c)), at: 0 };
        }
        let c = self.col(7);
        InfoFields { rest: if c == b"." { b"" } else { c }, meta: self.meta, bcf: None, at: 0 }
    }

    /// INFO field `name` (the first, if it is there twice).
    pub fn info(&self, name: &[u8]) -> Option<Info<'a>> {
        if let Some(c) = self.bcf {
            return self.bcf_info(c, name);
        }
        let c = self.col(7);
        if c == b"." || name.is_empty() {
            return None;
        }
        if c.len() > 64 {
            return self.info_far(c, name);
        }
        let mut rest = c;
        loop {
            let (entry, more) = match memchr(b';', rest) {
                Some(i) => (&rest[..i], Some(&rest[i + 1..])),
                None => (rest, None),
            };
            if let Some(tail) = entry.strip_prefix(name) {
                // the name as it is in the line, which outlives `name`
                let key = &entry[..name.len()];
                if tail.is_empty() {
                    return Some(self.meta.info_of(key, None));
                }
                if tail[0] == b'=' {
                    return Some(self.meta.info_of(key, Some(&tail[1..])));
                }
            }
            rest = more?;
        }
    }

    /// [`RecordView::info`] on a long INFO column (`c`): the name is
    /// searched for (memmem), and an occurrence counts where an entry starts
    /// with it and it is the entry's key. The same answer as walking the
    /// entries: every `;` ends an entry, so an occurrence after one (or at
    /// the start) is where an entry starts, and the first that is the key is
    /// the first entry with that key. A name holding `;` is no entry's key.
    fn info_far(&self, c: &'a [u8], name: &[u8]) -> Option<Info<'a>> {
        if memchr(b';', name).is_some() {
            return None;
        }
        let n = name.len();
        let mut from = 0;
        while let Some(i) = memchr::memmem::find(&c[from..], name) {
            let i = from + i;
            if i == 0 || c[i - 1] == b';' {
                let key = &c[i..i + n];
                match c.get(i + n) {
                    None | Some(b';') => return Some(self.meta.info_of(key, None)),
                    Some(b'=') => {
                        let v = &c[i + n + 1..];
                        let v = match memchr(b';', v) {
                            Some(j) => &v[..j],
                            None => v,
                        };
                        return Some(self.meta.info_of(key, Some(v)));
                    }
                    Some(_) => {}
                }
            }
            from = i + 1;
        }
        None
    }

    /// INFO field `key`.
    pub fn info_by_key(&self, key: InfoKey) -> Option<Info<'a>> {
        let id = &self.meta.header.infos.get(key.0 as usize)?.id;
        self.info(id.as_bytes())
    }

    /// Whether INFO field `name` is there (for a Flag: whether it is set).
    pub fn has_info(&self, name: &[u8]) -> bool {
        self.info(name).is_some()
    }

    /// The FORMAT column as it is (empty if there is none). For BCF, as
    /// `bcftools view` writes it.
    pub fn format_column(&self) -> &'a [u8] {
        if let Some(c) = self.bcf {
            return if self.meta.n_samples > 0 { self.bcf_column(c, 8) } else { b"" };
        }
        if self.f.has_format() { self.col(8) } else { b"" }
    }

    /// The FORMAT keys in order, without a second copy of a key (htslib
    /// drops it, with its values). None when the header has no samples
    /// (htslib then ignores FORMAT and the sample columns) or FORMAT is
    /// `.`.
    pub fn format_keys(&self) -> impl Iterator<Item = FormatField<'a>> + use<'a> {
        if let Some(c) = self.bcf {
            return Either::R(self.bcf_format_keys(c));
        }
        let fmt = self.fmt;
        Either::L(fmt.into_iter().flat_map(|f| {
            f.keys.iter().enumerate().filter(|(_, k)| !k.dup).map(move |(i, k)| FormatField {
                name: &f.text[k.start..k.end],
                key: k.key,
                ty: k.ty,
                number: k.number,
                index: i,
            })
        }))
    }

    /// Where FORMAT key `name` is in the FORMAT column (for
    /// [`Sample::field`]).
    pub fn format_index(&self, name: &[u8]) -> Option<usize> {
        if let Some(c) = self.bcf {
            return self.bcf_format_index(c, name);
        }
        let f = self.fmt?;
        f.keys.iter().position(|k| !k.dup && &f.text[k.start..k.end] == name)
    }

    /// Whether FORMAT has key `name`.
    pub fn has_format(&self, name: &[u8]) -> bool {
        self.format_index(name).is_some()
    }

    /// The number of samples (the header's).
    pub fn n_samples(&self) -> usize {
        self.meta.n_samples
    }

    pub(crate) fn err(&self, msg: impl std::fmt::Display) -> anyhow::Error {
        anyhow!("{}: {}:{}: {msg}", self.loc(), String::from_utf8_lossy(self.chrom()), self.f.pos)
    }

    /// The sample columns, after checking there are as many as the header
    /// has samples (more are ignored, as htslib ignores them).
    fn sample_text(&self) -> Result<(&'a Fmt, &'a [u8])> {
        let n = self.meta.n_samples;
        let Some(fmt) = self.fmt else {
            bail!(self.err(format_args!("no FORMAT column, but the header has {n} samples")))
        };
        if let Some(e) = &fmt.err {
            bail!(self.err(e));
        }
        if !self.f.has_format() || self.f.ends[8] >= self.line.len() {
            bail!(self.err(format_args!("no sample columns, but the header has {n} samples")));
        }
        Ok((fmt, &self.line[self.f.ends[8] + 1..]))
    }

    fn too_few(&self, got: usize) -> anyhow::Error {
        self.err(format_args!("{got} sample columns, but the header has {} samples", self.meta.n_samples))
    }

    /// Each sample's column.
    ///
    /// Fails if the record has no FORMAT column or fewer sample columns
    /// than the header has samples (counting an empty last column as
    /// missing, as htslib does), or htslib refuses its FORMAT column
    /// (a key `.`, more than 255 keys). With no samples in the header, there
    /// are none (htslib ignores FORMAT and the sample columns then); with
    /// FORMAT `.`, the samples have no fields.
    pub fn samples(&self) -> Result<Samples<'a>> {
        let n = self.meta.n_samples;
        if n == 0 {
            return Ok(Samples { rest: b"", left: 0, index: 0, fmt: None, view: *self });
        }
        if self.bcf.is_some() {
            return Ok(Samples { rest: b"", left: n, index: 0, fmt: Some(&NO_FMT), view: *self });
        }
        let (fmt, text) = self.sample_text()?;
        if !fmt.keys.is_empty() {
            // n columns: n - 1 tabs, and the last column not empty at the end
            let tabs = text.iter().filter(|&&b| b == b'\t').count();
            if tabs < n - 1 {
                return Err(self.too_few(tabs + 1));
            }
            if tabs == n - 1 && (text.is_empty() || text.ends_with(b"\t")) {
                return Err(self.too_few(n - 1));
            }
        }
        Ok(Samples { rest: text, left: n, index: 0, fmt: Some(fmt), view: *self })
    }

    /// Sample `i`'s column (counting from 0), found by scanning the
    /// columns before it.
    pub fn sample(&self, i: usize) -> Result<Option<Sample<'a>>> {
        Ok(self.samples()?.nth(i))
    }

    /// Every sample's GT, into `g` (resized as needed, so reuse one for
    /// every record): htslib's encoding, as `bcf_get_genotypes` gives it.
    /// False, with `g` empty, if FORMAT has no GT (or the header no
    /// samples).
    ///
    /// A sample whose column stops before GT has a missing GT (`.`, ploidy
    /// 1); htslib reads it as the number -65.
    pub fn genotypes(&self, g: &mut Genotypes) -> Result<bool> {
        if let Some(c) = self.bcf {
            return self.bcf_genotypes(c, g);
        }
        let n = self.meta.n_samples;
        if n == 0 {
            g.start(0, 0);
            return Ok(false);
        }
        let (fmt, text) = self.sample_text()?;
        let Some(k) = fmt.gt else {
            g.start(0, 0);
            return Ok(false);
        };
        let v44 = self.meta.v44;
        let mut stride = if g.ploidy == 0 { 2 } else { g.ploidy };
        if !self.fits(n, stride) {
            stride = 1;
        }
        g.start(n, stride);
        let mut max = 1;
        let mut p = 0;
        let len = text.len();
        for s in 0..n {
            // nothing left: this column and any after it are missing
            if p >= len {
                return Err(self.too_few(s));
            }
            let col_end = memchr(b'\t', &text[p..]).map_or(len, |i| p + i);
            let col = &text[p..col_end];
            // GT is field k of the column
            let mut field = if k == 0 {
                Some(&col[..memchr(b':', col).unwrap_or(col.len())])
            } else {
                nth_field(col, k)
            };
            // an empty GT that ends the line is left out, as htslib reads it
            if field.is_some_and(|f| f.is_empty() && col_end == len && f.as_ptr() as usize == col.as_ptr() as usize + col.len()) {
                field = None;
            }
            let row = s * stride;
            match field {
                Some(f) if stride == 2
                    && f.len() == 3
                    && f[0].is_ascii_digit()
                    && f[2].is_ascii_digit()
                    && (f[1] == b'/' || f[1] == b'|') =>
                {
                    let ph = i32::from(f[1] == b'|');
                    g.data[row] = ((f[0] - b'0') as i32 + 1) << 1 | ph;
                    g.data[row + 1] = ((f[2] - b'0') as i32 + 1) << 1 | ph;
                    max = 2;
                }
                _ => {
                    let mut one = std::mem::take(&mut g.one);
                    one.clear();
                    let ploidy = match field {
                        Some(f) => parse_gt(f, v44, &mut one)
                            .map_err(|e| self.err(format_args!("sample {}: GT '{}': {}", s + 1, String::from_utf8_lossy(f), e.message())))?,
                        None => {
                            one.push(0);
                            1
                        }
                    };
                    if ploidy > stride {
                        if !self.fits(n, ploidy) {
                            bail!(self.err(format_args!("sample {}: a ploidy of {ploidy} for {n} samples is more than mmvt holds for a line of {} bytes", s + 1, self.line.len())));
                        }
                        g.widen(ploidy, s);
                        stride = ploidy;
                    }
                    let row = s * stride;
                    g.data[row..row + ploidy].copy_from_slice(&one);
                    for x in &mut g.data[row + ploidy..row + stride] {
                        *x = GT_END;
                    }
                    max = max.max(ploidy);
                    g.one = one;
                }
            }
            p = col_end + 1;
        }
        if max < stride {
            g.narrow(max);
        }
        Ok(true)
    }

    /// Whether `n` samples of ploidy `p` are a reasonable size for this
    /// line (each allele takes at least one byte of it, but one sample of
    /// a huge ploidy would make every row that wide).
    fn fits(&self, n: usize, p: usize) -> bool {
        n.saturating_mul(p) <= self.line.len().saturating_mul(16).saturating_add(1 << 24)
    }
}

/// Field `k` (from 0) of a sample column, None if the column stops before.
#[inline]
fn nth_field(col: &[u8], k: usize) -> Option<&[u8]> {
    let mut rest = col;
    for _ in 0..k {
        rest = &rest[memchr(b':', rest)? + 1..];
    }
    Some(&rest[..memchr(b':', rest).unwrap_or(rest.len())])
}

/// The INFO fields of a record ([`RecordView::info_fields`]).
#[derive(Clone)]
pub struct InfoFields<'a> {
    rest: &'a [u8],
    meta: &'a Meta,
    /// a BCF record's bytes and entries, and the next entry
    bcf: Option<(&'a [u8], &'a BcfCtx)>,
    at: usize,
}

impl<'a> Iterator for InfoFields<'a> {
    type Item = Info<'a>;
    fn next(&mut self) -> Option<Info<'a>> {
        if let Some((rec, c)) = self.bcf {
            if self.at >= super::bcf::n_infos(c) {
                return None;
            }
            self.at += 1;
            return Some(super::bcf::info_at(self.meta, rec, c, self.at - 1));
        }
        loop {
            if self.rest.is_empty() {
                return None;
            }
            let (entry, rest) = match memchr(b';', self.rest) {
                Some(i) => (&self.rest[..i], &self.rest[i + 1..]),
                None => (self.rest, &b""[..]),
            };
            self.rest = rest;
            let (name, value) = match memchr(b'=', entry) {
                Some(i) => (&entry[..i], Some(&entry[i + 1..])),
                None => (entry, None),
            };
            if !name.is_empty() {
                return Some(self.meta.info_of(name, value));
            }
        }
    }
}

/// A FORMAT key of a record ([`RecordView::format_keys`]).
#[derive(Clone, Copy, Debug)]
pub struct FormatField<'a> {
    /// its name
    pub name: &'a [u8],
    /// its key, if the header defines it
    pub key: Option<FormatKey>,
    /// its type (String if the header does not define it)
    pub ty: Type,
    /// its Number (1 if the header does not define it)
    pub number: Number,
    /// where it is in the FORMAT column, for [`Sample::field`]
    pub index: usize,
}

/// The sample columns of a record ([`RecordView::samples`]).
#[derive(Clone)]
pub struct Samples<'a> {
    rest: &'a [u8],
    left: usize,
    index: usize,
    fmt: Option<&'a Fmt>,
    view: RecordView<'a>,
}

impl<'a> Iterator for Samples<'a> {
    type Item = Sample<'a>;
    fn next(&mut self) -> Option<Sample<'a>> {
        if self.left == 0 {
            return None;
        }
        let fmt = self.fmt?;
        if self.view.bcf.is_some() {
            self.left -= 1;
            self.index += 1;
            return Some(Sample { raw: b"", index: self.index - 1, fmt, view: self.view, at_end: false });
        }
        let (end, at_end) = match memchr(b'\t', self.rest) {
            Some(i) => (i, false),
            None => (self.rest.len(), true),
        };
        let raw = &self.rest[..end];
        self.rest = self.rest.get(end + 1..).unwrap_or(b"");
        self.left -= 1;
        self.index += 1;
        Some(Sample { raw, index: self.index - 1, fmt, view: self.view, at_end })
    }

    fn size_hint(&self) -> (usize, Option<usize>) {
        (self.left, Some(self.left))
    }
}

impl ExactSizeIterator for Samples<'_> {}

/// One sample's column ([`RecordView::samples`]).
#[derive(Clone, Copy)]
pub struct Sample<'a> {
    raw: &'a [u8],
    index: usize,
    fmt: &'a Fmt,
    view: RecordView<'a>,
    /// the column ends the line
    at_end: bool,
}

/// A sample's values, one by one ([`Sample::fields`]).
#[derive(Clone)]
pub struct SampleFields<'a> {
    s: Sample<'a>,
    rest: Option<&'a [u8]>,
    index: usize,
    loc: Loc,
}

impl<'a> Iterator for SampleFields<'a> {
    type Item = Field<'a>;
    #[inline]
    fn next(&mut self) -> Option<Field<'a>> {
        // the text first (a BCF record's samples have no FORMAT keys here),
        // which keeps the text path's loop as fast as it was
        while let Some(k) = self.s.fmt.keys.get(self.index) {
            self.index += 1;
            let raw: &'a [u8] = match self.rest {
                Some(r) => {
                    let (f, rest) = match memchr(b':', r) {
                        Some(j) => (&r[..j], Some(&r[j + 1..])),
                        None => (r, None),
                    };
                    self.rest = rest;
                    // an empty field that ends the line is left out (Sample::nth)
                    if f.is_empty() && rest.is_none() && self.s.at_end { b"." } else { f }
                }
                None => b".",
            };
            if k.dup {
                continue;
            }
            return Some(Field { raw, name: &self.s.fmt.text[k.start..k.end], ty: k.ty, k: 0, loc: self.loc, sample: self.s.index as u32, bcf: None });
        }
        let c = self.s.view.bcf?;
        let f = self.s.view.bcf_field(c, self.s.index, self.index)?;
        self.index += 1;
        Some(f)
    }
}

impl std::fmt::Debug for Sample<'_> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "Sample({}: {})", self.index, String::from_utf8_lossy(self.raw))
    }
}

impl<'a> Sample<'a> {
    /// Which sample (from 0, in the header's order).
    pub fn index(&self) -> usize {
        self.index
    }

    /// The column as it is. For BCF, as `bcftools view` writes it.
    pub fn raw(&self) -> &'a [u8] {
        if let Some(c) = self.view.bcf {
            return self.view.bcf_column(c, 9 + self.index);
        }
        self.raw
    }

    /// Field `index` of the column, None if the column stops before it.
    /// An empty field that ends the line is left out too, as htslib reads
    /// it (`0/1:` as the last column).
    fn nth(&self, index: usize) -> Option<&'a [u8]> {
        let f = nth_field(self.raw, index)?;
        let ends_line = self.at_end && f.as_ptr() as usize == self.raw.as_ptr() as usize + self.raw.len();
        if f.is_empty() && ends_line { None } else { Some(f) }
    }

    /// The value of the FORMAT key at `index` in the FORMAT column; `.`
    /// if the column stops before it. None past the last key, or for a
    /// second copy of a key.
    pub fn field(&self, index: usize) -> Option<Field<'a>> {
        if let Some(c) = self.view.bcf {
            return self.view.bcf_field(c, self.index, index);
        }
        let k = self.fmt.keys.get(index)?;
        if k.dup {
            return None;
        }
        let raw = self.nth(index).unwrap_or(b".");
        Some(Field { raw, name: &self.fmt.text[k.start..k.end], ty: k.ty, k: 0, loc: self.view.loc(), sample: self.index as u32, bcf: None })
    }

    /// The value of FORMAT key `name`; None if FORMAT does not have it.
    pub fn get(&self, name: &[u8]) -> Option<Field<'a>> {
        self.field(self.view.format_index(name)?)
    }

    /// Every value of the column in one pass, in FORMAT's order and as
    /// [`Sample::field`] gives each: the keys of
    /// [`RecordView::format_keys`], `.` past the column's end. Faster than
    /// [`Sample::field`] for each key, which scans from the column's start.
    pub fn fields(&self) -> SampleFields<'a> {
        SampleFields { s: *self, rest: Some(self.raw), index: 0, loc: self.view.loc() }
    }

    /// The GT, decoded into `buf`; None if FORMAT has no GT.
    pub fn gt<'b>(&self, buf: &'b mut Vec<i32>) -> Result<Option<Gt<'b>>> {
        if let Some(c) = self.view.bcf {
            return Ok(self.view.bcf_gt(c, self.index, buf)?.then_some(Gt(buf)));
        }
        let Some(k) = self.fmt.gt else { return Ok(None) };
        buf.clear();
        match self.nth(k) {
            Some(f) => {
                parse_gt(f, self.view.meta.v44, buf).map_err(|e| {
                    self.view.err(format_args!("sample {}: GT '{}': {}", self.index + 1, String::from_utf8_lossy(f), e.message()))
                })?;
            }
            None => buf.push(0),
        }
        Ok(Some(Gt(buf)))
    }
}

/// Reads the fixed columns of `line`: Err if there are fewer than 8 or POS
/// cannot be read (as htslib refuses them).
#[inline]
pub(crate) fn split_fixed(line: &[u8]) -> Result<Fixed, String> {
    let mut ends = [0usize; 9];
    let mut start = 0;
    for (i, e) in ends.iter_mut().enumerate() {
        match memchr(b'\t', &line[start..]) {
            Some(t) => {
                *e = start + t;
                start += t + 1;
            }
            None => {
                *e = line.len();
                if i < 7 {
                    return Err(format!("{} columns, a VCF record has at least 8", i + 1));
                }
                break;
            }
        }
    }
    let p = &line[ends[0] + 1..ends[1]];
    let pos = read_pos(p).ok_or_else(|| format!("POS '{}' is not a position", String::from_utf8_lossy(p)))?;
    Ok(Fixed { ends, pos, contig: None })
}

/// POS as htslib reads it: digits (a `+` first is allowed), at most 2^62 -
/// 1; empty is 0.
#[inline]
fn read_pos(p: &[u8]) -> Option<u64> {
    if !p.is_empty() && p.len() <= 18 && p.iter().all(u8::is_ascii_digit) {
        return Some(p.iter().fold(0u64, |n, &c| n * 10 + (c - b'0') as u64));
    }
    let (v, used, overflow) = super::parse::str2uint(p, 62);
    (used == p.len() && !overflow).then_some(v)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn positions_as_htslib_reads_them() {
        assert_eq!(read_pos(b"5"), Some(5));
        assert_eq!(read_pos(b"+5"), Some(5));
        assert_eq!(read_pos(b""), Some(0));
        assert_eq!(read_pos(b"0"), Some(0));
        assert_eq!(read_pos(b"4611686018427387903"), Some((1 << 62) - 1));
        assert_eq!(read_pos(b"4611686018427387904"), None);
        assert_eq!(read_pos(b"5x"), None);
        assert_eq!(read_pos(b"-5"), None);
    }

    /// `info(name)` on long INFO columns (searched with memmem) finds what
    /// walking the entries finds: the first entry whose key is the name, its
    /// value up to the next `;`. 3,000 seeded records, names that are
    /// prefixes of other keys or inside values, `=` in values, empty
    /// entries, Flags, and names holding `;` or `=`.
    #[test]
    fn info_by_name_on_long_columns_walks_as_entries() {
        use crate::reader::{Reader, ReaderOpts};
        let mut x = 0x9e37_79b9_7f4a_7c15u64;
        let mut rnd = |n: u64| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x % n
        };
        let pool: [&str; 12] = ["AF", "AF_afr", "AC", "AC_XX", "nhomalt", "vep", "F", "DP", "A", "AFX", "X_AF", "faf95"];
        let mut vcf = String::from("##fileformat=VCFv4.3\n");
        for (i, n) in pool.iter().enumerate() {
            let (num, ty) = if i % 3 == 0 { ("0", "Flag") } else if i % 3 == 1 { ("A", "Float") } else { (".", "String") };
            vcf.push_str(&format!("##INFO=<ID={n},Number={num},Type={ty},Description=\"x\">\n"));
        }
        vcf.push_str("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n");
        let mut cols = Vec::new();
        for r in 0..3000 {
            let mut c = String::new();
            for e in 0..3 + rnd(30) {
                if e > 0 {
                    c.push(';');
                }
                match rnd(10) {
                    0 => {}
                    1 => c.push_str(pool[rnd(12) as usize]),
                    2 => c.push_str(&format!("{}={}", pool[rnd(12) as usize], pool[rnd(12) as usize])),
                    3 => c.push_str(&format!("{}=a={}", pool[rnd(12) as usize], rnd(9))),
                    4 => c.push_str(&format!("Z{}={}", pool[rnd(12) as usize], rnd(99))),
                    _ => c.push_str(&format!("{}={}.{}", pool[rnd(12) as usize], rnd(9), rnd(999))),
                }
            }
            if c.is_empty() {
                c.push_str("DP=1");
            }
            vcf.push_str(&format!("chr1\t{}\t.\tA\tC\t.\t.\t{c}\n", r + 1));
            cols.push(c);
        }
        let walk = |c: &[u8], name: &[u8]| -> Option<(Vec<u8>, Option<Vec<u8>>)> {
            if c == b"." || name.is_empty() {
                return None;
            }
            for e in c.split(|&b| b == b';') {
                if let Some(t) = e.strip_prefix(name) {
                    if t.is_empty() {
                        return Some((name.to_vec(), None));
                    }
                    if t[0] == b'=' {
                        return Some((name.to_vec(), Some(t[1..].to_vec())));
                    }
                }
            }
            None
        };
        let mut r = Reader::from_reader(std::io::Cursor::new(vcf), &ReaderOpts::default()).unwrap();
        let (mut i, mut long, mut found) = (0, 0, 0);
        let odd: [&[u8]; 5] = [b"AF;AC", b"AF=0", b"Z", b"", b"vep;"];
        while let Some(rec) = r.next().unwrap() {
            let c = cols[i].as_bytes();
            assert_eq!(rec.info_column(), c);
            if c.len() > 64 {
                long += 1;
            }
            for name in pool.iter().map(|n| n.as_bytes()).chain(odd) {
                let got = rec.info(name).map(|f| (f.name().to_vec(), f.raw().map(<[u8]>::to_vec)));
                let want = walk(c, name);
                found += got.is_some() as usize;
                assert_eq!(got, want, "{:?} in {:?}", String::from_utf8_lossy(name), cols[i]);
            }
            i += 1;
        }
        assert_eq!(i, 3000);
        assert!(long > 1500 && found > 10_000, "{long} long, {found} found");
    }

    #[test]
    fn columns() {
        assert!(split_fixed(b"1\t2\t3\t4\t5\t6\t7").is_err());
        let f = split_fixed(b"1\t2\t3\t4\t5\t6\t7\t8").unwrap();
        assert_eq!((f.has_format(), f.ends[7]), (false, 15));
        let f = split_fixed(b"1\t2\t3\t4\t5\t6\t7\t8\tGT\t0").unwrap();
        assert_eq!((f.has_format(), f.ends[8]), (true, 18));
        assert_eq!(nth_field(b"0/1:5", 1), Some(&b"5"[..]));
        assert_eq!(nth_field(b"0/1", 1), None);
        assert_eq!(nth_field(b"0/1:", 1), Some(&b""[..]));
    }
}
