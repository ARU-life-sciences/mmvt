//! A typed view of one BCF record, checked as htslib 1.25's
//! `bcf_record_check` checks it: the fixed fields, the alleles, FILTER, and
//! INFO and FORMAT values as typed arrays whose missing values and
//! vector-end padding are told apart. Nothing is copied: the view borrows
//! the record's bytes (as read: the 8 length bytes, the 24 fixed ones, the
//! shared section, then the sample section).

use super::header::{BcfHeader, VCF44};
use anyhow::{Result, bail};

/// BCF value types (`BCF_BT_*`).
pub const BT_NULL: u8 = 0;
pub const BT_INT8: u8 = 1;
pub const BT_INT16: u8 = 2;
pub const BT_INT32: u8 = 3;
pub const BT_INT64: u8 = 4;
pub const BT_FLOAT: u8 = 5;
pub const BT_CHAR: u8 = 7;

/// Missing and vector-end values (`bcf_int8_missing` and so on).
pub const INT8_MISSING: i8 = i8::MIN;
pub const INT8_END: i8 = i8::MIN + 1;
pub const INT16_MISSING: i16 = i16::MIN;
pub const INT16_END: i16 = i16::MIN + 1;
pub const INT32_MISSING: i32 = i32::MIN;
pub const INT32_END: i32 = i32::MIN + 1;
/// A missing float: a signalling NaN with this bit pattern.
pub const FLOAT_MISSING: u32 = 0x7f80_0001;
/// Vector-end padding in a float array.
pub const FLOAT_END: u32 = 0x7f80_0002;

/// htslib's `bcf_type_shift`: log2 of a type's size.
#[inline]
pub(crate) fn shift(t: u8) -> usize {
    match t {
        BT_INT16 => 1,
        BT_INT32 | BT_FLOAT => 2,
        BT_INT64 => 3,
        _ => 0,
    }
}

/// `bcf_dec_typed_int1_safe`: a typed integer (its size nibble ignored, as
/// htslib does) at `at`: the value and where the next item starts.
#[inline]
pub(crate) fn dec_typed_int1(b: &[u8], at: usize) -> Option<(i32, usize)> {
    if b.len() < at + 2 {
        return None;
    }
    let t = b[at] & 0xf;
    let p = at + 1;
    match t {
        BT_INT8 => Some((b[p] as i8 as i32, p + 1)),
        BT_INT16 => Some((i16::from_le_bytes(b.get(p..p + 2)?.try_into().ok()?) as i32, p + 2)),
        BT_INT32 => Some((i32::from_le_bytes(b.get(p..p + 4)?.try_into().ok()?), p + 4)),
        _ => None,
    }
}

/// `bcf_dec_size_safe`: a typed size at `at`: the count, the type, and
/// where the values start.
#[inline]
pub(crate) fn dec_size(b: &[u8], at: usize) -> Option<(usize, u8, usize)> {
    let c = *b.get(at)?;
    let t = c & 0xf;
    if c >> 4 != 15 {
        return Some(((c >> 4) as usize, t, at + 1));
    }
    let (n, next) = dec_typed_int1(b, at + 1)?;
    (n >= 0).then_some((n as usize, t, next))
}

#[inline]
fn le16(b: &[u8], i: usize) -> i16 {
    i16::from_le_bytes([b[i], b[i + 1]])
}

#[inline]
fn le32(b: &[u8], i: usize) -> i32 {
    i32::from_le_bytes([b[i], b[i + 1], b[i + 2], b[i + 3]])
}

#[inline]
fn leu32(b: &[u8], i: usize) -> u32 {
    u32::from_le_bytes([b[i], b[i + 1], b[i + 2], b[i + 3]])
}

/// An integer from a typed array.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Int {
    Value(i32),
    /// `.`
    Missing,
    /// padding after the last value of a shorter vector
    End,
}

/// A float from a typed array.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Float {
    Value(f32),
    /// `.`
    Missing,
    /// padding after the last value of a shorter vector
    End,
}

/// The storage type of a typed array.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    /// no values (a Flag, or an empty array)
    Null,
    Int8,
    Int16,
    Int32,
    Float,
    /// bytes: a string, NUL-padded
    Char,
}

/// A typed array of values: one INFO field's, one FILTER column's, or one
/// FORMAT field's for one sample (or all samples).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Values<'a> {
    ty: u8,
    n: usize,
    data: &'a [u8],
}

impl<'a> Values<'a> {
    pub(crate) fn new(ty: u8, n: usize, data: &'a [u8]) -> Values<'a> {
        Values { ty, n, data }
    }

    /// The storage type.
    pub fn kind(&self) -> Kind {
        match self.ty {
            BT_INT8 => Kind::Int8,
            BT_INT16 => Kind::Int16,
            BT_INT32 => Kind::Int32,
            BT_FLOAT => Kind::Float,
            BT_CHAR => Kind::Char,
            _ => Kind::Null,
        }
    }

    /// htslib's type code (`BCF_BT_*`).
    pub fn type_code(&self) -> u8 {
        self.ty
    }

    /// How many values (bytes, for [`Kind::Char`]).
    pub fn len(&self) -> usize {
        self.n
    }

    pub fn is_empty(&self) -> bool {
        self.n == 0
    }

    /// The values' bytes, little-endian.
    pub fn as_bytes(&self) -> &'a [u8] {
        self.data
    }

    /// Value `i` of an integer array (None past the end, or for another type).
    #[inline]
    pub fn int(&self, i: usize) -> Option<Int> {
        if i >= self.n {
            return None;
        }
        let d = self.data;
        Some(match self.ty {
            BT_INT8 => match d[i] as i8 {
                INT8_MISSING => Int::Missing,
                INT8_END => Int::End,
                v => Int::Value(v as i32),
            },
            BT_INT16 => match le16(d, 2 * i) {
                INT16_MISSING => Int::Missing,
                INT16_END => Int::End,
                v => Int::Value(v as i32),
            },
            BT_INT32 => match le32(d, 4 * i) {
                INT32_MISSING => Int::Missing,
                INT32_END => Int::End,
                v => Int::Value(v),
            },
            _ => return None,
        })
    }

    /// Value `i` of an integer array as stored, sentinels included.
    #[inline]
    pub fn raw_int(&self, i: usize) -> Option<i32> {
        if i >= self.n {
            return None;
        }
        let d = self.data;
        match self.ty {
            BT_INT8 => Some(d[i] as i8 as i32),
            BT_INT16 => Some(le16(d, 2 * i) as i32),
            BT_INT32 => Some(le32(d, 4 * i)),
            _ => None,
        }
    }

    /// Value `i` of a float array.
    #[inline]
    pub fn float(&self, i: usize) -> Option<Float> {
        if i >= self.n || self.ty != BT_FLOAT {
            return None;
        }
        Some(match leu32(self.data, 4 * i) {
            FLOAT_MISSING => Float::Missing,
            FLOAT_END => Float::End,
            b => Float::Value(f32::from_bits(b)),
        })
    }

    /// The integers, up to the first vector end.
    pub fn ints(&self) -> impl Iterator<Item = Int> + 'a {
        let v = *self;
        (0..v.n).map(move |i| v.int(i).unwrap_or(Int::End)).take_while(|x| *x != Int::End)
    }

    /// The floats, up to the first vector end.
    pub fn floats(&self) -> impl Iterator<Item = Float> + 'a {
        let v = *self;
        (0..v.n).map(move |i| v.float(i).unwrap_or(Float::End)).take_while(|x| *x != Float::End)
    }

    /// A string's bytes, up to the first NUL.
    pub fn str(&self) -> &'a [u8] {
        let d = &self.data[..self.n.min(self.data.len())];
        match memchr::memchr(0, d) {
            Some(i) => &d[..i],
            None => d,
        }
    }
}

/// One allele of a GT value: the allele number (None for `.`) and whether
/// it is phased with the allele before it.
pub fn gt_allele(v: i32) -> (Option<u32>, bool) {
    let a = v >> 1;
    ((a > 0).then(|| (a - 1) as u32), v & 1 == 1)
}

/// An INFO field.
#[derive(Clone, Copy, Debug)]
pub struct InfoField<'a> {
    /// its number in the header's dictionary
    pub key: usize,
    pub values: Values<'a>,
}

/// A FORMAT field: `n` values of one type for each sample.
#[derive(Clone, Copy, Debug)]
pub struct FormatField<'a> {
    /// its number in the header's dictionary
    pub key: usize,
    /// values per sample (the longest sample's count; shorter ones end in vector-end padding)
    pub n: usize,
    ty: u8,
    data: &'a [u8],
    n_sample: usize,
}

impl<'a> FormatField<'a> {
    /// Sample `j`'s values.
    pub fn sample(&self, j: usize) -> Values<'a> {
        let size = self.n << shift(self.ty);
        Values { ty: self.ty, n: self.n, data: &self.data[j * size..(j + 1) * size] }
    }

    /// All samples' values, one after another.
    pub fn values(&self) -> Values<'a> {
        Values { ty: self.ty, n: self.n * self.n_sample, data: self.data }
    }

    /// The storage type.
    pub fn kind(&self) -> Kind {
        Values { ty: self.ty, n: 0, data: &[] }.kind()
    }

    pub fn type_code(&self) -> u8 {
        self.ty
    }
}

/// One BCF record, checked. See the [module docs](crate::bcf).
///
/// (The fields are the crate's so that the reader's walk over a common
/// record, which checks what [`BcfRecord::parse`] checks, can make one.)
#[derive(Clone, Copy, Debug)]
pub struct BcfRecord<'a> {
    pub(crate) raw: &'a [u8],
    pub(crate) rid: i32,
    pub(crate) pos: i64,
    pub(crate) rlen: i64,
    pub(crate) rlen_raw: i32,
    pub(crate) qual: u32,
    pub(crate) n_info: u16,
    pub(crate) n_allele: u16,
    pub(crate) n_sample: u32,
    pub(crate) n_fmt: u8,
    /// where the shared section and the samples' start
    pub(crate) shared: usize,
    pub(crate) indiv: usize,
    pub(crate) alleles: usize,
    pub(crate) filter: usize,
    pub(crate) info: usize,
}

/// One INFO or FORMAT field of a record as [`BcfRecord::parse_fields`]
/// finds it.
#[derive(Clone, Copy, Debug)]
pub(crate) struct RawField {
    /// its number in the header's dictionary
    pub(crate) key: i32,
    /// the BCF type of its values
    pub(crate) t: u8,
    /// values (per sample, for FORMAT)
    pub(crate) n: usize,
    /// where its values start in the record's bytes (every sample's, for
    /// FORMAT)
    pub(crate) off: usize,
}

/// Bytes before the shared section: two lengths and the six fixed fields.
pub(crate) const FIXED: usize = 32;

impl<'a> BcfRecord<'a> {
    /// Reads and checks one record (`raw` holds exactly its bytes), as
    /// htslib's `bcf_read` does: a malformed record, or one naming a
    /// contig, FILTER, INFO or FORMAT the header lacks, is an error. A
    /// negative `rlen` is put right as htslib does (from END, SVLEN and
    /// REF), and FORMAT fields are dropped from a record with no samples.
    pub fn parse(raw: &'a [u8], hdr: &BcfHeader) -> Result<BcfRecord<'a>> {
        BcfRecord::parse_with(raw, hdr, |_| {}, |_| {})
    }

    /// [`BcfRecord::parse`] for a record mmvt has just made itself (the
    /// VCF encoder's, or view's edits), which passes the checks: only the
    /// layout is read, not every INFO and FORMAT field. Anything odd goes
    /// through `parse` (and debug builds check the two agree).
    #[inline]
    pub(crate) fn parse_made(raw: &'a [u8], hdr: &BcfHeader) -> Result<BcfRecord<'a>> {
        let Some(r) = BcfRecord::layout(raw, hdr) else { return BcfRecord::parse(raw, hdr) };
        debug_assert!(
            BcfRecord::parse(raw, hdr).is_ok_and(|c| (c.alleles, c.filter, c.info, c.rlen, c.n_fmt)
                == (r.alleles, r.filter, r.info, r.rlen, r.n_fmt)),
            "a record mmvt made fails the checks or reads differently"
        );
        Ok(r)
    }

    /// The fixed fields and where the alleles, FILTER and INFO start,
    /// without the checks; None where something does not fit.
    #[inline]
    fn layout(raw: &'a [u8], hdr: &BcfHeader) -> Option<BcfRecord<'a>> {
        let mut r = BcfRecord::fixed(raw).ok()?;
        let b = &raw[..r.indiv];
        let (n, t, mut p) = dec_size(b, r.shared)?;
        p += n << shift(t);
        r.alleles = p;
        for _ in 0..r.n_allele {
            let (n, t, q) = dec_size(b, p)?;
            p = q + (n << shift(t));
        }
        r.filter = p;
        let (n, t, q) = dec_size(b, p)?;
        p = q + (n << shift(t));
        if p > b.len() || r.n_allele < 1 {
            return None;
        }
        r.info = p;
        r.fix_rlen(hdr);
        Some(r)
    }

    /// The fixed fields, the lengths checked.
    #[inline]
    fn fixed(raw: &'a [u8]) -> Result<BcfRecord<'a>> {
        if raw.len() < FIXED {
            bail!("a BCF record is shorter than its 32 fixed bytes");
        }
        let l_shared = leu32(raw, 0) as usize;
        let l_indiv = leu32(raw, 4) as usize;
        if l_shared < 24 {
            bail!("a BCF record's shared section is shorter than 24 bytes");
        }
        if 8 + l_shared + l_indiv != raw.len() {
            bail!("a BCF record's lengths don't add up");
        }
        let pos = leu32(raw, 12);
        let mut r = BcfRecord {
            raw,
            rid: le32(raw, 8),
            pos: if pos == u32::MAX { -1 } else { pos as i64 },
            rlen: 0,
            rlen_raw: le32(raw, 16),
            qual: leu32(raw, 20),
            n_info: u16::from_le_bytes([raw[24], raw[25]]),
            n_allele: u16::from_le_bytes([raw[26], raw[27]]),
            n_sample: leu32(raw, 28) & 0xff_ffff,
            n_fmt: raw[31],
            shared: FIXED,
            indiv: 8 + l_shared,
            alleles: 0,
            filter: 0,
            info: 0,
        };
        r.rlen = r.rlen_raw as i64;
        // htslib's silent fix for an old bcf_subset bug
        if (l_indiv == 0 || r.n_sample == 0) && r.n_fmt > 0 {
            r.n_fmt = 0;
        }
        Ok(r)
    }

    /// A negative length worked out again, as htslib does.
    #[inline]
    fn fix_rlen(&mut self, hdr: &BcfHeader) {
        if self.rlen < 0 {
            let raw = self.raw;
            self.rlen = get_rlen(
                hdr,
                self.pos,
                self.n_allele as usize,
                self.n_info as usize,
                self.n_sample as usize,
                self.n_fmt as usize,
                &raw[self.shared..self.indiv],
                &raw[self.indiv..],
            )
            .max(0);
        }
    }

    /// [`BcfRecord::parse`], handing each INFO field to `on_info` and each
    /// FORMAT field to `on_fmt` as the check walks past it (on an error,
    /// some may have been handed on already).
    #[inline]
    fn parse_with(
        raw: &'a [u8],
        hdr: &BcfHeader,
        on_info: impl FnMut(RawField),
        on_fmt: impl FnMut(RawField),
    ) -> Result<BcfRecord<'a>> {
        let mut r = BcfRecord::fixed(raw)?;
        r.check(hdr, on_info, on_fmt)?;
        r.fix_rlen(hdr);
        Ok(r)
    }

    /// `bcf_record_check`, without the GT phasing update (see
    /// [`BcfRecord::fix_for_write`]); each INFO and FORMAT field is handed
    /// to `on_info` or `on_fmt` as it is passed. Of the problems found, the
    /// first is the error, unless the walk cannot go on before the end
    /// (then that is the error).
    #[inline]
    fn check(&mut self, hdr: &BcfHeader, mut on_info: impl FnMut(RawField), mut on_fmt: impl FnMut(RawField)) -> Result<()> {
        let max_id = hdr.n_tags() as i64;
        let tag_ok = |k: i32| k >= 0 && (k as i64) < max_id && hdr.tag_name(k as usize).is_some();
        // the first problem found (only the first is reported)
        let mut first: Option<String> = None;
        macro_rules! problem {
            ($($arg:tt)*) => {
                if first.is_none() {
                    first = Some(format!($($arg)*));
                }
            };
        }
        if self.rid < 0 || hdr.contig_name(self.rid as usize).is_none() {
            problem!("contig number {} is not in the header", self.rid);
        }
        let raw = self.raw;
        let b = &raw[..self.indiv];
        let (rid, pos) = (self.rid, self.pos);
        let bad_shared = || err_at(hdr, rid, pos, "the shared section is malformed or too short");
        // ID
        let Some((n, t, mut p)) = dec_size(b, self.shared) else { return Err(bad_shared()) };
        if t != BT_CHAR {
            problem!("ID has type {t}");
        }
        p += n << shift(t);
        if p > b.len() {
            return Err(bad_shared());
        }
        self.alleles = p;
        if self.n_allele < 1 {
            problem!("there is no REF allele");
        }
        for _ in 0..self.n_allele {
            let Some((n, t, q)) = dec_size(b, p) else { return Err(bad_shared()) };
            if t != BT_CHAR {
                problem!("an allele has type {t}");
            }
            p = q + (n << shift(t));
            if p > b.len() {
                return Err(bad_shared());
            }
        }
        self.filter = p;
        let Some((n, t, q)) = dec_size(b, p) else { return Err(bad_shared()) };
        p = q;
        if n > 0 {
            let bytes = n << shift(t);
            if p + bytes > b.len() {
                return Err(bad_shared());
            }
            if !matches!(t, BT_INT8 | BT_INT16 | BT_INT32) {
                problem!("FILTER has type {t}");
            } else {
                let v = Values::new(t, n, &b[p..p + bytes]);
                for i in 0..n {
                    let k = v.raw_int(i).expect("within n");
                    if !tag_ok(k) {
                        problem!("FILTER number {k} is not in the header");
                    }
                }
            }
            p += bytes;
        }
        self.info = p;
        let valid = |t: u8, n: usize| matches!(t, BT_NULL | BT_INT8 | BT_INT16 | BT_INT32 | BT_FLOAT | BT_CHAR) && !(t == BT_NULL && n > 0);
        for _ in 0..self.n_info {
            let Some((k, q)) = dec_typed_int1(b, p) else { return Err(bad_shared()) };
            if !tag_ok(k) {
                problem!("INFO number {k} is not in the header");
            }
            let Some((n, t, q)) = dec_size(b, q) else { return Err(bad_shared()) };
            if !valid(t, n) {
                problem!("an INFO field has type {t}");
            }
            p = q + (n << shift(t));
            if p > b.len() {
                return Err(bad_shared());
            }
            on_info(RawField { key: k, t, n, off: q });
        }
        let d = &raw[self.indiv..];
        let bad_indiv = || err_at(hdr, rid, pos, "the sample section is malformed or too short");
        let mut p = 0;
        for _ in 0..self.n_fmt {
            let Some((k, q)) = dec_typed_int1(d, p) else { return Err(bad_indiv()) };
            if !tag_ok(k) {
                problem!("FORMAT number {k} is not in the header");
            }
            let Some((n, t, q)) = dec_size(d, q) else { return Err(bad_indiv()) };
            if !valid(t, n) {
                problem!("a FORMAT field has type {t}");
            }
            let ndata = n as u64 * self.n_sample as u64;
            if ndata > (i32::MAX as u64 >> shift(t)) {
                return Err(err_at(hdr, rid, pos, "a FORMAT field holds too much data"));
            }
            p = q + ((ndata as usize) << shift(t));
            if p > d.len() {
                return Err(bad_indiv());
            }
            on_fmt(RawField { key: k, t, n, off: self.indiv + q });
        }
        if let Some(e) = first {
            return Err(err_at(hdr, rid, pos, &e));
        }
        Ok(())
    }

    /// The record's bytes.
    pub fn raw(&self) -> &'a [u8] {
        self.raw
    }

    /// The view without its bytes (to keep between records; see
    /// [`BcfRecord::attach`]).
    pub(crate) fn detach(&self) -> BcfRecord<'static> {
        BcfRecord { raw: &[], ..*self }
    }

    /// The view again, over `raw`: the same bytes it was made from.
    #[inline]
    pub(crate) fn attach<'b>(&self, raw: &'b [u8]) -> BcfRecord<'b> {
        BcfRecord { raw, ..*self }
    }

    /// The contig's number in the header.
    pub fn rid(&self) -> i32 {
        self.rid
    }

    /// The position, 0-based (-1 for the telomere position 0).
    pub fn pos(&self) -> i64 {
        self.pos
    }

    /// The length on the reference (put right if the record had a negative one).
    pub fn rlen(&self) -> i64 {
        self.rlen
    }

    /// QUAL as stored (the missing value is [`FLOAT_MISSING`]).
    pub fn qual_bits(&self) -> u32 {
        self.qual
    }

    /// QUAL; None if missing.
    pub fn qual(&self) -> Option<f32> {
        (self.qual != FLOAT_MISSING).then(|| f32::from_bits(self.qual))
    }

    pub fn n_allele(&self) -> usize {
        self.n_allele as usize
    }

    pub fn n_info(&self) -> usize {
        self.n_info as usize
    }

    pub fn n_sample(&self) -> usize {
        self.n_sample as usize
    }

    /// FORMAT fields (0 if the record has no samples).
    pub fn n_fmt(&self) -> usize {
        self.n_fmt as usize
    }

    /// The shared section (ID to INFO).
    pub fn shared(&self) -> &'a [u8] {
        &self.raw[self.shared..self.indiv]
    }

    /// The sample section.
    pub fn indiv(&self) -> &'a [u8] {
        &self.raw[self.indiv..]
    }

    /// The ID column's bytes (empty for `.`).
    pub fn id(&self) -> &'a [u8] {
        let (n, t, p) = dec_size(self.raw, self.shared).expect("checked");
        &self.raw[p..p + (n << shift(t))]
    }

    /// The alleles, REF first, each as stored.
    pub fn alleles(&self) -> Alleles<'a> {
        Alleles { b: &self.raw[..self.indiv], p: self.alleles, left: self.n_allele as usize }
    }

    /// Where the alleles' bytes start and end in [`BcfRecord::raw`].
    pub(crate) fn allele_span(&self) -> (usize, usize) {
        (self.alleles, self.filter)
    }

    /// Where the INFO fields start in [`BcfRecord::raw`].
    pub(crate) fn info_start(&self) -> usize {
        self.info
    }

    /// The FILTER column: numbers in the header's dictionary.
    pub fn filters(&self) -> Values<'a> {
        let (n, t, p) = dec_size(self.raw, self.filter).expect("checked");
        Values::new(t, n, &self.raw[p..p + (n << shift(t))])
    }

    /// The INFO fields, in order.
    pub fn info(&self) -> Infos<'a> {
        Infos { b: &self.raw[..self.indiv], p: self.info, left: self.n_info as usize }
    }

    /// The FORMAT fields, in order.
    pub fn format(&self) -> Formats<'a> {
        Formats { b: &self.raw[self.indiv..], p: 0, left: self.n_fmt as usize, n_sample: self.n_sample as usize }
    }

    /// Reads and checks one record as [`BcfRecord::parse`] does, and
    /// first changes its bytes as htslib changes a record it reads (see
    /// [`BcfRecord::fix_for_write`]), so the view shows what htslib's
    /// does: for a header before VCFv4.4, the first allele of each GT is
    /// marked phased as VCF 4.4 reads it, which turns a missing first allele
    /// followed by vector-end padding into vector-end padding (formatted
    /// `.`). This is the view to format or write again.
    pub fn parse_mut(raw: &'a mut [u8], hdr: &BcfHeader) -> Result<BcfRecord<'a>> {
        let (n_fmt, fix31, rlen_fix, indiv, ns) = {
            let r = BcfRecord::parse(raw, hdr)?;
            let rlen_fix = (r.rlen != r.rlen_raw as i64).then_some(r.rlen as i32);
            (r.n_fmt, r.n_fmt != r.raw[31], rlen_fix, r.indiv, r.n_sample as usize)
        };
        if fix31 {
            raw[31] = n_fmt;
        }
        if let Some(l) = rlen_fix {
            raw[16..20].copy_from_slice(&l.to_le_bytes());
        }
        if hdr.version() < VCF44
            && n_fmt > 0
            && let Some(gt) = hdr.tag_id(b"GT")
        {
            let d = &mut raw[indiv..];
            let mut p = 0;
            for _ in 0..n_fmt {
                let Some((k, q)) = dec_typed_int1(d, p) else { break };
                let Some((n, t, q)) = dec_size(d, q) else { break };
                let Some(e) = n.checked_mul(ns).and_then(|x| x.checked_shl(shift(t) as u32)).and_then(|x| x.checked_add(q))
                else {
                    break;
                };
                if e > d.len() {
                    break;
                }
                if k as i64 == gt as i64 {
                    update_phasing(d, q, ns, n, t);
                }
                p = e;
            }
        }
        let raw: &'a [u8] = raw;
        BcfRecord::parse(raw, hdr)
    }

    /// GT's dictionary number if records read with `hdr` get htslib's
    /// phasing update (a header before VCFv4.4), for
    /// [`BcfRecord::parse_fields`].
    pub(crate) fn phasing_gt(hdr: &BcfHeader) -> Option<usize> {
        if hdr.version() < VCF44 { hdr.tag_id(b"GT") } else { None }
    }

    /// [`BcfRecord::parse_mut`] in one walk over the record instead of two,
    /// for the reader, which also gets where each INFO and FORMAT field is
    /// (`infos` and `fmts`, cleared first; FORMAT fields only if the record
    /// keeps them). `gt` is GT's dictionary number for a header before
    /// VCFv4.4 (as `hdr.tag_id(b"GT")` gives it), None otherwise. The fixes
    /// change no offsets, so the record read before them is the record
    /// after, and they are made only to a record that passes the checks.
    pub(crate) fn parse_fields(
        raw: &'a mut [u8],
        hdr: &BcfHeader,
        gt: Option<usize>,
        infos: &mut Vec<RawField>,
        fmts: &mut Vec<RawField>,
    ) -> Result<BcfRecord<'a>> {
        infos.clear();
        fmts.clear();
        let mut r = BcfRecord::parse_with(raw, hdr, |f| infos.push(f), |f| fmts.push(f))?.detach();
        if r.n_fmt != raw[31] {
            raw[31] = r.n_fmt;
        }
        if r.rlen != r.rlen_raw as i64 {
            let l = r.rlen as i32;
            raw[16..20].copy_from_slice(&l.to_le_bytes());
            (r.rlen, r.rlen_raw) = (l as i64, l);
        }
        if let Some(gt) = gt {
            // every FORMAT field named GT, as htslib's updatephasing
            let ns = r.n_sample as usize;
            let d = &mut raw[r.indiv..];
            for f in fmts.iter() {
                if f.key as i64 == gt as i64 {
                    update_phasing(d, f.off - r.indiv, ns, f.n, f.t);
                }
            }
        }
        let raw: &'a [u8] = raw;
        Ok(r.attach(raw))
    }

    /// Applies to `out`, a copy of this record's bytes, what htslib changes
    /// on reading a record before it writes it again: the FORMAT count of a
    /// record without samples set to 0, a negative `rlen` put right, and
    /// the GT phasing of [`BcfRecord::fix_indiv`].
    pub fn fix_for_write(&self, hdr: &BcfHeader, out: &mut [u8]) {
        debug_assert_eq!(out.len(), self.raw.len());
        if self.n_fmt != self.raw[31] {
            out[31] = self.n_fmt;
        }
        if self.rlen != self.rlen_raw as i64 {
            out[16..20].copy_from_slice(&(self.rlen as i32).to_le_bytes());
        }
        self.fix_indiv(hdr, &mut out[self.indiv..]);
    }

    /// For a header before VCFv4.4, marks the first allele of each GT in
    /// `indiv` (a copy of this record's sample section) phased as VCF 4.4
    /// reads it, as htslib does on reading (`updatephasing`).
    pub fn fix_indiv(&self, hdr: &BcfHeader, indiv: &mut [u8]) {
        if hdr.version() >= VCF44 || self.n_fmt == 0 {
            return;
        }
        let Some(gt) = hdr.tag_id(b"GT") else { return };
        let ns = self.n_sample as usize;
        let d = &self.raw[self.indiv..];
        let mut p = 0;
        for _ in 0..self.n_fmt {
            let (k, q) = dec_typed_int1(d, p).expect("checked");
            let (n, t, q) = dec_size(d, q).expect("checked");
            if k as i64 == gt as i64 {
                update_phasing(indiv, q, ns, n, t);
            }
            p = q + ((n * ns) << shift(t));
        }
    }
}

fn err_at(hdr: &BcfHeader, rid: i32, pos: i64, what: &str) -> anyhow::Error {
    let chrom = match usize::try_from(rid).ok().and_then(|r| hdr.contig_name(r)) {
        Some(n) => String::from_utf8_lossy(n).into_owned(),
        None => "(unknown contig)".to_string(),
    };
    anyhow::anyhow!("bad BCF record at {chrom}:{}: {what}", pos + 1)
}

/// Diploid GT values `W` bytes wide: each sample's first is phased if its
/// second is. Eight bytes at a time (one to four samples): the low bit of
/// each second value, shifted onto its first.
#[inline]
fn phase2<const W: usize>(d: &mut [u8]) {
    const fn mask(w: usize) -> u64 {
        match w {
            1 => 0x0001_0001_0001_0001,
            2 => 0x0000_0001_0000_0001,
            _ => 1,
        }
    }
    let (words, rest) = d.as_chunks_mut::<8>();
    for c in words {
        let w = u64::from_le_bytes(*c);
        *c = (w | ((w >> (8 * W)) & mask(W))).to_le_bytes();
    }
    for s in rest.chunks_exact_mut(2 * W) {
        s[0] |= s[W] & 1;
    }
}

/// htslib's `updatephasing` on the GT values starting at `at`.
pub(crate) fn update_phasing(d: &mut [u8], at: usize, samples: usize, ploidy: usize, t: u8) {
    let inc = 1usize << shift(t);
    let mut p = at;
    match ploidy {
        1 => {
            for s in d[at..at + samples * inc].chunks_exact_mut(inc) {
                if s[0] != 0 {
                    s[0] |= 1;
                }
            }
        }
        // (by the width, so each sample's two values take no bounds checks)
        2 => match inc {
            1 => phase2::<1>(&mut d[at..at + samples * 2]),
            2 => phase2::<2>(&mut d[at..at + samples * 4]),
            _ => phase2::<4>(&mut d[at..at + samples * 8]),
        },
        _ => {
            for _ in 0..samples {
                let mut all = 1u8;
                for k in 1..ploidy {
                    all &= d[p + inc * k];
                }
                // with no values (ploidy 0) htslib sets the low bit of the
                // byte after the field, inside the record or not
                if p < d.len() {
                    d[p] |= all;
                }
                p += ploidy * inc;
            }
        }
    }
}

/// The alleles of a record.
#[derive(Clone, Debug)]
pub struct Alleles<'a> {
    b: &'a [u8],
    p: usize,
    left: usize,
}

impl<'a> Iterator for Alleles<'a> {
    type Item = &'a [u8];
    fn next(&mut self) -> Option<&'a [u8]> {
        if self.left == 0 {
            return None;
        }
        self.left -= 1;
        let (n, t, q) = dec_size(self.b, self.p)?;
        let end = q + (n << shift(t));
        self.p = end;
        Some(&self.b[q..end])
    }
}

/// The INFO fields of a record.
#[derive(Clone, Debug)]
pub struct Infos<'a> {
    b: &'a [u8],
    p: usize,
    left: usize,
}

impl<'a> Iterator for Infos<'a> {
    type Item = InfoField<'a>;
    #[inline]
    fn next(&mut self) -> Option<InfoField<'a>> {
        if self.left == 0 {
            return None;
        }
        self.left -= 1;
        let (k, q) = dec_typed_int1(self.b, self.p)?;
        let (n, t, q) = dec_size(self.b, q)?;
        let end = q + (n << shift(t));
        self.p = end;
        Some(InfoField { key: k as usize, values: Values::new(t, n, &self.b[q..end]) })
    }
}

/// The FORMAT fields of a record.
#[derive(Clone, Debug)]
pub struct Formats<'a> {
    b: &'a [u8],
    p: usize,
    left: usize,
    n_sample: usize,
}

impl<'a> Iterator for Formats<'a> {
    type Item = FormatField<'a>;
    #[inline]
    fn next(&mut self) -> Option<FormatField<'a>> {
        if self.left == 0 {
            return None;
        }
        self.left -= 1;
        let (k, q) = dec_typed_int1(self.b, self.p)?;
        let (n, t, q) = dec_size(self.b, q)?;
        let end = q + ((n * self.n_sample) << shift(t));
        self.p = end;
        Some(FormatField { key: k as usize, n, ty: t, data: &self.b[q..end], n_sample: self.n_sample })
    }
}

/// Whether a symbolic ALT takes SVLEN as its length on the reference:
/// `<DEL...>`, `<DUP...>`, `<CNV...>`, `<INV...>` (htslib's
/// `svlen_on_ref_for_vcf_alt`).
fn svlen_on_ref(a: &[u8]) -> bool {
    a.len() >= 5
        && a[0] == b'<'
        && (a[4] == b'>' || a[4] == b':')
        && matches!(&a[..4], b"<CNV" | b"<DEL" | b"<DUP" | b"<INV")
        && a[a.len() - 1] == b'>'
}

/// One value of a typed array as `get_rlen` reads it: missing is 0, and
/// anything not an integer type is None (htslib's "invalid").
fn rlen_int(t: u8, d: &[u8], i: usize) -> Option<i64> {
    Some(match t {
        BT_INT8 => match *d.get(i)? as i8 {
            INT8_MISSING => 0,
            v => v as i64,
        },
        BT_INT16 => match i16::from_le_bytes(d.get(2 * i..2 * i + 2)?.try_into().ok()?) {
            INT16_MISSING => 0,
            v => v as i64,
        },
        BT_INT32 => match i32::from_le_bytes(d.get(4 * i..4 * i + 4)?.try_into().ok()?) {
            INT32_MISSING => 0,
            v => v as i64,
        },
        _ => return None,
    })
}

/// htslib 1.25's `get_rlen` on a record's shared and sample sections: how
/// much of the reference it covers, from REF, INFO/END, INFO/SVLEN (for
/// `<DEL>`-like alleles) and FORMAT/LEN (for gVCF `<*>` alleles).
#[allow(clippy::too_many_arguments)]
pub(crate) fn get_rlen(
    hdr: &BcfHeader,
    pos: i64,
    n_allele: usize,
    n_info: usize,
    n_sample: usize,
    n_fmt: usize,
    shared: &[u8],
    indiv: &[u8],
) -> i64 {
    let endid = hdr.end_id().map(|x| x as i32);
    // one bit an allele; on the stack for up to 112 alleles
    let (mut small, mut big) = ([0u8; 16], Vec::new());
    let svlenals: &mut [u8] = if 2 + n_allele / 8 <= small.len() {
        &mut small
    } else {
        big.resize(2 + n_allele / 8, 0);
        &mut big
    };
    let (mut len_ref, mut use_svlen, mut gvcf) = (0i64, false, false);
    let mut f = 0;
    let walk = (|| -> Option<usize> {
        let (n, t, q) = dec_size(shared, f)?;
        f = q + (n << shift(t));
        for i in 0..n_allele {
            let (n, t, q) = dec_size(shared, f)?;
            if i == 0 {
                len_ref = n as i64;
            } else if n > 0 && shared.get(q) == Some(&b'<') {
                let a = shared.get(q..q + n)?;
                if svlen_on_ref(a) {
                    svlenals[i >> 3] |= 1 << (i & 7);
                    use_svlen = true;
                } else if a == b"<*>" || a == b"<NON_REF>" {
                    gvcf = true;
                }
            }
            f = q + (n << shift(t));
        }
        let (n, t, q) = dec_size(shared, f)?;
        Some(q + (n << shift(t)))
    })();
    let svlenid = if use_svlen { hdr.svlen_id().map(|x| x as i32) } else { None };
    // (type, count, values) of END and SVLEN
    // (type, length, values) of END and SVLEN
    type Entry<'b> = Option<(u8, usize, &'b [u8])>;
    let (mut endinfo, mut svleninfo): (Entry, Entry) = (None, None);
    if let Some(mut f) = walk
        && (svlenid.is_some() || endid.is_some())
    {
        for _ in 0..n_info {
            let Some((id, q)) = dec_typed_int1(shared, f) else { break };
            let Some((n, t, q)) = dec_size(shared, q) else { break };
            let end = q + (n << shift(t));
            let Some(vals) = shared.get(q..end) else { break };
            if Some(id) == endid {
                endinfo = Some((t, n, vals));
                if svleninfo.is_some() || svlenid.is_none() {
                    break;
                }
            } else if Some(id) == svlenid {
                svleninfo = Some((t, n, vals));
                if endinfo.is_some() || endid.is_none() {
                    break;
                }
            }
            f = end;
        }
    }
    let lenid = if gvcf { hdr.tag_id(b"LEN").map(|x| x as i32) } else { None };
    let mut lenfmt: Option<(u8, usize, &[u8])> = None;
    if let Some(lenid) = lenid {
        let mut f = 0;
        for _ in 0..n_fmt {
            let Some((id, q)) = dec_typed_int1(indiv, f) else { break };
            let Some((n, t, q)) = dec_size(indiv, q) else { break };
            let end = q + ((n * n_sample) << shift(t));
            if id == lenid {
                lenfmt = indiv.get(q..end).map(|v| (t, n, v));
                break;
            }
            f = end;
        }
    }
    let mut end = 0i64;
    if let Some((t, n, v)) = endinfo {
        // htslib reads a single value (v1), else 0
        end = if n == 1 { rlen_int(t, v, 0).unwrap_or(0) } else { 0 };
    }
    let mut len = 0i64;
    if let Some((t, n, v)) = svleninfo {
        let mut i = 0;
        while i < n && i + 1 < n_allele {
            if svlenals[i >> 3] & (1 << ((i + 1) & 7)) != 0 {
                match rlen_int(t, v, i) {
                    Some(x) => len = len.max(x.abs()),
                    None => {
                        len = 0;
                        break;
                    }
                }
            }
            i += 1;
        }
    }
    if (svleninfo.is_none() || len == 0) && end != 0 {
        len = if end > pos { end - pos - 1 } else { 0 };
    }
    let end_svlen = pos + len + 1;
    len = 0;
    if let Some((t, n, v)) = lenfmt {
        'samples: for s in 0..n_sample {
            for j in 0..n {
                match rlen_int(t, v, s * n + j) {
                    Some(x) => len = len.max(x),
                    None => {
                        len = 0;
                        break 'samples;
                    }
                }
            }
        }
    }
    if (lenfmt.is_none() || len == 0) && end != 0 {
        len = if end > pos { end - pos } else { 0 };
    }
    let end_fmtlen = pos + len;
    let hpos = end.max(end_svlen).max(end_fmtlen);
    (hpos - pos).max(len_ref)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Eight bytes at a time, the phasing update gives what one sample at a
    /// time gives, at every width and length.
    #[test]
    fn diploid_phasing_by_words_matches_by_samples() {
        fn by_samples<const W: usize>(d: &mut [u8]) {
            for s in d.chunks_exact_mut(2 * W) {
                s[0] |= s[W] & 1;
            }
        }
        let mut seed = 0x2545_f491_4f6c_dd1du64;
        for len in 0..80 {
            let d: Vec<u8> = (0..len)
                .map(|_| {
                    seed ^= seed << 13;
                    seed ^= seed >> 7;
                    seed ^= seed << 17;
                    seed as u8
                })
                .collect();
            for w in [1, 2, 4] {
                let n = len / (2 * w) * (2 * w);
                let (mut a, mut b) = (d[..n].to_vec(), d[..n].to_vec());
                match w {
                    1 => (phase2::<1>(&mut a), by_samples::<1>(&mut b)),
                    2 => (phase2::<2>(&mut a), by_samples::<2>(&mut b)),
                    _ => (phase2::<4>(&mut a), by_samples::<4>(&mut b)),
                };
                assert_eq!(a, b, "width {w}, {n} bytes");
            }
        }
    }

    /// `updatephasing` as htslib writes it: sample by sample, index by index.
    fn update_phasing_plain(d: &mut [u8], at: usize, samples: usize, ploidy: usize, t: u8) {
        let inc = 1usize << shift(t);
        let mut p = at;
        for _ in 0..samples {
            match ploidy {
                1 => {
                    if d[p] != 0 {
                        d[p] |= 1;
                    }
                }
                2 => d[p] |= d[p + inc] & 1,
                _ => {
                    let mut all = 1u8;
                    for k in 1..ploidy {
                        all &= d[p + inc * k];
                    }
                    if p < d.len() {
                        d[p] |= all;
                    }
                }
            }
            p += ploidy * inc;
        }
    }

    /// The GT phasing update by chunks of the sample's width gives what
    /// htslib's index-by-index loop gives, for every width and ploidy.
    #[test]
    fn phasing_by_chunks_is_htslibs() {
        let mut x = 0x2545_f491_4f6c_dd1du64;
        let mut cases = 0;
        for t in [BT_INT8, BT_INT16, BT_INT32] {
            for ploidy in 0..5 {
                for samples in 0..7 {
                    for at in [0, 3] {
                        let len = at + samples * ploidy * (1 << shift(t)) + 2;
                        let d: Vec<u8> = (0..len)
                            .map(|_| {
                                x ^= x << 13;
                                x ^= x >> 7;
                                x ^= x << 17;
                                // a phased or unphased allele, missing, or End
                                [0x02, 0x03, 0x04, 0x05, 0x00, 0x01, 0x80, 0x81, x as u8][(x >> 8) as usize % 9]
                            })
                            .collect();
                        let (mut a, mut b) = (d.clone(), d);
                        update_phasing(&mut a, at, samples, ploidy, t);
                        update_phasing_plain(&mut b, at, samples, ploidy, t);
                        assert_eq!(a, b, "type {t}, ploidy {ploidy}, {samples} samples from {at}");
                        cases += 1;
                    }
                }
            }
        }
        assert_eq!(cases, 210);
    }
}
