//! Typed values from INFO and FORMAT, read as htslib 1.25 reads them.
//!
//! INFO values never fail: a number htslib cannot read is missing, and
//! text after a number is ignored (`DP=12abc` is 12), as in htslib.
//! FORMAT values fail where htslib fails (`DP=1.5` for an Integer, `x` for
//! a Float), and an empty Float is 0, as in htslib.
//!
//! A BCF record's values come typed: they are read as the reader reads
//! the VCF text `bcftools view` writes for them (see `bcf.rs`), so text
//! notions such as `12abc` have nothing to apply to, and nothing fails.

use super::Loc;
use super::bcf::{BcfCtx, BcfRef, fmt_str};
use crate::bcf::{BT_FLOAT, BT_INT8, BT_INT16, BT_INT32, FLOAT_END, FLOAT_MISSING, Float, INT8_END, INT8_MISSING, INT16_END, INT16_MISSING, INT32_END, Int, Values};
use super::parse::{MAX_INT, MIN_INT, plain_decimal, str2int, strtod};
use crate::header::{InfoKey, Number, Type};
use anyhow::{Result, anyhow};

/// An INFO field of a record: [`RecordView::info`](super::RecordView::info)
/// or [`RecordView::info_fields`](super::RecordView::info_fields).
///
/// The typed accessors return None when the field's type is another one;
/// an INFO tag the header does not define is a String (htslib's
/// assumption), with no key.
#[derive(Clone, Copy, Debug)]
pub struct Info<'a> {
    pub(crate) name: &'a [u8],
    pub(crate) key: Option<InfoKey>,
    /// the text after `=`; for BCF, the record's bytes
    pub(crate) value: Option<&'a [u8]>,
    pub(crate) ty: Type,
    pub(crate) number: Number,
    /// a BCF record's entry `k` (the text path is hot: no wider)
    pub(crate) bcf: Option<&'a BcfCtx>,
    pub(crate) k: u32,
}

impl<'a> Info<'a> {
    /// The tag (`DP`).
    pub fn name(&self) -> &'a [u8] {
        self.name
    }

    /// Its key, if the header defines it.
    pub fn key(&self) -> Option<InfoKey> {
        self.key
    }

    /// The type the header gives it (String if undefined).
    pub fn ty(&self) -> Type {
        self.ty
    }

    /// The Number the header gives it (`1` if undefined).
    pub fn number(&self) -> Number {
        self.number
    }

    /// The text after `=`; None for a tag without `=` (a flag, or `DP` on
    /// its own, which htslib keeps). For BCF, as `bcftools view` writes it.
    pub fn raw(&self) -> Option<&'a [u8]> {
        if let Some(b) = self.b() {
            return b.info_raw();
        }
        self.value
    }

    /// The BCF entry.
    #[inline]
    fn b(&self) -> Option<BcfRef<'a>> {
        Some(BcfRef::new(self.value.unwrap_or(b""), self.bcf?, self.k as usize))
    }

    /// The first Integer (`DP=12` is 12); None if missing (`.`, empty,
    /// not a number, out of range), absent or not an Integer.
    pub fn int(&self) -> Option<i32> {
        self.ints().next().flatten()
    }

    /// Every Integer, `None` for missing ones: `1,.,3`.
    pub fn ints(&self) -> InfoInts<'a> {
        if let Some(b) = self.b() {
            return InfoInts(if self.ty == Type::Integer { Elems::bcf_ints(b.info(), false) } else { Elems::done() });
        }
        InfoInts(self.numeric(Type::Integer))
    }

    /// The first Float.
    pub fn float(&self) -> Option<f32> {
        self.floats().next().flatten()
    }

    /// Every Float, `None` for missing ones.
    pub fn floats(&self) -> InfoFloats<'a> {
        if let Some(b) = self.b() {
            return InfoFloats(if self.ty == Type::Float { Elems::bcf_floats(b.info(), false) } else { Elems::done() });
        }
        InfoFloats(self.numeric(Type::Float))
    }

    fn numeric(&self, want: Type) -> Elems<'a> {
        match self.value {
            Some(v) if self.ty == want => Elems::new(v),
            _ => Elems::done(),
        }
    }

    /// A String or Character value as it is (htslib decodes no `%3A`
    /// escapes, and neither does mmvt); also a Flag's value, which htslib
    /// keeps as a string (`F=1`).
    pub fn str(&self) -> Option<&'a [u8]> {
        if let Some(b) = self.b() {
            // a Flag with a value is read through its text
            let v = b.info();
            return (matches!(self.ty, Type::String | Type::Character) && !v.is_empty()).then(|| v.str());
        }
        match self.ty {
            Type::String | Type::Character | Type::Flag => self.value,
            _ => None,
        }
    }

    /// The comma-separated parts of a String or Character value.
    pub fn strs(&self) -> impl Iterator<Item = &'a [u8]> + use<'a> {
        self.str().into_iter().flat_map(|v| v.split(|&c| c == b','))
    }

    /// A Character value's first byte.
    pub fn char(&self) -> Option<u8> {
        if self.ty != Type::Character {
            return None;
        }
        self.str().and_then(|v| v.first().copied())
    }
}

/// Comma-separated elements; an empty value is one empty element. Or a
/// BCF record's values (`bt` their type, 0 for text), for the same
/// iterators, held as text that is done (and `rest` is empty once the
/// text is done): the iterators try the text first, and the values after
/// it only when `rest` is not empty.
///
/// This shape costs the text path least. Counted in instructions over
/// `reader_bench fields` (cachegrind, 100 samples), it costs the VCF path
/// about 8%; a check before each value costs 11%, and the BCF code out of
/// line (a call, even one marked cold) 17 to 20%, as the calls make the
/// loops spill their registers. The same holds for the BCF tail of
/// `SampleFields::next` (out of line, 14% more). Plain numbers read in one
/// pass (`plain_int`, `plain_float`) win back more than the BCF code costs:
/// 1,438M instructions where 0.1.1 took 1,576M and 239d906, before BCF,
/// 1,456M.
#[derive(Clone, Debug)]
pub(crate) struct Elems<'a> {
    rest: &'a [u8],
    done: bool,
    bt: u8,
}

impl<'a> Elems<'a> {
    pub(crate) fn new(v: &'a [u8]) -> Elems<'a> {
        Elems { rest: v, done: false, bt: 0 }
    }

    fn done() -> Elems<'a> {
        Elems { rest: b"", done: true, bt: 0 }
    }

    /// A BCF record's integers `v`, to read as the reader reads their VCF
    /// text: vector-end padding ends them, and one missing value stands
    /// for an empty text (the padding first, or with `empty_missing`, no
    /// values: a FORMAT field written `.`).
    pub(crate) fn bcf_ints(v: Values<'a>, empty_missing: bool) -> Elems<'a> {
        if matches!(v.int(0), Some(Int::End)) || (v.is_empty() && empty_missing) {
            return Elems { rest: &[0x80], done: true, bt: BT_INT8 };
        }
        if v.is_empty() || !matches!(v.type_code(), BT_INT8 | BT_INT16 | BT_INT32) {
            return Elems::done();
        }
        Elems { rest: v.as_bytes(), done: true, bt: v.type_code() }
    }

    /// The same for floats.
    pub(crate) fn bcf_floats(v: Values<'a>, empty_missing: bool) -> Elems<'a> {
        if matches!(v.float(0), Some(Float::End)) || (v.is_empty() && empty_missing) {
            return Elems { rest: &[0x01, 0x00, 0x80, 0x7f], done: true, bt: BT_FLOAT };
        }
        if v.is_empty() || v.type_code() != BT_FLOAT {
            return Elems::done();
        }
        Elems { rest: v.as_bytes(), done: true, bt: BT_FLOAT }
    }

    /// The next BCF integer (see [`Elems::bcf_ints`]); the int32 values
    /// below VCF's range (BCF's reserved ones) are missing, as their text.
    #[inline]
    fn bcf_int(&mut self) -> Option<Option<i32>> {
        let d = self.rest;
        let (x, w) = match self.bt {
            BT_INT8 => {
                let x = match *d.first()? as i8 {
                    INT8_MISSING => i32::MIN,
                    INT8_END => INT32_END,
                    x => x as i32,
                };
                (x, 1)
            }
            BT_INT16 => {
                let b = d.get(..2)?;
                let x = match i16::from_le_bytes([b[0], b[1]]) {
                    INT16_MISSING => i32::MIN,
                    INT16_END => INT32_END,
                    x => x as i32,
                };
                (x, 2)
            }
            BT_INT32 => {
                let b = d.get(..4)?;
                (i32::from_le_bytes([b[0], b[1], b[2], b[3]]), 4)
            }
            _ => return None,
        };
        if x == INT32_END {
            self.rest = b"";
            return None;
        }
        self.rest = &d[w..];
        Some((x as i64 >= MIN_INT).then_some(x))
    }

    /// The next BCF float: the stored `f32`, which can hold more digits
    /// than the text's six.
    #[inline]
    fn bcf_float(&mut self) -> Option<Option<f32>> {
        let b = self.rest.get(..4)?;
        let bits = u32::from_le_bytes([b[0], b[1], b[2], b[3]]);
        self.rest = &self.rest[4..];
        match bits {
            FLOAT_END => {
                self.rest = b"";
                None
            }
            FLOAT_MISSING => Some(None),
            _ => Some(Some(f32::from_bits(bits))),
        }
    }
}

impl<'a> Iterator for Elems<'a> {
    type Item = &'a [u8];
    #[inline]
    fn next(&mut self) -> Option<&'a [u8]> {
        if self.done {
            return None;
        }
        match super::parse::find(b',', self.rest) {
            Some(i) => {
                let e = &self.rest[..i];
                self.rest = &self.rest[i + 1..];
                Some(e)
            }
            None => {
                // empty when done, which tells the iterators that no BCF
                // values follow (a test of a length they have at hand)
                let e = self.rest;
                self.rest = b"";
                self.done = true;
                Some(e)
            }
        }
    }
}

impl<'a> Elems<'a> {
    /// The next element if it is a plain number of 1 to 9 digits (what
    /// [`info_int`] and [`fmt_int`] read first): its value, read as the
    /// element is found, in one pass instead of three (find the comma, check
    /// the digits, add them up). None leaves the element to [`Elems::next`].
    #[inline(always)]
    fn plain_int(&mut self) -> Option<i32> {
        if self.done {
            return None;
        }
        let r = self.rest;
        let (mut v, mut i) = (0i32, 0usize);
        while i < r.len() && i < 9 {
            let d = r[i].wrapping_sub(b'0');
            if d > 9 {
                break;
            }
            v = v * 10 + d as i32;
            i += 1;
        }
        if i == 0 {
            return None;
        }
        match r.get(i) {
            None => {
                self.rest = b"";
                self.done = true;
            }
            Some(b',') => self.rest = &r[i + 1..],
            Some(_) => return None,
        }
        Some(v)
    }

    /// The next element if it is a plain decimal ([`plain_decimal`], what
    /// [`info_float`] and [`fmt_float`] read first), read as it is found.
    #[inline(always)]
    fn plain_float(&mut self) -> Option<f32> {
        if self.done {
            return None;
        }
        let r = self.rest;
        let (v, i) = plain_decimal(r)?;
        match r.get(i) {
            None => {
                self.rest = b"";
                self.done = true;
            }
            Some(b',') => self.rest = &r[i + 1..],
            Some(_) => return None,
        }
        Some(v as f32)
    }
}

/// INFO Integers as htslib reads them ([`Info::ints`]).
#[derive(Clone, Debug)]
pub struct InfoInts<'a>(Elems<'a>);

impl Iterator for InfoInts<'_> {
    type Item = Option<i32>;
    #[inline]
    fn next(&mut self) -> Option<Option<i32>> {
        if let Some(x) = self.0.plain_int() {
            return Some(Some(x));
        }
        if let Some(e) = self.0.next() {
            return Some(info_int(e));
        }
        if self.0.rest.is_empty() {
            return None;
        }
        self.0.bcf_int()
    }
}

/// INFO Floats as htslib reads them ([`Info::floats`]).
#[derive(Clone, Debug)]
pub struct InfoFloats<'a>(Elems<'a>);

impl Iterator for InfoFloats<'_> {
    type Item = Option<f32>;
    #[inline]
    fn next(&mut self) -> Option<Option<f32>> {
        if let Some(x) = self.0.plain_float() {
            return Some(Some(x));
        }
        if let Some(e) = self.0.next() {
            return Some(info_float(e));
        }
        if self.0.rest.is_empty() {
            return None;
        }
        self.0.bcf_float()
    }
}

/// One INFO Integer (`vcf_parse_info`): what `hts_str2int` reads, the rest
/// ignored; missing if nothing is read, it overflows, or it is out of
/// VCF's range. A sign alone is 0.
#[inline]
pub(crate) fn info_int(e: &[u8]) -> Option<i32> {
    // the common case: a few plain digits
    if !e.is_empty() && e.len() <= 9 && e.iter().all(u8::is_ascii_digit) {
        return Some(e.iter().fold(0i32, |n, &c| n * 10 + (c - b'0') as i32));
    }
    let (v, used, overflow) = str2int(e);
    if used == 0 || overflow || !(MIN_INT..=MAX_INT).contains(&v) {
        return None;
    }
    Some(v as i32)
}

/// One INFO Float: what `strtod` reads, the rest ignored; missing if
/// nothing is read.
#[inline]
pub(crate) fn info_float(e: &[u8]) -> Option<f32> {
    strtod(e).map(|(v, _)| v as f32)
}

/// Why a FORMAT value cannot be read.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Bad {
    /// a character after the number (htslib's "Invalid character")
    Junk,
}

/// One FORMAT Integer (`vcf_parse_format_fill5`): `.` or empty is missing,
/// a number out of range is missing (htslib warns), anything after the
/// number is an error.
#[inline]
pub(crate) fn fmt_int(e: &[u8]) -> Result<Option<i32>, Bad> {
    if !e.is_empty() && e.len() <= 9 && e.iter().all(u8::is_ascii_digit) {
        return Ok(Some(e.iter().fold(0i32, |n, &c| n * 10 + (c - b'0') as i32)));
    }
    if e == b"." || e.is_empty() {
        return Ok(None);
    }
    let (v, used, overflow) = str2int(e);
    if used != e.len() {
        return Err(Bad::Junk);
    }
    if overflow || !(MIN_INT..=MAX_INT).contains(&v) {
        return Ok(None);
    }
    Ok(Some(v as i32))
}

/// One FORMAT Float: `.` (not followed by a digit) or empty is missing,
/// anything after the number is an error. (htslib stores 0 for an empty
/// one, except in the last sample column, where it is missing; mmvt reads
/// it as missing everywhere.)
#[inline]
pub(crate) fn fmt_float(e: &[u8]) -> Result<Option<f32>, Bad> {
    if e.is_empty() {
        return Ok(None);
    }
    if e[0] == b'.' && !e.get(1).is_some_and(u8::is_ascii_digit) {
        return if e.len() == 1 { Ok(None) } else { Err(Bad::Junk) };
    }
    match strtod(e) {
        Some((v, used)) if used == e.len() => Ok(Some(v as f32)),
        _ => Err(Bad::Junk),
    }
}

/// A sample's value for one FORMAT key:
/// [`Sample::get`](super::Sample::get).
///
/// A key the sample leaves out at the end of its column (`0/1` for
/// `GT:DP`) is missing, as htslib fills it in. The typed accessors return
/// None (or an empty list) when the key's type is another one; an
/// undefined FORMAT key is a String.
#[derive(Clone, Copy, Debug)]
pub struct Field<'a> {
    /// the text; for BCF, the record's bytes
    pub(crate) raw: &'a [u8],
    pub(crate) name: &'a [u8],
    pub(crate) ty: Type,
    /// a BCF record's FORMAT field `k` (at most 255; the text path is
    /// hot, so Field is kept to seven words)
    pub(crate) k: u16,
    pub(crate) loc: Loc,
    pub(crate) sample: u32,
    pub(crate) bcf: Option<&'a BcfCtx>,
}

impl<'a> Field<'a> {
    /// The key's name (`DP`).
    pub fn name(&self) -> &'a [u8] {
        self.name
    }

    /// Its type (String if the header does not define it).
    pub fn ty(&self) -> Type {
        self.ty
    }

    /// The text, as it is (`.` for a key left out). For BCF, as `bcftools
    /// view` writes it.
    pub fn raw(&self) -> &'a [u8] {
        if let Some(b) = self.b() {
            return b.field_raw(self.sample as usize);
        }
        self.raw
    }

    /// The BCF field.
    #[inline]
    fn b(&self) -> Option<BcfRef<'a>> {
        Some(BcfRef::new(self.raw, self.bcf?, self.k as usize))
    }

    /// A String or Character value as it is; empty is empty (htslib writes
    /// it back as `.`). For BCF, up to a NUL (a value of one byte is that
    /// byte), and a GT as `bcftools view` writes it.
    pub fn str(&self) -> Option<&'a [u8]> {
        if !matches!(self.ty, Type::String | Type::Character) {
            return None;
        }
        if let Some(b) = self.b() {
            return Some(if b.is_gt() { b.field_raw(self.sample as usize) } else { fmt_str(&b.sample(self.sample as usize)) });
        }
        Some(self.raw)
    }

    /// The first Integer; None if missing or not an Integer field.
    pub fn int(&self) -> Result<Option<i32>> {
        Ok(self.ints().next().transpose()?.flatten())
    }

    /// Every Integer (`None` for `.`), each checked as htslib checks them.
    pub fn ints(&self) -> FieldInts<'a> {
        if let Some(b) = self.b() {
            let e = if self.ty == Type::Integer && !b.is_gt() { Elems::bcf_ints(b.sample(self.sample as usize), true) } else { Elems::done() };
            return FieldInts { f: *self, e };
        }
        FieldInts { f: *self, e: if self.ty == Type::Integer { Elems::new(self.raw) } else { Elems::done() } }
    }

    /// The first Float.
    pub fn float(&self) -> Result<Option<f32>> {
        Ok(self.floats().next().transpose()?.flatten())
    }

    /// Every Float (`None` for `.`).
    pub fn floats(&self) -> FieldFloats<'a> {
        if let Some(b) = self.b() {
            let e = if self.ty == Type::Float { Elems::bcf_floats(b.sample(self.sample as usize), true) } else { Elems::done() };
            return FieldFloats { f: *self, e };
        }
        FieldFloats { f: *self, e: if self.ty == Type::Float { Elems::new(self.raw) } else { Elems::done() } }
    }

    pub(crate) fn error(&self, what: &str) -> anyhow::Error {
        anyhow!(
            "{}: sample {}: FORMAT/{} '{}' is not {what}",
            self.loc,
            self.sample as u64 + 1,
            String::from_utf8_lossy(self.name),
            String::from_utf8_lossy(self.raw())
        )
    }
}

/// A sample's Integers ([`Field::ints`]).
#[derive(Clone, Debug)]
pub struct FieldInts<'a> {
    f: Field<'a>,
    e: Elems<'a>,
}

impl Iterator for FieldInts<'_> {
    type Item = Result<Option<i32>>;
    #[inline]
    fn next(&mut self) -> Option<Self::Item> {
        if let Some(x) = self.e.plain_int() {
            return Some(Ok(Some(x)));
        }
        if let Some(e) = self.e.next() {
            return Some(fmt_int(e).map_err(|_| self.f.error("an Integer")));
        }
        if self.e.rest.is_empty() {
            return None;
        }
        self.e.bcf_int().map(Ok)
    }
}

/// A sample's Floats ([`Field::floats`]).
#[derive(Clone, Debug)]
pub struct FieldFloats<'a> {
    f: Field<'a>,
    e: Elems<'a>,
}

impl Iterator for FieldFloats<'_> {
    type Item = Result<Option<f32>>;
    #[inline]
    fn next(&mut self) -> Option<Self::Item> {
        if let Some(x) = self.e.plain_float() {
            return Some(Ok(Some(x)));
        }
        if let Some(e) = self.e.next() {
            return Some(fmt_float(e).map_err(|_| self.f.error("a Float")));
        }
        if self.e.rest.is_empty() {
            return None;
        }
        self.e.bcf_float().map(Ok)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Integers and Floats read in one pass (`plain_int`, `plain_float`)
    /// give what splitting at commas and reading each element gives, INFO
    /// and FORMAT, on 50,000 seeded lists of number-like text.
    #[test]
    fn one_pass_numbers_read_as_split_ones() {
        let mut x = 0x2c2e_8d4f_9a3b_1e07u64;
        let mut rnd = |n: u64| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x % n
        };
        let mut y = 0x7f4a_7c15_9e37_79b9u64;
        for _ in 0..50_000 {
            let mut v = Vec::new();
            for i in 0..1 + rnd(4) {
                if i > 0 {
                    v.push(b',');
                }
                match rnd(4) {
                    0 => v.extend_from_slice(&super::super::parse::tests::decimal_like(&mut y)),
                    1 => v.extend((0..rnd(12)).map(|_| b'0' + rnd(10) as u8)),
                    2 => v.extend_from_slice([&b"."[..], b"", b"-12", b"2147483647", b"99999999999", b"1x"][rnd(6) as usize]),
                    _ => v.extend((0..1 + rnd(3)).map(|_| b'0' + rnd(10) as u8)),
                }
            }
            let parts = || v.split(|&c| c == b',');
            let ints: Vec<_> = InfoInts(Elems::new(&v)).collect();
            assert_eq!(ints, parts().map(info_int).collect::<Vec<_>>(), "{:?}", String::from_utf8_lossy(&v));
            let floats: Vec<_> = InfoFloats(Elems::new(&v)).map(|f| f.map(f32::to_bits)).collect();
            assert_eq!(floats, parts().map(|e| info_float(e).map(f32::to_bits)).collect::<Vec<_>>());
            let f = Field { raw: &v, name: b"X", ty: Type::Integer, k: 0, loc: Loc::line(1), sample: 0, bcf: None };
            let ints: Vec<_> = f.ints().map(|r| r.ok()).collect();
            assert_eq!(ints, parts().map(|e| fmt_int(e).ok()).collect::<Vec<_>>(), "{:?}", String::from_utf8_lossy(&v));
            let f = Field { ty: Type::Float, ..f };
            let floats: Vec<_> = f.floats().map(|r| r.ok().map(|x| x.map(f32::to_bits))).collect();
            assert_eq!(floats, parts().map(|e| fmt_float(e).ok().map(|x| x.map(f32::to_bits))).collect::<Vec<_>>());
        }
    }

    #[test]
    fn info_numbers_as_bcftools_reads_them() {
        // bcftools 1.25 view: DP=12abc is 12; IV=1x,,2,-,+,abc is 1,.,2,0,0,.
        let ints: Vec<_> = b"1x,,2,-,+,abc".split(|&c| c == b',').map(info_int).collect();
        assert_eq!(ints, [Some(1), None, Some(2), Some(0), Some(0), None]);
        assert_eq!(info_int(b"007"), Some(7));
        assert_eq!(info_int(b" 5"), None);
        assert_eq!(info_int(b"2147483648"), None);
        assert_eq!(info_int(b"-2147483641"), None);
        assert_eq!(info_int(b"-2147483640"), Some(-2147483640));
        assert_eq!(info_int(b"2147483647"), Some(i32::MAX));
        // AF=nan,inf,-inf,0x10,.5,abc is nan,inf,-inf,16,0.5,.
        let f: Vec<_> = b"0x10,.5,abc, 1.5,1.5x".split(|&c| c == b',').map(info_float).collect();
        assert_eq!(f, [Some(16.0), Some(0.5), None, Some(1.5), Some(1.5)]);
        assert!(info_float(b"nan").unwrap().is_nan());
    }

    #[test]
    fn format_numbers_as_bcftools_reads_them() {
        assert_eq!(fmt_int(b"-"), Ok(Some(0)));
        assert_eq!(fmt_int(b"007"), Ok(Some(7)));
        assert_eq!(fmt_int(b"."), Ok(None));
        assert_eq!(fmt_int(b""), Ok(None));
        assert_eq!(fmt_int(b"99999999999"), Ok(None));
        assert_eq!(fmt_int(b"1.5"), Err(Bad::Junk));
        assert_eq!(fmt_int(b".5"), Err(Bad::Junk));
        assert_eq!(fmt_int(b"x"), Err(Bad::Junk));
        // FL=.5,.,1e3,nan is 0.5,.,1000,nan; an empty one is missing (htslib: 0)
        assert_eq!(fmt_float(b".5"), Ok(Some(0.5)));
        assert_eq!(fmt_float(b"."), Ok(None));
        assert_eq!(fmt_float(b"1e3"), Ok(Some(1000.0)));
        assert_eq!(fmt_float(b""), Ok(None));
        assert_eq!(fmt_float(b"1."), Ok(Some(1.0)));
        assert_eq!(fmt_float(b"0x1p3"), Ok(Some(8.0)));
        assert_eq!(fmt_float(b"0x"), Err(Bad::Junk));
        assert_eq!(fmt_float(b"1.5x"), Err(Bad::Junk));
        assert_eq!(fmt_float(b"-"), Err(Bad::Junk));
        assert_eq!(fmt_float(b".x"), Err(Bad::Junk));
    }
}
