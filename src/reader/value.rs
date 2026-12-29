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
use super::bcf::{BcfFloats, BcfInts, BcfRef, fmt_floats, fmt_ints, fmt_str};
use super::parse::{MAX_INT, MIN_INT, str2int, strtod};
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
    pub(crate) value: Option<&'a [u8]>,
    pub(crate) ty: Type,
    pub(crate) number: Number,
    /// a BCF record's entry
    pub(crate) bcf: Option<BcfRef<'a>>,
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
        if let Some(b) = &self.bcf {
            return b.info_raw();
        }
        self.value
    }

    /// The first Integer (`DP=12` is 12); None if missing (`.`, empty,
    /// not a number, out of range), absent or not an Integer.
    pub fn int(&self) -> Option<i32> {
        self.ints().next().flatten()
    }

    /// Every Integer, `None` for missing ones: `1,.,3`.
    pub fn ints(&self) -> InfoInts<'a> {
        if let Some(b) = &self.bcf {
            let v = if self.ty == Type::Integer { BcfInts::new(b.info()) } else { BcfInts::none() };
            return InfoInts(Nums::Bcf(v));
        }
        InfoInts(Nums::Text(self.numeric(Type::Integer)))
    }

    /// The first Float.
    pub fn float(&self) -> Option<f32> {
        self.floats().next().flatten()
    }

    /// Every Float, `None` for missing ones.
    pub fn floats(&self) -> InfoFloats<'a> {
        if let Some(b) = &self.bcf {
            let v = if self.ty == Type::Float { BcfFloats::new(b.info()) } else { BcfFloats::none() };
            return InfoFloats(Nums::Bcf(v));
        }
        InfoFloats(Nums::Text(self.numeric(Type::Float)))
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
        if let Some(b) = &self.bcf {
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

/// Comma-separated elements; an empty value is one empty element.
#[derive(Clone, Debug)]
pub(crate) struct Elems<'a> {
    rest: &'a [u8],
    done: bool,
}

impl<'a> Elems<'a> {
    pub(crate) fn new(v: &'a [u8]) -> Elems<'a> {
        Elems { rest: v, done: false }
    }
    fn done() -> Elems<'a> {
        Elems { rest: b"", done: true }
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
                self.done = true;
                Some(self.rest)
            }
        }
    }
}

/// Numbers from text or from a BCF record.
#[derive(Clone, Debug)]
enum Nums<'a, T> {
    Text(Elems<'a>),
    Bcf(T),
}

/// INFO Integers as htslib reads them ([`Info::ints`]).
#[derive(Clone, Debug)]
pub struct InfoInts<'a>(Nums<'a, BcfInts<'a>>);

impl Iterator for InfoInts<'_> {
    type Item = Option<i32>;
    #[inline]
    fn next(&mut self) -> Option<Option<i32>> {
        match &mut self.0 {
            Nums::Text(e) => e.next().map(info_int),
            Nums::Bcf(b) => b.next(),
        }
    }
}

/// INFO Floats as htslib reads them ([`Info::floats`]).
#[derive(Clone, Debug)]
pub struct InfoFloats<'a>(Nums<'a, BcfFloats<'a>>);

impl Iterator for InfoFloats<'_> {
    type Item = Option<f32>;
    #[inline]
    fn next(&mut self) -> Option<Option<f32>> {
        match &mut self.0 {
            Nums::Text(e) => e.next().map(info_float),
            Nums::Bcf(b) => b.next(),
        }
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
    pub(crate) raw: &'a [u8],
    pub(crate) name: &'a [u8],
    pub(crate) ty: Type,
    pub(crate) loc: Loc,
    pub(crate) sample: usize,
    /// a BCF record's field
    pub(crate) bcf: Option<BcfRef<'a>>,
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
        if let Some(b) = &self.bcf {
            return b.field_raw(self.sample);
        }
        self.raw
    }

    /// A String or Character value as it is; empty is empty (htslib writes
    /// it back as `.`). For BCF, up to a NUL (a value of one byte is that
    /// byte), and a GT as `bcftools view` writes it.
    pub fn str(&self) -> Option<&'a [u8]> {
        if !matches!(self.ty, Type::String | Type::Character) {
            return None;
        }
        if let Some(b) = &self.bcf {
            return Some(if b.is_gt() { b.field_raw(self.sample) } else { fmt_str(&b.sample(self.sample)) });
        }
        Some(self.raw)
    }

    /// The first Integer; None if missing or not an Integer field.
    pub fn int(&self) -> Result<Option<i32>> {
        Ok(self.ints().next().transpose()?.flatten())
    }

    /// Every Integer (`None` for `.`), each checked as htslib checks them.
    pub fn ints(&self) -> FieldInts<'a> {
        if let Some(b) = &self.bcf {
            let v = if self.ty == Type::Integer && !b.is_gt() { fmt_ints(b.sample(self.sample)) } else { BcfInts::none() };
            return FieldInts { f: *self, e: Elems::done(), b: Some(v) };
        }
        FieldInts { f: *self, e: if self.ty == Type::Integer { Elems::new(self.raw) } else { Elems::done() }, b: None }
    }

    /// The first Float.
    pub fn float(&self) -> Result<Option<f32>> {
        Ok(self.floats().next().transpose()?.flatten())
    }

    /// Every Float (`None` for `.`).
    pub fn floats(&self) -> FieldFloats<'a> {
        if let Some(b) = &self.bcf {
            let v = if self.ty == Type::Float { fmt_floats(b.sample(self.sample)) } else { BcfFloats::none() };
            return FieldFloats { f: *self, e: Elems::done(), b: Some(v) };
        }
        FieldFloats { f: *self, e: if self.ty == Type::Float { Elems::new(self.raw) } else { Elems::done() }, b: None }
    }

    pub(crate) fn error(&self, what: &str) -> anyhow::Error {
        anyhow!(
            "{}: sample {}: FORMAT/{} '{}' is not {what}",
            self.loc,
            self.sample + 1,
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
    b: Option<BcfInts<'a>>,
}

impl Iterator for FieldInts<'_> {
    type Item = Result<Option<i32>>;
    #[inline]
    fn next(&mut self) -> Option<Self::Item> {
        if let Some(b) = &mut self.b {
            return b.next().map(Ok);
        }
        let e = self.e.next()?;
        Some(fmt_int(e).map_err(|_| self.f.error("an Integer")))
    }
}

/// A sample's Floats ([`Field::floats`]).
#[derive(Clone, Debug)]
pub struct FieldFloats<'a> {
    f: Field<'a>,
    e: Elems<'a>,
    b: Option<BcfFloats<'a>>,
}

impl Iterator for FieldFloats<'_> {
    type Item = Result<Option<f32>>;
    #[inline]
    fn next(&mut self) -> Option<Self::Item> {
        if let Some(b) = &mut self.b {
            return b.next().map(Ok);
        }
        let e = self.e.next()?;
        Some(fmt_float(e).map_err(|_| self.f.error("a Float")))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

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
