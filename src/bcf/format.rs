//! A BCF record as a VCF line, byte for byte as htslib 1.25's `vcf_format`
//! writes it (INFO through its packed path, which is the one `bcftools
//! norm` and `bcftools view` take).

use super::header::{BcfHeader, VCF44};
use super::record::{
    BT_CHAR, BT_FLOAT, BT_INT8, BT_INT16, BT_INT32, BT_NULL, BcfRecord, FLOAT_END, FLOAT_MISSING, FormatField,
    INT8_END, INT8_MISSING, INT16_END, INT16_MISSING, INT32_END, INT32_MISSING, Values,
};
use crate::num::{kputd, put_int};
use anyhow::{Result, bail};

/// Appends `rec` to `out` as a VCF line, without its newline.
pub fn format_record(rec: &BcfRecord, hdr: &BcfHeader, out: &mut Vec<u8>) -> Result<()> {
    format_sites(rec, hdr, out)?;
    format_samples(rec, hdr, out)
}

/// The first eight columns (CHROM to INFO) of [`format_record`]'s line.
pub fn format_sites(rec: &BcfRecord, hdr: &BcfHeader, out: &mut Vec<u8>) -> Result<()> {
    let Some(chrom) = usize::try_from(rec.rid()).ok().and_then(|r| hdr.contig_name(r)) else {
        bail!("invalid BCF: contig number {} is not in the header", rec.rid());
    };
    out.extend_from_slice(chrom);
    out.push(b'\t');
    put_int(out, rec.pos() + 1);
    out.push(b'\t');
    let id = rec.id();
    if id.is_empty() {
        out.push(b'.');
    } else {
        put_cstr(out, id);
    }
    out.push(b'\t');
    let mut als = rec.alleles();
    match als.next() {
        Some(r) => put_allele(out, r),
        None => out.push(b'.'),
    }
    out.push(b'\t');
    if rec.n_allele() > 1 {
        for (i, a) in als.enumerate() {
            if i > 0 {
                out.push(b',');
            }
            put_allele(out, a);
        }
    } else {
        out.push(b'.');
    }
    out.push(b'\t');
    if rec.qual_bits() == FLOAT_MISSING {
        out.push(b'.');
    } else {
        kputd(out, f32::from_bits(rec.qual_bits()) as f64);
    }
    out.push(b'\t');
    let flt = rec.filters();
    if flt.is_empty() {
        out.push(b'.');
    } else {
        for i in 0..flt.len() {
            if i > 0 {
                out.push(b';');
            }
            let k = flt.raw_int(i).unwrap_or(-1);
            out.extend_from_slice(tag(hdr, k, "FILTER", rec)?);
        }
    }
    out.push(b'\t');
    let mut first = true;
    for f in rec.info() {
        if !first {
            out.push(b';');
        }
        first = false;
        out.extend_from_slice(tag(hdr, f.key as i32, "INFO", rec)?);
        if f.values.is_empty() {
            continue;
        }
        out.push(b'=');
        fmt_array(out, &f.values)?;
    }
    if first {
        out.push(b'.');
    }
    Ok(())
}

/// FORMAT and the samples, each after a tab (nothing without samples).
/// The FORMAT and sample columns of [`format_record`]'s line, each after a
/// tab: what follows [`format_sites`]'s.
pub(crate) fn format_samples(rec: &BcfRecord, hdr: &BcfHeader, out: &mut Vec<u8>) -> Result<()> {
    if rec.n_sample() == 0 {
        return Ok(());
    }
    if rec.n_fmt() == 0 {
        for _ in 0..=rec.n_sample() {
            out.extend_from_slice(b"\t.");
        }
        return Ok(());
    }
    // the fields, on the stack for up to SMALL of them
    let mut it = rec.format();
    let Some(first) = it.next() else {
        // as the loops below write a record whose fields cannot be read
        for _ in 0..rec.n_sample() {
            out.push(b'\t');
        }
        return Ok(());
    };
    let (mut small, mut big) = ([first; SMALL], Vec::new());
    let mut nf = 1;
    for f in it {
        if nf < SMALL {
            small[nf] = f;
        } else {
            if big.is_empty() {
                big.extend_from_slice(&small);
            }
            big.push(f);
        }
        nf += 1;
    }
    let fmts: &[FormatField] = if nf <= SMALL { &small[..nf] } else { &big };
    let mut gt_i = None;
    for (i, f) in fmts.iter().enumerate() {
        out.push(if i == 0 { b'\t' } else { b':' });
        let name = tag(hdr, f.key as i32, "FORMAT", rec)?;
        out.extend_from_slice(name);
        if name == b"GT" {
            gt_i = Some(i);
        }
    }
    let v44 = hdr.raw_version() >= VCF44;
    // how each field's values are written, decided once for all samples
    let how_of = |(i, f): (usize, &FormatField)| match (gt_i == Some(i), f.type_code(), f.n) {
        (true, BT_INT8, 2) if !v44 => How::Gt2,
        (true, ..) => How::Gt,
        (false, BT_INT8, 1) => How::Int8,
        (false, _, 1) => How::One,
        _ => How::Many,
    };
    let (mut how_small, how_big): ([How; SMALL], Vec<How>);
    let how: &[How] = if nf <= SMALL {
        how_small = [How::Many; SMALL];
        for (h, x) in how_small.iter_mut().zip(fmts.iter().enumerate()) {
            *h = how_of(x);
        }
        &how_small[..nf]
    } else {
        how_big = fmts.iter().enumerate().map(how_of).collect();
        &how_big
    };
    out.reserve(rec.n_sample() * (2 * fmts.len() + 2));
    if fmts.len() <= 8 && how.iter().all(|h| matches!(h, How::Gt2 | How::Int8)) {
        // each sample made in a buffer on the stack (at most 1 + 8 * 5
        // bytes), then copied out at once
        let mut data: [&[u8]; 8] = [&[]; 8];
        for (d, f) in data.iter_mut().zip(fmts) {
            *d = f.values().as_bytes();
        }
        let mut buf = [0u8; 64];
        for j in 0..rec.n_sample() {
            buf[0] = b'\t';
            let mut k = 1;
            for (i, &h) in how.iter().enumerate() {
                if i > 0 {
                    buf[k] = b':';
                    k += 1;
                }
                match h {
                    How::Gt2 => {
                        let d = &data[i][2 * j..2 * j + 2];
                        let (a, b) = (GT_CHAR[d[0] as usize], GT_CHAR[d[1] as usize]);
                        if a != 0 && b != 0 {
                            buf[k..k + 3].copy_from_slice(&[a, if d[1] & 1 == 1 { b'|' } else { b'/' }, b]);
                            k += 3;
                        } else {
                            out.extend_from_slice(&buf[..k]);
                            k = 0;
                            fmt_gt(out, &fmts[i].sample(j), false)?;
                        }
                    }
                    _ => {
                        let (n, t) = INT8_TEXT[data[i][j] as usize];
                        buf[k..k + 4].copy_from_slice(&t);
                        k += n as usize;
                    }
                }
            }
            out.extend_from_slice(&buf[..k]);
        }
        return Ok(());
    }
    for j in 0..rec.n_sample() {
        out.push(b'\t');
        for (i, f) in fmts.iter().enumerate() {
            if i > 0 {
                out.push(b':');
            }
            let v = f.sample(j);
            match how[i] {
                How::Gt2 => fmt_gt2(out, &v)?,
                How::Gt => fmt_gt(out, &v, v44)?,
                How::Int8 => fmt_int8(out, &v),
                How::One => fmt_array1(out, &v)?,
                How::Many => fmt_array(out, &v)?,
            }
        }
    }
    Ok(())
}

/// FORMAT fields [`format_samples`] keeps on the stack.
const SMALL: usize = 16;

/// Each 8-bit FORMAT value as [`fmt_array1`] writes it: the length and
/// the bytes (nothing for the vector end, `.` for missing, else the number).
const INT8_TEXT: [(u8, [u8; 4]); 256] = {
    let mut t = [(0u8, [0u8; 4]); 256];
    let mut b = 0;
    while b < 256 {
        let x = b as u8 as i8 as i32;
        t[b] = if x == INT8_END as i32 {
            (0, [0; 4])
        } else if x == INT8_MISSING as i32 {
            (1, [b'.', 0, 0, 0])
        } else {
            let mut s = [0u8; 4];
            let mut n = 0;
            let mut v = x;
            if v < 0 {
                s[0] = b'-';
                n = 1;
                v = -v;
            }
            let digits = if v >= 100 { 3 } else if v >= 10 { 2 } else { 1 };
            let mut d = digits;
            while d > 0 {
                s[n + d - 1] = b'0' + (v % 10) as u8;
                v /= 10;
                d -= 1;
            }
            ((n + digits) as u8, s)
        };
        b += 1;
    }
    t
};

/// How [`format_samples`] writes one FORMAT field's values.
#[derive(Clone, Copy)]
enum How {
    /// GT of two 8-bit values, before VCF 4.4 (no leading phase mark)
    Gt2,
    Gt,
    /// one 8-bit integer
    Int8,
    /// one value of another type
    One,
    Many,
}

/// [`fmt_gt`] for a GT of two 8-bit values before VCF 4.4, alleles of one
/// character written at once.
#[inline]
fn fmt_gt2(out: &mut Vec<u8>, v: &Values) -> Result<()> {
    let d = v.as_bytes();
    match (GT_CHAR[d[0] as usize], GT_CHAR[d[1] as usize]) {
        (a, b) if a != 0 && b != 0 => {
            out.extend_from_slice(&[a, if d[1] & 1 == 1 { b'|' } else { b'/' }, b]);
            Ok(())
        }
        _ => fmt_gt(out, v, false),
    }
}

/// [`fmt_array1`] for one 8-bit integer.
#[inline]
fn fmt_int8(out: &mut Vec<u8>, v: &Values) {
    let (n, t) = INT8_TEXT[v.as_bytes()[0] as usize];
    out.extend_from_slice(&t[..n as usize]);
}

/// A GT value byte as text where that is one character (`.`, or alleles 0
/// to 9), else 0.
const GT_CHAR: [u8; 256] = {
    let mut t = [0u8; 256];
    let mut x = 0;
    while x < 22 {
        t[x] = if x >> 1 == 0 { b'.' } else { b'0' + (x >> 1) as u8 - 1 };
        x += 1;
    }
    t
};

/// A C string: up to the first NUL (htslib keeps strings NUL-terminated).
#[inline]
fn put_cstr(out: &mut Vec<u8>, s: &[u8]) {
    match memchr::memchr(0, s) {
        Some(i) => out.extend_from_slice(&s[..i]),
        None => out.extend_from_slice(s),
    }
}

/// An allele as htslib unpacks it: `.` if empty (`bcf_fmt_array`), else
/// up to the first NUL.
#[inline]
fn put_allele(out: &mut Vec<u8>, a: &[u8]) {
    if a.is_empty() { out.push(b'.') } else { put_cstr(out, a) }
}

fn tag<'h>(hdr: &'h BcfHeader, k: i32, what: &str, rec: &BcfRecord) -> Result<&'h [u8]> {
    match usize::try_from(k).ok().and_then(|k| hdr.tag_name(k)) {
        Some(n) => Ok(n),
        None => bail!("invalid BCF: {what} number {k} at {} is not in the header", rec.pos() + 1),
    }
}

/// `bcf_fmt_array1`: a FORMAT value of one element.
#[inline]
fn fmt_array1(out: &mut Vec<u8>, v: &Values) -> Result<()> {
    let d = v.as_bytes();
    match v.type_code() {
        BT_CHAR => out.push(if d[0] == BT_CHAR { b'.' } else { d[0] }),
        BT_INT8 => match d[0] as i8 {
            INT8_END => {}
            INT8_MISSING => out.push(b'.'),
            x => put_int(out, x),
        },
        BT_INT16 => match i16::from_le_bytes([d[0], d[1]]) {
            INT16_END => {}
            INT16_MISSING => out.push(b'.'),
            x => put_int(out, x),
        },
        BT_INT32 => match i32::from_le_bytes([d[0], d[1], d[2], d[3]]) {
            INT32_END => {}
            INT32_MISSING => out.push(b'.'),
            x => put_int(out, x),
        },
        BT_FLOAT => match u32::from_le_bytes([d[0], d[1], d[2], d[3]]) {
            FLOAT_END => {}
            FLOAT_MISSING => out.push(b'.'),
            x => kputd(out, f32::from_bits(x) as f64),
        },
        t => bail!("invalid BCF: a FORMAT value of type {t}"),
    }
    Ok(())
}

/// `bcf_fmt_array`: a vector, `.` if empty, up to its vector end.
#[inline]
fn fmt_array(out: &mut Vec<u8>, v: &Values) -> Result<()> {
    let n = v.len();
    if n == 0 {
        out.push(b'.');
        return Ok(());
    }
    let d = v.as_bytes();
    match v.type_code() {
        BT_CHAR => {
            let s = &d[..n];
            match memchr::memchr(0, s) {
                Some(i) => out.extend_from_slice(&s[..i]),
                None => out.extend_from_slice(s),
            }
        }
        BT_INT8 => {
            for (j, &b) in d[..n].iter().enumerate() {
                let x = b as i8;
                if x == INT8_END {
                    break;
                }
                if j > 0 {
                    out.push(b',');
                }
                if x == INT8_MISSING { out.push(b'.') } else { put_int(out, x) }
            }
        }
        BT_INT16 => {
            for j in 0..n {
                let x = i16::from_le_bytes([d[2 * j], d[2 * j + 1]]);
                if x == INT16_END {
                    break;
                }
                if j > 0 {
                    out.push(b',');
                }
                if x == INT16_MISSING { out.push(b'.') } else { put_int(out, x) }
            }
        }
        BT_INT32 => {
            for j in 0..n {
                let x = i32::from_le_bytes([d[4 * j], d[4 * j + 1], d[4 * j + 2], d[4 * j + 3]]);
                if x == INT32_END {
                    break;
                }
                if j > 0 {
                    out.push(b',');
                }
                if x == INT32_MISSING { out.push(b'.') } else { put_int(out, x) }
            }
        }
        BT_FLOAT => {
            for j in 0..n {
                let x = u32::from_le_bytes([d[4 * j], d[4 * j + 1], d[4 * j + 2], d[4 * j + 3]]);
                if x == FLOAT_END {
                    break;
                }
                if j > 0 {
                    out.push(b',');
                }
                if x == FLOAT_MISSING { out.push(b'.') } else { kputd(out, f32::from_bits(x) as f64) }
            }
        }
        // htslib exits on these; a checked record can't hold them with n > 0
        t => bail!("invalid BCF: a value of type {t}"),
    }
    Ok(())
}

/// `bcf_format_gt_v2`: one sample's GT, with VCF 4.4's leading phase mark
/// where it is needed.
pub(crate) fn fmt_gt(out: &mut Vec<u8>, v: &Values, v44: bool) -> Result<()> {
    let start = out.len();
    let (mut val0, mut ploidy, mut anyunphased) = (0i32, 0usize, false);
    if v.type_code() == BT_NULL {
        out.push(b'.');
    } else {
        if !matches!(v.type_code(), BT_INT8 | BT_INT16 | BT_INT32) {
            bail!("invalid BCF: GT of type {}", v.type_code());
        }
        let end = match v.type_code() {
            BT_INT8 => INT8_END as i32,
            BT_INT16 => INT16_END as i32,
            _ => INT32_END,
        };
        let mut i = 0;
        while i < v.len() {
            let x = v.raw_int(i).expect("within the vector");
            if x == end {
                break;
            }
            if i == 0 {
                val0 = x;
            } else {
                out.push(if x & 1 == 1 { b'|' } else { b'/' });
                anyunphased |= x & 1 == 0;
            }
            if x >> 1 == 0 {
                out.push(b'.');
            } else {
                put_int(out, (x >> 1) - 1);
            }
            i += 1;
        }
        if i == 0 {
            out.push(b'.');
        }
        ploidy = i;
    }
    if v44 {
        let mark = if val0 & 1 == 1 {
            if (ploidy > 1 && anyunphased) || (ploidy <= 1 && val0 >> 1 == 0) { Some(b'|') } else { None }
        } else if (ploidy <= 1 && val0 != 0) || (ploidy > 1 && !anyunphased) {
            Some(b'/')
        } else {
            None
        };
        if let Some(c) = mark {
            out.insert(start, c);
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The shortcuts for diploid 8-bit GTs and single 8-bit integers write
    /// what the general functions write, for every value.
    #[test]
    fn shortcuts_write_what_the_general_functions_write() {
        for a in 0..=255u8 {
            let one = [a];
            let v = Values::new(BT_INT8, 1, &one);
            let (mut x, mut y) = (Vec::new(), Vec::new());
            fmt_int8(&mut x, &v);
            fmt_array1(&mut y, &v).unwrap();
            assert_eq!(x, y, "{a}");
            for b in 0..=255u8 {
                let two = [a, b];
                let v = Values::new(BT_INT8, 2, &two);
                let (mut x, mut y) = (Vec::new(), Vec::new());
                fmt_gt2(&mut x, &v).unwrap();
                fmt_gt(&mut y, &v, false).unwrap();
                assert_eq!(x, y, "{a} {b}");
            }
        }
    }
}
