//! VCF lines into BCF records, byte for byte as htslib 1.25's `vcf_parse`
//! and `bcf_write` make them: the smallest integer type that holds a
//! field's values (int8's top 8 values reserved), missing values and
//! vector-end padding, FORMAT values pivoted to per-field arrays padded to
//! the longest sample, strings NUL-padded, and GT as `(allele + 1) << 1 |
//! phased`. Also the patching of a BCF record that normalisation moved.
//!
//! Where htslib would add a dummy header line for a contig, FILTER, INFO
//! or FORMAT the header lacks, encoding fails with [`Undeclared`], naming
//! it; [`super::LiveHeader`] adds the line and encodes again.

use super::header::{BcfHeader, TagType, VCF44};
use super::record::{
    BT_CHAR, BT_FLOAT, BT_INT8, BT_INT16, BT_INT32, BT_NULL, BcfRecord, FIXED, FLOAT_END, FLOAT_MISSING, INT8_END,
    INT8_MISSING, INT16_END, INT16_MISSING, INT32_END, INT32_MISSING, dec_size, dec_typed_int1, get_rlen, shift,
};
use super::strnum::{str2int, str2uint, strtod, to_f32};
use super::undeclared::{Missing, Undeclared};
use anyhow::{Result, bail};

/// `BCF_MIN_BT_INT8` and so on: the smallest value each type stores (the
/// 8 below are reserved).
const MIN_INT8: i32 = -120;
const MIN_INT16: i32 = -32760;
const MIN_INT32: i32 = -2_147_483_640;

/// `bcf_enc_size`.
#[inline]
pub(crate) fn enc_size(out: &mut Vec<u8>, size: usize, ty: u8) {
    if size < 15 {
        out.push((size as u8) << 4 | ty);
    } else {
        out.push(15 << 4 | ty);
        if size < 128 {
            out.push(1 << 4 | BT_INT8);
            out.push(size as u8);
        } else if size < 32768 {
            out.push(1 << 4 | BT_INT16);
            out.extend_from_slice(&(size as i16).to_le_bytes());
        } else {
            out.push(1 << 4 | BT_INT32);
            out.extend_from_slice(&(size as i32).to_le_bytes());
        }
    }
}

/// `bcf_enc_int1`.
#[inline]
pub(crate) fn enc_int1(out: &mut Vec<u8>, x: i32) {
    if x == INT32_END {
        out.extend_from_slice(&[1 << 4 | BT_INT8, INT8_END as u8]);
    } else if x == INT32_MISSING {
        out.extend_from_slice(&[1 << 4 | BT_INT8, INT8_MISSING as u8]);
    } else if (MIN_INT8..=i8::MAX as i32).contains(&x) {
        out.extend_from_slice(&[1 << 4 | BT_INT8, x as i8 as u8]);
    } else if (MIN_INT16..=i16::MAX as i32).contains(&x) {
        out.push(1 << 4 | BT_INT16);
        out.extend_from_slice(&(x as i16).to_le_bytes());
    } else {
        out.push(1 << 4 | BT_INT32);
        out.extend_from_slice(&x.to_le_bytes());
    }
}

/// `bcf_enc_vint`: `a` in the smallest type, its size written as `wsize`
/// (or the count).
pub(crate) fn enc_vint(out: &mut Vec<u8>, a: &[i32], wsize: usize) {
    let n = a.len();
    if n == 0 {
        enc_size(out, 0, BT_NULL);
        return;
    }
    if n == 1 {
        enc_int1(out, a[0]);
        return;
    }
    let wsize = if wsize == 0 { n } else { wsize };
    let (mut max, mut min) = (i32::MIN, i32::MAX);
    for &x in a {
        max = max.max(x);
        if x > INT32_END && x < min {
            min = x;
        }
    }
    if max <= i8::MAX as i32 && min >= MIN_INT8 {
        enc_size(out, wsize, BT_INT8);
        out.extend(a.iter().map(|&x| match x {
            INT32_END => INT8_END as u8,
            INT32_MISSING => INT8_MISSING as u8,
            x => x as i8 as u8,
        }));
    } else if max <= i16::MAX as i32 && min >= MIN_INT16 {
        enc_size(out, wsize, BT_INT16);
        for &x in a {
            let v = match x {
                INT32_END => INT16_END,
                INT32_MISSING => INT16_MISSING,
                x => x as i16,
            };
            out.extend_from_slice(&v.to_le_bytes());
        }
    } else {
        enc_size(out, wsize, BT_INT32);
        for &x in a {
            out.extend_from_slice(&x.to_le_bytes());
        }
    }
}

/// `bcf_enc_vchar`.
#[inline]
pub(crate) fn enc_vchar(out: &mut Vec<u8>, s: &[u8]) {
    enc_size(out, s.len(), BT_CHAR);
    out.extend_from_slice(s);
}

/// One FORMAT field of the line being encoded (htslib's `fmt_aux_t`).
#[derive(Default)]
struct Fmt {
    key: i32,
    is_gt: bool,
    /// the declared type (`BCF_HT_*`)
    htype: u32,
    max_m: usize,
    max_l: usize,
    max_g: usize,
    /// bytes per sample; None for a duplicate key, left out
    size: Option<usize>,
    /// strings, or 32-bit values (integers, GT, float bits)
    bytes: Vec<u8>,
    words: Vec<u32>,
}

/// Encodes VCF lines as BCF records against a header. Reuse one per
/// thread: it keeps its buffers.
#[derive(Default)]
pub struct Encoder {
    shared: Vec<u8>,
    indiv: Vec<u8>,
    ints: Vec<i32>,
    floats: Vec<u32>,
    fmts: Vec<Fmt>,
    /// where each sample's column is in the line
    seen: Vec<(usize, usize)>,
}

/// The byte at `i`, or 0 past the end (C strings end in NUL).
#[inline]
fn at(s: &[u8], i: usize) -> u8 {
    if i < s.len() { s[i] } else { 0 }
}

/// Whether htslib 1.25's `vcf_parse` fails on a NUL byte in the FORMAT
/// column or the sample columns of `line` (a VCF data line, of a header
/// with `nsamples` samples), as it does for a line [`Encoder::encode`]
/// refuses (`vcf_parse_format_max3`: "Unexpected character found in
/// FORMAT fields"): one in FORMAT, unless FORMAT reads as `.` up to it, or
/// in the first `nsamples` sample columns of a FORMAT other than `.`.
/// Lines copied without being encoded (`norm` from VCF to VCF) are checked
/// with this.
pub(crate) fn nul_in_samples(line: &[u8], nsamples: usize) -> bool {
    if nsamples == 0 || memchr::memchr(0, line).is_none() {
        return false;
    }
    let mut cols = line.split(|&b| b == b'\t').skip(8);
    let Some(fmt) = cols.next() else { return false };
    match memchr::memchr(0, fmt) {
        Some(i) => fmt[..i] != *b".",
        None if fmt == b"." => false,
        None => cols.take(nsamples).any(|c| memchr::memchr(0, c).is_some()),
    }
}

impl Encoder {
    pub fn new() -> Encoder {
        Encoder::default()
    }

    /// Appends `line` (a VCF data line without its newline) to `out` as a
    /// BCF record against `hdr`, as `vcf_parse` then `bcf_write` would
    /// write it.
    pub fn encode(&mut self, hdr: &BcfHeader, line: &[u8], out: &mut Vec<u8>) -> Result<()> {
        self.shared.clear();
        self.indiv.clear();
        let mut cols = [(0usize, 0usize); 8];
        let mut start = 0;
        for (k, c) in cols.iter_mut().enumerate() {
            let end = match memchr::memchr(b'\t', &line[start..]) {
                Some(i) => start + i,
                None if k == 7 => line.len(),
                None => bail!("a VCF line needs 8 columns, this has {}", k + 1),
            };
            *c = (start, end);
            start = end + 1;
        }
        let col = |k: usize| &line[cols[k].0..cols[k].1];
        let chrom = col(0);
        let Some(rid) = hdr.contig_id(chrom) else {
            return Err(Undeclared::new(Missing::Contig, chrom).into());
        };
        let (pos1, used, overflow) = str2uint(col(1), 62);
        if overflow {
            bail!("POS {} is too large", String::from_utf8_lossy(col(1)));
        }
        if used != col(1).len() {
            bail!("POS {} is not a number", String::from_utf8_lossy(col(1)));
        }
        let pos = pos1 as i64 - 1;
        if pos >= i32::MAX as i64 {
            bail!("POS {pos1} is past what BCF can hold (2^31 - 1); write VCF instead");
        }
        let id = col(2);
        if id == b"." {
            enc_size(&mut self.shared, 0, BT_CHAR);
        } else {
            enc_vchar(&mut self.shared, id);
        }
        enc_vchar(&mut self.shared, col(3));
        let mut n_allele = 1usize;
        let alt = col(4);
        if alt != b"." {
            for a in alt.split(|&c| c == b',') {
                if n_allele == u16::MAX as usize {
                    bail!("more ALT alleles than BCF can hold");
                }
                enc_vchar(&mut self.shared, a);
                n_allele += 1;
            }
        }
        let qual = col(5);
        let qual_bits = if qual == b"." { FLOAT_MISSING } else { to_f32(strtod(qual).0).to_bits() };
        let flt = col(6);
        if flt == b"." {
            enc_vint(&mut self.shared, &[], 0);
        } else {
            let flt = flt.strip_suffix(b";").unwrap_or(flt);
            self.ints.clear();
            for t in flt.split(|&c| c == b';') {
                match hdr.tag_id(t).filter(|&i| hdr.is_filter(i)) {
                    Some(i) => self.ints.push(i as i32),
                    None if hdr.tag_id(t).is_some() => self.ints.push(hdr.tag_id(t).expect("just seen") as i32),
                    None => return Err(Undeclared::new(Missing::Filter, t).into()),
                }
            }
            let ints = std::mem::take(&mut self.ints);
            enc_vint(&mut self.shared, &ints, 0);
            self.ints = ints;
        }
        let info = col(7);
        let n_info = if info == b"." { 0 } else { self.info(hdr, info)? };
        let (n_sample, n_fmt) = if hdr.samples().is_empty() || cols[7].1 >= line.len() {
            (0, 0)
        } else {
            self.format(hdr, &line[cols[7].1 + 1..])?
        };
        if n_sample != hdr.samples().len() {
            bail!("the line has {n_sample} samples, the header {}", hdr.samples().len());
        }
        let rlen = get_rlen(hdr, pos, n_allele, n_info, n_sample, n_fmt, &self.shared, &self.indiv);
        put_fixed(out, &self.shared, &self.indiv, rid as i32, pos, rlen, qual_bits, n_info, n_allele, n_sample, n_fmt);
        out.extend_from_slice(&self.shared);
        out.extend_from_slice(&self.indiv);
        Ok(())
    }

    /// `vcf_parse_info`: the INFO column into the shared section; the
    /// number of fields.
    fn info(&mut self, hdr: &BcfHeader, s: &[u8]) -> Result<usize> {
        let s = s.strip_suffix(b";").unwrap_or(s);
        let mut n_info = 0usize;
        let mut key = 0;
        loop {
            let mut r = key;
            while r < s.len() && s[r] != b';' && s[r] != b'=' {
                r += 1;
            }
            if n_info == u16::MAX as usize {
                bail!("more INFO fields than BCF can hold");
            }
            let c = at(s, r);
            let (val, end, c) = if c == b'=' {
                let v = r + 1;
                let e = v + memchr::memchr(b';', &s[v..]).unwrap_or(s.len() - v);
                (Some(&s[v..e]), e, at(s, e))
            } else {
                (None, r, c)
            };
            let k = &s[key..r];
            if k.is_empty() {
                if c == 0 {
                    break;
                }
                key = end + 1;
                continue;
            }
            let Some((id, def)) = hdr.tag_id(k).and_then(|i| hdr.info(i).map(|d| (i, d))) else {
                return Err(Undeclared::new(Missing::Info, k).into());
            };
            n_info += 1;
            enc_int1(&mut self.shared, id as i32);
            match val {
                None => enc_size(&mut self.shared, 0, BT_NULL),
                Some(v) if matches!(def.ty, TagType::Flag | TagType::String) => enc_vchar(&mut self.shared, v),
                Some(v) => {
                    let n_val = 1 + memchr::memchr_iter(b',', v).count();
                    let mut t = 0;
                    if def.ty == TagType::Integer {
                        self.ints.clear();
                        for _ in 0..n_val {
                            let rest = v.get(t..).unwrap_or_default();
                            let (x, used, ovf) = str2int(rest);
                            let x = if used == 0 || ovf || x < MIN_INT32 as i64 || x > i32::MAX as i64 {
                                INT32_MISSING
                            } else {
                                x as i32
                            };
                            self.ints.push(x);
                            t += used;
                            while t < v.len() && v[t] != b',' {
                                t += 1;
                            }
                            t += 1;
                        }
                        let ints = std::mem::take(&mut self.ints);
                        if n_val == 1 {
                            enc_int1(&mut self.shared, ints[0]);
                        } else {
                            enc_vint(&mut self.shared, &ints, 0);
                        }
                        self.ints = ints;
                    } else {
                        self.floats.clear();
                        for _ in 0..n_val {
                            let rest = v.get(t..).unwrap_or_default();
                            let (x, used) = strtod(rest);
                            self.floats.push(if used == 0 { FLOAT_MISSING } else { to_f32(x).to_bits() });
                            t += used;
                            while t < v.len() && v[t] != b',' {
                                t += 1;
                            }
                            t += 1;
                        }
                        enc_size(&mut self.shared, n_val, BT_FLOAT);
                        for &f in &self.floats {
                            self.shared.extend_from_slice(&f.to_le_bytes());
                        }
                    }
                }
            }
            if c == 0 {
                break;
            }
            key = end + 1;
        }
        Ok(n_info)
    }

    /// `vcf_parse_format`: FORMAT and the samples into the sample section;
    /// the number of samples and of FORMAT fields.
    fn format(&mut self, hdr: &BcfHeader, rest: &[u8]) -> Result<(usize, usize)> {
        let nsamples = hdr.samples().len();
        let (fmt, samples) = match memchr::memchr(b'\t', rest) {
            Some(i) => (&rest[..i], &rest[i + 1..]),
            None => bail!("a FORMAT column with no sample columns"),
        };
        if let Some(i) = memchr::memchr(0, fmt) {
            // htslib reads FORMAT as a C string, up to the NUL
            if fmt[..i] == *b"." {
                return Ok((nsamples, 0));
            }
            bail!("a NUL in the FORMAT column");
        }
        if fmt == b"." {
            return Ok((nsamples, 0));
        }
        // dict2
        let mut nf = 0;
        for k in fmt.split(|&c| c == b':') {
            if nf >= 255 {
                bail!("more FORMAT fields than BCF can hold (255)");
            }
            if k == b"." {
                bail!("a FORMAT field named '.'");
            }
            let Some((id, def)) = hdr.tag_id(k).and_then(|i| hdr.format(i).map(|d| (i, d))) else {
                return Err(Undeclared::new(Missing::Format, k).into());
            };
            if self.fmts.len() <= nf {
                self.fmts.push(Fmt::default());
            }
            let f = &mut self.fmts[nf];
            f.key = id as i32;
            f.is_gt = k == b"GT";
            f.htype = match def.ty {
                TagType::Flag => 0,
                TagType::Integer => 1,
                TagType::Float => 2,
                TagType::String => 3,
            };
            f.max_m = 0;
            f.max_l = 0;
            f.max_g = 0;
            nf += 1;
        }
        let fmts = &mut self.fmts[..nf];
        // max3: the largest vector, string and ploidy of each field
        let mut n_sample = 0;
        let mut sit = samples.split(|&c| c == b'\t');
        let seen = &mut self.seen;
        seen.clear();
        let base = samples.as_ptr() as usize;
        for smp in sit.by_ref() {
            let (mut j, mut m, mut g, mut r_start) = (0usize, 1usize, 1usize, 0usize);
            let close = |f: &mut Fmt, l: usize, m: usize, g: usize| {
                f.max_m = f.max_m.max(m);
                f.max_l = f.max_l.max(l);
                if f.is_gt {
                    f.max_g = f.max_g.max(g);
                }
            };
            for (r, &c) in smp.iter().enumerate() {
                match c {
                    b',' => m += 1,
                    b'|' | b'/' => {
                        if fmts[j].is_gt {
                            g += 1;
                        }
                    }
                    0 => bail!("a NUL in the sample columns"),
                    b':' => {
                        close(&mut fmts[j], r - r_start, m, g);
                        r_start = r;
                        m = 1;
                        g = 1;
                        j += 1;
                        if j >= nf {
                            bail!("a sample has more fields than FORMAT lists");
                        }
                    }
                    _ => {}
                }
            }
            close(&mut fmts[j], smp.len() - r_start, m, g);
            let off = smp.as_ptr() as usize - base;
            seen.push((off, off + smp.len()));
            n_sample += 1;
            if n_sample == nsamples {
                break;
            }
        }
        // whether the last sample ends the line
        let at_eol = sit.next().is_none();
        if at_eol && seen.last().is_some_and(|&(a, b)| a == b) {
            // htslib doesn't count an empty last column
            bail!("the line has {} samples, the header {nsamples}", n_sample - 1);
        }
        // alloc4
        for (i, f) in fmts.iter_mut().enumerate() {
            let _ = i;
            if f.max_m == 0 {
                f.max_m = 1;
            }
            let size = match f.htype {
                3 => {
                    if f.is_gt {
                        f.max_g * 4
                    } else {
                        f.max_l
                    }
                }
                1 | 2 => f.max_m * 4,
                _ => bail!("FORMAT fields of type Flag can't be written to BCF"),
            };
            if size as u64 * n_sample as u64 > i32::MAX as u64 {
                bail!("the FORMAT fields of a line need more than 2 GB");
            }
            f.size = Some(size);
            f.bytes.clear();
            f.words.clear();
            if f.htype == 3 && !f.is_gt {
                f.bytes.resize(size * n_sample, 0);
            } else {
                f.words.resize(size / 4 * n_sample, 0);
            }
        }
        for i in 1..nf {
            if fmts[i].size.is_none() {
                continue;
            }
            if (0..i).any(|j| fmts[j].size.is_some() && fmts[j].key == fmts[i].key) {
                // htslib drops a repeated FORMAT field (and bcftools norm says nothing)
                fmts[i].size = None;
            }
        }
        // fill5
        let ver = hdr.version();
        for (m, &(a, b)) in seen.iter().enumerate() {
            let smp = &samples[a..b];
            let mut t = 0usize;
            let mut j = 0usize;
            loop {
                let z = &mut fmts[j];
                j += 1;
                match z.size {
                    None => {
                        while t < smp.len() && smp[t] != b':' {
                            t += 1;
                        }
                    }
                    Some(size) if z.htype == 3 && z.is_gt => {
                        let n = size / 4;
                        let x = &mut z.words[m * n..(m + 1) * n];
                        fill_gt(smp, &mut t, x, ver >= VCF44)?;
                    }
                    Some(size) if z.htype == 3 => {
                        let x = &mut z.bytes[m * size..(m + 1) * size];
                        let mut l = 0;
                        while t < smp.len() && smp[t] != b':' {
                            x[l] = smp[t];
                            l += 1;
                            t += 1;
                        }
                    }
                    Some(size) if z.htype == 1 => {
                        let n = size / 4;
                        let x = &mut z.words[m * n..(m + 1) * n];
                        let mut l = 0;
                        loop {
                            if at(smp, t) == b'.' {
                                x[l] = INT32_MISSING as u32;
                                t += 1;
                            } else {
                                let (v, used, ovf) = str2int(&smp[t..]);
                                x[l] = if used == 0 || ovf || v < MIN_INT32 as i64 || v > i32::MAX as i64 {
                                    INT32_MISSING as u32
                                } else {
                                    v as i32 as u32
                                };
                                t += used;
                            }
                            l += 1;
                            if at(smp, t) != b',' || l >= n {
                                break;
                            }
                            t += 1;
                        }
                        for w in &mut x[l..] {
                            *w = INT32_END as u32;
                        }
                    }
                    Some(size) => {
                        let n = size / 4;
                        let x = &mut z.words[m * n..(m + 1) * n];
                        let mut l = 0;
                        loop {
                            if at(smp, t) == b'.' && !at(smp, t + 1).is_ascii_digit() {
                                x[l] = FLOAT_MISSING;
                                t += 1;
                            } else {
                                let (v, used) = strtod(&smp[t..]);
                                x[l] = to_f32(v).to_bits();
                                t += used;
                            }
                            l += 1;
                            if at(smp, t) != b',' || l >= n {
                                break;
                            }
                            t += 1;
                        }
                        for w in &mut x[l..] {
                            *w = FLOAT_END;
                        }
                    }
                }
                match at(smp, t) {
                    0 if t >= smp.len() => break,
                    b':' => t += 1,
                    c => bail!("an unexpected character '{}' in a FORMAT value", c.escape_ascii()),
                }
                // htslib stops at the end of the line, so an empty last
                // field there is left out (`.`), not empty as elsewhere
                if t >= smp.len() && m + 1 == seen.len() && at_eol {
                    break;
                }
                if j >= nf {
                    bail!("a sample has more fields than FORMAT lists");
                }
            }
            // fields the sample leaves out
            for z in &mut fmts[j..] {
                let Some(size) = z.size else { continue };
                if z.htype == 3 && !z.is_gt {
                    if size > 0 {
                        let x = &mut z.bytes[m * size..(m + 1) * size];
                        x[0] = b'.';
                        x[1..].fill(0);
                    }
                } else {
                    let n = size / 4;
                    let x = &mut z.words[m * n..(m + 1) * n];
                    let (missing, end) = if z.htype == 2 {
                        (FLOAT_MISSING, FLOAT_END)
                    } else {
                        (INT32_MISSING as u32, INT32_END as u32)
                    };
                    if n > 0 {
                        x[0] = missing;
                        x[1..].fill(end);
                    }
                }
            }
        }
        // gt6
        let mut n_fmt = 0;
        if n_sample > 0 {
            for z in fmts.iter() {
                let Some(size) = z.size else { continue };
                n_fmt += 1;
                enc_int1(&mut self.indiv, z.key);
                if z.htype == 3 && !z.is_gt {
                    enc_size(&mut self.indiv, size, BT_CHAR);
                    self.indiv.extend_from_slice(&z.bytes);
                } else if z.htype == 1 || z.is_gt {
                    let a: &[i32] = bytemuck_i32(&z.words);
                    enc_vint(&mut self.indiv, a, size / 4);
                } else {
                    enc_size(&mut self.indiv, size / 4, BT_FLOAT);
                    for &w in &z.words {
                        self.indiv.extend_from_slice(&w.to_le_bytes());
                    }
                }
            }
        } else {
            n_fmt = fmts.iter().filter(|z| z.size.is_some()).count();
        }
        if self.indiv.len() > u32::MAX as usize {
            bail!("the FORMAT fields of a line are too long for BCF");
        }
        Ok((n_sample, n_fmt))
    }
}

/// The 32-bit words of a FORMAT buffer as signed integers.
fn bytemuck_i32(w: &[u32]) -> &[i32] {
    // SAFETY: u32 and i32 have the same size, alignment and validity
    unsafe { std::slice::from_raw_parts(w.as_ptr().cast::<i32>(), w.len()) }
}

/// One sample's GT, as `vcf_parse_format_fill5` reads it, into `x`
/// (padded with vector ends).
fn fill_gt(smp: &[u8], t: &mut usize, x: &mut [u32], v44: bool) -> Result<()> {
    let mut is_phased = 0u32;
    let (mut unreadable, mut overflow, mut max) = (false, false, 0u32);
    let (mut ploidy, mut anyunphased, mut prefix, mut unknown1) = (0usize, false, false, false);
    if v44 && matches!(at(smp, *t), b'|' | b'/') {
        is_phased = u32::from(smp[*t] == b'|');
        *t += 1;
        prefix = true;
    }
    let mut l = 0;
    loop {
        ploidy += 1;
        let v = if at(smp, *t) == b'.' {
            *t += 1;
            if l == 0 {
                unknown1 = true;
            }
            is_phased
        } else {
            let c = at(smp, *t);
            let val: u32 = if c.is_ascii_digit() && !at(smp, *t + 1).is_ascii_digit() {
                *t += 1;
                (c - b'0') as u32
            } else {
                let (n, used, ovf) = str2uint(&smp[*t..], 4 * 127 - 2);
                overflow |= ovf;
                unreadable |= used == 0;
                *t += used;
                n as u32
            };
            max = max.max(val);
            (val.wrapping_add(1) << 1) | is_phased
        };
        if l < x.len() {
            x[l] = v;
        }
        l += 1;
        anyunphased |= ploidy != 1 && is_phased == 0;
        let c = at(smp, *t);
        is_phased = u32::from(c == b'|');
        if c != b'|' && c != b'/' {
            break;
        }
        *t += 1;
    }
    if !prefix && !x.is_empty() {
        if ploidy == 1 {
            if !unknown1 {
                x[0] |= 1;
            }
        } else if !anyunphased {
            x[0] |= 1;
        }
    }
    if overflow || max > (i32::MAX as u32 >> 1) - 1 {
        bail!("a GT allele number is too large");
    }
    if unreadable {
        bail!("a GT value is not a number or '.'");
    }
    for w in x.iter_mut().skip(l) {
        *w = INT32_END as u32;
    }
    Ok(())
}

/// Writes the 32 bytes before a record's shared section (`bcf_write`).
#[allow(clippy::too_many_arguments)]
pub(crate) fn put_fixed(
    out: &mut Vec<u8>,
    shared: &[u8],
    indiv: &[u8],
    rid: i32,
    pos: i64,
    rlen: i64,
    qual_bits: u32,
    n_info: usize,
    n_allele: usize,
    n_sample: usize,
    n_fmt: usize,
) {
    out.extend_from_slice(&(shared.len() as u32 + 24).to_le_bytes());
    out.extend_from_slice(&(indiv.len() as u32).to_le_bytes());
    out.extend_from_slice(&rid.to_le_bytes());
    out.extend_from_slice(&(pos as u32).to_le_bytes());
    out.extend_from_slice(&(rlen as u32).to_le_bytes());
    out.extend_from_slice(&qual_bits.to_le_bytes());
    out.extend_from_slice(&(n_info as u16).to_le_bytes());
    out.extend_from_slice(&(n_allele as u16).to_le_bytes());
    out.extend_from_slice(&((n_fmt as u32) << 24 | n_sample as u32).to_le_bytes());
}

/// What normalisation changed in a record read from BCF.
pub(crate) struct Patch<'a> {
    pub pos0: i64,
    /// REF then the ALTs, as text
    pub alleles: &'a [&'a [u8]],
    /// a new INFO/END value
    pub end: Option<i32>,
    /// the position to work rlen out at (htslib does it before it moves
    /// the record unless END changes); None keeps the record's rlen (only
    /// the letter case of the alleles changed)
    pub rlen_pos: Option<i64>,
}

/// Appends to `out` the record `rec` with the changes in `p`, as htslib
/// writes a record that `bcf_update_alleles_str` (and
/// `bcf_update_info_int32` for END) changed: alleles encoded again, END
/// encoded again where it stands, everything else as it was read.
pub(crate) fn patch_record(rec: &BcfRecord, hdr: &BcfHeader, p: &Patch, out: &mut Vec<u8>) {
    let raw = rec.raw();
    let (a0, a1) = rec.allele_span();
    let info0 = rec.info_start();
    let indiv = rec.indiv();
    let shared_end = raw.len() - indiv.len();
    let mut shared = Vec::with_capacity(shared_end + 64);
    shared.extend_from_slice(&raw[FIXED..a0]);
    for a in p.alleles {
        enc_vchar(&mut shared, a);
    }
    let endid = hdr.tag_id(b"END");
    match p.end {
        // INFO and FILTER unpacked: an empty FILTER is written as htslib encodes one
        Some(_) if rec.filters().is_empty() => shared.push(0),
        _ => shared.extend_from_slice(&raw[a1..info0]),
    }
    let mut f = info0;
    let mut done = false;
    for _ in 0..rec.n_info() {
        let (k, q) = dec_typed_int1(raw, f).expect("checked");
        let (n, t, q) = dec_size(raw, q).expect("checked");
        let e = q + (n << shift(t));
        match (p.end, endid) {
            (Some(v), Some(id)) if !done && k as i64 == id as i64 => {
                enc_int1(&mut shared, k);
                enc_int1(&mut shared, v);
                done = true;
            }
            _ => shared.extend_from_slice(&raw[f..e]),
        }
        f = e;
    }
    shared.extend_from_slice(&raw[f..shared_end]);
    let rlen = match p.rlen_pos {
        None => rec.rlen(),
        Some(pos) => get_rlen(hdr, pos, p.alleles.len(), rec.n_info(), rec.n_sample(), rec.n_fmt(), &shared, indiv),
    };
    put_fixed(
        out,
        &shared,
        indiv,
        rec.rid(),
        p.pos0,
        rlen,
        rec.qual_bits(),
        rec.n_info(),
        p.alleles.len(),
        rec.n_sample(),
        rec.n_fmt(),
    );
    out.extend_from_slice(&shared);
    let at = out.len();
    out.extend_from_slice(indiv);
    rec.fix_indiv(hdr, &mut out[at..]);
}

#[cfg(test)]
mod tests {
    use super::*;

    fn vint(a: &[i32]) -> Vec<u8> {
        let mut v = Vec::new();
        enc_vint(&mut v, a, 0);
        v
    }

    #[test]
    fn integers_take_the_smallest_type() {
        let mut v = Vec::new();
        enc_int1(&mut v, 5);
        enc_int1(&mut v, -120);
        enc_int1(&mut v, -121);
        enc_int1(&mut v, 127);
        enc_int1(&mut v, 128);
        enc_int1(&mut v, -32761);
        enc_int1(&mut v, INT32_MISSING);
        enc_int1(&mut v, INT32_END);
        assert_eq!(
            v,
            [0x11, 5, 0x11, 0x88, 0x12, 0x87, 0xff, 0x11, 127, 0x12, 128, 0, 0x13, 0x07, 0x80, 0xff, 0xff, 0x11, 0x80, 0x11, 0x81]
        );
        // missing and vector end don't widen a vector
        assert_eq!(vint(&[1, INT32_MISSING, INT32_END]), [0x31, 1, 0x80, 0x81]);
        assert_eq!(vint(&[1, -121]), [0x22, 1, 0, 0x87, 0xff]);
        assert_eq!(vint(&[]), [0x00]);
        let mut s = Vec::new();
        enc_size(&mut s, 15, BT_CHAR);
        enc_size(&mut s, 200, BT_INT8);
        enc_size(&mut s, 40000, BT_FLOAT);
        assert_eq!(s, [0xf7, 0x11, 15, 0xf1, 0x12, 200, 0, 0xf5, 0x13, 0x40, 0x9c, 0, 0]);
    }

    #[test]
    fn genotypes_as_htslib_encodes_them() {
        let gt = |s: &str, n: usize, v44: bool| {
            let mut x = vec![0u32; n];
            let mut t = 0;
            fill_gt(s.as_bytes(), &mut t, &mut x, v44).map(|_| x)
        };
        assert_eq!(gt("0/1", 2, false).unwrap(), [2, 4]);
        assert_eq!(gt("0|1", 2, false).unwrap(), [3, 5]);
        assert_eq!(gt("1", 2, false).unwrap(), [5, INT32_END as u32]);
        assert_eq!(gt(".", 1, false).unwrap(), [0]);
        assert_eq!(gt("./.", 2, false).unwrap(), [0, 0]);
        assert_eq!(gt("|0/1", 3, true).unwrap(), [3, 4, INT32_END as u32]);
        assert!(gt("/0/1", 3, false).is_err());
        assert!(gt("x", 1, false).is_err());
        assert!(gt("1073741823", 1, false).is_err());
    }

    /// Records as `bcftools view -Ou` (1.25) writes them, and back to the
    /// VCF `bcftools view` writes: floats (missing, nan, inf, -inf), Number=.
    /// strings, Flag and Character, per-sample padding of integer, float and
    /// string vectors, a GT shorter in one sample, an absent ALT, `PASS`
    /// among other filters, FORMAT `.` with samples, a value needing int16.
    #[test]
    fn records_as_bcftools_writes_them() {
        let hdr = BcfHeader::parse(
            b"##fileformat=VCFv4.3\n##contig=<ID=c1,length=100>\n##FILTER=<ID=q10,Description=\"q\">\n\
##INFO=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n##INFO=<ID=AF,Number=A,Type=Float,Description=\"a\">\n\
##INFO=<ID=FL,Number=0,Type=Flag,Description=\"f\">\n##INFO=<ID=S,Number=.,Type=String,Description=\"s\">\n\
##INFO=<ID=C,Number=1,Type=Character,Description=\"c\">\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"a\">\n##FORMAT=<ID=GL,Number=G,Type=Float,Description=\"l\">\n\
##FORMAT=<ID=FT,Number=1,Type=String,Description=\"t\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\n",
        )
        .unwrap();
        let cases: [(&str, &str, &str); 3] = [
            (
                "c1\t5\trs1;x\tAC\tA,ACC\t.\t.\tDP=300;AF=.,nan;FL;S=ab,c;C=z\tGT:AD:GL:FT\t0/1:1,2,3:-0.5,inf,-inf,.,1e-3,7:pass\t1|2|.:.,40000:.:",
                "46000000640000000000000004000000020000000100807f0500030002000004577273313b78274143174137414343001102122c011103250100807f0000c07f11040011054761622c631106177a11073102048105070111083301000000020000000300000000000080409c000001000080110965000000bf0000807f000080ff0100807f6f12833a0000e0400100807f0200807f0200807f0200807f0200807f0200807f110a5770617373002e00000000",
                "c1\t5\trs1;x\tAC\tA,ACC\t.\t.\tDP=300;AF=.,nan;FL;S=ab,c;C=z\tGT:AD:GL:FT\t0/1:1,2,3:-0.5,inf,-inf,.,0.001,7:pass\t1|2|.:.,40000:.:.",
            ),
            (
                "c1\t9\t.\tG\t.\t1.5\tPASS\t.\tGT:FT\t.:abc\t0",
                "1d000000100000000000000008000000010000000000c03f000001000200000207174711001107110003110a47616263002e000000",
                "c1\t9\t.\tG\t.\t1.5\tPASS\t.\tGT:FT\t.:abc\t0:.",
            ),
            (
                "c1\t12\t.\tT\tC\t0\tq10;PASS\tDP=-121\t.\t.\t.",
                "2500000000000000000000000b00000001000000000000000100020002000000071754174321010011021287ff",
                "c1\t12\t.\tT\tC\t0\tq10;PASS\tDP=-121\t.\t.\t.",
            ),
        ];
        let mut enc = Encoder::new();
        for (line, bytes, vcf) in cases {
            let mut out = Vec::new();
            enc.encode(&hdr, line.as_bytes(), &mut out).unwrap();
            let hex: String = out.iter().map(|b| format!("{b:02x}")).collect();
            assert_eq!(hex, bytes, "{line}");
            let rec = BcfRecord::parse(&out, &hdr).unwrap();
            let mut text = Vec::new();
            crate::bcf::format_record(&rec, &hdr, &mut text).unwrap();
            assert_eq!(String::from_utf8(text).unwrap(), vcf);
        }
    }
}
