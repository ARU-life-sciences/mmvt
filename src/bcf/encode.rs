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
    /// [`fill_fast`]: 32-bit values per sample in `words` so far
    stride: usize,
    /// [`fill_fast`]: each sample's string (start, end) in the sample
    /// columns; (0, 0) for a string the sample leaves out
    spans: Vec<(u32, u32)>,
    /// [`fill_fast`]: the key and the stride it ended with on the last
    /// line it read, the stride to start from if the key is the same
    last: (i32, usize),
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
    /// the FILTER, INFO and FORMAT numbers the last line had at each place
    /// (guesses, see [`tag_id_at`])
    flt_ids: Vec<u32>,
    info_ids: Vec<u32>,
    fmt_ids: Vec<u32>,
    /// whether this line's INFO has END or SVLEN (else [`get_rlen`] need
    /// not look there)
    len_keys: bool,
    /// tests: every line through the exact path, none through [`fill_fast`]
    #[cfg(test)]
    exact: bool,
    /// tests: lines read by [`fill_fast`]
    #[cfg(test)]
    fast_lines: usize,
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
        self.len_keys = false;
        let mut cols = [(0usize, 0usize); 8];
        let mut start = 0;
        for (k, c) in cols.iter_mut().enumerate() {
            let end = match find(line, start, b'\t') {
                Some(i) => i,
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
        let symbolic = alt != b"." && memchr::memchr(b'<', alt).is_some();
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
            for (k, t) in flt.split(|&c| c == b';').enumerate() {
                // any name the header has, a FILTER or not, is written
                match tag_id_at(hdr, &mut self.flt_ids, k, t) {
                    Some(i) => self.ints.push(i as i32),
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
        let rlen = if !self.len_keys && !symbolic {
            // what get_rlen gives with no INFO/END or SVLEN and no symbolic
            // allele (so no FORMAT/LEN either): REF's length, at least 1
            let r = (col(3).len() as i64).max(1);
            debug_assert_eq!(r, get_rlen(hdr, pos, n_allele, n_info, n_sample, n_fmt, &self.shared, &self.indiv));
            r
        } else {
            // without END and SVLEN, get_rlen's walk of the INFO finds nothing
            let info_rlen = if self.len_keys { n_info } else { 0 };
            get_rlen(hdr, pos, n_allele, info_rlen, n_sample, n_fmt, &self.shared, &self.indiv)
        };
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
                let e = find(s, v, b';').unwrap_or(s.len());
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
            let Some((id, def)) = tag_id_at(hdr, &mut self.info_ids, n_info, k).and_then(|i| hdr.info(i).map(|d| (i, d))) else {
                return Err(Undeclared::new(Missing::Info, k).into());
            };
            n_info += 1;
            if Some(id) == hdr.end_id() || Some(id) == hdr.svlen_id() {
                self.len_keys = true;
            }
            enc_int1(&mut self.shared, id as i32);
            match val {
                None => enc_size(&mut self.shared, 0, BT_NULL),
                Some(v) if matches!(def.ty, TagType::Flag | TagType::String) => enc_vchar(&mut self.shared, v),
                Some(v) => {
                    let n_val = 1 + if v.len() <= 16 { v.iter().filter(|&&c| c == b',').count() } else { memchr::memchr_iter(b',', v).count() };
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
        let (fmt, samples) = match find(rest, 0, b'\t') {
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
            let Some((id, def)) = tag_id_at(hdr, &mut self.fmt_ids, nf, k).and_then(|i| hdr.format(i).map(|d| (i, d))) else {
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
        #[cfg(test)]
        let fast = !self.exact;
        #[cfg(not(test))]
        let fast = true;
        if fast && fill_fast(fmts, samples, nsamples) {
            #[cfg(test)]
            {
                self.fast_lines += 1;
            }
            return self.gt6(nf, nsamples);
        }
        let ver = hdr.version();
        for f in fmts.iter_mut() {
            (f.max_m, f.max_l, f.max_g) = (0, 0, 0);
        }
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
        self.gt6(nf, n_sample)
    }

    /// `vcf_parse_format_gt6`: the first `nf` FORMAT fields, filled for
    /// `n_sample` samples, into the sample section; the number of samples
    /// and of FORMAT fields.
    fn gt6(&mut self, nf: usize, n_sample: usize) -> Result<(usize, usize)> {
        let fmts = &self.fmts[..nf];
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

/// `vcf_parse_format`'s max3, alloc4 and fill5 in one pass over `s`, the
/// sample columns, for a line every value of which reads one way: no
/// repeated or Flag FORMAT field, no empty value, GT alleles that are `.`
/// or up to nine digits with no leading phase mark, integers of up to nine
/// digits with an optional `-`, floats that start with a digit, `.`, `-`
/// or `+`, no NUL in a string, no more fields in a sample than FORMAT
/// lists, and at least `nsamples` sample columns. The fields come out as
/// the exact path leaves them (sizes from the same maxima, the same values
/// and padding). Returns false for any other line, which the exact path
/// then reads from the start (its maxima need clearing first).
fn fill_fast(fmts: &mut [Fmt], s: &[u8], nsamples: usize) -> bool {
    let nf = fmts.len();
    for i in 0..nf {
        let f = &fmts[i];
        if f.htype == 0 || (f.is_gt && f.htype != 3) || fmts[..i].iter().any(|g| g.key == f.key) {
            return false;
        }
    }
    for f in fmts.iter_mut() {
        f.words.clear();
        f.bytes.clear();
        f.spans.clear();
        if f.htype == 3 && !f.is_gt {
            f.stride = 0;
        } else {
            // as long as the last line's, or one
            f.stride = if f.last.0 == f.key { f.last.1.max(1) } else { 1 };
            f.words.resize(nsamples * f.stride, 0);
        }
    }
    let n = s.len();
    let at = |p: usize| if p < n { s[p] } else { b'\t' };
    let mut p = 0usize;
    let gt_first = fmts[0].is_gt;
    for m in 0..nsamples {
        let mut j = 0usize;
        // the commonest GTs of all, two alleles of one digit or `.` (`0|1`,
        // `1/1`, `./.`), read at once into what the loop below makes of
        // them: an allele's code (0 for `.`) shifted, both with the phase
        // mark between them, max_g 2, max_l 3
        if gt_first && fmts[0].stride >= 2 && p + 3 <= n {
            let (a, c, b) = (GT_CODE[s[p] as usize], s[p + 1], GT_CODE[s[p + 2] as usize]);
            let t = at(p + 3);
            if a != u8::MAX
                && b != u8::MAX
                && matches!(c, b'|' | b'/')
                && ((t == b'\t' && nf == 1) || (t == b':' && nf > 1))
            {
                let f = &mut fmts[0];
                let ph = u32::from(c == b'|');
                let w = &mut f.words[m * f.stride..(m + 1) * f.stride];
                w[0] = u32::from(a) << 1 | ph;
                w[1] = u32::from(b) << 1 | ph;
                w[2..].fill(INT32_END as u32);
                f.max_g = f.max_g.max(2);
                f.max_l = f.max_l.max(3);
                if t == b':' {
                    // on to the second field
                    p += 4;
                    j = 1;
                } else {
                    if p + 3 >= n && m + 1 < nsamples {
                        return false;
                    }
                    p += 4;
                    continue;
                }
            }
        }
        loop {
            let f = &mut fmts[j];
            let start = p;
            if f.htype == 3 && !f.is_gt {
                while p < n && !matches!(s[p], b':' | b'\t' | 0) {
                    p += 1;
                }
                if at(p) == 0 {
                    return false;
                }
                f.spans.push((start as u32, p as u32));
            } else {
                let mut count = 0usize;
                let put = |f: &mut Fmt, count: &mut usize, v: u32| {
                    if *count == f.stride {
                        grow(f, m, *count + 1);
                    }
                    f.words[m * f.stride + *count] = v;
                    *count += 1;
                };
                if f.is_gt {
                    let (mut phased, mut anyunphased, mut unknown1) = (0u32, false, false);
                    loop {
                        let c = at(p);
                        let v = if c == b'.' {
                            p += 1;
                            unknown1 |= count == 0;
                            phased
                        } else if c.is_ascii_digit() {
                            let (val, q) = digits(s, p);
                            if q - p > 9 || val > (i32::MAX as u32 >> 1) - 1 {
                                return false;
                            }
                            p = q;
                            ((val + 1) << 1) | phased
                        } else {
                            return false;
                        };
                        anyunphased |= count > 0 && phased == 0;
                        put(f, &mut count, v);
                        let c = at(p);
                        phased = u32::from(c == b'|');
                        if c != b'|' && c != b'/' {
                            break;
                        }
                        p += 1;
                    }
                    // htslib's phasing of the first allele (no leading mark)
                    if (count == 1 && !unknown1) || (count > 1 && !anyunphased) {
                        f.words[m * f.stride] |= 1;
                    }
                    f.max_g = f.max_g.max(count);
                } else if f.htype == 1 {
                    loop {
                        let c = at(p);
                        let v = if c == b'.' {
                            p += 1;
                            INT32_MISSING as u32
                        } else {
                            let neg = c == b'-';
                            let (val, q) = digits(s, p + usize::from(neg));
                            let nd = q - p - usize::from(neg);
                            if nd == 0 || nd > 9 {
                                return false;
                            }
                            p = q;
                            if neg { (val as i32).wrapping_neg() as u32 } else { val }
                        };
                        put(f, &mut count, v);
                        if at(p) != b',' {
                            break;
                        }
                        p += 1;
                    }
                    f.max_m = f.max_m.max(count);
                } else {
                    loop {
                        let c = at(p);
                        let v = if c == b'.' && !at(p + 1).is_ascii_digit() {
                            p += 1;
                            FLOAT_MISSING
                        } else if c.is_ascii_digit() || matches!(c, b'.' | b'-' | b'+') {
                            let (v, used) = strtod(&s[p..]);
                            if used == 0 {
                                return false;
                            }
                            p += used;
                            to_f32(v).to_bits()
                        } else {
                            return false;
                        };
                        put(f, &mut count, v);
                        if at(p) != b',' {
                            break;
                        }
                        p += 1;
                    }
                    f.max_m = f.max_m.max(count);
                }
                let end = if f.htype == 2 { FLOAT_END } else { INT32_END as u32 };
                let at_m = m * f.stride;
                f.words[at_m + count..at_m + f.stride].fill(end);
            }
            let len = p - start;
            if len == 0 {
                return false;
            }
            f.max_l = f.max_l.max(len + usize::from(j > 0));
            match at(p) {
                b':' => {
                    p += 1;
                    j += 1;
                    if j == nf {
                        return false;
                    }
                }
                b'\t' => break,
                _ => return false,
            }
        }
        // the fields the sample leaves out
        for f in &mut fmts[j + 1..] {
            if f.htype == 3 && !f.is_gt {
                f.spans.push((0, 0));
            } else {
                let (missing, end) = if f.htype == 2 { (FLOAT_MISSING, FLOAT_END) } else { (INT32_MISSING as u32, INT32_END as u32) };
                let x = &mut f.words[m * f.stride..(m + 1) * f.stride];
                x[0] = missing;
                x[1..].fill(end);
            }
        }
        if p >= n && m + 1 < nsamples {
            return false;
        }
        p += 1;
    }
    // alloc4, and the strings laid out
    for f in fmts.iter_mut() {
        let size = if f.htype == 3 && !f.is_gt {
            f.max_l
        } else if f.is_gt {
            f.max_g * 4
        } else {
            f.max_m.max(1) * 4
        };
        if size == 0 || size as u64 * nsamples as u64 > i32::MAX as u64 {
            return false;
        }
        f.size = Some(size);
        if f.htype == 3 && !f.is_gt {
            f.bytes.resize(size * nsamples, 0);
            for (x, &(a, b)) in f.bytes.chunks_exact_mut(size).zip(&f.spans) {
                if b == 0 {
                    x[0] = b'.';
                } else {
                    x[..(b - a) as usize].copy_from_slice(&s[a as usize..b as usize]);
                }
            }
        } else {
            let k = size / 4;
            if k > f.stride {
                // not met: the stride grows to the longest vector
                return false;
            }
            if k < f.stride {
                // started from the last line's, longer than this line needs
                for i in 1..nsamples {
                    f.words.copy_within(i * f.stride..i * f.stride + k, i * k);
                }
                f.words.truncate(k * nsamples);
                f.stride = k;
            }
            f.last = (f.key, k);
        }
    }
    true
}

/// `hdr.tag_id(k)`, trying first the number `k`'s place `i` had on the
/// last line (`ids[i]`), which holds if the header gives that number `k`'s
/// name (names and numbers are one to one), and noting the number found.
#[inline]
fn tag_id_at(hdr: &BcfHeader, ids: &mut Vec<u32>, i: usize, k: &[u8]) -> Option<usize> {
    if let Some(&g) = ids.get(i)
        && hdr.tag_name(g as usize) == Some(k)
    {
        return Some(g as usize);
    }
    let id = hdr.tag_id(k)?;
    if ids.len() <= i {
        ids.resize(i + 1, u32::MAX);
    }
    ids[i] = id as u32;
    Some(id)
}

/// A one-character GT allele's code before the phase bit: `.` 0, a digit
/// its value plus one; `u8::MAX` for anything else.
const GT_CODE: [u8; 256] = {
    let mut t = [u8::MAX; 256];
    t[b'.' as usize] = 0;
    let mut d = 0;
    while d < 10 {
        t[(b'0' + d) as usize] = d + 1;
        d += 1;
    }
    t
};

/// The value of the ASCII digits at `s[p..]`, and where they end (nine at
/// most are summed; callers refuse more).
#[inline]
fn digits(s: &[u8], mut p: usize) -> (u32, usize) {
    let mut v = 0u32;
    let start = p;
    while p < s.len() && s[p].is_ascii_digit() {
        if p - start < 9 {
            v = v * 10 + (s[p] - b'0') as u32;
        }
        p += 1;
    }
    (v, p)
}

/// Makes room in `f.words` for `stride` values per sample, samples
/// `0..=m` moved to their new places and padded with vector ends.
#[cold]
fn grow(f: &mut Fmt, m: usize, stride: usize) {
    let old = f.stride;
    let nsamples = f.words.len() / old;
    let end = if f.htype == 2 { FLOAT_END } else { INT32_END as u32 };
    f.words.resize(nsamples * stride, end);
    for i in (0..=m).rev() {
        f.words.copy_within(i * old..(i + 1) * old, i * stride);
        f.words[i * stride + old..(i + 1) * stride].fill(end);
    }
    f.stride = stride;
}

/// The first `c` in `s` at or after `i`: the first 16 bytes looked at one
/// by one (VCF columns and values are mostly short), memchr past them.
#[inline]
fn find(s: &[u8], i: usize, c: u8) -> Option<usize> {
    let near = (i + 16).min(s.len());
    if let Some(k) = s.get(i..near).and_then(|w| w.iter().position(|&b| b == c)) {
        return Some(i + k);
    }
    memchr::memchr(c, s.get(near..)?).map(|k| near + k)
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
    let endid = hdr.end_id();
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
    /// The one-pass reading of the samples ([`fill_fast`]) gives what the
    /// exact port of htslib's gives, or leaves the line to it: random lines
    /// from awkward pieces (empty, signed, long, malformed values; missing,
    /// extra and repeated fields; too few or many columns), before and from
    /// VCF 4.4, through both.
    #[test]
    fn fast_sample_reading_matches_the_exact_path() {
        let head = |v: &str| {
            BcfHeader::parse(
                format!(
                    "##fileformat=VCFv{v}\n##contig=<ID=c1,length=100>\n\
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n##FORMAT=<ID=I,Number=.,Type=Integer,Description=\"i\">\n\
##FORMAT=<ID=F,Number=.,Type=Float,Description=\"f\">\n##FORMAT=<ID=S,Number=1,Type=String,Description=\"s\">\n\
##FORMAT=<ID=J,Number=1,Type=Integer,Description=\"j\">\n##FORMAT=<ID=X,Number=0,Type=Flag,Description=\"x\">\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\tc\n"
                )
                .as_bytes(),
            )
            .unwrap()
        };
        let hdrs = [head("4.2"), head("4.4")];
        let gt = [
            "0", "1", "10", ".", "0|1", "0/1", "1|.", "./.", ".|.", "|0/1", "/1", "0||1", "0|", "x", "+1", "01",
            "1073741822", "1073741823", "999999999", "1234567890", "0|1|2", "2/1|0", "", "0 ", "0,1",
        ];
        let int = [
            "0", "-5", "12,3", ".", "1,.", "+3", "-", "1,,2", "123456789", "1234567890", "99999999999", ".5", "3x", "",
            "2147483647", "-2147483640", "-2147483641", "-0", "007", ",", "1,2,3,4,5", ".,.", "5,",
        ];
        let flt = [
            "0.5", ".", "1e3", "nan", "inf", "-0", ".5", "1,.", "+2", "x", "", "1.5e", " 1", "0x1p3", "-.5", "1,2,3",
            "..", "3.4028236e38", "1e-50", ".e1", "5,",
        ];
        let st = ["abc", "", ".", "a,b", "a\0b", "x|y", "0/1", "a b", "\r"];
        let keys = ["GT", "I", "F", "S", "J"];
        let mut seed = 0x9e37_79b9_7f4a_7c15u64;
        let mut rnd = |n: usize| {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            (seed % n as u64) as usize
        };
        let (mut fast, mut exact) = (Encoder::new(), Encoder::new());
        exact.exact = true;
        let (mut ok, mut failed) = (0, 0);
        for _ in 0..60000 {
            let hdr = &hdrs[rnd(2)];
            let mut fmt: Vec<&str> = Vec::new();
            for _ in 0..1 + rnd(4) {
                fmt.push(if rnd(40) == 0 { "X" } else { keys[rnd(keys.len())] });
            }
            if rnd(3) > 0 {
                fmt.dedup();
            }
            if rnd(2) == 0
                && let Some(i) = fmt.iter().position(|&k| k == "GT")
            {
                fmt.swap(0, i);
            }
            let mut line = String::from("c1\t5\t.\tA\tC\t.\t.\t.\t");
            line += &fmt.join(":");
            let ncol = match rnd(20) {
                0 => 2,
                1 => 4,
                _ => 3,
            };
            for _ in 0..ncol {
                line.push('\t');
                let nfield = match rnd(10) {
                    0 => 1 + rnd(fmt.len() + 1),
                    _ => fmt.len(),
                };
                let mut parts = Vec::new();
                for (k, key) in fmt.iter().chain(["GT"].iter()).take(nfield).enumerate() {
                    let _ = k;
                    let pool: &[&str] = match *key {
                        "GT" => &gt,
                        "I" | "J" => &int,
                        "F" => &flt,
                        _ => &st,
                    };
                    // mostly ordinary values, sometimes awkward ones
                    let v = if rnd(4) == 0 { pool[rnd(pool.len())] } else { pool[rnd(pool.len().min(5))] };
                    parts.push(v);
                }
                line += &parts.join(":");
                if rnd(30) == 0 {
                    line.push(':');
                }
            }
            if rnd(30) == 0 {
                line.push('\t');
            }
            let (mut a, mut b) = (Vec::new(), Vec::new());
            let ra = fast.encode(hdr, line.as_bytes(), &mut a);
            let rb = exact.encode(hdr, line.as_bytes(), &mut b);
            match (ra, rb) {
                (Ok(()), Ok(())) => {
                    assert_eq!(a, b, "{line:?}");
                    ok += 1;
                }
                (Err(x), Err(y)) => {
                    assert_eq!(x.to_string(), y.to_string(), "{line:?}");
                    failed += 1;
                }
                (x, y) => panic!("{line:?}: fast {x:?}, exact {y:?}"),
            }
        }
        // both kinds of line were met
        assert!(ok > 20000 && failed > 2000, "{ok} encoded, {failed} refused");
        assert!(fast.fast_lines > 8000, "{} lines read the fast way", fast.fast_lines);
        assert_eq!(exact.fast_lines, 0);
    }

    #[test]
    fn diploid_genotypes_read_at_once_match_the_exact_path() {
        // GT alone or first, mostly two one-digit alleles (read at once by
        // fill_fast), among GTs it reads allele by allele or refuses
        let head = |v: &str| {
            BcfHeader::parse(
                format!(
                    "##fileformat=VCFv{v}\n##contig=<ID=c1,length=100>\n\
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n##FORMAT=<ID=I,Number=.,Type=Integer,Description=\"i\">\n\
##FORMAT=<ID=S,Number=1,Type=String,Description=\"s\">\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\tc\n"
                )
                .as_bytes(),
            )
            .unwrap()
        };
        let hdrs = [head("4.2"), head("4.4")];
        let odd = ["0", "./.", ".|.", "0|.", ".|1", "10|1", "1|10", "0|1|2", "1/2/3", "|0|1", "0||1", "0|", "x|1", "", "0 |1"];
        let fmts = ["GT", "GT:I", "GT:S", "GT:I:S", "I:GT"];
        let mut seed = 0x2545_f491_4f6c_dd1du64;
        let mut rnd = |n: usize| {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            (seed % n as u64) as usize
        };
        let (mut fast, mut exact) = (Encoder::new(), Encoder::new());
        exact.exact = true;
        let (mut ok, mut failed) = (0, 0);
        for _ in 0..30000 {
            let hdr = &hdrs[rnd(8) / 7];
            let fmt = fmts[rnd(fmts.len())];
            let nf = fmt.split(':').count();
            let mut line = format!("c1\t5\t.\tA\tC,G\t.\t.\t.\t{fmt}");
            let ncol = match rnd(25) {
                0 => 2,
                1 => 4,
                _ => 3,
            };
            for _ in 0..ncol {
                line.push('\t');
                let mut parts: Vec<String> = Vec::new();
                for key in fmt.split(':') {
                    parts.push(match key {
                        "GT" if rnd(6) > 0 => {
                            let sep = if rnd(3) == 0 { '/' } else { '|' };
                            format!("{}{sep}{}", rnd(10), rnd(10))
                        }
                        "GT" => odd[rnd(odd.len())].to_string(),
                        "I" => ["3", "1,2", ".", "-7"][rnd(4)].to_string(),
                        _ => ["ab", ".", "x,y"][rnd(3)].to_string(),
                    });
                }
                // now and then a sample with fewer fields, or a stray colon
                match rnd(20) {
                    0 if nf > 1 => {
                        parts.truncate(1 + rnd(nf - 1));
                    }
                    1 => parts.push(String::new()),
                    _ => {}
                }
                line += &parts.join(":");
            }
            if rnd(40) == 0 {
                line.push('\t');
            }
            let (mut a, mut b) = (Vec::new(), Vec::new());
            let ra = fast.encode(hdr, line.as_bytes(), &mut a);
            let rb = exact.encode(hdr, line.as_bytes(), &mut b);
            match (ra, rb) {
                (Ok(()), Ok(())) => {
                    assert_eq!(a, b, "{line:?}");
                    ok += 1;
                }
                (Err(x), Err(y)) => {
                    assert_eq!(x.to_string(), y.to_string(), "{line:?}");
                    failed += 1;
                }
                (x, y) => panic!("{line:?}: fast {x:?}, exact {y:?}"),
            }
        }
        assert!(ok > 20000 && failed > 1000, "{ok} encoded, {failed} refused");
        assert!(fast.fast_lines > 10000, "{} lines read the fast way", fast.fast_lines);
    }
}
