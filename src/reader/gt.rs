//! Genotypes, read as htslib 1.25 reads GT (`vcf_parse_format_fill5`) and
//! held as htslib holds them (`bcf_get_genotypes`): one `i32` per allele,
//! `(allele + 1) << 1 | phased`, 0 (or 1) for a missing allele `.`, and
//! [`GT_END`] after the last allele of a sample with fewer than the most.
//!
//! Whether the first allele counts as phased follows htslib: in VCF 4.4 and
//! later a leading `|` or `/` says so; otherwise a haploid call is phased
//! (unless it is `.`), and a diploid or larger one is phased when all its
//! other alleles are.

use super::parse::gt_allele;

/// After a sample's last allele, when another sample has more
/// (htslib's `bcf_int32_vector_end`).
pub const GT_END: i32 = i32::MIN + 1;

/// The allele of an encoded GT value: None for `.` (and for [`GT_END`]).
#[inline]
pub fn gt_allele_of(x: i32) -> Option<u32> {
    if x == GT_END || (x >> 1) <= 0 { None } else { Some(((x >> 1) - 1) as u32) }
}

/// Whether an encoded GT value is phased.
#[inline]
pub fn gt_is_phased(x: i32) -> bool {
    x != GT_END && x & 1 == 1
}

/// The largest allele number htslib reads (`(INT32_MAX >> 1) - 1`).
const MAX_ALLELE: u32 = (i32::MAX >> 1) as u32 - 1;

/// Why a GT cannot be read (htslib's messages).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum GtError {
    TooLarge,
    NotANumber,
    Junk,
}

impl GtError {
    pub(crate) fn message(self) -> &'static str {
        match self {
            GtError::TooLarge => "an allele number is too large",
            GtError::NotANumber => "an allele is not a number or '.'",
            GtError::Junk => "there is a character after the alleles",
        }
    }
}

/// Reads one GT field (`s` is the field alone) onto the end of `out`;
/// returns the ploidy. `v44`: the header is VCF 4.4 or later.
#[inline]
pub(crate) fn parse_gt(s: &[u8], v44: bool, out: &mut Vec<i32>) -> Result<usize, GtError> {
    // the common case: two single-digit alleles
    if s.len() == 3 && s[0].is_ascii_digit() && s[2].is_ascii_digit() && (s[1] == b'/' || s[1] == b'|') {
        let ph = i32::from(s[1] == b'|');
        out.push(((s[0] - b'0') as i32 + 1) << 1 | ph);
        out.push(((s[2] - b'0') as i32 + 1) << 1 | ph);
        return Ok(2);
    }
    let at = |i: usize| s.get(i).copied().unwrap_or(0);
    let first = out.len();
    let mut t = 0;
    let mut phased = false;
    let mut prefix = false;
    if v44 && (at(0) == b'|' || at(0) == b'/') {
        phased = at(0) == b'|';
        t = 1;
        prefix = true;
    }
    let (mut ploidy, mut any_unphased, mut unknown1) = (0usize, false, false);
    let (mut max, mut overflow, mut unreadable) = (0u32, false, false);
    loop {
        ploidy += 1;
        if at(t) == b'.' {
            t += 1;
            out.push(i32::from(phased));
            if ploidy == 1 {
                unknown1 = true;
            }
        } else {
            let val;
            if at(t).is_ascii_digit() && !at(t + 1).is_ascii_digit() {
                val = (at(t) - b'0') as u32;
                t += 1;
            } else {
                let (v, n, o) = gt_allele(&s[t.min(s.len())..]);
                val = v;
                t += n;
                overflow |= o;
                unreadable |= n == 0;
            }
            max = max.max(val);
            // as htslib: (val + 1) << 1 in 32 bits; too large is refused below
            out.push((val.wrapping_add(1) << 1 | u32::from(phased)) as i32);
        }
        any_unphased |= ploidy != 1 && !phased;
        phased = at(t) == b'|';
        if at(t) != b'|' && at(t) != b'/' {
            break;
        }
        t += 1;
    }
    if !prefix {
        let set = if ploidy == 1 { !unknown1 } else { !any_unphased };
        if set {
            out[first] |= 1;
        }
    }
    if overflow || max > MAX_ALLELE {
        out.truncate(first);
        return Err(GtError::TooLarge);
    }
    if unreadable {
        out.truncate(first);
        return Err(GtError::NotANumber);
    }
    if t < s.len() {
        out.truncate(first);
        return Err(GtError::Junk);
    }
    Ok(ploidy)
}

/// One sample's genotype: its encoded alleles, without the padding.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Gt<'a>(pub(crate) &'a [i32]);

impl<'a> Gt<'a> {
    /// The encoded values: `(allele + 1) << 1 | phased`, 0 (or 1) for a
    /// missing allele, [`GT_END`] after the last allele of a short sample.
    pub fn raw(&self) -> &'a [i32] {
        self.0
    }

    /// The number of alleles (1 for `.` or `0`, 2 for `0/1`).
    pub fn ploidy(&self) -> usize {
        self.0.len()
    }

    /// Allele `i`: None for `.`.
    pub fn allele(&self, i: usize) -> Option<u32> {
        self.0.get(i).and_then(|&x| gt_allele_of(x))
    }

    /// Whether allele `i` is phased. The first allele follows htslib: in
    /// VCF 4.4 and later a leading `|` or `/` says; otherwise a haploid call
    /// is phased (unless `.`), and a larger one when all its others are.
    pub fn phased(&self, i: usize) -> bool {
        self.0.get(i).is_some_and(|&x| gt_is_phased(x))
    }

    /// Each allele (None for `.`) and whether it is phased.
    pub fn alleles(&self) -> impl Iterator<Item = (Option<u32>, bool)> + use<'a> {
        self.0.iter().map(|&x| (gt_allele_of(x), gt_is_phased(x)))
    }

    /// Every allele is `.`.
    pub fn is_missing(&self) -> bool {
        self.0.iter().all(|&x| gt_allele_of(x).is_none())
    }

    /// How many alleles are `a` (the dosage of allele `a`); None if any
    /// allele is `.`.
    pub fn count(&self, a: u32) -> Option<u32> {
        let mut n = 0;
        for &x in self.0 {
            n += u32::from(gt_allele_of(x)? == a);
        }
        Some(n)
    }

    /// Appends the GT as htslib writes it (`bcf_format_gt_v2`): `/` or `|`
    /// before each allele after the first by that allele's phasing, and for
    /// VCF 4.4 and later (`v44`) a leading `|` or `/` when the first
    /// allele's phasing differs from what a reader would assume.
    pub fn write_vcf(&self, v44: bool, out: &mut Vec<u8>) {
        let start = out.len();
        for (i, &x) in self.0.iter().enumerate() {
            if i > 0 {
                out.push(if x & 1 == 1 { b'|' } else { b'/' });
            }
            if x >> 1 == 0 {
                out.push(b'.');
            } else {
                crate::num::put_int(out, (x >> 1) - 1);
            }
        }
        if self.0.is_empty() {
            out.push(b'.');
        }
        if v44 {
            let val0 = self.0.first().copied().unwrap_or(0);
            let ploidy = self.0.len();
            let any_unphased = self.0.iter().skip(1).any(|&x| x & 1 == 0);
            let prefix = if val0 & 1 == 1 {
                ((ploidy > 1 && any_unphased) || (ploidy <= 1 && val0 >> 1 == 0)).then_some(b'|')
            } else {
                ((ploidy <= 1 && val0 != 0) || (ploidy > 1 && !any_unphased)).then_some(b'/')
            };
            if let Some(c) = prefix {
                out.insert(start, c);
            }
        }
    }
}

/// Every sample's genotype in one record, filled by
/// [`RecordView::genotypes`](super::RecordView::genotypes): `ploidy()`
/// values per sample (the record's largest ploidy), padded with
/// [`GT_END`], as htslib's `bcf_get_genotypes` gives them. Reuse one for
/// every record: it allocates only when a record has more samples or a
/// higher ploidy than any before.
#[derive(Clone, Debug, Default)]
pub struct Genotypes {
    pub(crate) data: Vec<i32>,
    pub(crate) ploidy: usize,
    pub(crate) n: usize,
    /// one sample's alleles, while it is read
    pub(crate) one: Vec<i32>,
    /// one sample's GT as text, for a BCF GT read through its text
    pub(crate) text: Vec<u8>,
}

impl Genotypes {
    /// An empty one.
    pub fn new() -> Genotypes {
        Genotypes::default()
    }

    /// The record's largest ploidy: the values per sample.
    pub fn ploidy(&self) -> usize {
        self.ploidy
    }

    /// The number of samples.
    pub fn n_samples(&self) -> usize {
        self.n
    }

    /// `n_samples() * ploidy()` encoded values, sample by sample.
    pub fn raw(&self) -> &[i32] {
        &self.data
    }

    /// Sample `i`'s genotype (empty past the last sample).
    pub fn sample(&self, i: usize) -> Gt<'_> {
        let row = self.data.get(i * self.ploidy..(i + 1) * self.ploidy).unwrap_or(&[]);
        let n = row.iter().position(|&x| x == GT_END).unwrap_or(row.len());
        Gt(&row[..n])
    }

    /// Each sample's genotype.
    pub fn iter(&self) -> impl Iterator<Item = Gt<'_>> {
        (0..self.n).map(|i| self.sample(i))
    }

    /// Starts a record of `n` samples, rows `stride` wide.
    pub(crate) fn start(&mut self, n: usize, stride: usize) {
        self.n = n;
        self.ploidy = stride;
        self.data.clear();
        self.data.resize(n * stride, GT_END);
    }

    /// Widens the rows to `stride`, moving the first `filled` samples.
    pub(crate) fn widen(&mut self, stride: usize, filled: usize) {
        let old = self.ploidy;
        self.data.resize(self.n * stride, GT_END);
        for s in (0..filled).rev() {
            for j in (0..stride).rev() {
                self.data[s * stride + j] = if j < old { self.data[s * old + j] } else { GT_END };
            }
        }
        for x in &mut self.data[filled * stride..] {
            *x = GT_END;
        }
        self.ploidy = stride;
    }

    /// Narrows the rows to `stride` (every sample has at most that many).
    pub(crate) fn narrow(&mut self, stride: usize) {
        let old = self.ploidy;
        for s in 0..self.n {
            for j in 0..stride {
                self.data[s * stride + j] = self.data[s * old + j];
            }
        }
        self.data.truncate(self.n * stride);
        self.ploidy = stride;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn gt(s: &str, v44: bool) -> Result<Vec<i32>, GtError> {
        let mut v = Vec::new();
        parse_gt(s.as_bytes(), v44, &mut v).map(|_| v)
    }

    fn back(s: &str, v44: bool) -> String {
        let v = gt(s, v44).unwrap();
        let mut o = Vec::new();
        Gt(&v).write_vcf(v44, &mut o);
        String::from_utf8(o).unwrap()
    }

    #[test]
    fn as_bcftools_reads_and_writes_them() {
        // bcftools 1.25 view, VCFv4.3
        for (i, o) in [
            ("0/1", "0/1"),
            ("0|1", "0|1"),
            ("0/1|1", "0/1|1"),
            ("0|1/1", "0|1/1"),
            ("1", "1"),
            (".", "."),
            (".|1", ".|1"),
            ("1|.", "1|."),
            ("./1", "./1"),
            ("0|0|0", "0|0|0"),
            ("./.", "./."),
            ("0|1/2", "0|1/2"),
            ("+1/0", "1/0"),
        ] {
            assert_eq!(back(i, false), o, "{i}");
        }
        // VCFv4.4
        for (i, o) in [
            ("0/1", "0/1"),
            ("0|1", "0|1"),
            ("|0/1", "|0/1"),
            ("/0|1", "/0|1"),
            ("1", "1"),
            ("|1", "1"),
            ("/1", "/1"),
            (".", "."),
            ("|.", "|."),
            ("/.", "."),
        ] {
            assert_eq!(back(i, true), o, "{i}");
        }
        assert_eq!(gt("0/1", false).unwrap(), [2, 4]);
        assert_eq!(gt("0|1", false).unwrap(), [3, 5]);
        assert_eq!(gt("1", false).unwrap(), [5]);
        assert_eq!(gt(".", false).unwrap(), [0]);
        assert_eq!(gt("10/11", false).unwrap(), [22, 24]);
    }

    #[test]
    fn what_bcftools_refuses() {
        assert_eq!(gt("", false), Err(GtError::NotANumber));
        assert_eq!(gt("0/a", false), Err(GtError::NotANumber));
        assert_eq!(gt("|0", false), Err(GtError::NotANumber));
        assert_eq!(gt("0/1073741823", false), Err(GtError::TooLarge));
        assert!(gt("0/1073741822", false).is_ok());
        assert_eq!(gt("0/1x", false), Err(GtError::Junk));
        assert_eq!(gt("0/", false), Err(GtError::NotANumber));
    }

    #[test]
    fn dosage_and_padding() {
        let mut g = Genotypes::new();
        g.start(3, 1);
        g.data[0] = 2;
        g.widen(2, 1);
        g.data[2] = 4;
        g.data[3] = 4;
        assert_eq!(g.raw(), [2, GT_END, 4, 4, GT_END, GT_END]);
        assert_eq!(g.sample(0).count(0), Some(1));
        assert_eq!(g.sample(1).count(1), Some(2));
        assert_eq!(g.sample(2).ploidy(), 0);
        g.data[4] = 0;
        g.narrow(2);
        assert_eq!(g.sample(2).count(1), None);
    }
}
