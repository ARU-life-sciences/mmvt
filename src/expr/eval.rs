//! filter.c's evaluation (`filter_test`): what each value token reads from
//! the record (its setter), the comparisons, the arithmetic, the logical
//! operators and the functions, as bcftools 1.25 computes them.
//!
//! Every token starts each record afresh (filter.c keeps a token's values
//! from one record to the next, and reads them where a tag is absent; see
//! docs/divergences.md). Doubles hold htslib's missing and vector-end
//! patterns, and new NaNs get x86's sign ([`cnum`]).

// loops index as filter.c's do, to be read side by side with it
#![allow(clippy::needless_range_loop)]

use super::cnum::{self, c_int};
use super::parse::{Cmp, Func, Setter, TOK_ADD, TOK_AND_VEC, TOK_BE, TOK_BT, TOK_DIV, TOK_EQ, TOK_IN, TOK_LE, TOK_LIKE, TOK_LT, TOK_MODULO, TOK_MULT, TOK_NE, TOK_NLIKE, TOK_NOT_IN, TOK_OR_VEC, TOK_SUB, TOK_VAL, Tok, VL_R};
use crate::bcf::{
    BT_CHAR, BT_FLOAT, BT_INT8, BT_INT16, BT_INT32, BcfHeader, BcfRecord, FLOAT_END, FLOAT_MISSING, FormatField, INT8_END,
    INT8_MISSING, INT16_END, INT16_MISSING, INT32_END, INT32_MISSING, TagType, Values,
};
use anyhow::{Result, bail};
use std::sync::atomic::Ordering;

const MISSING_BITS: u64 = 0x7ff0_0000_0000_0001;
const VEND_BITS: u64 = 0x7ff0_0000_0000_0002;

/// htslib's missing double (`bcf_double_set_missing`).
pub(crate) const MISSING: f64 = f64::from_bits(MISSING_BITS);
/// htslib's vector-end double.
pub(crate) const VEND: f64 = f64::from_bits(VEND_BITS);

#[inline]
pub(crate) fn is_missing(x: f64) -> bool {
    x.to_bits() == MISSING_BITS
}

#[inline]
fn is_vend(x: f64) -> bool {
    x.to_bits() == VEND_BITS
}

/// `bcf_double_is_missing_or_vector_end`.
#[inline]
pub(crate) fn mv(x: f64) -> bool {
    let b = x.to_bits();
    b == MISSING_BITS || b == VEND_BITS
}

/// A float's bits as C converts the float to double (a signalling NaN is
/// made quiet, as x86 and ARM do).
#[inline]
pub(crate) fn f2d(bits: u32) -> f64 {
    let f = f32::from_bits(bits);
    if f.is_nan() {
        let sign = ((bits >> 31) as u64) << 63;
        f64::from_bits(sign | 0x7ff8_0000_0000_0000 | (((bits & 0x7f_ffff) as u64) << 29))
    } else {
        f as f64
    }
}

/// One token's value at one record: filter.c's `token_t` fields that
/// change from record to record.
#[derive(Clone, Debug, Default)]
pub(crate) struct Val {
    pub values: Vec<f64>,
    pub nvalues: usize,
    pub nval1: usize,
    /// `str_value`: its bytes, and a NUL after them (per-sample strings
    /// are blocks of `nval1` bytes)
    pub s: Vec<u8>,
    pub l: usize,
    pub pass_site: bool,
    /// `pass_samples`, one per sample of the filter's header
    pub pass: Vec<u8>,
}

impl Val {
    fn set_str(&mut self, b: &[u8]) {
        self.s.clear();
        self.s.extend_from_slice(b);
        self.s.push(0);
        self.l = b.len();
    }

    /// `values` with room for `n`, missing where not written.
    fn fill(&mut self, n: usize) {
        self.values.clear();
        self.values.resize(n.max(1), MISSING);
    }

    /// `hts_expand`: room for `n`, keeping what is there.
    fn grow(&mut self, n: usize) {
        if self.values.len() < n {
            self.values.resize(n, MISSING);
        }
    }

    #[inline]
    fn at(&self, k: usize) -> f64 {
        self.values.get(k).copied().unwrap_or(MISSING)
    }

    /// The string as C reads it: up to its first NUL.
    fn cstr(&self) -> &[u8] {
        cstr(&self.s)
    }
}

#[inline]
fn cstr(s: &[u8]) -> &[u8] {
    &s[..memchr::memchr(0, s).unwrap_or(s.len())]
}

#[inline]
fn byte(s: &[u8], k: usize) -> u8 {
    s.get(k).copied().unwrap_or(0)
}

/// A worker's evaluation state: the tokens' values and the per-record
/// caches.
#[derive(Debug, Default)]
pub(crate) struct State {
    pub(crate) vals: Vec<Val>,
    stack: Vec<usize>,
    /// `filters_cache_genotypes` at this record: None until asked
    gt: Option<bool>,
    gt_mask: Vec<u64>,
    gtbuf: Vec<i32>,
    /// `filters_cache_AC_stats`: the record's `n_samples` once computed
    ac_ns: Option<usize>,
    ac: Vec<i32>,
    af: Vec<f64>,
    an: i32,
    tmpi: Vec<i32>,
    buf: Vec<u8>,
    /// warnings bcftools prints once, in the order met
    pub(crate) warnings: Vec<String>,
    warned_alleles: bool,
    warned_index: bool,
    /// The tokens with the samples filter.c has worked out so far, for an
    /// expression whose shapes depend on the records before
    /// ([`reshape`]); empty to use the compiled ones, which are the shapes
    /// once every token has been through such a record.
    pub(crate) dyn_toks: Vec<Tok>,
}

/// What an evaluation needs besides the state: the compiled expression and
/// its header's facts.
pub(crate) struct Prog<'a> {
    pub toks: &'a [Tok],
    pub text: &'a str,
    /// `max_unpack & BCF_UN_FMT`
    pub fmt: bool,
    /// the header's samples (`bcf_hdr_nsamples`), and their names
    pub names: &'a [Vec<u8>],
}

/// The record and the header it is numbered against (with any tags added
/// on the fly), for names and the AC, AN and GT lookups.
pub(crate) struct Ctx<'a, 'r> {
    pub rec: &'a BcfRecord<'r>,
    pub hdr: &'a BcfHeader,
}

impl Ctx<'_, '_> {
    fn seqname(&self) -> String {
        let r = self.rec.rid();
        let name = usize::try_from(r).ok().and_then(|r| self.hdr.contig_name(r)).unwrap_or(b"");
        String::from_utf8_lossy(name).into_owned()
    }

    /// `chr:pos` for messages.
    fn at(&self) -> String {
        format!("{}:{}", self.seqname(), self.rec.pos() + 1)
    }

    fn info(&self, id: i32) -> Option<Values<'_>> {
        if id < 0 {
            return None;
        }
        self.rec.info().find(|f| f.key == id as usize).map(|f| f.values)
    }

    fn format(&self, id: i32) -> Option<FormatField<'_>> {
        if id < 0 {
            return None;
        }
        self.rec.format().find(|f| f.key == id as usize)
    }

    /// `bcf_get_fmt(hdr, line, "GT")`.
    fn gt_field(&self) -> Option<FormatField<'_>> {
        let id = self.hdr.tag_id(b"GT")?;
        self.hdr.format(id)?;
        self.format(id as i32)
    }

    /// The GT field `bcf_get_genotypes` reads: declared as a FORMAT
    /// String, and in the record.
    fn genotypes(&self) -> Option<FormatField<'_>> {
        let id = self.hdr.tag_id(b"GT")?;
        if self.hdr.format(id)?.ty != TagType::String {
            return None;
        }
        self.format(id as i32)
    }
}

/// htslib's `v1.i` of an INFO field: its single value as an int64 (a
/// float's bits, zero-extended; a character's byte), 0 unless it has one
/// value.
fn v1i(v: &Values) -> i64 {
    if v.len() != 1 {
        return 0;
    }
    let d = v.as_bytes();
    match v.type_code() {
        BT_INT8 | BT_CHAR => d[0] as i8 as i64,
        BT_INT16 => i16::from_le_bytes([d[0], d[1]]) as i64,
        BT_INT32 => i32::from_le_bytes([d[0], d[1], d[2], d[3]]) as i64,
        BT_FLOAT => u32::from_le_bytes([d[0], d[1], d[2], d[3]]) as i64,
        crate::bcf::BT_INT64 => i64::from_le_bytes(d[..8].try_into().expect("8 bytes")),
        _ => 0,
    }
}

#[inline]
fn le32(d: &[u8], k: usize) -> u32 {
    u32::from_le_bytes([d[4 * k], d[4 * k + 1], d[4 * k + 2], d[4 * k + 3]])
}

#[inline]
fn le16(d: &[u8], k: usize) -> i16 {
    i16::from_le_bytes([d[2 * k], d[2 * k + 1]])
}

/// `bcf_get_info_int32`/`_float` on a field: its values up to a vector
/// end as 32-bit patterns (an int's missing value as int32's, a float's
/// as stored; floats read as ints and ints as floats keep their bits), or
/// -2 for a type the call does not read.
fn info_values(v: &Values, out: &mut Vec<i32>) -> i32 {
    out.clear();
    let d = v.as_bytes();
    for j in 0..v.len() {
        let x = match v.type_code() {
            BT_INT8 => match d[j] as i8 {
                INT8_END => break,
                INT8_MISSING => INT32_MISSING,
                p => p as i32,
            },
            BT_INT16 => match le16(d, j) {
                INT16_END => break,
                INT16_MISSING => INT32_MISSING,
                p => p as i32,
            },
            BT_INT32 => match le32(d, j) as i32 {
                INT32_END => break,
                p => p,
            },
            BT_FLOAT => match le32(d, j) {
                FLOAT_END => break,
                p => p as i32,
            },
            _ => return -2,
        };
        out.push(x);
    }
    out.len() as i32
}

/// `bcf_get_format_int32`/`_float`/`bcf_get_genotypes` on a field: `n`
/// values for each of the header's `nsmpl` samples as 32-bit patterns,
/// vector-end padded after the first vector end.
fn format_values(f: &FormatField, nsmpl: usize, out: &mut Vec<i32>, cx: &Ctx) -> Result<usize> {
    out.clear();
    let n = f.n;
    let ty = f.type_code();
    if !matches!(ty, BT_INT8 | BT_INT16 | BT_INT32 | BT_FLOAT) {
        bail!("Unexpected type {ty} at {}", cx.at());
    }
    if nsmpl > cx.rec.n_sample() {
        bail!("the record at {} has {} samples, the header {nsmpl}", cx.at(), cx.rec.n_sample());
    }
    let d = f.values().as_bytes();
    for i in 0..nsmpl {
        let mut j = 0;
        while j < n {
            let k = i * n + j;
            let x = match ty {
                BT_INT8 => match d[k] as i8 {
                    INT8_END => break,
                    INT8_MISSING => INT32_MISSING,
                    p => p as i32,
                },
                BT_INT16 => match le16(d, k) {
                    INT16_END => break,
                    INT16_MISSING => INT32_MISSING,
                    p => p as i32,
                },
                BT_INT32 => match le32(d, k) as i32 {
                    INT32_END => break,
                    p => p,
                },
                _ => match le32(d, k) {
                    FLOAT_END => break,
                    p => p as i32,
                },
            };
            out.push(x);
            j += 1;
        }
        let pad = if ty == BT_FLOAT { FLOAT_END as i32 } else { INT32_END };
        for _ in j..n {
            out.push(pad);
        }
    }
    Ok(nsmpl * n)
}

/// An int from `bcf_get_format_int32` as filter.c stores it.
#[inline]
fn int_val(x: i32) -> f64 {
    match x {
        INT32_MISSING => MISSING,
        INT32_END => VEND,
        x => x as f64,
    }
}

/// A float from `bcf_get_format_float`, as filter.c stores it.
#[inline]
fn float_val(x: i32) -> f64 {
    match x as u32 {
        FLOAT_MISSING => MISSING,
        FLOAT_END => VEND,
        b => f2d(b),
    }
}

/// `bcf_gt_is_missing`.
#[inline]
fn gt_missing(x: i32) -> bool {
    x >> 1 == 0
}

/// glibc 2.35's `qsort` of doubles with filter.c's `compare_doubles`: a
/// stable top-down merge sort that takes the left one of equal values
/// (NaNs and zeros of either sign compare equal to everything).
fn msort(v: &mut [f64], tmp: &mut Vec<f64>) {
    fn cmp(a: f64, b: f64) -> i32 {
        if a < b {
            -1
        } else if a > b {
            1
        } else {
            0
        }
    }
    fn rec(b: &mut [f64], tmp: &mut Vec<f64>) {
        let n = b.len();
        if n <= 1 {
            return;
        }
        let n1 = n / 2;
        rec(&mut b[..n1], tmp);
        rec(&mut b[n1..], tmp);
        tmp.clear();
        let (mut i, mut j) = (0, n1);
        while i < n1 && j < n {
            if cmp(b[i], b[j]) <= 0 {
                tmp.push(b[i]);
                i += 1;
            } else {
                tmp.push(b[j]);
                j += 1;
            }
        }
        tmp.extend_from_slice(&b[i..n1]);
        let k = tmp.len();
        b[..k].copy_from_slice(tmp);
    }
    rec(v, tmp);
}

/// The median of values as func_median computes it (n > 1).
fn median(v: &mut [f64], tmp: &mut Vec<f64>) -> f64 {
    let n = v.len();
    msort(v, tmp);
    if n % 2 == 1 { v[n / 2] } else { cnum::mul(cnum::add(v[n / 2 - 1], v[n / 2]), 0.5) }
}

/// The population standard deviation as func_stddev computes it (n > 1).
fn stdev(v: &[f64]) -> f64 {
    let n = v.len() as f64;
    let mut avg = 0.0;
    for &x in v {
        avg = cnum::add(avg, x);
    }
    avg = cnum::div(avg, n);
    let mut sdev = 0.0;
    for &x in v {
        let d = cnum::sub(x, avg);
        sdev = cnum::add(sdev, cnum::mul(d, d));
    }
    cnum::sqrt(cnum::div(sdev, n))
}

/// `_has_missing_string`: whether a comma-separated element of the C
/// string at `s` is `.` (it reads up to a NUL, past a sample's block).
fn has_missing_string(s: &[u8]) -> bool {
    let mut beg = 0;
    while byte(s, beg) != 0 {
        let mut end = beg;
        while byte(s, end) != 0 && byte(s, end) != b',' {
            end += 1;
        }
        if end - beg == 1 && s[beg] == b'.' {
            return true;
        }
        if byte(s, end) == 0 {
            break;
        }
        beg = end + 1;
    }
    false
}

/// `_match_vector_strings`: whether any pair of comma-separated elements
/// of `a` (its first `alen` bytes) and `b` passes.
fn match_vector_strings(a: &[u8], alen: usize, b: &[u8], blen: usize, op: u8, ml: [bool; 3]) -> bool {
    let mut abeg = 0;
    while abeg < alen && byte(a, abeg) != 0 {
        let mut amid = abeg;
        while amid < alen && byte(a, amid) != 0 && byte(a, amid) != b',' {
            amid += 1;
        }
        let miss = (amid - abeg == 1 && a[abeg] == b'.') as usize;
        let mut bbeg = 0;
        while bbeg < blen && byte(b, bbeg) != 0 {
            let mut bmid = bbeg;
            while bmid < blen && byte(b, bmid) != 0 && byte(b, bmid) != b',' {
                bmid += 1;
            }
            let nmiss = miss + (bmid - bbeg == 1 && b[bbeg] == b'.') as usize;
            if nmiss > 0 {
                if ml[nmiss] {
                    return true;
                }
            } else {
                let mut m = a[abeg..amid] == b[bbeg..bmid];
                if op == TOK_NE {
                    m = !m;
                }
                if m {
                    return true;
                }
            }
            if byte(b, bmid) == 0 {
                break;
            }
            bbeg = bmid + 1;
        }
        if byte(a, amid) == 0 {
            break;
        }
        abeg = amid + 1;
    }
    false
}

/// `_regex_vector_strings`: whether any comma-separated element of `s`
/// (its first `len` bytes) matches (`~`) or does not (`!~`).
fn regex_vector_strings(re: &super::bre::Regex, s: &[u8], len: usize, op: u8) -> bool {
    let mut beg = 0;
    while beg < len && byte(s, beg) != 0 {
        let mut mid = beg;
        while mid < len && byte(s, mid) != 0 && byte(s, mid) != b',' {
            mid += 1;
        }
        let mut m = re.is_match(&s[beg..mid]);
        if op == TOK_NLIKE {
            m = !m;
        }
        if m {
            return true;
        }
        if byte(s, mid) == 0 {
            break;
        }
        beg = mid + 1;
    }
    false
}

/// Whether any comma-separated element of the C string `s` is in the set,
/// as cmp_string_hash splits it (an element is at least one byte, so an
/// empty one joins the next).
fn any_listed(s: &[u8], hash: &std::collections::HashSet<Vec<u8>>) -> bool {
    let mut ret = false;
    let mut p = 0;
    while p < s.len() {
        let mut e = p + 1;
        while e < s.len() && s[e] != b',' {
            e += 1;
        }
        ret |= hash.contains(&s[p..e.min(s.len())]);
        if e >= s.len() {
            break;
        }
        p = e + 1;
    }
    ret
}

fn cmp_op(op: u8, a: f64, b: f64) -> bool {
    match op {
        TOK_EQ => a == b,
        TOK_NE => a != b,
        TOK_LE => a <= b,
        TOK_LT => a < b,
        TOK_BT => a > b,
        _ => a >= b,
    }
}

/// CMP_VECTORS' comparison of two values: as floats unless either is
/// above 2^24 ("Ugly, see #871").
#[inline]
fn cmp_vals(op: u8, a: f64, b: f64) -> bool {
    if a > 16777216.0 || b > 16777216.0 { cmp_op(op, a, b) } else { cmp_op(op, a as f32 as f64, b as f32 as f64) }
}

impl State {
    pub(crate) fn new(toks: &[Tok], fns: usize) -> State {
        State { vals: toks.iter().map(|_| Val { pass: vec![0; fns], ..Val::default() }).collect(), ..State::default() }
    }

    /// A state that works out the samples of each token as filter.c does,
    /// record by record ([`reshape`]): before the first record only the
    /// tags have samples.
    pub(crate) fn in_order(toks: &[Tok], fns: usize) -> State {
        let mut st = State::new(toks, fns);
        st.dyn_toks = toks
            .iter()
            .map(|t| {
                let mut t = t.clone();
                if t.t != TOK_VAL {
                    t.nsamples = 0;
                    t.usmpl = None;
                }
                t
            })
            .collect();
        st
    }

    /// Every token as it starts a record.
    fn begin(&mut self, toks: &[Tok]) {
        for (v, t) in self.vals.iter_mut().zip(toks) {
            v.values.clear();
            v.values.extend_from_slice(&t.init_values);
            v.nvalues = t.init_nvalues;
            v.nval1 = 0;
            v.s.clear();
            v.l = 0;
            v.pass_site = false;
            v.pass.fill(0);
        }
        self.stack.clear();
        self.gt = None;
        self.ac_ns = None;
    }

    /// `filters_cache_genotypes`: each sample's alleles as a bit mask.
    fn gt_cache(&mut self, p: &Prog, cx: &Ctx) -> Result<bool> {
        if let Some(ok) = self.gt {
            return Ok(ok);
        }
        let ok = self.gt_masks(p, cx)?;
        self.gt = Some(ok);
        Ok(ok)
    }

    fn gt_masks(&mut self, p: &Prog, cx: &Ctx) -> Result<bool> {
        let Some(f) = cx.genotypes() else { return Ok(false) };
        let nbuf = format_values(&f, p.names.len(), &mut self.gtbuf, cx)?;
        if nbuf == 0 {
            return Ok(false);
        }
        let ns = cx.rec.n_sample();
        let ngt1 = nbuf / ns;
        self.gt_mask.clear();
        self.gt_mask.resize(ns, 0);
        for i in 0..ns {
            for j in 0..ngt1 {
                let x = self.gtbuf[i * ngt1 + j];
                if gt_missing(x) {
                    continue;
                }
                if x == INT32_END {
                    break;
                }
                let allele = (x >> 1) - 1;
                if allele > 63 {
                    if !self.warned_alleles {
                        self.warned_alleles = true;
                        self.warnings.push(format!(
                            "Too many alleles, skipping GT filtering at this site {}. (This warning is printed only once.)",
                            cx.at()
                        ));
                    }
                    return Ok(false);
                }
                // x86 shifts by the count's low six bits
                self.gt_mask[i] |= 1u64 << ((allele as u32) & 63);
            }
        }
        Ok(true)
    }

    /// `filters_cache_AC_stats`: 0 (true) or -1, and the allele counts.
    /// Asked again at the same record it answers by `n_samples` alone, as
    /// filter.c does.
    fn ac_cache(&mut self, cx: &Ctx) -> Result<bool> {
        if let Some(ns) = self.ac_ns {
            return Ok(ns > 0);
        }
        let na = cx.rec.n_allele();
        self.ac.clear();
        self.ac.resize(na, 0);
        self.af.clear();
        self.af.resize(na, 0.0);
        if self.calc_ac_info(cx)? {
            self.ac_ns = Some(cx.rec.n_sample());
            self.an = self.ac.iter().fold(0i32, |s, &x| s.wrapping_add(x));
            for i in 0..na {
                self.af[i] = if self.an != 0 { self.ac[i] as f64 / self.an as f64 } else { 0.0 };
            }
            return Ok(true);
        }
        let ns = cx.rec.n_sample();
        self.ac_ns = Some(ns);
        self.an = 0;
        let ngt: i64 = match cx.genotypes() {
            Some(f) => {
                let mut buf = std::mem::take(&mut self.tmpi);
                let n = format_values(&f, cx.rec.n_sample(), &mut buf, cx);
                self.tmpi = buf;
                n? as i64
            }
            None => -3,
        };
        if ns == 0 {
            bail!(
                "AC, AN, AF, MAC and MAF need INFO/AC and INFO/AN or genotypes, and the record at {} has neither \
                 (bcftools 1.25 crashes here; query reads no genotypes from VCF unless its format or \
                 expressions read a FORMAT field)",
                cx.at()
            );
        }
        let ngt1 = ngt / ns as i64;
        for i in 0..ns {
            for j in 0..ngt1.max(0) as usize {
                let x = self.tmpi[i * ngt1 as usize + j];
                if gt_missing(x) {
                    continue;
                }
                if x == INT32_END {
                    break;
                }
                let ial = (x >> 1) - 1;
                if ial < 0 {
                    bail!("GT holds a missing integer at {}, which bcftools 1.25 cannot count", cx.at());
                }
                if ial as usize >= na {
                    if !self.warned_index {
                        self.warned_index = true;
                        self.warnings.push(format!(
                            "The allele index too large ({ial}), skipping GT parsing at this site {}. (This warning is printed only once.)",
                            cx.at()
                        ));
                    }
                    self.ac_ns = Some(0);
                    return Ok(false);
                }
                self.ac[ial as usize] += 1;
                self.an += 1;
            }
        }
        for i in 0..na {
            self.af[i] = if self.an != 0 { self.ac[i] as f64 / self.an as f64 } else { 0.0 };
        }
        Ok(true)
    }

    /// `bcf_calc_ac(hdr, line, ac, BCF_UN_INFO)`: the counts from INFO/AC
    /// and AN, if both are there.
    fn calc_ac_info(&mut self, cx: &Ctx) -> Result<bool> {
        let (Some(an_id), Some(ac_id)) = (cx.hdr.tag_id(b"AN"), cx.hdr.tag_id(b"AC")) else { return Ok(false) };
        let mut an: i32 = -1;
        let mut acv = None;
        for f in cx.rec.info() {
            if f.key == an_id {
                an = v1i(&f.values) as i32;
            } else if f.key == ac_id {
                acv = Some(f.values);
            }
        }
        let Some(acv) = acv else { return Ok(false) };
        if an < 0 {
            return Ok(false);
        }
        let na = cx.rec.n_allele();
        if acv.len() != na.wrapping_sub(1) {
            if !crate::view::filter::AC_WARNED.swap(true, Ordering::Relaxed) {
                self.warnings.push(format!(
                    "Incorrect number of AC fields at {}. (This message is printed only once.)",
                    cx.at()
                ));
            }
            return Ok(false);
        }
        if !matches!(acv.type_code(), BT_INT8 | BT_INT16 | BT_INT32) {
            bail!("Unexpected type {} at {}", acv.type_code(), cx.at());
        }
        let mut nac = 0i32;
        for i in 0..acv.len() {
            let v = acv.raw_int(i).expect("an int");
            self.ac[i + 1] = v;
            nac = nac.wrapping_add(v);
        }
        if an < nac {
            bail!("Incorrect AN/AC counts at {}", cx.at());
        }
        self.ac[0] = an.wrapping_sub(nac);
        Ok(true)
    }
}

/// `filter_test`: whether the record passes, with each sample's result in
/// the top token's `pass` when the expression reads FORMAT.
pub(crate) fn run(p0: &Prog, cx: &Ctx, st: &mut State) -> Result<(bool, usize)> {
    let mut own = std::mem::take(&mut st.dyn_toks);
    let r = run_with(p0, &mut own, cx, st);
    st.dyn_toks = own;
    r
}

/// The samples of the token about to run, `i`, as filter.c works them out
/// at this record from its operands' (on top of the stack): an arithmetic
/// result's (`tok_init_samples` in VECTOR_ARITHMETICS) only if both
/// operands have values, a comparison's and a logical operation's always,
/// but only the first time an operand has samples; the per-sample
/// functions take their argument's. A comparison of two per-sample values
/// that both have values leaves out, from then on, the samples either
/// operand leaves out. Before a record where both operands of an
/// arithmetic operation on FORMAT values have values, its result is one
/// value for the site, and so may be what it is compared with.
fn reshape(st: &State, own: &mut [Tok], i: usize) {
    let t = &own[i];
    let n = st.stack.len();
    if let Some(f) = t.func {
        let nargs = match f {
            Func::Or | Func::And => 2,
            Func::Binom | Func::Fisher => t.nargs,
            _ => 1,
        };
        if n < nargs.max(1) {
            return;
        }
        let a = st.stack[n - nargs.max(1)];
        match f {
            Func::Or | Func::And => init_samples(own, a, st.stack[n - 1], i),
            Func::SMax
            | Func::SMin
            | Func::SAvg
            | Func::SMedian
            | Func::SStdev
            | Func::SSum
            | Func::SCount
            | Func::Binom
            | Func::Fisher => {
                if own[a].nsamples > 0 {
                    own[i].nsamples = own[a].nsamples;
                    own[i].usmpl = own[a].usmpl.clone();
                }
            }
            Func::Abs => {
                let ns = own[a].nsamples;
                own[i].nsamples = ns;
                if let Some(u) = &own[a].usmpl {
                    own[i].usmpl = Some(u[..ns.min(u.len())].to_vec());
                }
            }
            Func::Phred => {
                let ns = own[a].nsamples;
                own[i].nsamples = ns;
                if own[i].usmpl.is_none() {
                    own[i].usmpl = Some(own[a].usmpl.as_ref().map_or(Vec::new(), |u| u[..ns.min(u.len())].to_vec()));
                }
            }
            _ => {}
        }
        return;
    }
    if n < 2 {
        return;
    }
    let (a, b) = (st.stack[n - 2], st.stack[n - 1]);
    let has = |k: usize| st.vals[k].nvalues > 0;
    if matches!(t.t, TOK_ADD | TOK_SUB | TOK_MULT | TOK_DIV | TOK_MODULO) {
        if has(a) && has(b) {
            init_samples(own, a, b, i);
        }
        return;
    }
    if t.comparator.is_some() {
        return;
    }
    let (ta, tb) = (&own[a], &own[b]);
    if let Some(c) = tb.comparator.or(ta.comparator) {
        if matches!(c, Cmp::StringHash) {
            let other = if tb.comparator.is_some() {
                if ta.hash.is_some() { b } else { a }
            } else if tb.hash.is_some() {
                a
            } else {
                b
            };
            if own[other].nsamples > 0 {
                init_samples(own, a, b, i);
            }
        }
        return;
    }
    let (sa, sb) = (ta.is_str_eval(), tb.is_str_eval());
    if sa && sb {
        init_samples(own, a, b, i);
        return;
    }
    if sa || sb {
        return;
    }
    init_samples(own, a, b, i);
    let (ta, tb) = (&own[a], &own[b]);
    if has(a) && has(b) && ta.nsamples > 0 && tb.nsamples > 0 && ta.nsamples == tb.nsamples {
        let mut u = own[i].usmpl.take().unwrap_or_default();
        super::parse::drop_unshared(&mut u, &own[a], &own[b]);
        own[i].usmpl = Some(u);
    }
}

/// `tok_init_samples`: the result `r` takes the union of its operands'
/// samples the first time either has samples, and keeps it.
fn init_samples(own: &mut [Tok], a: usize, b: usize, r: usize) {
    if own[r].nsamples > 0 || (own[a].nsamples == 0 && own[b].nsamples == 0) {
        return;
    }
    let (ns, us) = super::parse::union(&own[a], &own[b]);
    own[r].nsamples = ns;
    own[r].usmpl = us;
}

fn run_with(p0: &Prog, own: &mut [Tok], cx: &Ctx, st: &mut State) -> Result<(bool, usize)> {
    let dynamic = !own.is_empty();
    st.begin(p0.toks);
    for i in 0..p0.toks.len() {
        if dynamic && p0.toks[i].t != TOK_VAL {
            reshape(st, own, i);
        }
        let p = &Prog { toks: if dynamic { &*own } else { p0.toks }, text: p0.text, fmt: p0.fmt, names: p0.names };
        let toks = p.toks;
        let t = &toks[i];
        if t.t == TOK_VAL {
            let mut v = std::mem::take(&mut st.vals[i]);
            let r = if let Some(s) = t.setter {
                set(p, cx, st, t, &mut v, s)
            } else {
                if let Some(k) = &t.key {
                    v.set_str(k);
                    v.nvalues = v.l;
                } else if t.is_constant {
                    v.values[0] = t.threshold;
                    v.nvalues = 1;
                }
                Ok(())
            };
            st.vals[i] = v;
            r?;
            st.stack.push(i);
            continue;
        }
        if let Some(f) = t.func {
            let nargs = func(p, cx, st, i, f)?;
            let n = st.stack.len();
            st.stack[n - nargs] = i;
            st.stack.truncate(n - nargs + 1);
            continue;
        }
        let n = st.stack.len();
        if n < 2 {
            bail!("Error occurred while processing the filter \"{}\" (1:{n})", p.text);
        }
        let (ia, ib) = (st.stack[n - 2], st.stack[n - 1]);
        binary(p, cx, st, i, ia, ib)?;
        st.stack.pop();
        st.stack[n - 2] = i;
    }
    if st.stack.len() != 1 {
        bail!("Error occurred while processing the filter \"{}\" (2:{})", p0.text, st.stack.len());
    }
    let top = st.stack[0];
    let v = &mut st.vals[top];
    let toks: &[Tok] = if dynamic { own } else { p0.toks };
    if p0.fmt && toks[top].nsamples == 0 {
        let ps = v.pass_site as u8;
        v.pass.fill(ps);
    }
    Ok((v.pass_site, top))
}

fn binary(p: &Prog, cx: &Ctx, st: &mut State, i: usize, ia: usize, ib: usize) -> Result<()> {
    let toks = p.toks;
    let t = &toks[i];
    let mut r = std::mem::take(&mut st.vals[i]);
    let res = (|| -> Result<()> {
        let (a, b) = (&st.vals[ia], &st.vals[ib]);
        let (ta, tb) = (&toks[ia], &toks[ib]);
        if matches!(t.t, TOK_ADD | TOK_SUB | TOK_MULT | TOK_DIV | TOK_MODULO) {
            return arith(t, a, ta, b, tb, &mut r);
        }
        if let Some(c) = t.comparator {
            return compare(c, cx, b, tb, a, ta, &mut r, t);
        }
        if let Some(c) = tb.comparator {
            return compare(c, cx, b, tb, a, ta, &mut r, t);
        }
        if let Some(c) = ta.comparator {
            return compare(c, cx, a, ta, b, tb, &mut r, t);
        }
        let is_str = ta.is_str_eval() as u8 + tb.is_str_eval() as u8;
        if is_str == 2 {
            return cmp_strings(a, ta, b, tb, &mut r, t);
        }
        if is_str == 1 {
            bail!("Error: cannot use arithmetic operators to compare strings and numbers");
        }
        let ml = match t.t {
            TOK_EQ => [true, false, true],
            TOK_NE => [true, true, false],
            TOK_LE | TOK_LT | TOK_BT | TOK_BE => [false; 3],
            x => bail!("todo: {}:{} .. type={x}", file!(), line!()),
        };
        cmp_vectors(a, ta, b, tb, &mut r, t, ml)
    })();
    st.vals[i] = r;
    res
}

/// Whether a per-sample token reads sample `s` (its `usmpl`).
fn uses(t: &Tok, s: usize) -> bool {
    t.usmpl.as_ref().is_some_and(|u| u.get(s).is_some_and(|&x| x != 0))
}

/// VECTOR_ARITHMETICS.
fn arith(t: &Tok, a: &Val, ta: &Tok, b: &Val, tb: &Tok, r: &mut Val) -> Result<()> {
    if ta.is_str_eval() || tb.is_str_eval() {
        bail!("arithmetic on strings is not supported (bcftools 1.25 computes it from undefined memory)");
    }
    let op = t.t;
    let calc = |x: f64, y: f64| -> Result<f64> {
        Ok(match op {
            TOK_ADD => cnum::add(x, y),
            TOK_SUB => cnum::sub(x, y),
            TOK_MULT => cnum::mul(x, y),
            TOK_DIV => cnum::div(x, y),
            _ => {
                let (xi, yi) = (c_int(x), c_int(y));
                if yi == 0 || (xi == i32::MIN && yi == -1) {
                    bail!("the operator % with {} % {} is undefined (bcftools 1.25 crashes)", xi, yi);
                }
                (xi % yi) as f64
            }
        })
    };
    let mut has = false;
    if a.nvalues > 0 && b.nvalues > 0 {
        let (ans, bns) = (ta.nsamples, tb.nsamples);
        let src = if (ans > 0 || bns > 0) && (ans == 0 || bns == 0) {
            if ans > 0 { a } else { b }
        } else if a.nvalues > b.nvalues {
            a
        } else {
            b
        };
        r.nvalues = src.nvalues;
        r.nval1 = src.nval1;
        r.fill(r.nvalues);
        let len_err = |x: usize, y: usize| {
            anyhow::anyhow!("Cannot run numeric operator in -i/-e filtering on vectors of different lengths: {x} vs {y}")
        };
        if ans == 0 && bns == 0 {
            if a.nvalues != b.nvalues && a.nvalues != 1 && b.nvalues != 1 {
                return Err(len_err(a.nvalues, b.nvalues));
            }
            for ir in 0..r.nvalues {
                let x = a.at(if a.nvalues > 1 { ir } else { 0 });
                let y = b.at(if b.nvalues > 1 { ir } else { 0 });
                if mv(x) || mv(y) {
                    r.values[ir] = MISSING;
                    continue;
                }
                has = true;
                r.values[ir] = calc(x, y)?;
            }
        } else if ans > 0 && bns > 0 {
            if a.nval1 != b.nval1 && a.nval1 != 1 && b.nval1 != 1 {
                return Err(len_err(a.nval1, b.nval1));
            }
            // filter.c computes every sample, from values it has set only
            // for the samples each operand uses
            if (0..t.nsamples).any(|s| uses(ta, s) != uses(tb, s)) {
                bail!(
                    "arithmetic between FORMAT values of different samples (different sample subscripts) \
                     is not supported (bcftools 1.25 computes it from values it has not set)"
                );
            }
            if (0..t.nsamples).any(|s| !uses(ta, s)) {
                // the samples left out hold numbers bcftools never set, which
                // are not its missing value: they count as values
                has = true;
            }
            for s in 0..t.nsamples {
                for ir in 0..r.nval1 {
                    let x = a.at(s * a.nval1 + if a.nval1 > 1 { ir } else { 0 });
                    let y = b.at(s * b.nval1 + if b.nval1 > 1 { ir } else { 0 });
                    let k = s * r.nval1 + ir;
                    if k >= r.values.len() {
                        continue;
                    }
                    if mv(x) || mv(y) {
                        r.values[k] = MISSING;
                        continue;
                    }
                    has = true;
                    r.values[k] = calc(x, y)?;
                }
            }
        } else {
            let (smp, site, smp_left) = if ans > 0 { (a, b, true) } else { (b, a, false) };
            if site.nvalues != 1 {
                bail!(
                    "arithmetic between per-sample values and a list of {} values is not supported (bcftools 1.25 aborts)",
                    site.nvalues
                );
            }
            let y = site.values[0];
            if !mv(y) {
                let st = if ans > 0 { ta } else { tb };
                if (0..st.nsamples).any(|s| !uses(st, s)) {
                    // as above: the samples left out count as values
                    has = true;
                }
                for k in 0..smp.nvalues {
                    let x = smp.at(k);
                    if mv(x) {
                        r.values[k] = MISSING;
                        continue;
                    }
                    has = true;
                    r.values[k] = if smp_left { calc(x, y)? } else { calc(y, x)? };
                }
            }
        }
    }
    if !has {
        r.nvalues = 0;
    }
    Ok(())
}

/// CMP_VECTORS (filter.c's comparison of numbers).
///
/// # Errors
///
/// bcftools' message when two per-sample operands hold different numbers
/// of values per sample in this record (it stops there).
fn cmp_vectors(a: &Val, ta: &Tok, b: &Val, tb: &Tok, r: &mut Val, tr: &Tok, ml: [bool; 3]) -> Result<()> {
    let op = tr.t;
    if ta.nsamples == 0 && tb.nsamples == 0 {
        if a.nvalues == 0 && b.nvalues == 0 {
            r.pass_site = ml[2];
        } else if a.nvalues == 0 || b.nvalues == 0 {
            let t = if a.nvalues > 0 { a } else { b };
            for j in 0..t.nvalues {
                if mv(t.values[j]) {
                    if ml[2] {
                        r.pass_site = true;
                        break;
                    }
                } else if ml[1] {
                    r.pass_site = true;
                    break;
                }
            }
        } else {
            'all: for i in 0..a.nvalues {
                let am = mv(a.values[i]) as usize;
                for j in 0..b.nvalues {
                    let nmiss = am + mv(b.values[j]) as usize;
                    if nmiss > 0 {
                        if ml[nmiss] {
                            r.pass_site = true;
                            break 'all;
                        }
                    } else if cmp_vals(op, a.values[i], b.values[j]) {
                        r.pass_site = true;
                        break 'all;
                    }
                }
            }
        }
        return Ok(());
    }
    let empty: &[u8] = &[];
    let ru = tr.usmpl.as_deref().unwrap_or(empty);
    let used = |i: usize| ru.get(i).is_some_and(|&u| u != 0);
    if a.nvalues == 0 && b.nvalues == 0 {
        if ml[2] {
            for i in 0..tr.nsamples {
                if used(i) {
                    r.pass[i] = 1;
                    r.pass_site = true;
                }
            }
        }
        return Ok(());
    }
    if a.nvalues == 0 || b.nvalues == 0 {
        let (t, tt) = if a.nvalues > 0 { (a, ta) } else { (b, tb) };
        if tt.nsamples == 0 {
            let miss = t.values[..t.nvalues].iter().any(|&x| mv(x)) as usize;
            if ml[miss + 1] {
                for i in 0..tr.nsamples {
                    if used(i) {
                        r.pass[i] = 1;
                        r.pass_site = true;
                    }
                }
            }
        } else {
            // filter.c loops over the samples either operand covers (until a
            // record where both have values narrows that, for good): those
            // a sample subscript leaves out hold values it never set
            if let Some(i) = (0..tt.nsamples).find(|&i| (uses(ta, i) || uses(tb, i)) && !uses(tt, i)) {
                bail!(
                    "comparing {} with an empty per-sample value is not supported: sample {} is left out by the \
                     subscript (bcftools 1.25 reads values it has not set, or not, depending on earlier records)",
                    tt.tag.as_deref().map(String::from_utf8_lossy).unwrap_or_default(),
                    i + 1
                );
            }
            for i in 0..tt.nsamples {
                if !used(i) {
                    continue;
                }
                let miss = (0..t.nval1).any(|j| mv(t.at(i * t.nval1 + j))) as usize;
                if ml[miss + 1] {
                    r.pass[i] = 1;
                    r.pass_site = true;
                }
            }
        }
        return Ok(());
    }
    if ta.nsamples > 0 && tb.nsamples > 0 {
        if a.nval1 != b.nval1 {
            bail!("Incompatible number of per-sample values in comparison: {} vs {}", a.nval1, b.nval1);
        }
        // the number of samples is the header's for both
        let ua = ta.usmpl.as_deref().unwrap_or(empty);
        let ub = tb.usmpl.as_deref().unwrap_or(empty);
        for i in 0..ta.nsamples {
            if ua.get(i).is_none_or(|&u| u == 0) || ub.get(i).is_none_or(|&u| u == 0) {
                continue;
            }
            for j in 0..a.nval1 {
                let x = a.at(i * a.nval1 + j);
                let y = b.at(i * b.nval1 + j);
                if ta.idx == -3 && is_vend(x) {
                    break;
                }
                if tb.idx == -3 && is_vend(y) {
                    break;
                }
                let mut nmiss = mv(x) as usize;
                if nmiss > 0 && !ml[0] {
                    continue;
                }
                nmiss += mv(y) as usize;
                if nmiss > 0 {
                    if ml[nmiss] {
                        r.pass[i] = 1;
                        r.pass_site = true;
                        break;
                    }
                } else if cmp_vals(op, x, y) {
                    r.pass[i] = 1;
                    r.pass_site = true;
                    break;
                }
            }
        }
        return Ok(());
    }
    // one per-sample operand: atok's idx is checked even when btok has
    // the samples, as in filter.c
    let a_smp = ta.nsamples > 0;
    let (s, ts, o) = if a_smp { (a, ta, b) } else { (b, tb, a) };
    for i in 0..ts.nsamples {
        if !used(i) {
            continue;
        }
        'smp: for j in 0..s.nval1 {
            let x = s.at(i * s.nval1 + j);
            if ta.idx == -3 && is_vend(x) {
                break;
            }
            let miss = mv(x) as usize;
            if miss > 0 && !ml[0] {
                continue;
            }
            for k in 0..o.nvalues {
                let y = o.values[k];
                let nmiss = miss + mv(y) as usize;
                let pass = if nmiss > 0 {
                    ml[nmiss]
                } else if a_smp {
                    cmp_vals(op, x, y)
                } else {
                    cmp_vals(op, y, x)
                };
                if pass {
                    r.pass[i] = 1;
                    r.pass_site = true;
                    break 'smp;
                }
            }
        }
    }
    Ok(())
}

/// cmp_vector_strings (`==`, `!=`, `~`, `!~` on strings).
fn cmp_strings(a: &Val, ta: &Tok, b: &Val, tb: &Tok, r: &mut Val, tr: &Tok) -> Result<()> {
    let op = tr.t;
    let regex = ta.regex.as_ref().or(tb.regex.as_ref());
    if a.nvalues != a.l || b.nvalues != b.l {
        bail!("a string tag holds numbers here, which bcftools 1.25 cannot compare (it aborts)");
    }
    if ta.nsamples > 0 && tb.nsamples > 0 {
        bail!("comparing two per-sample strings is not supported (bcftools 1.25 aborts)");
    }
    let like = op == TOK_LIKE || op == TOK_NLIKE;
    if regex.is_some() != like || !(like || op == TOK_EQ || op == TOK_NE) {
        bail!("this comparison of strings is not supported (bcftools 1.25 aborts)");
    }
    let ml = if op == TOK_EQ || op == TOK_LIKE { [true, false, true] } else { [true, true, false] };
    if ta.nsamples == 0 && tb.nsamples == 0 {
        if a.nvalues == 0 && b.nvalues == 0 {
            r.pass_site = ml[2];
            return Ok(());
        }
        if a.nvalues == 0 || b.nvalues == 0 {
            let miss = has_missing_string(if a.nvalues > 0 { &a.s } else { &b.s }) as usize;
            if ml[miss + 1] {
                r.pass_site = true;
            }
            return Ok(());
        }
        r.pass_site = match regex {
            None => match_vector_strings(&a.s, a.l, &b.s, b.l, op, ml),
            Some(re) => {
                let t = if ta.regex.is_some() { b } else { a };
                regex_vector_strings(re, &t.s, t.l, op)
            }
        };
        return Ok(());
    }
    let empty: &[u8] = &[];
    let ru = tr.usmpl.as_deref().unwrap_or(empty);
    let used = |i: usize| ru.get(i).is_some_and(|&u| u != 0);
    if a.nvalues == 0 && b.nvalues == 0 {
        if ml[2] {
            for i in 0..tr.nsamples {
                if used(i) {
                    r.pass[i] = 1;
                    r.pass_site = true;
                }
            }
        }
        return Ok(());
    }
    if a.nvalues == 0 || b.nvalues == 0 {
        let (t, tt) = if a.nvalues > 0 { (a, ta) } else { (b, tb) };
        if tt.nsamples == 0 {
            let miss = has_missing_string(&t.s) as usize;
            if !ml[miss + 1] {
                return Ok(());
            }
            for i in 0..tr.nsamples {
                if used(i) {
                    r.pass[i] = 1;
                    r.pass_site = true;
                }
            }
        } else {
            for i in 0..tt.nsamples {
                if !used(i) {
                    continue;
                }
                let from = (i * t.nval1).min(t.s.len());
                let miss = has_missing_string(&t.s[from..]) as usize;
                if ml[miss + 1] {
                    r.pass[i] = 1;
                    r.pass_site = true;
                }
            }
        }
        return Ok(());
    }
    let (x, tx, y) = if ta.nsamples > 0 { (a, ta, b) } else { (b, tb, a) };
    for i in 0..tx.nsamples {
        if !used(i) {
            continue;
        }
        let from = (i * x.nval1).min(x.s.len());
        let xs = &x.s[from..];
        let m = match regex {
            Some(re) => regex_vector_strings(re, xs, x.nval1, op),
            None => match_vector_strings(xs, x.nval1, &y.s, y.l, op, ml),
        };
        if m {
            r.pass[i] = 1;
            r.pass_site = true;
        }
    }
    Ok(())
}

/// A token's own comparison (`comparator(atok, btok, rtok, line)`).
#[allow(clippy::too_many_arguments)]
fn compare(c: Cmp, cx: &Ctx, a: &Val, ta: &Tok, b: &Val, tb: &Tok, r: &mut Val, tr: &Tok) -> Result<()> {
    let op = tr.t;
    match c {
        Cmp::BitAnd => {
            let x = c_int(if a.nvalues > 0 { a.values[0] } else { ta.threshold });
            let y = c_int(if b.nvalues > 0 { b.values[0] } else { tb.threshold });
            r.pass_site = if op == TOK_LIKE { x & y != 0 } else { x & y == 0 };
        }
        Cmp::Filter => {
            let flt = cx.rec.filters();
            let n_flt = flt.len();
            let has = |id: f64| (0..n_flt).any(|i| flt.raw_int(i).is_some_and(|f| f as f64 == id));
            // the query's values must all be in the record's FILTER
            let all = || (0..b.nvalues).all(|j| has(b.values[j]));
            r.pass_site = match op {
                TOK_NOT_IN => {
                    if b.nvalues == 0 {
                        n_flt > 0
                    } else if n_flt == 0 {
                        true
                    } else {
                        !all()
                    }
                }
                TOK_IN => {
                    if b.nvalues == 0 {
                        n_flt == 0
                    } else if n_flt == 0 {
                        false
                    } else {
                        all()
                    }
                }
                TOK_NE => {
                    if b.nvalues != n_flt {
                        true
                    } else if b.nvalues == 0 {
                        false
                    } else {
                        !all()
                    }
                }
                TOK_EQ => {
                    if b.nvalues != n_flt {
                        false
                    } else if b.nvalues == 0 {
                        true
                    } else {
                        all()
                    }
                }
                _ => bail!("Only ==, !=, ~, and !~ operators are supported for FILTER"),
            };
        }
        Cmp::StringHash => {
            // the list read from the file is atok
            let ((a, ta), (b, tb)) = if tb.hash.is_some() { ((b, tb), (a, ta)) } else { ((a, ta), (b, tb)) };
            let _ = a;
            let Some(hash) = &ta.hash else {
                bail!("Error: could not parse the expression with \"@file_name\" syntax (possible todo)");
            };
            if op != TOK_EQ && op != TOK_NE {
                bail!("Only == and != operators are supported for strings read from a file");
            }
            if !tb.is_str_eval() {
                bail!("Error: Lookup of values from a file is currently supported only for strings");
            }
            let ne = op == TOK_NE;
            if tb.nsamples == 0 {
                // an absent tag looks nothing up (bcftools looks up what an
                // earlier record left)
                let ret = if b.nvalues == 0 && b.l == 0 {
                    false
                } else if tb.idx >= 0 {
                    hash.contains(b.cstr())
                } else {
                    any_listed(b.cstr(), hash)
                };
                r.pass_site = ret != ne;
                return Ok(());
            }
            let empty: &[u8] = &[];
            let ru = tr.usmpl.as_deref().unwrap_or(empty);
            r.pass_site = false;
            for i in 0..tb.nsamples {
                if ru.get(i).is_none_or(|&u| u == 0) {
                    continue;
                }
                let from = (i * b.nval1).min(b.s.len());
                let to = (from + b.nval1).min(b.s.len());
                let block = cstr(&b.s[from..to]);
                let ret = if tb.idx >= 0 { hash.contains(block) } else { any_listed(block, hash) };
                let ret = ret != ne;
                r.pass[i] = ret as u8;
                r.pass_site |= ret;
            }
        }
        Cmp::Id => {
            let ((a, ta), (b, tb)) = if tb.hash.is_some() { ((b, tb), (a, ta)) } else { ((a, ta), (b, tb)) };
            let _ = a;
            let id = cx.rec.id();
            let id: &[u8] = if id.is_empty() { b"." } else { cstr(id) };
            let mut pass;
            let mut rest = id;
            loop {
                let (elem, more) = match memchr::memchr(b';', rest) {
                    Some(k) => (&rest[..k], Some(&rest[k + 1..])),
                    None => (rest, None),
                };
                if let Some(hash) = &ta.hash {
                    if op != TOK_EQ && op != TOK_NE {
                        bail!("Only == and != operators are supported for strings read from a file");
                    }
                    pass = hash.contains(elem);
                } else {
                    if b.l == 0 {
                        bail!("Error occurred while evaluating the expression");
                    }
                    if op == TOK_EQ || op == TOK_NE {
                        pass = b.cstr() == elem;
                    } else {
                        if op != TOK_LIKE && op != TOK_NLIKE {
                            bail!(
                                "Only the following operators are supported for querying ID: ==, !=, ~, !~; the operator type {op} is not supported"
                            );
                        }
                        let Some(re) = ta.regex.as_ref().or(tb.regex.as_ref()) else {
                            bail!("fixme: regex initialization failed");
                        };
                        pass = re.is_match(elem);
                    }
                }
                match more {
                    Some(m) if !pass => rest = m,
                    _ => break,
                }
            }
            // filter.c inverts `!=` only: `!~` gives what `~` gives
            if op == TOK_NE {
                pass = !pass;
            }
            r.pass_site = pass;
        }
    }
    Ok(())
}

/// The setter of value token `t`.
fn set(p: &Prog, cx: &Ctx, st: &mut State, t: &Tok, v: &mut Val, s: Setter) -> Result<()> {
    let rec = cx.rec;
    let tag = || String::from_utf8_lossy(t.tag.as_deref().unwrap_or(b"")).into_owned();
    match s {
        Setter::Qual => {
            let q = rec.qual_bits();
            v.values[0] = if q == FLOAT_MISSING { MISSING } else { f2d(q) };
            v.nvalues = 1;
        }
        Setter::Type => {
            let ty = crate::view::filter::record_type(rec.alleles(), &mut st.buf) & 0x3f;
            v.values[0] = if ty == 0 { 1.0 } else { ((ty as i32) << 1) as f64 };
            v.nvalues = 1;
        }
        Setter::Info1 => match cx.info(t.hdr_id) {
            None => {
                v.nvalues = 0;
                v.l = 0;
            }
            Some(x) if x.type_code() == BT_CHAR => {
                let n = x.len();
                v.set_str(&x.as_bytes()[..n]);
                v.nvalues = n;
            }
            Some(x) if x.type_code() == BT_FLOAT => {
                let bits = if x.len() == 1 { le32(x.as_bytes(), 0) } else { 0 };
                if bits == FLOAT_MISSING {
                    v.nvalues = 0;
                } else {
                    v.values[0] = f2d(bits);
                    v.nvalues = 1;
                }
                v.l = 0;
            }
            Some(x) => {
                v.l = 0;
                let i = v1i(&x);
                let missing = match x.type_code() {
                    BT_INT8 => i == INT8_MISSING as i64,
                    BT_INT16 => i == INT16_MISSING as i64,
                    BT_INT32 => i == INT32_MISSING as i64,
                    _ => false,
                };
                if missing {
                    v.nvalues = 0;
                } else {
                    v.values[0] = i as f64;
                    v.nvalues = 1;
                }
            }
        },
        Setter::InfoInt | Setter::InfoFloat => {
            let float = s == Setter::InfoFloat;
            if t.idx == -2 {
                let n = match cx.info(t.hdr_id) {
                    None => -3,
                    Some(x) => info_values(&x, &mut st.tmpi),
                };
                if n <= 0 {
                    v.nvalues = 0;
                } else {
                    let n = n as usize;
                    let nidxs = t.idxs.len();
                    let last = t.idxs.last().copied().unwrap_or(-1);
                    let mut end = if last < 0 { n as isize - 1 } else { nidxs as isize - 1 };
                    if end >= n as isize {
                        end = n as isize - 1;
                    }
                    v.fill(n);
                    let mut j = 0;
                    for i in 0..(end + 1).max(0) as usize {
                        if i >= nidxs || t.idxs[i] != 0 {
                            let x = st.tmpi[i];
                            v.values[j] = if !float {
                                x as f64
                            } else if x as u32 == FLOAT_MISSING {
                                MISSING
                            } else {
                                f2d(x as u32)
                            };
                            j += 1;
                        }
                    }
                    v.nvalues = j;
                }
            } else {
                match info_value(cx, t.hdr_id, t.idx, float)? {
                    None => v.nvalues = 0,
                    Some(x) => {
                        v.values[0] = x;
                        v.nvalues = 1;
                    }
                }
            }
        }
        Setter::InfoString => {
            let Some(x) = cx.info(t.hdr_id) else {
                v.nvalues = 0;
                v.l = 0;
                return Ok(());
            };
            let n = x.len();
            let bytes = x.as_bytes();
            let data = &bytes[..n.min(bytes.len())];
            let n = data.len();
            if t.idx >= 0 {
                let idx = t.idx as usize;
                let (mut i, mut ss) = (0usize, 0usize);
                while ss < n && i < idx {
                    if data[ss] == b',' {
                        i += 1;
                    }
                    ss += 1;
                }
                if ss == n || i != idx {
                    v.nvalues = 0;
                    v.l = 0;
                    return Ok(());
                }
                let mut se = ss;
                while se < n && data[se] != b',' {
                    se += 1;
                }
                v.set_str(&data[ss..se]);
            } else if t.idx == -2 && t.idxs.first() == Some(&-1) {
                v.set_str(data);
            } else if t.idx == -2 {
                let nidxs = t.idxs.len();
                let last = t.idxs.last().copied().unwrap_or(-1);
                let mut iend = if last < 0 { n as isize - 1 } else { nidxs as isize - 1 };
                if iend >= n as isize {
                    iend = n as isize - 1;
                }
                // C walks the string in its n+1 byte buffer, and on past it
                // for fields the string does not have; here zeros follow
                let mut out = std::mem::take(&mut st.buf);
                out.clear();
                let mut beg = 0usize;
                for i in 0..(iend + 1).max(0) as usize {
                    let mut end = beg;
                    while byte(data, end) != 0 && byte(data, end) != b',' {
                        end += 1;
                    }
                    if i >= nidxs || t.idxs[i] != 0 {
                        if beg < end {
                            out.extend_from_slice(&data[beg..end]);
                        }
                        out.push(b',');
                    }
                    beg = end + 1;
                }
                v.set_str(&out);
                st.buf = out;
            } else {
                bail!("internal error: INFO/{} has index {}", tag(), t.idx);
            }
            v.nvalues = v.l;
        }
        Setter::InfoFlag => {
            v.values[0] = if cx.info(t.hdr_id).is_some() { 1.0 } else { 0.0 };
            v.nvalues = 1;
        }
        Setter::FmtInt | Setter::FmtFloat => {
            let float = s == Setter::FmtFloat;
            let ns = t.nsamples;
            if rec.n_sample() != ns {
                bail!("Incorrect number of FORMAT fields at {} .. {}, {} vs {}", cx.at(), tag(), rec.n_sample(), ns);
            }
            let Some(f) = cx.format(t.hdr_id) else {
                v.nvalues = 0;
                return Ok(());
            };
            if ns == 0 {
                v.nvalues = 0;
                return Ok(());
            }
            let mut buf = std::mem::take(&mut st.tmpi);
            let r = format_values(&f, ns, &mut buf, cx);
            st.tmpi = buf;
            let nvals = r?;
            let nsrc1 = nvals / ns;
            v.nval1 = if t.idx >= 0 {
                1
            } else if t.nuidxs > 0 {
                t.nuidxs
            } else {
                nsrc1
            };
            v.nvalues = v.nval1 * ns;
            v.fill(v.nvalues);
            let conv = |x: i32| if float { float_val(x) } else { int_val(x) };
            let empty: &[u8] = &[];
            let us = t.usmpl.as_deref().unwrap_or(empty);
            let used = |i: usize| us.get(i).is_some_and(|&u| u != 0);
            if t.idx >= 0 {
                let k = t.idx as usize;
                for i in 0..ns {
                    if used(i) {
                        v.values[i] = if k >= nsrc1 { MISSING } else { conv(st.tmpi[i * nsrc1 + k]) };
                    }
                }
            } else if t.idx == -3 {
                if !st.gt_cache(p, cx)? {
                    v.nvalues = 0;
                    return Ok(());
                }
                let n1 = v.nval1;
                for i in 0..ns {
                    if !used(i) {
                        continue;
                    }
                    let mask = st.gt_mask.get(i).copied().unwrap_or(0);
                    let mut j = 0;
                    for k in 0..nsrc1 {
                        if mask & (1u64 << (k & 63)) == 0 {
                            continue;
                        }
                        let x = st.tmpi[i * nsrc1 + k];
                        // ints are taken as they are, missing or not
                        v.values[i * n1 + j] = if float { float_val(x) } else { x as f64 };
                        j += 1;
                    }
                    if j == 0 {
                        v.values[i * n1] = MISSING;
                        j = 1;
                    }
                    while j < n1 {
                        v.values[i * n1 + j] = VEND;
                        j += 1;
                    }
                }
            } else {
                let nidxs = t.idxs.len();
                let n1 = v.nval1;
                let kend = if t.idxs.last().copied().unwrap_or(-1) < 0 { n1 } else { nidxs };
                for i in 0..ns {
                    if !used(i) {
                        continue;
                    }
                    let mut j = 0;
                    for k in 0..kend {
                        if k < nidxs && t.idxs[k] == 0 {
                            continue;
                        }
                        // past the sample's values C reads the next
                        // sample's, and past the last sample's memory
                        // left from earlier records (missing here)
                        let x = st.tmpi.get(i * nsrc1 + k).map_or(MISSING, |&x| conv(x));
                        if let Some(d) = v.values.get_mut(i * n1 + j) {
                            *d = x;
                        }
                        j += 1;
                    }
                    if j == 0 {
                        v.values[i * n1] = MISSING;
                        j = 1;
                    }
                    while j < n1 {
                        v.values[i * n1 + j] = VEND;
                        j += 1;
                    }
                }
            }
        }
        Setter::FmtString => set_format_string(p, cx, st, t, v)?,
        Setter::Gt2 | Setter::Gt3 | Setter::Gt4 => {
            v.nvalues = 0;
            v.l = 0;
            let Some(f) = cx.gt_field() else { return Ok(()) };
            let ty = f.type_code();
            let end = match ty {
                BT_INT8 => INT8_END as i32,
                BT_INT16 => INT16_END as i32,
                BT_INT32 => INT32_END,
                _ => bail!("The GT type is not recognised: {ty} at {}", cx.at()),
            };
            let nsmpl = p.names.len();
            let nv1 = if s == Setter::Gt2 { 3 } else { 4 };
            let mut out = vec![0u8; nv1 * nsmpl + 1];
            for i in 0..rec.n_sample().min(nsmpl) {
                let smp = f.sample(i);
                let (mut het, mut has_ref, mut missing, mut jal) = (false, false, false, 0i32);
                let mut j = 0;
                while j < f.n {
                    let ial = smp.raw_int(j).expect("an int");
                    if ial == end {
                        break;
                    }
                    if gt_missing(ial) {
                        missing = true;
                        break;
                    }
                    if (ial >> 1) - 1 == 0 {
                        has_ref = true;
                    }
                    if j > 0 && (ial >> 1) != (jal >> 1) {
                        het = true;
                    }
                    jal = ial;
                    j += 1;
                }
                let word: &[u8] = if s == Setter::Gt4 {
                    if j == 0 || missing {
                        b"mis"
                    } else if !has_ref || het {
                        b"alt"
                    } else {
                        b"ref"
                    }
                } else if j == 0 || missing {
                    b"."
                } else if s == Setter::Gt3 {
                    if j == 1 {
                        b"hap"
                    } else if !het {
                        b"hom"
                    } else {
                        b"het"
                    }
                } else if j == 1 {
                    if has_ref { b"r" } else { b"a" }
                } else if !het {
                    if has_ref { b"rr" } else { b"aa" }
                } else if has_ref {
                    b"ra"
                } else {
                    b"aA"
                };
                out[nv1 * i..nv1 * i + word.len()].copy_from_slice(word);
            }
            v.l = nv1 * nsmpl;
            v.nvalues = v.l;
            v.nval1 = nv1;
            v.s = out;
        }
        Setter::GtString => {
            v.nvalues = 0;
            v.l = 0;
            let Some(f) = cx.gt_field() else { return Ok(()) };
            let ns = rec.n_sample();
            let mut blen = 4;
            let mut out = std::mem::take(&mut v.s);
            'again: loop {
                out.clear();
                for i in 0..ns {
                    let start = out.len();
                    crate::bcf::fmt_gt(&mut out, &f.sample(i), false)?;
                    out.push(0);
                    if out.len() - start > blen {
                        blen *= 2;
                        continue 'again;
                    }
                    out.resize(start + blen, 0);
                }
                break;
            }
            v.l = out.len();
            out.push(0);
            v.s = out;
            v.nvalues = v.l;
            v.nval1 = blen;
        }
        Setter::Ilen => {
            let na = rec.n_allele();
            if na == 0 {
                bail!("the record at {} has no REF", cx.at());
            }
            v.nvalues = na - 1;
            v.fill(v.nvalues);
            let mut al = rec.alleles();
            let rlen = cstr(al.next().unwrap_or(b"")).len() as i64;
            for (i, a) in al.enumerate() {
                v.values[i] = if a.first() == Some(&b'<') { MISSING } else { (cstr(a).len() as i64 - rlen) as f64 };
            }
        }
        Setter::Ref => {
            v.set_str(cstr(rec.alleles().next().unwrap_or(b"")));
            v.nvalues = v.l;
        }
        Setter::Alt => {
            let na = rec.n_allele();
            let mut out = std::mem::take(&mut st.buf);
            out.clear();
            if t.idx >= 0 {
                match rec.alleles().nth(t.idx as usize + 1) {
                    Some(a) => out.extend_from_slice(cstr(a)),
                    None => out.push(b'.'),
                }
            } else if t.idx == -2 {
                let mut end = if t.nuidxs > 0 { t.nuidxs as isize } else { na as isize - 1 };
                if end >= na as isize - 1 {
                    end = na as isize - 2;
                }
                let nidxs = t.idxs.len();
                for (i, a) in rec.alleles().skip(1).enumerate().take((end + 1).max(0) as usize) {
                    if i >= nidxs || t.idxs[i] != 0 {
                        if !out.is_empty() {
                            out.push(b',');
                        }
                        out.extend_from_slice(cstr(a));
                    }
                }
            } else if na > 1 {
                for (i, a) in rec.alleles().skip(1).enumerate() {
                    if i > 0 {
                        out.push(b',');
                    }
                    out.extend_from_slice(cstr(a));
                }
            } else if na == 1 {
                out.push(b'.');
            }
            v.set_str(&out);
            st.buf = out;
            v.nvalues = v.l;
        }
        Setter::NMissing => {
            if rec.n_sample() == 0 {
                v.nvalues = 1;
                v.values[0] = 0.0;
                return Ok(());
            }
            let gt = cx.hdr.tag_id(b"GT").map_or(-1, |i| i as i32);
            let Some(f) = cx.format(gt) else {
                // filter.c leaves the token per-sample (with no values) at
                // such a record until one with GT has been read, and the
                // tokens computed from it then stay per-sample, with no
                // sample passing, to the end of the input (BCF-57). Which
                // depends on the records before, so mmvt does not guess.
                bail!(
                    "{} at a record without FORMAT/GT is not supported (bcftools 1.25's answer depends on \
                     whether an earlier record had GT)",
                    t.tag.as_deref().map(String::from_utf8_lossy).unwrap_or_default()
                );
            };
            let end = match f.type_code() {
                BT_INT8 => INT8_END as i32,
                BT_INT16 => INT16_END as i32,
                BT_INT32 => INT32_END,
                ty => bail!("todo: type {ty}"),
            };
            let empty: &[u8] = &[];
            let us = t.usmpl.as_deref().unwrap_or(empty);
            let (mut nsmpl, mut nmissing) = (0usize, 0usize);
            for i in 0..rec.n_sample() {
                if us.get(i).is_none_or(|&u| u == 0) {
                    continue;
                }
                nsmpl += 1;
                let smp = f.sample(i);
                for j in 0..f.n {
                    let x = smp.raw_int(j).expect("an int");
                    if x == end {
                        break;
                    }
                    if gt_missing(x) {
                        nmissing += 1;
                        break;
                    }
                }
            }
            v.nvalues = 1;
            v.values[0] = if t.tag.as_deref().is_some_and(|g| g.first() == Some(&b'N')) {
                nmissing as f64
            } else if nsmpl > 0 {
                nmissing as f64 / nsmpl as f64
            } else {
                0.0
            };
        }
        Setter::NAlt => {
            v.values[0] = rec.n_allele() as f64 - 1.0;
            v.nvalues = 1;
        }
        Setter::Chrom => {
            let name = usize::try_from(rec.rid()).ok().and_then(|r| cx.hdr.contig_name(r)).unwrap_or(b"");
            v.set_str(cstr(name));
            v.nvalues = v.l;
        }
        Setter::Pos => {
            v.values[0] = (rec.pos() + 1) as f64;
            v.nvalues = 1;
        }
        Setter::Ac | Setter::Af => {
            if !st.ac_cache(cx)? || st.an == 0 {
                v.nvalues = 0;
                return Ok(());
            }
            let na = rec.n_allele();
            let get = |st: &State, i: usize| if s == Setter::Ac { st.ac[i] as f64 } else { st.af[i] };
            if t.idx >= 0 {
                let k = t.idx as usize + 1;
                v.values[0] = if k < na { get(st, k) } else { 0.0 };
                v.nvalues = 1;
            } else if na == 1 {
                v.values[0] = 0.0;
                v.nvalues = 1;
            } else {
                if na == 0 {
                    bail!("the record at {} has no REF", cx.at());
                }
                v.fill(na - 1);
                for i in 1..na {
                    v.values[i - 1] = get(st, i);
                }
                v.nvalues = na - 1;
            }
        }
        Setter::An => {
            v.nvalues = 1;
            v.values[0] = if st.ac_cache(cx)? { st.an as f64 } else { 0.0 };
        }
        Setter::Mac => {
            if !st.ac_cache(cx)? || st.an == 0 {
                v.nvalues = 0;
                return Ok(());
            }
            let mut min = i32::MAX;
            for &a in &st.ac {
                if a != 0 && a < min {
                    min = a;
                }
            }
            v.nvalues = 1;
            v.values[0] = if min == st.an { 0.0 } else { min as f64 };
        }
        Setter::Maf => {
            if !st.ac_cache(cx)? || st.an == 0 {
                v.nvalues = 0;
                return Ok(());
            }
            let mut min = f64::INFINITY;
            for &a in &st.af {
                if a != 0.0 && a < min {
                    min = a;
                }
            }
            v.nvalues = 1;
            v.values[0] = if min == 1.0 { 0.0 } else { min };
        }
    }
    Ok(())
}

/// `bcf_get_info_value` into filter.c's `int64_t` (Integer tags) or
/// `double` (Float tags): a float stored in the int64, or an int in the
/// double, keeps its bits.
fn info_value(cx: &Ctx, id: i32, ivec: i32, float: bool) -> Result<Option<f64>> {
    enum Raw {
        I(i64),
        D(f64),
        Unset,
    }
    let Some(x) = cx.info(id) else { return Ok(None) };
    let (ty, len, d) = (x.type_code(), x.len(), x.as_bytes());
    let raw = if len == 1 {
        match ty {
            BT_FLOAT => Raw::D(f2d(le32(d, 0))),
            BT_INT8 | BT_INT16 | BT_INT32 => Raw::I(v1i(&x)),
            _ => Raw::Unset,
        }
    } else {
        let ivec = ivec.max(0) as usize;
        if ivec >= len {
            return Ok(None);
        }
        match ty {
            BT_INT8 | BT_INT16 | BT_INT32 => {
                let (miss, end) = match ty {
                    BT_INT8 => (INT8_MISSING as i32, INT8_END as i32),
                    BT_INT16 => (INT16_MISSING as i32, INT16_END as i32),
                    _ => (INT32_MISSING, INT32_END),
                };
                if (0..ivec).any(|j| x.raw_int(j) == Some(end)) {
                    return Ok(None);
                }
                let val = x.raw_int(ivec).expect("in range");
                if val == miss {
                    return Ok(None);
                }
                Raw::I(val as i64)
            }
            BT_FLOAT => {
                if (0..ivec).any(|j| le32(d, j) == FLOAT_END) {
                    return Ok(None);
                }
                let b = le32(d, ivec);
                if b == FLOAT_MISSING {
                    return Ok(None);
                }
                Raw::D(f2d(b))
            }
            _ => bail!("todo: type {ty}"),
        }
    };
    Ok(Some(match (raw, float) {
        (Raw::I(i), false) => i as f64,
        (Raw::D(v), false) => v.to_bits() as i64 as f64,
        (Raw::I(i), true) => f64::from_bits(i as u64),
        (Raw::D(v), true) => v,
        (Raw::Unset, false) => 0.0,
        (Raw::Unset, true) => bail!(
            "INFO tag {} at {} holds values of another type than its header says (bcftools 1.25 reads undefined memory)",
            id,
            cx.at()
        ),
    }))
}

/// filters_set_format_string.
fn set_format_string(p: &Prog, cx: &Ctx, st: &mut State, t: &Tok, v: &mut Val) -> Result<()> {
    let rec = cx.rec;
    let ns = t.nsamples;
    if rec.n_sample() != ns {
        bail!(
            "Incorrect number of FORMAT fields at {} .. {}, {} vs {}",
            cx.at(),
            String::from_utf8_lossy(t.tag.as_deref().unwrap_or(b"")),
            rec.n_sample(),
            ns
        );
    }
    v.nvalues = 0;
    v.l = 0;
    let Some(f) = cx.format(t.hdr_id) else { return Ok(()) };
    let nstr = f.n * p.names.len();
    let data = f.values().as_bytes();
    if nstr > data.len() {
        bail!("the record at {} has fewer samples than the header", cx.at());
    }
    if t.idx == -3 && !st.gt_cache(p, cx)? {
        return Ok(());
    }
    let mut s = std::mem::take(&mut v.s);
    s.clear();
    s.extend_from_slice(&data[..nstr]);
    s.push(0);
    let n1 = nstr.checked_div(ns).unwrap_or(0);
    let empty: &[u8] = &[];
    let us = t.usmpl.as_deref().unwrap_or(empty);
    let nidxs = t.idxs.len();
    for i in 0..ns {
        if us.get(i).is_none_or(|&u| u == 0) {
            continue;
        }
        let src = i * n1;
        let mut dst = src;
        let mut ibeg = 0usize;
        let mut idx = 0usize;
        while ibeg < n1 {
            let mut iend = ibeg;
            while iend < n1 && s[src + iend] != 0 && s[src + iend] != b',' {
                iend += 1;
            }
            let keep = if t.idx >= 0 {
                t.idx as usize == idx
            } else if t.idx == -3 {
                st.gt_mask.get(i).copied().unwrap_or(0) & (1u64 << (idx & 63)) != 0
            } else if idx < nidxs {
                t.idxs[idx] != 0
            } else {
                t.idxs.last().copied().unwrap_or(-1) < 0
            };
            if keep {
                let len = iend - ibeg + 1;
                if ibeg != 0 {
                    s.copy_within(src + ibeg..src + ibeg + len, dst);
                }
                dst += len;
                if t.idx >= 0 {
                    break;
                }
            }
            if s[src + iend] == 0 {
                break;
            }
            ibeg = iend + 1;
            idx += 1;
        }
        if dst == src {
            s[dst] = b'.';
            dst += 2;
        }
        if dst - src < n1 {
            let k = n1 - (dst - src);
            s[dst - 1..dst - 1 + k].fill(0);
        }
    }
    v.s = s;
    v.nvalues = nstr;
    v.l = nstr;
    v.nval1 = n1;
    Ok(())
}

/// The values a site-wide function reads from `v`: the used samples'
/// values if it is per-sample, else all of them.
fn each_value(v: &Val, t: &Tok, mut f: impl FnMut(f64)) {
    if t.nsamples > 0 {
        let empty: &[u8] = &[];
        let us = t.usmpl.as_deref().unwrap_or(empty);
        for i in 0..t.nsamples {
            if us.get(i).is_none_or(|&u| u == 0) {
                continue;
            }
            for j in 0..v.nval1 {
                f(v.at(i * v.nval1 + j));
            }
        }
    } else {
        for k in 0..v.nvalues {
            f(v.values[k]);
        }
    }
}

/// A function token: returns how many stack entries it took.
fn func(p: &Prog, cx: &Ctx, st: &mut State, i: usize, f: Func) -> Result<usize> {
    let toks = p.toks;
    let t = &toks[i];
    let nstack = st.stack.len();
    let nargs = match f {
        Func::Or | Func::And => 2,
        Func::Binom => {
            if t.nargs != 1 && t.nargs != 2 {
                bail!("Error: binom() takes one or two arguments");
            }
            t.nargs
        }
        Func::Fisher => {
            if t.nargs == 0 {
                bail!("Error: fisher() needs one or two arguments (bcftools 1.25 crashes without)");
            }
            t.nargs
        }
        _ => 1,
    };
    if nstack < nargs {
        match f {
            Func::NPass(_) => bail!("Error parsing the expression"),
            _ => bail!("Error occurred while processing the filter \"{}\"", p.text),
        }
    }
    let mut r = std::mem::take(&mut st.vals[i]);
    let res = func_on(p, cx, st, t, &mut r, f, nargs);
    st.vals[i] = r;
    res?;
    Ok(nargs)
}

fn func_on(p: &Prog, cx: &Ctx, st: &mut State, t: &Tok, r: &mut Val, f: Func, nargs: usize) -> Result<()> {
    let toks = p.toks;
    let nstack = st.stack.len();
    let ia = st.stack[nstack - nargs];
    let empty: &[u8] = &[];
    let ru = t.usmpl.as_deref().unwrap_or(empty);
    let rused = |i: usize| ru.get(i).is_some_and(|&u| u != 0);
    let numeric = |ta: &Tok| -> Result<()> {
        if ta.is_str_eval() {
            bail!("{}() of a string is not supported (bcftools 1.25 computes it from undefined memory)", f.name());
        }
        Ok(())
    };
    match f {
        Func::Or | Func::And => {
            let ib = st.stack[nstack - 1];
            logic(&st.vals[ia], &toks[ia], &st.vals[ib], &toks[ib], r, t, f == Func::And);
        }
        Func::NPass(n) => {
            let ta = &toks[ia];
            if ta.nsamples == 0 {
                bail!("The function {} works with FORMAT fields", f.name());
            }
            let a = &st.vals[ia];
            let us = ta.usmpl.as_deref().unwrap_or(empty);
            let (mut nsmpl, mut npass) = (0usize, 0usize);
            for k in 0..ta.nsamples {
                if us.get(k).is_none_or(|&u| u == 0) {
                    continue;
                }
                nsmpl += 1;
                if a.pass.get(k).is_some_and(|&x| x != 0) {
                    npass += 1;
                }
            }
            r.nvalues = 1;
            r.values[0] = if n {
                npass as f64
            } else if nsmpl > 0 {
                npass as f64 / nsmpl as f64
            } else {
                0.0
            };
        }
        Func::Max | Func::Min | Func::Avg | Func::Sum | Func::Median | Func::Stdev => {
            let (a, ta) = (&st.vals[ia], &toks[ia]);
            numeric(ta)?;
            site_func(f, a, ta, r, &mut st.buf);
        }
        Func::SMax | Func::SMin | Func::SAvg | Func::SSum | Func::SMedian | Func::SStdev | Func::SCount => {
            let ta = &toks[ia];
            if ta.nsamples == 0 {
                let site = match f {
                    Func::SMax => Func::Max,
                    Func::SMin => Func::Min,
                    Func::SAvg => Func::Avg,
                    Func::SSum => Func::Sum,
                    Func::SMedian => Func::Median,
                    Func::SStdev => Func::Stdev,
                    _ => Func::Count,
                };
                if site == Func::Count {
                    count(&st.vals[ia], ta, r)?;
                } else {
                    numeric(ta)?;
                    site_func(site, &st.vals[ia], ta, r, &mut st.buf);
                }
                return Ok(());
            }
            if f == Func::SCount && ta.is_str_eval() {
                bail!("todo: Type=String for COUNT on FORMAT fields?");
            }
            numeric(ta)?;
            let a = &st.vals[ia];
            let ns = ta.nsamples;
            r.nvalues = ns;
            r.nval1 = 1;
            r.fill(ns);
            let mut vals: Vec<f64> = Vec::new();
            let mut tmp = Vec::new();
            for k in 0..ns {
                if !rused(k) {
                    continue;
                }
                vals.clear();
                for j in 0..a.nval1 {
                    let x = a.at(k * a.nval1 + j);
                    if !mv(x) {
                        vals.push(x);
                    }
                }
                let n = vals.len();
                r.values[k] = match f {
                    Func::SCount => n as f64,
                    _ if n == 0 => MISSING,
                    Func::SMax => vals.iter().fold(f64::NEG_INFINITY, |m, &x| if m < x { x } else { m }),
                    Func::SMin => vals.iter().fold(f64::INFINITY, |m, &x| if m > x { x } else { m }),
                    Func::SSum => vals.iter().fold(0.0, |s, &x| cnum::add(s, x)),
                    Func::SAvg => cnum::div(vals.iter().fold(0.0, |s, &x| cnum::add(s, x)), n as f64),
                    Func::SMedian if n == 1 => vals[0],
                    Func::SMedian => median(&mut vals, &mut tmp),
                    Func::SStdev if n == 1 => 0.0,
                    _ => stdev(&vals),
                };
            }
        }
        Func::Abs | Func::Phred => {
            let (a, ta) = (&st.vals[ia], &toks[ia]);
            if ta.is_str_eval() {
                bail!("{}() can be applied only on numeric values", f.name());
            }
            let phred = f == Func::Phred;
            if phred {
                let n = ta.nsamples.min(r.pass.len()).min(a.pass.len());
                r.pass[..n].copy_from_slice(&a.pass[..n]);
            }
            r.nval1 = a.nval1;
            r.nvalues = a.nvalues;
            if a.nvalues == 0 {
                return Ok(());
            }
            r.grow(r.nvalues);
            let g = |x: f64| if phred { cnum::mul(-4.34294481903, cnum::ln(x)) } else { x.abs() };
            if let Some(us) = &ta.usmpl {
                let mut k = 0;
                for s in 0..ta.nsamples {
                    if us.get(s).is_none_or(|&u| u == 0) {
                        k += a.nval1;
                        continue;
                    }
                    for _ in 0..a.nval1 {
                        let x = a.at(k);
                        if k < r.values.len() {
                            r.values[k] = if mv(x) { MISSING } else { g(x) };
                        }
                        k += 1;
                    }
                }
            } else {
                for k in 0..a.nvalues {
                    let x = a.values[k];
                    if phred {
                        r.values[k] = if mv(x) { MISSING } else { g(x) };
                    } else if is_missing(x) {
                        r.values[k] = MISSING;
                    } else if !is_vend(x) {
                        r.values[k] = g(x);
                    }
                }
            }
        }
        Func::Count => count(&st.vals[ia], &toks[ia], r)?,
        Func::Strlen => {
            let a = &st.vals[ia];
            r.nvalues = 0;
            r.l = 0;
            if a.l == 0 {
                return Ok(());
            }
            let s = a.cstr();
            if toks[ia].idx == -2 {
                let lens: Vec<f64> = s.split(|&c| c == b',').map(|x| x.len() as f64).collect();
                // a final comma ends the list without an empty field
                let n = if s.last() == Some(&b',') { lens.len() - 1 } else { lens.len() };
                r.fill(n);
                r.values[..n].copy_from_slice(&lens[..n]);
                r.nvalues = n;
            } else {
                r.values[0] = if s == b"." { 0.0 } else { s.len() as f64 };
                r.nvalues = 1;
            }
        }
        Func::Fisher => fisher(p, cx, st, t, r, nargs)?,
        Func::Binom => binom(p, cx, st, t, r, nargs)?,
    }
    Ok(())
}

/// func_max, func_min, func_avg, func_sum, func_median, func_stddev.
fn site_func(f: Func, a: &Val, ta: &Tok, r: &mut Val, _buf: &mut Vec<u8>) {
    r.nvalues = 0;
    if a.nvalues == 0 {
        return;
    }
    let mut vals = Vec::new();
    each_value(a, ta, |x| {
        if !mv(x) {
            vals.push(x);
        }
    });
    let n = vals.len();
    if n == 0 {
        return;
    }
    r.values[0] = match f {
        Func::Max => vals.iter().fold(f64::NEG_INFINITY, |m, &x| if m < x { x } else { m }),
        Func::Min => vals.iter().fold(f64::INFINITY, |m, &x| if m > x { x } else { m }),
        Func::Sum => vals.iter().fold(0.0, |s, &x| cnum::add(s, x)),
        Func::Avg => cnum::div(vals.iter().fold(0.0, |s, &x| cnum::add(s, x)), n as f64),
        Func::Median if n == 1 => vals[0],
        Func::Median => median(&mut vals, &mut Vec::new()),
        _ if n == 1 => 0.0,
        _ => stdev(&vals),
    };
    r.nvalues = 1;
}

/// func_count.
fn count(a: &Val, ta: &Tok, r: &mut Val) -> Result<()> {
    let cnt = if ta.tag.is_some() && ta.nsamples > 0 {
        if ta.is_str_eval() {
            bail!("todo: Type=String for COUNT on FORMAT fields?");
        }
        let mut c = 0usize;
        each_value(a, ta, |x| c += !mv(x) as usize);
        c
    } else if ta.nsamples > 0 {
        a.pass[..ta.nsamples.min(a.pass.len())].iter().filter(|&&x| x != 0).count()
    } else if ta.is_str_eval() {
        (a.l > 0) as usize + a.s[..a.l.min(a.s.len())].iter().filter(|&&c| c == b',').count()
    } else {
        a.nvalues
    };
    r.nvalues = 1;
    r.values[0] = cnt as f64;
    Ok(())
}

/// vector_logic_and (`&&`, `&`) and vector_logic_or (`||`, `|`).
fn logic(a: &Val, ta: &Tok, b: &Val, tb: &Tok, r: &mut Val, tr: &Tok, and: bool) {
    let empty: &[u8] = &[];
    let ru = tr.usmpl.as_deref().unwrap_or(empty);
    let used = |i: usize| ru.get(i).is_some_and(|&u| u != 0);
    let n = tr.nsamples.min(r.pass.len());
    let copy = |r: &mut Val, t: &Val| {
        for k in 0..n {
            if used(k) {
                r.pass[k] = t.pass[k];
            }
        }
    };
    if !and {
        if !a.pass_site && !b.pass_site {
            return;
        }
        r.pass_site = true;
        if ta.nsamples == 0 && tb.nsamples == 0 {
            return;
        }
        if tr.t == TOK_OR_VEC {
            if (ta.nsamples == 0 && !a.pass_site) || (tb.nsamples == 0 && !b.pass_site) {
                copy(r, if ta.nsamples > 0 { a } else { b });
            } else {
                for k in 0..n {
                    if used(k) {
                        r.pass[k] = 1;
                    }
                }
            }
            return;
        }
        if ta.nsamples == 0 || tb.nsamples == 0 {
            copy(r, if ta.nsamples > 0 { a } else { b });
            return;
        }
        for k in 0..n {
            if used(k) {
                r.pass[k] = a.pass[k] | b.pass[k];
            }
        }
        return;
    }
    if !a.pass_site || !b.pass_site {
        return;
    }
    if ta.nsamples == 0 && tb.nsamples == 0 {
        r.pass_site = true;
        return;
    }
    if ta.nsamples == 0 || tb.nsamples == 0 {
        copy(r, if ta.nsamples > 0 { a } else { b });
        r.pass_site = true;
        return;
    }
    if tr.t == TOK_AND_VEC {
        for k in 0..n {
            if used(k) {
                r.pass[k] = a.pass[k] | b.pass[k];
            }
        }
        r.pass_site = true;
    } else {
        for k in 0..n {
            if used(k) {
                r.pass[k] = a.pass[k] & b.pass[k];
                if r.pass[k] != 0 {
                    r.pass_site = true;
                }
            }
        }
    }
}

/// A sample's first two alleles, if both are called.
type GtPair = Option<(usize, usize)>;

/// The two alleles of each sample's GT, for fisher() and binom() of
/// Number=R tags: None for a sample without two called alleles; or no
/// genotypes at all.
fn gt_pairs(p: &Prog, cx: &Ctx, st: &mut State) -> Result<Option<Vec<GtPair>>> {
    let Some(f) = cx.genotypes() else { return Ok(None) };
    let mut buf = std::mem::take(&mut st.tmpi);
    let r = format_values(&f, p.names.len(), &mut buf, cx);
    st.tmpi = buf;
    let ngt = r?;
    let ns = cx.rec.n_sample();
    let ploidy = ngt.checked_div(ns).unwrap_or(0);
    if ngt == 0 || ploidy < 2 {
        return Ok(None);
    }
    let na = cx.rec.n_allele();
    let mut out = Vec::with_capacity(ns);
    for i in 0..ns {
        let (x, y) = (st.tmpi[i * ploidy], st.tmpi[i * ploidy + 1]);
        if gt_missing(x) || gt_missing(y) || y == INT32_END {
            out.push(None);
            continue;
        }
        let (a1, a2) = ((x >> 1) - 1, (y >> 1) - 1);
        if a1 < 0 || a2 < 0 || a1 as usize >= na || a2 as usize >= na {
            out.push(Some((usize::MAX, i)));
            continue;
        }
        out.push(Some((a1 as usize, a2 as usize)));
    }
    Ok(Some(out))
}

fn bad_allele(p: &Prog, cx: &Ctx, i: usize) -> anyhow::Error {
    anyhow::anyhow!(
        "Incorrect allele index at {}, sample {}",
        cx.at(),
        String::from_utf8_lossy(p.names.get(i).map_or(&b"?"[..], |n| &n[..]))
    )
}

/// func_fisher.
fn fisher(p: &Prog, cx: &Ctx, st: &mut State, t: &Tok, r: &mut Val, nargs: usize) -> Result<()> {
    let toks = p.toks;
    let nstack = st.stack.len();
    let istack = nstack - nargs;
    let ia = st.stack[istack];
    let ib = (istack + 2 == nstack).then(|| st.stack[istack + 1]);
    for k in istack..nstack {
        if toks[st.stack[k]].is_str_eval() {
            bail!("FISHER() of a string is not supported (bcftools 1.25 computes it from undefined memory)");
        }
    }
    let test = |n: [f64; 4]| -> f64 {
        if n.iter().any(|&x| mv(x)) {
            MISSING
        } else {
            cnum::fisher_two(c_int(n[0]), c_int(n[1]), c_int(n[2]), c_int(n[3]))
        }
    };
    let ta = &toks[ia];
    if ta.nsamples == 0 {
        r.nvalues = 1;
        let a = &st.vals[ia];
        let n = if nargs == 1 {
            (a.nvalues == 4).then(|| [a.values[0], a.values[1], a.values[2], a.values[3]])
        } else if let Some(ib) = ib {
            let b = &st.vals[ib];
            (a.nvalues >= 2 && b.nvalues >= 2).then(|| [a.values[0], b.values[0], a.values[1], b.values[1]])
        } else {
            None
        };
        r.values[0] = n.map_or(MISSING, test);
        return Ok(());
    }
    let ns = ta.nsamples;
    r.nval1 = 1;
    r.nvalues = ns;
    r.fill(ns);
    let empty: &[u8] = &[];
    let ru = t.usmpl.as_deref().unwrap_or(empty);
    let used = |i: usize| ru.get(i).is_some_and(|&u| u != 0);
    // an absent tag gives missing values (bcftools reads an earlier
    // record's)
    if st.vals[ia].nvalues == 0 || ib.is_some_and(|ib| st.vals[ib].nvalues == 0) {
        return Ok(());
    }
    let a = &st.vals[ia];
    if nargs == 1 && a.nval1 == 4 {
        for k in 0..ns {
            if used(k) {
                let o = 4 * k;
                r.values[k] = test([a.at(o), a.at(o + 1), a.at(o + 2), a.at(o + 3)]);
            }
        }
        return Ok(());
    }
    let Some(ib) = ib else { return Ok(()) };
    let tb = &toks[ib];
    if ta.vl_len != VL_R || tb.vl_len != VL_R {
        return Ok(());
    }
    if ta.nuidxs + tb.nuidxs == 4 {
        let b = &st.vals[ib];
        for k in 0..ns {
            if used(k) {
                let (oa, ob) = (a.nval1 * k, b.nval1 * k);
                r.values[k] = test([a.at(oa), a.at(oa + 1), b.at(ob), b.at(ob + 1)]);
            }
        }
        return Ok(());
    }
    let Some(pairs) = gt_pairs(p, cx, st)? else {
        return Ok(());
    };
    let (a, b) = (&st.vals[ia], &st.vals[ib]);
    for k in 0..ns {
        if !used(k) {
            continue;
        }
        let Some((x, y)) = pairs.get(k).copied().flatten() else { continue };
        if x == usize::MAX {
            return Err(bad_allele(p, cx, k));
        }
        let (oa, ob) = (a.nval1 * k, b.nval1 * k);
        r.values[k] = test([a.at(oa + x), a.at(oa + y), b.at(ob + x), b.at(ob + y)]);
    }
    Ok(())
}

/// func_binom.
fn binom(p: &Prog, cx: &Ctx, st: &mut State, t: &Tok, r: &mut Val, nargs: usize) -> Result<()> {
    let toks = p.toks;
    let nstack = st.stack.len();
    let istack = nstack - nargs;
    let ia = st.stack[istack];
    let ib = (nargs == 2).then(|| st.stack[istack + 1]);
    for k in istack..nstack {
        if toks[st.stack[k]].is_str_eval() {
            bail!("BINOM() of a string is not supported (bcftools 1.25 computes it from undefined memory)");
        }
    }
    let calc = |x: f64, y: f64| -> f64 {
        if mv(x) || mv(y) {
            return MISSING;
        }
        let v = crate::query::eval::binom_two_sided(c_int(x), c_int(y), 0.5);
        if v < 0.0 { MISSING } else { v }
    };
    let ta = &toks[ia];
    if ta.nsamples == 0 {
        r.nvalues = 1;
        let a = &st.vals[ia];
        let pr = match ib {
            None => (a.nvalues == 2).then(|| (a.values[0], a.values[1])),
            Some(ib) => {
                let b = &st.vals[ib];
                (a.nvalues == 1 && b.nvalues == 1).then(|| (a.values[0], b.values[0]))
            }
        };
        r.values[0] = pr.map_or(MISSING, |(x, y)| calc(x, y));
        return Ok(());
    }
    let ns = ta.nsamples;
    r.nval1 = 1;
    r.nvalues = ns;
    r.fill(ns);
    let empty: &[u8] = &[];
    let ru = t.usmpl.as_deref().unwrap_or(empty);
    let used = |i: usize| ru.get(i).is_some_and(|&u| u != 0);
    if st.vals[ia].nvalues == 0 || ib.is_some_and(|ib| st.vals[ib].nvalues == 0) {
        return Ok(());
    }
    match ib {
        None => {
            let Some(pairs) = gt_pairs(p, cx, st)? else {
                return Ok(());
            };
            let a = &st.vals[ia];
            for k in 0..ns {
                if !used(k) {
                    continue;
                }
                let Some((x, y)) = pairs.get(k).copied().flatten() else { continue };
                if x == usize::MAX {
                    return Err(bad_allele(p, cx, k));
                }
                // filter.c reads vals[idx] past the sample's own values when
                // the field has fewer values than the GT's allele: the next
                // sample's (copied), and past the last sample's, memory it
                // has not set for this record
                let o = a.nval1 * k;
                if o + x.max(y) >= a.nvalues {
                    bail!(
                        "binom(): sample {}'s genotype names allele {}, beyond the values of {} \
                         (bcftools 1.25 reads memory it has not set for this record)",
                        String::from_utf8_lossy(&p.names[k]),
                        x.max(y),
                        toks[ia].tag.as_deref().map(String::from_utf8_lossy).unwrap_or_default()
                    );
                }
                r.values[k] = calc(a.at(o + x), a.at(o + y));
            }
        }
        Some(ib) => {
            let (a, b) = (&st.vals[ia], &st.vals[ib]);
            if a.nval1 != 1 || b.nval1 != 1 {
                bail!("Expected one value per binom() argument, found {} and {} at {}", a.nval1, b.nval1, cx.at());
            }
            for k in 0..ns {
                if used(k) {
                    r.values[k] = calc(a.at(k), b.at(k));
                }
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn median_sorts_as_glibc() {
        let mut v = vec![3.0, -0.0, 0.0, 1.0];
        let m = median(&mut v, &mut Vec::new());
        assert_eq!(m, 0.5);
        assert!(v[0].is_sign_negative() && !v[1].is_sign_negative());
        let mut v = vec![2.0, 1.0, 3.0];
        assert_eq!(median(&mut v, &mut Vec::new()), 2.0);
    }

    #[test]
    fn new_nans_carry_the_sign_bit() {
        // inf - inf: x86 makes -nan, and so does stdev of [inf, inf]
        let s = stdev(&[f64::INFINITY, f64::INFINITY]);
        assert!(s.is_nan() && s.is_sign_negative());
        let m = median(&mut [f64::INFINITY, f64::NEG_INFINITY], &mut Vec::new());
        assert!(m.is_nan() && m.is_sign_negative());
        // a NaN operand passes through with its own sign
        assert!(!cnum::add(f64::NAN, 1.0).is_sign_negative());
    }

    #[test]
    fn floats_widen_as_c() {
        assert_eq!(f2d(1.5f32.to_bits()), 1.5);
        assert_eq!(f2d(0x7f80_0003).to_bits(), 0x7ff8_0000_6000_0000);
        assert_eq!(f2d(0xff80_0001).to_bits(), 0xfff8_0000_2000_0000);
    }

    #[test]
    fn strings_compare_as_filter_c() {
        let ml = [true, false, true];
        assert!(match_vector_strings(b"A,B", 3, b"X,B", 3, TOK_EQ, ml));
        assert!(!match_vector_strings(b"A,B", 3, b"X,Y", 3, TOK_EQ, ml));
        assert!(match_vector_strings(b".", 1, b".", 1, TOK_EQ, ml));
        assert!(has_missing_string(b"a,.,b\0"));
        assert!(!has_missing_string(b"a,..\0"));
        let h: std::collections::HashSet<Vec<u8>> = [b",b".to_vec(), b"a".to_vec()].into_iter().collect();
        assert!(any_listed(b"x,,b", &h));
        assert!(!any_listed(b"x,b", &[b",b".to_vec()].into_iter().collect()));
    }
}
