//! Each record's text: the ops of a compiled format, as bcftools 1.25's
//! convert.c handlers print them.

use super::{Op, Query, QueryState};
use crate::bcf::{BcfHeader, BcfRecord, format_record};
use crate::header::Type;
use crate::norm::{ORIG_VAR_TYPES, VCF_MNP, VCF_SNP, variant_type};
use crate::num::{kputd, put_float, put_int};
use crate::reader::{Field, GT_END, RecordView, Sample};
use anyhow::{Result, anyhow, bail};

/// htslib's int8 vector end, as GT values are compared in convert.c.
const END8: i32 = -127;
/// htslib's int32 vector end and missing value.
const END32: i32 = i32::MIN + 1;
const MISSING32: i32 = i32::MIN;
/// htslib's float missing value and vector end (NaN payloads).
const FMISSING: u32 = 0x7F80_0001;
const FEND: u32 = 0x7F80_0002;

/// Up to the first NUL (htslib's strings end there).
fn cstr(s: &[u8]) -> &[u8] {
    match memchr::memchr(0, s) {
        Some(i) => &s[..i],
        None => s,
    }
}

/// `_copy_field`: element `idx` of a comma-separated string, `.` if it is
/// empty or past the end.
fn copy_field(s: &[u8], idx: i32, out: &mut Vec<u8>) {
    match s.split(|&c| c == b',').nth(idx as usize) {
        Some(f) if !f.is_empty() => out.extend_from_slice(f),
        _ => out.push(b'.'),
    }
}

/// A sample's GT values, without the padding after a short sample.
fn gt_values(g: &[i32]) -> &[i32] {
    let n = g.iter().position(|&x| x == GT_END).unwrap_or(g.len());
    &g[..n]
}

/// The phasing prefix VCF 4.4 writes before a GT (`bcf_format_gt_v2`), as
/// `Gt::write_vcf` adds it.
fn gt_prefix(v: &[i32]) -> Option<u8> {
    let val0 = v.first().copied().unwrap_or(0);
    let ploidy = v.len();
    let any_unphased = v.iter().skip(1).any(|&x| x & 1 == 0);
    if val0 & 1 == 1 {
        ((ploidy > 1 && any_unphased) || (ploidy <= 1 && val0 >> 1 == 0)).then_some(b'|')
    } else {
        ((ploidy <= 1 && val0 != 0) || (ploidy > 1 && !any_unphased)).then_some(b'/')
    }
}

/// `bcf_acgt2int`.
fn acgt(c: u8) -> i32 {
    let c = if c > 96 && c < 128 { c - 32 } else { c };
    match c {
        b'A' => 0,
        b'C' => 1,
        b'G' => 2,
        b'T' => 3,
        _ => -1,
    }
}

/// C's `printf("%f")`.
fn put_f6(out: &mut Vec<u8>, x: f64) {
    if x.is_nan() {
        out.extend_from_slice(if x.is_sign_negative() { b"-nan" } else { b"nan" });
    } else if x.is_infinite() {
        out.extend_from_slice(if x < 0.0 { b"-inf" } else { b"inf" });
    } else {
        out.extend_from_slice(format!("{x:.6}").as_bytes());
    }
}

/// `a / b` as x86 computes it. An invalid division (inf/inf, 0/0) makes a
/// new NaN: x86 sets its sign bit, so bcftools there prints `-nan`, but ARM
/// (Apple silicon, aarch64 Linux) leaves it clear and prints `nan`. mmvt
/// takes x86's, the platform its outputs are checked on, so that its output
/// does not depend on the CPU. A NaN operand passes through as it is on both.
fn div_x86(a: f64, b: f64) -> f64 {
    let r = a / b;
    if r.is_nan() && !a.is_nan() && !b.is_nan() { -f64::NAN } else { r }
}

/// Integers as `bcf_fmt_array` prints them (`.` for missing), or element
/// `sub` (`.` if missing or past the end).
fn put_ints(out: &mut Vec<u8>, v: &[Option<i32>], sub: i32) {
    if sub >= 0 {
        match v.get(sub as usize) {
            Some(Some(x)) => put_int(out, *x),
            _ => out.push(b'.'),
        }
        return;
    }
    if v.is_empty() {
        out.push(b'.');
    }
    for (i, x) in v.iter().enumerate() {
        if i > 0 {
            out.push(b',');
        }
        match x {
            Some(x) => put_int(out, *x),
            None => out.push(b'.'),
        }
    }
}

fn put_floats(out: &mut Vec<u8>, v: &[Option<f32>], sub: i32) {
    if sub >= 0 {
        match v.get(sub as usize) {
            Some(Some(x)) => put_float(out, *x),
            _ => out.push(b'.'),
        }
        return;
    }
    if v.is_empty() {
        out.push(b'.');
    }
    for (i, x) in v.iter().enumerate() {
        if i > 0 {
            out.push(b',');
        }
        match x {
            Some(x) => put_float(out, *x),
            None => out.push(b'.'),
        }
    }
}

/// Whether htslib writes the integer text `s` back as it is: `0`, or at
/// most nine digits not starting with 0 after an optional `-` (in range,
/// so never a missing or vector-end value).
fn canonical_int(s: &[u8]) -> bool {
    let d = s.strip_prefix(b"-").unwrap_or(s);
    match d {
        [b'0'] => s.len() == 1,
        [b'1'..=b'9', rest @ ..] => rest.len() <= 8 && rest.iter().all(u8::is_ascii_digit),
        _ => false,
    }
}

/// Whether htslib writes the float text `s` back as it is (read into an
/// f32, written by kputd): an optional `-`, no exponent, no leading zero,
/// no trailing zero after the point, at most 6 significant digits, and 0
/// or from 0.0001 to 999999. (Checked against kputd for every such text:
/// `canonical_floats_print_as_they_read`.)
fn canonical_float(s: &[u8]) -> bool {
    let d = s.strip_prefix(b"-").unwrap_or(s);
    let (int, frac) = match memchr::memchr(b'.', d) {
        Some(i) => (&d[..i], &d[i + 1..]),
        None => (d, &b""[..]),
    };
    let point = int.len() < d.len();
    if int.is_empty() || !int.iter().all(u8::is_ascii_digit) || (int.len() > 1 && int[0] == b'0') {
        return false;
    }
    if point && (frac.is_empty() || !frac.iter().all(u8::is_ascii_digit) || frac.ends_with(b"0")) {
        return false;
    }
    if int == b"0" {
        let lead = frac.iter().take_while(|&&c| c == b'0').count();
        lead <= 3 && frac.len() - lead <= 6
    } else {
        int.len() + frac.len() <= 6
    }
}

/// Whether `s` is a list of values that are `.` or pass `ok`.
fn canonical_list(s: &[u8], ok: fn(&[u8]) -> bool) -> bool {
    !s.is_empty() && s.split(|&c| c == b',').all(|v| v == b"." || ok(v))
}

/// htslib's `kf_lgamma`.
fn kf_lgamma(z: f64) -> f64 {
    let mut x = 0.0;
    x += 0.1659470187408462e-06 / (z + 7.0);
    x += 0.9934937113930748e-05 / (z + 6.0);
    x -= 0.1385710331296526 / (z + 5.0);
    x += 12.50734324009056 / (z + 4.0);
    x -= 176.6150291498386 / (z + 3.0);
    x += 771.3234287757674 / (z + 2.0);
    x -= 1259.139216722289 / (z + 1.0);
    x += 676.5203681218835 / z;
    x += 0.9999999999995183;
    #[allow(clippy::excessive_precision)] // htslib's constant, as written there
    let c = 5.58106146679532777;
    x.ln() - c - z + (z - 0.5) * (z + 6.5).ln()
}

/// htslib's `kf_betai_aux` (modified Lentz).
fn kf_betai_aux(a: f64, b: f64, x: f64) -> f64 {
    const TINY: f64 = 1e-290;
    const EPS: f64 = 1e-14;
    if x == 0.0 {
        return 0.0;
    }
    if x == 1.0 {
        return 1.0;
    }
    let (mut f, mut c, mut d) = (1.0f64, 1.0f64, 0.0f64);
    for j in 1..200 {
        let m = (j >> 1) as f64;
        let mi = j >> 1;
        let aa = if j & 1 == 1 {
            -(a + m) * (a + b + m) * x / ((a + (2 * mi) as f64) * (a + (2 * mi) as f64 + 1.0))
        } else {
            m * (b - m) * x / ((a + (2 * mi) as f64 - 1.0) * (a + (2 * mi) as f64))
        };
        d = 1.0 + aa * d;
        if d < TINY {
            d = TINY;
        }
        c = 1.0 + aa / c;
        if c < TINY {
            c = TINY;
        }
        d = 1.0 / d;
        let dd = c * d;
        f *= dd;
        if (dd - 1.0).abs() < EPS {
            break;
        }
    }
    (kf_lgamma(a + b) - kf_lgamma(a) - kf_lgamma(b) + a * x.ln() + b * (1.0 - x).ln()).exp() / a / f
}

fn kf_betai(a: f64, b: f64, x: f64) -> f64 {
    if x < (a + 1.0) / (a + b + 2.0) { kf_betai_aux(a, b, x) } else { 1.0 - kf_betai_aux(b, a, 1.0 - x) }
}

/// bcftools' `calc_binom_two_sided`.
pub(crate) fn binom_two_sided(na: i32, nb: i32, p: f64) -> f64 {
    if na == 0 && nb == 0 {
        return -1.0;
    }
    if na == nb {
        return 1.0;
    }
    let prob = if na > nb { 2.0 * kf_betai(na as f64, nb as f64 + 1.0, p) } else { 2.0 * kf_betai(nb as f64, na as f64 + 1.0, p) };
    if prob > 1.0 { 1.0 } else { prob }
}

/// What convert.c checks of a record's GT over the kept samples: whether
/// htslib stores it as int8 (alleles up to 62; TGT, IUPACGT, PBINOM and
/// the HAP fields need that) and the largest ploidy.
#[derive(Clone, Copy)]
struct GtFacts {
    int8: bool,
    ploidy: usize,
}

impl Query {
    pub(super) fn record(&self, rec: &RecordView<'_>, st: &mut QueryState, out: &mut Vec<u8>) -> Result<()> {
        // vcfquery.c runs -i/-e before convert_line
        if let Some(fl) = &self.fl
            && !self.filter_pass(fl, rec, st)?
        {
            return Ok(());
        }
        if let Some(t) = &self.undef_info
            && !self.allow_undef
        {
            let is_fmt = std::str::from_utf8(t).is_ok_and(|n| rec.header().format_key(n).is_some());
            bail!(
                "INFO/{} is not defined in the header{}",
                String::from_utf8_lossy(t),
                if is_fmt { "; FORMAT fields go in square brackets, as \"[ %TAG]\"" } else { " (give -u to print it as '.')" }
            );
        }
        for (k, name) in self.slots.iter().enumerate() {
            st.fidx[k] = rec.format_index(name);
        }
        st.facts = None;
        st.csq = None;
        let start = out.len();
        for op in &self.ops {
            self.run(op, rec, None, start, st, out)?;
        }
        Ok(())
    }

    fn run(&self, op: &Op, rec: &RecordView<'_>, smp: Option<Cur<'_, '_>>, start: usize, st: &mut QueryState, out: &mut Vec<u8>) -> Result<()> {
        match op {
            Op::Text(t) if t.len() == 1 => out.push(t[0]),
            Op::Text(t) => out.extend_from_slice(t),
            Op::Chrom => out.extend_from_slice(rec.chrom()),
            // kputw(int): POS past 2^31 wraps, as in bcftools
            Op::Pos => put_int(out, rec.pos() as i32),
            Op::Pos0 => put_int(out, (rec.pos() as i64 - 1) as i32),
            Op::End => {
                let e = rec.pos() as i64 - 1 + self.rlen(rec, st)?;
                put_int(out, e as i32);
            }
            Op::End0 => {
                let e = rec.pos() as i64 - 2 + self.rlen(rec, st)?;
                put_int(out, e as i32);
            }
            Op::Id => out.extend_from_slice(id_of(rec)),
            Op::Ref => out.extend_from_slice(rec.ref_allele()),
            Op::Alt(sub) => {
                if rec.n_alleles() == 1 {
                    out.push(b'.');
                } else if *sub >= 0 {
                    match rec.alts().nth(*sub as usize) {
                        Some(a) => out.extend_from_slice(a),
                        None => out.push(b'.'),
                    }
                } else {
                    for (i, a) in rec.alts().enumerate() {
                        if i > 0 {
                            out.push(b',');
                        }
                        out.extend_from_slice(a);
                    }
                }
            }
            Op::FirstAlt => match rec.alts().next() {
                Some(a) if rec.n_alleles() > 1 => out.extend_from_slice(a),
                _ => out.push(b'.'),
            },
            Op::Qual if rec.bcf.is_none() && canonical_float(&rec.line[rec.f.ends[4] + 1..rec.f.ends[5]]) => {
                out.extend_from_slice(&rec.line[rec.f.ends[4] + 1..rec.f.ends[5]]);
            }
            Op::Qual => match rec.qual() {
                Some(q) => put_float(out, q),
                None => out.push(b'.'),
            },
            Op::Filter => {
                let mut any = false;
                for f in rec.filters() {
                    if any {
                        out.push(b';');
                    }
                    any = true;
                    out.extend_from_slice(f);
                }
                if !any {
                    out.push(b'.');
                }
            }
            Op::Type => {
                let t = var_types(rec);
                let mut n = 0;
                if t == 0 {
                    out.extend_from_slice(b"REF");
                    n += 1;
                }
                for (bit, name) in [(1, "SNP"), (2, "MNP"), (4, "INDEL"), (8, "OTHER"), (16, "BND"), (32, "OVERLAP")] {
                    if t & bit != 0 {
                        if n > 0 {
                            out.push(b',');
                        }
                        out.extend_from_slice(name.as_bytes());
                        n += 1;
                    }
                }
            }
            Op::IsTs => {
                let mut ts = false;
                if var_types(rec) & (VCF_SNP | VCF_MNP) != 0 {
                    let r = rec.ref_allele().first().copied().unwrap_or(0);
                    let a = rec.alts().next().and_then(|a| a.first().copied()).unwrap_or(0);
                    ts = (acgt(r) - acgt(a)).abs() == 2;
                }
                out.push(if ts { b'1' } else { b'0' });
            }
            // bcftools query has no readers to mark: nothing
            Op::Mask => {}
            Op::Line => self.put_line(rec, st, out)?,
            Op::ChromPosId => {
                let id = id_of(rec);
                if id != b"." {
                    out.extend_from_slice(id);
                } else {
                    out.extend_from_slice(rec.chrom());
                    out.push(b':');
                    put_int(out, rec.pos() as i32);
                }
            }
            Op::Rsx => {
                let id = rec.id();
                let v = strtoul(id.get(2..).unwrap_or(b"")) as u32;
                out.extend_from_slice(format!("{v:08x}").as_bytes());
            }
            Op::Vkx => {
                let cstr = |a: &[u8]| -> Vec<u8> { a[..memchr::memchr(0, a).unwrap_or(a.len())].to_vec() };
                let r = cstr(rec.ref_allele());
                let a = if rec.n_alleles() > 1 { rec.alts().next().map(cstr).unwrap_or_default() } else { Vec::new() };
                let k = super::vkx::variantkey(rec.chrom(), rec.pos() as i64 - 1, &r, &a);
                out.extend_from_slice(format!("{k:016x}").as_bytes());
            }
            Op::Info { name, sub, defined } => {
                if *defined {
                    put_info(rec, name, *sub, st, out);
                } else {
                    out.push(b'.');
                }
            }
            Op::InfoAll => put_info_all(rec, st, out),
            Op::FormatAll => self.put_format_all(rec, st, out)?,
            Op::GtToProb3 => self.gt_to_prob3(rec, st, out)?,
            Op::PlToProb3 => self.pl_to_prob3(rec, st, out)?,
            Op::GpToProb3 => self.gp_to_prob3(rec, st, out)?,
            Op::GtToHap => self.gt_to_hap(rec, false, start, st, out)?,
            Op::GtToHap2 => self.gt_to_hap(rec, true, start, st, out)?,
            Op::Block(ops) => self.block(ops, rec, start, st, out)?,
            Op::Sample => out.extend_from_slice(&self.names[smp.expect("a block").0]),
            Op::NPass(k) => self.put_npass(*k, rec, st, out)?,
            Op::Expr(k) => self.put_expr(*k, smp.map(|c| self.sub_of[c.0]), rec, st, out)?,
            Op::Tbcsq { sub } => self.put_tbcsq(rec, smp.expect("a block").0, *sub, st, out)?,
            // a VCF line without sample columns has no FORMAT fields
            _ if smp.is_some_and(|c| c.1.is_none()) => out.push(b'.'),
            Op::Gt { slot } => self.put_gt(rec, sample(smp), st.fidx[*slot], st, out)?,
            Op::Tgt { slot } => self.put_tgt(rec, sample(smp), st.fidx[*slot], false, st, out)?,
            Op::Iupac { slot } => self.put_tgt(rec, sample(smp), st.fidx[*slot], true, st, out)?,
            Op::Format { slot, sub } => match st.fidx[*slot].and_then(|i| sample(smp).field(i)) {
                Some(f) => put_format(&f, *sub, st, out)?,
                None => out.push(b'.'),
            },
            Op::Pbinom { slot, gt } => self.put_pbinom(rec, sample(smp), st.fidx[*slot], st.fidx[*gt], st, out)?,
        }
        Ok(())
    }

    /// A block op for sample `j`: the common cases here, the rest by
    /// [`Query::run`].
    #[inline(always)]
    #[allow(clippy::too_many_arguments)]
    fn run_sample(&self, op: &Op, rec: &RecordView<'_>, j: usize, smp: &Sample<'_>, start: usize, st: &mut QueryState, out: &mut Vec<u8>) -> Result<()> {
        match op {
            Op::Text(t) if t.len() == 1 => out.push(t[0]),
            Op::Text(t) => out.extend_from_slice(t),
            Op::Gt { slot } if bcf_put(BF_GT, st.fidx[*slot], j, rec, st, out) => {}
            Op::Format { slot, sub: -1 } if bcf_put(BF_NUM, st.fidx[*slot], j, rec, st, out) => {}
            Op::Gt { slot } if copy_cached(rec, smp, st.fidx[*slot], true, st, out) => {}
            Op::Format { slot, sub: -1 } if copy_cached(rec, smp, st.fidx[*slot], false, st, out) => {}
            _ => self.run(op, rec, Some((j, Some(smp))), start, st, out)?,
        }
        Ok(())
    }

    /// Whether `-i`/`-e` leaves out sample `j` at this record: then its
    /// fields print nothing, or with `-F` the block's text and the `-F`
    /// string for each field.
    fn left_out(&self, ops: &[Op], j: usize, st: &QueryState, out: &mut Vec<u8>) -> bool {
        if !self.filtered_out(j, st) {
            return false;
        }
        if let Some(pf) = &self.print_filtered {
            for op in ops {
                match op {
                    Op::Text(t) => out.extend_from_slice(t),
                    _ => out.extend_from_slice(pf),
                }
            }
        }
        true
    }

    /// A `[...]` block, for each sample printed.
    fn block(&self, ops: &[Op], rec: &RecordView<'_>, start: usize, st: &mut QueryState, out: &mut Vec<u8>) -> Result<()> {
        if self.samples.is_empty() {
            return Ok(());
        }
        // bcftools reads no sample column for a block without FORMAT
        // fields (from VCF, none at all if the format has none)
        if no_columns(rec) || !ops.iter().any(reads_sample) {
            for &j in &self.samples {
                if self.left_out(ops, j, st, out) {
                    continue;
                }
                let l0 = out.len();
                for op in ops {
                    let l = out.len();
                    self.run(op, rec, Some((j, None)), start, st, out)?;
                    if trims(op, l, out, l0) {
                        break;
                    }
                }
            }
            return Ok(());
        }
        let mut pad = Vec::new();
        let view = self.padded(rec, &mut pad)?;
        let need = ops
            .iter()
            .filter_map(|op| match op {
                Op::Gt { slot } | Op::Format { slot, .. } => st.fidx[*slot].map(|i| i + 1),
                _ => None,
            })
            .max()
            .unwrap_or(0);
        bcf_fields(rec, &mut st.bf);
        if self.in_order {
            let mut want = self.samples.iter().copied().peekable();
            for smp in view.samples()? {
                if want.peek() == Some(&smp.index()) {
                    want.next();
                    if !self.left_out(ops, smp.index(), st, out) {
                        cache_fields(rec, &smp, need, &mut st.fr);
                        let l0 = out.len();
                        for op in ops {
                            let l = out.len();
                            self.run_sample(op, rec, smp.index(), &smp, start, st, out)?;
                            if trims(op, l, out, l0) {
                                break;
                            }
                        }
                    }
                }
                if want.peek().is_none() {
                    break;
                }
            }
            return Ok(());
        }
        let all: Vec<Sample<'_>> = view.samples()?.collect();
        for &j in &self.samples {
            if self.left_out(ops, j, st, out) {
                continue;
            }
            cache_fields(rec, &all[j], need, &mut st.fr);
            let l0 = out.len();
            for op in ops {
                let l = out.len();
                self.run_sample(op, rec, j, &all[j], start, st, out)?;
                if trims(op, l, out, l0) {
                    break;
                }
            }
        }
        Ok(())
    }

    /// A sample's GT, as `bcftools view` writes it (with VCF 4.4's phasing
    /// prefix, which `bcftools query` leaves out: docs/query.md).
    fn put_gt(&self, rec: &RecordView<'_>, smp: &Sample<'_>, idx: Option<usize>, st: &mut QueryState, out: &mut Vec<u8>) -> Result<()> {
        let Some(i) = idx else {
            out.push(b'.');
            return Ok(());
        };
        if rec.bcf.is_none()
            && let Some(f) = smp.field(i)
        {
            // the common case, written as it is read
            let s = f.raw();
            if s.len() == 3 && s[0].is_ascii_digit() && s[2].is_ascii_digit() && (s[1] == b'/' || s[1] == b'|') {
                out.extend_from_slice(s);
                return Ok(());
            }
        }
        match smp.gt(&mut st.gt)? {
            Some(g) => g.write_vcf(rec.meta.v44, out),
            None => out.push(b'.'),
        }
        Ok(())
    }

    /// The GT facts convert.c checks: from a BCF, the record's GT field
    /// (-s keeps its shape); from VCF, over the kept samples, as htslib
    /// encodes only those.
    fn gt_facts(&self, rec: &RecordView<'_>, st: &mut QueryState) -> Result<GtFacts> {
        if let Some((int8, ploidy)) = st.facts {
            return Ok(GtFacts { int8, ploidy });
        }
        let f = match (&rec.meta.bcf, rec.bcf) {
            (Some(b), Some(_)) => {
                let r = BcfRecord::parse(rec.line, &b.hdr)?;
                let gt = b.hdr.tag_id(b"GT");
                match r.format().find(|f| Some(f.key) == gt) {
                    // BCF_BT_INT8
                    Some(f) => GtFacts { int8: f.type_code() == 1, ploidy: f.n },
                    None => GtFacts { int8: false, ploidy: 0 },
                }
            }
            _ if no_columns(rec) => GtFacts { int8: true, ploidy: 0 },
            (bcf, _) => {
                let all = bcf.is_some();
                let gi = rec.format_index(b"GT");
                let (mut max, mut ploidy) = (0i32, 0usize);
                let mut pad = Vec::new();
                for smp in self.padded(rec, &mut pad)?.samples()? {
                    if !all && !self.keep[smp.index()] {
                        continue;
                    }
                    if let Some(g) = smp.gt(&mut st.gt)? {
                        let v = gt_values(g.raw());
                        max = max.max(v.iter().copied().max().unwrap_or(0));
                        ploidy = ploidy.max(v.len());
                    }
                    // htslib sizes a VCF GT by its separators, a leading
                    // VCF 4.4 phase too
                    if !all && let Some(f) = gi.and_then(|i| smp.field(i)) {
                        ploidy = ploidy.max(1 + f.raw().iter().filter(|&&c| c == b'/' || c == b'|').count());
                    }
                }
                GtFacts { int8: max <= 127, ploidy }
            }
        };
        st.facts = Some((f.int8, f.ploidy));
        Ok(f)
    }

    /// `%TGT` (alleles for allele numbers), or `%IUPACGT` (an IUPAC code
    /// for a diploid of single bases, else as `%TGT`).
    fn put_tgt(&self, rec: &RecordView<'_>, smp: &Sample<'_>, idx: Option<usize>, iupac: bool, st: &mut QueryState, out: &mut Vec<u8>) -> Result<()> {
        if idx.is_none() || !self.gt_facts(rec, st)?.int8 {
            out.push(b'.');
            return Ok(());
        }
        let Some(g) = smp.gt(&mut st.gt)? else {
            out.push(b'.');
            return Ok(());
        };
        let v = gt_values(g.raw());
        let alleles: Vec<&[u8]> = std::iter::once(rec.ref_allele()).chain(rec.alts()).collect();
        let n = rec.n_alleles();
        if iupac && v.len() == 2 {
            const CODES: [[u8; 4]; 4] = [*b"AMRW", *b"MCSY", *b"RSGK", *b"WYKT"];
            let base = |i: i32| -> Option<usize> {
                let a = alleles.get(usize::try_from(i).ok().filter(|&i| i < n)?)?;
                if a.len() != 1 {
                    return None;
                }
                usize::try_from(acgt(a[0])).ok().filter(|_| a[0] < 128 && b"ACGTacgt".contains(&a[0]))
            };
            if let (Some(x), Some(y)) = (base((v[0] >> 1) - 1), base((v[1] >> 1) - 1)) {
                out.push(CODES[x][y]);
                return Ok(());
            }
        }
        let start = out.len();
        for (l, &x) in v.iter().enumerate() {
            if l > 0 {
                out.push(if x & 1 == 1 { b'|' } else { b'/' });
            }
            if x >> 1 != 0 {
                let ial = ((x >> 1) - 1) as usize;
                match alleles.get(ial) {
                    Some(a) if ial < n => out.extend_from_slice(a),
                    _ => out.push(b'.'),
                }
            } else {
                out.push(b'.');
            }
        }
        if v.is_empty() {
            out.push(b'.');
        }
        if rec.meta.v44
            && let Some(c) = gt_prefix(v)
        {
            out.insert(start, c);
        }
        Ok(())
    }

    /// `%PBINOM(TAG)`: the phred-scaled two-sided binomial test of the
    /// TAG values of a diploid sample's two alleles.
    fn put_pbinom(&self, rec: &RecordView<'_>, smp: &Sample<'_>, tag: Option<usize>, gt: Option<usize>, st: &mut QueryState, out: &mut Vec<u8>) -> Result<()> {
        let (Some(ti), Some(_)) = (tag, gt) else {
            out.push(b'.');
            return Ok(());
        };
        let facts = self.gt_facts(rec, st)?;
        if !facts.int8 || facts.ploidy != 2 {
            out.push(b'.');
            return Ok(());
        }
        let Some(g) = smp.gt(&mut st.gt)? else {
            out.push(b'.');
            return Ok(());
        };
        let v: Vec<i32> = gt_values(g.raw()).to_vec();
        let Some(f) = smp.field(ti).filter(|f| f.ty() == Type::Integer) else {
            out.push(b'.');
            return Ok(());
        };
        st.ints.clear();
        for x in f.ints() {
            st.ints.push(x?);
        }
        let mut n = [0i32; 2];
        for (i, ni) in n.iter_mut().enumerate() {
            let x = v.get(i).copied().unwrap_or(END8);
            if x >> 1 == 0 || x == END8 {
                out.push(b'.');
                return Ok(());
            }
            let al = ((x >> 1) - 1) as usize;
            match st.ints.get(al) {
                Some(Some(c)) if al < rec.n_alleles() => *ni = *c,
                _ => {
                    out.push(b'.');
                    return Ok(());
                }
            }
        }
        if n[0] == n[1] {
            out.push(if n[0] == 0 { b'.' } else { b'0' });
        } else {
            let p = binom_two_sided(n[0], n[1], 0.5);
            let p = if p >= 1.0 { 0.0 } else { -4.34294481903 * p.ln() };
            kputd(out, p);
        }
        Ok(())
    }

    /// `%FORMAT`: the FORMAT column and each printed sample's fields.
    fn put_format_all(&self, rec: &RecordView<'_>, st: &mut QueryState, out: &mut Vec<u8>) -> Result<()> {
        if self.neg_none {
            // bcftools 1.25 with a negative count of samples: the keys
            // from BCF (which keeps them), none from VCF
            let keys: Vec<_> = if rec.meta.bcf.is_some() { rec.format_keys().collect() } else { Vec::new() };
            if keys.is_empty() {
                out.extend_from_slice(if rec.meta.bcf.is_some() { b"." } else { b"\t." });
            }
            for (k, key) in keys.iter().enumerate() {
                if k > 0 {
                    out.push(b':');
                }
                out.extend_from_slice(key.name);
            }
            return Ok(());
        }
        if self.samples.is_empty() {
            out.push(b'.');
            return Ok(());
        }
        if no_columns(rec) {
            // htslib: a record with no samples
            out.extend_from_slice(b"\t.");
            return Ok(());
        }
        let keys: Vec<_> = rec.format_keys().collect();
        if keys.is_empty() {
            for _ in 0..=self.kept.len() {
                out.extend_from_slice(b"\t.");
            }
            return Ok(());
        }
        for (k, key) in keys.iter().enumerate() {
            if k > 0 {
                out.push(b':');
            }
            out.extend_from_slice(key.name);
        }
        let mut pad = Vec::new();
        let all: Vec<Sample<'_>> = self.padded(rec, &mut pad)?.samples()?.collect();
        for &j in &self.samples {
            out.push(b'\t');
            let smp = &all[j];
            for (k, key) in keys.iter().enumerate() {
                if k > 0 {
                    out.push(b':');
                }
                if key.name == b"GT" {
                    self.put_gt(rec, smp, Some(key.index), st, out)?;
                    continue;
                }
                match smp.field(key.index) {
                    Some(f) => match f.ty() {
                        Type::Integer | Type::Float => put_format(&f, -1, st, out)?,
                        // as it is: an empty value prints nothing here
                        _ => out.extend_from_slice(cstr(f.str().unwrap_or(f.raw()))),
                    },
                    None => out.push(b'.'),
                }
            }
        }
        Ok(())
    }

    /// `%LINE`: the record as `bcftools view` writes it, with the samples
    /// `-s` keeps.
    fn put_line(&self, rec: &RecordView<'_>, st: &mut QueryState, out: &mut Vec<u8>) -> Result<()> {
        let start = out.len();
        if rec.meta.bcf.is_none() {
            // htslib parses only the kept samples of a VCF line, and that
            // can change what it writes (a left-out GT is `-65` only if a
            // kept sample has a GT)
            let none = self.encode(rec, st)?;
            let hdr = if none { st.hdr0.as_ref() } else { st.hdr.as_ref() }.expect("made by encode");
            let r = BcfRecord::parse(&st.bcf, hdr)?;
            format_record(&r, hdr, out)?;
            if out.last() == Some(&b'\n') {
                out.pop();
            }
            return Ok(());
        }
        out.extend_from_slice(rec.line());
        if out.len() > start && out.last() == Some(&b'\n') {
            out.pop();
        }
        // from BCF, -s keeps the samples it names; with none kept htslib
        // reads them all
        if !self.kept.is_empty() && self.kept.len() < self.n_header_samples {
            st.text.clear();
            st.text.extend_from_slice(&out[start..]);
            out.truncate(start);
            for (k, col) in st.text.split(|&c| c == b'\t').enumerate() {
                if k < 9 || self.keep.get(k - 9).copied().unwrap_or(false) {
                    if k > 0 {
                        out.push(b'\t');
                    }
                    out.extend_from_slice(col);
                }
            }
        }
        Ok(())
    }

    /// The record's BCF encoding into `st.bcf`, against the file's header
    /// with htslib's dummy lines for tags it lacks (added as met): `st.hdr`,
    /// or `st.hdr0` if it returns true. A VCF line is cut to the samples `-s` keeps first, as
    /// htslib reads it; one without sample columns is a record without
    /// samples.
    pub(super) fn encode(&self, rec: &RecordView<'_>, st: &mut QueryState) -> Result<bool> {
        let none = no_columns(rec);
        let cut = !none && rec.meta.bcf.is_none() && self.kept.len() < self.n_header_samples;
        let slot = if none { &mut st.hdr0 } else { &mut st.hdr };
        if slot.is_none() {
            *slot = Some(match &rec.meta.bcf {
                Some(b) => b.hdr.dup()?,
                None if none => BcfHeader::parse(&self.with_samples(&rec.header().to_bytes(), &[]))?,
                None if cut => BcfHeader::parse(&self.with_samples(&rec.header().to_bytes(), &self.kept))?,
                None => BcfHeader::parse(&rec.header().to_bytes())?,
            });
        }
        let hdr = slot.as_mut().expect("just made");
        let line: &[u8] = if cut {
            st.text.clear();
            let last = memchr::memchr_iter(b'\t', rec.line).count();
            for (k, col) in rec.line.split(|&c| c == b'\t').enumerate() {
                let keep = match k {
                    0..8 => true,
                    8 => !self.kept.is_empty(),
                    _ => self.keep.get(k - 9).copied().unwrap_or(false),
                };
                if keep {
                    if k > 0 {
                        st.text.push(b'\t');
                    }
                    // an empty column htslib reads as missing values, but
                    // as no column at the end of the line
                    if col.is_empty() && k > 8 && k < last {
                        st.text.push(b'.');
                    }
                    st.text.extend_from_slice(col);
                }
            }
            &st.text
        } else {
            rec.line
        };
        st.bcf.clear();
        if let Err(e) = st.enc.encode(hdr, line, &mut st.bcf) {
            if !add_dummies(hdr, line)? {
                return Err(rec.err(format_args!("{e:#}")));
            }
            st.bcf.clear();
            st.enc.encode(hdr, line, &mut st.bcf).map_err(|e| rec.err(format_args!("{e:#}")))?;
        }
        Ok(none)
    }

    /// The first eight columns of a VCF line, encoded into `st.bcf`
    /// against the header without samples (`st.hdr0`).
    pub(super) fn encode_site(&self, rec: &RecordView<'_>, st: &mut QueryState) -> Result<()> {
        if st.hdr0.is_none() {
            st.hdr0 = Some(BcfHeader::parse(&self.with_samples(&rec.header().to_bytes(), &[]))?);
        }
        let hdr = st.hdr0.as_mut().expect("just made");
        let end = memchr::memchr_iter(b'\t', rec.line).nth(7).unwrap_or(rec.line.len());
        let line = &rec.line[..end];
        st.bcf.clear();
        if let Err(e) = st.enc.encode(hdr, line, &mut st.bcf) {
            if !add_dummies(hdr, line)? {
                return Err(rec.err(format_args!("{e:#}")));
            }
            st.bcf.clear();
            st.enc.encode(hdr, line, &mut st.bcf).map_err(|e| rec.err(format_args!("{e:#}")))?;
        }
        Ok(())
    }

    /// The record to read samples from. From a VCF line htslib reads only
    /// the columns of the samples `-s` keeps, so the line may stop before
    /// columns it leaves out (or leave the last one empty): such a line is
    /// read padded with `.` columns, made in `buf`. A missing column of a
    /// kept sample is an error, as in htslib.
    fn padded<'b>(&self, rec: &RecordView<'b>, buf: &'b mut Vec<u8>) -> Result<RecordView<'b>> {
        let n = self.n_header_samples;
        if rec.meta.bcf.is_some() || self.kept.is_empty() || self.kept.len() == n || !rec.f.has_format() || rec.f.ends[8] >= rec.line.len() {
            return Ok(*rec);
        }
        let text = &rec.line[rec.f.ends[8] + 1..];
        let tabs = memchr::memchr_iter(b'\t', text).count();
        let empty_last = text.is_empty() || text.ends_with(b"\t");
        let cols = if empty_last { tabs } else { tabs + 1 };
        if cols >= n {
            return Ok(*rec);
        }
        let need = self.kept.last().map_or(0, |&k| k + 1);
        if need > cols {
            bail!(rec.err(format_args!(
                "{cols} sample columns, but the header has {n} samples (-s keeps {})",
                String::from_utf8_lossy(&self.names[need - 1])
            )));
        }
        buf.clear();
        buf.extend_from_slice(rec.line);
        if empty_last {
            buf.push(b'.');
        }
        for _ in tabs + 1..n {
            buf.extend_from_slice(b"\t.");
        }
        let line: &'b [u8] = buf;
        Ok(RecordView { line, ..*rec })
    }

    /// `text` (a VCF header) with only samples `keep` on its #CHROM line.
    pub(super) fn with_samples(&self, text: &[u8], keep: &[usize]) -> Vec<u8> {
        let mut out = Vec::with_capacity(text.len());
        for l in text.split_inclusive(|&c| c == b'\n') {
            if !l.starts_with(b"#CHROM") {
                out.extend_from_slice(l);
                continue;
            }
            out.extend_from_slice(b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO");
            if !keep.is_empty() {
                out.extend_from_slice(b"\tFORMAT");
                for &k in keep {
                    out.push(b'\t');
                    out.extend_from_slice(&self.names[k]);
                }
            }
            out.push(b'\n');
        }
        out
    }

    /// Whether the synced reader passes `rec` by the targets (`-t`/`-T`),
    /// its length taken as far as htslib parses the record (`unpack`, its
    /// `max_unpack`).
    pub(crate) fn in_targets(&self, rec: &RecordView<'_>, st: &mut QueryState, t: &crate::view::Targets, unpack: u8) -> Result<bool> {
        let rlen = if t.needs_rlen() { self.target_rlen(rec, st, unpack)? } else { 0 };
        let alleles = std::iter::once(rec.ref_allele()).chain(rec.alts());
        Ok(t.keeps_site(rec.chrom(), rec.pos() as i64 - 1, rlen, alleles))
    }

    /// htslib's `rlen` of a record read with `max_unpack` `unpack`: from a
    /// VCF line without INFO below 4 (REF alone), without FORMAT below 8.
    fn target_rlen(&self, rec: &RecordView<'_>, st: &mut QueryState, unpack: u8) -> Result<i64> {
        if rec.bcf.is_some() {
            return self.rlen(rec, st);
        }
        if unpack == 0 || unpack >= 8 {
            self.encode(rec, st)?;
        } else if unpack >= 4 {
            self.encode_site(rec, st)?;
        } else {
            return Ok((rec.ref_allele().len() as i64).max(1));
        }
        let b = &st.bcf;
        Ok(i32::from_le_bytes([b[16], b[17], b[18], b[19]]) as i64)
    }

    /// `%TBCSQ` for header sample `j`, as `process_tbcsq` prints it: each
    /// set bit pair of FORMAT/BCSQ picks an INFO/BCSQ consequence, the even
    /// bit for the first haplotype and the odd for the second; nothing at
    /// all (so the sample prints nothing, see `trims`) when none is set.
    fn put_tbcsq(&self, rec: &RecordView<'_>, j: usize, sub: i32, st: &mut QueryState, out: &mut Vec<u8>) -> Result<()> {
        if st.csq.is_none() {
            let c = if rec.bcf.is_some() {
                let hdr = &rec.meta.bcf.as_ref().expect("a BCF").hdr;
                Csq::of(&BcfRecord::parse(rec.line, hdr)?, hdr)
            } else {
                let none = self.encode(rec, st)?;
                let hdr = if none { st.hdr0.as_ref() } else { st.hdr.as_ref() }.expect("encoded");
                Csq::of(&BcfRecord::parse(&st.bcf, hdr)?, hdr)
            };
            st.csq = Some(c);
        }
        let c = st.csq.as_ref().expect("just set");
        let Some((ty, n, data)) = &c.fmt else { return Ok(()) };
        let n = *n;
        if c.strs.is_empty() {
            return Ok(());
        }
        let (size, nbits) = match ty {
            1 => (1, 8),
            2 => (2, 16),
            // two bits left for htslib's missing and vector-end values
            3 => (4, 30),
            t => return Err(rec.err(format_args!("FORMAT/BCSQ has values of BCF type {t}, %TBCSQ wants integers (bcftools fails here too)"))),
        };
        // the sample's place in the record: a VCF line is encoded with the
        // kept samples only (as htslib reads it); a BCF record has them all
        let k = if rec.bcf.is_none() && self.kept.len() < self.n_header_samples {
            self.kept.iter().position(|&x| x == j).unwrap_or(j)
        } else {
            j
        };
        let row = data.get(k * n * size..(k + 1) * n * size).unwrap_or(&[]);
        // missing and vector-end values count as their bits, as in convert.c
        let val = |x: usize| -> u32 {
            let b = &row[x * size..(x + 1) * size];
            match size {
                1 => b[0] as u32,
                2 => u16::from_le_bytes([b[0], b[1]]) as u32,
                _ => u32::from_le_bytes([b[0], b[1], b[2], b[3]]),
            }
        };
        // `{*}` (0) puts both haplotypes' consequences in the first
        let mask: u32 = if sub == 0 { 3 } else { 1 };
        let mut haps = [Vec::new(), Vec::new()];
        for (h, on) in [(0, sub <= 0 || sub == 1), (1, sub < 0 || sub == 2)] {
            if !on {
                continue;
            }
            let m = if h == 0 { mask } else { 1 };
            for x in 0..n {
                let v = val(x);
                if v == 0 {
                    continue;
                }
                for i in (h..nbits).step_by(2) {
                    if v & (m << i) == 0 {
                        continue;
                    }
                    // BCF-74: past the list bcftools reads whatever its
                    // array holds there, in practice a NULL that kputs
                    // passes over; mmvt prints nothing for it either
                    let s = c.strs.get((x * 30 + i) / 2).map_or(&b""[..], |v| &v[..]);
                    haps[h].extend_from_slice(s);
                    haps[h].push(b',');
                }
            }
        }
        if haps[0].is_empty() && haps[1].is_empty() {
            return Ok(());
        }
        for h in &mut haps {
            h.pop();
        }
        let dot = |h: &[u8]| -> Vec<u8> { if h.is_empty() { b".".to_vec() } else { h.to_vec() } };
        if sub < 0 {
            out.extend_from_slice(&dot(&haps[0]));
            out.push(b'\t');
            out.extend_from_slice(&dot(&haps[1]));
        } else if sub < 2 {
            out.extend_from_slice(&dot(&haps[0]));
        } else {
            out.extend_from_slice(&dot(&haps[1]));
        }
        Ok(())
    }

    /// How much of the reference the record covers (htslib's `rlen`).
    fn rlen(&self, rec: &RecordView<'_>, st: &mut QueryState) -> Result<i64> {
        if rec.bcf.is_some() {
            let hdr = &rec.meta.bcf.as_ref().expect("a BCF").hdr;
            return Ok(BcfRecord::parse(rec.line, hdr)?.rlen());
        }
        if rec.meta.bcf.is_none() && !self.reads_fmt {
            // htslib reads no FORMAT (so no FORMAT/LEN) for such a format
            self.encode_site(rec, st)?;
        } else {
            self.encode(rec, st)?;
        }
        let b = &st.bcf;
        Ok(i32::from_le_bytes([b[16], b[17], b[18], b[19]]) as i64)
    }

    /// Each kept sample's values of FORMAT `name` (in the header's order),
    /// `stride` apiece, padded with vector ends as htslib pads them: the
    /// stride is the longest kept sample's count from VCF, the longest of
    /// all samples' from BCF (-s keeps the record's shape). None if the
    /// record lacks the tag.
    fn matrix(&self, rec: &RecordView<'_>, name: &[u8], st: &mut QueryState) -> Result<Option<usize>> {
        let Some(i) = rec.format_index(name) else { return Ok(None) };
        let all = rec.meta.bcf.is_some();
        let mut flat = std::mem::take(&mut st.mat);
        flat.clear();
        let mut rows: Vec<(usize, usize)> = Vec::new();
        let mut stride = 0;
        let mut pad = Vec::new();
        for smp in self.padded(rec, &mut pad)?.samples()? {
            let kept = self.keep[smp.index()];
            if !kept && !all {
                continue;
            }
            let s = flat.len();
            if let Some(f) = smp.field(i) {
                for x in f.ints() {
                    flat.push(x?.unwrap_or(MISSING32));
                }
            }
            stride = stride.max(flat.len() - s);
            if kept {
                rows.push((s, flat.len()));
            } else {
                flat.truncate(s);
            }
        }
        st.mat.clear();
        for (s, e) in rows {
            st.mat.extend_from_slice(&flat[s..e]);
            st.mat.extend(std::iter::repeat_n(END32, stride - (e - s)));
        }
        Ok(Some(stride))
    }

    fn fmatrix(&self, rec: &RecordView<'_>, name: &[u8], st: &mut QueryState) -> Result<Option<usize>> {
        let Some(i) = rec.format_index(name) else { return Ok(None) };
        let all = rec.meta.bcf.is_some();
        let mut rows: Vec<Vec<f32>> = Vec::new();
        let mut stride = 0;
        let mut pad = Vec::new();
        for smp in self.padded(rec, &mut pad)?.samples()? {
            let kept = self.keep[smp.index()];
            if !kept && !all {
                continue;
            }
            let mut row = Vec::new();
            if let Some(f) = smp.field(i) {
                for x in f.floats() {
                    row.push(x?.unwrap_or(f32::from_bits(FMISSING)));
                }
            }
            stride = stride.max(row.len());
            if kept {
                rows.push(row);
            }
        }
        st.fmat.clear();
        for row in rows {
            let k = row.len();
            st.fmat.extend(row);
            st.fmat.extend(std::iter::repeat_n(f32::from_bits(FEND), stride - k));
        }
        Ok(Some(stride))
    }

    fn need_format(&self, rec: &RecordView<'_>, name: &str, ty: Type) -> Result<()> {
        let h = rec.header();
        let defined = h.format_key(name).is_some_and(|k| h.format_def(k).ty == ty);
        if !defined || rec.format_index(name.as_bytes()).is_none() || self.kept.is_empty() || no_columns(rec) {
            bail!("{}: cannot read FORMAT/{name}", at(rec));
        }
        Ok(())
    }

    /// `%_GT_TO_PROB3`: genotype probabilities from GT, for each kept
    /// sample (in the header's order).
    fn gt_to_prob3(&self, rec: &RecordView<'_>, st: &mut QueryState, out: &mut Vec<u8>) -> Result<()> {
        if rec.format_index(b"GT").is_none() || self.kept.is_empty() || no_columns(rec) {
            bail!("{}: cannot read FORMAT/GT", at(rec));
        }
        let mut pad = Vec::new();
        for smp in self.padded(rec, &mut pad)?.samples()? {
            if !self.keep[smp.index()] {
                continue;
            }
            let Some(g) = smp.gt(&mut st.gt)? else { continue };
            let v = gt_values(g.raw());
            let allele = |x: i32| (x >> 1) - 1;
            match v.len() {
                2 => out.extend_from_slice(if v[0] >> 1 == 0 {
                    b" 0.33 0.33 0.33"
                } else if allele(v[0]) != allele(v[1]) {
                    b" 0 1 0"
                } else if allele(v[0]) == 1 {
                    b" 0 0 1"
                } else {
                    b" 1 0 0"
                }),
                1 => out.extend_from_slice(if v[0] >> 1 == 0 {
                    b" 0.5 0.0 0.5"
                } else if allele(v[0]) == 1 {
                    b" 0 0 1"
                } else {
                    b" 1 0 0"
                }),
                p => bail!("{}: _GT_TO_PROB3 takes haploid and diploid genotypes, not ploidy {p}", at(rec)),
            }
        }
        Ok(())
    }

    /// `%_PL_TO_PROB3`: genotype probabilities from PL.
    fn pl_to_prob3(&self, rec: &RecordView<'_>, st: &mut QueryState, out: &mut Vec<u8>) -> Result<()> {
        self.need_format(rec, "PL", Type::Integer)?;
        let stride = self.matrix(rec, b"PL", st)?.unwrap_or(0);
        let m = &st.mat;
        let at = |k: usize| m.get(k).copied().unwrap_or(END32);
        let p = |x: i32| 10f64.powf(-0.1 * x as f64);
        for i in 0..m.len().checked_div(stride).unwrap_or(0) {
            let base = i * stride;
            let mut sum = 0f32;
            let mut j = 0;
            while j < stride && at(base + j) != END32 {
                sum = (sum as f64 + p(at(base + j))) as f32;
                j += 1;
            }
            let s = sum as f64;
            if j == rec.n_alleles() {
                out.push(b' ');
                put_f6(out, div_x86(p(at(base)), s));
                out.extend_from_slice(b" 0 ");
                put_f6(out, div_x86(p(at(base + 1)), s));
            } else {
                for k in 0..3 {
                    out.push(b' ');
                    put_f6(out, div_x86(p(at(base + k)), s));
                }
            }
        }
        Ok(())
    }

    /// `%_GP_TO_PROB3`: genotype probabilities from GP.
    fn gp_to_prob3(&self, rec: &RecordView<'_>, st: &mut QueryState, out: &mut Vec<u8>) -> Result<()> {
        self.need_format(rec, "GP", Type::Float)?;
        let stride = self.fmatrix(rec, b"GP", st)?.unwrap_or(0);
        let rows = st.fmat.len().checked_div(stride).unwrap_or(0);
        for i in 0..rows {
            let base = i * stride;
            let mut j = 0;
            while j < stride {
                let x = st.fmat[base + j];
                if x.to_bits() == FEND {
                    break;
                }
                if x.to_bits() == FMISSING {
                    st.fmat[base + j] = 0.0;
                } else if x < 0.0 || x > 1.0 {
                    bail!("{}: GP value {x} outside [0,1]; GP must be probabilities (VCF 4.3)", at(rec));
                }
                j += 1;
            }
            let get = |k: usize| st.fmat.get(base + k).copied().unwrap_or(f32::from_bits(FEND)) as f64;
            let v = if j == rec.n_alleles() { [get(0), 0.0, get(1)] } else { [get(0), get(1), get(2)] };
            for x in v {
                out.push(b' ');
                put_f6(out, x);
            }
        }
        Ok(())
    }

    /// `%_GT_TO_HAP` and `%_GT_TO_HAP2`: IMPUTE2/SHAPEIT haplotypes.
    fn gt_to_hap(&self, rec: &RecordView<'_>, hap2: bool, start: usize, st: &mut QueryState, out: &mut Vec<u8>) -> Result<()> {
        let h = rec.header();
        // from VCF, with no samples kept htslib reads no FORMAT
        let none = self.kept.is_empty() && rec.meta.bcf.is_none();
        if h.format_key("GT").is_none() || rec.format_index(b"GT").is_none() || none || no_columns(rec) {
            bail!("{}: FORMAT/GT is not there", at(rec));
        }
        if rec.n_alleles() > 100 {
            bail!("{}: too many alleles ({})", at(rec), rec.n_alleles());
        }
        let facts = self.gt_facts(rec, st)?;
        if !facts.int8 {
            bail!("{}: too many alleles ({}) for the haplotype output", at(rec), rec.n_alleles());
        }
        let n = facts.ploidy;
        if !hap2 && n != 1 && n != 2 {
            bail!("{}: ploidy {n} is not supported", at(rec));
        }
        // the kept samples' GTs, `n` apiece, padded with int8's vector end
        let mut flat: Vec<i32> = Vec::new();
        let mut pad = Vec::new();
        for smp in self.padded(rec, &mut pad)?.samples()? {
            if !self.keep[smp.index()] {
                continue;
            }
            let v = match smp.gt(&mut st.gt)? {
                Some(g) => gt_values(g.raw()).to_vec(),
                None => Vec::new(),
            };
            let k = v.len().min(n);
            flat.extend_from_slice(&v[..k]);
            flat.extend(std::iter::repeat_n(END8, n - k));
        }
        // with one value a sample, bcftools reads the second of the last
        // sample past the GT values: the next byte of the record
        let past = if hap2 && n == 1 { self.byte_after_gt(rec, st)? } else { END8 };
        let get = |k: usize| flat.get(k).copied().unwrap_or(past);
        let allele = |x: i32| (x >> 1) - 1;
        let missing = |x: i32| x >> 1 == 0;
        let pair = |out: &mut Vec<u8>, a: i32, star: bool, b: i32| {
            put_int(out, a);
            if star {
                out.push(b'*');
            }
            out.push(b' ');
            put_int(out, b);
            if star {
                out.push(b'*');
            }
            out.push(b' ');
        };
        for i in 0..self.kept.len() {
            let (p0, p1) = (get(i * n), get(i * n + 1));
            if !hap2 && n == 1 {
                match p0 >> 1 {
                    1 => out.extend_from_slice(b"0 - "),
                    2 => out.extend_from_slice(b"1 - "),
                    _ => {
                        put_int(out, allele(p0));
                        out.extend_from_slice(b" - ");
                    }
                }
                continue;
            }
            let hom = if hap2 { "0 0 " } else { "0 - " };
            match p0 >> 1 {
                a @ (1 | 2) => {
                    let c = if a == 1 { '0' } else { '1' };
                    match p1 {
                        3 => out.extend_from_slice(format!("{c} 0 ").as_bytes()),
                        5 => out.extend_from_slice(format!("{c} 1 ").as_bytes()),
                        END8 => out.extend_from_slice(if hap2 { format!("{c} {c} ") } else { format!("{c} - ") }.as_bytes()),
                        2 => out.extend_from_slice(format!("{c}* 0* ").as_bytes()),
                        4 => out.extend_from_slice(format!("{c}* 1* ").as_bytes()),
                        x if missing(x) => out.extend_from_slice(b"? ? "),
                        x => pair(out, a - 1, x & 1 == 0, allele(x)),
                    }
                }
                _ if missing(p0) => {
                    out.extend_from_slice(if !hap2 && p1 == END8 { b"? - " } else { b"? ? " });
                }
                _ if p1 == END8 => out.extend_from_slice(hom.as_bytes()),
                _ => pair(out, allele(p0), p1 & 1 == 0, allele(p1)),
            }
        }
        // bcftools drops the last character, a space if any sample was
        // printed (otherwise one of the text before)
        if out.len() > start {
            out.pop();
        }
        Ok(())
    }
}

/// The sample a block is on: its number in the header, and its columns
/// (None for a VCF line that has none).
type Cur<'s, 'a> = (usize, Option<&'s Sample<'a>>);

fn sample<'s, 'a>(c: Option<Cur<'s, 'a>>) -> &'s Sample<'a> {
    c.and_then(|c| c.1).expect("a block on a record with samples")
}

/// Where each field of a VCF sample column starts and ends, into `fr`
/// (left empty for BCF values), as far as field `need - 1`.
fn cache_fields(rec: &RecordView<'_>, smp: &Sample<'_>, need: usize, fr: &mut Vec<(u32, u32)>) {
    fr.clear();
    if rec.bcf.is_some() || need == 0 {
        return;
    }
    let raw = smp.raw();
    let mut at = 0;
    // columns are short: a plain loop beats memchr here
    for (i, &c) in raw.iter().enumerate() {
        if c == b':' {
            fr.push((at as u32, i as u32));
            if fr.len() == need {
                return;
            }
            at = i + 1;
        }
    }
    fr.push((at as u32, raw.len() as u32));
}

/// A VCF sample's FORMAT field `idx` (from the block's field cache)
/// copied as it is, if htslib would write it unchanged: a GT of one digit,
/// a separator and a digit (`gt`), or an Integer or Float list
/// (`canonical_list`). False if it is not, or not in the cache.
fn copy_cached(rec: &RecordView<'_>, smp: &Sample<'_>, idx: Option<usize>, gt: bool, st: &QueryState, out: &mut Vec<u8>) -> bool {
    let (Some(i), Some(fmt)) = (idx, rec.fmt) else { return false };
    let (Some(&(a, b)), Some(k)) = (st.fr.get(i), fmt.keys.get(i)) else { return false };
    if k.dup || rec.bcf.is_some() {
        return false;
    }
    let v = &smp.raw()[a as usize..b as usize];
    if gt {
        let ok = v.len() == 3 && v[0].is_ascii_digit() && v[2].is_ascii_digit() && (v[1] == b'/' || v[1] == b'|');
        if ok {
            out.extend_from_slice(&[v[0], v[1], v[2]]);
        }
        return ok;
    }
    let ok = {
        match k.ty {
            Type::Integer => canonical_list(v, canonical_int),
            Type::Float => canonical_list(v, canonical_float),
            _ => false,
        }
    };
    if ok {
        put_short(out, v);
    }
    ok
}

/// `out.extend_from_slice(v)`, without a call to memcpy for a few bytes.
#[inline(always)]
fn put_short(out: &mut Vec<u8>, v: &[u8]) {
    if v.len() <= 8 {
        out.reserve(v.len());
        for &b in v {
            out.push(b);
        }
    } else {
        out.extend_from_slice(v);
    }
}

/// A FORMAT field of a BCF record read from its values: what the block's
/// fast paths print it as (`BF_*`), its BCF type, values per sample and
/// where sample 0's values start in the record.
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct BcfField {
    kind: u8,
    t: u8,
    n: u32,
    off: u32,
}

/// Printed by the general path.
const BF_NONE: u8 = 0;
/// A GT, of a header before VCFv4.4 (no leading phase to work out).
const BF_GT: u8 = 1;
/// An Integer or a Float, stored as one.
const BF_NUM: u8 = 2;

/// The FORMAT fields of a BCF record read from its values, into `bf` in
/// the record's order (the reader's field indices); empty for other
/// records, and if the record's FORMAT does not walk.
fn bcf_fields(rec: &RecordView<'_>, bf: &mut Vec<BcfField>) {
    use crate::bcf::{BT_FLOAT, BT_INT8, BT_INT16, BT_INT32, dec_size, dec_typed_int1, shift};
    bf.clear();
    let (Some(b), Some(_)) = (&rec.meta.bcf, rec.bcf) else { return };
    let raw = rec.line;
    if raw.len() < 32 {
        return;
    }
    let base = 8 + u32::from_le_bytes([raw[0], raw[1], raw[2], raw[3]]) as usize;
    let ns = u32::from_le_bytes([raw[28], raw[29], raw[30], 0]) as usize;
    let Some(d) = raw.get(base..) else { return };
    let gt_ok = !rec.meta.v44 && b.hdr.raw_version() < crate::reader::header::VCF44;
    let mut p = 0;
    for key in rec.format_keys() {
        let Some((_, q)) = dec_typed_int1(d, p) else { return bf.clear() };
        let Some((n, t, q)) = dec_size(d, q) else { return bf.clear() };
        let Some(end) = (n << shift(t)).checked_mul(ns).and_then(|x| x.checked_add(q)).filter(|&e| e <= d.len()) else {
            return bf.clear();
        };
        let int = matches!(t, BT_INT8 | BT_INT16 | BT_INT32);
        let kind = match key.ty {
            Type::String if key.name == b"GT" && int && gt_ok => BF_GT,
            _ if key.name == b"GT" => BF_NONE,
            Type::Integer if int => BF_NUM,
            Type::Float if t == BT_FLOAT => BF_NUM,
            _ => BF_NONE,
        };
        bf.push(BcfField { kind, t, n: n as u32, off: (base + q) as u32 });
        p = end;
    }
}

/// Sample `j`'s FORMAT field `idx` of a BCF record, printed from its
/// values if [`bcf_fields`] marked it `kind`: as `Sample::gt` and
/// `Gt::write_vcf` print a GT (false, for the general path, if a value is
/// out of range), or as [`put_format`] prints numbers. False if it is not.
#[inline]
fn bcf_put(kind: u8, idx: Option<usize>, j: usize, rec: &RecordView<'_>, st: &QueryState, out: &mut Vec<u8>) -> bool {
    use crate::bcf::{BT_FLOAT, BT_INT8, BT_INT16, FLOAT_END, FLOAT_MISSING, INT8_END, INT8_MISSING, INT16_END, INT16_MISSING, INT32_END, shift};
    let Some(f) = idx.and_then(|i| st.bf.get(i)) else { return false };
    if f.kind != kind {
        return false;
    }
    let n = f.n as usize;
    let at = f.off as usize + j * (n << shift(f.t));
    let d = &rec.line[at..at + (n << shift(f.t))];
    let int = |i: usize| -> i32 {
        match f.t {
            BT_INT8 => match d[i] as i8 {
                INT8_MISSING => i32::MIN,
                INT8_END => INT32_END,
                x => x as i32,
            },
            BT_INT16 => match i16::from_le_bytes([d[2 * i], d[2 * i + 1]]) {
                INT16_MISSING => i32::MIN,
                INT16_END => INT32_END,
                x => x as i32,
            },
            _ => i32::from_le_bytes([d[4 * i], d[4 * i + 1], d[4 * i + 2], d[4 * i + 3]]),
        }
    };
    let start = out.len();
    if kind == BF_GT {
        for i in 0..n {
            let x = int(i);
            if x == INT32_END {
                break;
            }
            if x < 0 {
                out.truncate(start);
                return false;
            }
            if i > 0 {
                out.push(if x & 1 == 1 { b'|' } else { b'/' });
            }
            if x >> 1 == 0 {
                out.push(b'.');
            } else {
                put_small(out, (x >> 1) - 1);
            }
        }
    } else if f.t == BT_FLOAT {
        for i in 0..n {
            let bits = u32::from_le_bytes([d[4 * i], d[4 * i + 1], d[4 * i + 2], d[4 * i + 3]]);
            if bits == FLOAT_END {
                break;
            }
            if i > 0 {
                out.push(b',');
            }
            if bits == FLOAT_MISSING {
                out.push(b'.');
            } else {
                put_float(out, f32::from_bits(bits));
            }
        }
    } else {
        for i in 0..n {
            let x = int(i);
            if x == INT32_END {
                break;
            }
            if i > 0 {
                out.push(b',');
            }
            // BCF's reserved values print as missing, as the reader reads them
            if x as i64 >= crate::reader::parse::MIN_INT {
                put_small(out, x);
            } else {
                out.push(b'.');
            }
        }
    }
    if out.len() == start {
        out.push(b'.');
    }
    true
}

/// [`put_int`], with numbers below 100 written here.
#[inline(always)]
fn put_small(out: &mut Vec<u8>, x: i32) {
    if (0..10).contains(&x) {
        out.push(b'0' + x as u8);
    } else if (10..100).contains(&x) {
        out.push(b'0' + (x / 10) as u8);
        out.push(b'0' + (x % 10) as u8);
    } else {
        put_int(out, x);
    }
}

/// Whether a block op reads its sample's column.
pub(super) fn reads_sample(op: &Op) -> bool {
    matches!(op, Op::Gt { .. } | Op::Tgt { .. } | Op::Iupac { .. } | Op::Format { .. } | Op::Pbinom { .. })
}

/// convert.c's hack for `%TBCSQ`: a field in `[...]` that prints nothing
/// takes back what the sample printed so far, and ends its turn. Any field
/// does this in convert.c (an empty FORMAT String too, which mmvt prints
/// as `.`: BCF-06); in mmvt only `%TBCSQ` prints nothing.
fn trims(op: &Op, l: usize, out: &mut Vec<u8>, l0: usize) -> bool {
    if out.len() != l || matches!(op, Op::Text(_) | Op::Mask) {
        return false;
    }
    out.truncate(l0);
    true
}

/// `%TBCSQ`'s view of a record (`process_tbcsq`): INFO/BCSQ cut at commas
/// (empty when the header has no such String tag or the record lacks it),
/// and FORMAT/BCSQ's type code, values per sample and bytes (all the
/// record's samples).
#[derive(Debug, Default)]
pub(crate) struct Csq {
    strs: Vec<Vec<u8>>,
    fmt: Option<(u8, usize, Vec<u8>)>,
}

impl Csq {
    fn of(r: &BcfRecord<'_>, hdr: &BcfHeader) -> Csq {
        let mut c = Csq::default();
        let Some(id) = hdr.tag_id(b"BCSQ") else { return c };
        if hdr.info(id).is_some_and(|d| d.ty == crate::bcf::TagType::String)
            && let Some(f) = r.info().find(|f| f.key == id)
        {
            // bcf_get_info_string's copy, NUL added; split as convert.c
            // does, over the NUL too (so "a,b," ends in an empty string)
            let b = f.values.as_bytes();
            let b = &b[..f.values.len().min(b.len())];
            let len = b.len() + 1;
            let at = |i: usize| b.get(i).copied().unwrap_or(0);
            let mut i = 0;
            loop {
                let s = i;
                while i < len && at(i) != b',' {
                    i += 1;
                }
                let e = i.min(b.len());
                if i < len && at(i) == b',' {
                    i += 1;
                }
                c.strs.push(cstr(&b[s.min(b.len())..e]).to_vec());
                if i >= len {
                    break;
                }
            }
        }
        if hdr.format(id).is_some()
            && let Some(f) = r.format().find(|f| f.key == id)
        {
            c.fmt = Some((f.type_code(), f.n, f.values().as_bytes().to_vec()));
        }
        c
    }
}

/// A VCF line that stops after INFO though the header has samples
/// (htslib reads it as a record without samples).
fn no_columns(rec: &RecordView<'_>) -> bool {
    rec.bcf.is_none() && rec.meta.bcf.is_none() && rec.fmt.is_none() && rec.n_samples() > 0
}

impl Query {
    /// The byte after the GT values in the record's BCF encoding (as htslib
    /// holds it: from VCF, of the kept samples), as an int8: the type of
    /// the next FORMAT key. Vector end if GT is the last field (bcftools
    /// then reads past the record).
    fn byte_after_gt(&self, rec: &RecordView<'_>, st: &mut QueryState) -> Result<i32> {
        let after = |raw: &[u8], hdr: &BcfHeader| -> Result<i32> {
            let r = BcfRecord::parse(raw, hdr)?;
            let gt = hdr.tag_id(b"GT");
            let mut fmts = r.format().skip_while(|f| Some(f.key) != gt);
            let Some(f) = fmts.next() else { return Ok(END8) };
            if fmts.next().is_none() {
                return Ok(END8);
            }
            let d = f.values().as_bytes();
            let end = d.as_ptr() as usize + d.len() - raw.as_ptr() as usize;
            Ok(raw.get(end).map_or(END8, |&b| b as i8 as i32))
        };
        if let (Some(b), Some(_)) = (&rec.meta.bcf, rec.bcf) {
            return after(rec.line, &b.hdr);
        }
        if let Some(b) = &rec.meta.bcf {
            // read as text: the byte is the type of the next FORMAT key's
            // number, htslib's smallest integer type for the key's id
            let keys: Vec<_> = rec.format_keys().map(|k| k.name).collect();
            let next = keys.iter().position(|&k| k == b"GT").and_then(|i| keys.get(i + 1));
            return Ok(match next.and_then(|k| b.hdr.tag_id(k)) {
                None => END8,
                Some(id) if id <= 127 => 0x11,
                Some(id) if id <= 32767 => 0x12,
                Some(_) => 0x13,
            });
        }
        let none = self.encode(rec, st)?;
        let hdr = if none { st.hdr0.as_ref() } else { st.hdr.as_ref() }.expect("made by encode");
        after(&st.bcf, hdr)
    }
}

/// `CHROM:POS` for messages.
fn at(rec: &RecordView<'_>) -> String {
    format!("{}:{}", String::from_utf8_lossy(rec.chrom()), rec.pos())
}

/// The ID as htslib keeps it (`.` for none).
fn id_of<'a>(rec: &RecordView<'a>) -> &'a [u8] {
    let id = rec.id();
    if id.is_empty() { b"." } else { id }
}

/// `bcf_get_variant_types`: the types of the ALT alleles, or'ed.
fn var_types(rec: &RecordView<'_>) -> u32 {
    let r = rec.ref_allele();
    let mut t = 0;
    if rec.n_alleles() > 1 {
        for a in rec.alts() {
            t |= variant_type(r, a);
        }
    }
    t & ORIG_VAR_TYPES
}

/// C's `strtoul(s, NULL, 10)`: white space, a sign, digits; ULONG_MAX on
/// overflow, a negative number wrapped.
fn strtoul(s: &[u8]) -> u64 {
    let mut i = 0;
    while i < s.len() && matches!(s[i], b' ' | b'\t' | b'\n' | b'\x0b' | b'\x0c' | b'\r') {
        i += 1;
    }
    let mut neg = false;
    if i < s.len() && (s[i] == b'+' || s[i] == b'-') {
        neg = s[i] == b'-';
        i += 1;
    }
    let mut v: u64 = 0;
    let mut over = false;
    while i < s.len() && s[i].is_ascii_digit() {
        match v.checked_mul(10).and_then(|x| x.checked_add((s[i] - b'0') as u64)) {
            Some(x) => v = x,
            None => over = true,
        }
        i += 1;
    }
    if over {
        return u64::MAX;
    }
    if neg { v.wrapping_neg() } else { v }
}

/// An INFO tag as `process_info` prints it.
fn put_info(rec: &RecordView<'_>, name: &[u8], sub: i32, st: &mut QueryState, out: &mut Vec<u8>) {
    let Some(f) = rec.info(name) else {
        out.push(b'.');
        return;
    };
    let Some(raw) = info_text(&f) else {
        // a flag, or a tag without a value
        out.push(b'1');
        return;
    };
    // text htslib would write back unchanged is copied (not from BCF values;
    // a subscript is passed over when there is one value)
    if f.bcf.is_none() && (sub < 0 || memchr::memchr(b',', raw).is_none()) {
        let ok = match f.ty() {
            Type::Integer => canonical_list(raw, canonical_int),
            Type::Float => canonical_list(raw, canonical_float),
            _ => false,
        };
        if ok {
            out.extend_from_slice(raw);
            return;
        }
    }
    match f.ty() {
        Type::Integer => {
            st.ints.clear();
            st.ints.extend(f.ints());
            match st.ints.len() {
                0 => out.push(b'1'),
                1 => put_ints(out, &st.ints, -1),
                _ => put_ints(out, &st.ints, sub),
            }
        }
        Type::Float => {
            st.floats.clear();
            st.floats.extend(f.floats());
            match st.floats.len() {
                0 => out.push(b'1'),
                1 => put_floats(out, &st.floats, -1),
                _ => put_floats(out, &st.floats, sub),
            }
        }
        _ => {
            // a String or Character; a Flag given a value is kept as text
            let s = cstr(f.str().unwrap_or(raw));
            match s.len() {
                0 => out.push(b'1'),
                1 => out.push(s[0]),
                _ if sub >= 0 => copy_field(s, sub, out),
                _ => out.extend_from_slice(s),
            }
        }
    }
}

/// An INFO entry's text after `=`, None for a key alone. Empty for a BCF
/// entry with values (not a Flag): its text would need the whole record
/// formatted, and its values print the same.
fn info_text<'a>(f: &crate::reader::Info<'a>) -> Option<&'a [u8]> {
    if f.bcf.is_some() && f.ty() != Type::Flag {
        return (f.ints().next().is_some() || f.floats().next().is_some() || f.str().is_some()).then_some(b"");
    }
    f.raw()
}

/// `%INFO`: the INFO column as htslib writes it.
fn put_info_all(rec: &RecordView<'_>, st: &mut QueryState, out: &mut Vec<u8>) {
    let mut first = true;
    for f in rec.info_fields() {
        if !first {
            out.push(b';');
        }
        first = false;
        out.extend_from_slice(f.name());
        let Some(raw) = info_text(&f) else { continue };
        match f.ty() {
            Type::Integer => {
                st.ints.clear();
                st.ints.extend(f.ints());
                if !st.ints.is_empty() {
                    out.push(b'=');
                    put_ints(out, &st.ints, -1);
                }
            }
            Type::Float => {
                st.floats.clear();
                st.floats.extend(f.floats());
                if !st.floats.is_empty() {
                    out.push(b'=');
                    put_floats(out, &st.floats, -1);
                }
            }
            _ => {
                let s = cstr(f.str().unwrap_or(raw));
                if !s.is_empty() {
                    out.push(b'=');
                    out.extend_from_slice(s);
                }
            }
        }
    }
    if first {
        out.push(b'.');
    }
}

/// A FORMAT value as `process_format` prints it, but an empty String
/// prints `.` (bcftools leaves the sample out: docs/query.md).
fn put_format(f: &Field<'_>, sub: i32, st: &mut QueryState, out: &mut Vec<u8>) -> Result<()> {
    // text htslib would write back unchanged is copied (not from BCF values)
    if sub < 0 && f.bcf.is_none() {
        let ok = match f.ty() {
            Type::Integer => canonical_list(f.raw(), canonical_int),
            Type::Float => canonical_list(f.raw(), canonical_float),
            _ => false,
        };
        if ok {
            out.extend_from_slice(f.raw());
            return Ok(());
        }
    }
    match f.ty() {
        Type::Integer => {
            st.ints.clear();
            for x in f.ints() {
                st.ints.push(x?);
            }
            put_ints(out, &st.ints, sub);
        }
        Type::Float => {
            st.floats.clear();
            for x in f.floats() {
                st.floats.push(x?);
            }
            put_floats(out, &st.floats, sub);
        }
        _ => {
            let s = cstr(f.str().unwrap_or(f.raw()));
            if sub >= 0 {
                copy_field(s, sub, out);
            } else if s.is_empty() {
                out.push(b'.');
            } else {
                out.extend_from_slice(s);
            }
        }
    }
    Ok(())
}

/// htslib's dummy header lines (`##INFO=<ID=X,Number=1,Type=String,
/// Description="Dummy">` and so on) for the contig, FILTERs, INFO and
/// FORMAT tags of `line` that `hdr` lacks. False if it lacked none.
pub(crate) fn add_dummies(hdr: &mut BcfHeader, line: &[u8]) -> Result<bool> {
    let cols: Vec<&[u8]> = line.splitn(10, |&c| c == b'\t').collect();
    if cols.len() < 8 {
        return Ok(false);
    }
    let mut added = false;
    let mut add = |hdr: &mut BcfHeader, l: String| -> Result<()> {
        added = true;
        hdr.append(l.as_bytes()).map_err(|e| anyhow!("{e:#}"))
    };
    let s = |b: &[u8]| String::from_utf8_lossy(b).into_owned();
    if hdr.contig_id(cols[0]).is_none() {
        add(hdr, format!("##contig=<ID={}>", s(cols[0])))?;
    }
    if cols[6] != b"." {
        for f in cols[6].split(|&c| c == b';').filter(|f| !f.is_empty()) {
            if hdr.tag_id(f).is_none() {
                add(hdr, format!("##FILTER=<ID={},Description=\"Dummy\">", s(f)))?;
            }
        }
    }
    if cols[7] != b"." {
        for e in cols[7].split(|&c| c == b';') {
            let k = e.split(|&c| c == b'=').next().unwrap_or(b"");
            if !k.is_empty() && hdr.tag_id(k).and_then(|i| hdr.info(i)).is_none() {
                add(hdr, format!("##INFO=<ID={},Number=1,Type=String,Description=\"Dummy\">", s(k)))?;
            }
        }
    }
    if cols.len() > 8 && !hdr.samples().is_empty() && cols[8] != b"." {
        for k in cols[8].split(|&c| c == b':') {
            if !k.is_empty() && hdr.tag_id(k).and_then(|i| hdr.format(i)).is_none() {
                add(hdr, format!("##FORMAT=<ID={},Number=1,Type=String,Description=\"Dummy\">", s(k)))?;
            }
        }
    }
    Ok(added)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// bcftools on x86 prints `-nan` for PL_TO_PROB3 of a missing PL
    /// (inf/inf); on ARM the same division gives `nan`. mmvt gives x86's
    /// everywhere (this failed on Apple silicon before div_x86).
    #[test]
    fn invalid_division_gives_x86s_nan_on_every_cpu() {
        let inf = f64::INFINITY;
        assert!(div_x86(inf, inf).is_nan() && div_x86(inf, inf).is_sign_negative());
        assert!(div_x86(0.0, 0.0).is_sign_negative());
        // A NaN operand comes through as a NaN. Its sign is the CPU's (kept on
        // x86 and ARM alike), but Rust leaves it open, and an optimised build
        // folds `1.0 / -NaN` to +NaN, so only NaN-ness is checked here.
        // PL_TO_PROB3 divides numbers made from integer PLs, never a NaN.
        assert!(div_x86(f64::NAN, 1.0).is_nan());
        assert!(div_x86(1.0, -f64::NAN).is_nan());
        assert_eq!(div_x86(1.0, 4.0), 0.25);
        let mut out = Vec::new();
        put_f6(&mut out, div_x86(inf, inf));
        assert_eq!(out, b"-nan");
    }

    #[test]
    fn put_small_prints_as_put_int() {
        for x in (-1000..1000).chain([i32::MIN, i32::MIN + 8, i32::MAX]) {
            let (mut a, mut b) = (Vec::new(), Vec::new());
            put_small(&mut a, x);
            put_int(&mut b, x);
            assert_eq!(a, b, "{x}");
        }
    }

    #[test]
    fn copy_field_as_convert_c() {
        let f = |s: &[u8], i| {
            let mut o = Vec::new();
            copy_field(s, i, &mut o);
            String::from_utf8(o).unwrap()
        };
        assert_eq!(f(b"a,b,c", 1), "b");
        assert_eq!(f(b"a,,c", 1), ".");
        assert_eq!(f(b"a", 3), ".");
        assert_eq!(f(b"", 0), ".");
    }

    /// Every text `canonical_float` passes with at most `max_sig`
    /// significant digits (positive; kputd writes a negative as `-` and
    /// its absolute value).
    fn canonical_texts(max_sig: usize, mut each: impl FnMut(&str)) {
        fn fracs(len: usize, each: &mut dyn FnMut(&str)) {
            // `len` digits, the last not 0
            let lo = 10u64.pow(len as u32 - 1);
            for m in lo..lo * 10 {
                if m % 10 != 0 {
                    each(&m.to_string());
                }
            }
        }
        each("0");
        for lead in 0..=3 {
            for k in 1..=max_sig {
                fracs(k, &mut |f| each(&format!("0.{}{f}", "0".repeat(lead))));
            }
        }
        // a zero-led fraction of the nonzero integer parts: 1.05
        for il in 1..=max_sig {
            let lo = 10u64.pow(il as u32 - 1);
            for i in lo..lo * 10 {
                each(&i.to_string());
                for fl in 1..=max_sig - il {
                    for f in 1..10u64.pow(fl as u32) {
                        if f % 10 != 0 {
                            each(&format!("{i}.{f:0fl$}"));
                        }
                    }
                }
            }
        }
    }

    fn check_canonical(max_sig: usize) -> usize {
        let mut n = 0;
        canonical_texts(max_sig, |t| {
            assert!(canonical_float(t.as_bytes()), "{t}");
            let mut o = Vec::new();
            kputd(&mut o, t.parse::<f64>().unwrap() as f32 as f64);
            assert_eq!(o, t.as_bytes(), "{t}");
            n += 1;
        });
        n
    }

    #[test]
    fn canonical_numbers_print_as_they_read() {
        assert!(check_canonical(3) > 3000);
        for t in ["-0", "-1.5", "-0.0001", "-999999", "0.0001", "999999", "123.456", "0.000123"] {
            assert!(canonical_float(t.as_bytes()), "{t}");
            let mut o = Vec::new();
            kputd(&mut o, t.parse::<f64>().unwrap() as f32 as f64);
            assert_eq!(o, t.as_bytes(), "{t}");
        }
        for t in ["", "-", ".", "0.", ".5", "1.50", "01", "00", "1e5", "+1", "0.00001", "1234567", "0.1234567", "123.4567", "1,2", "nan", "inf", "1.2.3"] {
            assert!(!canonical_float(t.as_bytes()), "{t}");
        }
        for t in ["0", "-1", "7", "123456789", "-123456789"] {
            assert!(canonical_int(t.as_bytes()), "{t}");
        }
        for t in ["", "-", "-0", "00", "07", "+7", "1234567890", "1.0", "1e3", "2147483647"] {
            assert!(!canonical_int(t.as_bytes()), "{t}");
        }
        assert!(canonical_list(b"1,.,3", canonical_int));
        assert!(!canonical_list(b"1,,3", canonical_int));
        assert!(!canonical_list(b"", canonical_int));
    }

    /// All 6-digit texts (about 9 million; run in release with --ignored).
    #[test]
    #[ignore]
    fn canonical_floats_print_as_they_read() {
        let n = check_canonical(6);
        eprintln!("{n} texts");
    }

    #[test]
    fn binomial_and_strtoul() {
        assert_eq!(binom_two_sided(0, 0, 0.5), -1.0);
        assert_eq!(binom_two_sided(3, 3, 0.5), 1.0);
        let p = binom_two_sided(10, 2, 0.5);
        assert!((p - 0.03857421875).abs() < 1e-9, "{p}");
        assert_eq!(strtoul(b"123x"), 123);
        assert_eq!(strtoul(b" -1"), u64::MAX);
        assert_eq!(strtoul(b"99999999999999999999999"), u64::MAX);
        assert_eq!(strtoul(b""), 0);
    }

    #[test]
    fn printf_f() {
        let f = |x: f64| {
            let mut o = Vec::new();
            put_f6(&mut o, x);
            String::from_utf8(o).unwrap()
        };
        assert_eq!(f(0.5), "0.500000");
        assert_eq!(f(f64::INFINITY), "inf");
        assert_eq!(f(-0.0), "-0.000000");
        assert_eq!(f(1.0 / 3.0), "0.333333");
    }
}
