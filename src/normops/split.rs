//! `bcftools norm -m -`: a multiallelic record split into biallelic ones,
//! as bcftools 1.25's `split_multiallelic_to_biallelics()` (vcfnorm.c)
//! splits it: INFO and FORMAT fields with Number=A, R and G cut down to
//! the ALT's values, GT renumbered (other ALTs become REF, or missing with
//! `--multi-overlaps .`), everything else copied, and each new record
//! written through htslib's `bcf_update_*` calls ([`Built`]).

use super::rec::{Built, Miss, Num, fmt_chars, fmt_nums, info_nums, info_string};
use crate::bcf::{BcfHeader, BcfRecord, INT32_END, TagNumber, TagType};
use anyhow::{Result, bail};
use std::sync::Arc;

/// The settings that change how records are split.
#[derive(Clone, Debug, Default)]
pub(crate) struct SplitOpts {
    /// `--force`: a field with the wrong number of values is dropped, not
    /// an error
    pub force: bool,
    /// `--keep-sum AD`: AD's dictionary number
    pub keep_sum: Option<usize>,
    /// `--multi-overlaps .`: other ALTs in GT become missing, not REF
    pub overlaps_missing: bool,
    /// `--old-rec-tag`: the tag's dictionary number
    pub old_rec_tag: Option<usize>,
    /// the header split records are built through, when lines were added
    /// to the one records are read with ([`Built::gate`], BCF-60)
    pub gate: Option<Arc<BcfHeader>>,
}

/// `bcf_alleles2gt`.
#[inline]
pub(crate) fn alleles2gt(a: usize, b: usize) -> usize {
    if a > b { a * (a + 1) / 2 + b } else { b * (b + 1) / 2 + a }
}

/// Buffers reused from record to record.
#[derive(Default)]
pub(crate) struct Scratch {
    ints: Vec<i32>,
    floats: Vec<u32>,
    bytes: Vec<u8>,
    tag: Vec<u8>,
    /// `--force` warns once
    force_warned: bool,
    /// warnings for the caller to show
    pub warnings: Vec<String>,
}

fn name(hdr: &BcfHeader, key: usize) -> String {
    String::from_utf8_lossy(hdr.tag_name(key).unwrap_or(b"?")).into_owned()
}

fn at(hdr: &BcfHeader, rec: &BcfRecord) -> String {
    let chrom = usize::try_from(rec.rid()).ok().and_then(|r| hdr.contig_name(r)).unwrap_or(b"?");
    format!("{}:{}", String::from_utf8_lossy(chrom), rec.pos() + 1)
}

/// The old record as `--old-rec-tag` describes it: `CHROM|POS|REF|ALTS`.
pub(crate) fn old_rec(hdr: &BcfHeader, rid: i32, pos: i64, alleles: &mut dyn Iterator<Item = &[u8]>, out: &mut Vec<u8>) {
    out.clear();
    let chrom = usize::try_from(rid).ok().and_then(|r| hdr.contig_name(r)).unwrap_or(b"");
    out.extend_from_slice(chrom);
    out.push(b'|');
    out.extend_from_slice((pos + 1).to_string().as_bytes());
    out.push(b'|');
    for (i, a) in alleles.enumerate() {
        if i > 1 {
            out.push(b',');
        }
        out.extend_from_slice(a);
        if i == 0 {
            out.push(b'|');
        }
    }
}

/// Splits `src` (more than two alleles) into `n_allele - 1` records, left
/// in `out[..n]` (records there are reused); returns n.
pub(crate) fn split(src: &BcfRecord, hdr: &BcfHeader, o: &SplitOpts, cx: &mut Scratch, out: &mut Vec<Built>) -> Result<usize> {
    let na = src.n_allele();
    let n = na - 1;
    while out.len() < n {
        out.push(Built::default());
    }
    let alleles: Vec<&[u8]> = src.alleles().collect();
    let id = src.id();
    let flt: Vec<i32> = (0..src.filters().len()).filter_map(|i| src.filters().raw_int(i)).collect();
    let gt_id = hdr.tag_id(b"GT");
    for i in 0..n {
        let dst = &mut out[i];
        dst.clear();
        dst.gate.clone_from(&o.gate);
        dst.rid = src.rid();
        dst.pos = src.pos();
        dst.qual = src.qual_bits();
        dst.update_id(if id.is_empty() { b"." } else { id });
        dst.update_alleles([alleles[0], alleles[i + 1]]);
        if !flt.is_empty() {
            dst.update_filter(&flt);
        }
        for f in src.info() {
            let ty = hdr.info(f.key).map(|d| d.ty);
            match ty {
                Some(TagType::Integer) | Some(TagType::Float) => info_numeric(src, hdr, f.key, i, dst, o, cx)?,
                Some(TagType::Flag) => dst.update_info_flag(hdr, f.key as i32, true),
                // no INFO line (BCF input): htslib's update refuses the key
                None => {}
                Some(TagType::String) => info_str(src, hdr, f.key, i, dst, cx)?,
            }
        }
        if let Some(tag) = o.old_rec_tag
            && !dst.has_info(tag as i32)
        {
            old_rec(hdr, src.rid(), src.pos(), &mut alleles.iter().copied(), &mut cx.tag);
            cx.tag.push(b'|');
            cx.tag.extend_from_slice((i + 1).to_string().as_bytes());
            dst.update_info_str(hdr, tag as i32, Some(&cx.tag));
        }
        dst.n_sample = src.n_sample();
        for f in src.format() {
            if Some(f.key) == gt_id {
                fmt_gt(src, hdr, f.key, i, dst, o, cx)?;
                continue;
            }
            match hdr.format(f.key).map(|d| d.ty) {
                Some(TagType::Integer) | Some(TagType::Float) => fmt_numeric(src, hdr, f.key, i, dst, o, cx)?,
                _ => fmt_str(src, hdr, f.key, i, dst, o, cx)?,
            }
        }
    }
    Ok(n)
}

/// A wrong number of values: dropped with a warning (once) under
/// `--force`, else an error.
#[allow(clippy::too_many_arguments)]
fn wrong_count(
    hdr: &BcfHeader,
    src: &BcfRecord,
    what: &str,
    key: usize,
    want: usize,
    found: usize,
    o: &SplitOpts,
    cx: &mut Scratch,
) -> Result<()> {
    let msg = format!("{what}/{} at {} has {found} values where {want} were expected", name(hdr, key), at(hdr, src));
    if !o.force {
        bail!("{msg}; give --force to drop such fields when splitting");
    }
    if !cx.force_warned {
        cx.force_warned = true;
        cx.warnings.push(format!("{msg}: dropped (--force; this is said once)"));
    }
    Ok(())
}

fn missing(what: &str, hdr: &BcfHeader, src: &BcfRecord, key: usize, m: Miss) -> anyhow::Error {
    let why = match m {
        Miss::NoHeader => "is not in the header",
        Miss::Type => "has a type that does not match its header line",
        Miss::Absent => "is missing",
    };
    anyhow::anyhow!("{what}/{} at {} {why}, so the record cannot be split", name(hdr, key), at(hdr, src))
}

fn number(def: Option<crate::bcf::TagDef>) -> TagNumber {
    def.map_or(TagNumber::Var, |d| d.number)
}

/// `split_info_numeric`.
fn info_numeric(
    src: &BcfRecord,
    hdr: &BcfHeader,
    key: usize,
    ialt: usize,
    dst: &mut Built,
    o: &SplitOpts,
    cx: &mut Scratch,
) -> Result<()> {
    if hdr.info(key).map(|d| d.ty) == Some(TagType::Integer) {
        let mut v = std::mem::take(&mut cx.ints);
        let r = info_numeric_t(src, hdr, key, ialt, &mut v, o, cx);
        if let Ok(Some(n)) = r {
            dst.update_info_ints(hdr, key as i32, &v[..n]);
        }
        cx.ints = v;
        r.map(|_| ())
    } else {
        let mut v = std::mem::take(&mut cx.floats);
        let r = info_numeric_t(src, hdr, key, ialt, &mut v, o, cx);
        if let Ok(Some(n)) = r {
            dst.update_info_floats(hdr, key as i32, &v[..n]);
        }
        cx.floats = v;
        r.map(|_| ())
    }
}

/// The values `split_info_numeric` keeps, moved to the front of `v`: how
/// many (None: the field is dropped).
#[allow(clippy::too_many_arguments)]
fn info_numeric_t<T: Num>(
    src: &BcfRecord,
    hdr: &BcfHeader,
    key: usize,
    ialt: usize,
    v: &mut Vec<T>,
    o: &SplitOpts,
    cx: &mut Scratch,
) -> Result<Option<usize>> {
    let ret = info_nums(src, hdr, key, v).map_err(|m| missing("INFO", hdr, src, key, m))?;
    if ret == 0 {
        bail!("INFO/{} at {} has no values, so the record cannot be split", name(hdr, key), at(hdr, src));
    }
    let na = src.n_allele();
    match number(hdr.info(key)) {
        TagNumber::A => {
            if ret != na - 1 {
                wrong_count(hdr, src, "INFO", key, na - 1, ret, o, cx)?;
                return Ok(None);
            }
            v[0] = v[ialt];
            Ok(Some(1))
        }
        TagNumber::R => {
            if ret != na {
                wrong_count(hdr, src, "INFO", key, na, ret, o, cx)?;
                return Ok(None);
            }
            if o.keep_sum == Some(key) {
                for j in 1..ret {
                    let x = v[j];
                    if j != ialt + 1 && x != T::MISSING && x != T::END {
                        v[0] = v[0].add(x);
                    }
                }
                v[1] = v[ialt + 1];
            } else if ialt != 0 {
                v[1] = v[ialt + 1];
            }
            Ok(Some(2))
        }
        TagNumber::G => {
            if ret != na * (na + 1) / 2 {
                wrong_count(hdr, src, "INFO", key, na * (na + 1) / 2, ret, o, cx)?;
                return Ok(None);
            }
            if ialt != 0 {
                v[1] = v[alleles2gt(0, ialt + 1)];
                v[2] = v[alleles2gt(ialt + 1, ialt + 1)];
            }
            Ok(Some(3))
        }
        _ => Ok(Some(ret)),
    }
}

/// bcftools' `string_move_nth`, copying: the `nth` comma-separated field of
/// `s[from..end]` (stopping at a NUL), appended to `out`; returns where the
/// field ends, or None if there is no such field (or it is empty at the
/// end).
pub(crate) fn nth_field(s: &[u8], from: usize, end: usize, nth: usize, out: &mut Vec<u8>) -> Option<usize> {
    let end = end.min(s.len());
    if from >= end {
        return None;
    }
    let (mut ss, mut se) = (from, from);
    let mut j = 0;
    while se < end && s[se] != 0 {
        if s[se] == b',' {
            if j == nth {
                break;
            }
            j += 1;
            ss = se + 1;
        }
        se += 1;
    }
    if j != nth || ss >= end || s[ss] == 0 {
        return None;
    }
    out.extend_from_slice(&s[ss..se]);
    Some(se)
}

/// The fields of a Number=A, R or G string that a split keeps (A: the
/// ALT's; R: REF's and the ALT's; G: 0/0, 0/a and a/a, or 0 and a for a
/// haploid count), or `.` when one is missing.
fn pick(s: &[u8], end: usize, number: TagNumber, ialt: usize, haploid: bool, out: &mut Vec<u8>) {
    let start = out.len();
    let ok = match number {
        TagNumber::A => nth_field(s, 0, end, ialt, out).is_some(),
        TagNumber::R => nth_field(s, 0, end, 0, out).is_some_and(|t| {
            out.push(b',');
            nth_field(s, t + 1, end, ialt, out).is_some()
        }),
        _ if haploid => nth_field(s, 0, end, 0, out).is_some_and(|t| {
            out.push(b',');
            nth_field(s, t + 1, end, ialt, out).is_some()
        }),
        _ => {
            let (i0a, iaa) = (alleles2gt(0, ialt + 1), alleles2gt(ialt + 1, ialt + 1));
            nth_field(s, 0, end, 0, out)
                .and_then(|t| {
                    out.push(b',');
                    nth_field(s, t + 1, end, i0a - 1, out)
                })
                .is_some_and(|t| {
                    out.push(b',');
                    nth_field(s, t + 1, end, iaa - i0a - 1, out).is_some()
                })
        }
    };
    if !ok {
        out.truncate(start);
        out.push(b'.');
    }
}

/// `split_info_string`.
fn info_str(src: &BcfRecord, hdr: &BcfHeader, key: usize, ialt: usize, dst: &mut Built, cx: &mut Scratch) -> Result<()> {
    let s = info_string(src, hdr, key).map_err(|m| missing("INFO", hdr, src, key, m))?;
    if s.is_empty() {
        bail!("INFO/{} at {} has no value, so the record cannot be split", name(hdr, key), at(hdr, src));
    }
    let number = number(hdr.info(key));
    match number {
        TagNumber::A | TagNumber::R | TagNumber::G => {
            cx.bytes.clear();
            pick(s, s.len(), number, ialt, false, &mut cx.bytes);
            dst.update_info_str(hdr, key as i32, Some(&cx.bytes));
        }
        _ => dst.update_info_str(hdr, key as i32, Some(s)),
    }
    Ok(())
}

/// `split_format_genotype`.
fn fmt_gt(src: &BcfRecord, hdr: &BcfHeader, key: usize, ialt: usize, dst: &mut Built, o: &SplitOpts, cx: &mut Scratch) -> Result<()> {
    let mut v = std::mem::take(&mut cx.ints);
    let r = fmt_nums(src, hdr, key, &mut v);
    let ngts = match r {
        Ok(n) if n > 0 => n,
        Ok(_) => {
            cx.ints = v;
            bail!("FORMAT/GT at {} has no values, so the record cannot be split", at(hdr, src));
        }
        Err(m) => {
            cx.ints = v;
            return Err(missing("FORMAT", hdr, src, key, m));
        }
    };
    let alt = (ialt as i32 + 2) << 1;
    for x in v.iter_mut() {
        // per sample: stop at the vector end, as htslib does
        let _ = ngts;
        let g = *x;
        if g == INT32_END || g >> 1 == 0 {
            continue;
        }
        let a = (g >> 1) - 1;
        if a == 0 {
            continue;
        }
        let phased = g & 1;
        *x = if g >> 1 == alt >> 1 {
            4 | phased
        } else if !o.overlaps_missing {
            2 | phased
        } else {
            phased
        };
    }
    // values after a vector end are vector ends too, so skipping them one
    // by one is the same as htslib's break
    dst.update_fmt_ints(hdr, key as i32, &v);
    cx.ints = v;
    Ok(())
}

/// `split_format_numeric`.
fn fmt_numeric(
    src: &BcfRecord,
    hdr: &BcfHeader,
    key: usize,
    ialt: usize,
    dst: &mut Built,
    o: &SplitOpts,
    cx: &mut Scratch,
) -> Result<()> {
    if hdr.format(key).map(|d| d.ty) == Some(TagType::Integer) {
        let mut v = std::mem::take(&mut cx.ints);
        let r = fmt_numeric_t(src, hdr, key, ialt, &mut v, o, cx);
        if let Ok(Some(n)) = r {
            dst.update_fmt_ints(hdr, key as i32, &v[..n]);
        }
        cx.ints = v;
        r.map(|_| ())
    } else {
        let mut v = std::mem::take(&mut cx.floats);
        let r = fmt_numeric_t(src, hdr, key, ialt, &mut v, o, cx);
        if let Ok(Some(n)) = r {
            dst.update_fmt_floats(hdr, key as i32, &v[..n]);
        }
        cx.floats = v;
        r.map(|_| ())
    }
}

/// The values `split_format_numeric` keeps, written to the front of `v`
/// (every sample's, one after another): how many (None: dropped).
#[allow(clippy::too_many_arguments)]
fn fmt_numeric_t<T: Num>(
    src: &BcfRecord,
    hdr: &BcfHeader,
    key: usize,
    ialt: usize,
    v: &mut Vec<T>,
    o: &SplitOpts,
    cx: &mut Scratch,
) -> Result<Option<usize>> {
    let nps = fmt_nums(src, hdr, key, v).map_err(|m| missing("FORMAT", hdr, src, key, m))?;
    let ns = hdr.samples().len();
    let nvals = nps * ns;
    if nvals == 0 {
        bail!("FORMAT/{} at {} has no values, so the record cannot be split", name(hdr, key), at(hdr, src));
    }
    if nvals == ns {
        // one value per sample (all missing, as bcftools puts it): as it is
        return Ok(Some(ns));
    }
    let na = src.n_allele();
    let miss_or_end = |x: T| x == T::MISSING || x == T::END;
    match number(hdr.format(key)) {
        TagNumber::A => {
            if nvals != (na - 1) * ns {
                // bcftools' message gives (n_allele - 1) * samples here
                wrong_count(hdr, src, "FORMAT", key, (na - 1) * ns, nvals, o, cx)?;
                return Ok(None);
            }
            for i in 0..ns {
                let x = v[i * nps + ialt];
                v[i] = if miss_or_end(x) { T::MISSING } else { x };
            }
            Ok(Some(ns))
        }
        TagNumber::R => {
            if nvals != na * ns {
                wrong_count(hdr, src, "FORMAT", key, na * ns, nvals, o, cx)?;
                return Ok(None);
            }
            for i in 0..ns {
                let s = i * nps;
                let mut first = v[s];
                if o.keep_sum == Some(key) {
                    for j in 1..nps {
                        let x = v[s + j];
                        if j != ialt + 1 && !miss_or_end(x) {
                            first = first.add(x);
                        }
                    }
                }
                let x = v[s + ialt + 1];
                let second = if x == T::END { T::MISSING } else { x };
                v[2 * i] = first;
                v[2 * i + 1] = second;
            }
            Ok(Some(2 * ns))
        }
        TagNumber::G => {
            if nvals != na * (na + 1) / 2 * ns && nvals != na * ns {
                wrong_count(hdr, src, "FORMAT", key, na * (na + 1) / 2 * ns, nvals, o, cx)?;
                return Ok(None);
            }
            let all_haploid = nps == na;
            let stride = if all_haploid { 2 } else { 3 };
            for i in 0..ns {
                let s = i * nps;
                let haploid = all_haploid || (0..nps).any(|j| v[s + j] == T::END);
                let a = v[s];
                let (b, c) = if haploid {
                    (v[s + ialt + 1], T::END)
                } else {
                    (v[s + alleles2gt(0, ialt + 1)], v[s + alleles2gt(ialt + 1, ialt + 1)])
                };
                v[stride * i] = a;
                v[stride * i + 1] = b;
                if !all_haploid {
                    v[stride * i + 2] = c;
                }
            }
            Ok(Some(stride * ns))
        }
        _ => Ok(Some(nvals)),
    }
}

/// `string_move_nth` on one buffer: the `nth` comma-separated field of
/// `buf[src..end]` (stopping at a NUL) moved to `buf[dst..]`, `*n` grown
/// by its length; returns where the field ended in the source.
fn move_nth(buf: &mut [u8], dst: usize, src: usize, end: usize, nth: usize, n: &mut usize) -> Option<usize> {
    if src >= end {
        return None;
    }
    let (mut ss, mut se) = (src, src);
    let mut j = 0;
    while se < end && buf[se] != 0 {
        if buf[se] == b',' {
            if j == nth {
                break;
            }
            j += 1;
            ss = se + 1;
        }
        se += 1;
    }
    if j != nth || ss >= end || buf[ss] == 0 {
        return None;
    }
    buf.copy_within(ss..se, dst);
    *n += se - ss;
    Some(se)
}

/// `split_format_string`, ported as it works, in place. One quirk kept:
/// for Number=G, a sample whose value is `.` doesn't move the sample
/// pointer on, so it and every later sample are left as they were (then
/// cut to the new width), and the field is dropped when the first sample
/// is `.`.
fn fmt_str(src: &BcfRecord, hdr: &BcfHeader, key: usize, ialt: usize, dst: &mut Built, o: &SplitOpts, cx: &mut Scratch) -> Result<()> {
    let (s, _) = fmt_chars(src, hdr, key).map_err(|m| missing("FORMAT", hdr, src, key, m))?;
    if s.is_empty() {
        // every value empty: the field is left out
        return Ok(());
    }
    let ns = hdr.samples().len();
    let blen = s.len() / ns;
    let number = number(hdr.format(key));
    if !matches!(number, TagNumber::A | TagNumber::R | TagNumber::G) {
        dst.update_fmt_chars(hdr, key as i32, s);
        return Ok(());
    }
    let na = src.n_allele();
    let (i0a, iaa) = (alleles2gt(0, ialt + 1), alleles2gt(ialt + 1, ialt + 1));
    let buf = &mut cx.bytes;
    buf.clear();
    buf.extend_from_slice(s);
    // bcftools can write one byte past a sample's block (a `,` after a
    // Number=R value that fills it), into the next sample's block, or for
    // the last sample past the buffer: a spare byte takes that one
    buf.push(0);
    let mut maxlen = 0;
    let mut ptr = 0;
    for _ in 0..ns {
        let end = ptr + blen;
        let mut haploid = false;
        if number == TagNumber::G {
            let mut nfields = 1;
            let mut se = ptr;
            while se < end && buf[se] != 0 {
                if buf[se] == b',' {
                    nfields += 1;
                }
                se += 1;
            }
            if nfields == 1 && se - ptr == 1 && buf[ptr] == b'.' {
                continue;
            }
            if nfields != na * (na + 1) / 2 && nfields != na {
                let msg = format!(
                    "FORMAT/{} at {} has {nfields} values where {} or {na} were expected",
                    name(hdr, key),
                    at(hdr, src),
                    na * (na + 1) / 2
                );
                if !o.force {
                    bail!("{msg}; give --force to drop such fields when splitting");
                }
                if !cx.force_warned {
                    cx.force_warned = true;
                    cx.warnings.push(format!("{msg}: dropped (--force; this is said once)"));
                }
                return Ok(());
            }
            haploid = nfields == na;
        }
        let mut len = 0;
        let mut tmp = move_nth(buf, ptr, ptr, end, if number == TagNumber::A { ialt } else { 0 }, &mut len);
        if number != TagNumber::A {
            let nths: &[usize] = if number == TagNumber::R || haploid { &[ialt] } else { &[i0a - 1, iaa - i0a - 1] };
            for &nth in nths {
                if let Some(t) = tmp {
                    buf[ptr + len] = b',';
                    len += 1;
                    tmp = move_nth(buf, ptr + len, t + 1, end, nth, &mut len);
                }
            }
        }
        if tmp.is_none() {
            buf[ptr] = b'.';
            len = 1;
        }
        maxlen = maxlen.max(len);
        buf[ptr + len..end].fill(0);
        ptr += blen;
    }
    if maxlen < blen {
        // squeeze_format_char
        for i in 0..ns {
            buf.copy_within(i * blen..i * blen + maxlen, i * maxlen);
        }
    }
    let n = ns * maxlen;
    if n == 0 {
        dst.update_fmt_chars(hdr, key as i32, &[]);
    } else {
        let v = std::mem::take(&mut cx.bytes);
        dst.update_fmt_chars(hdr, key as i32, &v[..n]);
        cx.bytes = v;
    }
    Ok(())
}
