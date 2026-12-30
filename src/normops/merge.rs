//! `bcftools norm -m +`: the records at one position joined into one, as
//! bcftools 1.25's `merge_biallelics_to_multiallelic()` (vcfnorm.c) joins
//! them, with vcfmerge.c's `merge_alleles()` and `copy_string_field()`.
//!
//! The fields are those of the first record; Number=A, R and G values of
//! the others are moved to their alleles' places. GT is joined allele by
//! allele, and INFO/AC and AN are counted again from GT (bcftools 1.25).
//! bcftools' quirks are kept, among them: a FORMAT Number=A field with
//! more values than the joined record has ALTs overwrites the next
//! sample's first values, and a haploid sample in a record that has
//! diploid ones gets one vector end, after its last allele, not padding.

use super::Collapse;
use super::rec::{Built, Miss, Num, fmt_chars, fmt_nums, info_nums, info_string};
use super::split::alleles2gt;
use crate::bcf::{BT_INT8, BT_INT16, BT_INT32, BcfHeader, BcfRecord, FLOAT_MISSING, INT32_END, TagNumber, TagType};
use anyhow::{Result, bail};

/// The settings of `-m +`.
#[derive(Clone, Copy, Debug)]
pub(crate) struct MergeOpts {
    pub collapse: Collapse,
    /// `-s`
    pub strict_filter: bool,
    /// count INFO/AC again from GT (unless `--no-update AC`)
    pub update_ac: bool,
    /// and INFO/AN
    pub update_an: bool,
}

/// Joins records; buffers are kept from one join to the next.
pub(crate) struct Merger {
    pub opts: MergeOpts,
    maps: Vec<Vec<usize>>,
    als: Vec<Vec<u8>>,
    ints: Vec<i32>,
    ints2: Vec<i32>,
    floats: Vec<u32>,
    floats2: Vec<u32>,
    strs: Vec<Vec<u8>>,
    s: Vec<u8>,
}

fn name(hdr: &BcfHeader, key: usize) -> String {
    String::from_utf8_lossy(hdr.tag_name(key).unwrap_or(b"?")).into_owned()
}

fn at(hdr: &BcfHeader, rec: &BcfRecord) -> String {
    let chrom = usize::try_from(rec.rid()).ok().and_then(|r| hdr.contig_name(r)).unwrap_or(b"?");
    format!("{}:{}", String::from_utf8_lossy(chrom), rec.pos() + 1)
}

/// bcftools' `nt_to_upper` (on a signed char: 97 and above, less 32).
#[inline]
fn nt_up(c: u8) -> u8 {
    if (c as i8) < 97 { c } else { c - 32 }
}

/// vcfmerge.c's `alleles_equal`: sequence letters in any case; symbolic
/// alleles and breakend mates exactly.
fn alleles_equal(a: &[u8], b: &[u8]) -> bool {
    if a.first() == Some(&b'<') || b.first() == Some(&b'<') {
        return a == b;
    }
    let mut in_mate = false;
    let mut i = 0;
    while i < a.len() && i < b.len() {
        let (ca, cb) = (a[i], b[i]);
        if in_mate {
            if ca != cb {
                return false;
            }
        } else if nt_up(ca) != nt_up(cb) {
            return false;
        }
        if ca == b'[' || ca == b']' {
            in_mate = !in_mate;
        }
        i += 1;
    }
    a.len() == b.len()
}

/// `strncasecmp(a, b, n) == 0` on C strings.
fn prefix_eq_ci(a: &[u8], b: &[u8], n: usize) -> bool {
    for i in 0..n {
        let (x, y) = (a.get(i).copied().unwrap_or(0), b.get(i).copied().unwrap_or(0));
        if !x.eq_ignore_ascii_case(&y) {
            return false;
        }
        if x == 0 {
            return true;
        }
    }
    true
}

/// vcfmerge.c's `merge_alleles`: the alleles `a` added to `b` (REF first),
/// the shorter REF's alleles extended by the longer REF's end; `map` from
/// `a`'s indexes to `b`'s. False if the REFs don't share a prefix.
fn merge_alleles(a: &[&[u8]], map: &mut Vec<usize>, b: &mut Vec<Vec<u8>>) -> bool {
    map.clear();
    map.resize(a.len(), 0);
    let rl = |s: &[u8]| if s.len() <= 1 { 1 } else { s.len() };
    let (rla, rlb) = (rl(a[0]), rl(&b[0]));
    let first = |s: &[u8]| s.first().copied().unwrap_or(0);
    if a.len() == 2
        && b.len() == 2
        && rla == 1
        && rlb == 1
        && a[1].len() <= 1
        && b[1].len() <= 1
        && nt_up(first(a[0])) == nt_up(first(&b[0]))
        && nt_up(first(a[1])) == nt_up(first(&b[1]))
    {
        map[1] = 1;
        return true;
    }
    if !prefix_eq_ci(a[0], &b[0], rla.min(rlb)) {
        return false;
    }
    if rla > rlb {
        let tail = &a[0][rlb.min(a[0].len())..];
        for x in b.iter_mut() {
            if matches!(x.first(), Some(b'<') | Some(b'*')) {
                continue;
            }
            x.extend_from_slice(tail);
        }
    }
    for i in 1..a.len() {
        let ai: Vec<u8> = if rlb > rla && !matches!(a[i].first(), Some(b'<') | Some(b'*')) {
            let mut v = a[i].to_vec();
            v.extend_from_slice(&b[0][rla.min(b[0].len())..]);
            v
        } else {
            a[i].to_vec()
        };
        match (1..b.len()).find(|&j| alleles_equal(&ai, &b[j])) {
            Some(j) => map[i] = j,
            None => {
                map[i] = b.len();
                b.push(ai);
            }
        }
    }
    true
}

/// vcfmerge.c's `copy_string_field`: field `isrc` of `src` (its first
/// `src_len` bytes) written over field `idst` of `dst` if that is `.` and
/// the source isn't.
pub(crate) fn copy_string_field(src: &[u8], isrc: usize, src_len: usize, dst: &mut Vec<u8>, idst: usize) {
    let g = |s: &[u8], i: usize| s.get(i).copied().unwrap_or(0);
    let (mut ith, mut start) = (0, 0);
    while ith < isrc && start < src_len {
        if g(src, start) == b',' {
            ith += 1;
        }
        start += 1;
    }
    if ith != isrc {
        return;
    }
    let mut end = start;
    while end < src_len && g(src, end) != 0 && g(src, end) != b',' {
        end += 1;
    }
    let n = end - start;
    if n == 1 && g(src, start) == b'.' {
        return;
    }
    let (mut ith, mut sd) = (0, 0);
    while ith < idst && sd < dst.len() {
        if dst[sd] == b',' {
            ith += 1;
        }
        sd += 1;
    }
    if ith != idst {
        return;
    }
    let mut ed = sd;
    while ed < dst.len() && dst[ed] != b',' {
        ed += 1;
    }
    if ed - sd > 1 || g(dst, sd) != b'.' {
        return;
    }
    let field: Vec<u8> = (start..end).map(|i| g(src, i)).collect();
    dst.splice(sd..ed, field);
}

/// `bcf_get_format_char`'s bytes.
fn chars<'a>(l: &BcfRecord<'a>, hdr: &BcfHeader, key: usize) -> Result<&'a [u8], Miss> {
    fmt_chars(l, hdr, key).map(|(b, _)| b)
}

/// bcftools' `ENLARGE_ARRAY`: `nsmpl` blocks of `from` values spread to
/// `to` values each, the new places missing, moving blocks from the last
/// down as bcftools does (so with `to < from` a block overwrites the start
/// of the next).
fn enlarge<T: Num>(v: &mut Vec<T>, nsmpl: usize, from: usize, to: usize) {
    let need = (nsmpl * to).max(nsmpl * from);
    if v.len() < need {
        v.resize(need, T::MISSING);
    }
    for s in (0..nsmpl).rev() {
        v.copy_within(s * from..s * from + from, s * to);
        for k in from..to {
            v[s * to + k] = T::MISSING;
        }
    }
}

/// bcftools' `gt_array_grow_ploidy`: `nsmpl` blocks of `from` values
/// spread to `to`, padded with vector ends.
fn grow_ploidy(v: &mut Vec<i32>, nsmpl: usize, from: usize, to: usize) {
    if v.len() < nsmpl * to {
        v.resize(nsmpl * to, INT32_END);
    }
    for s in (0..nsmpl).rev() {
        for j in (from..to).rev() {
            v[s * to + j] = INT32_END;
        }
        for j in (0..from).rev() {
            v[s * to + j] = v[s * from + j];
        }
    }
}

#[inline]
fn gt_missing(g: i32) -> bool {
    g >> 1 == 0
}

#[inline]
fn gt_allele(g: i32) -> i32 {
    (g >> 1) - 1
}

impl Merger {
    pub fn new(_hdr: &BcfHeader, opts: MergeOpts) -> Merger {
        Merger {
            opts,
            maps: Vec::new(),
            als: Vec::new(),
            ints: Vec::new(),
            ints2: Vec::new(),
            floats: Vec::new(),
            floats2: Vec::new(),
            strs: Vec::new(),
            s: Vec::new(),
        }
    }

    /// Joins `lines` (two or more, at one position) into `dst`.
    pub fn merge(&mut self, hdr: &BcfHeader, lines: &[BcfRecord], dst: &mut Built) -> Result<()> {
        let l0 = &lines[0];
        dst.clear();
        dst.rid = l0.rid();
        dst.pos = l0.pos();
        // QUAL: the highest
        let mut q = FLOAT_MISSING;
        for l in lines {
            let x = l.qual_bits();
            if x == FLOAT_MISSING {
                continue;
            }
            if q == FLOAT_MISSING || f32::from_bits(q) < f32::from_bits(x) {
                q = x;
            }
        }
        dst.qual = q;
        let id_of = |l: &BcfRecord| -> Vec<u8> { if l.id().is_empty() { b".".to_vec() } else { l.id().to_vec() } };
        dst.update_id(&id_of(l0));
        // alleles, and each record's map to them
        while self.maps.len() < lines.len() {
            self.maps.push(Vec::new());
        }
        self.als.clear();
        self.als.extend(l0.alleles().map(|a| a.to_vec()));
        self.maps[0].clear();
        self.maps[0].extend(0..l0.n_allele());
        for (i, l) in lines.iter().enumerate().skip(1) {
            let id = id_of(l);
            if id != b"." {
                dst.add_id(&id);
            }
            let a: Vec<&[u8]> = l.alleles().collect();
            if !merge_alleles(&a, &mut self.maps[i], &mut self.als) {
                bail!("cannot join the records at {}: their REF alleles differ", at(hdr, l0));
            }
        }
        dst.update_alleles(self.als.iter().map(|a| a.as_slice()));
        let n_dst = dst.n_allele();
        // FILTER: the first record's, and the others' added
        let flt = |l: &BcfRecord| -> Vec<i32> { (0..l.filters().len()).filter_map(|i| l.filters().raw_int(i)).collect() };
        let f0 = flt(l0);
        if !f0.is_empty() {
            dst.update_filter(&f0);
        }
        let pass = hdr.tag_id(b"PASS").map_or(-1, |p| p as i32);
        for l in &lines[1..] {
            let f = flt(l);
            for &x in &f {
                if x == pass {
                    if self.opts.strict_filter {
                        dst.update_filter(&f);
                        break;
                    }
                    continue;
                }
                dst.add_filter(x);
            }
        }
        // INFO, as the first record has it
        for f in l0.info() {
            match hdr.info(f.key).map(|d| d.ty) {
                Some(TagType::Integer) => {
                    let mut v = std::mem::take(&mut self.ints);
                    let mut v2 = std::mem::take(&mut self.ints2);
                    let r = self.info_numeric(hdr, lines, f.key, n_dst, &mut v, &mut v2);
                    if let Ok(n) = r {
                        dst.update_info_ints(hdr, f.key as i32, &v[..n]);
                    }
                    (self.ints, self.ints2) = (v, v2);
                    r?;
                }
                Some(TagType::Float) => {
                    let mut v = std::mem::take(&mut self.floats);
                    let mut v2 = std::mem::take(&mut self.floats2);
                    let r = self.info_numeric(hdr, lines, f.key, n_dst, &mut v, &mut v2);
                    if let Ok(n) = r {
                        dst.update_info_floats(hdr, f.key as i32, &v[..n]);
                    }
                    (self.floats, self.floats2) = (v, v2);
                    r?;
                }
                Some(TagType::Flag) => dst.update_info_flag(hdr, f.key as i32, true),
                Some(TagType::String) => self.info_string(hdr, lines, f.key, n_dst, dst)?,
                // no INFO line: htslib's update refuses the key
                None => {}
            }
        }
        // FORMAT, as the first record has it
        let gt_id = hdr.tag_id(b"GT");
        dst.n_sample = l0.n_sample();
        for f in l0.format() {
            if Some(f.key) == gt_id {
                self.genotypes(hdr, lines, f.key, dst)?;
                continue;
            }
            match hdr.format(f.key).map(|d| d.ty) {
                Some(TagType::Integer) => {
                    let mut v = std::mem::take(&mut self.ints);
                    let mut v2 = std::mem::take(&mut self.ints2);
                    let r = self.fmt_numeric(hdr, lines, f.key, n_dst, &mut v, &mut v2);
                    if let Ok(n) = r {
                        dst.update_fmt_ints(hdr, f.key as i32, &v[..n]);
                    }
                    (self.ints, self.ints2) = (v, v2);
                    r?;
                }
                Some(TagType::Float) => {
                    let mut v = std::mem::take(&mut self.floats);
                    let mut v2 = std::mem::take(&mut self.floats2);
                    let r = self.fmt_numeric(hdr, lines, f.key, n_dst, &mut v, &mut v2);
                    if let Ok(n) = r {
                        dst.update_fmt_floats(hdr, f.key as i32, &v[..n]);
                    }
                    (self.floats, self.floats2) = (v, v2);
                    r?;
                }
                None => {}
                _ => self.fmt_string(hdr, lines, f.key, n_dst, dst)?,
            }
        }
        self.update_an_ac(hdr, dst)
    }

    /// `merge_info_numeric`: the values to set, left in `v`; how many.
    fn info_numeric<T: Num>(
        &self,
        hdr: &BcfHeader,
        lines: &[BcfRecord],
        key: usize,
        n_dst: usize,
        v: &mut Vec<T>,
        v2: &mut Vec<T>,
    ) -> Result<usize> {
        let l0 = &lines[0];
        let n0 = l0.n_allele();
        let nv = info_nums(l0, hdr, key, v).map_err(|_| anyhow::anyhow!("INFO/{} at {} cannot be read", name(hdr, key), at(hdr, l0)))?;
        if nv == 0 {
            bail!("INFO/{} at {} has no values, so the records cannot be joined", name(hdr, key), at(hdr, l0));
        }
        let number = hdr.info(key).map_or(TagNumber::Var, |d| d.number);
        let (want0, nvals) = match number {
            TagNumber::A => (n0 - 1, n_dst - 1),
            TagNumber::R => (n0, n_dst),
            TagNumber::G => (n0 * (n0 + 1) / 2, n_dst * (n_dst + 1) / 2),
            _ => return Ok(nv),
        };
        if nv != want0 {
            bail!(
                "INFO/{} at {} has {nv} values where {want0} were expected, so the records cannot be joined",
                name(hdr, key),
                at(hdr, l0)
            );
        }
        enlarge(v, 1, nv, nvals);
        for (i, l) in lines.iter().enumerate().skip(1) {
            let Ok(n2) = info_nums(l, hdr, key, v2) else { continue };
            let ni = l.n_allele();
            let want = match number {
                TagNumber::A => ni - 1,
                TagNumber::R => ni,
                _ => ni * (ni + 1) / 2,
            };
            if n2 != want {
                bail!("cannot join INFO/{} at {}: it has {n2} values where {want} were expected", name(hdr, key), at(hdr, l));
            }
            let map = &self.maps[i];
            match number {
                TagNumber::A => {
                    for k in 0..n2 {
                        v[map[k + 1] - 1] = v2[k];
                    }
                }
                TagNumber::R => {
                    for k in 0..n2 {
                        v[map[k]] = v2[k];
                    }
                }
                _ => {
                    let mut k = 0;
                    for ia in 0..ni {
                        for ib in 0..=ia {
                            v[alleles2gt(map[ia], map[ib])] = v2[k];
                            k += 1;
                        }
                    }
                }
            }
        }
        Ok(nvals)
    }

    /// `merge_info_string`.
    fn info_string(&mut self, hdr: &BcfHeader, lines: &[BcfRecord], key: usize, n_dst: usize, dst: &mut Built) -> Result<()> {
        let number = hdr.info(key).map_or(TagNumber::Var, |d| d.number);
        let raw = |l: &BcfRecord| -> Option<Vec<u8>> {
            l.info().find(|f| f.key == key).map(|f| {
                let b = f.values.as_bytes();
                b[..f.values.len().min(b.len())].to_vec()
            })
        };
        let s = &mut self.s;
        s.clear();
        match number {
            TagNumber::A | TagNumber::R => {
                let jfrom = usize::from(number == TagNumber::A);
                s.push(b'.');
                for _ in jfrom + 1..n_dst {
                    s.extend_from_slice(b",.");
                }
                for (i, l) in lines.iter().enumerate() {
                    let Some(src) = raw(l) else { continue };
                    #[allow(clippy::needless_range_loop)] // bcftools' loops, as they are
                    for j in jfrom..l.n_allele() {
                        copy_string_field(&src, j - jfrom, src.len(), s, self.maps[i][j] - jfrom);
                    }
                }
            }
            TagNumber::G => {
                let ngts = n_dst * (n_dst + 1) / 2;
                s.push(b'.');
                for _ in 1..ngts {
                    s.extend_from_slice(b",.");
                }
                for (i, l) in lines.iter().enumerate() {
                    let Some(src) = raw(l) else { continue };
                    let mut kori = 0;
                    for iori in 0..l.n_allele() {
                        let inew = self.maps[i][iori];
                        #[allow(clippy::needless_range_loop)]
                        for jori in 0..=iori {
                            let knew = alleles2gt(inew, self.maps[i][jori]);
                            copy_string_field(&src, kori, src.len(), s, knew);
                            kori += 1;
                        }
                    }
                }
            }
            _ => {
                let v = info_string(&lines[0], hdr, key)
                    .map_err(|_| anyhow::anyhow!("INFO/{} at {} cannot be read", name(hdr, key), at(hdr, &lines[0])))?;
                s.extend_from_slice(v);
            }
        }
        dst.update_info_str(hdr, key as i32, Some(&self.s));
        Ok(())
    }

    /// `merge_format_genotype`.
    fn genotypes(&mut self, hdr: &BcfHeader, lines: &[BcfRecord], key: usize, dst: &mut Built) -> Result<()> {
        let nsmpl = hdr.samples().len();
        if nsmpl == 0 {
            return Ok(());
        }
        let mut gt = std::mem::take(&mut self.ints);
        let mut gt2 = std::mem::take(&mut self.ints2);
        let r = (|| -> Result<()> {
            let mut ngts = match fmt_nums::<i32>(&lines[0], hdr, key, &mut gt) {
                Ok(n) if n > 0 => n,
                _ => bail!("FORMAT/GT at {} cannot be read, so the records cannot be joined", at(hdr, &lines[0])),
            };
            for (i, l) in lines.iter().enumerate().skip(1) {
                // bcftools divides htslib's return by the samples, an error too
                let ret: i64 = match fmt_nums::<i32>(l, hdr, key, &mut gt2) {
                    Ok(n) => (n * nsmpl) as i64,
                    Err(Miss::NoHeader) => -1,
                    Err(Miss::Type) => -2,
                    Err(Miss::Absent) => -3,
                };
                let ngts2 = ret / nsmpl as i64;
                if ngts2 < 0 {
                    // bcftools 1.25 writes before its buffer here (BCF-12)
                    bail!(
                        "the record at {} has no FORMAT/GT and there are fewer than 4 samples, so the records cannot be joined (bcftools 1.25 corrupts its memory here)",
                        at(hdr, l)
                    );
                }
                let mut ngts2 = ngts2 as usize;
                if ngts2 == 0 {
                    gt2.clear();
                }
                let ploidy_changed = ngts != ngts2;
                if ngts < ngts2 {
                    grow_ploidy(&mut gt, nsmpl, ngts, ngts2);
                    ngts = ngts2;
                }
                if ngts > ngts2 {
                    grow_ploidy(&mut gt2, nsmpl, ngts2, ngts);
                    ngts2 = ngts;
                }
                let map = &self.maps[i];
                for j in 0..nsmpl {
                    let (b, b2) = (j * ngts, j * ngts);
                    for k2 in 0..ngts2 {
                        let g2 = gt2[b2 + k2];
                        if g2 == INT32_END {
                            if ploidy_changed && gt_missing(gt[b + k2]) {
                                gt[b + k2] = INT32_END;
                            }
                            break;
                        }
                        if gt_missing(g2) {
                            continue;
                        }
                        let ial2 = gt_allele(g2);
                        let g = gt[b + k2];
                        if ial2 == 0 && !gt_missing(g) && g != INT32_END {
                            continue;
                        }
                        if ial2 < 0 || ial2 as usize >= map.len() {
                            bail!("cannot join the records at {}: a GT allele {ial2} is out of range", at(hdr, l));
                        }
                        let ial = map[ial2 as usize] as i32;
                        if g == INT32_END || gt_missing(g) || gt_allele(g) == 0 {
                            let phased = g != INT32_END && g & 1 == 1;
                            gt[b + k2] = ((ial + 1) << 1) | i32::from(phased);
                        } else {
                            // the first record has an ALT here: the first free place
                            if let Some(k) = (0..ngts).find(|&k| {
                                let x = gt[b + k];
                                x == INT32_END || gt_missing(x) || gt_allele(x) == 0
                            }) {
                                gt[b + k] = (ial + 1) << 1;
                            }
                        }
                    }
                }
            }
            dst.update_fmt_ints(hdr, key as i32, &gt[..ngts * nsmpl]);
            Ok(())
        })();
        (self.ints, self.ints2) = (gt, gt2);
        r
    }

    /// `merge_format_numeric`: the values to set, left in `v`; how many.
    fn fmt_numeric<T: Num>(
        &self,
        hdr: &BcfHeader,
        lines: &[BcfRecord],
        key: usize,
        n_dst: usize,
        v: &mut Vec<T>,
        v2: &mut Vec<T>,
    ) -> Result<usize> {
        let l0 = &lines[0];
        let nsmpl = hdr.samples().len();
        let nv = fmt_nums(l0, hdr, key, v).map_err(|_| anyhow::anyhow!("FORMAT/{} at {} cannot be read", name(hdr, key), at(hdr, l0)))?;
        if nv == 0 {
            bail!("FORMAT/{} at {} has no values, so the records cannot be joined", name(hdr, key), at(hdr, l0));
        }
        let number = hdr.format(key).map_or(TagNumber::Var, |d| d.number);
        match number {
            TagNumber::A | TagNumber::R => {
                let a = number == TagNumber::A;
                let nvals = if a { n_dst - 1 } else { n_dst };
                enlarge(v, nsmpl, nv, nvals);
                for (i, l) in lines.iter().enumerate().skip(1) {
                    let Ok(n2) = fmt_nums(l, hdr, key, v2) else { continue };
                    let want = if a { l.n_allele() - 1 } else { l.n_allele() };
                    if n2 != want {
                        bail!("cannot join FORMAT/{} at {}: it has {n2} values where {want} were expected", name(hdr, key), at(hdr, l));
                    }
                    let map = &self.maps[i];
                    for j in 0..nsmpl {
                        for k in 0..n2 {
                            let x = v2[j * n2 + k];
                            if x == T::END {
                                break;
                            }
                            let to = if a { map[k + 1] - 1 } else { map[k] };
                            v[j * nvals + to] = x;
                        }
                    }
                }
                Ok(nvals * nsmpl)
            }
            TagNumber::G => {
                let n0 = l0.n_allele();
                let mut diploid = vec![false; nsmpl];
                let mut all_haploid = true;
                if nv > n0 {
                    let nd0 = n0 * (n0 + 1) / 2;
                    for (i, d) in diploid.iter_mut().enumerate() {
                        let k = (0..nv).find(|&k| v[i * nv + k] == T::END).unwrap_or(nv);
                        if k == nd0 {
                            *d = true;
                            all_haploid = false;
                        }
                    }
                }
                let mut nvals = n_dst * (n_dst + 1) / 2;
                enlarge(v, nsmpl, nv, nvals);
                for (i, l) in lines.iter().enumerate().skip(1) {
                    let Ok(n2) = fmt_nums(l, hdr, key, v2) else { continue };
                    let ni = l.n_allele();
                    let ndip = ni * (ni + 1) / 2;
                    if !(n2 == 1 || n2 == ni || n2 == ndip) {
                        bail!("cannot join FORMAT/{} at {}: it has {n2} values per sample", name(hdr, key), at(hdr, l));
                    }
                    let map = &self.maps[i];
                    #[allow(clippy::needless_range_loop)]
                    for j in 0..nsmpl {
                        let (b, b2) = (j * nvals, j * n2);
                        let mut smpl_dip = n2 == ndip;
                        if smpl_dip && (0..n2).find(|&k| v2[b2 + k] == T::END).unwrap_or(n2) != ndip {
                            smpl_dip = false;
                        }
                        if smpl_dip && !diploid[j] {
                            diploid[j] = true;
                            all_haploid = false;
                        }
                        if !smpl_dip {
                            // bcftools reads n_allele values whatever the
                            // sample has: the next samples' values, then
                            // past the values fetched, whatever its buffer
                            // held before (BCF-13); missing here
                            for k in 0..ni {
                                v[b + map[k]] = v2.get(b2 + k).copied().unwrap_or(T::MISSING);
                            }
                        } else {
                            let mut k = 0;
                            for ia in 0..ni {
                                for ib in 0..=ia {
                                    v[b + alleles2gt(map[ia], map[ib])] = v2[b2 + k];
                                    k += 1;
                                }
                            }
                        }
                    }
                }
                if all_haploid {
                    // diploid_to_haploid
                    for i in 1..nsmpl {
                        v.copy_within(i * nvals..i * nvals + n_dst, i * n_dst);
                    }
                    nvals = n_dst;
                } else {
                    for (i, d) in diploid.iter().enumerate() {
                        if !d {
                            v[i * nvals + n_dst] = T::END;
                        }
                    }
                }
                Ok(nvals * nsmpl)
            }
            _ => Ok(nv * nsmpl),
        }
    }

    /// `merge_format_string`.
    fn fmt_string(&mut self, hdr: &BcfHeader, lines: &[BcfRecord], key: usize, n_dst: usize, dst: &mut Built) -> Result<()> {
        let nsmpl = hdr.samples().len();
        let number = hdr.format(key).map_or(TagNumber::Var, |d| d.number);
        let l0 = &lines[0];
        if !matches!(number, TagNumber::A | TagNumber::R | TagNumber::G) {
            let b = chars(l0, hdr, key).map_err(|_| anyhow::anyhow!("FORMAT/{} at {} cannot be read", name(hdr, key), at(hdr, l0)))?;
            dst.update_fmt_chars(hdr, key as i32, b);
            return Ok(());
        }
        while self.strs.len() < nsmpl {
            self.strs.push(Vec::new());
        }
        for s in self.strs.iter_mut() {
            s.clear();
        }
        if number != TagNumber::G {
            let jfrom = usize::from(number == TagNumber::A);
            for s in self.strs.iter_mut().take(nsmpl) {
                s.push(b'.');
                for _ in jfrom + 1..n_dst {
                    s.extend_from_slice(b",.");
                }
            }
            for (i, l) in lines.iter().enumerate() {
                let Ok(b) = chars(l, hdr, key) else { continue };
                let nret = b.len() / nsmpl.max(1);
                for k in 0..nsmpl {
                    let src = &b[k * nret..(k + 1) * nret];
                    for j in jfrom..l.n_allele() {
                        copy_string_field(src, j - jfrom, nret, &mut self.strs[k], self.maps[i][j] - jfrom);
                    }
                }
            }
        } else {
            let b0 = chars(l0, hdr, key).map_err(|_| anyhow::anyhow!("FORMAT/{} at {} cannot be read", name(hdr, key), at(hdr, l0)))?;
            let nret0 = b0.len() / nsmpl.max(1);
            let n0 = l0.n_allele();
            let mut haploid = vec![false; nsmpl];
            for (i, h) in haploid.iter_mut().enumerate() {
                let p = &b0[i * nret0..(i + 1) * nret0];
                let nf = 1 + p.iter().take_while(|&&c| c != 0).filter(|&&c| c == b',').count();
                let nfields = if nf == n0 {
                    *h = true;
                    n_dst
                } else if nf == n0 * (n0 + 1) / 2 {
                    n_dst * (n_dst + 1) / 2
                } else {
                    bail!("FORMAT/{} at {} is neither diploid nor haploid, so the records cannot be joined", name(hdr, key), at(hdr, l0));
                };
                let s = &mut self.strs[i];
                s.push(b'.');
                for _ in 1..nfields {
                    s.extend_from_slice(b",.");
                }
            }
            for (i, l) in lines.iter().enumerate() {
                let Ok(b) = chars(l, hdr, key) else { continue };
                let nret = b.len() / nsmpl.max(1);
                for k in 0..nsmpl {
                    let src = &b[k * nret..(k + 1) * nret];
                    if haploid[k] {
                        for j in 0..l.n_allele() {
                            copy_string_field(src, j, nret, &mut self.strs[k], self.maps[i][j]);
                        }
                    } else {
                        let mut kori = 0;
                        for iori in 0..l.n_allele() {
                            let inew = self.maps[i][iori];
                            for jori in 0..=iori {
                                let knew = alleles2gt(inew, self.maps[i][jori]);
                                copy_string_field(src, kori, nret, &mut self.strs[k], knew);
                                kori += 1;
                            }
                        }
                    }
                }
            }
        }
        let max_len = self.strs.iter().take(nsmpl).map(|s| s.len()).max().unwrap_or(0);
        self.s.clear();
        for s in self.strs.iter().take(nsmpl) {
            self.s.extend_from_slice(s);
            self.s.resize(self.s.len() + max_len - s.len(), 0);
        }
        let v = std::mem::take(&mut self.s);
        dst.update_fmt_chars(hdr, key as i32, &v);
        self.s = v;
        Ok(())
    }

    /// `update_an_ac`: INFO/AN and AC counted from GT, when the record has
    /// them.
    fn update_an_ac(&mut self, hdr: &BcfHeader, dst: &mut Built) -> Result<()> {
        if dst.n_sample == 0 {
            return Ok(());
        }
        let id = |n: &[u8]| hdr.tag_id(n).map(|i| i as i32);
        let (ac_id, an_id) = (id(b"AC"), id(b"AN"));
        let up_ac = self.opts.update_ac && ac_id.is_some_and(|k| dst.has_info(k));
        let up_an = self.opts.update_an && an_id.is_some_and(|k| dst.has_info(k));
        if !up_ac && !up_an {
            return Ok(());
        }
        // bcf_calc_ac from GT
        let Some(gt_id) = id(b"GT") else { return Ok(()) };
        let Some((n, t, b)) = dst.fmt_block(gt_id) else { return Ok(()) };
        let na = dst.n_allele();
        let mut ac = vec![0i32; na];
        let size = match t {
            BT_INT8 => 1,
            BT_INT16 => 2,
            BT_INT32 => 4,
            _ => bail!("FORMAT/GT of a joined record is not stored as integers"),
        };
        for s in 0..dst.n_sample {
            for k in 0..n {
                let p = (s * n + k) * size;
                let (val, end) = match t {
                    BT_INT8 => (b[p] as i8 as i32, b[p] as i8 == i8::MIN + 1),
                    BT_INT16 => {
                        let x = i16::from_le_bytes([b[p], b[p + 1]]);
                        (x as i32, x == i16::MIN + 1)
                    }
                    _ => {
                        let x = i32::from_le_bytes([b[p], b[p + 1], b[p + 2], b[p + 3]]);
                        (x, x == INT32_END)
                    }
                };
                if end {
                    break;
                }
                if gt_missing(val) {
                    continue;
                }
                if (val as u32) >> 1 > na as u32 {
                    bail!("a GT allele ({}) of the joined record is out of range", (val >> 1) - 1);
                }
                ac[((val >> 1) - 1) as usize] += 1;
            }
        }
        if up_an && let Some(k) = an_id {
            let an: i32 = ac.iter().fold(0i32, |a, &x| a.wrapping_add(x));
            dst.update_info_ints(hdr, k, &[an]);
        }
        if up_ac && let Some(k) = ac_id {
            dst.update_info_ints(hdr, k, &ac[1..]);
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn alleles_are_merged_as_vcfmerge_merges_them() {
        // the example in vcfmerge.c
        let mut b: Vec<Vec<u8>> = vec![b"ACGT".to_vec(), b"A".to_vec()];
        let mut map = Vec::new();
        assert!(merge_alleles(&[b"ACG", b"AC", b"A"], &mut map, &mut b));
        assert_eq!(b, [&b"ACGT"[..], b"A", b"ACT", b"AT"]);
        assert_eq!(map, [0, 2, 3]);
        // REF extended the other way
        let mut b: Vec<Vec<u8>> = vec![b"A".to_vec(), b"C".to_vec()];
        assert!(merge_alleles(&[b"AT", b"A"], &mut map, &mut b));
        assert_eq!(b, [&b"AT"[..], b"CT", b"A"]);
        assert_eq!(map, [0, 2]);
        // different REFs
        let mut b: Vec<Vec<u8>> = vec![b"A".to_vec(), b"C".to_vec()];
        assert!(!merge_alleles(&[b"G", b"T"], &mut map, &mut b));
    }

    #[test]
    fn string_fields_fill_only_missing_places() {
        let mut d = b".,.,.".to_vec();
        copy_string_field(b"x,y", 1, 3, &mut d, 2);
        assert_eq!(d, b".,.,y");
        copy_string_field(b"z", 0, 1, &mut d, 2);
        assert_eq!(d, b".,.,y");
        copy_string_field(b".", 0, 1, &mut d, 0);
        assert_eq!(d, b".,.,y");
        copy_string_field(b"", 0, 0, &mut d, 0);
        assert_eq!(d, b",.,y");
    }
}
