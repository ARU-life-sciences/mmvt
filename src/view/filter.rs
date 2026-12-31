//! `subset_vcf` of bcftools 1.25's vcfview.c, record by record: allele
//! counts, variant types, AC and AF thresholds, genotypes, sample
//! subsetting, AC/AN updates and allele trimming, in vcfview's order.

use super::rec::{EditRec, push_cstr};
use super::targets::Targets;
use super::{AlleleKind, GtSelect, Keep, VarTypes};
use crate::bcf::{BT_INT8, BT_INT16, BT_INT32, BcfHeader, BcfRecord};
use anyhow::{Result, bail};
use std::sync::atomic::{AtomicBool, Ordering};

pub(crate) const VCF_REF: u32 = 0;
pub(crate) const VCF_SNP: u32 = 1;
pub(crate) const VCF_MNP: u32 = 2;
pub(crate) const VCF_INDEL: u32 = 4;
pub(crate) const VCF_OTHER: u32 = 8;
pub(crate) const VCF_BND: u32 = 16;
pub(crate) const VCF_OVERLAP: u32 = 32;
pub(crate) const VCF_INS: u32 = 64;
pub(crate) const VCF_DEL: u32 = 128;

/// bcf_calc_ac's "printed only once" warning, once per process as there.
pub(crate) static AC_WARNED: AtomicBool = AtomicBool::new(false);

/// A byte of a C string (0 past its end), as htslib reads alleles.
#[inline]
fn c(s: &[u8], i: usize) -> u8 {
    s.get(i).copied().unwrap_or(0)
}

/// `bcf_set_variant_type` for one ALT against REF (C strings).
pub(crate) fn variant_type(r: &[u8], a: &[u8]) -> u32 {
    if c(a, 1) == 0 {
        match c(a, 0) {
            b'*' => return VCF_OVERLAP,
            b'.' => return VCF_REF,
            _ => {}
        }
        if c(r, 1) == 0 {
            if c(r, 0) == c(a, 0) || c(a, 0) == b'X' {
                return VCF_REF;
            }
            return VCF_SNP;
        }
    }
    if c(a, 0) == b'<' {
        if (c(a, 1) == b'X' || c(a, 1) == b'*') && c(a, 2) == b'>' {
            return VCF_REF;
        }
        if &a[1.min(a.len())..] == b"NON_REF>" {
            return VCF_REF;
        }
        return VCF_OTHER;
    }
    if matches!(c(a, 0), b']' | b'[' | b'.') {
        return VCF_BND;
    }
    let up = |x: u8| x.to_ascii_uppercase();
    let (mut ri, mut ai) = (0usize, 0usize);
    while c(r, ri) != 0 && c(a, ai) != 0 && up(c(r, ri)) == up(c(a, ai)) {
        ri += 1;
        ai += 1;
    }
    if c(a, ai) != 0 && c(r, ri) == 0 {
        let last = a[a.len() - 1];
        if matches!(last, b']' | b'[' | b'.') {
            return VCF_BND;
        }
        return VCF_INDEL | VCF_INS;
    } else if c(r, ri) != 0 && c(a, ai) == 0 {
        return VCF_INDEL | VCF_DEL;
    } else if c(r, ri) == 0 && c(a, ai) == 0 {
        return VCF_REF;
    }
    let mut re = r.len() - 1;
    let mut ae = a.len() - 1;
    if matches!(a[ae], b']' | b'[' | b'.') {
        return VCF_BND;
    }
    while re > ri && ae > ai && up(r[re]) == up(a[ae]) {
        re -= 1;
        ae -= 1;
    }
    if ae == ai {
        if re == ri {
            return VCF_SNP;
        }
        if up(r[re]) == up(a[ae]) {
            return VCF_INDEL | VCF_DEL;
        }
        return VCF_OTHER;
    } else if re == ri {
        if up(r[re]) == up(a[ae]) {
            return VCF_INDEL | VCF_INS;
        }
        return VCF_OTHER;
    }
    if re - ri == ae - ai { VCF_MNP } else { VCF_OTHER }
}

/// The record's variant type (`bcf_set_variant_types`): the types of its
/// ALTs or'ed, from the alleles as C strings.
pub(crate) fn record_type<'a>(mut alleles: impl Iterator<Item = &'a [u8]>, buf: &mut Vec<u8>) -> u32 {
    buf.clear();
    let Some(r) = alleles.next() else { return VCF_REF };
    push_cstr(buf, r);
    let rl = buf.len();
    let mut t = 0;
    for a in alleles {
        buf.truncate(rl);
        push_cstr(buf, a);
        let (r, a) = buf.split_at(rl);
        t |= variant_type(r, a);
    }
    t
}

/// vcfview's `has_vtype`.
fn has_vtype(t: u32, f: &VarTypes) -> bool {
    (f.refs && t == VCF_REF) || (f.mask != 0 && f.mask & t != 0)
}

/// A value of a typed integer array, sign-extended as htslib's `le_to_i*`.
#[inline]
pub(crate) fn int_at(ty: u8, d: &[u8], i: usize) -> i32 {
    match ty {
        BT_INT8 => d[i] as i8 as i32,
        BT_INT16 => i16::from_le_bytes([d[2 * i], d[2 * i + 1]]) as i32,
        _ => i32::from_le_bytes([d[4 * i], d[4 * i + 1], d[4 * i + 2], d[4 * i + 3]]),
    }
}

/// `bcf_calc_ac`'s count over GT values of `w` bytes (`n` a sample, read by
/// `get`) into `ac`; the first allele number past `na`, and its sample, if
/// there is one (counted up to it).
#[inline(always)]
fn count_alleles(
    d: &[u8],
    w: usize,
    n: usize,
    n_sample: usize,
    na: usize,
    ac: &mut [i32],
    get: impl Fn(&[u8]) -> i32,
) -> Option<(i32, usize)> {
    let end = match w {
        1 => -127,
        2 => -32767,
        _ => i32::MIN + 1,
    };
    if n == 0 {
        return None;
    }
    for (s, smp) in d.chunks_exact(n * w).take(n_sample).enumerate() {
        for b in smp.chunks_exact(w) {
            let v = get(b);
            if v == end {
                break;
            }
            if v >> 1 == 0 {
                continue;
            }
            if (v as u32 >> 1) as usize > na {
                return Some((v, s));
            }
            ac[((v >> 1) - 1) as usize] += 1;
        }
    }
    None
}

/// The vector-end value of an integer type, sign-extended.
#[inline]
fn int_end(ty: u8) -> i32 {
    match ty {
        BT_INT8 => -127,
        BT_INT16 => -32767,
        _ => i32::MIN + 1,
    }
}

/// `bcf_gt_type`'s classes.
#[derive(Clone, Copy, PartialEq, Eq)]
enum GtClass {
    Unknown,
    Het,
    Hom,
}

/// `bcf_gt_type` for sample `s` of a GT field (`ty`, `n` values a sample).
fn gt_class(ty: u8, n: usize, d: &[u8], s: usize) -> GtClass {
    let (mut nals, mut has_ref, mut has_alt, mut ial) = (0, false, 0, 0);
    let end = int_end(ty);
    for i in 0..n {
        let v = int_at(ty, d, s * n + i);
        if v == end {
            break;
        }
        if v >> 1 == 0 {
            return GtClass::Unknown;
        }
        let tmp = v >> 1;
        if tmp > 1 {
            if ial == 0 {
                ial = tmp;
                has_alt = 1;
            } else if tmp != ial {
                if tmp < ial {
                    ial = tmp;
                }
                has_alt = 2;
            }
        } else {
            has_ref = true;
        }
        nals += 1;
    }
    if nals == 0 {
        return GtClass::Unknown;
    }
    if nals == 1 {
        return GtClass::Hom; // haploid: GT_HAPL_R or GT_HAPL_A
    }
    if !has_ref {
        return if has_alt == 1 { GtClass::Hom } else { GtClass::Het };
    }
    if has_alt == 0 { GtClass::Hom } else { GtClass::Het }
}

/// What [`Plan::keep`] decided.
pub(crate) enum Kept {
    Drop,
    /// the record as it came
    Same,
    /// the record edited, in the scratch's [`EditRec`]
    Edited,
    /// the record's sites alone, without samples or FORMAT (`-G` with
    /// nothing else to do: what [`EditRec`] would write, made directly)
    Sites,
}

/// A thread's buffers.
#[derive(Default)]
pub(crate) struct Scratch {
    pub er: EditRec,
    ac: Vec<i32>,
    ac_sub: Vec<i32>,
    alleles: Vec<u8>,
    pub warnings: Vec<String>,
    /// the `-i`/`-e` expression's state, made at the first record
    flt: Option<crate::expr::FilterState>,
}

/// vcfview's settings, resolved against the header.
pub(crate) struct Plan {
    /// the input header, with AC and AN added when they are updated
    pub hdr: BcfHeader,
    /// the header of the samples kept (`-s`, `-S`)
    pub sub: Option<BcfHeader>,
    /// the header without samples (`-G`, or no sample kept)
    pub null: Option<BcfHeader>,
    pub imap: Vec<usize>,
    pub sites_only: bool,
    pub calc_ac: bool,
    pub update_info: bool,
    pub min_alleles: i32,
    pub max_alleles: i32,
    pub known: bool,
    pub novel: bool,
    pub include: Option<VarTypes>,
    pub exclude: Option<VarTypes>,
    pub min_ac: Option<(i32, AlleleKind)>,
    pub max_ac: Option<(i32, AlleleKind)>,
    pub min_af: Option<(f32, AlleleKind)>,
    pub max_af: Option<(f32, AlleleKind)>,
    pub private: Option<Keep>,
    pub uncalled: Option<Keep>,
    pub phased: Option<Keep>,
    pub genotype: Option<GtSelect>,
    pub trim_alts: bool,
    pub trim_unseen: u8,
    /// FILTER numbers of `-f` (-1 for `.`); None: no filtering
    pub filter_ids: Option<Vec<i32>>,
    pub targets: Option<Targets>,
    /// `-i`/`-e`: the expression, and whether it excludes
    pub filter: Option<(crate::expr::Filter, bool)>,
    /// whether anything past the allele, ID and type checks is needed
    deep: bool,
    /// whether that is only dropping the samples ([`Kept::Sites`])
    sites_alone: bool,
}

/// Dictionary numbers htslib looks up by name for each record, in the
/// header the records are read with ([`Plan::hdr`] plus the lines htslib
/// assumes for names it lacks, which can define GT, AC or AN part way).
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct Ids {
    ac: Option<i32>,
    an: Option<i32>,
    /// GT by name (bcf_calc_ac's lookup)
    gt_any: Option<i32>,
    /// GT defined as FORMAT (bcf_get_fmt's lookup)
    gt_fmt: Option<i32>,
    /// AC and AN as INFO tags
    ac_info: Option<usize>,
    an_info: Option<usize>,
    /// GT, and GT as a FORMAT tag, in the header the steps after
    /// subsetting use ([`Plan::cur_hdr`])
    cur_gt_any: Option<i32>,
    cur_gt_fmt: Option<i32>,
}

impl Plan {
    /// Works out what the settings need; call once the headers are final.
    pub fn finish(&mut self) {
        self.deep = self.calc_ac
            || !self.imap.is_empty()
            || self.sites_only
            || self.genotype.is_some()
            || self.phased.is_some()
            || self.trim_alts
            || self.trim_unseen > 0;
        self.sites_alone = self.sites_only
            && !self.calc_ac
            && self.imap.is_empty()
            && self.genotype.is_none()
            && self.phased.is_none()
            && !self.trim_alts
            && self.trim_unseen == 0
            && self.private.is_none()
            && self.uncalled.is_none()
            && self.min_ac.is_none()
            && self.max_ac.is_none()
            && self.min_af.is_none()
            && self.max_af.is_none();
    }

    /// The numbers [`Plan::keep`] needs, in `h` (the header records are
    /// read with).
    pub fn ids(&self, h: &BcfHeader) -> Ids {
        let c = self.cur_hdr(h);
        Ids {
            ac: h.tag_id(b"AC").map(|x| x as i32),
            an: h.tag_id(b"AN").map(|x| x as i32),
            gt_any: h.tag_id(b"GT").map(|x| x as i32),
            gt_fmt: h.tag_id(b"GT").filter(|&g| h.format(g).is_some()).map(|x| x as i32),
            ac_info: h.tag_id(b"AC").filter(|&i| h.info(i).is_some()),
            an_info: h.tag_id(b"AN").filter(|&i| h.info(i).is_some()),
            cur_gt_any: c.tag_id(b"GT").map(|x| x as i32),
            cur_gt_fmt: c.tag_id(b"GT").filter(|&g| c.format(g).is_some()).map(|x| x as i32),
        }
    }

    /// Whether records are subset or stripped of their samples (`-s`, `-S`,
    /// `-G`), which bcftools writes with a header of their own.
    pub fn subsets(&self) -> bool {
        self.sub.is_some() || self.null.is_some()
    }

    #[allow(clippy::too_many_arguments)]
    pub fn new(hdr: BcfHeader) -> Plan {
        Plan {
            hdr,
            sub: None,
            null: None,
            imap: Vec::new(),
            sites_only: false,
            calc_ac: false,
            update_info: true,
            min_alleles: 0,
            max_alleles: 0,
            known: false,
            novel: false,
            include: None,
            exclude: None,
            min_ac: None,
            max_ac: None,
            min_af: None,
            max_af: None,
            private: None,
            uncalled: None,
            phased: None,
            genotype: None,
            trim_alts: false,
            trim_unseen: 0,
            filter_ids: None,
            targets: None,
            deep: false,
            sites_alone: false,
            filter: None,
        }
    }

    /// The header records are written with.
    pub fn out_hdr(&self) -> &BcfHeader {
        self.null.as_ref().or(self.sub.as_ref()).unwrap_or(&self.hdr)
    }

    /// The header the sample-reading steps after subsetting use: htslib
    /// passes the input header to some of them, which reads past the
    /// samples kept (docs/divergences.md); mmvt passes the subset one.
    /// `h` is the header records are read with.
    fn cur_hdr<'h>(&'h self, h: &'h BcfHeader) -> &'h BcfHeader {
        self.sub.as_ref().unwrap_or(h)
    }

    /// The synced reader's checks: `-f` and the targets (`h`: the header
    /// records are read with).
    pub fn reader_keeps(&self, h: &BcfHeader, rec: &BcfRecord) -> bool {
        if let Some(ids) = &self.filter_ids {
            let f = rec.filters();
            if f.is_empty() {
                if !ids.iter().any(|&x| x < 0) {
                    return false;
                }
            } else if !(0..f.len()).any(|i| {
                let k = f.raw_int(i).unwrap_or(i32::MIN);
                ids.contains(&k)
            }) {
                return false;
            }
        }
        if let Some(t) = &self.targets
            && !t.keeps(rec, h)
        {
            return false;
        }
        true
    }

    /// Whether to write `rec` (read with header `h`, [`Plan::hdr`] plus
    /// the lines htslib assumes, whose numbers are `ids`), and how: as it
    /// is, or as edited in `s.er`.
    pub fn keep(&self, h: &BcfHeader, ids: &Ids, rec: &BcfRecord, s: &mut Scratch) -> Result<Kept> {
        if !self.reader_keeps(h, rec) {
            return Ok(Kept::Drop);
        }
        let n_allele = rec.n_allele() as i32;
        if self.min_alleles != 0 && n_allele < self.min_alleles {
            return Ok(Kept::Drop);
        }
        if self.max_alleles != 0 && n_allele > self.max_alleles {
            return Ok(Kept::Drop);
        }
        if self.novel || self.known {
            let id = rec.id();
            let id = &id[..memchr::memchr(0, id).unwrap_or(id.len())];
            let dot = id.is_empty() || id == b".";
            if self.novel && !dot {
                return Ok(Kept::Drop);
            }
            if self.known && dot {
                return Ok(Kept::Drop);
            }
        }
        if self.include.is_some() || self.exclude.is_some() {
            let t = record_type(rec.alleles(), &mut s.alleles);
            if let Some(f) = &self.include
                && !has_vtype(t, f)
            {
                return Ok(Kept::Drop);
            }
            if let Some(f) = &self.exclude
                && has_vtype(t, f)
            {
                return Ok(Kept::Drop);
            }
        }
        if let Some((f, exclude)) = &self.filter {
            let st = s.flt.get_or_insert_with(|| f.state());
            let pass = f.test(rec, h, st)?;
            s.warnings.extend(st.take_warnings());
            if pass == *exclude {
                return Ok(Kept::Drop);
            }
        }
        if !self.deep {
            return Ok(Kept::Same);
        }
        if self.sites_alone {
            return Ok(Kept::Sites);
        }
        s.er.load(rec);
        if self.deep_keep(h, ids, s)? { Ok(Kept::Edited) } else { Ok(Kept::Drop) }
    }

    fn deep_keep(&self, h: &BcfHeader, ids: &Ids, s: &mut Scratch) -> Result<bool> {
        let er = &mut s.er;
        let na = er.n_allele();
        s.ac.clear();
        s.ac.resize(na.max(1), 0);
        let (mut an, mut non_ref_ac) = (0i32, 0i32);
        if self.calc_ac {
            self.calc_ac_info_gt(h, ids, er, &mut s.ac, &mut s.warnings)?;
            for &x in &s.ac[1..na.max(1)] {
                non_ref_ac = non_ref_ac.wrapping_add(x);
            }
            for &x in &s.ac[..na] {
                an = an.wrapping_add(x);
            }
        }
        let mut update_ac = self.calc_ac;
        if !self.imap.is_empty() {
            er.subset(&self.imap);
            if self.calc_ac && ids.gt_fmt.and_then(|g| er.fmt_index(g)).is_none() {
                update_ac = false;
            }
            if update_ac {
                s.ac_sub.clear();
                s.ac_sub.resize(na.max(1), 0);
                self.count_gt(h, ids, er, &mut s.ac_sub)?;
                an = 0;
                let mut non_ref_sub = 0i32;
                for i in 0..na {
                    s.ac[i] = s.ac_sub[i];
                    an = an.wrapping_add(s.ac_sub[i]);
                }
                for &x in &s.ac_sub[1..na.max(1)] {
                    non_ref_sub = non_ref_sub.wrapping_add(x);
                }
                let private = non_ref_sub > 0 && non_ref_ac == non_ref_sub;
                match self.private {
                    Some(Keep::Only) if !private => return Ok(false),
                    Some(Keep::Exclude) if private => return Ok(false),
                    _ => {}
                }
                non_ref_ac = non_ref_sub;
            }
        }
        if let Some(sel) = self.genotype
            && let Some(i) = ids.gt_fmt.and_then(|g| er.fmt_index(g))
        {
            let e = er.fmt[i];
            let d = er.fmt_bytes(&e);
            if !matches!(e.ty, BT_INT8 | BT_INT16 | BT_INT32) {
                bail!("unexpected type {} of FORMAT/GT", e.ty);
            }
            let (mut nhet, mut nhom, mut nmiss) = (false, false, false);
            // htslib loops over the input header's samples, past those kept
            // after -s (docs/divergences.md); mmvt over the record's
            for smp in 0..er.n_sample {
                match gt_class(e.ty, e.n, d, smp) {
                    GtClass::Het => {
                        if sel == GtSelect::NoHet {
                            return Ok(false);
                        }
                        nhet = true;
                    }
                    GtClass::Unknown => {
                        if sel == GtSelect::NoMissing {
                            return Ok(false);
                        }
                        nmiss = true;
                    }
                    GtClass::Hom => {
                        if sel == GtSelect::NoHom {
                            return Ok(false);
                        }
                        nhom = true;
                    }
                }
            }
            match sel {
                GtSelect::Hom if !nhom => return Ok(false),
                GtSelect::Het if !nhet => return Ok(false),
                GtSelect::Missing if !nmiss => return Ok(false),
                _ => {}
            }
        }
        let ac = &s.ac;
        let (mut minor, mut major) = (0i32, 0i32);
        if self.calc_ac {
            minor = ac[0];
            major = ac[0];
            for &x in &ac[1..na.max(1)] {
                minor = minor.min(x);
                major = major.max(x);
            }
        }
        let nonmajor = an.wrapping_sub(major);
        let alt1 = if na >= 2 { ac[1] } else { 0 };
        if let Some((v, k)) = self.min_ac
            && v != -1
        {
            let drop = match k {
                AlleleKind::NonRef => v > non_ref_ac,
                AlleleKind::Minor => v > minor,
                AlleleKind::Alt1 => na < 2 || v > alt1,
                AlleleKind::Major => v > major,
                AlleleKind::NonMajor => v > nonmajor,
            };
            if drop {
                return Ok(false);
            }
        }
        if let Some((v, k)) = self.max_ac
            && v != -1
        {
            let drop = match k {
                AlleleKind::NonRef => v < non_ref_ac,
                AlleleKind::Minor => v < minor,
                AlleleKind::Alt1 => na >= 2 && v < alt1,
                AlleleKind::Major => v < major,
                AlleleKind::NonMajor => v < nonmajor,
            };
            if drop {
                return Ok(false);
            }
        }
        let fr = |x: i32| x as f64 / an as f64;
        if let Some((v, k)) = self.min_af
            && v != -1.0
        {
            if an == 0 {
                return Ok(false);
            }
            let v = v as f64;
            let drop = match k {
                AlleleKind::NonRef => v > fr(non_ref_ac),
                AlleleKind::Minor => v > fr(minor),
                AlleleKind::Alt1 => na < 2 || v > fr(alt1),
                AlleleKind::Major => v > fr(major),
                AlleleKind::NonMajor => v > fr(nonmajor),
            };
            if drop {
                return Ok(false);
            }
        }
        if let Some((v, k)) = self.max_af
            && v != -1.0
        {
            if an == 0 {
                return Ok(false);
            }
            let v = v as f64;
            let drop = match k {
                AlleleKind::NonRef => v < fr(non_ref_ac),
                AlleleKind::Minor => v < fr(minor),
                AlleleKind::Alt1 => na >= 2 && v < fr(alt1),
                AlleleKind::Major => v < fr(major),
                AlleleKind::NonMajor => v < fr(nonmajor),
            };
            if drop {
                return Ok(false);
            }
        }
        match self.uncalled {
            Some(Keep::Only) if an > 0 => return Ok(false),
            Some(Keep::Exclude) if an == 0 => return Ok(false),
            _ => {}
        }
        if update_ac && self.update_info {
            match ids.ac_info {
                Some(id) => er.update_info_int_id(h, id, b"AC", &s.ac[1..na.max(1)]),
                None => er.update_info_int(h, b"AC", &s.ac[1..na.max(1)])?,
            }
            match ids.an_info {
                Some(id) => er.update_info_int_id(h, id, b"AN", &[an]),
                None => er.update_info_int(h, b"AN", &[an])?,
            }
        }
        if self.trim_alts {
            self.trim_alleles(self.cur_hdr(h), ids, er)?;
        }
        if self.trim_unseen > 0
            && (er.n_allele() > 2 || self.trim_unseen > 1)
            && let Some(i) = unseen_allele(er)
        {
            let mut rm = vec![false; er.n_allele()];
            rm[i] = true;
            // bcftools passes the input header here, which fails after a
            // subset (BCF-11, docs/view.md); this is the header in use
            er.remove_alleles(self.cur_hdr(h), &rm)?;
        }
        if let Some(p) = self.phased {
            let all = self.all_phased(ids, er)?;
            match p {
                Keep::Only if !all => return Ok(false),
                Keep::Exclude if all => return Ok(false),
                _ => {}
            }
        }
        if self.sites_only {
            er.subset(&[]);
        }
        Ok(true)
    }

    /// `bcf_calc_ac(hdr, line, ac, BCF_UN_INFO|BCF_UN_FMT)`: from INFO/AC
    /// and AN when both are there, else from GT.
    fn calc_ac_info_gt(&self, h: &BcfHeader, ids: &Ids, er: &EditRec, ac: &mut [i32], warnings: &mut Vec<String>) -> Result<()> {
        let na = er.n_allele();
        if let (Some(an_id), Some(ac_id)) = (ids.an, ids.ac) {
            let mut an: i32 = -1;
            let mut acf = None;
            for e in er.info.iter().filter(|e| e.live) {
                if e.key == an_id {
                    an = info_v1(e.ty, e.n, er.info_bytes(e));
                } else if e.key == ac_id {
                    acf = Some(*e);
                }
            }
            if an >= 0
                && let Some(e) = acf
            {
                if e.n != na.wrapping_sub(1) {
                    if !AC_WARNED.swap(true, Ordering::Relaxed) {
                        warnings.push(format!(
                            "Incorrect number of AC fields at {}:{}. (This message is printed only once.)",
                            String::from_utf8_lossy(
                                usize::try_from(er.rid).ok().and_then(|r| h.contig_name(r)).unwrap_or(b"?")
                            ),
                            er.pos + 1
                        ));
                    }
                    return Ok(());
                }
                if !matches!(e.ty, BT_INT8 | BT_INT16 | BT_INT32) {
                    bail!("unexpected type {} of INFO/AC at {}", e.ty, self.at(h, er));
                }
                let d = er.info_bytes(&e);
                let mut nac = 0i32;
                for i in 0..e.n {
                    let v = int_at(e.ty, d, i);
                    ac[i + 1] = v;
                    nac = nac.wrapping_add(v);
                }
                if an < nac {
                    bail!("incorrect AN/AC counts at {}", self.at(h, er));
                }
                ac[0] = an.wrapping_sub(nac);
                return Ok(());
            }
        }
        let Some(gt) = ids.gt_any else { return Ok(()) };
        self.count_gt_key(h, er, gt, ac)
    }

    /// `bcf_calc_ac(.., BCF_UN_FMT)`: allele counts from GT.
    fn count_gt(&self, h: &BcfHeader, ids: &Ids, er: &EditRec, ac: &mut [i32]) -> Result<()> {
        let Some(gt) = ids.cur_gt_any else { return Ok(()) };
        self.count_gt_key(h, er, gt, ac)
    }

    fn count_gt_key(&self, h: &BcfHeader, er: &EditRec, gt: i32, ac: &mut [i32]) -> Result<()> {
        let Some(i) = er.fmt_index(gt) else { return Ok(()) };
        let e = er.fmt[i];
        if !matches!(e.ty, BT_INT8 | BT_INT16 | BT_INT32) {
            bail!("unexpected type {} of FORMAT/GT at {}", e.ty, self.at(h, er));
        }
        let d = er.fmt_bytes(&e);
        let na = er.n_allele();
        // the loop made for each width
        let bad = match e.ty {
            BT_INT8 => count_alleles(d, 1, e.n, er.n_sample, na, ac, |b| b[0] as i8 as i32),
            BT_INT16 => count_alleles(d, 2, e.n, er.n_sample, na, ac, |b| i16::from_le_bytes([b[0], b[1]]) as i32),
            _ => count_alleles(d, 4, e.n, er.n_sample, na, ac, |b| i32::from_le_bytes([b[0], b[1], b[2], b[3]])),
        };
        if let Some((v, s)) = bad {
            bail!("incorrect allele (\"{}\") in sample {} at {}", (v >> 1) - 1, s + 1, self.at(h, er));
        }
        Ok(())
    }

    /// `bcf_trim_alleles`: removes the ALTs no genotype has.
    /// `h` is the header in use ([`Plan::cur_hdr`]).
    fn trim_alleles(&self, h: &BcfHeader, ids: &Ids, er: &mut EditRec) -> Result<()> {
        let Some(gt) = ids.cur_gt_fmt else { return Ok(()) };
        let Some(i) = er.fmt_index(gt) else { return Ok(()) };
        let e = er.fmt[i];
        if !matches!(e.ty, BT_INT8 | BT_INT16 | BT_INT32) {
            bail!("unexpected GT type {} at {}", e.ty, self.at(h, er));
        }
        let na = er.n_allele();
        // counts and the alleles to remove, on the stack for up to 16 alleles
        let (mut small_ac, mut small_rm) = ([0u32; 16], [false; 16]);
        let (mut big_ac, mut big_rm) = (Vec::new(), Vec::new());
        let (ac, rm): (&mut [u32], &mut [bool]) = if na <= 16 {
            (&mut small_ac[..na], &mut small_rm[..na])
        } else {
            big_ac.resize(na, 0);
            big_rm.resize(na, false);
            (&mut big_ac, &mut big_rm)
        };
        {
            let d = er.fmt_bytes(&e);
            let end = int_end(e.ty);
            for s in 0..er.n_sample {
                for j in 0..e.n {
                    let v = int_at(e.ty, d, s * e.n + j);
                    if v == end {
                        break;
                    }
                    if v >> 1 == 0 {
                        continue;
                    }
                    let al = (v >> 1) - 1;
                    // htslib also indexes below 0 here (undefined): an error
                    if al < 0 || al as usize >= na {
                        bail!("allele index is out of bounds at {}; could not trim alleles", self.at(h, er));
                    }
                    ac[al as usize] += 1;
                }
            }
        }
        for i in 1..na {
            rm[i] = ac[i] == 0;
        }
        if rm.iter().any(|&x| x) {
            er.remove_alleles(h, rm).map_err(|e| e.context(format!("could not trim alleles at {}", self.at(h, er))))?;
        }
        Ok(())
    }

    /// vcfview's `bcf_all_phased`.
    fn all_phased(&self, ids: &Ids, er: &EditRec) -> Result<bool> {
        let Some(i) = ids.gt_fmt.and_then(|g| er.fmt_index(g)) else { return Ok(true) };
        let e = er.fmt[i];
        if !matches!(e.ty, BT_INT8 | BT_INT16 | BT_INT32) {
            bail!("unexpected type {} of FORMAT/GT", e.ty);
        }
        let d = er.fmt_bytes(&e);
        let end = int_end(e.ty);
        for s in 0..er.n_sample {
            let mut phased = false;
            for j in 0..e.n {
                let v = int_at(e.ty, d, s * e.n + j);
                if e.n == 1 || (v == end && j == 1) {
                    phased = true;
                    break;
                }
                if v == end {
                    break;
                }
                if v >> 1 == 0 {
                    continue;
                }
                if v & 1 != 0 {
                    phased = true;
                    break;
                }
            }
            if !phased {
                return Ok(false);
            }
        }
        Ok(true)
    }

    fn at(&self, h: &BcfHeader, er: &EditRec) -> String {
        let chrom = usize::try_from(er.rid).ok().and_then(|r| h.contig_name(r)).unwrap_or(b"?");
        format!("{}:{}", String::from_utf8_lossy(chrom), er.pos + 1)
    }
}

/// htslib's `v1.i` of an INFO field read as an int: its single value
/// (a float's bits, a character's byte), or 0 unless it has one.
fn info_v1(ty: u8, n: usize, d: &[u8]) -> i32 {
    if n != 1 {
        return 0;
    }
    match ty {
        BT_INT8 | crate::bcf::BT_CHAR => d[0] as i8 as i32,
        BT_INT16 => i16::from_le_bytes([d[0], d[1]]) as i32,
        BT_INT32 | crate::bcf::BT_FLOAT => i32::from_le_bytes([d[0], d[1], d[2], d[3]]),
        crate::bcf::BT_INT64 => i64::from_le_bytes(d[..8].try_into().expect("8")) as i32,
        _ => 0,
    }
}

/// bcftools' `get_unseen_allele`: the first ALT that is `<*>`,
/// `<NON_REF>` or `<X>`.
fn unseen_allele(er: &EditRec) -> Option<usize> {
    (1..er.n_allele()).find(|&i| matches!(er.allele(i), b"<*>" | b"<NON_REF>" | b"<X>"))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn variant_types_as_htslib() {
        let t = |r: &str, a: &str| variant_type(r.as_bytes(), a.as_bytes());
        assert_eq!(t("A", "G"), VCF_SNP);
        assert_eq!(t("A", "A"), VCF_REF);
        assert_eq!(t("A", "X"), VCF_REF);
        assert_eq!(t("A", "*"), VCF_OVERLAP);
        assert_eq!(t("A", "."), VCF_REF);
        assert_eq!(t("A", "<DEL>"), VCF_OTHER);
        assert_eq!(t("A", "<*>"), VCF_REF);
        assert_eq!(t("A", "<NON_REF>"), VCF_REF);
        assert_eq!(t("A", "AT"), VCF_INDEL | VCF_INS);
        assert_eq!(t("AT", "A"), VCF_INDEL | VCF_DEL);
        assert_eq!(t("AC", "GT"), VCF_MNP);
        assert_eq!(t("ACG", "GT"), VCF_OTHER);
        assert_eq!(t("A", "A[chr1:5["), VCF_BND);
        assert_eq!(t("A", "]chr1:5]A"), VCF_BND);
        assert_eq!(t("A", "A."), VCF_BND);
        assert_eq!(t("ac", "AG"), VCF_SNP);
        assert_eq!(t("ACGT", "AT"), VCF_INDEL | VCF_DEL);
        assert_eq!(t("ACGT", "TCGA"), VCF_MNP);
    }
}
