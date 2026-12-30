//! `bcftools norm -a`: complex records decomposed into their parts, as
//! bcftools 1.25's `_abuf_split()` (abuf.c) does it.
//!
//! Each ALT is cut into atoms: after the bases REF and ALT share at the
//! end are trimmed, every base that differs is an SNV, and the indel at the
//! end of the shorter allele is one more, anchored on the base before it.
//! There is no alignment. The atoms of all ALTs are sorted by position, REF
//! and ALT (case aside), and each distinct one becomes a biallelic record.
//! A table says what each old ALT becomes in each new record: the record's
//! ALT (1), REF (0), or, where the old ALT holds another atom over the same
//! bases, `*` (2; missing with `--atom-overlaps .`). A record any other
//! atom touches gets the `*` ALT. INFO and FORMAT fields are cut down to
//! the new record's alleles (Number=A, R and G), or copied; QS and AD values
//! of the other old ALTs that hold the same atom are added in. Each record is
//! built through htslib's `bcf_update_*` calls ([`Built`]).
//!
//! Only records with two or more alleles, all of them A, C, G, T or N
//! ([`atomizable`]), are rebuilt (all of those, even plain SNVs); the rest
//! pass as they are.

use super::merge::copy_string_field;
use super::rec::{Built, Miss, Num, fmt_chars, fmt_nums, info_nums, info_string};
use super::split::alleles2gt;
use crate::bcf::{BcfHeader, BcfRecord, INT32_END, TagNumber, TagType};
use anyhow::{Result, anyhow, bail};
use std::cmp::Ordering;

/// The settings of `-a`.
#[derive(Clone, Copy, Debug)]
pub(crate) struct AtomOpts {
    /// `--atom-overlaps *` (the default): an old ALT that holds another atom
    /// over a new record's bases becomes `*` there, else missing
    pub star: bool,
    /// `--old-rec-tag`: the tag's dictionary number
    pub old_rec_tag: Option<usize>,
}

/// One atom: REF and ALT bytes (in [`Scratch`]'s arenas), the old ALT it
/// came from (1-based), its first and last base as offsets into the old
/// REF, and how many bases it shares with REF at the start (the anchor of
/// an indel that follows an SNV).
#[derive(Clone, Copy, Debug, Default)]
struct Atom {
    r: (usize, usize),
    a: (usize, usize),
    ial: usize,
    beg: usize,
    end: usize,
    plen: usize,
}

/// Buffers reused from record to record.
#[derive(Default)]
pub(crate) struct Scratch {
    atoms: Vec<Atom>,
    refs: Vec<u8>,
    alts: Vec<u8>,
    order: Vec<usize>,
    rows: Vec<usize>,
    tbl: Vec<u8>,
    overlaps: Vec<bool>,
    ints: Vec<i32>,
    floats: Vec<u32>,
    oi: Vec<i32>,
    of: Vec<u32>,
    bytes: Vec<u8>,
    tag: Vec<u8>,
}

/// A C string: the bytes before the first NUL.
fn cstr(b: &[u8]) -> &[u8] {
    &b[..memchr::memchr(0, b).unwrap_or(b.len())]
}

/// Whether `-a` rebuilds a record with these alleles: two or more, each
/// all A, C, G, T or N in either case (`_is_acgtn`).
pub(crate) fn atomizable<'a>(alleles: impl Iterator<Item = &'a [u8]>) -> bool {
    let mut n = 0;
    for a in alleles {
        if !cstr(a).iter().all(|&c| matches!(c.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T' | b'N')) {
            return false;
        }
        n += 1;
    }
    n >= 2
}

/// `strcasecmp` as an ordering.
fn cmp_ci(a: &[u8], b: &[u8]) -> Ordering {
    a.iter().map(u8::to_ascii_lowercase).cmp(b.iter().map(u8::to_ascii_lowercase))
}

impl Scratch {
    fn r(&self, a: &Atom) -> &[u8] {
        &self.refs[a.r.0..a.r.1]
    }

    fn a(&self, a: &Atom) -> &[u8] {
        &self.alts[a.a.0..a.a.1]
    }

    /// A new atom of one REF and one ALT base at offset `i`.
    fn push(&mut self, refb: u8, altb: u8, i: usize, ial: usize, plen: usize) {
        let r0 = self.refs.len();
        self.refs.push(refb);
        let a0 = self.alts.len();
        self.alts.push(altb);
        self.atoms.push(Atom { r: (r0, r0 + 1), a: (a0, a0 + 1), ial, beg: i, end: i, plen });
    }

    /// `_atomize_allele`: the atoms of ALT `ial`.
    fn atomize_allele(&mut self, refa: &[u8], alt: &[u8], ial: usize, at: &dyn Fn() -> String) -> Result<()> {
        let (mut rlen, mut alen) = (refa.len(), alt.len());
        while rlen > 1 && alen > 1 && refa[rlen - 1] == alt[alen - 1] {
            rlen -= 1;
            alen -= 1;
        }
        let n0 = self.atoms.len();
        for i in 0..rlen.max(alen) {
            let refb = if i < rlen { refa[i] } else { b'-' };
            let altb = if i < alen { alt[i] } else { b'-' };
            if refb != altb {
                if refb == b'-' || altb == b'-' {
                    // the rest of the longer allele goes to the last atom
                    if self.atoms.len() == n0 {
                        // bcftools fails an assert here (an empty allele)
                        bail!("{}: an allele is empty, so the record cannot be atomized", at());
                    }
                    let last = self.atoms.len() - 1;
                    if altb != b'-' {
                        self.alts.push(altb);
                        self.atoms[last].a.1 += 1;
                    }
                    if refb != b'-' {
                        self.refs.push(refb);
                        self.atoms[last].r.1 += 1;
                        self.atoms[last].end += 1;
                    }
                    continue;
                }
                self.push(refb, altb, i, ial, 0);
                if rlen != alen && (i + 1 >= rlen || i + 1 >= alen) {
                    // an indel follows the SNV: anchored on its REF base
                    self.push(refb, refb, i, ial, 1);
                }
                continue;
            }
            if i + 1 >= rlen || i + 1 >= alen {
                self.push(refb, altb, i, ial, 0);
            }
        }
        Ok(())
    }

    /// `_atoms_inconsistent`: by position, then REF and ALT, case aside.
    fn inconsistent(&self, x: usize, y: usize) -> Ordering {
        let (a, b) = (&self.atoms[x], &self.atoms[y]);
        a.beg.cmp(&b.beg).then_with(|| cmp_ci(self.r(a), self.r(b))).then_with(|| cmp_ci(self.a(a), self.a(b)))
    }

    /// `_atoms_overlap`: 0 the same atom, 1 apart though the records
    /// overlap (an SNV and the indel anchored on its base), 2 in conflict.
    fn overlap(&self, x: usize, y: usize) -> u8 {
        let (a, b) = (&self.atoms[x], &self.atoms[y]);
        if a.beg != b.beg {
            return 2;
        }
        let (ar, br) = (self.r(a), self.r(b));
        if a.plen > 0 && a.plen >= br.len() {
            return 1;
        }
        if b.plen > 0 && b.plen >= ar.len() {
            return 1;
        }
        if !ar.eq_ignore_ascii_case(br) {
            return 2;
        }
        let (aa, ba) = (self.a(a), self.a(b));
        if a.plen > 0 && a.plen >= ba.len() {
            return 1;
        }
        if b.plen > 0 && b.plen >= aa.len() {
            return 1;
        }
        if !aa.eq_ignore_ascii_case(ba) {
            return 2;
        }
        0
    }
}

fn name(hdr: &BcfHeader, key: usize) -> String {
    String::from_utf8_lossy(hdr.tag_name(key).unwrap_or(b"?")).into_owned()
}

fn at(hdr: &BcfHeader, rec: &BcfRecord) -> String {
    let chrom = usize::try_from(rec.rid()).ok().and_then(|r| hdr.contig_name(r)).unwrap_or(b"?");
    format!("{}:{}", String::from_utf8_lossy(chrom), rec.pos() + 1)
}

fn unreadable(what: &str, hdr: &BcfHeader, src: &BcfRecord, key: usize, m: Miss) -> anyhow::Error {
    let why = match m {
        Miss::NoHeader => "is not in the header",
        Miss::Type => "has a type that does not match its header line",
        Miss::Absent => "is missing",
    };
    anyhow!("{what}/{} at {} {why}, so the record cannot be atomized", name(hdr, key), at(hdr, src))
}

/// htslib refuses to set END to other than one integer, and bcftools
/// stops there.
fn end_refused(hdr: &BcfHeader, src: &BcfRecord, key: usize, n: usize, int: bool) -> Result<()> {
    if n > 0 && hdr.tag_name(key) == Some(b"END") && (n != 1 || !int) {
        bail!("INFO/END at {}: cannot set END to {n} values of this type when atomizing (bcftools 1.25 stops here too)", at(hdr, src));
    }
    Ok(())
}

/// Decomposes `src` (an [`atomizable`] record) into the records left in
/// `out[..n]` (records there are reused), in bcftools' order; returns n (at
/// least one per ALT: an ALT equal to REF gives a record of REF's first
/// base twice, as in bcftools).
pub(crate) fn atomize(src: &BcfRecord, hdr: &BcfHeader, o: &AtomOpts, cx: &mut Scratch, out: &mut Vec<Built>) -> Result<usize> {
    let alleles: Vec<&[u8]> = src.alleles().map(cstr).collect();
    let na = alleles.len();
    let nori = na - 1;
    let loc = || at(hdr, src);
    cx.atoms.clear();
    cx.refs.clear();
    cx.alts.clear();
    for (ial, alt) in alleles.iter().enumerate().skip(1) {
        cx.atomize_allele(alleles[0], alt, ial, &loc)?;
    }
    let natoms = cx.atoms.len();
    cx.order.clear();
    cx.order.extend(0..natoms);
    let mut order = std::mem::take(&mut cx.order);
    order.sort_by(|&x, &y| cx.inconsistent(x, y).then_with(|| cx.atoms[x].ial.cmp(&cx.atoms[y].ial)));
    // one record per distinct atom
    cx.rows.clear();
    for (k, &x) in order.iter().enumerate() {
        if k > 0 && cx.inconsistent(order[k - 1], x) == Ordering::Equal {
            continue;
        }
        cx.rows.push(x);
    }
    let nout = cx.rows.len();
    cx.tbl.clear();
    cx.tbl.resize(nout * nori, 0);
    for (j, &x) in cx.rows.iter().enumerate() {
        cx.tbl[j * nori + cx.atoms[x].ial - 1] = 1;
    }
    cx.overlaps.clear();
    cx.overlaps.resize(nout, false);
    for &x in &order {
        for j in 0..nout {
            let y = cx.rows[j];
            if x == y {
                continue;
            }
            if cx.atoms[x].beg > cx.atoms[y].end {
                continue;
            }
            if cx.atoms[x].end < cx.atoms[y].beg {
                break;
            }
            let olap = cx.overlap(x, y);
            cx.tbl[j * nori + cx.atoms[x].ial - 1] = if olap > 1 { 2 } else { 1 };
            cx.overlaps[j] = true;
        }
    }
    cx.order = order;
    while out.len() < nout {
        out.push(Built::default());
    }
    let star = |j: usize| o.star && cx.overlaps[j];

    // CHROM to FILTER
    let id = src.id();
    let flt: Vec<i32> = (0..src.filters().len()).filter_map(|i| src.filters().raw_int(i)).collect();
    for j in 0..nout {
        let a = cx.atoms[cx.rows[j]];
        let dst = &mut out[j];
        dst.clear();
        dst.rid = src.rid();
        dst.pos = src.pos() + a.beg as i64;
        dst.update_id(if id.is_empty() { b"." } else { id });
        let als: [&[u8]; 3] = [cx.r(&a), cx.a(&a), b"*"];
        dst.update_alleles(als[..if star(j) { 3 } else { 2 }].iter().copied());
        dst.qual = src.qual_bits();
        dst.update_filter(&flt);
    }
    let rows = &cx.rows;
    let tbl = &cx.tbl;
    let ial_of = |j: usize| cx.atoms[rows[j]].ial;

    // INFO
    for f in src.info() {
        let key = f.key;
        let Some(def) = hdr.info(key) else {
            return Err(unreadable("INFO", hdr, src, key, Miss::NoHeader));
        };
        if def.number == TagNumber::G {
            continue;
        }
        let k = key as i32;
        let sum = matches!(hdr.tag_name(key), Some(b"QS" | b"AD"));
        match def.ty {
            // htslib makes every Flag Number=0
            TagType::Flag => {
                for dst in out.iter_mut().take(nout) {
                    dst.update_info_flag(hdr, k, true);
                }
            }
            TagType::String => {
                let s = info_string(src, hdr, key).map_err(|m| unreadable("INFO", hdr, src, key, m))?;
                let nval = s.len();
                match def.number {
                    TagNumber::Fixed(_) | TagNumber::Var => {
                        if nval > 0 {
                            end_refused(hdr, src, key, 1, false)?;
                            for dst in out.iter_mut().take(nout) {
                                dst.update_info_str(hdr, k, Some(s));
                            }
                        }
                    }
                    TagNumber::A | TagNumber::R => {
                        let r = def.number == TagNumber::R;
                        end_refused(hdr, src, key, 1, false)?;
                        for (j, dst) in out.iter_mut().take(nout).enumerate() {
                            let b = &mut cx.bytes;
                            b.clear();
                            b.extend_from_slice(if r { b".,." } else { b"." });
                            if star(j) {
                                b.extend_from_slice(b",.");
                            }
                            let iori = ial_of(j) - 1;
                            if r {
                                copy_string_field(s, 0, nval, b, 0);
                                copy_string_field(s, iori + 1, nval, b, 1);
                            } else {
                                copy_string_field(s, iori, nval, b, 0);
                            }
                            dst.update_info_str(hdr, k, Some(b));
                        }
                    }
                    _ => {}
                }
            }
            TagType::Integer => {
                let mut v = std::mem::take(&mut cx.ints);
                let mut w = std::mem::take(&mut cx.oi);
                let r = info_numeric(src, hdr, key, def.number, sum, &mut v, &mut w, out, nout, &star, &ial_of, tbl, nori);
                cx.ints = v;
                cx.oi = w;
                r?;
            }
            TagType::Float => {
                let mut v = std::mem::take(&mut cx.floats);
                let mut w = std::mem::take(&mut cx.of);
                let r = info_numeric(src, hdr, key, def.number, false, &mut v, &mut w, out, nout, &star, &ial_of, tbl, nori);
                cx.floats = v;
                cx.of = w;
                r?;
            }
        }
    }

    // the old record (`--old-rec-tag`), unless it has the tag already
    if let Some(tag) = o.old_rec_tag
        && !info_string(src, hdr, tag).is_ok_and(|s| !s.is_empty())
    {
        let t = &mut cx.tag;
        t.clear();
        let chrom = usize::try_from(src.rid()).ok().and_then(|r| hdr.contig_name(r)).unwrap_or(b"");
        t.extend_from_slice(chrom);
        t.push(b'|');
        t.extend_from_slice((src.pos() + 1).to_string().as_bytes());
        t.push(b'|');
        t.extend_from_slice(alleles[0]);
        t.push(b'|');
        for a in &alleles[1..] {
            t.extend_from_slice(a);
            t.push(b',');
        }
        let l = t.len();
        t[l - 1] = b'|';
        for (j, dst) in out.iter_mut().take(nout).enumerate() {
            t.truncate(l);
            for (i, &x) in tbl[j * nori..(j + 1) * nori].iter().enumerate() {
                if x == 1 {
                    t.extend_from_slice((i + 1).to_string().as_bytes());
                    t.push(b',');
                }
            }
            t.pop();
            dst.update_info_str(hdr, tag as i32, Some(t));
        }
    }

    // FORMAT
    let nsmpl = hdr.samples().len();
    for dst in out.iter_mut().take(nout) {
        dst.n_sample = src.n_sample();
    }
    if nsmpl == 0 {
        return Ok(nout);
    }
    for f in src.format() {
        let key = f.key;
        let k = key as i32;
        if hdr.tag_name(key) == Some(b"GT") {
            let mut v = std::mem::take(&mut cx.ints);
            let mut w = std::mem::take(&mut cx.oi);
            let r = fmt_gt(src, hdr, key, &mut v, &mut w, out, nout, &star, tbl, nori, na);
            cx.ints = v;
            cx.oi = w;
            r?;
            continue;
        }
        let Some(def) = hdr.format(key) else {
            return Err(unreadable("FORMAT", hdr, src, key, Miss::NoHeader));
        };
        let sum = matches!(hdr.tag_name(key), Some(b"QS" | b"AD"));
        match def.ty {
            TagType::Integer => {
                let mut v = std::mem::take(&mut cx.ints);
                let mut w = std::mem::take(&mut cx.oi);
                let r = fmt_numeric(src, hdr, key, def.number, sum, &mut v, &mut w, out, nout, &star, &ial_of, tbl, nori);
                cx.ints = v;
                cx.oi = w;
                r?;
            }
            TagType::Float => {
                let mut v = std::mem::take(&mut cx.floats);
                let mut w = std::mem::take(&mut cx.of);
                let r = fmt_numeric(src, hdr, key, def.number, false, &mut v, &mut w, out, nout, &star, &ial_of, tbl, nori);
                cx.floats = v;
                cx.of = w;
                r?;
            }
            _ => {
                if def.number == TagNumber::G {
                    continue;
                }
                let (s, n1) = fmt_chars(src, hdr, key).map_err(|m| unreadable("FORMAT", hdr, src, key, m))?;
                match def.number {
                    TagNumber::Fixed(_) | TagNumber::Var => {
                        for dst in out.iter_mut().take(nout) {
                            dst.update_fmt_chars(hdr, k, s);
                        }
                    }
                    TagNumber::A | TagNumber::R => {
                        let r = def.number == TagNumber::R;
                        let ioff = usize::from(r);
                        for (j, dst) in out.iter_mut().take(nout).enumerate() {
                            let st = star(j);
                            let width = n1 + if st { 2 } else { 0 };
                            let iori = ial_of(j) - 1;
                            let all = &mut cx.bytes;
                            all.clear();
                            all.resize(width * nsmpl, 0);
                            for i in 0..nsmpl {
                                let lo = (n1 * i).min(s.len());
                                let smp = &s[lo..(n1 * (i + 1)).min(s.len())];
                                // bcftools builds each value in place, over the
                                // sample's `width` bytes of one buffer (a kstring with
                                // room for width + 1): a longer value runs into the
                                // next sample's bytes, which that sample then writes
                                // over, and one that needs htslib to grow the kstring
                                // reallocs a pointer into the buffer (BCF-65)
                                let mut d = InPlace { buf: all, base: width * i, l: 0, m: width + 1, first: i == 0 };
                                let grown = (|| {
                                    d.put(b".")?;
                                    if st {
                                        d.put(b",.")?;
                                    }
                                    if r {
                                        d.put(b",.")?;
                                        d.copy_field(smp, 0, n1, 0)?;
                                    }
                                    d.copy_field(smp, iori + ioff, n1, ioff)
                                })();
                                if grown.is_err() {
                                    bail!(
                                        "FORMAT/{} at {}: sample {} has fewer values than Number={} asks for, and \
                                         bcftools 1.25 aborts atomizing it (BCF-65); the record cannot be atomized",
                                        name(hdr, key),
                                        at(hdr, src),
                                        i + 1,
                                        if r { 'R' } else { 'A' }
                                    );
                                }
                            }
                            all.truncate(width * nsmpl);
                            dst.update_fmt_chars(hdr, k, all);
                        }
                    }
                    _ => {}
                }
            }
        }
    }
    Ok(nout)
}

/// A kstring that bcftools points into one sample's bytes of a buffer for
/// all samples (abuf.c, FORMAT strings of Number A and R), with
/// `copy_string_field` (vcfmerge.c) working on it byte for byte: what it
/// writes past the sample's bytes lands in the next sample's.
struct InPlace<'a> {
    buf: &'a mut Vec<u8>,
    base: usize,
    l: usize,
    m: usize,
    /// the first sample's bytes are where the buffer starts, so htslib's
    /// realloc of them works (in place, as glibc shrinks a block); for any
    /// other sample it aborts
    first: bool,
}

/// htslib would realloc a pointer into the buffer.
struct Realloc;

impl InPlace<'_> {
    fn at(&mut self, i: usize) -> &mut u8 {
        let j = self.base + i;
        if j >= self.buf.len() {
            self.buf.resize(j + 1, 0);
        }
        &mut self.buf[j]
    }

    fn get(&self, i: usize) -> u8 {
        self.buf.get(self.base + i).copied().unwrap_or(0)
    }

    /// `ks_resize`
    fn resize(&mut self, size: usize) -> Result<(), Realloc> {
        if self.m < size {
            if !self.first {
                return Err(Realloc);
            }
            self.m = size + (size >> 1);
        }
        Ok(())
    }

    /// `kputsn_`
    fn put(&mut self, p: &[u8]) -> Result<(), Realloc> {
        self.resize((self.l + p.len()).max(1))?;
        for (k, &c) in p.iter().enumerate() {
            *self.at(self.l + k) = c;
        }
        self.l += p.len();
        Ok(())
    }

    /// `copy_string_field(src, isrc, src_len, dst, idst)`
    fn copy_field(&mut self, src: &[u8], isrc: usize, src_len: usize, idst: usize) -> Result<(), Realloc> {
        let g = |i: usize| src.get(i).copied().unwrap_or(0);
        let (mut ith, mut start) = (0, 0);
        while ith < isrc && start < src_len {
            if g(start) == b',' {
                ith += 1;
            }
            start += 1;
        }
        if ith != isrc {
            return Ok(());
        }
        let mut end = start;
        while end < src_len && g(end) != 0 && g(end) != b',' {
            end += 1;
        }
        let n = end - start;
        if n == 1 && g(start) == b'.' {
            return Ok(());
        }
        let (mut ith, mut sd) = (0, 0);
        while ith < idst && sd < self.l {
            if self.get(sd) == b',' {
                ith += 1;
            }
            sd += 1;
        }
        if ith != idst {
            return Ok(());
        }
        let mut ed = sd;
        while ed < self.l && self.get(ed) != b',' {
            ed += 1;
        }
        if ed - sd > 1 || self.get(sd) != b'.' {
            return Ok(());
        }
        let shift = n as isize - (ed - sd) as isize;
        // the bytes from ed to l, and the one after (C's NUL, here whatever
        // the buffer holds there)
        let moved = self.l - ed + 1;
        if shift != 0 {
            self.resize((self.l as isize + shift + 1) as usize)?;
            let tmp: Vec<u8> = (ed..ed + moved).map(|i| self.get(i)).collect();
            let to = (ed as isize + shift) as usize;
            for (k, c) in tmp.into_iter().enumerate() {
                *self.at(to + k) = c;
            }
        }
        for k in 0..n {
            *self.at(sd + k) = g(start + k);
        }
        self.l = (self.l as isize + shift) as usize;
        Ok(())
    }
}

/// `_split_table_set_info` for an Integer (`T` = i32) or Float (u32 bits)
/// field.
#[allow(clippy::too_many_arguments)]
fn info_numeric<T: Num>(
    src: &BcfRecord,
    hdr: &BcfHeader,
    key: usize,
    number: TagNumber,
    sum: bool,
    v: &mut Vec<T>,
    w: &mut Vec<T>,
    out: &mut [Built],
    nout: usize,
    star: &dyn Fn(usize) -> bool,
    ial_of: &dyn Fn(usize) -> usize,
    tbl: &[u8],
    nori: usize,
) -> Result<()> {
    let nval = info_nums(src, hdr, key, v).map_err(|m| unreadable("INFO", hdr, src, key, m))?;
    let int = T::TYPE == TagType::Integer;
    let k = key as i32;
    let put = |dst: &mut Built, x: &[T]| {
        // T is i32 or u32 (float bits), as TYPE says
        if int {
            let x: Vec<i32> = x.iter().map(|&y| y.to_word() as i32).collect();
            dst.update_info_ints(hdr, k, &x);
        } else {
            let x: Vec<u32> = x.iter().map(|&y| y.to_word()).collect();
            dst.update_info_floats(hdr, k, &x);
        }
    };
    match number {
        TagNumber::Fixed(_) | TagNumber::Var => {
            end_refused(hdr, src, key, nval, int)?;
            if nval > 0 {
                for dst in out.iter_mut().take(nout) {
                    put(dst, &v[..nval]);
                }
            }
        }
        TagNumber::A => {
            if nval != nori {
                return Ok(());
            }
            for (j, dst) in out.iter_mut().take(nout).enumerate() {
                let x = v[ial_of(j) - 1];
                w.clear();
                w.push(if x == T::END { T::MISSING } else { x });
                if star(j) {
                    w.push(T::MISSING);
                }
                end_refused(hdr, src, key, w.len(), int)?;
                put(dst, w);
            }
        }
        TagNumber::R => {
            if nval != nori + 1 {
                return Ok(());
            }
            for (j, dst) in out.iter_mut().take(nout).enumerate() {
                let ial = ial_of(j);
                w.clear();
                w.push(v[0]);
                w.push(if v[ial] == T::END { T::MISSING } else { v[ial] });
                if int && sum {
                    // the same atom from later ALTs (missing values added too, as bcftools adds them)
                    for i in ial..nori {
                        if tbl[j * nori + i] == 1 {
                            w[1] = w[1].add(v[i + 1]);
                        }
                    }
                }
                if star(j) {
                    w.push(T::MISSING);
                }
                end_refused(hdr, src, key, w.len(), int)?;
                put(dst, w);
            }
        }
        _ => {}
    }
    Ok(())
}

/// `_split_table_set_format` for an Integer or Float field.
#[allow(clippy::too_many_arguments)]
fn fmt_numeric<T: Num>(
    src: &BcfRecord,
    hdr: &BcfHeader,
    key: usize,
    number: TagNumber,
    sum: bool,
    v: &mut Vec<T>,
    w: &mut Vec<T>,
    out: &mut [Built],
    nout: usize,
    star: &dyn Fn(usize) -> bool,
    ial_of: &dyn Fn(usize) -> usize,
    tbl: &[u8],
    nori: usize,
) -> Result<()> {
    let n1 = fmt_nums(src, hdr, key, v).map_err(|m| unreadable("FORMAT", hdr, src, key, m))?;
    let na = nori + 1;
    let nsmpl = hdr.samples().len();
    let int = T::TYPE == TagType::Integer;
    let k = key as i32;
    match number {
        TagNumber::G if n1 != na && n1 != na * (na + 1) / 2 => return Ok(()),
        TagNumber::A if n1 != nori => return Ok(()),
        TagNumber::R if n1 != na => return Ok(()),
        _ => {}
    }
    let put = |dst: &mut Built, x: &[T]| {
        if int {
            let x: Vec<i32> = x.iter().map(|&y| y.to_word() as i32).collect();
            dst.update_fmt_ints(hdr, k, &x);
        } else {
            let x: Vec<u32> = x.iter().map(|&y| y.to_word()).collect();
            dst.update_fmt_floats(hdr, k, &x);
        }
    };
    match number {
        TagNumber::Fixed(_) | TagNumber::Var => {
            for dst in out.iter_mut().take(nout) {
                put(dst, &v[..n1 * nsmpl]);
            }
        }
        TagNumber::A => {
            for (j, dst) in out.iter_mut().take(nout).enumerate() {
                let iori = ial_of(j) - 1;
                w.clear();
                for i in 0..nsmpl {
                    let x = v[n1 * i + iori];
                    w.push(if x == T::END { T::MISSING } else { x });
                    if star(j) {
                        w.push(T::MISSING);
                    }
                }
                put(dst, w);
            }
        }
        TagNumber::R => {
            for (j, dst) in out.iter_mut().take(nout).enumerate() {
                let ial = ial_of(j);
                w.clear();
                for i in 0..nsmpl {
                    let s = &v[n1 * i..n1 * (i + 1)];
                    w.push(s[0]);
                    // a vector end is copied as it is (bcftools does)
                    let mut x = s[ial];
                    if int && sum {
                        for jj in ial..nori {
                            if tbl[j * nori + jj] == 1 {
                                x = x.add(s[jj + 1]);
                            }
                        }
                    }
                    w.push(x);
                    if star(j) {
                        w.push(T::MISSING);
                    }
                }
                put(dst, w);
            }
        }
        TagNumber::G => {
            for (j, dst) in out.iter_mut().take(nout).enumerate() {
                let ial = ial_of(j);
                let (i01, i11) = (alleles2gt(0, ial), alleles2gt(ial, ial));
                let st = star(j);
                w.clear();
                for i in 0..nsmpl {
                    let s = &v[n1 * i..n1 * (i + 1)];
                    let n = s.iter().take_while(|&&x| x != T::END).count();
                    w.push(s[0]);
                    let (nmiss, nend) = if n == na {
                        w.push(s[ial]);
                        if st { (1, 3) } else { (0, 1) }
                    } else if n == n1 {
                        w.push(s[i01]);
                        w.push(s[i11]);
                        if st { (3, 0) } else { (0, 0) }
                    } else if n == 1 && s[0] == T::MISSING {
                        if st { (0, 5) } else { (0, 2) }
                    } else {
                        bail!(
                            "Incorrect number of values at {} .. tag=FORMAT/{} Number=G nAlleles={na} nValues={n}, {}-th sample",
                            at(hdr, src),
                            name(hdr, key),
                            i + 1
                        );
                    };
                    w.extend(std::iter::repeat_n(T::MISSING, nmiss));
                    w.extend(std::iter::repeat_n(T::END, nend));
                }
                put(dst, w);
            }
        }
        _ => {}
    }
    Ok(())
}

/// `_split_table_set_gt`: each allele renumbered for the new record (REF
/// stays 0, the old ALT becomes 0, 1, or 2 for `*`, which is missing
/// without the `*` ALT), its phase kept. GT that htslib can't read is
/// dropped.
#[allow(clippy::too_many_arguments)]
fn fmt_gt(
    src: &BcfRecord,
    hdr: &BcfHeader,
    key: usize,
    v: &mut Vec<i32>,
    w: &mut Vec<i32>,
    out: &mut [Built],
    nout: usize,
    star: &dyn Fn(usize) -> bool,
    tbl: &[u8],
    nori: usize,
    na: usize,
) -> Result<()> {
    let Ok(ploidy) = fmt_nums::<i32>(src, hdr, key, v) else { return Ok(()) };
    let nsmpl = hdr.samples().len();
    if ploidy * nsmpl == 0 {
        return Ok(());
    }
    for (j, dst) in out.iter_mut().take(nout).enumerate() {
        w.clear();
        for &x in v.iter().take(ploidy * nsmpl) {
            // bcf_gt_is_missing: allele number 0 (and the phase bit)
            if x == INT32_END || (x >> 1) == 0 {
                w.push(x);
                continue;
            }
            let iori = (x >> 1) - 1;
            if iori < 0 || iori as usize >= na {
                bail!("Out-of-bounds genotypes at {}", at(hdr, src));
            }
            let iori = iori as usize;
            let ial = if iori == 0 { 0 } else { tbl[j * nori + iori - 1] as i32 };
            let phased = x & 1;
            if ial == 2 && !star(j) {
                w.push(phased);
            } else {
                w.push(((ial + 1) << 1) | phased);
            }
        }
        dst.update_fmt_ints(hdr, key as i32, w);
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn atoms(r: &str, alts: &[&str]) -> Vec<(usize, String, String, usize)> {
        let mut cx = Scratch::default();
        for (i, a) in alts.iter().enumerate() {
            cx.atomize_allele(r.as_bytes(), a.as_bytes(), i + 1, &|| String::new()).unwrap();
        }
        cx.atoms
            .iter()
            .map(|a| {
                (a.beg, String::from_utf8_lossy(cx.r(a)).into_owned(), String::from_utf8_lossy(cx.a(a)).into_owned(), a.plen)
            })
            .collect()
    }

    #[test]
    fn alleles_are_cut_as_abuf_cuts_them() {
        let s = |v: &[(usize, &str, &str, usize)]| -> Vec<(usize, String, String, usize)> {
            v.iter().map(|&(b, r, a, p)| (b, r.to_string(), a.to_string(), p)).collect()
        };
        // an MNP: one SNV per differing base
        assert_eq!(atoms("GCGT", &["GTGA"]), s(&[(1, "C", "T", 0), (3, "T", "A", 0)]));
        // an insertion and a deletion keep their anchor
        assert_eq!(atoms("C", &["CA"]), s(&[(0, "C", "CA", 0)]));
        assert_eq!(atoms("CAT", &["C"]), s(&[(0, "CAT", "C", 0)]));
        // an SNV then an indel: the indel is anchored on the SNV's REF base
        assert_eq!(atoms("C", &["GGG"]), s(&[(0, "C", "G", 0), (0, "C", "CGG", 1)]));
        // bases shared at the end are trimmed first
        assert_eq!(atoms("ACGT", &["TCGT"]), s(&[(0, "A", "T", 0)]));
        // an ALT that is REF gives one atom, REF's first base twice (as
        // abuf.c, so that every ALT has an atom); letter case counts
        assert_eq!(atoms("ACG", &["ACG"]), s(&[(0, "A", "A", 0)]));
        assert_eq!(atoms("a", &["A"]), s(&[(0, "a", "A", 0)]));
    }

    #[test]
    fn only_acgtn_records_are_atomized() {
        let a = |v: &[&str]| atomizable(v.iter().map(|s| s.as_bytes()));
        assert!(a(&["A", "C"]));
        assert!(a(&["acgtn", "N"]));
        assert!(!a(&["A"]));
        assert!(!a(&["A", "*"]));
        assert!(!a(&["A", "<DEL>"]));
        assert!(!a(&["A", "R"]));
    }
}
