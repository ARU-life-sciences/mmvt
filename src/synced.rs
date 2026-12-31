//! htslib 1.25's synced reader on several indexed VCF/BCF files read
//! together, as `bcftools query FILE...` and `bcftools concat -a` read
//! them: `bcf_sr_next_line` (synced_bcf_reader.c) and its pairing of the
//! records at one position across the files (bcf_sr_sort.c).
//!
//! Every file is read through its index, a region at a time: the regions
//! asked for, or else each sequence any file has (in the files' order:
//! the index's sequences for VCF, the header's contigs for BCF), for all
//! files at once; a file's records in a region are those [`crate::region`]
//! picks. Within a region the files move on together, position by
//! position: each file's records at the lowest position are buffered
//! (with one more, the first past it), and when more than one file has
//! records there they are paired into rows by their alleles
//! (`bcf_sr_sort_set`), each row a record or nothing from each file. One
//! row comes out per call. When one file alone is left at a position its
//! records come out one by one, in file order, whatever pairing was
//! worked out before (as in htslib). Targets (`-t`) are tested on the
//! first record at the position of each file, before pairing.

use crate::bcf::{BT_CHAR, BT_FLOAT, BT_INT8, BT_INT16, BT_INT32, BT_INT64, BcfHeader, BcfRecord, Encoder, dec_size, dec_typed_int1, shift};
use crate::region::{IndexedFile, Regions, RlenWork, Stream, plain_decimal, vcf_line_rlen, vcf_pos};
use crate::view::{Overlap as TargetOverlap, Targets};
use anyhow::{Result, anyhow, bail};
use std::collections::{HashMap, VecDeque};
use std::path::PathBuf;

/// `BCF_SR_PAIR_SNPS`: SNPs with other alleles pair.
pub(crate) const PAIR_SNPS: u32 = 1;
/// `BCF_SR_PAIR_INDELS`: indels with other alleles pair.
pub(crate) const PAIR_INDELS: u32 = 2;
/// `BCF_SR_PAIR_ANY`: anything pairs.
pub(crate) const PAIR_ANY: u32 = 4;
const PAIR_SNP_REF: u32 = 16;
const PAIR_INDEL_REF: u32 = 32;
/// `BCF_SR_PAIR_EXACT`: only the same alleles pair (htslib's choice when
/// none is made, `COLLAPSE_NONE`).
pub(crate) const PAIR_EXACT: u32 = 64;

const SR_REF: u8 = 1;
const SR_SNP: u8 = 2;
const SR_INDEL: u8 = 4;
const SR_OTHER: u8 = 8;

/// How to read the files together.
pub(crate) struct SyncOpts {
    /// the regions to read (`-r`/`-R`), else every sequence of the files
    pub regions: Option<Regions>,
    /// the targets records must be in (`-t`/`-T`)
    pub targets: Option<Targets>,
    /// htslib's `max_unpack` for VCF lines (see [`Regions::set_unpack`])
    pub unpack: u8,
    /// the pairing logic (`COLLAPSE_*`, as `bcftools concat -d` sets it);
    /// 0 is htslib's default, exact
    pub pair: u32,
    /// threads for each file's decompression
    pub threads: usize,
    /// bytes per chunk read
    pub chunk: usize,
}

/// One record of one file.
pub(crate) struct Rec {
    /// the VCF line (without its newline) or the BCF record, as in the file
    pub raw: Vec<u8>,
    /// 0-based
    pub pos: i64,
    serial: u64,
    step: usize,
    /// where the alleles are in `raw` (REF first), as C strings
    als: Vec<(u32, u32)>,
}

impl Rec {
    fn alleles(&self) -> impl Iterator<Item = &[u8]> {
        self.als.iter().map(|&(s, e)| &self.raw[s as usize..e as usize])
    }
}

/// One file: its records as they come, and htslib's buffer for the
/// position being read.
struct Src {
    file: IndexedFile,
    path: PathBuf,
    stream: Stream,
    chunk: Vec<u8>,
    at: usize,
    eof: bool,
    peeked: Option<Rec>,
    /// htslib's `buffer[1..=nbuffer]`
    buf: VecDeque<Rec>,
    /// no more records in the region (htslib's `itr` is NULL)
    done: bool,
    /// for VCF lines: the header without samples, with htslib's dummy
    /// lines for tags it lacks (INFO/END of symbolic alleles is read
    /// through it)
    hdr0: Option<BcfHeader>,
    rlen_hdr0: Option<BcfHeader>,
    enc: Encoder,
    scratch: Vec<u8>,
}

impl Src {
    fn is_bcf(&self) -> bool {
        self.file.is_bcf()
    }

    /// The next record's bytes, from the stream.
    fn next_raw(&mut self) -> Result<Option<Vec<u8>>> {
        loop {
            if self.at < self.chunk.len() {
                let d = &self.chunk[self.at..];
                if self.file.is_bcf() {
                    if d.len() < 8 {
                        bail!("{}: a BCF record cut short", self.path.display());
                    }
                    let n = 8 + u32::from_le_bytes([d[0], d[1], d[2], d[3]]) as usize + u32::from_le_bytes([d[4], d[5], d[6], d[7]]) as usize;
                    if d.len() < n || n < 32 {
                        bail!("{}: a BCF record cut short", self.path.display());
                    }
                    self.at += n;
                    return Ok(Some(d[..n].to_vec()));
                }
                let e = memchr::memchr(b'\n', d).unwrap_or(d.len());
                self.at += (e + 1).min(d.len());
                let line = &d[..e];
                let line = line.strip_suffix(b"\r").unwrap_or(line);
                if line.is_empty() {
                    continue;
                }
                return Ok(Some(line.to_vec()));
            }
            if self.eof {
                return Ok(None);
            }
            match self.stream.next_chunk()? {
                Some(c) => {
                    self.chunk = c;
                    self.at = 0;
                }
                None => {
                    self.eof = true;
                    self.chunk.clear();
                    self.at = 0;
                    if let Some(msg) = self.stream.failure().lock().unwrap().take() {
                        bail!("{msg}");
                    }
                }
            }
        }
    }

    /// Loads the next record into `peeked`, if there is one.
    fn peek(&mut self, ids: &HashMap<Vec<u8>, usize>, serial: &mut u64) -> Result<()> {
        if self.peeked.is_some() {
            return Ok(());
        }
        let Some(raw) = self.next_raw()? else { return Ok(()) };
        *serial += 1;
        let rec = if self.is_bcf() { self.bcf_rec(raw, ids, *serial)? } else { self.vcf_rec(raw, ids, *serial)? };
        self.peeked = Some(rec);
        Ok(())
    }

    fn vcf_rec(&self, raw: Vec<u8>, ids: &HashMap<Vec<u8>, usize>, serial: u64) -> Result<Rec> {
        let bad = || anyhow!("{}: a VCF line htslib can't parse: {}", self.path.display(), String::from_utf8_lossy(&raw[..raw.len().min(80)]));
        let mut cols = [(0usize, 0usize); 5];
        let mut s = 0;
        for (k, c) in cols.iter_mut().enumerate() {
            let e = match memchr::memchr(b'\t', &raw[s..]) {
                Some(i) => s + i,
                None if k == 4 => raw.len(),
                None => return Err(bad()),
            };
            *c = (s, e);
            s = e + 1;
        }
        let col = |k: usize| &raw[cols[k].0..cols[k].1];
        let step = *ids.get(col(0)).ok_or_else(bad)?;
        let pos = match plain_decimal(col(1)) {
            Some(v) => v - 1,
            None => vcf_pos(col(1)).ok_or_else(bad)?,
        };
        let mut als = vec![(cols[3].0 as u32, cols[3].1 as u32)];
        let alt = col(4);
        if alt != b"." {
            let mut a = cols[4].0;
            for piece in alt.split(|&c| c == b',') {
                als.push((a as u32, (a + piece.len()) as u32));
                a += piece.len() + 1;
            }
        }
        Ok(Rec { raw, pos, serial, step, als })
    }

    fn bcf_rec(&self, raw: Vec<u8>, ids: &HashMap<Vec<u8>, usize>, serial: u64) -> Result<Rec> {
        let bad = || anyhow!("{}: a BCF record htslib can't read", self.path.display());
        let rid = i32::from_le_bytes([raw[8], raw[9], raw[10], raw[11]]);
        let name = usize::try_from(rid).ok().and_then(|r| self.file.bcf_header().contig_name(r)).ok_or_else(bad)?;
        let step = *ids.get(name).ok_or_else(bad)?;
        let p = u32::from_le_bytes([raw[12], raw[13], raw[14], raw[15]]);
        let pos = if p == u32::MAX { -1 } else { p as i64 };
        let n_allele = u16::from_le_bytes([raw[26], raw[27]]) as usize;
        let ls = u32::from_le_bytes([raw[0], raw[1], raw[2], raw[3]]) as usize;
        let shared = &raw[8..8 + ls];
        let (n, t, q) = dec_size(shared, 24).ok_or_else(bad)?;
        let mut at = q + (n << shift(t));
        let mut als = Vec::with_capacity(n_allele);
        for _ in 0..n_allele {
            let (n, t, q) = dec_size(shared, at).ok_or_else(bad)?;
            let end = q + (n << shift(t));
            let s = shared.get(q..end).ok_or_else(bad)?;
            let len = memchr::memchr(0, s).unwrap_or(s.len());
            als.push(((8 + q) as u32, (8 + q + len) as u32));
            at = end;
        }
        Ok(Rec { raw, pos, serial, step, als })
    }

    /// The record's length as htslib has it: BCF's own, or a VCF line's
    /// as far as htslib parses it.
    fn rlen(&mut self, r: &Rec, unpack: u8) -> Result<i64> {
        if self.is_bcf() {
            let raw = i32::from_le_bytes([r.raw[16], r.raw[17], r.raw[18], r.raw[19]]);
            if raw >= 0 {
                return Ok(raw as i64);
            }
            return Ok(BcfRecord::parse(&r.raw, self.file.bcf_header())?.rlen());
        }
        let ref_len = r.als.first().map_or(0, |&(s, e)| (e - s) as i64);
        let mut w = RlenWork { enc: &mut self.enc, hdr0: &mut self.rlen_hdr0, scratch: &mut self.scratch };
        Ok(vcf_line_rlen(&mut w, self.file.bcf_header(), unpack, &r.raw, r.pos, ref_len))
    }

    /// What htslib's `bcf_get_info(hdr, line, "END")->v1.i` gives, cut to
    /// an `int` (0 when there is none, as bcf_sr_sort.c takes it).
    fn end_v1(&mut self, r: &Rec, unpack: u8) -> Result<i32> {
        if self.is_bcf() {
            let hdr = self.file.bcf_header();
            let Some(id) = hdr.tag_id(b"END").filter(|&i| hdr.info(i).is_some()) else { return Ok(0) };
            let ls = u32::from_le_bytes([r.raw[0], r.raw[1], r.raw[2], r.raw[3]]) as usize;
            let n_info = u16::from_le_bytes([r.raw[24], r.raw[25]]) as usize;
            let n_allele = u16::from_le_bytes([r.raw[26], r.raw[27]]) as usize;
            return Ok(info_v1(&r.raw[8..8 + ls], n_allele, n_info, id as i32).unwrap_or(0) as i32);
        }
        if unpack != 0 && unpack < 4 {
            // htslib parsed no INFO
            return Ok(0);
        }
        if self.hdr0.is_none() {
            self.hdr0 = Some(BcfHeader::parse(&crate::region::sites_header(&self.file.bcf_header().to_text(false)))?);
        }
        let hdr0 = self.hdr0.as_mut().expect("just made");
        let end = memchr::memchr_iter(b'\t', &r.raw).nth(7).unwrap_or(r.raw.len());
        let line = &r.raw[..end];
        self.scratch.clear();
        if self.enc.encode(hdr0, line, &mut self.scratch).is_err() {
            if !crate::query::add_dummies(hdr0, line)? {
                return Ok(0);
            }
            self.scratch.clear();
            if self.enc.encode(hdr0, line, &mut self.scratch).is_err() {
                return Ok(0);
            }
        }
        let Some(id) = hdr0.tag_id(b"END").filter(|&i| hdr0.info(i).is_some()) else { return Ok(0) };
        let s = &self.scratch;
        let ls = u32::from_le_bytes([s[0], s[1], s[2], s[3]]) as usize;
        let n_info = u16::from_le_bytes([s[24], s[25]]) as usize;
        let n_allele = u16::from_le_bytes([s[26], s[27]]) as usize;
        Ok(info_v1(&s[8..8 + ls], n_allele, n_info, id as i32).unwrap_or(0) as i32)
    }
}

/// The `v1.i` of INFO field `id` in a record's shared block (htslib's
/// `bcf_unpack_info_core1`): its one value, sign-extended (a float's bits),
/// 0 for none or several. None if the record lacks it.
fn info_v1(shared: &[u8], n_allele: usize, n_info: usize, id: i32) -> Option<i64> {
    let skip = |p: usize| -> Option<usize> {
        let (n, t, q) = dec_size(shared, p)?;
        Some(q + (n << shift(t)))
    };
    let mut p = skip(24)?;
    for _ in 0..n_allele {
        p = skip(p)?;
    }
    p = skip(p)?;
    for _ in 0..n_info {
        let (key, q) = dec_typed_int1(shared, p)?;
        let (n, t, v) = dec_size(shared, q)?;
        let end = v + (n << shift(t));
        if key == id {
            let d = shared.get(v..end)?;
            if n != 1 {
                return Some(0);
            }
            return Some(match t {
                BT_INT8 | BT_CHAR => d[0] as i8 as i64,
                BT_INT16 => i16::from_le_bytes([d[0], d[1]]) as i64,
                BT_INT32 => i32::from_le_bytes([d[0], d[1], d[2], d[3]]) as i64,
                BT_FLOAT => u32::from_le_bytes([d[0], d[1], d[2], d[3]]) as i64,
                BT_INT64 => i64::from_le_bytes(d.get(..8)?.try_into().ok()?),
                _ => 0,
            });
        }
        p = end;
    }
    None
}

/// A variant of bcf_sr_sort.c: one allele string across files.
struct Var {
    /// "REF>ALT1,REF>ALT2" (with "/END" after symbolic alleles)
    s: Vec<u8>,
    /// the record's variant type, then the pairing type (SR_*)
    ty: u32,
    nalt: usize,
    vcf: Vec<usize>,
    rec: Vec<u64>,
    mask: Vec<u64>,
}

struct VSet {
    vars: Vec<usize>,
    mask: Vec<u64>,
}

/// bcf_sr_sort.c's state: the pairing scores and the rows worked out for
/// the current position.
struct Sort {
    pair: u32,
    score: [u8; 256],
    ready: bool,
    /// the sequence and position the rows are for (htslib keys them by
    /// name: a later region of the same sequence reuses them)
    at: Option<(Vec<u8>, i64)>,
    rows: VecDeque<Vec<Option<u64>>>,
}

impl Sort {
    /// `bcf_sr_init_scores`.
    fn init_scores(&mut self) {
        let p = &mut self.pair;
        if *p & PAIR_ANY != 0 {
            *p |= PAIR_SNPS | PAIR_INDELS | PAIR_SNP_REF | PAIR_INDEL_REF;
        }
        let s = &mut self.score;
        let ix = |a: u8, b: u8| ((a as usize) << 4) | b as usize;
        if *p & PAIR_SNPS != 0 {
            s[ix(SR_SNP, SR_SNP)] = 3;
        }
        if *p & PAIR_INDELS != 0 {
            s[ix(SR_INDEL, SR_INDEL)] = 3;
        }
        if *p & PAIR_SNP_REF != 0 {
            s[ix(SR_SNP, SR_REF)] = 2;
            s[ix(SR_REF, SR_SNP)] = 2;
        }
        if *p & PAIR_INDEL_REF != 0 {
            s[ix(SR_INDEL, SR_REF)] = 2;
            s[ix(SR_REF, SR_INDEL)] = 2;
        }
        if *p & PAIR_ANY != 0 {
            for v in s.iter_mut() {
                if *v == 0 {
                    *v = 1;
                }
            }
        }
        for i in 0..256usize {
            if s[i] != 0 {
                continue;
            }
            let mut max = 0;
            for jbit in 0..4 {
                let j = 1usize << jbit;
                if i & (j << 4) == 0 {
                    continue;
                }
                for kbit in 0..4 {
                    let k = 1usize << kbit;
                    if i & k == 0 {
                        continue;
                    }
                    max = max.max(s[(j << 4) | k]);
                }
            }
            s[i] = max;
        }
    }
}

/// The elements of a comma-separated allele string.
fn elems(s: &[u8]) -> impl Iterator<Item = &[u8]> {
    s.split(|&c| c == b',')
}

fn multi_is_exact(a: &Var, b: &Var) -> bool {
    if a.nalt != b.nalt || a.s.len() != b.s.len() {
        return false;
    }
    elems(&a.s).all(|x| elems(&b.s).any(|y| x.eq_ignore_ascii_case(y)))
}

fn multi_is_subset(a: &Var, b: &Var) -> bool {
    elems(&a.s).any(|x| elems(&b.s).any(|y| x.eq_ignore_ascii_case(y)))
}

fn overlaps(a: &[u64], b: &[u64]) -> bool {
    a.iter().zip(b).any(|(x, y)| x & y != 0)
}

/// Several indexed files read together (see the [module docs](self)).
pub(crate) struct Synced {
    src: Vec<Src>,
    ids: HashMap<Vec<u8>, usize>,
    names: Vec<Vec<u8>>,
    step: usize,
    targets: Option<Targets>,
    unpack: u8,
    serial: u64,
    sort: Sort,
    active: Vec<usize>,
    ended: bool,
}

impl Synced {
    /// Starts reading `files` (opened from `paths`) together, as
    /// `bcf_sr_add_reader` with `require_index` reads them.
    pub(crate) fn start(files: Vec<IndexedFile>, paths: &[PathBuf], opts: SyncOpts) -> Result<Synced> {
        let mut regions = match opts.regions {
            Some(r) => r,
            None => {
                let mut r = Regions::new();
                for f in &files {
                    for n in f.seq_names() {
                        r.push_contig(&String::from_utf8_lossy(&n));
                    }
                }
                r
            }
        };
        regions.set_unpack(opts.unpack);
        let names = regions.step_names();
        let ids = names.iter().enumerate().map(|(i, n)| (n.clone(), i)).collect();
        let mut src = Vec::with_capacity(files.len());
        for (f, p) in files.into_iter().zip(paths) {
            let stream = f.stream(&regions, opts.threads, opts.chunk)?;
            src.push(Src {
                file: f,
                path: p.clone(),
                stream,
                chunk: Vec::new(),
                at: 0,
                eof: false,
                peeked: None,
                buf: VecDeque::new(),
                done: true,
                hdr0: None,
                rlen_hdr0: None,
                enc: Encoder::new(),
                scratch: Vec::new(),
            });
        }
        let pair = if opts.pair == 0 { PAIR_EXACT } else { opts.pair };
        Ok(Synced {
            src,
            ids,
            names,
            step: 0,
            targets: opts.targets,
            unpack: opts.unpack,
            serial: 0,
            sort: Sort { pair, score: [0; 256], ready: false, at: None, rows: VecDeque::new() },
            active: Vec::new(),
            ended: false,
        })
    }

    /// The files, in order.
    pub(crate) fn file(&self, i: usize) -> &IndexedFile {
        &self.src[i].file
    }

    /// What htslib warns about on opening the files, in order.
    pub(crate) fn warnings(&self) -> Vec<String> {
        self.src.iter().flat_map(|s| s.file.warnings().iter().cloned()).collect()
    }

    /// The next row: a record or nothing from each file (htslib's
    /// `has_line`); None at the end (`bcf_sr_next_line` returning 0).
    pub(crate) fn next_row(&mut self) -> Result<Option<Vec<Option<Rec>>>> {
        if self.ended {
            return Ok(None);
        }
        let r = self.next_line();
        if !matches!(r, Ok(Some(_))) {
            self.ended = true;
        }
        r
    }

    /// `next_line`.
    fn next_line(&mut self) -> Result<Option<Vec<Option<Rec>>>> {
        let n = self.src.len();
        let min_pos = loop {
            // _readers_next_region: all done with this region?
            if self.src.iter().all(|s| s.done && s.buf.is_empty()) {
                for s in self.src.iter_mut() {
                    s.peek(&self.ids, &mut self.serial)?;
                }
                let Some(next) = self.src.iter().filter_map(|s| s.peeked.as_ref().map(|r| r.step)).min() else {
                    return Ok(None);
                };
                self.step = next;
                for s in self.src.iter_mut() {
                    s.done = s.peeked.as_ref().map(|r| r.step) != Some(next);
                }
            }
            for i in 0..n {
                self.fill(i)?;
            }
            let mut min_pos = i64::MAX;
            self.active.clear();
            for (i, s) in self.src.iter().enumerate() {
                let Some(r) = s.buf.front() else { continue };
                if min_pos > r.pos {
                    min_pos = r.pos;
                    self.active.clear();
                    self.active.push(i);
                } else if min_pos == r.pos {
                    self.active.push(i);
                }
            }
            if min_pos == i64::MAX {
                continue;
            }
            if self.targets.is_some() && !self.targets_pass(min_pos)? {
                continue;
            }
            break min_pos;
        };
        self.sort_next(min_pos)
    }

    /// `reader_fill_buffer`: the records at the first position, and one
    /// past them.
    fn fill(&mut self, i: usize) -> Result<()> {
        let step = self.step;
        let s = &mut self.src[i];
        if let (Some(f), Some(b)) = (s.buf.front(), s.buf.back())
            && f.pos != b.pos
        {
            return Ok(());
        }
        if s.done {
            return Ok(());
        }
        loop {
            s.peek(&self.ids, &mut self.serial)?;
            match s.peeked.take() {
                Some(r) if r.step == step => {
                    s.buf.push_back(r);
                    if s.buf.back().map(|r| r.pos) != s.buf.front().map(|r| r.pos) {
                        break;
                    }
                }
                other => {
                    s.peeked = other;
                    s.done = true;
                    break;
                }
            }
        }
        Ok(())
    }

    /// The targets test of `next_line`: each file's first record at the
    /// position is tested, and dropped if it fails; false if none passed.
    fn targets_pass(&mut self, min_pos: i64) -> Result<bool> {
        let t = self.targets.as_ref().expect("targets");
        let mut matched = false;
        for i in 0..self.src.len() {
            let s = &mut self.src[i];
            let Some(r) = s.buf.front() else { continue };
            if r.pos != min_pos {
                continue;
            }
            let (beg, end) = match t.overlap {
                TargetOverlap::Pos => (min_pos, min_pos),
                TargetOverlap::Record => {
                    let r = s.buf.pop_front().expect("front");
                    let rlen = s.rlen(&r, self.unpack)?;
                    s.buf.push_front(r);
                    (min_pos, min_pos + rlen - 1)
                }
                TargetOverlap::Variant => {
                    let r = s.buf.pop_front().expect("front");
                    let rlen = s.rlen(&r, self.unpack)?;
                    let b = crate::view::variant_bounds(r.pos, rlen, r.alleles());
                    s.buf.push_front(r);
                    b
                }
            };
            let hit = t.overlaps_range(&self.names[self.step], beg, end);
            if hit == t.is_exclude() {
                s.buf.pop_front();
            } else {
                matched = true;
            }
        }
        Ok(matched)
    }

    /// `bcf_sr_sort_next`.
    fn sort_next(&mut self, min_pos: i64) -> Result<Option<Vec<Option<Rec>>>> {
        let n = self.src.len();
        if self.active.len() == 1 {
            let i = self.active[0];
            let r = self.src[i].buf.pop_front().expect("a record at the position");
            let mut row: Vec<Option<Rec>> = (0..n).map(|_| None).collect();
            row[i] = Some(r);
            return Ok(Some(row));
        }
        if self.sort.at.as_ref().is_none_or(|(c, p)| *p != min_pos || *c != self.names[self.step]) {
            self.sort_set(min_pos)?;
        }
        let Some(ids) = self.sort.rows.pop_front() else { return Ok(None) };
        let mut row: Vec<Option<Rec>> = (0..n).map(|_| None).collect();
        for (i, id) in ids.into_iter().enumerate() {
            let Some(id) = id else { continue };
            let s = &mut self.src[i];
            let Some(j) = s.buf.iter().position(|r| r.serial == id) else {
                bail!(
                    "{}: a record paired at {}:{} is gone (bcftools fails an assertion here)",
                    s.path.display(),
                    String::from_utf8_lossy(&self.names[self.step]),
                    min_pos + 1
                );
            };
            row[i] = s.buf.remove(j);
        }
        Ok(Some(row))
    }

    /// `bcf_sr_sort_set`: the rows for the records at `min_pos` of the
    /// active files.
    fn sort_set(&mut self, min_pos: i64) -> Result<()> {
        if !self.sort.ready {
            self.sort.init_scores();
            self.sort.ready = true;
        }
        let pair = self.sort.pair;
        let mut vars: Vec<Var> = Vec::new();
        let mut var_ids: HashMap<Vec<u8>, usize> = HashMap::new();
        // groups: key -> index; each group's vars
        let mut grp_ids: HashMap<Vec<u8>, usize> = HashMap::new();
        let mut grps: Vec<Vec<usize>> = Vec::new();
        let active = self.active.clone();
        for &ireader in &active {
            let mut grp_vars = Vec::new();
            let mut strs: Vec<Vec<u8>> = Vec::new();
            let nrec = self.src[ireader].buf.iter().take_while(|r| r.pos == min_pos).count();
            for irec in 0..nrec {
                let mut s = Vec::new();
                {
                    let src = &mut self.src[ireader];
                    let r = src.buf.remove(irec).expect("in the buffer");
                    let mut end_pos: Option<i32> = None;
                    let nal = r.als.len();
                    let refa = r.alleles().next().unwrap_or(b"").to_vec();
                    for (k, a) in r.alleles().enumerate().skip(1) {
                        if k > 1 {
                            s.push(b',');
                        }
                        s.extend_from_slice(&refa);
                        s.push(b'>');
                        s.extend_from_slice(a);
                        if a.first() == Some(&b'<') {
                            let e = match end_pos {
                                Some(e) if e != -1 => e,
                                _ => {
                                    let e = src.end_v1(&r, self.unpack)?;
                                    end_pos = Some(e);
                                    e
                                }
                            };
                            if e != 0 {
                                s.push(b'/');
                                s.extend_from_slice(e.to_string().as_bytes());
                            }
                        }
                    }
                    if nal == 1 {
                        s.extend_from_slice(&refa);
                        s.extend_from_slice(b">.");
                    }
                    let ty = crate::view::record_type(r.alleles(), &mut Vec::new());
                    let serial = r.serial;
                    src.buf.insert(irec, r);
                    // the same alleles twice in one file: numbered apart
                    let mut key = s.clone();
                    let mut var_idx = 0;
                    let found = loop {
                        match var_ids.get(&key) {
                            None => break None,
                            Some(&iv) if *vars[iv].vcf.last().expect("a file") != ireader => break Some(iv),
                            Some(_) => {
                                key.truncate(s.len());
                                key.extend_from_slice(var_idx.to_string().as_bytes());
                                var_idx += 1;
                            }
                        }
                    };
                    let iv = match found {
                        Some(iv) => iv,
                        None => {
                            var_ids.insert(key, vars.len());
                            vars.push(Var { s: s.clone(), ty: 0, nalt: 0, vcf: Vec::new(), rec: Vec::new(), mask: Vec::new() });
                            vars.len() - 1
                        }
                    };
                    let v = &mut vars[iv];
                    v.nalt = nal.saturating_sub(1);
                    v.ty = ty;
                    v.vcf.push(ireader);
                    v.rec.push(serial);
                    grp_vars.push(iv);
                }
                strs.push(s);
            }
            strs.sort();
            let key = strs.join(&b';');
            match grp_ids.get(&key) {
                Some(_) => {}
                None => {
                    grp_ids.insert(key, grps.len());
                    grps.push(grp_vars);
                }
            }
        }
        // which groups each variant is in
        let words = grps.len().div_ceil(64).max(1);
        for v in vars.iter_mut() {
            v.mask = vec![0; words];
        }
        for (g, gv) in grps.iter().enumerate() {
            for &iv in gv {
                vars[iv].mask[g / 64] |= 1 << (g % 64);
            }
        }
        // the first variant sets
        let mut vsets: Vec<VSet> = Vec::with_capacity(vars.len());
        let mut cnt: Vec<i64> = Vec::with_capacity(vars.len());
        for (iv, v) in vars.iter_mut().enumerate() {
            vsets.push(VSet { vars: vec![iv], mask: v.mask.clone() });
            cnt.push(v.vcf.len() as i64);
            let t = v.ty;
            let mut ty = 0u32;
            if t == 0 {
                ty = SR_REF as u32;
            } else {
                if t & 1 != 0 || t & 2 != 0 {
                    ty |= SR_SNP as u32;
                }
                if t & 4 != 0 {
                    ty |= SR_INDEL as u32;
                }
                if t & 8 != 0 {
                    ty |= SR_OTHER as u32;
                }
            }
            v.ty = ty;
        }
        // pair them
        let mut rows = VecDeque::new();
        while !vsets.is_empty() {
            let mut imax = 0;
            for i in 1..vsets.len() {
                if cnt[imax] < cnt[i] {
                    imax = i;
                }
            }
            let mut ipair: Option<usize> = None;
            let mut max_score = 0u32;
            for i in 0..vsets.len() {
                if overlaps(&vsets[imax].mask, &vsets[i].mask) {
                    continue;
                }
                let score = self.pairing_score(pair, &vars, &vsets[imax], &vsets[i]);
                if max_score < score {
                    max_score = score;
                    ipair = Some(i);
                }
            }
            if let Some(ip) = ipair
                && ip != imax
            {
                // merge_vsets: into the lower index
                let (lo, hi) = if imax < ip { (imax, ip) } else { (ip, imax) };
                let h = vsets.remove(hi);
                let c = cnt.remove(hi);
                let l = &mut vsets[lo];
                for (a, b) in l.mask.iter_mut().zip(&h.mask) {
                    *a |= b;
                }
                l.vars.extend(h.vars);
                cnt[lo] += c;
                continue;
            }
            // push_vset
            let vs = vsets.remove(imax);
            cnt.remove(imax);
            let mut row = vec![None; self.src.len()];
            for iv in vs.vars {
                let v = &vars[iv];
                for (k, &f) in v.vcf.iter().enumerate() {
                    row[f] = Some(v.rec[k]);
                }
            }
            rows.push_back(row);
        }
        self.sort.rows = rows;
        self.sort.at = Some((self.names[self.step].clone(), min_pos));
        Ok(())
    }

    /// `pairing_score`.
    fn pairing_score(&self, pair: u32, vars: &[Var], iv: &VSet, jv: &VSet) -> u32 {
        let mut min = u32::MAX;
        for &i in &iv.vars {
            let a = &vars[i];
            for &j in &jv.vars {
                let b = &vars[j];
                if pair & PAIR_EXACT != 0 {
                    if a.ty != b.ty {
                        continue;
                    }
                    if a.s == b.s || multi_is_exact(a, b) {
                        return u32::MAX;
                    }
                    continue;
                }
                if a.ty == b.ty && a.s == b.s {
                    return u32::MAX;
                }
                if a.ty & b.ty != 0 && multi_is_subset(a, b) {
                    return u32::MAX;
                }
                let score = self.sort.score[(((a.ty & 0xf) as usize) << 4) | (b.ty & 0xf) as usize] as u32;
                if score == 0 {
                    return 0;
                }
                min = min.min(score);
            }
        }
        if pair & PAIR_EXACT != 0 {
            return 0;
        }
        let mut cnt = 0u32;
        for &i in iv.vars.iter().chain(&jv.vars) {
            cnt = cnt.wrapping_add(vars[i].vcf.len() as u32);
        }
        (1u32 << (28 + min)).wrapping_add(cnt)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn scores_as_bcf_sr_init_scores() {
        let mut s = Sort { pair: PAIR_SNPS, score: [0; 256], ready: false, at: None, rows: VecDeque::new() };
        s.init_scores();
        let ix = |a: u8, b: u8| ((a as usize) << 4) | b as usize;
        assert_eq!(s.score[ix(SR_SNP, SR_SNP)], 3);
        assert_eq!(s.score[ix(SR_SNP, SR_INDEL)], 0);
        assert_eq!(s.score[ix(SR_SNP | SR_INDEL, SR_SNP)], 3);
        let mut s = Sort { pair: PAIR_ANY, score: [0; 256], ready: false, at: None, rows: VecDeque::new() };
        s.init_scores();
        assert_eq!(s.score[ix(SR_SNP, SR_INDEL)], 1);
        assert_eq!(s.score[ix(SR_SNP, SR_REF)], 2);
        assert_eq!(s.score[0], 1);
    }

    #[test]
    fn info_values_as_v1() {
        // ID '.', REF A, no FILTER, END=400 (int16), then a float
        let mut sh = vec![0u8; 24];
        sh.extend_from_slice(&[0x07, 0x17, b'A', 0x00]);
        sh.extend_from_slice(&[0x11, 0x01, 0x12, 0x90, 0x01]);
        assert_eq!(info_v1(&sh, 1, 1, 1), Some(400));
        assert_eq!(info_v1(&sh, 1, 1, 2), None);
    }
}
