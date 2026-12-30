//! Building a CSI or tabix index while a BGZF file is written, as htslib
//! 1.25 does for `bcftools --write-index` (`hts_idx_push`,
//! `hts_idx_finish`, `hts_idx_save`), byte for byte.
//!
//! [`IndexBuilder`] knows nothing of VCF records: it takes each record's
//! sequence (a number, or a name for an index of text), its 0-based
//! half-open span, and the BGZF virtual offset where the record ends, in
//! file order. [`IndexBuilder::finish`] gives the index's bytes before
//! compression; [`compress`] and [`write_file`] give the file htslib writes.
//!
//! The pieces that need the BGZF writer (the virtual offsets) and the VCF
//! records (the spans, from htslib's `rlen`) are the caller's: mmvt's
//! [`crate::Writer`] and commands feed it through their BGZF writer.
//!
//! ```
//! use mmvt::index::{IndexBuilder, IndexFormat};
//!
//! // a BCF's CSI: sequences numbered as the header's contigs
//! let header_end = 0x1234u64 << 16; // the virtual offset after the header
//! let mut b = IndexBuilder::new(IndexFormat::Csi, 14, 5, header_end).with_refs(2);
//! b.push(0, 999, 1000, (0x1234 << 16) | 120)?;
//! b.push(0, 4999, 5003, (0x1234 << 16) | 260)?;
//! b.push(1, 99, 100, (0x1234 << 16) | 380)?;
//! let bytes = b.finish(0x2000 << 16);
//! assert_eq!(&bytes[..4], b"CSI\x01");
//! # Ok::<(), mmvt::index::PushError>(())
//! ```

use super::khash::KHash;
use super::{TabixConf, bin_bot, bin_count, bin_first};
use anyhow::{Context, Result};
use std::collections::HashMap;
use std::path::Path;

/// htslib's `HTS_MIN_MARKER_DIST`: a bin whose chunks span less than this
/// much compressed data is merged into its parent.
const MIN_MARKER_DIST: u64 = 0x10000;

/// `TBX_MAX_SHIFT`: the largest span a tabix-style CSI starts from.
const TBX_MAX_SHIFT: u32 = 31;

/// The most levels htslib gives a CSI index (`hts_adjust_csi_settings`).
const MAX_LVLS: u32 = 9;

/// tabix's VCF preset (`TBX_VCF`).
const TBX_VCF: i32 = 2;

/// The two index formats.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum IndexFormat {
    /// CSI (`.csi`): bins of `2^min_shift` bases over any number of levels;
    /// bcftools' default
    Csi,
    /// tabix (`.tbi`): 16 kb bins over 2^29 bases, with a linear index; for
    /// BGZF VCF only
    Tbi,
}

impl IndexFormat {
    /// The index file's ending: `csi` or `tbi`.
    pub fn ext(self) -> &'static str {
        match self {
            IndexFormat::Csi => "csi",
            IndexFormat::Tbi => "tbi",
        }
    }

    fn name(self) -> &'static str {
        self.ext()
    }
}

/// Why a record cannot go into the index: htslib's `hts_idx_push` errors,
/// whose messages these are.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum PushError {
    /// the span reaches past what the index can hold (2^29 for tabix)
    Range {
        /// 0-based start
        beg: i64,
        /// end
        end: i64,
        /// the index's format
        format: IndexFormat,
    },
    /// a sequence came back after others (it must be in one block)
    NotContinuous,
    /// a record starts before the one before it on the same sequence
    Unsorted {
        /// the sequence's number in the index, from 1
        seq: usize,
        /// the earlier record's start, 1-based
        prev: i64,
        /// this record's start, 1-based
        beg: i64,
    },
    /// the span ends before it starts
    EndBeforeBegin {
        /// the sequence's number in the index, from 1
        seq: usize,
        /// 1-based start
        beg: i64,
        /// end
        end: i64,
    },
}

impl std::fmt::Display for PushError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            PushError::Range { beg, end, format: IndexFormat::Csi } => write!(
                f,
                "Region {beg}..{end} cannot be stored in a csi index with these parameters. Please use a larger min_shift or depth"
            ),
            PushError::Range { beg, end, format } => {
                write!(f, "Region {beg}..{end} cannot be stored in a {} index. Try using a csi index", format.name())
            }
            PushError::NotContinuous => write!(f, "Chromosome blocks not continuous"),
            PushError::Unsorted { seq, prev, beg } => write!(f, "Unsorted positions on sequence #{seq}: {prev} followed by {beg}"),
            PushError::EndBeforeBegin { seq, beg, end } => write!(f, "Invalid record on sequence #{seq}: end {end} < begin {beg}"),
        }
    }
}

impl std::error::Error for PushError {}

/// `hts_reg2bin`: the smallest bin holding `[beg, end)`.
pub(crate) fn reg2bin(beg: i64, end: i64, min_shift: u32, n_lvls: u32) -> u32 {
    let end = end - 1;
    let mut s = min_shift;
    let mut t = bin_first(n_lvls) as i64;
    let mut l = n_lvls;
    while l > 0 {
        if beg >> s == end >> s {
            return (t + (beg >> s)) as u32;
        }
        l -= 1;
        s += 3;
        t -= 1i64 << (3 * l);
    }
    0
}

/// `hts_adjust_csi_settings`: the `(min_shift, depth)` a CSI index gets for
/// sequences up to `max_len` long, starting from `min_shift` and `depth`.
/// Depth grows first, up to 9 levels; past that `min_shift` grows (htslib
/// warns about that).
pub fn csi_settings(min_shift: u32, depth: u32, max_len: i64) -> (u32, u32) {
    let maxpos = |s: u32, l: u32| 1i64 << (s + 3 * l);
    let max_len = max_len.saturating_add(256);
    if max_len <= maxpos(min_shift, MAX_LVLS) {
        let mut depth = depth;
        let mut m = maxpos(min_shift, depth);
        while max_len > m {
            depth += 1;
            m *= 8;
        }
        (min_shift, depth)
    } else {
        let mut min_shift = min_shift;
        let mut m = maxpos(min_shift, MAX_LVLS);
        while max_len > m {
            min_shift += 1;
            m *= 2;
        }
        (min_shift, MAX_LVLS)
    }
}

/// The longest contig for [`csi_settings`], as htslib's
/// `idx_calc_n_lvls_ids` takes it from a header: the largest length given,
/// or 2^31 - 1 when no contig has one.
pub fn longest_contig(lengths: impl IntoIterator<Item = u64>) -> i64 {
    let max = lengths.into_iter().max().unwrap_or(0) as i64;
    if max == 0 { (1 << 31) - 1 } else { max }
}

/// The `(min_shift, depth)` of the CSI bcftools writes for a BGZF VCF whose
/// header gives these contig lengths (0 for none): 14 and at least 6
/// levels, as tabix's (`vcf_idx_init`).
pub fn vcf_csi_settings(lengths: impl IntoIterator<Item = u64>) -> (u32, u32) {
    // htslib's `(TBX_MAX_SHIFT - min_shift + 2) / 3`
    csi_settings(14, (TBX_MAX_SHIFT - 14).div_ceil(3), longest_contig(lengths))
}

/// The `(min_shift, depth)` of the CSI bcftools writes for a BCF whose
/// header gives these contig lengths (0 for none): 14, and as few levels
/// as hold the longest (`bcf_idx_init`).
pub fn bcf_csi_settings(lengths: impl IntoIterator<Item = u64>) -> (u32, u32) {
    csi_settings(14, 0, longest_contig(lengths))
}

/// The tabix settings bcftools stores in a VCF's index (`.tbi`, and in the
/// CSI's aux data): the VCF preset, columns 1 and 2, `#` comments.
pub fn vcf_tabix_conf() -> TabixConf {
    TabixConf { preset: TBX_VCF, sc: 1, bc: 2, ec: 0, meta_char: b'#' as i32, line_skip: 0 }
}

/// One bin's chunks while it is built.
type Chunks = Vec<(u64, u64)>;

/// A finished bin: its number, `loff` ([`DISABLED`] when htslib writes 0
/// for it), and chunks.
#[derive(Clone, Debug)]
struct Bin {
    bin: u32,
    loff: u64,
    chunks: Chunks,
}

/// A `loff` htslib leaves 0 (the bin starts past the linear index); kept
/// apart from offsets so that [`IndexBuilder::finish_shifted`] leaves it.
const DISABLED: u64 = u64::MAX;

/// One sequence: its bins while records come, then (once the records have
/// moved on, as they never come back) the finished bins and linear index.
#[derive(Clone, Debug, Default)]
struct Ref {
    bidx: Option<KHash<Chunks>>,
    lidx: Vec<u64>,
    done: Option<(Vec<Bin>, Vec<u64>)>,
}

/// A CSI or tabix index built record by record, as htslib's `hts_idx_t` is
/// while bcftools writes with `--write-index`. See the [module docs](self).
#[derive(Clone, Debug)]
pub struct IndexBuilder {
    format: IndexFormat,
    min_shift: u32,
    n_lvls: u32,
    n_bins: u32,
    refs: Vec<Ref>,
    /// `idx->n`: the sequences written (for a BCF's CSI, at least the
    /// header's contigs)
    n: usize,
    // htslib's `idx->z`, as records are added
    save_tid: i64,
    last_tid: i64,
    save_bin: u32,
    last_bin: u32,
    save_off: u64,
    last_off: u64,
    off_beg: u64,
    n_mapped: u64,
    /// the checks' state (`idx->z.last_tid`, `last_coor`, which sequences
    /// have records), kept apart so that records can be checked as they are
    /// written and added once their offsets are known
    chk_tid: i64,
    chk_coor: i64,
    seen: Vec<bool>,
    /// the tabix settings and names (`idx->meta`), for an index of text
    meta: Option<Vec<u8>>,
    /// `hts_idx_tbi_name`'s state: the last name and its number
    last_name: Option<Vec<u8>>,
    tbi_n: i64,
    /// sequences given by name that came back after others
    repeated: Vec<Vec<u8>>,
}

impl IndexBuilder {
    /// An index of `format` with bins of 2^`min_shift` bases over `depth`
    /// levels (tabix: 14 and 5, whatever is given), for records after the
    /// virtual offset `offset0` (where the header ends): htslib's
    /// `hts_idx_init`.
    ///
    /// # Panics
    ///
    /// If `min_shift + 3 * depth` is over 62, or `depth` over 9.
    pub fn new(format: IndexFormat, min_shift: u32, depth: u32, offset0: u64) -> IndexBuilder {
        let (min_shift, n_lvls) = match format {
            IndexFormat::Tbi => (14, 5),
            IndexFormat::Csi => (min_shift, depth),
        };
        assert!(n_lvls <= MAX_LVLS && min_shift + 3 * n_lvls <= 62, "min_shift {min_shift} and depth {n_lvls} are out of range");
        IndexBuilder {
            format,
            min_shift,
            n_lvls,
            n_bins: bin_count(n_lvls),
            refs: Vec::new(),
            n: 0,
            save_tid: -1,
            last_tid: -1,
            save_bin: u32::MAX,
            last_bin: u32::MAX,
            save_off: offset0,
            last_off: offset0,
            off_beg: offset0,
            n_mapped: 0,
            chk_tid: -1,
            chk_coor: 0xffff_ffff,
            seen: Vec::new(),
            meta: None,
            last_name: None,
            tbi_n: -1,
            repeated: Vec::new(),
        }
    }

    /// Writes at least `n` sequences, those without records with no bins
    /// (`hts_idx_init(n, ...)`; a BCF's CSI lists every contig of its
    /// header).
    pub fn with_refs(mut self, n: usize) -> IndexBuilder {
        self.n = self.n.max(n);
        if self.refs.len() < n {
            self.refs.resize_with(n, Ref::default);
        }
        self
    }

    /// Keeps tabix settings in the index, for an index of text: sequences
    /// then come by name ([`IndexBuilder::push_name`]), and the names are
    /// kept after the settings, as bcftools keeps them for a BGZF VCF (in
    /// the `.tbi` header, and as a CSI's aux data). With the VCF preset only
    /// sequences with records are written.
    pub fn tabix(mut self, conf: TabixConf) -> IndexBuilder {
        let mut meta = Vec::with_capacity(28);
        for v in [conf.preset, conf.sc, conf.bc, conf.ec, conf.meta_char, conf.line_skip, 0] {
            meta.extend_from_slice(&v.to_le_bytes());
        }
        self.meta = Some(meta);
        self
    }

    /// The format.
    pub fn format(&self) -> IndexFormat {
        self.format
    }

    /// The largest position the index can hold: `2^(min_shift + 3 * depth)`.
    pub fn max_pos(&self) -> i64 {
        1i64 << (self.min_shift + 3 * self.n_lvls)
    }

    /// Names given to [`IndexBuilder::push_name`] that came back after
    /// other sequences. bcftools 1.25 gives them a second number and lists
    /// them twice, so region queries see only the first block (BCF-85 in
    /// mmvt's notes); this builder does the same.
    pub fn repeated(&self) -> &[Vec<u8>] {
        &self.repeated
    }

    /// htslib's `hts_idx_tbi_name`: the number of sequence `name`, adding it
    /// to the names when it differs from the last one. Call before
    /// [`IndexBuilder::check`] for each record of an index of text.
    pub fn tid_of(&mut self, name: &[u8]) -> usize {
        if self.last_name.as_deref() != Some(name) {
            let meta = self.meta.get_or_insert_with(|| {
                let mut m = Vec::new();
                for v in [0i32, 0, 0, 0, 0, 0, 0] {
                    m.extend_from_slice(&v.to_le_bytes());
                }
                m
            });
            meta.extend_from_slice(name);
            meta.push(0);
            let l_nm = u32::from_le_bytes([meta[24], meta[25], meta[26], meta[27]]) + name.len() as u32 + 1;
            meta[24..28].copy_from_slice(&l_nm.to_le_bytes());
            // the names before, past the settings
            let names = &meta[28..meta.len() - name.len() - 1];
            if names.split(|&c| c == 0).any(|n| n == name) && !self.repeated.iter().any(|r| r == name) {
                self.repeated.push(name.to_vec());
            }
            self.last_name = Some(name.to_vec());
            self.tbi_n += 1;
        }
        self.tbi_n as usize
    }

    /// The checks `hts_idx_push` makes of a record before it adds it: the
    /// span fits, the sequence is new or the last one, the start is not
    /// before the last start, the end not before the start. Records must
    /// be checked in file order; [`IndexBuilder::push`] checks too.
    ///
    /// # Errors
    ///
    /// The [`PushError`] htslib reports.
    pub fn check(&mut self, tid: usize, beg: i64, end: i64) -> Result<(), PushError> {
        let maxpos = self.max_pos();
        if beg > maxpos || end > maxpos {
            return Err(PushError::Range { beg, end, format: self.format });
        }
        if self.chk_tid != tid as i64 {
            if self.seen.get(tid).copied().unwrap_or(false) {
                return Err(PushError::NotContinuous);
            }
            self.chk_tid = tid as i64;
        } else if self.chk_coor > beg {
            return Err(PushError::Unsorted { seq: tid + 1, prev: self.chk_coor + 1, beg: beg + 1 });
        }
        if end < beg {
            return Err(PushError::EndBeforeBegin { seq: tid + 1, beg: beg + 1, end });
        }
        if self.seen.len() <= tid {
            self.seen.resize(tid + 1, false);
        }
        self.seen[tid] = true;
        self.chk_coor = beg.max(0);
        Ok(())
    }

    /// Adds a record of sequence `tid` spanning `[beg, end)` (0-based) and
    /// ending at virtual offset `offset`: `hts_idx_push`. Records come in
    /// file order.
    ///
    /// # Errors
    ///
    /// The [`PushError`] htslib reports ([`IndexBuilder::check`]); the
    /// index is then not to be used.
    pub fn push(&mut self, tid: usize, beg: i64, end: i64, offset: u64) -> Result<(), PushError> {
        self.check(tid, beg, end)?;
        self.add(tid, beg, end, offset);
        Ok(())
    }

    /// [`IndexBuilder::push`] for an index of text: the sequence by name
    /// ([`IndexBuilder::tid_of`]).
    ///
    /// # Errors
    ///
    /// As [`IndexBuilder::push`].
    pub fn push_name(&mut self, name: &[u8], beg: i64, end: i64, offset: u64) -> Result<(), PushError> {
        let tid = self.tid_of(name);
        self.push(tid, beg, end, offset)
    }

    /// htslib's `hts_idx_amend_last`: the record before ended at `offset`
    /// after all (the writer started a new block before the next record).
    pub fn amend_last(&mut self, offset: u64) {
        self.last_off = offset;
    }

    /// Sets where the records start (the virtual offset after the header,
    /// `offset0` of [`IndexBuilder::new`]), for a builder made before the
    /// writer knew it. Only before the first record is added.
    pub fn set_offset0(&mut self, offset0: u64) {
        debug_assert!(self.save_tid < 0, "records were added already");
        self.save_off = offset0;
        self.last_off = offset0;
        self.off_beg = offset0;
    }

    /// What `hts_idx_push` does after its checks, for a record already
    /// [checked](IndexBuilder::check): records are checked and added in
    /// the same order, but may be checked ahead of being added.
    pub fn add(&mut self, tid: usize, beg: i64, end: i64, offset: u64) {
        let (beg, end) = (beg.max(0), if end <= 0 { 1 } else { end });
        let min_shift = self.min_shift;
        if self.refs.len() <= tid {
            self.refs.resize_with(tid + 1, Ref::default);
        }
        self.n = self.n.max(tid + 1);
        if self.last_tid != tid as i64 {
            self.last_tid = tid as i64;
            self.last_bin = u32::MAX;
        }
        let r = &mut self.refs[tid];
        if r.bidx.is_none() {
            r.bidx = Some(KHash::new());
        }
        insert_to_l(&mut r.lidx, beg, end, self.last_off, min_shift);
        let bin = reg2bin(beg, end, self.min_shift, self.n_lvls);
        if self.last_bin != bin {
            let meta = self.n_bins + 1;
            if self.save_bin != u32::MAX {
                let st = self.save_tid as usize;
                insert_to_b(&mut self.refs[st], self.save_bin, self.save_off, self.last_off);
            }
            if self.last_bin == u32::MAX && self.save_bin != u32::MAX {
                // a new sequence: the last one's pseudo-bin, then it is done
                let st = self.save_tid as usize;
                insert_to_b(&mut self.refs[st], meta, self.off_beg, self.last_off);
                insert_to_b(&mut self.refs[st], meta, self.n_mapped, 0);
                self.n_mapped = 0;
                self.off_beg = self.last_off;
                self.close(st);
            }
            self.save_off = self.last_off;
            self.save_bin = bin;
            self.last_bin = bin;
            self.save_tid = tid as i64;
        }
        self.n_mapped += 1;
        self.last_off = offset;
    }

    /// `hts_idx_finish(idx, final_offset)` then `hts_idx_save`: the index's
    /// bytes before compression. `final_offset` is the virtual offset where
    /// the data end (the start of the BGZF end block).
    pub fn finish(self, final_offset: u64) -> Vec<u8> {
        self.finish_shifted(final_offset, 0)
    }

    /// [`IndexBuilder::finish`] for a file whose data moved `shift` bytes
    /// after the offsets were taken (its header was written again): every
    /// virtual offset moves `shift << 16`.
    pub fn finish_shifted(mut self, final_offset: u64, shift: i64) -> Vec<u8> {
        if self.save_tid >= 0 {
            let meta = self.n_bins + 1;
            let st = self.save_tid as usize;
            insert_to_b(&mut self.refs[st], self.save_bin, self.save_off, final_offset);
            insert_to_b(&mut self.refs[st], meta, self.off_beg, final_offset);
            insert_to_b(&mut self.refs[st], meta, self.n_mapped, 0);
        }
        for t in 0..self.refs.len() {
            if self.refs[t].done.is_none() {
                self.close(t);
            }
        }
        self.to_bytes((shift << 16) as u64)
    }

    /// What `hts_idx_finish` does to one sequence: `update_loff`, then
    /// `compress_binning`. Done once the records have moved past it, which
    /// gives the same as at the end (nothing more is added to it).
    fn close(&mut self, t: usize) {
        let (n_bins, n_lvls) = (self.n_bins, self.n_lvls);
        let r = &mut self.refs[t];
        let mut l = std::mem::take(&mut r.lidx);
        for i in (0..l.len().saturating_sub(1)).rev() {
            if l[i] == u64::MAX {
                l[i] = l[i + 1];
            }
        }
        let mut bins: Vec<Bin> = Vec::new();
        if let Some(mut h) = r.bidx.take() {
            bins = h
                .drain_in_order()
                .into_iter()
                .map(|(bin, chunks)| {
                    let loff = if bin < n_bins {
                        let bot = bin_bot(bin, n_lvls);
                        if (bot as usize) < l.len() { l[bot as usize] } else { DISABLED }
                    } else {
                        DISABLED
                    };
                    Bin { bin, loff, chunks }
                })
                .collect();
        }
        compress_binning(&mut bins, n_bins, n_lvls);
        if self.format == IndexFormat::Csi {
            l = Vec::new();
        }
        r.done = Some((bins, l));
    }

    /// `hts_idx_save_as`'s bytes (`hts_idx_write_out`), every offset
    /// gaining `add` (wrapping: a negative shift).
    fn to_bytes(&self, add: u64) -> Vec<u8> {
        let mut o = Vec::new();
        let i32le = |o: &mut Vec<u8>, v: i32| o.extend_from_slice(&v.to_le_bytes());
        let u64le = |o: &mut Vec<u8>, v: u64| o.extend_from_slice(&v.to_le_bytes());
        let meta = self.meta.as_deref().unwrap_or_default();
        match self.format {
            IndexFormat::Csi => {
                o.extend_from_slice(b"CSI\x01");
                i32le(&mut o, self.min_shift as i32);
                i32le(&mut o, self.n_lvls as i32);
                o.extend_from_slice(&(meta.len() as u32).to_le_bytes());
                o.extend_from_slice(meta);
            }
            IndexFormat::Tbi => o.extend_from_slice(b"TBI\x01"),
        }
        // a VCF's index lists only the sequences with records
        let vcf = meta.len() >= 4 && i32::from_le_bytes([meta[0], meta[1], meta[2], meta[3]]) == TBX_VCF;
        let n = self.n;
        // htslib's `bidx != NULL`: the sequence had records
        let has = |i: usize| self.refs.get(i).is_some_and(|r| r.done.as_ref().is_some_and(|d| !d.0.is_empty()) || r.bidx.is_some());
        let nids = if vcf { (0..n).filter(|&i| has(i)).count() } else { n };
        i32le(&mut o, nids as i32);
        if self.format == IndexFormat::Tbi && !meta.is_empty() {
            o.extend_from_slice(meta);
        }
        let meta_bin = self.n_bins + 1;
        let empty: (Vec<Bin>, Vec<u64>) = (Vec::new(), Vec::new());
        for i in 0..n {
            let (bins, lin) = self.refs.get(i).and_then(|r| r.done.as_ref()).unwrap_or(&empty);
            if nids == n || has(i) {
                i32le(&mut o, bins.len() as i32);
            }
            for b in bins {
                o.extend_from_slice(&b.bin.to_le_bytes());
                if self.format == IndexFormat::Csi {
                    u64le(&mut o, if b.loff == DISABLED { 0 } else { b.loff.wrapping_add(add) });
                }
                i32le(&mut o, b.chunks.len() as i32);
                for (k, &(u, v)) in b.chunks.iter().enumerate() {
                    if b.bin == meta_bin && k == 1 {
                        // the record counts
                        u64le(&mut o, u);
                        u64le(&mut o, v);
                    } else {
                        u64le(&mut o, u.wrapping_add(add));
                        u64le(&mut o, v.wrapping_add(add));
                    }
                }
            }
            if self.format == IndexFormat::Tbi {
                i32le(&mut o, lin.len() as i32);
                for &x in lin {
                    u64le(&mut o, x.wrapping_add(add));
                }
            }
        }
        // n_no_coor: records without a position (none in VCF)
        u64le(&mut o, 0);
        o
    }
}

fn insert_to_b(r: &mut Ref, bin: u32, beg: u64, end: u64) {
    r.bidx.get_or_insert_with(KHash::new).entry(bin).push((beg, end));
}

fn insert_to_l(l: &mut Vec<u64>, beg: i64, end: i64, offset: u64, min_shift: u32) {
    let (b, e) = ((beg >> min_shift) as usize, ((end - 1) >> min_shift) as usize);
    if l.len() < e + 1 {
        l.resize(e + 1, u64::MAX);
    }
    for x in &mut l[b..=e] {
        if *x == u64::MAX {
            *x = offset;
        }
    }
}

/// `compress_binning`: merges each bin whose chunks span less than 64 kb of
/// compressed data into its parent, then joins chunks that start in the
/// block where the one before ends. `bins` are in the order of htslib's
/// hash table, which decides the order they are visited in, and so which
/// lists end up sorted. htslib deletes merged bins (a deleted parent is no
/// longer found); here they are marked.
fn compress_binning(bins: &mut Vec<Bin>, n_bins: u32, n_lvls: u32) {
    let at: HashMap<u32, usize> = bins.iter().enumerate().map(|(i, b)| (b.bin, i)).collect();
    let mut alive = vec![true; bins.len()];
    for l in (1..=n_lvls).rev() {
        let start = bin_first(l);
        for k in 0..bins.len() {
            let key = bins[k].bin;
            if !alive[k] || key >= n_bins || key < start {
                continue;
            }
            let p = &mut bins[k].chunks;
            if l < n_lvls && p.len() > 1 {
                p.sort_unstable_by_key(|c| c.0);
            }
            if (p[p.len() - 1].1 >> 16).wrapping_sub(p[0].0 >> 16) < MIN_MARKER_DIST {
                let parent = (key - 1) >> 3;
                let Some(&kp) = at.get(&parent) else { continue };
                if !alive[kp] {
                    continue;
                }
                let moved = std::mem::take(&mut bins[k].chunks);
                bins[kp].chunks.extend(moved);
                alive[k] = false;
            }
        }
    }
    if let Some(&k) = at.get(&0)
        && alive[k]
    {
        bins[k].chunks.sort_unstable_by_key(|c| c.0);
    }
    for (k, b) in bins.iter_mut().enumerate() {
        if !alive[k] || b.bin >= n_bins {
            continue;
        }
        let p = &mut b.chunks;
        let mut m = 0;
        for l in 1..p.len() {
            if p[m].1 >> 16 >= p[l].0 >> 16 {
                if p[m].1 < p[l].1 {
                    p[m].1 = p[l].1;
                }
            } else {
                m += 1;
                p[m] = p[l];
            }
        }
        p.truncate(m + 1);
    }
    let mut k = 0;
    bins.retain(|_| {
        k += 1;
        alive[k - 1]
    });
}

/// The index file's bytes from [`IndexBuilder::finish`]'s: BGZF in full
/// blocks at htslib's default level (libdeflate's 7), then the end block,
/// as `hts_idx_save` writes it.
pub fn compress(bytes: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(bytes.len() / 4 + 64);
    mmio::bgzf::compress(bytes, crate::bcf::htslib_level(6), &mut out);
    out.extend_from_slice(&mmio::bgzf::EOF);
    out
}

/// Writes [`compress`]'s bytes to `path`.
///
/// # Errors
///
/// If the file can't be written.
pub fn write_file(path: &Path, bytes: &[u8]) -> Result<()> {
    std::fs::write(path, compress(bytes)).with_context(|| format!("cannot write to index {}", path.display()))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reg2bin_is_htslibs() {
        assert_eq!(reg2bin(0, 1, 14, 5), 4681);
        assert_eq!(reg2bin(16383, 16385, 14, 5), 585);
        assert_eq!(reg2bin(0, 1 << 29, 14, 5), 0);
        assert_eq!(reg2bin(0, 0, 14, 5), 0);
        assert_eq!(reg2bin(5, 6, 14, 0), 0);
        assert_eq!(reg2bin(0, 1, 14, 6), 37449);
    }

    #[test]
    fn csi_settings_are_htslibs() {
        // a VCF: depth 6 at least
        assert_eq!(vcf_csi_settings([1000, 0]), (14, 6));
        assert_eq!(vcf_csi_settings([]), (14, 6));
        assert_eq!(vcf_csi_settings([1 << 33]), (14, 7));
        assert_eq!(vcf_csi_settings([1 << 35]), (14, 8));
        // a BCF: as few levels as hold the longest contig (and 256 more)
        assert_eq!(bcf_csi_settings([1000]), (14, 0));
        assert_eq!(bcf_csi_settings([16384 - 256]), (14, 0));
        assert_eq!(bcf_csi_settings([16384 - 255]), (14, 1));
        assert_eq!(bcf_csi_settings([1_000_000, 2000]), (14, 2));
        assert_eq!(bcf_csi_settings([]), (14, 6));
        assert_eq!(bcf_csi_settings([248_956_422]), (14, 5));
        // past 9 levels min_shift grows
        assert_eq!(csi_settings(14, 0, 1 << 42), (16, 9));
    }

    #[test]
    fn errors_read_as_htslibs() {
        let mut b = IndexBuilder::new(IndexFormat::Tbi, 14, 5, 0);
        let e = b.push(0, (1 << 29) + 1, (1 << 29) + 2, 10).unwrap_err();
        assert_eq!(e.to_string(), "Region 536870913..536870914 cannot be stored in a tbi index. Try using a csi index");
        b.push(0, 299, 300, 10).unwrap();
        let e = b.push(0, 199, 200, 20).unwrap_err();
        assert_eq!(e.to_string(), "Unsorted positions on sequence #1: 300 followed by 200");
        let mut b = IndexBuilder::new(IndexFormat::Csi, 14, 5, 0).with_refs(2);
        b.push(0, 1, 2, 10).unwrap();
        b.push(1, 1, 2, 20).unwrap();
        assert_eq!(b.push(0, 5, 6, 30).unwrap_err(), PushError::NotContinuous);
    }

    #[test]
    fn names_are_added_on_each_change() {
        let mut b = IndexBuilder::new(IndexFormat::Csi, 14, 6, 0).tabix(vcf_tabix_conf());
        assert_eq!(b.tid_of(b"chr1"), 0);
        assert_eq!(b.tid_of(b"chr1"), 0);
        assert_eq!(b.tid_of(b"chr2"), 1);
        assert_eq!(b.tid_of(b"chr1"), 2);
        assert_eq!(b.repeated(), [b"chr1".to_vec()]);
        let meta = b.meta.clone().unwrap();
        assert_eq!(&meta[24..28], &15u32.to_le_bytes());
        assert_eq!(&meta[28..], b"chr1\0chr2\0chr1\0");
    }
}
