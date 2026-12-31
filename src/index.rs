//! Tabix (`.tbi`) and CSI (`.csi`) indexes: reading them, and the chunks of
//! a BGZF file htslib 1.25 reads for a region; and building them while a
//! file is written ([`IndexBuilder`], as `bcftools --write-index`).
//!
//! A `.tbi` (from `tabix -p vcf` or `bcftools index --tbi`) or a `.csi`
//! made for VCF text (`bcftools index`, `tabix -C`) names its sequences;
//! the CSI `bcftools index` writes for a BCF does not, and its sequence
//! numbers are the BCF header's contig numbers. [`Index::chunks`] is
//! htslib's `hts_itr_query`: the virtual-offset ranges that hold every
//! record overlapping a region (and others, which the reader passes over).
//!
//! [`crate::Writer`] and the `mmvt` commands write an index next to their
//! BGZF output when asked ([`crate::WriterOpts::write_index`]);
//! [`IndexBuilder`] is the piece without the writer, for other writers.

pub mod build;
pub(crate) mod otf;
mod khash;

pub use build::{IndexBuilder, IndexFormat, PushError};

use anyhow::{Context, Result, bail};
use std::collections::HashMap;
use std::io::Read;
use std::path::{Path, PathBuf};

/// The two index formats.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Kind {
    /// tabix: 16 kb bins over at most 2^29 bases, with a linear index
    Tbi,
    /// CSI: bins of `2^min_shift` bases over `n_lvls` levels
    Csi,
}

/// The settings a tabix index keeps: which columns hold the sequence and
/// the coordinates, and how header lines start.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct TabixConf {
    /// 0 generic, 1 SAM, 2 VCF; `0x10000` marks 0-based (UCSC) coordinates
    pub preset: i32,
    /// the sequence's column (1-based)
    pub sc: i32,
    /// the start's column
    pub bc: i32,
    /// the end's column (0: none)
    pub ec: i32,
    /// lines starting with this byte are skipped
    pub meta_char: i32,
    /// lines skipped at the start
    pub line_skip: i32,
}

impl TabixConf {
    /// The 0-based (UCSC, BED) flag of `preset`.
    pub const UCSC: i32 = 0x10000;
}

/// One bin: its chunks of virtual offsets, and the smallest offset of a
/// record overlapping it (CSI's `loff`; from the linear index for tabix).
#[derive(Clone, Debug, Default)]
struct Bin {
    loff: u64,
    chunks: Vec<(u64, u64)>,
}

/// The bins (and for tabix the linear index) of one sequence.
#[derive(Clone, Debug, Default)]
struct RefIndex {
    bins: HashMap<u32, Bin>,
    linear: Vec<u64>,
}

/// A tabix or CSI index, as htslib 1.25 reads it.
#[derive(Clone, Debug)]
pub struct Index {
    min_shift: u32,
    n_lvls: u32,
    refs: Vec<RefIndex>,
    /// for a tabix index, or a CSI made for text: its settings and names
    tabix: Option<TabixNames>,
}

/// A text index's settings, its sequence names in order, and their ids.
type TabixNames = (TabixConf, Vec<Vec<u8>>, HashMap<Vec<u8>, usize>);

/// Why [`Index::chunks`] gives no chunks.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum NoChunks {
    /// the region ends before it starts (htslib's iterator is NULL, which
    /// bcftools reports as "Could not seek")
    Bad,
}

impl Index {
    /// The index of `data` as htslib looks for it: `data.csi`, then the
    /// name with its last extension replaced by `.csi`; then, if `tabix`,
    /// `data.tbi` and the name with `.tbi` in place of its extension.
    pub fn find(data: &Path, tabix: bool) -> Option<PathBuf> {
        let name = data.as_os_str().to_string_lossy().into_owned();
        let mut exts = vec![".csi"];
        if tabix {
            exts.push(".tbi");
        }
        for ext in exts {
            let whole = PathBuf::from(format!("{name}{ext}"));
            if whole.exists() {
                return Some(whole);
            }
            // htslib looks for the last '.' anywhere in the name (past its
            // first byte), directories included
            if let Some(i) = name.rfind('.').filter(|&i| i > 0) {
                let swapped = PathBuf::from(format!("{}{ext}", &name[..i]));
                if swapped.exists() {
                    return Some(swapped);
                }
            }
        }
        None
    }

    /// Reads the index at `path` (BGZF, as htslib writes it, or plain).
    pub fn load(path: &Path) -> Result<Index> {
        let (mut src, _) = mmft::io::input::open(path, 1)
            .map_err(|e| crate::text::open_error(e, path, format!("cannot open the index {}", path.display())))?;
        let mut b = Vec::new();
        src.read_to_end(&mut b).with_context(|| format!("cannot read the index {}", path.display()))?;
        Index::parse(&b).with_context(|| format!("bad index {}", path.display()))
    }

    /// Reads an index from its decompressed bytes.
    pub fn parse(b: &[u8]) -> Result<Index> {
        let mut r = Bytes { b, at: 0 };
        let magic = r.take(4)?;
        let (kind, min_shift, n_lvls, meta, n_ref) = match magic {
            b"CSI\x01" => {
                let min_shift = r.i32()?;
                let n_lvls = r.i32()?;
                let l_meta = r.u32()? as usize;
                let meta = r.take(l_meta)?.to_vec();
                let n_ref = r.u32()?;
                if !(0..=30).contains(&min_shift) || !(0..=12).contains(&n_lvls) || min_shift + 3 * n_lvls > 62 {
                    bail!("CSI min_shift {min_shift} and depth {n_lvls} are out of range");
                }
                (Kind::Csi, min_shift as u32, n_lvls as u32, meta, n_ref)
            }
            b"TBI\x01" => {
                let n_ref = r.u32()?;
                let conf = r.take(24)?.to_vec();
                let l_nm = r.u32()? as usize;
                let mut meta = conf;
                meta.extend_from_slice(&(l_nm as u32).to_le_bytes());
                meta.extend_from_slice(r.take(l_nm)?);
                (Kind::Tbi, 14, 5, meta, n_ref)
            }
            _ => bail!("not a tabix or CSI index"),
        };
        if n_ref > i32::MAX as u32 {
            bail!("{n_ref} sequences");
        }
        let n_bins = bin_count(n_lvls);
        let mut refs = Vec::with_capacity((n_ref as usize).min(r.left() / 8 + 1));
        for _ in 0..n_ref {
            let n_bin = r.i32()?;
            if n_bin < 0 {
                bail!("a negative number of bins");
            }
            let mut ri = RefIndex::default();
            ri.bins.reserve((n_bin as usize).min(r.left() / 8));
            for _ in 0..n_bin {
                let bin = r.u32()?;
                let loff = if kind == Kind::Csi { r.u64()? } else { 0 };
                let n_chunk = r.i32()?;
                if n_chunk < 0 {
                    bail!("a negative number of chunks");
                }
                let n_chunk = n_chunk as usize;
                if n_chunk > r.left() / 16 {
                    bail!("cut short");
                }
                let mut chunks = Vec::with_capacity(n_chunk);
                for _ in 0..n_chunk {
                    chunks.push((r.u64()?, r.u64()?));
                }
                if ri.bins.insert(bin, Bin { loff, chunks }).is_some() {
                    bail!("bin {bin} is listed twice");
                }
            }
            if kind == Kind::Tbi {
                let n = r.i32()?;
                if n < 0 {
                    bail!("a negative linear index size");
                }
                let n = n as usize;
                if n > r.left() / 8 {
                    bail!("cut short");
                }
                let mut off: Vec<u64> = (0..n).map(|_| r.u64()).collect::<Result<_>>()?;
                // htslib fills the zeros left by older tabix, then the gaps
                let mut k = 0;
                while k < off.len() && off[k] == 0 {
                    k += 1;
                }
                for j in (k + 1..off.len()).rev() {
                    if off[j - 1] == 0 {
                        off[j - 1] = off[j];
                    }
                }
                for l in (0..off.len().saturating_sub(1)).rev() {
                    if off[l] == u64::MAX {
                        off[l] = off[l + 1];
                    }
                }
                for (&key, bin) in ri.bins.iter_mut() {
                    bin.loff = if key < n_bins {
                        let bot = bin_bot(key, n_lvls);
                        if (bot as usize) < off.len() { off[bot as usize] } else { 0 }
                    } else {
                        0
                    };
                }
                ri.linear = off;
            }
            refs.push(ri);
        }
        let tabix = if meta.len() >= 28 {
            let i = |k: usize| i32::from_le_bytes([meta[k], meta[k + 1], meta[k + 2], meta[k + 3]]);
            let conf = TabixConf { preset: i(0), sc: i(4), bc: i(8), ec: i(12), meta_char: i(16), line_skip: i(20) };
            let l_nm = i(24) as u32 as usize;
            if l_nm > meta.len() - 28 {
                bail!("its sequence names are cut short");
            }
            let mut names = Vec::new();
            let mut ids = HashMap::new();
            let nm = &meta[28..28 + l_nm];
            let mut p = 0;
            while p < nm.len() {
                let e = memchr::memchr(0, &nm[p..]).map_or(nm.len(), |i| p + i);
                let name = nm[p..e].to_vec();
                // a name given twice keeps its first number, as tabix's hash
                if !ids.contains_key(&name) {
                    ids.insert(name.clone(), names.len());
                    names.push(name);
                }
                p = e + 1;
            }
            Some((conf, names, ids))
        } else {
            None
        };
        Ok(Index { min_shift, n_lvls, refs, tabix })
    }

    /// The tabix settings (None for the CSI of a BCF).
    pub fn tabix_conf(&self) -> Option<&TabixConf> {
        self.tabix.as_ref().map(|t| &t.0)
    }

    /// The sequence names a tabix index (or a CSI for text) keeps, in
    /// their numbers' order.
    pub fn names(&self) -> Option<&[Vec<u8>]> {
        self.tabix.as_ref().map(|t| t.1.as_slice())
    }

    /// The number of sequence `name` in the index's names.
    pub fn tid(&self, name: &[u8]) -> Option<usize> {
        self.tabix.as_ref().and_then(|t| t.2.get(name).copied())
    }

    /// The first position past what the index can hold (2^29 for tabix).
    pub fn max_pos(&self) -> i64 {
        1i64 << (self.min_shift + 3 * self.n_lvls)
    }

    /// htslib's `hts_itr_query` for sequence `tid` and the 0-based,
    /// half-open interval `beg..end`: the virtual-offset chunks to read,
    /// sorted and merged as htslib merges them. Empty when nothing there
    /// can overlap; [`NoChunks::Bad`] when `end` is before `beg` (after a
    /// negative `beg` is taken as 0).
    pub fn chunks(&self, tid: usize, beg: i64, end: i64) -> std::result::Result<Vec<(u64, u64)>, NoChunks> {
        let Some(ri) = self.refs.get(tid) else { return Ok(Vec::new()) };
        let beg = beg.max(0);
        if end < beg {
            return Err(NoChunks::Bad);
        }
        let mut off = self.candidates(ri, beg, end);
        if off.is_empty() {
            return Ok(off);
        }
        off.sort_unstable();
        // chunks inside the one before
        let mut l = 0;
        for i in 1..off.len() {
            if off[l].1 < off[i].1 {
                l += 1;
                off[l] = off[i];
            }
        }
        off.truncate(l + 1);
        // overlaps (left by merging when indexing)
        for i in 1..off.len() {
            if off[i - 1].1 >= off[i].0 {
                off[i - 1].1 = off[i].0;
            }
        }
        // chunks that meet in one BGZF block
        let mut l = 0;
        for i in 1..off.len() {
            if off[l].1 >> 16 == off[i].0 >> 16 {
                off[l].1 = off[i].1;
            } else {
                l += 1;
                off[l] = off[i];
            }
        }
        off.truncate(l + 1);
        Ok(off)
    }

    /// The chunks of every bin overlapping `beg..end` (beg >= 0 <= end),
    /// cut to `min_off..max_off`, unsorted (htslib's `reg2bins` and the
    /// loop after it; also its multi-region `reg2intervals`).
    fn candidates(&self, ri: &RefIndex, beg: i64, end: i64) -> Vec<(u64, u64)> {
        let mut off = Vec::new();
        if ri.bins.is_empty() {
            return off;
        }
        let maxpos = self.max_pos();
        if beg >= maxpos {
            return off;
        }
        let n_lvls = self.n_lvls;
        let n_bins = bin_count(n_lvls);
        let meta_bin = n_bins + 1;
        let unmapped = match ri.bins.get(&meta_bin) {
            Some(b) if b.chunks.len() > 1 => b.chunks[1].1 != 0,
            _ => true,
        };
        let rel_off = (beg >> self.min_shift) as u64;
        // the lowest bin holding beg, or the nearest one left of it
        let mut bin = bin_first(n_lvls) as u64 + rel_off;
        let mut found = None;
        loop {
            if let Some(b) = u32::try_from(bin).ok().and_then(|k| ri.bins.get(&k)) {
                found = Some(b);
                break;
            }
            let first = (parent(bin) << 3) + 1;
            if bin > first {
                bin -= 1;
            } else {
                bin = parent(bin);
            }
            if bin == 0 {
                break;
            }
        }
        if bin == 0 {
            found = ri.bins.get(&0);
        }
        let mut min_off = found.map_or(0, |b| b.loff);
        if !ri.linear.is_empty() && (rel_off as usize) < ri.linear.len() {
            let lin = &ri.linear;
            let r = rel_off as usize;
            if min_off < lin[r] {
                min_off = lin[r];
            }
            if unmapped {
                let mut tmp: i64 = r as i64 - 1;
                while tmp >= 0 {
                    if lin[tmp as usize] < min_off {
                        min_off = lin[tmp as usize];
                        break;
                    }
                    tmp -= 1;
                }
                if let Some(b) = found
                    && (min_off < b.loff || tmp < 0)
                {
                    min_off = b.loff;
                }
            }
        } else if unmapped && let Some(b) = found {
            min_off = b.loff;
        }
        // the first chunk of a bin right of end
        let max_off = if end <= maxpos {
            // htslib: first + ((end - 1) >> min_shift) + 1, which is first
            // for end 0 ((-1) >> min_shift is -1)
            let mut bin = bin_first(n_lvls) as u64;
            if end > 0 {
                bin += ((end - 1) >> self.min_shift) as u64 + 1;
            }
            if bin >= n_bins as u64 {
                bin = 0;
            }
            loop {
                while bin % 8 == 1 {
                    bin = parent(bin);
                }
                if bin == 0 {
                    break u64::MAX;
                }
                if let Some(b) = u32::try_from(bin).ok().and_then(|k| ri.bins.get(&k))
                    && let Some(c) = b.chunks.first()
                {
                    break c.0;
                }
                bin += 1;
            }
        } else {
            u64::MAX
        };
        for key in self.bins_of(ri, beg, end) {
            for &(u, v) in &ri.bins[&key].chunks {
                if v > min_off && u < max_off {
                    off.push((u.max(min_off), v.min(max_off)));
                }
            }
        }
        off
    }

    /// The bins of `ri` that overlap `beg..end` (htslib's `reg2bins`).
    fn bins_of(&self, ri: &RefIndex, beg: i64, end: i64) -> Vec<u32> {
        let n_lvls = self.n_lvls;
        let mut s = self.min_shift + 3 * n_lvls;
        let end = end.min(1i64 << s);
        let mut out = Vec::new();
        if beg >= end {
            return out;
        }
        let end1 = end - 1;
        let mut count: u64 = 0;
        for _ in 0..=n_lvls {
            count += ((end1 >> s) - (beg >> s) + 1) as u64;
            s = s.wrapping_sub(3);
        }
        if count < ri.bins.len() as u64 * 2 {
            let mut s = self.min_shift + 3 * n_lvls;
            let mut t: i64 = 0;
            for l in 0..=n_lvls {
                let (b, e) = (t + (beg >> s), t + (end1 >> s));
                for i in b..=e {
                    if ri.bins.contains_key(&(i as u32)) {
                        out.push(i as u32);
                    }
                }
                t += 1 << (3 * l);
                s = s.wrapping_sub(3);
            }
        } else {
            let max_shift = (self.min_shift + 3 * n_lvls) as i64;
            for &key in ri.bins.keys() {
                let level = bin_level(key);
                if level > n_lvls {
                    continue;
                }
                let first = bin_first(level) as i64;
                let shift = max_shift - 3 * level as i64;
                let (b, e) = (first + (beg >> shift), first + (end1 >> shift));
                if b <= key as i64 && key as i64 <= e {
                    out.push(key);
                }
            }
        }
        out
    }
}

/// The number of bins of an index with `n_lvls` levels.
fn bin_count(n_lvls: u32) -> u32 {
    (((1u64 << (3 * n_lvls + 3)) - 1) / 7) as u32
}

/// The first bin of level `l`.
fn bin_first(l: u32) -> u32 {
    (((1u64 << (3 * l)) - 1) / 7) as u32
}

fn parent(b: u64) -> u64 {
    (b.wrapping_sub(1)) >> 3
}

fn bin_level(bin: u32) -> u32 {
    let (mut l, mut b) = (0, bin as u64);
    while b != 0 {
        l += 1;
        b = parent(b);
    }
    l
}

/// The first lowest-level bin under `bin` (htslib's `hts_bin_bot`).
fn bin_bot(bin: u32, n_lvls: u32) -> u64 {
    let l = bin_level(bin);
    ((bin - bin_first(l)) as u64) << ((n_lvls - l.min(n_lvls)) * 3)
}

/// A little-endian reader over the index's bytes.
struct Bytes<'a> {
    b: &'a [u8],
    at: usize,
}

impl<'a> Bytes<'a> {
    fn take(&mut self, n: usize) -> Result<&'a [u8]> {
        if n > self.b.len() - self.at {
            bail!("cut short");
        }
        let s = &self.b[self.at..self.at + n];
        self.at += n;
        Ok(s)
    }

    fn left(&self) -> usize {
        self.b.len() - self.at
    }

    fn u32(&mut self) -> Result<u32> {
        let s = self.take(4)?;
        Ok(u32::from_le_bytes([s[0], s[1], s[2], s[3]]))
    }

    fn i32(&mut self) -> Result<i32> {
        Ok(self.u32()? as i32)
    }

    fn u64(&mut self) -> Result<u64> {
        let s = self.take(8)?;
        Ok(u64::from_le_bytes([s[0], s[1], s[2], s[3], s[4], s[5], s[6], s[7]]))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bin_arithmetic_is_htslibs() {
        assert_eq!(bin_count(5), 37449);
        assert_eq!(bin_first(5), 4681);
        assert_eq!(bin_level(4681), 5);
        assert_eq!(bin_level(0), 0);
        assert_eq!(bin_bot(1, 5), 0);
        assert_eq!(bin_bot(2, 5), 4096);
    }

    #[test]
    fn garbage_is_an_error_not_a_panic() {
        for b in [&b""[..], b"TBI\x01", b"CSI\x01\x0e\0\0\0", b"XXXX", b"TBI\x01\xff\xff\xff\x7f"] {
            assert!(Index::parse(b).is_err());
        }
    }
}
