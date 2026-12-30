//! `mmvt sort`: a VCF or BCF sorted as `bcftools sort` 1.25 sorts it
//! (vcfsort.c), with the same output byte for byte, ties included.
//!
//! bcftools reads records into a memory block of `0.9 × --max-mem` bytes,
//! sorts each full block and writes it to a temporary file, then merges the
//! files. The order has two rules, and which one meets a pair of records
//! depends on the block boundaries:
//!
//! - **within a block** (`qsort`, made stable): contig number, position,
//!   then the alleles joined by tabs, compared with `strcmp`; ties keep
//!   their input order;
//! - **between blocks** (a heap): contig number, position, then allele by
//!   allele with `strcasecmp` (fewer alleles first when one list is a prefix
//!   of the other); ties go to the earlier block.
//!
//! The two disagree on alleles that differ only in case, and on letters
//! against the characters between `Z` and `a` (`[`, `]` of breakends, `_`).
//! So mmvt counts memory as bcftools does (each record's estimate, then the
//! bytes its packed copy takes, 8-byte aligned) to end its blocks where
//! bcftools ends them, and merges them the same way, including the partial
//! merges bcftools makes when 32 files pile up in a layer (records that pass
//! through one are read back as BCF, which applies htslib's read-time fixes
//! to records that came from VCF). When everything fits in one block (the
//! default 768M holds about 700 MB of records), it is sorted in memory and
//! no temporary file is written.
//!
//! Records are read and encoded on all threads, blocks are sorted on all
//! threads while the next one is read (so up to two blocks are in memory),
//! temporary files are compressed (libdeflate level 1) on all threads, and
//! VCF output is formatted and compressed on all threads. The output does
//! not depend on the thread count.

use crate::bcf::{BcfHeader, BcfReader, BcfRecord, Encoder, Undeclared, bcf_sink, dec_size, format_record, records, shift};
use crate::par::ordered_map;
use crate::text::{VcfText, lines, open_sniffed};
use crate::index::otf::Target;
use crate::writer::{Sink, index_target, open_output};
use anyhow::{Context, Result, anyhow, bail};
use std::cmp::Ordering;
use std::fs::File;
use std::io::{BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use std::sync::mpsc::{SyncSender, sync_channel};

/// bcftools sort's default `--max-mem`, 768M (1M = 10^6 bytes).
pub const DEFAULT_MAX_MEM: u64 = 768_000_000;
/// Temporary files a layer takes before they are merged into one
/// (`MAX_TMP_FILES_PER_LAYER`).
const LAYER_FILES: u32 = 32;
/// Layers of temporary files (`MERGE_LAYERS`).
const LAYERS: usize = 12;
/// Raw bytes per compressed frame of a temporary file.
const FRAME: usize = 1 << 18;
/// Raw bytes of records per batch handed to a thread for output.
const BATCH: usize = 1 << 20;

/// How to sort a file.
#[derive(Clone, Debug)]
pub struct SortOpts {
    /// bcftools' `--max-mem` in bytes, as given: blocks hold 0.9 times this
    pub max_mem: u64,
    /// where temporary files go: a directory (mmvt makes its own directory
    /// in it), or else a prefix (as bcftools' `-T`); None for `$TMPDIR`, else
    /// `/tmp`
    pub temp_dir: Option<PathBuf>,
    /// threads: reading, sorting, compressing
    pub threads: usize,
    /// BGZF output: `None` decides from the output name; for BCF, `false`
    /// writes it uncompressed (as `-O u`)
    pub bgzf: Option<bool>,
    /// BGZF level (libdeflate's, 0-12)
    pub level: u32,
    /// BCF output: `None` decides from the output name (`.bcf`)
    pub bcf: Option<bool>,
    /// a line to add as the last meta line (the `##mm=` provenance record)
    pub provenance: Option<String>,
    /// bytes per chunk of input handed to a thread
    pub chunk: usize,
    /// write a CSI or tabix index of the BGZF output as it is written
    /// (`-W`, [`crate::WriterOpts::write_index`])
    pub write_index: Option<crate::index::IndexFormat>,
}

impl Default for SortOpts {
    fn default() -> Self {
        SortOpts {
            max_mem: DEFAULT_MAX_MEM,
            temp_dir: None,
            threads: 1,
            bgzf: None,
            level: mmio::bgzf::DEFAULT_LEVEL,
            bcf: None,
            provenance: None,
            chunk: 1 << 20,
            write_index: None,
        }
    }
}

/// What [`sort_file`] did.
#[derive(Clone, Debug, Default)]
pub struct SortSummary {
    /// records written
    pub records: u64,
    /// blocks (bcftools writes each to a temporary file)
    pub blocks: u64,
    /// blocks mmvt wrote to temporary files (all but the last)
    pub spilled: u64,
    /// partial merges (32 or more temporary files merged into one)
    pub merges: u64,
    /// files merged into the output (bcftools' "Merging N temporary files")
    pub merged: u64,
    /// bytes written to temporary files, all told (compressed)
    pub temp_bytes: u64,
    /// the temporary directory, if one was made (it is gone by now)
    pub temp_dir: Option<PathBuf>,
    /// the file written, if not stdout
    pub path: Option<PathBuf>,
}

/// bcftools' reading of `--max-mem` (`parse_mem_string`): a number as
/// `strtod` reads it, times 1000, 10^6 or 10^9 if all that follows is `k`,
/// `m` or `g` (any case); anything else after the number is ignored, as
/// bcftools ignores it (`10kb` is 10 bytes).
pub fn parse_max_mem(s: &str) -> Result<u64> {
    let (v, n) = crate::bcf::strnum::strtod(s.as_bytes());
    if n == 0 {
        bail!("-m {s}: not a number of bytes (as bcftools: 768M, 2G, 500k; 1M = 10^6)");
    }
    let f = match s.as_bytes()[n..].to_ascii_lowercase().as_slice() {
        b"k" => 1e3,
        b"m" => 1e6,
        b"g" => 1e9,
        _ => 1.0,
    };
    let mem = v * f;
    if !(0.0..1.8e19).contains(&mem) {
        bail!("-m {s}: give a number of bytes from 0 up");
    }
    Ok(mem as u64)
}

#[inline]
fn le_u32(b: &[u8], i: usize) -> u32 {
    u32::from_le_bytes([b[i], b[i + 1], b[i + 2], b[i + 3]])
}

/// The length of the BCF record at the start of `b`.
#[inline]
fn rec_len(b: &[u8]) -> usize {
    8 + le_u32(b, 0) as usize + le_u32(b, 4) as usize
}

/// A record's contig number and 0-based position, as htslib reads them.
#[inline]
fn rid_pos(b: &[u8]) -> (i32, i64) {
    let p = le_u32(b, 12);
    (le_u32(b, 8) as i32, if p == u32::MAX { -1 } else { p as i64 })
}

/// The alleles of a checked BCF record as `bcf_unpack` unpacks them: `.`
/// for an empty one, else its bytes up to the first NUL.
struct Alleles<'a> {
    b: &'a [u8],
    p: usize,
    left: usize,
}

fn alleles(b: &[u8]) -> Alleles<'_> {
    let (n, t, q) = dec_size(b, 32).expect("a checked record");
    Alleles { b, p: q + (n << shift(t)), left: u16::from_le_bytes([b[26], b[27]]) as usize }
}

impl<'a> Iterator for Alleles<'a> {
    type Item = &'a [u8];

    fn next(&mut self) -> Option<&'a [u8]> {
        if self.left == 0 {
            return None;
        }
        self.left -= 1;
        let (n, t, q) = dec_size(self.b, self.p).expect("a checked record");
        self.p = q + (n << shift(t));
        let d = &self.b[q..self.p];
        Some(if d.is_empty() {
            b"."
        } else {
            match memchr::memchr(0, d) {
                Some(i) => &d[..i],
                None => d,
            }
        })
    }
}

/// Bytes of `x` as bcftools packs it (7 bits a byte).
#[inline]
fn varint_len(x: u64) -> u64 {
    1 + (64 - x.max(1).leading_zeros() as u64 - 1) / 7
}

/// bcftools sort's two numbers for a record: the estimate `buf_push`
/// checks against the room left, and the bytes its packed copy takes
/// (`pack_bcf_data`, before alignment).
fn sizes(b: &[u8]) -> (u64, u64) {
    let shared = (le_u32(b, 0) as u64).wrapping_sub(24);
    let indiv = le_u32(b, 4) as u64;
    let rlen = le_u32(b, 16) as i32 as i64;
    let n_info = u16::from_le_bytes([b[24], b[25]]) as u64;
    let n_allele = u16::from_le_bytes([b[26], b[27]]) as u64;
    let n_sample = (le_u32(b, 28) & 0xff_ffff) as u64;
    let n_fmt = b[31] as u64;
    let mut a = alleles(b);
    let start = a.p;
    let mut joined = 0u64;
    for (i, x) in a.by_ref().enumerate() {
        joined += x.len() as u64 + (i > 0) as u64;
    }
    let unpacked = (a.p - start) as u64;
    // sizeof pos, rid, qual; varint_size of rlen (8 bytes), n_info, n_allele,
    // n_fmt, n_sample (ints), shared.l, indiv.l (size_t); 8 for alignment
    let est = 8 + 4 + 4 + 10 + 5 + 5 + 5 + 5 + 10 + 10 + shared + indiv + unpacked + 8;
    let zig = if rlen < 0 { ((-(rlen + 1)) as u64) << 1 | 1 } else { (rlen as u64) << 1 };
    let data = joined
        + 1
        + varint_len(zig)
        + varint_len(n_info)
        + varint_len(n_allele)
        + varint_len(n_fmt)
        + varint_len(n_sample)
        + varint_len(shared)
        + varint_len(indiv)
        + shared
        + indiv;
    // the struct before the data: len, pos, rid, qual
    (est, 24 + data)
}

/// The alleles joined by tabs, compared with `strcmp` within a block,
/// after contig and position.
fn joined(b: &[u8]) -> impl Iterator<Item = u8> + '_ {
    alleles(b).enumerate().flat_map(|(i, x)| {
        let sep: &[u8] = if i > 0 { b"\t" } else { b"" };
        sep.iter().chain(x).copied()
    })
}

/// The order between blocks (`cmp_bcf_pos_ref_alt`): contig, position,
/// then allele by allele under `strcasecmp`.
fn cmp_merge(a: &[u8], b: &[u8]) -> Ordering {
    rid_pos(a).cmp(&rid_pos(b)).then_with(|| {
        let mut bs = alleles(b);
        for x in alleles(a) {
            let Some(y) = bs.next() else { return Ordering::Greater };
            let c = x.iter().map(u8::to_ascii_lowercase).cmp(y.iter().map(u8::to_ascii_lowercase));
            if c != Ordering::Equal {
                return c;
            }
        }
        if bs.next().is_some() { Ordering::Less } else { Ordering::Equal }
    })
}

/// A record of a block: its contig and position as one number (so most
/// comparisons don't touch the record), and where its bytes are in the
/// block's arena.
#[derive(Clone, Copy, Debug)]
struct Key {
    at: u64,
    off: u64,
    len: u32,
}

/// Contig and position as one number in their order.
#[inline]
fn at_key(b: &[u8]) -> u64 {
    let (rid, pos) = rid_pos(b);
    (((rid as u32) ^ 0x8000_0000) as u64) << 32 | (pos + 1) as u64
}

/// Records in memory, in input order until sorted.
#[derive(Default)]
struct Block {
    arena: Vec<u8>,
    keys: Vec<Key>,
}

impl Block {
    #[inline]
    fn rec(&self, k: &Key) -> &[u8] {
        &self.arena[k.off as usize..k.off as usize + k.len as usize]
    }

    fn push(&mut self, raw: &[u8]) {
        self.keys.push(Key { at: at_key(raw), off: self.arena.len() as u64, len: raw.len() as u32 });
        self.arena.extend_from_slice(raw);
    }

    /// Sorts the records as bcftools sorts a block: contig, position, the
    /// alleles joined by tabs as text ([`joined`]), ties in
    /// input order (a stable sort; on several threads, sorted parts are
    /// merged with the earlier part winning ties).
    fn sort(&mut self, threads: usize) {
        let arena = &self.arena[..];
        let cmp = |a: &Key, b: &Key| {
            a.at.cmp(&b.at).then_with(|| joined(&arena[a.off as usize..]).cmp(joined(&arena[b.off as usize..])))
        };
        let n = self.keys.len();
        let parts = threads.min(n / (1 << 14)).max(1);
        if parts == 1 {
            self.keys.sort_by(cmp);
            return;
        }
        let size = n.div_ceil(parts);
        std::thread::scope(|s| {
            for part in self.keys.chunks_mut(size) {
                s.spawn(move || part.sort_by(cmp));
            }
        });
        let mut runs: Vec<(usize, usize)> = (0..n).step_by(size).map(|a| (a, (a + size).min(n))).collect();
        let mut src = std::mem::take(&mut self.keys);
        let mut dst = src.clone();
        while runs.len() > 1 {
            let mut next = Vec::with_capacity(runs.len().div_ceil(2));
            std::thread::scope(|s| {
                let mut rest = &mut dst[..];
                let mut done = 0;
                for pair in runs.chunks(2) {
                    let (a, e) = (pair[0].0, pair[pair.len() - 1].1);
                    let (out, tail) = std::mem::take(&mut rest).split_at_mut(e - done);
                    rest = tail;
                    done = e;
                    next.push((a, e));
                    let src = &src;
                    if pair.len() == 1 {
                        out.copy_from_slice(&src[a..e]);
                        continue;
                    }
                    let m = pair[0].1;
                    s.spawn(move || merge_into(&src[a..m], &src[m..e], out, cmp));
                }
            });
            std::mem::swap(&mut src, &mut dst);
            runs = next;
        }
        self.keys = src;
    }
}

/// Merges two sorted runs into `out`, `a` winning ties (stable).
fn merge_into(a: &[Key], b: &[Key], out: &mut [Key], cmp: impl Fn(&Key, &Key) -> Ordering) {
    let (mut i, mut j) = (0, 0);
    for o in out.iter_mut() {
        let take_a = j == b.len() || (i < a.len() && cmp(&a[i], &b[j]) != Ordering::Greater);
        if take_a {
            *o = a[i];
            i += 1;
        } else {
            *o = b[j];
            j += 1;
        }
    }
}

/// A temporary file being written: records in frames of whole records,
/// each frame deflated (level 1) and written as its compressed length, raw
/// length and bytes; frames are compressed on `threads` threads.
struct FrameWriter {
    w: BufWriter<File>,
    path: PathBuf,
    frame: Vec<u8>,
    pending: Vec<Vec<u8>>,
    threads: usize,
    bytes: u64,
}

fn deflate(c: &mut libdeflater::Compressor, raw: &[u8]) -> Vec<u8> {
    let mut out = vec![0; c.deflate_compress_bound(raw.len())];
    let n = c.deflate_compress(raw, &mut out).expect("the bound is enough");
    out.truncate(n);
    out
}

fn level1() -> libdeflater::Compressor {
    libdeflater::Compressor::new(libdeflater::CompressionLvl::new(1).expect("level 1 exists"))
}

impl FrameWriter {
    fn create(path: PathBuf, threads: usize) -> Result<FrameWriter> {
        let f = File::create_new(&path).with_context(|| format!("cannot create the temporary file {}", path.display()))?;
        Ok(FrameWriter { w: BufWriter::with_capacity(1 << 20, f), path, frame: Vec::new(), pending: Vec::new(), threads, bytes: 0 })
    }

    fn push(&mut self, rec: &[u8]) -> Result<()> {
        if !self.frame.is_empty() && self.frame.len() + rec.len() > FRAME {
            let f = std::mem::replace(&mut self.frame, Vec::with_capacity(FRAME));
            self.pending.push(f);
            if self.pending.len() >= 4 * self.threads {
                self.flush()?;
            }
        }
        self.frame.extend_from_slice(rec);
        Ok(())
    }

    fn flush(&mut self) -> Result<()> {
        let frames = std::mem::take(&mut self.pending);
        let comp: Vec<Vec<u8>> = if self.threads <= 1 || frames.len() <= 1 {
            let mut c = level1();
            frames.iter().map(|f| deflate(&mut c, f)).collect()
        } else {
            let per = frames.len().div_ceil(self.threads);
            std::thread::scope(|s| {
                let hs: Vec<_> = frames
                    .chunks(per)
                    .map(|fs| {
                        s.spawn(move || {
                            let mut c = level1();
                            fs.iter().map(|f| deflate(&mut c, f)).collect::<Vec<_>>()
                        })
                    })
                    .collect();
                hs.into_iter().flat_map(|h| h.join().expect("compression panicked")).collect()
            })
        };
        for (raw, c) in frames.iter().zip(&comp) {
            self.w.write_all(&(c.len() as u32).to_le_bytes())?;
            self.w.write_all(&(raw.len() as u32).to_le_bytes())?;
            self.w.write_all(c)?;
            self.bytes += 8 + c.len() as u64;
        }
        Ok(())
    }

    /// Writes what is left; returns the bytes written.
    fn finish(mut self) -> Result<u64> {
        if !self.frame.is_empty() {
            let f = std::mem::take(&mut self.frame);
            self.pending.push(f);
        }
        let path = self.path.clone();
        let r = (|| -> Result<u64> {
            self.flush()?;
            self.w.flush()?;
            Ok(self.bytes)
        })();
        r.with_context(|| format!("cannot write the temporary file {}", path.display()))
    }
}

/// A temporary file being read, a frame at a time.
struct FrameReader {
    r: BufReader<File>,
    path: PathBuf,
    comp: Vec<u8>,
    buf: Vec<u8>,
    dec: libdeflater::Decompressor,
    /// the current record, and where the next starts
    cur: (usize, usize),
    next: usize,
}

impl FrameReader {
    fn open(path: &Path) -> Result<FrameReader> {
        let f = File::open(path).with_context(|| format!("cannot read the temporary file {}", path.display()))?;
        Ok(FrameReader {
            r: BufReader::with_capacity(1 << 16, f),
            path: path.to_path_buf(),
            comp: Vec::new(),
            buf: Vec::new(),
            dec: libdeflater::Decompressor::new(),
            cur: (0, 0),
            next: 0,
        })
    }

    /// The next frame into `buf`; false at the end of the file.
    fn frame(&mut self) -> Result<bool> {
        let mut h = [0u8; 8];
        let mut got = 0;
        while got < 8 {
            let n = self.r.read(&mut h[got..])?;
            if n == 0 {
                if got == 0 {
                    return Ok(false);
                }
                bail!("the temporary file {} is cut short", self.path.display());
            }
            got += n;
        }
        let (clen, rlen) = (le_u32(&h, 0) as usize, le_u32(&h, 4) as usize);
        self.comp.resize(clen, 0);
        self.r.read_exact(&mut self.comp)?;
        self.buf.resize(rlen, 0);
        let n = self
            .dec
            .deflate_decompress(&self.comp, &mut self.buf)
            .map_err(|e| anyhow!("the temporary file {} is damaged: {e:?}", self.path.display()))?;
        if n != rlen {
            bail!("the temporary file {} is damaged", self.path.display());
        }
        self.next = 0;
        Ok(true)
    }

    fn advance(&mut self) -> Result<bool> {
        if self.next >= self.buf.len() && !self.frame().with_context(|| format!("reading {}", self.path.display()))? {
            return Ok(false);
        }
        let len = rec_len(&self.buf[self.next..]);
        self.cur = (self.next, self.next + len);
        self.next += len;
        Ok(true)
    }
}

/// One input of a merge: a temporary file, or the block still in memory.
enum Src<'a> {
    Disk(Box<FrameReader>),
    Mem { block: &'a Block, next: usize, cur: usize },
}

impl Src<'_> {
    #[inline]
    fn head(&self) -> &[u8] {
        match self {
            Src::Disk(r) => &r.buf[r.cur.0..r.cur.1],
            Src::Mem { block, cur, .. } => block.rec(&block.keys[*cur]),
        }
    }

    fn advance(&mut self) -> Result<bool> {
        match self {
            Src::Disk(r) => r.advance(),
            Src::Mem { block, next, cur } => {
                if *next < block.keys.len() {
                    *cur = *next;
                    *next += 1;
                    Ok(true)
                } else {
                    Ok(false)
                }
            }
        }
    }
}

/// bcftools' merge: a heap of the inputs by their next record under
/// [`cmp_merge`], ties to the earlier input.
struct Merger<'a> {
    srcs: Vec<Src<'a>>,
    heap: Vec<usize>,
}

impl<'a> Merger<'a> {
    fn new(mut srcs: Vec<Src<'a>>) -> Result<Merger<'a>> {
        let mut live = Vec::with_capacity(srcs.len());
        for (i, s) in srcs.iter_mut().enumerate() {
            if s.advance()? {
                live.push(i);
            }
        }
        let mut m = Merger { srcs, heap: Vec::with_capacity(live.len()) };
        for i in live {
            m.heap.push(i);
            let mut k = m.heap.len() - 1;
            while k > 0 {
                let p = (k - 1) / 2;
                if !m.less(m.heap[k], m.heap[p]) {
                    break;
                }
                m.heap.swap(k, p);
                k = p;
            }
        }
        Ok(m)
    }

    #[inline]
    fn less(&self, i: usize, j: usize) -> bool {
        match cmp_merge(self.srcs[i].head(), self.srcs[j].head()) {
            Ordering::Less => true,
            Ordering::Equal => i < j,
            Ordering::Greater => false,
        }
    }

    /// The next record, if any.
    #[inline]
    fn head(&self) -> Option<&[u8]> {
        self.heap.first().map(|&i| self.srcs[i].head())
    }

    /// Moves past the record [`Merger::head`] gave.
    fn pop(&mut self) -> Result<()> {
        let i = self.heap[0];
        if !self.srcs[i].advance()? {
            let last = self.heap.pop().expect("not empty");
            if self.heap.is_empty() {
                return Ok(());
            }
            self.heap[0] = last;
        }
        let n = self.heap.len();
        let mut k = 0;
        loop {
            let (l, r) = (2 * k + 1, 2 * k + 2);
            let mut m = k;
            if l < n && self.less(self.heap[l], self.heap[m]) {
                m = l;
            }
            if r < n && self.less(self.heap[r], self.heap[m]) {
                m = r;
            }
            if m == k {
                return Ok(());
            }
            self.heap.swap(k, m);
            k = m;
        }
    }
}

/// A directory of mmvt's own for temporary files, removed with all in it
/// when dropped (on success and on error).
struct TempDir {
    path: PathBuf,
}

impl TempDir {
    /// `base` a directory: a new directory in it; else a prefix, as
    /// bcftools takes `-T` (`/scratch/run1.` makes `/scratch/run1.XXXXXX`).
    fn create(base: Option<&Path>) -> Result<TempDir> {
        let prefix = match base {
            Some(b) if b.is_dir() => b.join("mmvt-sort."),
            Some(b) => b.to_path_buf(),
            None => std::env::var_os("TMPDIR")
                .filter(|t| !t.is_empty())
                .map(PathBuf::from)
                .unwrap_or_else(|| PathBuf::from("/tmp"))
                .join("mmvt-sort."),
        };
        use std::hash::{BuildHasher, Hasher};
        const ABC: &[u8] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789";
        let mut last = None;
        for _ in 0..100 {
            let mut h = std::collections::hash_map::RandomState::new().build_hasher();
            h.write_u32(std::process::id());
            h.write_u128(std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map(|d| d.as_nanos()).unwrap_or(0));
            let mut x = h.finish();
            let mut name = prefix.clone().into_os_string();
            for _ in 0..6 {
                name.push(std::str::from_utf8(&[ABC[(x % 62) as usize]]).expect("ASCII"));
                x /= 62;
            }
            let path = PathBuf::from(name);
            #[cfg_attr(not(unix), allow(unused_mut))]
            let mut b = std::fs::DirBuilder::new();
            #[cfg(unix)]
            std::os::unix::fs::DirBuilderExt::mode(&mut b, 0o700);
            match b.create(&path) {
                Ok(()) => return Ok(TempDir { path }),
                Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => last = Some(e),
                Err(e) => return Err(e).with_context(|| format!("cannot make a temporary directory {}", path.display())),
            }
        }
        Err(last.expect("tried")).with_context(|| format!("cannot make a temporary directory {}XXXXXX", prefix.display()))
    }
}

impl Drop for TempDir {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.path);
    }
}

enum Cmd {
    /// sort a block and write it to a temporary file
    Spill(Block),
    /// merge the last N temporary files into one
    Merge(usize),
}

/// The temporary files: written, merged and kept in bcftools' order.
struct Spiller<'h> {
    hdr: &'h BcfHeader,
    base: Option<PathBuf>,
    dir: Option<TempDir>,
    threads: usize,
    files: Vec<PathBuf>,
    count: u64,
    bytes: u64,
}

impl Spiller<'_> {
    fn new_file(&mut self) -> Result<PathBuf> {
        if self.dir.is_none() {
            self.dir = Some(TempDir::create(self.base.as_deref())?);
        }
        let p = self.dir.as_ref().expect("made").path.join(format!("{:05}", self.count));
        self.count += 1;
        Ok(p)
    }

    fn run(&mut self, cmd: Cmd) -> Result<()> {
        match cmd {
            Cmd::Spill(mut b) => {
                b.sort(self.threads);
                let path = self.new_file()?;
                let mut w = FrameWriter::create(path.clone(), self.threads)?;
                for k in &b.keys {
                    w.push(b.rec(k))?;
                }
                drop(b);
                self.bytes += w.finish()?;
                self.files.push(path);
            }
            Cmd::Merge(n) => {
                let from = self.files.len() - n;
                let path = self.new_file()?;
                let mut w = FrameWriter::create(path.clone(), self.threads)?;
                let srcs = self.files[from..]
                    .iter()
                    .map(|p| FrameReader::open(p).map(|r| Src::Disk(Box::new(r))))
                    .collect::<Result<Vec<_>>>()?;
                let mut m = Merger::new(srcs)?;
                // bcftools writes the merged file as BCF and reads it back
                // with bcf_read, which fixes records as it reads them
                let mut rec = Vec::new();
                while let Some(r) = m.head() {
                    rec.clear();
                    rec.extend_from_slice(r);
                    BcfRecord::parse_mut(&mut rec, self.hdr)?;
                    w.push(&rec)?;
                    m.pop()?;
                }
                drop(m);
                self.bytes += w.finish()?;
                for p in self.files.drain(from..) {
                    std::fs::remove_file(&p).with_context(|| format!("cannot remove the temporary file {}", p.display()))?;
                }
                self.files.push(path);
            }
        }
        Ok(())
    }
}

/// The spiller, on this thread (one thread) or its own.
enum Spill<'s, 'h> {
    Here(Spiller<'h>),
    Thread(SyncSender<Cmd>, std::thread::ScopedJoinHandle<'s, Result<Spiller<'h>>>),
}

impl<'h> Spill<'_, 'h> {
    fn send(&mut self, cmd: Cmd) -> Result<()> {
        match self {
            Spill::Here(s) => s.run(cmd),
            Spill::Thread(tx, _) => tx.send(cmd).map_err(|_| anyhow!("the thread writing temporary files stopped")),
        }
    }

    fn finish(self) -> Result<Spiller<'h>> {
        match self {
            Spill::Here(s) => Ok(s),
            Spill::Thread(tx, h) => {
                drop(tx);
                h.join().expect("the thread writing temporary files panicked")
            }
        }
    }
}

/// bcftools' block accounting (`buf_push`, `buf_flush`, `do_partial_merge`).
struct Accounts {
    max_mem: u64,
    mem: u64,
    layers: [u32; LAYERS],
    blocks: u64,
    merges: u64,
}

impl Accounts {
    /// Before a block is written: if the first layer is full, merges as
    /// many layers as are full into one file of the layer above.
    fn before_flush(&mut self, spill: &mut Spill) -> Result<()> {
        if self.layers[0] < LAYER_FILES {
            return Ok(());
        }
        let (mut to, mut n) = (0, 0usize);
        while to < LAYERS && self.layers[to] >= LAYER_FILES {
            n += self.layers[to] as usize;
            self.layers[to] = 0;
            to += 1;
        }
        if to == LAYERS {
            to = LAYERS - 1;
        }
        spill.send(Cmd::Merge(n))?;
        self.layers[to] += 1;
        self.merges += 1;
        Ok(())
    }
}

/// A chunk of input as records: their bytes, and per record its length and
/// bcftools' two sizes.
struct Parsed {
    data: Vec<u8>,
    recs: Vec<(u32, u64, u64)>,
}

enum Input {
    Vcf(VcfText),
    Bcf(Box<BcfReader>),
}

fn at(line: &[u8]) -> String {
    let mut f = line.splitn(3, |&b| b == b'\t');
    let chrom = f.next().unwrap_or_default();
    let pos = f.next().unwrap_or_default();
    format!("{}:{}", String::from_utf8_lossy(chrom), String::from_utf8_lossy(pos))
}

/// Sorts `input` (`-` for stdin; VCF or BCF, sniffed) into `output` (`-`
/// for stdout) as `bcftools sort` does. The output is opened only once the
/// input has been read, as bcftools opens it.
pub fn sort_file(input: &Path, output: &Path, opts: &SortOpts) -> Result<SortSummary> {
    let threads = opts.threads.max(1);
    let what = if input.as_os_str() == "-" { "stdin".to_string() } else { input.display().to_string() };
    // refused before sorting (bcftools sorts, then fails)
    let index = index_target(output, opts.write_index, opts.bcf, opts.bgzf)?;
    let (src, is_bcf) = open_sniffed(input, threads)?;
    let mut inp = if is_bcf {
        Input::Bcf(Box::new(BcfReader::from_reader(src, opts.chunk).with_context(|| format!("cannot read {what}"))?))
    } else {
        Input::Vcf(VcfText::from_reader(src, opts.chunk).with_context(|| format!("cannot read {what}"))?)
    };
    // the header as bcf_hdr_read reads it (bcftools sort works on it, not a copy)
    let hdr: BcfHeader = match &inp {
        Input::Bcf(r) => r.header().clone(),
        Input::Vcf(v) => BcfHeader::parse(&v.header()).with_context(|| format!("the header of {what}"))?,
    };
    let nsamples = hdr.samples().len();
    let mut acct = Accounts { max_mem: (opts.max_mem as f64 * 0.9) as u64, mem: 0, layers: [0; LAYERS], blocks: 0, merges: 0 };
    let mut summary = SortSummary::default();
    let progress = mmio::log::progress("sorting", None, mmio::log::Unit::Count("records"));
    let hdr_ref = &hdr;

    std::thread::scope(|s| -> Result<SortSummary> {
        let spiller = Spiller { hdr: hdr_ref, base: opts.temp_dir.clone(), dir: None, threads, files: Vec::new(), count: 0, bytes: 0 };
        let mut spill = if threads > 1 {
            let (tx, rx) = sync_channel::<Cmd>(0);
            let mut sp = spiller;
            let h = s.spawn(move || -> Result<Spiller> {
                for cmd in rx {
                    sp.run(cmd)?;
                }
                Ok(sp)
            });
            Spill::Thread(tx, h)
        } else {
            Spill::Here(spiller)
        };

        // read, encode and count, block by block
        let mut cur = Block::default();
        let workers = (0..threads).map(|_| Encoder::new()).collect();
        let read = ordered_map(
            workers,
            || match &mut inp {
                Input::Vcf(v) => Ok(v.next_chunk()?),
                Input::Bcf(r) => r.next_chunk(),
            },
            |enc: &mut Encoder, mut chunk: Vec<u8>| -> Result<Parsed> {
                let mut p = Parsed { data: Vec::with_capacity(chunk.len()), recs: Vec::new() };
                if is_bcf {
                    let lens: Vec<usize> = records(&chunk).map(<[u8]>::len).collect();
                    let mut at_rec = 0;
                    for len in lens {
                        let raw = &mut chunk[at_rec..at_rec + len];
                        at_rec += len;
                        let rec = BcfRecord::parse_mut(raw, hdr_ref)?;
                        if rec.n_sample() != nsamples {
                            let chrom = usize::try_from(rec.rid()).ok().and_then(|r| hdr_ref.contig_name(r)).unwrap_or(b"?");
                            bail!(
                                "bad BCF record at {}:{}: it has {} samples, the header {nsamples}",
                                String::from_utf8_lossy(chrom),
                                rec.pos() + 1,
                                rec.n_sample()
                            );
                        }
                        let (est, packed) = sizes(rec.raw());
                        p.recs.push((len as u32, est, packed));
                        p.data.extend_from_slice(rec.raw());
                    }
                } else {
                    for line in lines(&chunk) {
                        let start = p.data.len();
                        match enc.encode(hdr_ref, line, &mut p.data) {
                            Ok(()) => {}
                            Err(e) if e.is::<Undeclared>() => {
                                bail!("{}: {e}; bcftools sort refuses such records too", at(line))
                            }
                            Err(e) => return Err(e.context(at(line))),
                        }
                        let (est, packed) = sizes(&p.data[start..]);
                        p.recs.push(((p.data.len() - start) as u32, est, packed));
                    }
                }
                Ok(p)
            },
            |p: Parsed| {
                progress.add(p.recs.len() as u64);
                let mut off = 0;
                for &(len, est, packed) in &p.recs {
                    let raw = &p.data[off..off + len as usize];
                    off += len as usize;
                    summary.records += 1;
                    // buf_push: a record that doesn't fit ends its block
                    let overflow = est > acct.max_mem.wrapping_sub(acct.mem);
                    cur.push(raw);
                    if overflow {
                        acct.before_flush(&mut spill)?;
                        spill.send(Cmd::Spill(std::mem::take(&mut cur)))?;
                        acct.layers[0] += 1;
                        acct.blocks += 1;
                        acct.mem = 0;
                    } else {
                        acct.mem = ((acct.mem + 7) & !7) + packed;
                    }
                }
                Ok(())
            },
        );
        // the last block stays in memory (bcftools writes it too, after a
        // partial merge if the first layer is full)
        let last = read.and_then(|_| {
            if !cur.keys.is_empty() {
                acct.before_flush(&mut spill)?;
                acct.blocks += 1;
            }
            Ok(())
        });
        progress.finish();
        let sp = match (last, spill.finish()) {
            (_, Err(e)) => return Err(e),
            (Err(e), Ok(_)) => return Err(e.context(what.clone())),
            (Ok(()), Ok(sp)) => sp,
        };
        summary.blocks = acct.blocks;
        summary.merges = acct.merges;
        summary.spilled = acct.blocks - (!cur.keys.is_empty()) as u64;
        summary.temp_bytes = sp.bytes;
        summary.temp_dir = sp.dir.as_ref().map(|d| d.path.clone());
        summary.merged = sp.files.len() as u64 + (!cur.keys.is_empty()) as u64;
        cur.sort(threads);

        // merge into the output
        let mut srcs = sp
            .files
            .iter()
            .map(|p| FrameReader::open(p).map(|r| Src::Disk(Box::new(r))))
            .collect::<Result<Vec<_>>>()?;
        if !cur.keys.is_empty() {
            srcs.push(Src::Mem { block: &cur, next: 0, cur: 0 });
        }
        let mut m = Merger::new(srcs)?;
        summary.path = write_sorted(&mut m, hdr_ref, output, opts, threads, index.as_ref())?;
        drop(m);
        drop(sp);
        Ok(summary)
    })
}

/// VCF text formatted from a batch of records, with each record's span.
type Formatted = (Vec<u8>, Vec<(i64, i64)>);

/// Writes the header and the merged records to `output`.
fn write_sorted(
    m: &mut Merger,
    hdr: &BcfHeader,
    output: &Path,
    opts: &SortOpts,
    threads: usize,
    index: Option<&Target>,
) -> Result<Option<PathBuf>> {
    let (w, to_bcf, bgzf, path) = open_output(output, opts.bcf, opts.bgzf)?;
    let prov = opts.provenance.as_deref().map(|p| p.trim_end_matches('\n').as_bytes().to_vec());
    let mut out = if to_bcf {
        let mut h = hdr.clone();
        if let Some(p) = &prov {
            h.append(p)?;
        }
        let mut s = bcf_sink(w, &h, threads, if bgzf { opts.level } else { 0 })?.0;
        s.index(index, Some(&h))?;
        s
    } else {
        let mut s = Sink::new(w, bgzf, threads, opts.level);
        s.index(index, None)?;
        s.write_all(&hdr.meta_text(false))?;
        if let Some(p) = &prov {
            s.write_all(p)?;
            s.write_all(b"\n")?;
        }
        s.write_all(&hdr.columns_text())?;
        s
    };
    let what = || match &path {
        Some(p) => format!("cannot write {}", p.display()),
        None => "cannot write to stdout".to_string(),
    };
    let mut batch = Vec::new();
    if to_bcf {
        while let Some(r) = m.head() {
            batch.extend_from_slice(r);
            m.pop()?;
            if batch.len() >= BATCH {
                out.write_all(&batch).with_context(what)?;
                batch.clear();
            }
        }
        out.write_all(&batch).with_context(what)?;
    } else {
        // VCF: formatted on all threads, in batches of records (with each
        // record's span for the index, from its rlen as read)
        let spans = out.indexes_vcf();
        ordered_map(
            vec![(); threads],
            || -> Result<Option<Vec<u8>>> {
                let mut batch = Vec::with_capacity(BATCH + (1 << 16));
                while let Some(r) = m.head() {
                    batch.extend_from_slice(r);
                    m.pop()?;
                    if batch.len() >= BATCH {
                        break;
                    }
                }
                Ok((!batch.is_empty()).then_some(batch))
            },
            |_, batch: Vec<u8>| -> Result<Formatted> {
                let mut text = Vec::with_capacity(batch.len() * 2);
                let mut sp = Vec::new();
                let mut p = 0;
                while p < batch.len() {
                    let len = rec_len(&batch[p..]);
                    let rec = BcfRecord::parse(&batch[p..p + len], hdr)?;
                    format_record(&rec, hdr, &mut text)?;
                    text.push(b'\n');
                    if spans {
                        sp.push((rec.pos(), rec.pos() + rec.rlen()));
                    }
                    p += len;
                }
                Ok((text, sp))
            },
            |(text, sp)| {
                out.spans(&sp);
                out.write_all(&text).with_context(what)
            },
        )?;
    }
    out.finish().with_context(what)?;
    Ok(path)
}

#[cfg(test)]
mod tests {
    use super::*;

    const H: &str = "##fileformat=VCFv4.3\n##contig=<ID=chr1,length=1000>\n##contig=<ID=chr2,length=1000>\n\
                     ##INFO=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n\
                     #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";

    fn enc(lines: &[&str]) -> (BcfHeader, Vec<Vec<u8>>) {
        let h = BcfHeader::parse(H.as_bytes()).unwrap();
        let mut e = Encoder::new();
        let recs = lines
            .iter()
            .map(|l| {
                let mut o = Vec::new();
                e.encode(&h, l.as_bytes(), &mut o).unwrap();
                o
            })
            .collect();
        (h, recs)
    }

    #[test]
    fn max_mem_is_read_as_bcftools_reads_it() {
        let p = |s| parse_max_mem(s).unwrap();
        assert_eq!(p("768M"), 768_000_000);
        assert_eq!(p("768m"), 768_000_000);
        assert_eq!(p("1.5k"), 1500);
        assert_eq!(p("2G"), 2_000_000_000);
        assert_eq!(p("10kb"), 10, "an unknown suffix is ignored");
        assert_eq!(p("10 k"), 10);
        assert_eq!(p(" 1e3k"), 1_000_000);
        assert_eq!(p("0"), 0);
        assert!(parse_max_mem("k").is_err());
        assert!(parse_max_mem("").is_err());
        assert!(parse_max_mem("-5M").is_err());
        assert!(parse_max_mem("inf").is_err());
        assert!(parse_max_mem("nan").is_err());
        // blocks hold 0.9 times it, truncated as size_t
        assert_eq!((DEFAULT_MAX_MEM as f64 * 0.9) as u64, 691_200_000);
        assert_eq!((10_000f64 * 0.9) as u64, 9_000);
    }

    #[test]
    fn varints_are_counted_as_bcftools_packs_them() {
        for (x, n) in [(0, 1), (1, 1), (127, 1), (128, 2), (16383, 2), (16384, 3), (u64::MAX, 10)] {
            assert_eq!(varint_len(x), n, "{x}");
        }
    }

    /// The two orders, on the records of the probe run with bcftools 1.25
    /// (in memory: A G, A T, A [chr1:5[G, B G, a G; one record per block,
    /// `-m 0`: A [chr1:5[G, a G, A G, A T, B G).
    #[test]
    fn block_and_merge_orders_differ_as_bcftools_does() {
        let (_, recs) = enc(&[
            "chr1\t5\t.\ta\tG\t.\t.\t.",
            "chr1\t5\t.\tB\tG\t.\t.\t.",
            "chr1\t5\t.\tA\tG\t.\t.\t.",
            "chr1\t5\t.\tA\t[chr1:5[G\t.\t.\t.",
            "chr1\t5\t.\tA\tT\t.\t.\t.",
        ]);
        let mut b = Block::default();
        for r in &recs {
            b.push(r);
        }
        b.sort(1);
        let order: Vec<usize> = b.keys.iter().map(|k| recs.iter().position(|r| r == b.rec(k)).unwrap()).collect();
        assert_eq!(order, [2, 4, 3, 1, 0]);
        let blocks: Vec<Block> = recs
            .iter()
            .map(|r| {
                let mut b = Block::default();
                b.push(r);
                b
            })
            .collect();
        let srcs = blocks.iter().map(|b| Src::Mem { block: b, next: 0, cur: 0 }).collect();
        let mut m = Merger::new(srcs).unwrap();
        let mut order = Vec::new();
        while let Some(r) = m.head() {
            order.push(recs.iter().position(|x| x == r).unwrap());
            m.pop().unwrap();
        }
        assert_eq!(order, [3, 0, 2, 4, 1]);
    }

    #[test]
    fn a_parallel_block_sort_is_the_stable_sort() {
        // many ties: 3 positions, alleles in few spellings
        let spell = ["A\tG", "a\tG", "A\tT", "AC\tA", "A\t[chr1:5[G", "A\tG,T"];
        let mut lines = Vec::new();
        let mut x = 12345u64;
        for _ in 0..40_000 {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            let (r, a) = (spell[(x % 6) as usize].split_once('\t').unwrap(), (x >> 8) % 3);
            lines.push(format!("chr{}\t{}\t.\t{}\t{}\t.\t.\tDP={}", 1 + (x >> 20) % 2, 5 + a, r.0, r.1, x % 1000));
        }
        let refs: Vec<&str> = lines.iter().map(String::as_str).collect();
        let (_, recs) = enc(&refs);
        let mut one = Block::default();
        for r in &recs {
            one.push(r);
        }
        let mut many = Block { arena: one.arena.clone(), keys: one.keys.clone() };
        one.sort(1);
        many.sort(7);
        let a: Vec<u64> = one.keys.iter().map(|k| k.off).collect();
        let b: Vec<u64> = many.keys.iter().map(|k| k.off).collect();
        assert_eq!(a, b);
    }

    #[test]
    fn sizes_follow_pack_bcf_data() {
        let (_, recs) = enc(&["chr1\t5\t.\tAC\tA,G\t.\t.\tDP=3"]);
        let r = &recs[0];
        let shared = le_u32(r, 0) as u64 - 24;
        let (est, packed) = sizes(r);
        // alleles: 3 typed strings of 1 + 2, 1 + 1, 1 + 1 bytes
        assert_eq!(est, 74 + shared + 7);
        // "AC\tA\tG\0", rlen 2 (zigzag 4), n_info 1, n_allele 3, n_fmt 0,
        // n_sample 0, shared.l, indiv.l 0: one byte each
        assert_eq!(packed, 24 + 7 + 7 + shared);
    }

    #[test]
    fn temporary_files_read_back_and_the_directory_goes() {
        // $TMPDIR, else /tmp
        let base = std::env::temp_dir();
        let d = TempDir::create(Some(&base)).unwrap();
        let dir = d.path.clone();
        assert!(dir.file_name().unwrap().to_string_lossy().starts_with("mmvt-sort."));
        let lines: Vec<String> = (1..5000).map(|i| format!("chr1\t{i}\t.\tA\tG\t.\t.\tDP={i}")).collect();
        let refs: Vec<&str> = lines.iter().map(String::as_str).collect();
        let (_, recs) = enc(&refs);
        let p = dir.join("00000");
        let mut w = FrameWriter::create(p.clone(), 3).unwrap();
        for r in &recs {
            w.push(r).unwrap();
        }
        assert!(w.finish().unwrap() > 0);
        let mut r = FrameReader::open(&p).unwrap();
        for want in &recs {
            assert!(r.advance().unwrap());
            assert_eq!(&r.buf[r.cur.0..r.cur.1], &want[..]);
        }
        assert!(!r.advance().unwrap());
        drop(d);
        assert!(!dir.exists());
        // a prefix, as bcftools takes -T
        let d = TempDir::create(Some(&base.join("sortprefix."))).unwrap();
        assert!(d.path.file_name().unwrap().to_string_lossy().starts_with("sortprefix."));
    }
}
