//! Reading BCF 2.2: the magic, the header, then the records in chunks of
//! whole records, from BGZF (compressed, or level 0 as `bcftools -Ou`
//! writes it) or raw BCF, from a file or stdin.

use super::header::BcfHeader;
use super::record::FIXED;
use anyhow::{Context, Result, bail};
use std::io::{self, Read};
use std::path::Path;

/// The first bytes of BCF 2.2, after decompression.
pub const MAGIC: &[u8; 5] = b"BCF\x02\x02";

/// A BCF being read: its header, then [`BcfReader::next_chunk`].
///
/// ```no_run
/// use mmvt::bcf::{BcfReader, BcfRecord, format_record, records};
///
/// let mut r = BcfReader::open("calls.bcf".as_ref(), 4, 1 << 20)?;
/// let hdr = r.header().clone();
/// let mut line = Vec::new();
/// while let Some(chunk) = r.next_chunk()? {
///     for raw in records(&chunk) {
///         let rec = BcfRecord::parse(raw, &hdr)?;
///         let chrom = hdr.contig_name(rec.rid() as usize).unwrap();
///         let dp = hdr.tag_id(b"DP");
///         let depth = rec.info().find(|f| Some(f.key) == dp).and_then(|f| f.values.int(0));
///         line.clear();
///         format_record(&rec, &hdr, &mut line)?; // the VCF line, as htslib writes it
///         let _ = (chrom, depth);
///     }
/// }
/// # Ok::<(), anyhow::Error>(())
/// ```
pub struct BcfReader {
    src: Box<dyn Read + Send>,
    header: BcfHeader,
    /// the header text as stored (up to its NUL)
    text: Vec<u8>,
    carry: Vec<u8>,
    eof: bool,
    chunk: usize,
    /// records handed out so far
    pub records: u64,
}

impl BcfReader {
    /// Opens `path` (`-` for stdin), which must be BCF 2.2 (BGZF or raw),
    /// and reads its header.
    pub fn open(path: &Path, threads: usize, chunk: usize) -> Result<BcfReader> {
        let what = if path.as_os_str() == "-" { "stdin".to_string() } else { path.display().to_string() };
        let (src, _) =
            mmft::io::input::open(path, threads).map_err(|e| crate::text::open_error(e, path, format!("cannot open {what}")))?;
        BcfReader::from_reader(src, chunk).with_context(|| format!("cannot read {what}"))
    }

    /// Reads the magic and the header from `src` (decompressed BCF).
    pub fn from_reader(mut src: Box<dyn Read + Send>, chunk: usize) -> Result<BcfReader> {
        let mut magic = [0u8; 9];
        let n = read_full(&mut src, &mut magic)?;
        if n < 3 || &magic[..3] != b"BCF" {
            bail!("not BCF (no BCF magic)");
        }
        if n < 5 || magic[..5] != MAGIC[..] {
            let v = if n >= 5 { format!(" (this is BCF {}.{})", magic[3], magic[4]) } else { String::new() };
            bail!("only BCF 2.2 can be read{v}");
        }
        if n < 9 {
            bail!("the BCF header is cut short");
        }
        let l_text = u32::from_le_bytes([magic[5], magic[6], magic[7], magic[8]]) as u64;
        let mut text = Vec::with_capacity(l_text.min(1 << 20) as usize);
        (&mut src).take(l_text).read_to_end(&mut text)?;
        if (text.len() as u64) < l_text {
            bail!("the BCF header is cut short ({} of {l_text} bytes)", text.len());
        }
        if let Some(i) = memchr::memchr(0, &text) {
            text.truncate(i);
        }
        let header = BcfHeader::parse(&text).context("bad BCF header")?;
        Ok(BcfReader {
            src,
            header,
            text,
            carry: Vec::new(),
            eof: false,
            chunk: chunk.max(1 << 12),
            records: 0,
        })
    }

    /// The header.
    pub fn header(&self) -> &BcfHeader {
        &self.header
    }

    /// The header text as the file has it (with `IDX` attributes).
    pub fn header_text(&self) -> &[u8] {
        &self.text
    }

    /// The next chunk of whole records, each as [`records`] splits them
    /// (about the chunk size, or one record if that is larger); None at the
    /// end. A record cut short at the end of the input is an error.
    pub fn next_chunk(&mut self) -> Result<Option<Vec<u8>>> {
        self.next_chunk_in(Vec::new())
    }

    /// [`BcfReader::next_chunk`] into `buf`, a buffer handed back from an
    /// earlier chunk (its bytes are overwritten): its memory is used again,
    /// so a steady stream of chunks allocates nothing and touches no fresh
    /// pages. The chunks are the same whatever buffer is given.
    pub fn next_chunk_in(&mut self, mut buf: Vec<u8>) -> Result<Option<Vec<u8>>> {
        // `buf` is kept at its full length and `n` bytes of it are filled,
        // so only bytes past an earlier chunk's end are ever zeroed
        let carried = self.carry.len();
        buf.resize(self.chunk.max(carried), 0);
        buf[..carried].copy_from_slice(&self.carry);
        self.carry.clear();
        let mut n = carried;
        let mut whole = 0usize;
        let mut n_rec = 0u64;
        loop {
            // whole records from `whole`
            while let Some(len) = record_len(&buf[whole..n]) {
                if whole as u64 + len > n as u64 {
                    break;
                }
                whole += len as usize;
                n_rec += 1;
            }
            if whole > 0 && (n >= self.chunk || self.eof) {
                self.carry.extend_from_slice(&buf[whole..n]);
                buf.truncate(whole);
                self.records += n_rec;
                return Ok(Some(buf));
            }
            if self.eof {
                if n == 0 {
                    return Ok(None);
                }
                bail!(
                    "the BCF is cut short: record {} is incomplete ({} bytes at the end)",
                    self.records + n_rec + 1,
                    n - whole
                );
            }
            // read on: to the chunk size, then (a record longer than that)
            // a chunk at a time, so an absurd record length costs no more
            // memory than the input holds
            if n >= self.chunk {
                buf.resize(n + self.chunk, 0);
            }
            while n < buf.len() {
                let k = read_some(&mut self.src, &mut buf[n..])?;
                if k == 0 {
                    self.eof = true;
                    break;
                }
                n += k;
            }
        }
    }
}

/// The length of the record at the start of `b` (its 8 length bytes
/// included), if those bytes are there.
#[inline]
pub(crate) fn record_len(b: &[u8]) -> Option<u64> {
    if b.len() < 8 {
        return None;
    }
    let l_shared = u32::from_le_bytes([b[0], b[1], b[2], b[3]]) as u64;
    let l_indiv = u32::from_le_bytes([b[4], b[5], b[6], b[7]]) as u64;
    // a shared section under 24 bytes is an error found by BcfRecord::parse;
    // count at least the fixed bytes so the walk moves on
    Some((8 + l_shared + l_indiv).max(FIXED as u64))
}

/// The records of a chunk from [`BcfReader::next_chunk`], each with its
/// length bytes, for [`super::BcfRecord::parse`].
pub fn records(chunk: &[u8]) -> impl Iterator<Item = &[u8]> {
    let mut p = 0usize;
    std::iter::from_fn(move || {
        let len = record_len(&chunk[p..])? as usize;
        let r = chunk.get(p..p + len)?;
        p += len;
        Some(r)
    })
}

fn read_some(src: &mut Box<dyn Read + Send>, buf: &mut [u8]) -> io::Result<usize> {
    loop {
        match src.read(buf) {
            Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
            r => return r,
        }
    }
}

/// Reads until `buf` is full or the input ends; the bytes read.
pub(crate) fn read_full(src: &mut Box<dyn Read + Send>, buf: &mut [u8]) -> io::Result<usize> {
    let mut n = 0;
    while n < buf.len() {
        let k = read_some(src, &mut buf[n..])?;
        if k == 0 {
            break;
        }
        n += k;
    }
    Ok(n)
}
