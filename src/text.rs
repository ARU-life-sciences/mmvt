//! Reading VCF text: the header, then the data lines in chunks of whole
//! lines, from plain, gzip, BGZF or zstd input (sniffed by mmft, decoded on
//! several threads) or stdin.

use anyhow::{Context, Result, bail};
use std::io::{self, Read};
use std::path::Path;

/// A VCF being read: its header, then [`VcfText::next_chunk`].
pub struct VcfText {
    src: Box<dyn Read + Send>,
    /// bytes read past the header, the start of the first chunk
    carry: Vec<u8>,
    eof: bool,
    chunk: usize,
    /// the `##` lines, each with its newline
    pub meta: Vec<u8>,
    /// the `#CHROM` line, with its newline
    pub columns: Vec<u8>,
    /// lines read so far (header included), for messages
    pub lines: u64,
}

impl VcfText {
    /// Opens `path` (`-` for stdin) and reads its header.
    pub fn open(path: &Path, threads: usize, chunk: usize) -> Result<VcfText> {
        let what = if path.as_os_str() == "-" { "stdin".to_string() } else { path.display().to_string() };
        let (src, _) = mmft::io::input::open(path, threads).map_err(|e| open_error(e, path, format!("cannot open {what}")))?;
        VcfText::from_reader(src, chunk).with_context(|| format!("cannot read {what}"))
    }

    /// Reads the header from `src`.
    pub fn from_reader(src: Box<dyn Read + Send>, chunk: usize) -> Result<VcfText> {
        let mut t = VcfText {
            src,
            carry: Vec::new(),
            eof: false,
            chunk: chunk.max(1 << 12),
            meta: Vec::new(),
            columns: Vec::new(),
            lines: 0,
        };
        let mut buf = Vec::new();
        let mut start = 0;
        loop {
            // whole lines from `start`
            while let Some(i) = memchr::memchr(b'\n', &buf[start..]) {
                let line = &buf[start..start + i + 1];
                t.lines += 1;
                if line.starts_with(b"##") {
                    t.meta.extend_from_slice(line);
                } else if line.starts_with(b"#CHROM") {
                    t.columns.extend_from_slice(line);
                    t.carry = buf[start + i + 1..].to_vec();
                    return Ok(t);
                } else {
                    bail!("line {}: expected a ## meta line or the #CHROM line", t.lines);
                }
                start += i + 1;
            }
            if t.eof {
                if start < buf.len() && buf[start..].starts_with(b"#CHROM") {
                    t.columns.extend_from_slice(&buf[start..]);
                    t.columns.push(b'\n');
                    return Ok(t);
                }
                bail!("no #CHROM line: this is not a VCF");
            }
            buf.drain(..start);
            start = 0;
            let have = buf.len();
            buf.resize(have + (1 << 16), 0);
            let n = read_some(&mut t.src, &mut buf[have..])?;
            buf.truncate(have + n);
            t.eof = n == 0;
        }
    }

    /// The header text: meta lines and `#CHROM` line.
    pub fn header(&self) -> Vec<u8> {
        let mut h = self.meta.clone();
        h.extend_from_slice(&self.columns);
        h
    }

    /// The next chunk of whole data lines (the last may lack its newline);
    /// None at the end.
    pub fn next_chunk(&mut self) -> io::Result<Option<Vec<u8>>> {
        self.next_chunk_in(Vec::new())
    }

    /// [`VcfText::next_chunk`] into `buf`, a buffer handed back from an
    /// earlier chunk (its bytes are overwritten): its memory is used again,
    /// so a steady stream of chunks allocates nothing and touches no fresh
    /// pages. The chunks are the same whatever buffer is given.
    pub fn next_chunk_in(&mut self, mut buf: Vec<u8>) -> io::Result<Option<Vec<u8>>> {
        // `buf` is kept at its full length and `n` bytes of it are filled,
        // so only bytes past an earlier chunk's end are ever zeroed
        let carried = self.carry.len();
        let mut size = self.chunk;
        buf.resize(size.max(carried + 1), 0);
        buf[..carried].copy_from_slice(&self.carry);
        self.carry.clear();
        let mut n = carried;
        loop {
            if self.eof {
                buf.truncate(n);
                return Ok((n > 0).then_some(buf));
            }
            let have = n;
            let want = size.max(have + 1);
            if buf.len() < want {
                buf.resize(want, 0);
            }
            while n < want {
                let k = read_some(&mut self.src, &mut buf[n..want])?;
                if k == 0 {
                    self.eof = true;
                    break;
                }
                n += k;
            }
            if self.eof {
                buf.truncate(n);
                return Ok((n > 0).then_some(buf));
            }
            if let Some(i) = memchr::memrchr(b'\n', &buf[have..n]) {
                self.carry.extend_from_slice(&buf[have + i + 1..n]);
                buf.truncate(have + i + 1);
                return Ok(Some(buf));
            }
            // a line longer than the chunk
            size = size.max(n * 2);
        }
    }
}

/// Says once which file could not be opened. mmft's error opening a file
/// is "cannot open PATH: (the system's error)", so `what` (mmvt's words for
/// the file, which name it too) takes the place of its first part; to an
/// error reading the file's first bytes, which doesn't name it, `what` is
/// added.
pub(crate) fn open_error(e: anyhow::Error, path: &Path, what: String) -> anyhow::Error {
    if e.to_string() != format!("cannot open {}", path.display()) {
        return e.context(what);
    }
    match e.downcast::<std::io::Error>() {
        Ok(io) => anyhow::Error::new(io).context(what),
        Err(e) => e,
    }
}

/// Opens `path` (`-` for stdin), decompressed (plain, gzip, BGZF or zstd,
/// sniffed by mmft), and says whether it holds BCF rather than VCF text
/// (sniffed by the `BCF` magic, as htslib does).
pub fn open_sniffed(path: &Path, threads: usize) -> Result<(Box<dyn Read + Send>, bool)> {
    let what = if path.as_os_str() == "-" { "stdin".to_string() } else { path.display().to_string() };
    let (mut src, _) = mmft::io::input::open(path, threads).map_err(|e| open_error(e, path, format!("cannot open {what}")))?;
    let mut head = [0u8; 3];
    let n = crate::bcf::read_full(&mut src, &mut head).with_context(|| format!("cannot read {what}"))?;
    let is_bcf = &head[..n] == b"BCF";
    Ok((Box::new(io::Cursor::new(head[..n].to_vec()).chain(src)), is_bcf))
}

fn read_some(src: &mut Box<dyn Read + Send>, buf: &mut [u8]) -> io::Result<usize> {
    loop {
        match src.read(buf) {
            Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
            r => return r,
        }
    }
}

/// The lines of a chunk, without newlines (a `\r` before one is dropped,
/// as htslib drops it) and empty lines passed over.
pub fn lines(chunk: &[u8]) -> impl Iterator<Item = &[u8]> {
    // memchr finds each newline (a line of thousands of samples is long)
    let mut rest = chunk;
    std::iter::from_fn(move || {
        while !rest.is_empty() {
            let (l, r) = match memchr::memchr(b'\n', rest) {
                Some(i) => (&rest[..i], &rest[i + 1..]),
                None => (rest, &rest[rest.len()..]),
            };
            rest = r;
            let l = l.strip_suffix(b"\r").unwrap_or(l);
            if !l.is_empty() {
                return Some(l);
            }
        }
        None
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A reader handing out a few bytes at a time, as pipes do.
    struct Dribble(Vec<u8>, usize, usize);
    impl Read for Dribble {
        fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
            let n = self.2.min(out.len()).min(self.0.len() - self.1);
            out[..n].copy_from_slice(&self.0[self.1..self.1 + n]);
            self.1 += n;
            Ok(n)
        }
    }

    #[test]
    fn header_then_whole_lines() {
        let mut text = b"##fileformat=VCFv4.3\n##x=1\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n".to_vec();
        for i in 0..3000 {
            text.extend_from_slice(format!("c\t{i}\t.\tA\tG\t.\t.\t.\n").as_bytes());
        }
        text.extend_from_slice(b"c\t9\t.\tA\tG\t.\t.\t.");
        for step in [1, 7, 1 << 20] {
            let mut t = VcfText::from_reader(Box::new(Dribble(text.clone(), 0, step)), 4096).unwrap();
            assert_eq!(t.meta, b"##fileformat=VCFv4.3\n##x=1\n");
            assert!(t.columns.starts_with(b"#CHROM"));
            let mut all = t.header();
            let mut n = 0;
            while let Some(c) = t.next_chunk().unwrap() {
                assert!(c.ends_with(b"\n") || c.ends_with(b".\t.\t."));
                n += lines(&c).count();
                all.extend_from_slice(&c);
            }
            assert_eq!(n, 3001);
            assert_eq!(all, text);
        }
    }

    #[test]
    fn not_a_vcf() {
        assert!(VcfText::from_reader(Box::new(&b"chr1\t1\t2\n"[..]), 4096).is_err());
        assert!(VcfText::from_reader(Box::new(&b"##fileformat=VCFv4.3\n"[..]), 4096).is_err());
    }
}
