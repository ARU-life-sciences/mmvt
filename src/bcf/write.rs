//! Writing BCF as htslib 1.25 writes it: the magic and header text (with a
//! closing NUL) in BGZF blocks of their own, then the records in full
//! blocks, then the BGZF end block. Uncompressed BCF (`-O u`) is BGZF at
//! level 0 (stored blocks), as htslib writes it.

use super::header::BcfHeader;
use super::read::MAGIC;
use crate::writer::Sink;
use std::io::{self, Write};

/// htslib's levels (0 to 9, as in `-O b5`) as libdeflate's (0 to 12), as
/// htslib maps them (`bgzf_compress`); htslib's default is 6, which is 7.
pub fn htslib_level(level: u32) -> u32 {
    const MAP: [u32; 10] = [0, 1, 2, 3, 5, 6, 7, 8, 10, 12];
    MAP[level.min(9) as usize]
}

/// The magic, the header's length and its text as BCF stores them.
pub fn header_bytes(hdr: &BcfHeader) -> Vec<u8> {
    let text = hdr.to_text(true);
    let mut out = Vec::with_capacity(text.len() + 10);
    out.extend_from_slice(MAGIC);
    out.extend_from_slice(&(text.len() as u32 + 1).to_le_bytes());
    out.extend_from_slice(&text);
    out.push(0);
    out
}

/// Writes the header to `w` in blocks of its own (as htslib's
/// `bgzf_flush` after the header leaves it), then hands `w` to a parallel
/// BGZF writer for the records. `level` is libdeflate's (0 stores).
pub(crate) fn sink(mut w: Box<dyn Write + Send>, hdr: &BcfHeader, threads: usize, level: u32) -> io::Result<Sink> {
    let mut blocks = Vec::new();
    mmio::bgzf::compress(&header_bytes(hdr), level, &mut blocks);
    w.write_all(&blocks)?;
    Ok(Sink::Bgzf(mmio::bgzf::ParWriter::new(w, threads.max(1), level)))
}

/// Whether a name asks for BCF (`.bcf`, in any case, as bcftools reads it).
pub fn is_bcf_name(p: &std::path::Path) -> bool {
    p.to_string_lossy().to_ascii_lowercase().ends_with(".bcf")
}
