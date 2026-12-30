//! A parallel BGZF writer that cuts blocks where it is told to, as htslib's
//! `bgzf_write`, `bgzf_flush` and `bgzf_flush_try` do, and reports each
//! block's compressed size: so a record's virtual offset is known, which an
//! index built while writing needs.
//!
//! This is the seam between mmvt's output and [`crate::index::IndexBuilder`]:
//! the writer gives a record's place as a [`Pos`] (block number and offset
//! in the block) when the record is written, and the block's compressed
//! offset once the block is written ([`BlockWriter::coffset`]).
//!
//! Blocks are cut in the caller's thread, so the output does not depend on
//! the number of threads: [`mmio::bgzf::ParWriter`] cuts every block at
//! 0xff00 bytes and can't do this.

use crate::bcf::BcfHeader;
use crate::index::otf::{Finished, Otf, Target};
use std::collections::{BTreeMap, VecDeque};
use std::io::{self, Write};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::mpsc::{Receiver, SyncSender, channel, sync_channel};
use std::sync::{Arc, Mutex, PoisonError};
use std::thread::{self, JoinHandle};

/// Most uncompressed bytes in one block, as htslib (`BGZF_BLOCK_SIZE`).
pub(crate) const BLOCK: usize = mmio::bgzf::BLOCK_DATA;

/// Closed blocks per job handed to a worker.
const JOB_BLOCKS: usize = 32;

/// A place in the uncompressed data: a block and an offset in it (always
/// less than the block's length: a full block is closed at once).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Pos {
    pub block: u64,
    pub within: u32,
}

/// (job number, the blocks' data one after another, their lengths)
type Job = (u64, Vec<u8>, Vec<u32>);

/// What the writer thread hands back: the output, the compressed bytes
/// written and the jobs written.
type Written = (Box<dyn Write + Send>, u64, u64);

/// A BGZF writer. See the [module docs](self).
pub(crate) struct BlockWriter {
    /// the job being filled: closed blocks, then the open one
    buf: Vec<u8>,
    /// lengths of the closed blocks in `buf`
    cuts: Vec<u32>,
    /// bytes of the open block (the end of `buf`)
    open: usize,
    /// the open block's number
    block: u64,
    seq: u64,
    tx: Option<SyncSender<Job>>,
    workers: Vec<JoinHandle<()>>,
    writer: Option<JoinHandle<io::Result<Written>>>,
    /// compressed sizes of the blocks written, job by job (once asked)
    sizes: Receiver<Vec<u32>>,
    /// compressed offsets of blocks `base..`, as far as known
    known: VecDeque<u64>,
    base: u64,
    /// the compressed offset after the last known block
    next: u64,
    /// bytes the inner writer had before the first block
    prefix: u64,
    /// whether the writer thread reports sizes
    report: Arc<AtomicBool>,
    /// every block's size is known (the file is finished)
    complete: bool,
    failed: bool,
}

impl BlockWriter {
    /// Compresses into `inner` on `threads` worker threads at libdeflate
    /// `level`; `inner` already holds `prefix` bytes (a header written
    /// apart), where the first block's compressed offset starts.
    pub(crate) fn new(inner: Box<dyn Write + Send>, threads: usize, level: u32, prefix: u64) -> BlockWriter {
        let threads = threads.max(1);
        let (tx, rx) = sync_channel::<Job>(threads * 2);
        let rx = Arc::new(Mutex::new(rx));
        let (done_tx, done_rx) = sync_channel::<(u64, Vec<u8>, Vec<u32>)>(threads * 4);
        let mut workers = Vec::with_capacity(threads);
        for _ in 0..threads {
            let (rx, done_tx) = (Arc::clone(&rx), done_tx.clone());
            workers.push(thread::spawn(move || {
                let mut c = mmio::bgzf::Compressor::new(level);
                loop {
                    let job = rx.lock().unwrap_or_else(PoisonError::into_inner).recv();
                    let Ok((seq, raw, cuts)) = job else { break };
                    let mut out = Vec::with_capacity(raw.len() / 2 + 1024);
                    let mut sizes = Vec::with_capacity(cuts.len());
                    let mut at = 0;
                    for &n in &cuts {
                        let before = out.len();
                        c.block(&raw[at..at + n as usize], &mut out);
                        sizes.push((out.len() - before) as u32);
                        at += n as usize;
                    }
                    if done_tx.send((seq, out, sizes)).is_err() {
                        break;
                    }
                }
            }));
        }
        drop(done_tx);
        let (size_tx, size_rx) = channel();
        let report = Arc::new(AtomicBool::new(false));
        let report_w = Arc::clone(&report);
        let writer = thread::spawn(move || -> io::Result<Written> {
            let mut inner = inner;
            let mut pending = BTreeMap::new();
            let (mut next, mut total) = (0u64, 0u64);
            while let Ok((seq, out, sizes)) = done_rx.recv() {
                pending.insert(seq, (out, sizes));
                while let Some((out, sizes)) = pending.remove(&next) {
                    inner.write_all(&out)?;
                    total += out.len() as u64;
                    next += 1;
                    if report_w.load(Ordering::Relaxed) {
                        let _ = size_tx.send(sizes);
                    }
                }
            }
            Ok((inner, total, next))
        });
        BlockWriter {
            buf: Vec::with_capacity(BLOCK * JOB_BLOCKS + BLOCK),
            cuts: Vec::with_capacity(JOB_BLOCKS + 1),
            open: 0,
            block: 0,
            seq: 0,
            tx: Some(tx),
            workers,
            writer: Some(writer),
            sizes: size_rx,
            known: VecDeque::new(),
            base: 0,
            next: prefix,
            prefix,
            report,
            complete: false,
            failed: false,
        }
    }

    /// Where the next byte goes.
    pub(crate) fn tell(&self) -> Pos {
        Pos { block: self.block, within: self.open as u32 }
    }

    /// Appends `data`, closing each block as it reaches [`BLOCK`] bytes
    /// (`bgzf_write`).
    pub(crate) fn write(&mut self, mut data: &[u8]) -> io::Result<()> {
        while !data.is_empty() {
            let n = (BLOCK - self.open).min(data.len());
            self.buf.extend_from_slice(&data[..n]);
            self.open += n;
            data = &data[n..];
            if self.open == BLOCK {
                self.close_block()?;
            }
        }
        Ok(())
    }

    /// Closes the open block if it holds anything (`bgzf_flush`).
    pub(crate) fn flush_block(&mut self) -> io::Result<()> {
        if self.open > 0 { self.close_block() } else { Ok(()) }
    }

    /// Closes the open block if `len` more bytes would not fit in it
    /// (`bgzf_flush_try`, before each VCF line).
    pub(crate) fn flush_try(&mut self, len: usize) -> io::Result<()> {
        if self.open + len > BLOCK { self.flush_block() } else { Ok(()) }
    }

    fn close_block(&mut self) -> io::Result<()> {
        self.cuts.push(self.open as u32);
        self.open = 0;
        self.block += 1;
        if self.cuts.len() >= JOB_BLOCKS { self.send() } else { Ok(()) }
    }

    /// Hands the closed blocks to the workers.
    fn send(&mut self) -> io::Result<()> {
        if self.cuts.is_empty() {
            return Ok(());
        }
        let closed = self.buf.len() - self.open;
        let mut rest = Vec::with_capacity(BLOCK * JOB_BLOCKS + BLOCK);
        rest.extend_from_slice(&self.buf[closed..]);
        let mut raw = std::mem::replace(&mut self.buf, rest);
        raw.truncate(closed);
        let cuts = std::mem::replace(&mut self.cuts, Vec::with_capacity(JOB_BLOCKS + 1));
        let sent = self.tx.as_ref().is_some_and(|tx| tx.send((self.seq, raw, cuts)).is_ok());
        if !sent {
            return Err(self.fail());
        }
        self.seq += 1;
        Ok(())
    }

    /// The pipeline stopped (the writer thread failed): shut it down and
    /// give the writer's error.
    fn fail(&mut self) -> io::Error {
        self.failed = true;
        self.tx = None;
        for w in self.workers.drain(..) {
            let _ = w.join();
        }
        match self.writer.take().map(JoinHandle::join) {
            Some(Ok(Err(e))) => e,
            Some(Err(_)) => io::Error::other("BGZF writer thread panicked"),
            _ => io::Error::other("BGZF writer stopped"),
        }
    }

    /// From now on, the blocks' compressed sizes come back
    /// ([`BlockWriter::coffset`]): call before anything is written.
    pub(crate) fn report_sizes(&mut self) -> io::Result<()> {
        if self.seq > 0 {
            return Err(io::Error::other("an index must be asked for before the output is written"));
        }
        self.report.store(true, Ordering::Relaxed);
        Ok(())
    }

    /// Writes the last block and the end block, and waits: the compressed
    /// bytes before the end block (where a virtual offset at the end
    /// points), counting the prefix.
    pub(crate) fn finish(&mut self) -> io::Result<u64> {
        if self.failed {
            return Err(io::Error::other("BGZF output failed earlier"));
        }
        self.flush_block()?;
        self.send()?;
        self.tx = None;
        for w in self.workers.drain(..) {
            let _ = w.join();
        }
        let r = match self.writer.take().map(JoinHandle::join) {
            Some(Ok(Ok((mut inner, total, jobs)))) if jobs == self.seq => {
                inner.write_all(&mmio::bgzf::EOF).and_then(|()| inner.flush()).map(|()| self.prefix + total)
            }
            Some(Ok(Ok((_, _, jobs)))) => Err(io::Error::other(format!("BGZF output incomplete: {jobs} of {} jobs written", self.seq))),
            Some(Ok(Err(e))) => Err(e),
            Some(Err(_)) => Err(io::Error::other("BGZF writer thread panicked")),
            None => Err(io::Error::other("BGZF output finished twice")),
        };
        match r {
            Ok(total) => {
                self.take_sizes();
                self.complete = true;
                debug_assert!(!self.report.load(Ordering::Relaxed) || self.next == total);
                Ok(total)
            }
            Err(e) => {
                self.failed = true;
                Err(e)
            }
        }
    }

    fn take_sizes(&mut self) {
        while let Ok(sizes) = self.sizes.try_recv() {
            for s in sizes {
                self.known.push_back(self.next);
                self.next += s as u64;
            }
        }
    }

    /// The compressed offset of block `block`, once its job is written
    /// ([`BlockWriter::report_sizes`]); the offset after the last block
    /// once finished.
    pub(crate) fn coffset(&mut self, block: u64) -> Option<u64> {
        if block < self.base {
            return None;
        }
        if block - self.base >= self.known.len() as u64 {
            self.take_sizes();
        }
        let i = block - self.base;
        match self.known.get(i as usize) {
            Some(&c) => Some(c),
            None if self.complete && i == self.known.len() as u64 => Some(self.next),
            None => None,
        }
    }

    /// Forgets the compressed offsets of blocks before `block`.
    pub(crate) fn forget_before(&mut self, block: u64) {
        while self.base < block && !self.known.is_empty() {
            self.known.pop_front();
            self.base += 1;
        }
    }
}

impl Drop for BlockWriter {
    /// Unfinished: whatever was sent is written (without the end block, so
    /// the file does not pass for complete).
    fn drop(&mut self) {
        self.tx = None;
        for w in self.workers.drain(..) {
            let _ = w.join();
        }
        if let Some(w) = self.writer.take() {
            let _ = w.join();
        }
    }
}

/// VCF text being written: where the header ends, and the line not yet
/// complete.
struct VcfText {
    in_header: bool,
    /// the next byte starts a line
    line_start: bool,
    /// each line goes in one block unless longer than a block, as
    /// `vcf_write` puts it (`bgzf_flush_try`); off, lines are cut at full
    /// blocks, as `vcf_write_line` writes them (bcftools concat's VCF
    /// passthrough)
    whole_lines: bool,
    carry: Vec<u8>,
}

/// A BCF record being written: its fixed fields as they come, then the
/// bytes left.
struct BcfScan {
    head: [u8; 32],
    have: usize,
    left: u64,
    at: Pos,
}

/// mmvt's BGZF output, in blocks where htslib puts them: VCF text (the
/// header in blocks of its own, then each line in one block) or BCF records
/// (blocks cut when full), indexed as it goes when asked.
pub(crate) struct BgzfOut {
    w: BlockWriter,
    vcf: Option<VcfText>,
    bcf: Option<BcfScan>,
    index: Option<Otf>,
}

impl BgzfOut {
    /// VCF text, header first.
    pub(crate) fn vcf(inner: Box<dyn Write + Send>, threads: usize, level: u32) -> BgzfOut {
        BgzfOut {
            w: BlockWriter::new(inner, threads, level, 0),
            vcf: Some(VcfText { in_header: true, line_start: true, whole_lines: true, carry: Vec::new() }),
            bcf: None,
            index: None,
        }
    }

    /// BCF records (or any bytes), after `prefix` bytes of header already
    /// in `inner`.
    pub(crate) fn raw(inner: Box<dyn Write + Send>, threads: usize, level: u32, prefix: u64) -> BgzfOut {
        BgzfOut { w: BlockWriter::new(inner, threads, level, prefix), vcf: None, bcf: None, index: None }
    }

    /// Indexes the output into `target`: VCF text before anything is
    /// written, BCF records (with their header `bcf`) from here on.
    pub(crate) fn index(&mut self, target: Target, bcf: Option<&BcfHeader>) -> io::Result<()> {
        self.w.report_sizes()?;
        match (&self.vcf, bcf) {
            (Some(v), None) => {
                if !(v.in_header && v.line_start && self.w.tell() == (Pos { block: 0, within: 0 })) {
                    return Err(io::Error::other("an index must be asked for before the output is written"));
                }
                self.index = Some(Otf::vcf(target));
            }
            (None, Some(h)) => {
                self.index = Some(Otf::bcf(target, h, self.w.tell()));
                self.bcf = Some(BcfScan { head: [0; 32], have: 0, left: 0, at: self.w.tell() });
            }
            _ => return Err(io::Error::other("an index of VCF text takes no BCF header, and of BCF its header")),
        }
        Ok(())
    }

    /// Whether the output is VCF text being indexed: then
    /// [`BgzfOut::spans`] is worth giving.
    pub(crate) fn indexes_vcf(&self) -> bool {
        self.index.as_ref().is_some_and(Otf::is_vcf)
    }

    /// The spans of the VCF records to be written next, from the records
    /// they are formatted from ([`Otf::give`]).
    pub(crate) fn spans(&mut self, spans: &[(i64, i64)]) {
        if let Some(ix) = &mut self.index {
            ix.give(spans);
        }
    }

    /// The span of the next VCF record, or None to read it from the text
    /// ([`Otf::give_one`]).
    pub(crate) fn span(&mut self, span: Option<(i64, i64)>) {
        if let Some(ix) = &mut self.index {
            ix.give_one(span);
        }
    }

    /// Whether VCF lines are kept whole in blocks (they are unless
    /// switched off; always when indexed). A line begun goes out first.
    pub(crate) fn whole_lines(&mut self, on: bool) -> io::Result<()> {
        let BgzfOut { w, vcf, index, .. } = self;
        if let Some(v) = vcf {
            if !v.carry.is_empty() {
                let line = std::mem::take(&mut v.carry);
                vcf_line(w, index, &line)?;
            }
            v.whole_lines = on || index.is_some();
        }
        Ok(())
    }

    pub(crate) fn write_all(&mut self, b: &[u8]) -> io::Result<()> {
        if self.vcf.is_some() {
            self.write_vcf(b)?;
        } else if self.bcf.is_some() {
            self.write_bcf(b)?;
        } else {
            self.w.write(b)?;
        }
        if let Some(ix) = &mut self.index {
            ix.resolve(&mut self.w);
        }
        Ok(())
    }

    fn write_vcf(&mut self, mut b: &[u8]) -> io::Result<()> {
        let BgzfOut { w, vcf, index, .. } = self;
        let v = vcf.as_mut().expect("VCF text");
        while v.in_header && !b.is_empty() {
            if v.line_start && b[0] != b'#' {
                // the header is in blocks of its own (`vcf_hdr_write`)
                v.in_header = false;
                w.flush_block()?;
                if let Some(ix) = index {
                    ix.header_end(w.tell())?;
                }
                break;
            }
            let n = memchr::memchr(b'\n', b).map_or(b.len(), |i| i + 1);
            w.write(&b[..n])?;
            if let Some(ix) = index {
                ix.header_text(&b[..n]);
            }
            v.line_start = b[n - 1] == b'\n';
            b = &b[n..];
        }
        if b.is_empty() {
            return Ok(());
        }
        if !v.whole_lines {
            return w.write(b);
        }
        if !v.carry.is_empty() {
            let Some(i) = memchr::memchr(b'\n', b) else {
                v.carry.extend_from_slice(b);
                return Ok(());
            };
            v.carry.extend_from_slice(&b[..=i]);
            let line = std::mem::take(&mut v.carry);
            vcf_line(w, index, &line)?;
            v.carry = line;
            v.carry.clear();
            b = &b[i + 1..];
        }
        while !b.is_empty() {
            match memchr::memchr(b'\n', b) {
                Some(i) => {
                    vcf_line(w, index, &b[..=i])?;
                    b = &b[i + 1..];
                }
                None => {
                    v.carry.extend_from_slice(b);
                    break;
                }
            }
        }
        Ok(())
    }

    fn write_bcf(&mut self, mut b: &[u8]) -> io::Result<()> {
        let BgzfOut { w, bcf, index, .. } = self;
        let s = bcf.as_mut().expect("BCF records");
        while !b.is_empty() {
            if s.left > 0 {
                let n = (s.left.min(b.len() as u64)) as usize;
                w.write(&b[..n])?;
                s.left -= n as u64;
                b = &b[n..];
                continue;
            }
            if s.have == 0 {
                s.at = w.tell();
            }
            let n = (32 - s.have).min(b.len());
            s.head[s.have..s.have + n].copy_from_slice(&b[..n]);
            w.write(&b[..n])?;
            s.have += n;
            b = &b[n..];
            if s.have == 32 {
                let h = &s.head;
                let u32at = |i: usize| u32::from_le_bytes([h[i], h[i + 1], h[i + 2], h[i + 3]]);
                let len = 8 + u32at(0) as u64 + u32at(4) as u64;
                if len < 32 {
                    return Err(io::Error::other("a BCF record shorter than its fixed fields"));
                }
                s.left = len - 32;
                s.have = 0;
                let pos = match u32at(12) {
                    u32::MAX => -1,
                    p => p as i64,
                };
                if let Some(ix) = index {
                    ix.bcf_record(u32at(8) as i32, pos, u32at(16) as i32 as i64, s.at)?;
                }
            }
        }
        Ok(())
    }

    /// Writes what is left, the end block, and gives the index (to write
    /// with [`Finished::write`]).
    pub(crate) fn finish(&mut self) -> io::Result<Option<Finished>> {
        if let Some(v) = &mut self.vcf
            && !v.carry.is_empty()
        {
            let line = std::mem::take(&mut v.carry);
            vcf_line(&mut self.w, &mut self.index, &line)?;
        }
        if let Some(s) = &self.bcf
            && (s.have > 0 || s.left > 0)
        {
            return Err(io::Error::other("the BCF output ends inside a record"));
        }
        let total = self.w.finish()?;
        match self.index.take() {
            Some(ix) => ix.finish(&mut self.w, total).map(Some),
            None => Ok(None),
        }
    }
}

/// A whole VCF line: in a new block if it doesn't fit in this one.
fn vcf_line(w: &mut BlockWriter, index: &mut Option<Otf>, line: &[u8]) -> io::Result<()> {
    w.flush_try(line.len())?;
    if let Some(ix) = index {
        let text = line.strip_suffix(b"\n").unwrap_or(line);
        ix.vcf_line(text, w.tell())?;
    }
    w.write(line)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::Arc;

    #[derive(Clone, Default)]
    struct Shared(Arc<Mutex<Vec<u8>>>);

    impl Write for Shared {
        fn write(&mut self, b: &[u8]) -> io::Result<usize> {
            self.0.lock().unwrap().extend_from_slice(b);
            Ok(b.len())
        }
        fn flush(&mut self) -> io::Result<()> {
            Ok(())
        }
    }

    /// The blocks of a BGZF file: (compressed offset, uncompressed length).
    fn blocks(b: &[u8]) -> Vec<(u64, usize)> {
        let mut out = Vec::new();
        let mut at = 0;
        while at < b.len() {
            let bsize = u16::from_le_bytes([b[at + 16], b[at + 17]]) as usize + 1;
            let isize = u32::from_le_bytes(b[at + bsize - 4..at + bsize].try_into().unwrap()) as usize;
            out.push((at as u64, isize));
            at += bsize;
        }
        out
    }

    #[test]
    fn blocks_are_cut_where_asked_whatever_the_threads() {
        let mut want: Option<Vec<u8>> = None;
        for threads in [1, 3, 8] {
            let out = Shared::default();
            let mut w = BlockWriter::new(Box::new(out.clone()), threads, 6, 0);
            w.report_sizes().unwrap();
            w.write(b"header\n").unwrap();
            w.flush_block().unwrap();
            assert_eq!(w.tell(), Pos { block: 1, within: 0 });
            let line = vec![b'x'; 1000];
            let mut starts = Vec::new();
            for i in 0..300 {
                w.flush_try(line.len() + i).unwrap();
                starts.push(w.tell());
                w.write(&line[..]).unwrap();
                w.write(&vec![b'y'; i]).unwrap();
            }
            let big = vec![b'z'; 3 * BLOCK + 5];
            w.flush_try(big.len()).unwrap();
            w.write(&big).unwrap();
            let total = w.finish().unwrap();
            let bytes = out.0.lock().unwrap().clone();
            assert_eq!(total as usize + 28, bytes.len());
            let b = blocks(&bytes);
            assert_eq!(b[0].1, 7);
            // the lines' blocks (but the last) are as full as a line allows
            assert!(b[1..b.len() - 6].iter().all(|&(_, n)| n <= BLOCK && n > BLOCK - 1300));
            let tail: Vec<usize> = b[b.len() - 5..].iter().map(|x| x.1).collect();
            assert_eq!(tail, [BLOCK, BLOCK, BLOCK, 5, 0]);
            for s in &starts {
                assert_eq!(w.coffset(s.block), Some(b[s.block as usize].0));
            }
            assert_eq!(w.coffset(b.len() as u64 - 1), Some(total));
            match &want {
                None => want = Some(bytes),
                Some(x) => assert!(x == &bytes, "{threads} threads"),
            }
        }
    }

    #[test]
    fn matches_mm_ios_writer_when_cut_at_full_blocks() {
        let data: Vec<u8> = (0..300_000u32).map(|i| (i * 7 % 251) as u8).collect();
        let a = Shared::default();
        let mut w = BlockWriter::new(Box::new(a.clone()), 4, 6, 0);
        w.write(&data[..1234]).unwrap();
        w.write(&data[1234..]).unwrap();
        w.finish().unwrap();
        let b = Shared::default();
        let mut p = mmio::bgzf::ParWriter::new(b.clone(), 2, 6);
        p.write_all(&data).unwrap();
        p.finish().unwrap();
        assert!(*a.0.lock().unwrap() == *b.0.lock().unwrap());
    }
}
