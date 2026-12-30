//! Putting records back in order after normalisation moved some of them
//! left, as `bcftools norm` does: a buffer that each record is bubbled into
//! by position, and from which records are written once the newest is
//! `window` bases (`bcftools norm -w`, 1000) or a sequence past them.
//!
//! This is bcftools' own rule, kept so the order matches it exactly. A
//! record moved further left than the window lands after records already
//! written, so the output is out of order there; bcftools says nothing, and
//! [`SiteBuffer::out_of_order`] counts them so the caller can.

use std::collections::{HashMap, VecDeque};
use std::io::{self, Write};

use crate::writer::{NoSpans, RecordOut};

struct Slot {
    rid: u32,
    pos: i64,
    /// the line and its newline (or a BCF record)
    line: Vec<u8>,
    /// its span for an index ([`RecordOut::span`])
    span: Option<(i64, i64)>,
}

/// See the [module docs](self).
pub struct SiteBuffer {
    window: i64,
    q: VecDeque<Slot>,
    pool: Vec<Vec<u8>>,
    names: HashMap<Vec<u8>, u32>,
    last_name: Vec<u8>,
    last_rid: u32,
    last_out: Option<(u32, i64)>,
    /// records written before one on the same sequence that starts later
    pub out_of_order: u64,
    /// the first of them: sequence and 1-based position
    pub first_out_of_order: Option<(String, i64)>,
    /// records written
    pub written: u64,
    /// add a newline to each record (VCF text; not for BCF)
    newline: bool,
}

impl SiteBuffer {
    /// A buffer holding records until the newest is `window` bases past
    /// them.
    pub fn new(window: i64) -> SiteBuffer {
        SiteBuffer {
            window,
            q: VecDeque::new(),
            pool: Vec::new(),
            names: HashMap::new(),
            last_name: Vec::new(),
            last_rid: u32::MAX,
            last_out: None,
            out_of_order: 0,
            first_out_of_order: None,
            written: 0,
            newline: true,
        }
    }

    /// The same, for records that are not lines (BCF): no newline is added.
    pub fn without_newlines(mut self) -> SiteBuffer {
        self.newline = false;
        self
    }

    fn rid(&mut self, chrom: &[u8]) -> u32 {
        if self.last_rid != u32::MAX && chrom == self.last_name.as_slice() {
            return self.last_rid;
        }
        let n = self.names.len() as u32;
        let rid = *self.names.entry(chrom.to_vec()).or_insert(n);
        self.last_name.clear();
        self.last_name.extend_from_slice(chrom);
        self.last_rid = rid;
        rid
    }

    /// Adds a line (without its newline) on `chrom` starting at `pos0`
    /// (0-based), and writes out the records the window lets go.
    pub fn push<W: Write + ?Sized>(&mut self, chrom: &[u8], pos0: i64, line: &[u8], out: &mut W) -> io::Result<()> {
        self.push_span(chrom, pos0, line, None, &mut NoSpans(out))
    }

    /// [`SiteBuffer::push`], with the span the record is to be indexed by
    /// (None: its text's).
    pub(crate) fn push_span<W: RecordOut + ?Sized>(
        &mut self,
        chrom: &[u8],
        pos0: i64,
        line: &[u8],
        span: Option<(i64, i64)>,
        out: &mut W,
    ) -> io::Result<()> {
        let rid = self.rid(chrom);
        let mut v = self.pool.pop().unwrap_or_default();
        v.clear();
        v.extend_from_slice(line);
        if self.newline {
            v.push(b'\n');
        }
        self.q.push_back(Slot { rid, pos: pos0, line: v, span });
        // one pass from the back, as bcftools swaps neighbours (the rest of
        // the buffer is already in order, so the pass can stop early)
        let mut j = self.q.len() - 1;
        while j > 0 {
            let i = j - 1;
            if self.q[i].rid == self.q[j].rid && self.q[i].pos > self.q[j].pos {
                self.q.swap(i, j);
                j = i;
            } else {
                break;
            }
        }
        let (first, last) = (&self.q[0], &self.q[self.q.len() - 1]);
        if first.rid == last.rid && first.pos == last.pos {
            // bcftools reads on until a record starts elsewhere
            return Ok(());
        }
        let n = if first.rid != last.rid {
            let r = first.rid;
            self.q.iter().take_while(|s| s.rid == r).count()
        } else {
            let (lp, w) = (last.pos, self.window);
            self.q.iter().take_while(|s| lp - s.pos >= w).count()
        };
        self.flush(n, out)
    }

    fn flush<W: RecordOut + ?Sized>(&mut self, n: usize, out: &mut W) -> io::Result<()> {
        for _ in 0..n {
            let s = self.q.pop_front().expect("n is within the buffer");
            if let Some((r, p)) = self.last_out
                && r == s.rid
                && s.pos < p
            {
                self.out_of_order += 1;
                if self.first_out_of_order.is_none() {
                    let name = self.names.iter().find(|(_, v)| **v == s.rid).map(|(k, _)| k.clone()).unwrap_or_default();
                    self.first_out_of_order = Some((String::from_utf8_lossy(&name).into_owned(), s.pos + 1));
                }
            }
            if self.last_out.is_none_or(|(r, p)| r != s.rid || s.pos > p) {
                self.last_out = Some((s.rid, s.pos));
            }
            out.span(s.span);
            out.write_all(&s.line)?;
            self.written += 1;
            self.pool.push(s.line);
        }
        Ok(())
    }

    /// Writes out everything still held.
    pub fn finish<W: Write + ?Sized>(&mut self, out: &mut W) -> io::Result<()> {
        self.finish_spans(&mut NoSpans(out))
    }

    /// [`SiteBuffer::finish`], giving each record's span to `out`.
    pub(crate) fn finish_spans<W: RecordOut + ?Sized>(&mut self, out: &mut W) -> io::Result<()> {
        self.flush(self.q.len(), out)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn run(window: i64, recs: &[(&str, i64)]) -> Vec<String> {
        let mut b = SiteBuffer::new(window);
        let mut out = Vec::new();
        for (c, p) in recs {
            let line = format!("{c}\t{}", p + 1);
            b.push(c.as_bytes(), *p, line.as_bytes(), &mut out).unwrap();
        }
        b.finish(&mut out).unwrap();
        String::from_utf8(out).unwrap().lines().map(String::from).collect()
    }

    #[test]
    fn moved_records_are_put_back_in_order() {
        let got = run(1000, &[("a", 10), ("a", 20), ("a", 15), ("a", 20), ("b", 1), ("b", 0)]);
        assert_eq!(got, ["a\t11", "a\t16", "a\t21", "a\t21", "b\t1", "b\t2"]);
    }

    #[test]
    fn ties_keep_their_order() {
        let mut b = SiteBuffer::new(1000);
        let mut out = Vec::new();
        for (p, tag) in [(5, "x"), (7, "y"), (5, "z")] {
            b.push(b"c", p, format!("c\t{tag}").as_bytes(), &mut out).unwrap();
        }
        b.finish(&mut out).unwrap();
        assert_eq!(out, b"c\tx\nc\tz\nc\ty\n");
    }

    #[test]
    fn a_record_moved_past_the_window_is_out_of_order_and_counted() {
        let mut b = SiteBuffer::new(10);
        let mut out = Vec::new();
        for p in [0, 5, 30, 40, 3] {
            b.push(b"c", p, format!("c\t{}", p + 1).as_bytes(), &mut out).unwrap();
        }
        b.finish(&mut out).unwrap();
        // 0 and 5 went once 30 arrived, 30 once 40 did (40 - 30 >= 10); 3
        // lands after them
        assert_eq!(String::from_utf8(out).unwrap(), "c\t1\nc\t6\nc\t31\nc\t4\nc\t41\n");
        assert_eq!(b.out_of_order, 1);
        assert_eq!(b.first_out_of_order, Some(("c".to_string(), 4)));
    }
}
