//! bcftools 1.25's sort buffer for `norm` with `-m +` and `-d`: records
//! are bubbled in by position, and when it lets records go
//! (`flush_buffer()` in vcfnorm.c) it joins records at one position
//! (`mrows_*`) or drops duplicates there (`-d`) on the way out.
//!
//! The rule for when records go is [`crate::sort::SiteBuffer`]'s, but
//! looked at only after each input line (a split line's records go in
//! together), as bcftools does. Duplicates are looked for among the
//! records let go together, and `-d` is ignored with `-m +`, as in
//! bcftools. Records to join wait until one at another position comes, or
//! until a flush empties the buffer.

use super::merge::Merger;
use super::rec::Built;
use super::rmdup::Seen;
use super::{RmDup, upper_line};
use crate::bcf::{BcfHeader, BcfRecord, Encoder, LiveHeader, Undeclared, format_record, format_sites, raw_at};
use crate::norm::{AlleleCase, Normaliser};
use crate::writer::RecordOut;
use anyhow::{Context, Result};
use std::collections::{HashMap, VecDeque};
use std::sync::Arc;

const VCF_REF: u8 = 0;
const VCF_SNP: u8 = 1;
const VCF_MNP: u8 = 2;
const VCF_INDEL: u8 = 4;
const VCF_OTHER: u8 = 8;

/// A record handed to the buffer.
pub(crate) struct Incoming<'a> {
    pub chrom: &'a [u8],
    pub pos0: i64,
    /// the bytes to write (a line without its newline, or a BCF record)
    pub out: &'a [u8],
    /// the record as BCF before its letter case was set (`-m +`), or as a
    /// VCF line if `text` (encoded only if it is joined)
    pub bcf: &'a [u8],
    pub text: bool,
    /// its `-d exact` key
    pub key: &'a [u8],
    pub vtype: u8,
    pub case_changed: bool,
    /// its alleles in lower case, each ended by a NUL (`-S lex`)
    pub als: &'a [u8],
    /// its span for an index ([`RecordOut::span`]), None to read the text's
    pub span: Option<(i64, i64)>,
    /// `-i`/`-e` left it as it is: written as it is, not joined or
    /// dropped as a duplicate (bcftools' `pass` 0)
    pub filtered: bool,
}

#[derive(Default)]
struct Slot {
    rid: u32,
    pos: i64,
    out: Vec<u8>,
    bcf: Vec<u8>,
    text: bool,
    key: Vec<u8>,
    vtype: u8,
    case_changed: bool,
    als: Vec<u8>,
    span: Option<(i64, i64)>,
    filtered: bool,
}

/// See the [module docs](self).
pub(crate) struct OpsBuffer {
    window: i64,
    /// the header records are read with: the input's, plus the lines
    /// htslib assumes for names it lacks, added as records first use them
    pub live: LiveHeader,
    /// the header bcftools writes with, made before any line was added: a
    /// joined record keeps only the INFO and FORMAT fields it defines
    /// (BCF-60)
    init: Arc<BcfHeader>,
    /// names added while records were joined, with the record
    pub firsts: Vec<(Undeclared, String)>,
    to_bcf: bool,
    q: VecDeque<Slot>,
    pool: Vec<Slot>,
    names: HashMap<Vec<u8>, u32>,
    last_name: Vec<u8>,
    last_rid: u32,
    last_out: Option<(u32, i64)>,
    /// `-d` (not with `-m +`)
    pub rmdup: Option<RmDup>,
    /// `-m +`
    pub merge: Option<Merger>,
    /// the letter case of joined records (`-c c`, `-c C`)
    pub case: AlleleCase,
    /// the reference for `-c c` on joined records
    pub case_norm: Option<Normaliser>,
    /// `-S lex`: records at one position are ordered by their alleles
    /// (`cmp_bcf_pos_ref_alt`), not kept in the order they came
    pub lex: bool,
    mrows: Vec<Slot>,
    mrows_first: usize,
    seen: Seen,
    built: Built,
    eb: Vec<u8>,
    text: Vec<u8>,
    enc: Encoder,
    encoded: Vec<Vec<u8>>,
    /// records written before one on the same sequence that starts later
    pub out_of_order: u64,
    pub written: u64,
    pub joined: u64,
    pub dup_removed: u64,
    pub case_changed: u64,
}

impl OpsBuffer {
    pub fn new(window: i64, hdr: &BcfHeader, to_bcf: bool) -> OpsBuffer {
        OpsBuffer {
            window,
            live: LiveHeader::new(hdr.clone()),
            init: Arc::new(hdr.clone()),
            firsts: Vec::new(),
            to_bcf,
            q: VecDeque::new(),
            pool: Vec::new(),
            names: HashMap::new(),
            last_name: Vec::new(),
            last_rid: u32::MAX,
            last_out: None,
            rmdup: None,
            merge: None,
            case: AlleleCase::Keep,
            case_norm: None,
            lex: false,
            mrows: Vec::new(),
            mrows_first: 0,
            seen: Seen::default(),
            built: Built::default(),
            eb: Vec::new(),
            text: Vec::new(),
            enc: Encoder::new(),
            encoded: Vec::new(),
            out_of_order: 0,
            written: 0,
            joined: 0,
            dup_removed: 0,
            case_changed: 0,
        }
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

    /// Adds a record, bubbled back past those on its sequence that start
    /// after it (or, with `-S lex`, start where it does with alleles that
    /// sort after its own).
    pub fn insert(&mut self, r: Incoming) {
        let rid = self.rid(r.chrom);
        let mut s = self.pool.pop().unwrap_or_default();
        s.rid = rid;
        s.pos = r.pos0;
        s.out.clear();
        s.out.extend_from_slice(r.out);
        if !self.to_bcf {
            s.out.push(b'\n');
        }
        s.bcf.clear();
        s.bcf.extend_from_slice(r.bcf);
        s.text = r.text;
        s.key.clear();
        s.key.extend_from_slice(r.key);
        s.vtype = r.vtype;
        s.case_changed = r.case_changed;
        s.als.clear();
        s.als.extend_from_slice(r.als);
        s.span = r.span;
        s.filtered = r.filtered;
        self.q.push_back(s);
        let mut j = self.q.len() - 1;
        while j > 0 {
            let i = j - 1;
            let (a, b) = (&self.q[i], &self.q[j]);
            // the alleles compare as strcasecmp compares each in turn: a
            // NUL after each sorts a shorter allele first
            let after = a.pos > b.pos || (self.lex && a.pos == b.pos && a.als > b.als);
            if a.rid == b.rid && after {
                self.q.swap(i, j);
                j = i;
            } else {
                break;
            }
        }
    }

    /// The fields left out of joined records (BCF-60).
    pub fn dropped(&self) -> u64 {
        self.built.dropped
    }

    /// Notes the lines htslib assumes that the records still waiting use, as
    /// if they were written: for a BCF header that has to go out before
    /// they do (stdout).
    pub fn note_queued(&mut self) -> Result<()> {
        if !self.to_bcf {
            return Ok(());
        }
        let first = self.mrows_first.min(self.mrows.len());
        for s in self.q.iter().chain(self.mrows[first..].iter()) {
            if let Err(e) = self.live.note(&s.out) {
                return Err(e.context(raw_at(&s.out, self.live.header())));
            }
        }
        Ok(())
    }

    /// What bcftools does after each input line it kept: once the buffer
    /// holds more than one position, lets go of the records on the first
    /// sequence (if it holds two) or those the window lets go.
    pub fn settle<W: RecordOut + ?Sized>(&mut self, out: &mut W) -> Result<()> {
        let (Some(first), Some(last)) = (self.q.front(), self.q.back()) else { return Ok(()) };
        if first.rid == last.rid && first.pos == last.pos {
            return Ok(());
        }
        let n = if first.rid != last.rid {
            let r = first.rid;
            self.q.iter().take_while(|s| s.rid == r).count()
        } else {
            let (lp, w) = (last.pos, self.window);
            self.q.iter().take_while(|s| lp - s.pos >= w).count()
        };
        if n > 0 { self.flush(n, out) } else { Ok(()) }
    }

    /// Lets go of everything.
    pub fn finish<W: RecordOut + ?Sized>(&mut self, out: &mut W) -> Result<()> {
        self.flush(self.q.len(), out)
    }

    #[allow(clippy::too_many_arguments)]
    fn write<W: RecordOut + ?Sized>(
        &mut self,
        rid: u32,
        pos: i64,
        bytes: &[u8],
        case_changed: bool,
        span: Option<(i64, i64)>,
        out: &mut W,
    ) -> Result<()> {
        if let Some((r, p)) = self.last_out
            && r == rid
            && pos < p
        {
            self.out_of_order += 1;
        }
        if self.last_out.is_none_or(|(r, p)| r != rid || pos > p) {
            self.last_out = Some((rid, pos));
        }
        if self.to_bcf && self.live.has_unused() {
            // the lines it uses go into the header
            if let Err(e) = self.live.note(bytes) {
                return Err(e.context(raw_at(bytes, self.live.header())));
            }
        }
        out.span(span);
        out.write_all(bytes)?;
        self.written += 1;
        self.case_changed += u64::from(case_changed);
        Ok(())
    }

    fn write_slot<W: RecordOut + ?Sized>(&mut self, s: Slot, out: &mut W) -> Result<()> {
        let r = self.write(s.rid, s.pos, &s.out, s.case_changed, s.span, out);
        self.pool.push(s);
        r
    }

    /// `flush_buffer(n)`.
    fn flush<W: RecordOut + ?Sized>(&mut self, n: usize, out: &mut W) -> Result<()> {
        let mut prev: Option<(u32, i64)> = None;
        let mut prev_type = 0u8;
        for _ in 0..n {
            let s = self.q.pop_front().expect("n is within the buffer");
            if s.filtered {
                self.write_slot(s, out)?;
                continue;
            }
            if self.merge.is_some() {
                if self.mrows.len() > self.mrows_first {
                    let f = &self.mrows[self.mrows_first];
                    if f.rid != s.rid || f.pos != s.pos {
                        while self.mrows_flush(out)? {}
                    }
                }
                self.mrows_push(s);
                continue;
            } else if let Some(rd) = self.rmdup {
                let t = s.vtype;
                if prev == Some((s.rid, s.pos)) {
                    let snp = VCF_SNP | VCF_MNP;
                    let dup = match rd {
                        RmDup::All => true,
                        RmDup::Snps => t & snp != 0 && prev_type & snp != 0,
                        RmDup::Indels => t & VCF_INDEL != 0 && prev_type & VCF_INDEL != 0,
                        RmDup::Both => {
                            (t & snp != 0 && prev_type & snp != 0) || (t & VCF_INDEL != 0 && prev_type & VCF_INDEL != 0)
                        }
                        RmDup::Exact => self.seen.matches(&s.key),
                    };
                    if dup {
                        self.dup_removed += 1;
                        self.pool.push(s);
                        continue;
                    }
                } else {
                    prev = Some((s.rid, s.pos));
                    prev_type = 0;
                    if rd == RmDup::Exact {
                        self.seen.reset();
                    }
                }
                prev_type |= t;
                if rd == RmDup::Exact {
                    self.seen.add(&s.key);
                }
            }
            self.write_slot(s, out)?;
        }
        if self.merge.is_some() && self.q.is_empty() {
            while self.mrows_flush(out)? {}
        }
        Ok(())
    }

    /// `mrows_push`: like types kept together (unless `-m +any`).
    fn mrows_push(&mut self, s: Slot) {
        if self.mrows.len() == self.mrows_first {
            for x in self.mrows.drain(..) {
                self.pool.push(x);
            }
            self.mrows_first = 0;
        }
        let cur = s.vtype;
        self.mrows.push(s);
        if self.merge.as_ref().is_some_and(|m| m.opts.collapse == super::Collapse::Any) {
            return;
        }
        let mut i = self.mrows.len() - 1;
        while i > 0 {
            if self.mrows[i - 1].vtype <= cur {
                break;
            }
            self.mrows.swap(i - 1, i);
            i -= 1;
        }
    }

    /// `mrows_flush`: writes the next record of those waiting (joined or
    /// not); false when none are left.
    fn mrows_flush<W: RecordOut + ?Sized>(&mut self, out: &mut W) -> Result<bool> {
        let ibeg = self.mrows_first;
        let end = self.mrows.len();
        let nm = end - ibeg;
        if nm == 0 {
            return Ok(false);
        }
        if nm == 1 {
            self.mrows_first = end;
            self.write_single(ibeg, out)?;
            return Ok(true);
        }
        let collapse = self.merge.as_ref().expect("-m +").opts.collapse;
        if collapse == super::Collapse::Any {
            self.mrows_first = end;
            self.write_joined(ibeg, end, out)?;
            return Ok(true);
        }
        let types: &[u8] = match collapse {
            super::Collapse::Snps => &[VCF_SNP],
            super::Collapse::Indels => &[VCF_INDEL],
            _ => &[VCF_SNP, VCF_MNP, VCF_INDEL, VCF_OTHER],
        };
        for &want in types {
            let mut i = ibeg;
            let mut ty = want;
            while i < end {
                ty = self.mrows[i].vtype;
                if ty != want && ty != VCF_REF {
                    break;
                }
                i += 1;
            }
            if i == ibeg + 1 && ty != VCF_REF {
                self.mrows_first = ibeg + 1;
                self.write_single(ibeg, out)?;
                return Ok(true);
            }
            if i > ibeg {
                self.mrows_first = i;
                self.write_joined(ibeg, i, out)?;
                return Ok(true);
            }
        }
        self.mrows_first = ibeg + 1;
        self.write_single(ibeg, out)?;
        Ok(true)
    }

    fn write_single<W: RecordOut + ?Sized>(&mut self, i: usize, out: &mut W) -> Result<()> {
        let s = std::mem::take(&mut self.mrows[i]);
        let (rid, pos) = (s.rid, s.pos);
        let r = self.write(rid, pos, &s.out, s.case_changed, s.span, out);
        self.mrows[i] = s;
        r
    }

    /// Joins `mrows[a..b]` and writes the record, its letter case set.
    fn write_joined<W: RecordOut + ?Sized>(&mut self, a: usize, b: usize, out: &mut W) -> Result<()> {
        // records from VCF lines are encoded now, as the workers would have
        // (with the lines htslib assumes for names the header lacks)
        if self.encoded.len() < b - a {
            self.encoded.resize_with(b - a, Vec::new);
        }
        for (s, e) in self.mrows[a..b].iter().zip(self.encoded.iter_mut()) {
            if s.text {
                e.clear();
                let before = self.live.added().len();
                let r = self.live.encode(&mut self.enc, &s.bcf, e);
                for u in &self.live.added()[before..] {
                    self.firsts.push((u.clone(), super::at(&s.bcf)));
                }
                r.with_context(|| super::at(&s.bcf))?;
            }
        }
        // bcftools updates the joined record through the header it made at
        // the start, which refuses the fields of a line added since (BCF-60)
        self.built.gate = (!self.live.added().is_empty()).then(|| Arc::clone(&self.init));
        let hdr = self.live.header();
        let recs: Vec<BcfRecord> = self.mrows[a..b]
            .iter()
            .zip(&self.encoded)
            .map(|(s, e)| BcfRecord::parse(if s.text { e } else { &s.bcf }, hdr))
            .collect::<Result<_>>()?;
        let (rid, pos) = (self.mrows[a].rid, self.mrows[a].pos);
        let at = || {
            let chrom = usize::try_from(recs[0].rid()).ok().and_then(|r| hdr.contig_name(r)).unwrap_or(b"?");
            format!("joining the records at {}:{}", String::from_utf8_lossy(chrom), recs[0].pos() + 1)
        };
        let merger = self.merge.as_mut().expect("-m +");
        merger.merge(hdr, &recs, &mut self.built).with_context(at)?;
        self.joined += 1;
        self.eb.clear();
        self.built.encode(hdr, &mut self.eb);
        let pos0 = self.built.pos;
        let mut case_changed = false;
        self.text.clear();
        {
            let rec = BcfRecord::parse(&self.eb, hdr).with_context(at)?;
            if self.to_bcf {
                if self.case != AlleleCase::Keep {
                    format_sites(&rec, hdr, &mut self.text).with_context(at)?;
                }
            } else {
                format_record(&rec, hdr, &mut self.text).with_context(at)?;
            }
        }
        if self.case != AlleleCase::Keep {
            case_changed = match &mut self.case_norm {
                Some(n) => n.case_line(self.case, &mut self.text, pos0).with_context(at)?,
                None => upper_line(&mut self.text)?,
            };
        }
        if self.to_bcf {
            if case_changed {
                // the cased alleles, the record's length kept
                let (c, _) = super::cols(&self.text)?;
                let alts = if c[4] == b"." { &[][..] } else { c[4] };
                let alleles: Vec<&[u8]> =
                    std::iter::once(c[3]).chain(alts.split(|&x| x == b',').filter(|_| !alts.is_empty())).collect();
                self.built.set_alleles_keep_rlen(hdr, alleles);
                self.eb.clear();
                self.built.encode(hdr, &mut self.eb);
            }
            let eb = std::mem::take(&mut self.eb);
            let r = self.write(rid, pos, &eb, case_changed, None, out);
            self.eb = eb;
            r
        } else {
            self.text.push(b'\n');
            let t = std::mem::take(&mut self.text);
            let r = self.write(rid, pos, &t, case_changed, None, out);
            self.text = t;
            r
        }
    }
}
