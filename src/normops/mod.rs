//! The options of `bcftools norm` that make, join or drop records:
//! `-m -` (split multiallelic records), `-m +` (join biallelic records at
//! one position), `-d` (drop duplicates), with or without a reference
//! (`-f`), as bcftools 1.25 does them, byte for byte.
//!
//! [`normalise_ops`] runs them. The work is split as in [`crate::run`]:
//! threads split and realign records; one thread puts them back in order,
//! joins and drops records there (bcftools does both as it empties its
//! sort buffer, in `normops/buffer.rs`), and writes them.
//!
//! docs/norm_ops.md says what each option does and where mmvt differs.

mod buffer;
mod merge;
pub(crate) mod rec;
mod rmdup;
mod split;

use crate::bcf::{BcfHeader, BcfReader, BcfRecord, Encoder, format_record, format_sites, records};
use crate::norm::{AlleleCase, Facts, Normaliser, Outcome, Stats, parse_i64, set_alt_case, set_sequence_case, variant_type};
use crate::run::{NormOpts, bcf_facts, patch};
use crate::text::{VcfText, lines, open_sniffed};
use crate::writer::{Sink, Summary, open_output};
use anyhow::{Context, Result, bail};
use buffer::{Incoming, OpsBuffer};
use mmft::Indexed;
use rec::Built;
use split::SplitOpts;
use std::io::Write;
use std::path::Path;
use std::sync::Arc;

/// Which records `-m` splits or joins (`-m -snps`, `-m +indels`, ...).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum Collapse {
    /// SNPs only (split: records with a SNP among their ALTs)
    Snps,
    /// indels only
    Indels,
    /// SNPs with SNPs, MNPs with MNPs, indels with indels (bcftools' default)
    #[default]
    Both,
    /// anything with anything
    Any,
}

/// `-m`: split multiallelic records, or join biallelic ones.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Multiallelics {
    /// `-m -`: one record per ALT
    Split(Collapse),
    /// `-m +`: the records at a position joined into one
    Join(Collapse),
}

/// `-d`: which records at one position count as duplicates (all but the
/// first are dropped).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RmDup {
    /// SNPs (and MNPs) at a position that has had one
    Snps,
    /// indels at a position that has had one
    Indels,
    /// both of those
    Both,
    /// any record at a position that has had one (`all`, `any`)
    All,
    /// records with the same REF and ALTs (`exact`, `none`, `-D`)
    Exact,
}

/// The record-changing options of `bcftools norm` beyond realigning; see
/// the [module docs](self).
#[derive(Clone, Debug, Default)]
pub struct NormOps {
    /// `-m`
    pub multiallelics: Option<Multiallelics>,
    /// `-d`
    pub rm_dup: Option<RmDup>,
    /// `--multi-overlaps .`: when splitting, a sample's other ALTs become
    /// missing rather than REF
    pub multi_overlaps_missing: bool,
    /// `--keep-sum AD`: when splitting, AD's REF value is the sum of the
    /// REF and the other ALTs
    pub keep_sum_ad: bool,
    /// `--force`: when splitting, drop a Number=A, R or G field with the
    /// wrong number of values (bcftools warns once) rather than stop
    pub force: bool,
    /// `-s`: a joined record is PASS if any of its records is
    pub strict_filter: bool,
    /// `--old-rec-tag`: an INFO tag for the record a split or realigned
    /// record came from (`CHROM|POS|REF|ALT`, then `|N` for the Nth ALT of a
    /// split)
    pub old_rec_tag: Option<String>,
    /// `--no-update AC`: leave INFO/AC of joined records as it is
    pub no_update_ac: bool,
    /// `--no-update AN`
    pub no_update_an: bool,
}

impl NormOps {
    /// True if no option is set: plain `norm -f`.
    pub fn is_empty(&self) -> bool {
        self.multiallelics.is_none() && self.rm_dup.is_none() && self.old_rec_tag.is_none()
    }
}

/// htslib's `bcf_get_variant_types` (the types it reports to old callers).
fn variant_types<'a>(alleles: impl Iterator<Item = &'a [u8]>) -> u8 {
    let mut it = alleles;
    let Some(r) = it.next() else { return 0 };
    let mut t = 0;
    for a in it {
        t |= variant_type(r, a);
    }
    (t & 63) as u8
}

const VCF_SNP: u8 = 1;
const VCF_INDEL: u8 = 4;

/// Settings every worker reads.
struct Ctx<'a> {
    hdr: &'a BcfHeader,
    to_bcf: bool,
    split: Option<Collapse>,
    merge: bool,
    exact_keys: bool,
    sopts: SplitOpts,
    case: AlleleCase,
    tag: Option<(i32, Vec<u8>)>,
    /// `-i`/`-e`, compiled against the input's header
    filter: Option<&'a (crate::expr::Filter, bool)>,
}

/// One record as a worker leaves it.
#[derive(Clone, Copy)]
struct Item {
    /// the bytes to write: in the chunk (a line copied as it is) or `out`
    start: usize,
    end: usize,
    in_out: bool,
    /// the record as BCF before its letter case was set, in `aux` (`-m +`);
    /// as a VCF line if `text`
    bcf: (usize, usize),
    text: bool,
    /// its `-d exact` key, in `aux`
    key: (usize, usize),
    pos0: i64,
    vtype: u8,
    case_changed: bool,
    /// the last record of its input line, after which bcftools looks at
    /// its buffer (not after a line it skipped)
    check: bool,
    /// false: `-i`/`-e` left the record as it is, and the buffer writes it
    /// as it is (not joined, not dropped as a duplicate)
    pass: bool,
}

struct Done {
    chunk: Vec<u8>,
    out: Vec<u8>,
    aux: Vec<u8>,
    items: Vec<Item>,
    records: u64,
}

impl Done {
    fn new(chunk: Vec<u8>) -> Done {
        Done { chunk, out: Vec::new(), aux: Vec::new(), items: Vec::new(), records: 0 }
    }
}

struct Worker {
    norm: Option<Normaliser>,
    enc: Encoder,
    cx: split::Scratch,
    built: Vec<Built>,
    src: Vec<u8>,
    eb: Vec<u8>,
    text: Vec<u8>,
    scratch: Vec<u8>,
    cased: Vec<u8>,
    bcf: Vec<u8>,
    tmp: Vec<u8>,
    stats: Stats,
    /// `-i`/`-e`
    flt: Option<crate::expr::FilterState>,
    warnings: Vec<String>,
}

/// Where a record comes from, for [`Worker::finish`].
enum From<'r> {
    /// a VCF line, at this place in the chunk
    Line(usize, usize),
    /// a BCF record (read, or made by a split), with its length on the
    /// reference
    Bcf(&'r BcfRecord<'r>, i64),
}

/// The value of INFO `key` in an INFO column, or whether it is there (a
/// flag gives `Some(b"")`).
fn info_get<'a>(info: &'a [u8], key: &[u8]) -> Option<&'a [u8]> {
    if info == b"." {
        return None;
    }
    info.split(|&b| b == b';').find_map(|f| match f.strip_prefix(key) {
        Some([]) => Some(&f[f.len()..]),
        Some([b'=', v @ ..]) => Some(v),
        _ => None,
    })
}

/// The 8 tab-separated columns at the start of a line, and where INFO ends.
fn cols(line: &[u8]) -> Result<([&[u8]; 8], usize)> {
    let mut v: [&[u8]; 8] = [&[]; 8];
    let mut s = 0;
    for (i, c) in v.iter_mut().enumerate() {
        let e = memchr::memchr(b'\t', &line[s..]).map_or(line.len(), |k| s + k);
        *c = &line[s..e];
        if i == 7 {
            return Ok((v, e));
        }
        if e == line.len() {
            bail!("a VCF line needs 8 columns, this has {}", i + 1);
        }
        s = e + 1;
    }
    unreachable!()
}

/// `CHROM|POS|REF|ALT1,ALT2`: the record a line holds, as `--old-rec-tag`
/// records it.
fn old_rec_text(line: &[u8], out: &mut Vec<u8>) -> Result<()> {
    let (c, _) = cols(line)?;
    out.clear();
    out.extend_from_slice(c[0]);
    out.push(b'|');
    out.extend_from_slice(c[1]);
    out.push(b'|');
    out.extend_from_slice(c[3]);
    out.push(b'|');
    // ALT `.` is no ALT
    if c[4] != b"." {
        out.extend_from_slice(c[4]);
    }
    Ok(())
}

/// Adds `key=value` as the last INFO field of a line.
fn add_info_text(line: &[u8], key: &[u8], value: &[u8], out: &mut Vec<u8>) -> Result<()> {
    let (c, info_end) = cols(line)?;
    let info_start = info_end - c[7].len();
    out.clear();
    if c[7] == b"." {
        out.extend_from_slice(&line[..info_start]);
    } else {
        out.extend_from_slice(&line[..info_end]);
        out.push(b';');
    }
    out.extend_from_slice(key);
    out.push(b'=');
    out.extend_from_slice(value);
    out.extend_from_slice(&line[info_end..]);
    Ok(())
}

/// `-c C` without a reference: REF and ALT in upper case.
fn upper_line(buf: &mut [u8]) -> Result<bool> {
    let mut t = [0usize; 5];
    let mut it = memchr::memchr_iter(b'\t', buf);
    for slot in t.iter_mut() {
        *slot = it.next().unwrap_or(buf.len());
    }
    let (rb, re, ab, ae) = (t[2] + 1, t[3], t[3] + 1, t[4]);
    if re < rb || ae < ab {
        bail!("a VCF line needs 8 tab-separated columns");
    }
    let r = set_sequence_case(&mut buf[rb..re], false);
    Ok(set_alt_case(&mut buf[ab..ae], false) | r)
}

impl Worker {
    /// A record split from a multiallelic one, or read, or a line: realigned
    /// (`-f`), tagged (`--old-rec-tag`), its case set (`-c c`, `-c C`) and
    /// added to `d`. `text` is the record as a VCF line (sites only when
    /// BCF is written from BCF). False if `-c x` left it out.
    fn finish(&mut self, cx: &Ctx, text: &[u8], from: From, split: bool, d: &mut Done) -> Result<bool> {
        let hdr = cx.hdr;
        // realign
        // realigned: what the record became; counted: realigned as bcftools
        // counts it (and tags it), which a REF-only record trimmed is not
        let (changed, pos0, realigned, counted) = match &mut self.norm {
            Some(n) => {
                // a record made by a split has no BCF data yet when bcftools
                // realigns it, so its ALTs are not checked for odd letters
                n.check_alt = !split;
                let c0 = n.stats.changed;
                let step = match from {
                    From::Bcf(_, rlen) => n.line_with_rlen(text, rlen, &mut self.scratch),
                    From::Line(..) => n.line(text, &mut self.scratch),
                };
                n.check_alt = true;
                let step = step?;
                let counted = n.stats.changed > c0;
                match step.outcome {
                    Outcome::Excluded => return Ok(false),
                    Outcome::Unchanged => (false, step.pos0, false, false),
                    Outcome::Changed => (true, step.pos0, n.realigned, counted),
                }
            }
            None => {
                let pos0 = match from {
                    From::Bcf(r, _) => r.pos(),
                    From::Line(..) => {
                        let (c, _) = cols(text)?;
                        parse_i64(c[1]).map(|p| p - 1).unwrap_or(0)
                    }
                };
                (false, pos0, false, false)
            }
        };
        // --old-rec-tag on a realigned record that has no such tag yet
        let mut tag_block: Option<Vec<u8>> = None;
        if counted && let Some((id, name)) = &cx.tag {
            let (c, _) = cols(text)?;
            if info_get(c[7], name).is_none() {
                let mut v = Vec::new();
                old_rec_text(text, &mut v)?;
                let src = if changed { &self.scratch } else { text };
                add_info_text(src, name, &v, &mut self.tmp)?;
                std::mem::swap(&mut self.scratch, &mut self.tmp);
                let mut b = Vec::new();
                crate::bcf::enc_int1(&mut b, *id);
                crate::bcf::enc_vchar(&mut b, &v);
                tag_block = Some(b);
            }
        }
        let changed = changed || tag_block.is_some();
        // the record before its case is set, as BCF (written, or joined);
        // a VCF line to write as VCF is kept as text for `-m +`, and
        // encoded only if it is joined (most are not)
        let lazy = cx.merge && !cx.to_bcf && matches!(from, From::Line(..));
        let need_bcf = cx.to_bcf || (cx.merge && !lazy);
        self.bcf.clear();
        if need_bcf {
            let u: &[u8] = if changed { &self.scratch } else { text };
            match from {
                From::Bcf(rec, _) => {
                    if changed {
                        patch(rec, hdr, text, u, pos0, realigned, &mut self.bcf).with_context(|| at(u))?;
                        if split {
                            keep_indiv(rec, &mut self.bcf);
                        }
                        if let Some(b) = &tag_block {
                            append_info(&mut self.bcf, hdr, b)?;
                        }
                    } else {
                        self.bcf.extend_from_slice(rec.raw());
                    }
                }
                From::Line(..) => self.enc.encode(hdr, u, &mut self.bcf).with_context(|| at(u))?,
            }
        }
        // the letter case (bcftools sets it as it writes)
        let mut case_changed = false;
        if cx.case != AlleleCase::Keep {
            self.cased.clear();
            self.cased.extend_from_slice(if changed { &self.scratch } else { text });
            case_changed = match &mut self.norm {
                Some(n) => n.case_line(cx.case, &mut self.cased, pos0).with_context(|| at(text))?,
                None => upper_line(&mut self.cased)?,
            };
        }
        let final_text: &[u8] = if case_changed {
            &self.cased
        } else if changed {
            &self.scratch
        } else {
            text
        };
        let mut item = Item {
            start: 0,
            end: 0,
            in_out: true,
            bcf: (0, 0),
            text: lazy,
            key: (0, 0),
            pos0,
            vtype: 0,
            case_changed,
            check: false,
            pass: true,
        };
        // the bytes written
        let start = d.out.len();
        if cx.to_bcf {
            if case_changed {
                match from {
                    From::Bcf(rec, _) => {
                        patch(rec, hdr, text, final_text, pos0, realigned, &mut d.out).with_context(|| at(text))?;
                        if split {
                            keep_indiv(rec, &mut d.out);
                        }
                        if let Some(b) = &tag_block {
                            let mut v = d.out.split_off(start);
                            append_info(&mut v, hdr, b)?;
                            d.out.extend_from_slice(&v);
                        }
                    }
                    From::Line(..) => self.enc.encode(hdr, final_text, &mut d.out).with_context(|| at(text))?,
                }
            } else {
                d.out.extend_from_slice(&self.bcf);
            }
            item.end = d.out.len();
            item.start = start;
        } else {
            match from {
                From::Line(s, e) if !changed && !case_changed => {
                    (item.start, item.end, item.in_out) = (s, e, false);
                }
                _ => {
                    d.out.extend_from_slice(final_text);
                    (item.start, item.end) = (start, d.out.len());
                }
            }
        }
        // the type and -d exact key, from the record before its case was set
        // (bcftools sets the case as it writes)
        let uncased: &[u8] = if changed { &self.scratch } else { text };
        let (c, _) = cols(uncased)?;
        let alleles = std::iter::once(c[3]).chain(c[4].split(|&b| b == b',').filter(|a| *a != b"."));
        item.vtype = variant_types(alleles);
        if cx.merge {
            let s = d.aux.len();
            d.aux.extend_from_slice(if lazy { uncased } else { &self.bcf });
            item.bcf = (s, d.aux.len());
        }
        if cx.exact_keys {
            let s = d.aux.len();
            rmdup::key(uncased, hdr, &mut d.aux)?;
            item.key = (s, d.aux.len());
        }
        d.items.push(item);
        Ok(true)
    }

    /// Splits a multiallelic record and finishes each part; bcftools stops
    /// at the first part `-c x` leaves out, and drops the rest.
    fn split(&mut self, cx: &Ctx, src: &BcfRecord, d: &mut Done) -> Result<bool> {
        let hdr = cx.hdr;
        self.stats.split += 1;
        let mut built = std::mem::take(&mut self.built);
        let r = (|| {
            let n = split::split(src, hdr, &cx.sopts, &mut self.cx, &mut built)?;
            for b in built.iter_mut().take(n) {
                let mut eb = std::mem::take(&mut self.eb);
                eb.clear();
                b.encode(hdr, &mut eb);
                let rlen = b.rlen(hdr);
                let rec = BcfRecord::parse(&eb, hdr)?;
                let mut text = std::mem::take(&mut self.text);
                text.clear();
                if cx.to_bcf {
                    format_sites(&rec, hdr, &mut text)?;
                } else {
                    format_record(&rec, hdr, &mut text)?;
                }
                let kept = self.finish(cx, &text, From::Bcf(&rec, rlen), true, d);
                self.text = text;
                self.eb = eb;
                if !kept? {
                    return Ok(false);
                }
            }
            Ok(true)
        })();
        self.built = built;
        r
    }

    /// Whether `-m -` splits a record with these alleles.
    fn splits<'a>(cx: &Ctx, alleles: impl Iterator<Item = &'a [u8]>, n_allele: usize) -> bool {
        match cx.split {
            Some(_) if n_allele <= 2 => false,
            Some(Collapse::Snps) => variant_types(alleles) & VCF_SNP != 0,
            Some(Collapse::Indels) => variant_types(alleles) & VCF_INDEL != 0,
            Some(_) => true,
            None => false,
        }
    }

    /// A record `-i`/`-e` leaves as it is, at `start..end` of the chunk or
    /// (`in_out`) of `d.out`.
    fn pass_over(&mut self, start: usize, end: usize, in_out: bool, pos0: i64, d: &mut Done) {
        self.stats.filtered += 1;
        d.items.push(Item {
            start,
            end,
            in_out,
            bcf: (0, 0),
            text: false,
            key: (0, 0),
            pos0,
            vtype: 0,
            case_changed: false,
            check: true,
            pass: false,
        });
    }

    fn vcf_chunk(&mut self, cx: &Ctx, chunk: Vec<u8>) -> Result<Done> {
        let mut d = Done::new(Vec::new());
        let base = chunk.as_ptr() as usize;
        for line in lines(&chunk) {
            d.records += 1;
            self.stats.total += 1;
            let n0 = d.items.len();
            let s = line.as_ptr() as usize - base;
            let kept = (|| {
                if let Some(f) = cx.filter {
                    let mut src = std::mem::take(&mut self.src);
                    src.clear();
                    let r = self.enc.encode(cx.hdr, line, &mut src).with_context(|| at(line)).and_then(|_| {
                        let rec = BcfRecord::parse(&src, cx.hdr).with_context(|| at(line))?;
                        crate::run::filter_keeps(f, &rec, cx.hdr, &mut self.flt, &mut self.warnings)
                    });
                    self.src = src;
                    if !r? {
                        let (c, _) = cols(line)?;
                        let pos0 = parse_i64(c[1]).map(|p| p - 1).unwrap_or(0);
                        let start = d.out.len();
                        let (start, end, in_out) = if cx.to_bcf {
                            self.enc.encode(cx.hdr, line, &mut d.out).with_context(|| at(line))?;
                            (start, d.out.len(), true)
                        } else {
                            (s, s + line.len(), false)
                        };
                        self.pass_over(start, end, in_out, pos0, &mut d);
                        return Ok(true);
                    }
                }
                if cx.split.is_some() {
                    let (c, _) = cols(line)?;
                    let n_alt = if c[4] == b"." { 0 } else { memchr::memchr_iter(b',', c[4]).count() + 1 };
                    let alleles = std::iter::once(c[3]).chain(c[4].split(|&b| b == b','));
                    if Self::splits(cx, alleles, n_alt + 1) {
                        let mut src = std::mem::take(&mut self.src);
                        src.clear();
                        let r = self.enc.encode(cx.hdr, line, &mut src).with_context(|| at(line)).and_then(|_| {
                            let rec = BcfRecord::parse(&src, cx.hdr)?;
                            self.split(cx, &rec, &mut d).with_context(|| at(line))
                        });
                        self.src = src;
                        return r;
                    }
                }
                self.finish(cx, line, From::Line(s, s + line.len()), false, &mut d)
            })()?;
            if kept && d.items.len() > n0 {
                d.items.last_mut().expect("just pushed").check = true;
            }
        }
        d.chunk = chunk;
        Ok(d)
    }

    fn bcf_chunk(&mut self, cx: &Ctx, mut chunk: Vec<u8>) -> Result<Done> {
        let hdr = cx.hdr;
        let nsamples = hdr.samples().len();
        let mut d = Done::new(Vec::new());
        let lens: Vec<usize> = records(&chunk).map(|r| r.len()).collect();
        let mut at_rec = 0;
        for len in lens {
            d.records += 1;
            self.stats.total += 1;
            let raw = &mut chunk[at_rec..at_rec + len];
            at_rec += len;
            let rec = BcfRecord::parse_mut(raw, hdr)?;
            if rec.n_sample() != nsamples {
                bail!("bad BCF record at {}: it has {} samples, the header {nsamples}", at_bcf(&rec, hdr), rec.n_sample());
            }
            let n0 = d.items.len();
            if let Some(f) = cx.filter
                && !crate::run::filter_keeps(f, &rec, hdr, &mut self.flt, &mut self.warnings)?
            {
                let start = d.out.len();
                if cx.to_bcf {
                    d.out.extend_from_slice(rec.raw());
                } else {
                    format_record(&rec, hdr, &mut d.out)?;
                }
                let end = d.out.len();
                self.pass_over(start, end, true, rec.pos(), &mut d);
                continue;
            }
            let kept = if Self::splits(cx, rec.alleles(), rec.n_allele()) {
                self.split(cx, &rec, &mut d).with_context(|| at_bcf(&rec, hdr))?
            } else {
                let mut text = std::mem::take(&mut self.text);
                text.clear();
                let r = if cx.to_bcf { format_sites(&rec, hdr, &mut text) } else { format_record(&rec, hdr, &mut text) }
                    .and_then(|_| self.finish(cx, &text, From::Bcf(&rec, rec.rlen()), false, &mut d));
                self.text = text;
                r.with_context(|| at_bcf(&rec, hdr))?
            };
            if kept && d.items.len() > n0 {
                d.items.last_mut().expect("just pushed").check = true;
            }
        }
        d.chunk = chunk;
        Ok(d)
    }
}

/// Puts back the sample section of `rec` at the end of `out`, the record
/// `patch` just wrote from it: a record made by a split is made in memory by
/// bcftools, so htslib's GT phasing fix on reading BCF (which `patch`
/// applies) never touches it. From BCF input its GTs were fixed as they were
/// read, so this changes nothing there.
fn keep_indiv(rec: &BcfRecord, out: &mut [u8]) {
    let indiv = rec.indiv();
    let l = out.len();
    out[l - indiv.len()..].copy_from_slice(indiv);
}

/// Adds an INFO block (key and values, encoded) as the last INFO field of
/// the BCF record in `rec`, as htslib writes a record it added an INFO
/// field to: an empty FILTER is written as htslib encodes one.
fn append_info(rec: &mut Vec<u8>, hdr: &BcfHeader, block: &[u8]) -> Result<()> {
    let r = BcfRecord::parse(rec, hdr)?;
    let (_, a1) = r.allele_span();
    let info0 = r.info_start();
    let l_shared = u32::from_le_bytes([rec[0], rec[1], rec[2], rec[3]]) as usize;
    let shared_end = 8 + l_shared;
    let empty_filter = r.filters().is_empty();
    let n_info = r.n_info() + 1;
    let mut out = Vec::with_capacity(rec.len() + block.len() + 1);
    out.extend_from_slice(&rec[..a1]);
    if empty_filter {
        out.push(0);
    } else {
        out.extend_from_slice(&rec[a1..info0]);
    }
    out.extend_from_slice(&rec[info0..shared_end]);
    out.extend_from_slice(block);
    let new_shared = out.len() - 8;
    out.extend_from_slice(&rec[shared_end..]);
    out[0..4].copy_from_slice(&(new_shared as u32).to_le_bytes());
    out[24..26].copy_from_slice(&(n_info as u16).to_le_bytes());
    *rec = out;
    Ok(())
}

/// `chr1:23` for a VCF line, for messages.
fn at(line: &[u8]) -> String {
    let mut f = line.splitn(3, |&b| b == b'\t');
    let chrom = f.next().unwrap_or_default();
    let pos = f.next().unwrap_or_default();
    format!("{}:{}", String::from_utf8_lossy(chrom), String::from_utf8_lossy(pos))
}

fn at_bcf(rec: &BcfRecord, hdr: &BcfHeader) -> String {
    let chrom = usize::try_from(rec.rid()).ok().and_then(|r| hdr.contig_name(r)).unwrap_or(b"?");
    format!("{}:{}", String::from_utf8_lossy(chrom), rec.pos() + 1)
}

enum Input {
    Vcf(VcfText),
    Bcf(Box<BcfReader>),
}

/// Normalises `input` (`-` for stdin; VCF or BCF, sniffed) into `output`
/// (`-` for stdout) as `bcftools norm` does with the options in `ops`
/// (and those in `opts`), realigning against `reference` if one is given
/// (`-f`). Without a reference, only `ops` and `-c C` change records.
///
/// The summary's [`Stats`] give the input lines (`total`), the records
/// split, joined and dropped as duplicates as well as the realigning
/// counts.
pub fn normalise_ops(
    input: &Path,
    reference: Option<Arc<Indexed>>,
    output: &Path,
    opts: &NormOpts,
    ops: &NormOps,
) -> Result<Summary> {
    let threads = opts.threads.max(1);
    let what = if input.as_os_str() == "-" { "stdin".to_string() } else { input.display().to_string() };
    if reference.is_none() && opts.allele_case == AlleleCase::Fasta {
        bail!("-c c needs a reference (-f)");
    }
    let (src, is_bcf) = open_sniffed(input, threads)?;
    let mut inp = if is_bcf {
        Input::Bcf(Box::new(BcfReader::from_reader(src, opts.chunk).with_context(|| format!("cannot read {what}"))?))
    } else {
        Input::Vcf(VcfText::from_reader(src, opts.chunk).with_context(|| format!("cannot read {what}"))?)
    };
    let prov = opts.provenance.as_deref().map(|p| p.trim_end_matches('\n').as_bytes().to_vec());
    let (w, to_bcf, bgzf, path) = open_output(output, opts.bcf, opts.bgzf)?;

    // the header as htslib reads it, with --old-rec-tag's line added
    let mut hdr: BcfHeader = match &inp {
        Input::Bcf(r) => r.header().dup()?,
        Input::Vcf(v) => BcfHeader::parse(&v.header()).with_context(|| format!("the header of {what}"))?,
    };
    // -i/-e, against the header as read (bcftools compiles it before
    // adding --old-rec-tag's line)
    let filter = crate::run::norm_filter(&hdr, opts)?;
    let mut tag_line: Option<Vec<u8>> = None;
    if let Some(t) = &ops.old_rec_tag {
        let line = format!(
            "##INFO=<ID={t},Number=1,Type=String,Description=\"Original variant. Format: CHR|POS|REF|ALT|USED_ALT_IDX\">"
        );
        let had = hdr.tag_id(t.as_bytes()).and_then(|i| hdr.info(i)).is_some();
        hdr.append(line.as_bytes())?;
        if !had {
            tag_line = Some(line.into_bytes());
        }
    }
    let tag = match &ops.old_rec_tag {
        Some(t) => {
            let id = hdr.tag_id(t.as_bytes()).filter(|&i| hdr.info(i).is_some_and(|d| d.ty == crate::bcf::TagType::String));
            match id {
                Some(id) => Some((id as i32, t.as_bytes().to_vec())),
                None => bail!("--old-rec-tag {t}: the header defines INFO/{t} as other than a String"),
            }
        }
        None => None,
    };
    let keep_sum = if ops.keep_sum_ad {
        match hdr.tag_id(b"AD") {
            Some(i) => Some(i),
            None => bail!("--keep-sum AD needs a header line for AD"),
        }
    } else {
        None
    };
    let split = match ops.multiallelics {
        Some(Multiallelics::Split(c)) => Some(c),
        _ => None,
    };
    let join = match ops.multiallelics {
        Some(Multiallelics::Join(c)) => Some(c),
        _ => None,
    };
    let mut warnings: Vec<String> = filter.iter().filter_map(|f| f.0.comma_warning()).map(str::to_string).collect();
    if split.is_some()
        && let Some(id) = hdr.tag_id(b"SVLEN")
        && hdr.info(id).is_none_or(|d| d.number != crate::bcf::TagNumber::A)
    {
        warnings.push(
            "INFO/SVLEN is not declared Number=A, so it is not split (bcftools 1.25 says the same; \
             `bcftools reheader` can fix the header)"
                .to_string(),
        );
    }
    let out_hdr: Option<BcfHeader> = if to_bcf {
        let mut h = hdr.clone();
        if let Some(p) = &prov {
            h.append(p)?;
        }
        Some(h)
    } else {
        None
    };
    let mut out = match &out_hdr {
        Some(h) => crate::bcf::sink(w, h, threads, if bgzf { opts.level } else { 0 })?,
        None => {
            let mut s = Sink::new(w, bgzf, threads, opts.level);
            let (meta, columns) = match &inp {
                Input::Vcf(v) => (v.meta.clone(), v.columns.clone()),
                Input::Bcf(_) => (hdr.meta_text(false), hdr.columns_text()),
            };
            s.write_all(&meta)?;
            if let (Some(t), Input::Vcf(_)) = (&tag_line, &inp) {
                s.write_all(t)?;
                s.write_all(b"\n")?;
            }
            if let Some(p) = &prov {
                s.write_all(p)?;
                s.write_all(b"\n")?;
            }
            s.write_all(&columns)?;
            s
        }
    };

    let rmdup_keys = ops.rm_dup == Some(RmDup::Exact) && join.is_none();
    let cx = Ctx {
        hdr: &hdr,
        to_bcf,
        split,
        merge: join.is_some(),
        exact_keys: rmdup_keys,
        sopts: SplitOpts {
            force: ops.force,
            keep_sum,
            overlaps_missing: ops.multi_overlaps_missing,
            old_rec_tag: tag.as_ref().map(|t| t.0 as usize),
        },
        case: opts.allele_case,
        tag,
        filter: filter.as_ref(),
    };
    let new_worker = |norm| Worker {
        norm,
        enc: Encoder::new(),
        cx: split::Scratch::default(),
        built: Vec::new(),
        src: Vec::new(),
        eb: Vec::new(),
        text: Vec::new(),
        scratch: Vec::new(),
        cased: Vec::new(),
        bcf: Vec::new(),
        tmp: Vec::new(),
        stats: Stats::default(),
        flt: None,
        warnings: Vec::new(),
    };
    let mut workers = Vec::with_capacity(threads);
    // the sink sets the case of joined records itself
    let mut sink_norm = None;
    match &reference {
        Some(reference) => {
            let facts = match &inp {
                Input::Bcf(_) => bcf_facts(&hdr),
                Input::Vcf(v) => Facts::from_header(&v.meta),
            };
            // the letter case is set after the rest (bcftools sets it as it
            // writes), not by the normaliser
            let first = Normaliser::new(Arc::clone(reference), facts, opts.check_ref)?;
            for _ in 1..threads {
                workers.push(new_worker(Some(first.fork()?)));
            }
            if join.is_some() && opts.allele_case == AlleleCase::Fasta {
                sink_norm = Some(first.fork()?);
            }
            workers.push(new_worker(Some(first)));
        }
        None => {
            for _ in 0..threads {
                workers.push(new_worker(None));
            }
        }
    }

    let mut buf = OpsBuffer::new(opts.site_window, &hdr, to_bcf);
    buf.rmdup = if join.is_some() { None } else { ops.rm_dup };
    if let Some(c) = join {
        buf.merge = Some(merge::Merger::new(
            &hdr,
            merge::MergeOpts {
                collapse: c,
                strict_filter: ops.strict_filter,
                update_ac: !ops.no_update_ac,
                update_an: !ops.no_update_an,
            },
        ));
        buf.case = opts.allele_case;
        buf.case_norm = sink_norm;
    }
    let unit = if is_bcf { "records" } else { "lines" };
    let progress = mmio::log::progress("normalising", None, mmio::log::Unit::Count(unit));
    let cxr = &cx;
    let workers = crate::par::ordered_map(
        workers,
        || match &mut inp {
            Input::Vcf(v) => Ok(v.next_chunk()?),
            Input::Bcf(r) => r.next_chunk(),
        },
        |w: &mut Worker, chunk: Vec<u8>| -> Result<Done> {
            if is_bcf { w.bcf_chunk(cxr, chunk) } else { w.vcf_chunk(cxr, chunk) }
        },
        |d: Done| {
            for it in &d.items {
                let src = if it.in_out { &d.out } else { &d.chunk };
                let rec = &src[it.start..it.end];
                let chrom: &[u8] = if to_bcf {
                    let rid = i32::from_le_bytes([rec[8], rec[9], rec[10], rec[11]]);
                    usize::try_from(rid).ok().and_then(|r| hdr.contig_name(r)).unwrap_or_default()
                } else {
                    &rec[..memchr::memchr(b'\t', rec).unwrap_or(rec.len())]
                };
                buf.insert(Incoming {
                    chrom,
                    pos0: it.pos0,
                    out: rec,
                    bcf: &d.aux[it.bcf.0..it.bcf.1],
                    text: it.text,
                    key: &d.aux[it.key.0..it.key.1],
                    vtype: it.vtype,
                    case_changed: it.case_changed,
                    pass: it.pass,
                });
                if it.check {
                    buf.settle(&mut out)?;
                }
            }
            progress.add(d.records);
            Ok(())
        },
    )
    .with_context(|| what.clone())?;
    progress.finish();
    buf.finish(&mut out)?;
    out.finish().with_context(|| match &path {
        Some(p) => format!("cannot write {}", p.display()),
        None => "cannot write to stdout".to_string(),
    })?;
    let mut norm = Stats::default();
    for w in workers {
        let mut s = w.stats;
        if let Some(n) = w.norm {
            let t = s.total;
            let sp = s.split;
            let fl = s.filtered;
            s = n.stats;
            (s.total, s.split, s.filtered) = (t, sp, fl);
            warnings.extend(n.warnings);
        }
        warnings.extend(w.cx.warnings);
        warnings.extend(w.warnings);
        norm += s;
    }
    norm.case_changed = buf.case_changed;
    norm.joined = buf.joined;
    norm.dup_removed = buf.dup_removed;
    // a name the header lacks is refused where a record is encoded and a
    // VCF line passed through is copied as it is (docs/norm_ops.md), so
    // there are no htslib header lines to report
    let warnings = crate::run::once_each(warnings);
    Ok(Summary { records: buf.written, norm, out_of_order: buf.out_of_order, warnings, path, undeclared: Vec::new() })
}
