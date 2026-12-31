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

mod atomize;
mod buffer;
mod fixref;
mod merge;
pub(crate) mod rec;
mod rmdup;
mod split;

use crate::bcf::{
    BcfHeader, BcfReader, BcfRecord, Encoder, Snapshot, Undeclared, bcf_sink, format_record, format_sites, nul_in_samples,
    records, rewrite_header,
};
use crate::norm::{
    AlleleCase, Facts, Normaliser, Outcome, Stats, line_rlen, parse_i64, set_alt_case, set_sequence_case, variant_type,
};
use crate::region::{IndexedFile, Regions, StreamRead};
use crate::run::{NormOpts, bcf_facts, patch};
use crate::view::Targets;
use crate::text::{VcfText, lines, open_sniffed};
use crate::index::otf::Target;
use crate::writer::{RecordOut, Sink, Summary, index_target, open_output};
use anyhow::{Context, Result, bail};
use buffer::{Incoming, OpsBuffer};
use mmft::Indexed;
use atomize::AtomOpts;
use rec::Built;
use split::SplitOpts;
use std::io::{Read, Write};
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
    /// `-a`: decompose complex records (MNPs into SNVs, an SNV next to an
    /// indel into the two)
    pub atomize: bool,
    /// `--atom-overlaps .`: with `-a`, an ALT that holds another atom over a
    /// new record's bases becomes missing there, not `*`
    pub atom_overlaps_missing: bool,
    /// `-c s`: set REF from the reference (swapping it with an ALT that
    /// is the reference), and drop ALTs equal to REF
    pub fix_ref: bool,
    /// `-N`: realign only records shorter than this on the reference
    /// (None: all; 0: none)
    pub realign_below: Option<u32>,
    /// `-S lex`: records at one position in the order of their alleles
    pub sort_lex: bool,
    /// `-r`/`-R`: only the records in these regions, read through the index
    pub regions: Option<Regions>,
    /// `-t`/`-T`: only the records in these targets, streamed
    pub targets: Option<Targets>,
}

impl NormOps {
    /// True if no option is set: plain `norm -f`.
    pub fn is_empty(&self) -> bool {
        self.multiallelics.is_none()
            && self.rm_dup.is_none()
            && self.old_rec_tag.is_none()
            && !self.atomize
            && !self.fix_ref
            && self.realign_below.is_none()
            && !self.sort_lex
            && self.regions.is_none()
            && self.targets.is_none()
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
#[derive(Clone)]
struct Ctx<'a> {
    /// the header records are read with
    hdr: &'a BcfHeader,
    to_bcf: bool,
    split: Option<Collapse>,
    merge: bool,
    exact_keys: bool,
    sopts: SplitOpts,
    case: AlleleCase,
    tag: Option<(i32, Vec<u8>)>,
    /// `-a`
    atom: Option<AtomOpts>,
    /// `-c s` (with a reference)
    fix: bool,
    /// INFO/AC follows a REF and ALT swapped by `-c s` (not `--no-update AC`)
    update_ac: bool,
    gt_id: Option<usize>,
    ac_id: Option<usize>,
    /// `-N`: realign only records shorter than this
    realign_below: Option<i64>,
    /// `-S lex`
    lex: bool,
    /// `-t`/`-T`, and the header's facts to work a line's length out
    targets: Option<&'a Targets>,
    facts: Facts,
    /// `-i`/`-e`, and whether it is `-e`
    filter: Option<&'a (crate::expr::Filter, bool)>,
}

/// How a record comes to [`Worker::finish`]: which steps are still to
/// come, and what the record is.
#[derive(Clone, Copy, Debug)]
struct Kind {
    /// `-c s` (`fix_ref`)
    fix: bool,
    /// realigned (and tagged, and its ALTs dropped by `-c s` if equal to REF)
    realign: bool,
    /// `-a`
    atomize: bool,
    /// ALTs checked for letters other than ACGTN when realigned (not in a
    /// record a split made: bcftools has no BCF data for it yet)
    check_alt: bool,
    /// made in memory (by a split, `-c s` or `-a`): its sample bytes are
    /// kept as they are, without htslib's GT fix on reading BCF
    mem: bool,
}

impl Kind {
    const INPUT: Kind = Kind { fix: true, realign: true, atomize: true, check_alt: true, mem: false };
    const SPLIT: Kind = Kind { fix: true, realign: true, atomize: true, check_alt: false, mem: true };
    const ATOM: Kind = Kind { fix: false, realign: false, atomize: false, check_alt: false, mem: true };
}

/// What the sink still has to do with a record a worker could not finish,
/// as it uses a name missing from the worker's copy of the header.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
enum Pend {
    /// nothing: the record is done
    #[default]
    No,
    /// a VCF line (in the chunk) to split or finish from the start
    Line,
    /// a record to write as BCF, as VCF text in `out` to encode
    Text,
    /// a record `-c x` left out, whose names get their numbers all the same
    /// (htslib reads every record before bcftools looks at it)
    Skip,
}

/// One record as a worker leaves it.
#[derive(Clone, Copy, Default)]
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
    /// its alleles for `-S lex`, in `aux`
    als: (usize, usize),
    pos0: i64,
    vtype: u8,
    case_changed: bool,
    /// the last record of its input line, after which bcftools looks at
    /// its buffer (not after a line it skipped)
    check: bool,
    /// its span for an index of VCF text, from a BCF record's `rlen` (the
    /// read one, kept by bcftools unless it realigns the record, or a
    /// split's); None reads it from the text
    span: Option<(i64, i64)>,
    pend: Pend,
    /// `-i`/`-e` left it as it is: the buffer writes it as it is, not
    /// joined or dropped as a duplicate
    filtered: bool,
}

struct Done {
    chunk: Vec<u8>,
    out: Vec<u8>,
    aux: Vec<u8>,
    items: Vec<Item>,
    records: u64,
    /// the error at a record of the chunk, raised once the records before it
    /// are through the buffer: bcftools works one record at a time, so a
    /// record joined or written before it can fail first
    err: Option<anyhow::Error>,
}

impl Done {
    fn new(chunk: Vec<u8>) -> Done {
        Done { chunk, out: Vec::new(), aux: Vec::new(), items: Vec::new(), records: 0, err: None }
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
    ax: atomize::Scratch,
    abuilt: Vec<Built>,
    fasta: Vec<u8>,
    stats: Stats,
    /// `-i`/`-e`: the expression's state, and its warnings
    flt: Option<crate::expr::FilterState>,
    flt_warnings: Vec<String>,
}

/// A worker's counts and warnings before a line, to put back when the line
/// goes to the sink to be done again.
#[derive(Clone, Copy)]
struct Mark {
    stats: Stats,
    norm: Option<(Stats, usize)>,
    split_warnings: usize,
    flt_warnings: usize,
}

impl Worker {
    fn mark(&self) -> Mark {
        Mark {
            stats: self.stats,
            norm: self.norm.as_ref().map(|n| (n.stats, n.warnings.len())),
            split_warnings: self.cx.warnings.len(),
            flt_warnings: self.flt_warnings.len(),
        }
    }

    fn rewind(&mut self, m: Mark) {
        self.stats = m.stats;
        if let (Some(n), Some((stats, warnings))) = (self.norm.as_mut(), m.norm) {
            n.stats = stats;
            n.warnings.truncate(warnings);
        }
        self.cx.warnings.truncate(m.split_warnings);
        self.flt_warnings.truncate(m.flt_warnings);
    }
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
    /// A record split from a multiallelic one, or read, or a line: REF set
    /// from the reference (`-c s`), realigned (`-f`), tagged
    /// (`--old-rec-tag`), decomposed (`-a`), its case set (`-c c`, `-c C`)
    /// and added to `d`. `text` is the record as a VCF line (sites only when
    /// BCF is written from BCF). False if `-c x` left it out.
    fn finish(&mut self, cx: &Ctx, text: &[u8], from: From, kind: Kind, d: &mut Done) -> Result<bool> {
        let hdr = cx.hdr;
        // -c s first (bcftools' fix_ref)
        if kind.fix
            && cx.fix
            && let Some(r) = self.fix_ref(cx, text, &from, kind, d)?
        {
            return Ok(r);
        }
        // -N: realign only records shorter than this on the reference
        let mut realign = kind.realign && self.norm.is_some();
        if realign && let Some(below) = cx.realign_below {
            let rlen = match from {
                From::Bcf(_, r) => r,
                From::Line(..) => line_rlen(&cx.facts, text)?,
            };
            realign = rlen < below;
        }
        // realign
        // realigned: what the record became; counted: realigned as bcftools
        // counts it (and tags it), which a REF-only record trimmed is not
        let mut dup = false;
        let (changed, pos0, realigned, counted) = match &mut self.norm {
            Some(n) if realign => {
                n.check_alt = kind.check_alt;
                let c0 = n.stats.changed;
                let step = match from {
                    From::Bcf(_, rlen) => n.line_with_rlen(text, rlen, &mut self.scratch),
                    From::Line(..) => n.line(text, &mut self.scratch),
                };
                n.check_alt = true;
                let step = step?;
                let counted = n.stats.changed > c0;
                dup = n.dup_found;
                match step.outcome {
                    Outcome::Excluded => {
                        // the names it uses get their numbers all the same,
                        // as htslib reads it before bcftools leaves it out
                        if let (true, From::Line(s, e)) = (cx.to_bcf, &from) {
                            self.tmp.clear();
                            if self.enc.encode(hdr, text, &mut self.tmp).is_err_and(|e| e.is::<Undeclared>()) {
                                d.items.push(Item { start: *s, end: *e, pend: Pend::Skip, ..Item::default() });
                            }
                        }
                        return Ok(false);
                    }
                    Outcome::Unchanged => (false, step.pos0, false, false),
                    Outcome::Changed => (true, step.pos0, n.realigned, counted),
                }
            }
            _ => {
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
        // -c s: ALTs equal to REF dropped (bcftools' fix_dup_alt)
        if dup {
            return self.fix_dup(cx, text, &from, kind, d);
        }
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
        // -a: a record of two or more alleles, all ACGTN, is decomposed
        if kind.atomize
            && let Some(ao) = &cx.atom
        {
            let cur: &[u8] = if changed { &self.scratch } else { text };
            let (c, _) = cols(cur)?;
            let alts: &[u8] = if c[4] == b"." { b"" } else { c[4] };
            let alleles = std::iter::once(c[3]).chain(alts.split(|&b| b == b',').filter(|_| !alts.is_empty()));
            if atomize::atomizable(alleles) {
                let mut bytes = Vec::new();
                match from {
                    From::Bcf(rec, _) => {
                        if changed {
                            patch(rec, hdr, text, cur, pos0, realigned, &mut bytes).with_context(|| at(cur))?;
                            if kind.mem {
                                keep_indiv(rec, &mut bytes);
                            }
                            if let Some(b) = &tag_block {
                                append_info(&mut bytes, hdr, b)?;
                            }
                        } else {
                            bytes.extend_from_slice(rec.raw());
                        }
                    }
                    From::Line(..) => self.enc.encode(hdr, cur, &mut bytes).with_context(|| at(cur))?,
                }
                return self.atomize(cx, ao, &bytes, d);
            }
        }
        // the record before its case is set, as BCF (written, or joined);
        // a VCF line to write as VCF is kept as text for `-m +`, and
        // encoded only if it is joined (most are not)
        let lazy = cx.merge && !cx.to_bcf && matches!(from, From::Line(..));
        let need_bcf = cx.to_bcf || (cx.merge && !lazy);
        // a VCF line that uses a name this copy of the header lacks: the sink
        // encodes it, against the header with the lines htslib adds
        let mut pend = false;
        self.bcf.clear();
        if need_bcf {
            let u: &[u8] = if changed { &self.scratch } else { text };
            match from {
                From::Bcf(rec, _) => {
                    if changed {
                        patch(rec, hdr, text, u, pos0, realigned, &mut self.bcf).with_context(|| at(u))?;
                        if kind.mem {
                            keep_indiv(rec, &mut self.bcf);
                        }
                        if let Some(b) = &tag_block {
                            append_info(&mut self.bcf, hdr, b)?;
                        }
                    } else {
                        self.bcf.extend_from_slice(rec.raw());
                    }
                }
                From::Line(..) => match self.enc.encode(hdr, u, &mut self.bcf) {
                    Ok(()) => {}
                    Err(e) if e.is::<Undeclared>() => pend = true,
                    Err(e) => return Err(e.context(at(u))),
                },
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
        let mut item = Item { in_out: true, text: lazy || pend, pos0, case_changed, ..Item::default() };
        if let From::Bcf(_, rlen) = from
            && !changed
            && !cx.to_bcf
        {
            item.span = Some((pos0, pos0 + rlen));
        }
        // the bytes written
        let start = d.out.len();
        if cx.to_bcf {
            if pend {
                d.out.extend_from_slice(final_text);
                item.pend = Pend::Text;
            } else if case_changed {
                match from {
                    From::Bcf(rec, _) => {
                        patch(rec, hdr, text, final_text, pos0, realigned, &mut d.out).with_context(|| at(text))?;
                        if kind.mem {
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
            d.aux.extend_from_slice(if lazy || pend { uncased } else { &self.bcf });
            item.bcf = (s, d.aux.len());
        }
        if cx.exact_keys {
            let s = d.aux.len();
            rmdup::key(uncased, hdr, &mut d.aux)?;
            item.key = (s, d.aux.len());
        }
        if cx.lex {
            let s = d.aux.len();
            let alts: &[u8] = if c[4] == b"." { b"" } else { c[4] };
            for a in std::iter::once(c[3]).chain(alts.split(|&b| b == b',').filter(|_| !alts.is_empty())) {
                d.aux.extend(a.iter().map(u8::to_ascii_lowercase));
                d.aux.push(0);
            }
            item.als = (s, d.aux.len());
        }
        d.items.push(item);
        Ok(true)
    }

    /// The record `from` (its VCF line `text`) as BCF: read, or encoded.
    fn as_bcf<'b>(&mut self, cx: &Ctx, text: &[u8], from: &From<'b>, buf: &'b mut Vec<u8>) -> Result<BcfRecord<'b>> {
        match from {
            From::Bcf(r, _) => Ok(**r),
            From::Line(..) => {
                buf.clear();
                self.enc.encode(cx.hdr, text, buf).with_context(|| at(text))?;
                BcfRecord::parse(buf, cx.hdr)
            }
        }
    }

    /// Carries on with a record that `-c s` made (`out`, as BCF).
    fn carry_on(&mut self, cx: &Ctx, out: &[u8], kind: Kind, d: &mut Done) -> Result<bool> {
        let rec = BcfRecord::parse(out, cx.hdr)?;
        let mut text = Vec::new();
        if cx.to_bcf {
            format_sites(&rec, cx.hdr, &mut text)?;
        } else {
            format_record(&rec, cx.hdr, &mut text)?;
        }
        self.finish(cx, &text, From::Bcf(&rec, rec.rlen()), kind, d)
    }

    /// `-c s` (bcftools' `fix_ref`): None if REF needed nothing; else the
    /// record set right, carried on through [`Worker::finish`].
    fn fix_ref(&mut self, cx: &Ctx, text: &[u8], from: &From, kind: Kind, d: &mut Done) -> Result<Option<bool>> {
        let hdr = cx.hdr;
        let Some(n) = self.norm.as_mut() else { return Ok(None) };
        let (c, _) = cols(text)?;
        let pos0 = match from {
            From::Bcf(r, _) => r.pos(),
            From::Line(..) => parse_i64(c[1]).map(|p| p - 1).unwrap_or(0),
        };
        let mut fasta = std::mem::take(&mut self.fasta);
        let got = n.fetch_exact(c[0], pos0, c[3].len(), &mut fasta);
        let fix = got.map(|_| {
            let alts: &[u8] = if c[4] == b"." { b"" } else { c[4] };
            let alleles: Vec<&[u8]> =
                std::iter::once(c[3]).chain(alts.split(|&b| b == b',').filter(|_| !alts.is_empty())).collect();
            fixref::fix_ref(&alleles, &fasta)
        });
        self.fasta = fasta;
        let fix = fix?;
        self.stats.ref_checked += 1;
        let (als, ialt) = match fix {
            fixref::Fix::Unchanged => return Ok(None),
            fixref::Fix::Set(a) => (a, None),
            fixref::Fix::Swap(a, i) => (a, Some(i)),
        };
        let mut buf = Vec::new();
        let rec = self.as_bcf(cx, text, from, &mut buf)?;
        let nsmpl = hdr.samples().len();
        let (mut gt, mut ac) = (Vec::new(), Vec::new());
        let (mut gtv, mut acv) = (None, None);
        match ialt {
            Some(ialt) => {
                self.stats.ref_swapped += 1;
                let mut ni = 0;
                if let Some(g) = cx.gt_id
                    && let Ok(np) = rec::fmt_nums::<i32>(&rec, hdr, g, &mut gt)
                    && np * nsmpl > 0
                {
                    gt.truncate(np * nsmpl);
                    ni = fixref::swap_gt(&mut gt, ialt);
                    gtv = Some((g, &gt[..]));
                }
                if cx.update_ac
                    && let Some(a) = cx.ac_id
                    && let Ok(nac) = rec::info_nums::<i32>(&rec, hdr, a, &mut ac)
                    && nac > 0
                    && ialt <= nac
                {
                    ac[ialt - 1] = ni;
                    acv = Some((a, &ac[..nac]));
                }
            }
            None => self.stats.ref_set += 1,
        }
        let refs: Vec<&[u8]> = als.iter().map(Vec::as_slice).collect();
        let mut out = Vec::new();
        // looking AC up unpacks INFO, and so FILTER
        fixref::rewrite(&rec, hdr, &refs, gtv, acv, ialt.is_some() && cx.update_ac, &mut out);
        // --old-rec-tag: the record as it came, unless it has the tag
        if let Some((id, name)) = &cx.tag
            && info_get(c[7], name).is_none()
        {
            let mut v = Vec::new();
            old_rec_text(text, &mut v)?;
            let mut b = Vec::new();
            crate::bcf::enc_int1(&mut b, *id);
            crate::bcf::enc_vchar(&mut b, &v);
            append_info(&mut out, hdr, &b)?;
        }
        self.carry_on(cx, &out, Kind { fix: false, mem: true, ..kind }, d).map(Some)
    }

    /// `-c s` on a record with an ALT equal to REF (bcftools'
    /// `fix_dup_alt`): those ALTs dropped and GT renumbered; the record is
    /// not realigned.
    fn fix_dup(&mut self, cx: &Ctx, text: &[u8], from: &From, kind: Kind, d: &mut Done) -> Result<bool> {
        let hdr = cx.hdr;
        let (c, _) = cols(text)?;
        let alts: &[u8] = if c[4] == b"." { b"" } else { c[4] };
        let alleles: Vec<&[u8]> = std::iter::once(c[3]).chain(alts.split(|&b| b == b',').filter(|_| !alts.is_empty())).collect();
        let (als, map) = fixref::dup_alt(&alleles);
        let mut buf = Vec::new();
        let rec = self.as_bcf(cx, text, from, &mut buf)?;
        let nsmpl = hdr.samples().len();
        let mut gt = Vec::new();
        let mut gtv = None;
        if let Some(g) = cx.gt_id
            && let Ok(np) = rec::fmt_nums::<i32>(&rec, hdr, g, &mut gt)
        {
            gt.truncate(np * nsmpl);
            if fixref::dup_alt_gt(&mut gt, &map) {
                gtv = Some((g, &gt[..]));
            }
        }
        let refs: Vec<&[u8]> = als.iter().map(Vec::as_slice).collect();
        let mut out = Vec::new();
        fixref::rewrite(&rec, hdr, &refs, gtv, None, false, &mut out);
        self.stats.dup_fixed += 1;
        self.carry_on(cx, &out, Kind { fix: false, realign: false, mem: true, ..kind }, d)
    }

    /// `-a` on a record (`bytes`, as BCF): its parts finished one by one,
    /// in bcftools' order.
    fn atomize(&mut self, cx: &Ctx, ao: &AtomOpts, bytes: &[u8], d: &mut Done) -> Result<bool> {
        let hdr = cx.hdr;
        let rec = BcfRecord::parse(bytes, hdr)?;
        let mut built = std::mem::take(&mut self.abuilt);
        let r = (|| {
            let n = atomize::atomize(&rec, hdr, ao, &mut self.ax, &mut built)?;
            self.stats.atomized += 1;
            self.stats.atoms += n as u64;
            for b in built.iter_mut().take(n) {
                let mut eb = std::mem::take(&mut self.eb);
                eb.clear();
                b.encode(hdr, &mut eb);
                let r = BcfRecord::parse(&eb, hdr).and_then(|part| {
                    let mut text = std::mem::take(&mut self.text);
                    text.clear();
                    let r = if cx.to_bcf { format_sites(&part, hdr, &mut text) } else { format_record(&part, hdr, &mut text) }
                        .and_then(|_| self.finish(cx, &text, From::Bcf(&part, part.rlen()), Kind::ATOM, d));
                    self.text = text;
                    r
                });
                self.eb = eb;
                r?;
            }
            Ok(true)
        })();
        self.abuilt = built;
        r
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
                let kept = self.finish(cx, &text, From::Bcf(&rec, rlen), Kind::SPLIT, d);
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

    /// Whether `-m -` splits the record on this VCF line.
    /// `-i`/`-e` on a record (read with `cx.hdr`): whether bcftools goes on
    /// to normalise it. A record it leaves out is not set from the
    /// reference, realigned, split, decomposed or cased, but still sorted
    /// into the buffer (bcftools' `filter_pass` 0).
    fn filter_keeps(&mut self, cx: &Ctx, rec: &BcfRecord) -> Result<bool> {
        let Some(f) = cx.filter else { return Ok(true) };
        let keep = crate::run::filter_keeps(f, rec, cx.hdr, &mut self.flt, &mut self.flt_warnings)?;
        if !keep {
            self.stats.filtered += 1;
        }
        Ok(keep)
    }

    /// `-i`/`-e` on a VCF line: None if it uses a name `cx.hdr` lacks (the
    /// sink tests it, against its header).
    fn filter_line(&mut self, cx: &Ctx, line: &[u8]) -> Result<Option<bool>> {
        if cx.filter.is_none() {
            return Ok(Some(true));
        }
        let mut src = std::mem::take(&mut self.src);
        src.clear();
        let r = match self.enc.encode(cx.hdr, line, &mut src) {
            Err(e) if e.is::<Undeclared>() => Ok(None),
            r => r.with_context(|| at(line)).and_then(|_| {
                let rec = BcfRecord::parse(&src, cx.hdr).with_context(|| at(line))?;
                self.filter_keeps(cx, &rec).map(Some)
            }),
        };
        self.src = src;
        r
    }

    /// A record `-i`/`-e` left as it is, added to `d` as it was read: the
    /// VCF line `text` (`from` a line), or the BCF record `from` (`text`
    /// its VCF line when VCF is written).
    fn pass_over(&mut self, cx: &Ctx, text: &[u8], from: From, d: &mut Done) -> Result<bool> {
        let mut item = Item { in_out: true, filtered: true, check: true, ..Item::default() };
        if cx.lex {
            // its alleles, for -S lex: bcftools sorts it into the buffer too
            let s = d.aux.len();
            let mut push = |a: &[u8]| {
                d.aux.extend(a.iter().map(u8::to_ascii_lowercase));
                d.aux.push(0);
            };
            match &from {
                From::Bcf(rec, _) => rec.alleles().for_each(&mut push),
                From::Line(..) => {
                    let (c, _) = cols(text)?;
                    let alts: &[u8] = if c[4] == b"." { b"" } else { c[4] };
                    std::iter::once(c[3]).chain(alts.split(|&b| b == b',').filter(|_| !alts.is_empty())).for_each(&mut push);
                }
            }
            item.als = (s, d.aux.len());
        }
        let start = d.out.len();
        match from {
            From::Bcf(rec, rlen) => {
                item.pos0 = rec.pos();
                if cx.to_bcf {
                    d.out.extend_from_slice(rec.raw());
                } else {
                    d.out.extend_from_slice(text);
                    // bcftools keeps the rlen it read
                    item.span = Some((rec.pos(), rec.pos() + rlen));
                }
                (item.start, item.end) = (start, d.out.len());
            }
            From::Line(s, e) => {
                let (c, _) = cols(text)?;
                item.pos0 = parse_i64(c[1]).map(|p| p - 1).unwrap_or(0);
                if cx.to_bcf {
                    // tested, so it uses no name this copy of the header lacks
                    self.enc.encode(cx.hdr, text, &mut d.out).with_context(|| at(text))?;
                    (item.start, item.end) = (start, d.out.len());
                } else {
                    (item.start, item.end, item.in_out) = (s, e, false);
                }
            }
        }
        d.items.push(item);
        Ok(true)
    }

    fn split_candidate(cx: &Ctx, line: &[u8]) -> Result<bool> {
        if cx.split.is_none() {
            return Ok(false);
        }
        let (c, _) = cols(line)?;
        let n_alt = if c[4] == b"." { 0 } else { memchr::memchr_iter(b',', c[4]).count() + 1 };
        let alleles = std::iter::once(c[3]).chain(c[4].split(|&b| b == b','));
        Ok(Self::splits(cx, alleles, n_alt + 1))
    }

    fn vcf_chunk(&mut self, cx: &Ctx, chunk: Vec<u8>) -> Result<Done> {
        let mut d = Done::new(Vec::new());
        let base = chunk.as_ptr() as usize;
        // htslib stops at a NUL in the samples of a VCF line, which a line
        // copied without being encoded is checked for
        let nsamples = cx.hdr.samples().len();
        let check_nul = nsamples > 0 && memchr::memchr(0, &chunk).is_some();
        for line in lines(&chunk) {
            d.records += 1;
            let n0 = d.items.len();
            let (out0, aux0) = (d.out.len(), d.aux.len());
            let s = line.as_ptr() as usize - base;
            // what a line handed to the sink must leave as it was
            let mut before: Option<Mark> = None;
            let kept = (|| {
                // htslib reads the line before the synced reader looks at
                // the targets
                if check_nul && nul_in_samples(line, nsamples) {
                    bail!("{}: a NUL in the sample columns (htslib stops there)", at(line));
                }
                if let Some(t) = cx.targets
                    && !in_targets(t, cx, line)?
                {
                    // the names it uses get their numbers all the same, as
                    // htslib reads it before the synced reader leaves it out
                    if cx.to_bcf {
                        self.tmp.clear();
                        if self.enc.encode(cx.hdr, line, &mut self.tmp).is_err_and(|e| e.is::<Undeclared>()) {
                            d.items.push(Item { start: s, end: s + line.len(), pend: Pend::Skip, ..Item::default() });
                        }
                    }
                    return Ok(false);
                }
                self.stats.total += 1;
                before = Some(self.mark());
                match self.filter_line(cx, line)? {
                    Some(true) => {}
                    Some(false) => return self.pass_over(cx, line, From::Line(s, s + line.len()), &mut d),
                    // a name this copy of the header lacks: the sink tests it
                    None => {
                        d.items.push(Item { start: s, end: s + line.len(), pend: Pend::Line, ..Item::default() });
                        return Ok(false);
                    }
                }
                if Self::split_candidate(cx, line)? {
                    let mut src = std::mem::take(&mut self.src);
                    src.clear();
                    let r = match self.enc.encode(cx.hdr, line, &mut src) {
                        // a name this copy of the header lacks: the sink
                        // splits it
                        Err(e) if e.is::<Undeclared>() => {
                            d.items.push(Item { start: s, end: s + line.len(), pend: Pend::Line, ..Item::default() });
                            Ok(false)
                        }
                        r => r.with_context(|| at(line)).and_then(|_| {
                            let rec = BcfRecord::parse(&src, cx.hdr)?;
                            self.split(cx, &rec, &mut d).with_context(|| at(line))
                        }),
                    };
                    self.src = src;
                    return r;
                }
                self.finish(cx, line, From::Line(s, s + line.len()), Kind::INPUT, &mut d)
            })();
            let kept = match kept {
                Ok(k) => k,
                // a name this copy of the header lacks, met on the way (-c s,
                // -a): the sink does the line again, against its header
                Err(e) => match before.filter(|_| e.is::<Undeclared>()) {
                    Some(m) => {
                        d.items.truncate(n0);
                        d.out.truncate(out0);
                        d.aux.truncate(aux0);
                        self.rewind(m);
                        d.items.push(Item { start: s, end: s + line.len(), pend: Pend::Line, ..Item::default() });
                        false
                    }
                    None => {
                        d.items.truncate(n0);
                        d.err = Some(e);
                        break;
                    }
                },
            };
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
            let raw = &mut chunk[at_rec..at_rec + len];
            at_rec += len;
            let n0 = d.items.len();
            let kept = (|| {
                let rec = BcfRecord::parse_mut(raw, hdr)?;
                if rec.n_sample() != nsamples {
                    bail!("bad BCF record at {}: it has {} samples, the header {nsamples}", at_bcf(&rec, hdr), rec.n_sample());
                }
                if let Some(t) = cx.targets
                    && !t.keeps(&rec, hdr)
                {
                    return Ok(false);
                }
                self.stats.total += 1;
                if !self.filter_keeps(cx, &rec).with_context(|| at_bcf(&rec, hdr))? {
                    let mut text = std::mem::take(&mut self.text);
                    text.clear();
                    let r = if cx.to_bcf { Ok(()) } else { format_record(&rec, hdr, &mut text) }
                        .and_then(|_| self.pass_over(cx, &text, From::Bcf(&rec, rec.rlen()), &mut d));
                    self.text = text;
                    return r.with_context(|| at_bcf(&rec, hdr));
                }
                if Self::splits(cx, rec.alleles(), rec.n_allele()) {
                    self.split(cx, &rec, &mut d).with_context(|| at_bcf(&rec, hdr))
                } else {
                    let mut text = std::mem::take(&mut self.text);
                    text.clear();
                    let r = if cx.to_bcf { format_sites(&rec, hdr, &mut text) } else { format_record(&rec, hdr, &mut text) }
                        .and_then(|_| self.finish(cx, &text, From::Bcf(&rec, rec.rlen()), Kind::INPUT, &mut d));
                    self.text = text;
                    r.with_context(|| at_bcf(&rec, hdr))
                }
            })();
            let kept = match kept {
                Ok(k) => k,
                Err(e) => {
                    d.items.truncate(n0);
                    d.err = Some(e);
                    break;
                }
            };
            if kept && d.items.len() > n0 {
                d.items.last_mut().expect("just pushed").check = true;
            }
        }
        d.chunk = chunk;
        Ok(d)
    }
}

/// Whether the synced reader passes a VCF line through the targets.
fn in_targets(t: &Targets, cx: &Ctx, line: &[u8]) -> Result<bool> {
    let (c, _) = cols(line)?;
    let pos0 = parse_i64(c[1]).map(|p| p - 1).unwrap_or(0);
    let rlen = if t.needs_rlen() { line_rlen(&cx.facts, line)? } else { 1 };
    let alts: &[u8] = if c[4] == b"." { b"" } else { c[4] };
    let alleles = std::iter::once(c[3]).chain(alts.split(|&b| b == b',').filter(|_| !alts.is_empty()));
    Ok(t.keeps_site(c[0], pos0, rlen, alleles))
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
    if reference.is_none() && ops.fix_ref {
        bail!("-c s needs a reference (-f)");
    }
    // -r/-R: the records in the regions, through the index (as view reads them)
    let mut region_warnings: Vec<String> = Vec::new();
    let mut region_failed = None;
    let (src, is_bcf): (Box<dyn Read + Send>, bool) = match &ops.regions {
        Some(regions) => {
            let file = IndexedFile::open(input)?;
            let stream = file.stream(regions, threads, opts.chunk)?;
            region_failed = Some(stream.failure());
            region_warnings = file.warnings().to_vec();
            (Box::new(StreamRead::new(file.header_bytes().to_vec(), stream)), file.is_bcf())
        }
        None => open_sniffed(input, threads)?,
    };
    let mut inp = if is_bcf {
        Input::Bcf(Box::new(BcfReader::from_reader(src, opts.chunk).with_context(|| format!("cannot read {what}"))?))
    } else {
        Input::Vcf(VcfText::from_reader(src, opts.chunk).with_context(|| format!("cannot read {what}"))?)
    };
    let prov = opts.provenance.as_deref().map(|p| p.trim_end_matches('\n').as_bytes().to_vec());
    let index = index_target(output, opts.write_index, opts.bcf, opts.bgzf)?;
    let (w, to_bcf, bgzf, path) = open_output(output, opts.bcf, opts.bgzf)?;

    // the header as htslib reads it, with --old-rec-tag's line added
    let mut hdr: BcfHeader = match &inp {
        Input::Bcf(r) => r.header().dup()?,
        Input::Vcf(v) => BcfHeader::parse(&v.header()).with_context(|| format!("the header of {what}"))?,
    };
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
    // -i/-e, against the header as bcftools has it when it compiles them:
    // the input's, with --old-rec-tag's line
    let filter = crate::run::norm_filter(&hdr, opts)?;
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
    let with_prov = |h: &BcfHeader| -> Result<BcfHeader> {
        let mut h = h.clone();
        if let Some(p) = &prov {
            h.append(p)?;
        }
        Ok(h)
    };
    let bcf_level = if bgzf { opts.level } else { 0 };
    // BCF from VCF: a regular file gets its header written again at the end
    // if the records written use lines htslib assumes for names the header
    // lacks; other outputs (stdout) hold the first records back, so that
    // the header can take the lines they use
    let rewritable = path.as_deref().is_some_and(|p| std::fs::metadata(p).is_ok_and(|m| m.is_file()));
    let hold = to_bcf && !is_bcf && !rewritable;
    let mut w = Some(w);
    let mut header_len = 0u64;
    let mut out = if hold {
        Out::Held(Vec::new())
    } else if to_bcf {
        let h = with_prov(&hdr)?;
        let (mut s, n) = bcf_sink(w.take().expect("not yet used"), &h, threads, bcf_level)?;
        s.index(index.as_ref(), Some(&h))?;
        header_len = n;
        Out::Open(s)
    } else {
        let mut s = Sink::new(w.take().expect("not yet used"), bgzf, threads, opts.level);
        s.index(index.as_ref(), None)?;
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
        Out::Open(s)
    };

    let rmdup_keys = ops.rm_dup == Some(RmDup::Exact) && join.is_none();
    let facts = match &inp {
        Input::Bcf(_) => bcf_facts(&hdr),
        Input::Vcf(v) => Facts::from_header(&v.meta),
    };
    // the header bcftools writes through, made before any line is added for
    // a name the input's header lacks: a split record keeps only the INFO
    // and FORMAT fields it defines (BCF-60). BCF input has no such names.
    let init = Arc::new(hdr.clone());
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
            gate: (!is_bcf).then(|| Arc::clone(&init)),
        },
        case: opts.allele_case,
        atom: ops.atomize.then(|| AtomOpts {
            star: !ops.atom_overlaps_missing,
            old_rec_tag: tag.as_ref().map(|t| t.0 as usize),
        }),
        tag,
        fix: ops.fix_ref && reference.is_some(),
        update_ac: !ops.no_update_ac,
        gt_id: hdr.tag_id(b"GT"),
        ac_id: hdr.tag_id(b"AC"),
        realign_below: ops.realign_below.map(i64::from),
        lex: ops.sort_lex,
        targets: ops.targets.as_ref(),
        facts,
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
        ax: atomize::Scratch::default(),
        abuilt: Vec::new(),
        fasta: Vec::new(),
        stats: Stats::default(),
        flt: None,
        flt_warnings: Vec::new(),
    };
    let mut workers = Vec::with_capacity(threads);
    // the sink sets the case of joined records itself
    let mut sink_norm = None;
    // and splits the lines that use a name a worker's copy of the header
    // lacked
    let mut sink_worker = new_worker(None);
    match &reference {
        Some(reference) => {
            // the letter case is set after the rest (bcftools sets it as it
            // writes), not by the normaliser
            let mut first = Normaliser::new(Arc::clone(reference), facts, opts.check_ref)?;
            first.fix_dup = ops.fix_ref;
            for _ in 1..threads {
                workers.push(new_worker(Some(first.fork()?)));
            }
            if join.is_some() && opts.allele_case == AlleleCase::Fasta {
                sink_norm = Some(first.fork()?);
            }
            sink_worker = new_worker(Some(first.fork()?));
            workers.push(new_worker(Some(first)));
        }
        None => {
            for _ in 0..threads {
                workers.push(new_worker(None));
            }
        }
    }

    let mut buf = OpsBuffer::new(opts.site_window, &hdr, to_bcf);
    buf.lex = ops.sort_lex;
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
    // VCF lines are encoded against the input's header plus the lines
    // htslib assumes for names it lacks, which the buffer keeps (`live`):
    // workers encode against a copy as it was when their chunk started, and
    // leave records that use a name it lacks to the sink, which deals with
    // them in file order
    let snap = (!is_bcf).then(|| Snapshot::new(&hdr));
    let mut undeclared: Vec<(Undeclared, String)> = Vec::new();
    let mut sink_enc = Encoder::new();
    let mut sd = Done::new(Vec::new());
    let mut src = Vec::new();
    let mut enc_out = Vec::new();
    let mut chrom = Vec::new();
    let mut chunks = 0usize;
    let unit = if is_bcf { "records" } else { "lines" };
    let progress = mmio::log::progress("normalising", None, mmio::log::Unit::Count(unit));
    let cxr = &cx;
    let snapr = &snap;
    let workers = crate::par::ordered_map(
        workers,
        || match &mut inp {
            Input::Vcf(v) => Ok(v.next_chunk()?),
            Input::Bcf(r) => r.next_chunk(),
        },
        |w: &mut Worker, chunk: Vec<u8>| -> Result<Done> {
            let Some(snap) = snapr else { return w.bcf_chunk(cxr, chunk) };
            // the header as the sink had it when this chunk started: every
            // number in it is final
            let h = snap.get();
            let mut cx = cxr.clone();
            cx.hdr = &h;
            w.vcf_chunk(&cx, chunk)
        },
        |mut d: Done| {
            let before = buf.live.added().len();
            for i in 0..d.items.len() {
                let it = d.items[i];
                match it.pend {
                    Pend::No => insert(&mut buf, &d, &d.items[i], to_bcf, &mut chrom, &mut out)?,
                    Pend::Skip => {
                        let line = &d.chunk[it.start..it.end];
                        let n = buf.live.added().len();
                        // bcftools leaves it out whatever else is wrong with it
                        let _ = buf.live.encode(&mut sink_enc, line, &mut enc_out);
                        for u in &buf.live.added()[n..] {
                            undeclared.push((u.clone(), at(line)));
                        }
                    }
                    Pend::Text => {
                        let text = &d.out[it.start..it.end];
                        let n = buf.live.added().len();
                        enc_out.clear();
                        let r = buf.live.encode(&mut sink_enc, text, &mut enc_out);
                        for u in &buf.live.added()[n..] {
                            undeclared.push((u.clone(), at(text)));
                        }
                        r.with_context(|| at(text))?;
                        let start = d.out.len();
                        d.out.extend_from_slice(&enc_out);
                        let done = Item { start, end: d.out.len(), in_out: true, pend: Pend::No, ..it };
                        insert(&mut buf, &d, &done, to_bcf, &mut chrom, &mut out)?;
                    }
                    Pend::Line => {
                        let line = &d.chunk[it.start..it.end];
                        let n = buf.live.added().len();
                        src.clear();
                        let r = buf.live.encode(&mut sink_enc, line, &mut src);
                        for u in &buf.live.added()[n..] {
                            undeclared.push((u.clone(), at(line)));
                        }
                        r.with_context(|| at(line))?;
                        sd.out.clear();
                        sd.aux.clear();
                        sd.items.clear();
                        {
                            let h = buf.live.header();
                            let mut cx = cxr.clone();
                            cx.hdr = h;
                            // split, or (a line that met the name in -c s or
                            // -a) finished from the start, as a worker would;
                            // or left as it is by -i/-e
                            let pass = match cx.filter {
                                Some(_) => {
                                    let rec = BcfRecord::parse(&src, h).with_context(|| at(line))?;
                                    sink_worker.filter_keeps(&cx, &rec).with_context(|| at(line))?
                                }
                                None => true,
                            };
                            let kept = if !pass {
                                sd.chunk.clear();
                                sd.chunk.extend_from_slice(line);
                                if cx.to_bcf {
                                    // as encoded against the sink's header
                                    let rec = BcfRecord::parse(&src, h)?;
                                    sink_worker.pass_over(&cx, &[], From::Bcf(&rec, rec.rlen()), &mut sd)?
                                } else {
                                    sink_worker.pass_over(&cx, line, From::Line(0, line.len()), &mut sd)?
                                }
                            } else if Worker::split_candidate(&cx, line)? {
                                let rec = BcfRecord::parse(&src, h)?;
                                sink_worker.split(&cx, &rec, &mut sd).with_context(|| at(line))?
                            } else {
                                sd.chunk.clear();
                                sd.chunk.extend_from_slice(line);
                                sink_worker
                                    .finish(&cx, line, From::Line(0, line.len()), Kind::INPUT, &mut sd)
                                    .with_context(|| at(line))?
                            };
                            if kept && let Some(last) = sd.items.last_mut() {
                                last.check = true;
                            }
                        }
                        for j in 0..sd.items.len() {
                            insert(&mut buf, &sd, &sd.items[j], to_bcf, &mut chrom, &mut out)?;
                        }
                    }
                }
            }
            if buf.live.added().len() > before
                && let Some(s) = snapr
            {
                s.set(buf.live.header());
            }
            progress.add(d.records);
            chunks += 1;
            if chunks >= crate::run::HOLD_CHUNKS && matches!(out, Out::Held(_)) {
                // the records still to come go out after the header
                buf.note_queued()?;
                release(&mut out, &mut w, &mut buf, &hdr, prov.as_deref(), index.as_ref(), threads, bcf_level)?;
            }
            // a worker's error, once the records before it are through
            match d.err {
                Some(e) => Err(e),
                None => Ok(()),
            }
        },
    )
    .with_context(|| what.clone())?;
    progress.finish();
    buf.finish(&mut out)?;
    if matches!(out, Out::Held(_)) {
        release(&mut out, &mut w, &mut buf, &hdr, prov.as_deref(), index.as_ref(), threads, bcf_level)?;
    }
    let Out::Open(out) = out else { unreachable!("released") };
    let finished = out.finish_index().with_context(|| match &path {
        Some(p) => format!("cannot write {}", p.display()),
        None => "cannot write to stdout".to_string(),
    })?;
    let mut shift = 0i64;
    if let Some(p) = &path
        && to_bcf
        && rewritable
        && buf.live.uses_added()
    {
        let h = with_prov(&buf.live.out_header(&hdr)?)?;
        let new_len = rewrite_header(p, header_len, &h, bcf_level)
            .with_context(|| format!("cannot write the header of {} again", p.display()))?;
        // the records moved with the header's new length
        shift = new_len as i64 - header_len as i64;
    }
    if let Some(f) = finished {
        f.write(shift)?;
    }
    let mut norm = Stats::default();
    let mut dropped = buf.dropped();
    for w in workers.into_iter().chain(std::iter::once(sink_worker)) {
        let mut s = w.stats;
        dropped += w.built.iter().map(|b| b.dropped).sum::<u64>();
        if let Some(n) = w.norm {
            let own = s;
            s = n.stats;
            (s.total, s.split) = (own.total, own.split);
            (s.ref_checked, s.ref_swapped, s.ref_set, s.dup_fixed) = (own.ref_checked, own.ref_swapped, own.ref_set, own.dup_fixed);
            (s.atomized, s.atoms) = (own.atomized, own.atoms);
            s.filtered = own.filtered;
            warnings.extend(n.warnings);
        }
        warnings.extend(w.cx.warnings);
        warnings.extend(w.flt_warnings);
        norm += s;
    }
    if dropped > 0 {
        warnings.push(format!(
            "{dropped} INFO or FORMAT field(s) whose header lines htslib assumed (names missing from the header) left out of \
             split or joined records, as bcftools 1.25 leaves them out (BCF-60): add the header lines to keep them"
        ));
    }
    norm.case_changed = buf.case_changed;
    norm.joined = buf.joined;
    norm.dup_removed = buf.dup_removed;
    warnings.splice(0..0, region_warnings);
    if let Some(f) = region_failed
        && let Some(msg) = f.lock().unwrap().take()
    {
        bail!("{what}: {msg}");
    }
    undeclared.append(&mut buf.firsts);
    let warnings = crate::run::once_each(warnings);
    Ok(Summary { records: buf.written, norm, out_of_order: buf.out_of_order, warnings, path, undeclared })
}

/// Where records go: the output, or memory (BCF from VCF to stdout) until
/// the header can be written with the lines htslib assumes that they use.
enum Out {
    Held(Vec<u8>),
    Open(Sink),
}

impl Write for Out {
    #[inline]
    fn write(&mut self, b: &[u8]) -> std::io::Result<usize> {
        match self {
            Out::Held(v) => v.write(b),
            Out::Open(s) => s.write(b),
        }
    }

    #[inline]
    fn write_all(&mut self, b: &[u8]) -> std::io::Result<()> {
        match self {
            Out::Held(v) => v.write_all(b),
            Out::Open(s) => s.write_all(b),
        }
    }

    fn flush(&mut self) -> std::io::Result<()> {
        match self {
            Out::Held(_) => Ok(()),
            Out::Open(s) => s.flush(),
        }
    }
}

impl RecordOut for Out {
    /// Held records are BCF, whose index reads the records themselves.
    fn span(&mut self, span: Option<(i64, i64)>) {
        if let Out::Open(s) = self {
            s.span(span);
        }
    }
}

/// Writes the BCF header, with the lines htslib assumes that the records
/// written use, then the records held back; later records may use no other.
#[allow(clippy::too_many_arguments)]
fn release(
    out: &mut Out,
    w: &mut Option<Box<dyn Write + Send>>,
    buf: &mut OpsBuffer,
    base: &BcfHeader,
    prov: Option<&[u8]>,
    index: Option<&Target>,
    threads: usize,
    level: u32,
) -> Result<()> {
    let mut h = buf.live.out_header(base)?;
    if let Some(p) = prov {
        h.append(p)?;
    }
    let (mut s, _) = bcf_sink(w.take().expect("not yet used"), &h, threads, level)?;
    s.index(index, Some(&h))?;
    if let Out::Held(v) = out {
        s.write_all(v)?;
    }
    *out = Out::Open(s);
    buf.live.freeze();
    Ok(())
}

/// Hands a record a worker (or the sink) finished to the buffer, and lets
/// the buffer write what it can after the last record of an input line.
fn insert(buf: &mut OpsBuffer, d: &Done, it: &Item, to_bcf: bool, chrom: &mut Vec<u8>, out: &mut Out) -> Result<()> {
    let src = if it.in_out { &d.out } else { &d.chunk };
    let rec = &src[it.start..it.end];
    let name: &[u8] = if to_bcf {
        // copied, as the buffer's header names it
        let rid = i32::from_le_bytes([rec[8], rec[9], rec[10], rec[11]]);
        chrom.clear();
        chrom.extend_from_slice(usize::try_from(rid).ok().and_then(|r| buf.live.header().contig_name(r)).unwrap_or_default());
        chrom
    } else {
        &rec[..memchr::memchr(b'\t', rec).unwrap_or(rec.len())]
    };
    buf.insert(Incoming {
        filtered: it.filtered,
        chrom: name,
        pos0: it.pos0,
        out: rec,
        bcf: &d.aux[it.bcf.0..it.bcf.1],
        text: it.text,
        key: &d.aux[it.key.0..it.key.1],
        vtype: it.vtype,
        case_changed: it.case_changed,
        als: &d.aux[it.als.0..it.als.1],
        span: it.span,
    });
    if it.check {
        buf.settle(out)?;
    }
    Ok(())
}
