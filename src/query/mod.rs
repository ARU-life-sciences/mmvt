//! `mmvt query`: fields of each record as text, in the `bcftools query -f`
//! format language, byte for byte as bcftools 1.25 prints them.
//!
//! ```
//! # use mmvt::reader::{Reader, ReaderOpts};
//! # use mmvt::query::{Query, QueryOpts};
//! let vcf = concat!(
//!     "##fileformat=VCFv4.3\n##contig=<ID=1>\n",
//!     "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n",
//!     "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\n",
//!     "1\t5\t.\tA\tC\t.\t.\t.\tGT\t0/1\t1|1\n",
//! );
//! let mut r = Reader::from_reader(std::io::Cursor::new(vcf), &ReaderOpts::default())?;
//! let opts = QueryOpts { format: "%CHROM:%POS[ %SAMPLE=%GT]".into(), ..QueryOpts::default() };
//! let q = Query::new(r.header(), &opts)?;
//! let mut st = q.state();
//! let mut out = Vec::new();
//! while let Some(rec) = r.next()? {
//!     q.write(&rec, &mut st, &mut out)?;
//! }
//! assert_eq!(out, b"1:5 a=0/1 b=1|1\n");
//! # Ok::<(), anyhow::Error>(())
//! ```
//!
//! docs/query.md lists what is supported and where mmvt differs.

pub(crate) mod eval;
mod filter;
mod parse;
mod vkx;

pub(crate) use eval::add_dummies;

use crate::bcf::{BcfHeader, Encoder};
use crate::header::Header;
use crate::reader::{Reader, ReaderOpts, RecordView};
use crate::region::Regions;
use crate::view::Targets;
use anyhow::{Context, Result, bail};
use parse::{Kind, Tok};
use std::io::{Read, Write};
use std::path::{Path, PathBuf};

/// A sample list: `-s LIST` (names separated by commas) or `-S FILE` (a
/// name a line). A leading `^` leaves the samples out instead; `-` is
/// every sample.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SampleList {
    pub list: String,
    pub is_file: bool,
}

/// What `mmvt query` prints.
#[derive(Clone, Debug)]
pub struct QueryOpts {
    /// the format (`-f`)
    pub format: String,
    /// 0: no header line; 1: `-H` (`#[1]CHROM...`); 2: `-HH` (no numbers)
    pub header: u8,
    /// the samples printed in `[...]` (`-s`, `-S`); all if None
    pub samples: Option<SampleList>,
    /// samples the header lacks are passed over, not an error
    pub force_samples: bool,
    /// a tag the header does not define prints `.` instead of failing (`-u`)
    pub allow_undef_tags: bool,
    /// add a newline to a format that has none (bcftools' default; `-N`
    /// turns it off)
    pub auto_newline: bool,
    /// worker threads (also for decompressing the input)
    pub threads: usize,
    /// bytes of input per chunk handed to a worker
    pub chunk: usize,
    /// `-i`: only records for which the expression is true; with FORMAT
    /// fields, only the samples for which it is ([`crate::expr`])
    pub include: Option<String>,
    /// `-e`: only records (and samples) for which the expression is false
    pub exclude: Option<String>,
    /// `-F`: print this for each field of a sample `-i`/`-e` leaves out,
    /// instead of leaving the sample out
    pub print_filtered: Option<String>,
    /// only the records in these regions (`-r`/`-R`), read through the
    /// index
    pub regions: Option<Regions>,
    /// only the records in these targets (`-t`/`-T`), read as a stream
    pub targets: Option<Targets>,
}

impl Default for QueryOpts {
    fn default() -> QueryOpts {
        QueryOpts {
            format: String::new(),
            header: 0,
            samples: None,
            force_samples: false,
            allow_undef_tags: false,
            auto_newline: true,
            threads: 1,
            chunk: ReaderOpts::default().chunk,
            include: None,
            exclude: None,
            print_filtered: None,
            regions: None,
            targets: None,
        }
    }
}

/// What one token prints, resolved against the header.
#[derive(Clone, Debug)]
pub(crate) enum Op {
    Text(Vec<u8>),
    Chrom,
    Pos,
    Pos0,
    End,
    End0,
    Id,
    Ref,
    Alt(i32),
    FirstAlt,
    Qual,
    Filter,
    Type,
    IsTs,
    Mask,
    Line,
    ChromPosId,
    Rsx,
    Vkx,
    /// `%TBCSQ`, `sub` as convert.c keeps it (-1 both haplotypes apart,
    /// 0 both together, 1 the first, 2 the second)
    Tbcsq { sub: i32 },
    Info { name: Vec<u8>, sub: i32, defined: bool },
    InfoAll,
    FormatAll,
    GtToProb3,
    PlToProb3,
    GpToProb3,
    GtToHap,
    GtToHap2,
    /// the ops of a `[...]` block, run for each sample
    Block(Vec<Op>),
    Sample,
    /// `slot`: where the record's FORMAT index of the tag is kept
    Gt { slot: usize },
    Tgt { slot: usize },
    Iupac { slot: usize },
    Format { slot: usize, sub: i32 },
    Pbinom { slot: usize, gt: usize },
    /// `%N_PASS(EXPR)`: expression `k` of [`Query::fl`]
    NPass(usize),
    /// an expression function (`%SUM(FMT/DP)`...): expression `k`
    Expr(usize),
}

/// A compiled format: the header line, and each record's text
/// ([`Query::write`]).
#[derive(Clone, Debug)]
pub struct Query {
    toks: Vec<Tok>,
    ops: Vec<Op>,
    /// the FORMAT tags the blocks read, by slot
    slots: Vec<Vec<u8>>,
    /// the samples printed, in order (header indices; may repeat)
    samples: Vec<usize>,
    /// the samples kept (`-s`), in the header's order
    kept: Vec<usize>,
    /// kept[...] as a mask over the header's samples
    keep: Vec<bool>,
    /// `samples` is in the header's order, each once (read in one pass)
    in_order: bool,
    names: Vec<Vec<u8>>,
    n_header_samples: usize,
    no_hdr_indices: bool,
    allow_undef: bool,
    /// an INFO tag of the format the header does not define
    undef_info: Option<Vec<u8>>,
    /// FORMAT tags in blocks the header does not define
    undef_fmt: Vec<Vec<u8>>,
    has_line: bool,
    /// the format prints a FORMAT field, so bcftools reads FORMAT (from
    /// VCF it reads none otherwise, which changes INFO/END-less `%END`)
    reads_fmt: bool,
    /// `^` left out every sample: bcftools 1.25 then counts minus as many
    /// samples as the list named, and `%FORMAT` prints the keys
    pub(crate) neg_none: bool,
    /// `-i`/`-e` and the format's expressions
    fl: Option<std::sync::Arc<filter::Filters>>,
    /// the format's expressions as written, while compiling
    exprs: Vec<Vec<u8>>,
    /// the number of the format's first expression in `fl` (1 after `-i`/`-e`)
    expr_off: usize,
    /// for each of the header's samples, its index among the kept samples
    sub_of: Vec<usize>,
    /// `-F`
    print_filtered: Option<Vec<u8>>,
    /// convert.c's `header_samples`: the `-H` line names the samples of
    /// `[...]` fields (not when `-i`/`-e` on FORMAT fields picks samples)
    header_samples: bool,
    /// an expression in `[...]` keeps state from record to record: the
    /// records go through one worker, in order
    seq: bool,
}

/// A worker's buffers for [`Query::write`]; one per thread.
#[derive(Default)]
pub struct QueryState {
    gt: Vec<i32>,
    fidx: Vec<Option<usize>>,
    ints: Vec<Option<i32>>,
    floats: Vec<Option<f32>>,
    mat: Vec<i32>,
    fmat: Vec<f32>,
    enc: Encoder,
    bcf: Vec<u8>,
    text: Vec<u8>,
    /// the header for re-encoding VCF lines (`%LINE`, `%END`), with
    /// htslib's dummy lines added for tags the file does not define
    hdr: Option<BcfHeader>,
    /// the same for VCF lines without sample columns
    hdr0: Option<BcfHeader>,
    /// the record's GT facts (int8, ploidy), once asked for
    facts: Option<(bool, usize)>,
    /// where each field of the block's current sample starts and ends in
    /// its column (VCF text; empty otherwise)
    fr: Vec<(u32, u32)>,
    /// the FORMAT fields of a BCF record read from its values, for the
    /// block's fast paths (empty otherwise)
    bf: Vec<eval::BcfField>,
    /// the filters' record and state
    fs: filter::FState,
    /// the record's INFO/BCSQ and FORMAT/BCSQ for `%TBCSQ`, once asked for
    csq: Option<eval::Csq>,
}

impl QueryState {
    /// The warnings bcftools prints once (from `-i`/`-e` and the format's
    /// expressions), met since last asked.
    pub fn take_warnings(&mut self) -> Vec<String> {
        std::mem::take(&mut self.fs.warnings)
    }
}

impl Query {
    /// Compiles `opts.format` against `h`, and picks the samples.
    pub fn new(h: &Header, opts: &QueryOpts) -> Result<Query> {
        let toks = parse::parse(opts.format.as_bytes(), h, opts.auto_newline)?;
        let (samples, kept, neg_none) = select_samples(h, opts.samples.as_ref(), opts.force_samples)?;
        let main = match (&opts.include, &opts.exclude) {
            (Some(_), Some(_)) => bail!("only one -i or -e expression can be given, and they cannot be combined"),
            (Some(e), None) => Some((e.as_str(), false)),
            (None, Some(e)) => Some((e.as_str(), true)),
            (None, None) => None,
        };
        let mut sub_of = vec![usize::MAX; h.n_samples()];
        for (i, &k) in kept.iter().enumerate() {
            sub_of[k] = i;
        }
        let mut keep = vec![false; h.n_samples()];
        for &k in &kept {
            keep[k] = true;
        }
        let in_order = samples.windows(2).all(|w| w[0] < w[1]);
        let mut q = Query {
            ops: Vec::new(),
            slots: Vec::new(),
            in_order,
            names: h.samples().iter().map(|s| s.as_bytes().to_vec()).collect(),
            n_header_samples: h.n_samples(),
            samples,
            kept,
            keep,
            no_hdr_indices: opts.header > 1,
            allow_undef: opts.allow_undef_tags,
            undef_info: None,
            undef_fmt: Vec::new(),
            has_line: toks.iter().any(|t| t.kind == Kind::Line),
            reads_fmt: false,
            neg_none,
            toks: Vec::new(),
            fl: None,
            exprs: Vec::new(),
            expr_off: main.is_some() as usize,
            sub_of,
            print_filtered: opts.print_filtered.as_ref().map(|s| s.as_bytes().to_vec()),
            header_samples: true,
            seq: false,
        };
        let mut i = 0;
        while i < toks.len() {
            if toks[i].in_block {
                let mut j = i;
                let mut block = Vec::new();
                while j < toks.len() && toks[j].in_block {
                    block.push(q.op(&toks[j])?);
                    j += 1;
                }
                q.ops.push(Op::Block(block));
                i = j;
                continue;
            }
            if toks[i].kind != Kind::Sep(None) {
                let op = q.op(&toks[i])?;
                q.ops.push(op);
            }
            i += 1;
        }
        q.reads_fmt = q.ops.iter().any(|op| match op {
            Op::Block(ops) => ops.iter().any(eval::reads_sample),
            Op::Line | Op::FormatAll | Op::GtToHap | Op::GtToHap2 => true,
            _ => false,
        });
        if main.is_some() || !q.exprs.is_empty() {
            let text = q.with_samples(&h.to_bytes(), &q.kept);
            let names = q.kept.iter().map(|&k| q.names[k].clone()).collect();
            let all = q.kept.len() == q.n_header_samples;
            let fl = filter::Filters::new(&text, names, all, main, &q.exprs)?;
            // filter_max_unpack, OR'd into what is read of each record
            q.reads_fmt |= fl.max_unpack() & 8 != 0;
            q.header_samples = !fl.main || q.print_filtered.is_some() || !fl.reads_format(true);
            q.fl = Some(std::sync::Arc::new(fl));
        }
        q.seq = q.ops.iter().any(|op| matches!(op, Op::Block(ops) if ops.iter().any(|o| matches!(o, Op::Expr(_)))));
        q.toks = toks;
        Ok(q)
    }

    /// What htslib parses of each VCF line for this format (bcftools'
    /// `convert_max_unpack`): 1 up to ALT, |2 FILTER, |4 INFO, |8 FORMAT.
    /// It decides a record's length for `-r`/`-t` (no INFO/END below 4).
    pub(crate) fn unpack(&self) -> u8 {
        fn of(op: &Op) -> u8 {
            match op {
                Op::Filter => 2,
                Op::End | Op::End0 | Op::Info { .. } | Op::InfoAll => 4,
                Op::FormatAll
                | Op::Line
                | Op::GtToHap
                | Op::GtToHap2
                | Op::Gt { .. }
                | Op::Tgt { .. }
                | Op::Iupac { .. }
                | Op::Format { .. }
                | Op::Tbcsq { .. }
                | Op::Pbinom { .. } => 8,
                Op::Block(ops) => ops.iter().map(of).fold(0, |a, b| a | b),
                _ => 0,
            }
        }
        // and the filters' (filter_max_unpack, and convert.c's for the
        // expressions of %N_PASS and the functions)
        let fl = self.fl.as_ref().map_or(0, |f| f.max_unpack());
        self.ops.iter().map(of).fold(1 | fl, |a, b| a | b)
    }

    fn slot(&mut self, name: &[u8]) -> usize {
        match self.slots.iter().position(|s| s == name) {
            Some(i) => i,
            None => {
                self.slots.push(name.to_vec());
                self.slots.len() - 1
            }
        }
    }

    fn undefined_format(&mut self, name: &[u8]) {
        if !self.undef_fmt.iter().any(|n| n == name) {
            self.undef_fmt.push(name.to_vec());
        }
    }

    fn op(&mut self, t: &Tok) -> Result<Op> {
        let key = t.key.clone().unwrap_or_default();
        Ok(match &t.kind {
            Kind::Sep(s) => Op::Text(s.clone().unwrap_or_default()),
            Kind::Chrom => Op::Chrom,
            Kind::Pos => Op::Pos,
            Kind::Pos0 => Op::Pos0,
            Kind::End => Op::End,
            Kind::End0 => Op::End0,
            Kind::Id => Op::Id,
            Kind::Ref => Op::Ref,
            Kind::Alt => Op::Alt(t.subscript),
            Kind::FirstAlt => Op::FirstAlt,
            Kind::Qual => Op::Qual,
            Kind::Filter => Op::Filter,
            Kind::Type => Op::Type,
            Kind::IsTs => Op::IsTs,
            Kind::Mask => Op::Mask,
            Kind::Line => Op::Line,
            Kind::ChromPosId => Op::ChromPosId,
            Kind::Rsx => Op::Rsx,
            Kind::Vkx => Op::Vkx,
            Kind::Info { defined } => {
                if !defined && self.undef_info.is_none() {
                    self.undef_info = Some(key.clone());
                }
                Op::Info { name: key, sub: t.subscript, defined: *defined }
            }
            Kind::InfoAll => Op::InfoAll,
            Kind::FormatAll => Op::FormatAll,
            Kind::GtToProb3 => Op::GtToProb3,
            Kind::PlToProb3 => Op::PlToProb3,
            Kind::GpToProb3 => Op::GpToProb3,
            Kind::GtToHap => Op::GtToHap,
            Kind::GtToHap2 => Op::GtToHap2,
            Kind::Sample => Op::Sample,
            Kind::Gt { defined } | Kind::Tgt { defined } | Kind::IupacGt { defined } => {
                if !defined {
                    self.undefined_format(b"GT");
                }
                let slot = self.slot(b"GT");
                match t.kind {
                    Kind::Gt { .. } => Op::Gt { slot },
                    Kind::Tgt { .. } => Op::Tgt { slot },
                    _ => Op::Iupac { slot },
                }
            }
            Kind::Format { defined } => {
                if !defined {
                    self.undefined_format(&key);
                }
                Op::Format { slot: self.slot(&key), sub: t.subscript }
            }
            Kind::Tbcsq { defined } => {
                if !defined {
                    self.undefined_format(b"BCSQ");
                }
                Op::Tbcsq { sub: t.subscript }
            }
            Kind::Pbinom => Op::Pbinom { slot: self.slot(&key), gt: self.slot(b"GT") },
            Kind::NPass | Kind::Expr => {
                self.exprs.push(key);
                let k = self.expr_off + self.exprs.len() - 1;
                if t.kind == Kind::NPass { Op::NPass(k) } else { Op::Expr(k) }
            }
        })
    }

    /// A worker's buffers.
    pub fn state(&self) -> QueryState {
        QueryState { fidx: vec![None; self.slots.len()], ..QueryState::default() }
    }

    /// The samples printed in `[...]`, in order, as indices into the
    /// header's samples (a sample listed twice with `-s` is there twice).
    pub fn samples(&self) -> &[usize] {
        &self.samples
    }

    /// The `-H` line, as bcftools prints it: `#`, then each field as
    /// `[N]NAME` (`[N]SAMPLE:NAME` in `[...]`), with the format's text
    /// between them. Empty when the format has `%LINE`, which makes
    /// bcftools print no header (and fail, see notes/bcftools_repros.md
    /// BCF-20).
    pub fn header_line(&self) -> Vec<u8> {
        if self.has_line {
            return Vec::new();
        }
        self.header_with(self.header_samples)
    }

    /// `convert_header`: with a newline inside `[...]`, sample names are
    /// left out and only the first sample's fields are named.
    fn header_with(&self, with_samples: bool) -> Vec<u8> {
        let mut s = vec![b'#'];
        let mut icol = 0usize;
        let mut newline = false;
        let name = |s: &mut Vec<u8>, icol: usize, sample: Option<&[u8]>, key: Option<&[u8]>| {
            if !self.no_hdr_indices {
                s.push(b'[');
                crate::num::put_int(s, icol);
                s.push(b']');
            }
            if let Some(smp) = sample {
                s.extend_from_slice(smp);
                s.push(b':');
            }
            // a NULL key, as glibc prints it
            s.extend_from_slice(key.unwrap_or(b"(null)"));
        };
        let t = &self.toks;
        let mut i = 0;
        while i < t.len() {
            if t[i].in_block {
                let mut j = i;
                while j < t.len() && t[j].in_block {
                    j += 1;
                }
                for &ks in &self.samples {
                    for tok in &t[i..j] {
                        match &tok.kind {
                            Kind::Sep(Some(text)) => {
                                for &c in text {
                                    if c == b'\n' {
                                        newline = true;
                                    } else {
                                        s.push(c);
                                    }
                                }
                            }
                            Kind::Sep(None) => {}
                            _ => {
                                icol += 1;
                                let smp = with_samples.then(|| &self.names[ks][..]);
                                name(&mut s, icol, smp, tok.key.as_deref());
                            }
                        }
                    }
                    if newline {
                        if !with_samples {
                            break;
                        }
                        return self.header_with(false);
                    }
                }
                i = j;
                continue;
            }
            match &t[i].kind {
                Kind::Sep(Some(text)) => s.extend_from_slice(text),
                Kind::Sep(None) => {}
                _ => {
                    icol += 1;
                    name(&mut s, icol, None, t[i].key.as_deref());
                }
            }
            i += 1;
        }
        if newline {
            s.push(b'\n');
        }
        s
    }

    /// Appends `rec` as the format prints it. On an error nothing of the
    /// record is appended. An INFO tag the header does not define is an
    /// error (unless `-u`); a FORMAT tag the header does not define prints
    /// the record's value, as htslib defines it on the fly (bcftools fails
    /// at the first record if no record up to the next position has the
    /// tag: [`query_file`] checks that, this does not).
    pub fn write(&self, rec: &RecordView<'_>, st: &mut QueryState, out: &mut Vec<u8>) -> Result<()> {
        let start = out.len();
        let r = self.record(rec, st, out);
        if r.is_err() {
            out.truncate(start);
        }
        r
    }
}

/// The names in a sample list, as `hts_readlist` reads them: split at
/// commas (empty names kept), or the lines of a file (plain or gzip; empty
/// lines passed over, a `\r` before the newline dropped).
fn read_list(s: &str, is_file: bool) -> Result<Vec<Vec<u8>>> {
    if !is_file {
        return Ok(s.as_bytes().split(|&c| c == b',').map(|x| x.to_vec()).collect());
    }
    let (mut src, _) = mmft::io::input::open(Path::new(s), 1)
        .map_err(|e| crate::text::open_error(e, Path::new(s), format!("cannot open the sample file {s}")))?;
    let mut text = Vec::new();
    src.read_to_end(&mut text).with_context(|| format!("cannot read the sample file {s}"))?;
    let mut v = Vec::new();
    for line in text.split(|&c| c == b'\n') {
        let line = line.strip_suffix(b"\r").unwrap_or(line);
        if !line.is_empty() {
            v.push(line.to_vec());
        }
    }
    // the split leaves an empty piece after a final newline: passed over above
    Ok(v)
}

/// Where a sample-list entry's name ends: at the first white space not
/// escaped by a backslash (`smpl_ilist_init`).
fn first_word(e: &[u8]) -> &[u8] {
    for (i, &c) in e.iter().enumerate() {
        if matches!(c, b' ' | b'\t' | b'\n' | b'\x0b' | b'\x0c' | b'\r') {
            let bs = e[..i].iter().rev().take_while(|&&b| b == b'\\').count();
            if bs % 2 == 0 {
                return &e[..i];
            }
        }
    }
    e
}

/// The samples `-s`/`-S` picks, as bcftools query 1.25 does: the samples
/// printed (in the list's order, repeats kept; in the header's order for
/// `^` lists), the samples kept (in the header's order), and whether `^`
/// left out every sample while naming some.
fn select_samples(h: &Header, list: Option<&SampleList>, force: bool) -> Result<(Vec<usize>, Vec<usize>, bool)> {
    let n = h.n_samples();
    let all: Vec<usize> = (0..n).collect();
    let Some(sl) = list else { return Ok((all.clone(), all, false)) };
    if sl.list == "-" {
        return Ok((all.clone(), all, false));
    }
    let (neg, body) = match sl.list.strip_prefix('^') {
        Some(b) => (true, b),
        None => (false, sl.list.as_str()),
    };
    let entries = read_list(body, sl.is_file)?;
    let index = |name: &[u8]| h.samples().iter().position(|s| s.as_bytes() == name);
    // bcf_hdr_set_samples: the whole entry is the name
    let mut keep = vec![neg; n];
    for (i, e) in entries.iter().enumerate() {
        match index(e) {
            Some(j) => keep[j] = !neg,
            None if !force => bail!(
                "sample #{} ({}) is not in the header; give --force-samples to go on without it",
                i + 1,
                String::from_utf8_lossy(e)
            ),
            None => {}
        }
    }
    let kept: Vec<usize> = (0..n).filter(|&j| keep[j]).collect();
    if kept.is_empty() || neg {
        // with none kept, htslib leaves the header's names in place, and
        // smpl_ilist_init finds the entries there
        let neg_none = neg && kept.is_empty() && entries.iter().any(|e| index(first_word(e)).is_some());
        return Ok((kept.clone(), kept, neg_none));
    }
    // smpl_ilist_init: the list's order, by each entry's first word
    let mut printed = Vec::new();
    for e in &entries {
        if let Some(j) = index(first_word(e)).filter(|&j| keep[j]) {
            printed.push(j);
        }
    }
    Ok((printed, kept, false))
}

/// The header's samples, as `bcftools query -l` lists them: those of the
/// sample list if one is given (in the header's order; `^` leaves them
/// out). A name the header lacks is an error unless `force`.
pub fn list_samples(h: &Header, list: Option<&SampleList>, force: bool) -> Result<Vec<String>> {
    let Some(sl) = list else { return Ok(h.samples().to_vec()) };
    let (neg, body) = match sl.list.strip_prefix('^') {
        Some(b) => (true, b),
        None => (false, sl.list.as_str()),
    };
    let entries = read_list(body, sl.is_file)?;
    for (i, e) in entries.iter().enumerate() {
        if !force && !h.samples().iter().any(|s| s.as_bytes() == &e[..]) {
            bail!(
                "sample #{} ({}) is not in the header; give --force-samples to go on without it",
                i + 1,
                String::from_utf8_lossy(e)
            );
        }
    }
    let listed = |s: &String| entries.iter().any(|e| e == s.as_bytes());
    Ok(h.samples().iter().filter(|s| listed(s) != neg).cloned().collect())
}

/// What [`query_file`] did.
#[derive(Clone, Debug, Default)]
pub struct QuerySummary {
    pub records: u64,
    /// what htslib would warn about (regions on sequences the index lacks,
    /// ...), for the caller to pass on
    pub warnings: Vec<String>,
}

/// The first records' facts for bcftools' check of FORMAT tags the header
/// does not define: htslib defines one when it reads a record that has
/// it, and bcftools has read every record at the first record's position
/// and one more when it prints the first.
struct FirstRecords {
    pos: Option<(Vec<u8>, u64)>,
    seen: Vec<bool>,
    done: bool,
}

fn open_out(output: &Path) -> Result<Box<dyn Write>> {
    Ok(if output.as_os_str() == "-" {
        Box::new(std::io::BufWriter::with_capacity(1 << 17, std::io::stdout().lock()))
    } else {
        Box::new(std::io::BufWriter::with_capacity(
            1 << 17,
            std::fs::File::create(output).with_context(|| format!("cannot write {}", output.display()))?,
        ))
    })
}

/// Prints each record of `input` as `opts.format` says, to `output` (`-`:
/// stdout), as `bcftools query` does. Output is the same on any number of
/// threads.
pub fn query_file(input: &Path, output: &Path, opts: &QueryOpts) -> Result<QuerySummary> {
    query_files(&[input.to_path_buf()], output, opts)
}

/// [`query_file`] on several files read together, as `bcftools query A B
/// ...` reads them: each BGZF with an index, read a sequence (or region) at
/// a time, with the records at each position paired across the files by
/// their alleles; the records of the first file are printed, in that
/// order. One file is [`query_file`].
pub fn query_files(inputs: &[PathBuf], output: &Path, opts: &QueryOpts) -> Result<QuerySummary> {
    let mut p = prepare(inputs, opts)?;
    let mut out = open_out(output)?;
    let mut sum = QuerySummary { warnings: std::mem::take(&mut p.warnings), ..QuerySummary::default() };
    if opts.header > 0 {
        out.write_all(&p.q.header_line())?;
    }
    let r = run(&mut p, opts.threads.max(1), &mut out, &mut sum);
    let flushed = out.flush();
    r?;
    flushed?;
    Ok(sum)
}

/// `bcftools query -v LIST [FILE...]`: each file named in `list` (one a
/// line; plain or BGZF) queried in turn, with `extra` read alongside it
/// as [`query_files`] reads several files. The header line (`-H`) comes
/// once; every file must have the first one's samples (after `-s`). As in
/// bcftools 1.25, `--regions-overlap` and `--targets-overlap` are not
/// used here (the defaults, record and pos, are).
pub fn query_list(list: &Path, extra: &[PathBuf], output: &Path, opts: &QueryOpts) -> Result<QuerySummary> {
    let names = read_vcf_list(list)?;
    if names.is_empty() {
        bail!("no files in {}", list.display());
    }
    let mut opts = opts.clone();
    if let Some(r) = &mut opts.regions {
        r.set_overlap(crate::region::Overlap::default());
    }
    if let Some(t) = &mut opts.targets {
        t.overlap = crate::view::Overlap::Pos;
    }
    let mut out = open_out(output)?;
    let mut sum = QuerySummary::default();
    let mut first: Option<Vec<Vec<u8>>> = None;
    let mut res = Ok(());
    for (i, name) in names.iter().enumerate() {
        let mut paths = vec![PathBuf::from(String::from_utf8_lossy(name).into_owned())];
        paths.extend_from_slice(extra);
        let mut p = match prepare(&paths, &opts) {
            Ok(p) => p,
            Err(e) => {
                res = Err(e);
                break;
            }
        };
        sum.warnings.append(&mut p.warnings);
        let kept: Vec<Vec<u8>> = p.q.kept.iter().map(|&k| p.q.names[k].clone()).collect();
        match &first {
            None => {
                if opts.header > 0 {
                    out.write_all(&p.q.header_line())?;
                }
                first = Some(kept);
            }
            Some(f) if *f != kept => {
                res = Err(anyhow::anyhow!(
                    "different samples in {} and {}",
                    String::from_utf8_lossy(&names[i - 1]),
                    String::from_utf8_lossy(name)
                ));
                break;
            }
            Some(_) => {}
        }
        if let Err(e) = run(&mut p, opts.threads.max(1), &mut out, &mut sum) {
            res = Err(e);
            break;
        }
    }
    let flushed = out.flush();
    res?;
    flushed?;
    Ok(sum)
}

/// The lines of a `-v` file, as `hts_readlist` reads them: plain or BGZF,
/// empty lines passed over, nothing else trimmed.
fn read_vcf_list(list: &Path) -> Result<Vec<Vec<u8>>> {
    let fail = || format!("failed to read {}", list.display());
    let (mut src, _) = crate::text::open_sniffed(list, 1).with_context(fail)?;
    let mut text = Vec::new();
    src.read_to_end(&mut text).with_context(fail)?;
    Ok(text.split(|&c| c == b'\n').filter(|l| !l.is_empty()).map(|l| l.to_vec()).collect())
}

/// A query ready to run: the records to print (of the first file), the
/// compiled format, and the targets still to apply.
struct Prepared {
    r: Reader,
    q: Query,
    targets: Option<crate::view::Targets>,
    warnings: Vec<String>,
}

/// Opens `paths` for [`run`]: one file read as it is (through its index
/// for `-r`/`-R`), or several read together by htslib's synced reader
/// (which applies the targets itself).
fn prepare(paths: &[PathBuf], opts: &QueryOpts) -> Result<Prepared> {
    let threads = opts.threads.max(1);
    let ro = ReaderOpts { threads, chunk: opts.chunk };
    if paths.len() == 1 {
        let mut r = Reader::open(&paths[0], &ro)?;
        let q = Query::new(r.header(), opts)?;
        let mut warnings = Vec::new();
        if let Some(reg) = &opts.regions {
            let mut reg = reg.clone();
            reg.set_unpack(q.unpack());
            r.query_regions(&reg)?;
            warnings.extend(r.query_warnings().iter().cloned());
        }
        return Ok(Prepared { r, q, targets: opts.targets.clone(), warnings });
    }
    let mut files = Vec::with_capacity(paths.len());
    for p in paths {
        files.push(crate::region::IndexedFile::open(p)?);
    }
    // the format is compiled against the first file's header
    let head = files[0].header_bytes().to_vec();
    let h = Reader::from_reader(std::io::Cursor::new(head.clone()), &ro)?;
    let q = Query::new(h.header(), opts)?;
    // htslib subsets the samples of every file
    if let Some(sl) = opts.samples.as_ref().filter(|s| s.list != "-" && !opts.force_samples) {
        let body = sl.list.strip_prefix('^').unwrap_or(&sl.list);
        let entries = read_list(body, sl.is_file)?;
        for (f, p) in files.iter().zip(paths).skip(1) {
            let names = f.bcf_header().samples();
            if let Some((i, e)) = entries.iter().enumerate().find(|(_, e)| !names.iter().any(|n| n == *e)) {
                bail!(
                    "sample #{} ({}) is not in the header of {}; give --force-samples to go on without it",
                    i + 1,
                    String::from_utf8_lossy(e),
                    p.display()
                );
            }
        }
    }
    let sync = crate::synced::Synced::start(
        files,
        paths,
        crate::synced::SyncOpts {
            regions: opts.regions.clone(),
            targets: opts.targets.clone(),
            unpack: q.unpack(),
            pair: 0,
            threads,
            chunk: opts.chunk,
        },
    )?;
    let warnings = sync.warnings();
    let r = Reader::from_reader(FirstFileRows { sync, buf: head, at: 0 }, &ro)?;
    Ok(Prepared { r, q, targets: None, warnings })
}

/// The first file's records, in the order the synced reader gives them,
/// as the file's bytes (its header first), for a [`Reader`].
struct FirstFileRows {
    sync: crate::synced::Synced,
    buf: Vec<u8>,
    at: usize,
}

impl Read for FirstFileRows {
    fn read(&mut self, out: &mut [u8]) -> std::io::Result<usize> {
        loop {
            if self.at < self.buf.len() {
                let n = out.len().min(self.buf.len() - self.at);
                out[..n].copy_from_slice(&self.buf[self.at..self.at + n]);
                self.at += n;
                return Ok(n);
            }
            self.buf.clear();
            self.at = 0;
            let bcf = self.sync.file(0).is_bcf();
            // a batch of records at a time
            while self.buf.len() < 1 << 16 {
                match self.sync.next_row() {
                    Ok(Some(mut row)) => {
                        if let Some(rec) = row[0].take() {
                            self.buf.extend_from_slice(&rec.raw);
                            if !bcf {
                                self.buf.push(b'\n');
                            }
                        }
                    }
                    Ok(None) => break,
                    Err(e) => return Err(std::io::Error::other(format!("{e:#}"))),
                }
            }
            if self.buf.is_empty() {
                return Ok(0);
            }
        }
    }
}

/// Prints the records of `p` (the header line aside): the first records
/// one by one, for bcftools' check of FORMAT tags the header lacks, then
/// the rest on `threads` threads in order.
fn run(p: &mut Prepared, threads: usize, out: &mut Box<dyn Write>, sum: &mut QuerySummary) -> Result<()> {
    let q = &p.q;
    // bcftools sets up the filters for each file of -v
    if let Some(w) = q.fl.as_ref().and_then(|f| f.comma_warning()) {
        mmio::log::warn!("{w}");
    }
    if q.fl.as_ref().is_some_and(|f| f.counts_alleles_unfiltered()) {
        mmio::log::warn!("{}", crate::expr::COUNTS_WARNING);
    }
    // warnings bcftools prints once: each state gives each kind once, and
    // chunks come in file order
    let mut once = std::collections::HashSet::new();
    let mut warn = |ws: Vec<String>| {
        for w in ws {
            if crate::expr::once_kind(&w).is_none_or(|k| once.insert(k)) {
                mmio::log::warn!("{w}");
            }
        }
    };
    let targets = p.targets.as_ref();
    let unpack = q.unpack();
    let r = &mut p.r;
    let mut st = q.state();
    st.fs.in_order = true;
    let mut buf = Vec::new();
    // FORMAT tags the header lacks: decided by the first records
    if !q.undef_fmt.is_empty() && !q.samples.is_empty() && !q.allow_undef {
        let mut first = FirstRecords { pos: None, seen: vec![false; q.undef_fmt.len()], done: false };
        let mut res: Result<()> = Ok(());
        while !first.done {
            let Some(rec) = r.next()? else { break };
            let at = (rec.chrom(), rec.pos());
            for (k, name) in q.undef_fmt.iter().enumerate() {
                first.seen[k] |= rec.format_index(name).is_some();
            }
            if let Some((c, p)) = &first.pos {
                first.done = (&c[..], *p) != at;
            }
            if res.is_ok() {
                let pass = match targets {
                    Some(t) => q.in_targets(&rec, &mut st, t, unpack),
                    None => Ok(true),
                };
                res = match pass {
                    Ok(true) => {
                        if first.pos.is_none() {
                            first.pos = Some((at.0.to_vec(), at.1));
                        }
                        q.write(&rec, &mut st, &mut buf).map(|()| sum.records += 1)
                    }
                    Ok(false) => Ok(()),
                    Err(e) => Err(e),
                };
            }
        }
        if let Some(k) = first.seen.iter().position(|&s| !s)
            && first.pos.is_some()
        {
            out.flush()?;
            bail!(
                "FORMAT/{} is not defined in the header (give -u to print it as '.')",
                String::from_utf8_lossy(&q.undef_fmt[k])
            );
        }
        warn(st.take_warnings());
        out.write_all(&buf)?;
        res?;
    }
    // bcftools works out the samples of some parts of an expression record
    // by record (Filter::needs_order): the records go through one state in
    // order until every part has those it keeps from then on, the same in
    // every state
    let order = q.fl.as_ref().is_some_and(|f| f.needs_order());
    if order && !q.seq {
        let mut buf = Vec::new();
        let mut res: Result<()> = Ok(());
        while !st.fs.settled {
            let Some(rec) = r.next()? else { break };
            let pass = match targets {
                Some(t) => q.in_targets(&rec, &mut st, t, unpack),
                None => Ok(true),
            };
            match pass.and_then(|p| if p { q.write(&rec, &mut st, &mut buf).map(|()| 1) } else { Ok(0) }) {
                Ok(i) => sum.records += i,
                Err(e) => {
                    res = Err(e);
                    break;
                }
            }
        }
        warn(st.take_warnings());
        out.write_all(&buf)?;
        res?;
    }
    // an expression in [...] keeps state from record to record (convert.c's
    // value count): one worker, the one that read the first records; and so
    // does a filter whose samples have not settled
    let seq = q.seq || (order && !st.fs.settled);
    let states: Vec<QueryState> = if seq { vec![st] } else { (0..threads).map(|_| q.state()).collect() };
    let n = &mut sum.records;
    r.par_chunks(
        states,
        |st, recs| {
            let mut buf = Vec::with_capacity(1 << 16);
            let mut k = 0u64;
            loop {
                let e = match recs.next() {
                    Ok(Some(rec)) => {
                        let pass = match targets {
                            Some(t) => q.in_targets(&rec, st, t, unpack),
                            None => Ok(true),
                        };
                        match pass.and_then(|p| if p { q.write(&rec, st, &mut buf).map(|()| 1) } else { Ok(0) }) {
                            Ok(i) => {
                                k += i;
                                continue;
                            }
                            Err(e) => e,
                        }
                    }
                    Ok(None) => return Ok((buf, k, None, st.take_warnings())),
                    Err(e) => e,
                };
                return Ok((buf, k, Some(e), st.take_warnings()));
            }
        },
        |(buf, k, err, ws): (Vec<u8>, u64, Option<anyhow::Error>, Vec<String>)| {
            warn(ws);
            out.write_all(&buf)?;
            *n += k;
            err.map_or(Ok(()), Err)
        },
    )?;
    Ok(())
}

/// Lists the samples of `input` (`mmvt query -l`).
pub fn list_file_samples(input: &Path, list: Option<&SampleList>, force: bool) -> Result<Vec<String>> {
    let r = Reader::open(input, &ReaderOpts::default())?;
    list_samples(r.header(), list, force)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::header::{Number, Type};

    fn hdr() -> Header {
        let mut h = Header::new();
        h.format("GT", Number::Count(1), Type::String, "g").unwrap();
        for s in ["s1", "s2", "s3"] {
            h.sample(s).unwrap();
        }
        h
    }

    fn sl(s: &str) -> Option<SampleList> {
        Some(SampleList { list: s.into(), is_file: false })
    }

    #[test]
    fn samples_are_picked_as_bcftools_picks_them() {
        let h = hdr();
        let p = |s: &str, force| select_samples(&h, sl(s).as_ref(), force).map(|(a, b, _)| (a, b));
        assert_eq!(p("s3,s1", false).unwrap(), (vec![2, 0], vec![0, 2]));
        assert_eq!(p("s2,s2", false).unwrap(), (vec![1, 1], vec![1]));
        assert_eq!(p("^s2", false).unwrap(), (vec![0, 2], vec![0, 2]));
        assert_eq!(p("-", false).unwrap(), (vec![0, 1, 2], vec![0, 1, 2]));
        assert!(p("s1,x", false).is_err());
        assert_eq!(p("s1,x", true).unwrap(), (vec![0], vec![0]));
        assert_eq!(p("^s1,s2,s3", false).unwrap(), (vec![], vec![]));
        assert!(p("", false).is_err());
        assert_eq!(list_samples(&h, sl("^s2").as_ref(), false).unwrap(), ["s1", "s3"]);
        assert_eq!(list_samples(&h, sl("s3,s1").as_ref(), false).unwrap(), ["s1", "s3"]);
        assert!(list_samples(&h, sl("x").as_ref(), false).is_err());
    }

    #[test]
    fn first_words_end_at_unescaped_space() {
        assert_eq!(first_word(b"a b"), b"a");
        assert_eq!(first_word(b"a\\ b c"), b"a\\ b");
        assert_eq!(first_word(b"a\\\\ b"), b"a\\\\");
        assert_eq!(first_word(b"ab"), b"ab");
    }

    #[test]
    fn header_lines_as_convert_header() {
        let h = hdr();
        let q = |f: &str, header: u8| {
            let o = QueryOpts { format: f.into(), header, ..QueryOpts::default() };
            String::from_utf8(Query::new(&h, &o).unwrap().header_line()).unwrap()
        };
        assert_eq!(q("%CHROM\t%POS[\t%GT]\n", 1), "#[1]CHROM\t[2]POS\t[3]s1:GT\t[4]s2:GT\t[5]s3:GT\n");
        assert_eq!(q("%CHROM %INFO", 2), "#CHROM (null)\n");
        assert_eq!(q("[%SAMPLE %GT\n]", 1), "#[1]SAMPLE [2]GT\n");
        assert_eq!(q("%LINE", 1), "");
    }
}
