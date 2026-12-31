//! Subsetting and filtering as `bcftools view` 1.25 does them (`mmvt
//! view`), byte for byte: samples (`-s`, `-S`, `-G`, with INFO/AC and AN
//! brought up to date), allele trimming (`-a`, `-A`), variant types
//! (`-v`, `-V`), allele counts (`-m`, `-M`), AC and AF thresholds (`-c`,
//! `-C`, `-q`, `-Q`), genotypes (`-g`), IDs (`-k`, `-n`), phasing (`-p`,
//! `-P`), private and uncalled sites (`-x`, `-X`, `-u`, `-U`), FILTER
//! (`-f`) and targets (`-t`, `-T`, streamed, no index).
//!
//! [`view_file`] runs it on a file on several threads, records in order;
//! [`ViewOpts`] holds the settings, each named after its bcftools option.
//! The pieces bcftools reads from a string are read here as it reads them:
//! [`SampleSelect::parse`], [`VarTypes::parse`], [`parse_ac`],
//! [`parse_af`], [`GtSelect::parse`], [`Targets::parse`].
//!
//! ```no_run
//! use mmvt::view::{SampleSelect, VarTypes, ViewOpts, view_file};
//! use std::path::Path;
//!
//! let opts = ViewOpts {
//!     samples: Some(SampleSelect::parse("NA12878,NA12891")),
//!     include_types: Some(VarTypes::parse("snps")?),
//!     min_alleles: 2,
//!     max_alleles: 2,
//!     threads: 8,
//!     ..ViewOpts::default()
//! };
//! // = bcftools view -s NA12878,NA12891 -v snps -m2 -M2 -Ob -o out.bcf
//! let summary = view_file(Path::new("calls.vcf.gz"), Path::new("out.bcf"), &opts)?;
//! eprintln!("{} records written", summary.records);
//! # Ok::<(), anyhow::Error>(())
//! ```
//!
//! docs/view.md has what each option does and where mmvt differs.

pub(crate) mod filter;
pub(crate) mod rec;
mod targets;

pub use targets::{Overlap, Targets};
pub(crate) use filter::record_type;
pub(crate) use targets::variant_bounds;

use crate::bcf::{
    BcfHeader, BcfReader, BcfRecord, Encoder, LiveHeader, RawField, Snapshot, Undeclared, bcf_sink, format_record,
    format_sites, raw_at, record_len, records, rewrite_header,
};
use crate::par::Pool;
use crate::region::{IndexedFile, Regions, StreamRead};
use crate::text::{VcfText, lines, open_sniffed};
use crate::writer::{Sink, Summary, index_target, open_output};
use anyhow::{Context, Result, bail};
use filter::{Kept, Plan, Scratch};
use std::collections::{HashMap, HashSet};
use std::io::{BufRead, Read, Write};
use std::path::Path;

/// The samples to keep: `-s LIST`, `-S FILE`; `^` first excludes them.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct SampleSelect {
    /// the names, as given
    pub names: Vec<Vec<u8>>,
    /// keep every sample but these
    pub exclude: bool,
}

impl SampleSelect {
    /// `-s`: names separated by commas (empty names too, as htslib's
    /// `hts_readlist` splits them); a leading `^` excludes them.
    pub fn parse(list: &str) -> SampleSelect {
        let (exclude, rest) = match list.strip_prefix('^') {
            Some(r) => (true, r),
            None => (false, list),
        };
        SampleSelect { names: rest.split(',').map(|s| s.as_bytes().to_vec()).collect(), exclude }
    }

    /// `-S`: one name a line (plain or compressed; `\r` before the newline
    /// dropped, empty lines skipped, each name up to a NUL); a `^` before
    /// the file name excludes them.
    pub fn read_file(arg: &str) -> Result<SampleSelect> {
        let (exclude, path) = match arg.strip_prefix('^') {
            Some(r) => (true, r),
            None => (false, arg),
        };
        // the error names the file
        let (src, _) = open_sniffed(Path::new(path), 1).context("could not read the list")?;
        let mut r = std::io::BufReader::new(src);
        let mut names = Vec::new();
        let mut line = Vec::new();
        loop {
            line.clear();
            if r.read_until(b'\n', &mut line).with_context(|| format!("could not read the list: \"{path}\""))? == 0 {
                break;
            }
            if line.last() == Some(&b'\n') {
                line.pop();
            }
            if line.last() == Some(&b'\r') {
                line.pop();
            }
            if line.is_empty() {
                continue;
            }
            let end = memchr::memchr(0, &line).unwrap_or(line.len());
            names.push(line[..end].to_vec());
        }
        Ok(SampleSelect { names, exclude })
    }
}

/// Variant types for `-v`/`-V` (htslib's VCF_* classes).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct VarTypes {
    /// SNP 1, MNP 2, INDEL 4, OTHER 8, BND 16, OVERLAP 32, or'ed
    pub mask: u32,
    /// `ref`: records with no variant ALT
    pub refs: bool,
}

impl VarTypes {
    /// bcftools' list: snps, mnps, indels (or snp, mnp, indel), other,
    /// bnd, ref, overlap, separated by commas.
    pub fn parse(list: &str) -> Result<VarTypes> {
        let mut t = VarTypes::default();
        for w in list.split(',') {
            match w {
                "snps" | "snp" => t.mask |= filter::VCF_SNP,
                "mnps" | "mnp" => t.mask |= filter::VCF_MNP,
                "indels" | "indel" => t.mask |= filter::VCF_INDEL,
                "other" => t.mask |= filter::VCF_OTHER,
                "bnd" => t.mask |= filter::VCF_BND,
                "ref" => t.refs = true,
                "overlap" => t.mask |= filter::VCF_OVERLAP,
                _ => bail!("{w}: unknown type; accepted types are snps, indels, mnps, ref, bnd, other, overlap"),
            }
        }
        Ok(t)
    }

    /// The type of a record with these alleles (REF first) as htslib
    /// classes it: its ALTs' types or'ed (0: no variant ALT; INDEL comes
    /// with INS 64 or DEL 128).
    pub fn of<'a>(alleles: impl IntoIterator<Item = &'a [u8]>) -> u32 {
        filter::record_type(alleles.into_iter(), &mut Vec::new())
    }

    /// Whether a record of type `t` ([`VarTypes::of`]) is one of these.
    pub fn matches(&self, t: u32) -> bool {
        (self.refs && t == 0) || (self.mask != 0 && self.mask & t != 0)
    }
}

/// Which allele count `-c`/`-C`/`-q`/`-Q` look at.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum AlleleKind {
    /// all ALTs together (`nref`, the default)
    #[default]
    NonRef,
    /// the least common allele (`minor`)
    Minor,
    /// the first ALT (`alt1`)
    Alt1,
    /// the most common allele (`major`)
    Major,
    /// all but the most common allele (`nonmajor`)
    NonMajor,
}

impl AlleleKind {
    fn parse(s: &str) -> Result<AlleleKind> {
        Ok(match s {
            "minor" => AlleleKind::Minor,
            "alt1" => AlleleKind::Alt1,
            "nref" => AlleleKind::NonRef,
            "major" => AlleleKind::Major,
            "nonmajor" => AlleleKind::NonMajor,
            _ => bail!("allele type not recognised; expected one of nref|alt1|minor|major|nonmajor, got \"{s}\""),
        })
    }
}

/// Keep only the records that pass a test, or leave them out.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Keep {
    /// keep only these (`-p`, `-x`, `-u`)
    Only,
    /// leave these out (`-P`, `-X`, `-U`)
    Exclude,
}

/// `-g`: genotypes the samples must (or must not) have.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum GtSelect {
    /// a homozygous (or haploid) genotype in some sample
    Hom,
    /// a heterozygous one in some sample
    Het,
    /// a missing one in some sample
    Missing,
    /// no homozygous genotype
    NoHom,
    /// no heterozygous genotype
    NoHet,
    /// no missing genotype
    NoMissing,
}

impl GtSelect {
    /// hom, het, miss, ^hom, ^het or ^miss, in any case.
    pub fn parse(s: &str) -> Result<GtSelect> {
        Ok(match s.to_ascii_lowercase().as_str() {
            "hom" => GtSelect::Hom,
            "het" => GtSelect::Het,
            "miss" => GtSelect::Missing,
            "^hom" => GtSelect::NoHom,
            "^het" => GtSelect::NoHet,
            "^miss" => GtSelect::NoMissing,
            _ => bail!("the argument to -g not recognised; expected one of hom/het/miss/^hom/^het/^miss, got \"{s}\""),
        })
    }
}

/// C's `strtol` in base 10: leading space, a sign, digits; the value
/// (clamped as glibc clamps it) and the bytes read (0: none).
fn strtol(s: &[u8]) -> (i64, usize) {
    let mut i = 0;
    while i < s.len() && matches!(s[i], b' ' | b'\t' | b'\n' | b'\r' | 0x0b | 0x0c) {
        i += 1;
    }
    let neg = match s.get(i) {
        Some(b'-') => {
            i += 1;
            true
        }
        Some(b'+') => {
            i += 1;
            false
        }
        _ => false,
    };
    let start = i;
    let mut v: i128 = 0;
    while i < s.len() && s[i].is_ascii_digit() {
        v = (v * 10 + (s[i] - b'0') as i128).min(i64::MAX as i128 + 1);
        i += 1;
    }
    if i == start {
        return (0, 0);
    }
    let v = if neg { (-v).max(i64::MIN as i128) } else { v.min(i64::MAX as i128) };
    (v as i64, i)
}

/// `-m`/`-M`: an integer as bcftools reads it (`strtol`, nothing after
/// it; the value kept as a C int).
pub fn parse_alleles(s: &str) -> Result<i32> {
    let (v, n) = strtol(s.as_bytes());
    if n != s.len() || (n == 0 && !s.is_empty()) {
        bail!("could not parse argument: {s}");
    }
    Ok(v as i32)
}

/// `-c`/`-C`: `INT[:nref|alt1|minor|major|nonmajor]`, read as bcftools
/// reads it (-1 means no threshold, as there).
pub fn parse_ac(s: &str) -> Result<(i32, AlleleKind)> {
    let b = s.as_bytes();
    let (v, n) = strtol(b);
    if n == 0 {
        bail!("could not parse {s}");
    }
    Ok((v as i32, threshold_kind(&b[n..])?))
}

/// `-q`/`-Q`: `FLOAT[:nref|alt1|minor|major|nonmajor]`, read as bcftools
/// reads it (-1 means no threshold, as there).
pub fn parse_af(s: &str) -> Result<(f32, AlleleKind)> {
    let b = s.as_bytes();
    let (v, n) = crate::bcf::strnum::strtod(b);
    if n == 0 {
        bail!("could not parse {s}");
    }
    Ok((v as f32, threshold_kind(&b[n..])?))
}

/// What follows the number in `-c` and the like: `:` then the type
/// (scanf's `%8s`), else nref.
fn threshold_kind(rest: &[u8]) -> Result<AlleleKind> {
    let Some(rest) = rest.strip_prefix(b":") else { return Ok(AlleleKind::NonRef) };
    let mut i = 0;
    while i < rest.len() && rest[i].is_ascii_whitespace() {
        i += 1;
    }
    if i == rest.len() {
        return Ok(AlleleKind::NonRef);
    }
    let mut j = i;
    while j < rest.len() && j - i < 8 && !rest[j].is_ascii_whitespace() {
        j += 1;
    }
    AlleleKind::parse(&String::from_utf8_lossy(&rest[i..j]))
}

/// The settings of [`view_file`], named after bcftools view's options.
#[derive(Clone, Debug)]
pub struct ViewOpts {
    /// `-s`/`-S`: the samples to keep
    pub samples: Option<SampleSelect>,
    /// `--force-samples`: warn about unknown sample names, not stop
    pub force_samples: bool,
    /// `-I`/`--no-update`: leave INFO/AC and AN as they are
    pub no_update: bool,
    /// `-a`: remove ALTs no genotype (of the samples kept) has
    pub trim_alt_alleles: bool,
    /// `-A` (count): remove an unseen allele (`<*>`, `<NON_REF>`, `<X>`)
    /// at variant sites, or (twice) at every site
    pub trim_unseen_allele: u8,
    /// `-G`: drop every sample
    pub drop_genotypes: bool,
    /// `-v`: keep only these types
    pub include_types: Option<VarTypes>,
    /// `-V`: leave out these types
    pub exclude_types: Option<VarTypes>,
    /// `-m`: at least this many alleles, REF included (0: no limit)
    pub min_alleles: i32,
    /// `-M`: at most this many alleles (0: no limit)
    pub max_alleles: i32,
    /// `-c`: minimum allele count (-1: none, but AC/AN still written)
    pub min_ac: Option<(i32, AlleleKind)>,
    /// `-C`: maximum allele count
    pub max_ac: Option<(i32, AlleleKind)>,
    /// `-q`: minimum allele frequency
    pub min_af: Option<(f32, AlleleKind)>,
    /// `-Q`: maximum allele frequency
    pub max_af: Option<(f32, AlleleKind)>,
    /// `-k`: only records with an ID
    pub known: bool,
    /// `-n`: only records without one
    pub novel: bool,
    /// `-p`/`-P`: records where every sample is phased
    pub phased: Option<Keep>,
    /// `-x`/`-X`: records whose ALTs only the kept samples have
    pub private: Option<Keep>,
    /// `-u`/`-U`: records with no called genotype
    pub uncalled: Option<Keep>,
    /// `-g`
    pub genotype: Option<GtSelect>,
    /// `-f`: FILTER names, separated by commas (`.` for none)
    pub apply_filters: Option<String>,
    /// `-i`: only records for which this expression is true
    /// ([`crate::expr`])
    pub include_expr: Option<String>,
    /// `-e`: only records for which this expression is false
    pub exclude_expr: Option<String>,
    /// `-t`/`-T`
    pub targets: Option<Targets>,
    /// threads: reading, filtering and compressing
    pub threads: usize,
    /// BGZF output: `None` decides from the output name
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

impl Default for ViewOpts {
    fn default() -> Self {
        let n = crate::NormOpts::default();
        ViewOpts {
            samples: None,
            force_samples: false,
            no_update: false,
            trim_alt_alleles: false,
            trim_unseen_allele: 0,
            drop_genotypes: false,
            include_types: None,
            exclude_types: None,
            min_alleles: 0,
            max_alleles: 0,
            min_ac: None,
            max_ac: None,
            min_af: None,
            max_af: None,
            known: false,
            novel: false,
            phased: None,
            private: None,
            uncalled: None,
            include_expr: None,
            exclude_expr: None,
            genotype: None,
            apply_filters: None,
            targets: None,
            threads: n.threads,
            bgzf: n.bgzf,
            level: n.level,
            bcf: n.bcf,
            provenance: None,
            chunk: n.chunk,
            write_index: None,
        }
    }
}

impl ViewOpts {
    /// Whether every setting is bcftools view's default (nothing to
    /// filter or subset: a plain conversion).
    pub fn is_plain(&self) -> bool {
        self.samples.is_none()
            && !self.trim_alt_alleles
            && self.trim_unseen_allele == 0
            && !self.drop_genotypes
            && self.include_types.is_none()
            && self.exclude_types.is_none()
            && self.min_alleles == 0
            && self.max_alleles == 0
            && self.min_ac.is_none()
            && self.max_ac.is_none()
            && self.min_af.is_none()
            && self.max_af.is_none()
            && !self.known
            && !self.novel
            && self.phased.is_none()
            && self.private.is_none()
            && self.uncalled.is_none()
            && self.genotype.is_none()
            && self.apply_filters.is_none()
            && self.targets.is_none()
            && self.include_expr.is_none()
            && self.exclude_expr.is_none()
    }
}

/// The text of `hdr` (BCF form, with IDX) with the `#CHROM` line cut
/// after INFO (`samples` None) or after FORMAT followed by `samples`, as
/// `bcf_hdr_subset` makes it; without FORMAT lines when `drop_format`.
pub(crate) fn subset_text(hdr: &BcfHeader, samples: Option<&[&[u8]]>, drop_format: bool) -> Vec<u8> {
    let text = hdr.to_text(true);
    let mut out = Vec::with_capacity(text.len());
    if !text.starts_with(b"##fileformat=") {
        // bcf_hdr_init("w") starts with this line
        out.extend_from_slice(b"##fileformat=VCFv4.2\n");
    }
    for line in text.split(|&b| b == b'\n') {
        if line.is_empty() {
            continue;
        }
        if line.starts_with(b"#CHROM") {
            if hdr.samples().is_empty() {
                out.extend_from_slice(line);
            } else {
                let keep = if samples.is_some() { 8 } else { 7 };
                let mut tabs = 0;
                let mut end = line.len();
                for (i, &b) in line.iter().enumerate() {
                    if b == b'\t' {
                        if tabs == keep {
                            end = i;
                            break;
                        }
                        tabs += 1;
                    }
                }
                out.extend_from_slice(&line[..end]);
                for s in samples.unwrap_or_default() {
                    out.push(b'\t');
                    out.extend_from_slice(s);
                }
            }
            out.push(b'\n');
            continue;
        }
        if drop_format && line.starts_with(b"##FORMAT=<") {
            continue;
        }
        out.extend_from_slice(line);
        out.push(b'\n');
    }
    out
}

/// The plan for `opts` on input whose header (as htslib reads it) is
/// `hdr`: samples resolved, AC and AN added, the output header made.
fn plan(mut hdr: BcfHeader, o: &ViewOpts, warnings: &mut Vec<String>) -> Result<Plan> {
    if o.include_types.is_some() && o.exclude_types.is_some() {
        bail!("only supply one of --include-types, --exclude-types options");
    }
    let update_info = !o.no_update;
    let calc_ac = o.trim_alt_alleles
        || o.min_ac.is_some()
        || o.max_ac.is_some()
        || o.min_af.is_some()
        || o.max_af.is_some()
        || o.private.is_some()
        || o.uncalled.is_some()
        || (o.samples.is_some() && update_info);
    if calc_ac && update_info {
        hdr.append(b"##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Allele count in genotypes\">")?;
        hdr.append(b"##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Total number of alleles in called genotypes\">")?;
    }
    let mut sites_only = o.drop_genotypes;
    let mut chosen: Vec<Vec<u8>> = Vec::new();
    if let Some(sel) = &o.samples {
        let hs: HashMap<&[u8], usize> = hdr.samples().iter().enumerate().map(|(i, s)| (s.as_slice(), i)).collect();
        let show = |s: &[u8]| String::from_utf8_lossy(s).into_owned();
        if sel.exclude {
            let mut ex: HashSet<&[u8]> = HashSet::new();
            for s in &sel.names {
                if !hs.contains_key(s.as_slice()) {
                    if o.force_samples {
                        warnings.push(format!(
                            "exclude called for sample that does not exist in header: \"{}\"... skipping",
                            show(s)
                        ));
                    } else {
                        bail!(
                            "exclude called for sample that does not exist in header: \"{}\"; use --force-samples to ignore this error",
                            show(s)
                        );
                    }
                }
                ex.insert(s);
            }
            chosen = hdr.samples().iter().filter(|s| !ex.contains(s.as_slice())).cloned().collect();
        } else {
            for s in &sel.names {
                if !hs.contains_key(s.as_slice()) {
                    if o.force_samples {
                        warnings.push(format!(
                            "subset called for sample that does not exist in header: \"{}\"... skipping",
                            show(s)
                        ));
                        continue;
                    }
                    bail!(
                        "subset called for sample that does not exist in header: \"{}\"; use --force-samples to ignore this error",
                        show(s)
                    );
                }
                chosen.push(s.clone());
            }
        }
        if chosen.is_empty() {
            warnings.push("subsetting has removed all samples".to_string());
            sites_only = true;
        }
    }
    let mut imap = Vec::with_capacity(chosen.len());
    let mut sub = None;
    if !chosen.is_empty() {
        let idx: HashMap<&[u8], usize> = hdr.samples().iter().enumerate().map(|(i, s)| (s.as_slice(), i)).collect();
        let mut seen = HashSet::new();
        for s in &chosen {
            if !seen.insert(s.as_slice()) {
                bail!("duplicate sample name \"{}\"; error occurred while subsetting samples", String::from_utf8_lossy(s));
            }
            imap.push(idx[s.as_slice()]);
        }
        let names: Vec<&[u8]> = chosen.iter().map(|s| s.as_slice()).collect();
        sub = Some(BcfHeader::parse(&subset_text(&hdr, Some(&names), false)).context("subsetting samples")?);
    }
    let null = if sites_only { Some(BcfHeader::parse(&subset_text(&hdr, None, true)).context("dropping samples")?) } else { None };
    let filter_ids = o.apply_filters.as_deref().map(|f| {
        let mut ids = Vec::new();
        for name in f.split(',') {
            if name == "." {
                ids.push(-1);
            } else if let Some(id) = hdr.tag_id(name.as_bytes()) {
                ids.push(id as i32);
            }
        }
        ids
    });
    let filter = match (&o.include_expr, &o.exclude_expr) {
        (Some(_), Some(_)) => bail!("Only one of -i or -e can be given."),
        (Some(e), None) => Some((crate::expr::Filter::new(&hdr, e)?, false)),
        (None, Some(e)) => Some((crate::expr::Filter::new(&hdr, e)?, true)),
        (None, None) => None,
    };
    if let Some(w) = filter.as_ref().and_then(|(f, _)| f.comma_warning()) {
        warnings.push(w.to_string());
    }
    // records these skip are never tested, which bcftools' counts can miss
    let skips = o.min_alleles > 0
        || o.max_alleles > 0
        || o.known
        || o.novel
        || o.include_types.is_some()
        || o.exclude_types.is_some();
    if skips && filter.as_ref().is_some_and(|(f, _)| f.counts_alleles()) {
        warnings.push(crate::expr::COUNTS_WARNING.to_string());
    }
    let mut p = Plan::new(hdr);
    p.filter = filter;
    p.sub = sub;
    p.null = null;
    p.imap = imap;
    p.sites_only = sites_only;
    p.calc_ac = calc_ac;
    p.update_info = update_info;
    p.min_alleles = o.min_alleles;
    p.max_alleles = o.max_alleles;
    p.known = o.known;
    p.novel = o.novel;
    p.include = o.include_types.filter(|t| t.mask != 0 || t.refs);
    p.exclude = o.exclude_types.filter(|t| t.mask != 0 || t.refs);
    p.min_ac = o.min_ac;
    p.max_ac = o.max_ac;
    p.min_af = o.min_af;
    p.max_af = o.max_af;
    p.private = o.private;
    p.uncalled = o.uncalled;
    p.phased = o.phased;
    p.genotype = o.genotype;
    p.trim_alts = o.trim_alt_alleles;
    p.trim_unseen = o.trim_unseen_allele;
    // -f with no name in the header filters nothing, as in htslib
    p.filter_ids = filter_ids.filter(|v| !v.is_empty());
    p.targets = o.targets.clone();
    p.finish();
    Ok(p)
}

enum Input {
    Vcf(VcfText),
    Bcf(Box<BcfReader>),
}

struct Worker {
    enc: Encoder,
    s: Scratch,
    rec: Vec<u8>,
    edited: Vec<u8>,
    /// where a BCF record's fields are ([`BcfRecord::parse_fields`])
    infos: Vec<RawField>,
    fmts: Vec<RawField>,
}

impl Worker {
    fn new() -> Worker {
        Worker {
            enc: Encoder::new(),
            s: Scratch::default(),
            rec: Vec::new(),
            edited: Vec::new(),
            infos: Vec::new(),
            fmts: Vec::new(),
        }
    }
}

/// A VCF line a worker left to the sink, as it uses a name the worker's
/// copy of the header lacked: its output goes at `at` in `Done::out`.
struct Pending {
    at: usize,
    /// its place among the spans (`Done::spans`)
    span_at: usize,
    line: (usize, usize),
}

struct Done {
    /// the input chunk (kept records of BCF to BCF are written from it;
    /// the pending lines are read from it)
    chunk: Vec<u8>,
    out: Vec<u8>,
    /// what to write, in order: (from `out`, else from `chunk`; start, end)
    segs: Vec<(bool, usize, usize)>,
    /// each VCF line's span as htslib indexes it, when indexed
    spans: Vec<(i64, i64)>,
    records: u64,
    written: u64,
    warnings: Vec<String>,
    /// only from VCF, whose records are all in `out` (one segment)
    pending: Vec<Pending>,
}

/// Adds the bytes `s..e` of `out` (`io`) or of the chunk to `segs`,
/// joining them to the last segment where they follow it.
fn push_seg(segs: &mut Vec<(bool, usize, usize)>, io: bool, s: usize, e: usize) {
    if let Some(last) = segs.last_mut()
        && last.0 == io
        && last.2 == s
    {
        last.2 = e;
        return;
    }
    segs.push((io, s, e));
}

/// `rec` without its samples or FORMAT, as [`EditRec`](rec::EditRec)
/// writes it after dropping every sample ([`Kept::Sites`]).
fn sites_bcf(rec: &BcfRecord, out: &mut Vec<u8>) {
    let shared = rec.shared();
    out.extend_from_slice(&(shared.len() as u32 + 24).to_le_bytes());
    out.extend_from_slice(&0u32.to_le_bytes());
    out.extend_from_slice(&rec.rid().to_le_bytes());
    out.extend_from_slice(&(rec.pos() as u32).to_le_bytes());
    out.extend_from_slice(&(rec.rlen() as u32).to_le_bytes());
    out.extend_from_slice(&rec.qual_bits().to_le_bytes());
    out.extend_from_slice(&(rec.n_info() as u16).to_le_bytes());
    out.extend_from_slice(&(rec.n_allele() as u16).to_le_bytes());
    out.extend_from_slice(&0u32.to_le_bytes());
    out.extend_from_slice(shared);
}

/// Subsets and filters `input` (VCF or BCF, sniffed) into `output` (`-`:
/// stdout) as `bcftools view` does with the same options, on
/// `opts.threads` threads; records come out in input order, the same at
/// any thread count.
pub fn view_file(input: &Path, output: &Path, opts: &ViewOpts) -> Result<Summary> {
    let what = if input.as_os_str() == "-" { "stdin".to_string() } else { input.display().to_string() };
    let (src, is_bcf) = open_sniffed(input, opts.threads.max(1))?;
    view_on(&what, src, is_bcf, output, opts)
}

/// As [`view_file`], on the records of an indexed `input` (BGZF VCF with a
/// .tbi or .csi, BCF with a .csi) in `regions`, as `bcftools view -r`/`-R`
/// with the same options: the regions pick the records, then the options
/// subset and filter them.
pub fn view_regions(input: &Path, regions: &Regions, output: &Path, opts: &ViewOpts) -> Result<Summary> {
    let file = IndexedFile::open(input)?;
    for w in file.warnings() {
        mmio::log::warn!("{w}");
    }
    let stream = file.stream(regions, opts.threads.max(1), opts.chunk)?;
    let failed = stream.failure();
    let src: Box<dyn Read + Send> = Box::new(StreamRead::new(file.header_bytes().to_vec(), stream));
    let what = input.display().to_string();
    let mut sum = view_on(&what, src, file.is_bcf(), output, opts)?;
    sum.warnings.splice(0..0, file.warnings().iter().cloned());
    if let Some(msg) = failed.lock().unwrap().take() {
        bail!("{what}: {msg}");
    }
    Ok(sum)
}

fn view_on(what: &str, src: Box<dyn Read + Send>, is_bcf: bool, output: &Path, opts: &ViewOpts) -> Result<Summary> {
    let threads = opts.threads.max(1);
    let what = what.to_string();
    let mut inp = if is_bcf {
        Input::Bcf(Box::new(BcfReader::from_reader(src, opts.chunk).with_context(|| format!("cannot read {what}"))?))
    } else {
        Input::Vcf(VcfText::from_reader(src, opts.chunk).with_context(|| format!("cannot read {what}"))?)
    };
    let in_hdr = match &inp {
        Input::Bcf(r) => r.header().dup()?,
        Input::Vcf(v) => BcfHeader::parse(&v.header()).with_context(|| format!("the header of {what}"))?,
    };
    let nsamples = in_hdr.samples().len();
    let mut warnings = Vec::new();
    let plan = plan(in_hdr, opts, &mut warnings)?;
    for w in &warnings {
        mmio::log::warn!("{w}");
    }
    let prov = opts.provenance.as_deref().map(|p| p.trim_end_matches('\n').as_bytes().to_vec());
    let with_prov = |h: &BcfHeader| -> Result<BcfHeader> {
        let mut h = h.clone();
        if let Some(p) = &prov {
            h.append(p)?;
        }
        Ok(h)
    };
    let index = index_target(output, opts.write_index, opts.bcf, opts.bgzf)?;
    let (w, to_bcf, bgzf, path) = open_output(output, opts.bcf, opts.bgzf)?;
    let out_hdr = plan.out_hdr();
    // a VCF's records are read with the lines htslib assumes for names its
    // header lacks (`LiveHeader`), numbered in file order: workers read
    // against the header as it was when their chunk started, and leave a
    // record using a name it lacks to the sink
    let mut live = (!is_bcf).then(|| LiveHeader::new(plan.hdr.clone()));
    let snap = (!is_bcf).then(|| Snapshot::new(&plan.hdr));
    let subsets = plan.subsets();
    // the dictionary of the header bcftools writes records with after
    // subsetting, made before any line was added
    let (n_ctg, n_tag) = (plan.hdr.n_contigs(), plan.hdr.n_tags());
    let bcf_level = if bgzf { opts.level } else { 0 };
    // BCF from VCF: a regular file gets its header written again at the end
    // if the records written use lines htslib assumes; stdout holds the
    // first records back, so that the header can take the lines they use
    let rewritable = path.as_deref().is_some_and(|p| std::fs::metadata(p).is_ok_and(|m| m.is_file()));
    let hold = to_bcf && live.is_some() && !rewritable;
    let mut w = Some(w);
    let mut header_len = 0u64;
    let mut out: Option<Sink> = if hold {
        None
    } else if to_bcf {
        let h = with_prov(out_hdr)?;
        let (mut s, n) = bcf_sink(w.take().expect("not yet used"), &h, threads, bcf_level)?;
        s.index(index.as_ref(), Some(&h))?;
        header_len = n;
        Some(s)
    } else {
        let mut s = Sink::new(w.take().expect("not yet used"), bgzf, threads, opts.level);
        s.index(index.as_ref(), None)?;
        s.write_all(&out_hdr.meta_text(false))?;
        if let Some(p) = &prov {
            s.write_all(p)?;
            s.write_all(b"\n")?;
        }
        s.write_all(&out_hdr.columns_text())?;
        Some(s)
    };
    let workers: Vec<Worker> = (0..threads).map(|_| Worker::new()).collect();
    let plan = &plan;
    let gt_phasing = BcfRecord::phasing_gt(&plan.hdr);
    let mut written = 0u64;
    let mut once = HashSet::new();
    let mut read = 0u64;
    let mut all_warnings = warnings;
    let mut undeclared: Vec<(Undeclared, String)> = Vec::new();
    let unit = if is_bcf { "records" } else { "lines" };
    let progress = mmio::log::progress("filtering", None, mmio::log::Unit::Count(unit));
    // VCF indexed: each line's span from its record (whose rlen bcftools
    // keeps when it drops samples, as the text may not say)
    let spans = out.as_ref().is_some_and(Sink::indexes_vcf);
    // whether a record read with `h` can name a line the header subset
    // records are written with lacks (none was added since)
    let grown = |h: &BcfHeader| h.n_contigs() > n_ctg || h.n_tags() > n_tag;
    // writes one kept record (read with header `h`): `rec` as it came (from
    // the chunk at `at`, for BCF to BCF), or the scratch's edit; and its
    // span, if `spans`
    #[allow(clippy::too_many_arguments)]
    let emit = |w: &mut Worker,
                h: &BcfHeader,
                rec: &BcfRecord,
                at: Option<(usize, usize)>,
                kept: Kept,
                out: &mut Vec<u8>,
                segs: &mut Vec<(bool, usize, usize)>,
                sp: &mut Vec<(i64, i64)>|
     -> Result<bool> {
        // after subsetting bcftools writes with the header it made at the
        // start, else with the one it reads with
        let ho = if subsets { out_hdr } else { h };
        let start = out.len();
        match kept {
            Kept::Drop => return Ok(false),
            Kept::Same if to_bcf => match at {
                Some((s, e)) => {
                    push_seg(segs, false, s, e);
                    return Ok(true);
                }
                None => out.extend_from_slice(rec.raw()),
            },
            Kept::Same => {
                format_record(rec, ho, out)?;
                if spans {
                    sp.push((rec.pos(), rec.pos() + rec.rlen()));
                }
            }
            Kept::Sites if to_bcf => sites_bcf(rec, out),
            Kept::Sites => {
                if subsets && !is_bcf && grown(h) {
                    w.edited.clear();
                    sites_bcf(rec, &mut w.edited);
                    not_in_subset_header(&w.edited, h, n_ctg, n_tag)?;
                }
                format_sites(rec, ho, out)?;
                if spans {
                    sp.push((rec.pos(), rec.pos() + rec.rlen()));
                }
            }
            Kept::Edited if to_bcf => w.s.er.write(out),
            Kept::Edited => {
                w.edited.clear();
                w.s.er.write(&mut w.edited);
                if subsets && !is_bcf && grown(h) {
                    not_in_subset_header(&w.edited, h, n_ctg, n_tag)?;
                }
                let r = BcfRecord::parse_made(&w.edited, ho)?;
                format_record(&r, ho, out)?;
                if spans {
                    sp.push((r.pos(), r.pos() + r.rlen()));
                }
            }
        }
        if !to_bcf {
            out.push(b'\n');
        }
        push_seg(segs, true, start, out.len());
        Ok(true)
    };
    let mut sw = Worker::new();
    let mut held: Vec<u8> = Vec::new();
    let mut held_chunks = 0usize;
    // input chunks and output buffers, used again once written
    let (chunks, outs) = (Pool::default(), Pool::default());
    crate::par::ordered_map(
        workers,
        || match &mut inp {
            Input::Vcf(v) => Ok(v.next_chunk_in(chunks.get())?),
            Input::Bcf(r) => r.next_chunk_in(chunks.get()),
        },
        |w: &mut Worker, mut chunk: Vec<u8>| -> Result<Done> {
            let mut out = outs.get_empty();
            let mut segs = Vec::new();
            let mut sp = Vec::new();
            let (mut n, mut kept_n) = (0u64, 0u64);
            let mut pending = Vec::new();
            let Some(snap) = &snap else {
                let hdr = &plan.hdr;
                let ids = plan.ids(hdr);
                let mut at = 0;
                // the chunk holds whole records ([`BcfReader::next_chunk_in`])
                while let Some(len) = record_len(&chunk[at..]) {
                    let len = len as usize;
                    if at + len > chunk.len() {
                        break;
                    }
                    n += 1;
                    let raw = &mut chunk[at..at + len];
                    let span = (at, at + len);
                    at += len;
                    // checked, and changed in place as htslib changes a record it reads
                    let rec = BcfRecord::parse_fields(raw, hdr, gt_phasing, &mut w.infos, &mut w.fmts)?;
                    if rec.n_sample() != nsamples {
                        bail!("bad BCF record at {}: it has {} samples, the header {nsamples}", at_bcf(&rec, hdr), rec.n_sample());
                    }
                    let kept = plan.keep(hdr, &ids, &rec, &mut w.s).with_context(|| at_bcf(&rec, hdr))?;
                    if emit(w, hdr, &rec, Some(span), kept, &mut out, &mut segs, &mut sp)? {
                        kept_n += 1;
                    }
                }
                let warnings = std::mem::take(&mut w.s.warnings);
                return Ok(Done { chunk, out, segs, spans: sp, records: n, written: kept_n, warnings, pending });
            };
            // the header as the sink had it when this chunk started: every
            // number in it is final
            let hdr = snap.get();
            let ids = plan.ids(&hdr);
            let base = chunk.as_ptr() as usize;
            let mut rec_buf = std::mem::take(&mut w.rec);
            for line in lines(&chunk) {
                n += 1;
                rec_buf.clear();
                match w.enc.encode(&hdr, line, &mut rec_buf) {
                    Ok(()) => {}
                    Err(e) if e.is::<Undeclared>() => {
                        let s = line.as_ptr() as usize - base;
                        pending.push(Pending { at: out.len(), span_at: sp.len(), line: (s, s + line.len()) });
                        continue;
                    }
                    Err(e) => return Err(e.context(at(line))),
                }
                let rec = BcfRecord::parse_made(&rec_buf, &hdr).with_context(|| at(line))?;
                let kept = plan.keep(&hdr, &ids, &rec, &mut w.s).with_context(|| at(line))?;
                if emit(w, &hdr, &rec, None, kept, &mut out, &mut segs, &mut sp)? {
                    kept_n += 1;
                }
            }
            w.rec = rec_buf;
            let warnings = std::mem::take(&mut w.s.warnings);
            Ok(Done { chunk, out, segs, spans: sp, records: n, written: kept_n, warnings, pending })
        },
        |mut d: Done| {
            written += d.written;
            read += d.records;
            for w in std::mem::take(&mut d.warnings) {
                if crate::expr::once_kind(&w).is_some_and(|k| !once.insert(k)) {
                    continue;
                }
                mmio::log::warn!("{w}");
                all_warnings.push(w);
            }
            progress.add(d.records);
            if !d.pending.is_empty() {
                // the worker's output (all in `out`) with the pending lines
                // put in their places
                let live = live.as_mut().expect("pending only for VCF in");
                let worker_out = std::mem::replace(&mut d.out, outs.get_empty());
                let worker_sp = std::mem::take(&mut d.spans);
                let (bytes, sp) = (&mut d.out, &mut d.spans);
                let (mut prev, mut prev_sp) = (0, 0);
                let mut rec_buf = std::mem::take(&mut sw.rec);
                let mut no_segs = Vec::new();
                for p in &d.pending {
                    bytes.extend_from_slice(&worker_out[prev..p.at]);
                    prev = p.at;
                    sp.extend_from_slice(&worker_sp[prev_sp..p.span_at]);
                    prev_sp = p.span_at;
                    let line = &d.chunk[p.line.0..p.line.1];
                    let before = live.added().len();
                    rec_buf.clear();
                    let r = live.encode(&mut sw.enc, line, &mut rec_buf);
                    for u in &live.added()[before..] {
                        undeclared.push((u.clone(), at(line)));
                    }
                    r.with_context(|| at(line))?;
                    let introduced = live.added().len() > before;
                    if introduced && let Some(s) = &snap {
                        s.set(live.header());
                    }
                    let h = live.header();
                    let rec = BcfRecord::parse(&rec_buf, h).with_context(|| at(line))?;
                    // vcfview stops at a record htslib added a line for once
                    // the synced reader keeps it, when it subsets samples
                    if introduced && subsets && plan.reader_keeps(h, &rec) {
                        bail!(
                            "{}: {}; bcftools view stops here too when it subsets samples (-s, -S, -G): \
                             \"Undefined tags in the header, cannot proceed in the sample subset mode\"",
                            at(line),
                            live.added()[before]
                        );
                    }
                    let ids = plan.ids(h);
                    let kept = plan.keep(h, &ids, &rec, &mut sw.s).with_context(|| at(line))?;
                    if emit(&mut sw, h, &rec, None, kept, bytes, &mut no_segs, sp)? {
                        written += 1;
                    }
                    for w in sw.s.warnings.drain(..) {
                        if crate::expr::once_kind(&w).is_some_and(|k| !once.insert(k)) {
                            continue;
                        }
                        mmio::log::warn!("{w}");
                        all_warnings.push(w);
                    }
                }
                sw.rec = rec_buf;
                bytes.extend_from_slice(&worker_out[prev..]);
                sp.extend_from_slice(&worker_sp[prev_sp..]);
                outs.put(worker_out);
                d.segs.clear();
                d.segs.push((true, 0, d.out.len()));
            }
            let seg = |&(io, s, e): &(bool, usize, usize)| &(if io { &d.out } else { &d.chunk })[s..e];
            // the lines the records written use go into the BCF header
            if to_bcf
                && let Some(live) = &mut live
                && live.has_unused()
            {
                for rec in d.segs.iter().flat_map(|g| records(seg(g))) {
                    if let Err(e) = live.note(rec) {
                        return Err(e.context(raw_at(rec, live.header())));
                    }
                }
            }
            match &mut out {
                Some(o) => {
                    o.spans(&d.spans);
                    for g in &d.segs {
                        o.write_all(seg(g))?;
                    }
                }
                None => {
                    for g in &d.segs {
                        held.extend_from_slice(seg(g));
                    }
                    held_chunks += 1;
                    if held_chunks >= crate::run::HOLD_CHUNKS {
                        let live = live.as_mut().expect("held only for VCF in");
                        let h = with_prov(&live.out_header(out_hdr)?)?;
                        let (mut s, _) = bcf_sink(w.take().expect("not yet used"), &h, threads, bcf_level)?;
                        s.index(index.as_ref(), Some(&h))?;
                        live.freeze();
                        s.write_all(&std::mem::take(&mut held))?;
                        out = Some(s);
                    }
                }
            }
            chunks.put(d.chunk);
            outs.put(d.out);
            Ok(())
        },
    )
    .with_context(|| what.clone())?;
    progress.finish();
    let out = match out {
        Some(o) => o,
        None => {
            // the input ended while the first records were held back
            let live = live.as_ref().expect("held only for VCF in");
            let h = with_prov(&live.out_header(out_hdr)?)?;
            let (mut s, _) = bcf_sink(w.take().expect("not yet used"), &h, threads, bcf_level)?;
            s.index(index.as_ref(), Some(&h))?;
            s.write_all(&held)?;
            s
        }
    };
    let finished = out.finish_index().with_context(|| match &path {
        Some(p) => format!("cannot write {}", p.display()),
        None => "cannot write to stdout".to_string(),
    })?;
    let mut shift = 0i64;
    if let (Some(live), Some(p)) = (&live, &path)
        && to_bcf
        && rewritable
        && live.uses_added()
    {
        let h = with_prov(&live.out_header(out_hdr)?)?;
        let new_len = rewrite_header(p, header_len, &h, bcf_level)
            .with_context(|| format!("cannot write the header of {} again", p.display()))?;
        // the records moved with the header's new length
        shift = new_len as i64 - header_len as i64;
    }
    if let Some(f) = finished {
        f.write(shift)?;
    }
    mmio::log::detail!("{read} records read, {written} written");
    Ok(Summary { records: written, warnings: all_warnings, path, undeclared, ..Summary::default() })
}

/// bcftools writes the records it subset (`-s`, `-S`, `-G`) with a header
/// it made at the start (`hsub`, `hnull`), whose dictionary lacks the
/// lines htslib added since: `vcf_format` refuses a record that names one
/// ("Invalid BCF"), and so does mmvt. `rec` is the record to write, read
/// with `h`; `n_ctg` and `n_tag` the sizes of the dictionaries at the start.
fn not_in_subset_header(rec: &[u8], h: &BcfHeader, n_ctg: usize, n_tag: usize) -> Result<()> {
    let r = BcfRecord::parse(rec, h)?;
    let name = |id: usize| String::from_utf8_lossy(h.tag_name(id).unwrap_or(b"?")).into_owned();
    let late = if usize::try_from(r.rid()).is_ok_and(|x| x >= n_ctg) {
        Some(format!("contig {}", String::from_utf8_lossy(h.contig_name(r.rid() as usize).unwrap_or(b"?"))))
    } else {
        let flt = r.filters();
        (0..flt.len())
            .filter_map(|k| flt.raw_int(k).and_then(|x| usize::try_from(x).ok()))
            .find(|&x| x >= n_tag)
            .map(|x| format!("FILTER {}", name(x)))
            .or_else(|| r.info().find(|f| f.key >= n_tag).map(|f| format!("INFO {}", name(f.key))))
            .or_else(|| {
                (r.n_sample() > 0).then(|| r.format().find(|f| f.key >= n_tag).map(|f| format!("FORMAT {}", name(f.key)))).flatten()
            })
    };
    if let Some(what) = late {
        bail!(
            "{}: {what} is not in the header; htslib read it with the line it assumes, which the header bcftools view \
             writes subset samples with lacks, so it stops here too (\"Invalid BCF\"): add a header line for it",
            raw_at(rec, h)
        );
    }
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn thresholds_are_read_as_sscanf_reads_them() {
        assert_eq!(parse_ac("5").unwrap(), (5, AlleleKind::NonRef));
        assert_eq!(parse_ac("5:minor").unwrap(), (5, AlleleKind::Minor));
        assert_eq!(parse_ac(" 5: alt1").unwrap(), (5, AlleleKind::Alt1));
        assert_eq!(parse_ac("5abc").unwrap(), (5, AlleleKind::NonRef));
        assert_eq!(parse_ac("5:").unwrap(), (5, AlleleKind::NonRef));
        assert_eq!(parse_ac("5 :minor").unwrap(), (5, AlleleKind::NonRef));
        assert_eq!(parse_ac("-1").unwrap(), (-1, AlleleKind::NonRef));
        assert!(parse_ac("5:minorxyz").is_err());
        assert!(parse_ac("x").is_err());
        assert_eq!(parse_ac("5:nonmajor").unwrap(), (5, AlleleKind::NonMajor));
        assert_eq!(parse_af("0.25:major").unwrap(), (0.25, AlleleKind::Major));
        assert_eq!(parse_af("1e-1").unwrap(), (0.1, AlleleKind::NonRef));
        assert!(parse_af("abc").is_err());
    }

    #[test]
    fn allele_limits_are_read_as_strtol_reads_them() {
        assert_eq!(parse_alleles("2").unwrap(), 2);
        assert_eq!(parse_alleles(" -3").unwrap(), -3);
        assert!(parse_alleles("2x").is_err());
        assert!(parse_alleles("").is_ok());
        assert_eq!(parse_alleles("").unwrap(), 0);
    }

    #[test]
    fn sample_lists_split_as_hts_readlist() {
        let s = SampleSelect::parse("^A,,B");
        assert!(s.exclude);
        assert_eq!(s.names, vec![b"A".to_vec(), vec![], b"B".to_vec()]);
        assert_eq!(SampleSelect::parse("").names, vec![Vec::<u8>::new()]);
    }

    #[test]
    fn types_parse_as_bcftools() {
        assert_eq!(VarTypes::parse("snps,indel,ref").unwrap(), VarTypes { mask: 5, refs: true });
        assert!(VarTypes::parse("SNPs").is_err());
        assert!(VarTypes::parse("snps,").is_err());
        assert!(GtSelect::parse("^HET").is_ok());
        assert!(GtSelect::parse("x").is_err());
    }
}
