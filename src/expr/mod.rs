//! bcftools' filter expressions: what `-i/--include` and `-e/--exclude`
//! take, as bcftools 1.25's `filter.c` reads and evaluates them.
//!
//! A [`Filter`] is compiled once against the header that records are
//! numbered by, then tested on each record with a [`FilterState`] (one per
//! thread). The test says whether the record passes, and when the
//! expression reads FORMAT fields, which samples do
//! ([`Filter::samples`]): `-i 'FMT/DP>10'` passes a record if any sample's
//! depth is over 10, and the samples whose depth is.
//!
//! ```
//! use mmvt::bcf::{BcfHeader, BcfRecord, Encoder};
//! use mmvt::expr::Filter;
//!
//! let text = [
//!     "##fileformat=VCFv4.2",
//!     "##contig=<ID=1>",
//!     "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"d\">",
//!     "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
//! ];
//! let hdr = BcfHeader::parse(text.join("\n").as_bytes())?;
//! let flt = Filter::new(&hdr, "DP>10 && TYPE='snp'")?;
//! let mut st = flt.state();
//! let mut enc = Encoder::new();
//! let mut raw = Vec::new();
//! enc.encode(&hdr, b"1\t5\t.\tA\tG\t30\t.\tDP=12", &mut raw)?;
//! let rec = BcfRecord::parse(&raw, &hdr)?;
//! assert!(flt.test(&rec, &hdr, &mut st)?);
//! # Ok::<(), anyhow::Error>(())
//! ```
//!
//! What is supported, and the few places where mmvt stops with an error
//! instead of doing what bcftools does (mostly where bcftools reads
//! undefined memory or crashes), is in `docs/expressions.md`.

mod bre;
mod cnum;
mod eval;
mod parse;

use crate::bcf::{BcfHeader, BcfRecord};
use anyhow::Result;

/// The warning bcftools prints when an expression compares a string that
/// holds a comma.
pub const COMMA_WARNING: &str = "Warning: comma is interpreted as a separator and OR logic is used in string comparisons.\n         (Search the manual for \"Comma in strings\" to learn more.)";

/// mmvt's warning when a filter that counts alleles
/// ([`Filter::counts_alleles`]) does not see every record: `view` with
/// `-m`, `-M`, `-k`, `-n`, `-v` or `-V`, and `query`'s `%N_PASS()` and
/// functions with `-i`/`-e`. bcftools 1.25 can then use an earlier
/// record's counts (BCF-58); mmvt does not copy that.
pub const COUNTS_WARNING: &str = "bcftools 1.25 can give a filter that does not see every record the AC, AN, AF, \
     MAC or MAF of an earlier record; mmvt counts each record's own (see docs/expressions.md)";

/// A compiled expression.
#[derive(Debug)]
pub struct Filter {
    toks: Vec<parse::Tok>,
    text: String,
    fmt: bool,
    unpack: u8,
    names: Vec<Vec<u8>>,
    comma_warning: bool,
    counts: bool,
    order: bool,
}

/// A thread's working state for [`Filter::test`], and the result of the
/// last test.
#[derive(Debug)]
pub struct FilterState {
    st: eval::State,
    top: usize,
    pass: bool,
}

impl Filter {
    /// Compiles `expr` against `hdr` (`filter_init`): its tags must be
    /// declared there, and FORMAT fields are read for its samples.
    ///
    /// # Errors
    ///
    /// bcftools' message for an expression it cannot read (a syntax error,
    /// an undeclared tag, a bad subscript, ...), or one naming what mmvt
    /// does not support.
    pub fn new(hdr: &BcfHeader, expr: &str) -> Result<Filter> {
        let p = parse::parse(hdr, expr.as_bytes())?;
        Ok(Filter {
            toks: p.toks,
            text: expr.to_string(),
            fmt: p.fmt,
            unpack: p.unpack,
            names: hdr.samples().to_vec(),
            comma_warning: p.comma_warning,
            counts: p.counts,
            order: p.order,
        })
    }

    /// The expression as given.
    pub fn expression(&self) -> &str {
        &self.text
    }

    /// Whether the expression reads FORMAT fields, so that a test also
    /// says which samples pass.
    pub fn reads_format(&self) -> bool {
        self.fmt
    }

    /// What of a record the expression reads, as htslib's `bcf_unpack`
    /// flags (filter.c's `filter_max_unpack`): 1 (`BCF_UN_STR`: ID, REF,
    /// ALT) always, with 2 (FILTER), 4 (INFO) and 8 (FORMAT) when it reads
    /// those. bcftools reads that much of each record.
    pub fn max_unpack(&self) -> u8 {
        self.unpack
    }

    /// Whether the expression reads AC, AN, AF, MAC or MAF as bcftools
    /// counts them (from the genotypes, or from INFO/AC and INFO/AN), not
    /// an INFO tag of that name. bcftools 1.25 keeps those counts by the
    /// record's address in memory, so a filter that does not see every
    /// record can be given an earlier record's (BCF-58); mmvt counts each
    /// record's own.
    pub fn counts_alleles(&self) -> bool {
        self.counts
    }

    /// [`COMMA_WARNING`] if it applies to this expression (bcftools prints
    /// it when the expression is compiled).
    pub fn comma_warning(&self) -> Option<&'static str> {
        self.comma_warning.then_some(COMMA_WARNING)
    }

    /// A fresh state for [`Filter::test`].
    pub fn state(&self) -> FilterState {
        let fns = if self.fmt { self.names.len() } else { 0 };
        FilterState { st: eval::State::new(&self.toks, fns), top: 0, pass: false }
    }

    /// Whether the samples bcftools works out for some part of the
    /// expression depend on the records tested before: an arithmetic
    /// operation on FORMAT values takes them only at the first record
    /// where both operands have values, and until then is one value for
    /// the site (filter.c's VECTOR_ARITHMETICS); a comparison of two
    /// per-sample values that read different samples leaves samples out
    /// only from such a record. [`Filter::state`] tests every record as if
    /// that had happened before it; [`Filter::state_in_order`] gives
    /// bcftools' results to a caller that tests every record in order with
    /// one state.
    pub fn needs_order(&self) -> bool {
        self.order
    }

    /// A state that follows bcftools from the first record tested, for a
    /// caller that tests every record in order with it (see
    /// [`Filter::needs_order`]); the same as [`Filter::state`] for an
    /// expression that does not need that.
    pub fn state_in_order(&self) -> FilterState {
        if !self.order {
            return self.state();
        }
        let fns = if self.fmt { self.names.len() } else { 0 };
        FilterState { st: eval::State::in_order(&self.toks, fns), top: 0, pass: false }
    }

    /// Whether `st` has come to the samples [`Filter::state`] starts
    /// with, and so gives the same results as such a state from here on
    /// (the samples bcftools works out only change towards those).
    pub fn settled(&self, st: &FilterState) -> bool {
        let d = &st.st.dyn_toks;
        d.is_empty() || d.iter().zip(&self.toks).all(|(a, b)| a.nsamples == b.nsamples && a.usmpl == b.usmpl)
    }

    fn prog(&self) -> eval::Prog<'_> {
        eval::Prog {
            toks: &self.toks,
            text: &self.text,
            fmt: self.fmt,
            names: &self.names,
        }
    }

    /// Whether `rec` passes (`filter_test`). `hdr` is the header the
    /// record is numbered by: the one the filter was compiled with, or
    /// that header with tags added since.
    ///
    /// # Errors
    ///
    /// bcftools' error where it stops at this record (for example a FORMAT
    /// tag read from a line without samples, or vectors of different
    /// lengths in arithmetic), or where mmvt does not follow bcftools
    /// (see `docs/expressions.md`).
    pub fn test(&self, rec: &BcfRecord, hdr: &BcfHeader, st: &mut FilterState) -> Result<bool> {
        let cx = eval::Ctx { rec, hdr };
        let (pass, top) = eval::run(&self.prog(), &cx, &mut st.st)?;
        st.top = top;
        st.pass = pass;
        Ok(pass)
    }

    /// After a test, each of the header's samples' result (1 passes), if
    /// the expression reads FORMAT fields.
    pub fn samples<'s>(&self, st: &'s FilterState) -> Option<&'s [u8]> {
        if !self.fmt {
            return None;
        }
        st.st.vals.get(st.top).map(|v| &v.pass[..])
    }

    /// After a test, the values the expression came to
    /// (`filter_get_doubles`): all of them, and how many there are per
    /// sample; empty if none. Missing values are
    /// [`is_missing`](Filter::is_missing).
    pub fn values<'s>(&self, st: &'s FilterState) -> (&'s [f64], usize) {
        match st.st.vals.get(st.top) {
            Some(v) if v.nvalues > 0 => (&v.values[..v.nvalues.min(v.values.len())], v.nval1),
            _ => (&[], 0),
        }
    }

    /// Whether a value from [`Filter::values`] is htslib's missing value.
    pub fn is_missing(x: f64) -> bool {
        eval::mv(x)
    }
}

impl FilterState {
    /// The warnings the tests met, in order, each once per state as
    /// bcftools prints them once per run ("printed only once").
    pub fn take_warnings(&mut self) -> Vec<String> {
        std::mem::take(&mut self.st.warnings)
    }

    /// Whether the last test passed.
    pub fn passed(&self) -> bool {
        self.pass
    }
}

/// The kind of a warning bcftools prints once per run, for callers that
/// gather warnings from several threads: each [`FilterState`] gives each
/// kind once, and a caller taking chunks in input order keeps the first.
pub(crate) fn once_kind(msg: &str) -> Option<&'static str> {
    const KINDS: [&str; 3] = ["Too many alleles, skipping GT", "The allele index too large", "Incorrect number of AC fields"];
    KINDS.into_iter().find(|k| msg.starts_with(k))
}
