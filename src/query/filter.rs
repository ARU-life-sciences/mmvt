//! `-i`/`-e`, `-F`, `%N_PASS(EXPR)` and the expression functions of a
//! format (`%SUM(FMT/DP)`, `[ %SMPL_MAX(FMT/AD)]`...), as vcfquery.c and
//! convert.c run them: on the record as htslib holds it after `-s`, with
//! only the kept samples, against the header cut to them.

use super::{Query, QueryState};
use crate::bcf::{BcfHeader, BcfRecord};
use crate::expr::{Filter, FilterState};
use crate::reader::RecordView;
use crate::view::rec::EditRec;
use anyhow::{Result, anyhow};
use std::sync::OnceLock;

/// A query's expressions: `-i`/`-e` (first, if given), then the format's
/// in order, compiled against the header cut to the samples `-s` keeps.
#[derive(Debug)]
pub(crate) struct Filters {
    /// whether the first expression is `-i`/`-e`
    pub main: bool,
    /// `-e`
    pub exclude: bool,
    exprs: Vec<String>,
    /// the kept samples' names, and whether they are all of them
    names: Vec<Vec<u8>>,
    all: bool,
    /// compiled against the header text (VCF input)
    text: Bound,
    /// compiled against a BCF file's dictionary, at its first record
    bcf: OnceLock<Result<Bound, String>>,
}

#[derive(Debug)]
struct Bound {
    flt: Vec<Filter>,
    /// a BCF file's header cut to the kept samples, for records cut to
    /// them (None if all are kept)
    sub: Option<BcfHeader>,
}

/// Where the record the filters read is, at this record.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
enum At {
    #[default]
    None,
    /// the BCF record as read, numbered by the file's header
    File,
    /// `buf`, numbered by `st.hdr` / `st.hdr0` / the BCF header cut to the
    /// kept samples
    Enc,
    Enc0,
    Sub,
}

/// A worker's state for the filters.
#[derive(Default)]
pub(crate) struct FState {
    fst: Vec<FilterState>,
    at: At,
    buf: Vec<u8>,
    er: Option<Box<EditRec>>,
    /// the record's samples, as htslib holds it
    n_sample: usize,
    /// the samples `-i`/`-e` passes, numbered as the kept samples (None:
    /// all)
    pub smpl: Option<Vec<u8>>,
    /// for each expression in `[...]`: whether it is computed at this
    /// record, its values, and the number of values the first record with
    /// any had (convert.c's `dat->nval`, kept from record to record)
    pub cache: Vec<(bool, Vec<f64>, usize)>,
    pub warnings: Vec<String>,
    /// whether the expressions follow bcftools record by record
    /// ([`Filter::state_in_order`]): for the state that sees every record
    /// in order
    pub in_order: bool,
    /// whether, after the last record, each expression's samples are
    /// those it keeps from then on ([`Filter::settled`])
    pub settled: bool,
}

fn compile(exprs: &[String], hdr: &BcfHeader, main: bool) -> Result<Vec<Filter>> {
    // convert_init compiles the format's expressions, then vcfquery.c -i/-e
    let mut flt = Vec::with_capacity(exprs.len());
    let skip = main as usize;
    for e in &exprs[skip..] {
        flt.push(Filter::new(hdr, e)?);
    }
    if main {
        flt.insert(0, Filter::new(hdr, &exprs[0])?);
    }
    Ok(flt)
}

impl Filters {
    /// Compiles `main` (`-i`/`-e`) and the format's expressions `ops`
    /// against `kept_text`, the header cut to the kept samples (`names`;
    /// `all`: every sample of the file).
    pub fn new(kept_text: &[u8], names: Vec<Vec<u8>>, all: bool, main: Option<(&str, bool)>, ops: &[Vec<u8>]) -> Result<Filters> {
        let mut exprs = Vec::with_capacity(ops.len() + 1);
        if let Some((e, _)) = main {
            exprs.push(e.to_string());
        }
        for o in ops {
            exprs.push(String::from_utf8_lossy(o).into_owned());
        }
        let hdr = BcfHeader::parse(kept_text)?;
        let flt = compile(&exprs, &hdr, main.is_some())?;
        Ok(Filters {
            main: main.is_some(),
            exclude: main.is_some_and(|m| m.1),
            exprs,
            names,
            all,
            text: Bound { flt, sub: None },
            bcf: OnceLock::new(),
        })
    }

    /// Whether `%N_PASS()` or a function counts alleles
    /// ([`Filter::counts_alleles`](crate::expr::Filter::counts_alleles))
    /// while `-i`/`-e` keeps them from seeing every record.
    pub fn counts_alleles_unfiltered(&self) -> bool {
        self.main && self.text.flt[1..].iter().any(|f| f.counts_alleles())
    }

    /// The warning about commas in strings, if an expression has it.
    pub fn comma_warning(&self) -> Option<&'static str> {
        self.text.flt.iter().find_map(|f| f.comma_warning())
    }

    /// Whether an expression reads FORMAT fields (`-i`/`-e` alone if
    /// `main_only`).
    pub fn reads_format(&self, main_only: bool) -> bool {
        let n = if main_only { self.main as usize } else { self.text.flt.len() };
        self.text.flt[..n].iter().any(|f| f.reads_format())
    }

    /// The `bcf_unpack` flags the expressions need, OR'd together: the
    /// `-i`/`-e` filter's (vcfquery.c ORs `filter_max_unpack` into the
    /// reader's `max_unpack`) and those of `%N_PASS(...)` and the functions
    /// (convert.c ORs them into `convert_max_unpack`).
    pub fn max_unpack(&self) -> u8 {
        self.text.flt.iter().fold(0, |u, f| u | f.max_unpack())
    }

    /// Whether an expression's samples depend on the records tested
    /// before ([`Filter::needs_order`]).
    pub(super) fn needs_order(&self) -> bool {
        self.text.flt.iter().any(|f| f.needs_order())
    }

    /// The expressions as compiled for `rec`'s file.
    fn bound(&self, rec: &RecordView<'_>) -> Result<&Bound> {
        let Some(b) = &rec.meta.bcf else { return Ok(&self.text) };
        let r = self.bcf.get_or_init(|| {
            let names: Vec<&[u8]> = self.names.iter().map(|n| &n[..]).collect();
            let text = crate::view::subset_text(&b.hdr, (!names.is_empty()).then_some(&names[..]), false);
            let go = || -> Result<Bound> {
                let hdr = BcfHeader::parse(&text)?;
                let flt = compile(&self.exprs, &hdr, self.main)?;
                Ok(Bound { flt, sub: (!self.all).then_some(hdr) })
            };
            go().map_err(|e| format!("{e:#}"))
        });
        r.as_ref().map_err(|e| anyhow!("{e}"))
    }
}

impl Query {
    /// The record as htslib holds it after `-s`, for the filters, into
    /// `st.fs`; at the start of each record.
    fn filter_record(&self, fl: &Filters, rec: &RecordView<'_>, st: &mut QueryState) -> Result<()> {
        st.fs.at = At::None;
        let cut_bcf = rec.meta.bcf.is_some() && !fl.all;
        if rec.bcf.is_some() {
            let b = rec.meta.bcf.as_ref().expect("a BCF");
            if !cut_bcf {
                st.fs.n_sample = BcfRecord::parse(rec.line, &b.hdr)?.n_sample();
                st.fs.at = At::File;
                return Ok(());
            }
            let r = BcfRecord::parse(rec.line, &b.hdr)?;
            self.cut(&r, st);
            return Ok(());
        }
        // vcfquery.c sets the reader's max_unpack to the format's and the
        // filters': without FORMAT, htslib stops a VCF line after INFO and
        // the record has no samples (and filter.c then divides by zero
        // counting genotypes for AC/AN/AF/MAC/MAF where INFO/AC or INFO/AN
        // is absent)
        let none = if self.reads_fmt {
            self.encode(rec, st)?
        } else {
            self.encode_site(rec, st)?;
            true
        };
        let hdr = if none { st.hdr0.as_ref() } else { st.hdr.as_ref() }.expect("made by encode");
        if cut_bcf && !none {
            let bcf = std::mem::take(&mut st.bcf);
            let r = BcfRecord::parse(&bcf, hdr)?;
            self.cut(&r, st);
            st.bcf = bcf;
            return Ok(());
        }
        st.fs.n_sample = BcfRecord::parse(&st.bcf, hdr)?.n_sample();
        st.fs.buf.clear();
        st.fs.buf.extend_from_slice(&st.bcf);
        st.fs.at = if none { At::Enc0 } else { At::Enc };
        Ok(())
    }

    /// `bcf_subset_format`: the BCF record `r` cut to the kept samples
    /// (each field keeps its width), into `st.fs.buf`.
    fn cut(&self, r: &BcfRecord<'_>, st: &mut QueryState) {
        let er = st.fs.er.get_or_insert_with(Default::default);
        er.load(r);
        er.subset(&self.kept);
        st.fs.buf.clear();
        er.write(&mut st.fs.buf);
        st.fs.n_sample = if r.n_sample() == 0 { 0 } else { self.kept.len() };
        st.fs.at = At::Sub;
    }

    /// Runs expression `k` on the record made by [`Query::filter_record`].
    fn run_filter(&self, fl: &Filters, k: usize, rec: &RecordView<'_>, st: &mut QueryState) -> Result<bool> {
        let bound = fl.bound(rec)?;
        let QueryState { hdr, hdr0, fs, .. } = st;
        if fs.fst.is_empty() {
            fs.fst = bound.flt.iter().map(|f| if fs.in_order { f.state_in_order() } else { f.state() }).collect();
        }
        let file_hdr;
        let (raw, h): (&[u8], &BcfHeader) = match fs.at {
            At::File => {
                file_hdr = &rec.meta.bcf.as_ref().expect("a BCF").hdr;
                (rec.line, file_hdr)
            }
            At::Enc => (&fs.buf, hdr.as_ref().expect("made by encode")),
            At::Enc0 => (&fs.buf, hdr0.as_ref().expect("made by encode")),
            At::Sub => (&fs.buf, bound.sub.as_ref().expect("a BCF cut to the kept samples")),
            At::None => return Err(anyhow!("internal error: no record for the filters")),
        };
        let r = BcfRecord::parse(raw, h)?;
        let fst = &mut fs.fst[k];
        let pass = bound.flt[k].test(&r, h, fst).map_err(|e| rec.err(format_args!("{e:#}")))?;
        fs.warnings.extend(fst.take_warnings());
        if fs.in_order {
            fs.settled = bound.flt.iter().zip(&fs.fst).all(|(f, s)| f.settled(s));
        }
        Ok(pass)
    }

    /// The samples expression `k` passed at its last run, if it reads
    /// FORMAT fields.
    fn filter_samples<'s>(&self, fl: &Filters, k: usize, rec: &RecordView<'_>, st: &'s QueryState) -> Result<Option<&'s [u8]>> {
        Ok(fl.bound(rec)?.flt[k].samples(&st.fs.fst[k]))
    }

    /// `-i`/`-e` on the record: false to leave it out; the samples to print
    /// in `st.fs.smpl`.
    pub(super) fn filter_pass(&self, fl: &Filters, rec: &RecordView<'_>, st: &mut QueryState) -> Result<bool> {
        st.fs.smpl = None;
        for c in st.fs.cache.iter_mut() {
            c.0 = false;
        }
        if st.fs.cache.is_empty() {
            st.fs.cache = vec![(false, Vec::new(), 0); fl.exprs.len()];
        }
        self.filter_record(fl, rec, st)?;
        if !fl.main {
            return Ok(true);
        }
        let pass = self.run_filter(fl, 0, rec, st)?;
        let mut smpl = self.filter_samples(fl, 0, rec, st)?.map(|s| s.to_vec());
        let ns = st.fs.n_sample;
        if fl.exclude {
            // vcfquery.c: -i can keep a site but leave out samples, -e
            // leave out a site but keep samples
            if pass {
                let Some(s) = smpl.as_mut() else { return Ok(false) };
                let mut any = false;
                for x in s.iter_mut().take(ns) {
                    if *x != 0 {
                        *x = 0;
                    } else {
                        *x = 1;
                        any = true;
                    }
                }
                if !any {
                    return Ok(false);
                }
            } else if let Some(s) = smpl.as_mut() {
                for x in s.iter_mut().take(ns) {
                    *x = 1;
                }
            }
        } else if !pass {
            return Ok(false);
        }
        st.fs.smpl = smpl;
        Ok(true)
    }

    /// Whether `-i`/`-e` left out sample `j` (an index into the header's
    /// samples) at this record.
    pub(super) fn filtered_out(&self, j: usize, st: &QueryState) -> bool {
        match &st.fs.smpl {
            None => false,
            Some(p) => p.get(self.sub_of[j]).is_none_or(|&x| x == 0),
        }
    }

    /// `%N_PASS(EXPR)`: the number of samples printed whose index among
    /// the kept samples passes, as convert.c counts them.
    pub(super) fn put_npass(&self, k: usize, rec: &RecordView<'_>, st: &mut QueryState, out: &mut Vec<u8>) -> Result<()> {
        let fl = self.fl.as_ref().expect("filters");
        self.run_filter(fl, k, rec, st)?;
        let Some(s) = self.filter_samples(fl, k, rec, st)? else {
            return Err(rec.err(format_args!(
                "N_PASS({}) needs an expression on FORMAT fields (bcftools 1.25 crashes on one without)",
                fl.exprs[k]
            )));
        };
        let n = (0..self.samples.len()).filter(|&i| s.get(i).is_some_and(|&x| x != 0)).count();
        crate::num::kputd(out, n as f64);
        Ok(())
    }

    /// An expression function (`%SUM(FMT/DP)`...): its value, or in
    /// `[...]` (`isample` given, numbered as the kept samples) the
    /// sample's value if it has as many values as samples, else the first;
    /// `.` if none.
    pub(super) fn put_expr(&self, k: usize, isample: Option<usize>, rec: &RecordView<'_>, st: &mut QueryState, out: &mut Vec<u8>) -> Result<()> {
        let fl = self.fl.as_ref().expect("filters");
        let bound = fl.bound(rec)?;
        let Some(is) = isample else {
            self.run_filter(fl, k, rec, st)?;
            let (vals, _) = bound.flt[k].values(&st.fs.fst[k]);
            match vals.first() {
                Some(&v) => crate::num::kputd(out, v),
                None => out.push(b'.'),
            }
            return Ok(());
        };
        if !st.fs.cache[k].0 {
            self.run_filter(fl, k, rec, st)?;
            let (vals, _) = bound.flt[k].values(&st.fs.fst[k]);
            let c = &mut st.fs.cache[k];
            if !vals.is_empty() && c.2 == 0 {
                c.2 = vals.len();
            }
            if c.2 != vals.len() {
                return Err(rec.err(format_args!(
                    "%{} gives {} values here and {} at an earlier record (bcftools 1.25 aborts: assertion `dat->nval==nval' failed)",
                    fl.exprs[k],
                    vals.len(),
                    c.2
                )));
            }
            c.1.clear();
            c.1.extend_from_slice(vals);
            c.0 = true;
        }
        let c = &st.fs.cache[k];
        let i = if is >= c.2 { 0 } else { is };
        match c.1.get(i) {
            Some(&v) if c.2 > 0 => crate::num::kputd(out, v),
            _ => out.push(b'.'),
        }
        Ok(())
    }
}
