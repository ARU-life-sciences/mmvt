//! `mmvt norm` as a library call: a VCF or BCF file normalised against a
//! reference, on several threads, output byte for byte as `bcftools norm -f
//! REF --no-version` writes it (VCF, or BCF with `-O b`/`-O u`).

use crate::bcf::{
    BcfHeader, BcfReader, BcfRecord, Encoder, LiveHeader, Patch, RawField, Snapshot, TagType, Undeclared, bcf_sink,
    format_record, format_sites, nul_in_samples, patch_record, raw_at, record_len, rewrite_header,
};
use crate::par::Pool;
use crate::norm::{AlleleCase, CheckRef, Facts, Normaliser, Outcome, Stats, info_value, parse_i64};
use crate::sort::SiteBuffer;
use crate::text::{VcfText, lines, open_sniffed};
use crate::writer::{RecordOut, Sink, Summary, index_target, open_output};
use anyhow::{Context, Result, bail};
use mmft::Indexed;
use crate::region::{IndexedFile, Regions, StreamRead};
use std::io::{Read, Write};
use std::path::Path;
use std::sync::Arc;

/// How to normalise a file.
#[derive(Clone, Debug)]
pub struct NormOpts {
    /// what a bad REF does (`-c`)
    pub check_ref: CheckRef,
    /// the letter case of the alleles written (`-c c`, `-c C`)
    pub allele_case: AlleleCase,
    /// bcftools norm's `--site-win`
    pub site_window: i64,
    /// threads: reading, normalising and compressing
    pub threads: usize,
    /// BGZF output: `None` decides from the output name; for BCF, `false`
    /// writes it uncompressed (as `-O u`)
    pub bgzf: Option<bool>,
    /// BGZF level (libdeflate's, 0-12)
    pub level: u32,
    /// BCF output: `None` decides from the output name (`.bcf`)
    pub bcf: Option<bool>,
    /// a line to add as the last meta line (the `##mm=` provenance record)
    pub provenance: Option<String>,
    /// bytes per chunk of lines handed to a thread
    pub chunk: usize,
    /// write a CSI or tabix index of the BGZF output as it is written
    /// (`--write-index`, [`crate::WriterOpts::write_index`])
    pub write_index: Option<crate::index::IndexFormat>,
    /// `-i`: normalise only the records for which the expression is true
    /// ([`crate::expr`]); the others are written as they are
    pub include: Option<String>,
    /// `-e`: normalise only the records for which it is false
    pub exclude: Option<String>,
}

impl Default for NormOpts {
    fn default() -> Self {
        NormOpts {
            check_ref: CheckRef::Exit,
            allele_case: AlleleCase::Keep,
            site_window: 1000,
            threads: 1,
            bgzf: None,
            level: mmio::bgzf::DEFAULT_LEVEL,
            bcf: None,
            provenance: None,
            chunk: 1 << 20,
            write_index: None,
            include: None,
            exclude: None,
        }
    }
}

/// One record of a normalised chunk: where its bytes are (in the chunk, or
/// in the chunk's output) and where it now starts.
#[derive(Clone, Copy)]
struct Item {
    start: usize,
    end: usize,
    in_out: bool,
    pos0: i64,
    /// VCF text the sink must encode: it uses a name missing from the
    /// worker's copy of the header
    pending: bool,
    /// its span for an index of VCF text, from the `rlen` of the BCF record
    /// it is formatted from (bcftools keeps a read record's); None reads it
    /// from the text
    span: Option<(i64, i64)>,
    /// a record `-c x` left out, whose names the sink adds to the header
    /// all the same (htslib reads every record before bcftools looks at it)
    skip: bool,
}

struct Done {
    chunk: Vec<u8>,
    out: Vec<u8>,
    items: Vec<Item>,
    records: u64,
}

struct Worker {
    norm: Option<Normaliser>,
    scratch: Vec<u8>,
    text: Vec<u8>,
    enc: Option<Encoder>,
    /// where a BCF record's fields are ([`BcfRecord::parse_fields`])
    infos: Vec<RawField>,
    fmts: Vec<RawField>,
}

enum Input {
    Vcf(VcfText),
    Bcf(Box<BcfReader>),
}

/// Which of END, SVLEN (INFO) and LEN (FORMAT) a BCF header declares as
/// integers.
pub(crate) fn bcf_facts(h: &BcfHeader) -> Facts {
    let int = |name: &[u8], info: bool| {
        h.tag_id(name)
            .and_then(|i| if info { h.info(i) } else { h.format(i) })
            .is_some_and(|d| d.ty == TagType::Integer)
    };
    Facts { end_int: int(b"END", true), svlen_int: int(b"SVLEN", true), len_fmt_int: int(b"LEN", false) }
}

/// `-i`/`-e` of `opts` compiled against `hdr` (the input's header), and
/// whether it is `-e`.
pub(crate) fn norm_filter(hdr: &BcfHeader, opts: &NormOpts) -> Result<Option<(crate::expr::Filter, bool)>> {
    let (e, exclude) = match (&opts.include, &opts.exclude) {
        (Some(_), Some(_)) => bail!("only one -i or -e expression can be given, and they cannot be combined"),
        (Some(e), None) => (e, false),
        (None, Some(e)) => (e, true),
        (None, None) => return Ok(None),
    };
    Ok(Some((crate::expr::Filter::new(hdr, e)?, exclude)))
}

/// Whether `-i`/`-e` lets bcftools norm change `rec`.
pub(crate) fn filter_keeps(
    f: &(crate::expr::Filter, bool),
    rec: &BcfRecord,
    hdr: &BcfHeader,
    st: &mut Option<crate::expr::FilterState>,
    warnings: &mut Vec<String>,
) -> Result<bool> {
    let st = st.get_or_insert_with(|| f.0.state());
    let pass = f.0.test(rec, hdr, st)?;
    warnings.extend(st.take_warnings());
    Ok(pass != f.1)
}

/// The warnings of all workers, with those bcftools prints once kept once.
pub(crate) fn once_each(warnings: Vec<String>) -> Vec<String> {
    let mut seen = std::collections::HashSet::new();
    warnings.into_iter().filter(|w| crate::expr::once_kind(w).is_none_or(|k| seen.insert(k))).collect()
}

/// Normalises `input` (`-` for stdin; VCF or BCF, sniffed) against
/// `reference` into `output` (`-` for stdout). With `-i`/`-e`
/// ([`NormOpts::include`]) it runs as [`crate::normalise_ops`] with no
/// other operation, which keeps bcftools' order of filtering and reading.
pub fn normalise_file(input: &Path, reference: Arc<Indexed>, output: &Path, opts: &NormOpts) -> Result<Summary> {
    if opts.include.is_some() || opts.exclude.is_some() {
        return crate::normalise_ops(input, Some(reference), output, opts, &crate::NormOps::default());
    }
    run(input, Some(reference), output, opts)
}

/// Converts `input` (VCF or BCF, sniffed) into `output` as `bcftools view`
/// does, without normalising: every record goes through htslib's reading
/// and writing (`vcf_parse`, `vcf_format`, `bcf_write`), so VCF text comes
/// out as htslib formats it. Of `opts`, only the output settings, threads,
/// provenance and chunk size count. (`mmvt view`.)
pub fn convert_file(input: &Path, output: &Path, opts: &NormOpts) -> Result<Summary> {
    run(input, None, output, opts)
}

/// Converts the records of `input` in `regions` into `output`, as
/// `bcftools view -r`/`-R` does ([`crate::region`]): `input` must be BGZF
/// VCF or BCF with an index (`.csi`, or `.tbi` for VCF). Of `opts`, as for
/// [`convert_file`], only the output settings, threads, provenance and
/// chunk size count. What htslib warns about (an index older than the
/// file) is in the summary's warnings. Where bcftools stops part way
/// (a region it cannot look up), the output is finished with the records
/// found before it and then the error is returned.
pub fn convert_regions(input: &Path, regions: &Regions, output: &Path, opts: &NormOpts) -> Result<Summary> {
    let threads = opts.threads.max(1);
    let file = IndexedFile::open(input)?;
    let stream = file.stream(regions, threads, opts.chunk)?;
    let failed = stream.failure();
    let src: Box<dyn Read + Send> = Box::new(StreamRead::new(file.header_bytes().to_vec(), stream));
    let what = input.display().to_string();
    let mut sum = run_on(&what, src, file.is_bcf(), None, output, opts)?;
    sum.warnings.splice(0..0, file.warnings().iter().cloned());
    if let Some(msg) = failed.lock().unwrap().take() {
        bail!("{what}: {msg}");
    }
    Ok(sum)
}

fn run(input: &Path, reference: Option<Arc<Indexed>>, output: &Path, opts: &NormOpts) -> Result<Summary> {
    let what = if input.as_os_str() == "-" { "stdin".to_string() } else { input.display().to_string() };
    let (src, is_bcf) = open_sniffed(input, opts.threads.max(1))?;
    run_on(&what, src, is_bcf, reference, output, opts)
}

fn run_on(
    what: &str,
    src: Box<dyn Read + Send>,
    is_bcf: bool,
    reference: Option<Arc<Indexed>>,
    output: &Path,
    opts: &NormOpts,
) -> Result<Summary> {
    let threads = opts.threads.max(1);
    let view = reference.is_none();
    let what = what.to_string();
    let mut inp = if is_bcf {
        Input::Bcf(Box::new(BcfReader::from_reader(src, opts.chunk).with_context(|| format!("cannot read {what}"))?))
    } else {
        Input::Vcf(VcfText::from_reader(src, opts.chunk).with_context(|| format!("cannot read {what}"))?)
    };
    let prov = opts.provenance.as_deref().map(|p| p.trim_end_matches('\n').as_bytes().to_vec());
    let index = index_target(output, opts.write_index, opts.bcf, opts.bgzf)?;
    let (w, to_bcf, bgzf, path) = open_output(output, opts.bcf, opts.bgzf)?;

    // the header as htslib reads it: of a BCF, or of a VCF whose records
    // are encoded (BCF output, or reformatted by view)
    let in_hdr: Option<BcfHeader> = match &inp {
        Input::Bcf(r) => Some(r.header().dup()?),
        Input::Vcf(v) if to_bcf || view => {
            Some(BcfHeader::parse(&v.header()).with_context(|| format!("the header of {what}"))?)
        }
        Input::Vcf(_) => None,
    };
    // -i/-e go through normalise_ops (normalise_file)
    debug_assert!(view || (opts.include.is_none() && opts.exclude.is_none()));
    let with_prov = |h: &BcfHeader| -> Result<BcfHeader> {
        let mut h = h.clone();
        if let Some(p) = &prov {
            h.append(p)?;
        }
        Ok(h)
    };
    let out_hdr: Option<BcfHeader> = match (&in_hdr, to_bcf) {
        (Some(h), true) => Some(with_prov(h)?),
        _ => None,
    };
    // VCF lines are encoded against the input's dictionary, which the
    // output header keeps (the provenance line adds nothing to it), plus
    // the lines htslib assumes for names it lacks (`LiveHeader`): workers
    // encode against a copy, and the sink encodes again, in file order, the
    // records that use a name their copy lacked
    let enc_hdr: Option<&BcfHeader> = if is_bcf { None } else { in_hdr.as_ref() };
    let mut live = enc_hdr.map(|h| LiveHeader::new(h.clone()));
    let snap = enc_hdr.map(Snapshot::new);
    // htslib stops at a NUL in the samples of a VCF line, which a line
    // copied without being encoded is checked for
    let vcf_nsamples = match &inp {
        Input::Vcf(v) => memchr::memchr_iter(b'\t', &v.columns).count().saturating_sub(8),
        Input::Bcf(_) => 0,
    };
    let bcf_level = if bgzf { opts.level } else { 0 };
    // BCF from VCF: a regular file gets its header written again at the end
    // if the records written use lines htslib assumes; other outputs
    // (stdout) hold the first records back, so that the header can take
    // the lines they use
    let rewritable = path.as_deref().is_some_and(|p| std::fs::metadata(p).is_ok_and(|m| m.is_file()));
    let hold = to_bcf && live.is_some() && !rewritable;
    let mut w = Some(w);
    let mut header_len = 0u64;
    let mut out: Option<Sink> = match &out_hdr {
        _ if hold => None,
        Some(h) => {
            let (mut s, n) = bcf_sink(w.take().expect("not yet used"), h, threads, bcf_level)?;
            s.index(index.as_ref(), Some(h))?;
            header_len = n;
            Some(s)
        }
        None => {
            let mut s = Sink::new(w.take().expect("not yet used"), bgzf, threads, opts.level);
            s.index(index.as_ref(), None)?;
            let (meta, columns) = match (&inp, &in_hdr) {
                (_, Some(h)) => (h.meta_text(false), h.columns_text()),
                (Input::Vcf(v), None) => (v.meta.clone(), v.columns.clone()),
                (Input::Bcf(_), None) => unreachable!("a BCF has its header"),
            };
            s.write_all(&meta)?;
            if let Some(p) = &prov {
                s.write_all(p)?;
                s.write_all(b"\n")?;
            }
            s.write_all(&columns)?;
            Some(s)
        }
    };
    let bcf_hdr: Option<&BcfHeader> = if is_bcf { in_hdr.as_ref() } else { None };

    let mut workers = Vec::with_capacity(threads);
    let new_worker = |norm| Worker {
        norm,
        scratch: Vec::new(),
        text: Vec::new(),
        enc: enc_hdr.map(|_| Encoder::new()),
        infos: Vec::new(),
        fmts: Vec::new(),
    };
    match reference {
        Some(reference) => {
            let facts = match (&inp, bcf_hdr) {
                (_, Some(h)) => bcf_facts(h),
                (Input::Vcf(v), _) => Facts::from_header(&v.meta),
                _ => unreachable!(),
            };
            let mut first = Normaliser::new(reference, facts, opts.check_ref)?;
            first.set_allele_case(opts.allele_case);
            for _ in 1..threads {
                workers.push(new_worker(Some(first.fork()?)));
            }
            workers.push(new_worker(Some(first)));
        }
        None => {
            for _ in 0..threads {
                workers.push(new_worker(None));
            }
        }
    }

    let mut buf = SiteBuffer::new(opts.site_window);
    if to_bcf {
        buf = buf.without_newlines();
    }
    let mut written = 0u64;
    let unit = if is_bcf { "records" } else { "lines" };
    let progress = mmio::log::progress(if view { "converting" } else { "normalising" }, None, mmio::log::Unit::Count(unit));
    let out_bcf = out_hdr.as_ref();
    let nsamples = bcf_hdr.map_or(0, |h| h.samples().len());
    let gt_phasing = bcf_hdr.and_then(BcfRecord::phasing_gt);
    let (mut sink_enc, mut sink_rec) = (Encoder::new(), Vec::new());
    let mut undeclared: Vec<(Undeclared, String)> = Vec::new();
    let mut held = Vec::new();
    // input chunks and output buffers, used again once written
    let (chunks, outs) = (Pool::default(), Pool::default());
    let recycle = |d: Done| {
        chunks.put(d.chunk);
        outs.put(d.out);
    };
    let workers = crate::par::ordered_map(
        workers,
        || match &mut inp {
            Input::Vcf(v) => Ok(v.next_chunk_in(chunks.get())?),
            Input::Bcf(r) => r.next_chunk_in(chunks.get()),
        },
        |w: &mut Worker, chunk: Vec<u8>| -> Result<Done> {
            let mut out = outs.get_empty();
            let mut items = Vec::new();
            let mut n = 0u64;
            let Some(hdr) = bcf_hdr else {
                let base = chunk.as_ptr() as usize;
                // the header as the sink had it when this chunk started:
                // every number in it is final
                let enc_h = snap.as_ref().map(Snapshot::get);
                let check_nul = vcf_nsamples > 0 && memchr::memchr(0, &chunk).is_some();
                for line in lines(&chunk) {
                    n += 1;
                    if check_nul && nul_in_samples(line, vcf_nsamples) {
                        bail!("{}: a NUL in the sample columns (htslib stops there)", at(line));
                    }
                    let (outcome, pos0) = match &mut w.norm {
                        Some(norm) => {
                            let step = norm.line(line, &mut w.scratch)?;
                            (step.outcome, step.pos0)
                        }
                        None => (Outcome::Unchanged, 0),
                    };
                    let text: &[u8] = match outcome {
                        Outcome::Excluded => {
                            // the names it uses get their numbers all the
                            // same, as htslib reads it before bcftools
                            // leaves it out
                            if let (true, Some(enc), Some(h)) = (to_bcf, &mut w.enc, enc_h.as_deref()) {
                                w.text.clear();
                                if enc.encode(h, line, &mut w.text).is_err_and(|e| e.is::<Undeclared>()) {
                                    let start = out.len();
                                    out.extend_from_slice(line);
                                    items.push(Item { start, end: out.len(), in_out: true, pos0, pending: true, span: None, skip: true });
                                }
                            }
                            continue;
                        }
                        Outcome::Unchanged => line,
                        Outcome::Changed => &w.scratch,
                    };
                    let start = out.len();
                    let mut pending = false;
                    match (&mut w.enc, enc_h.as_deref()) {
                        (Some(enc), Some(h)) => {
                            let e = if to_bcf {
                                enc.encode(h, text, &mut out)
                            } else {
                                w.text.clear();
                                enc.encode(h, text, &mut w.text)
                            };
                            match e {
                                Ok(()) if to_bcf => {}
                                Ok(()) => {
                                    // view: VCF as htslib writes it again,
                                    // with its newline
                                    let rec = BcfRecord::parse_made(&w.text, h)?;
                                    format_record(&rec, h, &mut out)?;
                                    out.push(b'\n');
                                }
                                // a name the header lacks: the sink encodes it
                                Err(e) if e.is::<Undeclared>() => {
                                    out.truncate(start);
                                    out.extend_from_slice(text);
                                    pending = true;
                                }
                                Err(e) => return Err(e.context(at(line))),
                            }
                        }
                        _ if outcome == Outcome::Unchanged => {
                            let start = line.as_ptr() as usize - base;
                            items.push(Item { start, end: start + line.len(), in_out: false, pos0, pending, span: None, skip: false });
                            continue;
                        }
                        _ => out.extend_from_slice(text),
                    }
                    items.push(Item { start, end: out.len(), in_out: true, pos0, pending, span: None, skip: false });
                }
                return Ok(Done { chunk, out, items, records: n });
            };
            let mut chunk = chunk;
            let mut at_rec = 0;
            // the chunk holds whole records ([`BcfReader::next_chunk_in`])
            while let Some(len) = record_len(&chunk[at_rec..]) {
                let len = len as usize;
                if at_rec + len > chunk.len() {
                    break;
                }
                n += 1;
                let raw = &mut chunk[at_rec..at_rec + len];
                at_rec += len;
                // checked, and changed in place as htslib changes a record it reads
                let rec = BcfRecord::parse_fields(raw, hdr, gt_phasing, &mut w.infos, &mut w.fmts)?;
                let raw = rec.raw();
                if rec.n_sample() != nsamples {
                    bail!("bad BCF record at {}: it has {} samples, the header {nsamples}", at_bcf(&rec, hdr), rec.n_sample());
                }
                let start = out.len();
                let Some(norm) = &mut w.norm else {
                    // view: BCF goes out as it is now, the whole chunk at once
                    if !to_bcf {
                        format_record(&rec, hdr, &mut out)?;
                        out.push(b'\n');
                        // its span for an index: the rlen it was read with
                        let span = Some((rec.pos(), rec.pos() + rec.rlen()));
                        items.push(Item { start, end: out.len(), in_out: true, pos0: 0, pending: false, span, skip: false });
                    }
                    continue;
                };
                w.text.clear();
                if to_bcf {
                    // the samples are copied as they are: normalising needs
                    // only the sites, given the record's length
                    format_sites(&rec, hdr, &mut w.text)?;
                } else {
                    format_record(&rec, hdr, &mut w.text)?;
                }
                let step = norm.line_with_rlen(&w.text, rec.rlen(), &mut w.scratch)?;
                match (step.outcome, to_bcf) {
                    (Outcome::Excluded, _) => continue,
                    (Outcome::Unchanged, false) => out.extend_from_slice(&w.text),
                    (Outcome::Changed, false) => out.extend_from_slice(&w.scratch),
                    (Outcome::Unchanged, true) => out.extend_from_slice(raw),
                    (Outcome::Changed, true) => {
                        patch(&rec, hdr, &w.text, &w.scratch, step.pos0, norm.realigned, &mut out)
                            .with_context(|| at_bcf(&rec, hdr))?;
                    }
                }
                // a record bcftools leaves as it is keeps the rlen it was read with
                let span = (!to_bcf && step.outcome == Outcome::Unchanged).then(|| (rec.pos(), rec.pos() + rec.rlen()));
                items.push(Item { start, end: out.len(), in_out: true, pos0: step.pos0, pending: false, span, skip: false });
            }
            if w.norm.is_none() && to_bcf && at_rec > 0 {
                items.push(Item { start: 0, end: at_rec, in_out: false, pos0: 0, pending: false, span: None, skip: false });
            }
            Ok(Done { chunk, out, items, records: n })
        },
        |mut d: Done| {
            if let Some(live) = &mut live {
                let before = live.added().len();
                resolve(&mut d, live, &mut sink_enc, to_bcf, view, &mut sink_rec, &mut undeclared)?;
                if live.added().len() > before
                    && let Some(s) = &snap
                {
                    s.set(live.header());
                }
                // the lines the records written use go into the header (all
                // records the sink gets are written)
                if to_bcf && live.has_unused() {
                    for it in d.items.iter().filter(|it| !it.skip) {
                        let rec = &(if it.in_out { &d.out } else { &d.chunk })[it.start..it.end];
                        if let Err(e) = live.note(rec) {
                            return Err(e.context(raw_at(rec, live.header())));
                        }
                    }
                }
            }
            progress.add(d.records);
            if out.is_none() {
                held.push(d);
                if held.len() < HOLD_CHUNKS {
                    return Ok(());
                }
                let live = live.as_mut().expect("held only for VCF in");
                let h = with_prov(&live.out_header(enc_hdr.expect("VCF in"))?)?;
                let (mut s, _) = bcf_sink(w.take().expect("not yet used"), &h, threads, bcf_level)?;
                s.index(index.as_ref(), Some(&h))?;
                live.freeze();
                let o = out.insert(s);
                for d in held.drain(..) {
                    emit(&d, view, to_bcf, Some(live.header()), &mut buf, o, &mut written)?;
                    recycle(d);
                }
                return Ok(());
            }
            let names = live.as_ref().map(LiveHeader::header).or(out_bcf);
            emit(&d, view, to_bcf, names, &mut buf, out.as_mut().expect("open"), &mut written)?;
            recycle(d);
            Ok(())
        },
    )
    .with_context(|| what.clone())?;
    progress.finish();
    let mut out = match out {
        Some(o) => o,
        None => {
            // the input ended while the first records were held back
            let live = live.as_ref().expect("held only for VCF in");
            let h = with_prov(&live.out_header(enc_hdr.expect("VCF in"))?)?;
            let (mut o, _) = bcf_sink(w.take().expect("not yet used"), &h, threads, bcf_level)?;
            o.index(index.as_ref(), Some(&h))?;
            for d in held.drain(..) {
                emit(&d, view, to_bcf, Some(live.header()), &mut buf, &mut o, &mut written)?;
            }
            o
        }
    };
    buf.finish_spans(&mut out)?;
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
        let h = with_prov(&live.out_header(enc_hdr.expect("VCF in"))?)?;
        let new_len = rewrite_header(p, header_len, &h, bcf_level)
            .with_context(|| format!("cannot write the header of {} again", p.display()))?;
        // the records moved with the header's new length
        shift = new_len as i64 - header_len as i64;
    }
    if let Some(f) = finished {
        f.write(shift)?;
    }
    let mut norm = Stats::default();
    let mut warnings = Vec::new();
    for w in workers {
        if let Some(n) = w.norm {
            norm += n.stats;
            warnings.extend(n.warnings);
        }
    }
    let records = if view { written } else { buf.written };
    Ok(Summary { records, norm, out_of_order: buf.out_of_order, warnings, path, undeclared })
}

/// BCF output from VCF to stdout is held back for at most this many chunks
/// of input (32 MiB at the default chunk size), so that the header can take
/// the lines htslib assumes for names the first records use.
pub(crate) const HOLD_CHUNKS: usize = 32;

/// Encodes the records of `d` that a worker left to the sink (they use a
/// name its copy of the header lacked) against `live`, which adds the
/// lines htslib assumes, in file order; for VCF output (view) formats them
/// again, with their newline. A record left out (`skip`) only adds its
/// names. Each name added is noted in `firsts` with the record that first
/// used it.
fn resolve(
    d: &mut Done,
    live: &mut LiveHeader,
    enc: &mut Encoder,
    to_bcf: bool,
    view: bool,
    scratch: &mut Vec<u8>,
    firsts: &mut Vec<(Undeclared, String)>,
) -> Result<()> {
    for i in 0..d.items.len() {
        let Item { start, end, pos0, pending, skip, .. } = d.items[i];
        if !pending {
            continue;
        }
        let text = &d.out[start..end];
        let before = live.added().len();
        scratch.clear();
        let r = live.encode(enc, text, scratch).with_context(|| at(text));
        for u in &live.added()[before..] {
            firsts.push((u.clone(), at(text)));
        }
        if skip {
            // bcftools leaves it out whatever else is wrong with it
            continue;
        }
        r?;
        let start = d.out.len();
        if to_bcf {
            d.out.extend_from_slice(scratch);
        } else {
            let rec = BcfRecord::parse(scratch, live.header())?;
            format_record(&rec, live.header(), &mut d.out)?;
            if view {
                d.out.push(b'\n');
            }
        }
        d.items[i] = Item { start, end: d.out.len(), in_out: true, pos0, pending: false, span: None, skip: false };
    }
    Ok(())
}

/// Writes the records of `d` to `out`: as they come for view (each item
/// whole: BCF, or VCF with its newline), else through the sort buffer
/// (`names` gives BCF records' contig names).
fn emit(
    d: &Done,
    view: bool,
    to_bcf: bool,
    names: Option<&BcfHeader>,
    buf: &mut SiteBuffer,
    out: &mut Sink,
    written: &mut u64,
) -> Result<()> {
    if view {
        // records are written as they come, each run of them that lies
        // together in one buffer at once; every record is one item (VCF
        // with its newline), or (BCF to BCF) the chunk is. The index takes
        // a span for each VCF line, in order, before the run is written.
        let mut run: Option<(bool, usize, usize)> = None;
        for it in &d.items {
            if it.skip {
                continue;
            }
            out.span(it.span);
            match run {
                Some((io, s, e)) if io == it.in_out && e == it.start => run = Some((io, s, it.end)),
                _ => {
                    if let Some((io, s, e)) = run {
                        out.write_all(&(if io { &d.out } else { &d.chunk })[s..e])?;
                    }
                    run = Some((it.in_out, it.start, it.end));
                }
            }
        }
        if let Some((io, s, e)) = run {
            out.write_all(&(if io { &d.out } else { &d.chunk })[s..e])?;
        }
        *written += d.records;
        return Ok(());
    }
    for it in d.items.iter().filter(|it| !it.skip) {
        let src = if it.in_out { &d.out } else { &d.chunk };
        let rec = &src[it.start..it.end];
        match names {
            Some(h) if to_bcf => {
                let rid = i32::from_le_bytes([rec[8], rec[9], rec[10], rec[11]]);
                let name = usize::try_from(rid).ok().and_then(|r| h.contig_name(r)).unwrap_or_default();
                buf.push_span(name, it.pos0, rec, it.span, out)?
            }
            _ => {
                let chrom = &rec[..memchr::memchr(b'\t', rec).unwrap_or(rec.len())];
                buf.push_span(chrom, it.pos0, rec, it.span, out)?
            }
        }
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

/// The record `rec` changed as normalisation changed its VCF line (`old`
/// into `new`), appended to `out` as bcftools writes it.
pub(crate) fn patch(
    rec: &BcfRecord,
    hdr: &BcfHeader,
    old: &[u8],
    new: &[u8],
    pos0: i64,
    realigned: bool,
    out: &mut Vec<u8>,
) -> Result<()> {
    let (nc, oc) = (columns8(new), columns8(old));
    let refa = nc[3];
    let alt = nc[4];
    let mut alleles: Vec<&[u8]> = vec![refa];
    if alt != b"." {
        alleles.extend(alt.split(|&b| b == b','));
    }
    let new_end = info_value(nc[7], b"END");
    let old_end = info_value(oc[7], b"END");
    let end = match (new_end, old_end) {
        (Some(n), o) if Some(n) != o => match parse_i64(n) {
            Some(v) if i32::try_from(v).is_ok() => Some(v as i32),
            _ => bail!("END {} does not fit BCF", String::from_utf8_lossy(n)),
        },
        _ => None,
    };
    if pos0 >= i32::MAX as i64 {
        bail!("POS {} is past what BCF can hold", pos0 + 1);
    }
    // bcftools sets END again whenever it realigns a record with an integer
    // END of one value, so the length is END - new POS even when END keeps
    // its value; without one, bcf_update_alleles took it at the old POS
    let end_set = end.is_some() || (new_end.is_some_and(|v| parse_i64(v).is_some()) && bcf_facts(hdr).end_int);
    let rlen_pos = realigned.then(|| if end_set { pos0 } else { rec.pos() });
    patch_record(rec, hdr, &Patch { pos0, alleles: &alleles, end, rlen_pos }, out);
    Ok(())
}

/// The first 8 columns of a VCF line (empty past its end).
fn columns8(line: &[u8]) -> [&[u8]; 8] {
    let mut v: [&[u8]; 8] = [&[]; 8];
    let mut s = 0;
    for c in v.iter_mut() {
        if s > line.len() {
            break;
        }
        let e = memchr::memchr(b'\t', &line[s..]).map_or(line.len(), |i| s + i);
        *c = &line[s..e];
        s = e + 1;
    }
    v
}
