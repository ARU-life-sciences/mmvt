//! Writing a VCF: the header, then records, normalised against the
//! reference if one is given (and put back in order as bcftools does), to
//! plain text or BGZF (in blocks where htslib puts them, compressed on
//! several threads), or to BCF as htslib writes it; with a CSI or tabix
//! index written alongside, as `bcftools --write-index` writes it.

use crate::bcf::{BcfHeader, Encoder};
use crate::bgzf::BgzfOut;
use crate::header::Header;
use crate::index::IndexFormat;
use crate::index::otf::{Finished, Target};
use crate::norm::{AlleleCase, CheckRef, Normaliser, Outcome, Stats};
use crate::record::Record;
use crate::sort::SiteBuffer;
use anyhow::{Context, Result, bail};
use mmft::Indexed;
use std::io::{self, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::Arc;

/// How a [`Writer`] writes.
#[derive(Clone)]
pub struct WriterOpts {
    /// normalise records against this reference (`bcftools norm -f`)
    pub reference: Option<Arc<Indexed>>,
    /// what a REF that does not match the reference does
    pub check_ref: CheckRef,
    /// the letter case of the alleles written (`-c c`, `-c C`)
    pub allele_case: AlleleCase,
    /// bcftools norm's `--site-win`: how far records may move and still be
    /// put back in order
    pub site_window: i64,
    /// BGZF output: `None` decides from the name (`.gz`, `.bgz`); for BCF,
    /// `false` writes it uncompressed (as `bcftools -O u`)
    pub bgzf: Option<bool>,
    /// BCF output: `None` decides from the name (`.bcf`)
    pub bcf: Option<bool>,
    /// BGZF compression level (0-12)
    pub level: u32,
    /// threads compressing BGZF
    pub threads: usize,
    /// write an index of the output as it is written, as
    /// `bcftools --write-index`: `PATH.csi` (or `PATH.tbi` for tabix, BGZF
    /// VCF only), or the name after `##idx##` in the path. Needs a BGZF
    /// file ([`Writer::create`]); records must be sorted.
    pub write_index: Option<IndexFormat>,
}

impl Default for WriterOpts {
    fn default() -> Self {
        WriterOpts {
            reference: None,
            check_ref: CheckRef::Exit,
            allele_case: AlleleCase::Keep,
            site_window: 1000,
            bgzf: None,
            bcf: None,
            level: mmio::bgzf::DEFAULT_LEVEL,
            threads: 1,
            write_index: None,
        }
    }
}

/// Plain text or BGZF.
pub(crate) enum Sink {
    Plain(BufWriter<Box<dyn Write + Send>>),
    Bgzf(Box<BgzfOut>),
}

impl Sink {
    /// VCF text, in BGZF if `bgzf`: the header in blocks of its own, each
    /// line in one block (unless longer), as htslib writes VCF.
    pub(crate) fn new(w: Box<dyn Write + Send>, bgzf: bool, threads: usize, level: u32) -> Sink {
        if bgzf {
            Sink::Bgzf(Box::new(BgzfOut::vcf(w, threads, level)))
        } else {
            Sink::Plain(BufWriter::with_capacity(1 << 17, w))
        }
    }

    /// BCF records in BGZF blocks, after the `prefix` bytes of header
    /// already in `w`.
    pub(crate) fn bgzf_records(w: Box<dyn Write + Send>, threads: usize, level: u32, prefix: u64) -> Sink {
        Sink::Bgzf(Box::new(BgzfOut::raw(w, threads, level, prefix)))
    }

    /// Indexes the output into `target` (nothing without one) as it is
    /// written: VCF text before anything is written, BCF records right
    /// after the header, given as `bcf`.
    pub(crate) fn index(&mut self, target: Option<&Target>, bcf: Option<&BcfHeader>) -> io::Result<()> {
        let Some(t) = target else { return Ok(()) };
        match self {
            Sink::Bgzf(b) => b.index(t.clone(), bcf),
            Sink::Plain(_) => Err(io::Error::other("an index needs BGZF output")),
        }
    }

    /// Whether VCF text is being indexed, so that [`Sink::spans`] is worth
    /// giving.
    pub(crate) fn indexes_vcf(&self) -> bool {
        matches!(self, Sink::Bgzf(b) if b.indexes_vcf())
    }

    /// The spans `[pos, pos + rlen)` of the VCF records written next, from
    /// the BCF records they are formatted from, for the index (where the
    /// `rlen` htslib has in memory can differ from what the text gives).
    /// Give all of a run of records or none.
    pub(crate) fn spans(&mut self, spans: &[(i64, i64)]) {
        if let Sink::Bgzf(b) = self {
            b.spans(spans);
        }
    }

    /// Whether VCF lines are each kept in one BGZF block (as htslib's
    /// `vcf_write`; the default) or cut where blocks fill (as
    /// `vcf_write_line`, which bcftools concat uses to pass VCF lines
    /// through unless it indexes).
    pub(crate) fn whole_lines(&mut self, on: bool) -> io::Result<()> {
        match self {
            Sink::Bgzf(b) => b.whole_lines(on),
            Sink::Plain(_) => Ok(()),
        }
    }

    /// Writes what is left (BGZF: the end block), then the index if asked.
    pub(crate) fn finish(self) -> io::Result<()> {
        match self.finish_index()? {
            Some(f) => f.write(0).map_err(|e| io::Error::other(format!("{e:#}"))),
            None => Ok(()),
        }
    }

    /// [`Sink::finish`], leaving the index to write (once the header is
    /// written again).
    pub(crate) fn finish_index(self) -> io::Result<Option<Finished>> {
        match self {
            Sink::Plain(mut w) => w.flush().map(|()| None),
            Sink::Bgzf(mut w) => w.finish(),
        }
    }
}

/// A writer of records that can be told the span of the next one, for an
/// index of VCF text: `[pos, pos + rlen)` from the record the line is
/// formatted from, where the `rlen` bcftools keeps can differ from what the
/// text gives (a BCF record's own), or None to read it from the text.
pub(crate) trait RecordOut: Write {
    fn span(&mut self, span: Option<(i64, i64)>);
}

impl RecordOut for Sink {
    fn span(&mut self, span: Option<(i64, i64)>) {
        if let Sink::Bgzf(b) = self {
            b.span(span);
        }
    }
}

/// A writer taking records without spans.
pub(crate) struct NoSpans<'a, W: ?Sized>(pub &'a mut W);

impl<W: Write + ?Sized> Write for NoSpans<'_, W> {
    fn write(&mut self, b: &[u8]) -> io::Result<usize> {
        self.0.write(b)
    }
    fn write_all(&mut self, b: &[u8]) -> io::Result<()> {
        self.0.write_all(b)
    }
    fn flush(&mut self) -> io::Result<()> {
        self.0.flush()
    }
}

impl<W: Write + ?Sized> RecordOut for NoSpans<'_, W> {
    fn span(&mut self, _span: Option<(i64, i64)>) {}
}

impl Write for Sink {
    #[inline]
    fn write(&mut self, b: &[u8]) -> io::Result<usize> {
        match self {
            Sink::Plain(w) => w.write(b),
            Sink::Bgzf(w) => w.write_all(b).map(|()| b.len()),
        }
    }
    #[inline]
    fn write_all(&mut self, b: &[u8]) -> io::Result<()> {
        match self {
            Sink::Plain(w) => w.write_all(b),
            Sink::Bgzf(w) => w.write_all(b),
        }
    }
    /// BGZF: nothing (a block is cut where htslib would cut it, not where
    /// the caller flushes).
    fn flush(&mut self) -> io::Result<()> {
        match self {
            Sink::Plain(w) => w.flush(),
            Sink::Bgzf(_) => Ok(()),
        }
    }
}

/// Whether a name asks for BGZF (`.gz`, `.bgz`).
pub fn is_bgzf_name(p: &Path) -> bool {
    let n = p.to_string_lossy().to_ascii_lowercase();
    n.ends_with(".gz") || n.ends_with(".bgz")
}

/// BCF or VCF, BGZF or not: as asked, else from the name (`-` is stdout).
fn output_kind(path: &Path, bcf: Option<bool>, bgzf: Option<bool>) -> (bool, bool) {
    if path.as_os_str() == "-" {
        let bcf = bcf.unwrap_or(false);
        return (bcf, bgzf.unwrap_or(bcf));
    }
    let bcf = bcf.unwrap_or_else(|| crate::bcf::is_bcf_name(path));
    (bcf, bgzf.unwrap_or_else(|| bcf || is_bgzf_name(path)))
}

/// Where `--write-index` puts the index of `output` (`None` without it),
/// as bcftools does; refuses stdout and output that is not BGZF before
/// anything is written.
pub(crate) fn index_target(
    output: &Path,
    format: Option<IndexFormat>,
    bcf: Option<bool>,
    bgzf: Option<bool>,
) -> Result<Option<Target>> {
    let Some(format) = format else { return Ok(None) };
    let (bcf, bgzf) = output_kind(&crate::index::otf::data_path(output), bcf, bgzf);
    crate::index::otf::target(output, format, bcf, bgzf).map(Some)
}

/// Where an index asked for with `format` ([`WriterOpts::write_index`],
/// `--write-index`) of `output` goes, and its format, as bcftools 1.25
/// decides them: `OUT.csi`, `OUT.tbi` (tabix for BGZF VCF only: BCF gets
/// a CSI), or the name after `##idx##` in `output` (tabix if it ends
/// `.tbi`). `bcf` and `bgzf` as for [`WriterOpts`] (`None`: from the name).
///
/// ```
/// use mmvt::index::IndexFormat;
/// use std::path::{Path, PathBuf};
///
/// let (p, f) = mmvt::writer::index_path(Path::new("calls.vcf.gz"), IndexFormat::Tbi, None, None)?;
/// assert_eq!((p, f), (PathBuf::from("calls.vcf.gz.tbi"), IndexFormat::Tbi));
/// let (p, f) = mmvt::writer::index_path(Path::new("calls.bcf"), IndexFormat::Tbi, None, None)?;
/// assert_eq!((p, f), (PathBuf::from("calls.bcf.csi"), IndexFormat::Csi));
/// # Ok::<(), anyhow::Error>(())
/// ```
///
/// # Errors
///
/// For stdout (`-`), and for output that would not be BGZF.
pub fn index_path(output: &Path, format: IndexFormat, bcf: Option<bool>, bgzf: Option<bool>) -> Result<(PathBuf, IndexFormat)> {
    let t = index_target(output, Some(format), bcf, bgzf)?.expect("asked for");
    Ok((t.path, t.format))
}

/// Creates `path` (`-` for stdout) and works out what to write there:
/// BCF or VCF (`bcf`, else from a `.bcf` name), and BGZF or not (`bgzf`,
/// else from a `.gz`/`.bgz` name; BCF is compressed unless `bgzf` is
/// `Some(false)`). Returns the file, BCF, BGZF, and the path if a file.
/// As htslib, a name with `##idx##` names the file before it (and the
/// index after it).
#[allow(clippy::type_complexity)]
pub(crate) fn open_output(
    path: &Path,
    bcf: Option<bool>,
    bgzf: Option<bool>,
) -> Result<(Box<dyn Write + Send>, bool, bool, Option<PathBuf>)> {
    if path.as_os_str() == "-" {
        let (bcf, bgzf) = output_kind(path, bcf, bgzf);
        return Ok((Box::new(io::stdout()), bcf, bgzf, None));
    }
    let path = &crate::index::otf::data_path(path);
    let (bcf, bgzf) = output_kind(path, bcf, bgzf);
    let f = std::fs::File::create(path).with_context(|| format!("cannot create {}", path.display()))?;
    Ok((Box::new(f), bcf, bgzf, Some(path.to_path_buf())))
}

/// What a [`Writer`] wrote.
#[derive(Clone, Debug, Default)]
pub struct Summary {
    /// records written
    pub records: u64,
    /// what normalisation did (all zero without a reference)
    pub norm: Stats,
    /// records that ended up before an earlier-starting one on the same
    /// sequence (moved further than the site window)
    pub out_of_order: u64,
    /// warnings under `CheckRef::Lenient { warn: true, .. }` (the first few)
    pub warnings: Vec<String>,
    /// the file written, if not stdout
    pub path: Option<PathBuf>,
    /// names the input header lacked, with the record that first used each
    /// (`chr1:23`): records were encoded with the header line htslib assumes
    /// ([`crate::bcf::Undeclared::header_line`]), which BCF output has in
    /// its header if a record written uses the name (VCF output, as
    /// bcftools', leaves the header as it was). Only names in records that
    /// were encoded are listed: a VCF line copied as it is to VCF output is
    /// not looked at.
    pub undeclared: Vec<(crate::bcf::Undeclared, String)>,
}

/// Writes a VCF. See the [module docs](self).
///
/// ```no_run
/// use mmvt::{Header, Record, Writer, WriterOpts};
/// use std::sync::Arc;
///
/// let reference = Arc::new(mmft::Indexed::require("hap1.fa")?);
/// let mut h = Header::new();
/// h.contigs_from(&reference)?;
/// let gt = h.std_format("GT")?;
/// h.sample("hap2")?;
/// let chr1 = h.contig_id("chr1").unwrap();
///
/// let opts = WriterOpts { reference: Some(reference), threads: 4, ..Default::default() };
/// let mut w = Writer::create("calls.vcf.gz", h, &opts)?;
/// let mut r = Record::new();
/// r.set_pos(chr1, 1001);
/// r.set_alleles(b"CAA", &[b"CA"])?; // left-aligned and trimmed on the way out
/// r.set_format(&[gt]);
/// r.gt(&[Some(0), Some(1)], true);
/// w.write(&r)?;
/// let summary = w.finish()?;
/// # Ok::<(), anyhow::Error>(())
/// ```
pub struct Writer {
    header: Header,
    norm: Option<Normaliser>,
    buf: SiteBuffer,
    out: Option<Sink>,
    line: Vec<u8>,
    normed: Vec<u8>,
    records: u64,
    path: Option<PathBuf>,
    /// BCF output: the header records are encoded against, and the encoder
    bcf: Option<(BcfHeader, Encoder)>,
    rec: Vec<u8>,
}

impl Writer {
    /// Creates `path` (`-` for stdout) and writes the header; with
    /// `opts.write_index`, the index is written beside it when finished.
    pub fn create(path: impl AsRef<Path>, header: Header, opts: &WriterOpts) -> Result<Writer> {
        let target = index_target(path.as_ref(), opts.write_index, opts.bcf, opts.bgzf)?;
        let (w, bcf, bgzf, p) = open_output(path.as_ref(), opts.bcf, opts.bgzf)?;
        let opts = WriterOpts { bcf: Some(bcf), ..opts.clone() };
        let mut wr = Writer::open(w, bgzf, header, &opts, target.as_ref())?;
        wr.path = p;
        Ok(wr)
    }

    /// Writes to `w` (BGZF if `bgzf`), starting with the header. With
    /// `opts.bcf` `Some(true)`, writes BCF (uncompressed unless `bgzf`).
    ///
    /// # Errors
    ///
    /// With `opts.write_index` (an index needs a file: [`Writer::create`]),
    /// or if the header can't be written.
    pub fn to_writer(w: Box<dyn Write + Send>, bgzf: bool, header: Header, opts: &WriterOpts) -> Result<Writer> {
        if opts.write_index.is_some() {
            bail!("an index is written beside a file: use Writer::create");
        }
        Writer::open(w, bgzf, header, opts, None)
    }

    fn open(w: Box<dyn Write + Send>, bgzf: bool, header: Header, opts: &WriterOpts, index: Option<&Target>) -> Result<Writer> {
        let norm = match &opts.reference {
            Some(r) => {
                check_lengths(&header, r)?;
                let mut n = Normaliser::new(Arc::clone(r), header.facts(), opts.check_ref)?;
                n.set_allele_case(opts.allele_case);
                Some(n)
            }
            None => None,
        };
        let (out, bcf) = if opts.bcf == Some(true) {
            let h = BcfHeader::parse(&header.to_bytes())?;
            let level = if bgzf { opts.level } else { 0 };
            let mut out = crate::bcf::sink(w, &h, opts.threads, level)?;
            out.index(index, Some(&h))?;
            (out, Some((h, Encoder::new())))
        } else {
            let mut out = Sink::new(w, bgzf, opts.threads, opts.level);
            out.index(index, None)?;
            out.write_all(&header.to_bytes())?;
            (out, None)
        };
        let mut buf = SiteBuffer::new(opts.site_window);
        if bcf.is_some() {
            buf = buf.without_newlines();
        }
        Ok(Writer {
            header,
            norm,
            buf,
            out: Some(out),
            line: Vec::with_capacity(256),
            normed: Vec::with_capacity(256),
            records: 0,
            path: None,
            bcf,
            rec: Vec::new(),
        })
    }

    /// The header.
    pub fn header(&self) -> &Header {
        &self.header
    }

    /// Writes a record (normalised first, if there is a reference).
    pub fn write(&mut self, rec: &Record) -> Result<()> {
        self.line.clear();
        rec.write_line(&self.header, &mut self.line)?;
        let line = std::mem::take(&mut self.line);
        let r = self.write_line(&line);
        self.line = line;
        r
    }

    /// Writes a VCF data line given as text (no newline), which must fit
    /// the header; it is normalised the same way.
    pub fn write_line(&mut self, line: &[u8]) -> Result<()> {
        let out = self.out.as_mut().expect("open until finish");
        self.records += 1;
        let Some(norm) = self.norm.as_mut() else {
            match &mut self.bcf {
                Some((h, enc)) => {
                    self.rec.clear();
                    enc.encode(h, line, &mut self.rec)?;
                    out.write_all(&self.rec)?;
                }
                None => {
                    out.write_all(line)?;
                    out.write_all(b"\n")?;
                }
            }
            return Ok(());
        };
        let step = norm.line(line, &mut self.normed)?;
        let chrom = &line[..memchr::memchr(b'\t', line).unwrap_or(line.len())];
        let text = match step.outcome {
            Outcome::Unchanged => line,
            Outcome::Changed => &self.normed,
            Outcome::Excluded => return Ok(()),
        };
        match &mut self.bcf {
            Some((h, enc)) => {
                self.rec.clear();
                enc.encode(h, text, &mut self.rec)?;
                self.buf.push(chrom, step.pos0, &self.rec, out)?;
            }
            None => self.buf.push(chrom, step.pos0, text, out)?,
        }
        Ok(())
    }

    /// Writes what is still held and closes the output (BGZF's end block).
    pub fn finish(mut self) -> Result<Summary> {
        let mut out = self.out.take().expect("open until finish");
        self.buf.finish(&mut out)?;
        out.finish().with_context(|| match &self.path {
            Some(p) => format!("cannot write {}", p.display()),
            None => "cannot write to stdout".to_string(),
        })?;
        let (norm, warnings) = match &mut self.norm {
            Some(n) => (n.stats, std::mem::take(&mut n.warnings)),
            None => (Stats::default(), Vec::new()),
        };
        let records = if self.norm.is_some() { self.buf.written } else { self.records };
        Ok(Summary { records, norm, out_of_order: self.buf.out_of_order, warnings, path: self.path.take(), undeclared: Vec::new() })
    }
}

/// Every header contig with a length must have that length in the
/// reference: a header from another assembly would normalise against the
/// wrong sequence.
fn check_lengths(h: &Header, r: &Indexed) -> Result<()> {
    for (name, len) in &h.contigs {
        if let (Some(l), Some(e)) = (len, r.entry(name.as_bytes()))
            && *l != e.len
        {
            bail!("contig {name} is {l} bp in the header but {} bp in the reference: is this the same assembly?", e.len);
        }
    }
    Ok(())
}
