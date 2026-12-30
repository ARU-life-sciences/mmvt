//! Writing a VCF: the header, then records, normalised against the
//! reference if one is given (and put back in order as bcftools does), to
//! plain text or BGZF (mm-io's parallel writer), or to BCF as htslib writes
//! it.

use crate::bcf::{BcfHeader, Encoder};
use crate::header::Header;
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
        }
    }
}

/// Plain text or BGZF.
pub(crate) enum Sink {
    Plain(BufWriter<Box<dyn Write + Send>>),
    Bgzf(mmio::bgzf::ParWriter),
}

impl Sink {
    pub(crate) fn new(w: Box<dyn Write + Send>, bgzf: bool, threads: usize, level: u32) -> Sink {
        if bgzf {
            Sink::Bgzf(mmio::bgzf::ParWriter::new(w, threads.max(1), level))
        } else {
            Sink::Plain(BufWriter::with_capacity(1 << 17, w))
        }
    }

    pub(crate) fn finish(self) -> io::Result<()> {
        match self {
            Sink::Plain(mut w) => w.flush(),
            Sink::Bgzf(mut w) => w.finish(),
        }
    }
}

impl Write for Sink {
    #[inline]
    fn write(&mut self, b: &[u8]) -> io::Result<usize> {
        match self {
            Sink::Plain(w) => w.write(b),
            Sink::Bgzf(w) => w.write(b),
        }
    }
    #[inline]
    fn write_all(&mut self, b: &[u8]) -> io::Result<()> {
        match self {
            Sink::Plain(w) => w.write_all(b),
            Sink::Bgzf(w) => w.write_all(b),
        }
    }
    fn flush(&mut self) -> io::Result<()> {
        match self {
            Sink::Plain(w) => w.flush(),
            Sink::Bgzf(w) => w.flush(),
        }
    }
}

/// Whether a name asks for BGZF (`.gz`, `.bgz`).
pub fn is_bgzf_name(p: &Path) -> bool {
    let n = p.to_string_lossy().to_ascii_lowercase();
    n.ends_with(".gz") || n.ends_with(".bgz")
}

/// Creates `path` (`-` for stdout) and works out what to write there:
/// BCF or VCF (`bcf`, else from a `.bcf` name), and BGZF or not (`bgzf`,
/// else from a `.gz`/`.bgz` name; BCF is compressed unless `bgzf` is
/// `Some(false)`). Returns the file, BCF, BGZF, and the path if a file.
#[allow(clippy::type_complexity)]
pub(crate) fn open_output(
    path: &Path,
    bcf: Option<bool>,
    bgzf: Option<bool>,
) -> Result<(Box<dyn Write + Send>, bool, bool, Option<PathBuf>)> {
    if path.as_os_str() == "-" {
        let bcf = bcf.unwrap_or(false);
        return Ok((Box::new(io::stdout()), bcf, bgzf.unwrap_or(bcf), None));
    }
    let f = std::fs::File::create(path).with_context(|| format!("cannot create {}", path.display()))?;
    let bcf = bcf.unwrap_or_else(|| crate::bcf::is_bcf_name(path));
    let bgzf = bgzf.unwrap_or_else(|| bcf || is_bgzf_name(path));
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
    /// Creates `path` (`-` for stdout) and writes the header.
    pub fn create(path: impl AsRef<Path>, header: Header, opts: &WriterOpts) -> Result<Writer> {
        let (w, bcf, bgzf, p) = open_output(path.as_ref(), opts.bcf, opts.bgzf)?;
        let opts = WriterOpts { bcf: Some(bcf), ..opts.clone() };
        let mut wr = Writer::to_writer(w, bgzf, header, &opts)?;
        wr.path = p;
        Ok(wr)
    }

    /// Writes to `w` (BGZF if `bgzf`), starting with the header. With
    /// `opts.bcf` `Some(true)`, writes BCF (uncompressed unless `bgzf`).
    pub fn to_writer(w: Box<dyn Write + Send>, bgzf: bool, header: Header, opts: &WriterOpts) -> Result<Writer> {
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
            (crate::bcf::sink(w, &h, opts.threads, level)?, Some((h, Encoder::new())))
        } else {
            let mut out = Sink::new(w, bgzf, opts.threads, opts.level);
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
