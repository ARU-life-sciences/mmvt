//! Reading VCF, fast: records are views into the reader's buffer, split
//! into columns only when a column is asked for, with typed INFO and
//! FORMAT values, a genotype matrix filled in one pass, and a parallel
//! mode that reads chunks of records on several threads and hands the
//! results on in file order.
//!
//! ```
//! use mmvt::reader::{Genotypes, Reader, ReaderOpts};
//!
//! let vcf = concat!(
//!     "##fileformat=VCFv4.3\n",
//!     "##contig=<ID=chr1,length=1000>\n",
//!     "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n",
//!     "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n",
//!     "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\n",
//!     "chr1\t10\t.\tA\tC,G\t30\tPASS\tDP=12\tGT\t0/1\t1|2\n",
//! );
//! let mut r = Reader::from_reader(std::io::Cursor::new(vcf), &ReaderOpts::default())?;
//! let mut g = Genotypes::new();
//! while let Some(rec) = r.next()? {
//!     assert_eq!((rec.chrom(), rec.pos()), (&b"chr1"[..], 10));
//!     assert_eq!(rec.alts().collect::<Vec<_>>(), [b"C", b"G"]);
//!     assert_eq!(rec.info(b"DP").and_then(|i| i.int()), Some(12));
//!     rec.genotypes(&mut g)?;
//!     assert_eq!(g.sample(1).allele(1), Some(2));
//!     assert!(g.sample(1).phased(1));
//! }
//! # Ok::<(), anyhow::Error>(())
//! ```
//!
//! # What it reads, and how strictly
//!
//! mmvt reads what bcftools 1.25 reads, as htslib reads it: values htslib
//! reads as numbers are the same numbers here, its missing values are
//! missing, and the records it refuses are refused (with the line number).
//! So INFO numbers are read leniently (`DP=12abc` is 12, `DP=abc` is
//! missing), FORMAT numbers strictly (`DP=1.5` for an Integer is an error),
//! a tag the header does not define is a String, and a sample column that
//! stops early has the rest of its fields missing. Where mmvt differs:
//!
//! - empty lines are skipped (htslib refuses them);
//! - a header line starting with a single `#` is an error (htslib skips
//!   it);
//! - a GT left off the end of a sample column is missing (htslib reads the
//!   number -65);
//! - an empty FORMAT Float is missing (htslib reads 0, except in the last
//!   sample column);
//! - a NUL byte is an ordinary byte (htslib ends the line there);
//! - a genotype matrix much bigger than its line is refused (one sample of
//!   ploidy 100,000 among 10,000 samples).
//!
//! Checks are lazy: CHROM, POS and the number of columns are checked when
//! a record is read, everything else when it is asked for, so an error in
//! a column nobody reads goes unnoticed. `docs/reader.md` has the details.

mod bcf;
mod gt;
pub(crate) mod header;
pub(crate) mod parse;
mod record;
mod value;

pub use gt::{GT_END, Genotypes, Gt, gt_allele_of, gt_is_phased};
pub use record::{FormatField, InfoFields, RecordView, Sample, SampleFields, Samples};
pub use value::{Field, FieldFloats, FieldInts, Info, InfoFloats, InfoInts};

use crate::bcf::{BcfReader, format_record};
use crate::header::{FormatKey, Header, InfoKey, Number, Type};
use crate::text::VcfText;
use anyhow::{Context, Result, anyhow, bail};
use memchr::memchr;
use std::collections::HashMap;
use std::hash::{BuildHasherDefault, Hasher};
use std::io::Read;
use crate::region::{IndexedFile, Regions, Stream};
use std::ops::RangeInclusive;
use std::path::{Path, PathBuf};

/// How to read.
#[derive(Clone, Debug)]
pub struct ReaderOpts {
    /// threads for decompressing gzip/BGZF/zstd input (the parallel
    /// methods take their own number of workers)
    pub threads: usize,
    /// bytes per chunk of whole lines (the unit of work in parallel)
    pub chunk: usize,
}

impl Default for ReaderOpts {
    fn default() -> ReaderOpts {
        ReaderOpts { threads: 1, chunk: 1 << 20 }
    }
}

/// A VCF or BCF reader: the header, then one record at a time
/// ([`Reader::next`]), or chunks of records on several threads
/// ([`Reader::par_map`], [`Reader::par_chunks`]).
pub struct Reader {
    src: Source,
    meta: Meta,
    chunk: Vec<u8>,
    at: usize,
    line: u64,
    record: u64,
    cur: Cursor,
    /// for region queries: the file's path and how it was opened
    query: Option<Box<Queryable>>,
}

/// What a region query needs: the path, the threads and chunk size, and
/// once a query has been made, the file's index.
struct Queryable {
    path: PathBuf,
    threads: usize,
    chunk: usize,
    file: Option<Box<IndexedFile>>,
}

/// Where the records come from.
enum Source {
    Vcf(VcfText),
    Bcf(Box<BcfReader>),
    Region(Box<Stream>),
}

impl Source {
    /// The next chunk of whole lines (VCF) or whole records (BCF).
    fn next_chunk(&mut self) -> Result<Option<Vec<u8>>> {
        match self {
            Source::Vcf(t) => Ok(t.next_chunk()?),
            Source::Bcf(b) => b.next_chunk(),
            Source::Region(s) => match s.next_chunk()? {
                Some(c) => Ok(Some(c)),
                None => match s.failure().lock().unwrap().take() {
                    Some(msg) => Err(anyhow!(msg)),
                    None => Ok(None),
                },
            },
        }
    }
}

impl Reader {
    /// Opens `path` (`-` for stdin): VCF (plain, gzip, BGZF or zstd) or
    /// BCF (BGZF, or uncompressed), told apart by BCF's magic.
    pub fn open(path: impl AsRef<Path>, opts: &ReaderOpts) -> Result<Reader> {
        let path = path.as_ref();
        let what = if path.as_os_str() == "-" { "stdin".to_string() } else { path.display().to_string() };
        let (src, is_bcf) = crate::text::open_sniffed(path, opts.threads.max(1))?;
        let mut r = if is_bcf {
            let b = BcfReader::from_reader(src, opts.chunk).with_context(|| format!("cannot read {what}"))?;
            Reader::with_bcf(b).with_context(|| format!("cannot read the header of {what}"))?
        } else {
            let text = VcfText::from_reader(src, opts.chunk).with_context(|| format!("cannot read {what}"))?;
            Reader::with_text(text).with_context(|| format!("cannot read the header of {what}"))?
        };
        r.query = Some(Box::new(Queryable {
            path: path.to_path_buf(),
            threads: opts.threads.max(1),
            chunk: opts.chunk,
            file: None,
        }));
        Ok(r)
    }

    /// Reads VCF text, or BCF (uncompressed), from `src`.
    pub fn from_reader(src: impl Read + Send + 'static, opts: &ReaderOpts) -> Result<Reader> {
        let mut src: Box<dyn Read + Send> = Box::new(src);
        let mut head = [0u8; 3];
        let n = crate::bcf::read_full(&mut src, &mut head)?;
        let src: Box<dyn Read + Send> = Box::new(std::io::Cursor::new(head[..n].to_vec()).chain(src));
        if &head[..n] == b"BCF" {
            return Reader::with_bcf(BcfReader::from_reader(src, opts.chunk)?);
        }
        let text = VcfText::from_reader(src, opts.chunk)?;
        Reader::with_text(text)
    }

    fn with_text(text: VcfText) -> Result<Reader> {
        let parsed = header::parse(&text.meta, &text.columns)?;
        Ok(Reader {
            line: text.lines,
            src: Source::Vcf(text),
            meta: Meta::new(parsed),
            chunk: Vec::new(),
            at: 0,
            record: 0,
            cur: Cursor::default(),
            query: None,
        })
    }

    /// A BCF: its header is read as the reader reads the VCF header
    /// `bcftools view` writes for it, and its records' numbers are mapped
    /// to that header's keys.
    fn with_bcf(b: BcfReader) -> Result<Reader> {
        let hdr = b.header().dup()?;
        let meta_text = hdr.meta_text(false);
        let parsed = header::parse(&meta_text, &hdr.columns_text())?;
        let mut meta = Meta::new(parsed);
        let mut warnings = b.header().warnings().to_vec();
        warnings.append(&mut meta.warnings);
        meta.warnings = warnings;
        meta.bcf = Some(Box::new(bcf::BcfMeta::new(hdr, &meta)));
        // the lines of that VCF header
        let lines = memchr::memchr_iter(b'\n', &meta_text).count() as u64 + 1;
        Ok(Reader {
            src: Source::Bcf(Box::new(b)),
            meta,
            chunk: Vec::new(),
            at: 0,
            line: lines,
            record: 0,
            cur: Cursor::default(),
            query: None,
        })
    }

    /// Whether the input is BCF.
    pub fn is_bcf(&self) -> bool {
        self.meta.bcf.is_some()
    }

    /// Reads every BCF record through its VCF text, as the records the
    /// typed path cannot give exactly are read (a test hook: both must give
    /// the same).
    #[doc(hidden)]
    pub fn read_bcf_as_text(&mut self, yes: bool) {
        if let Some(b) = self.meta.bcf.as_mut() {
            b.as_text = yes;
        }
    }

    /// The header, as bcftools reads it (and writes it back with
    /// [`Header::to_bytes`]).
    pub fn header(&self) -> &Header {
        &self.meta.header
    }

    /// What htslib would warn about in the header: lines it drops, a second
    /// definition, a type it does not know.
    pub fn header_warnings(&self) -> &[String] {
        &self.meta.warnings
    }

    /// Lines read so far, header included. For BCF, the lines of the VCF
    /// `bcftools view` would write: its header's, then one per record.
    pub fn line_no(&self) -> u64 {
        self.line
    }

    /// From here on, reads only the records in `regions`, as `bcftools
    /// view -r REGIONS` picks them ([`crate::region`]): a comma-separated
    /// list of `CHR`, `CHR:POS`, `CHR:BEG-END` or `CHR:BEG-`, 1-based and
    /// inclusive. The file must have been opened with [`Reader::open`] and
    /// be BGZF with an index (`.csi`, or `.tbi` for VCF; found as htslib
    /// finds it). A later query replaces this one. Records already read
    /// are not affected, and line and record numbers go on counting from
    /// where they were (they no longer say where a record is in the file).
    ///
    /// Where bcftools stops part way (a region ending past 2^44, or before
    /// position 1), [`Reader::next`] gives the records before it and then
    /// the error.
    ///
    /// ```no_run
    /// # use mmvt::{Reader, ReaderOpts};
    /// let mut r = Reader::open("calls.bcf", &ReaderOpts::default())?; // with calls.bcf.csi
    /// r.query("chr2:1000-2000,chr1")?; // chr2's records, then chr1's
    /// while let Some(rec) = r.next()? {
    ///     println!("{}:{}", String::from_utf8_lossy(rec.chrom()), rec.pos());
    /// }
    /// # Ok::<(), anyhow::Error>(())
    /// ```
    pub fn query(&mut self, regions: &str) -> Result<()> {
        self.query_regions(&Regions::parse(regions)?)
    }

    /// [`Reader::query`] for one region: positions `range` (1-based,
    /// inclusive) of sequence `chrom`.
    pub fn query_range(&mut self, chrom: &str, range: RangeInclusive<u64>) -> Result<()> {
        let mut r = Regions::new();
        r.push(chrom, range);
        self.query_regions(&r)
    }

    /// [`Reader::query`] for regions built in code or read from a file
    /// ([`Regions::from_file`], as `bcftools view -R`), with their
    /// [`crate::region::Overlap`].
    pub fn query_regions(&mut self, regions: &Regions) -> Result<()> {
        let q = self.query.as_mut().ok_or_else(|| anyhow!("region queries need a file opened with Reader::open"))?;
        if q.file.is_none() {
            q.file = Some(Box::new(IndexedFile::open(&q.path)?));
        }
        let file = q.file.as_ref().expect("just opened");
        let stream = file.stream(regions, q.threads, q.chunk)?;
        self.src = Source::Region(Box::new(stream));
        self.chunk.clear();
        self.at = 0;
        Ok(())
    }

    /// What htslib warns about on opening the file for a query: an index
    /// older than the file. Empty before the first query.
    pub fn query_warnings(&self) -> &[String] {
        match self.query.as_ref().and_then(|q| q.file.as_ref()) {
            Some(f) => f.warnings(),
            None => &[],
        }
    }

    /// The next record; None at the end.
    #[allow(clippy::should_implement_trait)]
    pub fn next(&mut self) -> Result<Option<RecordView<'_>>> {
        if self.meta.bcf.is_some() {
            return self.next_bcf();
        }
        loop {
            if let Some((s, e)) = step(&self.chunk, &mut self.at, &mut self.line, &mut self.record) {
                return self.cur.view(&self.meta, &self.chunk[s..e], self.line, self.record).map(Some);
            }
            match self.src.next_chunk()? {
                Some(c) => {
                    self.chunk = c;
                    self.at = 0;
                }
                None => {
                    self.chunk.clear();
                    self.at = 0;
                    return Ok(None);
                }
            }
        }
    }

    fn next_bcf(&mut self) -> Result<Option<RecordView<'_>>> {
        loop {
            if let Some((s, e)) = step_bcf(&self.chunk, &mut self.at, &mut self.line, &mut self.record) {
                return self.cur.view_bcf(&self.meta, &mut self.chunk[s..e], self.line, self.record).map(Some);
            }
            match self.src.next_chunk()? {
                Some(c) => {
                    self.chunk = c;
                    self.at = 0;
                }
                None => {
                    self.chunk.clear();
                    self.at = 0;
                    return Ok(None);
                }
            }
        }
    }

    /// Runs `work` on each chunk of records, on one thread per state in
    /// `states`, and hands the results to `sink` in file order. The first
    /// error (reading, from `work` or from `sink`, in file order) stops it
    /// and is returned. Records already taken with [`Reader::next`] are not
    /// seen again. Returns the states.
    ///
    /// ```
    /// # use mmvt::reader::{Reader, ReaderOpts};
    /// # let vcf = "##fileformat=VCFv4.3\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n1\t5\t.\tA\tC\t.\t.\t.\n";
    /// let mut r = Reader::from_reader(std::io::Cursor::new(vcf), &ReaderOpts::default())?;
    /// let mut n = 0;
    /// r.par_chunks(vec![(); 4], |_, recs| {
    ///     let mut k = 0u64;
    ///     while let Some(_rec) = recs.next()? {
    ///         k += 1;
    ///     }
    ///     Ok(k)
    /// }, |k| { n += k; Ok(()) })?;
    /// assert_eq!(n, 1);
    /// # Ok::<(), anyhow::Error>(())
    /// ```
    pub fn par_chunks<S, R>(
        &mut self,
        states: Vec<S>,
        work: impl Fn(&mut S, &mut Records<'_>) -> Result<R> + Sync,
        sink: impl FnMut(R) -> Result<()>,
    ) -> Result<Vec<S>>
    where
        S: Send,
        R: Send,
    {
        let mut first = (self.at < self.chunk.len()).then(|| self.chunk[self.at..].to_vec());
        self.chunk.clear();
        self.at = 0;
        let (mut line, mut record) = (self.line, self.record);
        let is_bcf = self.meta.bcf.is_some();
        let src = &mut self.src;
        let meta = &self.meta;
        let mut next = || -> Result<Option<(Vec<u8>, u64, u64)>> {
            let chunk = match first.take() {
                Some(c) => c,
                None => match src.next_chunk()? {
                    Some(c) => c,
                    None => return Ok(None),
                },
            };
            let (l, r) = if is_bcf { count_bcf(&chunk) } else { count(&chunk) };
            let job = (chunk, line, record);
            line += l;
            record += r;
            Ok(Some(job))
        };
        let states = states.into_iter().map(|s| (s, Cursor::default())).collect();
        let states = crate::par::ordered_map(
            states,
            &mut next,
            |st: &mut (S, Cursor), (mut chunk, line, record): (Vec<u8>, u64, u64)| {
                let mut recs = Records { data: &mut chunk, at: 0, line, record, meta, cur: &mut st.1 };
                work(&mut st.0, &mut recs)
            },
            sink,
        )?;
        drop(next);
        self.line = line;
        self.record = record;
        Ok(states.into_iter().map(|(s, _)| s).collect())
    }

    /// Runs `work` on each record, on one thread per state in `states`,
    /// and hands the results to `sink` in file order (see
    /// [`Reader::par_chunks`]). On an error, every record before it has
    /// been through `sink`, as when reading on one thread. Returns the
    /// states.
    ///
    /// ```
    /// # use mmvt::reader::{Genotypes, Reader, ReaderOpts};
    /// # let vcf = "##fileformat=VCFv4.3\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts\n1\t5\t.\tA\tC\t.\t.\t.\tGT\t0/1\n";
    /// let mut r = Reader::from_reader(std::io::Cursor::new(vcf), &ReaderOpts::default())?;
    /// let mut alt = Vec::new();
    /// r.par_map(vec![Genotypes::new(); 4], |g, rec| {
    ///     rec.genotypes(g)?;
    ///     Ok(g.iter().filter_map(|gt| gt.count(1)).sum::<u32>())
    /// }, |n| { alt.push(n); Ok(()) })?;
    /// assert_eq!(alt, [1]);
    /// # Ok::<(), anyhow::Error>(())
    /// ```
    pub fn par_map<S, R>(
        &mut self,
        states: Vec<S>,
        work: impl Fn(&mut S, &RecordView<'_>) -> Result<R> + Sync,
        mut sink: impl FnMut(R) -> Result<()>,
    ) -> Result<Vec<S>>
    where
        S: Send,
        R: Send,
    {
        self.par_chunks(
            states,
            |s, recs| {
                // the results before an error are handed on, then the error
                let mut out = Vec::new();
                loop {
                    let r = match recs.next() {
                        Ok(Some(rec)) => work(s, &rec),
                        Ok(None) => return Ok((out, None)),
                        Err(e) => Err(e),
                    };
                    match r {
                        Ok(r) => out.push(r),
                        Err(e) => return Ok((out, Some(e))),
                    }
                }
            },
            |(out, err): (Vec<R>, Option<anyhow::Error>)| {
                for r in out {
                    sink(r)?;
                }
                err.map_or(Ok(()), Err)
            },
        )
    }
}

/// The records of one chunk, on a worker thread ([`Reader::par_chunks`]).
pub struct Records<'a> {
    data: &'a mut [u8],
    at: usize,
    line: u64,
    record: u64,
    meta: &'a Meta,
    cur: &'a mut Cursor,
}

impl<'a> Records<'a> {
    /// The next record of the chunk; None at its end.
    #[allow(clippy::should_implement_trait)]
    pub fn next(&mut self) -> Result<Option<RecordView<'_>>> {
        if self.meta.bcf.is_some() {
            return match step_bcf(self.data, &mut self.at, &mut self.line, &mut self.record) {
                Some((s, e)) => self.cur.view_bcf(self.meta, &mut self.data[s..e], self.line, self.record).map(Some),
                None => Ok(None),
            };
        }
        match step(self.data, &mut self.at, &mut self.line, &mut self.record) {
            Some((s, e)) => self.cur.view(self.meta, &self.data[s..e], self.line, self.record).map(Some),
            None => Ok(None),
        }
    }

    /// The header.
    pub fn header(&self) -> &'a Header {
        &self.meta.header
    }
}

/// The next line of `data` from `*at` that is not empty: where it starts
/// and ends, without its line break (`\r\n` or `\n`).
#[inline]
fn step(data: &[u8], at: &mut usize, line: &mut u64, record: &mut u64) -> Option<(usize, usize)> {
    while *at < data.len() {
        let start = *at;
        let n = memchr(b'\n', &data[start..]).unwrap_or(data.len() - start);
        *at = start + n + 1;
        *line += 1;
        let mut end = start + n;
        if end > start && data[end - 1] == b'\r' {
            end -= 1;
        }
        if end > start {
            *record += 1;
            return Some((start, end));
        }
    }
    None
}

/// The lines and records (lines that are not empty) of a chunk, as
/// [`step`] counts them.
fn count(data: &[u8]) -> (u64, u64) {
    let (mut lines, mut empty, mut start) = (0u64, 0u64, 0usize);
    let is_empty = |s: &[u8]| s.is_empty() || s == b"\r";
    for i in memchr::memchr_iter(b'\n', data) {
        lines += 1;
        empty += u64::from(is_empty(&data[start..i]));
        start = i + 1;
    }
    if start < data.len() {
        lines += 1;
        empty += u64::from(is_empty(&data[start..]));
    }
    (lines, lines - empty)
}

/// The next BCF record of `data` (whole records, as [`BcfReader`] hands
/// them out) from `*at`: where it starts and ends. A record counts as a
/// line too (of the VCF bcftools would write).
#[inline]
fn step_bcf(data: &[u8], at: &mut usize, line: &mut u64, record: &mut u64) -> Option<(usize, usize)> {
    let start = *at;
    let len = crate::bcf::record_len(data.get(start..)?)?;
    let end = start.checked_add(usize::try_from(len).ok()?)?;
    if end > data.len() {
        return None;
    }
    *at = end;
    *line += 1;
    *record += 1;
    Some((start, end))
}

/// The records of a BCF chunk (lines and records, as [`count`]).
fn count_bcf(data: &[u8]) -> (u64, u64) {
    let (mut at, mut lines, mut records) = (0, 0, 0);
    while step_bcf(data, &mut at, &mut lines, &mut records).is_some() {}
    (lines, records)
}

/// Where a record is, for messages: its line in VCF text, its number in a
/// BCF.
/// (One word: values carry it, and the text path is hot.)
#[derive(Clone, Copy, Debug)]
pub(crate) struct Loc(u64);

impl Loc {
    const BCF: u64 = 1 << 63;

    pub(crate) fn line(n: u64) -> Loc {
        Loc(n & !Loc::BCF)
    }

    pub(crate) fn record(n: u64) -> Loc {
        Loc(n | Loc::BCF)
    }
}

impl std::fmt::Display for Loc {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let n = self.0 & !Loc::BCF;
        if self.0 & Loc::BCF != 0 { write!(f, "record {n}") } else { write!(f, "line {n}") }
    }
}

/// A fast hash for the header's names (FxHash's mixing).
#[derive(Default, Clone, Copy)]
pub(crate) struct Fx(u64);

impl Hasher for Fx {
    #[inline]
    fn write(&mut self, bytes: &[u8]) {
        let mut h = self.0;
        let mut b = bytes;
        while b.len() >= 8 {
            let w = u64::from_le_bytes([b[0], b[1], b[2], b[3], b[4], b[5], b[6], b[7]]);
            h = (h.rotate_left(5) ^ w).wrapping_mul(0x517c_c1b7_2722_0a95);
            b = &b[8..];
        }
        let mut w = 0u64;
        for (i, &c) in b.iter().enumerate() {
            w |= (c as u64) << (8 * i);
        }
        self.0 = (h.rotate_left(5) ^ w ^ (bytes.len() as u64)).wrapping_mul(0x517c_c1b7_2722_0a95);
    }

    #[inline]
    fn write_usize(&mut self, _: usize) {
        // the length is mixed in by `write`
    }

    #[inline]
    fn finish(&self) -> u64 {
        self.0
    }
}

type FxMap<V> = HashMap<Box<[u8]>, V, BuildHasherDefault<Fx>>;

/// The header and the lookups records need, shared by every thread.
pub(crate) struct Meta {
    pub(crate) header: Header,
    pub(crate) v44: bool,
    pub(crate) n_samples: usize,
    warnings: Vec<String>,
    infos: FxMap<u32>,
    formats: FxMap<u32>,
    contigs: FxMap<u32>,
    /// for BCF: its dictionary and the maps to the header's keys
    pub(crate) bcf: Option<Box<bcf::BcfMeta>>,
}

impl Meta {
    fn new(p: header::Parsed) -> Meta {
        let h = p.header;
        let map = |names: &mut dyn Iterator<Item = &str>| -> FxMap<u32> {
            let mut m = FxMap::default();
            for (i, n) in names.enumerate() {
                m.entry(n.as_bytes().into()).or_insert(i as u32);
            }
            m
        };
        Meta {
            infos: map(&mut h.infos.iter().map(|d| d.id.as_str())),
            formats: map(&mut h.formats.iter().map(|d| d.id.as_str())),
            contigs: map(&mut h.contigs.iter().map(|c| c.0.as_str())),
            v44: p.version >= header::VCF44,
            n_samples: h.samples.len(),
            warnings: p.warnings,
            header: h,
            bcf: None,
        }
    }

    /// An INFO field, typed by its definition (String if there is none).
    #[inline]
    pub(crate) fn info_of<'a>(&'a self, name: &'a [u8], value: Option<&'a [u8]>) -> Info<'a> {
        match self.infos.get(name) {
            Some(&i) => {
                let d = &self.header.infos[i as usize];
                Info { name, key: Some(InfoKey(i)), value, ty: d.ty, number: d.number, bcf: None, k: 0 }
            }
            None => Info { name, key: None, value, ty: Type::String, number: Number::Count(1), bcf: None, k: 0 },
        }
    }
}

/// A FORMAT key of a FORMAT column.
#[derive(Clone, Debug)]
pub(crate) struct FmtKey {
    pub start: usize,
    pub end: usize,
    pub key: Option<FormatKey>,
    pub ty: Type,
    pub number: Number,
    /// a second copy, which htslib drops
    pub dup: bool,
}

/// A FORMAT column, read once and kept while records repeat it.
#[derive(Clone, Debug)]
pub(crate) struct Fmt {
    pub text: Vec<u8>,
    pub keys: Vec<FmtKey>,
    /// where GT is (if its type is String, as htslib needs)
    pub gt: Option<usize>,
    /// why htslib refuses it
    pub err: Option<String>,
}

/// htslib's limit on FORMAT keys in one record.
const MAX_FMT: usize = 255;

impl Fmt {
    fn parse(text: &[u8], meta: &Meta) -> Fmt {
        let mut f = Fmt { text: text.to_vec(), keys: Vec::new(), gt: None, err: None };
        if text == b"." {
            return f;
        }
        let mut start = 0;
        loop {
            let end = parse::find(b':', &text[start..]).map_or(text.len(), |i| start + i);
            let name = &text[start..end];
            if f.keys.len() == MAX_FMT {
                f.err = Some(format!("FORMAT has more than {MAX_FMT} keys, which htslib does not read"));
                break;
            }
            if name == b"." {
                f.err = Some("FORMAT key '.' is not a name".to_string());
                break;
            }
            let (key, ty, number) = match meta.formats.get(name) {
                Some(&i) => {
                    let d = &meta.header.formats[i as usize];
                    (Some(FormatKey(i)), d.ty, d.number)
                }
                None => (None, Type::String, Number::Count(1)),
            };
            let dup = f.keys.iter().any(|k| &text[k.start..k.end] == name);
            if !dup && name == b"GT" && ty == Type::String {
                f.gt = Some(f.keys.len());
            }
            f.keys.push(FmtKey { start, end, key, ty, number, dup });
            if end == text.len() {
                break;
            }
            start = end + 1;
        }
        f
    }
}

/// How many FORMAT columns a thread keeps.
const FMT_CACHE: usize = 8;

/// The FORMAT of a BCF record's samples, which keep their keys elsewhere.
pub(crate) static NO_FMT: Fmt = Fmt { text: Vec::new(), keys: Vec::new(), gt: None, err: None };

/// What a thread keeps from record to record.
#[derive(Default)]
pub(crate) struct Cursor {
    text: TextCursor,
    bcf: bcf::BcfCtx,
    /// a BCF record as VCF text, when it is read through its text
    slow: Vec<u8>,
}

/// For VCF text: the last CHROM's id and the FORMAT columns read.
#[derive(Default)]
struct TextCursor {
    chrom: Option<(Vec<u8>, Option<u32>)>,
    fmts: Vec<Fmt>,
    last: usize,
    evict: usize,
}

impl Cursor {
    #[inline]
    fn view<'a>(&'a mut self, meta: &'a Meta, line: &'a [u8], line_no: u64, record_no: u64) -> Result<RecordView<'a>> {
        self.text.view(meta, line, line_no, record_no)
    }

    /// A BCF record (`raw`, its bytes), read and checked as htslib reads
    /// it. Read from its values, or as the VCF text bcftools writes for it
    /// when its values would not give what that text gives. Most records
    /// take one walk ([`bcf::BcfCtx::fast`]); the rest, and every error,
    /// the general way.
    fn view_bcf<'a>(&'a mut self, meta: &'a Meta, raw: &'a mut [u8], line_no: u64, record_no: u64) -> Result<RecordView<'a>> {
        let bm = meta.bcf.as_deref().expect("a BCF");
        let Cursor { text, bcf, slow } = self;
        if bcf.fast(raw, bm, meta.n_samples).is_none() && bcf_general(bcf, slow, meta, raw, record_no)? {
            let slow: &'a Vec<u8> = slow;
            return text.view(meta, slow, line_no, record_no);
        }
        let raw: &'a [u8] = raw;
        let bcf: &'a bcf::BcfCtx = bcf;
        let rec = bcf.record(raw);
        let f = record::Fixed {
            ends: [0; 9],
            pos: (rec.pos() + 1) as u64,
            contig: usize::try_from(rec.rid()).ok().and_then(|r| bm.contig(r)),
        };
        Ok(RecordView { line: raw, f, meta, fmt: None, bcf: Some(bcf), line_no, record_no })
    }
}

/// A BCF record [`bcf::BcfCtx::fast`] does not take: read and checked as
/// htslib reads it, then kept in `bcf` to read from its values (false), or
/// formatted into `slow` as the VCF text bcftools writes for it (true).
/// Out of line, so the common record's code stays small.
#[cold]
#[inline(never)]
fn bcf_general(bcf: &mut bcf::BcfCtx, slow: &mut Vec<u8>, meta: &Meta, raw: &mut [u8], record_no: u64) -> Result<bool> {
    let bm = meta.bcf.as_deref().expect("a BCF");
    let rec = bcf.parse(raw, bm).map_err(|e| anyhow!("record {record_no}: {e:#}"))?;
    if rec.n_sample() != meta.n_samples {
        let chrom = usize::try_from(rec.rid()).ok().and_then(|r| bm.hdr.contig_name(r)).unwrap_or(b"");
        bail!(
            "record {record_no}: {}:{}: {} samples, but the header has {}",
            String::from_utf8_lossy(chrom),
            rec.pos() + 1,
            rec.n_sample(),
            meta.n_samples
        );
    }
    if bcf.fill(&rec, bm) || bm.as_text || bm.odd {
        slow.clear();
        format_record(&rec, &bm.hdr, slow).map_err(|e| anyhow!("record {record_no}: {e:#}"))?;
        return Ok(true);
    }
    bcf.set(&rec, bm);
    Ok(false)
}

impl TextCursor {
    #[inline]
    fn view<'a>(&'a mut self, meta: &'a Meta, line: &'a [u8], line_no: u64, record_no: u64) -> Result<RecordView<'a>> {
        let mut f = record::split_fixed(line).map_err(|e| {
            if meta.bcf.is_some() { anyhow!("record {record_no}: {e}") } else { anyhow!("line {line_no}: {e}") }
        })?;
        let chrom = &line[..f.ends[0]];
        f.contig = match &self.chrom {
            Some((c, id)) if c.as_slice() == chrom => *id,
            _ => {
                let id = meta.contigs.get(chrom).copied();
                self.chrom = Some((chrom.to_vec(), id));
                id
            }
        };
        let fmt = if meta.n_samples > 0 && f.has_format() {
            let text = &line[f.ends[7] + 1..f.ends[8]];
            let i = if self.fmts.get(self.last).is_some_and(|x| x.text == text) {
                self.last
            } else if let Some(i) = self.fmts.iter().position(|x| x.text == text) {
                i
            } else if self.fmts.len() < FMT_CACHE {
                self.fmts.push(Fmt::parse(text, meta));
                self.fmts.len() - 1
            } else {
                let i = self.evict;
                self.evict = (self.evict + 1) % FMT_CACHE;
                self.fmts[i] = Fmt::parse(text, meta);
                i
            };
            self.last = i;
            Some(&self.fmts[i])
        } else {
            None
        };
        Ok(RecordView { line, f, meta, fmt, bcf: None, line_no, record_no })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn lines_and_records_counted_as_read() {
        for data in [&b"a\n\nb\r\n\r\nc"[..], b"\n", b"\r", b"a", b"a\n", b"\n\n\na\r\n", b""] {
            let (mut at, mut line, mut record) = (0, 0, 0);
            while step(data, &mut at, &mut line, &mut record).is_some() {}
            assert_eq!(count(data), (line, record), "{data:?}");
        }
    }
}
