//! `mmvt norm` as a library call: a VCF file normalised against a
//! reference, on several threads, output byte for byte as `bcftools norm -f
//! REF --no-version` writes it.

use crate::norm::{AlleleCase, CheckRef, Facts, Normaliser, Outcome, Stats};
use crate::sort::SiteBuffer;
use crate::text::{VcfText, lines};
use crate::writer::{Sink, Summary, is_bgzf_name};
use anyhow::{Context, Result};
use mmft::Indexed;
use std::io::Write;
use std::path::{Path, PathBuf};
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
    /// BGZF output: `None` decides from the output name
    pub bgzf: Option<bool>,
    /// BGZF level
    pub level: u32,
    /// a line to add as the last meta line (the `##mm=` provenance record)
    pub provenance: Option<String>,
    /// bytes per chunk of lines handed to a thread
    pub chunk: usize,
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
            provenance: None,
            chunk: 1 << 20,
        }
    }
}

/// One line of a normalised chunk: where its bytes are (in the chunk, or in
/// the chunk's output for a changed line) and where it now starts.
struct Item {
    start: u32,
    end: u32,
    changed: bool,
    chrom_len: u32,
    pos0: i64,
}

struct Done {
    chunk: Vec<u8>,
    out: Vec<u8>,
    items: Vec<Item>,
}

struct Worker {
    norm: Normaliser,
    scratch: Vec<u8>,
}

/// Normalises `input` (`-` for stdin) against `reference` into `output`
/// (`-` for stdout).
pub fn normalise_file(input: &Path, reference: Arc<Indexed>, output: &Path, opts: &NormOpts) -> Result<Summary> {
    let threads = opts.threads.max(1);
    let mut vcf = VcfText::open(input, threads, opts.chunk)?;
    let facts = Facts::from_header(&vcf.meta);
    let (w, bgzf, path): (Box<dyn Write + Send>, bool, Option<PathBuf>) = if output.as_os_str() == "-" {
        (Box::new(std::io::stdout()), opts.bgzf.unwrap_or(false), None)
    } else {
        let f = std::fs::File::create(output).with_context(|| format!("cannot create {}", output.display()))?;
        (Box::new(f), opts.bgzf.unwrap_or_else(|| is_bgzf_name(output)), Some(output.to_path_buf()))
    };
    let mut out = Sink::new(w, bgzf, threads, opts.level);
    out.write_all(&vcf.meta)?;
    if let Some(p) = &opts.provenance {
        out.write_all(p.trim_end_matches('\n').as_bytes())?;
        out.write_all(b"\n")?;
    }
    out.write_all(&vcf.columns)?;

    let mut first = Normaliser::new(reference, facts, opts.check_ref)?;
    first.set_allele_case(opts.allele_case);
    let mut workers = Vec::with_capacity(threads);
    for _ in 1..threads {
        workers.push(Worker { norm: first.fork()?, scratch: Vec::new() });
    }
    workers.push(Worker { norm: first, scratch: Vec::new() });

    let mut buf = SiteBuffer::new(opts.site_window);
    let progress = mmio::log::progress("normalising", None, mmio::log::Unit::Count("lines"));
    let workers = crate::par::ordered_map(
        workers,
        || Ok(vcf.next_chunk()?),
        |w: &mut Worker, chunk: Vec<u8>| -> Result<Done> {
            let mut out = Vec::new();
            let mut items = Vec::new();
            let base = chunk.as_ptr() as usize;
            for line in lines(&chunk) {
                let step = w.norm.line(line, &mut w.scratch)?;
                let chrom_len = memchr::memchr(b'\t', line).unwrap_or(line.len()) as u32;
                match step.outcome {
                    Outcome::Excluded => {}
                    Outcome::Unchanged => {
                        let start = (line.as_ptr() as usize - base) as u32;
                        items.push(Item { start, end: start + line.len() as u32, changed: false, chrom_len, pos0: step.pos0 });
                    }
                    Outcome::Changed => {
                        let start = out.len() as u32;
                        out.extend_from_slice(&w.scratch);
                        items.push(Item { start, end: out.len() as u32, changed: true, chrom_len, pos0: step.pos0 });
                    }
                }
            }
            Ok(Done { chunk, out, items })
        },
        |d: Done| {
            let n = lines(&d.chunk).count() as u64;
            for it in &d.items {
                let src = if it.changed { &d.out } else { &d.chunk };
                let line = &src[it.start as usize..it.end as usize];
                buf.push(&line[..it.chrom_len as usize], it.pos0, line, &mut out)?;
            }
            progress.add(n);
            Ok(())
        },
    )
    .with_context(|| if input.as_os_str() == "-" { "stdin".to_string() } else { input.display().to_string() })?;
    progress.finish();
    buf.finish(&mut out)?;
    out.finish().with_context(|| match &path {
        Some(p) => format!("cannot write {}", p.display()),
        None => "cannot write to stdout".to_string(),
    })?;
    let mut norm = Stats::default();
    let mut warnings = Vec::new();
    for w in workers {
        norm += w.norm.stats;
        warnings.extend(w.norm.warnings);
    }
    Ok(Summary { records: buf.written, norm, out_of_order: buf.out_of_order, warnings, path })
}
