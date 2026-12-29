//! Prints what `mmvt::Reader` reads, for comparing with bcftools 1.25:
//!
//! ```text
//! reader_check view FILE [-j N]    # = bcftools view --no-version FILE
//! reader_check query FILE [-j N]   # = bcftools query -f "$(reader_check format FILE)" FILE
//! reader_check format FILE         # the query format
//! reader_check raw FILE [-j N]     # every text accessor of each record
//! ```
//!
//! FILE is VCF or BCF. For a BCF, every mode must print what it prints for
//! the VCF `bcftools view` writes from it; `--bcf-text` reads every BCF
//! record through its VCF text (as the reader reads the records its typed
//! path cannot give exactly), which must not change the output either.
//!
//! `view` copies every field through its typed accessor into a `Record`
//! and writes that; `query` prints the typed values. Both take GT from the
//! genotype matrix and from each sample, and stop if the two differ. With
//! `-j N` the records are read on N threads (`Reader::par_map`); the
//! output must not change.

#[path = "../tests/support/reader_copy.rs"]
mod copy;

use anyhow::{Result, bail};
use mmvt::reader::Genotypes;
use mmvt::{Reader, ReaderOpts};
use std::io::Write;
use std::path::PathBuf;

fn main() {
    if let Err(e) = run() {
        eprintln!("reader_check: {e:#}");
        std::process::exit(1);
    }
}

fn run() -> Result<()> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let (mode, path) = match args.as_slice() {
        [m, p, ..] => (m.as_str(), PathBuf::from(p)),
        _ => bail!("usage: reader_check view|query|format|raw FILE [-j N] [--bcf-text]"),
    };
    let as_text = args.iter().any(|a| a == "--bcf-text");
    let threads: usize = match args.iter().position(|a| a == "-j") {
        Some(i) => args.get(i + 1).map_or(Ok(1), |x| x.parse())?,
        None => 1,
    };
    let opts = ReaderOpts { threads: threads.max(1), ..ReaderOpts::default() };
    let stdout = std::io::stdout();
    let mut out = std::io::BufWriter::with_capacity(1 << 20, stdout.lock());
    match mode {
        "format" => {
            let r = Reader::open(&path, &opts)?;
            out.write_all(copy::query_format(r.header()).as_bytes())?;
        }
        "view" => {
            let wh = copy::writing_header(&path)?;
            let mut r = Reader::open(&path, &opts)?;
            r.read_bcf_as_text(as_text);
            out.write_all(&r.header().to_bytes())?;
            let states: Vec<copy::Copier> = (0..threads.max(1)).map(|_| copy::Copier::new(wh.clone())).collect();
            r.par_map(
                states,
                |c, v| {
                    let mut line = Vec::new();
                    c.line(v, &mut line)?;
                    line.push(b'\n');
                    Ok(line)
                },
                |line| Ok(out.write_all(&line)?),
            )?;
        }
        "raw" => {
            let mut r = Reader::open(&path, &opts)?;
            r.read_bcf_as_text(as_text);
            r.par_map(
                vec![(); threads.max(1)],
                |_, v| {
                    let mut line = Vec::new();
                    copy::raw_line(v, &mut line)?;
                    Ok(line)
                },
                |line| Ok(out.write_all(&line)?),
            )?;
        }
        "query" => {
            let mut r = Reader::open(&path, &opts)?;
            r.read_bcf_as_text(as_text);
            let states: Vec<(Genotypes, Vec<i32>)> = (0..threads.max(1)).map(|_| (Genotypes::new(), Vec::new())).collect();
            r.par_map(
                states,
                |(g, one), v| {
                    let mut line = Vec::new();
                    copy::query_line(v, g, one, &mut line)?;
                    Ok(line)
                },
                |line| Ok(out.write_all(&line)?),
            )?;
        }
        m => bail!("unknown mode {m}"),
    }
    out.flush()?;
    Ok(())
}
