//! Times `mmvt::Reader` on VCF or BCF (dev/bench/reader.sh runs it beside
//! bcftools):
//!
//! ```text
//! reader_bench count|fields|gt FILE [-j N]
//! ```
//!
//! - `count`: records only (lines split into the fixed columns, POS read);
//! - `fields`: every field of every record typed: CHROM, POS, ID, REF,
//!   ALT, QUAL, FILTER, every INFO value as its type, every FORMAT value of
//!   every sample as its type (strings through `str()`), GT through the
//!   genotype matrix;
//! - `gt`: the genotype matrix of every record, and the ALT allele count
//!   per record from it.
//!
//! With `-j N` (N > 1) the records are read on N threads
//! (`Reader::par_chunks`), and gzip/BGZF input is decompressed on N
//! threads. Prints the records and a checksum, so nothing is optimised
//! away and runs can be compared.

use anyhow::{Result, bail};
use mmvt::reader::{Genotypes, Records, RecordView};
use mmvt::{Reader, ReaderOpts, Type};
use std::time::Instant;

#[derive(Default, Clone, Copy)]
struct Sum {
    records: u64,
    check: u64,
}

impl Sum {
    fn add(&mut self, o: Sum) {
        self.records += o.records;
        self.check = self.check.wrapping_add(o.check);
    }
}

fn mix(a: u64, b: u64) -> u64 {
    (a ^ b).wrapping_mul(0x9e37_79b9_7f4a_7c15).rotate_left(17)
}

fn fields(v: &RecordView<'_>, g: &mut Genotypes) -> Result<u64> {
    let mut c = mix(v.pos(), v.contig_id().map_or(u64::MAX, u64::from));
    c = mix(c, v.chrom().len() as u64 + v.id().len() as u64 + v.ref_allele().len() as u64);
    for a in v.alts() {
        c = mix(c, a.len() as u64);
    }
    c = mix(c, v.qual().map_or(0, |q| q.to_bits() as u64));
    for f in v.filters() {
        c = mix(c, f.len() as u64);
    }
    for f in v.info_fields() {
        match f.ty() {
            Type::Integer => {
                for x in f.ints() {
                    c = mix(c, x.map_or(1, |x| x as u64));
                }
            }
            Type::Float => {
                for x in f.floats() {
                    c = mix(c, x.map_or(1, |x| x.to_bits() as u64));
                }
            }
            // a Flag (no str()) is there or not
            _ => c = mix(c, f.str().or(f.raw()).map_or(0, |s| s.len() as u64)),
        }
    }
    if v.genotypes(g)? {
        for &x in g.raw() {
            c = mix(c, x as u64);
        }
    }
    for s in v.samples()? {
        for f in s.fields() {
            match f.ty() {
                Type::Integer => {
                    for x in f.ints() {
                        c = mix(c, x?.map_or(1, |x| x as u64));
                    }
                }
                Type::Float => {
                    for x in f.floats() {
                        c = mix(c, x?.map_or(1, |x| x.to_bits() as u64));
                    }
                }
                _ if f.name() == b"GT" => {}
                _ => c = mix(c, f.str().unwrap_or(f.raw()).len() as u64),
            }
        }
    }
    Ok(c)
}

fn gt(v: &RecordView<'_>, g: &mut Genotypes) -> Result<u64> {
    if !v.genotypes(g)? {
        return Ok(0);
    }
    // ALT alleles called in this record
    let mut alt = 0u64;
    for &x in g.raw() {
        alt += u64::from(x > 3 && x != mmvt::reader::GT_END);
    }
    Ok(alt)
}

fn run_chunk(mode: &str, g: &mut Genotypes, recs: &mut Records<'_>) -> Result<Sum> {
    let mut s = Sum::default();
    while let Some(v) = recs.next()? {
        s.records += 1;
        let c = match mode {
            "count" => v.pos(),
            "fields" => fields(&v, g)?,
            _ => gt(&v, g)?,
        };
        s.check = s.check.wrapping_add(c);
    }
    Ok(s)
}

fn main() -> Result<()> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let [mode, path, rest @ ..] = args.as_slice() else { bail!("usage: reader_bench count|fields|gt FILE [-j N]") };
    if !matches!(mode.as_str(), "count" | "fields" | "gt") {
        bail!("unknown mode {mode}");
    }
    let threads: usize = match rest {
        [j, n] if j == "-j" => n.parse()?,
        _ => 1,
    };
    let t0 = Instant::now();
    let mut r = Reader::open(path, &ReaderOpts { threads: threads.max(1), chunk: 1 << 20 })?;
    let mut total = Sum::default();
    if threads <= 1 {
        let mut g = Genotypes::new();
        while let Some(v) = r.next()? {
            total.records += 1;
            let c = match mode.as_str() {
                "count" => v.pos(),
                "fields" => fields(&v, &mut g)?,
                _ => gt(&v, &mut g)?,
            };
            total.check = total.check.wrapping_add(c);
        }
    } else {
        r.par_chunks(vec![Genotypes::new(); threads], |g, recs| run_chunk(mode, g, recs), |s| {
            total.add(s);
            Ok(())
        })?;
    }
    println!("{mode}\t{}\t{:016x}\t{:.2}s", total.records, total.check, t0.elapsed().as_secs_f64());
    Ok(())
}
