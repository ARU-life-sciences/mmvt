//! Random records across a real genome, for benchmarks (dev/bench):
//!
//! ```text
//! bench_vcf REF.fa OUT.vcf[.gz] [--records 10000000] [--samples 2] [--seed 1] [--threads 8] [--normalise]
//! ```
//!
//! Mostly SNPs; indels of 1 to 10 bp, half of them written at the right
//! end of a repeat (so normalisation moves them); padded and complex
//! alleles; multiallelics; QUAL, INFO DP/AF and FORMAT GT:DP:GQ. Written
//! by mmvt's Writer (normalised against REF with --normalise), and timed:
//! the records per second go to stderr.

use anyhow::{Context, Result, bail};
use mmvt::{Header, Record, Writer, WriterOpts};
use std::sync::Arc;
use std::time::Instant;

struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545_F491_4F6C_DD1D)
    }
    fn below(&mut self, n: u64) -> u64 {
        self.next() % n.max(1)
    }
    fn base(&mut self) -> u8 {
        b"ACGT"[self.below(4) as usize]
    }
}

fn up(c: u8) -> u8 {
    match c.to_ascii_uppercase() {
        b'R' | b'W' | b'M' | b'D' | b'H' | b'V' => b'A',
        b'Y' | b'S' | b'B' => b'C',
        b'K' => b'G',
        u => u,
    }
}

fn main() -> Result<()> {
    let mut args = std::env::args().skip(1);
    let (Some(fa), Some(out)) = (args.next(), args.next()) else {
        bail!("usage: bench_vcf REF.fa OUT.vcf[.gz] [--records N] [--samples N] [--seed N] [--threads N] [--normalise]");
    };
    let (mut records, mut samples, mut seed, mut threads, mut normalise) = (10_000_000u64, 2usize, 1u64, 8usize, false);
    while let Some(a) = args.next() {
        match a.as_str() {
            "--records" => records = args.next().context("--records N")?.parse()?,
            "--samples" => samples = args.next().context("--samples N")?.parse()?,
            "--seed" => seed = args.next().context("--seed N")?.parse()?,
            "--threads" => threads = args.next().context("--threads N")?.parse()?,
            "--normalise" => normalise = true,
            _ => bail!("unknown argument {a}"),
        }
    }
    let mut r = Rng(seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1);
    let reference = Arc::new(mmft::Indexed::open_or_build(&fa, threads)?.context("the reference must be plain FASTA or BGZF")?);
    let mut h = Header::new();
    h.contigs_from(&reference)?;
    let dp = h.std_info("DP")?;
    let af = h.std_info("AF")?;
    let gt = h.std_format("GT")?;
    let fdp = h.std_format("DP")?;
    let gq = h.std_format("GQ")?;
    for i in 0..samples {
        h.sample(&format!("s{}", i + 1))?;
    }
    let opts = WriterOpts { reference: normalise.then(|| Arc::clone(&reference)), threads, ..WriterOpts::default() };
    let mut w = Writer::create(&out, h.clone(), &opts)?;
    let total: u64 = reference.fai.entries.iter().map(|e| e.len).sum();
    let mut f = reference.fetcher()?;
    let mut seq = Vec::new();
    let mut rec = Record::new();
    let t0 = Instant::now();
    let mut written = 0u64;
    for e in &reference.fai.entries {
        let n = (records as u128 * e.len as u128 / total as u128) as u64;
        if n == 0 || e.len < 100 {
            continue;
        }
        seq.clear();
        f.fetch(e, 0, e.len, &mut seq)?;
        let tid = h.contig_id(std::str::from_utf8(&e.name)?).context("in the header")?;
        let gap = (e.len / n).max(1) * 2;
        let mut i = 1 + r.below(gap) as usize;
        while i + 40 < seq.len() {
            if !matches!(up(seq[i]), b'A' | b'C' | b'G' | b'T') {
                i += 1 + r.below(gap) as usize;
                continue;
            }
            let refb = up(seq[i]);
            let kind = r.below(100);
            let (mut refa, mut alts): (Vec<u8>, Vec<Vec<u8>>) = (vec![refb], Vec::new());
            let mut p = i;
            match kind {
                0..=74 => {
                    let mut b = r.base();
                    while b == refb {
                        b = r.base();
                    }
                    alts.push(vec![b]);
                }
                75..=84 => {
                    let k = 1 + r.below(10) as usize;
                    refa = seq[i..=i + k].iter().map(|&c| up(c)).collect();
                    alts.push(vec![refb]);
                }
                85..=94 => {
                    let k = 1 + r.below(10) as usize;
                    let a = if r.below(2) == 0 {
                        // a copy of the bases that follow, written at the right end
                        // of the copy: normalisation moves it left
                        p = i + k;
                        refa = vec![up(seq[p])];
                        std::iter::once(refa[0]).chain(seq[i + 1..=i + k].iter().map(|&c| up(c))).collect()
                    } else {
                        std::iter::once(refb).chain((0..k).map(|_| r.base())).collect()
                    };
                    alts.push(a);
                }
                95..=97 => {
                    // padded: shared bases on both sides
                    refa = seq[i..i + 4].iter().map(|&c| up(c)).collect();
                    let mut a = refa.clone();
                    a.insert(2, r.base());
                    alts.push(a);
                }
                _ => {
                    refa = seq[i..i + 3].iter().map(|&c| up(c)).collect();
                    alts.push(vec![refa[0]]);
                    let mut b = r.base();
                    while b == refb {
                        b = r.base();
                    }
                    alts.push([&[b][..], &refa[1..]].concat());
                }
            }
            if refa.iter().any(|&c| !matches!(c, b'A' | b'C' | b'G' | b'T' | b'N')) {
                i += 1 + r.below(gap) as usize;
                continue;
            }
            let alt_refs: Vec<&[u8]> = alts.iter().map(|a| a.as_slice()).collect();
            rec.clear();
            rec.set_pos(tid, p as u64 + 1);
            rec.set_alleles(&refa, &alt_refs)?;
            rec.set_qual(Some((r.below(100_000) as f32) / 100.0));
            rec.pass();
            rec.info_int(dp, r.below(200) as i32);
            let v: Vec<f32> = alts.iter().map(|_| (r.below(1000) as f32) / 999.0).collect();
            rec.info_floats(af, &v);
            rec.set_format(&[gt, fdp, gq]);
            for _ in 0..samples {
                let na = alts.len() as u64 + 1;
                rec.gt(&[Some(r.below(na) as u32), Some(r.below(na) as u32)], r.below(2) == 0);
                rec.fmt_int(r.below(100) as i32);
                rec.fmt_int(r.below(99) as i32);
            }
            w.write(&rec)?;
            written += 1;
            i = p + 1 + r.below(gap) as usize;
        }
    }
    let s = w.finish()?;
    let secs = t0.elapsed().as_secs_f64();
    eprintln!(
        "bench_vcf: {written} records ({} realigned) in {secs:.2} s: {:.0} records/s (normalise={normalise}, threads={threads})",
        s.norm.changed,
        written as f64 / secs
    );
    Ok(())
}
