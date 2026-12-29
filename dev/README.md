# dev: checks and benchmarks against bcftools

`cargo test` covers the committed fixtures (`tests/golden.rs`, `tests/cli.rs`). The scripts here
run against bcftools itself, at a scale that needs a cluster job. Both expect bcftools 1.25: give
its path in `BCFTOOLS` (default: `bcftools` on PATH). There is no farm module for 1.25; build it
from the release tarball (`./configure --disable-libcurl --disable-bz2 --disable-lzma --disable-gcs
--disable-s3; make`).

## golden/run.sh: mmvt against bcftools on generated data

```sh
cargo build --release --bin mmvt --example gen_vcf
BCFTOOLS=/path/to/bcftools-1.25/bcftools dev/golden/run.sh 1 100   # KEEP=1 keeps failing seeds
```

Each seed makes a genome and a VCF with `examples/gen_vcf` (`tests/common/synth.rs`: repeats up to
400 bp, N runs, IUPAC codes, soft masking, SVs, single and mate breakends, gVCF, lowercase alleles;
`--bad` adds bad REF and ALT), then compares `mmvt norm` with `bcftools norm` under
`-c e|w|x|wx|c|C|wc|xC` and `-w 0|10|50|1000`, at 1 and 4 threads, plain, BGZF and stdin, and
checks the writer's output with `bcftools view`. It prints `N checks, M differ`. For a sweep, copy
the binaries somewhere fixed (BCFTOOLS=, MMVT=, GEN=) and run seeds as an LSF array, with
`TMPDIR=/tmp` (100 seeds take 2 minutes on node-local disk). Seeds 1 to 2000 (20 jobs of 100)
against bcftools 1.25: 142,070 checks, 0 differ.

## bench/run.sh: timings on a real genome

```sh
cargo build --release --bin mmvt --example bench_vcf
export BCFTOOLS=/path/to/bcftools-1.25/bcftools
dev/bench/run.sh GENOME.fa.gz WORKDIR 10000000   # in a 16-core job
dev/bench/mem.sh WORKDIR target/release/mmvt     # peak anonymous vs file-backed memory
```

`examples/bench_vcf` writes random records across the genome (SNPs, indels half of which sit at the
right end of a repeat, multiallelics, two samples) through mmvt's Writer. `run.sh` times bcftools
and mmvt three times each, takes medians, and compares every output with bcftools' byte for byte.
Results: `bench/results/`. Delete WORKDIR afterwards (about 6 GB for 10M records).

## golden/bcf.sh: BCF against bcftools on generated data

```sh
cargo build --release --bin mmvt --example gen_vcf
BCFTOOLS=/path/to/bcftools-1.25/bcftools dev/golden/bcf.sh 1 100   # KEEP=1 keeps failing seeds
```

Each seed makes four sets with `gen_vcf --bcf`: plain, `--bad`, `--rich` (INFO and FORMAT fields of
every type and number, edge values and odd spellings, 0 to 40 samples, mixed ploidy and phasing,
samples leaving fields out) and `--rich --bad`. It checks the Writer's BCF against `bcftools view
-Ou` and `norm -Ou`; BCF in (`-Ob` and `-Ou`) against `bcftools norm` under every `-c` mode, at 1
to 4 threads, on stdin and at `-w 0|10|50`, with VCF, `-O u` (byte for byte) and `-O b` (after
decompression) out; VCF in, BCF out; `bcftools view` reading mmvt's BCF; the rich sets as VCFv4.4;
and `mmvt view` every way round. It prints `N checks, M differ (K compressed checks, L differ)`;
compressed bytes are reported but not failed (they depend on the libdeflate version). 100 seeds
take 5 to 10 minutes on node-local disk. `bcf_fixtures.sh` rebuilds tests/data/bcf.

## Fuzzing the BCF reader and encoder

```sh
cargo build --profile fuzz --example fuzz_bcf
target/fuzz/examples/fuzz_bcf --seed 1 --iters 1000000   # about 3,000 inputs a second
```

Corrupt and truncated BCF (lengths, counts, types, the header length), header text and VCF lines;
it reports panics by location and writes the input that caused each, and exits 3 on a hang. Run
seeds as an LSF array with a memory limit, so a huge allocation fails the job.

## bench/bcf.sh: BCF timings

```sh
cargo build --release --bin mmvt --example bench_vcf
dev/bench/bcf.sh GENOME.fa.gz WORKDIR 10000000   # in a 16-core job, BCFTOOLS set
```

BCF in and VCF out, VCF in and BCF out, BCF in and out (`-O b`, `-O u`) and `view` both ways, for
bcftools with and without `--threads 8` and mmvt at `-j 1` and `-j 8`: medians of 3 runs, peak
anonymous memory, every output compared with bcftools'. Results: `bench/results/`.
