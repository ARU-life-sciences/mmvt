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
