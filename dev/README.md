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

## reader/: the VCF reader against bcftools

```sh
cargo build --release --example reader_gen --example reader_check
cargo build --profile fuzz --example reader_fuzz
dev/reader/fuzz_diff.sh BIN FIRST_SEED N_SEEDS [RECORDS]     # BIN: reader_gen, reader_check, bcftools
dev/reader/fuzz_robust.sh BIN DATA SEED ITERS                # BIN: reader_fuzz, reader_gen
BCFTOOLS=... dev/reader/expected.sh                          # regenerate tests/data/reader/*.view.vcf, *.query.tsv
```

`fuzz_diff.sh` writes random VCFs with `examples/reader_gen` and checks that `examples/reader_check`
writes each back as `bcftools view --no-version` does and prints it as `bcftools query -f` does,
byte for byte, on one thread and on three. `fuzz_robust.sh` mutates the fixtures (DATA: a copy of
`tests/data/reader/*.vcf` and `tests/data/edge/*.vcf`) and generated files, and runs every accessor
on each, on one thread and on three: no panic, hang or allocation over 512 MB, and the same results.
Both take the seed as an expression of `$LSB_JOBINDEX` for LSF arrays (see the scripts' headers).
`make_fixtures.py` writes the hand fixtures.

## bench/reader.sh: the reader against htslib

```sh
cargo build --release --example bench_vcf --example reader_bench
BCFTOOLS=... dev/bench/reader.sh GENOME.fa.gz WORKDIR 10000000 1000000 100   # in an 8-core job
```

Times `bcftools view -Ou`, `bcftools query` (every field, GT only) and `examples/reader_bench`
(`count`, `fields`, `gt`, at 1 and 8 threads) on 10M records with 2 samples and 1M records with 100
samples, BGZF and plain. With `NOODLES=` set to a binary built from a throwaway noodles-vcf crate,
it times that too. Results: `bench/results/2026-12-29-reader.tsv`.
