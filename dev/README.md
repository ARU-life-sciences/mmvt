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

## reader/: the VCF and BCF reader against bcftools

```sh
cargo build --release --example reader_gen --example reader_check --example gen_vcf
cargo build --profile fuzz --example reader_fuzz
dev/reader/fuzz_diff.sh BIN FIRST_SEED N_SEEDS [RECORDS]         # BIN: reader_gen, reader_check, bcftools
ARM=bcf dev/reader/fuzz_diff.sh BIN FIRST_SEED N_SEEDS [RECORDS] # BIN: also gen_vcf
dev/reader/fuzz_robust.sh BIN DATA SEED ITERS                    # BIN: reader_fuzz, reader_gen (+ bcftools, bgzip for BCF)
BCFTOOLS=... dev/reader/expected.sh                              # regenerate tests/data/reader/*.view.vcf, *.query.tsv
```

`fuzz_diff.sh` writes random VCFs with `examples/reader_gen` and checks that `examples/reader_check`
writes each back as `bcftools view --no-version` does and prints it as `bcftools query -f` does,
byte for byte, on one thread and on three. With `ARM=bcf` it writes each file as BCF with bcftools
(`-Ob` and `-Ou`; `reader_gen --defined` adds the header lines bcftools needs) and checks that
`reader_check view`, `query` and `raw` (every text accessor) print the same for the BCF, read from
its values and with `--bcf-text` (every record through its text), as for the VCF `bcftools view`
writes from it, with the same errors (`record N` there is `line N` plus the header lines), and that
view and query match bcftools on the BCF. `fuzz_robust.sh` mutates the fixtures (DATA: a copy of
`tests/data/reader/*.vcf` and `tests/data/edge/*.vcf`, plus BCFs: `bcftools view -Ou X | bgzip
-dc`) and generated files, and runs every accessor on each, on one thread and on three: no panic,
hang or allocation over 512 MB, and the same results; a BCF must give the same read from its values
as read through its text.
Both take the seed as an expression of `$LSB_JOBINDEX` for LSF arrays (see the scripts' headers).
`make_fixtures.py` writes the hand fixtures.

## bench/reader.sh: the reader against htslib

```sh
cargo build --release --example bench_vcf --example reader_bench
BCFTOOLS=... dev/bench/reader.sh GENOME.fa.gz WORKDIR 10000000 1000000 100   # in an 8-core job
```

Times `bcftools view -Ou`, `bcftools query` (every field, GT only) and `examples/reader_bench`
(`count`, `fields`, `gt`, at 1 and 8 threads) on 10M records with 2 samples and 1M records with 100
samples, BGZF and plain VCF and BCF. With `NOODLES=` set to a binary built from a throwaway
noodles-vcf crate, it times that too; with `RBENCH_OLD=` set to an older `reader_bench`, it times
that on the VCF inputs, alternating with the current one. Results: `bench/results/*reader*.tsv`.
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

## golden/norm_m.sh: norm -m, -d and --old-rec-tag against bcftools

```sh
cargo build --release --bin mmvt --example gen_multi --example gen_vcf
BCFTOOLS=/path/to/bcftools-1.25/bcftools dev/golden/norm_m.sh 1 50   # KEEP=1 keeps failing seeds
```

Each seed makes three inputs: `examples/gen_multi` (multiallelic records of every kind, groups at
one position to join or drop, Number=A/R/G/1/. fields of every type, haploid and diploid GT, 0 to 5
samples), `gen_multi --odd` (wrong value counts, triploid GT, bad REF; bcftools often stops) and
`examples/gen_vcf`. Each runs under 43 option sets (9 for gen_vcf) with VCF and BCF in, and is
checked for the same exit status, the record named when both stop, VCF out at 1 and 4 threads, BCF
out (`-O u`, after `gzip -dc`) and the summary counts. Seeds 1 to 800 (16 jobs of 50, about 20
minutes each on node-local disk) against bcftools 1.25: 622,858 checks, 0 differ; 152,000 runs, of
which 45,714 stop in both tools at the same record. The cases where bcftools 1.25 corrupts its
memory (BCF-12 to BCF-14 in notes/bcftools_repros.md) are left out.

## fuzz: examples/fuzz_normops.rs

```sh
cargo build --profile fuzz --example fuzz_normops
target/fuzz/examples/fuzz_normops --seed 1 --iters 200000   # inputs: tests/data/normops{,-gen7}
```

Corrupt VCF records and header lines and corrupt BCF bytes, run through `normalise_ops` with random
`-m`, `-d`, `--old-rec-tag`, `-c` and thread settings; it reports panics by location, keeps the
input of each, and exits 3 on a hang. Seeds 1 to 8 (10,000 each), 101 to 108 and 201 to 208
(200,000 each): 3,280,000 inputs, 0 panics, 0 hangs; 31% to 36% run to the end, the rest stop with
an error. About 1,000 inputs a second on node-local disk.

## bench/norm_ops.sh: norm -m and -d timings

```sh
cargo build --release --bin mmvt --example bench_vcf
dev/bench/norm_ops.sh GENOME.fa.gz WORKDIR 10000000   # in an 8-core job, BCFTOOLS set
```

`-m -any -f` on bench_vcf's records, `-m +any` on those records split by bcftools, and `-d exact`
on the two merged by position, for bcftools and mmvt at `-j 1` and `-j 8`: medians of 3 runs,
every output compared with bcftools'. Results: `bench/results/2026-12-30-norm-ops-*`.
