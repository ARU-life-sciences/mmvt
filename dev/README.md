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

## golden/undeclared.sh: names missing from the header

```sh
BCFTOOLS=/path/to/bcftools-1.25/bcftools dev/golden/undeclared.sh 1 100   # KEEP=1 keeps failing seeds
```

Each seed makes the plain, `--bad` and `--rich` sets and drops a seeded third of their contig,
FILTER, INFO and FORMAT lines (`undeclared.py drop`). `undeclared.py declare` writes the same VCF
with the lines htslib 1.25 assumes added, in the order htslib meets the names (from vcf.c, not from
mmvt). mmvt's BCF from the first (`view` and `norm`, `-O u` and `-O b`, to a file and to stdout,
1 and 3 threads) must be bcftools' BCF from the second; bcftools must read mmvt's BCF back to the
records it writes as VCF; VCF out must be `bcftools view`'s, and `norm`'s records those bcftools
writes from the declared VCF. It prints `N checks, M differ; K header lines assumed; S checks
skipped` (skipped: where bcftools can't read back its own output, BCF-04 and BCF-05).

## golden/undeclared_ops.sh: every command on names missing from the header

```sh
BCFTOOLS=/path/to/bcftools-1.25/bcftools MMVT=target/release/mmvt GEN=target/release/examples/gen_multi \
    dev/golden/undeclared_ops.sh 1 100   # KEEP=1 keeps failing seeds
```

Each seed makes a set with `gen_multi --undeclared` (INFO, FORMAT and FILTER names and a contig
missing from the header, each first used part way through the file, in records to split, join and
drop) and runs 28 `norm` cases (`-m`, `-d`, `--old-rec-tag`, `-f` with `-c w`, `wx` and `s`, `-a`
alone and with `-m`, `-d`, `--atom-overlaps .` and `--old-rec-tag`, `-t`) and 7 with `-i`/`-e` (8 with
samples), plain `view` and 22 `view` filter and subset cases and 5 with `-i`/`-e` (9 with samples;
some naming a FILTER or
INFO name the header lacks, which both tools refuse), `sort`, `concat` and two `query` formats on
it, alone and with five `-i`/`-e` expressions, VCF and BCF out. Where bcftools succeeds, VCF out must be its bytes and BCF out its records byte for
byte, with its header plus the lines htslib assumes for the names the records written use
(`undeclared.py bcfcmp`). Where bcftools fails, mmvt must fail too, except norm to VCF and view to
BCF, which write; then bcftools must read mmvt's BCF back to mmvt's VCF. `-j 1` and `-j 3` with 4
KiB chunks, and BCF to a file and to stdout, must agree. A bcftools crash (killed by a signal)
where mmvt succeeds is a `CRASH` line, counted apart. `ATOM=1` adds `--atom` to the generator (more
MNPs and complex alleles, ALTs equal to REF, REF unlike the reference, AD and QS), for `-a` and
`-c s`. It prints `N checks, M differ; ...`.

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

## region/: view -r and -R against bcftools

```sh
cargo build --release --bin mmvt --example region_gen --example bench_vcf
cargo build --profile fuzz --example fuzz_regions
BCFTOOLS=... dev/region/expected.sh                              # remake tests/data/region and expected.txt
BCFTOOLS=... MMVT=... GEN=... dev/region/fuzz_diff.sh 1 100 [RECORDS]   # KEEP=1 keeps failing seeds
target/fuzz/examples/fuzz_regions --seed 1 --iters 400000         # TMPDIR on local disk
BCFTOOLS=... dev/region/bench.sh GENOME.fa.gz WORKDIR 10000000    # in an 8-core job
```

`expected.sh` indexes the hand fixtures in `tests/data/region` (tabix and CSI, BCF, a contig over
2^29 bases, a bgzipped and indexed regions file) and keeps bcftools' output for every case in
`cases.txt`; `tests/regions.rs` checks the command and `Reader::query_regions` against it. Each
seed of `fuzz_diff.sh` writes a VCF with `examples/region_gen` (symbolic alleles with END and
SVLEN, gVCF blocks, breakends, POS 0, a contig named `HLA:1`, one seed in four with a contig over
2^29 bases) and random `-r` lists and `-R` files, and compares `mmvt view` with `bcftools view` on
VCF.gz (CSI, and tabix when it can hold the contigs) and BCF, under every `--regions-overlap`,
output type and 1 or 4 threads: exit status and output after decompression. It prints `N checks, M
differ`. Seeds 1000 to 1719 at 3,000 records and 5000 to 5079 at 30,000 (16 jobs): 102,977 checks,
0 differ. `fuzz_regions` corrupts indexes, BGZF data, region lists and regions files (no panic,
hang or huge allocation): 16 seeds of 400,000 inputs, 0 panics. `bench.sh` times 1,000 random
regions and three large ones on the benchmark data of `bench/run.sh`. Results:
`bench/results/*regions*`.

## golden/view.sh, bench/view.sh: view's subsetting and filtering

```sh
cargo build --release --bin mmvt --example gen_view --example bench_vcf
cargo build --profile fuzz --example fuzz_view
BCFTOOLS=... dev/golden/view.sh 1 100                    # KEEP=1 keeps failing seeds
BCFTOOLS=... dev/bench/view.sh GENOME.fa.gz WORKDIR      # in an 8-core job
target/fuzz/examples/fuzz_view --seed 1 --iters 30000 a.vcf b.vcf   # ERRORS=1: error kinds
```

`examples/gen_view` writes a VCF (0 to 11 samples, or `--samples N`; ploidy 1 to 3, every INFO
and FORMAT number and type, AC/AN right, wrong or missing, gVCF and symbolic ALTs, breakends) and
random option sets with sample and targets files. `view.sh` runs each set through bcftools view and
mmvt view, VCF and BCF in, VCF and `-O u` out, at 1 thread and at 3 threads on small chunks, and
prints `N checks (M with output compared), K differ`. `fuzz_view` corrupts VCF and BCF and runs
random option sets through `mmvt::view::view_file`: no panic or hang, and it counts outputs that
can't be read back. `bench/view.sh` times bcftools against mmvt `-j 1` and `-j 8` for `-s` (10 of
100 samples), `-v snps -m2 -M2` and `-c 1`, BGZF VCF to VCF and BCF to `-O u`, and compares
every output with bcftools'. Results: docs/view.md. `REGIONS=1 dev/golden/view.sh` sorts and indexes
each input (BGZF VCF with a `.tbi`, BCF with a `.csi`) and adds a random `-r` or `-R` to each option
set, to check regions combined with the options: seeds 1000 to 1199, 30 sets each, 48,000 checks, 0
differ.

## golden/sort.sh: mmvt sort against bcftools sort

```sh
cargo build --release --bin mmvt --example gen_vcf
BCFTOOLS=/path/to/bcftools-1.25/bcftools dev/golden/sort.sh 1 10   # KEEP=1 keeps failing seeds
```

Each seed makes six sets (plain, `--bad`, `--rich`, `--rich --bad`, and the rich ones as VCFv4.4)
and adds a fifth of the records again with REF lowercased, ALT case swapped, another ID or a
breakend ALT, shuffled (`sort_input.py`), so ties are common. It sorts each at `-m` 768M, a third
and a 45th of the input size, 5k and 0 (`ZERO=0` leaves out 0, which is slow on Lustre): VCF and
BCF in and out, BGZF VCF, stdin, 1 to 3 threads, `-T` as a directory and as a prefix, header-only
input, refused records and BCF cut short, and checks no temporary files are left. It prints `N
checks, M differ (K compressed checks, L differ; S sets skipped)`. Ten seeds take 2 to 5 minutes on
node-local disk. Seeds 1 to 160 (16 jobs of 10): 48,960 checks, 0 differ; seeds 161 to 240 on the
final build: 24,480 checks, 0 differ.

## bench/sort.sh: sort timings

```sh
cargo build --release --bin mmvt --example bench_vcf
dev/bench/sort.sh GENOME.fa.gz WORKDIR 10000000   # in an 8-core job, BCFTOOLS set
```

`bench_vcf` records shuffled (seeded), sorted at `-m` 4G (in memory), 100M and 20M (temporary
files, partial merges at 20M) by bcftools with and without `--threads 8` and mmvt at `-j 1` and
`-j 8`, BGZF VCF and BCF in and out: medians of 3 runs, every output compared with bcftools' after
decompression. Results: `bench/results/`.

## golden/concat.sh: mmvt concat against bcftools concat

```sh
cargo build --release --bin mmvt --example gen_vcf
BCFTOOLS=/path/to/bcftools-1.25/bcftools dev/golden/concat.sh 1 12   # KEEP=1, EDGE=0
```

First 209 hand-made checks at the edges (POS as strtol reads it, empty lines, CRLF, header-only
files, contigs and samples that don't match, naive mode's checks, and BCF-40 to BCF-42 checked both
ways: that bcftools still goes wrong, and that mmvt doesn't, or copies it). Then each seed makes
four sets, sorts each with bcftools and cuts it into 2 to 6 parts (`concat_parts.py`) with the same
header, headers of their own, two parts swapped, or another sample, and compares VCF, BCF and mixed
parts to VCF and BCF, `-f`, `-n` and `--naive-force`. Parts bcftools can't read back (bcftools sort
writes GT values of -65, BCF-04) get the BCF-41 check instead where records are read. It prints `N
checks, M differ (K compressed checks, L differ; ...)`. Twelve seeds take about a minute on
node-local disk. Seeds 1 to 192 (16 jobs of 12) on the final build: 57,206 checks, 0 differ; of
9,565 compressed checks 788 differ, where a block is compressed again (the libdeflate versions).

## bench/concat.sh: concat timings

```sh
cargo build --release --bin mmvt --example bench_vcf
dev/bench/concat.sh GENOME.fa.gz WORKDIR 10000000   # in an 8-core job, BCFTOOLS set
```

`bench_vcf` records cut into 8 parts in order, joined by bcftools (with and without `--threads 8`)
and mmvt (`-j 1`, `-j 8`): BGZF VCF in and out, BCF in and out, BCF in and BGZF VCF out, and `-n`
on both: medians of 3 runs, every output compared with bcftools' after decompression. Results:
`bench/results/`.

## golden/fuzz_sort_concat.py: robustness of sort and concat

```sh
cargo build --profile fuzz --bin mmvt && cargo build --release --example gen_vcf
python3 -I dev/golden/fuzz_sort_concat.py SEED ITERS target/fuzz/mmvt target/release/examples/gen_vcf WORKDIR
```

Damaged BGZF VCF, BCF and uncompressed BCF (bytes flipped, cut short, block sizes and the BCF
header length changed, blocks repeated or dropped, another file's header block) through `sort` and
`concat` (plain, `-n`, `--naive-force`). Errors are fine; panics, signals, hangs and temporary
directories left behind are reported, with the inputs kept; each run gets 2 GiB of address space,
so a huge allocation aborts. The first array (16 seeds of 400, job 861350) went over its memory
limit in every task: `-n` allocated the size a damaged block's footer gave (fixed, test
`naive_refuses_a_bgzf_block_that_claims_more_than_64_kib`). After the fix (job 866249): 25,600
damaged inputs, 153,600 runs, 0 panics, hangs, signals or temporary directories left.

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

## golden/norm_a.sh: norm -a, -c s, -N, -S and regions against bcftools

```sh
cargo build --release --bin mmvt --example gen_multi
BCFTOOLS=/path/to/bcftools-1.25/bcftools dev/golden/norm_a.sh 1 20   # KEEP=1 keeps failing seeds
```

Each seed makes two inputs with `examples/gen_multi --atom` (MNPs and complex alleles, ALTs that
share or overlap changes, `*`, symbolic alleles, N, ALTs equal to REF, REF bases that differ from
the reference, AD and QS to sum, Number=A/R/G/1/2/./0 fields, GT haploid to tetraploid, 0 to 5
samples), one of them with `--odd` (wrong value counts, bad REF; bcftools often stops). Each runs
under 76 option sets (14 of them with regions or targets, 18 with `-i`/`-e`) with VCF and BCF in (BGZF VCF with `.tbi`
and BCF with `.csi` where `-r` or `-R` is given), and is checked for the same exit status, the
record named when both stop, VCF out at 1 and 8 threads, BCF out (`-O u`) and the summary counts
(with `-c s`, the REF/ALT counts; with `-i`/`-e`, the records left as they are). Where bcftools is killed by a signal and mmvt succeeds the run is
counted apart (CRASH lines): bcftools corrupting its heap (BCF-65, BCF-67), which the clean set
mostly avoids. Seeds 1 to 1000 (50 jobs of 20 seeds, 7 to 23 minutes each, job 907614): 980,246
checks, 0 differ; 59,742 option sets stop in both tools at the same record, and in 76 runs bcftools
crashed (18 in the clean set at one seed, BCF-65's one byte past the buffer in the last sample,
followed by `-m -`; 58 in the odd set at six seeds, BCF-67's writes past abuf's buffers for records
given `*`; each rerun under valgrind).

## fuzz: examples/fuzz_normops.rs

```sh
cargo build --profile fuzz --example fuzz_normops
target/fuzz/examples/fuzz_normops --seed 1 --iters 200000   # inputs: tests/data/normops{,-gen7}
```

Corrupt VCF records and header lines and corrupt BCF bytes, run through `normalise_ops` with random
`-m`, `-d`, `--old-rec-tag`, `-c`, `-a`, `--atom-overlaps`, `-c s`, `-N`, `-S lex`, targets and
thread settings (inputs also from tests/data/atomize); it reports panics by location, keeps the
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

## bench/norm_atom.sh: norm -a timings

```sh
cargo build --release --bin mmvt --example bench_vcf
dev/bench/norm_atom.sh GENOME.fa.gz WORKDIR 10000000   # in an 8-core job, BCFTOOLS set
```

`-a` and `-a -f` on bench_vcf's records, for bcftools and mmvt at `-j 1` and `-j 8`: medians of 3
runs, every output compared with bcftools'. Results: `bench/results/2026-12-30-norm-atom-*`.

## query/fuzz_diff.sh: mmvt query against bcftools query

```sh
cargo build --release --bin mmvt --example reader_gen --example query_gen
# copy mmvt, reader_gen, query_gen and bcftools 1.25 into BIN, then as LSF arrays:
bq -a 1-8 -m 1G -t 3h -J qdiff_vcf -- "ARM=vcf $PWD/dev/query/fuzz_diff.sh BIN '\$((LSB_JOBINDEX*1000))' 1000"
bq -a 1-8 -m 1G -t 3h -J qdiff_bcf -- "ARM=bcf $PWD/dev/query/fuzz_diff.sh BIN '\$((LSB_JOBINDEX*1000+100000))' 1000"
```

Each seed is a random VCF from `reader_gen` (0 to 4 samples; undefined tags in the VCF arm, BCF
from `bcftools view -Ob`/`-Ou` in the BCF arm) and 20 random formats and options from
`query_gen`, run through `bcftools query` and `mmvt query` at `-j 1` and `-j 3`. The rules are in
the script's header; it prints `N cases, ... M differ` per array task. VCFv4.4 files get a check of
`%GT`, `%TGT` and `%IUPACGT` against `bcftools view`'s GT instead (BCF-07). Robustness:
`query/robust.sh BIN SEED N`, with `query_gen` built with `--profile fuzz` as `BIN/query_gen_fuzz`,
puts N random and garbled formats through the library on a VCF, its BCF and a VCF with undefined
tags, at 1 and 3 threads, and counts panics and differences between thread counts.

## bench/query.sh: mmvt query timings

```sh
cargo build --release --bin mmvt --example bench_vcf
dev/bench/query.sh GENOME.fa.gz WORKDIR   # in an 8-core job, BCFTOOLS set
```

`bcftools query` against `mmvt query -j 1` and `-j 8` on the inputs of `bench/reader.sh` (10M
records with 2 samples, 1M with 100; BGZF and BCF), with the GT-only format and every field:
medians of 3 runs, and each output's md5 against bcftools'. Results:
`bench/results/*query*.tsv`.

## expr/: filter expressions against bcftools

```sh
cargo build --release --bin mmvt --example expr_gen
# copy mmvt, expr_gen and bcftools 1.25 into BIN, then as an LSF array:
bq -a 1-16 -m 2G -t 4h -J ediff -- "$PWD/dev/expr/fuzz_diff.sh BIN '\$((LSB_JOBINDEX*1000))' 100 120"
dev/expr/bcftools_suite.py BCFTOOLS_SRC BCFTOOLS target/release/mmvt
```

`fuzz_diff.sh`: each seed is a random VCF from `examples/expr_gen.rs` (0 to 5 samples, random
INFO and FORMAT fields, absent and missing values, haploid and diploid GTs; BCF from bcftools on
odd seeds) whose first record has every tag and three ALTs, 40 random expressions, each through `view -i` and
`view -e`, and 10 random query formats with functions, `%N_PASS`, `-i/-e`, `-s`, `-F` and `-H`,
through bcftools and mmvt at `-j 1` and at `-j 3` with small chunks. Each expression and format
runs once more on a bgzipped, indexed copy and a BCF without every third record, in one of `view
-r`, `view -t`, `query` on the two files, `query -r` on them, `query -t` and `query -v` (picked at
random, seeded). Outputs must match byte for
byte; where both fail, mmvt must stop at the record bcftools names; mmvt's refusals ("bcftools
1.25 ..." in its message) and bcftools' crashes are counted apart. It prints `N cases, ... M
differ` per task; `KEEP=1` keeps the inputs that differ. `bcftools_suite.py` runs the `-i`, `-e`
and function cases of bcftools' `test/test.pl` (from the 1.25 source, with its `test/` inputs) on
each case's VCF and BCF.

## bench/expr.sh: filter expression timings

```sh
cargo build --release --bin mmvt --example bench_vcf
dev/bench/expr.sh GENOME.fa.gz WORKDIR   # in an 8-core job, BCFTOOLS set
```

bcftools against `mmvt -j 1` and `-j 8` on 2M random records with 2 samples and 200k with 100
(BGZF and BCF): `view -i` of a site expression and a per-sample one, `query -i` printing the
samples that pass, query's functions and `%N_PASS`, and `norm -m- -i`. Medians of 3 runs, and each
output's md5 against bcftools'. Results: `bench/results/*expr*.tsv`.

## index/fuzz_diff.sh: --write-index against bcftools

```sh
cargo build --release --bin mmvt --example region_gen --example gen_vcf --example gen_multi
# BCFTOOLS: bcftools 1.25 built with libdeflate 1.27 (mmvt's), else compressed bytes differ
BCFTOOLS=... MMVT=... GEN=.../region_gen GEN2=.../gen_vcf GEN3=.../gen_multi \
    dev/index/fuzz_diff.sh 1 30 3000
BCFTOOLS=... GEN=.../region_gen dev/index/fixtures.sh   # remake tests/data/index
```

Each seed writes two sorted VCFs, `region_gen`'s (END, SVLEN, gVCF `<*>` with FORMAT/LEN, POS 0,
empty sequences, a sequence over 2^29) and `index/gen_many.py`'s (up to 3,000 sequences, lines
longer than a BGZF block, END past the next records), and writes each from VCF and from BCF with
`view --write-index` as BGZF VCF with a CSI and a tabix index and as BCF, at a random level and
`-j 1` or `-j 8`, through bcftools and mmvt: exit status, data and index must be the same bytes. It
then re-indexes mmvt's file with `bcftools index` and `tabix -p vcf` and counts differences from
the on-the-fly index apart (htslib's own: see docs/index.md), queries region lists through both
indexes, and also runs `view -G` and `-s s0 -a`, `sort -W` on shuffled records, `concat -W` on the
file split in three, `norm -W` with `-d` or `-m` (and again with `-i`/`-e`), `view -W` with
`-i`/`-e` (a random expression), `norm -f`, `norm -m- -f` and `norm -f -e` on gen_vcf's data
(GEN2), and swapped records (unsorted, or a sequence that comes back: BCF-85). One seed in two runs
`concat -a -W` on three overlapping parts (BGZF VCF, or BCF one time in three) with a random `-d` or
`-D`, a region list (`-r`) and `-G`, and `concat -G -W` on the three parts. With GEN3 each seed also
writes a VCF whose records use names missing from its header (`gen_multi --undeclared`) through
`view` (with `-v`, `-f`, `-m`, `-G`, `-s`, `-c`, `-i`) and `norm` (`-m-`, `-m+`, `-d exact`,
`--old-rec-tag`, `-f -c w`, `-m- -e`) with `-W`, mmvt at `-j 1` and at `-j 3` with 4 KiB chunks: where
bcftools writes the same data the index must be the same; where mmvt's BCF header has the lines
htslib assumed, `index/csishift.py` checks the record blocks are the same and the CSI is bcftools'
moved by the header's growth; where bcftools refuses (view to BCF, norm to VCF), mmvt's index must
be what `bcftools index` makes of mmvt's file. BCF to a FIFO (4 KiB chunks; one seed in two has over 32
of them, so the held header goes out before the input ends) must give the file's data and index, or
the documented error for a name first used after the 32 chunks held back. It prints `N checks, M differ; K htslib re-index checks,
L differ (by cause)` and the checks by command: a re-index difference is put down to
BCF-08 (`-bcf08`: a `<DEL>` sized by SVLEN whose two ends, tabix's and htslib's, fall in different
16 kb windows; `index/bcf08_edge.py` finds them) or to a CSI of a file whose contigs have no
length (`-nolength`: tabix's CSI is then 8 levels deep, the one written with the file 6).

2026-12-30, after main's names missing from the header and concat `-a`/`-d`/`-r`/`-G` were merged
(LSF arrays 912710 and 912711; a release build of a6dba9e; bcftools 1.25 built with libdeflate
1.27): seeds 1 to 900 at 3,000 records and 5001 to 5050 at 30,000, region lists of 6 queries,
GEN2 and GEN3 set: **91,009 checks, 0 differ** (86,282 and 4,727). By command: `view` 13,298,
`view -G` 476, `norm` 5,686, `sort` 934, `concat` 934, `concat -G` 228, `concat -a` 749 (112 of
them with `-G`); names missing from the header 32,490 (`view` 18,240, `norm` 14,250, a third of
each BCF), and 3,978 to a FIFO: 3,599 the file's data and index (1,442 of inputs over 32 chunks),
379 the documented error for a name first used later. 23,812 htslib re-index checks, 104 differ,
every one explained: 82 `-nolength`, 22 BCF-08 (13 `bcftools index`, 9 `tabix`). The generator
keeps positions below 2^31 - 400,000 (mmvt refuses positions BCF can't hold); `norm -f` runs on
gen_vcf without `--rich`, which writes data bcftools cannot read back (BCF-04).

## bench/index.sh: the cost of --write-index

```sh
cargo build --release --bin mmvt --example bench_vcf
dev/bench/index.sh GENOME.fa.gz WORKDIR 10000000 2   # in an 8-core job, BCFTOOLS set
```

`view` from BGZF VCF to `-O z` and `-O b`, without an index, with `-W` and (VCF) with
`--write-index=tbi`, for bcftools and mmvt at `-j 1` and `-j 8`: medians of 3 runs, every output
and index compared with bcftools'. 2026-12-30 (dev/bench/results/2026-12-30-index-bcftools1.25.tsv;
all 20 outputs and indexes the same as bcftools'): on 10,014,197 records of 2 samples, `-Oz -j 8`
takes 6.08 s without an index, 6.48 s with a CSI and 6.59 s with a tabix index (bcftools 26.14,
26.67 and 26.97 s); `-Ob -j 8` 4.62 s and 4.96 s with a CSI (bcftools 22.21 and 22.53 s). On
999,882 records of 100 samples, indexing changes `-j 8` by less than run-to-run noise (VCF 8.95,
8.53 and 8.64 s; BCF 4.57 and 4.77 s). `-j 1` wall times vary by up to 40% between runs there.
