# Subsetting and filtering with mmvt view

`mmvt view` takes `bcftools view`'s options for choosing samples and records, with the same
letters and meanings. With `--no-provenance`, its output is what `bcftools view --no-version`
(bcftools 1.25) writes with the same options: VCF byte for byte, and BCF byte for byte after
decompression. That holds for VCF or BCF input and at any thread count. The exceptions are listed
under "Where mmvt differs" below. Without these options, `mmvt view` converts between VCF and BCF
(docs/bcf.md).

```sh
mmvt view -s NA1,NA2 -v snps -m2 -M2 -c 1 calls.vcf.gz -Ob -o out.bcf
mmvt view -S keep.txt -a -U calls.bcf -o subset.vcf.gz
mmvt view -T ^blacklist.bed --targets-overlap record calls.vcf.gz
```

## Options

### Samples

- `-s LIST`, `-S FILE`: keep these samples, in the order given. With `^` in front, keep every
  sample but these, in header order. A file has one name per line; empty lines and a trailing CR
  are skipped, as htslib skips them. An unknown name is an error unless `--force-samples` is given,
  which warns and skips it. A name given twice is an error. If no sample is left, bcftools' warning
  ("subsetting has removed all samples") is printed and the output has sites only.
- `-I`: don't recount INFO/AC and INFO/AN (see below).
- `-a`: remove ALT alleles that no genotype of the samples kept carries, with their values in
  Number=A, R and G fields (htslib's `bcf_trim_alleles`).
- `-A`: remove the unseen allele (the first ALT that is `<*>`, `<NON_REF>` or `<X>`) at sites
  with another ALT, with its values in Number=A, R and G fields. `-AA` removes it at every site.
- `-G`: drop all samples. The FORMAT column and the `##FORMAT` header lines go too.

### Records

- `-v LIST`, `-V LIST`: keep only, or leave out, records of these types: `snps`, `mnps`, `indels`,
  `other`, `bnd`, `ref`, `overlap`. A record has the types of all its ALTs, as htslib's
  `bcf_get_variant_types` gives them. `ref` is a record with no variant ALT (ALT `.`, or `<*>`
  alone). `-v` keeps a record with any of the types listed, and `-V` leaves out a record with any.
- `-m INT`, `-M INT`: at least, at most INT alleles, REF included.
- `-k`, `-n`: only records with an ID, only records without one (`.`).
- `-f LIST`: only records whose FILTER is one of these (`.` for no FILTER). Names not in the
  header are skipped; if none is in the header, nothing is filtered, as in bcftools.
- `-c INT[:TYPE]`, `-C INT[:TYPE]`: minimum and maximum allele count. TYPE is `nref` (the sum of
  the ALT counts; the default), `alt1` (the first ALT), `minor` (the least common allele, REF
  included), `major` (the most common) or `nonmajor` (AN less the most common allele's count). The
  number is read as `sscanf` reads it, so `5abc` is 5.
- `-q FLOAT[:TYPE]`, `-Q FLOAT[:TYPE]`: minimum and maximum allele frequency (count divided by AN),
  with the same TYPEs.
- `-x`, `-X`: only, or leave out, records whose ALT alleles only the samples kept carry.
- `-u`, `-U`: only, or leave out, records with no called genotype (AN of 0).
- `-p`, `-P`: only, or leave out, records where every sample is phased (htslib's
  `bcf_all_phased`).
- `-g [^]hom|het|miss`: records where some sample has a homozygous, heterozygous or missing
  genotype; with `^`, records where no sample has one.
- `-i EXPR`, `-e EXPR`: only records that pass, or leave out records that pass, a bcftools filter
  expression (docs/expressions.md). The expression sees the whole record, all samples included,
  before `-s`/`-S` subset them.

Allele counts come from INFO/AC and INFO/AN when the record has both, and from the genotypes
otherwise (htslib's `bcf_calc_ac`). After `-s` or `-S` they are counted again from the genotypes of
the samples kept.

### Targets

- `-t [^]LIST`: only records in these targets. A target is `chr`, `chr:pos`, `chr:beg-end` or
  `chr:beg-`, comma-separated; `{chr:with:colons}:beg-end` quotes a name with colons. Numbers may
  have decimals, exponents and `k`, `M` and `G` suffixes (`1.5k`), as htslib reads them.
- `-T [^]FILE`: the targets in FILE: tab-separated CHROM POS or CHROM BEG END columns (1-based,
  inclusive), or BED if the name ends in `.bed` or `.bed.gz`. A VCF works too (its CHROM and POS).
  Lines starting with `#` are skipped, but the first line, comment or not, decides between 2 and 3
  columns, and an empty line ends the file, as in htslib.
- `^` in front leaves the targets out instead.
- `--targets-overlap pos|record|variant` (or 0, 1, 2): whether a record is in a target by its POS
  (the default), by any base of REF, or by any base that differs from an ALT.
- A record at POS 0 is in every target on its sequence, wherever the targets are, and out of
  every `^` target: htslib's test lets position -1 through (BCF-73, copied).

Targets are read as a stream, as `bcftools view -t` reads them: the input needs no index and is
read from start to end. mmvt refuses a targets file with a `.tbi` or `.csi` index beside it,
because bcftools then reads it through the index, with different column rules.

## What changes in the records and the header

- **INFO/AC and INFO/AN** are written from the allele counts whenever mmvt counts alleles and `-I`
  isn't given. It counts them for `-s`, `-S`, `-a`, `-c`, `-C`, `-q`, `-Q`, `-x`, `-X`, `-u` and
  `-U`. If the header has no AC or AN line, bcftools' lines are added after the other `##` lines.
  An AC or AN the record already has is changed where it stands, and a new one goes at the end of
  INFO, as htslib's `bcf_update_info` does. After `-s` or `-S`, a record without FORMAT/GT keeps
  its AC and AN.
- **The order of the steps** is bcftools 1.25's: the targets and `-f` while reading; then `-m`/`-M`,
  `-k`/`-n`, `-v`/`-V`; `-i`/`-e`; counting alleles; `-s`/`-S` and counting again; `-x`/`-X`; `-g`; the `-c`,
  `-C`, `-q` and `-Q` thresholds; `-u`/`-U`; AC and AN written; `-a`; `-A`; `-p`/`-P`; and `-G` last.
  So `-c 1 -a` tests the count before the ALTs are trimmed, and `-p` sees the genotypes of the
  samples kept.
- **Records not changed** by any option are written as the input has them (BCF) or as htslib
  formats them (VCF), as in a plain conversion.

## Where mmvt differs from bcftools view

- **`-g` after `-s` or `-S`** looks at the genotypes of the samples kept. bcftools 1.25 loops over
  the samples of the input header but reads the record after subsetting, so it reads past the end
  of the genotypes and its output depends on memory it doesn't own (BCF-10 in
  `notes/bcftools_repros.md`).
- **`-A` after `-s` or `-S`** removes the unseen allele. bcftools 1.25 gives htslib the input
  header with the subsetted record, and stops with "Problem updating genotypes" (BCF-11).
- **`-s` with `-S`, and `-t` with `-T`,** are refused (exit status 2). bcftools reads the value
  given last, as a file once `-S` or `-T` has been given anywhere.
- **`-v` and `-q` are bcftools' `--types` and `--min-af`.** The other commands use `-v` and `-q`
  for more and less logging; in `mmvt view` those are `--verbose` and `--quiet` only. `mmvt view`
  has no `-V` for the version (use `mmvt --version`).
- **Errors** have mmvt's messages and exit status 1 (2 for clashing options), not 255. The
  messages for unknown samples are bcftools'.
- **Not supported:** `-h`, `-H`,
  `--with-header`, `-l` (use `-O z0`..`z9` or `-O b0`..`b9`), `--threads` (use `-j`), and a
  targets file read through its index. `-W`/`--write-index` is supported (docs/index.md).
- **A contig, FILTER, INFO or FORMAT name missing from the header** is read as htslib reads it,
  with every option, and VCF output is bcftools'. Subsetting samples stops where bcftools stops
  ("Undefined tags in the header, cannot proceed in the sample subset mode"). To BCF, where bcftools
  refuses to write a record that uses such a name, mmvt writes it with the header line htslib
  assumed (docs/undeclared.md).

`-r` and `-R` (docs/regions.md) combine with every option here, as in bcftools: the regions pick
the records through the index, then the options subset and filter them.

## The library

`mmvt::view::view_file(input, output, &ViewOpts)` runs the command; `view_regions(input, &regions,
output, &ViewOpts)` runs it with `-r` or `-R` (an indexed input and `mmvt::region::Regions`). `ViewOpts` has a field for
each option, with parsers that read the values as bcftools does: `SampleSelect::parse` and
`read_file`, `VarTypes::parse` (and `VarTypes::of` for an allele list), `GtSelect::parse`,
`parse_ac`, `parse_af`, `parse_alleles`, `Targets::parse` and `Targets::read_file`.

```rust,ignore
use mmvt::view::{view_file, SampleSelect, VarTypes, ViewOpts};

let opts = ViewOpts {
    samples: Some(SampleSelect::parse("NA1,NA2")),
    include_types: Some(VarTypes::parse("snps")?),
    min_ac: Some(mmvt::view::parse_ac("1")?),
    threads: 8,
    ..ViewOpts::default()
};
view_file("calls.vcf.gz".as_ref(), "out.bcf".as_ref(), &opts)?;
```

## How it was checked

- `cargo test` (`tests/view.rs`) runs 28 option sets on a three-sample fixture and compares them
  with bcftools 1.25's output, from VCF and BCF, at 1 and 3 threads, and through BCF. It also
  checks the header changes, sample lists and files, option errors, targets files, and the two
  divergences above. Unit tests cover the parsers.
- `dev/golden/view.sh` (seeded data from `examples/gen_view`, with random option sets, sample
  files and targets): seeds 1 to 1,600, as 16 jobs of 100 seeds with 30 option sets each (half of
  them with 60 samples per file), gave 384,000 checks and 0 differences. In 326,424 of them both
  tools wrote output, which was compared; in the rest both failed.
- With `-r` or `-R` added (`REGIONS=1 dev/golden/view.sh`, indexed BGZF VCF and BCF): seeds 1,000
  to 1,199 with 30 option sets each gave 48,000 checks and 0 differences (45,024 with output
  compared). `tests/regions.rs` has a fixed set (`regions_combine_with_filters`).
- `examples/fuzz_view`: 480,000 corrupted VCF and BCF inputs (16 seeds of 30,000) under random
  options gave 0 panics and 0 hangs. 141,953 runs wrote output; 569 of those outputs can't be read
  back, because corrupt values in the input (a POS past BCF's range, a bad GT, a tag the header
  lacks) are passed through, as in a plain conversion. The one compared with bcftools has the same
  bytes as bcftools' output, which bcftools can't read back either.
- The benchmark below compared every output with bcftools': all the same.
- After the speed work below (at 5852d3b and again at 9b0f275, with the same counts),
  `dev/golden/view.sh` seeds 1 to 400 gave 96,000 checks and 0 differences (77,776 with output
  compared), `REGIONS=1` seeds 1,000 to 1,199 gave 48,000 checks and 0 differences (45,024
  compared), and `examples/fuzz_view` (debug assertions on) ran 160,000 corrupted inputs (8 seeds
  of 20,000) with 0 panics and 0 hangs.
- With main merged in twice (names missing from the header and `--write-index` at 94b4e34, then
  the `-i`/`-e` expressions at af95ebc), the same `view.sh` runs gave the same counts at both
  (96,000 and 48,000 checks, 0 differences) and `fuzz_view` ran 160,000 inputs (16 seeds of
  10,000) with 0 panics. At af95ebc, `dev/expr/fuzz_diff.sh` seeds 1 to 400 gave 74,000 cases
  (`view -i`/`-e` and `query` on one and three threads, with regions, targets and several files)
  and 0 differences, `dev/golden/undeclared_ops.sh` seeds 1 to 200 gave 80,557 checks and 0
  differences, and `dev/index/fuzz_diff.sh` seeds 1 to 300 gave 35,732 checks and 0 differences
  (4,810 of them `view`, 142 `view -G`, and more with names missing from the header).

dev/README.md says how to run these.

## Speed

With main merged in (af95ebc: names missing from the header, `--write-index`, BGZF VCF compressed
as htslib compresses it, `-i`/`-e`), one job on an 8-core node (job 920261, node-14-17): 999,882
random records with 100 samples on a 549 Mb genome (`dev/bench/view.sh`), run six times in the job
(0.2.0, main 71b3e1b, af95ebc, af95ebc, main, 0.2.0), in seconds of wall time, medians of every run
(bcftools 18, each build 6). Input is BGZF VCF with plain VCF out, or BCF with `-O u` out. Every
output had bcftools' bytes.

| filter | input | bcftools | 0.2.0 `-j 1` | main `-j 1` | now `-j 1` | 0.2.0 `-j 8` | main `-j 8` | now `-j 8` |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `-s` 10 of 100 samples | VCF | 10.44 | 10.64 | 10.92 | 6.06 | 2.67 | 2.66 | 1.67 |
| `-s` 10 of 100 samples | BCF | 2.99 | 1.52 | 1.39 | 1.25 | 0.71 | 0.73 | 0.67 |
| `-v snps -m2 -M2` | VCF | 13.19 | 15.04 | 14.38 | 6.62 | 3.42 | 3.36 | 1.79 |
| `-v snps -m2 -M2` | BCF | 2.38 | 1.08 | 1.12 | 1.14 | 0.78 | 0.82 | 0.83 |
| `-c 1` | VCF | 15.44 | 16.91 | 16.95 | 8.94 | 3.97 | 3.89 | 2.18 |
| `-c 1` | BCF | 3.23 | 1.40 | 1.39 | 1.34 | 0.93 | 1.18 | 1.05 |

At 8 threads mmvt held up to 294 MB of anonymous memory (`-c 1` on BCF; 0.2.0 204 MB, main
279 MB). In the `-r`/`-R` benchmark of the same job (`dev/region/bench.sh`, 10,014,197 records with
2 samples), 1,000 regions from BGZF VCF took 0.80 s at one thread and 0.27 s at eight, against
1.04 s for bcftools and, for main, 1.38 s (1.03 s at least) and 0.34 s. Runs of every program on
that benchmark fell into two modes about twofold apart, so the file
(`dev/bench/results/2026-12-31-view-speed-merged-readme.tsv`) gives minimums beside the medians.

Main's writer changes cost some speed where compression is most of the work. BGZF VCF output is
now compressed as htslib compresses it (libdeflate level 7, in htslib's block cuts), so `-O z`
gives bcftools' compressed bytes and not only its text. At one thread with 100 samples that took
1.06 to 1.25 times as long as this branch before the merge, which leaves `-O z` at 0.46 to 0.59 of
bcftools' time and 1.0 to 1.2 of 0.2.0's (BGZF VCF to BGZF VCF with no filter: 2.34 s, against
4.47 s for bcftools and 1.95 s for 0.2.0). VCF input to BCF output that is not a regular file (a
pipe, `/dev/null`) now holds its first 32 chunks before compressing them, so that names missing
from the header can still be added to it; to `/dev/null` that cost up to 12% at one thread, and
nothing to a file. On `view.sh`'s input, VCF to VCF and to BGZF VCF with `-s` and `-c 1`, the
branch took the same time before and after the merge (13 alternating runs each, within 1%).
`dev/bench/results/2026-12-31-view-speed-merged-writer.tsv` has these runs.

The close cases of the matrix (the 31 below) and eight `view -i` cases ran again on the merged
build (job 920262, 9 runs each; the closest 19 again in job 921675, 21 runs; one thread, output to
`/dev/null`; `dev/bench/results/2026-12-31-view-speed-merged-close.tsv`). Every output of af95ebc
and of main had bcftools' bytes, and for `-O z` and `-O b` its compressed bytes too. mmvt beat
bcftools in every case (the 19 by the fastest of 21 runs) but the `-r` query from BCF to `-O u`
(0.04 s against 0.03 s, start-up as before). By medians two more were level with it: the `-r` query
from BGZF VCF to `-O u` (0.26 s against 0.24 s, in runs where wall time ran far above CPU time;
fastest runs 0.12 and 0.16 s), and `-i 'QUAL>30 && INFO/DP>10'` from BCF to VCF on 2 samples (0.80
s against 0.75 s; fastest 0.63 and 0.72 s), where a profile puts about a quarter of mmvt's time in
evaluating the expression (`src/expr`). The other `-i` cases took 0.35 to 0.99 of bcftools' time
and 0.31 to 1.00 of main's. Against 0.2.0 the cases behind are those with `-O z` output (the level
7 above: `-a` on 100 samples 2.08 to 2.16 s against 1.68 to 1.71 s, fastest runs) and VCF to BCF
with `-c 1` on 2 samples to `/dev/null` (1.55 s against 1.36 s), which the hold above slows.

Before main was merged in, one job on an 8-core node (job 909523, node-13-19): 999,882 random
records with 100 samples on a 549 Mb genome (`dev/bench/view.sh`), run three times in the job (mmvt
0.2.0, this branch at 5852d3b, 0.2.0 again), in seconds of wall time, medians of every run
(bcftools 9, 0.2.0 6, now 3).
Input is BGZF VCF with plain VCF out, or BCF with `-O u` out.

| filter | input | bcftools | 0.2.0 `-j 1` | now `-j 1` | 0.2.0 `-j 8` | now `-j 8` |
|---|---|---:|---:|---:|---:|---:|
| `-s` 10 of 100 samples | VCF | 10.45 | 10.88 | 7.01 | 2.92 | 2.18 |
| `-s` 10 of 100 samples | BCF | 3.05 | 1.60 | 1.47 | 0.78 | 0.77 |
| `-v snps -m2 -M2` | VCF | 13.24 | 14.93 | 7.47 | 3.60 | 2.34 |
| `-v snps -m2 -M2` | BCF | 2.42 | 1.08 | 1.19 | 0.76 | 0.71 |
| `-c 1` | VCF | 15.80 | 17.44 | 8.45 | 4.27 | 2.60 |
| `-c 1` | BCF | 3.28 | 1.41 | 1.33 | 1.06 | 0.98 |

At 8 threads mmvt used up to 288 MB of anonymous memory (`-c 1` on BCF; 0.2.0 204 MB), bcftools
1 to 2 MB. The full table, with CPU time and memory, is
`dev/bench/results/2026-12-30-view-speed-readme.tsv`. The `-v` on BCF line is within the noise of
the nodes: 7 more runs of each to a file and to `/dev/null` on another node (job 910461) gave
1.02 and 1.11 s now against 1.17 and 1.03 s for 0.2.0.

The same benchmark with the last commit (9b0f275, which reads a diploid GT in one step) ran on a
busier node (job 913380, node-13-16), where single runs of every program fell into two modes about
twofold apart, so take its medians as rougher. At one thread `-s`, `-v` and `-c 1` on BGZF VCF took
8.35, 8.57 and 15.36 s, against 12.34, 18.66 and 19.80 s for bcftools and 16.68, 29.64 and 29.61 s
for 0.2.0; on BCF 2.22, 1.62 and 1.76 s against 3.78, 2.91 and 4.09 (0.2.0: 2.42, 1.77, 2.13). At
8 threads they took 2.03, 2.27 and 3.05 s on VCF (0.2.0: 3.25, 4.05, 4.92) and 0.79, 0.90 and 1.15 s
on BCF (0.85, 1.06, 1.33). Every output had bcftools' bytes, and `-c 1` on BCF at 8 threads held
274 MB (0.2.0 222 MB). `dev/bench/results/2026-12-30-view-speed-readme-final.tsv` has the table,
and `2026-12-30-view-speed-regions-final.tsv` the `-r`/`-R` runs of the same job.

`dev/bench/results/2026-12-30-view-speed-matrix.tsv` times every input (VCF, BGZF VCF, BCF) to
every output (`-O v`, `z`, `b`, `u`), with no filter and with `-s`, `-G`, `-a`, `-v snps`, `-c 1`
and `-r` (three contigs, indexed inputs): 100,184 records with 100 samples and 1,000,189 records
with 2 samples, 160 combinations, 3 runs each, one job per input. The VCF inputs were timed with
the last commit (9b0f275) and the BCF inputs with the one before (5852d3b), as the last commit
changes only how VCF text is read. Every output, at 1 and 8 threads, had bcftools' bytes (320 of
320). At one thread mmvt took 0.20 to 1.60 times bcftools' wall time (median 0.55), where 0.2.0
was slower than bcftools in 58 of the 160 (33 of the 40 with plain VCF output). mmvt `-j 1` still
reads and writes BGZF on helper threads, so its CPU time can exceed its wall time; that was a
median 0.73 of bcftools' CPU time, and more than bcftools' in 16 runs of 2.6 s of CPU or less, 12
of them with BCF output. The 31 combinations where a median of 3 put mmvt behind bcftools or
behind 0.2.0 were run 9 more times each, and the closest of them 21 times
(`dev/bench/results/2026-12-30-view-speed-close.tsv`): mmvt was faster than bcftools in all but
one (0.32 to 0.83 of its time), the `-r` query from BCF to `-O u` that takes 0.04 s, against
0.03 s for bcftools. That is start-up: mmvt loads the index into its own structures and starts
its threads, about 21 MB and 6,000 page faults against bcftools' 7 MB and 1,200, which costs 10
to 20 ms. Against 0.2.0, the reruns left two behind by their medians, both noisy: BCF to BGZF VCF
with `-s` on 2 samples (1.39 s against 1.23 s; an earlier round had 0.93 against 1.08) and
BGZF VCF to BGZF VCF with `-c 1` (2.92 against 2.61 s on one node, 1.68 against 1.71 s in 21 runs
on another); four BCF to BCF runs were level with it. At 8 threads mmvt was faster than `bcftools --threads 8` in 152 of 160; the other 8
are BCF to BCF runs of 0.6 s or less, within 0.04 s of bcftools. The table for 100 samples and no
filter (wall seconds, medians of 3):

| input | output | bcftools | 0.2.0 `-j 1` | now `-j 1` | bcftools `--threads 8` | 0.2.0 `-j 8` | now `-j 8` |
|---|---|---:|---:|---:|---:|---:|---:|
| VCF | VCF | 1.05 | 1.97 | 1.10 | 1.05 | 0.47 | 0.23 |
| VCF | BGZF VCF | 4.21 | 3.01 | 2.23 | 1.88 | 1.03 | 0.73 |
| VCF | BCF | 1.97 | 1.54 | 1.29 | 1.05 | 0.70 | 0.54 |
| VCF | `-O u` | 0.64 | 0.83 | 0.47 | 0.67 | 0.40 | 0.23 |
| BGZF VCF | VCF | 2.40 | 2.83 | 1.21 | 2.28 | 0.76 | 0.34 |
| BGZF VCF | BGZF VCF | 7.63 | 3.10 | 2.97 | 2.41 | 1.18 | 0.89 |
| BGZF VCF | BCF | 2.79 | 2.30 | 1.93 | 1.42 | 0.84 | 0.70 |
| BGZF VCF | `-O u` | 1.72 | 1.67 | 0.93 | 0.91 | 0.48 | 0.36 |
| BCF | VCF | 1.10 | 1.33 | 0.22 | 0.95 | 0.32 | 0.18 |
| BCF | BGZF VCF | 3.80 | 3.11 | 1.68 | 1.01 | 0.67 | 0.62 |
| BCF | BCF | 2.26 | 1.00 | 1.59 | 0.36 | 0.39 | 0.35 |
| BCF | `-O u` | 0.26 | 0.13 | 0.14 | 0.11 | 0.16 | 0.11 |

Two lines at one thread are noisy ones (runs on the shared nodes varied up to twofold): 9 more runs gave
0.56 s now, 1.38 s for 0.2.0 and 1.04 s for bcftools from VCF to VCF, and 0.99, 0.99 and 1.50 s
from BCF to BCF.

On real data (`dev/bench/results/2026-12-30-view-speed-real.tsv`): the 1000 Genomes 30x phased
chr22 VCF (3,202 samples, GT), the first 1,067,022 records of gnomAD v4.1 genomes chr22 (sites
only) and the first 63,516 records of the 1000 Genomes raw calls for chr22 (3,202 samples,
GT:AB:AD:DP:GQ:PL), each as BGZF VCF and as BCF, to every output, with no filter and, where there
are samples, with `-s` (10 samples) and `-G`. That is 56 combinations, one run each, and every
output had bcftools' bytes at 1 and 8 threads (112 of 112). At one thread mmvt took 0.29 to 1.22
times bcftools' wall time (median 0.56), where 0.2.0 was slower than bcftools in 21 of the 56; at
8 threads it took 0.07 to 0.96 times the time of `bcftools --threads 8`. The two single runs above
1, `-s` from the raw calls' VCF to BCF and to `-O u` (39.6 and 39.4 s against 32.4 and 32.9 s),
took 51.5 s against 74.2 s and 38.1 s against 64.4 s in 3 runs each on other nodes
(`2026-12-30-view-speed-real-reruns.tsv`). That file also repeats the closest cases on subsets
copied to node-local disk, 11 runs each. On the first 10,000 phased records `-s` took 0.77 s
against 1.43 s for bcftools; at 5852d3b, before GTs were read in one step, it was level with
bcftools (1.17 against 1.15 s on another node). On the first 3,000 raw-call records `-s` took
1.69 s against 1.86 s, but there mmvt's CPU time is level with bcftools' (1.96 against 1.86 s):
the one-thread gain comes from decompressing on a helper thread.

What made the difference, on profiles of these runs: records that pass unchanged go to BCF output
as the bytes they came in, `-G` writes a record's site fields as they are rather than
rebuilding the record, and INFO/AC and AN are recounted in one loop per GT width. VCF input reads all of a line's
sample columns in one pass, a diploid GT of one-digit or missing alleles in one step, guessing
each tag's number from the line before (checked), with a faster `strtod`; records mmvt encodes itself are not checked a second time. VCF output writes
diploid 8-bit GT and one-value 8-bit fields from tables, a sample at a time on the stack. Chunk and
output buffers are reused, and the VCF writer and `-a` allocate nothing per record. The rest of a
run is mostly BGZF (de)compression, which libdeflate does for both tools.
