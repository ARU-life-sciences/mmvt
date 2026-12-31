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

dev/README.md says how to run these.

## Speed

One job on an 8-core node (job 859329): 999,882 random records with 100 samples on a 549 Mb
genome (`dev/bench/view.sh`), medians of 3 runs, in seconds of wall time. Input is BGZF VCF with
plain VCF out, or BCF with `-O u` out.

| filter | input | bcftools | mmvt `-j 1` | mmvt `-j 8` |
|---|---|---:|---:|---:|
| `-s` 10 of 100 samples | VCF | 11.96 | 11.80 | 2.84 |
| `-s` 10 of 100 samples | BCF | 3.54 | 2.04 | 0.78 |
| `-v snps -m2 -M2` | VCF | 15.44 | 15.33 | 3.50 |
| `-v snps -m2 -M2` | BCF | 2.58 | 1.23 | 0.88 |
| `-c 1` | VCF | 15.06 | 17.26 | 4.11 |
| `-c 1` | BCF | 5.91 | 2.02 | 1.38 |

mmvt at 8 threads used up to 251 MB of anonymous memory (`-c 1` on BCF), bcftools 5 MB. The full
table, with CPU time and memory, is `dev/bench/results/2026-12-29-view-bcftools1.25.tsv`.
