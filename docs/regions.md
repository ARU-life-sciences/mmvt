# Regions: reading part of an indexed VCF or BCF

`mmvt view -r` and `-R`, and `Reader::query` in the library, read only the records in some regions
of an indexed file, as `bcftools view -r/-R` (bcftools 1.25, htslib 1.25) does. The records, their
order and the output bytes are the same as bcftools'. This page says what is read, how the regions
are taken, and where mmvt and bcftools differ.

## Input

Regions need a BGZF-compressed VCF with a tabix (`.tbi`) or CSI (`.csi`) index, or a BCF with a CSI
index, as `bcftools index`, `tabix -p vcf` or `tabix -C` write them, or as mmvt's and bcftools'
`--write-index` writes them (docs/index.md). The index is looked for as htslib looks for it: `FILE.csi`, then `FILE` with its last
extension replaced by `.csi` (`calls.csi` for `calls.bcf`), then, for VCF, `FILE.tbi` and the name
with `.tbi` in place of its extension. An index older than the file is warned about ("the index
file is older than the data file") and used. Contigs longer than 2^29 bases (536,870,912) need a
CSI index; a tabix index can't hold them.

What can't be read with regions, each an error, as in bcftools: standard input, plain or gzip (not
BGZF) VCF, and a file without an index.

## The command

```sh
mmvt view -r chr1:10000-20000,chr2 calls.vcf.gz -o part.vcf.gz
mmvt view -R regions.bed calls.bcf -O u -o part.bcf
mmvt view calls.vcf.gz chr1:10000-20000 chr2          # regions after the file
mmvt view -r chr1:1-500000 --regions-overlap variant calls.bcf
```

`-r` takes a comma-separated list. A region is `CHR`, `CHR:POS`, `CHR:BEG-END` or `CHR:BEG-`,
1-based and inclusive. Numbers can have decimals and `k`, `m` or `g` suffixes (`10k`, `1.5m`), as
htslib reads them, but no thousands separators: a comma always ends a region, so `chr1:1,000` is
position 1 of chr1 and all of a contig named `000`. htslib reads `CHR:-N` as a negative position:
`chr1:-1` is the whole of chr1, and `chr1:-500` fails to seek. A contig whose name contains `:`
must be put in braces: `{HLA:1}` is contig `HLA:1`, while `HLA:1` is position 1 of contig `HLA`,
and `{HLA:1}:5-10` a range of it. A contig the file doesn't know, or has no records on, selects
nothing, without an error.

`-R FILE` reads regions from a file, one per line: tab-separated `CHR BEG [END]`, 1-based and
inclusive, or 0-based half-open when the name ends in `.bed` or `.bed.gz`. A VCF given as a regions
file uses its CHROM and POS. Lines starting with `#` are skipped, and an empty line ends the list,
as in htslib. The columns are fixed by the first line: a two-column line after three-column lines
is an error. A regions file compressed with bgzip and indexed with tabix is read through its index,
one contig at a time, in the file's order.

As in bcftools, only one of `-r` and `-R` counts: the last one given, read as a file if `-R`
appeared anywhere. Regions after the input file are joined into one list when neither is given.

The regions combine with `view`'s subsetting and filtering options (`-s`, `-v`, `-c`, `-t` and the
rest, docs/view.md): the regions pick the records, then the options run on them, as in bcftools.

`--regions-overlap` decides which records a region keeps (bcftools' option, the same names):

- `pos` (or 0): records whose POS is in a region.
- `record` (or 1, the default): records any of whose bases on the reference, POS to POS + length -
  1, are in a region. The length is htslib's `rlen`: INFO/END if given, else SVLEN on `<DEL>`-like
  alleles, else FORMAT/LEN for gVCF blocks, else the length of REF.
- `variant` (or 2): records whose variant bases are in a region, from the first base after the
  part every ALT shares with REF (an insertion or deletion starts after its anchor base).

The output can be any type `mmvt view` writes (`-O v|z|b|u`), and `-j` threads do not change it.

## Which records, in which order

bcftools reads regions through htslib's synced reader, and mmvt reproduces it:

- Each contig's regions are sorted and merged where they overlap (the lines of an indexed regions
  file are not sorted, and are merged where they overlap or touch). The contigs are visited in the
  order the list names them first, not in the file's order: `-r chr2,chr1` writes chr2's records
  first.
- Each record is written once, even when several regions contain it.
- A record is found by the index if its extent overlaps a region, and then kept or dropped by the
  `--regions-overlap` rule.
- A record at POS 0 is never kept by `pos` or `record`, and by `variant` only when the list has two
  or more regions on its contig, merged or not: htslib reads POS 0 as position -1, and its test for
  a contig with one region differs from the one for several.
- For BGZF VCF, which records are looked at comes from tabix's reading of each line, and for BCF
  from htslib's `rlen`. These differ for a `<DEL>` sized by SVLEN: tabix ends it one base short, so
  `-r` at its last base finds it in a BCF and not in the same data as VCF.gz. mmvt copies this
  (`notes/bcftools_repros.md`, BCF-08).

## The library

```rust
use mmvt::region::{Overlap, Regions};
use mmvt::{Reader, ReaderOpts};

let mut r = Reader::open("calls.vcf.gz", &ReaderOpts::default())?;
r.query("chr1:10000-20000,chr2")?;               // a -r list
while let Some(rec) = r.next()? {
    println!("{} {}", String::from_utf8_lossy(rec.chrom()), rec.pos());
}
r.query_range("chr3", 1..=500_000)?;              // one contig and interval, 1-based
let regions = Regions::from_file("regions.bed")?.with_overlap(Overlap::Variant);
r.query_regions(&regions)?;                       // a -R file
```

A query gives the same `RecordView`s as reading the whole file, and `par_map` and `par_chunks` work
on it, with the results in file order. Each query replaces the one before. `Regions::parse`,
`Regions::from_file` and `Regions::push` build region lists; `query_warnings()` has the index's
warnings. `mmvt::convert_regions` is what `mmvt view -r` runs.

## Speed

On 10 million records (`dev/region/bench.sh`, an 8-core node, medians of 5 runs, plain VCF out;
`dev/bench/results/2026-12-29-regions-bcftools1.25.tsv`), wall seconds:

| query | input | bcftools 1.25 | mmvt -j 1 | mmvt -j 8 |
|---|---|---|---|---|
| 1,000 regions of 1 to 50 kb (455,738 records), `-r` | VCF.gz | 1.00 | 0.97 | 0.36 |
| the same, `-R` file | VCF.gz | 1.00 | 0.97 | 0.40 |
| a whole contig and 2 × 20 Mb (1,285,773 records) | VCF.gz | 4.75 | 2.16 | 0.70 |
| 1,000 regions, `-r` | BCF | 0.86 | 0.65 | 0.22 |
| the same, `-R` file | BCF | 1.11 | 0.73 | 0.24 |
| a whole contig and 2 × 20 Mb | BCF | 2.19 | 1.73 | 0.50 |

On one thread most of mmvt's time goes into writing VCF as htslib does: each VCF line is encoded
and formatted again, as in a whole-file `mmvt view`. In a profile of the 1,000-region query on
VCF.gz at one thread, that took about 45% of the time, decompression 13%, and picking the lines
about a tenth. Peak memory was 14 to 20 MB on one thread and 53 to 156 MB on eight; bcftools
used 6 to 9 MB.

## Where mmvt and bcftools differ

- **Errors** have mmvt's messages and exit status 1, not 255. A failure to seek in the middle of a
  file (a damaged index, or one that points past the end) is reported after the records before it
  are written and the output is closed, as bcftools does, but with exit status 1, not 12.
- **An empty `-r` list** (`-r ''` or `-r ','`) is an error. bcftools crashes with a segmentation
  fault (`notes/bcftools_repros.md`, BCF-09).
- **htslib's warnings** on standard error, such as tabix's "Coordinate <= 0 detected" for a record
  at POS 0, are not printed. Standard output is the same.
- **Not supported:** remote files, the `##idx##` file name syntax, and index files named apart from
  the data (`bcftools view -r ... FILE##idx##INDEX`).

## How it is checked

- `tests/regions.rs` runs 450 cases (`tests/data/region/cases.txt`) through `mmvt view` and
  `Reader::query_regions`, and compares them with bcftools 1.25's output kept in `expected.txt`
  (made by `dev/region/expected.sh`). They cover region boundaries at POS and END, deletions over
  a region's start, symbolic alleles with END and SVLEN, gVCF blocks, POS 0, a contig named
  `HLA:1`, contigs over 2^29 bases (CSI only), unsorted and overlapping regions, every
  `--regions-overlap`, tabix and CSI indexes, bgzipped and indexed regions files, and the errors.
- `dev/region/fuzz_diff.sh` compares mmvt with bcftools on random files and regions from
  `examples/region_gen`: VCF.gz with CSI and tabix, BCF, `-r` lists, `-R` files (TSV, BED,
  unsorted, bgzipped with an index), regions after the file, every overlap, output type and 1 or 4
  threads. 800 seeds (720 of 3,000 records, 80 of 30,000): 102,977 checks, 0 differ.
- `examples/fuzz_regions.rs` feeds corrupt indexes, corrupt BGZF data, random region lists and
  corrupt regions files to the reader: 16 seeds of 400,000 inputs gave no panic, hang or huge
  allocation.
