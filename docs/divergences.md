# mmvt and bcftools norm

`mmvt norm -f REF F --no-provenance` writes what `bcftools norm -f REF --no-version F` (bcftools
1.25) writes, byte for byte, on VCF that htslib writes unchanged. That includes VCF from mmvt's own
writer and VCF that has been through `bcftools view`. This page lists where the two differ, and the
bcftools 1.25 behaviour that mmvt copies on purpose.

## Where mmvt differs

- **Formatting of other input.** bcftools parses every record and writes it again through htslib.
  mmvt copies the input's bytes and changes only POS, REF, ALT and INFO/END of the records it
  realigns (and the letter case of alleles under `-c c` or `-c C`). On input htslib would rewrite,
  the variants agree but the text can differ. For example, htslib writes `AF=0.50` as `AF=0.5`, and
  adds a `##FILTER=<ID=PASS,...>` line when there is none.
- **Provenance.** bcftools adds `##bcftools_normVersion` and `##bcftools_normCommand` lines unless
  given `--no-version`. mmvt adds one `##mm={json}` line to files unless given `--no-provenance`.
- **Errors.** The messages differ. They name the file, the record (`chr1:23`) and the way out
  (`give -c w ...`). The exit status on an error is 1, not 255.
- **Warnings.** mmvt counts what bcftools passes over in silence: records moved further than `-w`
  (written out of order), and the unsized `<DEL>` records below.
- **Not supported.** `-g` (`--gff-annot`) and `--right-align` stop mmvt with an error. `-m`,
  `-d`, `-D`, `--old-rec-tag`, `-a`, `-c s`, `-N`, `-S`, regions and targets, `-W` (docs/index.md)
  and `-i`/`-e` (docs/expressions.md) are supported (docs/norm_ops.md).
- **Joining records (`-m +`) where bcftools 1.25 corrupts its memory.** A record without FORMAT/GT
  among 1 to 3 samples stops mmvt with an error (BCF-12); a haploid sample's Number=G field of one
  value is joined as missing where bcftools reads past it (BCF-13); `-m + -f --old-rec-tag` joins
  the records where bcftools crashes (BCF-14). docs/norm_ops.md and notes/bcftools_repros.md have
  the details; `tests/normops.rs` tests each.
- **Atomizing (`-a`) where bcftools 1.25 corrupts its memory.** A Number=A or R String FORMAT value
  that needs more bytes than htslib gave it: bcftools cuts it short in the first sample, and in
  later samples by one byte (mmvt copies both), and aborts ("realloc(): invalid pointer") where it
  needs more in a later sample, where mmvt stops with an error naming the record and sample
  (BCF-65). A biallelic record whose samples are all haploid, with a Number=G FORMAT field, given
  `*`: bcftools writes past its buffer and usually aborts; mmvt writes the values bcftools writes
  when it survives (BCF-67). AD and QS sums with missing values are copied (BCF-66).
- **BCF.** BCF input and output (`-O b`, `-O u`, `.bcf`) match bcftools after decompression; the
  compressed bytes match too except in about 1 in 1,000 outputs, where the libdeflate versions
  differ. A contig, FILTER, INFO or FORMAT name missing from a VCF's header gets, in BCF output,
  the line htslib assumes for it once a record written uses it, where `bcftools norm -O b` writes
  BCF that can't be read (BCF-03) and `bcftools view -O b` fails; to VCF, `mmvt norm` (every
  option) writes every record where `bcftools norm` fails at the first one written that uses such
  a name (docs/undeclared.md). With `-r`/`-R` and `--regions-overlap pos` or `variant`, a name
  first used by a record the index finds but the overlap rule leaves out gets its BCF number later
  than in bcftools, which reads that record (docs/norm_ops.md). A BCF record keeps INFO/END's bytes when norm leaves its value alone, where
  htslib re-encodes it (the same bytes for BCF from htslib). docs/bcf.md has the details, and the
  htslib bugs that reach BCF and VCF written from BCF.

## bcftools 1.25 behaviour mmvt copies

These changed between bcftools 1.20 and 1.25, or are easy to miss.

- **IUPAC codes in the reference** are read as their first base: R, W, M, D, H and V as A; Y, S
  and B as C; K as G. bcftools 1.20 read them as N. A VCF REF of N at a reference R is a mismatch.
- **Letter case.** Alleles keep the case they came with. Bases taken from the reference keep the
  reference's case: the anchor base a shifted indel gains, the bases it moves over, and a `<DEL>`'s
  REF. bcftools 1.24 wrote realigned alleles in uppercase. `-c c` writes REF in the reference's case,
  base by base, and each ALT in the case of the reference's first REF base. `-c C` writes uppercase.
  Neither changes a symbolic allele or a breakend's mate name, and both apply to every record
  written, realigned or not. With `-c c`, a REF that runs past the end of its sequence is an error.
- **Records left as they are:** any breakend ALT (single breakends such as `A.` and `.A` too), any
  `*`, a symbolic ALT among several ALTs (gVCF's `C,<*>` too), and symbolic alleles other than
  `<DEL...>` and `<DUP...>` of known length. bcftools 1.24 refused single breakends as bad ALTs.
- **`<DEL>` and `<DUP>` alleles** are realigned by the record's length on the reference (`rlen`):
  a `<DEL>`'s REF grows to cover the deleted bases, and a `<DUP>`'s ALT is built from the `rlen - 1`
  bases it duplicates. A `<DUP>` sized by END alone is realigned; one with `SVLEN=.` is left alone.
- **The record's length** is htslib's: INFO/END if it is an Integer; else SVLEN on `<DEL`, `<DUP`,
  `<CNV` and `<INV` alleles; else FORMAT/LEN for gVCF blocks; else the length of REF.
- **The left shift** is bcftools 1.25's `realign_left_shift`: alleles are rotated through the
  repeat, reading the reference in blocks of 100 bases that double up to 65,536, and padded with one
  anchor base.
- **ALT equal to REF** is an error only under `-c e`. Under `-c w` it is warned about, and under
  `-c x` the record is kept, because bcftools never leaves such records out.
- **`-c` letters.** e, w, x, c and C, in any combination but c with C; e wins over w and x. An
  empty `-c` or any other letter is an error.
- **The sort window.** A record that moves left is put back in order if it moves less than `-w`
  bases (default 1000) past the records before it. One that moves further is written where it is.
- **Split and joined records (`-m`) lose INFO and FORMAT fields whose names are missing from the
  header** (BCF-60): bcftools builds them through the header it made before reading. mmvt warns
  with the number of fields left out (docs/undeclared.md).
- **A NUL byte in the FORMAT column or a sample column** stops norm at that record, as htslib
  stops, also VCF to VCF where mmvt otherwise copies the line.

## A bcftools 1.25 bug mmvt reproduces

A `<DEL>` with neither END nor SVLEN has a length of 1 base. bcftools builds the realigned ALT from
that one base, so ALT equals REF. It then trims and shifts the record left like an empty indel, all
the way to position 1 of the sequence:

```text
input     chr1  62  del_unsized_to_pos1  T  <DEL>  30  PASS  SVTYPE=DEL
bcftools  chr1  1   del_unsized_to_pos1  C  <DEL>  30  PASS  SVTYPE=DEL
```

The output is out of order and can't be indexed. mmvt writes the same, to stay byte-identical. It
counts such records (`Stats::unsized_sv`) and warns. Give these records an SVLEN or an END before
normalising them. The case is in `tests/data/edge` (`del_unsized_to_pos1`), with bcftools' output.
bcftools 1.24 also moved a `<DUP>` with `SVLEN=.`; 1.25 leaves it (`dup_svlen_missing_kept`). The
report for upstream is in `ISSUES.md`.

## view -r and -R

`mmvt view -r/-R` writes what `bcftools view -r/-R` writes, byte for byte (docs/regions.md), with
these differences, each tested in `tests/regions.rs` (`cli::errors_as_bcftools`):

- **Errors** have mmvt's messages and exit status 1, not 255. A seek that fails part way (a damaged
  index, or one pointing past the end of the file) is reported after the records before it are
  written and the output closed, as bcftools does, but with status 1 rather than 12.
- **An empty `-r` list** (`-r ''`, `-r ','`) is an error; bcftools 1.25 crashes with a segmentation
  fault (`notes/bcftools_repros.md`, BCF-09).
- **htslib's warnings**, such as tabix's "Coordinate <= 0 detected" for a record at POS 0, are not
  printed.

mmvt copies one bcftools 1.25 bug here: tabix ends a `<DEL>` sized by SVLEN one base before htslib's
record length, so `-r` at its last base finds it in BCF but not in the same data as VCF.gz
(BCF-08; test `bcf_08_svlen_extent_differs_between_vcf_and_bcf`).

## mmvt view and bcftools view

`mmvt view --no-provenance` with bcftools view's subsetting and filtering options writes what
`bcftools view --no-version` 1.25 writes, except here (docs/view.md has the details):

- **`-g` after `-s` or `-S`** reads the genotypes of the samples kept. bcftools reads past them
  (BCF-10 in `notes/bcftools_repros.md`); test `bcf_10_genotype_filter_reads_the_samples_kept`.
- **`-A` after `-s` or `-S`** removes the unseen allele, where bcftools stops with "Problem updating
  genotypes" (BCF-11); test `bcf_11_trim_unseen_allele_after_subsetting`.
- **`-s` with `-S`, `-t` with `-T`** are refused; bcftools reads the value given last, as a file
  once `-S` or `-T` has been given anywhere.
- **`-v`, `-q`** are `--types` and `--min-af`; logging is `--verbose` and `--quiet`. No `-V` for
  the version.
- **A targets file with an index beside it** is refused (bcftools reads it through the index).
- **A contig, FILTER, INFO or FORMAT name missing from the header** is read as htslib reads it,
  with the same output as bcftools (docs/undeclared.md). To BCF, where bcftools refuses to write a
  record that uses one, mmvt writes it with the header line htslib assumed.
- **Not supported:** `-h`, `-H`, `--with-header`, `-l`. `-r`/`-R`
  (docs/regions.md) combine with these options: the regions pick the records, then the options run.
  `-i` and `-e` differ only as the next section says.

## mmvt sort and bcftools sort

`mmvt sort --no-provenance` writes what `bcftools sort` 1.25 writes, ties in the same order at
every `-m` (docs/sort.md). It differs in:

- **Provenance.** bcftools sort writes no version line; mmvt adds its `##mm=` line to files.
- **`-T`.** An existing directory gets `mmvt-sort.XXXXXX` made inside it; bcftools takes `-T` as a
  prefix whatever it is (`-T /scratch` makes `/scratchXXXXXX`). Anything else is a prefix in both.
  An empty `TMPDIR` counts as unset (bcftools makes `/bcftools.XXXXXX`).
- **Memory.** Nothing is allocated up front, input that fits in `-m` is never written to temporary
  files, and with more than one thread up to two blocks are in memory.
- **Errors** exit 1 naming the record (bcftools 255), and leave no output and no temporary files.
  Tested in `tests/sort.rs` (`records_bcftools_sort_refuses_leave_no_temporary_files`).

## mmvt concat and bcftools concat

`mmvt concat --no-provenance` writes what `bcftools concat` 1.25 writes for files joined in order
and for overlapping files with `-a` (docs/concat.md), with two bcftools bugs not copied and two
copied:

- **BCF-40, not copied.** VCF files written to a `.bcf` name without `-O b` or `-O u` give BCF;
  bcftools writes VCF lines after a BCF header (exit 0), which nothing can read. Test:
  `bcf_40_vcf_written_to_a_bcf_name_is_bcf`.
- **BCF-41, not copied.** Where bcftools reads records (BCF out or BCF in), a record it can't read
  ends that file in silence and bcftools exits 0 without the rest of it; mmvt refuses the record.
  Test: `bcf_41_a_record_that_cannot_be_read_is_an_error`.
- **BCF-42, copied.** bcftools never refuses records out of order within a contig (its check
  compares with the contig's start, -1). mmvt writes them too, so that the output matches, and
  warns with their number. Test: `bcf_42_records_out_of_order_pass_as_in_bcftools`.
- **BCF-71, copied.** `-a -r/-R` without `--regions-overlap` takes records by POS (0), though
  bcftools' usage gives 1 (record) as the default. Test (tests/synced.rs):
  `bcf_71_concat_regions_overlap_defaults_to_pos`.
- **Messages** differ, and errors exit 1 (bcftools 255); a bad `-d` mode, or `-d`, `-D`, `-r`, `-R`
  without `-a`, is a command-line error (exit 2) before anything is written, where bcftools
  writes the header first for a bad `-d`. `-n` output matches after decompression; the blocks it
  compresses again can differ in their compressed bytes, as the libdeflate versions differ.
  `--ligate` and its options are not supported.

## --write-index

`-W`/`--write-index` on `view`, `norm`, `sort` and `concat` writes the index bcftools 1.25 writes,
byte for byte (docs/index.md), but:

- **Refused before anything is written:** standard output, output that would not be BGZF, and
  `concat --naive`, with exit status 2. bcftools finds out after creating the output file (for
  `sort`, after sorting) and exits 255.
- **Unsorted records** stop mmvt with htslib's message ("Unsorted positions on sequence #1: 300
  followed by 200") and exit status 1, 255 in bcftools; neither writes the index.
- **BCF-85, copied.** In BGZF VCF, a sequence that comes back after others is listed twice in the
  index, as bcftools lists it, and a region query finds only its first block; mmvt warns. For BCF
  both refuse it. Test: `bcf_85_a_contig_that_comes_back_is_indexed_twice_with_a_warning`.
- **`mmvt norm` takes the span of a record it changes from the text it writes,** where bcftools
  takes the `rlen` in memory, which htslib works out again from the changed record. They agree on
  every case the harness makes (dev/index/fuzz_diff.sh: `norm -d`, `-m-`, `-m+`, `-m-any`, and
  `-f` and `-m- -f` on gen_vcf's realigned SVs). They could differ for a record realigned with an
  INFO/END the header does not declare as one Integer, whose `rlen` bcftools takes at the old POS.
  A BCF record that norm leaves alone, or a part of one it splits, is indexed by its own `rlen`,
  as in bcftools; so are the records of `view`, `sort` and `concat`.
- **Names missing from the header.** Where mmvt's output differs from bcftools' (BCF whose header
  has the lines htslib assumed; `norm` to VCF, where bcftools stops), the index is that of mmvt's
  file: for BCF, bcftools' with every offset moved by the header's growth (docs/index.md).
- **Indexing the finished file** with `bcftools index` or `tabix -p vcf` gives another index than
  the one written with it in two cases, both htslib's (docs/index.md): BCF-08, and a CSI for VCF
  whose `##contig` lines have no length (8 levels against 6).
- **Compressed bytes** are bcftools' when bcftools is built with libdeflate 1.27 (mmvt's); with
  another libdeflate the blocks compress to other bytes and the index's offsets follow them.

## Filter expressions (`-i`, `-e`, query's functions)

In `view`, `query` and `norm`, and in query's `%N_PASS(...)` and functions, mmvt evaluates bcftools
1.25's expressions as it does, except here (docs/expressions.md has the details; each case has a
reproduction in `notes/bcftools_repros.md` and a test of its name in `tests/expr.rs`):

- **A tag absent from the record has no values.** bcftools uses the last record's values for the
  per-sample functions and `COUNT` of a FORMAT field the record lacks (BCF-51), in `-i`/`-e` and in
  query's functions, and the last record's string for `INFO/TAG=@file` when the tag is absent,
  crashing if no record before had it (BCF-52). mmvt can't copy this and stay independent of `-j`.
- **In view and norm, per-sample or not is fixed when the expression is compiled.** bcftools makes
  a value computed from FORMAT fields per-sample at the first record where its operands have
  values, and compares it as a site value before that, or throughout if it never has values
  (BCF-57). mmvt's `view` and `norm` treat it as bcftools does from that record on; `query` copies
  bcftools.
- **AC, AN, AF, MAC and MAF counted on the fly are each record's own.** bcftools can give a filter
  that doesn't see every record (`view -v snps -i 'MAF>0.05'`, query's `%N_PASS()` and functions
  with `-i`/`-e`) an earlier record's counts (BCF-58). mmvt warns in those cases.
- **`norm --old-rec-tag X -i/-e` naming X works.** bcftools 1.25 compiles the expression before it
  syncs the header that the tag's line was added to, and crashes unless `-a` is given (BCF-59;
  fixed on bcftools' develop branch). mmvt reads X as the String tag that line declares, as
  bcftools does with `-a`.
- **mmvt stops with an error where bcftools crashes, aborts or reads memory it has not set:**
  `%N_PASS` of an expression without FORMAT fields (BCF-53), `AC`/`AN`/`AF`/`MAC`/`MAF` with neither
  INFO/AC and AN nor samples (BCF-54), two FORMAT strings compared (BCF-55), negative indexes
  (BCF-56), arithmetic and functions on strings, a String tag holding numbers, an undefined `%`,
  `fisher()` without arguments, a query function whose number of values changes between records,
  arithmetic between FORMAT values of different samples, a subscripted FORMAT value read at
  samples its subscript leaves out, `binom()` of an allele past the last sample's values, and
  `N_MISSING`/`F_MISSING` at a record without GT (BCF-57). The message ends with what bcftools
  1.25 does there.
- **Copied:** `ID!~"x"` is not negated and selects what `ID~"x"` selects (BCF-50); an allele
  subscript on `AC`/`AF` counted from the genotypes is ignored (bcftools issue #2623, a 1.25
  regression).
- **Errors** have mmvt's prefix and exit status 1; bcftools exits 255. Where bcftools stops at a
  record (for example "Incompatible number of per-sample values in comparison"), mmvt stops at the
  same record, but bcftools loses the output it had buffered and mmvt has written it.

## mmvt query

`mmvt query -f FORMAT` prints what `bcftools query -f FORMAT` (1.25) prints, byte for byte, but
in these cases, each with a test in `tests/query.rs` and a reproduction in
`notes/bcftools_repros.md`:

- **A left-out GT (BCF-04)** prints `.` in `%GT`, `%TGT`, `%IUPACGT` and `%FORMAT`, not `-65`.
  `%LINE` keeps bcftools' `-65`.
- **An empty FORMAT String (BCF-06)** prints `.`; bcftools leaves the whole sample out of `[...]`.
- **VCFv4.4's leading phase (BCF-07)** is kept in `%GT`, `%TGT`, `%IUPACGT` and `%FORMAT`, as
  `bcftools view` writes it (`|0/1`); bcftools query drops it.
- **`-H` with `%LINE` (BCF-20)** prints the records without a header line; bcftools fails.
- **`-s` keeping no sample (BCF-21)**: the samples stay out; bcftools brings them back after a
  record with an undefined tag.
- **`%_GT_TO_PROB3`, `%_PL_TO_PROB3`, `%_GP_TO_PROB3` from VCF (BCF-22)** print as from BCF;
  bcftools fails unless the format has another FORMAT field.
- **A NUL byte in the FORMAT column** (`GT\0`) passes; bcftools stops there when the format reads
  the samples (docs/undeclared.md). A NUL in a GT that the format prints stops both.
- **`--disable-automatic-newline` (BCF-72)** takes no value, as `-N`; bcftools' long option
  takes one (and so swallows the next option). Test (tests/synced.rs):
  `bcf_72_disable_automatic_newline_takes_no_value`.
- **`%TBCSQ` past the INFO/BCSQ list (BCF-74)** prints an empty consequence; bcftools reads past
  its array (undefined behaviour). The in-range part of BCF-74, missing values read as bits, is
  copied. Test: `bcf_74_tbcsq_counts_a_missing_value_as_bits`.
- **Several files with targets dropping one record of a pair (BCF-75)**: mmvt stops with an
  error; bcftools fails an assertion (abort). Test: `bcf_75_a_paired_record_dropped_by_targets_is_an_error`.

Copied: `-v` ignoring `--regions-overlap` and `--targets-overlap` (BCF-70) and a record at POS 0
being in every target on its sequence (BCF-73, `view -t` too), with tests in tests/synced.rs.

bcftools' undefined behaviour (`%_GT_TO_HAP2` at a haploid site with GT last in FORMAT, `%RSX` of
a one-character ID, `%_GT_TO_HAP` with no sample at the start of a line), BCF records mmvt reads
as text, invalid empty sample columns, errors and exit status: see docs/query.md, which also lists
the bcftools behaviour mmvt copies (BCF-23 among it).
