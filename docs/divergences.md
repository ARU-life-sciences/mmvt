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
- **Not supported.** `-c s`, `-m`, `-d`, `-D`, `-a`, and the other bcftools norm options not in
  `mmvt norm -h`.
- **BCF.** BCF input and output (`-O b`, `-O u`, `.bcf`) match bcftools after decompression; the
  compressed bytes match too except in about 1 in 1,000 outputs, where the libdeflate versions
  differ. Writing BCF fails on a tag missing from the header, where `bcftools norm -O b` writes BCF
  that can't be read. A BCF record keeps INFO/END's bytes when norm leaves its value alone, where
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

bcftools' undefined behaviour (`%_GT_TO_HAP2` at a haploid site with GT last in FORMAT, `%RSX` of
a one-character ID, `%_GT_TO_HAP` with no sample at the start of a line), BCF records mmvt reads
as text, invalid empty sample columns, errors and exit status: see docs/query.md, which also lists
the bcftools behaviour mmvt copies (BCF-23 among it).
