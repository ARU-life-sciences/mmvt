# mmvt and bcftools norm

`mmvt norm -f REF F --no-provenance` writes what `bcftools norm -f REF --no-version F` (bcftools
1.24) writes, byte for byte, on VCF that htslib writes unchanged. That includes VCF from mmvt's own
writer and VCF that has been through `bcftools view`. This page lists where the two differ, and the
bcftools 1.24 behaviour that mmvt copies on purpose.

## Where mmvt differs

- **Formatting of other input.** bcftools parses every record and writes it again through htslib.
  mmvt copies the input's bytes and changes only POS, REF, ALT and INFO/END of the records it
  realigns. On input htslib would rewrite, the variants agree but the text can differ. For example,
  htslib writes `AF=0.50` as `AF=0.5`, and adds a `##FILTER=<ID=PASS,...>` line when there is none.
- **Provenance.** bcftools adds `##bcftools_normVersion` and `##bcftools_normCommand` lines unless
  given `--no-version`. mmvt adds one `##mm={json}` line to files unless given `--no-provenance`.
- **Errors.** The messages differ. They name the file, the record (`chr1:23`) and the way out
  (`give -c w ...`). The exit status on an error is 1, not 255.
- **Warnings.** mmvt counts what bcftools passes over in silence: records moved further than `-w`
  (written out of order), and the unsized structural variants below.
- **Not supported.** BCF input or output (`-O b`, `-O u`), `-c s`, `-m`, `-d`, `-D`, `-a`, and the
  other bcftools norm options not in `mmvt norm -h`.

## bcftools 1.24 behaviour mmvt copies

These changed between bcftools 1.20 and 1.24, or are easy to miss.

- **IUPAC codes in the reference** are read as their first base: R, W, M, D, H and V as A; Y, S
  and B as C; K as G. bcftools 1.20 read them as N. A VCF REF of N at a reference R is a mismatch.
- **`<DUP>` alleles** are realigned by SVLEN: the duplicated bases are fetched from the reference.
  `<DEL>` alleles are realigned by the record's length on the reference.
- **The record's length** is htslib's: INFO/END if it is an Integer; else SVLEN on `<DEL`, `<DUP`,
  `<CNV` and `<INV` alleles; else FORMAT/LEN for gVCF blocks; else the length of REF.
- **ALT equal to REF** is an error only under `-c e`. Under `-c w` it is warned about, and under
  `-c x` the record is kept, because bcftools never leaves such records out.
- **The sort window.** A record that moves left is put back in order if it moves less than `-w`
  bases (default 1000) past the records before it. One that moves further is written where it is.

## A bcftools 1.24 bug mmvt reproduces

A `<DUP>` with `SVLEN=.`, or a `<DEL>` with neither END nor SVLEN, has a length of 1 base. bcftools
builds the realigned ALT from that one base, so ALT equals REF. It then trims and shifts the record
left like an empty indel, all the way to position 1 of the sequence:

```text
input     chr1  60  dup_svlen_missing_to_pos1  G  <DUP>  30  PASS  SVLEN=.;SVTYPE=DUP
bcftools  chr1  1   dup_svlen_missing_to_pos1  C  <DUP>  30  PASS  SVLEN=.;SVTYPE=DUP
```

The output is out of order and can't be indexed. mmvt writes the same, to stay byte-identical. It
counts such records (`Stats::unsized_sv`) and warns. Give these records an SVLEN or an END before
normalising them. Both cases are in `tests/data/edge` (`dup_svlen_missing_to_pos1`,
`del_unsized_to_pos1`), with bcftools' output.
