# Changelog

## Unreleased

- First version. `mmvt norm -f REF` left-aligns and trims indels and checks REF as
  `bcftools norm -f REF` (bcftools 1.25) does, with the same output byte for byte, including `-c
  e|w|x|wx`, the allele case (`-c c`, `-c C`) and `-w N`. Plain, gzip, BGZF or zstd VCF in; plain
  VCF or BGZF out, on all threads.
- The library writes VCF 4.3: `Header` (contigs from the reference's index, INFO, FORMAT, FILTER
  and ALT definitions, samples, mm-io provenance), `Record` (values formatted as htslib formats
  them, so `bcftools view` leaves the output unchanged) and `Writer` (plain or BGZF, normalised
  against a reference when given one). `Normaliser` and `normalise_file` normalise VCF text, with
  `AlleleCase` for the letter case.
- A `<DEL>` with no END or SVLEN, which bcftools 1.25 moves to position 1, is moved there too, to
  match, and mmvt warns about it.
