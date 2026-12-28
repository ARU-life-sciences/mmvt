# Changelog

## Unreleased

- First version. `mmvt norm -f REF` left-aligns and trims indels and checks REF as
  `bcftools norm -f REF` (bcftools 1.24) does, with the same output byte for byte, including `-c
  e|w|x|wx` and `-w N`. Plain, gzip, BGZF or zstd VCF in; plain VCF or BGZF out, on all threads.
- The library writes VCF 4.3: `Header` (contigs from the reference's index, INFO, FORMAT, FILTER
  and ALT definitions, samples, mm-io provenance), `Record` (values formatted as htslib formats
  them, so `bcftools view` leaves the output unchanged) and `Writer` (plain or BGZF, normalised
  against a reference when given one). `Normaliser` and `normalise_file` normalise VCF text.
- Records that bcftools 1.24 moves to position 1 (a `<DUP>` with `SVLEN=.`, a `<DEL>` with no
  END or SVLEN) are moved there too, to match, and mmvt warns about them.
