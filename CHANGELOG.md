# Changelog

## Unreleased

- `mmvt query -f FORMAT` prints fields of each record as `bcftools query` (1.25) does, byte for
  byte, from VCF or BCF on `-j` threads: the fixed fields, INFO and FORMAT tags with `{N}`,
  `[...]` per sample with `%SAMPLE`, `%GT`, `%TGT`, `%IUPACGT` and `%PBINOM(TAG)`, `%LINE`,
  `%FORMAT`, `%INFO`, the `%_GT_TO_PROB3`-style fields, `-H`/`-HH`, `-l`, `-s`/`-S` (with `^`),
  `--force-samples`, `-u`, `-N` and `-o`. A GT keeps VCFv4.4's leading phase and an empty FORMAT
  String prints `.` (bcftools drops both); docs/query.md lists every difference. Library:
  `Query`, `QueryOpts`, `query_file`.

## 0.1.1 (Acroceras)

- GitHub releases carry `mmvt` binaries for Linux x86_64, macOS (Apple silicon and Intel) and
  Windows x86_64, built by cargo-dist. The library and the command are unchanged from 0.1.0.

## 0.1.0 (Bonellia)

- First version. `mmvt norm -f REF` left-aligns and trims indels and checks REF as
  `bcftools norm -f REF` (bcftools 1.25) does, with the same output byte for byte, including `-c
  e|w|x|wx`, the allele case (`-c c`, `-c C`) and `-w N`. Plain, gzip, BGZF or zstd VCF in; plain
  VCF or BGZF out, on all threads.
- The library writes VCF 4.3: `Header` (contigs from the reference's index, INFO, FORMAT, FILTER
  and ALT definitions, samples, mm-io provenance), `Record` (values formatted as htslib formats
  them, so `bcftools view` leaves the output unchanged) and `Writer` (plain or BGZF, normalised
  against a reference when given one). `Normaliser` and `normalise_file` normalise VCF text, with
  `AlleleCase` for the letter case.
- `mmvt::reader` reads VCF (plain, gzip, BGZF, zstd) as bcftools 1.25 reads it. Records are
  views into the reader's buffer, split into columns when asked for. INFO and FORMAT values are
  typed by the header, and every sample's GT goes into one matrix in htslib's encoding. Records come
  one at a time, or in chunks on several threads with the results in file order (`par_map`,
  `par_chunks`). Errors carry the line number. See `docs/reader.md`.
- A `<DEL>` with no END or SVLEN, which bcftools 1.25 moves to position 1, is moved there too, to
  match, and mmvt warns about it.
- BCF 2.2, as htslib 1.25 reads and writes it: `mmvt norm` reads BCF (sniffed) and writes it with
  `-O b`, `-O u` or a `.bcf` name (bcftools' rules for `-O` and names: a `.vcf` name writes plain VCF
  even with `-O z`), matching bcftools after decompression; `mmvt view` converts VCF and BCF as `bcftools
  view` does. `Writer` writes BCF (`WriterOpts::bcf`), and `mmvt::bcf` has the header dictionary,
  a typed record view, `format_record` (VCF from BCF) and `Encoder` (BCF from VCF).
- `mmvt::Reader` reads BCF too (BGZF or uncompressed, sniffed, from a file or stdin) through the
  same API, on one thread or several, and gives what it gives for the VCF bcftools 1.25 writes from
  that BCF. Values are read from the typed vectors and GT is copied into `Genotypes`; the few records
  whose values would read otherwise from text are read through that text. Errors name the record.
  See `docs/reader.md`.
