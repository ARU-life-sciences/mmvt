# Changelog

## Unreleased

- `mmvt norm -m -|+[snps|indels|both|any]` splits multiallelic records and joins records at one
  position, `-d snps|indels|both|all|exact|none` (and the deprecated `-D`) drops duplicates, and
  `--old-rec-tag TAG` records what each realigned record was, as `bcftools norm` 1.25 does them,
  byte for byte, with or without `-f`: Number=A, R and G fields split and joined, GT renumbered,
  AC and AN counted again on joining (`--no-update`), `--multi-overlaps`, `--keep-sum AD`,
  `--force`, `-s`. VCF and BCF in and out, the same output on every thread count. Library:
  `normalise_ops` with `NormOps`. docs/norm_ops.md has the details.
- Without `-f`, `mmvt norm` runs when given `-m`, `-d` or `-c C`. Options given twice are read as
  bcftools reads them (the letters of `-c` add up; the last `-m` or `-d` wins).
- Fixed: BCF written from BCF input gave a realigned record with an INFO/END that kept its value
  (such as `GCAATT>GCAAAT` at 10 with `END=14`, which becomes `T>A` at 14) the length END minus the
  old POS, where bcftools takes END minus the new POS.
- Where bcftools 1.25 corrupts its memory joining records, mmvt stops with an error (a record
  without GT among 1 to 3 samples), writes missing values (a haploid Number=G field of one value),
  or joins (`-m + -f --old-rec-tag`, which crashes bcftools): BCF-12 to BCF-14 in
  notes/bcftools_repros.md.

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
