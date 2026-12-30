# Changelog

## Unreleased

- Reading BCF is faster. A record is walked once, making htslib's checks (`bcf_record_check`,
  with the same errors at the same record) and the tests for reading it through its text
  together; only a record that needs more goes the general way. On 2 samples, counting records
  takes 27% fewer instructions than in 0.1.1 and the genotype matrix 24% fewer. BCF is read in
  buffers of one size, which the allocator reuses: 6,227 page faults where 0.1.1 had 60,168 on 10
  million records.
- The VCF text of a BCF record (made when a text accessor asks for it, or for a record read
  through its text) was split again from the start for each sample and INFO entry, so reading
  every sample was quadratic in the samples. Its columns are now found once: 300 records of the
  1000 Genomes raw calls (3,202 samples) took 34 s to read every field from BCF, now 0.3 s.
- Reading every field of VCF is faster: a plain Integer or decimal is read as it is found, in one
  pass, which wins back what reading BCF through the same API cost (instructions against 0.1.1:
  -17% on 2 samples, -9% on 100).
- An INFO entry's text from BCF (`Info::raw`, and `str()` of a String) no longer formats the
  whole record: it comes from CHROM to INFO alone. Reading every field of 300 records of the
  phased 1000 Genomes BCF (3,202 samples) took 576M instructions, now 244M; the whole file
  took 241.7 s in 0.1.1 and takes 102.4 s, as long as its BGZF VCF (103.4 s).
- `info(name)` on a long VCF INFO column searches for the name instead of walking every entry:
  looking up each of gnomAD's 240 INFO fields by name on 20,000 records took 9.8 s, now 1.8 s.
- `dev/reader/real_check.sh` checks the reader, `mmvt view` and `mmvt norm` against bcftools on a
  real VCF and its BCF, and `dev/reader/old_bcf.sh` checks BCFs written by other bcftools builds
  (1.9 to 1.24); results for 1000 Genomes chr22 (3,202 samples), part of gnomAD v4.1 chr22 and
  bcftools 1.9 to 1.24 are in `dev/bench/results/` and docs/reader.md.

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
