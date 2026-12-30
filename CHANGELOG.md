# Changelog

## Unreleased

- Region queries, as `bcftools view -r/-R` (bcftools 1.25) makes them, byte for byte: `mmvt view -r
  REG[,...]`, `-R FILE` (TSV, BED, VCF, or bgzipped with a tabix index), regions after the file and
  `--regions-overlap pos|record|variant`, on BGZF VCF with a `.tbi` or `.csi` index and BCF with a
  `.csi`, to any output type. In the library, `Reader::query`, `query_range` and `query_regions`
  (with `mmvt::region::Regions`) give the same record views, `par_map` and `par_chunks` included;
  `convert_regions` is the command's conversion. Indexes are read, not written. See docs/regions.md.
- Two bcftools 1.25 bugs found on the way are in notes/bcftools_repros.md: BCF-08 (a `<DEL>` sized by
  SVLEN is found by `-r` at its last base in BCF but not in VCF.gz; copied) and BCF-09 (`-r ''`
  crashes; mmvt reports an error).
- `mmvt view` subsets samples and filters records as `bcftools view` 1.25 does, with the same
  output byte for byte: `-s`/`-S` (with `^` and `--force-samples`), INFO/AC and AN recounted
  unless `-I`, `-a`, `-A`, `-G`; `-v`/`-V`, `-m`/`-M`, `-c`/`-C` and `-q`/`-Q` (with `:nref`,
  `:alt1`, `:minor`, `:major`, `:nonmajor`), `-k`/`-n`, `-p`/`-P`, `-x`/`-X`, `-u`/`-U`, `-g`, `-f`;
  and streamed targets, `-t`/`-T` with `^` and `--targets-overlap`. VCF or BCF in and out, the same
  output on any number of threads. Two bcftools bugs are not copied (`-g` and `-A` after `-s`, BCF-10
  and BCF-11). `-r` and `-R` combine with all of them, as in bcftools. See docs/view.md. The
  library has the same in `mmvt::view` (`view_file`, `view_regions`, `ViewOpts`).
- **Changed:** `-q` and `-v` are no longer mmvt's global quiet and verbose flags, because `view`
  needs them for bcftools' `--min-af` and `--types`. Use `--quiet` and `--verbose` (`mmvt norm`
  still takes `-q` and `-v`). `mmvt view` has no `-V`/`--version` (`mmvt --version` still works).
- `mmvt view` and `mmvt norm` read VCF records that use a contig, FILTER, INFO or FORMAT name
  missing from the header as htslib does, with a warning naming each. BCF output gets the header
  line htslib assumes for each, so bcftools reads it back (`bcftools norm -O b` writes BCF it can't
  read); VCF output keeps the header, as bcftools does. BCF to stdout can take such lines only for
  names first used in the first 32 MiB of input; a file takes any.
- `mmvt sort` sorts VCF or BCF as `bcftools sort` 1.25 does, with the same output byte for byte
  and ties in the same order at every `-m`. Blocks that don't fit in `-m` go to temporary files
  in `-T` (removed afterwards, also after an error) and are merged as bcftools merges them. The
  output is the same on any number of threads (docs/sort.md).
- `mmvt concat` joins files in order as `bcftools concat` 1.25 does: headers merged as htslib
  merges them, samples and contig blocks checked, VCF lines copied VCF to VCF and records
  renumbered otherwise; `-f` file lists, `-n` (BGZF blocks copied) and `--naive-force`. Where
  bcftools writes VCF text into a `.bcf` file (BCF-40) or drops the rest of a file at a record it
  can't read (BCF-41), mmvt writes BCF or refuses the record (docs/concat.md).
- Library: `sort_file` with `SortOpts` (module `vcfsort`) and `concat_files` with `ConcatOpts`
  (module `vcfconcat`).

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
