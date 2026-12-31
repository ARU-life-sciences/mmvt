# Changelog

## Unreleased

- bcftools 1.25's filter expressions, with the same output byte for byte: `mmvt view -i/-e`,
  `mmvt query -i/-e` (records, and the samples `[...]` prints), `mmvt norm -i/-e` (the records
  that fail are written as they are), and query's `%N_PASS(EXPR)` and functions (`%SUM(FMT/AD)`,
  `%sMAX(FMT/DP)`, `%SMPL_MEAN(...)`, ...). Comparisons of CHROM, POS, ID, REF, ALT, QUAL, FILTER,
  INFO and FORMAT values, `&&`, `||`, `&`, `|` and parentheses, arithmetic, missing values,
  sample and value subscripts, TYPE, N_ALT, N_SAMPLES, ILEN, AC, AN, AF, MAC, MAF, N_MISSING,
  F_MISSING, GT classes, `~`/`!~` regexes, `@file` lists and the functions, as filter.c computes
  them. `perl:` expressions stop with an error. In the library, `mmvt::expr::Filter`. See
  docs/expressions.md.
- Ten bcftools 1.25 bugs found on the way are in notes/bcftools_repros.md (BCF-50 to BCF-59).
  `ID!~` selecting what `ID~` selects is copied (BCF-50); where bcftools crashes, aborts or reads
  memory it has not set, mmvt stops with an error (BCF-53 to BCF-56). Not copied: values of an
  earlier record used where a tag is absent (BCF-51, BCF-52), a value's per-sample state set by
  the first record where it has values (BCF-57; copied by `query`, not by `view` and `norm`), and AC/AF/MAF counted on the fly taken from an
  earlier record when the filter skips records, as in `view -v snps -i 'MAF>0.05'` (BCF-58; mmvt
  warns). `norm --old-rec-tag X` with an expression naming X works where bcftools 1.25 crashes
  without `-a` (BCF-59, fixed on bcftools' develop branch). See docs/divergences.md.
- The filters work with everything else these commands do: norm's `-a`, `-c s`, `-N`, `-S lex`,
  `-m`, `-d`, regions and targets, in vcfnorm.c's order (a record that fails is not set from the
  reference, realigned, split, decomposed, joined or dropped as a duplicate, but is sorted and
  written in place; with `-m +` it goes out at once, before the records held to be joined, as in
  bcftools); `query` on several files, with `-r`/`-t` and with `-v`; records that use names
  missing from the header; and `--write-index`, which indexes only the records written. `query`
  reads a VCF record without its samples when neither the format nor the expressions read a
  FORMAT field, as htslib does there, so AC/AN/AF/MAC/MAF count no genotypes and mmvt stops where
  bcftools 1.25 crashes (BCF-54).
- libdeflater is asked for as "1.25", not "1.27", so mmvt builds beside crates that pin
  libdeflater 1.26 (mmbt does, for Windows builds); libdeflate links C, so cargo allows only one
  version. mmvt's own builds still use 1.27.1. mmft 0.10.0 (its library is unchanged).
- Every command reads records that use a contig, FILTER, INFO or FORMAT name missing from the
  header as htslib does, and writes what bcftools 1.25 writes: `norm` with `-m`, `-d`, `-D` and
  `--old-rec-tag`, and `view` with its filtering and subsetting options, no longer refuse them.
  `view` stops where bcftools stops when it subsets samples. A record `norm -m` splits or joins
  loses the INFO and FORMAT fields whose names are missing from the header, as in bcftools (BCF-60,
  new in notes/bcftools_repros.md; mmvt warns with a count). BCF output's header now has only the
  lines htslib assumed for names that the records written use, so it is bcftools' header when they
  use none. See docs/undeclared.md.
- `norm` stops at a NUL byte in the FORMAT column or the sample columns of a VCF line, as htslib
  does, also when it copies the line (VCF to VCF).
- An error opening a file names it once ("cannot open x.vcf: No such file or directory", not
  "cannot open x.vcf: cannot open x.vcf: ...").
- `mmvt query` reads regions and several files as `bcftools query` 1.25 does, byte for byte:
  `-r/-R` through the index and `-t/-T` streamed, with `--regions-overlap` and
  `--targets-overlap`; several indexed files read together through a port of htslib's synced
  reader (the records of one position paired as `bcf_sr_sort.c` pairs them), the first file's
  records printed; `-v LIST`; `-a TAGS`. New format fields `%VKX` (variantkey) and `%TBCSQ`
  (`bcftools csq` consequences per haplotype, `{0}`, `{1}`, `{*}`). See docs/query.md.
- `mmvt concat -a` joins overlapping indexed files as `bcftools concat -a` does, with `-d
  snps|indels|both|all|exact|none` and `-D`, and `-r/-R` with `--regions-overlap`; `-G` drops
  the samples, with or without `-a`. `--ligate` is not ported. See docs/concat.md.
- A record at POS 0 is now in every `-t`/`-T` target on its sequence in `mmvt view`, as htslib
  finds it (BCF-73).
- Six bcftools 1.25 bugs found on the way are in notes/bcftools_repros.md: BCF-70 (`query -v`
  ignores the overlap options; copied), BCF-71 (`concat --regions-overlap` defaults to 0, not
  the documented 1; copied), BCF-72 (`query --disable-automatic-newline` takes a value; not
  copied), BCF-73 (POS 0 in every target; copied), BCF-74 (`%TBCSQ` reads missing values as
  bits, and past its list; the first copied), BCF-75 (an assertion in `bcf_sr_sort.c` when
  targets drop one record of a pair; mmvt reports an error).
- Library: `mmvt::query_files` (several files) and `mmvt::query_list` (`-v`); `QueryOpts` gains
  `regions` and `targets`, and `ConcatOpts` gains `allow_overlaps`, `rm_dups`, `regions` and
  `drop_genotypes` (code that builds either struct field by field, without
  `..Default::default()`, needs the new fields).
- dev/region/synced_diff.sh compares `query` with regions, targets and several files, and
  `concat -a`, with bcftools on random overlapping files.
- `mmvt norm -a` (`--atomize`) splits MNPs and complex alleles into SNVs and indels as `bcftools
  norm` 1.25 does, byte for byte, with `--atom-overlaps '*'|.`: INFO and FORMAT fields of Number A,
  R and G cut to each atom, AD and QS summed where atoms of several ALTs are one record, GT carried
  with its phase, and the records sorted back into place. It combines with `-m`, `-d`, `-f` (records
  are realigned, then atomized), `--old-rec-tag`, `-w` and every `-c` mode, in bcftools' order.
  `-a`, `-c s`, `-N` and `-t`/`-T` read records that use names missing from the header too; atoms
  keep those fields, as bcftools atomizes through the header htslib adds the lines to (unlike `-m
  -`, BCF-60).
- `-c s` sets REF from the reference (an ALT equal to the reference's base swaps with REF, GT and
  AC follow), alone or with `w`, `x`, `c` and `C`, with bcftools' `REF/ALT total/modified/added`
  counts; ALTs equal to REF are dropped.
- `mmvt norm` takes regions (`-r`, `-R`, through the index; `--regions-overlap`) and targets (`-t`,
  `-T`, streamed; `--targets-overlap`) as `bcftools norm` does, and also `-N`/`--no-realign[=N]`
  (realign only records shorter than N), `-S lex` (sort by alleles at a position) and bcftools'
  hidden `--do-not-normalize`, `--verbosity` and `--progress`. bcftools norm options mmvt lacks
  (`-i`, `-e`, `-g`, `-W`, `--right-align`) are refused with an error rather than ignored.
- Three bcftools 1.25 bugs found on the way are in notes/bcftools_repros.md: BCF-65 (`-a` writes a
  Number=A or R String FORMAT value past its bytes: cut short, which mmvt copies, or an abort, where
  mmvt stops with an error), BCF-66 (`-a` adds missing values into AD and QS sums; copied) and
  BCF-67 (`-a` writes past its buffer for haploid Number=G fields; mmvt writes the values). See
  docs/norm_ops.md.
- A record error found by a worker thread is now reported after the records before it have gone
  through `-m +` and `-d`, so mmvt stops at the record bcftools stops at.
- `mmvt view`, `norm`, `sort` and `concat` write an index with their output: `-W`/`--write-index`
  (a CSI, `OUT.csi`) or `--write-index=tbi` (tabix, `OUT.tbi`, for BGZF VCF; BCF gets a CSI), and
  `-o 'OUT##idx##NAME'`, as bcftools 1.25 does, with the index bytes bcftools writes. It is built
  while the output is written, at any thread count. Stdout, output that is not BGZF and `concat
  --naive` are refused before anything is written (exit status 2); unsorted records stop with
  htslib's message. In the library, `WriterOpts::write_index` indexes what `Writer::create`
  writes, and `mmvt::index::IndexBuilder` builds a CSI or tabix index from positions and virtual
  offsets alone. With names missing from the header, where mmvt's BCF has the header lines htslib
  assumed (written again at the end) the index is bcftools' with its offsets moved by the header's
  growth; `concat -a` and `-G` index records by the end worked out before the samples went, as
  bcftools does. See docs/index.md.
- **Changed:** BGZF VCF output is cut into blocks as htslib cuts it (the header in blocks of its
  own, a line that would not fit in a block starting a new one) and compressed at htslib's level
  (`-O z` is libdeflate's 7, `-O z5` its 6, as for BCF). The decompressed output is unchanged; the
  compressed bytes are now bcftools', given the same libdeflate. `concat` keeps copying VCF lines
  into full blocks, as bcftools concat does, unless it indexes.
- A bcftools 1.25 bug found on the way is in notes/bcftools_repros.md: BCF-85 (`--write-index` on
  BGZF VCF lists a sequence that comes back after others twice, so `-r` misses its later records;
  copied, with a warning).
- `mmvt view` is faster, with the same output byte for byte. On 160 combinations of input (VCF,
  BGZF VCF, BCF), output (`-O v`, `z`, `b`, `u`) and filter (none, `-s`, `-G`, `-a`, `-v`, `-c`,
  `-r`) it took 0.20 to 1.60 times bcftools 1.25's wall time at one thread (median 0.55; medians
  of 3 runs on shared nodes); 0.2.0 was slower than bcftools in 58 of them (33 of the 40 with
  plain VCF output). Rerun 9 or 21 times, every combination that looked close was faster than
  bcftools except a `-r` query from BCF to `-O u` that takes 0.04 s (bcftools 0.03 s), which is
  start-up. `dev/bench/view.sh` (999,882 records, 100 samples, one thread): `-s` on BGZF VCF
  10.88 s to 7.01 s (bcftools 10.45) and `-c 1` 17.44 s to 8.45 s (bcftools 15.80) on one node,
  before a diploid GT was read in one step; 16.68 s to 8.35 s (bcftools 12.34) and 29.61 s to
  15.36 s (bcftools 19.80) after it, on a busier node. On 56 combinations of real 1000 Genomes and
  gnomAD files, single runs took 0.29 to 1.22 times bcftools' time (median 0.56), and the two
  above 1 were faster than bcftools when run again. docs/view.md has the tables.
- Unchanged records go to BCF output as the bytes they came in and `-G` writes the site fields as
  they are; VCF input reads a line's sample columns in one pass, a diploid GT such as `0|1` or
  `./.` in one step, and numbers with a faster `strtod`; VCF output writes diploid GT and one-value
  8-bit fields from tables; buffers are reused and the VCF writer allocates nothing per record. At
  8 threads `view` holds a little more memory than 0.2.0 (288 MB against 204 MB for `-c 1` on BCF).

## 0.2.0 (Microchloa)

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
- `mmvt query -f FORMAT` prints fields of each record as `bcftools query` (1.25) does, byte for
  byte, from VCF or BCF on `-j` threads: the fixed fields, INFO and FORMAT tags with `{N}`,
  `[...]` per sample with `%SAMPLE`, `%GT`, `%TGT`, `%IUPACGT` and `%PBINOM(TAG)`, `%LINE`,
  `%FORMAT`, `%INFO`, the `%_GT_TO_PROB3`-style fields, `-H`/`-HH`, `-l`, `-s`/`-S` (with `^`),
  `--force-samples`, `-u`, `-N` and `-o`. A GT keeps VCFv4.4's leading phase and an empty FORMAT
  String prints `.` (bcftools drops both); docs/query.md lists every difference. Library:
  `Query`, `QueryOpts`, `query_file`.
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
