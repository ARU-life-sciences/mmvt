# mmvt concat

`mmvt concat [-f LIST] [-n | --naive-force | -a [-d MODE | -D] [-r/-R ...]] [-G] [-o OUT]
[-O v|z|b|u] [-j N] FILE...` joins VCF or BCF files one after another, as `bcftools concat` 1.25
(vcfconcat.c) does: without `-a`, files that each hold their own stretch of the genome (one per
chromosome or region), given in order, with the same samples; with `-a`, files that overlap
(below). With `--no-provenance` the output is what bcftools writes, byte for byte: VCF as it
is, BCF after decompression. `-f LIST` reads the file names from LIST, one a line (empty lines
passed over, as htslib's `hts_readlines`). The files are read twice (headers first), so stdin
can't be one.

## Headers and samples

The output header is htslib's `bcf_hdr_merge` of the files' headers: the first file's header, then
each later file's lines that it lacks. Contig, FILTER, INFO and FORMAT lines count by ID, other
structured lines by key and ID, and other `##key=value` lines by key, so a later `##source` is
left out when the first file has one (two in a later file are both kept when the first has
none). `##fileformat` becomes the highest version among the files.
A tag defined with another Number or Type in a later file keeps its first definition, with
htslib's warning ("Trying to combine "DP" tag definitions of different types").

Every file must have the first file's samples, the same number with the same names in the same
order; anything else is an error (`bcftools merge` joins files of other samples).

## Records

- **Order.** Each contig must come in one block: a contig that comes back after another is an
  error, as in bcftools. bcftools 1.25 means to refuse positions that go down within a block but
  never does (it doesn't keep the last position, BCF-42), so such records are written as they are;
  mmvt writes them too, and warns with their number and the first of them. `mmvt sort` puts them
  in order. A negative position is refused on the VCF to VCF path, as in bcftools.
- **VCF to VCF** (VCF files, VCF or BGZF VCF out), record lines are copied as they are. Only CHROM
  and POS are read: CHROM must be in the merged header, and POS is read as C's `strtol` reads it,
  so `+8`, ` 7x` and `2O` pass (as 8, 7 and 2). A `\r` before a newline is dropped, and an empty
  line is an error (the contig "" is not in the header), as in bcftools. Names missing from the
  header pass through.
- **Otherwise** (a BCF file, or BCF out), each record is read with its own file's header and its
  contig, FILTER, INFO and FORMAT numbers changed to the merged header's, as htslib's
  `bcf_translate` changes them: FILTER is encoded again in the smallest integer type, and an INFO
  or FORMAT key is rewritten in place, or encoded again when its width changes. A contig, FILTER,
  INFO or FORMAT name missing from the file's header is an error, as in bcftools ("Unchecked
  error"). Empty lines are passed over, as everywhere in mmvt (docs/reader.md).

## Overlapping files: -a

With `-a` (`--allow-overlaps`) the files are read together, as htslib's synced reader reads them,
and their records written position by position. Each file needs an index (`.tbi` or `.csi`
beside BGZF VCF, `.csi` beside BCF). The sequences come in the order the files' indexes list them
(the first file's, then any others'); at one position the files' records are paired up as
bcf_sr_sort.c pairs them, and each row is written in file order, so records shared by two files
come together. The records are read and written again with the merged header's numbers (VCF
lines are formatted as htslib formats them, not copied).

- **`-d MODE` / `--rm-dups`** writes only the first file's record of each row: with `snps`, SNPs
  (and MNPs) at a position pair up whatever their alleles; `indels`, indels; `both`, either;
  `all` (or `any`), any records; `exact` (and `-D`, `--remove-duplicates`), records with the same
  REF and ALT. `none` is not "keep all": as in bcftools it pairs as `exact` does. A record two
  files share in different forms (other ALTs, say) can still pair: the rules are htslib's.
- **`-r LIST` / `-R FILE`** read only those regions, through the indexes, with
  `--regions-overlap` (`0`/`pos`, `1`/`record`, `2`/`variant`). bcftools 1.25's default is `0`,
  though its usage says `1` (BCF-71); mmvt's is `0` too.
- `-d`, `-D`, `-r` and `-R` need `-a`, and `-n` refuses `-a`, as in bcftools (exit 2).

## Sites only: -G

`-G` (`--drop-genotypes`) leaves out the samples: the header loses its FORMAT lines and sample
columns, and records lose FORMAT and the samples, with or without `-a`. VCF to VCF the lines are
cut after INFO and copied.

## Output

Output follows `-O` and the `-o` name as everywhere in mmvt (docs/bcf.md), with one exception
that is a bcftools bug: VCF files written to a `.bcf` name without `-O b` or `-O u` come out as
BCF (the BCF `-O b` writes), where bcftools writes VCF lines after a BCF header, which nothing can
read (BCF-40). mmvt adds its `##mm=` provenance line to files (not to stdout) where bcftools adds
`##bcftools_concatVersion` and `##bcftools_concatCommand`: `--no-provenance` leaves it out, as
`--no-version` leaves out bcftools' lines (mmvt accepts `--no-version`, which changes nothing, as
in its other commands).

## Naive

`-n` (`--naive`) joins BGZF files, all VCF or all BCF, without decompressing them: the first file's
header, then every file's BGZF blocks as they are, but for the block holding the end of each
file's header, whose records are compressed again (at htslib's default level). End-of-file blocks
are dropped, and one is written at the end. Before that, every contig, FILTER, INFO and FORMAT line
of each header must be in every other header with the same number (htslib's IDX), as bcftools
checks; `--naive-force` skips the check, and a file that numbers a tag otherwise then gives a file
that reads wrongly, as with bcftools. Plain or gzip (not BGZF) input, a mix of VCF and BCF, and a
`-O` that isn't the inputs' type (`z` for VCF, `b` for BCF) are errors. No provenance line is
added: the first header is copied as it is.

The decompressed output is bcftools'. The compressed bytes are too, but for the blocks compressed
again, where the libdeflate versions differ in a few (bcftools 1.25 on the farm uses the system's
libdeflate, mmvt the one built in).

## Where mmvt differs

- **BCF-40**, above: VCF files to a `.bcf` name give BCF.
- **BCF-41**: where bcftools reads records (BCF out, or BCF in), a record it can't read ends that
  file in silence, and bcftools exits 0 having dropped the rest of it (a POS of `2O`, a GT of
  `-65`, a BCF whose last BGZF block is damaged). mmvt refuses such a record, naming the file and
  the record. bcftools sort writes GT values of `-65` that it can't read back (BCF-04), so such
  files are common.
- **Messages and exit status.** mmvt's errors name the file and record, and exit 1 (bcftools
  255). bcftools' progress lines ("Concatenating F 0.01 seconds") are not written.
- **Messages with -a.** bcftools' "Checking the headers and starting positions of N files" is not
  written. A file without an index is an error in both, with other words.
- **Not supported**: `--ligate` (`-l`, `-c/--compact-PS`, `-q/--min-PQ`, `--ligate-force`,
  `--ligate-warn`), `-W`, `--threads` (`-j` instead).

## Threads

`-j` threads decompress, read and change records, format VCF and compress, in chunks with the
results in order; the output is the same for every `-j`. Naive mode copies on one thread.

## Performance

10,014,197 records (`examples/bench_vcf`, two samples) cut into 8 parts in order, each with the
whole header, in one 8-core job (node-14-09, `dev/bench/concat.sh`, LSF job 860523): medians of 3
runs, wall seconds. Every output was bcftools' after decompression. Results:
`dev/bench/results/2026-12-29-concat-*`.

| input and output | bcftools | bcftools `--threads 8` | mmvt `-j 1` | mmvt `-j 8` |
|---|---|---|---|---|
| BGZF VCF to BGZF VCF (lines copied) | 21.4 s | 4.1 s | 10.8 s | 2.9 s |
| BCF to BCF | 22.3 s | 4.3 s | 12.5 s | 3.5 s |
| BCF to BGZF VCF (records formatted) | 25.2 s | 8.5 s | 10.5 s | 4.0 s |
| `-n`, BGZF VCF | 0.59 s | | 0.58 s | |
| `-n`, BCF | 0.59 s | | 0.64 s | |

Peak RSS: bcftools 5 MB (15 MB with `--threads 8`), mmvt 32 to 37 MB on one thread and 229 to 268
MB on eight.

`-a` on two overlapping files from `examples/bench_vcf` (4,997,773 and 4,999,046 records, 2
samples; BGZF VCF with `.tbi`, BCF with `.csi`) to the same type, in one 8-core job (node-11-2-1,
`dev/bench/synced.sh`, LSF job 907874, mmvt at b716c88): medians of 3 runs, wall seconds. Every
output was bcftools' after decompression. Results: `dev/bench/results/2026-12-30-synced.tsv`.

| input and output | bcftools | bcftools `--threads 8` | mmvt `-j 1` | mmvt `-j 8` |
|---|---|---|---|---|
| `-a`, BGZF VCF | 34.0 s | 18.1 s | 17.2 s | 7.2 s |
| `-a -D`, BGZF VCF | 34.4 s | 19.6 s | 17.4 s | 7.4 s |
| `-a`, BCF | 23.1 s | 5.8 s | 13.7 s | 5.2 s |
| `-a -D`, BCF | 22.8 s | 5.8 s | 12.2 s | 4.9 s |

Peak RSS: bcftools 12 to 16 MB (24 to 26 MB with `--threads 8`), mmvt 43 to 46 MB on one thread
and 216 to 229 MB on eight. mmvt's CPU time on one thread (19.4 to 28.3 s) is above its wall
time, so some of its work runs beside the main thread even then.

## Tests

- `tests/concat.rs`: merged headers and joined records from bcftools 1.25 (VCF, BCF and mixed, 1
  and 3 threads), the checks bcftools makes, naive mode and its checks, and BCF-40, BCF-41 and
  BCF-42.
- `dev/golden/concat.sh`: seeded generated VCF (plain, broken, rich), sorted by bcftools and cut
  into 2 to 6 parts with the same header, with headers of their own (contigs and tags in other
  orders, extra lines, other versions, a tag defined two ways), two parts swapped, or another
  sample; VCF, BCF and mixed parts to VCF and BCF, `-f`, `-n` and `--naive-force`; and 209
  hand-made checks at the edges. Seeds 1 to 192 and the hand-made cases, on the final build (LSF
  job 866250): 57,206 checks, 0 differ.
- `dev/golden/fuzz_sort_concat.py`: damaged BGZF VCF and BCF through sort and concat, plain and
  `-n` (job 866249: 25,600 inputs, 153,600 runs, no panics or hangs). Its first run found `-n`
  allocating the size a damaged block's footer claimed; blocks are now checked as htslib checks
  them (at most 64 KiB, CRC32).
- `tests/synced.rs`: `-a` with `-d`/`-D`, `-r` and `-G` on two overlapping files (BGZF VCF and
  BCF), outputs from bcftools 1.25; BCF-71.
- `dev/region/synced_diff.sh`: `-a` with random `-d`/`-D`, `-r`, `--regions-overlap` and `-G` on 2
  to 4 overlapping parts of a random VCF (BGZF VCF and BCF, mixed), to a random output type, on
  one thread or four, against bcftools (with `query` on several files; docs/query.md).
  On the final code (jobs 907878 and 907880): 532 seeds, 20,748 checks of query and concat
  together, 0 differ.
- `dev/bench/concat.sh` and `dev/bench/synced.sh`: the timings above.
