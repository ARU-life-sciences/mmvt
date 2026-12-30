# mmvt sort

`mmvt sort [-m MEM] [-T DIR] [-o OUT] [-O v|z|b|u] [-j N] [FILE]` sorts VCF or BCF by contig and
position, as `bcftools sort` 1.25 (vcfsort.c) does. With `--no-provenance` the output is what
bcftools writes, byte for byte: VCF as it is, BCF after decompression. The order is the same for
every record, ties included, at every `-m`, and the same for any number of threads.

## The order

Contigs come in the header's order, then positions. Records at one position are ordered in one of
two ways, as in bcftools:

- **Within a block** (the records that fit in `-m`), by REF and the ALTs joined by tabs, compared
  as bytes (`A` before `B` before `a`), and in input order where those are equal.
- **Between blocks** (when the input doesn't fit and blocks are merged), allele by allele ignoring
  case, fewer alleles first, and the earlier block first where those are equal.

So the order of ties depends on `-m`, as it does in bcftools. Five records at chr1:5 (REF, ALT):

| input | `-m 768M` (one block) | `-m 0` (one record a block) |
|---|---|---|
| a G | A G | A [chr1:5[G |
| B G | A T | a G |
| A G | A [chr1:5[G | A G |
| A [chr1:5[G | B G | A T |
| A T | a G | B G |

## Memory and temporary files

- **`-m`** is read as bcftools reads it: a number, then `k`, `m` or `g` (any case) for thousands,
  millions or billions of bytes; any other suffix is ignored (`10kb` is 10 bytes). Default 768M.
  bcftools keeps 90% of it. A record ends a block when bcftools' estimate of its size would take the
  block past that, so blocks end at the same records as in bcftools.
- **Blocks** that don't fit go to temporary files, and are merged at the end. When 32 files are
  waiting at one level, they are merged into one, as bcftools does, so the order of ties stays
  bcftools'. The last block stays in memory: input that fits in `-m` uses no temporary files.
- **`-T DIR`**: a directory that exists gets a new `DIR/mmvt-sort.XXXXXX` inside it; anything else
  is a prefix, `DIRXXXXXX`, as in bcftools. The default is `$TMPDIR/mmvt-sort.XXXXXX` (an empty
  `TMPDIR` counts as unset), else `/tmp`. The directory is removed at the end, also after an error.
  Temporary files hold whole records in frames compressed with deflate level 1.
- **Memory use** is the blocks, up to two with more than one thread (one filling while the other is
  sorted and written out), so up to about twice `-m`, and the buffers of reading, formatting and
  compressing on several threads: in the benchmark below, 60 MB at `-m 20M` on one thread and 296 MB
  on eight (bcftools 27 MB). Nothing is allocated up front.

## Input and output

- Input is VCF (plain, gzip, BGZF or zstd) or BCF, from a file or stdin. A record that bcftools
  sort refuses (a contig, FILTER, INFO or FORMAT name missing from the header) is an error, after
  which the temporary directory is removed and no output is written. bcftools exits 255 with
  "Error encountered while parsing the input at chr:pos"; mmvt exits 1 naming the record and the
  name.
- Output follows `-O` and the `-o` name as everywhere in mmvt (docs/bcf.md). It is opened only once
  all the input is read, as in bcftools, so `-o` can name the input.
- bcftools sort writes no version line; mmvt adds its `##mm=` provenance line to files (not to
  stdout) unless given `--no-provenance`.
- BGZF VCF matches bcftools after decompression. htslib puts the header in BGZF blocks of its own
  and keeps lines whole within blocks, so the compressed bytes differ (as for every mmvt command).
  BCF from `-O b` matches bcftools in its compressed bytes too, except where the libdeflate
  versions differ (10 of 7,200 outputs in the sweeps below).

## Threads

`-j` threads read (decompress and parse), sort each block (in pieces, merged), write temporary
files, merge, format VCF and compress. The output is the same for every `-j`.

## Performance

10,014,197 records (`examples/bench_vcf`, two samples) in random order, in one 8-core job
(node-14-09, `dev/bench/sort.sh`, LSF job 860523): medians of 3 runs, wall seconds, with peak RSS.
Every output was bcftools' after decompression. Results: `dev/bench/results/2026-12-29-sort-*`.

| input and output, `-m` | bcftools | bcftools `--threads 8` | mmvt `-j 1` | mmvt `-j 8` |
|---|---|---|---|---|
| BGZF VCF, 4G (in memory) | 44.5 s, 866 MB | 28.8 s | 24.1 s, 1,012 MB | 6.2 s, 1,176 MB |
| BGZF VCF, 100M (some 10 blocks) | 43.1 s, 108 MB | 27.5 s | 25.0 s, 139 MB | 8.1 s, 434 MB |
| BGZF VCF, 20M (partial merges) | 48.7 s, 27 MB | 34.2 s | 31.6 s, 60 MB | 12.4 s, 296 MB |
| BCF, 4G | 34.7 s, 866 MB | | 17.3 s, 1,016 MB | 4.6 s, 1,170 MB |
| BCF, 100M | 32.6 s, 108 MB | | 20.4 s, 145 MB | 6.8 s, 487 MB |

On one thread mmvt takes 50 to 65% of bcftools' time. In a profile of the BGZF VCF run (1M
records, `-m 4G`), about a third of mmvt's CPU time was BGZF compression at htslib's default level,
which both must do.

## Tests

- `tests/sort.rs`: the tie orders above (from bcftools 1.25), blocks through temporary files and
  merged (3,000 records at `-m` 768M, 20k and 1k, 1 to 4 threads), BCF in and out, stdin, `-T` as a
  prefix, `-m` values, and refused records leaving no temporary files.
- `dev/golden/sort.sh`: seeded generated VCF (plain, broken, rich, VCFv4.4) shuffled with
  duplicates whose REF and ALT differ only in case, sorted at `-m` 768M, a third and a 45th of the
  input size, 5k and 0, VCF and BCF in and out, 1 to 3 threads; header-only input, refused records
  and BCF cut short. Seeds 1 to 160 (LSF job 858935): 48,960 checks, 0 differ; seeds 161 to 240
  on the final build (job 866252): 24,480 checks, 0 differ.
- `dev/golden/fuzz_sort_concat.py`: damaged BGZF VCF and BCF through sort and concat (job 866249:
  25,600 inputs, 153,600 runs, no panics, hangs or temporary directories left).
- `dev/bench/sort.sh`: the timings above.
