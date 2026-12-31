# mmvt query

`mmvt query -f FORMAT FILE...` prints fields of each record in a format of your own, as
`bcftools query` does. Its output is what bcftools 1.25 prints, byte for byte, apart from the
cases listed under "Where mmvt differs". It reads VCF (plain, gzip, BGZF or zstd) and BCF, on
`-j` threads; the output does not depend on the number of threads.

```bash
mmvt query -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n' calls.vcf.gz
mmvt query -H -f '%CHROM:%POS %INFO/DP[ %SAMPLE=%AD{1}]\n' -s a,b calls.bcf
mmvt query -l calls.vcf.gz
mmvt query -r chr1:10000-20000 -f '%POS\t%REF\t%ALT\n' a.vcf.gz b.bcf
```

## Options

`-f/--format`, `-H/--print-header` (`-HH` without the `[N]` numbers), `-l/--list-samples`,
`-s/--samples` and `-S/--samples-file` (a leading `^` prints all but these; `-` is every
sample), `--force-samples`, `-u/--allow-undef-tags`, `-N/--disable-automatic-newline`,
`-o/--output` (`--output-file` too), `-j/--threads`, and for regions and several files `-r/--regions`,
`-R/--regions-file`, `--regions-overlap`, `-t/--targets`, `-T/--targets-file`, `--targets-overlap`
and `-v/--vcf-list` (below). They mean what they mean in bcftools query. As in bcftools, `-r`
and `-R` keep one value, the last given, read as a file once `-R` is given (`-t` and `-T` the
same); `-a/--annots TAGS` builds the format `%CHROM\t%POS\t%MASK\t%REF\t%ALT\t%TAG1\t...\n`
(the last of `-f` and `-a` wins); `-c/--collapse` is refused, as bcftools refuses it; and
`--verbosity` is accepted and does nothing. Sample lists are read as bcftools reads them: names split at commas, or one a line from a
file (plain or gzip), the name ending at the first unescaped space.

## The format

The format language is convert.c's (bcftools 1.25):

- fixed fields: `%CHROM %POS %POS0 %END %END0 %ID %REF %ALT %ALT{N} %FIRST_ALT %QUAL %FILTER
  %TYPE %IS_TS %MASK %LINE %_CHROM_POS_ID %RSX %VKX`;
- INFO tags as `%TAG` or `%INFO/TAG`, with `{N}` for one value; Flags print 1 or 0; `%INFO`
  prints the whole column;
- `%FORMAT` prints FORMAT and the printed samples' columns;
- in `[...]`, once per sample: `%SAMPLE`, FORMAT tags (with `{N}`), `%GT`, `%TGT`, `%IUPACGT`,
  `%PBINOM(TAG)`, `%TBCSQ` (`bcftools csq`'s consequences of each haplotype, tab-separated;
  `%TBCSQ{0}` the first haplotype's, `{1}` the second's, `{*}` both together);
- `%_GT_TO_PROB3`, `%_PL_TO_PROB3`, `%_GP_TO_PROB3`, `%_GT_TO_HAP` and `%_GT_TO_HAP2`;
- `\n`, `\t` and the other backslash escapes; a newline is added to a format without one
  unless `-N`.

Filters and expressions (docs/expressions.md):

- `-i EXPR`, `-e EXPR`: print the records that pass (or fail) the expression, and when it reads
  FORMAT fields, only the samples that pass (or fail) in `[...]`;
- `-F STR` (`--print-filtered`): print the samples that don't pass too, with STR for each field;
- `%N_PASS(EXPR)`: the number of samples that pass;
- the functions: `%SUM(TAG)`, `%MAX`, `%MIN`, `%AVG`, `%MEDIAN`, `%STDEV`, `%COUNT`, `%ABS`,
  `%PHRED`, `%strlen`, `%BINOM` and the rest, per record outside `[...]` and per sample inside
  (`%sSUM(FMT/AD)`, `%SMPL_MAX(FMT/AD)`).

## Regions, targets and several files

- **`-r LIST` / `-R FILE`** read only the regions, through the file's index (a `.tbi` or `.csi`
  beside BGZF VCF, a `.csi` beside BCF; plain VCF and stdin can't be read this way, as in
  bcftools). Records come in bcftools' order (the sequences as the list first names them), each
  record once. `--regions-overlap` decides which records a region takes: `0`/`pos` (POS in the region), `1`/
  `record` (any base of REF, or up to INFO/END; the default), `2`/`variant` (the bases that
  differ). The region syntax and the files are those of `mmvt view -r/-R` (docs/regions.md).
- **`-t LIST` / `-T FILE`** read the whole file and keep the records in the targets (`^` before
  them: the records outside them), by `--targets-overlap` (`0`, POS, is the default). No index
  is needed.
- **Several files** are read together as htslib's synced reader reads them: each needs an index;
  the sequences come in the order the files' indexes list them (each file's in turn); at one
  position the records of all files are paired up (bcf_sr_sort.c), and the rows come out in
  htslib's order. bcftools prints the first file's record of each row that has one, and so does
  mmvt; the other files decide only that order. `-s` names samples of the first file, which
  every file must have.
- **`-v LIST`** reads a list of files (one a line); each is read in turn as the first file,
  with any files given on the command line beside it, and printed as above. The header line
  (`-H`) comes once; every file must have the first one's samples ("different samples").

How much of a record htslib parses (just the fixed columns, up to FILTER or INFO, or all) follows
the format, and decides the length of a record whose INFO/END or FORMAT/LEN is not read: mmvt
uses the same length for `-r` and `-t`, so `%POS` and `%POS %END` can pick different records with
`--regions-overlap 1`.

The library has the same: `mmvt::query_file(input, output, &QueryOpts)` for a whole file
(`QueryOpts::regions` and `targets` for `-r`/`-R` and `-t`/`-T`), `mmvt::query_files` for several,
`mmvt::query_list` for `-v`, or
`Query::new(header, &opts)` and `Query::write(&record, &mut state, &mut out)` record by record
(one `QueryState` per thread, from `Query::state`).

## What is copied from bcftools 1.25

Some of bcftools' behaviour is easy to miss. mmvt copies it:

- htslib reads only the samples `-s` keeps from a VCF line, and reads FORMAT only when the format
  prints a FORMAT field (`[%TAG]`, `%GT` and the like, `%FORMAT`, `%LINE`, `%_GT_TO_HAP`). So
  without such a field a line short of sample columns prints, and `%END` of a gVCF record
  ignores FORMAT/LEN (`5 5` where `%END [%GT]` gives `5 24`).
- `%LINE` is the record as `bcftools view` writes it with the kept samples, a left-out GT as
  `-65` included (BCF-04 in notes/bcftools_repros.md), and htslib's sizing of GT by the kept
  samples.
- `%_GT_TO_HAP2` at a site where every GT is haploid reads each sample's second allele from the
  next sample's GT, and the last sample's from the next byte of the record (BCF-23): for GTs
  `0`, `1`, `0` and GT followed by DP it prints `0 1 1 0 0 7`.
- `%_PL_TO_PROB3` of a missing PL divides infinity by infinity. bcftools on x86 prints `-nan`
  and on ARM `nan` (the sign of a new NaN is the CPU's); mmvt prints `-nan` on every CPU.
- `%TGT`, `%IUPACGT`, `%PBINOM` and `%_GT_TO_HAP` take the GT's ploidy and integer type from the
  record as htslib stores it (from BCF, the record's own; from VCF, the kept samples').
- `%MASK` prints nothing; `%RSX` drops the ID's first two characters, whatever they are, and
  reads the number after them as strtoul does (`rs99` is `00000063`); `-s ^LIST`
  leaving out every sample makes `%FORMAT` print only FORMAT's keys (from BCF) or a tab and `.`
  (from VCF); a VCF line without sample columns prints `.` for FORMAT fields.
- `-H` numbers fields as convert.c does, and leaves sample names out after a newline in
  `[...]`.
- **`%TBCSQ`** reads FORMAT/BCSQ as convert.c does: each value's set bits in pairs, the even bit
  for the first haplotype and the odd for the second, the `k`-th value's bits numbering
  consequences from `15k`. A missing value counts as its bits (`.` is 0x80 as int8: bit 7, the
  fourth consequence of the second haplotype, BCF-74), and so does the vector-end padding of a
  sample with fewer values. A sample whose `%TBCSQ` prints nothing prints nothing at all in
  `[...]`, the fields before it on its turn included (convert.c's trim for `%TBCSQ`).
- **BCF-70:** with `-v`, `--regions-overlap` and `--targets-overlap` are ignored: the defaults
  (`1` and `0`) apply.
- **BCF-73:** a record at POS 0 is in every `-t` target on its sequence (and out of every `^`
  target); `mmvt view -t` the same.

## Where mmvt differs

- **BCF-04:** a GT a sample leaves out (the column stops before it) prints `.` in `%GT`, `%TGT`,
  `%IUPACGT` and `%FORMAT`. bcftools prints `-65` from VCF when a kept sample has a GT, and with
  `-s` can leave the sample out of `%TGT`; from BCF it prints `.`. `%LINE` keeps the `-65`.
- **BCF-06:** an empty FORMAT String prints `.`. bcftools leaves the whole sample out of the
  `[...]` block.
- **BCF-07:** `%GT`, `%TGT`, `%IUPACGT` (when it is not an IUPAC code) and the GT in `%FORMAT` keep
  VCFv4.4's leading phase (`|0/1`, `|A/C`), as `bcftools view` writes it. bcftools query drops it.
- **BCF-20:** `-H` with `%LINE` prints the records without a header line. bcftools fails ("cannot
  write to standard output") and prints nothing.
- **BCF-21:** with `-s` keeping no sample, the samples stay out. bcftools brings them back in
  `%LINE` and `%FORMAT` after a record that makes htslib add a header line for an undefined tag.
- **BCF-22:** `%_GT_TO_PROB3`, `%_PL_TO_PROB3` and `%_GP_TO_PROB3` print from VCF as from BCF.
  bcftools fails on VCF ("Error parsing GT tag") unless the format also prints a FORMAT field.
- **Undefined behaviour in bcftools:** `%_GT_TO_HAP2` at a haploid site where GT is the last
  FORMAT field reads past the record in bcftools; mmvt reads a vector end there (`0 0`). With no
  sample kept, `%_GT_TO_HAP` or `%_GT_TO_HAP2` with nothing printed before it on the line makes
  bcftools write before its buffer; mmvt prints the rest of the line.
- **`%RSX` of an ID shorter than two characters** (`.`): bcftools reads past the ID's end
  (undefined behaviour: `00000000` or `00000001` in our runs); mmvt prints `00000000`.
- **Invalid VCF:** a sample column left empty (`\t\t`), kept by `-s` as the last kept sample, is
  read as `.` in `%LINE`, where bcftools writes its String fields as a NUL byte (BCF-05).
- **BCF records read as text:** mmvt reads a few BCF records through the VCF text bcftools writes
  for them (docs/reader.md). For those, `%PBINOM` and `%_GT_TO_HAP(2)` take the GT's ploidy from
  its values, so they can differ from bcftools when the record stores more values per sample
  than any sample uses.
- **BCF-72:** `--disable-automatic-newline` takes no value, as the usage says (`-N`). bcftools'
  long option takes one, so `--disable-automatic-newline -f FMT` reads `-f` as its value.
- **BCF-74:** `%TBCSQ` with a bit past the INFO/BCSQ list (a missing value and fewer than four
  consequences, say): bcftools reads past its list (undefined behaviour: in our runs nothing,
  or bytes of freed memory); mmvt takes it as an empty consequence (`.` when nothing else).
- **BCF-75:** several files with `-t`/`-T`, where targets take one record of a pair at a position
  and leave its partner (by length: `--targets-overlap 1` or `2`): bcftools fails an assertion in
  bcf_sr_sort.c ("j<=reader->nbuffer"); mmvt stops with an error that says so.
- **Errors:** messages differ, and the exit status is 1, not 255. mmvt checks only what it prints,
  so it can print records bcftools refuses, and it stops at the first bad record where bcftools,
  which reads ahead, may stop a record earlier.

## How it was checked

Differential tests against bcftools 1.25 (dev/query/fuzz_diff.sh, as LSF arrays): random VCFs
from examples/reader_gen.rs (200 records, 0 to 4 samples) and 20 random formats and options from
examples/query_gen.rs for each, run through `bcftools query` and through `mmvt query` on one
thread and on three, on VCF (with undefined tags, so htslib adds its header lines) and on BCF
written by `bcftools view -Ob` and `-Ou`. A case passes when the outputs are the same, or when
bcftools fails and its output is a prefix of mmvt's (bcftools reads ahead and stops at an error
mmvt may not check). On the final code, 160,624 BCF cases and 80,948 VCF cases: 133,339 and
55,915 identical, 25,130 and 24,098 where both fail, 2,154 and 935 where bcftools fails and mmvt
prints more, 1 BCF case of the `%_GT_TO_HAP` undefined behaviour above, and 0 that differ. A run
before the last BCF change, whose VCF path is the same, compared 161,887 VCF cases with 0
differences. After the regions and several-files changes (job 908272, at b716c88): 1,200 VCF
and 1,194 BCF files, 24,280 and 24,141 cases, 0 that differ. The generator writes neither
left-out GTs nor empty FORMAT Strings (BCF-04,
BCF-06); tests/query.rs covers those and the other cases above, with outputs taken from
bcftools.

Regions, targets and several files (dev/region/synced_diff.sh, as LSF arrays): a random VCF from
examples/region_gen.rs cut into 2 to 4 overlapping parts by dev/region/overlap_parts.py (alleles
changed, records repeated, blocks in other orders, extra INFO lines; BGZF VCF with `.tbi` and BCF
with `.csi`), then random `-r`/`-R` with `--regions-overlap`, `-t`/`-T` (with `^`) with
`--targets-overlap`, several files and `-v`, under random formats, through bcftools and through
mmvt on one thread and on four with small chunks (and concat `-a`, below in docs/concat.md). A
check passes when the outputs are the same, or when both fail; the two mmvt runs must agree. On the
final code (jobs 907878 and 907880, at b716c88): 532 seeds (500 of 800 records, and 32 of 400 on
a build with overflow checks), 20,748 checks, 445 where bcftools fails (and mmvt too), 0 that
differ. tests/synced.rs has the cases found by hand and BCF-70 to BCF-75, with outputs from
bcftools 1.25.

Robustness: dev/query/robust.sh puts 300,000 random and garbled formats through the library
(built with overflow checks) on one and three threads: 0 panics, 0 differences between thread
counts. dev/golden/run.sh and bcf.sh (norm and view) still give 0 differences.

## Performance

On the inputs of dev/bench/reader.sh (10M records with 2 samples, 1M with 100; GT, DP and GQ
per sample), in one LSF job on an 8-core node (dev/bench/query.sh, at 92db087 with the faster BCF
reader; all outputs identical to bcftools'), wall seconds, medians of 3:

| input | format | bcftools 1.25 | mmvt -j 1 | mmvt -j 8 |
|---|---|---:|---:|---:|
| 2 samples, BGZF | common | 14.33 | 4.05 | 1.21 |
| 2 samples, BGZF | every | 16.10 | 8.82 | 2.17 |
| 2 samples, BCF | common | 5.24 | 3.73 | 1.18 |
| 2 samples, BCF | every | 8.67 | 7.84 | 1.96 |
| 100 samples, BGZF | common | 11.85 | 6.30 | 1.52 |
| 100 samples, BGZF | every | 20.30 | 11.47 | 2.64 |
| 100 samples, BCF | common | 4.40 | 8.23 | 1.08 |
| 100 samples, BCF | every | 9.40 | 6.68 | 1.83 |

`common` is `%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n`; `every` adds `%ID`, `%QUAL`, `%FILTER`,
`%INFO/DP`, `%INFO/AF` and `%DP`, `%GQ` per sample. dev/bench/results/2026-12-30-query-merged.tsv
has CPU times and every run. The 100-sample BCF `common` row on one thread is noise: its runs took
3.50, 8.23 and 13.01 s while the node was busy (CPU 4.5 to 8.5 s, against bcftools' 4.3 s); the
other rows vary by a few percent. On one thread mmvt is 1.8 to 3.5 times faster than bcftools on
BGZF VCF, and on BCF 1.1 to 1.4 times faster (as fast by CPU time on 100 samples, `common`). On 8
threads it is 4 to 12 times faster. Peak memory is 11 to 16 MB on one thread and 83 to 112 MB on 8
(bcftools: 4 MB).

Before the faster BCF reader (job 866456 at 7a00b12, 2026-12-30-query.tsv), mmvt -j 1 on BCF ran
at 0.6 to 1.05 times bcftools' speed by CPU time.

Regions and several files (dev/bench/synced.sh, LSF job 907874 on node-11-2-1, 8 cores, mmvt at
b716c88): two files from `examples/bench_vcf` (4,997,773 and 4,999,046 records, 2 samples) as
BGZF VCF with `.tbi` and BCF with `.csi`, format `%CHROM\t%POS\t%REF\t%ALT\t%INFO/DP[\t%GT]\n`,
every output identical to bcftools'. Wall seconds, medians of 3:

| run | input | bcftools 1.25 | mmvt -j 1 | mmvt -j 8 |
|---|---|---:|---:|---:|
| `-r`, 1,000 regions of 1 to 50 kb (227,447 lines) | BGZF | 0.48 | 0.30 | 0.14 |
| `-r`, 1,000 regions of 1 to 50 kb | BCF | 0.32 | 0.28 | 0.12 |
| two files (4,997,773 lines) | BGZF | 14.03 | 7.05 | 4.44 |
| two files | BCF | 5.85 | 6.10 | 3.30 |

On two BCF files mmvt on one thread is 4% slower than bcftools (CPU 5.79 s against 5.41 s). The
pairing of records across files runs on one thread whatever `-j`, so 8 threads gain less there
than on one file. Peak memory: bcftools 7 to 14 MB, mmvt 16 to 30 MB on one thread and 48 to 176
MB on 8. dev/bench/results/2026-12-30-synced.tsv has CPU times and every run.
