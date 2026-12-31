# norm -m, -d, -a, -c s, regions and the rest of norm

`mmvt norm` splits multiallelic records (`-m -`), joins records at one position (`-m +`), drops
duplicates (`-d`), atomizes complex alleles (`-a`) and sets REF from the reference (`-c s`) as
`bcftools norm` 1.25 does, with or without a reference (`-f`), in regions or targets, and writes the
same bytes (BCF compared after decompression). The library call is `mmvt::normalise_ops` with a
`NormOps`; `mmvt::normalise_file` is the plain `-f` run.

```sh
mmvt norm -m -any -f ref.fa calls.vcf.gz -o split.vcf.gz     # split, then realign
mmvt norm -m +any split.vcf.gz -o joined.vcf.gz              # join again
mmvt norm -d exact calls.bcf -o dedup.bcf                    # same REF and ALTs at a position
mmvt norm -m -any -f ref.fa --old-rec-tag OR calls.vcf       # record what each record was
mmvt norm -a -f ref.fa -m -any calls.vcf.gz -o atoms.vcf.gz  # SNVs and indels, one ALT each
mmvt norm -f ref.fa -c ws calls.vcf.gz -r chr2:1-5000000     # REF from the reference, in a region
```

## Options

| option | what it does |
|--------|--------------|
| `-m -[TYPE]` | split multiallelic records into one record per ALT; TYPE `snps`, `indels`, `both` (default) or `any` says which records are split |
| `-m +[TYPE]` | join records at one position into one multiallelic record: `snps` joins SNPs, `both` (default) SNPs with SNPs and MNPs with MNPs and indels with indels, `any` everything at the position |
| `-d TYPE` | drop a record at the position of a record already written: `snps` (both SNPs or MNPs), `indels`, `both`, `all` or `any` (any record at that position), `exact` or `none` (the same REF and ALTs, ALTs in any order) |
| `-D` | deprecated, `-d exact` |
| `--multi-overlaps 0\|.` | with `-m -`: a sample's other ALTs become REF (`0`, default) or missing (`.`) |
| `--keep-sum AD` | with `-m -`: AD's REF value is the sum of REF and the other ALTs |
| `--force` | with `-m -`: drop a Number=A, R or G field with the wrong number of values (with a warning) instead of stopping |
| `-s` | with `-m +`: a joined record is PASS only if all its records are |
| `--no-update AC,AN` | with `-m +`: keep AC and/or AN as they are rather than counting them again from GT |
| `--old-rec-tag TAG` | add INFO/TAG=`CHROM\|POS\|REF\|ALT` to each realigned record, with `\|N` for the Nth ALT of a split |
| `-a` | atomize: cut MNPs and complex alleles into SNVs and indels, one record per position and kind |
| `--atom-overlaps '*'\|.` | with `-a`: a sample's other atoms at the position are `*` (default) or missing (`.`) |
| `-c s` | with `-f`: set REF from the reference; with `w` (warn) or `x` (skip) for other mismatches, and `c`/`C` |
| `-N[NUM]`, `--no-realign[=NUM]` | don't realign; with NUM, realign only records whose REF is shorter than NUM |
| `-S pos\|lex` | records at one position in input order (default) or by their alleles |
| `-r`, `-R`, `--regions-overlap` | only records in these regions, read through the index (`.tbi` or `.csi`), as in docs/regions.md |
| `-t`, `-T`, `--targets-overlap` | only records in these targets (or not, with `^`), streamed |

Options given twice are read as bcftools reads them: the letters of `-c` add up, `-m` keeps the last
`-` or `+` with the last type given, and `-d` and `-D` keep the last given. As with getopt, `-N10`
is "realign below 10" but `-N 10` is `-N` and a file named 10. `-S` takes `pos` or `lex` in any
case (bcftools' usage says `chr_pos`, which it refuses). bcftools' `-v INT` is `--verbosity INT`
here, since `-v` is mmvt's `--verbose`; `--verbosity`, `--progress` and `--do-not-normalize` are
taken and do nothing.

## What each does

**Splitting.** Number=A fields keep the ALT's value, Number=R fields REF's and the ALT's, Number=G
fields the values of the genotypes made of REF and that ALT (two values for a haploid sample);
String fields are split at commas. GT is renumbered: the ALT becomes 1, the other ALTs 0 or `.`.
Other fields are copied. A field with the wrong number of values stops the run unless `--force` is
given. With `-f`, records are split first and then realigned, so a split record can move past the
records after it; it is put back in order within `-w` bases.

**Joining.** Records at one position, after realigning with `-f`, are joined as they leave
bcftools' sort buffer: alleles merged, Number=A, R and G fields put in the new allele order (missing
where a record has no value), GTs merged, AC and AN counted again from GT, IDs and FILTERs joined.
`-d` does nothing when `-m +` is given, as in bcftools.

**Duplicates.** A record is compared with the records already written at its position; the first
is kept.

**Atomizing.** Each ALT is cut against REF as bcftools' `abuf.c` cuts it: shared bases trimmed from
the end, then one SNV per base that differs and an indel anchored on the base before it (`C>GGG`
gives `C>G` and `C>CGG`). Only records whose alleles are all A, C, G, T or N (any case) are
atomized; an ALT equal to REF gives one atom of REF's first base. Atoms of several ALTs at one
position and of one kind are one record. A sample's GT keeps its phase and points at its atom, at
REF where its ALT has none there, or at `*` (`.` with `--atom-overlaps .`) where another of its
atoms overlaps. Number=A and R fields keep the values of the ALTs in the atom, Number=G those of the
genotypes made of them, and AD and QS (Number=R Integer) are summed where an atom comes from
several ALTs; other fields are copied. The records are sorted back by position, then (with `-S
lex`) by alleles. The order of work is bcftools': `-c` and REF fixes, realigning (`-f`), atomizing,
then splitting, joining and dropping duplicates.

**-c s.** REF is set from the reference wherever it differs. Where an ALT is the reference's base,
REF and that ALT swap: GT and INFO/AC follow, and ALTs equal to the new REF are dropped. The summary
adds bcftools' `REF/ALT total/modified/added` counts as `N REF checked (S swapped with an ALT, T set
from the reference)`. Mismatches `-c s` can't fix are what `w` or `x` say (the default stops, as
`-c e` does).

**Regions and targets.** `-r` and `-R` read only the index blocks of the regions (BGZF VCF with
`.tbi` or `.csi`, BCF with `.csi`) and pass each record once, at its first region; `-t` and `-T`
read the whole file and keep the records in or (with `^`) out of the targets. Records are chosen on
the input, before they are realigned or atomized.

**--old-rec-tag.** A record that already has the tag keeps it. A REF-only record trimmed to one base
is neither tagged nor counted as realigned, as in bcftools (samtools/bcftools#2391). A joined record
keeps the first record's tag.

**The summary line** counts records read, realigned, split, joined and dropped as duplicates, as
bcftools' `Lines total/split/joined/realigned/.../dup_removed` line does.

**BCF.** Output is the same at every thread count. Records split from BCF input carry GT phase bits
as htslib sets them on reading BCF older than VCFv4.4, and records split from VCF input do not, so
BCF written from the two can differ, as bcftools' does.

## Where mmvt differs

bcftools 1.25 corrupts or reads past its memory in these cases (notes/bcftools_repros.md):

- **BCF-12.** Joining a record without FORMAT/GT when there are 1 to 3 samples: bcftools writes
  before its buffer and usually aborts. mmvt stops with an error naming the record. From 4 samples
  up bcftools is safe, and mmvt joins as it does.
- **BCF-13.** Joining a haploid sample's Number=G field of one value: bcftools reads one value past
  it, a value that changes from run to run. mmvt writes missing there.
- **BCF-14.** `-m + -f --old-rec-tag` crashes bcftools when it joins realigned records. mmvt joins
  them, with the first record's tag.
- **BCF-65.** `-a` builds a Number=A or R String FORMAT value in the bytes htslib gave the field.
  A value that needs up to one byte more is cut short in bcftools (`.,` for `.,.`), and mmvt cuts it
  the same; one that needs more makes bcftools realloc a pointer into its buffer, which glibc
  allows in the first sample (the value is cut there too, and mmvt copies it) and aborts on in the
  others. There mmvt stops with an error naming the record and sample.
- **BCF-66.** `-a` sums AD and QS with missing values and vector ends as numbers, and the sum wraps
  (`.` + 3 is `-2147483645`). mmvt copies it; bcftools develop skips missing values.
- **BCF-67.** `-a` on a biallelic record whose samples are all haploid, with a Number=G FORMAT
  field, where the atoms get `*`: bcftools writes past its buffer and, from two samples, usually
  aborts. mmvt writes the values bcftools writes when it survives (`1:10,0,.`).

- **BCF-60.** A record that `-m -` splits or `-m +` joins loses its INFO and FORMAT fields (GT
  too) whose names are missing from the header, as in bcftools, which builds the new records through
  the header it made before reading. mmvt copies this and warns with the number of fields left out
  (tests `bcf_60_*` in `tests/undeclared.rs`).

A contig, FILTER, INFO or FORMAT name missing from the header is read as htslib reads it, with
every option (docs/undeclared.md). bcftools 1.25 fails writing VCF at the first record that uses
one; mmvt writes every record with its names. To BCF both write the same records, and mmvt's header
has the lines htslib assumed for the names they use (bcftools' BCF can't be read back, BCF-03).
`-a` keeps those fields in the atoms, unlike `-m -`: bcftools atomizes through the header it reads
with, where htslib adds the lines, and splits through the copy it made before reading. A line `-t`
or `-T` leaves out still gives its names their numbers, as htslib reads every line. One case
differs: with `-r`/`-R` and `--regions-overlap pos` or `variant`, a record the index finds but the
overlap rule leaves out is never read by mmvt, so a name first used there gets its number later
than in bcftools, and BCF records that use names after it hold different numbers (VCF out is not
affected).

Each has a test in `tests/normops.rs`. The general differences in docs/divergences.md (errors,
provenance, formatting of input htslib would rewrite) apply here too.

## Not supported

`-g`/`--gff-annot` and `--right-align` (HGVS 3' rule) stop mmvt with an error. Every other
option of bcftools 1.25's `norm` is taken, `-W`/`--write-index` (docs/index.md) and the filters
`-i`/`-e` included: records that don't pass are written as they are (docs/expressions.md).

## How it was checked

- `tests/normops.rs`: hand-made records (tests/data/normops: Number=A, R and G fields of every type,
  a haploid sample, phased and missing GTs, indels in repeats, groups to join, duplicates of every
  kind, symbolic and `*` alleles) and seed 7 of `examples/gen_multi` (tests/data/normops-gen7),
  against bcftools' output, at 1 and 3 threads; 22 hand-made records for `-a` and `-c s`
  (tests/data/atomize: MNPs, an SNV next to an indel, ALTs equal to REF or to each other, symbolic
  alleles, lowercase, ploidy 1 to 3, REF bases to set or swap, N, IUPAC codes) under 9 option sets,
  VCF and BCF, with regions and targets. `tests/cli_normops.rs` runs the CLI.
- bcftools 1.25's own norm tests (`test/norm.*.vcf` and their options in `test/test.pl`, 57 cases
  with `-a` in 21, `--atom-overlaps` in 6, `-c s` and its combinations in 25, `-N` in 9, `-S lex`
  in 5, and `-r` or `-t` in 7): the same output as bcftools at 1 and 4 threads, VCF and BCF in and
  out.
- `dev/golden/norm_m.sh`: per seed, three generated sets (`gen_multi`, `gen_multi --odd` with wrong
  counts, triploid samples and bad REF bases, and `gen_vcf`) under 43 option sets (9 for gen_vcf:
  -m, -d, --old-rec-tag, --force, -s, --no-update, -f with -c and -w), VCF and BCF in; VCF at 1 and
  4 threads, uncompressed BCF, the summary counts, the exit status, and the record named when both
  stop. Seeds 1 to 800: 622,858 checks, 0 differ (152,000 runs; 45,714 stop in both tools, at the
  same record).
  The same harness, rerun with `-a` and the rest in place (seeds 1 to 400, job 907615): 311,774
  checks, 0 differ (22,742 option sets stop in both tools, at the same record).
- `dev/golden/norm_a.sh`: per seed, two sets from `gen_multi --atom` (MNPs, complex alleles, ALTs
  sharing changes, `*`, N, REF bases to fix, AD and QS to sum, Number=A/R/G/1/2/. fields, ploidy 1
  to 4), one of them `--odd`, under 58 option sets: `-a` alone and with `--atom-overlaps .`, `-m`,
  `-d`, `-f` and every `-c` mode, `--old-rec-tag`, `-w`, `-S lex`; `-c s`, `ws`, `xs`, `sc`, `sC`
  and `es` with and without `-a`; `-N` and `-N3`; and 10 with `-r`, `-R`, `-t` and `-T` (each
  overlap mode, `^`), VCF and BCF in (indexed for regions). Checked: the exit status, the record
  named when both stop, VCF at 1 and 8 threads, uncompressed BCF and the summary counts. Seeds 1
  to 1000 (job 907614, 232,000 runs): 980,246 checks, 0 differ; 59,742 option sets stop in both
  tools at the same record; in 76 runs bcftools was killed by its own heap corruption where mmvt
  ran (18 in the clean set at one seed, BCF-65's one byte past the buffer in the last sample,
  followed by `-m -`; 58 in the odd set at six seeds, BCF-67's writes past abuf's buffers for
  records given `*`; each rerun under valgrind).
- `examples/fuzz_normops.rs`: corrupt VCF and BCF input with random options. 3,280,000 inputs, no
  panic or hang; with `-a`, `--atom-overlaps`, `-c s`, `-N`, `-S lex` and targets added, 400,000
  more (8 seeds, job 907615), no panic or hang, 95,997 of them run to the end.

## Speed

On 10 million random records across a 549 Mbp genome (`dev/bench/norm_ops.sh`, one 8-core job,
medians of 3 runs, seconds; the node was shared, so runs varied by up to a factor of two):

| run | bcftools 1.25 | mmvt -j 1 | mmvt -j 8 |
|-----|--------------:|----------:|----------:|
| `-m -any -f` (10.0M records in) | 35.6 | 13.7 | 3.9 |
| `-m +any` (10.2M records in) | 38.5 | 7.7 | 5.7 |
| `-d exact` (20.2M records in) | 86.7 | 12.7 | 6.8 |

Every output was the same as bcftools'. Joining and dropping run on the thread that puts records
back in order, so `-m +` and `-d` gain less from more threads than splitting does. Peak RSS for
mmvt `-m -any -f` was 541 MB at `-j 1`, which counts the memory-mapped reference (555 MB); without
a reference mmvt took 12 to 15 MB at `-j 1` and 128 to 210 MB at `-j 8`, bcftools 9 MB.

Atomizing the same 10.0M records (`dev/bench/norm_atom.sh`, job 907618, one 8-core node, medians
of 3 runs, seconds; 10.2M records out, every output the same as bcftools'):

| run | bcftools 1.25 | mmvt -j 1 | mmvt -j 8 |
|-----|--------------:|----------:|----------:|
| `-a` | 32.4 | 32.3 | 8.0 |
| `-a -f` | 36.1 | 35.7 | 9.9 |

At one thread mmvt atomizes no faster than bcftools: every record of A, C, G, T and N is turned
into BCF, cut, and written again, as bcftools does, even when its one atom is the record itself
(bcftools' rewriting can change such a record, BCF-65, so it is not passed through). Peak RSS was
15 MB at `-j 1` and 182 MB at `-j 8` for `-a` (531 and 639 MB with the reference), bcftools 9 MB.
