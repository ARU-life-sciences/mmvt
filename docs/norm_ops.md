# norm -m, -d and --old-rec-tag

`mmvt norm` splits multiallelic records (`-m -`), joins records at one position (`-m +`) and drops
duplicates (`-d`) as `bcftools norm` 1.25 does, with or without a reference (`-f`), and writes the
same bytes (BCF compared after decompression). The library call is `mmvt::normalise_ops` with a
`NormOps`; `mmvt::normalise_file` is the plain `-f` run.

```sh
mmvt norm -m -any -f ref.fa calls.vcf.gz -o split.vcf.gz     # split, then realign
mmvt norm -m +any split.vcf.gz -o joined.vcf.gz              # join again
mmvt norm -d exact calls.bcf -o dedup.bcf                    # same REF and ALTs at a position
mmvt norm -m -any -f ref.fa --old-rec-tag OR calls.vcf       # record what each record was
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

Options given twice are read as bcftools reads them: the letters of `-c` add up, `-m` keeps the last
`-` or `+` with the last type given, and `-d` and `-D` keep the last given.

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

**--old-rec-tag.** A record that already has the tag keeps it. A REF-only record trimmed to one base
is neither tagged nor counted as realigned, as in bcftools (samtools/bcftools#2391). A joined record
keeps the first record's tag.

**The summary line** counts records read, realigned, split, joined and dropped as duplicates, as
bcftools' `Lines total/split/joined/realigned/.../dup_removed` line does.

**BCF.** Output is the same at every thread count. Records split from BCF input carry GT phase bits
as htslib sets them on reading BCF older than VCFv4.4, and records split from VCF input do not, so
BCF written from the two can differ, as bcftools' does.

## Where mmvt differs

bcftools 1.25 corrupts or reads past its memory in three cases (notes/bcftools_repros.md):

- **BCF-12.** Joining a record without FORMAT/GT when there are 1 to 3 samples: bcftools writes
  before its buffer and usually aborts. mmvt stops with an error naming the record. From 4 samples
  up bcftools is safe, and mmvt joins as it does.
- **BCF-13.** Joining a haploid sample's Number=G field of one value: bcftools reads one value past
  it, a value that changes from run to run. mmvt writes missing there.
- **BCF-14.** `-m + -f --old-rec-tag` crashes bcftools when it joins realigned records. mmvt joins
  them, with the first record's tag.

- **BCF-60.** A record that `-m -` splits or `-m +` joins loses its INFO and FORMAT fields (GT
  too) whose names are missing from the header, as in bcftools, which builds the new records through
  the header it made before reading. mmvt copies this and warns with the number of fields left out
  (tests `bcf_60_*` in `tests/undeclared.rs`).

A contig, FILTER, INFO or FORMAT name missing from the header is read as htslib reads it, with
every option (docs/undeclared.md). bcftools 1.25 fails writing VCF at the first record that uses
one; mmvt writes every record with its names. To BCF both write the same records, and mmvt's header
has the lines htslib assumed for the names they use (bcftools' BCF can't be read back, BCF-03).

Each has a test in `tests/normops.rs`. The general differences in docs/divergences.md (errors,
provenance, formatting of input htslib would rewrite) apply here too.

## Not supported

`-a` and `--atom-overlaps` (atomize), `-c s` (fix REF from the reference), regions and targets
(`-r`, `-R`, `-t`, `-T`), filters (`-i`, `-e`) and the other bcftools norm options not in
`mmvt norm -h`.

## How it was checked

- `tests/normops.rs`: hand-made records (tests/data/normops: Number=A, R and G fields of every type,
  a haploid sample, phased and missing GTs, indels in repeats, groups to join, duplicates of every
  kind, symbolic and `*` alleles) and seed 7 of `examples/gen_multi` (tests/data/normops-gen7),
  against bcftools' output, at 1 and 3 threads. `tests/cli_normops.rs` runs the CLI.
- `dev/golden/norm_m.sh`: per seed, three generated sets (`gen_multi`, `gen_multi --odd` with wrong
  counts, triploid samples and bad REF bases, and `gen_vcf`) under 43 option sets (9 for gen_vcf:
  -m, -d, --old-rec-tag, --force, -s, --no-update, -f with -c and -w), VCF and BCF in; VCF at 1 and
  4 threads, uncompressed BCF, the summary counts, the exit status, and the record named when both
  stop. Seeds 1 to 800: 622,858 checks, 0 differ (152,000 runs; 45,714 stop in both tools, at the
  same record).
- `examples/fuzz_normops.rs`: corrupt VCF and BCF input with random options. 3,280,000 inputs, no
  panic or hang.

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
