# bcftools norm bug reproductions

Reproductions for the findings in `notes/bcftools_review.md` (BCF-01 to BCF-23) and for three
`bcftools concat` bugs (BCF-40 to BCF-42). BCF-01 and BCF-02 are written so that they can be pasted
into a comment on https://github.com/samtools/bcftools/issues/2216. BCF-03 to BCF-07 were found on
2026-12-29, while porting htslib's BCF reading and writing and checking mmvt's reader against
`bcftools view` and `bcftools query`. BCF-08 and BCF-09 were found on 2026-12-29 too, while porting
`bcftools view -r/-R` (htslib's synced reader and tabix iterator; docs/regions.md), BCF-10 and
BCF-11 while porting `bcftools view`'s subsetting and filtering (docs/view.md), BCF-12 to BCF-14
while porting `norm -m +` (joining records; docs/norm_ops.md), BCF-20 to BCF-23 while porting
`bcftools query` and fuzzing it against bcftools 1.25 (docs/query.md), BCF-40 to BCF-42 on 2026-12-29
and 2026-12-30, while porting `bcftools concat` (docs/concat.md), BCF-50 to BCF-59 on 2026-12-30,
while porting bcftools' filter expressions (`-i`/`-e`; docs/expressions.md) and fuzzing them
against bcftools 1.25, BCF-60 on 2026-12-30, while making every mmvt command read names missing from the header (docs/undeclared.md), BCF-65 to BCF-67 on
2026-12-30, while porting `norm -a` (atomizing; docs/norm_ops.md), BCF-70 to BCF-75 on
2026-12-30, while porting `query -r/-R/-t/-T`, `query` on several files and `-v`, and `concat
-a` (docs/query.md, docs/concat.md), and BCF-85 on 2026-12-30, while porting `--write-index`
(htslib's on-the-fly indexing; docs/index.md). None of them has been posted upstream; this file is the
record.

**bcftools versions tested:** samtools/bcftools 1.25 (tag commit 09795cc2), built from the release
tarball with its bundled htslib 1.25 (`./configure --disable-libcurl --disable-bz2 --disable-lzma
--disable-gcs --disable-s3; make`), Ubuntu 22.04 (Linux 5.15), gcc. And bcftools 1.24 (htslib
1.24), the build the farm's `badger/bcftools/1.24` module provides.

**How to run a block.** Each block is self-contained bash: it makes a fresh directory with
`mktemp -d`, writes its inputs there, runs `bcftools` (it must be on `PATH`) and prints what shows
the bug. The files stay in `$d` (`rm -rf "$d"` afterwards). Nothing outside `$d` is touched. No
extra tools.

**How the outputs were captured.** Each "Observed" block is the verbatim output of running the
block with `bash repro.sh` against the version named, with the temporary directory written as
`$d`. Recheck them with
`python3 ~/.claude/skills/bug-repro/check_repros.py notes/bcftools_repros.md --path BCFTOOLS_1.25_DIR`.

**Upstream check** (issues and PRs of samtools/bcftools, open and closed, searched 2026-12-28 for
"norm DEL symbolic position 1", "norm SVLEN missing", "norm symbolic END realign", "norm <DEL>
without END", "norm DUP SVLEN", PRs "norm symbolic"). BCF-01 is the remaining case of #2216
(closed 2026-10-16 as fixed). BCF-02 was fixed by 106d06eb (1.25), with #2601/#2602.

**Upstream check, BCF-03 to BCF-07** (issues and PRs of samtools/bcftools and samtools/htslib, open
and closed, searched 2026-12-29 for "norm Ob tag not defined in header", "Invalid INFO id",
"Unchecked error Tag not defined", "Tag not defined in header bcf_write", "GT -65", "Couldn't read
GT data", "missing trailing FORMAT GT", "empty FORMAT string", "Unexpected character found in
FORMAT", "empty FORMAT string NUL", "query empty string sample missing", "query drops sample",
"query sample skipped empty", "query phased 4.4", "bcf_format_gt_v2", "query GT phasing prefix").
None of the five is reported. Related: bcftools#2431 (open: GT declared `Type=Integer` is written
`-65`, another way to BCF-04's symptom); htslib#72 (closed 2014: a crash on dropped trailing FORMAT
fields, in the code BCF-04 comes from); bcftools#2574 (closed 2026-07: `norm -m` wrote empty FORMAT
values, fixed by 3f8280cb, a different path to the kind of output in BCF-05). The code behind each
is unchanged on develop: bcftools 552ac1d5 (2026-12-27: `convert.c` still calls `bcf_format_gt`
and still drops a sample whose handler adds nothing) and htslib 0ce6f9fc (2026-12-14: `bcf_copy`
copies no `errcode`; `bcf_fmt_array1` and fill5's left-out GT are as in 1.25). Read, not run.

**Upstream check, BCF-08 and BCF-09** (issues of samtools/htslib and samtools/bcftools, open and
closed, searched 2026-12-29 with `gh search issues` for "SVLEN tabix", "SVLEN tabix index end",
"tbx_parse1 SVLEN", "svlen region", "regions empty segfault", "view -r empty string", "regions
segmentation fault", "empty region list"): nothing found. The code behind both is unchanged on
htslib develop: `tbx.c` (last changed by d599d5ab, 2026-09-10) still ends a record at `beg +
|SVLEN|`, and `bcf_sr_regions_init()` in `synced_bcf_reader.c` (last changed by 581099d8,
2026-09-30) still takes an empty string list without the check the file path has. Read, not run.

**Upstream check, BCF-10 and BCF-11** (issues and PRs of samtools/bcftools, open and closed,
searched 2026-12-29 with `gh search` for "view -g samples", "genotype -s view het", "view genotype
subset", "view -g", "nsamples subset gt_type", "trim-unseen-allele", "trim unseen allele samples",
"Problem updating genotypes", "bcf_remove_allele_set view -A", "view -A subset", "view -s -A", PRs
"trim-unseen"). Neither is reported. Related: bcftools#2586 (closed: the option's name in the
documentation).

**Upstream check, BCF-12 to BCF-14** (issues of samtools/bcftools, open and closed, searched
2026-12-29 for "old-rec-tag", "old-rec-tag segfault", "norm -m+ double free", "merge_format_genotype",
"norm join GT missing", "norm -m+ haploid PL", "norm merge Number=G haploid", "norm -m + crash",
"norm -m+ segmentation fault"; and `vcfnorm.c` on develop at 552ac1d5, 2026-12-27). None is
reported. BCF-12 is fixed on develop by bc9ba9ce (2026-12-23, "Fix handling of records without
FORMAT/GT": a record without GT is skipped) and BCF-14 by b4a756d1 (2026-11-20, "Fix header
synchronization after dictionary updates"); neither fix is in a release. BCF-13's line is unchanged
on develop (`vcfnorm.c:1901` there). Related: #245 (closed 2015: an assertion in
`merge_format_genotype` when ploidies differ, the code BCF-12 is in), #282 (closed 2015: an
assertion on the number of values in `merge_format_numeric`, since relaxed to accept one value,
the case BCF-13 mishandles).

**Upstream check, BCF-20 to BCF-23** (issues and PRs of samtools/bcftools, searched 2026-12-29
with `gh search` for "query print-header LINE", "query -H %LINE", "cannot write to standard
output", "query sample subset", "Undefined tags in the header, cannot proceed in the sample subset
mode", "GT_TO_PROB3", "PL_TO_PROB3", "prob3", "Error parsing GT tag", "GT_TO_HAP2", "_GT_TO_HAP",
"hap2"). None of the four is reported. Related to BCF-21: #470 and #326 (closed: `view -s`
refusing undefined tags in sample subset mode, the refusal query lacks).

**Upstream check, BCF-40 to BCF-42** (issues and PRs of samtools/bcftools, open and closed,
searched 2026-12-30 with `gh search issues` for "concat not sorted", "concat \"not sorted\"",
"concat unsorted", "concat prev_pos", "concat order check", "concat bcf output vcf", "concat -o
bcf", "concat output type", "concat wrong format", "concat \"BCF read error\"", "concat silently",
"concat silently truncated", "concat truncated", "concat missing records", "concat \"Could not
parse\"", "concat exit status 0 error"). None of the three is reported. On develop (bcftools
552ac1d5, 2026-12-27; `vcfconcat.c` read, not run) the code behind BCF-40 and BCF-42 is unchanged
(the order checks moved to `check_vcf_line()` and `check_bcf_rec()`, which still never set
`prev_pos`), and BCF-41 is fixed: both read loops are now followed by `if ( ret < -1 )
error("Failed to read ...")`.

**Upstream check, BCF-50 to BCF-56** (issues of samtools/bcftools, open and closed, searched
2026-12-30 with `gh search issues` for "ID regex filter", "ID !~", "filter ID not match",
"TOK_NLIKE", "regex ID", "N_PASS", "N_PASS segmentation fault", "N_PASS crash", "floating point
exception", "Floating point exception filter", "SIGFPE", "AF filter sites-only", "sites-only AF",
"MAF no samples", "filter @file segmentation fault", "list.txt segfault", "string file lookup
missing", "filter file strings", "cmp_vector_strings assertion", "per-sample strings compare",
"filter assertion", "SMPL_MAX", "SMPL_MAX missing", "COUNT FMT", "COUNT FORMAT missing tag",
"filter previous record value", "negative index", "last element index", "AF[-1]", "index -1
filter"). None of the seven is reported. Related: #2314 (closed: another
complaint from `cmp_vector_strings()`, about `nvalues!=str_value.l` without FORMAT/GT), #1410
(closed: `N_PASS` and `F_PASS` printing -1). The code behind all seven is unchanged on develop
(`filter.c` at 2018f666, 2026-12-17, and `convert.c` at a3db9ba2, 2026-11-13; read, not run):
`filters_cmp_id()` still tests `TOK_NE` twice, `filters_set_format_int()` still returns without
touching `nval1`, `filters_set_info()` and `filters_cmp_string_hash()` are as in 1.25,
`process_npass()` still reads `smpl[i]` unchecked, `filters_cache_AC_stats()` still divides by
`line->n_sample`, the assertion is still there, and `parse_idxs()` still writes `(*idxs)[num]` for
a negative `num`.

**Upstream check, BCF-57 and BCF-58** (searched 2026-12-30 with `gh search issues` for
"F_MISSING", "N_MISSING", "MAF", "maf filter", "MAC filter", "MAF filter wrong", "MAF -v snps",
"filter MAF incorrect", "AF on the fly", "cached AC", "filter previous record AC",
"tok_init_samples", "per-sample arithmetic filter first record"). Neither is reported. Possibly
related to BCF-58: #2542 (closed: `view -i 'MAF > 0.01'` kept records with a lower MAF; the cause
was not found in the thread) and #762 (closed, 2018: `query -e 'MAF[0]<0.05'` selected different
records with different formats). Not a bug of these but found on the way, and copied: #2623
(closed: in 1.25 an allele subscript on `AC`/`AF` counted from the genotypes is ignored).

**Upstream check, BCF-59** (searched 2026-12-30 with `gh search issues` for "old-rec-tag", "norm
old-rec-tag segfault", "norm segfault filter include tag", "bcf_hdr_printf sync filter_init", "norm
-i crash"): not reported, but fixed on develop by bcftools b4a756d1 (2026-11-20, "Fix header
synchronization after dictionary updates"), which syncs the header right after the
`--old-rec-tag` line, with htslib PR #2146 (merged 2026-11-19); not in a release. Read, not run.

**Upstream check, BCF-60** (issues of samtools/bcftools, open and closed, searched 2026-12-30 with
`gh search issues` for "norm split tag not defined in header", "norm -m dropped INFO", "norm split
missing header INFO lost", "norm out_hdr", "norm join INFO not defined header", "split multiallelic
undefined tag", "not defined in the header norm", "norm split INFO missing", "norm -m- loses",
"Missing headers may cause later processing to fail", "norm undefined tag", "norm -m dropped"). Not
reported. Related: #2639 (open: `norm -m+` loses AD/PL values, a different cause). On develop
(bcftools 552ac1d5, 2026-12-27; `vcfnorm.c` read, not run) `out_hdr` is still a `bcf_hdr_dup()` made
before the first record is read (line 2528), and split and join still update through it.

**Upstream check, BCF-65 to BCF-67** (issues of samtools/bcftools, open and closed, searched
2026-12-30 with `gh search issues` for "norm atomize crash", "atomize realloc", "atomize AD",
"atomize haploid", "abuf", "atom-overlaps", "norm --atomize", "atomize String", "atomize
Number=G", "realloc invalid pointer norm", "atomize missing values", "norm -a abort"; and the
history of `abuf.c` on develop, at 552ac1d5, 2026-12-27). None of the three is reported. BCF-66's
missing values are skipped on develop since 9184c42c (2026-12-11; the overflow is left); BCF-65's
and BCF-67's code is unchanged there (read, not run). Related: #1503 (closed 2021: `-a` dropped
String FORMAT fields of Number=A, the code BCF-65 is in), #1626 (closed 2021: `-a` wrote garbage
after INFO flags).

**Upstream check, BCF-70 to BCF-75** (issues of samtools/bcftools and samtools/htslib, open and
closed, searched 2026-12-30 with `gh search issues` for "query vcf-list regions-overlap", "query -v
regions-overlap", "concat regions-overlap default", "regions-overlap default concat",
"disable-automatic-newline", "targets position 0", "POS=0 targets", "TBCSQ", "TBCSQ missing",
"bcf_sr_sort_next assertion", "j<=reader->nbuffer", "Assertion nbuffer targets", and in htslib
"regions overlap position 0", "targets pos 0"). None of the six is reported. Related to BCF-75:
bcftools#1222 (closed 2020: the same assertion from `stats -R` with adjacent BED regions, fixed
then). Related to BCF-74: bcftools#1539 (closed: a csq bitmask pointing at every consequence, in
`csq`, not `query`). On develop (htslib 0ce6f9fc, 2026-12-14; bcftools 552ac1d5, 2026-12-27; read,
not run): BCF-72 is fixed by 63b86261 (2026-12-23, "Fix mismatches between documentation, usage
and code": `no_argument`), not in a release; the code behind the other five is unchanged
(`vcfquery.c` still sets up the `-v` readers without the overlap options, `vcfconcat.c` still
never sets `regions_overlap` before the options, `_bcf_sr_regions_overlap()` and
`process_tbcsq()` are as in 1.25, and `bcf_sr_sort.c:714` still asserts).


**Upstream check, BCF-85** (issues and PRs of samtools/htslib and samtools/bcftools, open and
closed, searched 2026-12-30 with `gh search issues` for "Chromosome blocks not continuous
write-index", "write-index not continuous", "hts_idx_tbi_name", "write-index chromosome twice",
"on-the-fly index unsorted chromosome", "write-index contig repeated", "Chromosome blocks not
continuous", "write-index", and `gh search prs` for "tbi_name"). Not reported. Related: htslib#1292
and #1412 (closed: "Chromosome blocks not continuous" from `tabix`/`bcftools index` on unsorted
files, the refusal `--write-index` skips for VCF); htslib#936 (open: `hts_idx_set_meta`, the meta
block the names are kept in); htslib#2201, #2199, #2219 (open: other ways threaded on-the-fly
indexes go wrong). Whether develop still has it was not checked.

## Summary

| ID | bug | reproduced | suggest an issue | upstream |
|----|-----|------------|------------------|----------|
| BCF-01 | `<DEL>` with neither END nor SVLEN moved to position 1 (1.24, 1.25) | yes | comment on #2216 | **#2216** (closed) |
| BCF-02 | `<DUP>` with `SVLEN=.` moved to position 1 (1.24 only) | yes | no (fixed in 1.25) | related: #2601, #2602 |
| BCF-03 | `norm -Ob` with a tag missing from the header writes unreadable BCF, exit 0 | yes | yes | none |
| BCF-04 | a GT a sample leaves out (GT not first) is written `-65` (`/-65` from VCFv4.4) | yes | yes (low) | related: bcftools#2431, htslib#72 |
| BCF-05 | an empty String FORMAT field is written as a NUL byte | yes | yes (low), with BCF-04 | related: bcftools#2574 |
| BCF-06 | `query` drops a whole sample from `[...]` when a FORMAT String of it is empty | yes | yes (low) | none |
| BCF-07 | `query` `%GT` and `%TGT` leave out VCFv4.4's leading phase | yes | yes (low) | none |
| BCF-08 | `view -r` misses a `<DEL>` sized by SVLEN at its last base in VCF.gz (tabix ends it one base short), finds it in BCF | yes | yes (low) | none |
| BCF-09 | `view -r ''` (or `-r ','`) crashes with a segmentation fault | yes | yes (low) | none |
| BCF-10 | `view -s LIST -g het` reads genotypes past the samples kept | yes | yes | none |
| BCF-11 | `view -s LIST -A` stops with "Problem updating genotypes" | yes | yes (low), with BCF-10 | none |
| BCF-12 | `norm -m +` corrupts the heap joining a record without FORMAT/GT (1 to 3 samples) | yes | no (fixed on develop) | fixed by bc9ba9ce (develop); related: #245 |
| BCF-13 | `norm -m +` reads past its buffer for a haploid Number=G FORMAT field of one value | yes | yes | related: #282 |
| BCF-14 | `norm -m + -f --old-rec-tag` crashes (segfault) when it joins realigned records | yes | no (fixed on develop) | fixed by b4a756d1 (develop) |
| BCF-20 | `query -H` with `%LINE` fails ("cannot write to standard output") and prints nothing | yes | yes (low) | none |
| BCF-21 | `query -s` keeping no sample brings the samples back after an undefined tag | yes | yes (low) | related: #470, #326 |
| BCF-22 | `query` `%_GT_TO_PROB3`/`%_PL_TO_PROB3`/`%_GP_TO_PROB3` fail on VCF without another FORMAT field | yes | yes | none |
| BCF-23 | `query` `%_GT_TO_HAP2` at all-haploid sites reads the next sample's GT, and past the GT data | yes | yes | none |
| BCF-40 | `concat` of VCF to a `.bcf` name without `-O b` writes VCF lines in a BCF file, exit 0 | yes | yes | none |
| BCF-41 | `concat` drops the rest of a file at a record it can't read, exit 0 (1.25) | yes | no (fixed on develop) | none |
| BCF-42 | `concat` never refuses records out of order within a contig | yes | yes (low) | none |
| BCF-50 | `-i 'ID!~"x"'` selects the IDs that match, as `ID~"x"` does | yes | yes | none |
| BCF-51 | functions of a FORMAT field the record lacks (`SMPL_MAX`, `COUNT`, ...) use the last record's values | yes | yes | none |
| BCF-52 | `STR=@file` uses the last record's string when the INFO tag is absent, and crashes if none had it | yes | yes | none |
| BCF-53 | `query` `%N_PASS(expr)` crashes (segfault) when the expression reads no FORMAT field | yes | yes | related: #1410 |
| BCF-54 | `AC`, `AN`, `AF`, `MAC`, `MAF` crash (SIGFPE) on a file without samples or INFO/AC, AN | yes | yes | none |
| BCF-55 | comparing two per-sample strings (`FMT/A=FMT/B`) fails an assertion | yes | yes (low) | related: #2314 |
| BCF-56 | a negative index (`AF[-1]`, `FMT/AD[0:-1]`) crashes (segfault) | yes | yes | none |
| BCF-57 | a value computed from FORMAT fields (and N_MISSING) is per-sample or not depending on earlier records | yes | yes (low) | none |
| BCF-58 | AC, AN, AF, MAC and MAF counted on the fly are an earlier record's when the filter skips records (`view -v snps -i 'MAF>0.1'`) | yes | yes | related: #2542, #762 |
| BCF-59 | `norm --old-rec-tag X -i/-e` naming X crashes (segfault) unless `-a` is given | yes | yes (low) | fixed on develop (b4a756d1) |
| BCF-60 | `norm -m -`/`-m +` drops INFO and FORMAT fields (GT too) missing from the header from the records it splits or joins | yes | yes | related: #2639 |
| BCF-65 | `norm -a` writes a Number=A/R String FORMAT value past its bytes: cut short, or "realloc(): invalid pointer" | yes | yes | related: #1503 |
| BCF-66 | `norm -a` adds missing values (and vector ends) into AD and QS sums, and wraps | yes | no (fixed on develop, but for the overflow) | fixed by 9184c42c (develop) |
| BCF-67 | `norm -a` writes past its buffer for haploid Number=G FORMAT fields of a record given `*` | yes | yes | none |
| BCF-70 | `query -v` ignores `--regions-overlap` and `--targets-overlap` | yes | yes (low) | none |
| BCF-71 | `concat -a -r` defaults to `--regions-overlap 0`; the usage says 1 | yes | yes (low) | none |
| BCF-72 | `query --disable-automatic-newline` takes an argument (swallows the next option) | yes | no (fixed on develop) | fixed by 63b86261 (develop) |
| BCF-73 | `-t`/`-T`: a record at POS 0 is in every target on its sequence (`view`, `query`) | yes | yes (low) | none |
| BCF-74 | `query %TBCSQ` reads missing and vector-end values as bits, and past the INFO/BCSQ list | yes (past the list: undefined, crashed once) | yes | related: #1539 |
| BCF-75 | `query` on several files with `-t`: assertion `j<=reader->nbuffer` when targets drop one record of a pair | yes | yes | related: #1222 |
| BCF-85 | `--write-index` on BGZF VCF lists a sequence that comes back twice; `-r` then misses its later records, exit 0 | yes | yes | related: htslib#1292, #1412 |

---

## BCF-01: `<DEL>` with neither END nor SVLEN is moved to position 1

**Suggested title:** norm moves a `<DEL>` with no END or SVLEN to position 1, leaving the output unsorted

`realign()` takes the deletion length from `line->rlen` (`vcfnorm.c:798` at 1.25). With no END and
no SVLEN, htslib sets `rlen` to the length of REF, 1, so `sv_len` is -1 and passes the `!sv_len`
check (`:800`). The `<DEL>` is expanded to REF's first base (`:816`), which is REF itself, and the
duplicate-allele check (`:844`) skips symbolic alleles. The suffix trim empties both alleles, and
in `realign_left_shift()` (`:541`) an empty allele matches every base, so the loop at `:554` runs
to the start of the sequence. Callers that write `SVTYPE=DEL` without a length hit it. The record
is moved to position 1 with a new REF, silently; when it moves further than `-w`, the output is
unsorted and can't be indexed. Suggested fix: return `ERR_SYMBOLIC` when a `<DEL>`'s `rlen` is 1
(its length on the reference is unknown), as for `sv_len == 0`, perhaps with a warning.

```bash
d=$(mktemp -d); cd "$d"
# 3,000 bp reference: ACGTTGCAAG repeated
{ printf '>chr1\n'; for i in $(seq 300); do printf 'ACGTTGCAAG'; done; printf '\n'; } > ref.fa
{
printf '##fileformat=VCFv4.3\n##contig=<ID=chr1,length=3000>\n'
printf '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of SV">\n'
printf '##INFO=<ID=SVLEN,Number=A,Type=Integer,Description="Length of SV">\n'
printf '##ALT=<ID=DEL,Description="Deletion">\n##ALT=<ID=DUP,Description="Duplication">\n'
printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
printf 'chr1\t100\tsnp1\tG\tA\t.\t.\t.\n'
printf 'chr1\t2400\tsnp2\tG\tA\t.\t.\t.\n'
printf 'chr1\t2500\tdel_no_length\tG\t<DEL>\t.\t.\tSVTYPE=DEL\n'
printf 'chr1\t2600\tdup_svlen_missing\tG\t<DUP>\t.\t.\tSVTYPE=DUP;SVLEN=.\n'
} > in.vcf
bcftools --version | head -1
bcftools norm -f ref.fa --no-version -Oz -o out.vcf.gz in.vcf; echo "exit $?"
bcftools view -H out.vcf.gz
bcftools index out.vcf.gz; echo "exit $?"
```

Observed (bcftools 1.25; `del_no_length` is at position 1 with REF `A`, after `snp1`):

```
bcftools 1.25
Lines   total/split/joined/realigned/mismatch_removed/dup_removed/skipped:	4/0/0/1/0/0/0
Records with case changed:	0
exit 0
chr1	100	snp1	G	A	.	.	.
chr1	1	del_no_length	A	<DEL>	.	.	SVTYPE=DEL
chr1	2400	snp2	G	A	.	.	.
chr1	2600	dup_svlen_missing	G	<DUP>	.	.	SVTYPE=DUP;SVLEN=.
[E::hts_idx_push] Unsorted positions on sequence #1: 100 followed by 1
index: failed to create index for "out.vcf.gz"
exit 255
```

Expected: `del_no_length` left as it is at position 2500 (it has no length to realign with), as
1.25 now leaves `dup_svlen_missing`; the output sorted and indexable.

Reproduced: **yes** (1.24 and 1.25). Upstream: #2216 (closed 2026-10-16 as fixed; this case,
described in davmlaw's comment of 2026-10-12, remains).

---

## BCF-02: `<DUP>` with `SVLEN=.` is moved to position 1 (1.24 only)

<!-- check: skip fixed in 1.25 by 106d06eb; output from 1.24 -->

**Suggested title:** none; fixed in 1.25.

In 1.24, `<DUP>` takes `sv_len` from `bcf_get_info_int32(..., "SVLEN", ...)` when it returns one
value (`vcfnorm.c:701` at 1.24). `SVLEN=.` is one value, `bcf_int32_missing`, which is negative, so
the record goes down the `<DEL>` path with `rlen` = 1 and ends at position 1 as in BCF-01. 1.25
takes `sv_len = line->rlen - 1` (106d06eb), 0 here, and leaves the record as it is. The same block
as BCF-01, run with bcftools 1.24:

```bash
d=$(mktemp -d); cd "$d"
{ printf '>chr1\n'; for i in $(seq 300); do printf 'ACGTTGCAAG'; done; printf '\n'; } > ref.fa
{
printf '##fileformat=VCFv4.3\n##contig=<ID=chr1,length=3000>\n'
printf '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of SV">\n'
printf '##INFO=<ID=SVLEN,Number=A,Type=Integer,Description="Length of SV">\n'
printf '##ALT=<ID=DEL,Description="Deletion">\n##ALT=<ID=DUP,Description="Duplication">\n'
printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
printf 'chr1\t100\tsnp1\tG\tA\t.\t.\t.\n'
printf 'chr1\t2400\tsnp2\tG\tA\t.\t.\t.\n'
printf 'chr1\t2500\tdel_no_length\tG\t<DEL>\t.\t.\tSVTYPE=DEL\n'
printf 'chr1\t2600\tdup_svlen_missing\tG\t<DUP>\t.\t.\tSVTYPE=DUP;SVLEN=.\n'
} > in.vcf
bcftools --version | head -1
bcftools norm -f ref.fa --no-version -Oz -o out.vcf.gz in.vcf; echo "exit $?"
bcftools view -H out.vcf.gz
bcftools index out.vcf.gz; echo "exit $?"
```

Observed (bcftools 1.24; both symbolic records at position 1):

```
bcftools 1.24
Lines   total/split/joined/realigned/mismatch_removed/dup_removed/skipped:	4/0/0/2/0/0/0
exit 0
chr1	100	snp1	G	A	.	.	.
chr1	1	del_no_length	A	<DEL>	.	.	SVTYPE=DEL
chr1	1	dup_svlen_missing	A	<DUP>	.	.	SVTYPE=DUP;SVLEN=.
chr1	2400	snp2	G	A	.	.	.
[E::hts_idx_push] Unsorted positions on sequence #1: 100 followed by 1
index: failed to create index for "out.vcf.gz"
exit 255
```

Expected: both left as they are. Fixed in 1.25.

Reproduced: **yes** (1.24). Upstream: fixed by 106d06eb; related #2601, #2602.

---

## BCF-03: `norm -Ob` with a tag missing from the header writes unreadable BCF

**Suggested title:** norm -Ob/-Ou exits 0 writing BCF that can't be read when a tag is not in the header

`vcf_parse_info()` gives a tag missing from the header a temporary dictionary entry and sets
`v->errcode`, and `bcf_write()` refuses a record that carries an error code (`vcf.c:2601` at 1.25,
"Unchecked error"), so `bcftools view -Ob` fails. `bcftools norm` buffers every record with
`bcf_dup()` (`vcfnorm.c:2605`), and `bcf_copy()` (`vcf.c:2549`) starts with `bcf_clear()`, which
zeroes `errcode` (`vcf.c:1912`), and never copies it. The copy passes `bcf_write()`'s check, norm
exits 0, and the BCF holds an INFO key its header doesn't define, so reading it fails in
`bcf_record_check()` ("Invalid INFO id 2"). Any VCF with an undeclared INFO or FORMAT tag does
this, and the damage shows only when the BCF is read. VCF output fails cleanly. Suggested fix:
copy `errcode` in `bcf_copy()`, or have norm check `line->errcode` before buffering the record.

```bash
d=$(mktemp -d); cd "$d"
printf '>chr1\n%s\n' $(printf 'ACGT%.0s' $(seq 250)) > ref.fa
{
printf '##fileformat=VCFv4.3\n##contig=<ID=chr1,length=1000>\n'
printf '##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
printf 'chr1\t5\t.\tA\tG\t.\tPASS\tDP=3;XX=4\n'
} > in.vcf
bcftools --version | head -1
bcftools norm -f ref.fa --no-version -Ob -o out.bcf in.vcf; echo "exit $?"
bcftools view -H out.bcf; echo "exit $?"
bcftools view --no-version -Ob -o view.bcf in.vcf; echo "exit $?"
```

Observed (bcftools 1.25):

```
bcftools 1.25
[W::vcf_parse_info] INFO 'XX' at chr1:5 is not defined in the header, assuming Type=String
[W::vcf_parse_info] Missing headers may cause later processing to fail
Lines   total/split/joined/realigned/mismatch_removed/dup_removed/skipped:	1/0/0/0/0/0/0
Records with case changed:	0
exit 0
[W::bcf_record_check] Bad BCF record at chr1:5: Invalid INFO id 2
Error: BCF read error
exit 9
[W::vcf_parse_info] INFO 'XX' at chr1:5 is not defined in the header, assuming Type=String
[W::vcf_parse_info] Missing headers may cause later processing to fail
[E::bcf_write] Unchecked error (2 Tag not defined in header) at chr1:5
[main_vcfview] Error: cannot write to view.bcf
exit 255
```

Expected: norm fails as view does (or adds the header line before writing the header).

Reproduced: **yes** (1.25). Upstream: none.

---

## BCF-04: a GT a sample leaves out is written `-65`

**Suggested title:** GT of a sample with dropped trailing fields is written as -65

Sample `s1` has `7` under `DP:GT`, so its GT is left out. `vcf_parse_format_fill5()` fills a
left-out field in its end-of-vector loop, and for GT it stores `bcf_int32_missing` as the first
value (`vcf.c:3690` at 1.25), where an empty GT is stored as 0, missing (`vcf.c:3586`).
`bcf_enc_vint()` writes that as int8 `0x80`, and `bcf_format_gt()` formats it as allele
`(0x80 >> 1) - 1` = -65. Read back from BCF before VCFv4.4, `bcf_record_check()`'s phasing update
turns `0x80` into `0x81`, vector end, and hides it; from VCFv4.4 the phasing prefix makes it
`/-65` either way. htslib refuses the VCF it wrote ("Couldn't read GT data"). The input breaks
VCF's rule that GT is the first sub-field: with `GT:DP` and `:7` htslib refuses the record, so
this is htslib accepting invalid input without a warning and writing VCF it can't read back.
Suggested fix: store 0 at `vcf.c:3690`, as for an empty GT, or refuse the record as when GT comes
first.

```bash
d=$(mktemp -d); cd "$d"
{
printf '##fileformat=VCFv4.3\n##contig=<ID=chr1,length=1000>\n'
printf '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
printf '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\n'
printf 'chr1\t5\t.\tA\tG\t.\tPASS\t.\tDP:GT\t7\t9:0/1\n'
} > in.vcf
sed 's/VCFv4.3/VCFv4.4/' in.vcf > in44.vcf
bcftools --version | head -1
bcftools view --no-version -H in.vcf
bcftools view --no-version in.vcf | bcftools view -H; echo "exit $?"
bcftools view --no-version -Ob -o in.bcf in.vcf; bcftools view -H in.bcf
bcftools view --no-version -H in44.vcf
bcftools view --no-version -Ob -o in44.bcf in44.vcf; bcftools view -H in44.bcf
```

Observed (bcftools 1.25; the record lines are VCFv4.3 from VCF, VCFv4.3 from BCF, VCFv4.4 from
VCF and VCFv4.4 from BCF):

```
bcftools 1.25
chr1	5	.	A	G	.	PASS	.	DP:GT	7:-65	9:0/1
[E::vcf_parse_format_fill5] Couldn't read GT data: value not a number or '.' at chr1:5
Error: VCF parse error
exit 8
chr1	5	.	A	G	.	PASS	.	DP:GT	7:.	9:0/1
chr1	5	.	A	G	.	PASS	.	DP:GT	7:/-65	9:0/1
chr1	5	.	A	G	.	PASS	.	DP:GT	7:/-65	9:0/1
```

Expected: `7:.` in every case.

Reproduced: **yes** (1.25). Upstream: none; related to bcftools#2431 (open, the same `-65` from GT
declared `Type=Integer`) and htslib#72 (closed 2014, a crash on dropped trailing fields).

---

## BCF-05: an empty String FORMAT field is written as a NUL byte

**Suggested title:** empty FORMAT string written to VCF as a NUL byte

`0/1:` under `GT:FT` leaves FT empty, which is stored as NUL bytes. When no sample in the record
has a longer value the field is one byte wide, so `vcf_format()` takes its one-value path,
`bcf_fmt_array1()` (`vcf.c:4664` at 1.25). That writes the byte as it is unless it is
`bcf_str_missing` (`vcf.c:3067`), so the NUL goes into the VCF line (`^@`). A wider field goes
through `bcf_fmt_array()`, which stops at the NUL (`vcf.c:3129`) and writes an empty value. htslib
refuses the VCF it wrote ("Unexpected character found in FORMAT fields"). The last sample's empty
FT, at the end of the line, is read as left out and written `.`, because fill5 stops at the end of
the line before reading it. Suggested fix: in `bcf_fmt_array1()`'s `BCF_BT_CHAR` case, treat 0 as
`bcf_fmt_array()` does, or write `.`.

```bash
d=$(mktemp -d); cd "$d"
{
printf '##fileformat=VCFv4.3\n##contig=<ID=chr1,length=1000>\n'
printf '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
printf '##FORMAT=<ID=FT,Number=1,Type=String,Description="Filter">\n'
printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\n'
printf 'chr1\t5\t.\tA\tG\t.\tPASS\t.\tGT:FT\t0/1:\t0/1:\n'
} > in.vcf
bcftools --version | head -1
bcftools view --no-version -H in.vcf | cat -v
bcftools view --no-version in.vcf | bcftools view -H; echo "exit $?"
```

Observed (bcftools 1.25):

```
bcftools 1.25
chr1	5	.	A	G	.	PASS	.	GT:FT	0/1:^@	0/1:.
[E::vcf_parse_format_max3] Unexpected character found in FORMAT fields at chr1:5
Error: VCF parse error
exit 8
```

Expected: `0/1:.` (or `0/1:`) for both samples, and VCF that htslib reads back.

Reproduced: **yes** (1.25). Upstream: none; related to bcftools#2574 (closed, fixed by 3f8280cb:
`norm -m` wrote empty FORMAT values by another path).

---

## BCF-06: `query` drops a whole sample from `[...]` when a FORMAT String of it is empty

**Suggested title:** query -f '[...]' leaves out a sample whose FORMAT String value is empty

Inside `[...]`, `convert_line()` throws away everything printed for a sample when a handler adds
nothing (`convert.c:1863` at 1.25; the comment says "only TBCSQ does this", and the hack is there to
trim empty `%TBCSQ` output). An empty FORMAT String adds nothing: `process_format()` calls
`bcf_fmt_array()` (`convert.c:424`), which copies the string up to its NUL (`vcf.c:3129`). So
sample `s2`, whose FT is empty, is missing from the output, its GT with it, and a table with one row
per sample loses rows without a warning. Without `%FT` the sample is printed; `bcftools view`
writes the record with the empty value. Suggested fix: print `.` for an empty String in
`process_format()`, or trim only for `%TBCSQ`.

```bash
d=$(mktemp -d); cd "$d"
{
printf '##fileformat=VCFv4.3\n##contig=<ID=chr1,length=1000>\n'
printf '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
printf '##FORMAT=<ID=FT,Number=1,Type=String,Description="Filter">\n'
printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\ts3\n'
printf 'chr1\t5\t.\tA\tG\t.\tPASS\t.\tGT:FT\t0/1:PASS\t1/1:\t0/0:q10\n'
} > in.vcf
bcftools --version | head -1
bcftools view --no-version -H in.vcf
bcftools query -f '[%POS\t%SAMPLE\t%GT\t%FT\n]' in.vcf
bcftools query -f '[%POS\t%SAMPLE\t%GT\n]' in.vcf
```

Observed (bcftools 1.25; the first query has no line for `s2`, the second has):

```
bcftools 1.25
chr1	5	.	A	G	.	PASS	.	GT:FT	0/1:PASS	1/1:	0/0:q10
5	s1	0/1	PASS
5	s3	0/0	q10
5	s1	0/1
5	s2	1/1
5	s3	0/0
```

Expected: a line for `s2` in the first query too, with `.` (or nothing) for FT.

Reproduced: **yes** (1.25). Upstream: none.

---

## BCF-07: `query` `%GT` and `%TGT` leave out VCFv4.4's leading phase

**Suggested title:** query %GT and %TGT drop the leading phasing prefix of VCFv4.4 genotypes

VCFv4.4 lets the first allele's phasing be given explicitly (`|0/1`: the first allele phased, the
second not). htslib formats GT with `bcf_format_gt_v2()` (`vcf_format()`, `vcf.c:4645` at 1.25),
which writes the prefix when it is needed, so `bcftools view` keeps `|0/1`. `bcftools query`
formats `%GT` with the older `bcf_format_gt()` (`convert.c:436`, and `:371` in
`process_complete_format()`), which htslib documents as superseded by `bcf_format_gt_v2()` because
that one "supports vcf4.4 and prefixed phasing" (`vcf.h:1578`). `%TGT` (`process_tgt()`) writes a
separator only between alleles (`convert.c:460`). Both print the genotype as unphased (`0/1`,
`A/G`). Suggested fix: call `bcf_format_gt_v2(convert->header, ...)` in `process_gt()` and
`process_complete_format()`, and write the prefix in `process_tgt()` the same way.

```bash
d=$(mktemp -d); cd "$d"
{
printf '##fileformat=VCFv4.4\n##contig=<ID=chr1,length=1000>\n'
printf '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\n'
printf 'chr1\t5\t.\tA\tG\t.\tPASS\t.\tGT\t|0/1\t0|1\n'
} > in.vcf
bcftools --version | head -1
bcftools view --no-version -H in.vcf
bcftools query -f '[%SAMPLE=%GT ]\n' in.vcf
bcftools query -f '[%SAMPLE=%TGT ]\n' in.vcf
```

Observed (bcftools 1.25):

```
bcftools 1.25
chr1	5	.	A	G	.	PASS	.	GT	|0/1	0|1
s1=0/1 s2=0|1
s1=A/G s2=A|G
```

Expected: `s1=|0/1` and `s1=|A/G`, as `bcftools view` writes `|0/1`.

Reproduced: **yes** (1.25). Upstream: none.

---

## BCF-08: `view -r` misses a `<DEL>` sized by SVLEN at its last base in VCF.gz, not in BCF

**Suggested title:** tabix index ends a `<DEL>` sized by SVLEN one base before htslib's rlen, so region queries on VCF.gz and BCF differ

A `<DEL>` at POS 250 with `SVLEN=-100` covers positions 250 to 350 in htslib: `get_rlen()`
(`vcf.c`) gives it `rlen` 101, and `bcftools query -f '%END'` prints 350, the same as for `END=350`.
The tabix index of the VCF.gz ends it at 349: `tbx_parse1()` (`tbx.c`) sets the end to `beg +
|SVLEN|` (0-based, half open), one short, while it takes `END=350` as ending at 350. The iterator for
`-r chr1:350` therefore never reads the SVLEN record from the VCF.gz, though the synced reader
would keep it (its overlap test uses `rlen`), and `bcftools view -r` gives different records for the
same data as VCF.gz and as BCF (whose CSI is built from `rlen`). The comment in tbx.c says the end
should "be in sync with end/rlen in vcf.c:get_rlen". Suggested fix: `tmp = llabs(svlen) + 1` for a
`<DEL>`-like allele in `tbx_parse1()` (indexes built before would still hold the short end).

```bash
d=$(mktemp -d); cd "$d"
{
printf '##fileformat=VCFv4.3\n##contig=<ID=chr1,length=1000>\n'
printf '##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n'
printf '##INFO=<ID=SVLEN,Number=.,Type=Integer,Description="SV length">\n'
printf '##ALT=<ID=DEL,Description="Deletion">\n'
printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
printf 'chr1\t250\tsvlen\tA\t<DEL>\t.\t.\tSVLEN=-100\n'
printf 'chr1\t250\tend\tA\t<DEL>\t.\t.\tEND=350\n'
} > in.vcf
bcftools --version | head -1
bgzip -c in.vcf > in.vcf.gz && tabix -p vcf in.vcf.gz
bcftools view --no-version -Ob -o in.bcf in.vcf && bcftools index in.bcf
bcftools query -f '%ID\t%POS\t%END\n' in.vcf
echo "VCF.gz, -r chr1:350:"; bcftools view -H -r chr1:350 in.vcf.gz | cut -f1-3
echo "BCF, -r chr1:350:"; bcftools view -H -r chr1:350 in.bcf | cut -f1-3
```

Observed (bcftools 1.25; `bgzip` and `tabix` from the same build; the VCF.gz has no `svlen` line):

```
bcftools 1.25
svlen	250	350
end	250	350
VCF.gz, -r chr1:350:
chr1	250	end
BCF, -r chr1:350:
chr1	250	svlen
chr1	250	end
```

Expected: both records from both files, as both end at 350.

mmvt copies it: for VCF.gz it decides which records to look at by tabix's reading of each line, so
`mmvt view -r chr1:350` gives the same records as bcftools for both files (`tests/regions.rs`,
`bcf_08_svlen_extent_differs_between_vcf_and_bcf`).

It also means that an index written with the file (`view -Oz --write-index`, from `rlen`) and one
built from the finished file (`bcftools index`, `tabix -p vcf`, from `tbx_parse1()`) differ when
such a record's last base starts a 16 kb window; mmvt writes the first, as bcftools does
(docs/index.md; `dev/index/fuzz_diff.sh` counts these apart).

Reproduced: **yes** (1.25). Upstream: none.

---

## BCF-09: `view -r ''` crashes with a segmentation fault

**Suggested title:** bcftools view -r with an empty region list segfaults

An empty `-r` list (or one of commas only) parses to no regions: `_regions_init_string()`
(`synced_bcf_reader.c`) returns a regions object with no sequences, and `bcf_sr_regions_init()`
hands it on without the `if ( !reg->nseqs )` check its regions-file path has, which would make
bcftools stop with "Failed to read the regions". Instead `bcftools view` crashes. It is easy to hit
from a script that builds the list from an empty selection. Suggested fix: return NULL for no
regions in the string path too.

```bash
d=$(mktemp -d); cd "$d"
{
printf '##fileformat=VCFv4.3\n##contig=<ID=chr1,length=1000>\n'
printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
printf 'chr1\t100\t.\tA\tC\t.\t.\t.\n'
} > in.vcf
bcftools --version | head -1
bgzip -c in.vcf > in.vcf.gz && tabix -p vcf in.vcf.gz
bcftools view -H -r '' in.vcf.gz
echo "exit status $?"
bcftools view -H -r ',' in.vcf.gz
echo "exit status $?"
```

Observed (bcftools 1.25, run as `bash repro.sh`; the process ids written PID):

```
bcftools 1.25
repro.sh: line 9: PID Segmentation fault bcftools view -H -r '' in.vcf.gz
exit status 139
repro.sh: line 11: PID Segmentation fault bcftools view -H -r ',' in.vcf.gz
exit status 139
```

Expected: "Failed to read the regions" and exit status 255, as for an empty regions file.

mmvt diverges: an empty list is an error, exit 1 (docs/divergences.md; `tests/regions.rs`,
`cli::errors_as_bcftools`).

Reproduced: **yes** (1.25). Upstream: none.

---

## BCF-10: `view -s LIST -g` reads genotypes past the samples kept

**Suggested title:** view -g after -s tests GT values beyond the subset samples

`subset_vcf()` subsets the record (`bcf_subset()`) and then tests `-g` with
`for (i=0; i<bcf_hdr_nsamples(args->hdr); i++) bcf_gt_type(gt_fmt, i, ...)` (`vcfview.c:366` at
1.25). `args->hdr` is the input header, so the loop runs over the input's three samples while the
record holds one: it reads the bytes after `s1`'s GT (here the DP field's key and type bytes) as two
more genotypes, one of which looks het. `s1` is 0/0, yet the record passes `-g het` and fails
`-g ^het`. Keeping every sample gives the right answer. Suggested fix: loop to `line->n_sample`.

```bash
d=$(mktemp -d); cd "$d"
{
printf '##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n'
printf '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
printf '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\ts3\n'
printf 'chr1\t10\t.\tA\tG\t.\tPASS\t.\tGT:DP\t0/0:5\t0/0:6\t0/0:7\n'
} > in.vcf
bcftools --version | head -1
echo "-- -g het: s1 is 0/0, so no record should be written"
bcftools view --no-version -H -s s1 -g het in.vcf
echo "-- -g ^het: the record should be written"
bcftools view --no-version -H -s s1 -g ^het in.vcf
echo "-- the same with all three samples kept"
bcftools view --no-version -H -s s1,s2,s3 -g het in.vcf
bcftools view --no-version -H -s s1,s2,s3 -g ^het in.vcf
```

Observed (bcftools 1.25; the record is written for `-g het` and not for `-g ^het`):

```
bcftools 1.25
-- -g het: s1 is 0/0, so no record should be written
chr1	10	.	A	G	.	PASS	AC=0;AN=2	GT:DP	0/0:5
-- -g ^het: the record should be written
-- the same with all three samples kept
chr1	10	.	A	G	.	PASS	AC=0;AN=6	GT:DP	0/0:5	0/0:6	0/0:7
```

Expected: nothing for `-s s1 -g het`, the record for `-s s1 -g ^het`.

Reproduced: **yes** (1.25). Upstream: none.

---

## BCF-11: `view -s LIST -A` stops with "Problem updating genotypes"

**Suggested title:** view -A after -s removes the unseen allele with the full header and fails

`-a` trims alleles with the subset header (`bcf_trim_alleles(args->hsub ? args->hsub : args->hdr,
line)`, `vcfview.c:446`), but `-A` calls `bcf_remove_allele_set(args->hdr, line, rm_set)`
(`vcfview.c:457`) with the input header. htslib reads the genotypes with that header's sample count
(three), from a record that has been cut to one sample, so it reads past it, finds an allele index of
7 and stops. Without `-s`, or keeping every sample, the `<*>` allele is removed as it should be.
Suggested fix: pass `args->hsub ? args->hsub : args->hdr`, as `-a` does.

```bash
d=$(mktemp -d); cd "$d"
{
printf '##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n'
printf '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
printf '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Depths">\n'
printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\ts3\n'
printf 'chr1\t10\t.\tA\tG,<*>\t.\tPASS\t.\tGT:AD\t0/1:1,2,0\t1/1:0,3,0\t0/0:5,0,0\n'
} > in.vcf
bcftools --version | head -1
echo "-- -A alone"
bcftools view --no-version -H -A in.vcf
echo "-- -s s1,s2,s3 -A (every sample kept)"
bcftools view --no-version -H -s s1,s2,s3 -A in.vcf
echo "-- -s s1 -A"
bcftools view --no-version -H -s s1 -A in.vcf; echo "exit $?"
```

Observed (bcftools 1.25):

```
bcftools 1.25
-- -A alone
chr1	10	.	A	G	.	PASS	.	GT:AD	0/1:1,2	1/1:0,3	0/0:5,0
-- -s s1,s2,s3 -A (every sample kept)
chr1	10	.	A	G	.	PASS	AC=3;AN=6	GT:AD	0/1:1,2	1/1:0,3	0/0:5,0
-- -s s1 -A
[E::bcf_remove_allele_set] Problem updating genotypes at chr1:10 [ al<nR_ori && map[al]>=-1 :: al=7,nR_ori=3,map[al]=-1 ]
[subset_vcf] Error: failed to trim the unobserved allele at chr1:10
exit 255
```

Expected: `chr1	10	.	A	G	.	PASS	AC=1;AN=2	GT:AD	0/1:1,2` for `-s s1 -A`.

Reproduced: **yes** (1.25). Upstream: none.

---

## BCF-12: `norm -m +` corrupts the heap joining a record without FORMAT/GT

**Suggested title:** none; fixed on develop by bc9ba9ce (not in a release).

`merge_format_genotype()` (`vcfnorm.c:1705` at 1.25) divides `bcf_get_genotypes()`'s return by
the number of samples (`:1722`) without checking it. For a record without GT that return is -3, so
`ngts2` is -3 with one sample and -1 with two or three (0 from four samples up, which is harmless).
`gt_array_grow_ploidy()` is then called with the negative count as the old ploidy (`:1725`); its
loop `for (j=ngt_new; j>ngt_ori; j--) dst[j-1] = bcf_int32_vector_end` (`:1700`) writes down to
`dst[ngt_ori]`, before the start of the buffer. The heap is corrupted: here glibc aborts at exit,
after the output is written, with exit status 134; on bigger files the run failed later with
other messages (`realloc(): invalid old size`, or an error about a later record).
Any join of a record with GT and one without it, at one position, with one to three samples, hits
it.

```bash
d=$(mktemp -d); cd "$d"
{
printf '##fileformat=VCFv4.2\n##contig=<ID=1,length=100>\n'
printf '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
printf '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n'
printf '1\t10\t.\tG\tA\t.\t.\t.\tGT:DP\t0/1:5\n'
printf '1\t10\t.\tG\tC\t.\t.\t.\tDP\t7\n'
printf '1\t20\t.\tG\tC\t.\t.\t.\tGT\t0/1\n'
} > in.vcf
bcftools --version | head -1
sh -c 'bcftools norm --no-version -m +any in.vcf > out.vcf 2> err.txt; echo "exit $?"'
grep -v '^##' out.vcf; cat err.txt
```

Observed (bcftools 1.25; `Aborted` is from `sh`):

```
bcftools 1.25
exit 134
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	S1
1	10	.	G	A,C	.	.	.	GT:DP	0/1:5
1	20	.	G	C	.	.	.	GT	0/1
Lines   total/split/joined/realigned/mismatch_removed/dup_removed/skipped:	3/0/1/0/0/0/0
Records with case changed:	0
double free or corruption (out)
Aborted
```

Expected: no crash. develop now skips the record without GT (`if ( ngts2<=0 ) continue;`). mmvt
stops with an error naming the record (docs/divergences.md).

Reproduced: **yes** (1.25). Upstream: fixed on develop by bc9ba9ce (2026-12-23); not reported.

---

## BCF-13: `norm -m +` reads past its buffer for a haploid Number=G field of one value

<!-- check: varies: the last PL value is read from past the buffer and changes between runs -->

**Suggested title:** norm -m+ reads past the end of its buffer when a haploid sample has one value
in a Number=G FORMAT field

`merge_format_numeric()` accepts a record whose Number=G field has one value per sample
(`nvals2==1`, `vcfnorm.c:1877` at 1.25), as htslib gives for a lone `.`. For a sample that isn't
diploid it then copies `lines[i]->n_allele` values (`:1891`,
`for (k=0; k<lines[i]->n_allele; k++) vals[...] = vals2[k]`), whatever `nvals2` is. With two
alleles it reads two values where there is one: for all but the last sample it takes the next
sample's first value, and for the last sample it reads past the values `bcf_get_format_int32()`
fetched, into whatever the reused buffer held before. The result is written as a value: here the
third PL of the joined record, which was 22009 in one run and 21885 in the next, where it should be
missing. With Float fields the same bytes show as tiny numbers such as `5.60519e-45`.

```bash
d=$(mktemp -d); cd "$d"
{
printf '##fileformat=VCFv4.2\n##contig=<ID=1,length=100>\n'
printf '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
printf '##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Likelihoods">\n'
printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n'
printf '1\t10\t.\tG\tA\t.\t.\t.\tGT:PL\t0:0,10\n'
printf '1\t10\t.\tG\tC\t.\t.\t.\tGT:PL\t1:.\n'
} > in.vcf
bcftools --version | head -1
bcftools norm --no-version -m +any in.vcf 2>&1 | grep -v '^#'
```

Observed (bcftools 1.25; the last PL value differs from run to run):

```
bcftools 1.25
1	10	.	G	A,C	.	.	.	GT:PL	2:.,10,21885
Lines   total/split/joined/realigned/mismatch_removed/dup_removed/skipped:	2/0/1/0/0/0/0
Records with case changed:	0
```

Expected: `2:.,10,.` (the second record's one missing value, and nothing past it). Suggested fix:
copy `nvals2` values at most, and treat the rest as missing.
mmvt writes `2:.,10,.` (docs/divergences.md).

Reproduced: **yes** (1.25). Upstream: none (related: #282). Unchanged on develop.

---

## BCF-14: `norm -m + -f --old-rec-tag` crashes when it joins realigned records

**Suggested title:** none; fixed on develop by b4a756d1 (not in a release).

`init_data()` adds the `--old-rec-tag` INFO line with `bcf_hdr_printf(args->out_hdr, ...)`
(`vcfnorm.c:2444` at 1.25), where `out_hdr` is still `args->hdr`, and never calls
`bcf_hdr_sync()` on it; `out_hdr` is then replaced by a synced copy (`:2491`). Realigned records get
the tag through `out_hdr`. When `-m +` joins them, `merge_biallelics_to_multiallelic()` looks each
INFO key up in the unsynced `args->hdr` (`bcf_hdr_id2type(args->hdr, ...)`, `:2148`), which has no
entry for the new tag, and crashes (gdb: SIGSEGV at `vcfnorm.c:2148`). Without `--old-rec-tag`, or
without `-f`, the same join works.

```bash
d=$(mktemp -d); cd "$d"
printf '>1\nTTTTGCACACACAGTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT\n' > ref.fa
{
printf '##fileformat=VCFv4.2\n##contig=<ID=1,length=70>\n'
printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
printf '1\t11\t.\tA\tACA\t.\t.\t.\n'
printf '1\t11\t.\tA\tACACA\t.\t.\t.\n'
} > in.vcf
bcftools --version | head -1
bcftools norm --no-version -m +any -f ref.fa in.vcf 2>&1 | grep -v '^##'; echo "exit ${PIPESTATUS[0]}"
bcftools norm --no-version -m +any -f ref.fa --old-rec-tag OR in.vcf 2>&1 | grep -v '^##'; echo "exit ${PIPESTATUS[0]}"
```

Observed (bcftools 1.25; the second run writes nothing and dies with SIGSEGV):

```
bcftools 1.25
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
1	5	.	G	GCA,GCACA	.	.	.
Lines   total/split/joined/realigned/mismatch_removed/dup_removed/skipped:	2/0/1/2/0/0/0
Records with case changed:	0
exit 0
exit 139
```

Expected: the joined record with the first record's tag, `1	5	.	G	GCA,GCACA	.	.	OR=1|11|A|ACA`,
which mmvt writes (docs/divergences.md).

Reproduced: **yes** (1.25). Upstream: fixed on develop by b4a756d1 (2026-11-20); not reported.

---

## BCF-20: `query -H` with `%LINE` fails and prints nothing

**Suggested title:** query -H fails with "cannot write to standard output" when the format has %LINE

`convert_header()` writes no header for a format with `%LINE` (`convert.c:1723` at 1.25: it
returns at the first `T_LINE`). `query_vcf()` then writes the empty header with
`fwrite(str.s, str.l, 1, out)` and treats the return value 0, which `fwrite` gives for a
zero-length write, as a failure (`vcfquery.c:130`). So `-H` (or `-HH`) with any format that has
`%LINE` exits 255 before printing a record. Suggested fix: skip the write when `str.l` is 0, as
the record loop does (`vcfquery.c:171`).

```bash
d=$(mktemp -d); cd "$d"
{
printf '##fileformat=VCFv4.3\n##contig=<ID=chr1,length=1000>\n'
printf '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\n'
printf 'chr1\t5\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\n'
} > in.vcf
bcftools --version | head -1
bcftools query -f '%POS %LINE' in.vcf; echo "exit $?"
bcftools query -H -f '%POS %LINE' in.vcf; echo "exit $?"
```

Observed (bcftools 1.25):

```
bcftools 1.25
5 chr1	5	.	A	G	.	PASS	.	GT	0/1
exit 0
[query_vcf] Error: cannot write to standard output
exit 255
```

Expected: the record, with no header line (or a header line), and exit 0.

Reproduced: **yes** (1.25). Upstream: none.

---

## BCF-21: `query -s` keeping no sample brings the samples back after an undefined tag

**Suggested title:** query -s with no sample kept prints all samples after a record with an undefined tag

With `-s ^s1,s2` leaving out every sample, `bcftools query` prints no sample, until a record with
a FILTER, INFO or contig the header lacks. htslib then adds a dummy header line and calls
`bcf_hdr_sync()`, which rebuilds the sample list from the header and so undoes the subset: from
that record on, `%LINE` (and `%FORMAT`) print every sample. `bcftools view -s` refuses this case
("Undefined tags in the header, cannot proceed in the sample subset mode", the check behind #470
and #326); `query` has no such check. Suggested fix: the same check in `query`, or keep the subset
through `bcf_hdr_sync()`.

```bash
d=$(mktemp -d); cd "$d"
{
printf '##fileformat=VCFv4.3\n##contig=<ID=chr1,length=1000>\n'
printf '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\n'
printf 'chr1\t5\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\t1/1\n'
printf 'chr1\t6\t.\tA\tG\t.\tq10\t.\tGT\t0/0\t0/1\n'
printf 'chr1\t7\t.\tA\tG\t.\tPASS\t.\tGT\t1/1\t0/0\n'
} > in.vcf
bcftools --version | head -1
bcftools query -s ^s1,s2 -f '%POS [ %SAMPLE=%GT] | %LINE\n' in.vcf 2>&1; echo "exit $?"
bcftools view --no-version -H -s ^s1,s2 in.vcf 2>&1; echo "exit $?"
```

Observed (bcftools 1.25; records 6 and 7 have both samples):

```
bcftools 1.25
[W::vcf_parse_filter] FILTER 'q10' at chr1:6 is not defined in the header
[W::vcf_parse_filter] Missing headers may cause later processing to fail
5  | chr1	5	.	A	G	.	PASS	.
6  | chr1	6	.	A	G	.	q10	.	GT	0/0	0/1
7  | chr1	7	.	A	G	.	PASS	.	GT	1/1	0/0
exit 0
Warn: subsetting has removed all samples
[W::vcf_parse_filter] FILTER 'q10' at chr1:6 is not defined in the header
[W::vcf_parse_filter] Missing headers may cause later processing to fail
Undefined tags in the header, cannot proceed in the sample subset mode.
exit 255
```

Expected: no sample columns in any record (or an error, as from `view`).

Reproduced: **yes** (1.25). Upstream: none; related: #470, #326.

---

## BCF-22: `%_GT_TO_PROB3`, `%_PL_TO_PROB3` and `%_GP_TO_PROB3` fail on VCF without another FORMAT field

**Suggested title:** query %_GT_TO_PROB3 / %_PL_TO_PROB3 / %_GP_TO_PROB3 fail on VCF input ("Error parsing GT tag")

`convert_init()` asks htslib to unpack FORMAT (`max_unpack |= BCF_UN_FMT`) for `%GT`, `%LINE`,
`[%TAG]` and the other FORMAT fields, but not for `T_GT_TO_PROB3`, `T_PL_TO_PROB3` and
`T_GP_TO_PROB3` (`convert.c:1434`). From VCF, htslib then stops parsing before FORMAT
(`vcf.c:4240`), `bcf_get_genotypes()` finds no GT and the handler errors
(`process_gt_to_prob3()`, `convert.c:724`). From BCF, or with any FORMAT field in the format, the
same records print. Suggested fix: add `convert->max_unpack |= BCF_UN_FMT` to the three cases.

```bash
d=$(mktemp -d); cd "$d"
{
printf '##fileformat=VCFv4.3\n##contig=<ID=chr1,length=1000>\n'
printf '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
printf '##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Likelihoods">\n'
printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\n'
printf 'chr1\t5\t.\tA\tG\t.\tPASS\t.\tGT:PL\t0/1:20,0,30\t1/1:90,30,0\n'
} > in.vcf
bcftools --version | head -1
bcftools query -f '%POS%_GT_TO_PROB3\n' in.vcf; echo "exit $?"
bcftools query -f '%POS%_PL_TO_PROB3\n' in.vcf; echo "exit $?"
bcftools query -f '%POS%_GT_TO_PROB3 [%GT]\n' in.vcf; echo "exit $?"
bcftools view -Ob -o in.bcf in.vcf
bcftools query -f '%POS%_GT_TO_PROB3\n' in.bcf; echo "exit $?"
```

Observed (bcftools 1.25):

```
bcftools 1.25
Error parsing GT tag at chr1:5
exit 255
Error parsing PL tag at chr1:5
exit 255
5 0 1 0 0 0 1 0/11/1
exit 0
5 0 1 0 0 0 1
exit 0
```

Expected: `5 0 1 0 0 0 1` from the VCF too.

Reproduced: **yes** (1.25). Upstream: none.

---

## BCF-23: `%_GT_TO_HAP2` at all-haploid sites reads the next sample's GT, and past the GT data

**Suggested title:** query %_GT_TO_HAP2 reads out of bounds when every genotype at a site is haploid

`process_gt_to_hap2()` (`convert.c:1049`) steps through the GT values `fmt_gt->n` at a time and
reads `ptr[1]` for every sample. When every GT at the site is haploid, `n` is 1, so `ptr[1]` is
the next sample's GT, and for the last sample the byte after the GT values: the type byte of the
next FORMAT key (0x11, read as a phased allele 7), or past the record when GT is the last field.
The haploid case `ptr[1]==bcf_int8_vector_end` ("0 -> 0|0") is only reached when some sample at
the site is diploid. Below, three haploid samples `0`, `1`, `0` print `0 1 1 0 0 7` instead of
`0 0 1 1 0 0`. Suggested fix: when `fmt_gt->n == 1`, treat `ptr[1]` as `bcf_int8_vector_end`.

```bash
d=$(mktemp -d); cd "$d"
{
printf '##fileformat=VCFv4.3\n##contig=<ID=chr1,length=1000>\n'
printf '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
printf '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\ts3\n'
printf 'chr1\t5\t.\tA\tG\t.\tPASS\t.\tGT:DP\t0:5\t1:6\t0:7\n'
} > in.vcf
bcftools --version | head -1
bcftools query -f '[%SAMPLE=%GT ]\n' in.vcf
bcftools query -f '%_GT_TO_HAP2\n' in.vcf
bcftools query -s s1 -f '%_GT_TO_HAP2\n' in.vcf
bcftools view -Ob -o in.bcf in.vcf
bcftools query -f '%_GT_TO_HAP2\n' in.bcf
```

Observed (bcftools 1.25):

```
bcftools 1.25
s1=0 s2=1 s3=0 
0 1 1 0 0 7
0 7
0 1 1 0 0 7
```

Expected: `0 0 1 1 0 0`, and `0 0` with `-s s1`.

Reproduced: **yes** (1.25). Upstream: none.

---

## BCF-40: `concat` of VCF to a `.bcf` name writes VCF lines in a BCF file

**Suggested title:** concat -o out.bcf (no -O) on VCF input writes VCF text after a BCF header, exit 0

`main_vcfconcat()` starts with `args->output_type = FT_VCF` (`vcfconcat.c:1008` at 1.25), and only
`-O` changes it. The output is opened with `set_wmode()`, which goes by the name, so `out.bcf` is
opened as compressed BCF and gets a BCF header. But the loop that copies VCF lines without parsing
them is chosen with `!fp->is_bin && args->output_type&FT_VCF && !args->out_fh->idx`
(`vcfconcat.c:646`), which is still true, so `vcf_write_line()` writes the VCF lines into the BGZF
stream after the BCF header. concat exits 0; reading the file fails. `-O z` or `-O v` with a `.bcf`
name does the same. Suggested fix: decide the raw path from the opened file's format
(`args->out_fh->format.format == vcf`), or set `output_type` from the name as `set_wmode()` does.

```bash
d=$(mktemp -d); cd "$d"
{
printf '##fileformat=VCFv4.3\n##contig=<ID=chr1,length=1000>\n'
printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
printf 'chr1\t5\t.\tA\tG\t.\tPASS\t.\n'
} > a.vcf
{ grep '^#' a.vcf; printf 'chr1\t9\t.\tC\tT\t.\tPASS\t.\n'; } > b.vcf
bcftools --version | head -1
bcftools concat -v 0 --no-version a.vcf b.vcf -o out.bcf; echo "exit $?"
gzip -dc out.bcf | head -c 5 | od -An -c
gzip -dc out.bcf | grep -a -o 'chr1.[0-9]*.\..[ACGT].[ACGT]'
bcftools view -H out.bcf; echo "exit $?"
bcftools concat -v 0 --no-version -Ob a.vcf b.vcf -o ok.bcf; echo "exit $?"
bcftools view -H ok.bcf; echo "exit $?"
```

Observed (bcftools 1.25):

```
bcftools 1.25
exit 0
   B   C   F 002 002
chr1	5	.	A	G
chr1	9	.	C	T
Error: BCF read error
exit 9
exit 0
chr1	5	.	A	G	.	PASS	.
chr1	9	.	C	T	.	PASS	.
exit 0
```

Expected: a BCF file, as with `-O b` (the last two commands).

Reproduced: **yes** (1.25). Upstream: none. mmvt writes BCF here (`docs/divergences.md`).

---

## BCF-41: `concat` drops the rest of a file at a record it can't read

**Suggested title:** concat exits 0 having dropped the rest of a file at a VCF record it can't parse

Where `bcftools concat` reads records (BCF output, or BCF input), it loops `while (
bcf_read(fp, hdr, line)==0 )` (`vcfconcat.c:696` at 1.25) and doesn't look at why the loop ended,
so a record `vcf_parse()` refuses (here a POS of `2O`), or a damaged BGZF block, ends that file as
if it were the end: htslib prints its error, concat goes on to the next file and exits 0 without
the rest of this one. VCF to VCF the line is copied (POS is read by `strtol` and only checked for
digits), so the two paths disagree too. bcftools sort writes GT values of `-65` that this loop
then can't read (BCF-04), so it is easy to meet. Fixed on develop (see the upstream check).

```bash
d=$(mktemp -d); cd "$d"
{
printf '##fileformat=VCFv4.3\n##contig=<ID=chr1,length=1000>\n'
printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
printf 'chr1\t5\t.\tA\tG\t.\tPASS\t.\n'
} > a.vcf
{
grep '^#' a.vcf
printf 'chr1\t10\t.\tC\tT\t.\tPASS\t.\n'
printf 'chr1\t2O\t.\tC\tT\t.\tPASS\t.\n'
printf 'chr1\t30\t.\tG\tA\t.\tPASS\t.\n'
} > b.vcf
bcftools --version | head -1
bcftools concat -v 0 --no-version -Ou a.vcf b.vcf -o out.bcf; echo "exit $?"
bcftools view -H out.bcf; echo "exit $?"
bcftools concat -v 0 --no-version -Ov a.vcf b.vcf -o out.vcf; echo "exit $?"
grep -v '^#' out.vcf
# a BCF cut short (its last BGZF block damaged) loses that block in silence too
{ grep '^#' a.vcf; printf 'chr1\t%s\t.\tC\tT\t.\tPASS\t.\n' 10 20 30; } > c.vcf
bcftools view --no-version -Ou c.vcf -o c.bcf
head -c $(( $(stat -c %s c.bcf) - 28 - 5 )) c.bcf > cut.bcf
bcftools concat -v 0 --no-version a.vcf cut.bcf; echo "exit $?"
```

Observed (bcftools 1.25):

```
bcftools 1.25
[E::vcf_parse] Could not parse the position '2O'
exit 0
chr1	5	.	A	G	.	PASS	.
chr1	10	.	C	T	.	PASS	.
exit 0
exit 0
chr1	5	.	A	G	.	PASS	.
chr1	10	.	C	T	.	PASS	.
chr1	2O	.	C	T	.	PASS	.
chr1	30	.	G	A	.	PASS	.
[E::bgzf_read_block] Failed to read BGZF block data at offset 196 expected 130 bytes; hread returned 125
[E::bgzf_read] Read block operation failed with error 4 after 0 of 32 bytes
##fileformat=VCFv4.3
##FILTER=<ID=PASS,Description="All filters passed">
##contig=<ID=chr1,length=1000>
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
chr1	5	.	A	G	.	PASS	.
exit 0
```

Expected: an error and a non-zero exit status, as `bcftools view` gives for the same input.

Reproduced: **yes** (1.25). Upstream: none (fixed on develop). mmvt refuses such a record
(`docs/divergences.md`).

---

## BCF-42: `concat` never refuses records out of order within a contig

**Suggested title:** concat's "chromosome block is not sorted" check never fires: prev_pos is never updated

Both copy loops check `if ( prev_pos > pos ) error("The chromosome block %s is not sorted, ...")`
(`vcfconcat.c:684` and `707` at 1.25), but `prev_pos` is only ever set to -1, when the contig
changes; nothing stores the last position. So the check compares every position with -1, records
out of order within a contig (in one file or across files) pass, and only a negative POS on the
VCF to VCF path is refused (the last command). Suggested fix: `prev_pos = pos` (or `line->pos`)
next to `prev_chr_id = chr_id`. The fix makes concat refuse input it now accepts, so it may want a
warning first.

```bash
d=$(mktemp -d); cd "$d"
{
printf '##fileformat=VCFv4.3\n##contig=<ID=chr1,length=1000>\n'
printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
printf 'chr1\t5\t.\tA\tG\t.\tPASS\t.\n'
} > a.vcf
{
grep '^#' a.vcf
printf 'chr1\t30\t.\tC\tT\t.\tPASS\t.\n'
printf 'chr1\t20\t.\tG\tA\t.\tPASS\t.\n'
} > b.vcf
bcftools --version | head -1
bcftools concat -v 0 --no-version a.vcf b.vcf | grep -v '^#'; echo "exit ${PIPESTATUS[0]}"
bcftools concat -v 0 --no-version b.vcf a.vcf | grep -v '^#'; echo "exit ${PIPESTATUS[0]}"
bcftools concat -v 0 --no-version -Ou a.vcf b.vcf | bcftools view -H; echo "exit ${PIPESTATUS[0]}"
{ grep '^#' a.vcf; printf 'chr1\t-3\t.\tC\tT\t.\tPASS\t.\n'; } > neg.vcf
bcftools concat -v 0 --no-version a.vcf neg.vcf > /dev/null; echo "exit $?"
```

Observed (bcftools 1.25):

```
bcftools 1.25
chr1	5	.	A	G	.	PASS	.
chr1	30	.	C	T	.	PASS	.
chr1	20	.	G	A	.	PASS	.
exit 0
chr1	30	.	C	T	.	PASS	.
chr1	20	.	G	A	.	PASS	.
chr1	5	.	A	G	.	PASS	.
exit 0
chr1	5	.	A	G	.	PASS	.
chr1	30	.	C	T	.	PASS	.
chr1	20	.	G	A	.	PASS	.
exit 0

The chromosome block chr1 is not sorted, consider running with -a.
exit 255
```

Expected: "The chromosome block chr1 is not sorted, consider running with -a." for the first three.

Reproduced: **yes** (1.25). Upstream: none. mmvt copies this to stay byte-identical, and warns
(`docs/divergences.md`).

---

## BCF-50: `ID!~"x"` selects the IDs that match, as `ID~"x"` does

**Suggested title:** filter: ID!~"regex" is not negated and selects the same records as ID~"regex"

`filters_cmp_id()` negates the result for `!=` with `if ( rtok->tok_type==TOK_NE ||
rtok->tok_type==TOK_NE) pass = pass ? 0 : 1;` (`filter.c:771` at 1.25), which names `TOK_NE`
twice where the second should be `TOK_NLIKE`. So `ID!~"rs1"` matches exactly the records
`ID~"rs1"` matches, in every command that takes `-i`/`-e` (`view`, `query`, `filter`, `norm`...),
and `-e 'ID!~"..."'` removes the records it should keep. Other columns are negated (`REF!~"A"`
below). Suggested fix: test `TOK_NLIKE` in the second half of the condition.

```bash
d=$(mktemp -d); cd "$d"
{
printf '##fileformat=VCFv4.3\n##contig=<ID=chr1,length=1000>\n'
printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
printf 'chr1\t10\trs1\tA\tG\t.\tPASS\t.\n'
printf 'chr1\t20\trs2\tC\tT\t.\tPASS\t.\n'
} > in.vcf
bcftools --version | head -1
bcftools query -i 'ID~"rs1"' -f '%ID\n' in.vcf
bcftools query -i 'ID!~"rs1"' -f '%ID\n' in.vcf
bcftools query -i 'REF!~"A"' -f '%ID\n' in.vcf
```

Observed (bcftools 1.25):

```
bcftools 1.25
rs1
rs1
rs2
```

Expected: `rs2` for `ID!~"rs1"`, as for `REF!~"A"`.

Reproduced: **yes** (1.25). Upstream: none. mmvt copies this to stay byte-identical
(`docs/divergences.md`).

---

## BCF-51: functions of a FORMAT field the record lacks use the last record's values

**Suggested title:** filter: SMPL_MAX, COUNT etc. of a FORMAT tag absent from a record use the previous record's values

When a record has no such FORMAT field, `filters_set_format_int()` (and the float and string
setters) set `tok->nvalues = 0` and return (`filter.c:979-983` at 1.25), leaving `tok->nval1` and
`tok->values` as the last record that had the field left them. The per-sample functions read
`nval1` values per sample without looking at `nvalues`: `func_smpl_max()` (`filter.c:1656`, and
the other `SMPL_*`/`s*` functions), `func_count()` for `COUNT(FMT/TAG)` (`filter.c:2088-2094`), and
the binom and fisher tests. So a record without AD gets the previous record's AD maxima and
counts: `-i 'SMPL_MAX(FMT/AD)>6'` selects it, and `query` prints the old numbers. A FORMAT field
present in some records only is common in merged files. Suggested fix: set `tok->nval1 = 0` (or
check `nvalues`) when the field is absent.

```bash
d=$(mktemp -d); cd "$d"
{
printf '##fileformat=VCFv4.3\n##contig=<ID=chr1,length=1000>\n'
printf '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
printf '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">\n'
printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\n'
printf 'chr1\t10\t.\tA\tG\t.\tPASS\t.\tGT:AD\t0/1:5,7\t0/0:9,0\n'
printf 'chr1\t20\t.\tC\tT\t.\tPASS\t.\tGT\t0/1\t1/1\n'
} > in.vcf
bcftools --version | head -1
bcftools query -f '%POS [%AD ] %COUNT(FMT/AD) [ %SMPL_MAX(FMT/AD)]\n' in.vcf
bcftools query -i 'SMPL_MAX(FMT/AD)>6' -f '%POS\n' in.vcf
```

Observed (bcftools 1.25):

```
bcftools 1.25
10 5,7 9,0  4  7 9
20 . .  4  7 9
10
20
```

Expected: at 20, a count of 0 and no maxima, and only 10 selected.

Reproduced: **yes** (1.25). Upstream: none. mmvt does not copy this: an absent field has no
values (`docs/divergences.md`), as its threads could not know the last record's values anyway.

---

## BCF-52: `STR=@file` uses the last record's string when the INFO tag is absent

**Suggested title:** filter: TAG=@file.txt uses the previous record's value when TAG is absent, and segfaults if no record had it

For an INFO tag absent from the record, `filters_set_info()` sets `tok->nvalues =
tok->str_value.l = 0` (`filter.c:504-505` at 1.25) but leaves the string in `str_value.s`.
`filters_cmp_string_hash()`, which compares strings with the names in a file, then reads
`str_value.s` without looking at its length: as one string for a Number=1 tag (`filter.c:648`),
and comma by comma, `while ( *ptr )`, otherwise (`filter.c:656-657`). So a record without the tag
is tested with the last record's value, and before any record had the tag `str_value.s` is NULL
and the second form crashes. Suggested fix: test `str_value.l` before the lookups, as the other
string comparisons do.

```bash
d=$(mktemp -d); cd "$d"
{
printf '##fileformat=VCFv4.3\n##contig=<ID=chr1,length=1000>\n'
printf '##INFO=<ID=S,Number=1,Type=String,Description="One string">\n'
printf '##INFO=<ID=L,Number=.,Type=String,Description="A list">\n'
printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
printf 'chr1\t10\t.\tA\tG\t.\tPASS\tS=x\n'
printf 'chr1\t20\t.\tC\tT\t.\tPASS\t.\n'
printf 'chr1\t30\t.\tG\tA\t.\tPASS\tL=x,y\n'
} > in.vcf
printf 'x\n' > list.txt
bcftools --version | head -1
bcftools query -i 'S=@list.txt' -f '%POS %S\n' in.vcf
bcftools query -i 'L=@list.txt' -f '%POS %L\n' in.vcf; echo "exit $?"
```

Observed (bcftools 1.25, run as `bash repro.sh`; the process ids written PID):

```
bcftools 1.25
10 x
20 .
30 .
repro.sh: line 14: PID Segmentation fault bcftools query -i 'L=@list.txt' -f '%POS %L\n' in.vcf
exit 139
```

Expected: `10 x` for the first, and `30 x,y` for the second.

Reproduced: **yes** (1.25). Upstream: none. mmvt does not copy this: an absent tag has no
values, so it prints `10 x` and `30 x,y` (`docs/divergences.md`).

---

## BCF-53: `%N_PASS(expr)` crashes when the expression reads no FORMAT field

**Suggested title:** query: %N_PASS(expr) segfaults when expr does not use FORMAT fields

`process_npass()` counts the samples that pass with `filter_test(flt,line,&smpl); for (...) if (
smpl[i] ) nsmpl++;` (`convert.c:1185-1187` at 1.25), but `filter_test()` sets `smpl` to NULL
when the expression reads no FORMAT field (`filter.c:4479`). So `%N_PASS(INFO/DP>3)`, or any
expression on INFO or the fixed columns only, dereferences NULL at the first record. Suggested fix:
refuse such an expression when the format is parsed ("N_PASS needs an expression on FORMAT
fields"), or count all samples or none from the site's result.

```bash
d=$(mktemp -d); cd "$d"
{
printf '##fileformat=VCFv4.3\n##contig=<ID=chr1,length=1000>\n'
printf '##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
printf '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\n'
printf 'chr1\t10\t.\tA\tG\t.\tPASS\tDP=5\tGT\t0/1\n'
} > in.vcf
bcftools --version | head -1
bcftools query -f '%POS %N_PASS(GT="het")\n' in.vcf; echo "exit $?"
bcftools query -f '%POS %N_PASS(INFO/DP>3)\n' in.vcf; echo "exit $?"
```

Observed (bcftools 1.25, run as `bash repro.sh`; the process ids written PID):

```
bcftools 1.25
10 1
exit 0
repro.sh: line 11: PID Segmentation fault bcftools query -f '%POS %N_PASS(INFO/DP>3)\n' in.vcf
exit 139
```

Expected: an error naming the problem, or a count.

Reproduced: **yes** (1.25). Upstream: none (related: #1410, closed, `N_PASS` printing -1). mmvt
stops with an error instead (`docs/divergences.md`).

---

## BCF-54: `AC`, `AN`, `AF`, `MAC` and `MAF` crash on a file without samples or INFO/AC, AN

**Suggested title:** filter: AF, MAC, MAF, AC or AN in -i/-e crash with SIGFPE on a sites-only VCF without INFO/AC and AN

When the header lacks INFO/AC or INFO/AN, `filters_cache_AC_stats()` counts alleles from the
genotypes, starting with `int ngt1 = ngt/line->n_sample;` (`filter.c:1488` at 1.25). In a file
with no samples `n_sample` is 0, and the integer division kills bcftools with SIGFPE. So `-i
'AF>0.1'` on a sites-only VCF without AC and AN crashes instead of finding no values (or saying
why). `query` gets there on a file with samples too: vcfquery.c sets the reader's `max_unpack` to
what the format and the expression read (`vcfquery.c:104-110`), and htslib leaves `n_sample` at 0
for a VCF line it reads without FORMAT, so `bcftools query -i 'MAF>0.1' -f '%POS\n'` on a VCF
with genotypes, whose header has INFO/AC and AN, crashes at the first record without them (a
format with a FORMAT field, such as `%POS [%GT]`, reads the genotypes). Suggested fix: return -1
(no values) when `line->n_sample` is 0.

```bash
d=$(mktemp -d); cd "$d"
{
printf '##fileformat=VCFv4.3\n##contig=<ID=chr1,length=1000>\n'
printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
printf 'chr1\t10\t.\tA\tG\t.\tPASS\t.\n'
} > in.vcf
bcftools --version | head -1
bcftools view -H -i 'AF>0.1' in.vcf; echo "exit $?"
bcftools view -H -i 'AC>0' in.vcf; echo "exit $?"
```

Observed (bcftools 1.25, run as `bash repro.sh`; the process ids written PID):

```
bcftools 1.25
repro.sh: line 8: PID Floating point exception bcftools view -H -i 'AF>0.1' in.vcf
exit 136
repro.sh: line 9: PID Floating point exception bcftools view -H -i 'AC>0' in.vcf
exit 136
```

Expected: no records and exit 0, or an error that names the missing AC/AN.

Reproduced: **yes** (1.25). Upstream: none. mmvt stops with an error that says so instead
(`docs/divergences.md`).

---

## BCF-55: comparing two per-sample strings fails an assertion

**Suggested title:** filter: comparing two FORMAT string fields (FMT/A=FMT/B) aborts on an assertion

`cmp_vector_strings()` handles a per-sample string against a site-wide one, but for two
per-sample strings it has only `assert( !atok->nsamples || !btok->nsamples );`
(`filter.c:2979` at 1.25). So `-i 'FMT/A=FMT/B'` aborts at the first record, with a message about
source code rather than the expression (and in a build with `-DNDEBUG` it would go on with the
wrong operands). Suggested fix: an `error()` saying that comparing two FORMAT strings is not
supported, when the expression is compiled.

```bash
d=$(mktemp -d); cd "$d"
{
printf '##fileformat=VCFv4.3\n##contig=<ID=chr1,length=1000>\n'
printf '##FORMAT=<ID=A,Number=1,Type=String,Description="a">\n'
printf '##FORMAT=<ID=B,Number=1,Type=String,Description="b">\n'
printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\n'
printf 'chr1\t10\t.\tA\tG\t.\tPASS\t.\tA:B\tx:x\n'
} > in.vcf
bcftools --version | head -1
bcftools view -H -i 'FMT/A=FMT/B' in.vcf; echo "exit $?"
```

Observed (bcftools 1.25, run as `bash repro.sh`; the process ids written PID):

```
bcftools 1.25
bcftools: filter.c:2979: cmp_vector_strings: Assertion `!atok->nsamples || !btok->nsamples' failed.
repro.sh: line 10: PID Aborted bcftools view -H -i 'FMT/A=FMT/B' in.vcf
exit 134
```

Expected: an error message about the expression, or the comparison sample by sample.

Reproduced: **yes** (1.25). Upstream: none (related: #2314, closed). mmvt stops with an error
that names the comparison (`docs/divergences.md`).

---

## BCF-56: a negative index crashes

**Suggested title:** filter: a negative index such as AF[-1] or FMT/AD[0:-1] segfaults

`parse_idxs()` reads `TAG[-1]` with `strtol`, finds `-1`, which is not a single index `>= 0`, and
goes on to the list form, where `num = -1` is not `>= *nidxs`, so nothing is allocated, and then
writes `(*idxs)[num] = 1` (`filter.c:3101` at 1.25) through a NULL pointer. So `-i 'AF[-1]>0.15'`,
which a user might write for "the last value", crashes while the expression is compiled, for any
tag and in INFO and FORMAT subscripts. Suggested fix: return -1 ("Could not parse the index")
for a negative number, or give `-1` the meaning of the last value.

```bash
d=$(mktemp -d); cd "$d"
{
printf '##fileformat=VCFv4.3\n##contig=<ID=chr1,length=1000>\n'
printf '##INFO=<ID=AF,Number=A,Type=Float,Description="Allele frequency">\n'
printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
printf 'chr1\t10\t.\tA\tG,T\t.\tPASS\tAF=0.1,0.2\n'
} > in.vcf
bcftools --version | head -1
bcftools query -i 'AF[1]>0.15' -f '%POS\n' in.vcf; echo "exit $?"
bcftools query -i 'AF[-1]>0.15' -f '%POS\n' in.vcf; echo "exit $?"
```

Observed (bcftools 1.25, run as `bash repro.sh`; the process ids written PID):

```
bcftools 1.25
10
exit 0
repro.sh: line 10: PID Segmentation fault bcftools query -i 'AF[-1]>0.15' -f '%POS\n' in.vcf
exit 139
```

Expected: an error saying the index can't be read, or `10`.

Reproduced: **yes** (1.25). Upstream: none. mmvt stops with "negative indexes are not supported"
(`docs/divergences.md`).

---

## BCF-57: whether a computed value is per-sample depends on the records before

**Suggested title:** filter: per-sample results depend on earlier records (N_MISSING, arithmetic on FORMAT values)

filter.c decides at run time, not when it compiles the expression, whether a value is
per-sample, and keeps the decision. `N_MISSING` and `F_MISSING` start per-sample, and
`filters_set_nmissing()` makes them site values (`tok->nsamples = 0`, `filter.c:1427` at 1.25)
only after it has read a record with FORMAT/GT: at a record without GT it returns early
(`filter.c:1399-1403`). The result of arithmetic gets its samples from `tok_init_samples()`
(`filter.c:2515`), which `VECTOR_ARITHMETICS` calls only when both operands have values
(`filter.c:2533-2536`), and which sets them only once (`!rtok->nsamples`); `CMP_VECTORS` also
drops samples from its result for good (`filter.c:2820`). So until a record where the operands
have values (for ever, for a value that never has any, such as `INFO/DP[1]*FMT/DP` with a
Number=1 INFO/DP), a value computed from FORMAT fields is compared as a site value, and afterwards
as per-sample, which gives other answers (`!=` against a vector with a missing value, for example),
and a comparison made per-sample once stays per-sample, with no sample passing, after
`N_MISSING` turned into a site value. The same record is selected, or printed with its samples,
or not, depending on the records before it: in the first block, record 20 is printed without
its samples when the file starts with a record without GT; in the second, record 10 passes
because INFO/DP has not yet been seen. Records without GT (or with an INFO tag absent at the
start) are not rare in merged files. Suggested fix: set `nsamples` and `usmpl` of each token when
the expression is compiled, as their operands' are known then.

```bash
d=$(mktemp -d); cd "$d"
h='##fileformat=VCFv4.2\n##contig=<ID=1>\n##INFO=<ID=DP,Number=1,Type=Integer,Description="d">\n##INFO=<ID=AF,Number=A,Type=Float,Description="f">\n##FORMAT=<ID=GT,Number=1,Type=String,Description="g">\n##FORMAT=<ID=DP,Number=1,Type=Integer,Description="d">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\n'
# N_MISSING: the first record has no GT
printf "$h" > a.vcf
printf '1\t10\t.\tA\tC\t.\t.\t.\tDP\t3\t4\n' >> a.vcf
printf '1\t20\t.\tA\tC\t.\t.\t.\tGT:DP\t0/1:3\t0/0:4\n' >> a.vcf
grep -v '^1.10.' a.vcf > b.vcf
bcftools --version | head -1
bcftools query -i 'N_MISSING=0' -f '%POS [%SAMPLE ]\n' a.vcf; echo "exit $?"
bcftools query -i 'N_MISSING=0' -f '%POS [%SAMPLE ]\n' b.vcf; echo "exit $?"
# arithmetic: INFO/DP is absent at the first record
printf "$h" > c.vcf
printf '1\t10\t.\tA\tC,G\t.\t.\tAF=.,0.5\tDP\t3\t4\n' >> c.vcf
printf '1\t20\t.\tA\tC,G\t.\t.\tDP=2;AF=.,0.5\tDP\t3\t4\n' >> c.vcf
printf '1\t30\t.\tA\tC,G\t.\t.\tAF=.,0.5\tDP\t3\t4\n' >> c.vcf
bcftools query -i 'INFO/DP*FMT/DP!=AF' -f '%POS [%SAMPLE ]\n' c.vcf; echo "exit $?"
```

Observed (bcftools 1.25, run as `bash repro.sh`):

```
bcftools 1.25
20 
exit 0
20 A B 
exit 0
10 A B 
20 A B 
exit 0
```

Expected: `20 A B` both times; and 20 alone from c.vcf, as for record 30, which has the same values
as record 10 and is not printed.

Reproduced: **yes** (1.25). Upstream: none. mmvt's `query` copies the arithmetic case: it reads
records through one filter state in order until each value has the samples it keeps, then on all
threads. `view` and `norm` set them when they compile the expression, as bcftools has them once
the value has had values (`docs/divergences.md`). For `N_MISSING` and `F_MISSING` at a record
without FORMAT/GT mmvt stops with an error, since bcftools' answer depends on the records before.

---

## BCF-58: AC, AN, AF, MAC and MAF are an earlier record's when the filter skips records

**Suggested title:** filter: AC/AF/MAF counted from genotypes are reused from an earlier record when records are skipped (view -v snps -i 'MAF>0.1')

`filters_cache_AC_stats()` keeps the counts of the last record it counted and reuses them when
called again for the same record, which it recognises by its address: `if ( CACHED.line==line )`
(`filter.c:1460` at 1.25). The synced reader hands out records from a small set of `bcf1_t`
buffers, so a later record often has the same address. When the filter sees every record, two
consecutive records never share one; but `bcftools view` tests the filter only after `-m`, `-M`,
`-k`, `-n`, `-v` and `-V` have kept the record (`vcfview.c:317-322`), and `query` tests the
expressions of `%N_PASS()` and of the functions only on the records it prints
(`convert.c:1185`, `1204`, `1224`). A record tested after some were skipped can then get the AC,
AN, AF, MAC or MAF of the last record tested. Below, `-v snps` skips the two indels, and the
filter passes record 40 (MAF 0) with the counts of record 10; `query` prints record 40's
`%N_PASS(AC>0)` as 2. `bcftools view -v snps -i 'MAF>0.05'` is a common way to filter, and on a
random file of 200 records with three samples, `-v snps -i 'MAF>0.1'` got 2 of the 103 SNPs wrong. Suggested fix:
reset `flt->cached_site.line` at the start of `filter_test()`, or key the cache by a counter of
tested records.

```bash
d=$(mktemp -d); cd "$d"
{
printf '##fileformat=VCFv4.2\n##contig=<ID=1>\n'
printf '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\n'
printf '1\t10\t.\tA\tC\t.\t.\t.\tGT\t1/1\t0/1\n'
printf '1\t20\t.\tA\tCT\t.\t.\t.\tGT\t0/0\t0/0\n'
printf '1\t30\t.\tA\tCT\t.\t.\t.\tGT\t0/0\t0/0\n'
printf '1\t40\t.\tA\tC\t.\t.\t.\tGT\t0/0\t0/0\n'
printf '1\t50\t.\tA\tC\t.\t.\t.\tGT\t0/0\t0/0\n'
} > in.vcf
bcftools --version | head -1
bcftools query -f '%POS %ALT [%GT ]\n' -i 'MAF>0.1' in.vcf; echo "exit $?"
bcftools view -H -v snps -i 'MAF>0.1' in.vcf | cut -f 1-5,10-; echo "exit $?"
bcftools query -i 'POS=10 || POS=40' -f '%POS %N_PASS(AC>0)\n' in.vcf; echo "exit $?"
```

Observed (bcftools 1.25, run as `bash repro.sh`):

```
bcftools 1.25
10 C 1/1 0/1 
exit 0
1	10	.	A	C	1/1	0/1
1	40	.	A	C	0/0	0/0
exit 0
10 2
40 2
exit 0
```

Expected: record 10 alone from `view`, as from the first `query`; and `40 0`.

Reproduced: **yes** (1.25). Upstream: none (related: #2542, #762). mmvt counts each record's own
and warns, when a filter that counts alleles does not see every record, that bcftools may differ
(`docs/divergences.md`).

---

## BCF-59: `norm -i/-e` naming the `--old-rec-tag` tag crashes

**Suggested title:** norm: -i/-e expression naming the --old-rec-tag tag segfaults (header not synced before filter_init)

`init_data()` adds the `--old-rec-tag` line to the header with `bcf_hdr_printf()`
(`vcfnorm.c:2444` at 1.25) and compiles the filter with `filter_init(args->hdr, ...)` further on
(`vcfnorm.c:2488`). Adding the line can rehash the header's dictionary, and the header is synced
(`bcf_hdr_sync()`) in between only when `-a` is given (`vcfnorm.c:2475`, in the atomize set-up). An
expression that names the tag then makes `filter_init()` read through a stale pointer: bcftools
segfaults before it reads a record. Below, the first command crashes; the same command on the
input with the tag declared works, and leaves the record that has `OLD=x` as it is. With `-a` it
works too.

```bash
d=$(mktemp -d); cd "$d"
printf '>1\nACGTTTTACGTACGTACGTA\n' > ref.fa
{
printf '##fileformat=VCFv4.2\n##contig=<ID=1>\n'
printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
printf '1\t5\t.\tTT\tT\t.\t.\t.\n'
printf '1\t9\t.\tC\tG\t.\t.\tOLD=x\n'
} > in.vcf
sed '2a ##INFO=<ID=OLD,Number=1,Type=String,Description="Old">' in.vcf > declared.vcf
bcftools --version | head -1
bcftools norm -f ref.fa --old-rec-tag OLD -e 'OLD="x"' in.vcf 2>&1 | grep -v '^##'; echo "exit ${PIPESTATUS[0]}"
bcftools norm -f ref.fa --old-rec-tag OLD -e 'OLD="x"' declared.vcf 2>&1 | grep -v '^##'; echo "exit ${PIPESTATUS[0]}"
```

Observed (bcftools 1.25, run as `bash repro.sh`):

```
bcftools 1.25
exit 139
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
1	3	.	GT	G	.	.	OLD=1|5|TT|T
1	9	.	C	G	.	.	OLD=x
Lines   total/split/joined/realigned/mismatch_removed/dup_removed/skipped:	2/0/0/1/0/0/1
Records with case changed:	0
exit 0
```

Expected: the first command gives what the second gives.

Reproduced: **yes** (1.25). Upstream: fixed on develop by b4a756d1 (2026-11-20; with htslib
#2146), not yet released. mmvt compiles the filter against the header with the tag's line, as
bcftools does with `-a` or with the fix, and so gives the expected output (`docs/divergences.md`).

---

## BCF-60: `norm -m` drops fields missing from the header from the records it splits or joins

**Suggested title:** norm -m-/-m+ silently drops INFO/FORMAT fields that are not in the header from split and joined records

htslib reads an INFO or FORMAT field the header lacks with a dummy header line (`Type=String`) that
it adds to the header it reads with (`args->hdr`). `bcftools norm` writes through `args->out_hdr`,
a `bcf_hdr_dup()` made before the first record is read (`vcfnorm.c:2491` at 1.25), which never gets
those lines. `split_multiallelic_to_biallelics()` and `merge_biallelics_to_multiallelic()` build
each new record with `bcf_update_info_*()`, `bcf_update_format_*()` and `bcf_update_genotypes()`
through `args->out_hdr` (`vcfnorm.c:922` to `1434` and `1551` to `2056`), and these return -1 for a
field that header doesn't define (`vcf.c:5687`, `5849`), which norm ignores. So a split or joined
record loses the field (and its GT, when GT is the field missing from the header), with no
message beyond htslib's warning when the field was read; records that are not split or joined keep
it. When every record that uses the name is split or joined, norm exits 0 (below); otherwise VCF
output fails at the first record that keeps it ("Invalid BCF, the INFO tag id=3 is too large") and
BCF output writes it (BCF-03). The same applies to a name the header defines only as the other kind
(an INFO tag used as FORMAT). Suggested fix: make `out_hdr` after reading, or add htslib's lines to
`out_hdr` as they appear (or fail on a -1 from the update calls).

```bash
d=$(mktemp -d); cd "$d"
hdr() {
printf '##fileformat=VCFv4.3\n##FILTER=<ID=PASS,Description="All filters passed">\n'
printf '##contig=<ID=chr1,length=1000>\n'
printf '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n'
}
{ hdr; printf 'chr1\t5\t.\tA\tG,T\t.\tPASS\tXI=4\tGT:XF\t1/2:7\n'; } > split.vcf
{ hdr; printf 'chr1\t9\t.\tC\tT\t.\tPASS\tXI=5\tGT:XF\t0/1:8\n'
       printf 'chr1\t9\t.\tC\tG\t.\tPASS\tXI=6\tGT:XF\t0/1:9\n'; } > join.vcf
bcftools --version | head -1
bcftools norm -m- --no-version split.vcf 2>/dev/null | grep -v '^##'; echo "exit ${PIPESTATUS[0]}"
bcftools norm -m+ --no-version join.vcf 2>/dev/null | grep -v '^##'; echo "exit ${PIPESTATUS[0]}"
# the same with header lines for XI and XF: the fields are kept
decl='##INFO=<ID=XI,Number=1,Type=String,Description="x">\n##FORMAT=<ID=XF,Number=1,Type=String,Description="x">'
sed "4a $decl" split.vcf | bcftools norm -m- --no-version 2>/dev/null | grep -v '^##'
sed "4a $decl" join.vcf | bcftools norm -m+ --no-version 2>/dev/null | grep -v '^##'
```

Observed (bcftools 1.25):

```
bcftools 1.25
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	S1
chr1	5	.	A	G	.	PASS	.	GT	1/0
chr1	5	.	A	T	.	PASS	.	GT	0/1
exit 0
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	S1
chr1	9	.	C	T,G	.	PASS	.	GT	2/1
exit 0
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	S1
chr1	5	.	A	G	.	PASS	XI=4	GT:XF	1/0:7
chr1	5	.	A	T	.	PASS	XI=4	GT:XF	0/1:7
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	S1
chr1	9	.	C	T,G	.	PASS	XI=5	GT:XF	2/1:8
```

Expected: the first two as the last two (`XI=4`, `GT:XF ... :7`), or an error naming the field.

Reproduced: **yes** (1.25). Upstream: none (related: #2639). mmvt copies this to stay
byte-identical, and warns with a count of the fields left out (`docs/undeclared.md`).

---

## BCF-65: `norm -a` writes a Number=A or R String FORMAT value past its bytes

**Suggested title:** norm -a aborts ("realloc(): invalid pointer") or cuts values on a Number=R
String FORMAT field with fewer values than alleles

For FORMAT String fields of Number A and R, `_split_table_set_format()` (`abuf.c:541` at 1.25)
builds each sample's new value in place (`:627-649`), in a `kstring_t` pointed into one buffer for all samples:
`dst.m = nval1_dst + 1; dst.s = src`, where `src` is the sample's `nval1_dst` bytes (`:635-637`).
It writes `.`, `,.` (and `,.` again for Number=R) with `kputc_`/`kputsn_`, then copies fields in
with `copy_string_field()` (`vcfmerge.c:1222`), and asserts that the pointer did not move
(`:647`). Nothing checks that the value fits. A sample whose value is shorter than the field's
width, such as `.` or one value where Number=R wants two, can need more: up to one byte more and the
value runs into the next sample's bytes (which that sample then writes over), so each value comes
out cut short, `.,` for `.,.`, and in the last sample that byte is past the end of the buffer
(valgrind: "Invalid write of size 1" in `copy_string_field`, from `abuf.c:645`), which can crash a
later step (`-a -m -` aborts with "free(): invalid pointer" on such records); more than that and `ks_resize()` (htslib `kstring.h:164`) calls
`realloc()` on the pointer into the buffer. For the first sample that pointer is the buffer's
start, so glibc shrinks the buffer in place and the run goes on with the heap's bookkeeping wrong;
for any other sample glibc aborts. A Number=R String FORMAT field with a missing or short value in
a multi-sample VCF is enough, and `-m -` before `-a` makes such values (a split record's field is
as wide as its longest value).
Suggested fix: build each value in its own `kstring_t` and copy it into a buffer as wide as the
longest new value.

```bash
d=$(mktemp -d); cd "$d"
hdr() {
printf '##fileformat=VCFv4.2\n##contig=<ID=1,length=100>\n'
printf '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
printf '##FORMAT=<ID=XR,Number=R,Type=String,Description="Per allele">\n'
printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n'
}
{ hdr; printf '1\t1\t.\tACG\tTCA\t.\t.\t.\tGT:XR\t0/1:.\t0/1:.\n'; } > cut.vcf
{ hdr; printf '1\t1\t.\tACG\tTCA\t.\t.\t.\tGT:XR\t0/1:a,b\t0/1:abc\n'; } > abort.vcf
bcftools --version | head -1
bcftools norm --no-version -a cut.vcf 2>&1 | grep -v '^##'
sh -c 'bcftools norm --no-version -a abort.vcf > out.vcf 2> err.txt; echo "exit $?"'
grep -v '^##' out.vcf; cat err.txt
```

Observed (bcftools 1.25; `Aborted` is from `sh`):

```
bcftools 1.25
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	S1	S2
1	1	.	A	T	.	.	.	GT:XR	0/1:.,	0/1:.,
1	3	.	G	A	.	.	.	GT:XR	0/1:.,	0/1:.,
Lines   total/split/joined/realigned/mismatch_removed/dup_removed/skipped:	1/0/0/0/0/0/0
Records with case changed:	0
exit 134
realloc(): invalid pointer
Aborted
```

Expected: `0/1:.,.` (REF's value and the ALT's, both missing) in the first run, and in the second
`0/1:a,b` and `0/1:abc,.` with no crash. mmvt copies the cut values, and stops with an error naming
the record and sample where bcftools would realloc (docs/norm_ops.md).

Reproduced: **yes** (1.25). Upstream: none (related: #1503, closed 2021, which added String
fields of Number A and R to `-a`). Unchanged on develop (552ac1d5, `abuf.c:698-714`; read, not run).

---

## BCF-66: `norm -a` adds missing values into AD and QS

**Suggested title:** none; fixed on develop by 9184c42c (not in a release), but for the overflow.

When atoms of several ALTs are the same record, `-a` sums their INFO and FORMAT AD and QS values
(Number=R Integer; `abuf.c:428-434` and `:661-666` at 1.25:
`((int32_t*)dst)[1] += ((int32_t*)src)[j+1]`). A missing value (`INT32_MIN`) or a vector end
(`INT32_MIN+1`, a sample with fewer values) is added as a number, and the sum wraps, so a missing
depth plus 3 is written `-2147483645` and two vector ends make `2`. A sum past `INT32_MAX` wraps
too (signed overflow, undefined in C). The source says so ("the code will fail on missing values
(todo)", `:760`). Any multiallelic record with a shared atom and a missing AD does it.
Suggested fix: skip missing and vector-end values, as develop does, and saturate the sum.

```bash
d=$(mktemp -d); cd "$d"
{
printf '##fileformat=VCFv4.2\n##contig=<ID=1,length=100>\n'
printf '##INFO=<ID=AD,Number=R,Type=Integer,Description="Depth per allele">\n'
printf '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
printf '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Depth per allele">\n'
printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n'
printf '1\t1\t.\tACG\tTCA,TCG\t.\t.\tAD=1,.,3\tGT:AD\t0/1:5,2147483647,7\t1/2:1,2\n'
} > in.vcf
bcftools --version | head -1
bcftools norm --no-version -a in.vcf 2>&1 | grep -v '^##'
```

Observed (bcftools 1.25):

```
bcftools 1.25
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	S1	S2
1	1	.	A	T,*	.	.	AD=1,-2147483645,.	GT:AD	0/1:5,-2147483642,.	1/1:1,-2147483645,.
1	3	.	G	A	.	.	AD=1,.	GT:AD	0/1:5,2147483647	1/0:1,2
Lines   total/split/joined/realigned/mismatch_removed/dup_removed/skipped:	1/0/0/0/0/0/0
Records with case changed:	0
```

Expected: `AD=1,3` at position 1 (the missing value skipped), S1's AD there `5,2147483647` or
missing rather than a wrapped sum, and S2's `1,2`. mmvt copies 1.25 (docs/norm_ops.md).

Reproduced: **yes** (1.25). Upstream: fixed on develop by 9184c42c (2026-12-11, "Do not do
arithmetic on missing values"), which skips missing values; the overflow remains there. Not
reported.

---

## BCF-67: `norm -a` writes past its buffer for haploid Number=G FORMAT fields

**Suggested title:** norm -a corrupts the heap atomizing a biallelic record of haploid samples with
a Number=G FORMAT field when '*' is added

For a numeric Number=G FORMAT field `_split_table_set_format()` sizes its output buffer as
`num_size*nsmpl*(nval1+3)` bytes (`abuf.c:587` at 1.25), `nval1` being the values per sample, and
then writes `3*(1+star_allele)` values per sample (`:682`, `:719`): six when the new record gets a
`*` allele. When every sample is haploid and the record is biallelic, `nval1` is 2, so the buffer
holds five values per sample and the loop writes four bytes per sample past its end. A record whose
ALT is an SNV next to an insertion (`A>CGTC` gives `A>C` and `A>AGTC`, which overlap, so each gets
`*`) is enough; with one sample the four bytes usually land in malloc's slack, with two the heap
is corrupted and glibc aborts before anything is written.
INFO fields have the same gap: `_split_table_set_info()` makes its output buffer as large as the
values fetched (`:370-375`), and with `*` writes one value more, at `:403` for Number=A and `:437`
for Number=R. Buffers are reused and only grow, so this shows only while they are small, at the
first records of a run: valgrind reports "Invalid write of size 4" at `abuf.c:403` for the record
below with `AF=0.5` (Number=A Float) as its only INFO field, and the two bcftools crashes of the
odd set at seeds 587 and 637 of `dev/golden/norm_a.sh` show both kinds of write.
Suggested fix: size both buffers for the values with `*` (`3*(1+star_allele)` per sample for
Number=G, one more value for INFO).

```bash
d=$(mktemp -d); cd "$d"
hdr() {
printf '##fileformat=VCFv4.2\n##contig=<ID=1,length=100>\n'
printf '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
printf '##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Likelihoods">\n'
printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1'
}
{ hdr; printf '\n1\t10\t.\tA\tCGTC\t.\t.\t.\tGT:PL\t1:10,0\n'; } > one.vcf
{ hdr; printf '\tS2\n1\t10\t.\tA\tCGTC\t.\t.\t.\tGT:PL\t1:10,0\t1:20,0\n'; } > two.vcf
bcftools --version | head -1
bcftools norm --no-version -a one.vcf 2>&1 | grep -v '^##'
sh -c 'bcftools norm --no-version -a two.vcf > out.vcf 2> err.txt; echo "exit $?"'
grep -v '^##' out.vcf; cat err.txt
```

Observed (bcftools 1.25; `Aborted` is from `sh`):

```
bcftools 1.25
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	S1
1	10	.	A	AGTC,*	.	.	.	GT:PL	1:10,0,.
1	10	.	A	C,*	.	.	.	GT:PL	1:10,0,.
Lines   total/split/joined/realigned/mismatch_removed/dup_removed/skipped:	1/0/0/0/0/0/0
Records with case changed:	0
exit 134
malloc(): corrupted top size
Aborted
```

Expected: the two records of the first run with S2's `1:20,0,.` added. mmvt writes that
(docs/norm_ops.md).

Reproduced: **yes** (1.25; the INFO case under valgrind only). Upstream: none. Unchanged on
develop (552ac1d5, `abuf.c:654` and `:755`; read, not run).

---

## BCF-70: `query -v` ignores `--regions-overlap` and `--targets-overlap`

**Suggested title:** query -v (--vcf-list) ignores --regions-overlap and --targets-overlap

Without `-v`, `main_vcfquery()` passes the overlap options to the synced reader
(`bcf_sr_set_opt(..., BCF_SR_REGIONS_OVERLAP, regions_overlap)`, `vcfquery.c:398`, and the targets
one at `:404`). The `-v` loop (`vcfquery.c:429-441`) makes a new reader for each listed file and
sets its regions and targets without either call, so htslib's defaults apply: `1` (record) for
regions and `0` (POS) for targets, whatever was asked. A `-r` query with `--regions-overlap pos`
then also prints records that start before the region (a `<DEL>` here), and `--targets-overlap
record` is not applied. Suggested fix: the two `bcf_sr_set_opt()` calls in the loop too.

```bash
d=$(mktemp -d); cd "$d"
printf '##fileformat=VCFv4.2\n##contig=<ID=1,length=1000>\n##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n1\t100\t.\tA\t<DEL>\t.\t.\tEND=200\n1\t150\t.\tC\tG\t.\t.\t.\n' > a.vcf
bgzip a.vcf && tabix a.vcf.gz
echo a.vcf.gz > list.txt
bcftools query -f '%POS %END\n' -r 1:150 --regions-overlap pos a.vcf.gz
echo ---
bcftools query -f '%POS %END\n' -r 1:150 --regions-overlap pos -v list.txt
echo ---
bcftools query -f '%POS %END\n' -t 1:150 --targets-overlap record -v list.txt
```

Observed (bcftools 1.25):

```
150 150
---
100 200
150 150
---
150 150
```

Expected: `150 150` alone each time (the first command), as without `-v`.

Reproduced: **yes** (1.25). Upstream: none. mmvt copies it (tests/synced.rs,
`bcf_70_a_vcf_list_takes_no_overlap_options`).

---

## BCF-71: `concat -a -r` defaults to `--regions-overlap 0`; the usage says 1

**Suggested title:** concat --regions-overlap defaults to 0 (POS), though the usage says the default is 1

The usage (`vcfconcat.c:994` at 1.25) gives `[1]` as the default of `--regions-overlap`, as the
other commands have it, but `args->regions_overlap` comes from `calloc` (`vcfconcat.c:1005`) and
is set only by the option (`:1085`), so `bcf_sr_set_opt(..., BCF_SR_REGIONS_OVERLAP, 0)` runs
(`:170`): `concat -a -r` takes records by POS, and a `<DEL>` that starts before the region and
covers it is left out. Suggested fix: `args->regions_overlap = 1` next to the other defaults (or
`[0]` in the usage, if POS is meant).

```bash
d=$(mktemp -d); cd "$d"
printf '##fileformat=VCFv4.2\n##contig=<ID=1,length=1000>\n##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n1\t100\t.\tA\t<DEL>\t.\t.\tEND=200\n1\t150\t.\tC\tG\t.\t.\t.\n' > a.vcf
bgzip a.vcf && tabix a.vcf.gz && cp a.vcf.gz b.vcf.gz && tabix b.vcf.gz
bcftools concat 2>&1 | grep regions-overlap
bcftools concat -a -D -r 1:150 a.vcf.gz b.vcf.gz 2>/dev/null | grep -v '^#'
echo ---
bcftools concat -a -D -r 1:150 --regions-overlap 1 a.vcf.gz b.vcf.gz 2>/dev/null | grep -v '^#'
```

Observed (bcftools 1.25):

```
       --regions-overlap 0|1|2    Include if POS in the region (0), record overlaps (1), variant overlaps (2) [1]
1	150	.	C	G	.	.	.
---
1	100	.	A	<DEL>	.	.	END=200
1	150	.	C	G	.	.	.
```

Expected: Both commands print both records, as the usage promises for the default.

Reproduced: **yes** (1.25). Upstream: none. mmvt copies it, so that its output matches
(tests/synced.rs, `bcf_71_concat_regions_overlap_defaults_to_pos`).

---

## BCF-72: `query --disable-automatic-newline` takes an argument

**Suggested title:** query --disable-automatic-newline is declared with a required argument and swallows the next option

The long option is declared `{"disable-automatic-newline",required_argument,NULL,'N'}`
(`vcfquery.c:281` at 1.25), but `-N` (`"...:uN"` in the short options) takes none and the usage
lists none. So `--disable-automatic-newline -f FMT FILE` reads `-f` as its argument, then `FMT`
as a file, and fails "Missing the --format option"; `--disable-automatic-newline=anything`
works. Suggested fix: `no_argument` (done on develop by 63b86261).

```bash
d=$(mktemp -d); cd "$d"
printf '##fileformat=VCFv4.2\n##contig=<ID=1,length=1000>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n1\t5\t.\tC\tA\t.\t.\t.\n1\t7\t.\tG\tA\t.\t.\t.\n' > a.vcf
bcftools query -N -f '%POS,' a.vcf; echo " exit $?"
bcftools query --disable-automatic-newline -f '%POS,' a.vcf 2>&1; echo "exit $?"
bcftools query --disable-automatic-newline=yes -f '%POS,' a.vcf; echo " exit $?"
```

Observed (bcftools 1.25):

```
5,7, exit 0
Error: Missing the --format option
exit 255
5,7, exit 0
```

Expected: The second command prints `5,7,` like the first.

Reproduced: **yes** (1.25). Upstream: fixed on develop by 63b86261 (2026-12-23), not in a
release. mmvt takes it as a flag (tests/synced.rs, `bcf_72_disable_automatic_newline_takes_no_value`).

---

## BCF-73: a record at POS 0 is in every target on its sequence

**Suggested title:** -t/-T: a record at POS 0 passes any target on its chromosome (and fails any ^target)

A record at POS 0 has `pos` -1, and the targets check in `next_line()` asks
`bcf_sr_regions_overlap(targets, chr, -1, ...)`. In `_bcf_sr_regions_overlap()`
(`synced_bcf_reader.c:2203` at htslib 1.25) a start below the previous one counts as a seek: the
regions are sought back to the sequence's first and `reg->start = reg->end = -1` (`:2219`). The
loop that advances while `reg->end < start` then never runs (`-1 < -1` is false), and `reg->start
<= end` (`:2233`) is true for -1, so the record "overlaps" whatever targets the sequence has, and
`^` excludes it. Records at POS 0 are invalid but tolerated everywhere else (tabix warns
"Coordinate <= 0"), and they show up in converted data. Suggested fix: return -1 when `end < 0`
(or check against the first region after the seek).

```bash
d=$(mktemp -d); cd "$d"
printf '##fileformat=VCFv4.2\n##contig=<ID=1,length=1000>\n##contig=<ID=2,length=1000>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n1\t0\t.\tN\tA\t.\t.\t.\n1\t5\t.\tC\tA\t.\t.\t.\n2\t0\t.\tN\tA\t.\t.\t.\n' > a.vcf
bcftools view -H -t 1:500-600 a.vcf; echo "exit $?"
echo ---
bcftools view -H -t ^1:500-600 a.vcf
echo ---
bcftools query -f '%CHROM:%POS\n' -t 1:500-600 a.vcf
```

Observed (bcftools 1.25):

```
1	0	.	N	A	.	.	.
exit 0
---
1	5	.	C	A	.	.	.
2	0	.	N	A	.	.	.
---
1:0
```

Expected: Nothing for `-t 1:500-600` (exit 0), and both chr1 records for `^1:500-600`.

Reproduced: **yes** (1.25). Upstream: none. mmvt copies it in `view -t` and in `query -t`
(tests/synced.rs, `bcf_73_a_record_at_pos_0_is_in_every_target_on_its_sequence`).

---

## BCF-74: `%TBCSQ` reads missing values as bits, and past its list

**Suggested title:** query %TBCSQ prints a consequence for a missing FORMAT/BCSQ, and reads past the INFO/BCSQ list

`process_tbcsq()` (`convert.c:488` at 1.25) reads each FORMAT/BCSQ value as an unsigned integer
of its BCF type and prints `csq->str[(j*30+i)/2]` for every set bit (`convert.c:543` and `:553`),
skipping only zero. htslib's missing value (int8 0x80) and vector-end padding (0x81) are not
skipped, so a sample with `BCSQ=.` gets the fourth consequence on its second haplotype (bit 7),
and a sample with fewer values than another gets bit 0 of the next value (consequence 15k). And
nothing checks the index against `csq->n`, the number of INFO/BCSQ consequences: a bit past the
list reads past the `str` array (whatever an earlier record left there, or unallocated memory).
In our runs that printed nothing, bytes of freed memory, or crashed with a segmentation fault
(one sample with two values, the others padded, and four consequences); the block below shows the deterministic half.
Suggested fix: skip `bcf_int*_missing` and `bcf_int*_vector_end` values, and bits whose index is
`>= csq->n`.

```bash
d=$(mktemp -d); cd "$d"
printf '##fileformat=VCFv4.2\n##contig=<ID=1,length=1000>\n##INFO=<ID=BCSQ,Number=.,Type=String,Description="Consequences">\n##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n##FORMAT=<ID=BCSQ,Number=.,Type=Integer,Description="Bitmask">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\n1\t10\t.\tA\tG\t.\t.\tBCSQ=c1,c2,c3,c4\tGT:BCSQ\t0|0:.\t0|1:2\t1|0:1\n' > a.vcf
bcftools query -f '[%SAMPLE %GT %BCSQ %TBCSQ\n]' a.vcf
```

Observed (bcftools 1.25):

```
A 0|0 . .	c4
B 0|1 2 .	c1
C 1|0 1 c1	.
```

Expected: no line for sample A: a missing bitmask has no consequences, so `%TBCSQ` prints
nothing and convert.c leaves the sample out.

Reproduced: **yes** (1.25; the read past the list: undefined, its outputs varied). Upstream:
none; related: #1539 (a bitmask problem in `csq` itself). mmvt copies the bits (tests/synced.rs,
`bcf_74_tbcsq_counts_a_missing_value_as_bits`) and prints a consequence past the list as empty.

---

## BCF-75: an assertion in `bcf_sr_sort_next` when targets drop one record of a pair

**Suggested title:** Several files with -t: assertion `j<=reader->nbuffer' when targets drop one of two records at a position

With several readers, `next_line()` checks targets only on each reader's first buffered record at
the position (`synced_bcf_reader.c:1244-1276` at htslib 1.25) and shifts it out when it fails.
`bcf_sr_sort_next()` pairs all the records at the position once (`bcf_sr_sort.c:689`, keyed by
chromosome and position) and hands out the rows on later calls. Here the insertions pass
`^1:102` by length and are paired and printed first; the deletions, paired with each other, come
to the front next, fail the targets check and are shifted out, and the cached row then points at
a record that is gone: `assert( j<=reader->nbuffer )` (`bcf_sr_sort.c:714`). Any command that
reads several files with targets can hit it (`query`, `isec`, `merge`, `stats`) when records at
one position differ in length and `--targets-overlap` is 1 or 2. Suggested fix: apply targets to
every record at the position before sorting (or reset the sort when a record is shifted out).

```bash
d=$(mktemp -d); cd "$d"
h='##fileformat=VCFv4.2\n##contig=<ID=1,length=1000>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
printf "$h"'1\t100\t.\tG\tGC\t.\t.\t.\n1\t100\t.\tGATAC\tG\t.\t.\t.\n' > a.vcf
printf "$h"'1\t100\t.\tG\tGT\t.\t.\t.\n1\t100\t.\tGATAC\tA\t.\t.\t.\n' > b.vcf
bgzip a.vcf && tabix a.vcf.gz && bgzip b.vcf && tabix b.vcf.gz
bcftools query -f '%POS %REF %ALT\n' -t ^1:102 --targets-overlap pos a.vcf.gz b.vcf.gz; echo "exit $?"
bcftools query -f '%POS %REF %ALT\n' -t ^1:102 --targets-overlap record a.vcf.gz b.vcf.gz 2>&1 | head -1
```

Observed (bcftools 1.25):

```
100 G GC
100 GATAC G
exit 0
bcftools: bcf_sr_sort.c:714: bcf_sr_sort_next: Assertion `j<=reader->nbuffer' failed.
```

Expected: `100 G GC` (the first file's insertion) for the second command too, and no assertion.

Reproduced: **yes** (1.25). Upstream: none; related: #1222 (closed 2020: the same assertion from
`stats -R`). mmvt stops with an error that says so (tests/synced.rs,
`bcf_75_a_paired_record_dropped_by_targets_is_an_error`).

---

## BCF-85: `--write-index` on BGZF VCF indexes a sequence that comes back twice

**Suggested title:** On-the-fly VCF indexing accepts a chromosome that comes back, and region queries then miss its later records

For a BGZF VCF, `vcf_write()` (`vcf.c:4711` at htslib 1.25) numbers each record's sequence with
`hts_idx_tbi_name()` (`hts.c:2749`), which starts a new number, and appends the name to the index,
whenever the contig differs from the last record's; it never looks at the names added before. So
records on chr1, chr2, chr1 go to sequences 0, 1 and 2, `hts_idx_push()`'s "Chromosome blocks not
continuous" check (`hts.c:2692`, which looks for bins already made for the sequence) never fires,
and the index lists chr1 twice. `bcftools view --write-index` (and every other command that writes
an index) succeeds; a region query looks up the first chr1 only and silently misses the records
after chr2, and `bcftools index` and `tabix` refuse the same file. BCF output refuses it, since BCF
numbers sequences as the header does. Suggested fix: have `hts_idx_tbi_name()` return a name's
earlier number when it comes back (a hash of the names, or a flag per header contig), so that
`hts_idx_push()` reports the error as it does for BCF.

```bash
d=$(mktemp -d); cd "$d"
{
printf '##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n##contig=<ID=chr2,length=1000>\n'
printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
printf 'chr1\t300\t.\tA\tC\t.\t.\t.\n'
printf 'chr2\t200\t.\tA\tC\t.\t.\t.\n'
printf 'chr1\t400\t.\tA\tC\t.\t.\t.\n'
} > in.vcf
bcftools --version | head -1
bcftools view --no-version -Oz -o out.vcf.gz --write-index in.vcf; echo "exit $?"
bcftools index -s out.vcf.gz
bcftools view -H -r chr1 out.vcf.gz
bcftools view --no-version -Oz -o out2.vcf.gz in.vcf
bcftools index out2.vcf.gz; echo "exit $?"
bcftools view --no-version -Ob -o out.bcf --write-index in.vcf; echo "exit $?"
```

Observed (bcftools 1.25; the index counts one record on chr1, and `-r chr1` finds only chr1:300):

```
bcftools 1.25
exit 0
chr1	1000	1
chr2	1000	1
chr1	300	.	A	C	.	.	.
[E::hts_idx_push] Chromosome blocks not continuous
index: failed to create index for "out2.vcf.gz"
exit 255
[E::hts_idx_push] Chromosome blocks not continuous
[main_vcfview] Error: cannot write to out.bcf
exit 255
```

Expected: `--write-index` refuses the VCF as it refuses the BCF ("Chromosome blocks not
continuous"), or at least writes an index that finds chr1:400.

Reproduced: **yes** (1.25). Upstream: none (related: htslib#1292, #1412). mmvt copies the index
byte for byte, as the contract asks, and warns that the sequence comes back and what a query will
miss (`docs/index.md`). Test: `bcf_85_a_contig_that_comes_back_is_indexed_twice_with_a_warning`.
