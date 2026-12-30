# bcftools norm bug reproductions

Reproductions for the findings in `notes/bcftools_review.md` (BCF-01 to BCF-07). BCF-01 and BCF-02
are written so that they can be pasted into a comment on
https://github.com/samtools/bcftools/issues/2216. BCF-03 to BCF-07 were found on 2026-12-29, while
porting htslib's BCF reading and writing and checking mmvt's reader against `bcftools view` and
`bcftools query`. BCF-20 to BCF-23 were found the same day, while porting `bcftools query` to
`mmvt query` and fuzzing it against bcftools 1.25 (docs/query.md). None of them has been posted
upstream; this file is the record.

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

**Upstream check, BCF-20 to BCF-23** (issues and PRs of samtools/bcftools, searched 2026-12-29
with `gh search` for "query print-header LINE", "query -H %LINE", "cannot write to standard
output", "query sample subset", "Undefined tags in the header, cannot proceed in the sample subset
mode", "GT_TO_PROB3", "PL_TO_PROB3", "prob3", "Error parsing GT tag", "GT_TO_HAP2", "_GT_TO_HAP",
"hap2"). None of the four is reported. Related to BCF-21: #470 and #326 (closed: `view -s`
refusing undefined tags in sample subset mode, the refusal query lacks).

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
| BCF-20 | `query -H` with `%LINE` fails ("cannot write to standard output") and prints nothing | yes | yes (low) | none |
| BCF-21 | `query -s` keeping no sample brings the samples back after an undefined tag | yes | yes (low) | related: #470, #326 |
| BCF-22 | `query` `%_GT_TO_PROB3`/`%_PL_TO_PROB3`/`%_GP_TO_PROB3` fail on VCF without another FORMAT field | yes | yes | none |
| BCF-23 | `query` `%_GT_TO_HAP2` at all-haploid sites reads the next sample's GT, and past the GT data | yes | yes | none |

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
