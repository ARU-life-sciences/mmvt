# bcftools norm bug reproductions

Reproductions for the findings in `notes/bcftools_review.md` (BCF-01 to BCF-05). BCF-01 and BCF-02
are written so that they can be pasted into a comment on
https://github.com/samtools/bcftools/issues/2216; BCF-03 to BCF-05 (htslib's BCF and VCF writing,
found 2026-12-29) have not been checked against upstream issues yet.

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

## Summary

| ID | bug | reproduced | suggest an issue | upstream |
|----|-----|------------|------------------|----------|
| BCF-01 | `<DEL>` with neither END nor SVLEN moved to position 1 (1.24, 1.25) | yes | comment on #2216 | **#2216** (closed) |
| BCF-02 | `<DUP>` with `SVLEN=.` moved to position 1 (1.24 only) | yes | no (fixed in 1.25) | related: #2601, #2602 |
| BCF-03 | `norm -Ob` with a tag missing from the header writes unreadable BCF, exit 0 | yes | yes (not searched upstream yet) | not searched |
| BCF-04 | a GT a sample leaves out is written `-65` (`/-65` from VCFv4.4) | yes | yes (not searched upstream yet) | not searched |
| BCF-05 | an empty String FORMAT field is written as a NUL byte | yes | maybe, with BCF-04 | not searched |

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

`bcftools view -Ob` refuses a record with an INFO or FORMAT tag missing from the header (`bcf_write`:
"Unchecked error"). `bcftools norm -Ob` writes it and exits 0; the BCF can't be read back.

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

Reproduced: **yes** (1.25).

---

## BCF-04: a GT a sample leaves out is written `-65`

**Suggested title:** GT of a sample with dropped trailing fields is written as -65

Sample `s1` has `7` under `DP:GT` (trailing fields may be dropped). htslib stores the left-out GT
as `bcf_int32_missing` (int8 `0x80`) and formats it as allele -65. From BCF before VCFv4.4 the
phasing update hides it; from VCFv4.4 it is `/-65` either way. htslib can't read the result.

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

Reproduced: **yes** (1.25).

---

## BCF-05: an empty String FORMAT field is written as a NUL byte

**Suggested title:** empty FORMAT string written to VCF as a NUL byte

`0/1:` under `GT:FT` leaves FT empty: the first sample's FT is written as a NUL byte (`^@`), the
last sample's (at the end of the line) as `.`.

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

Reproduced: **yes** (1.25).
