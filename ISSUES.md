# Upstream bcftools issues

Problems in bcftools ([samtools/bcftools](https://github.com/samtools/bcftools)) found while
writing mmvt. They can't be fixed in this repository; each section is written to be filed upstream
as is, and says what mmvt does in the meantime. None has been posted.

The repros are checked with the bug-repro checker: `notes/bcftools_repros.md` holds them with their
verbatim output, and `notes/bcftools_review.md` the review they come from.

BCF-03 to BCF-07 (htslib's BCF and VCF writing, and `bcftools query`) are kept as reproductions only,
each with its cause in the source, a suggested fix and the upstream search, in
`notes/bcftools_repros.md`; they have no issue drafts here.

---

## 1. norm moves a `<DEL>` with no END or SVLEN to position 1

**Where to file:** a comment on [#2216](https://github.com/samtools/bcftools/issues/2216) (closed
2026-10-16; its last reply asks to "shout if not" fixed). **Status:** not posted. **Tested:**
bcftools 1.25 (tag commit 09795cc2d3f9275e0ac2d0b44d837855b8aceee2, htslib 1.25) and 1.24. develop
at 552ac1d550ecdb465a554a3303a59d3969922a93 (2026-12-27) has the same code at the lines cited (read,
not run): rebuild develop and rerun the repro before posting. Post with
`gh issue comment 2216 -R samtools/bcftools --body-file BODY.md`, BODY.md being the text between
the rules below.

**What mmvt does:** follows bcftools 1.25: writes what bcftools writes, to stay byte-identical,
counts such records (`Stats::unsized_sv`) and warns: `N <DEL> records of unknown length (no END or
SVLEN) were moved to the start of their sequence, as bcftools 1.25 moves them; give them END or
SVLEN`. The case is a fixture, `del_unsized_to_pos1` in `tests/data/edge`.

---

> [!NOTE]
> 🤖 Drafted with Claude Opus 5.5.

Thanks for the `<DUP>` fixes. On 1.25 (09795cc) the remaining case from this issue still happens: a
`<DEL>` with neither END nor SVLEN is moved to position 1, as described in the comment of
2026-10-12. 106d06eb and 398ee081 fixed `<DUP>` (a `<DUP>` with `SVLEN=.` is now left alone) and
multiallelic records, but there is no guard for a `<DEL>` whose `rlen` is 1.

With no END and no SVLEN, htslib sets `rlen` to the length of REF, so `sv_len` is -1 and passes the
`!sv_len` check
([vcfnorm.c#L798-L800](https://github.com/samtools/bcftools/blob/09795cc2d3f9275e0ac2d0b44d837855b8aceee2/vcfnorm.c#L798-L800)).
The `<DEL>` is expanded to REF's first base
([#L816](https://github.com/samtools/bcftools/blob/09795cc2d3f9275e0ac2d0b44d837855b8aceee2/vcfnorm.c#L816)),
so both alleles are the same base, and the duplicate-allele check skips symbolic alleles. After the
suffix trim both alleles are empty, and in `realign_left_shift()` an empty allele matches every
base, so the shift runs to the start of the sequence
([#L554](https://github.com/samtools/bcftools/blob/09795cc2d3f9275e0ac2d0b44d837855b8aceee2/vcfnorm.c#L554)).
When the record moves further than `-w`, the output is unsorted and can't be indexed.

**Repro**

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

```text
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

**Expected:** `del_no_length` left at position 2500, as `dup_svlen_missing` now is.

**Possible fix:** return `ERR_SYMBOLIC` when a `<DEL>`'s `rlen` is 1 (its length on the reference
is unknown), as for `sv_len == 0`, perhaps with a warning that the record has no END or SVLEN.

---
