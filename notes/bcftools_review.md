# bcftools norm: findings while reproducing it in mmvt

mmvt reproduces `bcftools norm -f` 1.25 byte for byte. These are the bcftools behaviours found
while porting `vcfnorm.c`: first 1.24 (tag commit fb9f0f78), then 1.25 (tag commit 09795cc2),
which mmvt now follows. Repros: `notes/bcftools_repros.md`. Issue draft: `ISSUES.md`.

| ID | finding | category | severity | evidence | mmvt |
|---|---|---|---|---|---|
| BCF-01 | a `<DEL>` with neither END nor SVLEN is moved to position 1 of its sequence (1.24, 1.25; develop by code) | bug: wrong output | medium | Confirmed | reproduces it, counts it (`Stats::unsized_sv`), warns |
| BCF-02 | a `<DUP>` with `SVLEN=.` is moved to position 1 (1.24 only; fixed in 1.25 by 106d06eb) | bug: wrong output | medium | Confirmed | follows 1.25: leaves it (edge record `dup_svlen_missing_kept`) |

## BCF-01

`realign()` takes the deletion length from `line->rlen` (`vcfnorm.c:798` at 1.25). With no END and
no SVLEN, htslib sets `rlen` to the length of REF, 1, so `sv_len` is -1 and the `!sv_len` guard
(`:800`) doesn't catch it. The `<DEL>` is expanded to REF's first base (`:816`), so REF and ALT are
the same base. The duplicate-allele check (`:844`) runs only on non-symbolic alleles. The suffix
trim then empties both alleles and `realign_left_shift()` (`:541`) shifts them: an empty allele
matches every reference base, so the loop at `:554` runs to position 1, reading the reference back
to the start of the sequence in blocks of up to 64 kb. The record is written at position 1 with the
sequence's first base as REF. If it moved further than `-w`, the output is unsorted and `bcftools
index` fails.

This is the case left over in samtools/bcftools#2216 (closed 2026-10-16, "I believe this should be
now fixed in the github. Please shout if not."). The commits that closed it fixed `<DUP>`
(106d06eb, e57a6c67) and skipped unsafe multiallelic records (398ee081); none of them guards a
`<DEL>` whose `rlen` is 1. 1.25 still moves it; develop (552ac1d5, 2026-12-27) has the same code
at these lines (read, not run).

## BCF-02

In 1.24, `<DUP>` takes its length from `bcf_get_info_int32(..., "SVLEN", ...)` when it returns one
value (`vcfnorm.c:701` at 1.24). `SVLEN=.` is one value, `bcf_int32_missing` (INT32_MIN), which is
negative, so the `<DUP>` goes down the `<DEL>` path with `rlen` = 1 and ends at position 1 as in
BCF-01. 1.25 takes `sv_len = line->rlen - 1` instead (106d06eb), which is 0 here, so the record is
left as it is. No report needed.

## bcftools 1.25 changes that mmvt ported

Not bugs, but 1.25 writes different output from 1.24 for some input (mmvt follows 1.25; the list
of what mmvt copies is in docs/divergences.md):
- a new left shift (`realign_left_shift`, from davmlaw's linear-time realignment) that pads only one
  base, and keeps the input's letter case unless `-c c` or `-c C` is given;
- multiallelic records with any symbolic ALT (gVCF `C,<*>` too) are left as they are, as are
  records with any breakend ALT;
- `<DUP>` takes its length from `rlen`, so a `<DUP>` with END but no SVLEN is realigned;
- stderr gains a `Records with case changed:` line (mmvt's summary: `N with letter case changed`);
- AC and AN are recalculated from GT (`--no-update` to turn off), but only when records are merged
  (`-m +`, `merge_biallelics_to_multiallelic`) or REF is fixed (`-c s`, `fix_ref`), neither of
  which mmvt offers; plain `norm -f` leaves them.
