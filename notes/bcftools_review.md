# bcftools norm: findings while reproducing it in mmvt

mmvt reproduces `bcftools norm -f` 1.25 byte for byte. These are the bcftools behaviours found
while porting `vcfnorm.c`: first 1.24 (tag commit fb9f0f78), then 1.25 (tag commit 09795cc2),
which mmvt now follows. BCF-03 to BCF-05 were found while porting htslib 1.25's BCF reading and
writing (`vcf_parse`, `vcf_format`, `bcf_write`; see docs/bcf.md), and BCF-06 and BCF-07 while
checking mmvt's reader against `bcftools query` (docs/reader.md), BCF-08 and BCF-09 while porting
`view -r/-R` (docs/regions.md), and BCF-10 and BCF-11 while porting `bcftools view`'s subsetting and
filtering (docs/view.md). None has been posted upstream. Repros: `notes/bcftools_repros.md`. Issue draft: `ISSUES.md`.

| ID | finding | category | severity | evidence | mmvt |
|---|---|---|---|---|---|
| BCF-01 | a `<DEL>` with neither END nor SVLEN is moved to position 1 of its sequence (1.24, 1.25; develop by code) | bug: wrong output | medium | Confirmed | reproduces it, counts it (`Stats::unsized_sv`), warns |
| BCF-02 | a `<DUP>` with `SVLEN=.` is moved to position 1 (1.24 only; fixed in 1.25 by 106d06eb) | bug: wrong output | medium | Confirmed | follows 1.25: leaves it (edge record `dup_svlen_missing_kept`) |
| BCF-03 | `norm -Ob/-Ou` with an INFO or FORMAT tag missing from the header exits 0 and writes BCF that htslib can't read (`view -Ob` refuses the same input) | bug: corrupt output | medium | Confirmed | refuses it: exit 1, naming the tag and record |
| BCF-04 | a GT a sample leaves out is written `-65` in VCF (VCF in, before VCFv4.4; `/-65` from VCFv4.4 VCF or BCF), which htslib can't read back; needs GT after another field, which VCF forbids | bug: wrong output | low | Confirmed | `view` and BCF reading reproduce it; `norm` on VCF copies the input text |
| BCF-05 | an empty String FORMAT field is written to VCF as a NUL byte (and read as missing when it ends the line, empty elsewhere) | bug: wrong output | low | Confirmed | reproduces it (`view`, BCF in) |
| BCF-06 | `query -f '[...]'` leaves out a whole sample when one of its FORMAT String values is empty | bug: data loss | low | Confirmed | the reader gives the sample, with an empty value |
| BCF-07 | `query` `%GT` and `%TGT` leave out VCFv4.4's leading phase (`\|0/1` prints `0/1`) | bug: wrong output | low | Confirmed | `Genotypes` keeps the phase, as `view` does |
| BCF-08 | tabix ends a `<DEL>` sized by SVLEN at `POS + \|SVLEN\| - 1`, one base before htslib's `rlen`, so `view -r` at its last base finds it in BCF but not in VCF.gz (`tbx_parse1`; develop by code) | bug: wrong output | low | Confirmed | copies it: VCF.gz candidates from tabix's extent (`bcf_08_svlen_extent_differs_between_vcf_and_bcf`) |
| BCF-09 | `view -r ''` or `-r ','` crashes with a segmentation fault: the string path of `bcf_sr_regions_init` lacks the empty check the file path has | bug: crash | low | Confirmed | an error, exit 1 (docs/divergences.md) |
| BCF-10 | `view -s LIST -g het\|hom\|miss` reads as many samples as the input has from the subset record, past the samples kept, so records are kept or dropped on other bytes | bug: wrong output, out-of-bounds read | medium | Confirmed | reads the samples kept (docs/divergences.md) |
| BCF-11 | `view -s LIST -A` removes the unseen allele with the input's header, reads genotypes past the samples kept and stops ("Problem updating genotypes") | bug: wrong error, out-of-bounds read | low | Confirmed | removes it from the samples kept (docs/divergences.md) |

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

## BCF-03

`vcf_parse_info()` gives an undefined INFO tag a temporary dictionary entry (`assuming
Type=String`) but the header already written to the output doesn't have it. `bcf_write()` checks
`v->errcode` and refuses such a record (`Unchecked error (2 Tag not defined in header)`, `vcf.c:2601`),
which is what `bcftools view -Ob` reports. `bcftools norm` writes through `bcf_write()` too, but it
buffers every record with `bcf_dup()` (`vcfnorm.c:2605`), and `bcf_copy()` clears the copy
(`bcf_clear()` zeroes `errcode`, `vcf.c:1912`) and never copies the error code, so the write
succeeds: the BCF holds an INFO key of 2 in a dictionary of two entries and
`bcf_record_check()` rejects it on reading (`Invalid INFO id 2`). An undefined FORMAT tag does the same. VCF output fails cleanly
(`vcf_format`: "the INFO tag id=2 is too large"). mmvt's encoder refuses the record ("INFO XX is
not in the header, which BCF needs"), so `mmvt norm -O b` fails where bcftools succeeds.

## BCF-04

`vcf_parse_format_fill5()` fills a field a sample leaves out (`DP:GT` with sample `7`) with
`bcf_int32_missing` as the first GT value, where a written `.` is 0 (allele missing, unphased).
`bcf_enc_vint()` stores it as int8 `0x80`, and `bcf_format_gt()` formats it as an allele:
`(0x80 >> 1) - 1` = -65. Reading the record from BCF before VCFv4.4 hides it: `bcf_record_check()`
→ `updatephasing` sets bit 0, which turns `0x80` into `0x81`, vector end, written `.`. From
VCFv4.4 there is no such update and the phasing prefix adds a `/`. Either way htslib can't read
the VCF it wrote ("Couldn't read GT data"). The same happens to an empty GT at the end of a line
(`9:0/1:` with `GT` last), which is read as left out (BCF-05). mmvt writes what htslib writes; a
fix would be `x[0] = 0` in fill5's GT branch, as for an empty field.

## BCF-05

An empty String field (`0/1:` under `GT:FT`, not at the end of the line) is stored as one NUL
byte, and `vcf_format()` copies that byte into the VCF line (`0/1:^@`); htslib then refuses the
VCF ("Unexpected character found in FORMAT fields"). The same field at the end of the line is read
as left out and written `.`, because `vcf_parse_format_fill5()` stops at the end of the line
before reading it. Empty Integer fields are missing either way; an empty Float field becomes 0
(with an "Extreme FORMAT value" warning) except at the end of the line, where it is missing. mmvt
reads and writes all of these as htslib does.

## BCF-06

Inside `[...]`, `convert_line()` drops everything printed for a sample when a handler adds nothing
(`convert.c:1863` at 1.25, a hack meant for `%TBCSQ`). An empty FORMAT String adds nothing
(`process_format()` → `bcf_fmt_array()`, which stops at the NUL), so the sample disappears, its GT
with it.

## BCF-07

`process_gt()` and `process_complete_format()` (`convert.c:436`, `:371`) format GT with
`bcf_format_gt()`, not `bcf_format_gt_v2()`, which htslib's `vcf_format()` uses and documents as
the one that "supports vcf4.4 and prefixed phasing"; `process_tgt()` writes separators only between
alleles. `bcftools view` keeps `|0/1`, `query` prints `0/1`.

## BCF-10

`subset_vcf()` (`vcfview.c:366` at 1.25) loops `for (i=0; i<bcf_hdr_nsamples(args->hdr); i++)
bcf_gt_type(gt_fmt, i, ...)` after `bcf_subset()` has cut the record down to the samples kept: the
loop uses the input header's sample count, not the record's (`line->n_sample`), so with `-s` it
reads GT values past the kept samples, from the next FORMAT field or past the record. A record whose
kept samples are all 0/0 passes `-g het` (and fails `-g ^het`) when the bytes after them look like a
het genotype. Fix: loop to `line->n_sample`.

## BCF-11

`-a` trims with `args->hsub ? args->hsub : args->hdr` (`vcfview.c:446`), but `-A` calls
`bcf_remove_allele_set(args->hdr, line, rm_set)` (`vcfview.c:457`), with the input header. htslib
reads the genotypes with `bcf_get_genotypes(header, ...)`, sized by the header's sample count, so
after `-s` it reads past the samples kept, finds an allele index from other bytes and stops with
"Problem updating genotypes" (or, by chance, rewrites the record with the input's sample count).
Fix: pass `args->hsub ? args->hsub : args->hdr`, as for `-a`.
