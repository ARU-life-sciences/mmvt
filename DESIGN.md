# mmvt design

mmvt is the mm* family's VCF crate: a library with a command. The brief is the hub note of
2026-12-28 (from "tools"): write VCF 4.3 with a header and records, normalise against the reference
as `bcftools norm -f` does, write BGZF through mm-io, and index. Its first user is mmhap; later
ones are stratte's insertion events, apples/haplotype-windows and tidypopgen input.

## Decisions (2026-12-28)

- Name **mmvt**. GitHub remote: **ARU-life-sciences/mmvt** (public). House layout:
  library first, the command behind the `cli` feature, edition 2024, MSRV 1.88, MIT, family CI.
- **The contract.** What mmvt writes passes `bcftools view` unchanged. `mmvt norm` matches
  `bcftools norm -f` byte for byte. The oracle is **bcftools 1.25** (decided 2026-12-28; first
  written against 1.24, then ported). 1.25 changed `norm`: a new left shift, letter case kept as
  given (`-c c`/`-c C` to change it), multiallelic records with a symbolic ALT and records with a
  breakend left alone, `<DUP>` sized by `rlen` (END too). Its AC/AN recalculation only runs for
  `-m` and `-c s`, which mmvt doesn't offer. There is no 1.25 module on the farm, so the harnesses
  take the binary from `BCFTOOLS`. bcftools 1.20 differs from both (IUPAC codes, `<DUP>`; see
  docs/divergences.md).
- **Indexing is mmbt's.** mmbt adds `index -p vcf` (tabix's VCF preset, .tbi and .csi). mmvt v1
  writes BGZF and leaves the index to `mmbt index` or `tabix -p vcf`. Once mmbt has a public push
  API, the Writer can index while it writes.
- **Reading VCF/BCF is later.** v1 reads VCF text only to normalise it; there is no record parser
  for users. BCF is refused.
- **Bugs in bcftools are reproduced, and warned about.** An unsized `<DEL>`
  (docs/divergences.md) is moved to position 1; mmvt does the same and counts it. The report for
  upstream is drafted in `ISSUES.md` (not posted).

## How normalisation works

`norm.rs` ports bcftools 1.25's `realign()`, `realign_left()`, `realign_left_shift()`,
`set_allele_case()` and `normalize_line()` (vcfnorm.c) with the htslib pieces they rely on:
`bcf_set_variant_type`, `get_rlen` (vcf.c) and the IUPAC table. The allele case (`-c c`/`-c C`)
is set after realignment on every record written, in place in the output line. The port works
on the text of a line, not on a parsed record:

- `Cols::split` finds the column boundaries; only POS, REF, ALT and INFO are looked at.
- A record that doesn't move is copied as it is. One that moves gets new POS, REF and ALT, and its
  INFO/END is rewritten in place. Every other byte is copied.
- Header facts that change the answer (is END an Integer? SVLEN? FORMAT/LEN?) are read once
  (`Facts::from_header`), the way htslib's header dictionary decides them.
- The reference is mmft's `Indexed` (shared `Arc`), each thread with its own `Fetcher`. The
  normaliser remembers the last CHROM's index entry, so a lookup per record is one comparison.

## The parallel pipeline (`run.rs`, `par.rs`)

1. `VcfText` reads the header, then hands out chunks of whole lines (1 MiB; `--chunk-bytes`).
   gzip, BGZF and zstd are decoded by mmft on its own threads.
2. `par::ordered_map` sends chunks to worker threads, each with a `Normaliser` (`fork()` shares
   the reference). At most 4 × threads chunks are in flight, so memory stays flat. Results come
   back in input order. The first error, in input order, stops the run.
3. The sink puts normalised records through `SiteBuffer` (bcftools' sort buffer, ported: bubble
   back within a site window, flush on CHROM change or when the window has passed), then to a
   128 KiB `BufWriter` or mm-io's parallel BGZF writer.

The sort buffer runs on one thread, but it only moves byte ranges in pooled buffers.

## The writer (`header.rs`, `record.rs`, `num.rs`, `writer.rs`)

- `Header` writes lines in htslib's order (`##fileformat`, `##FILTER=<ID=PASS>` second, the rest
  in the order given, the provenance line last). It checks definitions as htslib would read them,
  and `std_info`/`std_format`/`std_alt` give the VCF specification's own definitions by name.
- `Record` formats values as htslib does: integers with itoa, floats with a port of htslib's
  `kputd` (so `0.1` is `0.1` and `1e-05` is `1e-05`), missing values as `.`, GT with `/` or `|`.
- `Writer` checks that header contig lengths match the reference, normalises each record when
  given a reference, and sorts with the same `SiteBuffer`.

## Testing

- `tests/golden.rs`: bcftools 1.25 outputs kept in `tests/data` (`edge`: one record per edge case,
  under -c e, w, x, c and C; `gen5`, `gen2bad`: generated). Each runs at 1 and 3 threads with 4 KiB chunks. The writer must
  regenerate `gen5` and `gen2bad` byte for byte.
- `tests/cli.rs`: exit codes, messages, stdin, BGZF output, the provenance line, a closed pipe.
- `dev/golden/run.sh`: the farm-scale check against bcftools itself, on genomes and VCFs from
  `tests/common/synth.rs` (repeats up to 400 bp, N runs, IUPAC codes, soft masking, SVs, single
  and mate breakends, gVCF, lowercase alleles, bad REF): -c e/w/x/wx/c/C/wc/xC, -w 0/10/50/1000,
  1 and 4 threads, BGZF in and out, stdin, and `bcftools view` of the writer's output.
  Seeds 1 to 2000 against bcftools 1.25: 142,070 checks, 0 differences.
- `dev/bench/run.sh`: timings against bcftools 1.25 on a real genome.

## BCF (2026-12-29)

This replaces "BCF is refused" above. `src/bcf/` ports what htslib 1.25 does with BCF 2.2, so that
`mmvt norm` reads and writes BCF as bcftools does and the Writer can write BCF:

- `header.rs` builds the dictionaries as `bcf_hdr_parse` does (`IDX=`, PASS, duplicates);
  `record.rs` is a checked, typed view of a record borrowing its bytes (`bcf_record_check`, the
  read-time fixes); `format.rs` is `vcf_format`; `encode.rs` is `vcf_parse` and `bcf_write`'s
  encoding, plus the patching `bcf_update_alleles_str`/`bcf_update_info_int32` do for norm;
  `read.rs` hands out chunks of whole records; `write.rs` writes the header and BGZF blocks as
  htslib does (mm-io's parallel writer for the records).
- **norm on BCF works on text.** Each record is formatted to the VCF line htslib would write and
  normalised by the same `Normaliser` (given the record's `rlen`), so there is one normaliser.
  For BCF out, records it leaves alone keep their bytes and changed ones are patched (alleles, END,
  rlen), as htslib changes them; VCF in, BCF out encodes the normalised line.
- **The typed view is the reader's.** `BcfRecord` is meant as the BCF backend of a VCF record
  reader: it gives every column without allocating, and `parse_mut` gives what htslib sees.
- **Tags without header lines are an error for BCF** rather than invented, since the header has
  been written by then (bcftools norm writes unreadable BCF there; notes/bcftools_review.md BCF-03).
- **`mmvt view`** (conversion only) earns its place as the way to get htslib's formatting of any
  VCF and as the encoder's test hook; filtering and regions stay out.
- Tests: `tests/data/bcf` and golden tests; `dev/golden/bcf.sh` against bcftools (seeds 1 to 2000,
  plain, bad, rich, VCFv4.4); `examples/fuzz_bcf.rs`. docs/bcf.md lists what matches and what not.
