# mmvt design

mmvt is the mm* family's VCF crate: a library with a command. The brief is the hub note of
2026-12-28 (from "tools"): write VCF 4.3 with a header and records, normalise against the reference
as `bcftools norm -f` does, write BGZF through mm-io, and index. Its first user is mmhap; later
ones are stratte's insertion events, apples/haplotype-windows and tidypopgen input.

## Decisions (2026-12-28)

- Name **mmvt**. GitHub remote under **ARU-life-sciences** (not created yet). House layout:
  library first, the command behind the `cli` feature, edition 2024, MSRV 1.88, MIT, family CI.
- **The contract.** What mmvt writes passes `bcftools view` unchanged. `mmvt norm` matches
  `bcftools norm -f` byte for byte. The oracle is **bcftools 1.24**, not 1.20: they differ (IUPAC
  codes, `<DUP>` realignment; see docs/divergences.md).
- **1.24, not 1.25 (open question).** bcftools 1.25 (2026-10-27) changed `norm`: a new left
  shift, letter case kept as given (`-c c`/`-c C` to change it), multiallelic records with a
  symbolic ALT and records with a breakend left alone, `<DUP>` sized from END too, AC/AN
  recalculated. 1.24 is the newest bcftools installed here, as the family follows installed
  versions (mmft: samtools 1.20). Moving to 1.25 is a port of those changes plus new fixtures
  (`notes/bcftools_review.md`).
- **Indexing is mmbt's.** mmbt adds `index -p vcf` (tabix's VCF preset, .tbi and .csi). mmvt v1
  writes BGZF and leaves the index to `mmbt index` or `tabix -p vcf`. Once mmbt has a public push
  API, the Writer can index while it writes.
- **Reading VCF/BCF is later.** v1 reads VCF text only to normalise it; there is no record parser
  for users. BCF is refused.
- **Bugs in bcftools are reproduced, and warned about.** The unsized `<DEL>`/`<DUP>` case
  (docs/divergences.md) moves records to position 1; mmvt does the same and counts it.

## How normalisation works

`norm.rs` ports bcftools 1.24's `realign()` and `normalize_line()` (vcfnorm.c) with the htslib
pieces they rely on: `bcf_set_variant_type`, `get_rlen` (vcf.c) and the IUPAC table. The port works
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

- `tests/golden.rs`: bcftools 1.24 outputs kept in `tests/data` (`edge`: one record per edge case;
  `gen5`, `gen2bad`: generated). Each runs at 1 and 3 threads with 4 KiB chunks. The writer must
  regenerate `gen5` and `gen2bad` byte for byte.
- `tests/cli.rs`: exit codes, messages, stdin, BGZF output, the provenance line, a closed pipe.
- `dev/golden/run.sh`: the farm-scale check against bcftools itself, on genomes and VCFs from
  `tests/common/synth.rs` (repeats, N runs, IUPAC codes, soft masking, SVs, BND, gVCF, bad REF):
  -c e/w/x/wx, -w 0/10/50/1000, 1 and 4 threads, BGZF in and out, stdin, and `bcftools view` of
  the writer's output. Seeds 1 to 2000: 95,320 checks, 0 differences.
- `dev/bench/run.sh`: timings against bcftools 1.24 on a real genome.
