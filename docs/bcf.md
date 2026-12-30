# BCF in mmvt

mmvt reads and writes BCF 2.2 as htslib 1.25 does. `mmvt norm` on a BCF writes what `bcftools norm
-f REF --no-version` writes on it, VCF or BCF, and BCF output is what bcftools writes after
decompression. `mmvt view` converts between VCF and BCF as `bcftools view --no-version` does.

## The command

- **Input** is sniffed after decompression: a file that starts with `BCF\2\2` is BCF (BGZF, the
  level-0 BGZF that `-O u` writes, or raw), anything else is VCF. Other BCF versions are refused,
  as htslib refuses them.
- **Output** follows bcftools' rules for `-O` and the `-o` name:

  | `-o` name | `-O` | writes |
  |---|---|---|
  | `*.bcf` | `u` | BCF in level-0 BGZF |
  | `*.bcf` | anything else, or none | BCF, compressed (`b0`..`b9` set the level) |
  | `*.vcf` | any | plain VCF |
  | `*.vcf.gz`, `*.vcf.bgz` | any | BGZF VCF |
  | other, or stdout | `v`, `z`, `b`, `u` | that type; a digit alone means plain VCF |
  | other, or stdout | none | plain VCF (stdout) or by the name (`.gz`, `.bgz` BGZF) |

  BCF levels are htslib's (`-O b6` is libdeflate level 7, as in htslib's table). `-O u5` is an
  error, as bcftools makes it. `-O z -o x.vcf` writes plain VCF, as bcftools does.
- **`mmvt view [-o OUT] [-O v|z|b|u] [FILE]`** converts: every record is read and written
  again as htslib does, so VCF to VCF gives htslib's formatting. It exists so that any VCF or BCF
  can be turned into what bcftools would write, and it is the test hook for the encoder and
  formatter (`dev/golden/bcf.sh`). Its subsetting and filtering options are in docs/view.md.
- `mmvt norm` adds its `##mm=` provenance line to a BCF header too (`--no-provenance` to leave it
  out). Index BCF with `bcftools index` (`.csi`); mmbt will index BCF later.

## The library

```rust,ignore
use mmvt::bcf::{BcfReader, BcfRecord, format_record, records};

let mut r = BcfReader::open("calls.bcf".as_ref(), 4, 1 << 20)?;
let hdr = r.header().dup()?; // the dictionary htslib builds when it reads this header
let mut line = Vec::new();
while let Some(mut chunk) = r.next_chunk()? {
    // whole records; parse_mut applies what htslib changes as it reads
    let lens: Vec<usize> = records(&chunk).map(|x| x.len()).collect();
    let mut at = 0;
    for len in lens {
        let rec = BcfRecord::parse_mut(&mut chunk[at..at + len], &hdr)?;
        at += len;
        line.clear();
        format_record(&rec, &hdr, &mut line)?; // the VCF line bcftools view writes
    }
}
```

- `BcfHeader::parse(text)` builds the dictionaries as `bcf_hdr_parse` does: FILTER, INFO and
  FORMAT names share one numbering with `PASS` as 0, contigs have their own, `IDX=` attributes are
  followed (gaps allowed), duplicates dropped, conflicts refused. `dup()` re-reads the header as
  `bcf_hdr_dup` does (bcftools works on such a copy). `to_text(true)` is the BCF header text (with
  `IDX=`), `meta_text(false)` the VCF one.
- `BcfRecord::parse(raw, &hdr)` checks a record as `bcf_record_check` does and gives a typed view:
  `rid`, `pos` (0-based), `rlen`, `qual`, `id`, `alleles()`, `filters()`, `info()` (key and
  `Values`) and `format()` (`FormatField`, one `Values` per sample). `Values` tells missing values
  and vector-end padding apart (`Int::Missing`, `Int::End`, `Float::…`); `gt_allele` splits a GT
  value into allele and phasing. `parse_mut` first applies htslib's read-time changes (below).
- `format_record(&rec, &hdr, &mut out)` is `vcf_format`. `Encoder::encode(&hdr, line, &mut out)`
  is `vcf_parse` followed by `bcf_write`'s encoding.
- `Writer` writes BCF when the name ends in `.bcf` or `WriterOpts::bcf` is `Some(true)`, from
  `Record`s or VCF lines, normalised or not. `normalise_file` and `convert_file` take
  `NormOpts::bcf` (`None`: from the name).

The reader is single-threaded and hands out chunks; the command parses, formats and normalises
chunks on all threads and writes BGZF on all threads.

To read a BCF's values, use `mmvt::Reader` rather than this module: it opens BCF as it opens VCF
(sniffed), with the same API, typed values and genotype matrix, on several threads, giving what it
gives for the VCF `bcftools view` writes from the BCF (docs/reader.md, "Reading BCF").

## htslib behaviour copied

- **Reading.** `bcf_hdr_read` (the header text up to its NUL), `bcf_record_check` (types, sizes,
  keys within the dictionary, contig numbers, `n_allele`/`n_info`/`n_fmt`), and the changes htslib
  makes to a record it reads: a missing `n_fmt` byte restored, `rlen` set from `get_rlen`, and
  before VCFv4.4 the first allele of every GT marked phased like the rest (`updatephasing`), which
  also turns a left-out GT into `.`.
- **Writing.** `vcf_parse`: integers in the smallest type that holds the vector (int8 down to -120,
  int16 to -32760), out-of-range values as missing (silently: htslib warns once), floats through
  `strtod` (`inf`, `nan`, `1e40` as inf), GT with htslib's phasing rules (VCFv4.4 prefix phasing
  too), samples' vectors padded with vector-end, strings padded with NULs to the longest (one byte
  more for fields after the first, as htslib counts), a repeated FORMAT key dropped, an empty field
  at the end of the line read as left out. BGZF as htslib writes it: the header in its own blocks,
  records in full 0xff00-byte blocks, the EOF block.
- **Formatting** (`vcf_format`): floats as `kputd`, GT as `bcf_format_gt` (VCFv4.4 prefix phasing),
  missing and vector-end values, Flags, empty alleles as `.`, FORMAT `.` with no fields.
- **`bcftools norm` on BCF.** Records norm leaves alone keep their bytes (after the read-time changes
  above). Records it changes are written as `bcf_update_alleles_str` and `bcf_update_info_int32`
  write them: alleles re-encoded, INFO/END rewritten when the record moved or its REF length
  changed, an empty FILTER then written as `0x00`, `rlen` recomputed.

## Where mmvt differs

- **Names missing from the header.** A VCF record may use a contig, FILTER, INFO or FORMAT name
  that its header doesn't define. htslib then adds a line for it to the header it holds in memory
  (`##contig=<ID=chr2>`, `##FILTER=<ID=q5,Description="Dummy">`, `##INFO=<ID=XX,Number=1,
  Type=String,Description="Dummy">`, the same for FORMAT) and reads the record with it, but the
  header it has already written lacks the line. `bcftools view` to VCF writes such records; to BCF
  it fails; `bcftools norm -O b` writes BCF that can't be read back (BCF-03); `bcftools norm` to VCF
  fails at the first record that needs the line. mmvt reads such records as htslib does and warns,
  naming each line once with the record that first needed it:
  - **BCF output gets the lines the records written use**, after the input's own and before mmvt's
    `##mm=` line, so bcftools reads it back. From plain `view` and `norm -f` it is the BCF
    `bcftools view -O u` and `norm -O u` write from the VCF with those lines added
    (`dev/golden/undeclared.sh`); every command and option is in docs/undeclared.md (a line no
    record written uses is left out). There is no first pass over the input: a
    BCF file (`-o x.bcf`) has its header written again at the end when lines were added (the file
    is copied once, and only then). BCF to stdout holds the first 32 chunks of input (32 MiB) back;
    a name first used after them is an error that says to write to a file or add the line.
  - **VCF output** keeps the input's header, as bcftools does: `view` writes what `bcftools view`
    writes, with every option, and `norm` copies the header and writes every record where bcftools
    fails.
  - The library's `Writer` still refuses a name its `Header` lacks (it builds the header itself).
    `bcf::LiveHeader` is the piece that adds the lines, for callers that encode VCF text.
- **INFO/END whose value doesn't change.** When norm changes a record and its END keeps its value,
  htslib re-encodes END in its smallest type; mmvt keeps the bytes. They are the same bytes for BCF
  from htslib or mmvt, which store END in its smallest type already.
- **Compressed bytes.** BGZF blocks are compressed by mm-io's libdeflate (1.27); htslib uses the
  system's (1.10 on the farm). The two gave the same bytes in all but 68 of 56,085 compressed
  outputs compared (dev/golden/bcf.sh, seeds 1 to 2000); after decompression every output is the
  same. `-O u` is byte for byte the same.
- **Errors** have mmvt's messages and exit status 1; the cases are htslib's (a record that fails
  `bcf_record_check`, a sample count that is not the header's, BCF cut short).

## htslib bugs mmvt copies

mmvt writes what htslib writes, so these reach mmvt's output too (details and repros in
notes/bcftools_review.md and notes/bcftools_repros.md):

- A GT that a sample leaves out (`7` under `DP:GT`) is written `-65` in VCF before VCFv4.4 when the
  input is VCF (`mmvt view`; `mmvt norm` copies the input text instead), and `/-65` from VCFv4.4 VCF
  or BCF. htslib can't read either (BCF-04).
- An empty String FORMAT field is written to VCF as a NUL byte, unless it ends the line (BCF-05).

## Tests

- `tests/golden.rs` (cargo test): tests/data/bcf, made by dev/golden/bcf_fixtures.sh with bcftools
  1.25, at 1 and 3 threads: BCF in to VCF and BCF, VCF in to BCF, `view` both ways, the Writer's BCF.
  Unit tests compare record bytes with `bcftools view -Ou`; `tests/cli.rs` covers pipes and names.
- `dev/golden/undeclared.sh` against bcftools on the same generated sets with a third of their
  contig, FILTER, INFO and FORMAT lines dropped (mmvt's output from that, against bcftools on it
  with htslib's lines written in by `undeclared.py`, which follows vcf.c and not mmvt). Seeds 1 to
  400 against bcftools 1.25 (2026-12-29): 31,340 checks, 0 differ, 8,822 header lines assumed; 636
  checks skipped where bcftools can't read back what it wrote itself (BCF-04, BCF-05).
- `dev/golden/bcf.sh` against bcftools itself on generated data (plain, `--bad`, `--rich` with
  many types and numbers, 0 to 40 samples, edge values, and the rich sets read as VCFv4.4). Seeds
  1 to 2000 against bcftools 1.25 (2026-12-29): 616,804 checks, 0 differ.
- `examples/fuzz_bcf.rs`: corrupt and truncated BCF, header text and VCF lines; no panic, hang or
  huge allocation in 16,000,000 inputs.
