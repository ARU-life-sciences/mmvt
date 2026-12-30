# Indexes: writing a CSI or tabix index with the output

`mmvt view`, `norm`, `sort` and `concat` take `-W`/`--write-index[=csi|tbi]`, as their bcftools 1.25
counterparts do, and write the index while the output is written, with no second pass over the file.
The index is the one bcftools writes, byte for byte: htslib 1.25's on-the-fly indexing
(`bcf_idx_init`, `hts_idx_push`, `hts_idx_save`), ported. In the library, `WriterOpts::write_index`
does the same for `Writer::create`, and `mmvt::index::IndexBuilder` builds an index from any
records' positions and virtual offsets.

## The command

```sh
mmvt view -Oz -o calls.vcf.gz -W in.vcf               # calls.vcf.gz + calls.vcf.gz.csi
mmvt view -Oz -o calls.vcf.gz --write-index=tbi in.vcf # calls.vcf.gz + calls.vcf.gz.tbi
mmvt sort -Ob -o sorted.bcf -W in.vcf.gz               # sorted.bcf + sorted.bcf.csi
mmvt norm -f ref.fa -Oz -o 'n.vcf.gz##idx##n.csi' -W in.vcf
```

The names and formats are bcftools': `-W` alone (or `=csi`) writes `OUT.csi`; `=tbi` writes a tabix
index `OUT.tbi` for BGZF VCF, while BCF always gets a CSI (`OUT.csi`, even when asked for tbi). A
name with `##idx##` in `-o` writes the data to the part before it and the index to the part after
it, a tabix index when that ends in `.tbi` (for VCF), else the format asked for. As getopt reads
it, `-W` takes its format attached (`-Wtbi`, `-W=tbi`, `--write-index=tbi`): `-W tbi` reads `tbi`
as the input file.

The CSI has bcftools' parameters: a minimum interval of 2^14 bases and a depth from the longest
contig in the header (`##contig` lengths), deep enough for it plus 256 bases. For VCF the depth is
at least 6 levels (2^32 bases), for BCF it is the least that holds the longest contig. A contig
longer than 2^29 bases can't be held in a tabix index: as in bcftools, the record that reaches past
2^29 is an error. Records past the longest contig's length can be too (`Region 600000000..600000001
cannot be stored in a csi index with these parameters`).

An index entry runs from POS to the record's end as htslib reckons it (`rlen`): INFO/END, else
SVLEN for symbolic alleles, else FORMAT/LEN for `<*>` and `<NON_REF>`, else the length of REF. That
is the extent `view -r` overlaps (docs/regions.md). It is the `rlen` bcftools has in memory, which
the VCF text written need not give: a BCF record keeps the one it was read with, and a record whose
samples go (`view -G`, `-s`; `concat -G`) keeps the one worked out with them. `concat -a` reads the
records with their samples, so with `-G` a gVCF block keeps the end its FORMAT/LEN gave, while plain
`concat -G` reads only a VCF line's first eight columns and indexes by REF (the data are the same).

## What is refused

As bcftools, mmvt indexes only BGZF output to a file, sorted. Where bcftools finds out once it has
started, mmvt refuses before anything is written:

- **Standard output** (no `-o`, or `-o -`): "--write-index needs an output file (-o), not stdout",
  exit status 2. bcftools says "failed to initialise index for (null)", exit 255.
- **Output that would not be BGZF** (`-O v`, `-O u`, or a name without `.gz`/`.bcf` and no `-O`):
  "--write-index needs compressed output (-O z or -O b)", exit status 2. bcftools creates the file,
  then says "Indexing is only supported on BGZF-compressed files", exit 255. `mmvt sort` refuses
  before sorting (`bcftools sort` sorts, then fails, leaving its temporary directory).
- **`concat --naive`/`--naive-force`**: "cannot --write-index in the --naive mode", as bcftools
  (exit status 2 here, 255 there).
- An unknown format (`-W=bai`) is a bad command line (exit 2; bcftools: "Unsupported index format",
  255).

Unsorted records are found as they are written, as in htslib, with its message: `cannot index
OUT.csi: Unsorted positions on sequence #1: 300 followed by 200` (exit status 1, 255 in bcftools).
The output file is left as far as it got, and no index is written, as bcftools leaves them.

**A contig that comes back** after records of other contigs (chr1, chr2, chr1) is BCF-85
(notes/bcftools_repros.md). bcftools 1.25 refuses it for BCF ("Chromosome blocks not continuous"),
and so does mmvt. For BGZF VCF, htslib names index entries by sequence name, and a new name starts
at each change of contig, so bcftools writes an index that lists chr1 twice, with exit status 0;
`view -r chr1` then finds only the records of the first block, and `bcftools index` and `tabix -p
vcf` refuse the same file. mmvt writes the same bytes, as the contract asks, and warns: "chr1 comes
back after other sequences: as bcftools 1.25 does, the index lists it twice, and a region query
finds only its first block (BCF-85)". Sort such a file first (`mmvt sort`).

## Names missing from the header

A record that uses a contig, FILTER, INFO or FORMAT name the header lacks is read with the line
htslib assumes for it (docs/undeclared.md). With `-W`:

- **BGZF VCF from `view`** is bcftools' data and index, byte for byte. Where bcftools fails
  (`norm` to VCF: "Invalid BCF" at the first record written that uses such a name) and mmvt writes
  every record, the index is the one htslib writes with such a file: what `bcftools index` and
  `tabix -p vcf` make of mmvt's file.
- **BCF.** bcftools writes the header it started with, so a record that uses such a name holds a
  number that header doesn't define: `view` refuses it ("Unchecked error"), `norm` writes BCF it
  can't read back (BCF-03) and an index of it. mmvt's header has the lines the records written use,
  written again at the end of a file (or held back with the first records for a pipe, until it can
  be written). The records are bcftools', block for block, so the index is bcftools' with every
  offset moved by the header's growth, which is also what `bcftools index` makes of mmvt's file.
  Where no record written uses such a name, the header, data and index are bcftools'.

`dev/index/fuzz_diff.sh` checks each of these against bcftools (GEN3), and tests/index.rs has
`an_index_follows_the_header_names_missing_from_it_make` and, for BCF held back for a FIFO whose
header goes out in the middle of the run, `bcf_held_back_for_a_pipe_is_indexed_as_the_file_is`.

## Indexing the finished file instead

`bcftools index` and `tabix -p vcf` on the finished file give the index written with it, byte for
byte, with two exceptions, both htslib's own (bcftools 1.25 shows the same differences on its
files):

- **A `<DEL>`-like allele sized by SVLEN** (no END) whose last base starts a 16 kb window: tabix's
  reading of the line ends it one base short (BCF-08), so the index built from a VCF.gz puts it in
  another bin. The index written with the file uses `rlen`, as for BCF.
- **A CSI for VCF when no `##contig` line has a length:** built from the finished file it is 8
  levels deep (for 100 Gb), written with it 6 (for 2^31 - 1 bases).

## The compressed output

To index as bcftools does, BGZF VCF is now cut into blocks as htslib cuts it, with or without `-W`:
the header in blocks of its own, and a record that would not fit in the rest of a block starts a
new one (htslib's `bgzf_flush_try`), so a record is in one block unless it is longer than a block.
The default level is htslib's (`-O z` and `-O b` are libdeflate level 7, as htslib maps its level
6). So the compressed bytes of VCF and BCF are bcftools' when bcftools is built with the libdeflate
mmvt uses (1.27, from `libdeflate-sys`); a bcftools linked to another libdeflate (the system's 1.10,
say) compresses the same blocks to other bytes, and its index differs from mmvt's only in the block
offsets that follow. Before this change mmvt filled every BGZF VCF block, so its compressed VCF
differed from bcftools' in layout; the decompressed bytes are unchanged.

`concat` without `-W` still copies VCF lines to VCF output block-full, as bcftools concat does
(`vcf_write_line`); with `-W`, as in bcftools, the records are read and written again.

## The library

```rust,no_run
use mmvt::{Writer, WriterOpts, index::IndexFormat};

let header = mmvt::Header::new();
let opts = WriterOpts { write_index: Some(IndexFormat::Csi), ..WriterOpts::default() };
let mut w = Writer::create("calls.vcf.gz", header, &opts)?; // writes calls.vcf.gz.csi on finish
// ... w.write(&record)? ...
w.finish()?;
# Ok::<(), anyhow::Error>(())
```

`write_index` works for BGZF VCF and BCF files from `Writer::create` (a writer to stdout or to any
`Write` can't be indexed: `Writer::to_writer` refuses it). The index is written by `finish`, and a
record out of order is an error from `write`.

`IndexBuilder` builds the index from positions alone, for writers of other formats or other BGZF
writers. It knows no records or headers: give it each record's contig (as a number, or by name for
tabix-style naming), its 0-based start and end, and the virtual offset where it ends (`bgzf_tell`
after it is written), then the offset where the data end. Where the writer starts a new block
before a record, `amend_last` moves the last record's end to the new block, as htslib's
`hts_idx_amend_last` does. `IndexBuilder::new(format, min_shift, depth, first_offset)` takes
the CSI parameters; `index::build::vcf_csi_settings` and `bcf_csi_settings` work out bcftools'
from the contig lengths.

## Checks

`dev/index/fuzz_diff.sh` (dev/README.md) runs bcftools 1.25 and mmvt with `--write-index` on random
sorted VCFs (`view` from VCF and BCF to all three outputs at random levels, `-j 1` and `-j 8`,
`view -G` and `-s`, `sort`, `concat` with and without `-a`, `-d`, `-r` and `-G`, `norm`, unsorted
records and contigs that come back, and `view` and `norm` on records that use names missing from
the header, to files and to a FIFO), compares exit status, data and index bytes, re-indexes
mmvt's file with `bcftools index` and `tabix`, and queries region lists through both indexes. On
2026-12-30, 950 seeds (900 of 3,000 records, 50 of 30,000) made 91,009 checks, none different
(32,490 of them with names missing from the header); of 23,812 re-indexed files, 104 had another
index, all for the two reasons above (82 CSIs without contig lengths, 22 BCF-08).
`tests/index.rs` holds bcftools' outputs and indexes for fixed inputs.

## Performance

Writing the index costs `mmvt view` about 0.4 s per 10 million records, done on the thread that
writes. On 10 million records of 2 samples at `-j 8`, BGZF VCF takes 6.1 s without an index, 6.5 s
with a CSI and 6.6 s with a tabix index (bcftools: 26.1, 26.7 and 27.0 s), and BCF 4.6 s without
and 5.0 s with a CSI (bcftools: 22.2 and 22.5 s). On 1 million records of 100 samples the
difference is within run-to-run noise. Every output and index was bcftools' byte for byte
(dev/bench/index.sh; dev/bench/results/2026-12-30-index-bcftools1.25.tsv).

## Not supported

- `mmvt index` (bcftools index on a finished file). Use `bcftools index` or `tabix -p vcf`.
- An index for BCF without BGZF (`-O u`): bcftools refuses it too.
