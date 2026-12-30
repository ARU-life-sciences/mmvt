# The mmvt library

mmvt is a library first: the `mmvt` command is a thin layer over it, behind the `cli` feature.
`cargo add mmvt --no-default-features` gives the library without the command's dependencies. API
docs: [docs.rs/mmvt](https://docs.rs/mmvt).

## Writing

```rust
use mmvt::{Header, Record, Writer, WriterOpts};
use std::sync::Arc;

let reference = Arc::new(mmft::Indexed::require("hap1.fa")?);
let mut h = Header::new();
h.contigs_from(&reference)?;              // ##contig lines with lengths from the .fai
let gt = h.std_format("GT")?;             // the VCF specification's own definition
h.sample("hap2")?;
let chr1 = h.contig_id("chr1").unwrap();

let opts = WriterOpts { reference: Some(reference), threads: 4, ..Default::default() };
let mut w = Writer::create("calls.vcf.gz", h, &opts)?;
let mut r = Record::new();
r.set_pos(chr1, 1001);
r.set_alleles(b"CAA", &[b"CA"])?;          // left-aligned and trimmed on the way out
r.set_format(&[gt]);
r.gt(&[Some(0), Some(1)], true);
w.write(&r)?;
let summary = w.finish()?;
```

`Header` builds the header and hands out typed keys. `Record` formats values as htslib does.
`Writer` writes plain VCF, BGZF or BCF (`WriterOpts::bcf`), and normalises when given a reference.
`Normaliser` works on one VCF line at a time.

## Reading

```rust
use mmvt::{Genotypes, Reader, ReaderOpts};

let mut r = Reader::open("calls.vcf.gz", &ReaderOpts::default())?;
let mut g = Genotypes::new();
r.query("chr1:1-100000")?;                         // optional: needs a .tbi or .csi index
while let Some(rec) = r.next()? {
    let dp = rec.info(b"DP").and_then(|i| i.int());   // typed by the header; None if missing
    rec.genotypes(&mut g)?;                            // every sample's GT, as htslib holds them
    let first_allele = g.sample(0).allele(0);          // None for '.'
}
```

`Reader` reads VCF or BCF, told apart by their first bytes, through one API. It reads records as
views into its buffer, one at a time or on several threads in file order (`par_map`,
`par_chunks`). It reads values as bcftools 1.25 does: the same numbers, the same missing values and
the same records refused. A BCF record reads as the VCF that `bcftools view` writes from it
([reader.md](reader.md)). `query`, `query_range` and `query_regions` (with
`mmvt::region::Regions`) read only the records in some regions of an indexed file, as `bcftools
view -r/-R` picks them ([regions.md](regions.md)). `mmvt::bcf` has BCF's dictionaries, typed
records and encoder ([bcf.md](bcf.md)).

## The commands as functions

Each command has a function that runs it on files, with the same output:

| Command | Function | Options |
|---|---|---|
| `norm -f` | `normalise_file` | `NormOpts` |
| `norm -m`, `-d`, `--old-rec-tag` | `normalise_ops` | `NormOpts`, `NormOps` |
| `view` (conversion) | `convert_file`, `convert_regions` | `NormOpts` |
| `view` (subsetting, filtering) | `view::view_file`, `view::view_regions` | `view::ViewOpts` |
| `query` | `query_file`; `Query` for one record at a time | `QueryOpts` |
| `sort` | `sort_file` | `SortOpts` |
| `concat` | `concat_files` | `ConcatOpts` |

Each returns a summary (records written, warnings, the output path). The values bcftools reads
from strings are read by the same rules: `view::SampleSelect::parse`, `view::VarTypes::parse`,
`vcfsort::parse_max_mem`, `vcfconcat::read_file_list` and the like.
