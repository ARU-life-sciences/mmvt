# mmvt

mmvt is a command-line tool and Rust library that reads and writes VCF 4.3 and BCF 2.2. It
reimplements five bcftools 1.25 commands, `norm`, `view`, `query`, `sort` and `concat`, with the
same output byte for byte. On eight threads it is about 4 to 13 times faster than bcftools on one.
On one thread it is as fast as bcftools or up to 7 times faster.

## Install

```sh
cargo install mmvt                        # the mmvt command
cargo add mmvt --no-default-features      # the library, without the command's dependencies
```

Binaries for Linux, macOS and Windows: [releases](https://github.com/ARU-life-sciences/mmvt/releases).
Building needs Rust 1.88 or later; the default `zstd` feature builds zstd from C.

## Usage

```sh
mmvt norm -f hap1.fa calls.vcf.gz -o calls.norm.vcf.gz       # left-align and trim indels
mmvt norm -m -any -f hap1.fa calls.vcf.gz -o split.vcf.gz    # split multiallelics, then realign
mmvt view calls.vcf.gz -o calls.bcf                          # convert VCF to BCF
mmvt view -s NA1,NA2 -v snps -c 1 calls.vcf.gz -o sub.bcf     # subset samples, filter records
mmvt view -i 'QUAL>30 && INFO/DP>10' -W calls.vcf.gz -o pass.vcf.gz   # filter; write a .csi
mmvt view -r chr1:1-100000,chr2 calls.vcf.gz                 # regions, through the .tbi or .csi
mmvt query -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n' calls.bcf   # print fields
mmvt query -r chr1 -f '%POS\t%N_PASS(GT="alt")\n' calls.bcf  # count samples with an ALT
mmvt sort unsorted.vcf.gz -o sorted.vcf.gz                   # sort; past -m 768M, temporary files
mmvt concat chr1.bcf chr2.bcf -o all.bcf                     # join files of the same samples
```

| Command | Writes what bcftools 1.25 writes for | Details |
|---|---|---|
| `norm` | `-f REF`, `-c e\|w\|x\|s\|c\|C`, `-w`, `-N`; `-a`, `-m -\|+TYPE`, `-d`, `--old-rec-tag`, `-S`; `-i`/`-e`; `-r`/`-R`/`-t`/`-T` | `norm -h`, [norm_ops](docs/norm_ops.md) |
| `view` | conversion; `-r`/`-R`; `-s`/`-S`, `-a`, `-A`, `-G`, `-v`/`-V`, `-m`/`-M`, `-c`/`-C`, `-q`/`-Q`, `-k`/`-n`, `-p`/`-P`, `-x`/`-X`, `-u`/`-U`, `-g`, `-f`, `-i`/`-e`, `-t`/`-T` | [view](docs/view.md), [regions](docs/regions.md) |
| `query` | `-f FORMAT` with its functions and `%N_PASS`, `-i`/`-e`, `-H`, `-l`, `-s`/`-S`, `-u`, `-N`, `-F`; `-r`/`-R`/`-t`/`-T`; several files, `-v` | [query](docs/query.md) |
| `sort` | `-m`, `-T` | [sort](docs/sort.md) |
| `concat` | files joined in order, `-f`, `-n`; `-a`, `-d`/`-D`, `-r`/`-R`, `-G` | [concat](docs/concat.md) |

Every command reads plain, gzip, BGZF or zstd VCF, or BCF, from a file or stdin. `-j` sets the
threads, `-o` and `-O` the output as in bcftools, and `--no-provenance` stands for bcftools'
`--no-version`. `-W`/`--write-index` on `view`, `norm`, `sort` and `concat` writes bcftools' CSI
or tabix index with the output ([index](docs/index.md)). `-i`/`-e` take bcftools' filter
expressions ([expressions](docs/expressions.md)). Logging is `--quiet` and `--verbose`; `-q` and `-v` are left to `view`, which uses
them for bcftools' `--min-af` and `--types`.

### Library

```rust
use mmvt::{Genotypes, Reader, ReaderOpts};

let mut r = Reader::open("calls.vcf.gz", &ReaderOpts::default())?;
let mut g = Genotypes::new();
r.query("chr1:1-100000")?;                         // optional: needs a .tbi or .csi index
while let Some(rec) = r.next()? {
    let dp = rec.info(b"DP").and_then(|i| i.int());   // typed by the header; None if missing
    rec.genotypes(&mut g)?;                            // every sample's GT, as htslib holds them
}
```

`Reader` reads VCF or BCF through one API, values as bcftools 1.25 reads them, on one thread or
several in file order (`par_map`). `Header`, `Record` and `Writer` write VCF or BCF, normalised
against a reference when given one. Each command is also a function: `normalise_file`,
`normalise_ops`, `view::view_file`, `query_file`, `sort_file`, `concat_files`. `expr::Filter`
evaluates filter expressions, and `index::IndexBuilder` writes CSI and tabix indexes as htslib does.
[docs/library.md](docs/library.md) has examples; API docs at [docs.rs/mmvt](https://docs.rs/mmvt).

## Output

VCF 4.3 text to stdout, or to `-o FILE`. As in bcftools, the `-o` name decides the type when it
says one: `.vcf` is plain, `.vcf.gz` or `.bgz` BGZF, `.bcf` BCF. `-O z`, `b` and `u` give BGZF VCF,
BCF and uncompressed BCF; `z0` to `z9` and `b0` to `b9` set the level. Uncompressed BCF is
bcftools' byte for byte. Compressed output is cut into blocks as htslib cuts it, so it is bcftools'
byte for byte when bcftools uses the same libdeflate (1.27), and the same once decompressed otherwise.
`-W` writes `OUT.csi`, or `OUT.tbi` with `-W=tbi`, as bcftools names them. `query` writes text.
Coordinates are 1-based, as in every VCF.

A VCF or BCF written to a file carries a provenance line, `##mm={json}`, last among the `##` lines:
tool, version, command line and input fingerprints. `--no-provenance` or `MM_NO_PROVENANCE=1`
leaves it out.

stderr has a start line, progress on runs over 2 s, and a summary: records, what was changed or
left out, time and peak memory. Errors come last, as `mmvt: error: ...`. The exit status is 0 when
done, 1 on an error and 2 for a wrong command line.

## Performance

Wall seconds, medians of 3 runs (6 to 30 for `view`). The data are random records on the *Abraxas grossulariata*
assembly GCA_976010855.1 (549 Mb): 10,014,197 records with 2 samples (241 MB BGZF VCF), or 999,882
with 100 samples.

| Task | bcftools 1.25 | mmvt, 1 thread | mmvt, 8 threads |
|---|---|---|---|
| `norm -f`, BGZF VCF | 31.5 | 6.0 | 2.4 |
| `norm -m -any -f`, BGZF VCF | 35.6 | 13.7 | 3.9 |
| `norm -d exact`, 20.2M records | 86.7 | 12.7 | 6.8 |
| `view -s` 10 of 100 samples, BGZF VCF | 10.4 | 6.1 | 1.7 |
| `view -r`, 1,000 regions, BGZF VCF | 1.04 | 0.80 | 0.27 |
| `query`, every field, 100 samples, BGZF VCF | 20.3 | 11.5 | 2.6 |
| `query`, every field, 2 samples, BCF | 8.7 | 7.8 | 2.0 |
| `sort -m 4G`, BGZF VCF | 44.5 | 24.1 | 6.2 |
| `concat`, 8 BGZF VCFs | 21.4 (4.1 with `--threads 8`) | 10.8 | 2.9 |
| Read every field (`view -Ou`; `Reader`) | 10.3 | 3.8 | 1.0 |

Each group ran in one LSF job on one 8-core node (scripts and results in `dev/bench`). The shared
nodes varied by up to 50%, so compare within a row. For `norm` and reading, bcftools used under 10 MB
of memory and mmvt up to 300 MB on eight threads. `sort -m 4G` took 866 MB in bcftools and 1.0 to
1.2 GB in mmvt. Every output was bcftools' byte for byte, compressed ones once decompressed.

Differential tests on generated data found no difference from bcftools beyond those documented.
They ran 616,804 BCF checks, 622,858 for `norm -m`/`-d` and 980,246 for `norm -a`, `-c s` and
regions. `view`'s filters had 384,000, `query` formats 241,572, `concat` 57,206 and indexes 91,009.
Filter expressions had 304,800 cases plus bcftools' own 153 filter tests (harnesses in `dev/README.md`).

## Limitations

- Not ported: `concat --ligate` (and `--ligate-force`, `--ligate-warn`, `-c`, `-q`); `norm -g` and
  `--right-align`; `perl:` in expressions; indexing a finished file (use `bcftools index` or `tabix -p vcf`).
- `-i`/`-e` follow bcftools 1.25 except where [expressions](docs/expressions.md) says (BCF-57 in
  `view` and `norm`, BCF-58).
- A contig, INFO, FORMAT or FILTER name missing from the header is read as htslib reads it by every
  command. To BCF, mmvt adds the header lines htslib assumed, where bcftools fails or writes BCF it
  can't read back ([undeclared](docs/undeclared.md)).
- On VCF that htslib would reformat (float digits, odd header lines), `norm` keeps the input's bytes.
- Error messages differ from bcftools', and the exit status on an error is 1, not 255.
- bcftools 1.25 bugs met on the way are written up in `notes/bcftools_repros.md`: mmvt copies some,
  to match, and not others. [docs/divergences.md](docs/divergences.md) has every difference.

## More

- **Sorting after `norm`.** Records that move are put back in order within `-w` bases (default
  1000), as bcftools does. Records that move further stay out of order, with a warning.
- **IUPAC codes in the reference** are read as their first base (R as A, Y as C), as in bcftools.
- **Threads.** `-j` defaults to the cores an LSF job was given, else up to 8. Output never depends
  on the thread count.
- **Testing.** `cargo test` compares mmvt with bcftools 1.25 outputs kept in `tests/data`;
  `dev/golden/` and `dev/query/` run the comparisons at scale on generated data.

## Citation and related tools

- [bcftools](https://github.com/samtools/bcftools) and [htslib](https://github.com/samtools/htslib):
  mmvt reproduces their output. Danecek et al. (2021) Twelve years of SAMtools and BCFtools,
  *GigaScience* 10(2) [doi:10.1093/gigascience/giab008](https://doi.org/10.1093/gigascience/giab008).
- Tan, Abecasis and Kang (2015) Unified representation of genetic variants, *Bioinformatics* 31(13)
  [doi:10.1093/bioinformatics/btv112](https://doi.org/10.1093/bioinformatics/btv112): the
  normalisation (left-aligned, parsimonious) that bcftools and mmvt follow.
- [mmft](https://github.com/ARU-life-sciences/mmft) reads the reference;
  [mmbt](https://github.com/ARU-life-sciences/mmbt) indexes finished files (`mmbt index`).

## Licence

MIT.
