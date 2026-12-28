# mmvt

mmvt is a command-line tool and Rust library that writes VCF 4.3 and normalises variants against a
reference FASTA. It left-aligns and trims indels and checks REF as `bcftools norm -f` (bcftools 1.25)
does, and its output is bcftools', byte for byte. It is 4 to 5 times faster than bcftools on one
thread and 8 to 15 times faster on eight. What its writer writes, `bcftools view` gives back
unchanged.

## Install

```sh
cargo install mmvt                        # the mmvt command
cargo add mmvt --no-default-features      # the library, without the command's dependencies
```

Building needs Rust 1.88 or later. The default `zstd` feature (zstd input) builds zstd from C.

## Usage

```sh
mmvt norm -f hap1.fa calls.vcf.gz -o calls.norm.vcf.gz   # bcftools norm -f hap1.fa calls.vcf.gz -Oz -o ...
mmvt norm -f hap1.fa -j 8 calls.vcf.gz > calls.norm.vcf  # 8 threads, plain VCF to stdout
some-caller | mmvt norm -f ref.fa -c w > out.vcf         # stdin; warn about a bad REF and keep the record
mmvt norm -f ref.fa -c x calls.vcf -o clean.vcf.gz       # leave records with a bad REF out
tabix -p vcf calls.norm.vcf.gz                           # index it (or mmbt index)
```

| mmvt | writes what this bcftools 1.25 command writes |
|---|---|
| `mmvt norm -f REF F --no-provenance` | `bcftools norm -f REF --no-version F` |
| `... -c e\|w\|x\|wx` | `... -c e\|w\|x\|wx` (default `e`: stop at a bad REF) |
| `... -c c`, `-c C` (also `wc`, `xC`, ...) | the same (REF in the reference's case, or uppercase) |
| `... -w N` | `... -w N` (how far a record may move and still be sorted back) |
| `... -o OUT.vcf.gz`, `-O z` | `... -Oz -o OUT.vcf.gz` |

What changes, as in bcftools: indels shift left through repeats and are trimmed to one anchor base.
MNPs and complex alleles lose the bases all alleles share at either end. `<DEL>` alleles are
realigned by the bases they delete, `<DUP>` ones by the bases they duplicate. INFO/END follows a
moved record. Breakends (single ones too), `*`, other symbolic alleles and a symbolic ALT among
several are left as they are. Alleles keep their letter case unless `-c c` or `-c C` is given.

### Library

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
`Writer` writes plain VCF or BGZF, and normalises when given a reference. `Normaliser` works on
one VCF line at a time, and `normalise_file` runs `mmvt norm` on a whole file. API docs:
[docs.rs/mmvt](https://docs.rs/mmvt).

## Output

VCF 4.3 text to stdout, or to `-o FILE`. A name ending `.gz` or `.bgz` writes BGZF (`-O z0` to
`z9` sets the level). Coordinates are 1-based, as in every VCF.

`mmvt norm` copies the header and every byte of each record except POS, REF, ALT and INFO/END of
the records it realigns. Under `-c c` or `-c C` it also sets the letter case of alleles. A VCF
written to a file carries a provenance line, `##mm={json}`, last among the `##` lines: tool,
version, command line and input fingerprints. `--no-provenance` or `MM_NO_PROVENANCE=1` leaves it
out.

stderr has a start line, progress on runs over 2 s, and a summary: records, realigned, case changed,
left out, time and peak memory. Warnings name the first records concerned. Errors come last, as
`mmvt: error: ...`. The exit status is 0 when done, 1 on an error and 2 for a wrong command line.

## Performance

Normalising 10,014,197 random records (2 samples; 836 MB VCF, 241 MB BGZF) against the
*Abraxas grossulariata* assembly GCA_976010855.1 (549 Mb), 1,270,218 of them realigned:

| Run | Threads | Wall time | CPU time |
|---|---|---|---|
| bcftools 1.25, BGZF in, plain out | 1 | 31.5 s | 30.9 s |
| bcftools 1.25, BGZF in and out | `--threads 8` | 36.6 s | 66.2 s |
| bcftools 1.25, plain in and out | 1 | 23.2 s | 23.2 s |
| mmvt, BGZF in, plain out | 1 | 6.0 s | 8.4 s |
| mmvt, BGZF in and out | 4 | 4.0 s | 26.4 s |
| mmvt, BGZF in and out | 8 | 2.4 s | 26.8 s |
| mmvt, BGZF in and out | 16 | 2.4 s | 26.8 s |
| mmvt, plain in and out | 8 | 2.9 s | 11.5 s |

Medians of 3 runs in one 16-core job (`dev/bench/run.sh`); runs varied by up to 40% on the shared
node. Every mmvt output, and the writer's own normalised output, was identical to bcftools' byte
for byte. On generated genomes and VCFs (`dev/golden/run.sh`), 142,070 checks over 2,000 seeds
found no difference. On one thread mmvt used 9 MB of anonymous memory (bcftools 6 MB), and on
seven 65 MB (plain) to 164 MB (BGZF). It also memory-maps the reference: 533 MB here, in the page
cache.

## Limitations

- Reads and writes VCF text only, not BCF (`-O b` and `-O u` are refused).
- No `-c s` (fix REF from the reference), no `-m` (split or join multiallelics), no `-d`/`-D`
  (remove duplicates) and no `-a` (atomise).
- Writes no index: use `tabix -p vcf` or `mmbt index`.
- On VCF that htslib would reformat (different float digits, odd header lines), mmvt keeps the
  input's bytes where bcftools rewrites them.
- Error messages differ from bcftools', and its exit status on an error is 1, not 255.
- Like bcftools 1.25, a `<DEL>` with neither END nor SVLEN is moved to position 1 of its sequence.
  mmvt does the same, to match, and warns. [docs/divergences.md](docs/divergences.md) has the
  details.

## More

- **Sorting.** Records that move are put back in order within `-w` bases (default 1000), as
  bcftools does. A record that moves further is written out of order, and mmvt warns with a count.
- **IUPAC codes in the reference** are read as their first base (R as A, Y as C), as bcftools
  reads them.
- **Threads.** `-j` defaults to the cores an LSF job was given, else up to 8. Normalisation, BGZF reading and
  BGZF writing all use them; output order never depends on the thread count.
- **Testing.** `cargo test` compares mmvt with bcftools 1.25 outputs kept in `tests/data`, one record
  per edge case. `dev/golden/run.sh` runs the same comparison on generated genomes and VCFs at scale,
  with bcftools.

## Citation and related tools

- [bcftools](https://github.com/samtools/bcftools) and [htslib](https://github.com/samtools/htslib):
  mmvt reproduces `bcftools norm -f` and htslib's VCF formatting. Danecek et al. (2021) Twelve
  years of SAMtools and BCFtools, *GigaScience* 10(2) [doi:10.1093/gigascience/giab008](https://doi.org/10.1093/gigascience/giab008).
- Tan, Abecasis and Kang (2015) Unified representation of genetic variants, *Bioinformatics* 31(13)
  [doi:10.1093/bioinformatics/btv112](https://doi.org/10.1093/bioinformatics/btv112): the
  normalisation (left-aligned, parsimonious) that bcftools and mmvt follow.
- [mmft](https://github.com/ARU-life-sciences/mmft) reads the reference;
  [mmbt](https://github.com/ARU-life-sciences/mmbt) indexes the output.

## Licence

MIT.
