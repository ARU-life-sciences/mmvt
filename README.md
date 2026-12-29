# mmvt

mmvt is a command-line tool and Rust library that reads and writes VCF 4.3 and BCF 2.2, and
normalises variants against a reference FASTA. Its output is that of `bcftools norm -f` (bcftools
1.25), byte for byte. Normalising VCF, it is 4 to 5 times faster than bcftools on one thread and 8
to 15 times on eight. Reading every field, it is 2 and 8 times faster than htslib.

## Install

```sh
cargo install mmvt                        # the mmvt command
cargo add mmvt --no-default-features      # the library, without the command's dependencies
```

Binaries for Linux, macOS and Windows: [releases](https://github.com/ARU-life-sciences/mmvt/releases).
Building needs Rust 1.88 or later; the default `zstd` feature builds zstd from C.

## Usage

```sh
mmvt norm -f hap1.fa calls.vcf.gz -o calls.norm.vcf.gz   # bcftools norm -f hap1.fa calls.vcf.gz -Oz -o ...
mmvt norm -f hap1.fa -j 8 calls.vcf.gz > calls.norm.vcf  # 8 threads, plain VCF to stdout
some-caller | mmvt norm -f ref.fa -c w > out.vcf         # stdin; warn about a bad REF and keep the record
mmvt norm -f ref.fa -c x calls.vcf -o clean.vcf.gz       # leave records with a bad REF out
mmvt norm -f hap1.fa calls.bcf -o calls.norm.bcf         # BCF in, BCF out (from the name)
mmvt view calls.vcf.gz -o calls.bcf                      # convert, as bcftools view does
tabix -p vcf calls.norm.vcf.gz                           # index it (or mmbt index)
```

| mmvt | writes what this bcftools 1.25 command writes |
|---|---|
| `mmvt norm -f REF F --no-provenance` | `bcftools norm -f REF --no-version F` |
| `... -c e\|w\|x\|wx` | `... -c e\|w\|x\|wx` (default `e`: stop at a bad REF) |
| `... -c c`, `-c C` (also `wc`, `xC`, ...) | the same (REF in the reference's case, or uppercase) |
| `... -w N` | `... -w N` (how far a record may move and still be sorted back) |
| `... -o OUT.vcf.gz`, `-O z` | `... -Oz -o OUT.vcf.gz` |
| `... -o OUT.bcf`, `-O b`, `-O u` | `... -Ob -o OUT.bcf`, `-Ob`, `-Ou` |
| `mmvt view F -o OUT.bcf --no-provenance` | `bcftools view --no-version F -o OUT.bcf` |

What changes, as in bcftools: indels shift left through repeats and are trimmed to one anchor
base, and complex alleles lose the bases all alleles share. `<DEL>` and `<DUP>` alleles are
realigned too, and INFO/END follows a moved record. `mmvt norm -h` has the details.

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
`Writer` writes plain VCF, BGZF or BCF (`WriterOpts::bcf`), and normalises when given a reference.
`Normaliser` works on one VCF line at a time, and `normalise_file` runs `mmvt norm` on a whole file.

Reading:

```rust
use mmvt::{Genotypes, Reader, ReaderOpts};

let mut r = Reader::open("calls.vcf.gz", &ReaderOpts::default())?;
let mut g = Genotypes::new();
while let Some(rec) = r.next()? {
    let dp = rec.info(b"DP").and_then(|i| i.int());   // typed by the header; None if missing
    rec.genotypes(&mut g)?;                            // every sample's GT, as htslib holds them
    let first_allele = g.sample(0).allele(0);          // None for '.'
}
```

`Reader` reads VCF or BCF, told apart by their first bytes, through one API. It reads records as
views into its buffer, one at a time or on several threads in file order (`par_map`). It reads
values as bcftools 1.25 does: the same numbers, the same missing values and the same records
refused. A BCF record reads as the VCF that `bcftools view` writes from it
([docs/reader.md](docs/reader.md)). `mmvt::bcf` has BCF's dictionaries, typed records and encoder
([docs/bcf.md](docs/bcf.md)). API docs: [docs.rs/mmvt](https://docs.rs/mmvt).

## Output

VCF 4.3 text to stdout, or to `-o FILE`. As in bcftools, the `-o` name decides the type when it
says one, even over `-O`: `.vcf` is plain, `.vcf.gz` or `.bgz` BGZF, `.bcf` BCF. `-O z`, `b` and
`u` give BGZF VCF, BCF and uncompressed BCF; `z0` to `z9` and `b0` to `b9` set the level.
Uncompressed BCF is bcftools' byte for byte, and BCF the same once decompressed. BCF input is
recognised by its contents, not its name. Coordinates are 1-based, as in every VCF.

`mmvt norm` copies the header and every byte of each record except POS, REF, ALT and INFO/END of
the records it realigns. Under `-c c` or `-c C` it also sets the letter case of alleles. A VCF or BCF
written to a file carries a provenance line, `##mm={json}`, last among the `##` lines: tool,
version, command line and input fingerprints. `--no-provenance` or `MM_NO_PROVENANCE=1` leaves it
out.

stderr has a start line, progress on runs over 2 s, and a summary: records, realigned, case changed,
left out, time and peak memory. Warnings name the first records concerned. Errors come last, as
`mmvt: error: ...`. The exit status is 0 when done, 1 on an error and 2 for a wrong command line.

## Performance

10,014,197 random records with 2 samples (241 MB BGZF VCF, 261 MB BCF) on the *Abraxas
grossulariata* assembly GCA_976010855.1 (549 Mb). `norm` realigns 1,270,218 of them.

| Task | bcftools 1.25 | mmvt, 1 thread | mmvt, 8 threads |
|---|---|---|---|
| `norm`, BGZF VCF in, VCF out | 31.5 s | 6.0 s | 2.4 s |
| `norm`, BCF in, BCF out | 36.2 s (12.0 s with `--threads 8`) | 13.1 s | 3.0 s |
| `norm`, BCF in, VCF out | 19.7 s | 17.6 s | 2.3 s |
| `view`, BGZF VCF to BCF | 11.2 s with `--threads 8` | | 3.0 s |
| Read every field (`view -Ou`; mmvt's `Reader`) | 9.8 s | 4.7 s | 1.2 s |
| Read every field from BCF (`query` of every field; `Reader`) | 10.5 s | 3.7 s | 0.95 s |
| Read GT only (`query -f '[%GT\t]\n'`) | 11.0 s | 1.8 s | 0.7 s |
| Read every field, 100 samples, 999,882 records | 9.6 s | 7.6 s | 1.8 s |

Wall times, medians of 3 runs, each group in one job on one node (`dev/bench/run.sh`, `bcf.sh`,
`reader.sh`; results in `dev/bench/results`). The shared nodes varied by up to 50%, so compare
within a row. bcftools used under 10 MB of memory, mmvt up to 300 MB on eight threads, plus the
memory-mapped reference. Every output was bcftools' byte for byte (BCF once decompressed). On
generated data, 142,070 `norm` checks, 616,804 BCF checks and 16,000 VCFs (4.8M records) and
7,978 BCFs (2.1M records) read found no difference from bcftools.

## Limitations

- No `-c s` (fix REF from the reference), no `-m` (split or join multiallelics), no `-d`/`-D`
  (remove duplicates) and no `-a` (atomise).
- `mmvt view` only converts: no filtering, regions or sample selection.
- Writes no index (`tabix -p vcf` or `mmbt index`; `bcftools index` for BCF), and the reader reads
  no index, so it has no region queries.
- Writing BCF, a tag missing from the header is an error. bcftools adds a header line for it, and
  its `norm -Ob` writes BCF it cannot read back.
- On VCF that htslib would reformat (different float digits, odd header lines), mmvt keeps the
  input's bytes where bcftools rewrites them.
- Error messages differ from bcftools', and its exit status on an error is 1, not 255.
- Like bcftools 1.25, a `<DEL>` with neither END nor SVLEN is moved to position 1 of its sequence.
  mmvt does the same, to match, and warns. [docs/divergences.md](docs/divergences.md) has the
  details.

## More

- **Sorting.** Records that move are put back in order within `-w` bases (default 1000), as
  bcftools does. Records that move further stay out of order, with a warning.
- **IUPAC codes in the reference** are read as their first base (R as A, Y as C), as in bcftools.
- **Threads.** `-j` defaults to the cores an LSF job was given, else up to 8. Reading, decoding BCF,
  normalising and BGZF writing all use them; output order never depends on the thread count.
- **Testing.** `cargo test` compares mmvt with bcftools 1.25 outputs kept in `tests/data`, one record
  per edge case. `dev/golden/run.sh` (VCF), `dev/golden/bcf.sh` (BCF) and `dev/reader/` (the
  reader) run the same comparisons at scale on generated data.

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
