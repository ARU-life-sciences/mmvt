# Reading VCF and BCF with mmvt

`mmvt::reader` reads VCF (plain, gzip, BGZF or zstd) as bcftools 1.25 reads it, and BCF as it
reads the VCF bcftools writes from that BCF ("Reading BCF" below). A record is a view
into the reader's buffer. It is split into columns only when a column is asked for, and its INFO
and FORMAT values are typed by the header. All the samples' GTs go into one matrix in a single pass.
Records come one at a time, or in chunks on several threads with the results handed on in file
order. Nothing is allocated per record once the buffers have grown.

## Use

```rust
use mmvt::reader::{Genotypes, Reader, ReaderOpts};

let mut r = Reader::open("calls.vcf.gz", &ReaderOpts { threads: 4, ..Default::default() })?;
let mut g = Genotypes::new(); // reused for every record
while let Some(rec) = r.next()? {
    let depth = rec.info(b"DP").and_then(|i| i.int());
    if rec.genotypes(&mut g)? {
        for s in 0..g.n_samples() {
            let gt = g.sample(s); // gt.allele(0), gt.phased(1), gt.count(1), ...
        }
    }
    for sample in rec.samples()? {
        let gq = sample.get(b"GQ").map(|f| f.int()).transpose()?.flatten();
    }
}
```

On several threads, give each worker a state (buffers it reuses). `par_map` calls the work
function on each record. `par_chunks` calls it on each chunk of records (about `ReaderOpts::chunk`
bytes, 1 MiB by default). The results reach `sink` in file order, on the calling thread:

```rust
let states = vec![Genotypes::new(); 8];
let mut alt_calls = 0u64;
r.par_map(states, |g, rec| {
    rec.genotypes(g)?;
    Ok(g.raw().iter().filter(|&&x| x >> 1 > 1).count() as u64)
}, |n| { alt_calls += n; Ok(()) })?;
```

`ReaderOpts::threads` is the number of threads that decompress gzip, BGZF or zstd input. The number
of workers in `par_map` and `par_chunks` is the number of states.

| Type | What it is |
| --- | --- |
| `Reader` | `open(path)` (`-` = stdin), `from_reader(impl Read)`; `header()`, `header_warnings()`, `next()`, `par_map`, `par_chunks`, `line_no()`, `is_bcf()` |
| `RecordView<'_>` | One record. `chrom`, `contig_id`, `pos`, `id`/`ids`, `ref_allele`, `alts`, `n_alleles`, `qual`, `filters`, `has_filter`, `is_pass`, `info(name)`, `info_by_key`, `info_fields`, `format_keys`, `format_index`, `samples()`, `sample(i)`, `genotypes(&mut g)`, `line_no`, `record_no`, `line` (the raw text). `Copy`. |
| `Info<'_>` | One INFO entry: `name`, `key`, `ty`, `number`, `raw`, `int`, `ints`, `float`, `floats`, `str`, `strs`, `char`. Reading never fails (htslib reads INFO leniently). |
| `Sample<'_>` | One sample column: `get(name)`, `field(index)`, `fields()` (every value in one pass), `gt(&mut buf)`, `raw`. |
| `Field<'_>` | One FORMAT value: `str`, `int`, `ints`, `float`, `floats`. Numbers return `Result`, because htslib refuses a FORMAT number it cannot read. |
| `Genotypes` | The GT matrix: `n_samples() × ploidy()` values in htslib's encoding, `(allele + 1) << 1 \| phased`, with 0 for a missing allele and `GT_END` padding shorter ploidies (as `bcf_get_genotypes`). `sample(i)` gives a `Gt`: `allele(j)`, `phased(j)`, `alleles()`, `count(a)`, `is_missing()`, `write_vcf`. |

Lookups (`info(name)`, `format_index(name)`, `contig_id`) go through the header's hash tables, with
the last contig and the last eight FORMAT columns cached per thread.

## Speed

Wall seconds (medians of 3) on random records across a real genome (`examples/bench_vcf`: GT, DP
and GQ per sample, INFO DP and AF), BGZF input, in one 8-core job. "Every field" is `bcftools view
-Ou -o /dev/null` (htslib parses every field) or `bcftools query` printing every field, and for
mmvt and noodles-vcf every value read as its type. "GT" is `bcftools query -f '[%GT\t]\n'`, or the
genotype matrix. bcftools and noodles use 8 threads only to decompress; mmvt reads records on them
too.

| Task | bcftools view / query | mmvt, 1 thread | mmvt, 8 threads | noodles-vcf 0.99 |
| --- | ---: | ---: | ---: | ---: |
| 2 samples, 10.0M records: every field | 9.81 / 16.02 | 4.72 | 1.22 | 11.91 |
| 2 samples: GT | 11.00 | 1.81 | 0.67 | 7.02 |
| 2 samples: count records | | 1.27 | 0.60 | 3.76 |
| 100 samples, 1.0M records: every field | 9.59 / 19.10 | 7.56 | 1.83 | 26.38 |
| 100 samples: GT | 13.37 | 2.51 | 0.79 | 16.95 |
| 100 samples: count records | | 1.26 | 0.46 | 4.19 |

On one thread, reading every field of 100 samples costs about what htslib's parse costs (7.55 s
against 7.72 s on plain text). Most of mmvt's advantage there comes from the threads. On one
thread, the genotype matrix takes a fifth to a sixth of the time `bcftools query` takes to print
GT. Counting records takes 0.4 to 1.3 s, where BGZF decompression sets the floor, against 2 to 4 s
for noodles-vcf. Peak memory was under 80 MB in every run.
Every run is in `dev/bench/results/2026-12-29-reader.tsv` (`dev/bench/reader.sh`).

The same records as BCF (`bcftools view -Ob`), with the BGZF VCF from the same job for comparison
(job 859454; `dev/bench/results/2026-12-29-reader-onewalk.tsv`). On BCF, `bcftools view -Ou` copies
records without parsing them, so it is not the every-field task there.

| Task | bcftools on BCF: view / query | mmvt on BCF, 1 / 8 threads | mmvt on BGZF VCF, 1 / 8 threads |
| --- | ---: | ---: | ---: |
| 2 samples: every field | 4.68 / 10.82 | 3.43 / 0.79 | 4.97 / 0.96 |
| 2 samples: GT | 5.79 | 1.82 / 0.64 | 1.78 / 0.66 |
| 2 samples: count records | | 1.66 / 0.55 | 1.33 / 0.57 |
| 100 samples: every field | 1.75 / 15.72 | 4.56 / 1.19 | 6.16 / 1.48 |
| 100 samples: GT | 8.76 | 1.60 / 0.43 | 1.96 / 0.77 |
| 100 samples: count records | | 1.11 / 0.35 | 1.19 / 0.46 |

A BCF record is walked once (`BcfCtx::fast`): the walk makes every check htslib's
`bcf_record_check` makes and the tests for reading the record through its text, and a record
that fails any of them goes the general way, which gives htslib's error at the same record.
Against 0.1.1, counting the records of 2 samples takes 27% fewer instructions, the genotype matrix
24% fewer and every field 15% fewer; at 100 samples, 13%, 6% and 3% fewer (cachegrind on 200,000
and 20,000 records; `dev/bench/results/2026-12-29-reader-cachegrind.tsv`).
BCF is also read into buffers of one size, which the allocator reuses (0.1.1 took 60,168 page
faults counting the 2-sample records, now 6,227). In 5 alternating runs on one thread (job 860475;
`2026-12-29-reader-onewalk.rb5.tsv`), the medians fell from 2.34 to 1.39 s (count), 2.25 to 1.30 s
(GT) and 4.38 to 3.40 s (every field) at 2 samples, and from 1.39 to 0.95 s (count) at 100. With 2
samples, counting records from BCF still costs a little more than from BGZF VCF: the BCF walk
visits every INFO and FORMAT field, as htslib's check does, where the VCF path only finds the
fixed columns. Peak memory was 11 to 15 MB on one thread and up to 80 MB on eight. Single-thread
times on these shared nodes varied up to twofold for the same binary, so the one-thread columns
are rough.

Reading BCF through the same API costs the VCF path instructions in the value iterators (`Elems`
in `src/reader/value.rs`); reading a plain Integer (1 to 9 digits) or decimal (up to 15 digits,
no exponent) in one pass, as the element is found, more than makes up for it. In instructions, on
20,000 records of 100 samples and 200,000 of 2 (plain VCF), reading every field took 1,456M and
858M before BCF support (239d906), 1,576M and 913M in 0.1.1, and takes 1,426M and 754M now (-2.1%
and -12.0% against 239d906; job 867423). Counting records and the genotype matrix take 0.1 to 1.3%
more than at 239d906, as in 0.1.1. In the 5 alternating runs, every field of 2 samples took 3.84 s from
plain VCF (0.1.1: 5.33 s) and 4.80 s from BGZF (7.13 s); the differences on count and GT were
within the node's noise.

`info(name)` on VCF looks for the name in the INFO column: entry by entry when the column is
short, and with a substring search (memmem) over a column longer than 64 bytes, keeping the first
occurrence that starts an entry and is its key. Looking up every INFO field the header defines,
one by one, as `reader_check query` does, took 780 s on 1,067,022 gnomAD records (240 INFO
definitions, about 195 entries per record) when every lookup walked the entries; on 20,000 of
them it took 9.77 s that way and takes 1.79 s now, against 0.86 s for `bcftools query`. Walking
the fields (`info_fields()`, as `reader_bench fields` does) reads all 1,067,022 records in 10 s.

On BCF, an INFO entry's text (`Info::raw`, and `str()` of a String) and the first eight columns
come from CHROM to INFO formatted alone, not from the whole record: a record of 3,202 samples
formatted every sample's GT to give one String INFO. Reading every field of the first 300
records of the phased 1000 Genomes chr22 BCF (`reader_bench fields`, which reads String INFO
values) took 576M instructions and takes 244M (the VCF: 326M); counting, the genotype matrix and
every field of the 2- and 100-sample records changed by -0.8% to +0.4%
(`dev/bench/results/2026-12-30-reader-sites-cachegrind.tsv`). On the whole files (job 867411, one
thread, alternating with 0.1.1), every field of the phased 1000 Genomes BCF took 102.4 s (0.1.1:
241.7 s; the BGZF VCF takes 103.4 s), of the gnomAD BCF 23.9 s (122.3 s), and of the raw-calls BCF
95.0 s, where 0.1.1 was stopped after 900 s.

### Real data

The reader, `mmvt view` and `mmvt norm` against bcftools 1.25 (`dev/reader/real_check.sh`;
`dev/bench/results/2026-12-29-real-checks.tsv` and `2026-12-29-real-bench.tsv` name the files
exactly): 1000 Genomes 30x chr22, phased (3,202 samples, GT only, the whole file); the first
600 MB of gnomAD v4.1 genomes chr22 (1,067,022 sites, 240 INFO definitions); and the first 1 GB of
the 1000 Genomes raw chr22 calls (3,202 samples, `GT:AB:AD:DP:GQ:PGT:PID:PL`). Each was checked as
BGZF VCF and as the BCF bcftools writes from it, every output whole, by md5 and byte count.

Every check gave bcftools' bytes but one, which differs by design. On the final build (5cfd1b6,
job 867408), the 8 BCF checks on each file (`reader_check view` on 1 and 4 threads and through
text, `query`, `raw`; `mmvt view` to VCF and to BCF; `mmvt norm`) gave the same bytes as bcftools,
24 of 24. The VCF checks ran on aa2088a (jobs 859411 and 859328; 21 of 22 the same), and the query checks again
on 2cc0128 (job 861522; 6 of 6). Later commits do not change those paths. The difference is
`mmvt norm` on the gnomAD VCF. gnomAD writes floats with trailing zeros (`SOR=2.30300`,
`AF=0.00000`) and puts `##FILTER=<ID=PASS>` after other header lines. htslib writes every record
again (`SOR=2.303`, `AF=0`, PASS first), while mmvt norm copies the bytes of records it leaves
alone (docs/divergences.md), so all 1,067,022 records differ, in INFO only. On the VCF that
`bcftools view` writes from that file, `mmvt norm` and `bcftools norm` agree byte for byte (3
records realigned). No bcftools bug turned up.

Wall seconds, medians of 3 on one node per file, one thread, `reader_bench` of 0.1.1 and of this
build alternating (BCF: 5cfd1b6, job 867411; BGZF VCF: aa2088a, jobs 859412 and 860960, which the
later commits do not change for VCF):

| File (records) | Input | count | GT | every field |
| --- | --- | ---: | ---: | ---: |
| 1000 Genomes phased (1,070,401) | BCF | 11.35 → 7.73 | 53.48 → 39.70 | 241.69 → 102.40 |
| | BGZF VCF | 11.82 → 10.98 | 55.41 → 57.80 | 104.91 → 103.43 |
| gnomAD (1,067,022) | BCF | 8.63 → 4.98 | 8.39 → 4.88 | 122.31 → 23.93 |
| | BGZF VCF | 2.54 → 2.51 | 2.50 → 2.59 | 13.04 → 9.99 |
| 1000 Genomes raw calls (63,516) | BCF | 10.23 → 8.47 | 9.22 → 8.57 | > 900 → 95.04 |
| | BGZF VCF | 8.50 → 8.38 | 14.69 → 16.89 | 76.29 → 67.31 |

The three BCF runs shared one node, which made the gnomAD BCF times about twice those of an
earlier job on its own node (count 3.19 s, every field 12.37 s at aa2088a). `mmvt norm -f` against
`bcftools norm -f` on 2 threads took 18.8 s against 172.9 s (phased VCF), 3.7 against 36.6
(gnomAD VCF) and 12.8 against 102.4 (raw VCF). mmvt norm copies the records it does not move. On
BCF the times were 91.3 against 123.8, 13.3 against 52.5 and 40.4 against 51.8. `mmvt view` 0.2.0
ranged from 38% faster than `bcftools view` (phased VCF to VCF, 147.9 s against 238.6 s) to 28%
slower (phased BCF to BCF, 15.7 s against 12.3 s; `dev/bench/results/2026-12-29-real-bench.tsv`).
After the work on `view`'s speed (5852d3b), phased BCF to `-O u` took 6.14 s at one thread against
10.61 s for bcftools and 15.53 s for 0.2.0, and 4.94 s at two threads against 12.59 and 7.88 s
(medians of 3, alternating, job 910616). Over every input, output and `-s`/`-G` on the three files
(56 combinations, one run each, at 9b0f275 for the VCF inputs with samples), `mmvt view` took 0.29
to 1.22 times bcftools' time at one thread (median 0.56), and the two runs above 1 were faster
than bcftools when repeated (`dev/bench/results/2026-12-30-view-speed-real.tsv` and
`2026-12-30-view-speed-real-reruns.tsv`; docs/view.md has the details).

## How strictly it reads

The rule is that mmvt reads what bcftools 1.25 reads. A value htslib reads as a number is the same
number here, what htslib reads as missing is missing, and a record htslib refuses is refused, with
its line number. The behaviour below was checked against bcftools 1.25 and its sources (vcf.c,
textutils_internal.h).

| Field | As htslib reads it, and so mmvt |
| --- | --- |
| Columns | At least 8. With samples in the header, a FORMAT column and one column per sample. Fewer sample columns is an error, and an empty last column counts as missing. Extra columns are ignored. With no samples in the header, FORMAT and the sample columns are ignored. |
| CHROM | Anything, including empty. A contig the header doesn't define has `contig_id() == None` (htslib adds it with a warning). |
| POS | Digits read as `hts_str2uint` with 62 bits; a leading `+` is allowed; empty is 0. Junk or more than 2^62 - 1 is an error. |
| ID, ALT | `.` exactly means none; otherwise split on `;` (ID) or `,` (ALT). |
| QUAL | `.` exactly is missing; anything else is read as `atof` reads it (`abc` is 0). |
| FILTER | `.` is none. One trailing `;` is dropped, then the names are split on `;`, keeping empty names. |
| INFO | Split on `;`; empty entries and entries with an empty key (`=5`) are skipped. Key-only entries are kept (a Flag, or a value of `1` to `bcftools query`). The first of two copies of a key wins. Numbers are lenient: `DP=12abc` is 12, `DP=abc` is missing, `AF=0x1p3` is 8, out of range is missing. A tag the header doesn't define is a String. |
| FORMAT | Split on `:`, keeping empty keys. The key `.` or more than 255 keys is an error. A second copy of a key is dropped with its values. GT is a genotype only when its Type is String. `.` as the whole column means no keys. |
| FORMAT numbers | Strict: `.` or empty is missing, out of range is missing, anything else that isn't wholly a number is an error (`DP=1.5` for an Integer, `GQ=4x` for a Float). Floats are read as `strtod` reads them. |
| Sample columns | A column that stops early has the rest of its fields missing. An empty field at the very end of the line is missing. An empty String elsewhere is empty. |
| GT | A port of htslib's parser: `/` and `\|`, VCF 4.4 prefix phasing (`\|0/1`), allele numbers up to 1,073,741,822, `.` missing. Junk after an allele is an error. |
| Lines | LF or CRLF; no newline at the end is fine. |

### Where mmvt differs from htslib

- **Empty lines are skipped.** htslib refuses them.
- **A header line starting with a single `#` is an error** (htslib skips it). This comes from
  `VcfText`, which mmvt's normaliser shares.
- **A GT left off the end of a sample column** (FORMAT `DP:GT` and a column `5`) is missing.
  htslib reads the allele as the number -65 and prints it so.
- **An empty FORMAT Float** (`::` in a column) is missing. htslib reads 0, except in the last
  sample column, where it is missing.
- **A NUL byte is an ordinary byte.** htslib's string handling ends the line there.
- **A genotype matrix much bigger than its line is refused**, such as one sample of ploidy 100,000
  among 10,000 samples. A row is as wide as the record's largest ploidy, so one sample could
  otherwise make the matrix use gigabytes. The limit is samples × ploidy ≤ 16 × line length + 2^24.
- **Checks are lazy.** `next()` checks the number of columns, POS and the FORMAT column. INFO,
  FORMAT values and GT are checked when they are read. An error in a column nobody reads goes
  unnoticed, where bcftools would stop.

## bcftools 1.25 bugs found on the way

Not reported upstream. Each has a reproduction, its cause in the source and a suggested fix in
[notes/bcftools_repros.md](../notes/bcftools_repros.md).

1. **A GT dropped from the end of a sample column prints as `-65`** (BCF-04). With `FORMAT` `DP:GT`
   and a column `5`, `bcftools view` writes `5:-65`, and `bcftools query -f '[%GT]'` prints `-65`.
   htslib fills the left-out GT with `bcf_int32_missing`, not the 0 an empty GT gets, and formats
   it as allele -65. (GT after another field breaks VCF's rule that GT comes first.)
2. **`bcftools view` writes an empty FORMAT String as a NUL byte** when no sample in the record has
   a longer value (BCF-05). For example, `GT:FS` with columns `0:`, `1` and `0:` comes out as `0:\0`.
3. **`bcftools query` drops a whole sample from `[...]` output** when its FORMAT String is empty
   (BCF-06).
4. **`bcftools query` `%GT` and `%TGT` leave out VCF 4.4's leading phase** (`|0/1` prints as
   `0/1`; BCF-07). `bcftools view` keeps it.

## How it was checked

- **Fixtures** (`tests/reader.rs`, `tests/data/reader/`, made by `dev/reader/make_fixtures.py`):
  every type and Number, VCF 4.3 and 4.4 genotypes, sites only, CRLF with no final newline, lenient
  numbers, undefined tags, filters and contigs, and empty strings. Each is read and written back as
  `bcftools view --no-version` writes it, and printed as `bcftools query -f` prints every field.
  Both are compared byte for byte with bcftools 1.25's own output (`dev/reader/expected.sh`), on one
  thread and on three with tiny chunks. The tests also cover the records htslib refuses (16 records
  and 5 headers, each with its line number), the divergences above, line numbers across chunks
  and threads, and BGZF input.
- **Differential fuzzing** (`dev/reader/fuzz_diff.sh`): `examples/reader_gen.rs` writes random
  VCFs. They have every Type and Number, junk and extreme numbers, undefined tags, mixed ploidy and
  phasing, short sample columns and FORMAT keys in any order. `examples/reader_check.rs` reads each
  one and writes it back as `bcftools view` and `bcftools query` would. The output is compared with
  bcftools 1.25's, on one thread and on three. 16,000 files (4.8M records, 0 to 4 samples):
  0 differ, and 191 that both refuse are refused at the same record.
- **Robustness fuzzing** (`examples/reader_fuzz.rs`, `dev/reader/fuzz_robust.sh`): mutated fixtures
  and generated files go through every accessor on one thread and on three. A run passes if there is
  no panic, no hang and no allocation over 512 MB, and if both thread counts give the same records,
  values and first error. 3.2M inputs over two rounds: 0 failures. Before that, the first runs
  found that `par_map` dropped the results before an error, which one thread hands on.
- **BCF** (`tests/reader.rs`; `ARM=bcf dev/reader/fuzz_diff.sh`; `fuzz_robust.sh`): each fixture
  and generated file is written as BCF by bcftools (`-Ob` and `-Ou`). The reader's typed dump of
  the BCF (`reader_check view`, `query` and `raw`, every text accessor included), from its values
  and with every record read through its text, on one thread and on three, must equal its dump of
  the VCF `bcftools view` writes from that BCF, errors included. `view` must also equal `bcftools
  view` and `query` must equal `bcftools query` on the BCF. Three rounds of 4,000 generated files
  (23,930 BCFs, 6.2M records), the last on the final code: 0 differ. The cargo tests do the same on the committed fixtures and tests/data/bcf, from
  the Writer's BCF and from stdin, and check errors in parallel and the divergences above. The
  robustness fuzzer mutates BCFs too (lengths, types, numbers, the header text) and requires a BCF
  to read the same from its values as through its text: 800,000 inputs a round, about half BCF.
  Its first round found that a header name such as `C4=Number=G` lost its guard against the fast
  path when the test hook was turned off (`bcf_with_a_name_text_would_split`). Its third found that
  an IDX far past the others (`IDX=16666665`) made the reader take 635 MB for a 4 KB file; unused
  dictionary numbers now cost 4 bytes each (`bcf_with_a_far_idx`). The last round, on the final
  code: 0 failures.

## Reading BCF

`Reader::open` reads BCF (BGZF, or uncompressed as `bcftools view -Ou | bgzip -dc` gives it, from a
file or stdin), told from VCF by its magic as htslib tells them apart; `from_reader` takes
uncompressed BCF. `is_bcf()` says which it got. Everything above works the same, on one thread or
several, and gives what it gives for the VCF that `bcftools view` (1.25) writes from that BCF.
`header()` is the `Header` of that VCF's header text (as `bcftools view --no-version` writes it:
without the two `##bcftools_view` lines bcftools adds otherwise).

Values come straight from the record's typed vectors: integers, floats and strings are read in
place, and GT is copied into `Genotypes` (htslib's encoding is BCF's), widened from int8 or int16.
A record whose values would not read back the same from its VCF text is formatted as that text
(`mmvt::bcf::format_record`) and read through it, so those cases are exact by construction. A
record goes that way if it has a Flag with a value, a value whose BCF type is not its header Type
(an Integer stored as float, a String as int), a String holding a separator (`;` in INFO, `:` in
FORMAT, a tab or line break), an empty String in one sample of a multi-character FORMAT field, a GT
not stored as integers or not of Type String, a tag the header does not define as INFO (or
FORMAT), a repeated FORMAT field, an ALT of `.`, a tab, comma or line break in ID or the alleles,
or a lone number FORMAT field the last sample has no value for (its text is an empty last column).
Every record goes that way if a header name is one VCF text would split or read otherwise (empty,
`.`, or holding `;`, `=`, `,`, `:`, a tab, a line break or NUL). On generated files with every Type
and Number and junk values this was 0 to 4% of records (mostly Flags with a value); on bcftools'
BCF of `examples/bench_vcf` output, none.

Where a text notion has no BCF counterpart:

- The text accessors (`line`, `alt_column`, `filter_column`, `info_column`, `format_column`,
  `Info::raw`, `Sample::raw`, `Field::raw`) give the text `bcftools view` writes for the record,
  formatted when first asked for and kept for the record. `raw()` of a float is that text (six
  significant digits).
- Floats are the stored f32: `qual()`, `float()` and `floats()` can hold more digits than the
  VCF's six (a BCF made from VCF text holds the text's values, so the two agree). NaN payloads are
  kept; htslib's missing and vector-end NaNs are read as missing and the end.
- Text leniency does not arise: there is no `12abc` to read as 12, and no FORMAT number to refuse.
  An integer in htslib's reserved range (below -2147483640) reads as missing, as its text does.
- A String holding a line break is read as one record; the VCF bcftools writes for it would
  split into two lines.
- An empty FORMAT String that htslib wrote as a NUL byte (docs/bcf.md, BCF-05) reads as that
  one byte, as it does from the VCF bcftools writes.
- Errors say `record N` (the record's number in the file) where VCF says `line N`. `line_no()` is
  still the record's line in the VCF bcftools writes (header lines plus the record number), and
  `record_no()` its number. A record htslib refuses gets `bcf_record_check`'s message (from
  `mmvt::bcf`), and a cut-short file says which record is incomplete.
- `header_warnings()` gives the warnings from reading the BCF's dictionary, then those from
  reading its header text.

BCFs written by older htslib read as bcftools 1.25 reads them. `dev/reader/old_bcf.sh` writes
random VCFs as BCF with each bcftools build on the farm (1.9 with htslib 1.9, 1.10.2, 1.19.1, 1.20
from a container and a module build, 1.21, 1.21.1, 1.21.2, 1.22, 1.22.1, 1.22.2, 1.23.1, 1.23.2
and 1.24) and checks the reader, `mmvt view` and `mmvt norm` on each against bcftools 1.25: 10,842
BCFs with 2,783,726 records from 800 seeds, none different (job 859238;
`dev/bench/results/2026-12-29-old-htslib-bcf.tsv`), and on the final build another 10,862 BCFs
with 2,828,688 records from 800 other seeds, none different (job 867421;
`2026-12-30-old-htslib-bcf-final.tsv`). The bytes of BCFs from htslib 1.22.x and
older differ from 1.25's for most inputs; from 1.23.1 on they are the same. htslib 1.9 stores
integers in the reserved range (395 of its 795 BCFs), which bcftools 1.25 prints and reads back
from the VCF it writes as missing; mmvt reads them as missing, so the script compares its output
with bcftools reading that VCF.
