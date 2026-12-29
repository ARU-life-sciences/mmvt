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

The same records as BCF (`bcftools view -Ob`), with the BGZF VCF from the same later job for
comparison (job 850494; `dev/bench/results/2026-12-29-reader-bcf.tsv`). On BCF, `bcftools view
-Ou` copies records without parsing them, so it is not the every-field task there.

| Task | bcftools on BCF: view / query | mmvt on BCF, 1 / 8 threads | mmvt on BGZF VCF, 1 / 8 threads |
| --- | ---: | ---: | ---: |
| 2 samples: every field | 3.53 / 10.48 | 3.66 / 0.95 | 5.04 / 1.13 |
| 2 samples: GT | 4.64 | 2.09 / 0.62 | 1.63 / 0.55 |
| 2 samples: count records | | 1.85 / 0.59 | 1.06 / 0.46 |
| 100 samples: every field | 1.61 / 12.15 | 4.60 / 1.05 | 6.79 / 1.66 |
| 100 samples: GT | 5.43 | 1.43 / 0.44 | 1.96 / 0.65 |
| 100 samples: count records | | 0.92 / 0.31 | 1.24 / 0.41 |

On one thread, every field reads a quarter to a third faster from BCF than from VCF, and 2.6 to 2.9
times as fast as `bcftools query` prints it. With 100 samples every task is faster from BCF. With 2 samples,
counting records and the genotype matrix are slower from BCF: the BCF path finds every INFO and
FORMAT field of a record and checks it for the cases it reads through text, which the VCF path
skips when only the fixed columns or GT are asked for. Peak memory was 17 to 21 MB on one thread
and up to 106 MB on eight. Single-thread times on that node varied up to twofold for the same
binary, so the one-thread columns are rough.

Reading BCF through the same API costs the VCF path a little. In instructions (cachegrind, on
20,000 records of 100 samples and 200,000 of 2), reading every field takes 8.2% and 6.4% more than
before BCF support (239d906), and counting records or the genotype matrix 0.1 to 1.2% more. In
the same job, on eight threads, every field took 3 to 6% longer and the rest was within noise.
`Elems` in `src/reader/value.rs` says where the cost comes from and what was tried.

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
