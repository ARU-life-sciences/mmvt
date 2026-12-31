# Filter expressions (`-i`, `-e`)

`mmvt view`, `mmvt query` and `mmvt norm` take bcftools' filter expressions with `-i/--include`
and `-e/--exclude`, and `mmvt query` takes `%N_PASS(EXPR)` and the expression functions in its
formats. The language is bcftools 1.25's (`filter.c`), ported line by line, and the results are
bcftools 1.25's byte for byte, except where this page says. The library has it as
`mmvt::expr::Filter` (docs.rs has an example).

```sh
mmvt view -i 'QUAL>30 && INFO/DP>10' in.vcf.gz -o out.vcf.gz
mmvt view -e 'GT="mis" || FILTER!="PASS"' in.bcf -O b -o out.bcf
mmvt query -i 'FMT/DP>=10 & GT="het"' -f '%CHROM\t%POS[\t%SAMPLE]\n' in.vcf.gz
mmvt query -f '%CHROM\t%POS\t%SUM(FMT/AD)\t%N_PASS(GT="alt")\n' in.vcf.gz
mmvt norm -m- -i 'TYPE="snp"' in.vcf.gz -o out.vcf.gz
```

## The language

Everything in bcftools 1.25's "Filtering expressions" (`man bcftools`) is supported:

- **Columns:** `CHROM`, `POS`, `ID`, `REF`, `ALT`, `QUAL`, `FILTER`, `INFO/TAG` (or `TAG`),
  `FORMAT/TAG` and `FMT/TAG`, `GT`. A name in both INFO and FORMAT must say which.
- **Comparisons:** `=`, `==`, `!=`, `<`, `<=`, `>`, `>=`; `~` and `!~` with POSIX regular
  expressions (glibc's, ported, with `/i` for case); `@file` for a list of strings in a file
  (`ID=@ids.txt`, `INFO/GENE=@genes.txt`); `"."` for a missing value.
- **Logic:** `&&` and `||` (any sample), `&` and `|` (the same sample), and parentheses, with
  bcftools' precedence and missing-value rules: a missing value fails `=`, `<` and the rest, and
  passes `!=`. bcftools 1.25 has no `!` of its own (only in `!=` and `!~`), so `!FL` and
  `!(...)` are syntax errors in both; write `FL=0` or `-e`.
- **Arithmetic:** `+ - * /` and `%` (integer remainder), on numbers and on vectors.
- **Subscripts:** `TAG[1]`, `TAG[0,2]`, `TAG[1-]`, `TAG[*]`; for FORMAT `FMT/AD[0:1]` (sample 0,
  value 1), `FMT/AD[*:1]`, `FMT/DP[1-2]`, sample names as in `FMT/DP[@samples.txt]`.
- **Variables:** `TYPE` (`snp`, `mnp`, `indel`, `ref`, `bnd`, `other`, `overlap`), `N_ALT`,
  `N_SAMPLES`, `ILEN`, `N_MISSING`, `F_MISSING`, and `AC`, `AN`, `AF`, `MAC`, `MAF` (from INFO/AC
  and INFO/AN when the header has both, else from the genotypes, as bcftools).
- **Genotypes:** `GT="het"`, `"hom"`, `"ref"`, `"alt"`, `"mis"`, `"hap"`, `"AA"`, `"RA"`, `"Aa"`,
  `"RR"`, `"R"`, `"A"`, and genotype strings (`GT="0|1"`, `GT~"1"`).
- **Functions:** `SUM`, `MIN`, `MAX`, `AVG` (`MEAN`), `MEDIAN`, `STDEV`, `ABS`, `PHRED`, `COUNT`,
  `strlen`, `binom`, `fisher`, `N_PASS`, `F_PASS`, and the per-sample forms `SMPL_MAX`, `sMAX` and
  the rest (`smpl_count`...). Names are case-insensitive as in bcftools.

bcftools' warning about commas in strings (`ID="rs1,rs2"` is read as either) is printed as it
prints it.

## How each command uses it

- **`view`** keeps the records that pass `-i` (or fail `-e`). The expression is tested after the
  type and allele-count options (`-v`, `-m`, `-M`, `-k`, `-n`...), on the whole record: before
  `-s`/`-S` subset the samples, before `-a` and `-A` trim alleles and before INFO/AC and AN are
  recounted. So `-i 'FMT/DP[1]>10' -s A` tests the second sample of the file, as bcftools does.
- **`query`** prints the records that pass. When the expression reads FORMAT fields it also picks
  the samples printed in `[...]`: `-i 'FMT/DP>10'` prints only the samples with DP over 10, `-e`
  the others. `-F STR` (`--print-filtered`) prints the other samples too, with STR for each
  field. Under `-s`/`-S` the expression sees the samples kept. `-H` names the samples in the header
  line only when the filter reads no FORMAT field or `-F` is given, as bcftools.
- **`query` formats** take `%N_PASS(EXPR)` (outside `[...]`: how many samples pass) and the
  functions: `%SUM(FMT/AD)` outside `[...]` is per record, `%SUM(FMT/AD)` or `%sSUM(FMT/AD)` inside
  per sample. As in bcftools, the number of values a function gives is fixed by the first record;
  a record that gives another number stops mmvt where bcftools fails an assertion.
- **`norm`** normalises the records that pass and writes the others as they are: not realigned,
  split, joined, checked against the reference or removed as duplicates, and not changed by `-c c`
  or `-c C`. They still go through the sort window. The summary counts them ("left as they are by
  -i/-e", bcftools' "skipped").

Output never depends on `-j`: each thread keeps its own state.

## Where mmvt stops with an error instead

Where bcftools 1.25 reads memory it has not set, crashes or aborts, mmvt stops with an error that
says so (the message ends with "bcftools 1.25 ..."), at the record where it happens:

- `%N_PASS(EXPR)` of an expression that reads no FORMAT field (bcftools crashes, BCF-53);
- `AC`, `AN`, `AF`, `MAC` or `MAF` on a record with neither INFO/AC and AN nor samples (SIGFPE,
  BCF-54);
- comparing two FORMAT strings, `FMT/A=FMT/B` (an assertion, BCF-55);
- a negative index, `AF[-1]` (a crash, BCF-56);
- arithmetic on strings and the functions of a string (`SUM(INFO/GENE)`): bcftools computes these
  from undefined memory;
- a String tag holding numbers, or an INFO value of another type than its header line says;
- `%` by zero, or another undefined remainder;
- a GT that holds a missing integer where bcftools counts alleles;
- `fisher()` with no argument;
- per-sample values against a list of another length in arithmetic (bcftools aborts);
- arithmetic between FORMAT values of different samples, `FMT/DP[0]*FMT/DP[1]`, and a comparison
  that would read a subscripted FORMAT value at the samples the subscript leaves out (bcftools
  computes these from values it has not set);
- `binom(FMT/AD)` where the last sample's genotype names an allele past its AD values (bcftools
  reads past the record's values; for the other samples it reads the next sample's, which mmvt
  copies);
- `N_MISSING` or `F_MISSING` at a record without FORMAT/GT: bcftools' answer there depends on
  whether an earlier record had GT (BCF-57).

Per-sample operands with different numbers of values per sample stop both tools with bcftools'
message ("Incompatible number of per-sample values in comparison: 2 vs 1"). Errors have exit
status 1 and name the file and record; bcftools exits 255.

Not supported, with an error that says so: `perl:` expressions and `PERL.sub()` (bcftools needs to
be built with perl filters for them), and the `{}`, `{STR}`, `{INT}`, `{FLOAT}` placeholders of
bcftools plugins.

## Where mmvt differs

- **A tag absent from the record has no values.** bcftools keeps the values of the last record
  that had the tag in some places, and uses them: the per-sample functions and `COUNT` of a FORMAT
  field (BCF-51), the same functions in `query` formats, and `TAG=@file` of an INFO string, which
  crashes if no earlier record had the tag (BCF-52). mmvt can't copy this: with `-j`, a thread
  doesn't see the record before its first.
- **In view and norm, per-sample or not is fixed when the expression is compiled.** bcftools
  decides at run time whether a value computed from FORMAT fields (`FMT/DP*INFO/DP`,
  `SMPL_MEAN(FMT/DP)-INFO/XI`) is per-sample, at the first record where its operands have values,
  and keeps that; before such a record it compares the value as a site value, which can select
  other records and samples (BCF-57). `query` copies this: it reads the records through one filter
  state, in order, until every such value has the samples it keeps (usually after the first
  record), and on all threads from there; with `-r`/`-t` that starts at the first record they
  keep. `view` and `norm` treat the value throughout as bcftools does once it has had values, which
  can select other records where a tag the value is computed from is absent from the first
  records, or for a value that never has values, such as `INFO/DP[1]*FMT/DP` when INFO/DP has
  one value; it takes a sample subscript, as in `FMT/DP[0]*INFO/DP`, for the record to be selected
  differently.
- **query reads a VCF record without its samples when nothing reads FORMAT,** as htslib does with
  bcftools' `max_unpack`: AC, AN, AF, MAC and MAF then count no genotypes where INFO/AC or INFO/AN
  is absent, and mmvt stops where bcftools 1.25 dies of SIGFPE (BCF-54). Printing a FORMAT field
  (`%POS [%GT]`) reads the samples.
- **AC, AN, AF, MAC and MAF are each record's own.** bcftools keeps the counts it made by the
  record's address in memory, so a filter that doesn't see every record can get an earlier
  record's: `view -i` after `-m`, `-M`, `-k`, `-n`, `-v` or `-V` (`view -v snps -i 'MAF>0.05'`),
  and `query`'s `%N_PASS()` and functions with `-i`/`-e` (BCF-58). mmvt counts each record's and,
  in those cases, warns that bcftools may differ. Counts read from INFO/AC and AN, and `AF` read
  from an INFO/AF tag, are not affected.
- **`norm --old-rec-tag X` with an expression naming X** crashes bcftools 1.25 unless `-a` is
  given (BCF-59): the header it compiles the expression against is not synced after the tag's
  line is added. mmvt reads X as that line's String tag, as bcftools does with `-a`; a record
  read from the input has X only if the input had it.
- **`ID!~"x"`** is not negated in bcftools 1.25 and selects what `ID~"x"` selects (BCF-50). mmvt
  copies this to stay byte-identical. It also copies the 1.25 regression of bcftools issue #2623: an
  allele subscript on `AC` or `AF` counted from the genotypes (`AC[1]`) is ignored, and the
  expression tests all alleles.

The bugs are written up in `notes/bcftools_repros.md`, each with a test named after it in
`tests/expr.rs`.

## How it was checked

- `tests/expr.rs`: 95 expressions on a fixture of every kind of record and value, through `query
  -i` (records) and `query -e` (samples), the functions, `-F`, `-H`, `-s`, `view` with `-s` and
  `-G`, and `norm -m-`, each against bcftools 1.25's output; norm's filter with `-a`, `-m+`, `-S
  lex`, `-c s`, `-N` and `-t`; query's on two files, with `-r`, `-t` and `-v`; and BCF-50 to BCF-59
  (BCF-54 also through a query format without FORMAT fields, BCF-57 as query copies it).
- `dev/expr/bcftools_suite.py`: the 153 filter and function cases of bcftools' own `test/test.pl`
  (`test_vcf_query` and `test_vcf_view` cases with `-i`, `-e` or a function), on each case's VCF
  and BCF: 306 runs, 300 the same, 6 failing in both, none different.
- `dev/expr/fuzz_diff.sh`: random VCF and BCF files (`examples/expr_gen.rs`) and random
  expressions and query formats, through `view -i/-e` and `query` of both tools, mmvt on one and
  three threads, and each expression and format once more in a random `-r`, `-t`, two-file or `-v`
  case; see dev/README.md. After main's merge (norm ops, undeclared names, query regions and
  files, `--write-index`), 480 files (16 LSF tasks of 30 seeds, 120 records each) gave 88,800
  cases: 61,420 the same, 24,843 failing in both at the same record, 1,517 where bcftools crashed
  and mmvt stopped with an error, 1,020 refused by mmvt (bcftools reads values it has not set),
  and none different. Their first run found the two query fixes above (BCF-54 without FORMAT
  fields, 20 cases; BCF-57, 2). At 54613fc, before the regional cases, 1,600 files gave 216,000
  cases and none different.
- `dev/golden/norm_m.sh` runs `norm -i/-e` with `-m`, `-d`, `-f -c`, `--old-rec-tag` and
  `-c C` against bcftools (seeds 1 to 150: 138,744 checks, none different), `dev/golden/norm_a.sh`
  with `-a`, `-c s`, `-N`, `-S lex` and regions (seeds 1 to 300: 389,730 checks, none different),
  `dev/golden/undeclared_ops.sh` on records with names missing from the header (seeds 1 to 200:
  80,557 checks, none different), and `dev/index/fuzz_diff.sh` with `--write-index`.

## Speed

`dev/bench/expr.sh` times bcftools against mmvt on 2 million random records with 2 samples and
200,000 with 100, as BGZF and BCF, with a site expression and a per-sample one in `view -i`,
`query -i`, query's functions with `%N_PASS`, `norm -m- -i` and `norm -f -i`
(dev/bench/results/2026-12-31-expr-merged-bcftools1.25.tsv, one LSF job on an 8-core node, after
main's merge). Every output is bcftools' byte for byte, at `-j 1` and `-j 8`. On one thread mmvt
takes 0.34 to 2.29 times bcftools' wall time (median of the 24 pairs about 1.2); the node was busy,
and bcftools' own times for the same rows in an earlier run differed by up to 1.8 times. On 8
threads it is 2.3 to 10.5 times faster than bcftools, which has no threads for these commands.
Peak memory is 11 to 19 MB on one thread and 71 to 161 MB on 8 (bcftools: 4 to 5 MB); `norm -f`
counts the memory-mapped reference, 541 to 665 MB. With a filter, mmvt reads each VCF record whole as bcftools does,
so `query -i` does not get the speed-up that `query` without one has (docs/query.md).
