# Names missing from the header

A VCF record may use a contig, FILTER, INFO or FORMAT name that its header does not define. htslib
reads such a record with a warning, after adding a line for the name to the header it holds in
memory:

```text
##contig=<ID=chr2>
##FILTER=<ID=q10,Description="Dummy">
##INFO=<ID=XI,Number=1,Type=String,Description="Dummy">
##FORMAT=<ID=XF,Number=1,Type=String,Description="Dummy">
```

The lines are added in the order the records meet the names (in a record: CHROM, FILTER, INFO,
FORMAT), and each takes the next number in htslib's dictionary. An INFO name the header has only as
FORMAT (or the other way round) gets a line too, and keeps its number. What bcftools 1.25 then
writes depends on the command, because each command writes through a header it made before it read
the first record, which lacks those lines. mmvt reads such records with every command and option,
and writes what bcftools writes, byte for byte, wherever bcftools writes something. It warns once
for each name, with the record that first used it.

## What each command writes

- **`view`, VCF out.** Records are written with their names and the header as it was, as bcftools
  writes them. This holds for every option: `-v`, `-m`, `-c`, `-f`, `-k`, `-u` and the rest read the
  records as htslib does.
- **`view` subsetting samples** (`-s`, `-S`, `-G`). bcftools stops at the first record that adds a
  line, unless `-f`, `-t` or `-r` left that record out ("Undefined tags in the header, cannot proceed
  in the sample subset mode"), and also at a later record, written as VCF, that uses such a name
  ("Invalid BCF"). mmvt stops at the same records, with exit status 1.
- **`norm`, every option.** `-f`, `-m -`, `-m +`, `-d`, `-D`, `--old-rec-tag`, `-a`, `-N`, `-t`,
  `-T`, `-r`, `-R` and `-c` (`s` included) read the records. A record that `-m -` splits or `-m +`
  joins loses the INFO and FORMAT fields (GT too) whose lines htslib added, as in bcftools, which
  builds the new records through its first header (BCF-60 in notes/bcftools_repros.md). mmvt says
  how many fields it left out. Other records keep them, atoms from `-a` included (bcftools atomizes
  through the header htslib adds the lines to). A line that `-t`/`-T` leaves out gives its names
  their numbers all the same; a record that `-r`/`-R` finds in the index but leaves out under
  `--regions-overlap pos` or `variant` does not (docs/norm_ops.md). To VCF, bcftools fails at the first record it writes that uses such a name; mmvt writes every
  record with its names and the header as it was (a divergence: there is nothing of bcftools'
  to match).
- **`query`** reads the records; `%INFO/XI` for a name missing from the header is an error at the
  start, as in bcftools.
- **`sort`** refuses the first record that uses such a name, as bcftools does.
- **`concat`**, VCF to VCF, copies record lines; a contig missing from the merged header is an
  error, as in bcftools. To BCF, both refuse such names (docs/concat.md).

## BCF output

bcftools 1.25 writes BCF with the header it started with, so a record that uses one of these names
holds a number that header doesn't define. `bcftools view` refuses to write it ("Unchecked error"),
and `bcftools norm` writes it into a file that can't be read back (BCF-03). mmvt writes the same
records, byte for byte, and puts in the header the lines that the records written use, with
htslib's numbers (`IDX=`), in the order htslib added them, before mmvt's `##mm=` line. So bcftools
reads mmvt's BCF back. A name whose records were all left out (by a filter, `-c x`, or a split or
join that dropped the field) gets no line, and when no record written uses any such name the header
is bcftools' own. Names in records left out still take their numbers, as htslib reads every record.

There is no first pass over the input. A BCF file (`-o x.bcf`) has its header written again at the
end if records used such names (the file is copied once, and only then). BCF to stdout holds the
first 32 chunks of input (32 MiB) back; a name first used by a record written after them is an
error that says to write to a file or to add the line. With `-W` the index follows the header: bcftools'
index with every offset moved by the header's growth (docs/index.md).

## Names in BCF input

A BCF record that uses a number its header doesn't define is an error in mmvt and in bcftools
(htslib's `bcf_record_check`); the messages and exit statuses differ.

## NUL bytes

htslib stops at a NUL byte in the FORMAT column or in the first as many sample columns as the
header has samples ("Unexpected character found in FORMAT fields", or "Couldn't read GT data").
mmvt `view`, `norm` (every option, VCF to VCF included) and `sort` stop at the same record. A NUL
after the last sample column or after FORMAT `.` passes in both. `concat` VCF to VCF copies lines,
as bcftools does. `query` reads what its format needs, as bcftools does, but a NUL in the FORMAT
column passes in `mmvt query` where bcftools stops. Elsewhere in a line (ID, REF, QUAL, FILTER,
INFO) htslib stops or cuts the line short; mmvt reads the NUL as an ordinary byte (docs/reader.md).

## Tests

- `tests/undeclared.rs` (cargo test): the cases above, with bcftools 1.25's output, BCF-60 included.
- `dev/golden/undeclared_ops.sh` against bcftools on files from `examples/gen_multi --undeclared`
  (names missing from the header, each first used part way through the file), for norm, view,
  query, sort and concat, VCF and BCF out, 1 and 3 threads (dev/README.md).
- `dev/golden/undeclared.sh` against bcftools on generated files with a third of their header
  lines dropped, for plain `view` and `norm -f` (docs/bcf.md).
