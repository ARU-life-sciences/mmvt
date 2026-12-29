#!/bin/bash
# Makes the expected outputs of the reader's fixtures with bcftools 1.25:
#   tests/data/reader/X.view.vcf   = bcftools view --no-version X.vcf
#   tests/data/reader/X.query.tsv  = bcftools query -f FORMAT X.vcf
# where FORMAT is what `reader_check format X.vcf` prints (the fixed
# columns, every INFO tag, every FORMAT tag per sample).
#
# One named change, for one htslib bug (see docs/reader.md):
# - empty_strings.vcf: bcftools view writes an empty FORMAT String as a
#   NUL byte when no sample's value is longer; the NUL is deleted. Its
#   query output is not kept: bcftools query drops a sample whose FORMAT
#   String is empty from the [...] part.
#
# usage: BCFTOOLS=/path/to/bcftools-1.25 dev/reader/expected.sh
# (run from the repo root, after dev/reader/make_fixtures.py)
set -euo pipefail
B=${BCFTOOLS:?set BCFTOOLS to bcftools 1.25}
$B --version | head -1 | grep -q 'bcftools 1.25' || { echo "need bcftools 1.25" >&2; exit 1; }
cargo build --quiet --release --example reader_check
RC=${CARGO_TARGET_DIR:-target}/release/examples/reader_check
D=tests/data/reader
for f in "$D"/*.vcf; do
    case $f in *.view.vcf) continue ;; esac
    x=${f%.vcf}
    $B view --no-version "$f" 2>/dev/null | tr -d '\000' > "$x.view.vcf"
    if [ "$(basename "$f")" != empty_strings.vcf ]; then
        $B query -f "$($RC format "$f")" "$f" 2>/dev/null > "$x.query.tsv"
    fi
done
ls -l "$D"
