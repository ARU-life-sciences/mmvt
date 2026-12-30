#!/bin/bash
# robust.sh BIN SEED N: robustness fuzz of mmvt query's parser and printers.
# BIN holds reader_gen (release), query_gen_fuzz (examples/query_gen built with
# --profile fuzz: overflow checks, panics caught) and bcftools. N random and
# garbled formats run on a VCF, its BCF and a VCF with undefined tags, at 1 and
# 3 threads; query_gen prints the counts and exits 1 on a panic or a
# difference between thread counts. As an LSF array:
#   bq -a 1-5 -m 2G -t 3h -J qrobust -- "TMPDIR=/tmp $PWD/robust.sh BIN \$((LSB_JOBINDEX+500)) 20000"
set -uo pipefail
BIN=$1 SEED=$2 N=$3
W=$(mktemp -d -p "${TMPDIR:-/tmp}"); trap 'rm -rf "$W"' EXIT
ns=$((SEED % 5))
"$BIN/reader_gen" --seed "$SEED" --records 300 --samples $ns --defined > "$W/r.vcf"
"$BIN/bcftools" view -Ob -o "$W/r.bcf" "$W/r.vcf" 2>/dev/null
"$BIN/reader_gen" --seed "$SEED" --records 300 --samples $ns > "$W/u.vcf"
rc=0
for f in r.vcf r.bcf u.vcf; do
    [ -s "$W/$f" ] || continue
    echo "$f ($ns samples):"
    TMPDIR=$W "$BIN/query_gen_fuzz" --run "$W/$f" --seed "$SEED" --n "$N" --garbage || rc=1
done
exit $rc
