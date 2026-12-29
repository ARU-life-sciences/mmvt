#!/bin/bash
# Robustness fuzzing of the VCF reader (examples/reader_fuzz.rs, built
# with --profile fuzz): mutated fixtures and random VCFs must give records
# or errors, never a panic, hang or huge allocation, and one thread and
# three must agree.
#
# usage: fuzz_robust.sh BIN DATA SEED ITERS
#   BIN holds reader_fuzz and reader_gen, DATA the VCFs to mutate (a copy
#   of tests/data/reader/*.vcf and tests/data/edge/*.vcf), both copied to
#   scratch so they do not change under a running job. Failing inputs go
#   to ./fuzz_fail/.
# As an LSF array: bq -a 1-16 -m 4G -t 2h -J rfuzz -- \
#   "$PWD/dev/reader/fuzz_robust.sh" BIN DATA '$LSB_JOBINDEX' 20000
set -euo pipefail
BIN=$1
DATA=$2
# the seed may be given as an expression of $LSB_JOBINDEX, passed quoted
eval "SEED=\$(( $3 ))"
ITERS=$4
W=$(mktemp -d -p "${TMPDIR:-/tmp}")
trap 'rm -rf "$W"' EXIT
for k in 1 2 3 4; do
    "$BIN/reader_gen" --seed $((SEED * 10 + k)) --records 60 --samples $((k % 4)) > "$W/g$k.vcf"
done
"$BIN/reader_fuzz" --seed "$SEED" --iters "$ITERS" --keep fuzz_fail \
    "$DATA"/*.vcf "$W"/g*.vcf
