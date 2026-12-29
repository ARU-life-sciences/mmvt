#!/bin/bash
# Robustness fuzzing of the reader (examples/reader_fuzz.rs, built with
# --profile fuzz): mutated fixtures and random VCFs and BCFs must give
# records or errors, never a panic, hang or huge allocation; one thread
# and three must agree, and so must a BCF read from its values and read
# through its text.
#
# usage: fuzz_robust.sh BIN DATA SEED ITERS
#   BIN holds reader_fuzz and reader_gen, and to fuzz BCF too, bcftools and
#   bgzip; DATA the VCFs and BCFs to mutate (a copy of
#   tests/data/reader/*.vcf and tests/data/edge/*.vcf, and BCFs written
#   from them without compression: `bcftools view -Ou X.vcf | bgzip -dc`),
#   both copied to scratch so they do not change under a running job.
#   Failing inputs go to ./fuzz_fail/.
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
    if [ -x "$BIN/bcftools" ] && [ -x "$BIN/bgzip" ]; then
        "$BIN/reader_gen" --seed $((SEED * 10 + k)) --records 60 --samples $((k % 4)) --defined |
            "$BIN/bcftools" view -Ou 2> /dev/null | "$BIN/bgzip" -dc > "$W/g$k.bcf"
    fi
done
shopt -s nullglob
"$BIN/reader_fuzz" --seed "$SEED" --iters "$ITERS" --keep fuzz_fail \
    "$DATA"/*.vcf "$DATA"/*.bcf "$W"/g*.vcf "$W"/g*.bcf
