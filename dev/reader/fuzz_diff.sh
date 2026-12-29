#!/bin/bash
# Differential fuzzing of the VCF reader against bcftools 1.25: random VCFs
# from examples/reader_gen.rs, read by examples/reader_check.rs (on one
# thread and on three) and by bcftools view / query; every output must be
# byte for byte the same. A file both refuse must be refused at the same
# record (CHROM:POS in bcftools' error and mmvt's).
#
# usage: fuzz_diff.sh BIN FIRST_SEED N_SEEDS [RECORDS]
#   BIN holds reader_gen, reader_check and bcftools (1.25), copied there so
#   the binaries do not change under a running job. Samples per file are
#   seed % 5 (0 = sites only). KEEP=1 keeps the inputs that differ (in
#   ./fuzz_diff_fail/).
# As an LSF array: bq -a 1-16 -m 2G -t 2h -J rdiff -- \
#   "$PWD/dev/reader/fuzz_diff.sh" BIN '$((LSB_JOBINDEX*1000))' 1000
set -uo pipefail
BIN=$1
# the seed may be given as an expression of $LSB_JOBINDEX, passed quoted
eval "FIRST=\$(( $2 ))"
N=$3
RECORDS=${4:-300}
W=$(mktemp -d -p "${TMPDIR:-/tmp}")
trap 'rm -rf "$W"' EXIT
nf=0 nrec=0 bad=0 refused=0
for ((s = FIRST; s < FIRST + N; s++)); do
    f=$W/r.vcf
    "$BIN/reader_gen" --seed "$s" --records "$RECORDS" --samples $((s % 5)) > "$f"
    nf=$((nf + 1))
    nrec=$((nrec + RECORDS))
    "$BIN/bcftools" view --no-version "$f" > "$W/b.view" 2> "$W/b.err"
    brc=$?
    "$BIN/reader_check" view "$f" > "$W/m.view" 2> "$W/m.err"
    mrc=$?
    fmt=$("$BIN/reader_check" format "$f")
    "$BIN/bcftools" query -f "$fmt" "$f" > "$W/b.query" 2> /dev/null
    "$BIN/reader_check" query "$f" > "$W/m.query" 2>> "$W/m.err"
    "$BIN/reader_check" query "$f" -j 3 > "$W/m3.query" 2>> "$W/m.err"
    "$BIN/reader_check" view "$f" -j 3 > "$W/m3.view" 2>> "$W/m.err"
    why=""
    if [ $brc -ne 0 ] && [ $mrc -ne 0 ]; then
        # both refuse the file: at the same record?
        bat=$(grep '^\[E::' "$W/b.err" | grep -oE ' at [^ ]+:[0-9]+' | head -1 | cut -c5-)
        mat=$(grep -oE 'line [0-9]+: [^ ]+:[0-9]+' "$W/m.err" | head -1 | sed 's/^line [0-9]*: //')
        if [ -n "$bat" ] && [ "$bat" = "$mat" ]; then
            refused=$((refused + 1))
            continue
        fi
        why="both refuse, bcftools at '$bat', mmvt at '$mat': $(tail -1 "$W/m.err")"
    elif [ $brc -ne 0 ] || [ $mrc -ne 0 ]; then
        why="exit codes bcftools $brc, mmvt $mrc: $(tail -1 "$W/m.err")"
    elif ! cmp -s "$W/b.view" "$W/m.view"; then
        why="view: $(cmp "$W/b.view" "$W/m.view" | head -1)"
    elif ! cmp -s "$W/b.query" "$W/m.query"; then
        why="query: $(cmp "$W/b.query" "$W/m.query" | head -1)"
    elif ! cmp -s "$W/m.view" "$W/m3.view" || ! cmp -s "$W/m.query" "$W/m3.query"; then
        why="three threads differ from one"
    fi
    if [ -n "$why" ]; then
        bad=$((bad + 1))
        echo "DIFF seed $s: $why"
        if [ "${KEEP:-0}" = 1 ]; then
            mkdir -p fuzz_diff_fail
            cp "$f" "fuzz_diff_fail/seed$s.vcf"
        fi
    fi
done
echo "seeds $FIRST..$((FIRST + N - 1)): $nf files, $nrec records, $bad differ, $refused refused by both at the same record"
[ $bad -eq 0 ]
