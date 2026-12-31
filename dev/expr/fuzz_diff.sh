#!/bin/bash
# Differential fuzzing of mmvt's filter expressions (-i/-e of view and
# query, and query's expression functions and %N_PASS) against bcftools
# 1.25.
#
# For each seed: a random VCF, expressions and query formats from
# examples/expr_gen.rs; the VCF, and on odd seeds also the BCF bcftools
# makes of it. Each expression runs as `view -i` and `view -e`, each
# format (with its -i/-e, -s, -F, -H) as `query`, through bcftools and
# through mmvt on one thread and on three with small chunks. Each
# expression and format also runs once more, on a bgzipped indexed copy
# of the VCF and a BCF without every third record, in one of these
# chosen at random (seeded): view -r, view -t, query on the two files
# (htslib's synced reader), query -r on the two, query -t, query -v (a
# list of the two files). The rules:
#   - both succeed: stdout byte for byte the same;
#   - both fail: where bcftools names a record (chrN:POS), mmvt names it;
#   - mmvt refuses what bcftools computes from memory it has not set or
#     crashes on (its message says "bcftools 1.25"): counted apart;
#   - bcftools crashes (killed by a signal) and mmvt fails: counted apart;
#   - mmvt on three threads prints and exits as on one (when it fails,
#     with the same message: how much it wrote before depends on chunks);
#   - anything else, or a command over 120 s, is a difference.
#
# usage: [K=40] fuzz_diff.sh BIN FIRST_SEED N_SEEDS [RECORDS]
#   BIN holds expr_gen, mmvt and bcftools (1.25), copied there so that the
#   binaries do not change under a running job. KEEP=1 keeps the inputs
#   that differ (in ./fuzz_diff_fail/, from where the script started).
# As an LSF array: bq -a 1-16 -m 2G -t 4h -J ediff -- \
#   "$PWD/dev/expr/fuzz_diff.sh" BIN '$((LSB_JOBINDEX*1000))' 1000
set -uo pipefail
BIN=$1
# the seed may be given as an expression of $LSB_JOBINDEX, passed quoted
eval "FIRST=\$(( $2 ))"
N=$3
RECORDS=${4:-120}
K=${K:-40}
W=$(mktemp -d -p "${TMPDIR:-/tmp}")
trap 'rm -rf "$W"' EXIT
T=${TIMEOUT:-120}
KEEPDIR=$PWD/fuzz_diff_fail
ncase=0 same=0 bothfail=0 refused=0 crashed=0 bad=0

record_in() { grep -o 'chr[0-9]*:[0-9][0-9]*' "$1" | tail -1; }

# compare: KIND DESCRIPTION, from $W/{b,m,m3}.{out,err} and brc mrc m3rc
judge() {
    local why=""
    ncase=$((ncase + 1))
    if [ "$brc" -eq 124 ] || [ "$mrc" -eq 124 ] || [ "$m3rc" -eq 124 ]; then
        why="timed out after $T s (exit bcftools $brc, mmvt $mrc, mmvt -j 3 $m3rc)"
    elif [ "$mrc" -ne "$m3rc" ] || { [ "$mrc" -eq 0 ] && ! cmp -s "$W/m.out" "$W/m3.out"; } ||
        { [ "$mrc" -ne 0 ] && [ "$(tail -n 1 "$W/m.err")" != "$(tail -n 1 "$W/m3.err")" ]; }; then
        why="three threads differ from one (exit $m3rc vs $mrc)"
    elif [ "$brc" -eq 0 ] && [ "$mrc" -eq 0 ]; then
        if cmp -s "$W/b.out" "$W/m.out"; then
            same=$((same + 1))
        else
            why="output: $(cmp "$W/b.out" "$W/m.out" 2>&1 | head -1)"
        fi
    elif [ "$brc" -ne 0 ] && [ "$mrc" -ne 0 ]; then
        local at
        at=$(record_in "$W/b.err")
        if [ -n "$at" ] && ! grep -q "$at\b" "$W/m.err"; then
            why="both fail, bcftools at $at, mmvt: $(tail -1 "$W/m.err")"
        elif [ "$brc" -gt 128 ] && [ "$brc" -lt 255 ]; then
            crashed=$((crashed + 1))
        else
            bothfail=$((bothfail + 1))
        fi
    elif [ "$mrc" -ne 0 ] && grep -q 'bcftools 1.25' "$W/m.err"; then
        refused=$((refused + 1))
    else
        why="exit bcftools $brc, mmvt $mrc: b: $(grep -v '^\[W::' "$W/b.err" | tail -1) | m: $(tail -1 "$W/m.err")"
    fi
    if [ -n "$why" ]; then
        bad=$((bad + 1))
        echo "DIFF seed=$seed $1 [$2]: $why"
        if [ "${KEEP:-0}" = 1 ]; then
            mkdir -p "$KEEPDIR"
            cp "$W/in.vcf" "$KEEPDIR/$seed.vcf"
            cp "$W/ids.txt" "$W/strs.txt" "$KEEPDIR/"
        fi
    fi
}

for ((seed = FIRST; seed < FIRST + N; seed++)); do
    rm -f "$W"/*
    "$BIN/expr_gen" --seed "$seed" --out "$W" --records "$RECORDS" --exprs "$K" --formats $((K / 4)) || {
        echo "DIFF seed=$seed generator failed"
        bad=$((bad + 1))
        continue
    }
    inputs=(in.vcf)
    if [ $((seed % 2)) = 1 ] && "$BIN/bcftools" view --no-version -Ob -o "$W/in.bcf" "$W/in.vcf" 2>/dev/null; then
        inputs+=(in.bcf)
    fi
    cd "$W" || exit 2
    for inp in "${inputs[@]}"; do
        while IFS= read -r e; do
            for flag in -i -e; do
                timeout "$T" "$BIN/bcftools" view --no-version "$flag" "$e" "$inp" >b.out 2>b.err
                brc=$?
                timeout "$T" "$BIN/mmvt" view --quiet --no-provenance -j 1 "$flag" "$e" "$inp" >m.out 2>m.err
                mrc=$?
                timeout "$T" "$BIN/mmvt" view --quiet --no-provenance -j 3 --chunk-bytes 1500 "$flag" "$e" "$inp" >m3.out 2>m3.err
                m3rc=$?
                judge "view $inp" "$flag $e"
            done
        done <exprs.txt
        while IFS= read -r line; do
            IFS=$'\t' read -ra parts <<<"$line"
            fmt=${parts[0]}
            opts=("${parts[@]:1}")
            timeout "$T" "$BIN/bcftools" query "${opts[@]}" -f "$fmt" "$inp" >b.out 2>b.err
            brc=$?
            timeout "$T" "$BIN/mmvt" query --quiet -j 1 "${opts[@]}" -f "$fmt" "$inp" >m.out 2>m.err
            mrc=$?
            timeout "$T" "$BIN/mmvt" query --quiet -j 3 --chunk-bytes 1500 "${opts[@]}" -f "$fmt" "$inp" >m3.out 2>m3.err
            m3rc=$?
            judge "query $inp" "${opts[*]} -f $fmt"
        done <formats.txt
    done
    # -r/-t, several files, -v
    if "$BIN/bcftools" view --no-version -Oz -o a.vcf.gz --write-index=tbi in.vcf 2>/dev/null &&
        "$BIN/bcftools" view --no-version -e 'POS%3==0' -Ob -o b.bcf --write-index in.vcf 2>/dev/null; then
        RANDOM=$seed
        printf 'a.vcf.gz\nb.bcf\n' >list.txt
        mapfile -t cs < <(grep -v '^#' in.vcf | cut -f1 | uniq)
        p1=$(awk -v c="${cs[0]}" '$1 == c' in.vcf | sed -n '10p' | cut -f2)
        p2=$(awk -v c="${cs[0]}" '$1 == c' in.vcf | sed -n '60p' | cut -f2)
        reg="${cs[0]}:${p1:-1}-${p2:-1000000}"
        [ ${#cs[@]} -gt 1 ] && reg="$reg,${cs[1]}"
        # regional CMD ARGS...: bcftools and mmvt (1 and 3 threads), judged
        regional() {
            local cmd=$1 nv=() mv=()
            shift
            [ "$cmd" = view ] && nv=(--no-version) && mv=(--no-provenance)
            timeout "$T" "$BIN/bcftools" "$cmd" "${nv[@]}" "$@" >b.out 2>b.err
            brc=$?
            timeout "$T" "$BIN/mmvt" "$cmd" --quiet "${mv[@]}" -j 1 "$@" >m.out 2>m.err
            mrc=$?
            timeout "$T" "$BIN/mmvt" "$cmd" --quiet "${mv[@]}" -j 3 --chunk-bytes 1500 "$@" >m3.out 2>m3.err
            m3rc=$?
            judge "$cmd (regions, files)" "$*"
        }
        f0='%CHROM:%POS %REF %ALT\n'
        while IFS= read -r e; do
            flag=-i
            [ $((RANDOM % 2)) = 1 ] && flag=-e
            case $((RANDOM % 6)) in
                0) regional view -r "$reg" "$flag" "$e" a.vcf.gz ;;
                1) regional view -t "$reg" "$flag" "$e" b.bcf ;;
                2) regional query -f "$f0" "$flag" "$e" a.vcf.gz b.bcf ;;
                3) regional query -f "$f0" -r "$reg" "$flag" "$e" b.bcf a.vcf.gz ;;
                4) regional query -f "$f0" -t "$reg" "$flag" "$e" a.vcf.gz ;;
                5) regional query -f "$f0" "$flag" "$e" -v list.txt ;;
            esac
        done <exprs.txt
        while IFS= read -r line; do
            IFS=$'\t' read -ra parts <<<"$line"
            fmt=${parts[0]}
            opts=("${parts[@]:1}")
            case $((RANDOM % 4)) in
                0) regional query "${opts[@]}" -f "$fmt" a.vcf.gz b.bcf ;;
                1) regional query "${opts[@]}" -f "$fmt" -r "$reg" a.vcf.gz ;;
                2) regional query "${opts[@]}" -f "$fmt" -t "$reg" b.bcf ;;
                3) regional query "${opts[@]}" -f "$fmt" -v list.txt b.bcf ;;
            esac
        done <formats.txt
    fi
    cd - >/dev/null || exit 2
done
echo "$ncase cases, $same same, $bothfail both failed, $crashed bcftools crashed (mmvt failed), $refused refused by mmvt (bcftools reads undefined memory), $bad differ (seeds $FIRST-$((FIRST + N - 1)))"
[ $bad = 0 ]
