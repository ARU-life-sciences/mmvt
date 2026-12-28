#!/usr/bin/env bash
# Differential test of mmvt against bcftools 1.25 on seeded random data
# (examples/gen_vcf.rs). For each seed, a clean set and a --bad one:
#   - mmvt's writer: `bcftools view --no-version` gives back the same bytes;
#   - mmvt norm = bcftools norm -f ref.fa --no-version, under -c e, w, x, wx,
#     c, C, wc and xC (the same success or failure; the same bytes, and the
#     same realigned and case-changed counts, on success), at 1 and 4
#     threads (4 KiB chunks), and at --site-win 0, 10 and 50;
#   - the writer normalising as it writes = bcftools norm (-c e, or -c w
#     for the bad set);
#   - BGZF in and out (and bcftools can index the output), gzip on stdin;
#   - the ##mm= provenance line survives bcftools view.
#
# usage: dev/golden/run.sh FIRST_SEED LAST_SEED [WORKDIR]
#   BCFTOOLS: bcftools 1.25 [bcftools on PATH]
#   MMVT, GEN: the binaries [target/release/mmvt, target/release/examples/gen_vcf]
#   KEEP=1 keeps the directory of a seed that differs
# Prints a line per check that differs, then "N checks, M differ"; exit 1 if any.
set -uo pipefail
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/../.." && pwd)
MMVT=${MMVT:-$repo/target/release/mmvt}
GEN=${GEN:-$repo/target/release/examples/gen_vcf}
BCFTOOLS=${BCFTOOLS:-bcftools}
first=$1
last=$2
base=${3:-${TMPDIR:-/tmp}}
mkdir -p "$base"
"$BCFTOOLS" --version 2>/dev/null | head -1 | grep -q '^bcftools 1.25$' ||
    { echo "run.sh: needs bcftools 1.25 (set BCFTOOLS to its path)" >&2; exit 2; }
bcftools() { "$BCFTOOLS" "$@"; }

n=0
bad=0
check() { # NAME COMMAND...: the check passes when COMMAND succeeds
    local name=$1
    shift
    n=$((n + 1))
    if ! "$@"; then
        bad=$((bad + 1))
        keep=1
        echo "DIFF seed=$seed $name"
    fi
}
same() { cmp -s "$1" "$2"; }
both() { [ $(($1 == 0)) -eq $(($2 == 0)) ]; }

# output files are named after -c, with C as U (macOS file names ignore case)
for seed in $(seq "$first" "$last"); do
    w=$(mktemp -d "$base/mmvt-golden-$seed.XXXX")
    keep=0
    for mode in clean bad; do
        d=$w/$mode
        flag=
        [ $mode = bad ] && flag=--bad
        if ! "$GEN" --seed "$seed" --out "$d" $flag --records $((200 + seed % 7 * 100)) 2>"$w/gen.$mode.err"; then
            check "$mode generator" false
            continue
        fi
        cd "$d" || exit 2
        bcftools view --no-version raw.vcf >view.vcf 2>view.err
        check "$mode writer = bcftools view" same raw.vcf view.vcf
        for c in e w x wx c C wc xC; do
            bcftools norm -f ref.fa --no-version -c $c raw.vcf >b.${c//C/U}.vcf 2>b.${c//C/U}.err
            bs=$?
            "$MMVT" norm -q -f ref.fa --no-provenance -c $c -j 1 raw.vcf >m.${c//C/U}.vcf 2>m.${c//C/U}.err
            ms=$?
            check "$mode -c $c exit status (bcftools $bs, mmvt $ms)" both $bs $ms
            if [ $bs -eq 0 ] && [ $ms -eq 0 ]; then
                check "$mode -c $c" same b.${c//C/U}.vcf m.${c//C/U}.vcf
                "$MMVT" norm -q -f ref.fa --no-provenance -c $c -j 4 --chunk-bytes 4096 raw.vcf >m4.${c//C/U}.vcf 2>/dev/null
                check "$mode -c $c -j 4" same b.${c//C/U}.vcf m4.${c//C/U}.vcf
                # the realigned and case-changed counts are bcftools'
                bt=$(sed -n 's/^Lines .*:\t\([0-9]*\)\/[0-9]*\/[0-9]*\/\([0-9]*\)\/.*/\1 \2/p' b.${c//C/U}.err)
                bt="$bt $(sed -n 's/^Records with case changed:\t//p' b.${c//C/U}.err)"
                ml=$("$MMVT" norm -f ref.fa --no-provenance -c $c raw.vcf 2>&1 >/dev/null | grep ' records, ')
                mt=$(sed -n 's/.* \([0-9,]*\) records, \([0-9,]*\) realigned.*/\1 \2/p' <<<"$ml" | tr -d ,)
                mc=$(sed -n 's/.*, \([0-9,]*\) with letter case changed.*/\1/p' <<<"$ml" | tr -d ,)
                mt="$mt ${mc:-0}"
                check "$mode -c $c counts (bcftools '$bt', mmvt '$mt')" test "$bt" = "$mt"
            fi
        done
        c=e
        [ $mode = bad ] && c=w
        check "$mode writer with reference = norm -c $c" same b.${c//C/U}.vcf norm.vcf
        for win in 0 10 50; do
            bcftools norm -f ref.fa --no-version -c $c -w $win raw.vcf >bw.vcf 2>/dev/null
            "$MMVT" norm -q -f ref.fa --no-provenance -c $c -w $win -j 3 --chunk-bytes 4096 raw.vcf >mw.vcf 2>/dev/null
            check "$mode -c $c -w $win" same bw.vcf mw.vcf
        done
        bcftools view --no-version -Oz -o raw.vcf.gz raw.vcf
        "$MMVT" norm -q -f ref.fa --no-provenance -c $c -j 2 raw.vcf.gz -o out.vcf.gz
        gzip -dc out.vcf.gz >out.vcf
        check "$mode BGZF in and out" same out.vcf b.${c//C/U}.vcf
        # bcftools writes some records out of order (moved further than the
        # site window, or a <DEL> of unknown length moved to position 1),
        # and so does mmvt; sorted output must index
        if awk -F'\t' '!/^#/ { if ($1 == c && $2 + 0 < p) exit 1; c = $1; p = $2 + 0 }' out.vcf; then
            check "$mode bcftools indexes the BGZF output" bcftools index -f -t out.vcf.gz
        fi
        gzip -c raw.vcf | "$MMVT" norm -q -f ref.fa --no-provenance -c $c >stdin.vcf 2>/dev/null
        check "$mode gzip on stdin" same stdin.vcf b.${c//C/U}.vcf
        "$MMVT" norm -q -f ref.fa -c $c raw.vcf -o prov.vcf 2>/dev/null
        bcftools view --no-version prov.vcf >prov.view.vcf 2>/dev/null
        check "$mode provenance line kept by bcftools" same prov.vcf prov.view.vcf
        check "$mode provenance line written" grep -q '^##mm={' prov.vcf
        cd "$w" || exit 2
    done
    if [ $keep = 1 ] && [ "${KEEP:-0}" = 1 ]; then
        echo "kept $w"
    else
        rm -rf "$w"
    fi
done
echo "$n checks, $bad differ (seeds $first-$last)"
[ $bad = 0 ]
