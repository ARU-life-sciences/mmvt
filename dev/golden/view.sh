#!/usr/bin/env bash
# Differential test of mmvt view's subsetting and filtering options against
# bcftools view 1.25 on seeded random data (examples/gen_view.rs). For each
# seed, a VCF and a list of random option sets; each set is run on VCF and
# BCF input, to VCF (byte for byte) and uncompressed BCF (byte for byte),
# with mmvt at 1 thread and at 3 threads on small chunks. Both tools must
# succeed or both fail.
#
# usage: dev/golden/view.sh FIRST_SEED LAST_SEED [WORKDIR]
#   BCFTOOLS: bcftools 1.25 [bcftools on PATH]
#   MMVT, GEN: the binaries [target/release/mmvt, target/release/examples/gen_view]
#   OPTS: option sets per seed [30]; SAMPLES: samples per file [0 to 11, by seed]
#   KEEP=1 keeps the directory of a seed that differs
# Prints a line per check that differs, then "N checks, M differ"; exit 1 if any.
set -uo pipefail
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/../.." && pwd)
MMVT=${MMVT:-$repo/target/release/mmvt}
GEN=${GEN:-$repo/target/release/examples/gen_view}
BCFTOOLS=${BCFTOOLS:-bcftools}
OPTS=${OPTS:-30}
first=$1
last=$2
base=${3:-${TMPDIR:-/tmp}}
mkdir -p "$base"
"$BCFTOOLS" --version 2>/dev/null | head -1 | grep -q '^bcftools 1.25$' ||
    { echo "view.sh: needs bcftools 1.25 (set BCFTOOLS to its path)" >&2; exit 2; }

n=0
bad=0
ok=0
for seed in $(seq "$first" "$last"); do
    w=$(mktemp -d "$base/mmvt-view-$seed.XXXX")
    keep=0
    if ! "$GEN" --seed "$seed" --out "$w" --records $((150 + seed % 5 * 100)) --opts "$OPTS" ${SAMPLES:+--samples "$SAMPLES"} 2>"$w/gen.err"; then
        n=$((n + 1)); bad=$((bad + 1)); echo "DIFF seed=$seed generator"; continue
    fi
    cd "$w" || exit 2
    if ! "$BCFTOOLS" view --no-version -Ou -o in.bcf in.vcf 2>in.err; then
        # input bcftools can't read: mmvt must refuse it too
        n=$((n + 1))
        if "$MMVT" view --quiet --no-provenance in.vcf >/dev/null 2>&1; then
            bad=$((bad + 1)); echo "DIFF seed=$seed input"
        fi
        cd "$base" || exit 2
        rm -rf "$w"
        continue
    fi
    i=0
    while IFS= read -r o; do
        i=$((i + 1))
        for inp in in.vcf in.bcf; do
            for ot in v u; do
                # shellcheck disable=SC2086
                "$BCFTOOLS" view --no-version $o -O$ot "$inp" >b.$i.$ot 2>b.err
                bs=$?
                for j in 1 3; do
                    n=$((n + 1))
                    # shellcheck disable=SC2086
                    "$MMVT" view --quiet --no-provenance -j $j --chunk-bytes 2000 $o -O$ot "$inp" >m.$i.$ot 2>m.err
                    ms=$?
                    if [ $((bs == 0)) -ne $((ms == 0)) ]; then
                        bad=$((bad + 1)); keep=1
                        echo "DIFF seed=$seed [$o] $inp -O$ot -j$j: exit status bcftools $bs, mmvt $ms"
                    elif [ $bs -eq 0 ] && ! cmp -s b.$i.$ot m.$i.$ot; then
                        bad=$((bad + 1)); keep=1
                        echo "DIFF seed=$seed [$o] $inp -O$ot -j$j"
                    elif [ $bs -eq 0 ]; then
                        ok=$((ok + 1))
                    fi
                done
            done
        done
        [ "$keep" = 1 ] || rm -f b.$i.* m.$i.*
    done <opts.txt
    cd "$base" || exit 2
    if [ "$keep" = 1 ] && [ "${KEEP:-0}" = 1 ]; then
        echo "kept $w"
    else
        rm -rf "$w"
    fi
done
echo "$n checks ($ok with output compared), $bad differ"
[ "$bad" -eq 0 ]
