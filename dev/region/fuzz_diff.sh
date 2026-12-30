#!/bin/bash
# mmvt view -r/-R against bcftools view -r/-R on random data: dev/region/fuzz_diff.sh FIRST_SEED N_SEEDS [RECORDS]
#
# Each seed makes a VCF and region lists with examples/region_gen, writes it as BGZF VCF with a
# CSI (bcftools index) and with a tabix index (tabix -p vcf; not when it has a sequence longer than
# 2^29), and as BCF with a CSI, then for every list runs `view -r LIST` on each file through
# bcftools and mmvt with a random --regions-overlap, output type (v, z, b, u; compressed output is
# compared decompressed) and thread count (mmvt -j 1 or 4), and runs -R with each regions file
# (plain, BED, two columns, tabix-indexed BED and TSV, the VCF itself) and regions given after the
# file. Exit status (0 or not) and output must be the same: on an error part way, the records before
# it. Prints `N checks, M differ`; KEEP=1 keeps the data of seeds that differ.
#
# BCFTOOLS (bgzip and tabix beside it), MMVT, GEN: the binaries.
set -u
B=${BCFTOOLS:-bcftools}
BD=$(dirname "$(command -v "$B")")
BGZIP=${BGZIP:-$BD/bgzip}
TABIX=${TABIX:-$BD/tabix}
M=${MMVT:-target/release/mmvt}
G=${GEN:-target/release/examples/region_gen}
for x in "$B" "$BGZIP" "$TABIX" "$M" "$G"; do command -v "$x" >/dev/null || { echo "missing: $x" >&2; exit 2; }; done
B=$(command -v "$B"); M=$(command -v "$M"); G=$(command -v "$G")
first=$1
n=$2
rec=${3:-3000}
checks=0
bad=0

# check FILE ARGS...: one comparison (output type and threads drawn at random)
check() {
    local f=$1
    shift
    local ot=${OTS[$((RANDOM % 4))]} j=$((RANDOM % 2 ? 4 : 1))
    "$B" view --no-version -O "$ot" "$@" "$f" "${AFTER[@]}" > b.out 2> b.err
    local be=$?
    "$M" view --no-provenance --quiet -j $j -O "$ot" "$@" "$f" "${AFTER[@]}" > m.out 2> m.err
    local me=$?
    checks=$((checks + 1))
    if [ "$ot" = z ] || [ "$ot" = b ]; then
        "$BGZIP" -dc b.out > b.dec 2>/dev/null; mv b.dec b.out
        "$BGZIP" -dc m.out > m.dec 2>/dev/null; mv m.dec m.out
    fi
    if [ $((be == 0)) -ne $((me == 0)) ] || ! cmp -s b.out m.out; then
        bad=$((bad + 1))
        keep=1
        echo "DIFF seed $seed: view -O $ot -j $j $* $f ${AFTER[*]} (exit bcftools $be, mmvt $me)"
        if [ "$ot" = b ] || [ "$ot" = u ]; then
            diff <("$B" view --no-version -H b.out 2>/dev/null) <("$B" view --no-version -H m.out 2>/dev/null) | cut -c1-200 | head -6
        else
            diff <(grep -v '^##' b.out) <(grep -v '^##' m.out) | cut -c1-200 | head -6
        fi
        head -c 300 b.err; head -c 300 m.err
    fi
}

OTS=(v z b u)
AFTER=()
for seed in $(seq "$first" $((first + n - 1))); do
    RANDOM=$seed
    w=$(mktemp -d)
    keep=0
    (
        cd "$w" || exit 1
        "$G" --seed "$seed" --out . --records "$rec" || exit 1
        "$BGZIP" -c in.vcf > c.vcf.gz && "$B" index c.vcf.gz || exit 1
        if [ ! -e big ]; then cp c.vcf.gz t.vcf.gz && "$TABIX" -p vcf t.vcf.gz || exit 1; fi
        "$B" view --no-version -Ob -o b.bcf in.vcf && "$B" index b.bcf || exit 1
        # a CSI when regions reach past 2^29
        csi=; [ -e big ] && csi=-C
        "$BGZIP" -c Rs.bed > Rs.bed.gz && "$TABIX" $csi -p bed Rs.bed.gz || exit 1
        "$BGZIP" -c Rs.tsv > Rs.tsv.gz && "$TABIX" $csi -s1 -b2 -e3 Rs.tsv.gz || exit 1
    ) > "$w/prep.log" 2>&1 || { echo "seed $seed: preparing failed"; tail -3 "$w/prep.log"; bad=$((bad + 1)); rm -rf "$w"; continue; }
    cd "$w" || exit 1
    files="c.vcf.gz b.bcf"
    [ -e big ] || files="$files t.vcf.gz"
    while IFS= read -r list; do
        for f in $files; do
            ov=$(( RANDOM % 6 ))
            ovs=(0 1 2 pos record variant)
            check "$f" --regions-overlap "${ovs[$ov]}" -r "$list"
        done
    done < regions.txt
    for f in $files; do
        for R in R.tsv R.bed R2.tsv Rs.bed.gz Rs.tsv.gz in.vcf; do
            ovs=(0 1 2)
            check "$f" --regions-overlap "${ovs[$((RANDOM % 3))]}" -R "$R"
        done
        IFS=, read -r -a AFTER < <(head -1 regions.txt)
        check "$f"
        AFTER=()
    done
    cd - > /dev/null || exit 1
    if [ $keep = 1 ] && [ "${KEEP:-0}" = 1 ]; then echo "kept $w"; else rm -rf "$w"; fi
done
echo "$checks checks, $bad differ"
[ $bad = 0 ]
