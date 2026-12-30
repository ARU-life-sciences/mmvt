#!/bin/bash
# mmvt against bcftools 1.25 where htslib's synced reader reads the input: `query -r/-R`,
# `query -t/-T`, `query A B ...`, `query -v LIST`, and `concat -a` with -d/-D, -r/-R and -G, on
# random data: dev/region/synced_diff.sh FIRST_SEED N_SEEDS [RECORDS]
#
# Each seed makes a VCF and region lists with examples/region_gen (records stacked at one POS,
# indels, symbolic alleles with INFO/END and SVLEN, gVCF blocks with FORMAT/LEN, breakends, ALT
# `.`), cuts it into 2 to 4 overlapping parts with dev/region/overlap_parts.py (records in several
# parts, some with other alleles, some twice in one part, sequence blocks in another order, header
# lines numbered apart), and writes each part as BGZF VCF with an index (tabix; a CSI from
# bcftools index when a sequence is longer than 2^29) and as BCF with a CSI (bcftools view -Ob
# --write-index). Then, with formats that make htslib parse more or less of each line (which
# changes a record's length, so what -r and -t pick):
#   - query -r LIST (each list of the seed, a random --regions-overlap) and -R FILE on one part;
#   - query -t [^]LIST / -T FILE with a random --targets-overlap, on a part, also as plain VCF;
#   - query on 2 to 4 parts (VCF and BCF mixed, in random order), alone, with -r, with -t, both;
#   - query -v LIST (2 or 3 parts), alone and with a part given after it;
#   - concat -a on the parts (VCF and BCF mixed) with -d snps|indels|both|all|exact|none, -D or
#     neither, now and then -r LIST and --regions-overlap, -G, and an output type (v, z, b, u;
#     compressed output compared decompressed).
# mmvt runs on one thread and on four with small chunks. Exit status (0 or not) and output must be
# the same as bcftools' where it succeeds; where bcftools fails, mmvt must fail too. Prints
# `N checks, M differ`; KEEP=1 keeps the data of seeds that differ. A seed whose BCF bcftools
# can't index (two records at POS 0 on a sequence) is skipped and counted.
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
here=$(cd "$(dirname "$0")" && pwd)
first=$1
n=$2
rec=${3:-800}
NL=${NL:-6}
T=${TIMEOUT:-120}
checks=0
bad=0
bfail=0
skipped=0

FMTS=('%CHROM\t%POS\t%REF\t%ALT\n' '%CHROM\t%POS\t%FILTER\t%INFO/DP\n' '%CHROM\t%POS\t%END\t%ALT\n'
    '%CHROM\t%POS\t%ALT[\t%GT:%DP]\n' '%LINE' '%CHROM:%POS %REF %ALT %QUAL %INFO/SVLEN\n')
OVS=(0 1 2 pos record variant)
OTS=(v z b u)

diffshow() {
    diff "$1" "$2" | cut -c1-200 | head -6
    head -c 300 b.err
    head -c 300 m.err
}

# q ARGS...: query through bcftools and mmvt (-j 1, and -j 4 with small chunks)
q() {
    timeout "$T" "$B" query "$@" > b.out 2> b.err
    local be=$?
    timeout "$T" "$M" query --quiet -j 1 "$@" > m.out 2> m.err
    local me=$?
    timeout "$T" "$M" query --quiet -j 4 --chunk-bytes 2000 "$@" > m4.out 2> m4.err
    local m4=$?
    cat m4.err >> m.err
    checks=$((checks + 1))
    local why=
    if grep -q panicked m.err; then
        why="mmvt panicked"
    elif [ $me -ne $m4 ] || ! cmp -s m.out m4.out; then
        why="mmvt -j 4 differs from -j 1 (exit $m4, $me)"
    elif [ $be -ne 0 ]; then
        bfail=$((bfail + 1))
        [ $me -eq 0 ] && why="bcftools fails (exit $be), mmvt does not"
    elif [ $me -ne 0 ]; then
        why="mmvt fails, bcftools does not"
    elif ! cmp -s b.out m.out; then
        why="output differs"
    fi
    if [ -n "$why" ]; then
        bad=$((bad + 1))
        keep=1
        echo "DIFF seed $seed: query $*: $why"
        diffshow b.out m.out
    fi
}

# c ARGS...: concat through bcftools and mmvt (output type and threads drawn at random)
c() {
    local ot=${OTS[$((RANDOM % 4))]} j=$((RANDOM % 2 ? 4 : 1))
    timeout "$T" "$B" concat --no-version -O "$ot" "$@" -o b.out > /dev/null 2> b.err
    local be=$?
    timeout "$T" "$M" concat --no-provenance --quiet -j $j --chunk-bytes 3000 -O "$ot" "$@" -o m.out 2> m.err
    local me=$?
    checks=$((checks + 1))
    if [ "$ot" = z ] || [ "$ot" = b ]; then
        "$BGZIP" -dc b.out > b.dec 2>/dev/null; mv b.dec b.out
        "$BGZIP" -dc m.out > m.dec 2>/dev/null; mv m.dec m.out
    fi
    local why=
    if grep -q panicked m.err; then
        why="mmvt panicked"
    elif [ $be -ne 0 ]; then
        bfail=$((bfail + 1))
        [ $me -eq 0 ] && why="bcftools fails (exit $be), mmvt does not"
    elif [ $me -ne 0 ]; then
        why="mmvt fails, bcftools does not"
    elif ! cmp -s b.out m.out; then
        why="output differs"
    fi
    if [ -n "$why" ]; then
        bad=$((bad + 1))
        keep=1
        echo "DIFF seed $seed: concat -O $ot -j $j $*: $why"
        if [ "$ot" = b ] || [ "$ot" = u ]; then
            diffshow <("$B" view --no-version -H b.out 2>/dev/null) <("$B" view --no-version -H m.out 2>/dev/null)
        else
            diffshow <(grep -v '^##' b.out) <(grep -v '^##' m.out)
        fi
    fi
    rm -f b.out m.out
}

pick() { local a=("$@"); echo "${a[$((RANDOM % ${#a[@]}))]}"; }
fmt() { pick "${FMTS[@]}"; }
# some of the parts, VCF or BCF each, in random order
someparts() {
    local want=$1 out=() i
    local order
    mapfile -t order < <(seq 0 $((K - 1)) | shuf --random-source=<(yes "$seed$RANDOM"))
    for i in "${order[@]:0:$want}"; do
        if [ $((RANDOM % 2)) = 0 ]; then out+=("p$i.vcf.gz"); else out+=("p$i.bcf"); fi
    done
    echo "${out[@]}"
}

for seed in $(seq "$first" $((first + n - 1))); do
    RANDOM=$seed
    w=$(mktemp -d)
    keep=0
    (
        cd "$w" || exit 1
        "$G" --seed "$seed" --out . --records "$rec" || exit 1
        python3 -I "$here/overlap_parts.py" "$seed" in.vcf . > k.txt || exit 1
        for ((i = 0; i < $(cat k.txt); i++)); do
            "$BGZIP" -c "p$i.vcf" > "p$i.vcf.gz" || exit 1
            if [ -e big ]; then "$B" index "p$i.vcf.gz" || exit 1; else "$TABIX" -p vcf "p$i.vcf.gz" || exit 1; fi
            # htslib can't index two records at POS 0 on one sequence: skip the seed
            "$B" view --no-version -Ob --write-index -o "p$i.bcf" "p$i.vcf" || exit 3
        done
    ) > "$w/prep.log" 2>&1
    case $? in
        0) ;;
        3) skipped=$((skipped + 1)); rm -rf "$w"; continue ;;
        *) echo "seed $seed: preparing failed"; tail -3 "$w/prep.log"; bad=$((bad + 1)); rm -rf "$w"; continue ;;
    esac
    cd "$w" || exit 1
    K=$(cat k.txt)
    mapfile -t lists < <(head -n "$NL" regions.txt)
    # one part: -r, -R
    for list in "${lists[@]}"; do
        q -f "$(fmt)" --regions-overlap "$(pick "${OVS[@]}")" -r "$list" "$(someparts 1)"
    done
    for R in R.tsv R.bed R2.tsv; do
        q -f "$(fmt)" --regions-overlap "$(pick "${OVS[@]}")" -R "$R" "$(someparts 1)"
    done
    # one part: -t, -T (also on plain VCF: no index needed)
    for list in "${lists[@]}"; do
        x=$(pick "" "^")
        f=$(pick p0.vcf "$(someparts 1)")
        q -f "$(fmt)" --targets-overlap "$(pick "${OVS[@]}")" -t "$x$list" "$f"
    done
    for R in R.tsv R.bed R2.tsv; do
        q -f "$(fmt)" --targets-overlap "$(pick "${OVS[@]}")" -T "$(pick "" "^")$R" "$(someparts 1)"
    done
    # several parts
    for ((t = 0; t < 8; t++)); do
        nf=$((2 + RANDOM % (K - 1)))
        read -r -a ps <<< "$(someparts $nf)"
        list=$(pick "${lists[@]}")
        case $((t % 4)) in
            0) q -f "$(fmt)" "${ps[@]}" ;;
            1) q -f "$(fmt)" --regions-overlap "$(pick "${OVS[@]}")" -r "$list" "${ps[@]}" ;;
            2) q -f "$(fmt)" --targets-overlap "$(pick "${OVS[@]}")" -t "$(pick "" "^")$list" "${ps[@]}" ;;
            3) q -f "$(fmt)" -r "$list" -t "$(pick "${lists[@]}")" --targets-overlap "$(pick "${OVS[@]}")" "${ps[@]}" ;;
        esac
    done
    # -v
    read -r -a ps <<< "$(someparts $((K > 2 ? 3 : 2)))"
    printf '%s\n' "${ps[@]}" > list.txt
    # (-H with %LINE fails in bcftools: BCF-20)
    q -H -f "${FMTS[$((RANDOM % 4))]}" -v list.txt
    q -f "$(fmt)" -r "$(pick "${lists[@]}")" -v list.txt
    q -f "$(fmt)" -v list.txt "$(someparts 1)"
    # concat -a
    for ((t = 0; t < 10; t++)); do
        nf=$((2 + RANDOM % (K - 1)))
        read -r -a ps <<< "$(someparts $nf)"
        args=(-a)
        d=$(pick none none none snps indels both all exact none-mode -D)
        case $d in none) ;; -D) args+=(-D) ;; none-mode) args+=(-d none) ;; *) args+=(-d "$d") ;; esac
        if [ $((RANDOM % 3)) = 0 ]; then
            args+=(-r "$(pick "${lists[@]}")")
            [ $((RANDOM % 2)) = 0 ] && args+=(--regions-overlap "$(pick "${OVS[@]}")")
        fi
        [ $((RANDOM % 4)) = 0 ] && args+=(-G)
        c "${args[@]}" "${ps[@]}"
    done
    cd - > /dev/null || exit 1
    if [ $keep = 1 ] && [ "${KEEP:-0}" = 1 ]; then echo "kept $w"; else rm -rf "$w"; fi
done
echo "seeds $first..$((first + n - 1)): $checks checks ($bfail where bcftools fails), $bad differ; $skipped seeds skipped (two records at POS 0 that htslib can't index)"
[ $bad = 0 ]
