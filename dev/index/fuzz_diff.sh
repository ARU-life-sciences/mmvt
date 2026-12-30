#!/bin/bash
# mmvt --write-index against bcftools --write-index on random data:
# dev/index/fuzz_diff.sh FIRST_SEED N_SEEDS [RECORDS]
#
# Each seed makes two sorted VCFs: examples/region_gen's (symbolic alleles with END and SVLEN, gVCF
# <*> with FORMAT/LEN, `*`, POS 0, empty sequences, one seed in four a sequence over 2^29) and
# dev/index/gen_many.py's (up to 3,000 sequences, some without a length, lines over a BGZF block,
# END past the next records, records past 2^29 that an index can't hold). Each is written by
# `bcftools view` and `mmvt view` with --write-index as BGZF VCF with a CSI and a tabix index
# (--write-index=tbi) and as BCF (CSI), from VCF and from BCF input, at a random level (-O z0..z9,
# b0..b9 or the default) and mmvt -j 1 or 8. Exit status (0 or not), the data and the index must
# be the same bytes. Then `bcftools index` (and `tabix -p vcf` for tabix) on mmvt's file: any
# difference from the index written on the fly is counted apart (it is htslib's, not mmvt's). Then
# region lists (region_gen's) are queried through both indexes: `bcftools view -r` on bcftools'
# file, `mmvt view -r` and `bcftools view -r` on mmvt's, all three the same. One seed in two also
# runs `sort -W` on the records shuffled, `concat -W` on the file split in three, and `norm -W`
# with -d or -m (on `bcftools view`'s VCF: mmvt norm copies input lines), against bcftools. Files with
# samples also go through `view -G` and `view -s s0 -a` (an index from the rlen bcftools keeps when
# samples go, not from the text), and their `view -G` BCF through `view`, `norm -d exact` and
# `norm -m-` (records indexed by the rlen read with them). With GEN2 (examples/gen_vcf) set, each seed also runs `norm -f`
# and `norm -m- -f` with -W on gen_vcf's reference and VCF (realigned SVs, multiallelics). One seed in four also swaps two records (unsorted, or a sequence
# that comes back): exit status and index (or none) must agree.
#
# Prints `N checks, M differ; K htslib re-index checks, L differ (by cause: see cause())`; KEEP=1
# keeps the
# data of seeds that differ. BCFTOOLS (bgzip and tabix beside it; bcftools 1.25 built with the
# libdeflate mmvt uses, else compressed bytes differ), MMVT, GEN (region_gen), GEN2 (gen_vcf,
# optional): the binaries.
# For LSF arrays, FIRST_SEED can be an expression of $LSB_JOBINDEX.
set -u
B=${BCFTOOLS:-bcftools}
BD=$(dirname "$(command -v "$B")")
TABIX=${TABIX:-$BD/tabix}
M=${MMVT:-target/release/mmvt}
G=${GEN:-target/release/examples/region_gen}
HERE=$(cd "$(dirname "$0")" && pwd)
for x in "$B" "$TABIX" "$M" "$G"; do command -v "$x" >/dev/null || { echo "missing: $x" >&2; exit 2; }; done
B=$(command -v "$B"); M=$(command -v "$M"); G=$(command -v "$G"); TABIX=$(command -v "$TABIX")
# the seed may be given as an expression of $LSB_JOBINDEX, passed quoted
eval "first=\$(( $1 ))"
n=$2
rec=${3:-3000}
checks=0
bad=0
post=0
postbad=0
declare -A why

# fail MSG: one difference
fail() {
    bad=$((bad + 1))
    keep=1
    echo "DIFF seed $seed: $*"
}

# idx FILE: the index beside FILE (.csi or .tbi), or nothing
idx() {
    if [ -e "$1.csi" ]; then echo "$1.csi"; elif [ -e "$1.tbi" ]; then echo "$1.tbi"; fi
}

# pair NAME EXT CMD...: runs CMD through bcftools (o.NAME.EXT) and mmvt (m.NAME.EXT) with -o and
# compares exit status, data and index; sets $both when both wrote a file
pair() {
    local name=$1 ext=$2 cmd=$3
    shift 3
    local j=$((RANDOM % 2 ? 8 : 1))
    rm -f "o.$name.$ext"* "m.$name.$ext"*
    # bcftools sort adds no version lines (and takes no --no-version)
    local nv=(--no-version)
    [ "$cmd" = sort ] && nv=()
    "$B" "$cmd" "${nv[@]}" "$@" -o "o.$name.$ext" > b.err 2>&1
    local be=$?
    "$M" "$cmd" --no-provenance --quiet -j $j "$@" -o "m.$name.$ext" > m.err 2>&1
    local me=$?
    checks=$((checks + 1))
    both=0
    if [ $((be == 0)) -ne $((me == 0)) ]; then
        fail "$cmd $* -j $j: exit bcftools $be, mmvt $me"
        head -c 300 b.err; head -c 300 m.err
        return
    fi
    if [ $be != 0 ]; then
        # both refused: neither may leave an index
        if [ -n "$(idx "o.$name.$ext")$(idx "m.$name.$ext")" ]; then
            fail "$cmd $* -j $j: both failed, an index left: $(idx "o.$name.$ext") $(idx "m.$name.$ext")"
        fi
        return
    fi
    local oi mi
    oi=$(idx "o.$name.$ext"); mi=$(idx "m.$name.$ext")
    if [ "${oi##*.}" != "${mi##*.}" ] || [ -z "$oi" ]; then
        fail "$cmd $* -j $j: index bcftools '$oi', mmvt '$mi'"
        return
    fi
    if ! cmp -s "o.$name.$ext" "m.$name.$ext"; then
        fail "$cmd $* -j $j: data differ"
        cmp "o.$name.$ext" "m.$name.$ext" | head -2
        return
    fi
    if ! cmp -s "$oi" "$mi"; then
        fail "$cmd $* -j $j: index differs ($oi)"
        cmp "$oi" "$mi" | head -2
        return
    fi
    both=1
}

# cause FILE WHAT FMT: why htslib's index of the finished FILE differs from the one written with
# it: -bcf08 when a record's two ends (BCF-08: tabix ends a <DEL> sized by SVLEN one base short)
# fall in different 16 kb windows; -nolength for a CSI when no ##contig line has a length (tabix's
# CSI is then 8 levels deep, for 100 Gb; the one written with the file 6, for 2^31 - 1)
cause() {
    local n
    n=$("$B" view -H "$1" 2> /dev/null | python3 -I "$HERE/bcf08_edge.py")
    if [ "${n:-0}" -gt 0 ]; then
        echo "$2-bcf08"
    elif [ "$3" = csi ] && ! "$B" view -h "$1" 2> /dev/null | grep -q '^##contig=<.*length'; then
        echo "$2-nolength"
    else
        echo "$2"
    fi
}

# reindex FILE: bcftools index (and tabix) on mmvt's FILE against the index written with it
reindex() {
    local f=$1 i c
    i=$(idx "$f")
    mkdir -p re
    cp "$f" re/x
    local args=() t=csi
    [ "${i##*.}" = tbi ] && args=(-t) && t=tbi
    post=$((post + 1))
    if ! "$B" index -f "${args[@]}" -o "re/x.$t" re/x > re/err 2>&1; then
        postbad=$((postbad + 1)); why[index-fails]=$((${why[index-fails]:-0} + 1))
        [ "${VERB:-0}" = 1 ] && echo "seed $seed: bcftools index fails on $f: $(head -c 200 re/err)"
    elif ! cmp -s re/x.$t "$i"; then
        postbad=$((postbad + 1)); c=$(cause "$f" index-differs $t); why[$c]=$((${why[$c]:-0} + 1))
        [ "${VERB:-0}" = 1 ] && echo "seed $seed: bcftools index differs on $f ($c)"
    fi
    if [ $t = tbi ]; then
        post=$((post + 1))
        rm -f re/x.tbi
        if ! "$TABIX" -f -p vcf re/x > re/err 2>&1; then
            postbad=$((postbad + 1)); why[tabix-fails]=$((${why[tabix-fails]:-0} + 1))
        elif ! cmp -s re/x.tbi "$i"; then
            postbad=$((postbad + 1)); c=$(cause "$f" tabix-differs tbi); why[$c]=$((${why[$c]:-0} + 1))
            [ "${VERB:-0}" = 1 ] && echo "seed $seed: tabix -p vcf differs on $f ($c)"
        fi
    fi
    rm -rf re
}

# query EXT NAME: the region lists through both indexes
query() {
    local name=$1 nq=0
    while IFS= read -r list && [ $nq -lt "${NQ:-8}" ]; do
        nq=$((nq + 1))
        "$B" view --no-version -r "$list" "o.$name" > q.b 2> /dev/null; local be=$?
        "$B" view --no-version -r "$list" "m.$name" > q.bm 2> /dev/null; local bme=$?
        "$M" view --quiet --no-provenance -r "$list" "m.$name" > q.m 2> /dev/null; local me=$?
        checks=$((checks + 1))
        if [ $((be == 0)) -ne $((me == 0)) ] || [ $be != $bme ] || ! cmp -s q.b q.m || ! cmp -s q.b q.bm; then
            fail "view -r '$list' $name: exit $be/$bme/$me"
            diff q.b q.m | grep -v '^[<>] #' | cut -c1-150 | head -4
        fi
    done < regions.txt
}

LV=("" 0 1 2 3 4 5 6 7 8 9)
for seed in $(seq "$first" $((first + n - 1))); do
    RANDOM=$seed
    w=$(mktemp -d)
    keep=0
    (
        cd "$w" || exit 1
        "$G" --seed "$seed" --out . --records "$rec" || exit 1
        python3 -I "$HERE/gen_many.py" "$seed" "$rec" > many.vcf || exit 1
    ) > "$w/prep.log" 2>&1 || { echo "seed $seed: preparing failed"; tail -3 "$w/prep.log"; bad=$((bad + 1)); rm -rf "$w"; continue; }
    cd "$w" || exit 1
    for v in in many; do
        # from VCF, and from BCF (bcftools' encoding of it)
        srcs="$v.vcf"
        if "$B" view --no-version -Ou -o "$v.src.bcf" "$v.vcf" 2> /dev/null; then srcs="$srcs $v.src.bcf"; fi
        for s in $srcs; do
            for ty in z z=tbi b; do
                l=${LV[$((RANDOM % 11))]}
                o=${ty%%=*}
                ext=vcf.gz; [ "$o" = b ] && ext=bcf
                W=-W; [ "$ty" = z=tbi ] && W=--write-index=tbi
                pair "$v.$ty" "$ext" view -O"$o$l" $W "$s"
                if [ $both = 1 ]; then
                    reindex "m.$v.$ty.$ext"
                    [ "$v" = in ] && query "$v.$ty.$ext"
                fi
            done
        done
        if [ "$(grep -m1 '^#CHROM' "$v.vcf" | awk '{print NF}')" -gt 9 ]; then
            ty=$((RANDOM % 3)); o=z; ext=vcf.gz; W=-W
            [ $ty = 1 ] && W=--write-index=tbi
            [ $ty = 2 ] && o=b && ext=bcf
            pair "$v.G" $ext view -O$o $W -G "$v.vcf"
            pair "$v.s0" $ext view -O$o $W -s s0 -a "$v.vcf"
            # a BCF whose gVCF blocks keep the rlen of the FORMAT/LEN they lost: view and norm
            # index the records they leave alone by it, as bcftools
            if "$B" view --no-version -G -Ob -o "$v.G.src.bcf" "$v.vcf" 2> /dev/null; then
                pair "$v.Gv" vcf.gz view -Oz -W "$v.G.src.bcf"
                pair "$v.Gd" vcf.gz norm -Oz -W -d exact "$v.G.src.bcf"
                pair "$v.Gm" vcf.gz norm -Oz -W -m- "$v.G.src.bcf"
            fi
        fi
        if [ $((RANDOM % 2)) = 0 ]; then
            python3 -I - "$seed" "$v.vcf" > "$v.shuf.vcf" <<'EOF'
import random, sys
r = random.Random(sys.argv[1])
h, recs = [], []
for line in open(sys.argv[2], "rb"):
    (h if line.startswith(b"#") else recs).append(line)
r.shuffle(recs)
sys.stdout.buffer.write(b"".join(h + recs))
EOF
            ty=$((RANDOM % 2)); o=z; ext=vcf.gz; [ $ty = 1 ] && o=b && ext=bcf
            pair "$v.sort" $ext sort -O$o -W "$v.shuf.vcf"
            # split by record count into three files, joined again
            awk -v s="$v" 'BEGIN{n=0} /^#/{h=h $0 "\n"; next} {r[n++]=$0} END{for(k=0;k<3;k++){f=s ".part" k ".vcf"; printf "%s", h > f; for(i=int(n*k/3);i<int(n*(k+1)/3);i++) print r[i] > f; close(f)}}' "$v.vcf"
            pair "$v.concat" $ext concat -O$o -W "$v.part0.vcf" "$v.part1.vcf" "$v.part2.vcf"
            # (mmvt norm copies the input's header and lines: give it htslib's)
            ops=("-d exact" "-m-" "-m+" "-m-any" "-d all")
            op=${ops[$((RANDOM % 5))]}
            # shellcheck disable=SC2086
            "$B" view --no-version -o "$v.canon.vcf" "$v.vcf" 2> /dev/null &&
                pair "$v.norm" $ext norm -O$o -W $op "$v.canon.vcf"
        fi
        if [ $((RANDOM % 4)) = 0 ]; then
            # two records swapped: unsorted, or a sequence that comes back
            nr=$(grep -vc '^#' "$v.vcf")
            if [ "$nr" -gt 2 ]; then
                a=$((RANDOM % nr + 1)); b=$((RANDOM % nr + 1))
                awk -v a="$a" -v b="$b" '/^#/{print; next} {n++; r[n]=$0} END{t=r[a]; r[a]=r[b]; r[b]=t; for(i=1;i<=n;i++) print r[i]}' "$v.vcf" > "$v.swap.vcf"
                for ty in z b; do
                    ext=vcf.gz; [ $ty = b ] && ext=bcf
                    pair "$v.swap.$ty" $ext view -O$ty -W "$v.swap.vcf"
                done
            fi
        fi
    done
    if [ -n "${GEN2:-}" ]; then
        mkdir -p g
        # (not --rich: bcftools can't read back some of what it writes from
        # those, BCF-04; and through `bcftools view` first, as mmvt norm
        # copies the input's text)
        if "$GEN2" --seed "$seed" --out g --records "$rec" > g/log 2>&1 &&
            "$B" view --no-version -o g/canon.vcf g/raw.vcf 2>> g/log; then
            for o in z b; do
                ext=vcf.gz; [ $o = b ] && ext=bcf
                pair "g.f.$o" $ext norm -O$o -W -f g/ref.fa g/canon.vcf
                pair "g.m.$o" $ext norm -O$o -W -m- -f g/ref.fa g/canon.vcf
            done
        else
            echo "seed $seed: gen_vcf failed"; bad=$((bad + 1))
        fi
    fi
    cd - > /dev/null || exit 1
    if [ $keep = 1 ] && [ "${KEEP:-0}" = 1 ]; then echo "kept $w"; else rm -rf "$w"; fi
done
causes=""
for k in "${!why[@]}"; do causes="$causes $k=${why[$k]}"; done
echo "$checks checks, $bad differ; $post htslib re-index checks, $postbad differ (${causes# })"
[ $bad = 0 ]
