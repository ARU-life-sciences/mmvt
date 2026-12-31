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
# that comes back): exit status and index (or none) must agree. One seed in two runs `concat -a -W` on
# three overlapping files (BGZF VCF or BCF, indexed by bcftools) with a random -d/-D, a region list
# (-r) and -G, and `concat -G -W` on the three parts.
#
# With GEN3 (examples/gen_multi) set, each seed also makes a VCF whose records use contig, FILTER,
# INFO and FORMAT names missing from its header (--undeclared) and runs view and norm with -W on it
# (BGZF VCF with a CSI and a tabix index, BCF), mmvt at -j 1 and at -j 3 with 4 KiB chunks (the
# same bytes). Where bcftools writes and the data are the same, so is the index. Where mmvt's BCF
# header has the lines htslib assumed (bcftools' lacks them), the records' blocks must be the same
# and mmvt's index bcftools' with every offset moved by the header's growth (csishift.py). Where
# bcftools refuses (view to BCF: "Unchecked error"; norm to VCF: "Invalid BCF") and mmvt writes,
# mmvt's index must be what `bcftools index` (tabix) makes of mmvt's file. BCF to a FIFO (the
# header held back until it can be written; 4 KiB chunks, and one seed in two a VCF of over 32
# chunks, so released before the input ends)
# must give the file's bytes and index, unless mmvt refuses with the documented error for a name
# first used after the 32 chunks held back (counted as "FIFO late name").
#
# Filters (-i/-e, docs/expressions.md): each input also goes through `view -i` or `-e` with a
# random expression (the records left out are not indexed), the `norm -W` arm through `norm -i`/`-e`
# as well (records left as they are, indexed as read), GEN2's through `norm -f -e`, and GEN3's
# through `view -i` and `norm -e`.
#
# Prints `N checks, M differ; K htslib re-index checks, L differ (by cause: see cause())` and the
# checks by command; KEEP=1 keeps the data of seeds that differ. BCFTOOLS (bgzip and tabix beside
# it; bcftools 1.25 built with the libdeflate mmvt uses, else compressed bytes differ), MMVT, GEN
# (region_gen), GEN2 (gen_vcf, optional), GEN3 (gen_multi, optional): the binaries.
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
# checks per command and options (printed at the end)
declare -A arm
count() { arm[$1]=$((${arm[$1]:-0} + 1)); }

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
    local a=$cmd
    if [ "$cmd" = concat ]; then
        case " $* " in *" -a "*) a="$a -a" ;; esac
    fi
    case " $* " in *" -G "*) a="$a -G" ;; esac
    count "$a"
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

# rebuilt FILE: whether the index beside mmvt's FILE is what bcftools index (tabix: -t) makes of
# it, or differs for a cause cause() names (counted in why[]); 1 for a difference without one (not
# rm's exit status: the rm on PATH can fail now and then on a cluster node)
rebuilt() {
    local f=$1 i c t=csi args=()
    i=$(idx "$f")
    [ "${i##*.}" = tbi ] && args=(-t) && t=tbi
    mkdir -p re
    cp "$f" re/x
    post=$((post + 1))
    if ! "$B" index -f "${args[@]}" -o "re/x.$t" re/x > re/err 2>&1; then
        rm -rf re
        return 1
    fi
    local ok=0
    if ! cmp -s "re/x.$t" "$i"; then
        c=$(cause "$f" undeclared-index-differs $t)
        postbad=$((postbad + 1)); why[$c]=$((${why[$c]:-0} + 1))
        [ "$c" = undeclared-index-differs ] && ok=1
    fi
    rm -rf re
    return $ok
}

# upair NAME EXT CMD ARGS...: CMD on u/raw.vcf (names missing from its header) through bcftools
# and mmvt (-j 1; -j 3 with 4 KiB chunks), with -o; see the top for what must hold
upair() {
    local name=$1 ext=$2 cmd=$3
    shift 3
    local o=o.$name.$ext m=m.$name.$ext m3=m3.$name.$ext
    rm -f "$o"* "$m"* "$m3"*
    "$B" "$cmd" --no-version "$@" -o "$o" u/raw.vcf > b.err 2>&1
    local be=$?
    "$M" "$cmd" --no-provenance --quiet -j 1 "$@" -o "$m" u/raw.vcf > m.err 2>&1
    local me=$?
    "$M" "$cmd" --no-provenance --quiet -j 3 --chunk-bytes 4096 "$@" -o "$m3" u/raw.vcf > /dev/null 2>&1
    local m3e=$?
    checks=$((checks + 1))
    count "undeclared $cmd .$ext"
    local what="undeclared: $cmd $* -o .$ext"
    if [ $((me == 0)) -ne $((m3e == 0)) ]; then
        fail "$what: exit -j 1 $me, -j 3 $m3e"
        return
    fi
    if [ $me = 0 ] && { ! cmp -s "$m" "$m3" || ! cmp -s "$(idx "$m")" "$(idx "$m3")"; }; then
        fail "$what: -j 1 and -j 3 differ"
        return
    fi
    if [ $me != 0 ]; then
        if [ $be = 0 ]; then
            fail "$what: exit bcftools 0, mmvt $me"
            head -c 300 m.err
        elif [ -n "$(idx "$o")$(idx "$m")" ]; then
            fail "$what: both failed, an index left: $(idx "$o") $(idx "$m")"
        fi
        return
    fi
    if [ -z "$(idx "$m")" ]; then
        fail "$what: mmvt wrote no index"
        return
    fi
    if [ $be = 0 ]; then
        if cmp -s "$o" "$m"; then
            cmp -s "$(idx "$o")" "$(idx "$m")" || fail "$what: index differs"
        elif [ "$ext" = bcf ]; then
            python3 -I "$HERE/csishift.py" "$o" "$(idx "$o")" "$m" "$(idx "$m")" > cs.out 2>&1 ||
                fail "$what: not bcftools' index moved with the header: $(head -c 200 cs.out)"
        else
            fail "$what: data differ"
        fi
    else
        # bcftools refuses: view to BCF, norm to VCF, where mmvt writes
        if [ "$cmd/$ext" != view/bcf ] && [ "$cmd" != norm ]; then
            fail "$what: exit bcftools $be, mmvt 0"
            return
        fi
        rebuilt "$m" || fail "$what: not what bcftools index makes of mmvt's file"
    fi
    if [ "$ext" = bcf ] && [ $((RANDOM % 2)) = 0 ]; then
        # to a FIFO: BCF from VCF is held back until its header can be written
        # (4 KiB chunks, the smallest; a name first used after 32 chunks is the documented error for
        # a pipe, docs/undeclared.md)
        rm -f f.bcf f.bcf.csi got.bcf
        mkfifo f.bcf
        timeout 300 cat f.bcf > got.bcf &
        timeout 300 "$M" "$cmd" --no-provenance --quiet -j 3 --chunk-bytes 4096 "$@" -o f.bcf u/raw.vcf > f.err 2>&1
        local fe=$?
        wait
        checks=$((checks + 1))
        local big=""
        [ "$(wc -c < u/raw.vcf)" -gt $((32 * 4096)) ] && big=" over 32 chunks"
        if [ $fe = 1 ] && grep -q 'after the BCF header was written to stdout without the line' f.err; then
            count "undeclared $cmd FIFO late name"
        else
            count "undeclared $cmd FIFO$big"
            if [ $fe != 0 ] || ! cmp -s got.bcf "$m" || ! cmp -s f.bcf.csi "$(idx "$m")"; then
                fail "$what: to a FIFO (exit $fe), not the file's data and index"
            fi
        fi
        rm -f f.bcf f.bcf.csi got.bcf f.err
    fi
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
        # -i/-e: the records left out are not indexed
        flts=('POS%3==0' 'TYPE="snp"' 'QUAL>20' 'ALT~"<"' 'REF~"^[AC]" || POS>100000' 'N_ALT>1')
        e=${flts[$((RANDOM % 6))]}
        ty=$((RANDOM % 3)); o=z; ext=vcf.gz; W=-W
        [ $ty = 1 ] && W=--write-index=tbi
        [ $ty = 2 ] && o=b && ext=bcf
        fl=-i; [ $((RANDOM % 2)) = 1 ] && fl=-e
        pair "$v.flt" $ext view -O$o $W "$fl" "$e" "${srcs##* }"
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
            if [ "$(grep -m1 '^#CHROM' "$v.vcf" | awk '{print NF}')" -gt 9 ]; then
                pair "$v.concatG" $ext concat -O$o -W -G "$v.part0.vcf" "$v.part1.vcf" "$v.part2.vcf"
            fi
            # (mmvt norm copies the input's header and lines: give it htslib's)
            ops=("-d exact" "-m-" "-m+" "-m-any" "-d all")
            op=${ops[$((RANDOM % 5))]}
            # shellcheck disable=SC2086
            if "$B" view --no-version -o "$v.canon.vcf" "$v.vcf" 2> /dev/null; then
                pair "$v.norm" $ext norm -O$o -W $op "$v.canon.vcf"
                # shellcheck disable=SC2086
                pair "$v.normf" $ext norm -O$o -W $op "$fl" "$e" "$v.canon.vcf"
            fi
        fi
        if [ $((RANDOM % 2)) = 0 ]; then
            # concat -a: three overlapping files (records dealt in turn, every fifth one also in
            # the next file), indexed by bcftools
            awk -v s="$v" 'BEGIN{n=0} /^#/{h=h $0 "\n"; next} {r[n++]=$0} END{for(k=0;k<3;k++){f=s ".ov" k ".vcf"; printf "%s", h > f; close(f)} for(i=0;i<n;i++){f=s ".ov" (i%3) ".vcf"; print r[i] >> f; if (i%5==0) print r[i] >> (s ".ov" ((i+1)%3) ".vcf")}}' "$v.vcf"
            pe=vcf.gz; po=z; [ $((RANDOM % 3)) = 0 ] && pe=bcf && po=b
            parts=()
            for k in 0 1 2; do
                "$B" view --no-version -O$po -W -o "$v.ov$k.$pe" "$v.ov$k.vcf" > /dev/null 2>&1 && parts+=("$v.ov$k.$pe")
            done
            if [ ${#parts[@]} = 3 ]; then
                ty=$((RANDOM % 3)); o=z; ext=vcf.gz; W=-W
                [ $ty = 1 ] && W=--write-index=tbi
                [ $ty = 2 ] && o=b && ext=bcf
                ds=("" "-D" "-d snps" "-d indels" "-d both" "-d all" "-d exact" "-d none")
                opt=(-a)
                # shellcheck disable=SC2206
                opt+=(${ds[$((RANDOM % 8))]})
                if [ "$v" = in ] && [ $((RANDOM % 2)) = 0 ]; then
                    opt+=(-r "$(sed -n "$((RANDOM % $(wc -l < regions.txt) + 1))p" regions.txt)")
                fi
                if [ "$(grep -m1 '^#CHROM' "$v.vcf" | awk '{print NF}')" -gt 9 ] && [ $((RANDOM % 2)) = 0 ]; then
                    opt+=(-G)
                fi
                pair "$v.cata" $ext concat -O$o $W "${opt[@]}" "${parts[@]}"
            fi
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
                pair "g.e.$o" $ext norm -O$o -W -f g/ref.fa -e 'TYPE="indel" && POS%2==0' g/canon.vcf
            done
        else
            echo "seed $seed: gen_vcf failed"; bad=$((bad + 1))
        fi
    fi
    if [ -n "${GEN3:-}" ]; then
        mkdir -p u
        # one seed in two big enough (over 32 chunks of 4 KiB) that BCF held back for a FIFO goes out
        # before the input ends
        urec=$((150 + seed % 5 * 60))
        [ $((seed % 2)) = 0 ] && urec=$((700 + seed % 5 * 150))
        if "$GEN3" --seed "$seed" --out u --undeclared --records $urec > u/log 2>&1; then
            # htslib writes a PASS line, which mmvt norm (copying the header) does not add
            sed -i '1a ##FILTER=<ID=PASS,Description="All filters passed">' u/raw.vcf
            ucases=("view" "view -v snps" "view -f PASS" "view -m3" "norm -m-" "norm -m+" "norm -d exact"
                "norm -m- --old-rec-tag OR" "norm -f u/ref.fa -c w" "view -i QUAL>20" "norm -m- -e TYPE=\"snp\"")
            if [ "$(grep -m1 '^#CHROM' u/raw.vcf | awk '{print NF}')" -gt 9 ]; then
                ucases+=("view -G" "view -s s0" "view -c 1")
            fi
            k=0
            for c in "${ucases[@]}"; do
                k=$((k + 1))
                read -r cmd args <<< "$c"
                # shellcheck disable=SC2086
                upair "u$k.z" vcf.gz "$cmd" $args -Oz -W
                # shellcheck disable=SC2086
                upair "u$k.t" vcf.gz "$cmd" $args -Oz --write-index=tbi
                # shellcheck disable=SC2086
                upair "u$k.b" bcf "$cmd" $args -Ob -W
            done
        else
            echo "seed $seed: gen_multi failed"; bad=$((bad + 1))
        fi
    fi
    cd - > /dev/null || exit 1
    if [ $keep = 1 ] && [ "${KEEP:-0}" = 1 ]; then echo "kept $w"; else rm -rf "$w"; fi
done
causes=""
for k in "${!why[@]}"; do causes="$causes $k=${why[$k]}"; done
echo "$checks checks, $bad differ; $post htslib re-index checks, $postbad differ (${causes# })"
arms=""
for k in "${!arm[@]}"; do arms="$arms; $k: ${arm[$k]}"; done
echo "checks by command: ${arms#; }"
[ $bad = 0 ]
