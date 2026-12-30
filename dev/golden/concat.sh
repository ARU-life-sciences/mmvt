#!/usr/bin/env bash
# Differential test of mmvt concat against bcftools concat 1.25 on seeded
# random data: examples/gen_vcf.rs, sorted by bcftools, cut into 2 to 6
# parts by dev/golden/concat_parts.py. For each seed, four sets (plain,
# --bad, --rich, --rich --bad) and four ways of cutting (the same header in
# every part; headers of their own, merged; two parts swapped; another
# sample name in one part). For each:
#   - VCF parts, VCF out (-j 1; the lines copied) and BGZF VCF out (-j 3,
#     after gzip -dc); -f with the list of parts;
#   - VCF parts, BCF -O u out (-j 2, 4 KiB chunks);
#   - BCF parts (bcftools view -Ob of each), VCF out (-j 3) and -O u out;
#     -O b out after gzip -dc (compressed bytes apart);
#   - VCF and BCF parts in turn, VCF out and -O u out;
#   - -G (sites only): VCF parts to VCF (the lines cut), VCF and BCF parts
#     to VCF, BCF parts to -O u;
#   - the same success or failure in each, the same bytes where both succeed;
#   - -n on BGZF VCF parts and on BCF parts, --naive-force on both: the
#     same success or failure, the same bytes after gzip -dc, and the
#     compressed bytes (apart).
#
# usage: dev/golden/concat.sh FIRST_SEED LAST_SEED [WORKDIR]
#   BCFTOOLS: bcftools 1.25 [bcftools on PATH]; bgzip beside it
#   MMVT, GEN: the binaries [target/release/mmvt, target/release/examples/gen_vcf]
#   KEEP=1 keeps the directory of a seed that differs
#   EDGE=0 leaves out the hand-made cases (run once, before the seeds)
# Prints a line per check that differs, then "N checks, M differ (K
# compressed checks, L differ; S sets skipped; U cuts with a part bcftools
# can't read, B of them joined by bcftools in silence)"; exit 1 if any check differs. A set is skipped where
# bcftools sort can't read its VCF. A part bcftools can't read (bcftools
# sort writes GT values it then refuses, BCF-04) gets the checks that don't
# read records, and on VCF to BCF the BCF-41 checks: bcftools stops reading
# that file in silence, mmvt refuses it.
set -uo pipefail
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/../.." && pwd)
MMVT=${MMVT:-$repo/target/release/mmvt}
GEN=${GEN:-$repo/target/release/examples/gen_vcf}
BCFTOOLS=${BCFTOOLS:-bcftools}
BGZIP=$(dirname "$(command -v "$BCFTOOLS")")/bgzip
first=$1
last=$2
base=${3:-${TMPDIR:-/tmp}}
mkdir -p "$base"
command "$BCFTOOLS" --version 2>/dev/null | head -1 | grep -q '^bcftools 1.25$' ||
    { echo "concat.sh: needs bcftools 1.25 (set BCFTOOLS to its path)" >&2; exit 2; }
bcftools() { command "$BCFTOOLS" "$@"; }

n=0
bad=0
nz=0
badz=0
skipped=0
unreadable=0
silent=0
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
checkz() { # compressed bytes: counted apart
    local name=$1
    shift
    nz=$((nz + 1))
    if ! "$@"; then
        badz=$((badz + 1))
        echo "COMPRESSED seed=$seed $name"
    fi
}
same() { cmp -s "$1" "$2"; }
same_gz() { cmp -s <(gzip -dc "$1") <(gzip -dc "$2"); }
both() { [ $(($1 == 0)) -eq $(($2 == 0)) ]; }
bt() { bcftools concat --no-version "$@" 2>/dev/null; }
mt() { command "$MMVT" concat --quiet --no-provenance "$@" 2>/dev/null; }
# LABEL CMP_FN BCFTOOLS_OUT MMVT_OUT ARGS...: both run with ARGS (-o added)
pair() {
    local label=$1 cmp=$2 bo=$3 mo=$4
    shift 4
    bt "$@" -o "$bo"
    local bs=$?
    mt "${margs[@]}" "$@" -o "$mo"
    local ms=$?
    check "$label exit status (bcftools $bs, mmvt $ms)" both $bs $ms
    [ $bs -eq 0 ] && [ $ms -eq 0 ] && check "$label" $cmp "$bo" "$mo"
    return 0
}

# Hand-made cases, run once: what bcftools accepts or refuses at the edges
# (CHROM and POS read by strtol on the VCF-to-VCF path, empty lines, CRLF,
# a header with no records, contigs and samples that don't match, naive
# mode's checks). VCF parts are given as they are, or as BCF (bcftools view
# -Ob) for the BCF path where bcftools can read them.
edge() {
    local e=$base/mmvt-concat-edge.$$
    mkdir -p "$e"
    cd "$e" || exit 2
    seed=edge
    keep=0
    local H='##fileformat=VCFv4.2
##FILTER=<ID=PASS,Description="All filters passed">
##contig=<ID=chr1,length=1000>
##contig=<ID=chr2,length=1000>
##INFO=<ID=DP,Number=1,Type=Integer,Description="depth">
##FORMAT=<ID=GT,Number=1,Type=String,Description="genotype">'
    local C=$'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2'
    mk() { # NAME HEADER_EXTRA RECORDS (\t and \n as such)
        { printf '%s\n' "$H"; [ -n "$2" ] && printf '%b\n' "$2"; printf '%s\n' "$C"; printf '%b' "$3"; } >"$1"
    }
    r() { printf '%s\t%s\t.\tA\tG\t.\tPASS\tDP=%s\tGT\t0/1\t1/1\\n' "$1" "$2" "${3:-5}"; }
    mk a.vcf "" "$(r chr1 5)$(r chr1 9)"
    mk b.vcf "" "$(r chr1 20)$(r chr2 3)"
    mk c.vcf "" "$(r chr2 8)"
    mk empty.vcf "" ""
    mk blank.vcf "" "$(r chr1 20)\n$(r chr1 30)"
    mk crlf.vcf "" "$(r chr1 20 | sed 's/\\n$/\\r\\n/')$(r chr1 30 | sed 's/\\n$/\\r\\n/')"
    mk plus.vcf "" "$(r chr1 +20)$(r chr1 ' 30x')"
    mk neg.vcf "" "$(r chr1 -3)"
    mk zero.vcf "" "$(r chr1 0)$(r chr1 20)"
    mk nocontig.vcf "" "$(r chr9 20)"
    mk undecl.vcf "" "$(r chr1 20 | sed 's/DP=5/DP=5;NOPE=1/')"
    mk back.vcf "" "$(r chr1 30)$(r chr1 20)"
    mk chr1again.vcf "" "$(r chr1 500)"
    mk len.vcf '##contig=<ID=chr3,length=50>' "$(r chr1 20)$(r chr3 7)"
    sed 's/length=1000>/length=999>/' b.vcf >otherlen.vcf
    sed 's/Number=1,Type=Integer/Number=A,Type=Float/' b.vcf >otherdp.vcf
    sed 's/\ts2$/\ts2\ts3/; s/1\/1$/1\/1\t0\/0/' b.vcf >three.vcf
    sed 's/^##fileformat=VCFv4.2/##fileformat=VCFv4.4/' b.vcf >v44.vcf
    awk '/^##INFO/ {print "##INFO=<ID=AA,Number=1,Type=String,Description=\"aa\">"} {print}' b.vcf >moreinfo.vcf
    local f
    for f in *.vcf; do
        bcftools view --no-version -Ob "$f" -o "${f%.vcf}.bcf" 2>/dev/null || rm -f "${f%.vcf}.bcf"
        "$BGZIP" -c "$f" >"$f.gz"
    done
    printf 'a.vcf\n\nb.vcf\n' >list.txt
    printf 'a.vcf\nmissing.vcf\n' >list_missing.txt
    grep -v '^$' blank.vcf >noblank.vcf
    local set
    for set in "a.vcf b.vcf c.vcf" "a.vcf empty.vcf b.vcf" "empty.vcf empty.vcf" "a.vcf blank.vcf" \
        "a.vcf crlf.vcf" "a.vcf plus.vcf" "a.vcf neg.vcf" "zero.vcf b.vcf" "a.vcf nocontig.vcf" \
        "a.vcf undecl.vcf" "a.vcf back.vcf" "a.vcf c.vcf chr1again.vcf" "a.vcf len.vcf b.vcf" \
        "a.vcf otherlen.vcf" "a.vcf otherdp.vcf" "a.vcf three.vcf" "a.vcf v44.vcf" "a.vcf moreinfo.vcf c.vcf" \
        "a.vcf missing.vcf"; do
        margs=(-j 2)
        pair "edge $set VCF" same o.b.vcf o.m.vcf $set
        case $set in
        *blank* | *plus* | *neg*) ;; # bcftools stops reading the file there in silence (below)
        *) pair "edge $set VCF to BCF -O u" same o.b.u.bcf o.m.u.bcf -Ou $set ;;
        esac
        local bset="" ok=1
        for f in $set; do
            [ -s "${f%.vcf}.bcf" ] || ok=0
            bset+=" ${f%.vcf}.bcf"
        done
        if [ $ok = 1 ]; then
            pair "edge $set BCF to VCF" same o.bb.vcf o.mb.vcf $bset
            pair "edge $set BCF to BCF -O u" same o.bb.u.bcf o.mb.u.bcf -Ou $bset
        fi
        local gset=""
        for f in $set; do gset+=" $f.gz"; done
        margs=()
        pair "edge $set --naive VCF (gzip -dc)" same_gz o.bn.vcf.gz o.mn.vcf.gz -n $gset
        if [ $ok = 1 ]; then
            pair "edge $set --naive BCF (gzip -dc)" same_gz o.bn.bcf o.mn.bcf -n $bset
            pair "edge $set --naive-force BCF (gzip -dc)" same_gz o.bf.bcf o.mf.bcf --naive-force $bset
        fi
        rm -f o.*
    done
    margs=()
    pair "edge -f list with an empty line" same o.b.vcf o.m.vcf -f list.txt
    pair "edge -f list naming a missing file" same o.b.vcf o.m.vcf -f list_missing.txt
    pair "edge --naive on plain VCF" same_gz o.bn.vcf.gz o.mn.vcf.gz -n a.vcf b.vcf
    pair "edge --naive on BCF and BGZF VCF" same_gz o.bn.vcf.gz o.mn.vcf.gz -n a.bcf b.vcf.gz
    pair "edge --naive -O v on BGZF VCF" same o.bn.vcf o.mn.vcf -n -Ov a.vcf.gz b.vcf.gz
    pair "edge --naive -O z on BGZF VCF" same_gz o.bn.vcf.gz o.mn.vcf.gz -n -Oz a.vcf.gz b.vcf.gz
    pair "edge --naive -O b on BGZF VCF" same_gz o.bn.bcf o.mn.bcf -n -Ob a.vcf.gz b.vcf.gz
    pair "edge --naive -O b on BCF" same_gz o.bn.bcf o.mn.bcf -n -Ob a.bcf b.bcf
    pair "edge --naive -O u on BCF" same_gz o.bn.bcf o.mn.bcf -n -Ou a.bcf b.bcf
    pair "edge --naive -O z on BCF" same_gz o.bn.bcf o.mn.bcf -n -Oz a.bcf b.bcf
    rm -f o.*
    # Deliberate divergences (docs/divergences.md), checked both ways: that
    # bcftools still goes wrong, and that mmvt does what bcftools means to
    # BCF-40: VCF in, a .bcf name and no -O: bcftools writes VCF lines in
    # BGZF that nothing reads; mmvt writes the BCF that -O b writes
    bt a.vcf b.vcf -o o.b8.bcf
    check "edge BCF-40 bcftools still writes a BCF file it can't read" eval '! bcftools view o.b8.bcf >/dev/null 2>&1'
    bt -Ob a.vcf b.vcf -o o.b.bcf
    mt a.vcf b.vcf -o o.m8.bcf
    check "edge BCF-40 mmvt writes BCF for a .bcf name (gzip -dc)" same_gz o.b.bcf o.m8.bcf
    # BCF-41: a record bcf_read can't read ends its file in silence (exit 0);
    # mmvt refuses it (here POS ' 30x' and '-3'); an empty line, which mmvt
    # passes over everywhere (docs/reader.md), gives the records around it
    for f in plus neg; do
        bt -Ou a.vcf $f.vcf -o o.b9.bcf
        check "edge BCF-41 bcftools still succeeds on $f.vcf to BCF" test $? -eq 0
        mt -Ou a.vcf $f.vcf -o o.m9.bcf
        check "edge BCF-41 mmvt refuses $f.vcf to BCF" test $? -ne 0
    done
    bt -Ou a.vcf blank.vcf -o o.b9.bcf
    check "edge BCF-41 bcftools still succeeds on an empty line to BCF" test $? -eq 0
    bt -Ou a.vcf noblank.vcf -o o.b.bcf
    mt -Ou a.vcf blank.vcf -o o.m9.bcf
    check "edge BCF-41 mmvt passes over an empty line (VCF to BCF)" same o.b.bcf o.m9.bcf
    check "edge BCF-41 bcftools drops the rest of the file after an empty line" eval '! cmp -s o.b.bcf o.b9.bcf'
    # BCF-42: positions going down within a contig are let through
    bt a.vcf back.vcf -o o.b.vcf
    check "edge BCF-42 bcftools still lets chr1:30 then chr1:20 through" test $? -eq 0
    rm -f o.*
    cd "$base" || exit 2
    if [ "$keep" = 1 ] && [ "${KEEP:-0}" = 1 ]; then echo "kept $e"; else rm -rf "$e"; fi
}
[ "${EDGE:-1}" = 1 ] && edge

for seed in $(seq "$first" "$last"); do
    w=$(mktemp -d "$base/mmvt-concat-$seed.XXXX")
    keep=0
    for set in plain bad rich richbad; do
        d=$w/$set
        flags=
        case $set in bad) flags=--bad ;; rich) flags=--rich ;; richbad) flags="--rich --bad" ;; esac
        if ! "$GEN" --seed "$seed" --out "$d" $flags --records $((300 + seed % 5 * 100)) 2>"$w/gen.$set.err"; then
            check "$set generator" false
            continue
        fi
        cd "$d" || exit 2
        perl -ne 'print unless /\x00/' raw.vcf >nonul.vcf
        if ! bcftools sort -T "$d/bt." nonul.vcf -o sorted.vcf 2>/dev/null; then
            skipped=$((skipped + 1))
            cd "$w" || exit 2
            continue
        fi
        for cut in same varied swapped samples; do
            c=$d/$cut
            python3 -I "$here/concat_parts.py" "$seed$set$cut" sorted.vcf "$c" $cut
            cd "$c" || exit 2
            mapfile -t parts <list.txt
            bparts=() gparts=() mixed=()
            i=0
            readable=1
            for p in "${parts[@]}"; do
                b=${p%.vcf}
                bcftools view --no-version -Ob "$p" -o "$b.bcf" 2>/dev/null || readable=0
                "$BGZIP" -c "$p" >"$b.vcf.gz"
                bparts+=("$b.bcf")
                gparts+=("$b.vcf.gz")
                if [ $((i % 2)) -eq 0 ]; then mixed+=("$p"); else mixed+=("$b.bcf"); fi
                i=$((i + 1))
            done
            L="$set $cut"
            margs=(-j 1)
            pair "$L VCF" same b.vcf m.vcf "${parts[@]}"
            margs=(-j 3 --chunk-bytes 4096)
            pair "$L -G VCF" same bG.vcf mG.vcf -G "${parts[@]}"
            margs=(-j 3 --chunk-bytes 4096)
            pair "$L VCF to BGZF (gzip -dc)" same_gz b.vcf.gz m.vcf.gz -Oz "${parts[@]}"
            margs=(-j 2)
            pair "$L -f list" same b.f.vcf m.f.vcf -f list.txt
            if [ $readable = 0 ]; then
                # a record bcftools can't read (as a GT of -65, which
                # bcftools sort wrote, BCF-04): bcftools concat stops
                # reading that file there in silence (BCF-41); mmvt refuses
                unreadable=$((unreadable + 1))
                bt -Ou "${parts[@]}" -o b.u.bcf
                bs=$?
                mt -j 2 -Ou "${parts[@]}" -o m.u.bcf
                ms=$?
                # (bcftools may refuse first, for other samples or a contig
                # in two blocks)
                [ $bs -eq 0 ] && silent=$((silent + 1))
                check "$L BCF-41 VCF to BCF -O u, mmvt refuses (bcftools $bs)" test $ms -ne 0
                rm -f b.u.bcf m.u.bcf
            else
                margs=(-j 2 --chunk-bytes 4096)
                pair "$L VCF to BCF -O u" same b.u.bcf m.u.bcf -Ou "${parts[@]}"
                margs=(-j 3 --chunk-bytes 4096)
                pair "$L BCF to VCF" same bb.vcf mb.vcf "${bparts[@]}"
                margs=(-j 1)
                pair "$L BCF to BCF -O u" same bb.u.bcf mb.u.bcf -Ou "${bparts[@]}"
                margs=(-j 2)
                pair "$L BCF to BCF -O b (gzip -dc)" same_gz bb.b.bcf mb.b.bcf -Ob "${bparts[@]}"
                [ -s bb.b.bcf ] && [ -s mb.b.bcf ] && checkz "$L BCF to BCF -O b" same bb.b.bcf mb.b.bcf
                margs=(-j 2 --chunk-bytes 4096)
                pair "$L VCF and BCF to VCF" same bx.vcf mx.vcf "${mixed[@]}"
                pair "$L VCF and BCF to BCF -O u" same bx.u.bcf mx.u.bcf -Ou "${mixed[@]}"
                pair "$L -G VCF and BCF to VCF" same bxG.vcf mxG.vcf -G "${mixed[@]}"
                pair "$L -G BCF to BCF -O u" same bbG.u.bcf mbG.u.bcf -G -Ou "${bparts[@]}"
            fi
            # naive
            margs=()
            for kind in vcf bcf; do
                if [ $kind = vcf ]; then in=("${gparts[@]}"); ext=vcf.gz; else in=("${bparts[@]}"); ext=bcf; fi
                [ $kind = bcf ] && [ $readable = 0 ] && continue
                for nv in --naive --naive-force; do
                    pair "$L $nv $kind (gzip -dc)" same_gz bn.$ext mn.$ext $nv "${in[@]}"
                    [ -s bn.$ext ] && [ -s mn.$ext ] && checkz "$L $nv $kind" same bn.$ext mn.$ext
                    rm -f bn.$ext mn.$ext
                done
            done
            cd "$d" || exit 2
        done
        cd "$w" || exit 2
    done
    cd "$base" || exit 2
    if [ "$keep" = 1 ] && [ "${KEEP:-0}" = 1 ]; then
        echo "kept $w"
    else
        rm -rf "$w"
    fi
done
echo "$n checks, $bad differ ($nz compressed checks, $badz differ; $skipped sets skipped; $unreadable cuts with a part bcftools can't read, $silent of them joined by bcftools in silence)"
[ "$bad" -eq 0 ]
