#!/usr/bin/env bash
# Differential test of mmvt view and norm on VCFs whose header lacks some of
# the contig, FILTER, INFO and FORMAT names their records use, against
# bcftools 1.25. Each seed makes plain, --bad and --rich sets with
# examples/gen_vcf, then drops a seeded third of their definition lines
# (undeclared.py drop: u.vcf). undeclared.py declare writes decl.vcf, u.vcf
# with the lines htslib assumes added in order of first use (from vcf.c, not
# from mmvt). Checks:
#   - VCF out: mmvt view = bcftools view (bytes and exit status), at 1 and 3
#     threads; mmvt norm's records = bcftools norm's of decl.vcf (-c w), its
#     header u.vcf's;
#   - BCF out, to a file (header written again at the end) and to stdout
#     (held back): mmvt view -O u and mmvt norm -O u of u.vcf = bcftools
#     view/norm -O u of decl.vcf byte for byte, at 1 and 3 threads; -O b the
#     same after gzip -dc;
#   - bcftools reads mmvt's BCF back: its records (view -H) are those of
#     bcftools' own BCF from decl.vcf, and those bcftools writes as VCF from
#     u.vcf (view) or decl.vcf (norm) where its own round trip agrees;
#   - BCF in (mmvt's BCF): mmvt view and norm = bcftools view and norm.
#
# usage: dev/golden/undeclared.sh FIRST_SEED LAST_SEED [WORKDIR]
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
PY="python3 $here/undeclared.py"
first=$1
last=$2
base=${3:-${TMPDIR:-/tmp}}
mkdir -p "$base"
command "$BCFTOOLS" --version 2>/dev/null | head -1 | grep -q '^bcftools 1.25$' ||
    { echo "undeclared.sh: needs bcftools 1.25 (set BCFTOOLS to its path)" >&2; exit 2; }
bcftools() { command "$BCFTOOLS" "$@"; }
mmvt() { command "$MMVT" "$@"; }

n=0
bad=0
added=0
skipped=0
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
samez() { cmp -s <(gzip -dc "$1") <(gzip -dc "$2"); }
both() { [ $(($1 == 0)) -eq $(($2 == 0)) ]; }
records() { bcftools view --no-version -H "$1" 2>/dev/null; }

for seed in $(seq "$first" "$last"); do
    w=$(mktemp -d "$base/mmvt-undecl-$seed.XXXX")
    keep=0
    for mode in plain bad rich; do
        d=$w/$mode
        flags=
        case $mode in
        bad) flags=--bad ;;
        rich) flags=--rich ;;
        esac
        if ! "$GEN" --seed "$seed" --out "$d" $flags --records $((200 + seed % 7 * 100)) 2>"$w/gen.$mode.err"; then
            check "$mode generator" false
            continue
        fi
        cd "$d" || exit 2
        $PY drop "$seed$mode" raw.vcf u.vcf
        k=$($PY declare u.vcf decl.vcf)
        added=$((added + k))
        cw=w

        # VCF out
        bcftools view --no-version u.vcf >b.vcf 2>/dev/null
        bs=$?
        for j in 1 3; do
            mmvt view --quiet --no-provenance -j $j --chunk-bytes 4096 u.vcf >m.vcf 2>m.err
            ms=$?
            check "$mode view VCF out -j $j exit status (bcftools $bs, mmvt $ms)" both $bs $ms
            [ $bs -eq 0 ] && [ $ms -eq 0 ] && check "$mode view VCF out -j $j" same b.vcf m.vcf
        done
        [ $bs -eq 0 ] || { cd "$w" || exit 2; continue; }
        # bcftools norm writes VCF with a copy of the input header that lacks the
        # lines vcf_parse adds, and fails at the first record that needs one
        # ("Invalid BCF, the FILTER tag id=7 ... not present in the header");
        # mmvt norm copies the header and normalises every record (a divergence,
        # docs/divergences.md). Its records = bcftools norm's of decl.vcf, its
        # header = u.vcf's. mmvt norm copies VCF text that htslib would
        # reformat (docs/divergences.md), so the rich sets go in as the VCF
        # bcftools view writes from u.vcf.
        bcftools norm -f ref.fa --no-version -c $cw decl.vcf >bn.vcf 2>/dev/null
        bns=$?
        nin=u.vcf
        ndecl=decl.vcf
        if [ $mode = rich ]; then
            nin=cu.vcf
            ndecl=cdecl.vcf
            # without the records where bcftools wrote an empty String as a
            # NUL (BCF-05), which htslib can't read back
            perl -ne 'print unless /\0/' b.vcf >cu.vcf
            $PY declare cu.vcf cdecl.vcf >/dev/null
        fi
        bcftools norm -f ref.fa --no-version -c $cw $ndecl >bnv.vcf 2>/dev/null
        bnvs=$?
        mmvt norm --quiet -f ref.fa --no-provenance -c $cw -j 2 --chunk-bytes 4096 $nin >mn.vcf 2>/dev/null
        mns=$?
        # htslib can't read back some VCF it writes from the rich sets (GT
        # -65, BCF-04), which mmvt norm copies as text: compare those only
        # where bcftools reads them
        if [ $mode = rich ] && [ $bnvs -ne 0 ]; then
            skipped=$((skipped + 1))
        else
            check "$mode norm VCF out exit status (bcftools on declared $bnvs, mmvt $mns)" both $bnvs $mns
        fi
        if [ $bnvs -eq 0 ] && [ $mns -eq 0 ]; then
            check "$mode norm VCF out: records" same <(grep -av '^#' bnv.vcf) <(grep -av '^#' mn.vcf)
            check "$mode norm VCF out: header kept" same <(grep -a '^#' $nin) <(grep -a '^#' mn.vcf)
        fi

        # BCF out = bcftools on the declared VCF
        bcftools view --no-version -Ou decl.vcf -o bd.u.bcf 2>/dev/null
        bcftools view --no-version -Ob decl.vcf -o bd.b.bcf 2>/dev/null
        for j in 1 3; do
            mmvt view --quiet --no-provenance -Ou -j $j --chunk-bytes 4096 u.vcf -o m.u.bcf 2>/dev/null
            check "$mode view -O u file -j $j" same bd.u.bcf m.u.bcf
            mmvt view --quiet --no-provenance -Ou -j $j u.vcf >ms.u.bcf 2>/dev/null
            check "$mode view -O u stdout -j $j" same bd.u.bcf ms.u.bcf
        done
        mmvt view --quiet --no-provenance -Ob -j 3 --chunk-bytes 4096 u.vcf -o m.b.bcf 2>/dev/null
        check "$mode view -O b file (gzip -dc)" samez bd.b.bcf m.b.bcf
        mmvt view --quiet --no-provenance -Ob -j 2 u.vcf >ms.b.bcf 2>/dev/null
        check "$mode view -O b stdout (gzip -dc)" samez bd.b.bcf ms.b.bcf
        # bcftools reads mmvt's BCF as it reads its own (bd.u.bcf), and that
        # gives the records bcftools writes from u.vcf, except where bcftools'
        # own round trip differs (a dropped GT -65 in VCF, missing from BCF:
        # BCF-04)
        records u.vcf >b.rec
        records bd.u.bcf >bd.rec
        records m.u.bcf >m.rec
        check "$mode bcftools reads view's BCF as its own" same bd.rec m.rec
        if same b.rec bd.rec; then
            check "$mode bcftools reads view's BCF: the records of u.vcf" same b.rec m.rec
        else
            skipped=$((skipped + 1))
        fi
        records m.b.bcf >m.rec
        check "$mode bcftools reads view's -O b as its own" same bd.rec m.rec

        if [ $bns -eq 0 ]; then
            bcftools norm -f ref.fa --no-version -c $cw -Ou decl.vcf -o bdn.u.bcf 2>/dev/null
            for j in 1 3; do
                mmvt norm --quiet -f ref.fa --no-provenance -c $cw -Ou -j $j --chunk-bytes 4096 u.vcf -o mn.u.bcf 2>/dev/null
                check "$mode norm -O u file -j $j" same bdn.u.bcf mn.u.bcf
                mmvt norm --quiet -f ref.fa --no-provenance -c $cw -Ou -j $j u.vcf >mns.u.bcf 2>/dev/null
                check "$mode norm -O u stdout -j $j" same bdn.u.bcf mns.u.bcf
            done
            mmvt norm --quiet -f ref.fa --no-provenance -c $cw -Ob -j 3 u.vcf -o mn.b.bcf 2>/dev/null
            bcftools norm -f ref.fa --no-version -c $cw -Ob decl.vcf -o bdn.b.bcf 2>/dev/null
            check "$mode norm -O b file (gzip -dc)" samez bdn.b.bcf mn.b.bcf
            grep -av '^#' bn.vcf >bn.rec
            records bdn.u.bcf >bdn.rec
            records mn.u.bcf >mn.rec
            check "$mode bcftools reads norm's BCF as its own" same bdn.rec mn.rec
            if same bn.rec bdn.rec; then
                check "$mode bcftools reads norm's BCF: the records norm writes as VCF" same bn.rec mn.rec
            else
                skipped=$((skipped + 1))
            fi
            # records left out (-c x) add no lines; compare records only
            bcftools norm -f ref.fa --no-version -c wx -Ou decl.vcf 2>/dev/null | bcftools view --no-version -H >bx.rec 2>/dev/null
            mmvt norm --quiet -f ref.fa --no-provenance -c wx -Ou -j 2 --chunk-bytes 4096 u.vcf -o mx.u.bcf 2>/dev/null
            records mx.u.bcf >mx.rec
            check "$mode bcftools reads norm -c wx's BCF: same records" same bx.rec mx.rec

            # BCF in: the BCF mmvt wrote
            bcftools view --no-version m.u.bcf >bv.vcf 2>/dev/null
            mmvt view --quiet --no-provenance -j 3 --chunk-bytes 4096 m.u.bcf >mv.vcf 2>/dev/null
            check "$mode view BCF in" same bv.vcf mv.vcf
            bcftools norm -f ref.fa --no-version -c $cw m.u.bcf >bnb.vcf 2>/dev/null
            mmvt norm --quiet -f ref.fa --no-provenance -c $cw -j 3 --chunk-bytes 4096 m.u.bcf >mnb.vcf 2>/dev/null
            check "$mode norm BCF in, VCF out" same bnb.vcf mnb.vcf
            bcftools norm -f ref.fa --no-version -c $cw -Ou m.u.bcf -o bnb.u.bcf 2>/dev/null
            mmvt norm --quiet -f ref.fa --no-provenance -c $cw -Ou -j 3 m.u.bcf -o mnb.u.bcf 2>/dev/null
            check "$mode norm BCF in, BCF out" same bnb.u.bcf mnb.u.bcf
        fi
        cd "$w" || exit 2
    done
    if [ $keep = 1 ] && [ "${KEEP:-0}" = 1 ]; then
        echo "kept $w"
    else
        rm -rf "$w"
    fi
done
echo "$n checks, $bad differ; $added header lines assumed; $skipped checks skipped where bcftools can't read back what it wrote (seeds $first-$last)"
[ $bad = 0 ]
