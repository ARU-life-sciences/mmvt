#!/usr/bin/env bash
# Differential test of every command on VCFs whose records use names their
# header lacks, against bcftools 1.25. Each seed makes a set with
# examples/gen_multi --undeclared (INFO, FORMAT and FILTER names and a
# contig missing from the header, each first used part way through the
# file; multiallelic records and groups at one position to split, join and
# drop) and runs norm (-m, -d, --old-rec-tag, -f with -c w, wx and s, -a,
# -t, -i/-e), view with its filtering and subsetting options (-i/-e too),
# query (with -i/-e), sort and
# concat on it. ATOM=1 makes the sets with --atom as well (more MNPs and
# complex alleles, ALTs equal to REF, REF bases unlike the reference, AD and
# QS), for norm -a and -c s.
# Checks, for each command:
#   - VCF out: where bcftools succeeds, mmvt writes the same bytes; where it
#     fails, mmvt fails too, except norm, which writes every record (bcftools
#     fails formatting a record that uses a name its output header lacks;
#     docs/undeclared.md), and then mmvt's VCF is what bcftools reads from
#     mmvt's BCF;
#   - BCF out (-O u): where bcftools succeeds, the same records byte for byte
#     and the same header but for the lines htslib assumes for the names the
#     records written use (undeclared.py bcfcmp); where it fails (view writing
#     a record that uses such a name), mmvt writes BCF that bcftools reads
#     back to mmvt's VCF; a file and stdout are the same bytes;
#   - -j 1 and -j 3 with 4 KiB chunks give the same output.
# A bcftools crash (killed by a signal: BCF-65, BCF-67 under -a) where mmvt
# succeeds is a CRASH line, counted apart.
#
# usage: dev/golden/undeclared_ops.sh FIRST_SEED LAST_SEED [WORKDIR]
#   BCFTOOLS: bcftools 1.25 [bcftools on PATH]
#   MMVT, GEN: the binaries [target/release/mmvt, target/release/examples/gen_multi]
#   KEEP=1 keeps the directory of a seed that differs
#   ATOM=1 adds --atom to the generator
# Prints a line per check that differs, then "N checks, M differ; ..."; exit 1 if any.
set -uo pipefail
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/../.." && pwd)
MMVT=${MMVT:-$repo/target/release/mmvt}
GEN=${GEN:-$repo/target/release/examples/gen_multi}
BCFTOOLS=${BCFTOOLS:-bcftools}
PY="python3 $here/undeclared.py"
first=$1
last=$2
base=${3:-${TMPDIR:-/tmp}}
mkdir -p "$base"
command "$BCFTOOLS" --version 2>/dev/null | head -1 | grep -q '^bcftools 1.25$' ||
    { echo "undeclared_ops.sh: needs bcftools 1.25 (set BCFTOOLS to its path)" >&2; exit 2; }

n=0
bad=0
both_fail=0
norm_writes=0
assumed=0
ncrash=0
atom=
[ "${ATOM:-0}" = 1 ] && atom=--atom
check() { # NAME COMMAND...: the check passes when COMMAND succeeds
    local name=$1
    shift
    n=$((n + 1))
    if ! "$@" >/dev/null 2>&1; then
        bad=$((bad + 1))
        keep=1
        echo "DIFF seed=$seed $name"
    fi
}
same() { cmp -s "$1" "$2"; }
bcfcmp() { # B M: same records, M's header B's plus assumed lines
    local k
    k=$($PY bcfcmp "$1" "$2") || return 1
    assumed=$((assumed + k))
}
reads_back() { # BCF VCF: bcftools reads the BCF to VCF's records
    local r
    r=$(command "$BCFTOOLS" view --no-version -H "$1" 2>/dev/null) || return 1
    [ "$r" = "$(grep -av '^#' "$2")" ]
}

for seed in $(seq "$first" "$last"); do
    w=$(mktemp -d "$base/mmvt-undops-$seed.XXXX")
    keep=0
    cd "$w" || exit 2
    if ! "$GEN" --seed "$seed" --out "$w" --undeclared $atom --records $((150 + seed % 5 * 60)) 2>gen.err; then
        check "generator" false
        continue
    fi
    # htslib writes a PASS line, which mmvt norm (copying the header) does not add
    sed -i '1a ##FILTER=<ID=PASS,Description="All filters passed">' raw.vcf
    nsamples=$(($(grep -m1 '^#CHROM' raw.vcf | tr '\t' '\n' | wc -l) - 9))
    cases=(
        "norm -m-" "norm -m-any" "norm -m-snps" "norm -m+" "norm -m+any" "norm -m+indels"
        "norm -d exact" "norm -d all" "norm -d snps" "norm -m- --old-rec-tag OR" "norm -m+ --old-rec-tag OR"
        "norm -f ref.fa -c w" "norm -f ref.fa -c wx" "norm -f ref.fa -c w -m-" "norm -f ref.fa -c wx -m+"
        "norm -f ref.fa -c w -d exact"
        "norm -a" "norm -a -m-" "norm -a --atom-overlaps ." "norm -a -m+" "norm -a -d exact"
        "norm -a --old-rec-tag OR" "norm -f ref.fa -c s" "norm -f ref.fa -c ws -a" "norm -f ref.fa -c s -m-"
        "norm -f ref.fa -a -m- --old-rec-tag OR" "norm -a -t chr1,chrU" "norm -f ref.fa -c w -m+ -t ^chr2"
        "norm -m- -i QUAL>20" "norm -m+ -e CHROM=\"chrU\"" "norm -f ref.fa -c w -i QUAL>20" "norm -a -e TYPE=\"snp\""
        "norm -f ref.fa -c s -i FILTER=\"PASS\"" "norm -d exact -e QUAL<10" "norm -m- -i FILTER~\"uf1\""
        "view -i QUAL>20" "view -e CHROM=\"chrU\"" "view -v snps -e TYPE=\"indel\"" "view -i FILTER=\"uf0\""
        "view -i INFO/UI0>0"
        "view" "view -v snps" "view -V indels" "view -m3" "view -M2" "view -f PASS" "view -f q10,."
        "view -k" "view -n"
        "sort" "concat"
    )
    if [ "$nsamples" -gt 0 ]; then
        cases+=(
            "view -c 1" "view -C 2:nref" "view -q 0.3" "view -a" "view -u" "view -U" "view -g het"
            "view -p" "view -x" "view -G" "view -s s0" "view -s ^s0" "view -s s0 -I" "view -s s0 -a"
            "view -i GT=\"het\"" "view -i AC>1" "norm -m+ -i GT=\"alt\"" "view -s s0 -e GT=\"ref\""
            "view -i FMT/UG0=\"x\""
        )
    fi
    for c in "${cases[@]}"; do
        read -r cmd args <<<"$c"
        nv=--no-version
        [ "$cmd" = sort ] && nv=
        # VCF out
        TMPDIR=$w command "$BCFTOOLS" $cmd $nv $args raw.vcf >b.vcf 2>/dev/null
        bs=$?
        command "$MMVT" $cmd --quiet --no-provenance -j 1 $args raw.vcf >m1.vcf 2>m1.err
        ms=$?
        if [ $bs -gt 128 ] && [ $bs -lt 255 ] && [ $ms -eq 0 ]; then
            ncrash=$((ncrash + 1))
            echo "CRASH seed=$seed $c (bcftools $bs)"
        fi
        command "$MMVT" $cmd --quiet --no-provenance -j 3 --chunk-bytes 4096 $args raw.vcf >m3.vcf 2>/dev/null
        m3s=$?
        check "$c: -j 1 and -j 3 exit status ($ms, $m3s)" [ $((ms == 0)) -eq $((m3s == 0)) ]
        [ $ms -eq 0 ] && check "$c: -j 1 = -j 3" same m1.vcf m3.vcf
        if [ $bs -eq 0 ]; then
            check "$c: VCF out (bcftools 0, mmvt $ms)" [ $ms -eq 0 ]
            [ $ms -eq 0 ] && check "$c: VCF out" same b.vcf m1.vcf
        elif [ $ms -ne 0 ]; then
            both_fail=$((both_fail + 1))
        elif [ "$cmd" = norm ]; then
            { [ $bs -le 128 ] || [ $bs -eq 255 ]; } && norm_writes=$((norm_writes + 1))
        else
            check "$c: VCF out (bcftools $bs, mmvt 0)" false
        fi
        # BCF out
        TMPDIR=$w command "$BCFTOOLS" $cmd $nv $args -Ou -o b.bcf raw.vcf >/dev/null 2>&1
        bus=$?
        command "$MMVT" $cmd --quiet --no-provenance -j 3 --chunk-bytes 4096 $args -Ou -o m.bcf raw.vcf 2>/dev/null
        mus=$?
        if [ $bus -gt 128 ] && [ $bus -lt 255 ] && [ $mus -eq 0 ]; then
            ncrash=$((ncrash + 1))
            echo "CRASH seed=$seed $c: BCF out (bcftools $bus)"
            continue
        fi
        command "$MMVT" $cmd --quiet --no-provenance -j 1 $args -Ou raw.vcf >ms.bcf 2>/dev/null
        mss=$?
        check "$c: BCF file and stdout exit status ($mus, $mss)" [ $((mus == 0)) -eq $((mss == 0)) ]
        [ $mus -eq 0 ] && check "$c: BCF file = stdout" same m.bcf ms.bcf
        if [ $bus -eq 0 ]; then
            check "$c: BCF out (bcftools 0, mmvt $mus)" [ $mus -eq 0 ]
            [ $mus -eq 0 ] && check "$c: BCF out records and header" bcfcmp b.bcf m.bcf
        elif [ $mus -ne 0 ]; then
            both_fail=$((both_fail + 1))
        elif [ "$cmd" != view ]; then
            check "$c: BCF out (bcftools $bus, mmvt 0)" false
        fi
        # mmvt's VCF is what bcftools reads from mmvt's BCF
        if [ $ms -eq 0 ] && [ $mus -eq 0 ] && { [ $bs -ne 0 ] || [ $bus -ne 0 ]; }; then
            check "$c: bcftools reads mmvt's BCF to mmvt's VCF" reads_back m.bcf m1.vcf
        fi
    done
    # query: names missing from the header in FILTER, INFO and FORMAT
    q='%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%FILTER\t%INFO'
    [ "$nsamples" -gt 0 ] && q="$q[\t%GT]"
    # and with -i/-e (on names the header has, and on one it lacks: both refuse)
    qf=(-i 'QUAL>20' -e 'CHROM="chrU"' -i 'FILTER="uf1"')
    [ "$nsamples" -gt 0 ] && qf+=(-i 'GT="het"' -e 'N_PASS(GT="alt")>1')
    for f in "$q\n" '%LINE'; do
        for ((k = -2; k < ${#qf[@]}; k += 2)); do
            fa=()
            [ $k -ge 0 ] && fa=("${qf[$k]}" "${qf[$((k + 1))]}")
            command "$BCFTOOLS" query "${fa[@]}" -f "$f" raw.vcf >bq.txt 2>/dev/null
            bqs=$?
            command "$MMVT" query --quiet "${fa[@]}" -f "$f" raw.vcf >mq.txt 2>/dev/null
            mqs=$?
            check "query ${fa[*]} -f '$f' exit status ($bqs, $mqs)" [ $((bqs == 0)) -eq $((mqs == 0)) ]
            [ $bqs -eq 0 ] && [ $mqs -eq 0 ] && check "query ${fa[*]} -f '$f'" same bq.txt mq.txt
            command "$MMVT" query --quiet -j 3 --chunk-bytes 4096 "${fa[@]}" -f "$f" raw.vcf >mq3.txt 2>/dev/null
            [ $mqs -eq 0 ] && check "query ${fa[*]} -f '$f' -j 3" same mq.txt mq3.txt
        done
    done
    cd "$base" || exit 2
    if [ $keep = 1 ] && [ "${KEEP:-0}" = 1 ]; then
        echo "kept $w"
    else
        rm -rf "$w"
    fi
done
echo "$n checks, $bad differ; $assumed header lines assumed in BCF written; $both_fail outputs both refuse; $norm_writes VCF outputs norm writes where bcftools fails; $ncrash bcftools crashes"
[ $bad -eq 0 ]
