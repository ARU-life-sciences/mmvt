#!/usr/bin/env bash
# Differential test of mmvt sort against bcftools sort 1.25 on seeded random
# data: examples/gen_vcf.rs, with a fifth of the records added again with
# twists that make ties for bcftools' two orders (dev/golden/sort_input.py),
# shuffled. For each seed, six sets: plain, --bad, --rich, --rich --bad, and
# the two rich sets relabelled VCFv4.4 (GT phasing the 4.4 way). For each
# set and each -m: the default (all in one block, in memory), a third of the
# input (a few blocks), 1/45 of it (more than 32 blocks: partial merges, so
# records pass through a merged BCF file), 5k, and 0 (a block per record;
# ZERO=0 leaves it out, as it is slow where creating files is slow):
#   - VCF in, VCF out (-j 1): the same success or failure, the same bytes;
#   - VCF in, BGZF VCF out (-j 2), after gzip -dc;
#   - VCF in, BCF -O u out (-j 3, 4 KiB chunks);
#   - VCF on stdin (-j 2);
#   - BCF in (bcftools view -Ob), VCF out (-j 3, 4 KiB chunks);
#   - BCF in (-Ou), BCF -O u out (-j 1);
#   - BCF in, BCF -O b out (-j 2), after gzip -dc (compressed bytes apart);
#   - mmvt's temporary directory is gone afterwards (-T DIR, and once -T
#     PREFIX).
# And per seed: header-only input; an undeclared INFO tag in the last
# record, and a record on a contig the header lacks (both refuse; mmvt
# leaves no temporary files); BCF cut short (both refuse).
#
# usage: dev/golden/sort.sh FIRST_SEED LAST_SEED [WORKDIR]
#   BCFTOOLS: bcftools 1.25 [bcftools on PATH]
#   MMVT, GEN: the binaries [target/release/mmvt, target/release/examples/gen_vcf]
#   KEEP=1 keeps the directory of a seed that differs
# Prints a line per check that differs, then "N checks, M differ (K
# compressed checks, L differ; S sets skipped)"; exit 1 if any check
# differs. A set is skipped where bcftools can't read its VCF (both are
# checked to refuse it).
set -uo pipefail
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/../.." && pwd)
MMVT=${MMVT:-$repo/target/release/mmvt}
GEN=${GEN:-$repo/target/release/examples/gen_vcf}
BCFTOOLS=${BCFTOOLS:-bcftools}
ZERO=${ZERO:-1}
first=$1
last=$2
base=${3:-${TMPDIR:-/tmp}}
mkdir -p "$base"
command "$BCFTOOLS" --version 2>/dev/null | head -1 | grep -q '^bcftools 1.25$' ||
    { echo "sort.sh: needs bcftools 1.25 (set BCFTOOLS to its path)" >&2; exit 2; }
bcftools() { command "$BCFTOOLS" "$@"; }
mmvt() { command "$MMVT" "$@"; }

n=0
bad=0
nz=0
badz=0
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
same_gz() { cmp -s "$1" <(gzip -dc "$2"); }
both() { [ $(($1 == 0)) -eq $(($2 == 0)) ]; }
fails() { [ "$1" -ne 0 ] && [ "$2" -ne 0 ]; }
empty() { [ -d "$1" ] && [ -z "$(ls -A "$1")" ]; }
bt() { bcftools sort -T "$w/bt/" "$@" 2>/dev/null; }
mt() { mmvt sort --quiet --no-provenance -T "$w/mt/" "$@" 2>/dev/null; }

for seed in $(seq "$first" "$last"); do
    w=$(mktemp -d "$base/mmvt-sort-$seed.XXXX")
    mkdir -p "$w/bt" "$w/mt"
    keep=0
    for mode in plain bad rich richbad rich44 richbad44; do
        d=$w/$mode
        flags=
        records=$((300 + seed % 5 * 100))
        case $mode in
        bad) flags=--bad ;;
        rich*) flags=--rich records=$((records * 3)) ;;
        esac
        case $mode in richbad*) flags="$flags --bad" ;; esac
        if ! "$GEN" --seed "$seed" --out "$d" $flags --records $records 2>"$w/gen.$mode.err"; then
            check "$mode generator" false
            continue
        fi
        cd "$d" || exit 2
        python3 -I "$here/sort_input.py" "$seed$mode" raw.vcf >all.vcf
        case $mode in *44) sed -i '1s/^##fileformat=VCFv4.3$/##fileformat=VCFv4.4/' all.vcf ;; esac
        # the rich sets have records htslib refuses (NULs in sample
        # columns): both must refuse the whole file, then the rest is used
        bt all.vcf -o b.all.vcf
        bs=$?
        mt -j 2 all.vcf -o m.all.vcf
        ms=$?
        check "$mode unfiltered exit status (bcftools $bs, mmvt $ms)" both $bs $ms
        [ $bs -eq 0 ] && [ $ms -eq 0 ] && check "$mode unfiltered" same b.all.vcf m.all.vcf
        perl -ne 'print unless /\x00/' all.vcf >s.vcf
        if ! bcftools view --no-version -Ob s.vcf -o s.b.bcf 2>/dev/null ||
            ! bcftools view --no-version -Ou s.vcf -o s.u.bcf 2>/dev/null; then
            mt -j 1 s.vcf -o /dev/null
            check "$mode bcftools can't read the input, nor mmvt" [ $? -ne 0 ]
            skipped=$((skipped + 1))
            continue
        fi
        u=$(stat -c %s s.u.bcf)
        mems="768M $((u / 3)) $((u / 45)) 5k"
        [ "$ZERO" = 1 ] && mems="$mems 0"
        for m in $mems; do
            bt -m "$m" s.vcf -o b.vcf
            bs=$?
            mt -m "$m" -j 1 s.vcf -o m.vcf
            ms=$?
            check "$mode -m $m VCF exit status (bcftools $bs, mmvt $ms)" both $bs $ms
            [ $bs -eq 0 ] && [ $ms -eq 0 ] || continue
            check "$mode -m $m VCF" same b.vcf m.vcf
            bt -m "$m" s.vcf -Oz -o b.vcf.gz
            mt -m "$m" -j 2 s.vcf -Oz -o m.vcf.gz
            # (compressed VCF differs: htslib puts the header in blocks of
            # its own and keeps lines whole within blocks, mmvt doesn't)
            check "$mode -m $m VCF to BGZF (gzip -dc)" same_gz b.vcf m.vcf.gz
            bt -m "$m" s.vcf -Ou -o b.u.bcf
            mt -m "$m" -j 3 --chunk-bytes 4096 s.vcf -Ou -o m.u.bcf
            check "$mode -m $m VCF to BCF -O u" same b.u.bcf m.u.bcf
            mt -m "$m" -j 2 <s.vcf >m.stdin.vcf
            check "$mode -m $m VCF on stdin" same b.vcf m.stdin.vcf
            bt -m "$m" s.b.bcf -o bb.vcf
            mt -m "$m" -j 3 --chunk-bytes 4096 s.b.bcf -o mb.vcf
            check "$mode -m $m BCF to VCF" same bb.vcf mb.vcf
            bt -m "$m" s.u.bcf -Ou -o bb.u.bcf
            mt -m "$m" -j 1 s.u.bcf -Ou -o mb.u.bcf
            check "$mode -m $m BCF to BCF -O u" same bb.u.bcf mb.u.bcf
            bt -m "$m" s.b.bcf -Ob -o bb.b.bcf
            mt -m "$m" -j 2 s.b.bcf -Ob -o mb.b.bcf
            check "$mode -m $m BCF to BCF -O b (gzip -dc)" cmp -s <(gzip -dc bb.b.bcf) <(gzip -dc mb.b.bcf)
            checkz "$mode -m $m BCF to BCF -O b" same bb.b.bcf mb.b.bcf
            check "$mode -m $m temporary files removed" empty "$w/mt"
        done
        # -T as a prefix (not a directory): its directory goes too
        m=$((u / 45))
        mmvt sort --quiet --no-provenance -T "$w/mt/pre." -m $m s.vcf -o m.vcf 2>/dev/null
        bt -m $m s.vcf -o b.vcf
        check "$mode -T PREFIX -m $m" same b.vcf m.vcf
        check "$mode -T PREFIX: temporary files removed" empty "$w/mt"
        cd "$w" || exit 2
    done
    # header only
    cd "$w/plain" || exit 2
    grep '^#' s.vcf >h.vcf
    bt h.vcf -o b.h.vcf
    mt h.vcf -o m.h.vcf
    check "header only" same b.h.vcf m.h.vcf
    bt h.vcf -Ou -o b.h.bcf
    mt h.vcf -Ou -o m.h.bcf
    check "header only, BCF -O u" same b.h.bcf m.h.bcf
    # records bcftools sort refuses: an undeclared INFO tag (last, after
    # blocks were written), a contig the header lacks
    u=$(stat -c %s s.u.bcf)
    { cat s.vcf; grep -v '^#' s.vcf | head -1 | awk -F'\t' -v OFS='\t' '{$8 = "UNDECLARED=1"; print}'; } >undecl.vcf
    { cat s.vcf; printf 'nosuchcontig\t5\t.\tA\tG\t.\t.\t.\n'; } >nocontig.vcf
    for f in undecl nocontig; do
        for m in 768M $((u / 45)); do
            bt -m $m $f.vcf -o b.$f.vcf
            bs=$?
            mt -m $m -j 3 --chunk-bytes 4096 $f.vcf -o m.$f.vcf
            ms=$?
            check "$f -m $m: both refuse (bcftools $bs, mmvt $ms)" fails $bs $ms
            check "$f -m $m: temporary files removed" empty "$w/mt"
        done
    done
    # BCF cut short
    head -c $((u / 2)) s.u.bcf >cut.bcf
    bt cut.bcf -o b.cut.vcf
    bs=$?
    mt cut.bcf -o m.cut.vcf
    ms=$?
    check "BCF cut short: both refuse (bcftools $bs, mmvt $ms)" fails $bs $ms
    check "BCF cut short: temporary files removed" empty "$w/mt"
    cd "$base" || exit 2
    if [ "$keep" = 1 ] && [ "${KEEP:-0}" = 1 ]; then
        echo "kept $w"
    else
        rm -rf "$w"
    fi
done
echo "$n checks, $bad differ ($nz compressed checks, $badz differ; $skipped sets skipped)"
[ "$bad" -eq 0 ]
