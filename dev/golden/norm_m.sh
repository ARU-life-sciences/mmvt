#!/usr/bin/env bash
# Differential test of `mmvt norm -m`, `-d` and `--old-rec-tag` against
# bcftools 1.25 on seeded random data. For each seed, three sets:
#   - clean: examples/gen_multi (multiallelics of every kind, groups of
#     records at one position to join or drop, Number A/R/G/1/. fields of
#     every type, GT haploid and diploid, 0 to 5 samples);
#   - odd: gen_multi --odd (fields with the wrong number of values,
#     triploid GT, bad REF, SVLEN not Number=A), where bcftools often stops;
#   - plain: examples/gen_vcf (repeats, symbolic alleles, breakends, gVCF),
#     with a shorter list of options.
# For each set and each option set (OPTS, below), VCF and BCF input:
#   - the same success or failure (and on failure, the record bcftools
#     names in its error is the one mmvt names);
#   - on success, VCF out byte for byte at 1 and 4 threads (4 KiB chunks),
#     BCF out (-O u) byte for byte after gzip -dc, and the counts of
#     records, realigned, split, joined and duplicates removed.
# Some option sets add -i/-e (expressions without spaces, as the sets are
# split at spaces): those records are passed over, as bcftools does.
# Left out because bcftools 1.25 crashes or reads memory it should not
# (notes/bcftools_repros.md): -m+ with -f and --old-rec-tag (BCF-14); the
# generator avoids records with no GT among 1 to 3 samples (BCF-12) and
# Number=G fields with one value in every sample (BCF-13).
#
# usage: dev/golden/norm_m.sh FIRST_SEED LAST_SEED [WORKDIR]
#   BCFTOOLS: bcftools 1.25 [bcftools on PATH]
#   MMVT, GEN, GENV: the binaries [target/release/mmvt,
#     target/release/examples/gen_multi, target/release/examples/gen_vcf]
#   KEEP=1 keeps the directory of a seed that differs
# Prints a line per check that differs, then "N checks, M differ (F option
# sets where both failed)"; exit 1 if any check differs.
set -uo pipefail
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/../.." && pwd)
MMVT=${MMVT:-$repo/target/release/mmvt}
GEN=${GEN:-$repo/target/release/examples/gen_multi}
GENV=${GENV:-$repo/target/release/examples/gen_vcf}
BCFTOOLS=${BCFTOOLS:-bcftools}
first=$1
last=$2
base=${3:-${TMPDIR:-/tmp}}
mkdir -p "$base"
command "$BCFTOOLS" --version 2>/dev/null | head -1 | grep -q '^bcftools 1.25$' ||
    { echo "norm_m.sh: needs bcftools 1.25 (set BCFTOOLS to its path)" >&2; exit 2; }
bcftools() { command "$BCFTOOLS" "$@"; }
mmvt() { command "$MMVT" "$@"; }

# option sets, separated by |
MULTI='-m-|-m-snps|-m-indels|-m-any|-m+|-m+snps|-m+indels|-m+any|-d exact|-d all|-d snps|-d indels|-d both|-D
|-m-any -d exact|-m- --keep-sum AD|-m- --multi-overlaps .|-m+ --no-update AC|-m+ --no-update AC,AN|-m+ -s
|-m-snps -m+|-c C -m-|-c C -m+any|-c C -d exact
|-m- -f ref.fa -c w|-m-any -f ref.fa -c w -w 5|-m-indels -f ref.fa -c wx|-m- -f ref.fa -c x
|-m+ -f ref.fa -c w|-m+any -f ref.fa -c w -w 0|-m+snps -f ref.fa -c wc|-m+any -f ref.fa -c wx -d exact
|-m-both -m+both -f ref.fa -c w|-d exact -f ref.fa -c w|-d both -f ref.fa -c wC|-d all -f ref.fa -c w -w 3
|-m-any -f ref.fa -c w --old-rec-tag OR|--old-rec-tag OR -f ref.fa -c w|-m+ --old-rec-tag OR
|-m- -c C -f ref.fa -c w|-m- --force|-m-any --force -f ref.fa -c w|-m-snps --force --keep-sum AD
|-m- -i TYPE="snp"|-m+ -e N_ALT>1|-d exact -i QUAL>20|-m-any -f ref.fa -c w -e TYPE="indel"
|-m+any -f ref.fa -c w -i GT="het"|-m+ -c C -e POS>500|-m- --old-rec-tag OR -i ALT~"T"'
PLAIN='-m-|-m+|-m+any|-d exact|-d all|-m-any -f ref.fa -c w|-m+any -f ref.fa -c w|-d both -f ref.fa -c w
|-m- -f ref.fa -c x --old-rec-tag OR|-f ref.fa -c w -e TYPE="indel"|-f ref.fa -c x -i QUAL>30|-m+any -f ref.fa -c w -i N_ALT=1'

n=0
bad=0
nboth=0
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
# counts: records realigned split joined dup_removed skipped (by -i/-e)
bcounts() { sed -n 's/^Lines .*:\t\([0-9]*\)\/\([0-9]*\)\/\([0-9]*\)\/\([0-9]*\)\/[0-9]*\/\([0-9]*\)\/\([0-9]*\)$/\1 \4 \2 \3 \5 \6/p' "$1"; }
mcounts() {
    local l
    l=$(grep ' records, ' "$1" | tr -d ,)
    local t r s j d k
    t=$(sed -n 's/.* \([0-9]*\) records .*/\1/p' <<<"$l")
    r=$(sed -n 's/.* \([0-9]*\) realigned.*/\1/p' <<<"$l")
    s=$(sed -n 's/.* \([0-9]*\) split.*/\1/p' <<<"$l")
    j=$(sed -n 's/.* \([0-9]*\) joined.*/\1/p' <<<"$l")
    d=$(sed -n 's/.* \([0-9]*\) duplicates removed.*/\1/p' <<<"$l")
    k=$(sed -n 's/.* \([0-9]*\) left as they are by -i.*/\1/p' <<<"$l")
    echo "$t ${r:-0} ${s:-0} ${j:-0} ${d:-0} ${k:-0}"
}

run_set() { # NAME OPTION-SETS: in the current directory (raw.vcf, ref.fa)
    local set=$1 list=$2 o f
    bcftools view --no-version raw.vcf >in.vcf 2>/dev/null
    bcftools view --no-version -Ou raw.vcf >in.bcf 2>/dev/null
    IFS='|' read -ra opts <<<"$(tr -d '\n' <<<"$list")"
    for o in "${opts[@]}"; do
        for f in in.vcf in.bcf; do
            # shellcheck disable=SC2086
            bcftools norm --no-version $o "$f" -o b.vcf 2>b.err
            bs=$?
            # shellcheck disable=SC2086
            mmvt norm --no-provenance -j 1 $o "$f" -o m.vcf 2>m.err
            ms=$?
            check "$set $f [$o] exit status (bcftools $bs, mmvt $ms)" both $bs $ms
            if [ $bs -ne 0 ] || [ $ms -ne 0 ]; then
                if [ $bs -ne 0 ] && [ $ms -ne 0 ]; then
                    nboth=$((nboth + 1))
                    # where bcftools names the record it stopped at, mmvt
                    # must name the same one
                    at=$(grep -v '^Lines\|^Records' b.err | tail -1 | grep -o 'chr[0-9]*:[0-9]*' | tail -1)
                    [ -n "$at" ] && check "$set $f [$o] stops at $at" grep -q "$at\b" m.err
                fi
                continue
            fi
            check "$set $f [$o]" same b.vcf m.vcf
            check "$set $f [$o] counts (bcftools '$(bcounts b.err)', mmvt '$(mcounts m.err)')" \
                test "$(bcounts b.err)" = "$(mcounts m.err)"
            # shellcheck disable=SC2086
            mmvt norm --quiet --no-provenance -j 4 --chunk-bytes 4096 $o "$f" -o m4.vcf 2>/dev/null
            check "$set $f [$o] -j 4" same b.vcf m4.vcf
            # shellcheck disable=SC2086
            bcftools norm --no-version $o "$f" -O u -o b.bcf 2>/dev/null
            # shellcheck disable=SC2086
            mmvt norm --quiet --no-provenance -j 4 --chunk-bytes 4096 $o "$f" -O u -o m.bcf 2>/dev/null
            check "$set $f [$o] -O u" samez b.bcf m.bcf
        done
    done
}

for seed in $(seq "$first" "$last"); do
    w=$(mktemp -d "$base/mmvt-norm-m-$seed.XXXX")
    keep=0
    for set in clean odd plain; do
        d=$w/$set
        case $set in
            clean) "$GEN" --seed "$seed" --out "$d" --records $((150 + seed % 5 * 60)) 2>"$w/gen.err" ;;
            odd) "$GEN" --seed "$seed" --out "$d" --odd --records $((150 + seed % 5 * 60)) 2>"$w/gen.err" ;;
            plain) "$GENV" --seed "$seed" --out "$d" --records $((200 + seed % 7 * 50)) 2>"$w/gen.err" ;;
        esac || { check "$set generator" false; continue; }
        cd "$d" || exit 2
        if [ $set = plain ]; then run_set $set "$PLAIN"; else run_set $set "$MULTI"; fi
        cd "$w" || exit 2
    done
    if [ $keep = 1 ] && [ "${KEEP:-0}" = 1 ]; then
        echo "kept $w"
    else
        rm -rf "$w"
    fi
done
echo "$n checks, $bad differ ($nboth option sets where both failed; seeds $first-$last)"
[ $bad = 0 ]
