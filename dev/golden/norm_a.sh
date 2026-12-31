#!/usr/bin/env bash
# Differential test of `mmvt norm -a` (atomize), `-c s` (REF from the
# reference), `-N`, `-S lex`, and -r/-R/-t/-T in norm, each also with -i/-e
# (expressions without spaces, as the sets are split at spaces), against
# bcftools 1.25 on seeded random data. For each seed, two sets:
#   - atom: examples/gen_multi --atom (MNPs, complex alleles, ALTs that
#     share or overlap changes, '*', symbolic alleles, N, ALTs equal to
#     REF, REF bases that differ from the reference; INFO and FORMAT fields
#     of Number A, R, G, 1, 2, . and 0, AD and QS (summed); GT haploid to
#     tetraploid, phased and not, with missing alleles; 0 to 5 samples);
#   - odd: gen_multi --atom --odd (fields with the wrong number of values,
#     bad REF), where bcftools often stops.
# For each set and each option set (OPTS, below), VCF and BCF input (bgzip
# VCF with .tbi and BCF with .csi for the region sets):
#   - the same success or failure (on failure, the record bcftools names
#     in its error is the one mmvt names);
#   - where bcftools is killed by a signal (it corrupts its heap: BCF-65,
#     BCF-67) and mmvt succeeds, a CRASH line, counted apart;
#   - on success, VCF out byte for byte at 1 and 8 threads (4 KiB chunks),
#     BCF out (-O u, 8 threads) byte for byte, and the counts of records, realigned,
#     split, joined, duplicates removed and (with -c s) REF checked,
#     swapped and set.
# Left out because bcftools 1.25 crashes or reads memory it should not
# (notes/bcftools_repros.md): -m+ with -f and --old-rec-tag (BCF-14); the
# generator avoids records with no GT among 1 to 3 samples (BCF-12) and
# Number=G fields with one value in every sample (BCF-13); without --odd,
# Number=A and R String FORMAT values of one `.` (BCF-65) and all samples
# haploid (BCF-67).
#
# usage: dev/golden/norm_a.sh FIRST_SEED LAST_SEED [WORKDIR]
#   BCFTOOLS, BGZIP: bcftools 1.25 and its bgzip [on PATH]
#   MMVT, GEN: the binaries [target/release/mmvt,
#     target/release/examples/gen_multi]
#   KEEP=1 keeps the directory of a seed that differs
# Prints a line per check that differs, then "N checks, M differ (F option
# sets where both failed, C where bcftools crashed)"; exit 1 if any check
# differs.
set -uo pipefail
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/../.." && pwd)
MMVT=${MMVT:-$repo/target/release/mmvt}
GEN=${GEN:-$repo/target/release/examples/gen_multi}
BCFTOOLS=${BCFTOOLS:-bcftools}
first=$1
last=$2
base=${3:-${TMPDIR:-/tmp}}
mkdir -p "$base"
command "$BCFTOOLS" --version 2>/dev/null | head -1 | grep -q '^bcftools 1.25$' ||
    { echo "norm_a.sh: needs bcftools 1.25 (set BCFTOOLS to its path)" >&2; exit 2; }
bcftools() { command "$BCFTOOLS" "$@"; }
mmvt() { command "$MMVT" "$@"; }

# option sets, separated by |
OPTS='-a|-a --atom-overlaps .|-a --old-rec-tag OR|-a --atom-overlaps . --old-rec-tag OR|-a -m-|-a -m-any --old-rec-tag OR
|-a -m- --multi-overlaps .|-a -m-any --keep-sum AD|-a -m+|-a -m+any|-a -m+snps -s|-a -d exact|-a -d all|-a -d both
|-a -S lex|-a -m-any -S lex|-a -c C|-a -w 0|-m-any -S lex|-m+ -S lex|-d exact -S lex
|-a -f ref.fa -c w|-a -f ref.fa -c wx|-a -f ref.fa -c x|-a -f ref.fa -c wc|-a -f ref.fa -c w -w 5
|-a -f ref.fa -c w --old-rec-tag OR|-a -f ref.fa -c w -m-any|-a -f ref.fa -c w -m+any|-a -f ref.fa -c w -d exact
|-a --atom-overlaps . -f ref.fa -c w -m-any --old-rec-tag OR|-a -f ref.fa -c w -S lex -m-any -d exact
|-a -f ref.fa -c s|-a -f ref.fa -c ws --old-rec-tag OR|-a -f ref.fa -c xs -m-|-a -f ref.fa -c sC -m-any
|-f ref.fa -c s|-f ref.fa -c s --old-rec-tag OR|-f ref.fa -c ws -m-any|-f ref.fa -c xs -m+|-f ref.fa -c sc
|-f ref.fa -c s -d exact|-f ref.fa -c es|-f ref.fa -c ws -m-any --old-rec-tag OR -w 3
|-a -f ref.fa -c w -N|-f ref.fa -c w -N3|-a -f ref.fa -c s -N|-f ref.fa -c s -N2 --old-rec-tag OR
|-a -e TYPE="snp"|-a -m-any -i N_ALT>1|-a -m+ -e QUAL>30|-a -d exact -i POS>500|-a -S lex -m-any -e N_ALT=1
|-m+ -S lex -i QUAL>10|-f ref.fa -c s -i TYPE="snp"|-f ref.fa -c ws -m-any -e N_ALT>2 --old-rec-tag OR
|-a -f ref.fa -c w -N -i ALT~"T"|-f ref.fa -c w -N3 -e TYPE="indel"|-a -f ref.fa -c s -m+any -i GT="het"
|-a --old-rec-tag OR -e OR="x"|-a -f ref.fa -c w -i AC>2|-f ref.fa -c x -e QUAL>20'
# with regions (through the index) or targets (streamed)
REGIONS='-a -r chr1:200-2000|-a -r chr1:200-2000,chr2 --regions-overlap pos|-a -R regions.txt --regions-overlap variant
|-a -t chr1:200-2000|-a -t ^chr1:200-2000 --targets-overlap variant|-a -T targets.txt --targets-overlap record
|-f ref.fa -c w -r chr2:100-3000 --regions-overlap variant|-m+ -t chr1:300-3000 --targets-overlap record
|-f ref.fa -c s -m- -R regions.txt -T ^targets.txt|-m-any -d exact -r chr2
|-a -r chr1:200-2000 -i TYPE="snp"|-a -t chr1:200-2000 -e N_ALT>1|-m+ -t chr1:300-3000 --targets-overlap record -i QUAL>20
|-f ref.fa -c s -m- -R regions.txt -T ^targets.txt -e TYPE="indel"'

n=0
bad=0
nboth=0
ncrash=0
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
both() { [ $(($1 == 0)) -eq $(($2 == 0)) ]; }
# counts: records realigned split joined dup_removed skipped (by -i/-e) [ref total swapped set]
bcounts() {
    sed -n 's/^Lines .*:\t\([0-9]*\)\/\([0-9]*\)\/\([0-9]*\)\/\([0-9]*\)\/[0-9]*\/\([0-9]*\)\/\([0-9]*\)$/\1 \4 \2 \3 \5 \6/p' "$1" | tr '\n' ' '
    sed -n 's/^REF\/ALT total\/modified\/added: *\t\([0-9]*\)\/\([0-9]*\)\/\([0-9]*\)/\1 \2 \3/p' "$1"
}
mcounts() {
    local l
    l=$(grep ' records, ' "$1" | tr -d ,)
    local t r s j d c w e k
    t=$(sed -n 's/.* \([0-9]*\) records .*/\1/p' <<<"$l")
    r=$(sed -n 's/.* \([0-9]*\) realigned.*/\1/p' <<<"$l")
    s=$(sed -n 's/.* \([0-9]*\) split.*/\1/p' <<<"$l")
    j=$(sed -n 's/.* \([0-9]*\) joined.*/\1/p' <<<"$l")
    d=$(sed -n 's/.* \([0-9]*\) duplicates removed.*/\1/p' <<<"$l")
    k=$(sed -n 's/.* \([0-9]*\) left as they are by -i.*/\1/p' <<<"$l")
    printf '%s ' "$t" "${r:-0}" "${s:-0}" "${j:-0}" "${d:-0}" "${k:-0}"
    c=$(sed -n 's/.* \([0-9]*\) REF checked (\([0-9]*\) swapped with an ALT \([0-9]*\) set from the reference).*/\1 \2 \3/p' <<<"$l")
    echo "$c"
}

run_set() { # NAME OPTION-SETS: in the current directory (raw.vcf, ref.fa)
    local set=$1 list=$2 o f fs
    bcftools view --no-version raw.vcf >in.vcf 2>/dev/null
    bcftools view --no-version -Ou raw.vcf >in.bcf 2>/dev/null
    bcftools view --no-version -Oz --write-index=tbi raw.vcf -o in.vcf.gz 2>/dev/null
    bcftools view --no-version -Ob --write-index=csi raw.vcf -o ix.bcf 2>/dev/null
    IFS='|' read -ra opts <<<"$(tr -d '\n' <<<"$list")"
    for o in "${opts[@]}"; do
        case $o in *' -r '* | *' -R '*) fs="in.vcf.gz ix.bcf" ;; *) fs="in.vcf in.bcf" ;; esac
        for f in $fs; do
            # shellcheck disable=SC2086
            bcftools norm --no-version $o "$f" -o b.vcf 2>b.err
            bs=$?
            # shellcheck disable=SC2086
            mmvt norm --no-provenance -j 1 $o "$f" -o m.vcf 2>m.err
            ms=$?
            if [ $bs -gt 128 ] && [ $bs -lt 255 ] && [ $ms -eq 0 ]; then
                ncrash=$((ncrash + 1))
                echo "CRASH seed=$seed $set $f [$o] (bcftools $bs: $(tail -1 b.err))"
                continue
            fi
            check "$set $f [$o] exit status (bcftools $bs, mmvt $ms)" both $bs $ms
            if [ $bs -ne 0 ] || [ $ms -ne 0 ]; then
                if [ $bs -ne 0 ] && [ $ms -ne 0 ]; then
                    nboth=$((nboth + 1))
                    at=$(grep -v '^Lines\|^Records\|^REF/ALT' b.err | tail -1 | grep -o 'chr[0-9]*:[0-9]*' | tail -1)
                    [ -n "$at" ] && check "$set $f [$o] stops at $at" grep -q "$at\b" m.err
                fi
                continue
            fi
            check "$set $f [$o]" same b.vcf m.vcf
            check "$set $f [$o] counts (bcftools '$(bcounts b.err)', mmvt '$(mcounts m.err)')" \
                test "$(bcounts b.err | xargs)" = "$(mcounts m.err | xargs)"
            # shellcheck disable=SC2086
            mmvt norm --quiet --no-provenance -j 8 --chunk-bytes 4096 $o "$f" -o m8.vcf 2>/dev/null
            check "$set $f [$o] -j 8" same b.vcf m8.vcf
            # shellcheck disable=SC2086
            bcftools norm --no-version $o "$f" -O u -o b.bcf 2>/dev/null
            # shellcheck disable=SC2086
            mmvt norm --quiet --no-provenance -j 8 --chunk-bytes 4096 $o "$f" -O u -o m.bcf 2>/dev/null
            check "$set $f [$o] -O u" same b.bcf m.bcf
        done
    done
}

for seed in $(seq "$first" "$last"); do
    w=$(mktemp -d "$base/mmvt-norm-a-$seed.XXXX")
    keep=0
    for set in atom odd; do
        d=$w/$set
        case $set in
            atom) "$GEN" --seed "$seed" --out "$d" --atom --records $((150 + seed % 5 * 60)) 2>"$w/gen.err" ;;
            odd) "$GEN" --seed "$seed" --out "$d" --atom --odd --records $((150 + seed % 5 * 60)) 2>"$w/gen.err" ;;
        esac || { check "$set generator" false; continue; }
        cd "$d" || exit 2
        # random regions and targets (1-based, inclusive)
        printf 'chr1\t%d\t%d\nchr2\t%d\t%d\n' $((seed % 300 + 1)) $((seed % 300 + 1500)) $((seed % 200 + 100)) $((seed % 200 + 2500)) >regions.txt
        printf 'chr1\t%d\t%d\nchr2\t%d\t%d\n' $((seed % 500 + 400)) $((seed % 500 + 900)) $((seed % 100 + 1)) $((seed % 100 + 1800)) >targets.txt
        run_set $set "$OPTS|$REGIONS"
        cd "$w" || exit 2
    done
    if [ $keep = 1 ] && [ "${KEEP:-0}" = 1 ]; then
        echo "kept $w"
    else
        rm -rf "$w"
    fi
done
echo "$n checks, $bad differ ($nboth option sets where both failed, $ncrash where bcftools crashed; seeds $first-$last)"
[ $bad = 0 ]
