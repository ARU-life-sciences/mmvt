#!/bin/bash
# Differential fuzzing of `mmvt query` against `bcftools query` 1.25.
#
# For each seed: a random VCF from examples/reader_gen.rs (seed % 5
# samples; VCF arm without --defined, so htslib adds its dummy header
# lines, BCF arm with --defined, written by bcftools view -Ob or -Ou by
# turns) and K random formats with options from examples/query_gen.rs.
# Each format runs through bcftools query and through mmvt query on one
# thread and on three with small chunks. The rules:
#   - both succeed: stdout byte for byte the same;
#   - bcftools fails: mmvt fails too, or succeeds having printed what
#     bcftools printed first (mmvt checks less of what it does not print;
#     counted apart as "mmvt printed more");
#   - both fail: bcftools' stdout is the start of mmvt's (bcftools reads
#     ahead and may stop a record early);
#   - mmvt on three threads prints and exits as on one;
#   - a command that runs over 120 s is a difference.
# With no sample kept, %_GT_TO_HAP and %_GT_TO_HAP2 make bcftools step
# before its buffer when nothing is printed before them on the line
# (undefined behaviour; docs/query.md): those cases are counted apart.
# Formats with %_GT_TO_HAP2 run on the records whose FORMAT does not end
# in GT (where bcftools may read past the record).
# The VCF arm's -s lists keep a sample (BCF-09: with none kept, bcftools
# brings the samples back after a header line it adds for an undefined
# tag). VCFv4.4 files get formats without %GT, %TGT, %IUPACGT and %FORMAT, which
# print a GT, and instead a check that mmvt's %GT is the GT bcftools view
# writes and its %TGT and %IUPACGT are bcftools query's with that phase
# prefix (docs/query.md, BCF-07).
#
# usage: [ARM=bcf] [K=20] fuzz_diff.sh BIN FIRST_SEED N_SEEDS [RECORDS]
#   BIN holds reader_gen, query_gen, mmvt and bcftools (1.25), copied there
#   so the binaries do not change under a running job. KEEP=1 keeps the
#   inputs that differ (in ./fuzz_diff_fail/); VERBOSE=1 shows the cases
#   bcftools refuses and mmvt prints.
# As an LSF array: bq -a 1-16 -m 2G -t 4h -J qdiff -- \
#   "$PWD/dev/query/fuzz_diff.sh" BIN '$((LSB_JOBINDEX*1000))' 1000
set -uo pipefail
BIN=$1
# the seed may be given as an expression of $LSB_JOBINDEX, passed quoted
eval "FIRST=\$(( $2 ))"
N=$3
RECORDS=${4:-200}
ARM=${ARM:-vcf}
K=${K:-20}
W=$(mktemp -d -p "${TMPDIR:-/tmp}")
trap 'rm -rf "$W"' EXIT
nf=0 ncase=0 same=0 bothfail=0 more=0 bad=0 v44=0 ub=0
T=${TIMEOUT:-120}

keep() {
    if [ "${KEEP:-0}" = 1 ]; then
        mkdir -p fuzz_diff_fail
        cp "$1" "fuzz_diff_fail/$2"
    fi
}

# one format with options against the file; sets why
one() {
    local f=$1 opts=$2 fmt=$3
    # shellcheck disable=SC2086
    timeout "$T" "$BIN/bcftools" query $opts -f "$fmt" "$f" > "$W/b.out" 2> "$W/b.err"
    local brc=$?
    # shellcheck disable=SC2086
    timeout "$T" "$BIN/mmvt" query --quiet $opts -f "$fmt" -j 1 "$f" > "$W/m.out" 2> "$W/m.err"
    local mrc=$?
    # shellcheck disable=SC2086
    timeout "$T" "$BIN/mmvt" query --quiet $opts -f "$fmt" -j 3 --chunk-bytes 3000 "$f" > "$W/m3.out" 2> /dev/null
    local m3rc=$?
    why=""
    ncase=$((ncase + 1))
    if [ $brc -eq 124 ] || [ $mrc -eq 124 ] || [ $m3rc -eq 124 ]; then
        why="timed out after $T s (exit bcftools $brc, mmvt $mrc, mmvt -j 3 $m3rc)"
    elif [ $mrc -ne $m3rc ] || ! cmp -s "$W/m.out" "$W/m3.out"; then
        why="three threads differ from one (exit $m3rc vs $mrc)"
    elif [ $brc -eq 0 ] && [ $mrc -eq 0 ]; then
        if cmp -s "$W/b.out" "$W/m.out"; then
            same=$((same + 1))
        else
            why="output: $(cmp "$W/b.out" "$W/m.out" 2>&1 | head -1)"
        fi
    elif [ $brc -eq 0 ]; then
        why="mmvt fails, bcftools does not: $(tail -1 "$W/m.err")"
    else
        local nb
        nb=$(stat -c %s "$W/b.out")
        if cmp -s -n "$nb" "$W/b.out" "$W/m.out" && [ "$(stat -c %s "$W/m.out")" -ge "$nb" ]; then
            if [ $mrc -ne 0 ]; then
                bothfail=$((bothfail + 1))
            else
                more=$((more + 1))
                [ "${VERBOSE:-0}" = 1 ] && echo "MORE query $opts -f '$fmt': bcftools: $(grep -v '^\[W::' "$W/b.err" | head -1)"
            fi
        else
            why="bcftools fails ($(grep -v '^\[W::' "$W/b.err" | head -1)), and mmvt's output does not start with what bcftools printed"
        fi
    fi
    # shellcheck disable=SC2086
    if [ -n "$why" ] && [[ $fmt == *_GT_TO_HAP* ]] && [ "$("$BIN/mmvt" query --quiet $opts -l "$f" 2> /dev/null | wc -l)" = 0 ]; then
        ub=$((ub + 1))
        why=""
    fi
}

# VCFv4.4: mmvt's %GT is bcftools view's GT; %TGT and %IUPACGT are
# bcftools query's with view's phase prefix
v44_check() {
    local f=$1
    "$BIN/bcftools" view -H "$f" 2> /dev/null | awk -F'\t' '{
        n = split($9, k, ":"); g = 0
        for (i = 1; i <= n; i++) if (k[i] == "GT") g = i
        for (j = 10; j <= NF; j++) {
            if (!g) { print "."; continue }
            m = split($j, v, ":")
            print (g <= m ? v[g] : ".")
        }
    }' > "$W/gt.view"
    "$BIN/bcftools" query -f '[%TGT\t%IUPACGT\n]' "$f" > "$W/tgt.b" 2> /dev/null || return 0
    paste "$W/gt.view" "$W/tgt.b" | awk -F'\t' '{
        g = $1; p = substr(g, 1, 1); if (p != "/" && p != "|") p = ""
        rest = (p == "" ? g : substr(g, 2)); ploidy = gsub(/[\/|]/, "&", rest) + 1
        i = (ploidy == 2 && length($3) == 1) ? $3 : p $3
        print g "\t" p $2 "\t" i
    }' > "$W/gt.want"
    "$BIN/mmvt" query --quiet -f '[%GT\t%TGT\t%IUPACGT\n]' "$f" > "$W/gt.got" 2> /dev/null
    ncase=$((ncase + 1))
    v44=$((v44 + 1))
    if cmp -s "$W/gt.want" "$W/gt.got"; then
        same=$((same + 1))
    else
        why="VCFv4.4 GT check: $(cmp "$W/gt.want" "$W/gt.got" 2>&1 | head -1)"
    fi
}

file_cases() {
    local f=$1 s=$2 ns=$3 name=$4 gtopt=()
    grep -q '^##fileformat=VCFv4.4' "$W/r.vcf" && gtopt=(--no-gt)
    # the VCFs have undefined tags: keep a sample (docs/query.md, BCF-09)
    [ "$ARM" = vcf ] && gtopt+=(--some-kept)
    "$BIN/query_gen" --seed "$s" --n "$K" --samples "$ns" ${gtopt[@]+"${gtopt[@]}"} > "$W/cases"
    local nbad=0
    local line opts fmt
    while IFS= read -r line; do
        opts=${line%%$'\t'*}
        fmt=${line#*$'\t'}
        case $fmt in
            *_GT_TO_HAP2*) one "$W/hap.$name" "$opts" "$fmt" ;;
            *) one "$f" "$opts" "$fmt" ;;
        esac
        if [ -n "$why" ]; then
            nbad=$((nbad + 1))
            echo "DIFF seed $s $name: query $opts -f '$fmt': $why"
        fi
    done < "$W/cases"
    if [ "${gtopt[0]:-}" = --no-gt ] && [ "$ns" -gt 0 ]; then
        v44_check "$f"
        if [ -n "$why" ]; then
            nbad=$((nbad + 1))
            echo "DIFF seed $s $name: $why"
        fi
    fi
    if [ $nbad -gt 0 ]; then
        bad=$((bad + nbad))
        keep "$f" "seed$s.$name"
    fi
}

# the records whose FORMAT does not end in GT: at a site where every
# sample is haploid, bcftools' %_GT_TO_HAP2 reads the byte after the GT
# values, past the record if GT comes last (docs/query.md)
no_gt_last() {
    awk -F'\t' '/^#/ || $9 !~ /(^|:)GT$/' "$1"
}

for ((s = FIRST; s < FIRST + N; s++)); do
    ns=$((s % 5))
    if [ "$ARM" = bcf ]; then
        # without VCF 4.4's leading phase, which htslib counts in GT's size:
        # from a record mmvt reads through its text, it takes the size from
        # the values (docs/query.md)
        "$BIN/reader_gen" --seed "$s" --records "$RECORDS" --samples "$ns" --defined |
            awk -F'\t' -v OFS='\t' '/^#/ { print; next } {
                n = split($9, k, ":"); g = 0
                for (i = 1; i <= n; i++) if (k[i] == "GT") g = i
                if (g) for (j = 10; j <= NF; j++) {
                    m = split($j, v, ":")
                    if (g <= m && v[g] ~ /^[\/|]/) { v[g] = substr(v[g], 2); x = v[1]; for (i = 2; i <= m; i++) x = x ":" v[i]; $j = x }
                }
                print }' > "$W/r.vcf"
        o=$([ $((s % 2)) = 0 ] && echo b || echo u)
        "$BIN/bcftools" view -O$o -o "$W/r.bcf" "$W/r.vcf" 2> /dev/null || continue
        no_gt_last "$W/r.vcf" | "$BIN/bcftools" view -O$o -o "$W/hap.$o.bcf" 2> /dev/null || continue
        nf=$((nf + 1))
        file_cases "$W/r.bcf" "$s" "$ns" "$o.bcf"
    else
        "$BIN/reader_gen" --seed "$s" --records "$RECORDS" --samples "$ns" > "$W/r.vcf"
        no_gt_last "$W/r.vcf" > "$W/hap.vcf"
        nf=$((nf + 1))
        file_cases "$W/r.vcf" "$s" "$ns" vcf
    fi
done
echo "seeds $FIRST..$((FIRST + N - 1)) ($ARM): $nf files, $ncase cases ($v44 VCFv4.4 GT checks), $same identical, $bothfail both fail (bcftools' output a prefix of mmvt's), $more bcftools fails and mmvt printed more, $ub %_GT_TO_HAP with no sample (bcftools undefined), $bad differ"
[ $bad -eq 0 ]
