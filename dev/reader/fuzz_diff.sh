#!/bin/bash
# Differential fuzzing of the reader against bcftools 1.25.
#
# VCF arm (the default): random VCFs from examples/reader_gen.rs, read by
# examples/reader_check.rs (on one thread and on three) and by bcftools
# view / query; every output must be byte for byte the same. A file both
# refuse must be refused at the same record (CHROM:POS in bcftools' error
# and mmvt's).
#
# BCF arm (ARM=bcf): random VCFs (reader_gen --defined, and gen_vcf plain,
# --rich and --rich --bad by turns), written as BCF by bcftools (-Ob, and
# -Ou, which is BGZF without compression). For each BCF, reader_check view,
# query and raw on the BCF, on one thread and on three, from its values and
# with every record read through its text (--bcf-text), must print what
# they print for the VCF `bcftools view` writes from it, and fail with the
# same message where that fails (record N in a BCF is line N + header
# lines there); view must print what bcftools view prints, and query what
# bcftools query prints on the BCF.
#
# usage: [ARM=bcf] fuzz_diff.sh BIN FIRST_SEED N_SEEDS [RECORDS]
#   BIN holds reader_gen, reader_check and bcftools (1.25), and for the BCF
#   arm gen_vcf, copied there so the binaries do not change under a running
#   job. Samples per file are seed % 5 (0 = sites only). KEEP=1 keeps the
#   inputs that differ (in ./fuzz_diff_fail/).
# As an LSF array: bq -a 1-16 -m 2G -t 2h -J rdiff -- \
#   "$PWD/dev/reader/fuzz_diff.sh" BIN '$((LSB_JOBINDEX*1000))' 1000
set -uo pipefail
BIN=$1
# the seed may be given as an expression of $LSB_JOBINDEX, passed quoted
eval "FIRST=\$(( $2 ))"
N=$3
RECORDS=${4:-300}
ARM=${ARM:-vcf}
W=$(mktemp -d -p "${TMPDIR:-/tmp}")
trap 'rm -rf "$W"' EXIT
nf=0 nrec=0 bad=0 refused=0

keep() {
    if [ "${KEEP:-0}" = 1 ]; then
        mkdir -p fuzz_diff_fail
        cp "$1" "fuzz_diff_fail/$2"
    fi
}

vcf_arm() {
    local s=$1 f=$W/r.vcf
    "$BIN/reader_gen" --seed "$s" --records "$RECORDS" --samples $((s % 5)) > "$f"
    nf=$((nf + 1))
    nrec=$((nrec + RECORDS))
    "$BIN/bcftools" view --no-version "$f" > "$W/b.view" 2> "$W/b.err"
    brc=$?
    "$BIN/reader_check" view "$f" > "$W/m.view" 2> "$W/m.err"
    mrc=$?
    fmt=$("$BIN/reader_check" format "$f")
    "$BIN/bcftools" query -f "$fmt" "$f" > "$W/b.query" 2> /dev/null
    "$BIN/reader_check" query "$f" > "$W/m.query" 2>> "$W/m.err"
    "$BIN/reader_check" query "$f" -j 3 > "$W/m3.query" 2>> "$W/m.err"
    "$BIN/reader_check" view "$f" -j 3 > "$W/m3.view" 2>> "$W/m.err"
    why=""
    if [ $brc -ne 0 ] && [ $mrc -ne 0 ]; then
        # both refuse the file: at the same record?
        bat=$(grep '^\[E::' "$W/b.err" | grep -oE ' at [^ ]+:[0-9]+' | head -1 | cut -c5-)
        mat=$(grep -oE 'line [0-9]+: [^ ]+:[0-9]+' "$W/m.err" | head -1 | sed 's/^line [0-9]*: //')
        if [ -n "$bat" ] && [ "$bat" = "$mat" ]; then
            refused=$((refused + 1))
            return
        fi
        why="both refuse, bcftools at '$bat', mmvt at '$mat': $(tail -1 "$W/m.err")"
    elif [ $brc -ne 0 ] || [ $mrc -ne 0 ]; then
        why="exit codes bcftools $brc, mmvt $mrc: $(tail -1 "$W/m.err")"
    elif ! cmp -s "$W/b.view" "$W/m.view"; then
        why="view: $(cmp "$W/b.view" "$W/m.view" | head -1)"
    elif ! cmp -s "$W/b.query" "$W/m.query"; then
        why="query: $(cmp "$W/b.query" "$W/m.query" | head -1)"
    elif ! cmp -s "$W/m.view" "$W/m3.view" || ! cmp -s "$W/m.query" "$W/m3.query"; then
        why="three threads differ from one"
    fi
    if [ -n "$why" ]; then
        bad=$((bad + 1))
        echo "DIFF seed $s: $why"
        keep "$f" "seed$s.vcf"
    fi
}

# reader_check's message, with a BCF's "record N" as "line N+H"
bcf_msg() {
    sed -E 's/^reader_check: //' "$1" | awk -v h="$2" '{
        if (match($0, /record [0-9]+: /)) $0 = substr($0, 1, RSTART - 1) "line " (substr($0, RSTART + 7, RLENGTH - 9) + h) ": " substr($0, RSTART + RLENGTH)
        print }'
}

nbcf=0 oracle=0
bcf_arm() {
    local s=$1 f
    case $((s % 4)) in
        0)
            f=$W/r.vcf
            "$BIN/reader_gen" --seed "$s" --records "$RECORDS" --samples $((s % 5)) --defined > "$f"
            ;;
        *)
            local opt=()
            [ $((s % 4)) = 2 ] && opt=(--rich)
            [ $((s % 4)) = 3 ] && opt=(--rich --bad)
            rm -rf "$W/g"
            "$BIN/gen_vcf" --seed "$s" --out "$W/g" --records "$RECORDS" ${opt[@]+"${opt[@]}"} > /dev/null
            f=$W/g/$([ $((s % 8)) -lt 4 ] && echo raw || echo norm).vcf
            ;;
    esac
    nf=$((nf + 1))
    for o in b u; do
        local bcf=$W/$o.bcf why=""
        if ! "$BIN/bcftools" view -O$o -o "$bcf" "$f" 2> /dev/null; then
            refused=$((refused + 1))
            continue
        fi
        nbcf=$((nbcf + 1))
        "$BIN/bcftools" view --no-version "$bcf" > "$W/v.vcf" 2> /dev/null
        local vrc=$?
        nrec=$((nrec + $(grep -vc '^#' "$W/v.vcf")))
        local h
        h=$(grep -c '^#' "$W/v.vcf")
        local fmt
        fmt=$("$BIN/reader_check" format "$W/v.vcf" 2> /dev/null)
        "$BIN/bcftools" query -f "$fmt" "$bcf" > "$W/b.query" 2> /dev/null
        local qrc=$?
        for mode in view query raw; do
            "$BIN/reader_check" $mode "$W/v.vcf" > "$W/ref.out" 2> "$W/ref.err"
            local rrc=$?
            for j in 1 3; do
                for t in "" --bcf-text; do
                    "$BIN/reader_check" $mode "$bcf" -j $j $t > "$W/m.out" 2> "$W/m.err"
                    local mrc=$? tag="$mode -j $j${t:+ $t}"
                    if [ $mrc -ne $rrc ]; then
                        why="$why; $tag: exit $mrc, the VCF's $rrc: $(tail -1 "$W/m.err")$(tail -1 "$W/ref.err")"
                    elif ! cmp -s "$W/m.out" "$W/ref.out"; then
                        why="$why; $tag: $(cmp "$W/m.out" "$W/ref.out" 2>&1 | head -1)"
                    elif [ $mrc -ne 0 ] && [ "$(bcf_msg "$W/m.err" "$h")" != "$(sed 's/^reader_check: //' "$W/ref.err")" ]; then
                        why="$why; $tag: error '$(tail -1 "$W/m.err")', the VCF's '$(tail -1 "$W/ref.err")'"
                    fi
                done
            done
            # against bcftools itself
            if [ $rrc -eq 0 ] && [ $vrc -eq 0 ]; then
                if { [ $mode = view ] && ! cmp -s "$W/ref.out" "$W/v.vcf"; } ||
                    { [ $mode = query ] && [ $qrc -eq 0 ] && ! cmp -s "$W/ref.out" "$W/b.query"; }; then
                    oracle=$((oracle + 1))
                    why="$why; $mode differs from bcftools $mode of the BCF"
                fi
            fi
        done
        if [ -n "$why" ]; then
            bad=$((bad + 1))
            echo "DIFF seed $s ($o.bcf)$why"
            keep "$bcf" "seed$s.$o.bcf"
        fi
    done
}

for ((s = FIRST; s < FIRST + N; s++)); do
    if [ "$ARM" = bcf ]; then bcf_arm "$s"; else vcf_arm "$s"; fi
done
if [ "$ARM" = bcf ]; then
    echo "seeds $FIRST..$((FIRST + N - 1)): $nf VCFs, $nbcf BCFs, $nrec records, $bad BCFs differ ($oracle from bcftools), $refused not written as BCF by bcftools"
else
    echo "seeds $FIRST..$((FIRST + N - 1)): $nf files, $nrec records, $bad differ, $refused refused by both at the same record"
fi
[ $bad -eq 0 ]
