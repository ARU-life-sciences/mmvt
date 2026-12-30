#!/usr/bin/env bash
# BCFs written by other htslib versions, read by mmvt as bcftools 1.25
# reads them. Random VCFs as the BCF arm of fuzz_diff.sh makes them
# (reader_gen --defined, and gen_vcf plain, --rich and --rich --bad by
# turns) are written as BCF (-Ob, through stdin and stdout) by each writer
# in WRITERS; for each BCF:
#   - reader_check view, query and raw, on one thread and three, from its
#     values and with every record read through its text (--bcf-text),
#     print what they print for the VCF bcftools 1.25 writes from it, and
#     fail with the same message where that fails;
#   - reader_check view = bcftools 1.25 view of that VCF, and query =
#     bcftools 1.25 query of it (an old BCF can hold integers in BCF's
#     reserved range, which bcftools prints and reads back from the text as
#     missing; docs/reader.md "Reading BCF");
#   - mmvt view (VCF, and -O u) = bcftools 1.25 view (VCF, -Ou), and for
#     the gen_vcf sets mmvt norm -f ref.fa = bcftools 1.25 norm -f ref.fa
#     (the same bytes on success; on failure, both fail at the same record);
#   - a BCF bcftools 1.25 refuses, mmvt refuses at the same record.
# It also counts the BCFs whose bytes (decompressed) differ from the BCF
# bcftools 1.25 writes for the same VCF (what the check is worth), and those
# whose VCF from bcftools 1.25 reads back otherwise ("not a fixpoint").
#
# usage: old_bcf.sh BIN WRITERS FIRST_SEED N_SEEDS [RECORDS]
#   BIN holds reader_gen, gen_vcf, reader_check, mmvt, bcftools (1.25) and
#   bgzip, copied there so they do not change under a running job.
#   WRITERS: lines of LABEL<TAB>PATH-TO-BCFTOOLS (any path the job sees).
#   KEEP=1 keeps the inputs that differ (in ./old_bcf_fail/).
# Prints a DIFF line per BCF that differs, then one summary line per writer;
# exit 1 if any differ.
# As an LSF array: bq -a 1-16 -m 2G -t 4h -J oldbcf -- \
#   "$PWD/dev/reader/old_bcf.sh" BIN WRITERS '$((LSB_JOBINDEX*1000))' 100
set -uo pipefail
BIN=$1
WRITERS=$2
eval "FIRST=\$(( $3 ))"
N=$4
RECORDS=${5:-300}
W=$(mktemp -d -p "${TMPDIR:-/tmp}")
trap 'rm -rf "$W"' EXIT
O=$BIN/bcftools
declare -A nbcf nrec bad refused bytes_differ both_refuse moved
labels=()
paths=()
while IFS=$'\t' read -r label path; do
    [ -z "$label" ] && continue
    labels+=("$label")
    paths[${#labels[@]}]=$path
    nbcf[$label]=0 nrec[$label]=0 bad[$label]=0 refused[$label]=0 bytes_differ[$label]=0 both_refuse[$label]=0 moved[$label]=0
    echo "$label: $("$path" --version 2>&1 | head -2 | tr '\n' ' ')"
done < "$WRITERS"

keep() {
    if [ "${KEEP:-0}" = 1 ]; then
        mkdir -p old_bcf_fail
        cp "$1" "old_bcf_fail/$2"
    fi
}

# reader_check's message, with a BCF's "record N" as "line N+H"
bcf_msg() {
    sed -E 's/^reader_check: //' "$1" | awk -v h="$2" '{
        if (match($0, /record [0-9]+: /)) $0 = substr($0, 1, RSTART - 1) "line " (substr($0, RSTART + 7, RLENGTH - 9) + h) ": " substr($0, RSTART + RLENGTH)
        print }'
}

one() { # LABEL BCF VCF REF(or empty) SEED
    local label=$1 bcf=$2 ref=$4 s=$5 why=""
    "$O" view --no-version "$bcf" > "$W/v.vcf" 2> "$W/v.err"
    local vrc=$?
    if [ $vrc -ne 0 ]; then
        # bcftools 1.25 refuses it: mmvt must, at the same record
        "$BIN/reader_check" view "$bcf" > /dev/null 2> "$W/m.err"
        local mrc=$?
        local bat mat
        bat=$(grep '^\[E::' "$W/v.err" | grep -oE ' at [^ ]+:[0-9]+' | head -1 | cut -c5-)
        mat=$(grep -oE '[^ ]+:[0-9]+: ' "$W/m.err" | head -1 | sed 's/: $//')
        if [ $mrc -ne 0 ] && [ -n "$bat" ] && [ "$bat" = "$mat" ]; then
            both_refuse[$label]=$((both_refuse[$label] + 1))
        else
            why="; bcftools 1.25 refuses it ($(grep -m1 '^\[E::' "$W/v.err")), mmvt exit $mrc: $(tail -1 "$W/m.err")"
        fi
    else
        nrec[$label]=$((nrec[$label] + $(grep -vc '^#' "$W/v.vcf")))
        local h fmt
        h=$(grep -c '^#' "$W/v.vcf")
        fmt=$("$BIN/reader_check" format "$W/v.vcf" 2> /dev/null)
        # bcftools 1.25 reading that VCF back
        "$O" view --no-version "$W/v.vcf" > "$W/vv.vcf" 2> /dev/null
        cmp -s "$W/v.vcf" "$W/vv.vcf" || moved[$label]=$((moved[$label] + 1))
        "$O" query -f "$fmt" "$W/v.vcf" > "$W/b.query" 2> /dev/null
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
            if [ $rrc -eq 0 ]; then
                if { [ $mode = view ] && ! cmp -s "$W/ref.out" "$W/vv.vcf"; } ||
                    { [ $mode = query ] && [ $qrc -eq 0 ] && ! cmp -s "$W/ref.out" "$W/b.query"; }; then
                    why="$why; $mode differs from bcftools 1.25 $mode of the BCF's VCF"
                fi
            fi
        done
        # mmvt view and norm
        "$BIN/mmvt" view --quiet --no-provenance -j 2 "$bcf" > "$W/mv.vcf" 2> /dev/null
        [ $? -eq 0 ] && cmp -s "$W/mv.vcf" "$W/v.vcf" || why="$why; mmvt view differs"
        "$O" view --no-version -Ou "$bcf" > "$W/bu.bcf" 2> /dev/null
        "$BIN/mmvt" view --quiet --no-provenance -j 2 -O u "$bcf" > "$W/mu.bcf" 2> /dev/null
        [ $? -eq 0 ] && cmp -s "$W/mu.bcf" "$W/bu.bcf" || why="$why; mmvt view -O u differs"
        if [ -n "$ref" ]; then
            "$O" norm --no-version -f "$ref" "$bcf" > "$W/bn.vcf" 2> "$W/bn.err"
            local brc=$?
            "$BIN/mmvt" norm --quiet --no-provenance -j 2 -f "$ref" "$bcf" > "$W/mn.vcf" 2> "$W/mn.err"
            local nrc=$?
            if [ $brc -eq 0 ] && [ $nrc -eq 0 ]; then
                cmp -s "$W/mn.vcf" "$W/bn.vcf" || why="$why; mmvt norm differs"
            elif [ $brc -ne 0 ] && [ $nrc -ne 0 ]; then
                local bat mat
                bat=$(grep -oE ' at [^ ;:]+:[0-9]+' "$W/bn.err" | tail -1 | cut -c5-)
                mat=$(grep -oE '[^ ]+:[0-9]+: ' "$W/mn.err" | tail -1 | sed 's/: $//')
                [ -n "$bat" ] && [ "$bat" = "$mat" ] || why="$why; norm fails at '$mat', bcftools at '$bat'"
            else
                why="$why; norm exit $nrc, bcftools $brc"
            fi
        fi
    fi
    if [ -n "$why" ]; then
        bad[$label]=$((bad[$label] + 1))
        echo "DIFF seed $s ($label)$why"
        keep "$bcf" "seed$s.$label.bcf"
    fi
}

for ((s = FIRST; s < FIRST + N; s++)); do
    ref=""
    case $((s % 4)) in
        0)
            f=$W/r.vcf
            "$BIN/reader_gen" --seed "$s" --records "$RECORDS" --samples $((s % 5)) --defined > "$f"
            ;;
        *)
            opt=()
            [ $((s % 4)) = 2 ] && opt=(--rich)
            [ $((s % 4)) = 3 ] && opt=(--rich --bad)
            rm -rf "$W/g"
            "$BIN/gen_vcf" --seed "$s" --out "$W/g" --records "$RECORDS" ${opt[@]+"${opt[@]}"} > /dev/null
            f=$W/g/$([ $((s % 8)) -lt 4 ] && echo raw || echo norm).vcf
            ref=$W/g/ref.fa
            ;;
    esac
    # the BCF bcftools 1.25 writes, for comparing bytes
    "$O" view --no-version -Ou < "$f" 2> /dev/null | "$BIN/bgzip" -dc 2> /dev/null | md5sum > "$W/new.md5"
    for i in "${!labels[@]}"; do
        label=${labels[$i]}
        path=${paths[$((i + 1))]}
        if ! "$path" view --no-version -Ob < "$f" > "$W/x.bcf" 2> /dev/null; then
            refused[$label]=$((refused[$label] + 1))
            continue
        fi
        nbcf[$label]=$((nbcf[$label] + 1))
        [ "$("$BIN/bgzip" -dc "$W/x.bcf" 2> /dev/null | md5sum)" = "$(cat "$W/new.md5")" ] || bytes_differ[$label]=$((bytes_differ[$label] + 1))
        one "$label" "$W/x.bcf" "$f" "$ref" "$s"
    done
done
total=0
for label in "${labels[@]}"; do
    echo "seeds $FIRST..$((FIRST + N - 1)) $label: ${nbcf[$label]} BCFs (${bytes_differ[$label]} differ in bytes from 1.25's, ${moved[$label]} not a fixpoint), ${nrec[$label]} records, ${bad[$label]} differ, ${both_refuse[$label]} refused by both at the same record, ${refused[$label]} not written"
    total=$((total + bad[$label]))
done
[ $total -eq 0 ]
