#!/usr/bin/env bash
# Differential check of the reader, `mmvt view` and `mmvt norm` against
# bcftools 1.25 on one real BGZF VCF and the BCF bcftools writes from it
# (-Ob), streamed: each output is counted and hashed (md5) as it is
# written, so a 14 GB VCF needs no disk. Then reader_bench timings, the
# current build against an older one, alternating, 3 runs each.
#
# Checks (A = bcftools, B = mmvt; "same" = the same md5 and byte count, and
# both exit 0):
#   VCF in: reader_check view (-j 1, -j 4) = bcftools view --no-version;
#           reader_check query = bcftools query -f "$(reader_check format)";
#           mmvt view (VCF and -O u) = bcftools view (VCF and -Ou);
#           mmvt norm -f REF (VCF and -O u) = bcftools norm -f REF, and
#           on the VCF bcftools view writes (mmvt keeps the bytes of
#           records it leaves alone: docs/divergences.md)
#   BCF in: reader_check view (-j 1, -j 4, --bcf-text) = bcftools view;
#           reader_check query = bcftools query on the BCF;
#           reader_check raw = reader_check raw of the VCF bcftools writes;
#           mmvt view (VCF and -O u), mmvt norm -f REF = bcftools's
#
# usage: real_check.sh BIN VCF.gz REF.fa OUTDIR [checks|bench|both|query]
#   BIN holds bcftools (1.25), mmvt, reader_check, reader_bench and, for the
#   timings, reader_bench.old, copied there so they do not change under a
#   running job. OUTDIR gets NAME.bcf, NAME.checks.tsv (one line per check)
#   and NAME.bench.tsv (every run: wall seconds, peak RSS in KB).
#   OLD_TIMEOUT=SECONDS stops a run of reader_bench.old after that long, and
#   skips its other runs of that input and mode (0.1.1 reads BCF records with
#   many samples through text in time quadratic in the samples).
#   ONLY=vcf or ONLY=bcf keeps the checks and timings of that input alone.
# As an LSF job: bq -m 8G -n 4 -t 12h -J real -- "$PWD/real_check.sh" BIN X.vcf.gz REF OUT
set -uo pipefail
BIN=$1
VCF=$2
REF=$3
OUT=$4
WHAT=${5:-both}
J=${LSB_DJOB_NUMPROC:-4}
name=$(basename "$VCF" .vcf.gz)
B=$OUT/$name.bcf
mkdir -p "$OUT"
W=$(mktemp -d -p "${TMPDIR:-/tmp}")
trap 'rm -rf "$W"' EXIT
echo "host $(hostname), $(nproc) cores, $J threads, $("$BIN/bcftools" --version | head -1)"

if [ ! -s "$B" ]; then
    s=$(date +%s.%N)
    "$BIN/bcftools" view --no-version --threads "$J" -Ob -o "$B" "$VCF" || { echo "bcftools cannot write $B" >&2; exit 1; }
    echo "$name.bcf written in $(echo "$(date +%s.%N) - $s" | bc) s: $(stat -c %s "$B") bytes"
fi

# md5 and byte count of stdin, in one pass
HASH='import sys, hashlib
h, n = hashlib.md5(), 0
for b in iter(lambda: sys.stdin.buffer.read(1 << 20), b""):
    h.update(b)
    n += len(b)
print(h.hexdigest(), n, sep="\t")'
# run LABEL COMMAND...: stdout hashed; prints "md5 bytes exit seconds", stderr kept in $W/LABEL.err
run() {
    local label=$1
    shift
    local s rc
    s=$(date +%s.%N)
    "$@" 2> "$W/$label.err" | python3 -I -c "$HASH" > "$W/$label.sum"
    rc=${PIPESTATUS[0]}
    printf '%s\t%s\t%.1f' "$(cat "$W/$label.sum")" "$rc" "$(echo "$(date +%s.%N) - $s" | bc)"
}

T=$OUT/$name.checks.tsv
# check NAME A-LABEL B-LABEL: compares two runs already made
check() {
    local a b
    read -r am an arc at <<< "$2"
    read -r bm bn brc bt <<< "$3"
    local same=no
    [ "$am" = "$bm" ] && [ "$an" = "$bn" ] && [ "$arc" = 0 ] && [ "$brc" = 0 ] && same=yes
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$name" "$1" "$same" "$an" "$bn" "$arc/$brc" "$at" "$bt" >> "$T"
    if [ $same = no ]; then
        echo "DIFF $name $1: bcftools $an bytes exit $arc, mmvt $bn bytes exit $brc" >&2
        tail -n 3 "$W"/*.err >&2
    fi
}

checks() {
    printf 'file\tcheck\tsame\tbytes_bcftools\tbytes_mmvt\texit\tsec_bcftools\tsec_mmvt\n' > "$T"
    local fmt
    local bv bq bu bn bnu
    # VCF in
    if [ "${ONLY:-}" != bcf ]; then
        fmt=$("$BIN/reader_check" format "$VCF")
        bv=$(run bview "$BIN/bcftools" view --no-version "$VCF")
        check "VCF reader_check view" "$bv" "$(run mview "$BIN/reader_check" view "$VCF" -j 1)"
        check "VCF reader_check view -j 4" "$bv" "$(run mview4 "$BIN/reader_check" view "$VCF" -j 4)"
        bq=$(run bquery "$BIN/bcftools" query -f "$fmt" "$VCF")
        check "VCF reader_check query" "$bq" "$(run mquery "$BIN/reader_check" query "$VCF" -j 4)"
        check "VCF mmvt view" "$bv" "$(run mmview "$BIN/mmvt" view --quiet --no-provenance -j "$J" "$VCF")"
        bu=$(run bviewu "$BIN/bcftools" view --no-version -Ou "$VCF")
        check "VCF mmvt view -O u" "$bu" "$(run mmviewu "$BIN/mmvt" view --quiet --no-provenance -j "$J" -O u "$VCF")"
        bn=$(run bnorm "$BIN/bcftools" norm --no-version -f "$REF" "$VCF")
        check "VCF mmvt norm" "$bn" "$(run mmnorm "$BIN/mmvt" norm --quiet --no-provenance -j "$J" -f "$REF" "$VCF")"
        bnu=$(run bnormu "$BIN/bcftools" norm --no-version -Ou -f "$REF" "$VCF")
        check "VCF mmvt norm -O u" "$bnu" "$(run mmnormu "$BIN/mmvt" norm --quiet --no-provenance -j "$J" -O u -f "$REF" "$VCF")"
        # mmvt norm copies the bytes of records it leaves alone, where htslib
        # writes them again (docs/divergences.md): on VCF htslib writes, the two
        # agree
        check "VCF mmvt norm, of bcftools view's VCF" \
            "$(run bvnorm bash -c "\"$BIN/bcftools\" view --no-version \"$VCF\" | \"$BIN/bcftools\" norm --no-version -f \"$REF\" -")" \
            "$(run mvnorm bash -c "\"$BIN/bcftools\" view --no-version \"$VCF\" | \"$BIN/mmvt\" norm --quiet --no-provenance -j $J -f \"$REF\" -")"
    fi
    # BCF in
    if [ "${ONLY:-}" != vcf ]; then
        bv=$(run bbview "$BIN/bcftools" view --no-version "$B")
        check "BCF reader_check view" "$bv" "$(run mbview "$BIN/reader_check" view "$B" -j 1)"
        check "BCF reader_check view -j 4" "$bv" "$(run mbview4 "$BIN/reader_check" view "$B" -j 4)"
        check "BCF reader_check view --bcf-text" "$bv" "$(run mbviewt "$BIN/reader_check" view "$B" -j 4 --bcf-text)"
        fmt=$("$BIN/reader_check" format "$B")
        bq=$(run bbquery "$BIN/bcftools" query -f "$fmt" "$B")
        check "BCF reader_check query" "$bq" "$(run mbquery "$BIN/reader_check" query "$B" -j 4)"
        check "BCF reader_check raw" \
            "$(run rawv bash -c "\"$BIN/bcftools\" view --no-version \"$B\" | \"$BIN/reader_check\" raw - -j 4")" \
            "$(run rawb "$BIN/reader_check" raw "$B" -j 4)"
        check "BCF mmvt view" "$bv" "$(run mbmview "$BIN/mmvt" view --quiet --no-provenance -j "$J" "$B")"
        check "BCF mmvt view -O u" "$(run bbviewu "$BIN/bcftools" view --no-version -Ou "$B")" \
            "$(run mbmviewu "$BIN/mmvt" view --quiet --no-provenance -j "$J" -O u "$B")"
        check "BCF mmvt norm" "$(run bbnorm "$BIN/bcftools" norm --no-version -f "$REF" "$B")" \
            "$(run mbnorm "$BIN/mmvt" norm --quiet --no-provenance -j "$J" -f "$REF" "$B")"
    fi
    echo "records: $("$BIN/reader_check" query "$B" -j 4 2>/dev/null | wc -l) (query lines)"
    for f in "$W"/mm*.err "$W"/b*.err; do
        [ -s "$f" ] && { echo "== $(basename "$f")"; head -n 5 "$f"; }
    done
    cat "$T"
}

bench() {
    local R=$OUT/$name.bench.tsv skip_old=""
    printf 'file\tinput\tmode\tbinary\trep\tsec\tmaxrss_kb\tchecksum\n' > "$R"
    for input in "$VCF" "$B"; do
        local kind=vcf.gz
        [ "$input" = "$B" ] && kind=bcf
        [ "${ONLY:-}" = "${kind%.gz}" ] || [ -z "${ONLY:-}" ] || continue
        for mode in count gt fields; do
            for rep in 1 2 3; do
                for bin in reader_bench.old reader_bench; do
                    [ -x "$BIN/$bin" ] || continue
                    [ "$bin" = reader_bench.old ] && [ "$skip_old" = "$kind.$mode" ] && continue
                    local to=()
                    [ "$bin" = reader_bench.old ] && [ -n "${OLD_TIMEOUT:-}" ] && to=(timeout "$OLD_TIMEOUT")
                    /usr/bin/time -f '%e %M' -o "$W/time" ${to[@]+"${to[@]}"} "$BIN/$bin" "$mode" "$input" -j 1 > "$W/out" 2> /dev/null
                    if [ $? = 124 ]; then
                        # the older build took longer than OLD_TIMEOUT: once is enough
                        printf '%s\t%s\t%s\t%s\t%s\t>%s\tNA\ttimeout\n' "$name" "$kind" "$mode" "$bin" "$rep" "$OLD_TIMEOUT" >> "$R"
                        skip_old=$kind.$mode
                        continue
                    fi
                    read -r sec rss < <(tail -n 1 "$W/time")
                    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$name" "$kind" "$mode" "$bin" "$rep" "$sec" "$rss" "$(cut -f3 "$W/out")" >> "$R"
                done
            done
        done
    done
    # view and norm, to BCF (-Ou) and VCF, against bcftools, on 4 threads
    for input in "$VCF" "$B"; do
        local kind=vcf.gz
        [ "$input" = "$B" ] && kind=bcf
        [ "${ONLY:-}" = "${kind%.gz}" ] || [ -z "${ONLY:-}" ] || continue
        for job in "view -Ou" "view" "norm -f $REF"; do
            for rep in 1 2 3; do
                for tool in bcftools mmvt; do
                    local cmd
                    if [ $tool = bcftools ]; then
                        cmd=("$BIN/bcftools" ${job%% *} --no-version --threads "$J")
                    else
                        cmd=("$BIN/mmvt" ${job%% *} --quiet --no-provenance -j "$J")
                    fi
                    read -ra rest <<< "${job#* }"
                    [ "$job" = view ] && rest=()
                    [ "${rest[0]:-}" = -Ou ] && [ $tool = mmvt ] && rest=(-O u)
                    /usr/bin/time -f '%e %M' -o "$W/time" "${cmd[@]}" ${rest[@]+"${rest[@]}"} "$input" > /dev/null 2> "$W/err"
                    read -r sec rss < <(tail -n 1 "$W/time")
                    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t-\n' "$name" "$kind" "${job/$REF/REF}" "$tool" "$rep" "$sec" "$rss" >> "$R"
                done
            done
        done
    done
    cat "$R"
}

# the two query checks alone (INFO and FORMAT values by name), to NAME.query.tsv
queries() {
    T=$OUT/$name.query.tsv
    printf 'file\tcheck\tsame\tbytes_bcftools\tbytes_mmvt\texit\tsec_bcftools\tsec_mmvt\n' > "$T"
    local fmt
    fmt=$("$BIN/reader_check" format "$VCF")
    check "VCF reader_check query" "$(run bquery "$BIN/bcftools" query -f "$fmt" "$VCF")" \
        "$(run mquery "$BIN/reader_check" query "$VCF" -j 4)"
    fmt=$("$BIN/reader_check" format "$B")
    check "BCF reader_check query" "$(run bbquery "$BIN/bcftools" query -f "$fmt" "$B")" \
        "$(run mbquery "$BIN/reader_check" query "$B" -j 4)"
    cat "$T"
}

case $WHAT in
    checks) checks ;;
    bench) bench ;;
    query) queries ;;
    *) checks; bench ;;
esac
