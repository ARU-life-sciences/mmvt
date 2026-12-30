#!/usr/bin/env bash
# The cost of --write-index: `view` from BGZF VCF to BGZF VCF (-Oz) and to BCF (-Ob), without an
# index, with a CSI (-W) and, for VCF, with a tabix index (--write-index=tbi), for bcftools 1.25
# and mmvt -j 1 and -j 8, on random records (examples/bench_vcf.rs), in one job on one node: 3
# runs each, medians of wall time, CPU time and peak anonymous memory. Every mmvt output and index
# is compared with bcftools' byte for byte (give a bcftools built with libdeflate 1.27, as mmvt's,
# for the compressed bytes to match).
#
# usage: dev/bench/index.sh GENOME.fa[.gz] WORKDIR [RECORDS] [SAMPLES]
#   BCFTOOLS: bcftools 1.25 [bcftools on PATH]
#   MMVT, BENCH: the binaries [target/release/mmvt, target/release/examples/bench_vcf]
# Writes WORKDIR/index.times.tsv (every run) and index.summary.tsv (medians).
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/../.." && pwd)
MMVT=${MMVT:-$repo/target/release/mmvt}
BENCH=${BENCH:-$repo/target/release/examples/bench_vcf}
BCFTOOLS=${BCFTOOLS:-bcftools}
genome=$(realpath "$1")
work=$2
records=${3:-10000000}
samples=${4:-2}
mkdir -p "$work"
cd "$work"
echo "host $(hostname), $(nproc) cores, $("$BCFTOOLS" --version | head -1), $("$MMVT" --version)"
if [ ! -s ref.fa.fai ]; then
    gzip -dcf "$genome" >ref.fa
    mmft faidx --quiet ref.fa
fi
"$BENCH" ref.fa in.vcf.gz --records "$records" --samples "$samples" --threads 8
echo "input: $records records asked, $(gzip -dc in.vcf.gz | grep -vc '^#') written, $samples samples;" \
    "$(du -b in.vcf.gz | cut -f1) bytes BGZF VCF"

: >index.times.tsv
# LABEL OUT COMMAND...: 3 runs, wall/CPU from /usr/bin/time, peak anonymous RSS
run() {
    local label=$1 out=$2
    shift 2
    for rep in 1 2 3; do
        rm -f "$out" "$out".csi "$out".tbi
        local t0 a=0 pid
        t0=$(date +%s.%N)
        /usr/bin/time -f "%U %S" -o cpu.txt "$@" >/dev/null 2>&1 &
        pid=$!
        while kill -0 $pid 2>/dev/null; do
            for p in $(pgrep -P $pid); do
                ra=$(awk '/^RssAnon/{print $2}' /proc/$p/status 2>/dev/null || echo 0)
                [ "${ra:-0}" -gt $a ] && a=$ra
            done
            sleep 0.05
        done
        wait $pid
        local wall cpu
        wall=$(awk -v a="$t0" -v b="$(date +%s.%N)" 'BEGIN {print b - a}')
        cpu=$(awk '{print $1 + $2}' cpu.txt)
        printf '%s\t%s\t%.2f\t%.2f\t%d\n' "$label" $rep "$wall" "$cpu" $((a / 1024)) >>index.times.tsv
    done
}
same() {
    local r="same bytes as bcftools'"
    cmp -s "$1" "$2" || r="DIFFERS from bcftools'"
    if [ -n "${3:-}" ]; then cmp -s "$1.$3" "$2.$3" && r="$r; index the same" || r="$r; index DIFFERS"; fi
    echo "  $2: $r"
}

B="$BCFTOOLS view --no-version"
M="$MMVT view --quiet --no-provenance"
echo "outputs:"
for o in z b; do
    ext=vcf.gz; [ $o = b ] && ext=bcf
    ty="BGZF VCF"; [ $o = b ] && ty=BCF
    w="no index:"
    for W in "" -W --write-index=tbi; do
        ix=; [ "$W" = -W ] && ix=csi && w="CSI:"
        [ "$W" = --write-index=tbi ] && { [ $o = b ] && continue; ix=tbi; w="tabix:"; }
        # shellcheck disable=SC2086
        {
            run "bcftools -O$o $w $ty" b.$ext $B -O$o $W in.vcf.gz -o b.$ext
            run "mmvt -j 1 -O$o $w $ty" m1.$ext $M -j 1 -O$o $W in.vcf.gz -o m1.$ext
            run "mmvt -j 8 -O$o $w $ty" m8.$ext $M -j 8 -O$o $W in.vcf.gz -o m8.$ext
        }
        same b.$ext m1.$ext $ix
        same b.$ext m8.$ext $ix
        rm -f b.$ext* m1.$ext* m8.$ext*
    done
done
rm -f cpu.txt

python3 - <<'PY' >index.summary.tsv
import collections, statistics
runs = collections.OrderedDict()
for line in open("index.times.tsv"):
    label, rep, wall, cpu, anon = line.rstrip("\n").split("\t")
    runs.setdefault(label, []).append((float(wall), float(cpu), int(anon)))
print("run\twall_s_median\tcpu_s_median\tpeak_anon_mb_median")
for label, v in runs.items():
    print(f"{label}\t{statistics.median(x[0] for x in v):.2f}\t{statistics.median(x[1] for x in v):.2f}\t{statistics.median(x[2] for x in v):.0f}")
PY
column -t -s$'\t' index.summary.tsv
