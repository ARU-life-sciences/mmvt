#!/usr/bin/env bash
# mmvt view's subsetting and filtering against bcftools 1.25 view, on N
# random records with 100 samples (examples/bench_vcf.rs), in one job on
# one node: 3 runs each, medians of wall time, CPU time and peak anonymous
# memory. Three filters (-s 10 of the 100 samples; -v snps -m2 -M2; -c 1),
# each from BGZF VCF to plain VCF and from BCF to uncompressed BCF (-Ou),
# by bcftools and mmvt -j 1 and -j 8; every mmvt output is compared with
# bcftools' (bytes for VCF and -Ou BCF).
#
# usage: dev/bench/view.sh GENOME.fa[.gz] WORKDIR [RECORDS] [SAMPLES]
#   BCFTOOLS: bcftools 1.25 [bcftools on PATH]
#   MMVT, BENCH: the binaries [target/release/mmvt, target/release/examples/bench_vcf]
# Writes WORKDIR/view.times.tsv (every run) and view.summary.tsv (medians).
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/../.." && pwd)
MMVT=${MMVT:-$repo/target/release/mmvt}
BENCH=${BENCH:-$repo/target/release/examples/bench_vcf}
BCFTOOLS=${BCFTOOLS:-bcftools}
genome=$(realpath "$1")
work=$2
records=${3:-1000000}
samples=${4:-100}
mkdir -p "$work"
cd "$work"
echo "host $(hostname), $(nproc) cores, $("$BCFTOOLS" --version | head -1), $("$MMVT" --version)"
if [ ! -s ref.fa.fai ]; then
    gzip -dcf "$genome" >ref.fa
    mmft faidx --quiet ref.fa
fi
"$BENCH" ref.fa in.vcf.gz --records "$records" --samples "$samples" --threads 8
"$BCFTOOLS" view --no-version --threads 8 -Ob in.vcf.gz -o in.bcf
echo "input: $records records asked, $(gzip -dc in.vcf.gz | grep -vc '^#') written, $samples samples;" \
    "$(du -b in.vcf.gz | cut -f1) bytes BGZF VCF, $(du -b in.bcf | cut -f1) bytes BCF"

: >view.times.tsv
# LABEL OUT COMMAND...: 3 runs, wall/CPU from /usr/bin/time, peak anonymous RSS
run() {
    local label=$1 out=$2
    shift 2
    for rep in 1 2 3; do
        rm -f "$out"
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
        printf '%s\t%s\t%.2f\t%.2f\t%d\n' "$label" $rep "$wall" "$cpu" $((a / 1024)) >>view.times.tsv
    done
}
same() {
    if cmp -s "$1" "$2"; then echo "  $2: same bytes as bcftools'"; else echo "  $2: DIFFERS from bcftools'"; fi
}

list=$(seq 1 10 | sed 's/^/s/' | paste -sd,)
B="$BCFTOOLS view --no-version"
M="$MMVT view --quiet --no-provenance"
echo "outputs:"
for f in "-s $list" "-v snps -m2 -M2" "-c 1"; do
    name=${f%% *}
    [ "$f" = "-s $list" ] && name="-s (10 of $samples)"
    # shellcheck disable=SC2086
    {
        run "bcftools $name, BGZF VCF in, VCF out" b.vcf $B $f in.vcf.gz -Ov -o b.vcf
        run "mmvt -j 1 $name, BGZF VCF in, VCF out" m1.vcf $M -j 1 $f in.vcf.gz -Ov -o m1.vcf
        run "mmvt -j 8 $name, BGZF VCF in, VCF out" m8.vcf $M -j 8 $f in.vcf.gz -Ov -o m8.vcf
        same b.vcf m1.vcf
        same b.vcf m8.vcf
        echo "  $name: $(grep -vc '^#' b.vcf) records written"
        rm -f b.vcf m1.vcf m8.vcf
        run "bcftools $name, BCF in, -Ou out" b.bcf $B $f in.bcf -Ou -o b.bcf
        run "mmvt -j 1 $name, BCF in, -Ou out" m1.bcf $M -j 1 $f in.bcf -Ou -o m1.bcf
        run "mmvt -j 8 $name, BCF in, -Ou out" m8.bcf $M -j 8 $f in.bcf -Ou -o m8.bcf
        same b.bcf m1.bcf
        same b.bcf m8.bcf
        rm -f b.bcf m1.bcf m8.bcf
    }
done
rm -f cpu.txt

python3 - <<'PY' >view.summary.tsv
import collections, statistics
runs = collections.OrderedDict()
for line in open("view.times.tsv"):
    label, rep, wall, cpu, anon = line.rstrip("\n").split("\t")
    runs.setdefault(label, []).append((float(wall), float(cpu), int(anon)))
print("run\twall_s_median\tcpu_s_median\tpeak_anon_mb_median")
for label, v in runs.items():
    print(f"{label}\t{statistics.median(x[0] for x in v):.2f}\t{statistics.median(x[1] for x in v):.2f}\t{statistics.median(x[2] for x in v):.0f}")
PY
column -t -s$'\t' view.summary.tsv
