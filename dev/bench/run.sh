#!/usr/bin/env bash
# mmvt norm against bcftools 1.25 norm on a real genome and N random records
# (examples/bench_vcf.rs), in one job on one node: 3 runs of each, medians
# of wall time and peak memory; the outputs compared byte for byte.
#
# usage: dev/bench/run.sh GENOME.fa[.gz] WORKDIR [RECORDS]
#   BCFTOOLS: bcftools 1.25 [bcftools on PATH]
#   MMVT, BENCH: the binaries [target/release/mmvt, target/release/examples/bench_vcf]
# Writes WORKDIR/times.tsv (every run) and WORKDIR/summary.tsv (medians).
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/../.." && pwd)
MMVT=${MMVT:-$repo/target/release/mmvt}
BENCH=${BENCH:-$repo/target/release/examples/bench_vcf}
genome=$1
work=$2
records=${3:-10000000}
BCFTOOLS=${BCFTOOLS:-bcftools}
mkdir -p "$work"
cd "$work"
echo "host $(hostname), $(nproc) cores, $("$BCFTOOLS" --version | head -1), $("$MMVT" --version)"

if [ ! -s ref.fa.fai ]; then
    gzip -dcf "$genome" >ref.fa
    mmft faidx --quiet ref.fa
fi
echo "reference: $(wc -l <ref.fa.fai) sequences, $(awk '{s += $2} END {print s}' ref.fa.fai) bp"

# the input, written by mmvt's Writer (timed: records/s on stderr)
"$BENCH" ref.fa in.vcf.gz --records "$records" --threads 8
"$BENCH" ref.fa writer.norm.vcf.gz --records "$records" --threads 8 --normalise
gzip -dc in.vcf.gz >in.vcf
echo "input: $(grep -vc '^#' in.vcf) records, $(du -h in.vcf | cut -f1) plain, $(du -h in.vcf.gz | cut -f1) BGZF"

: >times.tsv
run() { # LABEL COMMAND...
    local label=$1
    shift
    for rep in 1 2 3; do
        /usr/bin/time -f "$label\t$rep\t%e\t%M\t%U\t%S" -a -o times.tsv "$@" 2>/dev/null
    done
}
B="$BCFTOOLS norm -f ref.fa --no-version"
M="$MMVT norm -q -f ref.fa --no-provenance"
run "bcftools, BGZF in, plain out" $B in.vcf.gz -Ov -o b.vcf
run "bcftools --threads 8, BGZF in and out" $B --threads 8 in.vcf.gz -Oz -o b8.vcf.gz
run "bcftools, plain in and out" $B in.vcf -Ov -o b.plain.vcf
run "mmvt -j 1, BGZF in, plain out" $M -j 1 in.vcf.gz -O v -o m1.vcf
run "mmvt -j 4, BGZF in and out" $M -j 4 in.vcf.gz -o m4.vcf.gz
run "mmvt -j 8, BGZF in and out" $M -j 8 in.vcf.gz -o m8.vcf.gz
run "mmvt -j 16, BGZF in and out" $M -j 16 in.vcf.gz -o m16.vcf.gz
run "mmvt -j 8, plain in and out" $M -j 8 in.vcf -O v -o m8.plain.vcf

echo "byte for byte (decompressed):"
sum() { gzip -dcf "$1" | md5sum | cut -c1-32; }
want=$(sum b.vcf)
for f in b8.vcf.gz b.plain.vcf m1.vcf m4.vcf.gz m8.vcf.gz m16.vcf.gz m8.plain.vcf writer.norm.vcf.gz; do
    got=$(sum "$f")
    [ "$got" = "$want" ] && echo "  $f same as bcftools" || echo "  $f DIFFERS from bcftools"
done

python3 - <<'PY' >summary.tsv
import collections, statistics
runs = collections.OrderedDict()
for line in open("times.tsv"):
    label, rep, wall, rss, user, sys_ = line.rstrip("\n").split("\t")
    runs.setdefault(label, []).append((float(wall), int(rss), float(user) + float(sys_)))
print("run\twall_s_median\tcpu_s_median\tpeak_rss_mb_median")
for label, v in runs.items():
    print(f"{label}\t{statistics.median(x[0] for x in v):.2f}\t{statistics.median(x[2] for x in v):.2f}\t{statistics.median(x[1] for x in v) / 1024:.0f}")
PY
column -t -s$'\t' summary.tsv
