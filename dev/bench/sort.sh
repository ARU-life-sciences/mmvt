#!/usr/bin/env bash
# mmvt sort against bcftools sort 1.25 on N random records across a real
# genome (examples/bench_vcf.rs) in random order, in one job on one node: 3
# runs of each, medians of wall time, CPU time and peak RSS; every output
# compared with bcftools' after decompression. In memory (-m 4G) and
# spilling to temporary files (-m 100M: some 10 blocks; -m 20M: some 50,
# so partial merges too), temporary files in WORKDIR/tmp for both.
#
# usage: dev/bench/sort.sh GENOME.fa[.gz] WORKDIR [RECORDS]
#   BCFTOOLS: bcftools 1.25 [bcftools on PATH]; bgzip beside it
#   MMVT, BENCH: the binaries [target/release/mmvt, target/release/examples/bench_vcf]
# Writes WORKDIR/sort.times.tsv (every run) and WORKDIR/sort.summary.tsv
# (medians); outputs are deleted once compared.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/../.." && pwd)
MMVT=${MMVT:-$repo/target/release/mmvt}
BENCH=${BENCH:-$repo/target/release/examples/bench_vcf}
BCFTOOLS=${BCFTOOLS:-bcftools}
BGZIP=$(dirname "$(command -v "$BCFTOOLS")")/bgzip
genome=$(realpath "$1")
work=$2
records=${3:-10000000}
mkdir -p "$work/tmp"
cd "$work"
echo "host $(hostname), $(nproc) cores, $("$BCFTOOLS" --version | head -1), $("$MMVT" --version)"
if [ ! -s ref.fa.fai ]; then
    gzip -dcf "$genome" >ref.fa
    mmft faidx --quiet ref.fa
fi
echo "reference: $(wc -l <ref.fa.fai) sequences, $(awk '{s += $2} END {print s}' ref.fa.fai) bp"

if [ ! -s shuf.bcf ]; then
    "$BENCH" ref.fa in.vcf.gz --records "$records" --threads 8
    # the records in random order (seeded), the header first
    gzip -dc in.vcf.gz | grep '^#' >shuf.vcf
    gzip -dc in.vcf.gz | grep -v '^#' | shuf --random-source=<(yes 7) >>shuf.vcf
    rm in.vcf.gz
    "$BGZIP" -@ 8 -c shuf.vcf >shuf.vcf.gz
    "$BCFTOOLS" view --no-version -Ob shuf.vcf.gz -o shuf.bcf
    rm shuf.vcf
fi
echo "input: $(stat -c %s shuf.vcf.gz) bytes BGZF VCF, $(stat -c %s shuf.bcf) bytes BCF"

: >sort.times.tsv
run() { # LABEL COMMAND...
    local label=$1
    shift
    for rep in 1 2 3; do
        /usr/bin/time -f "$label\t$rep\t%e\t%M\t%U\t%S" -a -o sort.times.tsv "$@" 2>/dev/null
    done
}
B="$BCFTOOLS sort -T $work/tmp/bt."
M="$MMVT sort --quiet --no-provenance -T $work/tmp"
sum() { gzip -dcf "$1" | md5sum | cut -c1-32; }
compare() { # WANT FILE...: decompressed outputs against bcftools'
    local want got f
    want=$(sum "$1")
    for f in "${@:2}"; do
        got=$(sum "$f")
        [ "$got" = "$want" ] && echo "  $f same as bcftools ($1)" || echo "  $f DIFFERS from bcftools ($1)"
        rm -f "$f"
    done
    rm -f "$1"
}

for mem in 4G 100M 20M; do
    run "bcftools -m $mem, BGZF VCF in and out" $B -m $mem shuf.vcf.gz -Oz -o b.$mem.vcf.gz
    run "bcftools --threads 8 -m $mem, BGZF VCF in and out" $B --threads 8 -m $mem shuf.vcf.gz -Oz -o b8.$mem.vcf.gz
    run "mmvt -j 1 -m $mem, BGZF VCF in and out" $M -j 1 -m $mem shuf.vcf.gz -Oz -o m1.$mem.vcf.gz
    run "mmvt -j 8 -m $mem, BGZF VCF in and out" $M -j 8 -m $mem shuf.vcf.gz -Oz -o m8.$mem.vcf.gz
    echo "-m $mem, VCF:"
    compare b.$mem.vcf.gz b8.$mem.vcf.gz m1.$mem.vcf.gz m8.$mem.vcf.gz
done
for mem in 4G 100M; do
    run "bcftools -m $mem, BCF in and out" $B -m $mem shuf.bcf -Ob -o b.$mem.bcf
    run "mmvt -j 1 -m $mem, BCF in and out" $M -j 1 -m $mem shuf.bcf -Ob -o m1.$mem.bcf
    run "mmvt -j 8 -m $mem, BCF in and out" $M -j 8 -m $mem shuf.bcf -Ob -o m8.$mem.bcf
    echo "-m $mem, BCF:"
    compare b.$mem.bcf m1.$mem.bcf m8.$mem.bcf
done
[ -z "$(ls -A tmp)" ] && echo "no temporary files left" || echo "TEMPORARY FILES LEFT: $(ls tmp | head)"

python3 - <<'PY' >sort.summary.tsv
import collections, statistics
runs = collections.OrderedDict()
for line in open("sort.times.tsv"):
    label, rep, wall, rss, user, sys_ = line.rstrip("\n").split("\t")
    runs.setdefault(label, []).append((float(wall), int(rss), float(user) + float(sys_)))
print("run\twall_s_median\tcpu_s_median\tpeak_rss_mb_median")
for label, v in runs.items():
    print(f"{label}\t{statistics.median(x[0] for x in v):.2f}\t{statistics.median(x[2] for x in v):.2f}\t{statistics.median(x[1] for x in v) / 1024:.0f}")
PY
column -t -s$'\t' sort.summary.tsv
