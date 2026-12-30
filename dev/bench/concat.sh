#!/usr/bin/env bash
# mmvt concat against bcftools concat 1.25 on N random records across a real
# genome (examples/bench_vcf.rs) cut into 8 parts in order, each with the
# whole header (as per-region calls are), in one job on one node: 3 runs of
# each, medians of wall time, CPU time and peak RSS; every output compared
# with bcftools' after decompression. BGZF VCF parts to BGZF VCF (record
# lines copied), BCF parts to BCF, BCF parts to BGZF VCF (records formatted),
# and -n (BGZF blocks copied) on both.
#
# usage: dev/bench/concat.sh GENOME.fa[.gz] WORKDIR [RECORDS]
#   BCFTOOLS: bcftools 1.25 [bcftools on PATH]; bgzip beside it
#   MMVT, BENCH: the binaries [target/release/mmvt, target/release/examples/bench_vcf]
# Writes WORKDIR/concat.times.tsv (every run) and WORKDIR/concat.summary.tsv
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
mkdir -p "$work"
cd "$work"
echo "host $(hostname), $(nproc) cores, $("$BCFTOOLS" --version | head -1), $("$MMVT" --version)"
if [ ! -s ref.fa.fai ]; then
    gzip -dcf "$genome" >ref.fa
    mmft faidx --quiet ref.fa
fi
echo "reference: $(wc -l <ref.fa.fai) sequences, $(awk '{s += $2} END {print s}' ref.fa.fai) bp"

if [ ! -s p8.bcf ]; then
    "$BENCH" ref.fa in.vcf.gz --records "$records" --threads 8
    gzip -dc in.vcf.gz | grep '^#' >head.txt
    gzip -dc in.vcf.gz | grep -v '^#' >rec.txt
    rm in.vcf.gz
    split -n l/8 -d -a 1 rec.txt rec.
    rm rec.txt
    for i in 0 1 2 3 4 5 6 7; do
        cat head.txt rec.$i | "$BGZIP" -@ 8 -c >p$((i + 1)).vcf.gz
        rm rec.$i
        "$BCFTOOLS" view --no-version -Ob p$((i + 1)).vcf.gz -o p$((i + 1)).bcf
    done
    rm head.txt
fi
V=(p1.vcf.gz p2.vcf.gz p3.vcf.gz p4.vcf.gz p5.vcf.gz p6.vcf.gz p7.vcf.gz p8.vcf.gz)
C=(p1.bcf p2.bcf p3.bcf p4.bcf p5.bcf p6.bcf p7.bcf p8.bcf)
echo "input: 8 parts, $(cat "${V[@]}" | wc -c) bytes BGZF VCF, $(cat "${C[@]}" | wc -c) bytes BCF"

: >concat.times.tsv
run() { # LABEL COMMAND...
    local label=$1
    shift
    for rep in 1 2 3; do
        /usr/bin/time -f "$label\t$rep\t%e\t%M\t%U\t%S" -a -o concat.times.tsv "$@" 2>/dev/null
    done
}
B="$BCFTOOLS concat --no-version"
M="$MMVT concat --quiet --no-provenance"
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

run "bcftools, BGZF VCF in and out" $B "${V[@]}" -Oz -o b.vcf.gz
run "bcftools --threads 8, BGZF VCF in and out" $B --threads 8 "${V[@]}" -Oz -o b8.vcf.gz
run "mmvt -j 1, BGZF VCF in and out" $M -j 1 "${V[@]}" -Oz -o m1.vcf.gz
run "mmvt -j 8, BGZF VCF in and out" $M -j 8 "${V[@]}" -Oz -o m8.vcf.gz
echo "BGZF VCF:"
compare b.vcf.gz b8.vcf.gz m1.vcf.gz m8.vcf.gz
run "bcftools, BCF in and out" $B "${C[@]}" -Ob -o b.bcf
run "bcftools --threads 8, BCF in and out" $B --threads 8 "${C[@]}" -Ob -o b8.bcf
run "mmvt -j 1, BCF in and out" $M -j 1 "${C[@]}" -Ob -o m1.bcf
run "mmvt -j 8, BCF in and out" $M -j 8 "${C[@]}" -Ob -o m8.bcf
echo "BCF:"
compare b.bcf b8.bcf m1.bcf m8.bcf
run "bcftools, BCF in, BGZF VCF out" $B "${C[@]}" -Oz -o b.vcf.gz
run "bcftools --threads 8, BCF in, BGZF VCF out" $B --threads 8 "${C[@]}" -Oz -o b8.vcf.gz
run "mmvt -j 1, BCF in, BGZF VCF out" $M -j 1 "${C[@]}" -Oz -o m1.vcf.gz
run "mmvt -j 8, BCF in, BGZF VCF out" $M -j 8 "${C[@]}" -Oz -o m8.vcf.gz
echo "BCF to BGZF VCF:"
compare b.vcf.gz b8.vcf.gz m1.vcf.gz m8.vcf.gz
run "bcftools -n, BGZF VCF" $B -n "${V[@]}" -o b.vcf.gz
run "mmvt -n, BGZF VCF" $M -n "${V[@]}" -o m.vcf.gz
echo "-n, BGZF VCF:"
compare b.vcf.gz m.vcf.gz
run "bcftools -n, BCF" $B -n "${C[@]}" -o b.bcf
run "mmvt -n, BCF" $M -n "${C[@]}" -o m.bcf
echo "-n, BCF:"
compare b.bcf m.bcf

python3 - <<'PY' >concat.summary.tsv
import collections, statistics
runs = collections.OrderedDict()
for line in open("concat.times.tsv"):
    label, rep, wall, rss, user, sys_ = line.rstrip("\n").split("\t")
    runs.setdefault(label, []).append((float(wall), int(rss), float(user) + float(sys_)))
print("run\twall_s_median\tcpu_s_median\tpeak_rss_mb_median")
for label, v in runs.items():
    print(f"{label}\t{statistics.median(x[0] for x in v):.2f}\t{statistics.median(x[2] for x in v):.2f}\t{statistics.median(x[1] for x in v) / 1024:.0f}")
PY
column -t -s$'\t' concat.summary.tsv
