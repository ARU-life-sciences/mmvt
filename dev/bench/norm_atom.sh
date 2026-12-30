#!/usr/bin/env bash
# mmvt norm -a against bcftools 1.25 on a real genome and N random records
# (examples/bench_vcf.rs), in one job on one node: 3 runs of each, medians
# of wall time and peak memory; the outputs compared byte for byte.
#   - atomize: norm -a, on the bench input;
#   - realign and atomize: norm -a -f ref.fa.
#
# usage: dev/bench/norm_atom.sh GENOME.fa[.gz] WORKDIR [RECORDS]
#   BCFTOOLS: bcftools 1.25 [bcftools on PATH]
#   MMVT, BENCH: the binaries [target/release/mmvt, target/release/examples/bench_vcf]
#   THREADS: mmvt's threads for the multi-threaded runs [8]
# Writes WORKDIR/atom.times.tsv (every run) and WORKDIR/atom.summary.tsv (medians).
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/../.." && pwd)
MMVT=${MMVT:-$repo/target/release/mmvt}
BENCH=${BENCH:-$repo/target/release/examples/bench_vcf}
THREADS=${THREADS:-8}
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
[ -s in.vcf.gz ] || "$BENCH" ref.fa in.vcf.gz --records "$records" --threads 8
echo "in: $(gzip -dc in.vcf.gz | grep -vc '^#') records, $(du -h in.vcf.gz | cut -f1) BGZF"

: >atom.times.tsv
run() { # LABEL COMMAND...
    local label=$1
    shift
    for rep in 1 2 3; do
        /usr/bin/time -f "$label\t$rep\t%e\t%M\t%U\t%S" -a -o atom.times.tsv "$@" 2>/dev/null
    done
}
B="$BCFTOOLS norm --no-version"
M="$MMVT norm --quiet --no-provenance"
run "bcftools -a" $B -a in.vcf.gz -Ov -o b.a.vcf
run "mmvt -j 1 -a" $M -j 1 -a in.vcf.gz -O v -o m1.a.vcf
run "mmvt -j $THREADS -a" $M -j "$THREADS" -a in.vcf.gz -O v -o mn.a.vcf
run "bcftools -a -f" $B -a -f ref.fa in.vcf.gz -Ov -o b.af.vcf
run "mmvt -j 1 -a -f" $M -j 1 -a -f ref.fa in.vcf.gz -O v -o m1.af.vcf
run "mmvt -j $THREADS -a -f" $M -j "$THREADS" -a -f ref.fa in.vcf.gz -O v -o mn.af.vcf

echo "byte for byte:"
for op in a af; do
    want=$(md5sum <b.$op.vcf | cut -c1-32)
    for f in m1.$op.vcf mn.$op.vcf; do
        got=$(md5sum <$f | cut -c1-32)
        [ "$got" = "$want" ] && echo "  $f same as bcftools ($(grep -vc '^#' $f) records)" || echo "  $f DIFFERS from bcftools"
    done
done

python3 - <<'PY' >atom.summary.tsv
import collections, statistics
runs = collections.OrderedDict()
for line in open("atom.times.tsv"):
    label, rep, wall, rss, user, sys_ = line.rstrip("\n").split("\t")
    runs.setdefault(label, []).append((float(wall), int(rss), float(user) + float(sys_)))
print("run\twall_s_median\tcpu_s_median\tpeak_rss_mb_median")
for label, v in runs.items():
    print(f"{label}\t{statistics.median(x[0] for x in v):.2f}\t{statistics.median(x[2] for x in v):.2f}\t{statistics.median(x[1] for x in v) / 1024:.0f}")
PY
column -t -s$'\t' atom.summary.tsv
