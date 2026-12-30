#!/usr/bin/env bash
# mmvt norm -m and -d against bcftools 1.25 on a real genome and N random
# records (examples/bench_vcf.rs), in one job on one node: 3 runs of each,
# medians of wall time and peak memory; the outputs compared byte for byte.
#   - split and realign: norm -m -any -f ref.fa, on the bench input;
#   - join: norm -m +any, on that input split by bcftools (norm -m -any), so
#     that every split record is joined again;
#   - drop duplicates: norm -d exact, on the input with its split records
#     added after the originals at each position (a biallelic record and
#     its copy are duplicates).
#
# usage: dev/bench/norm_ops.sh GENOME.fa[.gz] WORKDIR [RECORDS]
#   BCFTOOLS: bcftools 1.25 [bcftools on PATH]
#   MMVT, BENCH: the binaries [target/release/mmvt, target/release/examples/bench_vcf]
#   THREADS: mmvt's threads for the multi-threaded runs [8]
# Writes WORKDIR/ops.times.tsv (every run) and WORKDIR/ops.summary.tsv (medians).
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
# split by bcftools (to join again); and the input with its split records
# after the originals at each position, for -d: both are in order, so a
# stable merge on (sequence rank, POS) does it
[ -s split.vcf.gz ] || "$BCFTOOLS" norm --no-version -m -any in.vcf.gz -Oz -o split.vcf.gz 2>/dev/null
ranked() { gzip -dc "$1" | grep -v '^#' | awk -F'\t' -v OFS='\t' '!($1 in r) { r[$1] = ++n } { print r[$1], $0 }'; }
if [ ! -s dups.vcf.gz ]; then
    {
        gzip -dc in.vcf.gz | grep '^#'
        sort -m -s -t$'\t' -k1,1n -k3,3n <(ranked in.vcf.gz) <(ranked split.vcf.gz) | cut -f2-
    } | "$BCFTOOLS" view --no-version -Oz -o dups.vcf.gz
fi
for f in in split dups; do
    echo "$f: $(gzip -dc $f.vcf.gz | grep -vc '^#') records, $(du -h $f.vcf.gz | cut -f1) BGZF"
done

: >ops.times.tsv
run() { # LABEL COMMAND...
    local label=$1
    shift
    for rep in 1 2 3; do
        /usr/bin/time -f "$label\t$rep\t%e\t%M\t%U\t%S" -a -o ops.times.tsv "$@" 2>/dev/null
    done
}
B="$BCFTOOLS norm --no-version"
M="$MMVT norm --quiet --no-provenance"
run "bcftools -m -any -f" $B -m -any -f ref.fa in.vcf.gz -Ov -o b.split.vcf
run "mmvt -j 1 -m -any -f" $M -j 1 -m -any -f ref.fa in.vcf.gz -O v -o m1.split.vcf
run "mmvt -j $THREADS -m -any -f" $M -j "$THREADS" -m -any -f ref.fa in.vcf.gz -O v -o mn.split.vcf
run "bcftools -m +any" $B -m +any split.vcf.gz -Ov -o b.join.vcf
run "mmvt -j 1 -m +any" $M -j 1 -m +any split.vcf.gz -O v -o m1.join.vcf
run "mmvt -j $THREADS -m +any" $M -j "$THREADS" -m +any split.vcf.gz -O v -o mn.join.vcf
run "bcftools -d exact" $B -d exact dups.vcf.gz -Ov -o b.dup.vcf
run "mmvt -j 1 -d exact" $M -j 1 -d exact dups.vcf.gz -O v -o m1.dup.vcf
run "mmvt -j $THREADS -d exact" $M -j "$THREADS" -d exact dups.vcf.gz -O v -o mn.dup.vcf

echo "byte for byte:"
for op in split join dup; do
    want=$(md5sum <b.$op.vcf | cut -c1-32)
    for f in m1.$op.vcf mn.$op.vcf; do
        got=$(md5sum <$f | cut -c1-32)
        [ "$got" = "$want" ] && echo "  $f same as bcftools ($(grep -vc '^#' $f) records)" || echo "  $f DIFFERS from bcftools"
    done
done

python3 - <<'PY' >ops.summary.tsv
import collections, statistics
runs = collections.OrderedDict()
for line in open("ops.times.tsv"):
    label, rep, wall, rss, user, sys_ = line.rstrip("\n").split("\t")
    runs.setdefault(label, []).append((float(wall), int(rss), float(user) + float(sys_)))
print("run\twall_s_median\tcpu_s_median\tpeak_rss_mb_median")
for label, v in runs.items():
    print(f"{label}\t{statistics.median(x[0] for x in v):.2f}\t{statistics.median(x[2] for x in v):.2f}\t{statistics.median(x[1] for x in v) / 1024:.0f}")
PY
column -t -s$'\t' ops.summary.tsv
