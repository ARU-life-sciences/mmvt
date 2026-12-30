#!/usr/bin/env bash
# mmvt against bcftools 1.25 where the synced reader reads: `query -r` (1,000 random regions of 1
# to 50 kb as one list) on one file, `query` on two overlapping files, and `concat -a` (and -a -D)
# of them, in one job on one node: 3 runs of each, medians of wall time, CPU time and peak RSS;
# every output compared with bcftools' (after decompression).
#
# usage: dev/bench/synced.sh GENOME.fa[.gz] WORKDIR [RECORDS]
#   BCFTOOLS: bcftools 1.25 (bgzip, tabix beside it) [bcftools on PATH]
#   MMVT, BENCH: the binaries [target/release/mmvt, target/release/examples/bench_vcf]
# The two files are examples/bench_vcf with seeds 1 and 2, RECORDS each [5,000,000], as BGZF VCF
# (tabix) and BCF (CSI). Writes WORKDIR/synced.times.tsv (every run) and synced.summary.tsv.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/../.." && pwd)
MMVT=${MMVT:-$repo/target/release/mmvt}
BENCH=${BENCH:-$repo/target/release/examples/bench_vcf}
BCFTOOLS=${BCFTOOLS:-bcftools}
BD=$(dirname "$(command -v "$BCFTOOLS")")
genome=$(realpath "$1")
work=$2
records=${3:-5000000}
mkdir -p "$work"
cd "$work"
echo "host $(hostname), $(nproc) cores, $("$BCFTOOLS" --version | head -1), $("$MMVT" --version)"
[ -s ref.fa ] || gzip -dcf "$genome" >ref.fa
for s in 1 2; do
    if [ ! -s s$s.bcf.csi ]; then
        "$BENCH" ref.fa s$s.vcf.gz --records "$records" --seed $s --threads 8
        "$BD/tabix" -p vcf s$s.vcf.gz
        "$BCFTOOLS" view --no-version --threads 8 -Ob --write-index -o s$s.bcf s$s.vcf.gz
    fi
done
echo "input: $(du -h s1.vcf.gz | cut -f1) + $(du -h s2.vcf.gz | cut -f1) BGZF VCF, $(du -h s1.bcf | cut -f1) + $(du -h s2.bcf | cut -f1) BCF"
"$BCFTOOLS" view -h s1.vcf.gz | sed -n 's/^##contig=<ID=\([^,]*\),length=\([0-9]*\)>.*/\1\t\2/p' >contigs.tsv
r1000=$(awk -F'\t' 'BEGIN {srand(1)} {name[NR] = $1; len[NR] = $2; total += $2}
    END {
        for (i = 0; i < 1000; i++) {
            p = int(rand() * total); c = 1
            while (p >= len[c]) { p -= len[c]; c++ }
            l = 1000 + int(rand() * 49000)
            printf "%s%s:%d-%d", (i ? "," : ""), name[c], p + 1, p + l
        }
    }' contigs.tsv)

: >synced.times.tsv
run() { # LABEL COMMAND...
    local label=$1
    shift
    for rep in 1 2 3; do
        /usr/bin/time -f "$label\t$rep\t%e\t%M\t%U\t%S" -a -o synced.times.tsv "$@" 2>/dev/null
    done
}
sum() { gzip -dcf "$1" | md5sum | cut -c1-32; }
compare() { # WANT FILE...
    local want got f
    want=$(sum "$1")
    for f in "${@:2}"; do
        got=$(sum "$f")
        [ "$got" = "$want" ] && echo "  $f same as bcftools ($1)" || echo "  $f DIFFERS from bcftools ($1)"
        rm -f "$f"
    done
    rm -f "$1"
}
F='%CHROM\t%POS\t%REF\t%ALT\t%INFO/DP[\t%GT]\n'
BQ="$BCFTOOLS query"
MQ="$MMVT query --quiet"
for x in vcf.gz bcf; do
    run "bcftools query -r r1000, $x" $BQ -f "$F" -r "$r1000" s1.$x -o b.txt
    run "mmvt -j 1 query -r r1000, $x" $MQ -j 1 -f "$F" -r "$r1000" s1.$x -o m1.txt
    run "mmvt -j 8 query -r r1000, $x" $MQ -j 8 -f "$F" -r "$r1000" s1.$x -o m8.txt
    echo "query -r r1000, $x ($(wc -l <b.txt) lines):"
    compare b.txt m1.txt m8.txt
    run "bcftools query, two files, $x" $BQ -f "$F" s1.$x s2.$x -o b.txt
    run "mmvt -j 1 query, two files, $x" $MQ -j 1 -f "$F" s1.$x s2.$x -o m1.txt
    run "mmvt -j 8 query, two files, $x" $MQ -j 8 -f "$F" s1.$x s2.$x -o m8.txt
    echo "query, two files, $x ($(wc -l <b.txt) lines):"
    compare b.txt m1.txt m8.txt
done
BC="$BCFTOOLS concat --no-version"
MC="$MMVT concat --quiet --no-provenance"
for x in vcf.gz bcf; do
    o=z; [ $x = bcf ] && o=b
    for d in "" -D; do
        run "bcftools concat -a${d:+ $d}, $x" $BC -a $d -O$o s1.$x s2.$x -o b.$x
        run "bcftools --threads 8 concat -a${d:+ $d}, $x" $BC --threads 8 -a $d -O$o s1.$x s2.$x -o b8.$x
        run "mmvt -j 1 concat -a${d:+ $d}, $x" $MC -j 1 -a $d -O $o s1.$x s2.$x -o m1.$x
        run "mmvt -j 8 concat -a${d:+ $d}, $x" $MC -j 8 -a $d -O $o s1.$x s2.$x -o m8.$x
        echo "concat -a${d:+ $d}, $x:"
        compare b.$x b8.$x m1.$x m8.$x
    done
done

python3 - <<'PY' >synced.summary.tsv
import collections, statistics
runs = collections.OrderedDict()
for line in open("synced.times.tsv"):
    label, rep, wall, rss, user, sys_ = line.rstrip("\n").split("\t")
    runs.setdefault(label, []).append((float(wall), int(rss), float(user) + float(sys_)))
print("run\twall_s_median\tcpu_s_median\tpeak_rss_mb_median")
for label, v in runs.items():
    print(f"{label}\t{statistics.median(x[0] for x in v):.2f}\t{statistics.median(x[2] for x in v):.2f}\t{statistics.median(x[1] for x in v) / 1024:.0f}")
PY
column -t -s$'\t' synced.summary.tsv
