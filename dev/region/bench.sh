#!/usr/bin/env bash
# mmvt view -r/-R against bcftools 1.25 view -r/-R on the benchmark data of dev/bench/run.sh
# (examples/bench_vcf, N random records across a real genome), in one job on one node: REPS runs
# of each (default 5), medians of wall time, CPU time and peak memory; every output compared with
# bcftools' byte for byte.
#
# usage: dev/region/bench.sh GENOME.fa[.gz] WORKDIR [RECORDS]
#   BCFTOOLS: bcftools 1.25 (tabix beside it) [bcftools on PATH]
#   MMVT, BENCH: the binaries [target/release/mmvt, target/release/examples/bench_vcf]
# Queries: 1,000 random regions of 1 to 50 kb (-r as one list, and -R as an unsorted file), and
# three large ones (a whole sequence, and 20 Mb of two others), on BGZF VCF (tabix index) and BCF
# (CSI). Writes WORKDIR/times.tsv (every run) and WORKDIR/summary.tsv (medians).
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/../.." && pwd)
MMVT=${MMVT:-$repo/target/release/mmvt}
BENCH=${BENCH:-$repo/target/release/examples/bench_vcf}
BCFTOOLS=${BCFTOOLS:-bcftools}
TABIX=${TABIX:-$(dirname "$(command -v "$BCFTOOLS")")/tabix}
genome=$1
work=$2
records=${3:-10000000}
mkdir -p "$work"
cd "$work"
echo "host $(hostname), $(nproc) cores, $("$BCFTOOLS" --version | head -1), $("$MMVT" --version)"

[ -s ref.fa ] || gzip -dcf "$genome" >ref.fa
if [ ! -s in.bcf.csi ]; then
    "$BENCH" ref.fa in.vcf.gz --records "$records" --threads 8
    "$TABIX" -p vcf in.vcf.gz
    "$BCFTOOLS" view --no-version --threads 8 -Ob -o in.bcf in.vcf.gz
    "$BCFTOOLS" index in.bcf
fi
echo "input: $(du -h in.vcf.gz | cut -f1) BGZF VCF, $(du -h in.bcf | cut -f1) BCF"

# the regions: sequences and lengths from the header
"$BCFTOOLS" view -h in.vcf.gz | sed -n 's/^##contig=<ID=\([^,]*\),length=\([0-9]*\)>.*/\1\t\2/p' >contigs.tsv
awk -F'\t' 'BEGIN {srand(1)} {name[NR] = $1; len[NR] = $2; total += $2}
    END {
        for (i = 0; i < 1000; i++) {
            p = int(rand() * total); c = 1
            while (p >= len[c]) { p -= len[c]; c++ }
            l = 1000 + int(rand() * 49000)
            printf "%s\t%d\t%d\n", name[c], p + 1, p + l
        }
    }' contigs.tsv >r1000.tsv
r1000=$(awk -F'\t' '{printf "%s%s:%d-%d", (NR > 1 ? "," : ""), $1, $2, $3}' r1000.tsv)
big=$(sort -t$'\t' -k2,2nr contigs.tsv | awk -F'\t' 'NR == 1 {a = $1} NR == 2 {b = $1} NR == 3 {c = $1} END {printf "%s,%s:1-20000000,%s:5000001-25000000", a, b, c}')
echo "large regions: $big"

: >times.tsv
run() { # LABEL OUT COMMAND...
    local label=$1 out=$2
    shift 2
    for rep in $(seq "${REPS:-5}"); do
        /usr/bin/time -f "$label\t$rep\t%e\t%M\t%U\t%S" -a -o times.tsv "$@" -o "$out" 2>/dev/null
    done
}
B="$BCFTOOLS view --no-version -Ov"
M="$MMVT view --quiet --no-provenance -O v"
for in in in.vcf.gz in.bcf; do
    for q in r1000 R1000 large; do
        case $q in
            r1000) args=(-r "$r1000") ;;
            R1000) args=(-R r1000.tsv) ;;
            large) args=(-r "$big") ;;
        esac
        run "bcftools, $in, $q" "b.$in.$q.vcf" $B "${args[@]}" "$in"
        run "mmvt -j 1, $in, $q" "m1.$in.$q.vcf" $M -j 1 "${args[@]}" "$in"
        run "mmvt -j 8, $in, $q" "m8.$in.$q.vcf" $M -j 8 "${args[@]}" "$in"
    done
done

echo "byte for byte:"
for f in b.*.vcf; do
    n=$(grep -vc '^#' "$f")
    for m in m1 m8; do
        g=$m.${f#b.}
        cmp -s "$f" "$g" && echo "  $g same as bcftools ($n records)" || echo "  $g DIFFERS from bcftools"
    done
done
awk -F'\t' '{k = $1; w[k] = w[k] " " $3; m[k] = m[k] " " $4; c[k] = c[k] " " ($5 + $6); if (!(k in seen)) {seen[k] = 1; order[++n] = k}}
    function med(s,   a, n) { n = split(s, a, " "); asort(a); return a[int((n + 1) / 2)] }
    END {print "run\twall_s_median\tcpu_s_median\tpeak_rss_mb_median"
        for (i = 1; i <= n; i++) {k = order[i]; printf "%s\t%.2f\t%.2f\t%d\n", k, med(w[k]), med(c[k]), med(m[k]) / 1024}}' times.tsv >summary.tsv
cat summary.tsv
