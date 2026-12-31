#!/usr/bin/env bash
# Filter expressions (-i/-e, query's functions) in mmvt against bcftools
# 1.25 on random records across a real genome (examples/bench_vcf.rs), in
# one job on one node: 3 runs of each, medians of wall time, CPU time and
# peak memory.
#
# Inputs: RECORDS records with 2 samples and MANY_RECORDS with
# MANY_SAMPLES samples, as BGZF VCF and as BCF (bcftools view -Ob). On each:
#   view -i 'QUAL>30 && INFO/DP>10'                  (a site expression)
#   view -i 'FMT/DP>10 & GT="het"'                   (per sample)
#   query -i 'GT="alt"' -f '%CHROM\t%POS[\t%SAMPLE]\n' (samples picked)
#   query -f '%CHROM\t%POS\t%SUM(FMT/DP)\t%N_PASS(GT="het")\n'
#   norm -m- -i 'TYPE="snp"'
#   norm -f ref.fa -i 'TYPE="snp"'
# through bcftools and mmvt -j 1 and -j 8, VCF to /dev/null. Before the
# timed runs, each output once more through md5sum: mmvt's at -j 1 and
# -j 8 must match bcftools'.
#
# usage: dev/bench/expr.sh GENOME.fa[.gz] WORKDIR [RECORDS [MANY_RECORDS MANY_SAMPLES]]
#   BCFTOOLS: bcftools 1.25 [bcftools on PATH]
#   BENCH, MMVT: the binaries [target/release/examples/bench_vcf, target/release/mmvt]
# Writes WORKDIR/times.tsv (every run), WORKDIR/md5.tsv and
# WORKDIR/summary.tsv (medians).
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/../.." && pwd)
BENCH=${BENCH:-$repo/target/release/examples/bench_vcf}
MMVT=${MMVT:-$repo/target/release/mmvt}
BCFTOOLS=${BCFTOOLS:-bcftools}
genome=$(realpath "$1")
work=$2
records=${3:-2000000}
many_records=${4:-200000}
many_samples=${5:-100}
mkdir -p "$work"
cd "$work"
echo "host $(hostname), $(nproc) cores, $("$BCFTOOLS" --version | head -1), $("$MMVT" --version)"

if [ ! -s ref.fa.fai ]; then
    gzip -dcf "$genome" >ref.fa
    mmft faidx --quiet ref.fa
fi
[ -s s2.vcf.gz ] || "$BENCH" ref.fa s2.vcf.gz --records "$records" --samples 2 --threads 8
[ -s "s$many_samples.vcf.gz" ] || "$BENCH" ref.fa "s$many_samples.vcf.gz" --records "$many_records" --samples "$many_samples" --threads 8
for s in 2 "$many_samples"; do
    [ -s "s$s.bcf" ] || "$BCFTOOLS" view --no-version -Ob -o "s$s.bcf" "s$s.vcf.gz"
    echo "s$s: $("$BCFTOOLS" view -H "s$s.bcf" | wc -l) records, $(du -h "s$s.vcf.gz" | cut -f1) BGZF, $(du -h "s$s.bcf" | cut -f1) BCF"
done

: >times.tsv
: >md5.tsv
run() { # LABEL COMMAND...: 3 runs, output to /dev/null
    local label=$1 rep
    shift
    for rep in 1 2 3; do
        /usr/bin/time -f "$label\t$rep\t%e\t%M\t%U\t%S" -a -o times.tsv "$@" >/dev/null 2>/dev/null
    done
}
one() { # FILE TAG CMD ARGS...: the arguments both tools take
    local f=$1 tag=$2 cmd=$3 hb h1 h8 same
    shift 3
    local b=("$cmd") m=("$cmd" --quiet)
    case $cmd in view | norm) b+=(--no-version); m+=(--no-provenance) ;; esac
    b+=("$@")
    m+=("$@")
    hb=$("$BCFTOOLS" "${b[@]}" "$f" 2>/dev/null | md5sum | cut -c1-32)
    h1=$("$MMVT" "${m[@]}" -j 1 "$f" 2>/dev/null | md5sum | cut -c1-32)
    h8=$("$MMVT" "${m[@]}" -j 8 "$f" 2>/dev/null | md5sum | cut -c1-32)
    same=$([ "$hb" = "$h1" ] && [ "$hb" = "$h8" ] && echo identical || echo DIFFER)
    printf '%s\t%s\t%s\t%s\t%s\n' "$tag" "$hb" "$h1" "$h8" "$same" >>md5.tsv
    run "$tag: bcftools" "$BCFTOOLS" "${b[@]}" "$f"
    run "$tag: mmvt -j 1" "$MMVT" "${m[@]}" -j 1 "$f"
    run "$tag: mmvt -j 8" "$MMVT" "${m[@]}" -j 8 "$f"
}
for s in 2 "$many_samples"; do
    for ext in vcf.gz bcf; do
        f=s$s.$ext
        t="$s samples, $([ "$ext" = bcf ] && echo BCF || echo BGZF)"
        one "$f" "$t, view site" view -i 'QUAL>30 && INFO/DP>10'
        one "$f" "$t, view per sample" view -i 'FMT/DP>10 & GT="het"'
        one "$f" "$t, query -i" query -i 'GT="alt"' -f '%CHROM\t%POS[\t%SAMPLE]\n'
        one "$f" "$t, query functions" query -f '%CHROM\t%POS\t%SUM(FMT/DP)\t%N_PASS(GT="het")\n'
        one "$f" "$t, norm -m- -i" norm -m- -i 'TYPE="snp"'
        one "$f" "$t, norm -f -i" norm -f ref.fa -i 'TYPE="snp"'
    done
done
echo "outputs (md5 of bcftools, mmvt -j 1, mmvt -j 8):"
column -t -s$'\t' md5.tsv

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
