#!/usr/bin/env bash
# mmvt's VCF reader against htslib (bcftools 1.25) on random records across
# a real genome (examples/bench_vcf.rs), in one job on one node: 3 runs of
# each, medians of wall time and peak memory.
#
# Two inputs: RECORDS records with 2 samples, and MANY_RECORDS with
# MANY_SAMPLES samples; each as BGZF and as plain text. Per input:
#   bcftools view -Ou -o /dev/null       htslib parses every field (to BCF)
#   bcftools view --threads 8 ...        the same, decompressing on 8 threads
#   bcftools query -f '<every field>'    every field printed
#   bcftools query -f '[%GT\t]\n'        GT only
#   reader_bench count|fields|gt -j 1|8  mmvt: records only, every field
#                                        typed, the genotype matrix
#   NOODLES count|fields|gt -j 1|8       noodles-vcf, if NOODLES is set (a
#                                        throwaway crate, never an mmvt
#                                        dependency; -j decompresses only)
#
# usage: dev/bench/reader.sh GENOME.fa[.gz] WORKDIR [RECORDS [MANY_RECORDS MANY_SAMPLES]]
#   BCFTOOLS: bcftools 1.25 [bcftools on PATH]
#   BENCH, RBENCH: the binaries [target/release/examples/bench_vcf, .../reader_bench]
# Writes WORKDIR/times.tsv (every run) and WORKDIR/summary.tsv (medians).
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/../.." && pwd)
BENCH=${BENCH:-$repo/target/release/examples/bench_vcf}
RBENCH=${RBENCH:-$repo/target/release/examples/reader_bench}
BCFTOOLS=${BCFTOOLS:-bcftools}
genome=$1
work=$2
records=${3:-10000000}
many_records=${4:-1000000}
many_samples=${5:-100}
mkdir -p "$work"
cd "$work"
echo "host $(hostname), $(nproc) cores, $("$BCFTOOLS" --version | head -1)"

if [ ! -s ref.fa.fai ]; then
    gzip -dcf "$genome" >ref.fa
    mmft faidx --quiet ref.fa
fi
[ -s s2.vcf.gz ] || "$BENCH" ref.fa s2.vcf.gz --records "$records" --samples 2 --threads 8
[ -s s$many_samples.vcf.gz ] || "$BENCH" ref.fa "s$many_samples.vcf.gz" --records "$many_records" --samples "$many_samples" --threads 8
for s in 2 "$many_samples"; do
    [ -s "s$s.vcf" ] || gzip -dc "s$s.vcf.gz" >"s$s.vcf"
    echo "s$s: $("$BCFTOOLS" view -H "s$s.vcf.gz" | wc -l) records (bcftools), $(du -h "s$s.vcf" | cut -f1) plain, $(du -h "s$s.vcf.gz" | cut -f1) BGZF"
done

: >times.tsv
: >checks.tsv
run() { # LABEL COMMAND... (stdout to checks.tsv for reader_bench, else discarded)
    local label=$1
    shift
    for rep in 1 2 3; do
        /usr/bin/time -f "$label\t$rep\t%e\t%M\t%U\t%S" -a -o times.tsv "$@" >out.tmp 2>/dev/null
        case $1 in *_bench) printf '%s\t%s\n' "$label" "$(cut -f1-3 out.tmp)" >>checks.tsv ;; esac
    done
    rm -f out.tmp
}
for s in 2 "$many_samples"; do
    all="%CHROM\t%POS\t%ID\t%REF\t%ALT\t%QUAL\t%FILTER\t%INFO/DP\t%INFO/AF[\t%GT\t%DP\t%GQ]\n"
    for ext in vcf.gz vcf; do
        f=s$s.$ext
        kind=$([ "$ext" = vcf ] && echo plain || echo BGZF)
        tag="$s samples, $kind"
        run "$tag: bcftools view -Ou" "$BCFTOOLS" view -Ou -o /dev/null "$f"
        if [ "$kind" = BGZF ]; then
            run "$tag: bcftools view -Ou --threads 8" "$BCFTOOLS" view --threads 8 -Ou -o /dev/null "$f"
            run "$tag: bcftools query, every field" "$BCFTOOLS" query -f "$all" "$f"
            run "$tag: bcftools query, GT" "$BCFTOOLS" query -f '[%GT\t]\n' "$f"
        fi
        for mode in count fields gt; do
            for j in 1 8; do
                run "$tag: mmvt $mode -j $j" "$RBENCH" "$mode" "$f" -j "$j"
            done
            if [ -n "${NOODLES:-}" ]; then
                run "$tag: noodles $mode -j 1" "$NOODLES" "$mode" "$f" -j 1
                [ "$kind" = BGZF ] && run "$tag: noodles $mode -j 8" "$NOODLES" "$mode" "$f" -j 8
            fi
        done
    done
done

echo "records and checksums (one line per tool, mode and input if -j 1 and -j 8 agree; mmvt and"
echo "noodles agree on records and on gt, the ALT alleles called; their fields checksums differ by design):"
cut -f2- checks.tsv | sed 's/ -j [18]//' | sort -u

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
