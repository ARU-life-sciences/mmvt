#!/usr/bin/env bash
# mmvt's VCF reader against htslib (bcftools 1.25) on random records across
# a real genome (examples/bench_vcf.rs), in one job on one node: 3 runs of
# each, medians of wall time and peak memory.
#
# Two inputs: RECORDS records with 2 samples, and MANY_RECORDS with
# MANY_SAMPLES samples; each as BGZF VCF, plain VCF and BCF (bcftools view
# -Ob of the BGZF VCF). Per input:
#   bcftools view -Ou -o /dev/null       htslib parses every field (to BCF)
#   bcftools view --threads 8 ...        the same, decompressing on 8 threads
#   bcftools query -f '<every field>'    every field printed
#   bcftools query -f '[%GT\t]\n'        GT only
#   reader_bench count|fields|gt -j 1|8  mmvt: records only, every field
#                                        typed, the genotype matrix
#   NOODLES count|fields|gt -j 1|8       noodles-vcf, if NOODLES is set (a
#                                        throwaway crate, never an mmvt
#                                        dependency; -j decompresses only)
#   RBENCH_OLD count|fields|gt -j 1|8    an older reader_bench, if RBENCH_OLD
#                                        is set: VCF inputs (and BCF with
#                                        RBENCH_OLD_BCF=1), each run
#                                        alternating with the current one
# The BCF gets bcftools view -Ou, both queries and reader_bench (bcftools
# query and view --threads decompress BCF on one thread; -Ou writes the
# records again).
#
# usage: dev/bench/reader.sh GENOME.fa[.gz] WORKDIR [RECORDS [MANY_RECORDS MANY_SAMPLES]]
#   BCFTOOLS: bcftools 1.25 [bcftools on PATH]
#   BENCH, RBENCH: the binaries [target/release/examples/bench_vcf, .../reader_bench]
#   RBENCH_OLD: an older reader_bench to time beside RBENCH on VCF [unset]
#   RBENCH_OLD_BCF=1: on BCF too (0.1.1 and later read BCF) [unset]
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
    [ -s "s$s.bcf" ] || "$BCFTOOLS" view --no-version -Ob -o "s$s.bcf" "s$s.vcf.gz"
    echo "s$s: $("$BCFTOOLS" view -H "s$s.vcf.gz" | wc -l) records (bcftools), $(du -h "s$s.vcf" | cut -f1) plain, $(du -h "s$s.vcf.gz" | cut -f1) BGZF, $(du -h "s$s.bcf" | cut -f1) BCF"
done

: >times.tsv
: >checks.tsv
once() { # LABEL REP COMMAND... (stdout to checks.tsv for reader_bench, else discarded)
    local label=$1 rep=$2
    shift 2
    /usr/bin/time -f "$label\t$rep\t%e\t%M\t%U\t%S" -a -o times.tsv "$@" >out.tmp 2>/dev/null
    case $1 in *_bench | *_bench_old) printf '%s\t%s\n' "$label" "$(cut -f1-3 out.tmp)" >>checks.tsv ;; esac
    rm -f out.tmp
}
run() { # LABEL COMMAND...: 3 runs
    for rep in 1 2 3; do once "$1" "$rep" "${@:2}"; done
}
run_old_new() { # LABEL ARGS...: RBENCH_OLD and RBENCH alternating, 3 runs each
    for rep in 1 2 3; do
        once "$1 (old)" "$rep" "$RBENCH_OLD" "${@:2}"
        once "$1" "$rep" "$RBENCH" "${@:2}"
    done
}
for s in 2 "$many_samples"; do
    all="%CHROM\t%POS\t%ID\t%REF\t%ALT\t%QUAL\t%FILTER\t%INFO/DP\t%INFO/AF[\t%GT\t%DP\t%GQ]\n"
    for ext in vcf.gz vcf bcf; do
        f=s$s.$ext
        kind=$(case $ext in vcf) echo plain ;; bcf) echo BCF ;; *) echo BGZF ;; esac)
        tag="$s samples, $kind"
        run "$tag: bcftools view -Ou" "$BCFTOOLS" view -Ou -o /dev/null "$f"
        if [ "$kind" != plain ]; then
            run "$tag: bcftools view -Ou --threads 8" "$BCFTOOLS" view --threads 8 -Ou -o /dev/null "$f"
            run "$tag: bcftools query, every field" "$BCFTOOLS" query -f "$all" "$f"
            run "$tag: bcftools query, GT" "$BCFTOOLS" query -f '[%GT\t]\n' "$f"
        fi
        for mode in count fields gt; do
            for j in 1 8; do
                if [ -n "${RBENCH_OLD:-}" ] && { [ "$kind" != BCF ] || [ -n "${RBENCH_OLD_BCF:-}" ]; }; then
                    run_old_new "$tag: mmvt $mode -j $j" "$mode" "$f" -j "$j"
                else
                    run "$tag: mmvt $mode -j $j" "$RBENCH" "$mode" "$f" -j "$j"
                fi
            done
            if [ -n "${NOODLES:-}" ] && [ "$kind" != BCF ]; then
                run "$tag: noodles $mode -j 1" "$NOODLES" "$mode" "$f" -j 1
                if [ "$kind" = BGZF ]; then
                    run "$tag: noodles $mode -j 8" "$NOODLES" "$mode" "$f" -j 8
                fi
            fi
        done
    done
done

echo "records and checksums (one line per tool, mode and input if -j 1 and -j 8 agree; mmvt and"
echo "noodles agree on records and on gt, the ALT alleles called; their fields checksums differ by design):"
cut -f2- checks.tsv | sed 's/ -j [18]//' | sort -u
echo "mmvt's checksums per sample count and mode across inputs (BGZF, plain, BCF), threads and old/new:"
python3 - <<'PY'
import collections
seen = collections.defaultdict(set)
for line in open("checks.tsv"):
    label, mode, records, check = line.rstrip("\n").split("\t")[:4]
    if ": mmvt " in label:
        seen[(label.split(",")[0], mode)].add((records, check))
for (samples, mode), v in sorted(seen.items()):
    print(f"{samples}\t{mode}\t{len(v)} distinct\t" + " ".join(f"{r}:{c}" for r, c in sorted(v)))
PY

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
