#!/usr/bin/env bash
# BCF in and out: mmvt norm and view against bcftools 1.25 on a real genome
# and N random records (examples/bench_vcf.rs), in one job on one node: 3
# runs of each, medians of wall time and peak memory (anonymous RSS sampled
# from /proc, as mem.sh: the memory-mapped reference left out); every output
# compared with bcftools' after decompression, and the compressed bytes too.
#
# usage: dev/bench/bcf.sh GENOME.fa[.gz] WORKDIR [RECORDS]
#   BCFTOOLS: bcftools 1.25 [bcftools on PATH]
#   MMVT, BENCH: the binaries [target/release/mmvt, target/release/examples/bench_vcf]
# Writes WORKDIR/bcf.times.tsv (every run) and WORKDIR/bcf.summary.tsv
# (medians); outputs are deleted once compared.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/../.." && pwd)
MMVT=${MMVT:-$repo/target/release/mmvt}
BENCH=${BENCH:-$repo/target/release/examples/bench_vcf}
BCFTOOLS=${BCFTOOLS:-bcftools}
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

# the inputs, written by mmvt's Writer (timed: records/s on stderr)
"$BENCH" ref.fa in.vcf.gz --records "$records" --threads 8
"$BENCH" ref.fa in.bcf --records "$records" --threads 8
"$BENCH" ref.fa writer.norm.bcf --records "$records" --threads 8 --normalise
"$BCFTOOLS" view --no-version --threads 8 -Ob in.vcf.gz -o bview.bcf
sum() { gzip -dcf "$1" | md5sum | cut -c1-32; }
[ "$(sum in.bcf)" = "$(sum bview.bcf)" ] && echo "the Writer's in.bcf = bcftools view -Ob in.vcf.gz (decompressed)" ||
    echo "the Writer's in.bcf DIFFERS from bcftools view -Ob in.vcf.gz"
echo "input: $(du -b in.vcf.gz | cut -f1) bytes BGZF VCF, $(du -b in.bcf | cut -f1) bytes BCF"

# LABEL OUT COMMAND...: 3 runs, wall/CPU from /usr/bin/time, peak anonymous RSS
: >bcf.times.tsv
run() {
    local label=$1 out=$2
    shift 2
    for rep in 1 2 3; do
        rm -f "$out"
        local t0 a=0 pid
        t0=$(date +%s.%N)
        /usr/bin/time -f "%U %S" -o cpu.txt "$@" >/dev/null 2>&1 &
        pid=$!
        while kill -0 $pid 2>/dev/null; do
            for p in $(pgrep -P $pid); do
                ra=$(awk '/^RssAnon/{print $2}' /proc/$p/status 2>/dev/null || echo 0)
                [ "${ra:-0}" -gt $a ] && a=$ra
            done
            sleep 0.05
        done
        wait $pid
        local wall cpu
        wall=$(awk -v a="$t0" -v b="$(date +%s.%N)" 'BEGIN {print b - a}')
        cpu=$(awk '{print $1 + $2}' cpu.txt)
        printf '%s\t%s\t%.2f\t%.2f\t%d\n' "$label" $rep "$wall" "$cpu" $((a / 1024)) >>bcf.times.tsv
    done
}
# OUT LABEL: compare with bcftools' output WANT (decompressed md5; and bytes)
declare -A want
check() {
    local out=$1 ref=$2
    local s
    s=$(sum "$out")
    if [ -z "${want[$ref]:-}" ]; then
        want[$ref]=$s
        echo "  $out: bcftools' $ref output"
    elif [ "$s" = "${want[$ref]}" ]; then
        echo "  $out: same as bcftools' (decompressed)$( [ -n "${bytes[$ref]:-}" ] && cmp -s "$out" "${bytes[$ref]}" && echo ', compressed bytes too')"
    else
        echo "  $out: DIFFERS from bcftools'"
    fi
}
declare -A bytes
B="$BCFTOOLS norm -f ref.fa --no-version"
M="$MMVT norm -q -f ref.fa --no-provenance"
echo "outputs:"
# VCF in and out, for comparison on this node
run "bcftools, BGZF VCF in, plain VCF out" b.vcf $B in.vcf.gz -Ov -o b.vcf
check b.vcf vcf
run "mmvt -j 1, BGZF VCF in, plain VCF out" vm1.vcf $M -j 1 in.vcf.gz -O v -o vm1.vcf
check vm1.vcf vcf
rm -f vm1.vcf
run "mmvt -j 8, BGZF VCF in and out" vm8.vcf.gz $M -j 8 in.vcf.gz -o vm8.vcf.gz
check vm8.vcf.gz vcf
rm -f vm8.vcf.gz
# BCF in, VCF out
run "bcftools, BCF in, plain VCF out" b.vcf $B in.bcf -Ov -o b.vcf
check b.vcf vcf
run "bcftools --threads 8, BCF in, plain VCF out" b8.vcf $B --threads 8 in.bcf -Ov -o b8.vcf
check b8.vcf vcf
rm -f b8.vcf
run "mmvt -j 1, BCF in, plain VCF out" m1.vcf $M -j 1 in.bcf -O v -o m1.vcf
check m1.vcf vcf
rm -f m1.vcf
run "mmvt -j 8, BCF in, plain VCF out" m8.vcf $M -j 8 in.bcf -O v -o m8.vcf
check m8.vcf vcf
rm -f m8.vcf b.vcf
# VCF in, BCF out
run "bcftools, BGZF VCF in, BCF out" vb.bcf $B in.vcf.gz -Ob -o vb.bcf
check vb.bcf vcfbcf
bytes[vcfbcf]=vb.bcf
run "bcftools --threads 8, BGZF VCF in, BCF out" vb8.bcf $B --threads 8 in.vcf.gz -Ob -o vb8.bcf
check vb8.bcf vcfbcf
rm -f vb8.bcf
run "mmvt -j 1, BGZF VCF in, BCF out" mv1.bcf $M -j 1 in.vcf.gz -O b -o mv1.bcf
check mv1.bcf vcfbcf
rm -f mv1.bcf
run "mmvt -j 8, BGZF VCF in, BCF out" mv8.bcf $M -j 8 in.vcf.gz -O b -o mv8.bcf
check mv8.bcf vcfbcf
rm -f mv8.bcf vb.bcf
# BCF in, BCF out
run "bcftools, BCF in, BCF out" bb.bcf $B in.bcf -Ob -o bb.bcf
check bb.bcf bcfbcf
bytes[bcfbcf]=bb.bcf
run "bcftools --threads 8, BCF in, BCF out" bb8.bcf $B --threads 8 in.bcf -Ob -o bb8.bcf
check bb8.bcf bcfbcf
rm -f bb8.bcf
run "mmvt -j 1, BCF in, BCF out" mb1.bcf $M -j 1 in.bcf -O b -o mb1.bcf
check mb1.bcf bcfbcf
rm -f mb1.bcf
run "mmvt -j 8, BCF in, BCF out" mb8.bcf $M -j 8 in.bcf -O b -o mb8.bcf
check mb8.bcf bcfbcf
check writer.norm.bcf vcfbcf
rm -f mb8.bcf
run "bcftools --threads 8, BCF in, -Ou out" bu.bcf $B --threads 8 in.bcf -Ou -o bu.bcf
check bu.bcf bcfbcf
bytes[bcfu]=bu.bcf
run "mmvt -j 8, BCF in, -Ou out" mu.bcf $M -j 8 in.bcf -O u -o mu.bcf
cmp -s mu.bcf bu.bcf && echo "  mu.bcf: same bytes as bcftools' -Ou" || echo "  mu.bcf: DIFFERS from bcftools' -Ou"
rm -f mu.bcf bu.bcf bb.bcf
# conversion only
V="$BCFTOOLS view --no-version"
run "bcftools view --threads 8, BGZF VCF to BCF" cv.bcf $V --threads 8 in.vcf.gz -Ob -o cv.bcf
check cv.bcf view
run "mmvt view -j 8, BGZF VCF to BCF" mcv.bcf $MMVT view --quiet --no-provenance -j 8 in.vcf.gz -o mcv.bcf
check mcv.bcf view
rm -f cv.bcf mcv.bcf
run "bcftools view --threads 8, BCF to BGZF VCF" cb.vcf.gz $V --threads 8 in.bcf -Oz -o cb.vcf.gz
check cb.vcf.gz viewvcf
run "mmvt view -j 8, BCF to BGZF VCF" mcb.vcf.gz $MMVT view --quiet --no-provenance -j 8 in.bcf -o mcb.vcf.gz
check mcb.vcf.gz viewvcf
rm -f cb.vcf.gz mcb.vcf.gz cpu.txt

python3 - <<'PY' >bcf.summary.tsv
import collections, statistics
runs = collections.OrderedDict()
for line in open("bcf.times.tsv"):
    label, rep, wall, cpu, anon = line.rstrip("\n").split("\t")
    runs.setdefault(label, []).append((float(wall), float(cpu), int(anon)))
print("run\twall_s_median\tcpu_s_median\tpeak_anon_mb_median")
for label, v in runs.items():
    print(f"{label}\t{statistics.median(x[0] for x in v):.2f}\t{statistics.median(x[1] for x in v):.2f}\t{statistics.median(x[2] for x in v):.0f}")
PY
column -t -s$'\t' bcf.summary.tsv
