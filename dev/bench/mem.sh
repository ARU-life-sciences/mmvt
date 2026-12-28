#!/usr/bin/env bash
# peak anonymous and file-backed RSS of mmvt and bcftools, sampled every 50 ms from /proc
set -uo pipefail
# usage: dev/bench/mem.sh WORKDIR MMVT   (BCFTOOLS: bcftools 1.25 [bcftools on PATH])
cd "$1"; M=$2; B=${BCFTOOLS:-bcftools}
peak() { # LABEL CMD...
    local label=$1; shift
    "$@" >/dev/null 2>&1 & local pid=$! a=0 f=0
    while kill -0 $pid 2>/dev/null; do
        read -r ra rf < <(awk '/^RssAnon/{a=$2} /^RssFile/{f=$2} END{print a+0, f+0}' /proc/$pid/status 2>/dev/null)
        [ "${ra:-0}" -gt $a ] && a=$ra; [ "${rf:-0}" -gt $f ] && f=$rf
        sleep 0.05
    done
    wait $pid
    printf '%s\tanon_mb=%d\tfile_mb=%d\n' "$label" $((a/1024)) $((f/1024))
}
peak "bcftools, BGZF in, plain out" "$B" norm -f ref.fa --no-version in.vcf.gz -Ov -o x.vcf
peak "mmvt -j 1, BGZF in, plain out" $M norm -q -f ref.fa --no-provenance -j 1 in.vcf.gz -O v -o x.vcf
peak "mmvt -j 7, BGZF in and out" $M norm -q -f ref.fa --no-provenance -j 7 in.vcf.gz -o x.vcf.gz
peak "mmvt -j 7, plain in and out" $M norm -q -f ref.fa --no-provenance -j 7 in.vcf -O v -o x.vcf
rm -f x.vcf x.vcf.gz
