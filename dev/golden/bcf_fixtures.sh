#!/usr/bin/env bash
# Rebuilds tests/data/bcf with bcftools 1.25: seed 7 of the generator
# (--rich --bad, 60 records, 5 samples), and v44.vcf, the same as VCFv4.4
# with a sparse dictionary (an INFO line with IDX=50) and four handmade
# records in a CA repeat (explicit GT phasing, a triploid insertion moved
# 199 bp, END following a deletion, <DEL> and <*>).
#
# usage: dev/golden/bcf_fixtures.sh   (BCFTOOLS, GEN as for bcf.sh)
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/../.." && pwd)
GEN=${GEN:-$repo/target/release/examples/gen_vcf}
BCFTOOLS=${BCFTOOLS:-bcftools}
bcftools() { command "$BCFTOOLS" "$@"; }
d=$repo/tests/data/bcf
w=$(mktemp -d "${TMPDIR:-/tmp}/bcf-fixtures.XXXX")
trap 'rm -rf "$w"' EXIT
"$GEN" --seed 7 --out "$w" --rich --bad --records 60 >/dev/null
mkdir -p "$d"
cp "$w/ref.fa" "$d/ref.fa"
cp "$w/raw.vcf" "$d/in.vcf"
{
    sed -n '/^##/p' "$d/in.vcf" | sed '1s/^##fileformat=VCFv4.3$/##fileformat=VCFv4.4/'
    echo '##INFO=<ID=XX,Number=1,Type=Integer,Description="a sparse dictionary",IDX=50>'
    sed -n '/^#CHROM/,$p' "$d/in.vcf"
    printf 'scaf_3.1\t2301\tdel.end\tCAC\tC\t.\tPASS\tXX=7;END=2303\tGT:XS\t|0/1:a,b\t/1|1:.\t0\t./.\t|1:,\n'
    printf 'scaf_3.1\t2320\tins.triploid\tA\tACA\t12\t.\tXX=-2147483640\tGT:DP\t1|0|1:3\t0/0/1:.\t.:4\t|.|1\t0|1\n'
    printf 'scaf_3.1\t2340\tsv.del\tA\t<DEL>\t.\t.\tSVTYPE=DEL;SVLEN=-5;END=2345\tGT\t0/1\t|1\t1/.\t.|0\t.\n'
    printf 'scaf_3.1\t2349\tgvcf\tC\t<*>\t0\t.\tEND=2349\tGT:LEN:PL\t0/0:1:0,3,30\t0:1:0,3\t./.:.:.\t|0/0:1\t.:.:.\n'
} >"$d/v44.vcf"
cd "$d"
for p in in v44; do
    x=$([ $p = in ] && echo "" || echo "$p.")
    bcftools view --no-version -Ob $p.vcf -o $p.bcf 2>/dev/null
    bcftools view --no-version $p.bcf >expected.${x}view.vcf
    bcftools norm -f ref.fa --no-version -c w $p.bcf >expected.${x}w.vcf 2>/dev/null
    bcftools norm -f ref.fa --no-version -c w -Ob $p.bcf -o expected.${x}w.bcf 2>/dev/null
done
# VCF in, BCF out: GT bytes differ from BCF in before VCFv4.4 (htslib
# marks the first allele's phasing when it reads BCF)
bcftools norm -f ref.fa --no-version -c w -Ob in.vcf -o expected.w.vcfin.bcf 2>/dev/null
rm -f ref.fa.fai
ls -l "$d"
