#!/bin/bash
# Rebuilds tests/data/index (tests/index.rs) with bcftools 1.25: dev/index/fixtures.sh
#
# Inputs: region_gen seeds 1 and 4 (300 records; seed 4 has a sequence over 2^29, which a tabix
# index can't hold) and gen_many.py seed 12 (300 sequences, lines longer than a BGZF block), gzipped,
# and bcf85.vcf (a sequence that comes back, BCF-85). For each, what `bcftools view --no-version
# --write-index` writes: X.out.vcf.gz with X.out.vcf.gz.csi and .tbi, and X.out.bcf with
# X.out.bcf.csi; a file is missing where bcftools fails. And gvcf.vcf (a gVCF block sized by one
# sample's FORMAT/LEN) through `view -G`: gvcfG.out.vcf.gz with .csi and .tbi, and gvcfG.bcf. BCFTOOLS
# (bgzip beside it) must be bcftools 1.25 built with libdeflate 1.27, the version mmvt's BGZF uses,
# so that the compressed bytes are the same.
# GEN: examples/region_gen.
set -eu
B=${BCFTOOLS:-bcftools}
BGZIP=${BGZIP:-$(dirname "$(command -v "$B")")/bgzip}
G=${GEN:-target/release/examples/region_gen}
here=$(cd "$(dirname "$0")" && pwd)
out=$here/../../tests/data/index
mkdir -p "$out"
cd "$out"
w=$(mktemp -d)
"$G" --seed 1 --out "$w" --records 300 --lists 1 && "$BGZIP" -c "$w/in.vcf" > rg1.vcf.gz
"$G" --seed 4 --out "$w" --records 300 --lists 1 && "$BGZIP" -c "$w/in.vcf" > rg4.vcf.gz
python3 -I "$here/gen_many.py" 12 300 | "$BGZIP" -c > many12.vcf.gz
rm -rf "$w"
printf '##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n##contig=<ID=chr2,length=1000>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t300\t.\tA\tC\t.\t.\t.\nchr2\t200\t.\tA\tC\t.\t.\t.\nchr1\t400\t.\tA\tC\t.\t.\t.\n' > bcf85.vcf
{
    printf '##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000000>\n'
    printf '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n##FORMAT=<ID=LEN,Number=1,Type=Integer,Description="Block length">\n'
    printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\n'
    printf 'chr1\t100\t.\tA\t<*>\t.\t.\t.\tGT:LEN\t0/0:100000\t0/0:20\n'
    printf 'chr1\t200000\t.\tA\tC\t.\t.\t.\tGT\t0/1\t0/0\n'
} > gvcf.vcf
"$B" view --no-version -G -Oz -o gvcfG.out.vcf.gz -W gvcf.vcf
"$B" view --no-version -G -Oz -o t.vcf.gz --write-index=tbi gvcf.vcf
cmp t.vcf.gz gvcfG.out.vcf.gz && mv t.vcf.gz.tbi gvcfG.out.vcf.gz.tbi && rm t.vcf.gz
# the same as BCF, whose block keeps the rlen of the FORMAT/LEN it lost: view and norm of it write
# the same file and index (bcftools indexes a record it leaves alone by the rlen it read)
"$B" view --no-version -G -Ob -o gvcfG.bcf gvcf.vcf
"$B" norm --no-version -d exact -Oz -o t.vcf.gz -W gvcfG.bcf
cmp t.vcf.gz gvcfG.out.vcf.gz && cmp t.vcf.gz.csi gvcfG.out.vcf.gz.csi && rm t.vcf.gz t.vcf.gz.csi
for x in rg1 rg4 many12 bcf85; do
    in=$x.vcf.gz; [ $x = bcf85 ] && in=bcf85.vcf
    rm -f "$x.out.vcf.gz"* "$x.out.bcf"*
    "$B" view --no-version -Oz -o "$x.out.vcf.gz" -W "$in" 2> /dev/null || rm -f "$x.out.vcf.gz"*
    "$B" view --no-version -Oz -o "$x.tbi.vcf.gz" --write-index=tbi "$in" 2> /dev/null || true
    if [ -e "$x.tbi.vcf.gz.tbi" ]; then
        cmp "$x.tbi.vcf.gz" "$x.out.vcf.gz"
        mv "$x.tbi.vcf.gz.tbi" "$x.out.vcf.gz.tbi"
    fi
    rm -f "$x.tbi.vcf.gz"*
    "$B" view --no-version -Ob -o "$x.out.bcf" -W "$in" 2> /dev/null || rm -f "$x.out.bcf"*
done
ls -l
