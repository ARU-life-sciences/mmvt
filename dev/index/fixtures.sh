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
# And undecl.vcf, whose records use an INFO name and a contig its header lacks: bcftools' `norm -m-
# -Ob -W` (undecl.norm.b.bcf, .csi; a header without their lines, BCF-03), and what `bcftools index`
# (and `tabix`) make of mmvt's files where mmvt writes the header with them or bcftools refuses:
# undecl.norm.bcf.csi (bcftools' index with every offset moved by the header's growth, checked by
# csishift.py), undecl.view.bcf.csi, undecl.normz.vcf.gz.csi and .tbi.
# And gvcf.vcf through `concat -G` (gvcfGa.out.vcf.gz and .csi, gvcfGc.out.vcf.gz.csi; below).
# GEN: examples/region_gen; MMVT: mmvt.
set -eu
B=${BCFTOOLS:-bcftools}
BGZIP=${BGZIP:-$(dirname "$(command -v "$B")")/bgzip}
TABIX=${TABIX:-$(dirname "$(command -v "$B")")/tabix}
G=$(realpath "${GEN:-target/release/examples/region_gen}")
M=$(realpath "${MMVT:-target/release/mmvt}")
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
# concat -G: -a reads the records with their samples, so the block keeps the rlen of its FORMAT/LEN
# (gvcfGa.out.vcf.gz, .csi), as BCF input does; plain concat reads a VCF's first eight columns, so
# the text's rlen (gvcfGc.out.vcf.gz.csi; the same data)
"$B" view --no-version -Oz -W -o t.vcf.gz gvcf.vcf
"$B" concat --no-version -a -D -G -Oz -W -o gvcfGa.out.vcf.gz t.vcf.gz t.vcf.gz 2> /dev/null
"$B" concat --no-version -G -Oz -W -o t2.vcf.gz t.vcf.gz 2> /dev/null
cmp t2.vcf.gz gvcfGa.out.vcf.gz && ! cmp -s t2.vcf.gz.csi gvcfGa.out.vcf.gz.csi && mv t2.vcf.gz.csi gvcfGc.out.vcf.gz.csi
rm -f t.vcf.gz* t2.vcf.gz*
{
    printf '##fileformat=VCFv4.2\n##FILTER=<ID=PASS,Description="All filters passed">\n##contig=<ID=chr1,length=1000>\n'
    printf '##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
    printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
    printf 'chr1\t100\t.\tA\tC,G\t.\tPASS\tDP=3\n'
    printf 'chr1\t200\t.\tA\tC\t.\tPASS\tDP=4;XU=7\n'
    printf 'chr2\t50\t.\tG\tT\t.\tPASS\tDP=5\n'
} > undecl.vcf
rm -f undecl.norm.b.bcf*
"$B" norm --no-version -m- -Ob -o undecl.norm.b.bcf -W undecl.vcf 2> /dev/null
mmvt_index() { # NAME ARGS...: mmvt's output t.NAME with -W, its index checked against bcftools index
    local name=$1 t=csi
    shift
    rm -f "t.$name"* "r.$name"*
    "$M" "$@" --quiet --no-provenance -o "t.$name" undecl.vcf 2> /dev/null
    cp "t.$name" "r.$name"
    case "$*" in *tbi*) t=tbi; "$TABIX" -p vcf "r.$name" ;; *) "$B" index "r.$name" ;; esac
    cmp "r.$name.$t" "t.$name.$t"
}
mmvt_index bcf norm -m- -Ob -W
python3 -I "$here/csishift.py" undecl.norm.b.bcf undecl.norm.b.bcf.csi t.bcf t.bcf.csi
mv r.bcf.csi undecl.norm.bcf.csi
mmvt_index bcf view -Ob -W
"$B" view --no-version -Ob -o t2.bcf undecl.vcf 2> /dev/null && exit 1 # bcftools refuses
mv r.bcf.csi undecl.view.bcf.csi
mmvt_index vcf.gz norm -m- -Oz -W
"$B" norm --no-version -m- -Oz -o t2.vcf.gz undecl.vcf 2> /dev/null && exit 1 # bcftools refuses
mv r.vcf.gz.csi undecl.normz.vcf.gz.csi
mmvt_index vcf.gz norm -m- -Oz --write-index=tbi
mv r.vcf.gz.tbi undecl.normz.vcf.gz.tbi
rm -f t.bcf* r.bcf* t.vcf.gz* r.vcf.gz* t2.*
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
