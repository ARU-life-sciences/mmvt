#!/bin/bash
# Remakes the region fixtures in tests/data/region from their sources (r.vcf, big.vcf, Rs.bed) and
# the outputs tests/regions.rs expects, with bcftools 1.25: BCFTOOLS=... dev/region/expected.sh
#
# r.vcf.gz has a tabix index, rc.vcf.gz (the same bytes) a CSI, r.bcf a CSI; big.* (a sequence of
# 2^30 bases) CSIs only. expected.txt has, for each line of cases.txt, `>FILE OVERLAP OPTION ARG
# STATUS` (ok, or the exit status) and the records bcftools view writes (its header is in a `>header
# FILE` section of its own, once per file).
set -eu
B=${BCFTOOLS:-bcftools}
BD=$(dirname "$(command -v "$B")")
cd "$(dirname "$0")/../../tests/data/region"
rm -f ./*.gz ./*.tbi ./*.csi ./*.bcf
"$BD/bgzip" -c r.vcf > r.vcf.gz
"$BD/tabix" -p vcf r.vcf.gz
cp r.vcf.gz rc.vcf.gz
"$B" index rc.vcf.gz
"$B" view --no-version -Ob -o r.bcf r.vcf
"$B" index r.bcf
"$BD/bgzip" -c big.vcf > big.vcf.gz
"$B" index big.vcf.gz
"$B" view --no-version -Ob -o big.bcf big.vcf
"$B" index big.bcf
"$BD/bgzip" -c Rs.bed > Rs.bed.gz
"$BD/tabix" -p bed Rs.bed.gz
# indexes no older than their data, so that htslib does not warn
touch ./*.tbi ./*.csi
{
    echo "# made by dev/region/expected.sh with $("$B" --version | head -1); do not edit"
    for f in r.vcf.gz rc.vcf.gz r.bcf big.vcf.gz big.bcf; do
        printf '>header\t%s\n' "$f"
        "$B" view --no-version -h "$f" | grep '^#'
    done
    grep -v '^#' cases.txt | while IFS=$'\t' read -r f ov opt arg; do
        set +e
        out=$("$B" view --no-version -H --regions-overlap "$ov" "$opt" "$arg" "$f" 2>/dev/null)
        st=$?
        set -e
        [ $st = 0 ] && st=ok
        printf '>%s\t%s\t%s\t%s\t%s\n' "$f" "$ov" "$opt" "$arg" "$st"
        [ -n "$out" ] && printf '%s\n' "$out"
    done
} > expected.txt
grep -c '^>' expected.txt
