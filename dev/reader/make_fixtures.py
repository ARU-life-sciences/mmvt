#!/usr/bin/env python3
"""Writes the reader's hand fixtures (tests/data/reader/*.vcf).

Run from the repo root; then dev/reader/expected.sh makes their expected
outputs with bcftools 1.25. Kept so the fixtures can be changed and
remade rather than edited by hand (they hold tabs, CRLF and no final
newline).
"""
import os

OUT = "tests/data/reader"


def w(name, header, rows, nl="\n", final=True):
    lines = header.strip("\n").split("\n") + ["\t".join(r) if isinstance(r, (list, tuple)) else r for r in rows]
    s = nl.join(lines) + (nl if final else "")
    with open(os.path.join(OUT, name), "w", newline="") as f:
        f.write(s)


BASE = """##fileformat=VCFv4.3
##FILTER=<ID=PASS,Description="All filters passed">
##FILTER=<ID=q10,Description="Quality below 10">
##FILTER=<ID=s50,Description="Less than 50% of samples have data">
##contig=<ID=chr1,length=1000>
##contig=<ID=chr2,length=2000>
"""
NUM = {"1": "1", "2": "2", "A": "A", "R": "R", "G": "G", ".": "X"}
INFOS = {}
for ty, t in [("Integer", "I"), ("Float", "F"), ("Character", "C"), ("String", "S")]:
    for num, n in NUM.items():
        INFOS[t + n] = f'##INFO=<ID={t}{n},Number={num},Type={ty},Description="{ty} {num}">'
INFOS["FL"] = '##INFO=<ID=FL,Number=0,Type=Flag,Description="A flag">'
FMTS = ['##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">']
for ty, t in [("Integer", "I"), ("Float", "F"), ("String", "S"), ("Character", "C")]:
    for num, n in NUM.items():
        FMTS.append(f'##FORMAT=<ID=F{t}{n},Number={num},Type={ty},Description="{ty} {num}">')
GT = '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">'


def cols(*samples):
    c = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"
    return c + ("\tFORMAT\t" + "\t".join(samples) if samples else "")


def main():
    os.makedirs(OUT, exist_ok=True)
    hdr = BASE + "\n".join(list(INFOS.values()) + FMTS) + "\n" + cols("a", "b", "c")
    # every Type x Number, missing values on their own and in vectors
    w("types.vcf", hdr, [
        ["chr1", "10", "rs1", "A", "C", "30", "PASS", "I1=5;I2=1,2;IA=3;IR=1,.;IG=1,2,3;IX=7,8,9,10",
         "GT:FI1:FI2:FIA:FIR:FIG:FIX", "0/1:5:1,2:3:4,5:1,2,3:9", "1/1:.:.,2:.:.,.:.,.,.:.", "./.:-3:-1,0:.:7,.:.,1,.:1,2,3,4"],
        ["chr1", "20", ".", "G", "T,TA", ".", "q10;s50", "F1=0.5;F2=1e-5,.;FA=.5,1.25;FR=0,1,2;FG=.,.,.,.,.,.;FX=nan,inf,-inf",
         "GT:FF1:FF2:FFA:FFR:FFG:FFX", "0|1:0.5:1,.:.,2.5:1e3,2,3:.:nan", "1|2:.:.,.:1,.:0,0,0:1,2,3,4,5,6:inf,-inf",
         "0|0:3.14159:.5,.25:7,8:.,.,.:.,1,.,1,.,1:-0"],
        ["chr2", "5", "id1;id2", "AC", "A", "99.5", ".", "C1=A;C2=a,b;CA=x;CR=.,y;S1=hello;S2=a%3Ab,c%2Cd;SA=x y;SR=.,.;SX=free=text;FL",
         "GT:FS1:FS2:FSA:FSX:FC1:FC2", "1:a:b,c:x:p,q,r:A:B,C", "0:a%3Ab:.,.:.:.:.:.,D", ".:z:y,x:w:v:Q:R,S"],
        ["chr2", "6", ".", "N", "<DEL>", "0", "PASS", ".", "GT", "0/0", "0/1", "1/1"],
        ["chr2", "7", ".", "T", ".", "1e2", "s50", "I1=.;F1=.;S1=.;C1=.", "GT:FI1:FF1:FS1:FC1", ".:.:.:.:.", "0:1:1:a:b", "1:.:.:.:."],
    ])
    # GT in VCF 4.3: ploidy, phasing, missing alleles, mixed phasing, GT not first
    gth = BASE + GT + '\n##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n' + cols("a", "b", "c", "d")
    w("gt43.vcf", gth, [
        ["chr1", "1", ".", "A", "C,G", ".", ".", ".", "GT", "./.", "0|1", "1", ".|."],
        ["chr1", "2", ".", "A", "C,G", ".", ".", ".", "GT", "0/1/2", "0|1/2", "0/1|2", "."],
        ["chr1", "3", ".", "A", "C", ".", ".", ".", "GT:DP", ".|1:5", "1|.:6", "./1:7", "0|0|0:8"],
        ["chr1", "4", ".", "A", "C", ".", ".", ".", "DP:GT", "5:0/1", "6:1|1", "7:.", "8:+1/0"],
        ["chr1", "5", ".", "A", "C,G,T", ".", ".", ".", "GT", "10/11", "3|3", "0", "1/2/3/0"],
        ["chr1", "6", ".", "A", "C", ".", ".", ".", "GT:DP", "0/1", "1/1:3", ".", "0/0:"],
    ])
    # GT in VCF 4.4: the first allele's phasing can be given
    w("gt44.vcf", gth.replace("VCFv4.3", "VCFv4.4"), [
        ["chr1", "1", ".", "A", "C", ".", ".", ".", "GT", "0/1", "0|1", "|0/1", "/0|1"],
        ["chr1", "2", ".", "A", "C", ".", ".", ".", "GT", "1", "|1", "/1", "."],
        ["chr1", "3", ".", "A", "C", ".", ".", ".", "GT", "|.", "/.", ".|.", "./."],
        ["chr1", "4", ".", "A", "C", ".", ".", ".", "GT", "|0|1", "/0/1", "0|1/1", "|1/1|0"],
    ])
    # no samples at all
    w("sites.vcf", BASE + INFOS["I1"] + "\n" + INFOS["FL"] + "\n" + cols(), [
        ["chr1", "100", ".", "A", "G", "50", "PASS", "I1=3;FL"],
        ["chr2", "1", "rs9", "C", ".", ".", ".", "."],
    ])
    # CRLF line ends, no final newline
    w("crlf.vcf", BASE + INFOS["I1"] + "\n" + GT + "\n" + cols("a"), [
        ["chr1", "1", ".", "A", "G", ".", ".", "I1=1", "GT", "0/1"],
        ["chr1", "2", ".", "A", "G", ".", ".", "I1=2", "GT", "1|1"],
    ], nl="\r\n", final=False)
    # what htslib reads leniently, or fills in
    lh = BASE + "\n".join(INFOS[k] for k in ["I1", "I2", "F1", "F2", "S1", "FL"]) + "\n" + GT + "\n" + "\n".join([
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">',
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Depths">',
        '##FORMAT=<ID=GQ,Number=1,Type=Float,Description="Quality">',
        '##FORMAT=<ID=FT,Number=1,Type=String,Description="Filter">',
    ]) + "\n" + cols("a", "b")
    w("lenient.vcf", lh, [
        ["chr1", "+5", ".", "A", "G", "30x", "q10;", "I1=007;I2=12abc,-;F1=1.5x;F2= 2.5,.5", "GT:DP", "0/1:007", "1/1:-"],
        ["chr1", "6", ".", "A", "G", "abc", "PASS;", "I1=2147483648;I2=-2147483641,-2147483640;S1=", "GT:DP:AD", "0/1", "1/1:3", "."],
        ["chr1", "7", ".", "A", "G", "nan", ".", ";;I1=1;;FL;=5", "GT:DP:AD:GQ:FT", "0/1:1", "1/1:2:3,4:5.5:PASS"],
        ["chr1", "8", ".", "A", "G", ".", "q10", "I1;F1;S1=;I2=", "GT:DP:DP", "0/1:5:6", "1/1:7:8"],
        ["chr1", "9", ".", "A", "G", ".", ".", "I1=1;I1=2", ".", ".", "."],
        ["chr1", "10", ".", "A", "G", ".", ".", "I1=5", "GT:DP", "0/1:5", "1/1:6", "extra"],
    ])
    # tags, filters and contigs the header does not define
    w("undefined.vcf", BASE + INFOS["I1"] + "\n" + GT + "\n" + cols("a", "b"), [
        ["chrX", "1", ".", "A", "G", ".", "nofilter", "I1=1;UNDEF=abc;UF2", "GT:UFMT", "0/1:x", "1/1:y"],
        ["chr1", "2", ".", "A", "G", ".", "q10;other", "UNDEF=1,2", "UFMT:GT", "a,b:0|1", "c:1"],
    ])
    # empty FORMAT Strings: htslib reads them as empty (and writes them as
    # empty, or as a NUL byte when no sample has a longer value)
    w("empty_strings.vcf", BASE + GT + "\n" + FMTS[13] + "\n" + cols("a", "b", "c"), [
        ["chr1", "1", ".", "A", "G", ".", ".", ".", "GT:FS1", "0:", "1:ab", "0:x"],
        ["chr1", "2", ".", "A", "G", ".", ".", ".", "GT:FS1", "0:", "1:.", "0:"],
        ["chr1", "3", ".", "A", "G", ".", ".", ".", "GT:FS1", "0:a", "1:bc", "0:"],
        ["chr1", "4", ".", "A", "G", ".", ".", ".", "GT:FS1", "0:", "1", "0:"],
    ])


main()
