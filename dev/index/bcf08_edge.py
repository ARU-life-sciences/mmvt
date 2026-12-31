"""Does a VCF (on stdin) hold a record that BCF-08 puts in another 16 kb window?

htslib's record length (get_rlen, used by --write-index and by BCF) ends a
<DEL>-like allele sized by SVLEN at POS + |SVLEN|; tabix's reading of the
line (tbx_parse1, used by `bcftools index` and `tabix -p vcf` on a VCF.gz)
ends it one base short (notes/bcftools_repros.md, BCF-08). When the two ends
fall in different 2^14 windows, the index htslib builds from the finished
file differs from the one written with it. dev/index/fuzz_diff.sh counts
those re-index differences apart. Prints the number of such records.

usage: bcftools view -H FILE | python3 -I bcf08_edge.py
"""
import sys


def svlen_on_ref(a):
    return (len(a) >= 5 and a[0] == "<" and a[4] in ">:" and a[:4] in ("<CNV", "<DEL", "<DUP", "<INV")
            and a[-1] == ">")


def info_int(info, key):
    for kv in info.split(";"):
        if kv.startswith(key + "="):
            return kv[len(key) + 1:]
    return None


def main():
    n = 0
    for line in sys.stdin:
        f = line.rstrip("\n").split("\t")
        if len(f) < 8 or line.startswith("#"):
            continue
        alts = f[4].split(",")
        flagged = [i for i, a in enumerate(alts) if svlen_on_ref(a)]
        if not flagged:
            continue
        sv = info_int(f[7], "SVLEN")
        if sv is None:
            continue
        vals = sv.split(",")
        s = 0
        for i in flagged:
            if i < len(vals):
                try:
                    s = max(s, abs(int(vals[i])))
                except ValueError:
                    pass
        if s == 0:
            continue
        beg = int(f[1]) - 1
        end = beg + len(f[3])
        e = info_int(f[7], "END")
        try:
            if e is not None and int(e) > beg:
                end = max(end, int(e))
        except ValueError:
            pass
        tabix, htslib = max(end, beg + s), max(end, beg + s + 1)
        if tabix != htslib and (tabix - 1) >> 14 != (htslib - 1) >> 14:
            n += 1
    print(n)


main()
