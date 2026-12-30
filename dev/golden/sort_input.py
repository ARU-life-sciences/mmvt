"""Unsorted input for dev/golden/sort.sh: the records of a VCF, a fifth of
them again with a twist that makes ties for bcftools sort's two orders
(REF in lowercase, ALT with its case swapped, a breakend ALT, only the ID
changed), all shuffled. Seeded: the same seed gives the same file.

usage: python3 -I sort_input.py SEED IN.vcf > OUT.vcf
"""
import random
import sys


def main():
    seed, path = sys.argv[1], sys.argv[2]
    r = random.Random(seed)
    head, recs = [], []
    with open(path, "rb") as f:
        for line in f:
            (head if line.startswith(b"#") else recs).append(line)
    extra = []
    for line in r.sample(recs, len(recs) // 5) if recs else []:
        f = line.rstrip(b"\n").split(b"\t")
        if len(f) < 8:
            continue
        k = r.randrange(4)
        if k == 0:
            f[3] = f[3].lower()
        elif k == 1 and not f[4].startswith(b"<"):
            f[4] = f[4].swapcase()
        elif k == 2 or b"," in f[4]:
            f[2] = b"dup%d" % r.randrange(1000)
        else:
            f[4] = b"[" + f[0] + b":" + f[1] + b"[" + f[3][:1]
        extra.append(b"\t".join(f) + b"\n")
    recs += extra
    r.shuffle(recs)
    out = sys.stdout.buffer
    out.writelines(head)
    out.writelines(recs)


main()
