#!/usr/bin/env python3
"""Overlapping parts of a sorted VCF, for comparing htslib's synced reader
(`bcftools query A B ...`, `bcftools concat -a`) with mmvt's
(dev/region/synced_diff.sh).

usage: overlap_parts.py SEED IN.vcf OUTDIR

Writes OUTDIR/p0.vcf ... p{K-1}.vcf (K from 2 to 4, printed on stdout). Each
record goes to a random set of the parts (at least one). A copy after the
first may have its alleles changed, so that the files' records pair up in
other ways: another ALT base, an ALT more or less, ALT `.`, the ALTs in
another order or in lower case, an indel for a SNP, another INFO/END for a
symbolic allele; INFO/DP differs between copies, so the output shows which
file's record came out. Some records come twice in one part. A part may
lack a sequence, have its sequence blocks in reverse order (the order
htslib reads sequences in follows the files' indexes), or have an INFO line
more in its header, before the others (so its tags are numbered apart).
The parts keep the input's samples.
"""

import random
import sys


def main():
    seed, path, out = sys.argv[1], sys.argv[2], sys.argv[3]
    rng = random.Random(seed)
    meta, cols, recs = [], None, []
    with open(path) as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith("##"):
                meta.append(line)
            elif line.startswith("#"):
                cols = line
            elif line:
                recs.append(line.split("\t"))
    k = rng.randint(2, 4)
    parts = [[] for _ in range(k)]
    for r in recs:
        who = [j for j in range(k) if rng.random() < 0.6] or [rng.randrange(k)]
        for n, j in enumerate(who):
            c = list(r)
            if n > 0 and rng.random() < 0.35:
                c = mutate(c, rng)
            if len(c) > 7:
                c[7] = set_dp(c[7], rng)
            parts[j].append(c)
            # (not at POS 0: htslib can't index two records there)
            if rng.random() < 0.04 and c[1] != "0":
                d = list(c)
                if rng.random() < 0.5:
                    d = mutate(d, rng)
                parts[j].append(d)
    for j in range(k):
        recs_j = parts[j]
        how = rng.random()
        chroms = []
        for c in recs_j:
            if not chroms or chroms[-1] != c[0]:
                chroms.append(c[0])
        if how < 0.15 and len(chroms) > 1:
            drop = rng.choice(chroms)
            recs_j = [c for c in recs_j if c[0] != drop]
        elif how < 0.3 and len(chroms) > 1:
            blocks = {}
            for c in recs_j:
                blocks.setdefault(c[0], []).append(c)
            recs_j = [c for ch in reversed(chroms) for c in blocks[ch]]
        m = list(meta)
        if j > 0 and rng.random() < 0.4:
            at = next((i for i, x in enumerate(m) if x.startswith("##INFO")), len(m))
            m.insert(at, '##INFO=<ID=X%d,Number=1,Type=Integer,Description="more">' % j)
        with open("%s/p%d.vcf" % (out, j), "w") as f:
            for x in m:
                f.write(x + "\n")
            f.write(cols + "\n")
            for c in recs_j:
                f.write("\t".join(c) + "\n")
    print(k)


def set_dp(info, rng):
    fields = [] if info == "." else info.split(";")
    fields = [x for x in fields if not x.startswith("DP=")]
    if rng.random() < 0.8:
        fields.append("DP=%d" % rng.randint(0, 99))
    return ";".join(fields) if fields else "."


def mutate(c, rng):
    ref, alt = c[3], c[4]
    alts = [] if alt == "." else alt.split(",")
    bases = "ACGT"
    what = rng.randrange(8)
    if what == 0 and alts:
        i = rng.randrange(len(alts))
        a = alts[i]
        if len(a) == 1 and a in bases:
            alts[i] = rng.choice([b for b in bases if b != a])
    elif what == 1:
        alts.append(rng.choice([b for b in bases if b != ref[:1]]))
    elif what == 2 and len(alts) > 1:
        alts.pop(rng.randrange(len(alts)))
    elif what == 3:
        alts = []
    elif what == 4 and len(alts) > 1:
        alts.reverse()
    elif what == 5 and alts:
        alts = [a.lower() if not a.startswith("<") and "[" not in a and "]" not in a else a for a in alts]
    elif what == 6:
        alts = [ref[:1] + rng.choice(bases) * rng.randint(1, 3)]
    elif what == 7 and any(a.startswith("<") for a in alts) and len(c) > 7:
        info = [x for x in c[7].split(";") if not x.startswith("END=")] if c[7] != "." else []
        info.append("END=%d" % (int(c[1]) + rng.randint(1, 500)))
        c[7] = ";".join(info)
    c[4] = ",".join(alts) if alts else "."
    return c


if __name__ == "__main__":
    main()
