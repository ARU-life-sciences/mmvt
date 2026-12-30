"""Parts of a sorted VCF for dev/golden/concat.sh: its records cut into 2 to
6 runs (each in order, so joined in order they are the whole file), each
written as a VCF of its own. Seeded: the same seed gives the same parts.

usage: python3 -I concat_parts.py SEED IN.vcf OUTDIR MODE
  same:    every part has the input's header
  varied:  each part's header keeps only the contigs, FILTER, INFO and
           FORMAT lines its records use, in shuffled order, with another
           ##fileformat version now and then, an extra INFO line defined two
           ways and an extra ##source line
  swapped: as same, two parts given in the wrong order (bcftools refuses)
  samples: as same, one part's samples renamed (bcftools refuses)
Writes OUTDIR/p1.vcf ... and OUTDIR/list.txt (the order to join them in).
"""
import os
import random
import re
import sys


def used(recs):
    ids = {"contig": set(), "FILTER": set(), "INFO": set(), "FORMAT": set()}
    for r in recs:
        f = r.rstrip(b"\n").split(b"\t")
        ids["contig"].add(f[0])
        if len(f) > 6:
            ids["FILTER"].update(f[6].split(b";"))
        if len(f) > 7:
            ids["INFO"].update(kv.split(b"=")[0] for kv in f[7].split(b";"))
        if len(f) > 8:
            ids["FORMAT"].update(f[8].split(b":"))
    return ids


def main():
    seed, path, out, mode = sys.argv[1:5]
    r = random.Random(seed)
    head, recs = [], []
    with open(path, "rb") as f:
        for line in f:
            (head if line.startswith(b"#") else recs).append(line)
    k = r.randint(2, 6) if len(recs) >= 6 else 2
    cuts = sorted(r.sample(range(1, max(len(recs), 2)), min(k - 1, max(len(recs) - 1, 1))))
    parts = [recs[a:b] for a, b in zip([0] + cuts, cuts + [len(recs)])]
    os.makedirs(out, exist_ok=True)
    names = []
    for i, part in enumerate(parts, 1):
        h = list(head)
        if mode == "varied":
            ids = used(part)
            meta, chrom = h[:-1], h[-1]
            fileformat = [m for m in meta if m.startswith(b"##fileformat=")]
            keep, struct = [], []
            for m in meta[1:]:
                mm = re.match(rb"##(contig|FILTER|INFO|FORMAT)=<ID=([^,>]+)", m)
                if mm:
                    if mm.group(2) in ids[mm.group(1).decode()]:
                        struct.append(m)
                else:
                    keep.append(m)
            r.shuffle(struct)
            if r.random() < 0.3:
                fileformat = [b"##fileformat=VCFv4.%d\n" % r.choice([2, 3, 4])]
            extra = []
            if r.random() < 0.5:
                extra.append(b'##INFO=<ID=XTRA,Number=%s,Description="extra">\n' % r.choice([b"1,Type=Integer", b"2,Type=Float", b"A,Type=String"]))
            if r.random() < 0.5:
                extra.append(b"##source=part%d\n" % i)
            h = fileformat + keep + struct + extra + [chrom]
        if mode == "samples" and i == len(parts):
            f = h[-1].rstrip(b"\n").split(b"\t")
            if len(f) > 9:
                f[9] = f[9] + b"_other"
            h[-1] = b"\t".join(f) + b"\n"
        name = "p%d.vcf" % i
        with open(os.path.join(out, name), "wb") as f:
            f.writelines(h)
            f.writelines(part)
        names.append(name)
    if mode == "swapped" and len(names) >= 2:
        names[0], names[1] = names[1], names[0]
    with open(os.path.join(out, "list.txt"), "w") as f:
        f.write("".join(n + "\n" for n in names))


main()
