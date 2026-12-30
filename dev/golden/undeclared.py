#!/usr/bin/env python3
"""Helpers for dev/golden/undeclared.sh.

  undeclared.py drop SEED IN.vcf OUT.vcf
      drops a seeded random share (35%) of the header's contig, FILTER, INFO
      and FORMAT lines (never PASS), so that records use names it lacks
  undeclared.py declare IN.vcf OUT.vcf
      adds, before the #CHROM line, the line htslib 1.25 assumes for each name
      the header lacks, in the order the records first use them (CHROM,
      FILTER, INFO, FORMAT, as vcf_parse meets them); prints how many
  undeclared.py bcfcmp B.bcf M.bcf
      for dev/golden/undeclared_ops.sh: exit 0 if the two BCFs (BGZF or not)
      hold the same records byte for byte and M's header is B's with lines
      of the forms htslib assumes for missing names (with IDX) added; prints
      how many were added

The second is written from htslib's vcf.c (fix_chromosome, vcf_parse_filter,
vcf_parse_info, vcf_parse_format_dict2), not from mmvt, so that bcftools on
its output is an independent oracle for mmvt's BCF.
"""
import gzip
import random
import re
import struct
import sys

DEF = re.compile(r"^##(contig|INFO|FORMAT|FILTER)=<ID=([^,>]*)")


def drop(seed, src, dst):
    rng = random.Random(seed)
    with open(src) as f, open(dst, "w") as o:
        for line in f:
            m = DEF.match(line)
            if m and m.group(2) != "PASS" and rng.random() < 0.35:
                continue
            o.write(line)


def declare(src, dst):
    meta, rest = [], []
    with open(src) as f:
        for line in f:
            (meta if line.startswith("##") else rest).append(line)
    contigs, info, fmt, ids = set(), set(), set(), {"PASS"}
    for line in meta:
        m = DEF.match(line)
        if not m:
            continue
        kind, name = m.groups()
        if kind == "contig":
            contigs.add(name)
        else:
            ids.add(name)
            (info if kind == "INFO" else fmt if kind == "FORMAT" else set()).add(name)
    samples = len(rest[0].rstrip("\n").split("\t")) > 9
    added = []

    def add(kind, name):
        if kind == "contig":
            contigs.add(name)
            added.append("##contig=<ID=%s>\n" % name)
            return
        ids.add(name)
        if kind == "FILTER":
            added.append('##FILTER=<ID=%s,Description="Dummy">\n' % name)
        else:
            (info if kind == "INFO" else fmt).add(name)
            added.append('##%s=<ID=%s,Number=1,Type=String,Description="Dummy">\n' % (kind, name))

    for line in rest[1:]:
        c = line.rstrip("\n").rstrip("\r").split("\t")
        if len(c) < 8:
            continue
        if c[0] not in contigs:
            add("contig", c[0])
        if c[6] != ".":
            for t in c[6].removesuffix(";").split(";"):
                if t not in ids:
                    add("FILTER", t)
        if c[7] != ".":
            for kv in c[7].removesuffix(";").split(";"):
                k = kv.split("=", 1)[0]
                if k and k not in info:
                    add("INFO", k)
        if samples and len(c) > 9 and c[8] != ".":
            for k in c[8].split(":"):
                if k not in fmt:
                    add("FORMAT", k)
    with open(dst, "w") as o:
        o.writelines(meta + added + rest)
    print(len(added))


DUMMY = re.compile(
    r'^##(contig=<ID=[^,>]*|FILTER=<ID=[^,>]*,Description="Dummy"'
    r'|(INFO|FORMAT)=<ID=[^,>]*,Number=1,Type=String,Description="Dummy"),IDX=\d+>$'
)


def bcf_parts(path):
    with open(path, "rb") as f:
        d = f.read()
    if d[:2] == b"\x1f\x8b":
        d = gzip.decompress(d)
    if d[:5] != b"BCF\2\2":
        raise SystemExit("%s: not BCF 2.2" % path)
    n = struct.unpack("<I", d[5:9])[0]
    return d[9 : 9 + n].rstrip(b"\0").decode().splitlines(), d[9 + n :]


def bcfcmp(b, m):
    bh, bb = bcf_parts(b)
    mh, mb = bcf_parts(m)
    if bb != mb:
        print("records differ")
        sys.exit(1)
    extra, i = 0, 0
    for line in mh:
        if i < len(bh) and line == bh[i]:
            i += 1
        elif DUMMY.match(line):
            extra += 1
        else:
            print("header line not in bcftools': " + line)
            sys.exit(1)
    if i < len(bh):
        print("header line missing: " + bh[i])
        sys.exit(1)
    print(extra)


if __name__ == "__main__":
    if sys.argv[1] == "drop":
        drop(sys.argv[2], sys.argv[3], sys.argv[4])
    elif sys.argv[1] == "declare":
        declare(sys.argv[2], sys.argv[3])
    elif sys.argv[1] == "bcfcmp":
        bcfcmp(sys.argv[2], sys.argv[3])
    else:
        sys.exit(__doc__)
