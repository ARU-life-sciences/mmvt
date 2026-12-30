"""A sorted VCF for dev/index/fuzz_diff.sh with what region_gen leaves out:
up to 3,000 sequences (many without records, some without a length, some
in the header only after the records' sequences), records long enough to
fill several BGZF blocks, stacks of records at one position, deletions and
<DEL> with END reaching past the next records, and records past the
sequence's length (but not past 2^31 - 400,000: mmvt refuses, or drops, positions BCF can't
hold). Seeded: the same seed gives the same file.

usage: python3 -I gen_many.py SEED RECORDS > OUT.vcf
"""
import random
import sys

# positions stay below this (END too): BCF holds positions up to 2^31 - 1
LIMIT = (1 << 31) - 400000


def main():
    seed, records = int(sys.argv[1]), int(sys.argv[2])
    r = random.Random(seed)
    n = r.choice([1, 2, 30, 300, 3000])
    lens = [r.choice([None, r.randrange(1, 2000), r.randrange(1000, 10**6), r.randrange(10**6, 3 * 10**8)]) for _ in range(n)]
    # a long sequence now and then: a CSI with more levels, or no tabix
    if r.random() < 0.2:
        lens[r.randrange(n)] = r.choice([1 << 29, (1 << 29) + 7, r.randrange(1 << 29, LIMIT)])
    names = [f"s{i}" if r.random() < 0.9 else f"s{i}:x" for i in range(n)]
    out = sys.stdout
    out.write("##fileformat=VCFv4.2\n")
    order = list(range(n))
    if r.random() < 0.3:
        r.shuffle(order)
    for i in order:
        if lens[i] is None:
            out.write(f"##contig=<ID={names[i]}>\n")
        else:
            out.write(f"##contig=<ID={names[i]},length={lens[i]}>\n")
    out.write('##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n')
    out.write('##INFO=<ID=XL,Number=1,Type=String,Description="Long">\n')
    out.write('##ALT=<ID=DEL,Description="Deletion">\n')
    out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    # records go to the sequences in header order (as sorted output is)
    used = sorted(r.sample(order, max(1, min(n, r.choice([1, 3, n // 2 + 1, n])))), key=order.index)
    per = max(1, records // len(used))
    for i in used:
        ln = lens[i] or r.choice([5000, 10**6])
        pos = r.randrange(1, 100)
        step = max(1, ln // per)
        for _ in range(r.randrange(1, 2 * per + 1)):
            if r.random() < 0.02:
                pos += ln // 2
            if pos > LIMIT:
                break
            ref = r.choice("ACGT")
            alt = r.choice("ACGT")
            info = "."
            k = r.random()
            if k < 0.05:
                ref = "".join(r.choice("ACGT") for _ in range(r.randrange(2, 400)))
            elif k < 0.08:
                alt = "<DEL>"
                info = f"END={pos + r.randrange(-5, 300000)}"
            elif k < 0.10:
                # a line over a BGZF block (0xff00 bytes) or several
                info = "XL=" + "A" * r.choice([1000, 65000, 65280, 70000, 200000])
            out.write(f"{names[i]}\t{pos}\t.\t{ref}\t{alt}\t.\t.\t{info}\n")
            if r.random() > 0.2:
                pos += r.randrange(0, 2 * step + 1)
    out.flush()


if __name__ == "__main__":
    main()
