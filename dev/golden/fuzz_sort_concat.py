"""Robustness fuzzing of mmvt sort and mmvt concat: generated VCF (gen_vcf,
--rich and --bad on alternate iterations) written as BGZF VCF, BCF and
uncompressed BCF by mmvt view, then damaged (bytes flipped, the file cut
short, BGZF block sizes and the BCF header length changed, blocks repeated
or dropped, a part's header swapped for another's), and run through `mmvt
sort` (at -m 768M and 2k, 1 and 3 threads) and `mmvt concat` (plain, -O u,
-n, --naive-force), each in 2 GiB of address space. Errors are fine; a
panic (exit 101), a signal (an allocation over the limit aborts), a run
over the time limit or a temporary directory left behind is a finding.

usage: python3 -I fuzz_sort_concat.py SEED ITERS MMVT GEN WORKDIR
  MMVT: a build with overflow checks (cargo build --profile fuzz --bin mmvt)
  GEN: target/release/examples/gen_vcf
Prints "N runs, P panics, H hangs, S signals, T temporary directories left
(I inputs)" and, for each finding, the command and the input kept in
WORKDIR/find-*; exit 1 if any.
"""
import os
import random
import resource
import shutil
import struct
import subprocess
import sys
import tempfile

seed, iters, mmvt, gen, work = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], sys.argv[4], sys.argv[5]
os.makedirs(work, exist_ok=True)
rng = random.Random(seed)
env = dict(os.environ, MM_PROGRESS="never", MM_LOG="quiet")
runs = panics = hangs = signals = left = inputs = 0


def limit():
    # 2 GiB of address space: a huge allocation aborts the run (a signal)
    # instead of only growing (the inputs are a few kB)
    resource.setrlimit(resource.RLIMIT_AS, (2 << 30, 2 << 30))


def sh(args, cwd, timeout=20):
    return subprocess.run(args, cwd=cwd, env=env, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, timeout=timeout, preexec_fn=limit)


def blocks(b):
    """BGZF blocks as (start, end), as long as the sizes make sense."""
    out, i = [], 0
    while i + 18 <= len(b) and b[i:i + 4] == b"\x1f\x8b\x08\x04":
        n = struct.unpack_from("<H", b, i + 16)[0] + 1
        out.append((i, i + n))
        i += n
    return out


def damage(b, other):
    b = bytearray(b)
    kind = rng.randrange(8)
    bl = blocks(b)
    if kind == 0 and b:  # flip bytes
        for _ in range(rng.randint(1, 8)):
            b[rng.randrange(len(b))] ^= 1 << rng.randrange(8)
    elif kind == 1 and b:  # cut short
        del b[rng.randrange(len(b)):]
    elif kind == 2 and bl:  # a block size
        s, _ = rng.choice(bl)
        struct.pack_into("<H", b, s + 16, rng.choice([0, 17, 25, 26, 27, 0xffff, rng.randrange(0x10000)]))
    elif kind == 3 and len(bl) > 1:  # a block repeated
        s, e = rng.choice(bl)
        b[e:e] = b[s:e]
    elif kind == 4 and len(bl) > 1:  # a block dropped
        s, e = rng.choice(bl[:-1])
        del b[s:e]
    elif kind == 5 and b[:5] == b"BCF\x02\x02":  # uncompressed BCF: the header length
        struct.pack_into("<I", b, 5, rng.choice([0, 1, 0xffffffff, rng.randrange(1 << 20)]))
    elif kind == 6 and other is not None:  # another file's first block (its header)
        ob = blocks(other)
        if ob and bl:
            s, e = bl[0]
            b[s:e] = other[ob[0][0]:ob[0][1]]
    elif b:  # bytes inserted
        at = rng.randrange(len(b))
        b[at:at] = bytes(rng.randrange(256) for _ in range(rng.randint(1, 40)))
    return bytes(b)


def run(args, cwd, tmp):
    global runs, panics, hangs, signals, left
    runs += 1
    bad = None
    try:
        r = sh(args, cwd)
        if r.returncode == 101 or b"panicked at" in r.stderr:
            panics += 1
            bad = "panic: " + r.stderr.decode(errors="replace").strip().splitlines()[-1][:300]
        elif r.returncode < 0:
            signals += 1
            bad = f"signal {-r.returncode}"
    except subprocess.TimeoutExpired:
        hangs += 1
        bad = "over 20 s"
    if tmp and os.listdir(tmp):
        left += 1
        bad = (bad or "") + " temporary files left"
        shutil.rmtree(tmp)
        os.makedirs(tmp)
    if bad:
        keep = os.path.join(work, f"find-{seed}-{runs}")
        shutil.copytree(cwd, keep, ignore=shutil.ignore_patterns("t"))
        print(f"{bad}\n  {' '.join(args)}\n  inputs kept in {keep}", flush=True)


for it in range(iters):
    d = tempfile.mkdtemp(dir=work, prefix=f"it{seed}-")
    flags = ["--rich"] if it % 2 else ["--bad"]
    s = rng.randrange(1 << 30)
    if sh([gen, "--seed", str(s), "--out", "g", "--records", str(rng.randint(5, 400))] + flags, d).returncode != 0:
        shutil.rmtree(d)
        continue
    g = os.path.join(d, "g")
    raw = open(os.path.join(g, "raw.vcf"), "rb").read().replace(b"\x00", b"")
    open(os.path.join(d, "in.vcf"), "wb").write(raw)
    made = []
    for name in ["a.vcf.gz", "a.bcf"]:
        if sh([mmvt, "view", "--quiet", "--no-provenance", "in.vcf", "-o", name], d).returncode == 0:
            made.append(name)
    if sh([mmvt, "view", "--quiet", "--no-provenance", "-Ou", "in.vcf", "-o", "u.bcf"], d).returncode == 0:
        made.append("u.bcf")
    if sh([mmvt, "sort", "--quiet", "--no-provenance", "-T", d + "/", "in.vcf", "-o", "s.vcf.gz"], d).returncode == 0:
        made.append("s.vcf.gz")
    shutil.rmtree(g)
    if not made:
        shutil.rmtree(d)
        continue
    tmp = os.path.join(d, "t")
    os.makedirs(tmp)
    for name in made:
        b = open(os.path.join(d, name), "rb").read()
        other = open(os.path.join(d, rng.choice(made)), "rb").read()
        ext = ".bcf" if name.endswith(".bcf") else ".vcf.gz"
        bad = "bad" + ext
        open(os.path.join(d, bad), "wb").write(damage(b, other))
        inputs += 1
        for m, j in [("768M", "1"), ("2k", "3")]:
            run([mmvt, "sort", "--quiet", "--no-provenance", "-m", m, "-j", j, "-T", tmp, bad, "-o", "o.sort" + ext], d, tmp)
        good = name
        for args in (["-j", "2", good, bad], ["-j", "1", "-Ou", bad, good], ["-n", good, bad], ["--naive-force", bad, good]):
            run([mmvt, "concat", "--quiet", "--no-provenance"] + args + ["-o", "o.cat" + ext], d, None)
    shutil.rmtree(d)

print(f"{runs} runs, {panics} panics, {hangs} hangs, {signals} signals, {left} temporary directories left ({inputs} inputs)")
sys.exit(1 if panics + hangs + signals + left else 0)
