"""Whether mmvt's BCF index is bcftools' with every offset moved by the header's growth.

usage: csishift.py B.bcf B.bcf.csi M.bcf M.bcf.csi

For BCF whose records use names missing from the input's header: bcftools writes the header it
started with, mmvt the header with the lines htslib assumed (written again at the end). The
records' BGZF blocks must be the same bytes, and M's CSI B's with every virtual offset (bin
chunks, linear offsets, the pseudo-bin's first and last offsets; not its counts) moved by the
difference in the headers' compressed lengths. Prints `same` or `DIFF` and the sizes; exit 1 on
DIFF.
"""
import sys, gzip, struct, zlib

def blocks(path):
    d = open(path, 'rb').read(); i = 0; out = []
    while i < len(d):
        bsize = struct.unpack_from('<H', d, i + 16)[0] + 1
        out.append((i, d[i:i + bsize])); i += bsize
    return d, out

def header_blocks_len(path):
    d, bl = blocks(path)
    raw = b''; 
    for off, b in bl:
        raw += zlib.decompress(b[18:-8], -15)
        if len(raw) >= 9:
            l_text = struct.unpack_from('<I', raw, 5)[0]
            if len(raw) >= 9 + l_text:
                assert len(raw) == 9 + l_text, 'header shares a block with records'
                return off + len(b), d
    raise SystemExit('no header end')

def parse(p):
    x = gzip.open(p).read(); i = 0
    assert x[:4] == b'CSI\1'; i = 4
    min_shift, depth, l_aux = struct.unpack_from('<iii', x, i); i += 12
    aux = x[i:i + l_aux]; i += l_aux
    n_ref = struct.unpack_from('<i', x, i)[0]; i += 4
    pseudo = ((1 << (3 * depth + 3)) - 1) // 7 + 1
    refs = []
    for _ in range(n_ref):
        n_bin = struct.unpack_from('<i', x, i)[0]; i += 4; bins = []
        for _ in range(n_bin):
            b, lo, nc = struct.unpack_from('<IQi', x, i); i += 16
            ch = [struct.unpack_from('<QQ', x, i + 16 * k) for k in range(nc)]; i += 16 * nc
            bins.append((b, lo, ch))
        refs.append(bins)
    rest = x[i:]
    return (min_shift, depth, aux, rest), refs, pseudo

def shifted(refs, pseudo, delta):
    out = []
    for bins in refs:
        nb = []
        for b, lo, ch in bins:
            if b == pseudo:
                nb.append((b, lo, [(ch[0][0] + (delta << 16), ch[0][1] + (delta << 16))] + ch[1:]))
            else:
                nb.append((b, lo + (delta << 16), [(s + (delta << 16), e + (delta << 16)) for s, e in ch]))
        out.append(nb)
    return out

hb, db = header_blocks_len(sys.argv[1]); hm, dm = header_blocks_len(sys.argv[3])
same_recs = db[hb:] == dm[hm:]
mb, rb, pb = parse(sys.argv[2]); mm, rm, pm = parse(sys.argv[4])
ok = same_recs and mb == mm and shifted(rb, pb, hm - hb) == rm
print('same' if ok else 'DIFF', f'records_blocks_same={same_recs} header {hb}->{hm} settings_same={mb == mm}')
sys.exit(0 if ok else 1)
