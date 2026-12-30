//! `%VKX`: the record's VariantKey in hex, as bcftools 1.25 computes it
//! (`variantkey.h`, by Nicola Asuni): 5 bits of chromosome, 28 of
//! position (0-based), 31 of REF and first ALT (the bases themselves when
//! short and ACGT only, else a hash). Ported with C's integer widths, so
//! values that do not fit wrap as they do there.

/// `encode_chrom`: 1-22 by number (a `chr` prefix dropped), X 23, Y 24,
/// M or MT 25, anything else 0.
fn encode_chrom(chrom: &[u8]) -> u8 {
    let mut c = chrom;
    if c.len() > 3 && c[..3].eq_ignore_ascii_case(b"chr") {
        c = &c[3..];
    }
    if c.is_empty() {
        return 0;
    }
    if c[0].is_ascii_digit() {
        // encode_numeric_chrom, in uint8_t
        let mut v = c[0].wrapping_sub(b'0');
        for &d in &c[1..] {
            if !d.is_ascii_digit() {
                return 0;
            }
            v = v.wrapping_mul(10).wrapping_add(d - b'0');
        }
        return v;
    }
    if c.len() == 1 || (c.len() == 2 && (c[1] == b'T' || c[1] == b't')) {
        return match c[0] {
            b'X' | b'x' => 23,
            b'Y' | b'y' => 24,
            b'M' | b'm' => 25,
            _ => 0,
        };
    }
    0
}

fn encode_base(c: u8) -> u32 {
    match c {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' => 3,
        _ => 4,
    }
}

/// `encode_refalt_rev`: the lengths and two bits a base, or None for a
/// base other than ACGT.
fn encode_refalt_rev(r: &[u8], a: &[u8]) -> Option<u32> {
    let mut h: u32 = ((r.len() as u32) << 27) | ((a.len() as u32) << 23);
    let mut bitpos: u8 = 23;
    for &c in r.iter().chain(a) {
        let v = encode_base(c);
        if v > 3 {
            return None;
        }
        bitpos = bitpos.wrapping_sub(2);
        h |= v.wrapping_shl(bitpos as u32);
    }
    Some(h)
}

fn muxhash(k: u32, h: u32) -> u32 {
    let mut k = k.wrapping_mul(0xcc9e_2d51);
    k = k.rotate_left(15);
    k = k.wrapping_mul(0x1b87_3593);
    let mut h = h ^ k;
    h = h.rotate_left(13);
    h.wrapping_mul(5).wrapping_add(0xe654_6b64)
}

/// `encode_packchar` on a C `char` (signed: bytes past 127 are below 'A').
fn packchar(c: u8) -> u32 {
    let c = c as i8 as i32;
    if c < b'A' as i32 {
        27
    } else if c >= b'a' as i32 {
        (c - b'a' as i32 + 1) as u32
    } else {
        (c - b'A' as i32 + 1) as u32
    }
}

/// `pack_chars_tail` (1 to 5 characters) and `pack_chars` (6).
fn pack(s: &[u8]) -> u32 {
    let n = s.len();
    let mut h = 0u32;
    for (k, &c) in s.iter().rev().enumerate() {
        // the last character goes lowest: shift 1 + 5 * (6 - n + k)
        let shift = 1 + 5 * (6 - n + k) as u32;
        h ^= packchar(c) << shift;
    }
    h
}

fn hash32(s: &[u8]) -> u32 {
    let mut h = 0;
    let mut chunks = s.chunks_exact(6);
    for c in &mut chunks {
        h = muxhash(pack(c), h);
    }
    let rest = chunks.remainder();
    if !rest.is_empty() {
        h = muxhash(pack(rest), h);
    }
    h
}

fn encode_refalt_hash(r: &[u8], a: &[u8]) -> u32 {
    let mut h = muxhash(hash32(a), muxhash(0x3, hash32(r)));
    h ^= h >> 16;
    h = h.wrapping_mul(0x85eb_ca6b);
    h ^= h >> 13;
    h = h.wrapping_mul(0xc2b2_ae35);
    h ^= h >> 16;
    (h >> 1) | 0x1
}

fn encode_refalt(r: &[u8], a: &[u8]) -> u32 {
    if r.len() + a.len() <= 11
        && let Some(h) = encode_refalt_rev(r, a)
    {
        return h;
    }
    encode_refalt_hash(r, a)
}

/// `variantkey()`: CHROM, POS (0-based, cut to 32 bits as C passes it),
/// REF and the first ALT (empty when there is none).
pub(crate) fn variantkey(chrom: &[u8], pos0: i64, r: &[u8], a: &[u8]) -> u64 {
    let chrom = encode_chrom(chrom) as u64;
    let pos = pos0 as u32 as u64;
    chrom.wrapping_shl(59) | (pos << 31) | encode_refalt(r, a) as u64
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn keys_as_bcftools_prints_them() {
        // from bcftools 1.25: query -f '%VKX'
        assert_eq!(variantkey(b"chr1", 99, b"A", b"C"), 0x0800_0031_8888_0000);
        assert_eq!(variantkey(b"chr1", 99, b"A", b"G"), 0x0800_0031_8890_0000);
        assert_eq!(variantkey(b"chr1", 199, b"AT", b"A"), 0x0800_0063_9098_0000);
        assert_eq!(encode_chrom(b"chrX"), 23);
        assert_eq!(encode_chrom(b"MT"), 25);
        assert_eq!(encode_chrom(b"chr"), 0);
        assert_eq!(encode_chrom(b"2a"), 0);
        // a non-ACGT base goes to the hash, which sets the low bit
        assert_eq!(variantkey(b"1", 0, b"N", b"A") & 1, 1);
        assert_eq!(variantkey(b"1", 0, b"ACGTACGTACGT", b"A") & 1, 1);
    }
}
