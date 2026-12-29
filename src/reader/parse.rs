//! Numbers read as htslib 1.25 reads them from VCF text (`hts_str2int`,
//! `hts_str2uint`, `hts_str2dbl` and `strtod` in textutils_internal.h and
//! vcf.c), so a value means what it means to bcftools.
//!
//! Each function takes the text from where htslib starts reading and
//! returns the value and how many bytes it read; the callers decide what
//! the bytes after it mean (INFO ignores them, FORMAT refuses them).

/// The first `c` in `s`. VCF fields are mostly a few bytes long (sample
/// columns, FORMAT and INFO values), where memchr's setup costs more than
/// it saves, so the first 32 bytes are looked at one by one.
#[inline(always)]
pub fn find(c: u8, s: &[u8]) -> Option<usize> {
    const HEAD: usize = 32;
    let head = s.len().min(HEAD);
    match s[..head].iter().position(|&b| b == c) {
        Some(i) => Some(i),
        None if s.len() > HEAD => memchr::memchr(c, &s[HEAD..]).map(|i| i + HEAD),
        None => None,
    }
}

/// htslib's `BCF_MIN_BT_INT32`: the smallest Integer a VCF can hold (the
/// eight below are BCF's missing, end-of-vector and reserved values).
pub const MIN_INT: i64 = i32::MIN as i64 + 8;
/// The largest Integer.
pub const MAX_INT: i64 = i32::MAX as i64;

/// `hts_str2int(s, &end, 64, &overflow)`: an optional sign, then digits.
/// Returns (value, bytes read, overflow). No digits after a sign reads the
/// sign alone (value 0, one byte), as htslib does; no sign and no digits
/// reads nothing.
#[inline]
pub fn str2int(s: &[u8]) -> (i64, usize, bool) {
    let (neg, mut i) = match s.first() {
        Some(b'-') => (true, 1),
        Some(b'+') => (false, 1),
        _ => (false, 0),
    };
    let limit: u64 = if neg { i64::MAX as u64 + 1 } else { i64::MAX as u64 };
    let mut n: u64 = 0;
    let mut overflow = false;
    while let Some(&c) = s.get(i) {
        let d = c.wrapping_sub(b'0');
        if d > 9 {
            break;
        }
        if !overflow {
            match n.checked_mul(10).and_then(|x| x.checked_add(d as u64)) {
                Some(x) if x <= limit => n = x,
                _ => {
                    overflow = true;
                    n = limit;
                }
            }
        }
        i += 1;
    }
    let v = if neg { (n as i64).wrapping_neg() } else { n as i64 };
    (v, i, overflow)
}

/// `hts_str2uint(s, &end, bits, &overflow)` for `bits` < 64: an optional
/// `+`, then digits.
pub fn str2uint(s: &[u8], bits: u32) -> (u64, usize, bool) {
    let limit: u64 = (1u64 << bits) - 1;
    let mut i = usize::from(s.first() == Some(&b'+'));
    let mut n: u64 = 0;
    let mut overflow = false;
    while let Some(&c) = s.get(i) {
        let d = c.wrapping_sub(b'0');
        if d > 9 {
            break;
        }
        if !overflow {
            match n.checked_mul(10).and_then(|x| x.checked_add(d as u64)) {
                Some(x) if x <= limit => n = x,
                _ => {
                    overflow = true;
                    n = limit;
                }
            }
        }
        i += 1;
    }
    (n, i, overflow)
}

/// An allele number in a GT, as `vcf_parse_format_fill5` reads it:
/// `hts_str2uint` with 506 bits, i.e. up to 152 digits into a wrapping
/// 64-bit number, then truncated to 32 bits. Returns (value, bytes read,
/// overflow).
#[inline]
pub fn gt_allele(s: &[u8]) -> (u32, usize, bool) {
    let mut i = usize::from(s.first() == Some(&b'+'));
    let mut n: u64 = 0;
    let mut fast = 152;
    while fast > 0 {
        match s.get(i) {
            Some(&c) if c.is_ascii_digit() => {
                n = n.wrapping_mul(10).wrapping_add((c - b'0') as u64);
                i += 1;
                fast -= 1;
            }
            _ => break,
        }
    }
    let mut overflow = false;
    if fast == 0 {
        // past 152 digits htslib checks against u64::MAX
        while let Some(&c) = s.get(i) {
            if !c.is_ascii_digit() {
                break;
            }
            match n.checked_mul(10).and_then(|x| x.checked_add((c - b'0') as u64)) {
                Some(x) if !overflow => n = x,
                _ => {
                    overflow = true;
                    n = u64::MAX;
                }
            }
            i += 1;
        }
    }
    (n as u32, i, overflow)
}

/// C's `isspace`.
#[inline]
fn is_space(c: u8) -> bool {
    matches!(c, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r')
}

/// Powers of ten an f64 holds exactly.
const POW10: [f64; 16] = [1e0, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9, 1e10, 1e11, 1e12, 1e13, 1e14, 1e15];

/// A plain decimal at the start of `s` (an optional `-`, digits, and an
/// optional fraction of `.` and digits; 15 digits at most, not `0x`, and
/// no exponent after it): its value and the bytes it takes, as [`strtod`]
/// reads it.
/// The digits make an integer below 2^53 and the divisor is an exact power
/// of ten, so the one rounding (the division) gives the correctly rounded
/// value, as strtod does. None for anything else, which strtod reads the
/// long way.
#[inline(always)]
pub(crate) fn plain_decimal(s: &[u8]) -> Option<(f64, usize)> {
    let neg = s.first() == Some(&b'-');
    let mut i = neg as usize;
    if s.get(i) == Some(&b'0') && matches!(s.get(i + 1), Some(b'x' | b'X')) {
        // hexadecimal
        return None;
    }
    let (mut m, mut n) = (0u64, 0usize);
    while let Some(&c) = s.get(i) {
        let d = c.wrapping_sub(b'0');
        if d > 9 {
            break;
        }
        if n == 15 {
            return None;
        }
        m = m * 10 + d as u64;
        n += 1;
        i += 1;
    }
    if n == 0 {
        return None;
    }
    let mut frac = 0;
    if s.get(i) == Some(&b'.') {
        i += 1;
        while let Some(&c) = s.get(i) {
            let d = c.wrapping_sub(b'0');
            if d > 9 {
                break;
            }
            if n == 15 {
                return None;
            }
            m = m * 10 + d as u64;
            n += 1;
            frac += 1;
            i += 1;
        }
        if frac == 0 {
            return None;
        }
    }
    if matches!(s.get(i), Some(b'e' | b'E')) {
        return None;
    }
    let v = m as f64 / POW10[frac];
    Some((if neg { -v } else { v }, i))
}

/// C's `strtod` (glibc): leading white space, a sign, then a decimal
/// number with an optional exponent, a hexadecimal one (`0x1.8p3`), `inf`,
/// `infinity` or `nan` (any case, `nan(chars)` too). Returns the value and
/// the bytes read, or None when nothing could be read. htslib's
/// `hts_str2dbl` gives the same answers (its fast path divides exact
/// integers, which rounds correctly too).
pub fn strtod(s: &[u8]) -> Option<(f64, usize)> {
    plain_decimal(s).or_else(|| strtod_long(s))
}

/// [`strtod`] for every form.
fn strtod_long(s: &[u8]) -> Option<(f64, usize)> {
    let mut i = 0;
    while i < s.len() && is_space(s[i]) {
        i += 1;
    }
    let neg = match s.get(i) {
        Some(b'-') => {
            i += 1;
            true
        }
        Some(b'+') => {
            i += 1;
            false
        }
        _ => false,
    };
    let sign = |v: f64| if neg { -v } else { v };
    let rest = &s[i..];
    if rest.len() >= 2 && rest[0] == b'0' && (rest[1] | 0x20) == b'x' {
        return Some(match hex_float(&rest[2..]) {
            Some((v, n)) => (sign(v), i + 2 + n),
            // "0x" without hex digits is the number 0, then "x"
            None => (sign(0.0), i + 1),
        });
    }
    if starts_with_ci(rest, b"inf") {
        let n = if starts_with_ci(rest, b"infinity") { 8 } else { 3 };
        return Some((sign(f64::INFINITY), i + n));
    }
    if starts_with_ci(rest, b"nan") {
        let mut n = 3;
        if rest.get(3) == Some(&b'(') {
            let mut j = 4;
            while rest.get(j).is_some_and(|c| c.is_ascii_alphanumeric() || *c == b'_') {
                j += 1;
            }
            if rest.get(j) == Some(&b')') {
                n = j + 1;
            }
        }
        return Some((sign(f64::NAN), i + n));
    }
    let start = i;
    let mut digits = 0;
    while s.get(i).is_some_and(u8::is_ascii_digit) {
        i += 1;
        digits += 1;
    }
    if s.get(i) == Some(&b'.') {
        i += 1;
        while s.get(i).is_some_and(u8::is_ascii_digit) {
            i += 1;
            digits += 1;
        }
    }
    if digits == 0 {
        return None;
    }
    if matches!(s.get(i), Some(b'e' | b'E')) {
        let mut j = i + 1;
        if matches!(s.get(j), Some(b'+' | b'-')) {
            j += 1;
        }
        let e = j;
        while s.get(j).is_some_and(u8::is_ascii_digit) {
            j += 1;
        }
        if j > e {
            i = j;
        }
    }
    // ASCII by construction; Rust's parser rounds correctly, as glibc does
    let text = std::str::from_utf8(&s[start..i]).ok()?;
    let v: f64 = match text.parse() {
        Ok(v) => v,
        // "5." and ".5" are fine for Rust; this is only for safety
        Err(_) => return None,
    };
    Some((sign(v), i))
}

fn starts_with_ci(s: &[u8], word: &[u8]) -> bool {
    s.len() >= word.len() && s[..word.len()].eq_ignore_ascii_case(word)
}

/// The digits of a hexadecimal float after `0x`: `1f`, `1.8p3`, `.8`.
fn hex_float(s: &[u8]) -> Option<(f64, usize)> {
    let hex = |c: u8| (c as char).to_digit(16);
    let mut i = 0;
    let mut mant: f64 = 0.0;
    let mut digits = 0;
    let mut exp: i64 = 0;
    while let Some(d) = s.get(i).and_then(|&c| hex(c)) {
        mant = mant * 16.0 + d as f64;
        i += 1;
        digits += 1;
    }
    if s.get(i) == Some(&b'.') {
        let mut j = i + 1;
        while let Some(d) = s.get(j).and_then(|&c| hex(c)) {
            mant = mant * 16.0 + d as f64;
            exp -= 4;
            j += 1;
            digits += 1;
        }
        if digits > 0 {
            i = j;
        }
    }
    if digits == 0 {
        return None;
    }
    if matches!(s.get(i), Some(b'p' | b'P')) {
        let mut j = i + 1;
        let neg = match s.get(j) {
            Some(b'-') => {
                j += 1;
                true
            }
            Some(b'+') => {
                j += 1;
                false
            }
            _ => false,
        };
        let e = j;
        let mut p: i64 = 0;
        while let Some(&c) = s.get(j) {
            if !c.is_ascii_digit() {
                break;
            }
            p = (p * 10 + (c - b'0') as i64).min(100_000);
            j += 1;
        }
        if j > e {
            exp += if neg { -p } else { p };
            i = j;
        }
    }
    Some((mant * 2f64.powi(exp.clamp(-100_000, 100_000) as i32), i))
}

/// `atof` (QUAL): `strtod`, 0 when nothing can be read.
pub fn atof(s: &[u8]) -> f64 {
    strtod(s).map_or(0.0, |(v, _)| v)
}

/// C's `strtol(s, &end, 10)`: leading white space, a sign, digits. Returns
/// (value, bytes read, overflow), or None without digits (where C's `end`
/// is `s` itself).
pub fn strtol(s: &[u8]) -> Option<(i64, usize, bool)> {
    let ws = s.iter().position(|&c| !is_space(c)).unwrap_or(s.len());
    let t = &s[ws..];
    let (n, used, overflow) = str2int(t);
    let sign = usize::from(matches!(t.first(), Some(b'-' | b'+')));
    (used > sign).then_some((n, ws + used, overflow))
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;

    #[test]
    fn ints_as_htslib_reads_them() {
        assert_eq!(str2int(b"007"), (7, 3, false));
        assert_eq!(str2int(b"-12x"), (-12, 3, false));
        assert_eq!(str2int(b"+5"), (5, 2, false));
        // a sign alone is read, as 0
        assert_eq!(str2int(b"-"), (0, 1, false));
        assert_eq!(str2int(b"abc"), (0, 0, false));
        assert_eq!(str2int(b" 5"), (0, 0, false));
        assert!(str2int(b"99999999999999999999").2);
        assert_eq!(str2int(b"-9223372036854775808"), (i64::MIN, 20, false));
        assert_eq!(str2uint(b"+12", 62), (12, 3, false));
        assert_eq!(str2uint(b"", 62), (0, 0, false));
        assert!(str2uint(b"4611686018427387904", 62).2);
    }

    #[test]
    fn gt_alleles_wrap_as_htslib_does() {
        assert_eq!(gt_allele(b"12/"), (12, 2, false));
        assert_eq!(gt_allele(b"+1"), (1, 2, false));
        // 2^32 truncates to 0
        assert_eq!(gt_allele(b"4294967296"), (0, 10, false));
        assert_eq!(gt_allele(b"x"), (0, 0, false));
    }

    #[test]
    fn strtod_as_glibc() {
        let f = |s: &[u8]| strtod(s);
        assert_eq!(f(b"0.5"), Some((0.5, 3)));
        assert_eq!(f(b"1e-5,"), Some((1e-5, 4)));
        assert_eq!(f(b" 1.5x"), Some((1.5, 4)));
        assert_eq!(f(b".5"), Some((0.5, 2)));
        assert_eq!(f(b"5."), Some((5.0, 2)));
        assert_eq!(f(b"1e"), Some((1.0, 1)));
        assert_eq!(f(b"1e+"), Some((1.0, 1)));
        assert_eq!(f(b"-inf"), Some((f64::NEG_INFINITY, 4)));
        assert_eq!(f(b"Infinity"), Some((f64::INFINITY, 8)));
        assert_eq!(f(b"infin"), Some((f64::INFINITY, 3)));
        assert_eq!(f(b"0x10"), Some((16.0, 4)));
        assert_eq!(f(b"0x1.8p1"), Some((3.0, 7)));
        assert_eq!(f(b"0xg"), Some((0.0, 1)));
        assert_eq!(f(b"."), None);
        assert_eq!(f(b"-"), None);
        assert_eq!(f(b""), None);
        assert_eq!(f(b"abc"), None);
        let (n, k) = f(b"-nan(x1)").unwrap();
        assert!(n.is_nan() && n.is_sign_negative() && k == 8);
        assert_eq!(f(b"1e999"), Some((f64::INFINITY, 5)));
        assert_eq!(atof(b"abc"), 0.0);
        assert_eq!(atof(b"30.50x"), 30.5);
    }

    /// Seeded random text near the plain-decimal form: signs, digit runs
    /// of 0 to 19, a point, an exponent, junk and separators after it.
    pub(crate) fn decimal_like(x: &mut u64) -> Vec<u8> {
        let mut rnd = |n: u64| {
            *x ^= *x << 13;
            *x ^= *x >> 7;
            *x ^= *x << 17;
            *x % n
        };
        let mut s = Vec::new();
        match rnd(8) {
            0 => s.push(b'-'),
            1 => s.push(b'+'),
            2 => s.push(b' '),
            _ => {}
        }
        for _ in 0..rnd(20) {
            s.push(b'0' + rnd(10) as u8);
        }
        if rnd(3) > 0 {
            s.push(b'.');
            for _ in 0..rnd(20) {
                s.push(if rnd(6) == 0 { b'0' } else { b'0' + rnd(10) as u8 });
            }
        }
        let tail: [&[u8]; 12] = [b"", b"", b"", b",", b",7", b"e5", b"E-3", b"x", b".", b":1", b"x1f", b"X.8p1"];
        s.extend_from_slice(tail[rnd(12) as usize]);
        s
    }

    /// The plain-decimal fast path of strtod reads what its long form
    /// reads (value bits and bytes), on 200,000 seeded strings.
    #[test]
    fn plain_decimals_read_as_the_long_form() {
        let mut x = 0x853c_49e6_748f_ea9bu64;
        let mut fast = 0;
        for _ in 0..200_000 {
            let s = decimal_like(&mut x);
            if let Some((v, n)) = plain_decimal(&s) {
                fast += 1;
                let (w, m) = strtod_long(&s).expect("a number");
                assert_eq!((v.to_bits(), n), (w.to_bits(), m), "{:?}", String::from_utf8_lossy(&s));
            }
        }
        assert!(fast > 40_000, "{fast} read the fast way");
        for (s, v) in [(&b"0.773774"[..], 0.773774), (b"-0", -0.0), (b"831.44", 831.44), (b"123456789012345", 123456789012345.0)] {
            assert_eq!(plain_decimal(s).map(|(v, _)| v.to_bits()), Some(f64::to_bits(v)));
        }
        assert_eq!(plain_decimal(b"-0").map(|(v, _)| v.is_sign_negative()), Some(true));
        for s in [&b"1234567890123456"[..], b"5.", b".5", b"+1", b"1e5", b"-", b"", b" 1", b"0x1"] {
            assert!(plain_decimal(s).is_none(), "{:?}", String::from_utf8_lossy(s));
        }
    }
}
