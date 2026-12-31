//! Numbers read from VCF text as htslib 1.25 reads them on the way into
//! BCF: `hts_str2int`, `hts_str2uint` and `hts_str2dbl` (textutils), and
//! the C library's `strtod`/`atof` they fall back on.

/// htslib's `hts_str2int(s, &end, 64, &failed)`: the value, the bytes
/// read, and whether it overflowed (then the value is the limit). A sign
/// alone counts as read (`-` is 0, one byte), as in htslib.
pub(crate) fn str2int(s: &[u8]) -> (i64, usize, bool) {
    let mut limit: u64 = (1u64 << 63) - 1;
    let mut fast: u32 = 63 * 1000 / 3322 + 1;
    let mut i = 0;
    let neg = match s.first() {
        Some(b'-') => {
            limit += 1;
            i = 1;
            true
        }
        Some(b'+') => {
            i = 1;
            false
        }
        _ => false,
    };
    let mut n: u64 = 0;
    loop {
        fast -= 1;
        if fast == 0 {
            break;
        }
        match s.get(i) {
            Some(&c) if c.is_ascii_digit() => {
                n = n * 10 + (c - b'0') as u64;
                i += 1;
            }
            _ => break,
        }
    }
    let mut failed = false;
    if fast == 0 {
        let (ld, lm) = (limit / 10, limit % 10);
        while let Some(&c) = s.get(i).filter(|c| c.is_ascii_digit()) {
            let d = (c - b'0') as u64;
            if n < ld || (n == ld && d <= lm) {
                n = n * 10 + d;
                i += 1;
            } else {
                while s.get(i).is_some_and(u8::is_ascii_digit) {
                    i += 1;
                }
                n = limit;
                failed = true;
                break;
            }
        }
    }
    let v = if neg { (n as i64).wrapping_neg() } else { n as i64 };
    (v, i, failed)
}

/// htslib's `hts_str2uint(s, &end, bits, &failed)`. With 64 bits or more
/// the first `bits * 1000 / 3322` digits are read without an overflow
/// check, wrapping as C's unsigned arithmetic does (htslib reads GT allele
/// numbers with 506 bits).
pub(crate) fn str2uint(s: &[u8], bits: u32) -> (u64, usize, bool) {
    let limit: u64 = if bits < 64 { (1u64 << bits) - 1 } else { u64::MAX };
    let mut fast: u32 = bits * 1000 / 3322 + 1;
    let mut i = usize::from(s.first() == Some(&b'+'));
    let mut n: u64 = 0;
    loop {
        fast -= 1;
        if fast == 0 {
            break;
        }
        match s.get(i) {
            Some(&c) if c.is_ascii_digit() => {
                n = n.wrapping_mul(10).wrapping_add((c - b'0') as u64);
                i += 1;
            }
            _ => break,
        }
    }
    let mut failed = false;
    if fast == 0 {
        let (ld, lm) = (limit / 10, limit % 10);
        while let Some(&c) = s.get(i).filter(|c| c.is_ascii_digit()) {
            let d = (c - b'0') as u64;
            if n < ld || (n == ld && d <= lm) {
                n = n * 10 + d;
                i += 1;
            } else {
                while s.get(i).is_some_and(u8::is_ascii_digit) {
                    i += 1;
                }
                n = limit;
                failed = true;
                break;
            }
        }
    }
    (n, i, failed)
}

/// C's `isspace` in the C locale.
fn is_space(c: u8) -> bool {
    matches!(c, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r')
}

/// C's `strtod` (glibc, C locale): the value of the longest prefix of `s`
/// it reads, and that prefix's length (0 if none: the value is then 0).
/// htslib's `hts_str2dbl` reads the same prefix to the same value (its
/// fast path divides exact integers by exact powers of ten, so it rounds
/// as `strtod` does), and so does `atof`.
pub(crate) fn strtod(s: &[u8]) -> (f64, usize) {
    let mut i = 0;
    while i < s.len() && is_space(s[i]) {
        i += 1;
    }
    let start = i;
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
    let sign = |x: f64| if neg { -x } else { x };
    let rest = &s[i..];
    let word = |w: &[u8]| rest.get(..w.len()).is_some_and(|r| r.eq_ignore_ascii_case(w));
    if word(b"inf") {
        let n = if word(b"infinity") { 8 } else { 3 };
        return (sign(f64::INFINITY), i + n);
    }
    if word(b"nan") {
        let mut n = 3;
        if rest.get(3) == Some(&b'(') {
            let mut k = 4;
            while rest.get(k).is_some_and(|c| c.is_ascii_alphanumeric() || *c == b'_') {
                k += 1;
            }
            if rest.get(k) == Some(&b')') {
                n = k + 1;
            }
        }
        return (sign(f64::NAN), i + n);
    }
    if rest.len() >= 2 && rest[0] == b'0' && (rest[1] | 0x20) == b'x' {
        if let Some((v, n)) = hex_float(&rest[2..]) {
            return (sign(v), i + 2 + n);
        }
        // "0x" with no hex digits: just the 0
        return (sign(0.0), i + 1);
    }
    // decimal: digits [. digits] [e [sign] digits]; the significant digits
    // summed as they go (`m`, `sig` of them, `frac` after the point)
    let (mut k, mut digits, mut m, mut sig, mut frac) = (0, 0, 0u64, 0u32, 0i64);
    let add = |c: u8, m: &mut u64, sig: &mut u32| {
        if *m != 0 || c != b'0' {
            if *sig < 19 {
                *m = *m * 10 + (c - b'0') as u64;
            }
            *sig += 1;
        }
    };
    while let Some(&c) = rest.get(k).filter(|c| c.is_ascii_digit()) {
        add(c, &mut m, &mut sig);
        k += 1;
        digits += 1;
    }
    if rest.get(k) == Some(&b'.') {
        k += 1;
        while let Some(&c) = rest.get(k).filter(|c| c.is_ascii_digit()) {
            add(c, &mut m, &mut sig);
            k += 1;
            digits += 1;
            frac += 1;
        }
    }
    if digits == 0 {
        return (0.0, 0);
    }
    let mut exp = 0i64;
    if rest.get(k).is_some_and(|c| c | 0x20 == b'e') {
        let mut e = k + 1;
        let eneg = match rest.get(e) {
            Some(b'-') => {
                e += 1;
                true
            }
            Some(b'+') => {
                e += 1;
                false
            }
            _ => false,
        };
        if rest.get(e).is_some_and(u8::is_ascii_digit) {
            while let Some(&c) = rest.get(e).filter(|c| c.is_ascii_digit()) {
                exp = (exp * 10 + (c - b'0') as i64).min(1 << 20);
                e += 1;
            }
            if eneg {
                exp = -exp;
            }
            k = e;
        }
    }
    // Clinger's fast path: with the digits and the power of ten both exact
    // doubles, one correctly rounded operation gives the correctly rounded
    // value, which is what glibc's strtod and Rust's parser give
    let p = exp - frac;
    if sig <= 19 && m <= 1 << 53 && (-22..=22).contains(&p) {
        let v = if p >= 0 { m as f64 * POW10[p as usize] } else { m as f64 / POW10[(-p) as usize] };
        return (sign(v), i + k);
    }
    // Rust's parser rounds correctly, as glibc's strtod does; the scan
    // above made sure there is a digit, which is all it needs
    let text = std::str::from_utf8(&s[start..i + k]).expect("digits, signs, '.' and 'e' are ASCII");
    (text.parse().unwrap_or(0.0), i + k)
}

/// The powers of ten a double holds exactly.
const POW10: [f64; 23] = [
    1e0, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9, 1e10, 1e11, 1e12, 1e13, 1e14, 1e15, 1e16, 1e17, 1e18, 1e19, 1e20,
    1e21, 1e22,
];

/// A hexadecimal float after its `0x`: the value and the bytes read, or
/// None without a hex digit. Rounded from 64 significant bits (digits past
/// 16 only set a sticky bit), which is exact for anything a VCF holds.
fn hex_float(s: &[u8]) -> Option<(f64, usize)> {
    fn push(d: u32, frac: bool, mant: &mut u64, exp: &mut i64, sticky: &mut bool) {
        if *mant >> 60 == 0 {
            *mant = *mant << 4 | d as u64;
            if frac {
                *exp -= 4;
            }
        } else {
            *sticky |= d != 0;
            if !frac {
                *exp += 4;
            }
        }
    }
    let hex = |c: u8| (c as char).to_digit(16);
    let (mut k, mut mant, mut exp, mut any, mut sticky) = (0, 0u64, 0i64, false, false);
    while let Some(d) = s.get(k).and_then(|&c| hex(c)) {
        push(d, false, &mut mant, &mut exp, &mut sticky);
        any = true;
        k += 1;
    }
    if s.get(k) == Some(&b'.') {
        let mut j = k + 1;
        let mut frac_any = false;
        while let Some(d) = s.get(j).and_then(|&c| hex(c)) {
            push(d, true, &mut mant, &mut exp, &mut sticky);
            frac_any = true;
            j += 1;
        }
        if any || frac_any {
            k = j;
            any = true;
        }
    }
    if !any {
        return None;
    }
    if s.get(k).is_some_and(|c| c | 0x20 == b'p') {
        let mut e = k + 1;
        let neg = match s.get(e) {
            Some(b'-') => {
                e += 1;
                true
            }
            Some(b'+') => {
                e += 1;
                false
            }
            _ => false,
        };
        if s.get(e).is_some_and(u8::is_ascii_digit) {
            let mut p: i64 = 0;
            while let Some(&c) = s.get(e).filter(|c| c.is_ascii_digit()) {
                p = (p * 10 + (c - b'0') as i64).min(1 << 20);
                e += 1;
            }
            exp += if neg { -p } else { p };
            k = e;
        }
    }
    let m = mant | u64::from(sticky);
    let v = (m as f64) * 2f64.powi(exp.clamp(-2000, 2000) as i32);
    Some((v, k))
}

/// A double as C converts it to a float, with NaN made the quiet NaN of
/// its sign (as x86's conversion does).
pub(crate) fn to_f32(d: f64) -> f32 {
    if d.is_nan() {
        f32::from_bits(if d.is_sign_negative() { 0xffc0_0000 } else { 0x7fc0_0000 })
    } else {
        d as f32
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn integers_as_htslib_reads_them() {
        assert_eq!(str2int(b"12,3"), (12, 2, false));
        assert_eq!(str2int(b"-7"), (-7, 2, false));
        assert_eq!(str2int(b"-"), (0, 1, false));
        assert_eq!(str2int(b"+"), (0, 1, false));
        assert_eq!(str2int(b"x"), (0, 0, false));
        assert_eq!(str2int(b"9223372036854775807"), (i64::MAX, 19, false));
        assert_eq!(str2int(b"9223372036854775808"), (i64::MAX, 19, true));
        assert_eq!(str2int(b"-9223372036854775808"), (i64::MIN, 20, false));
        assert_eq!(str2int(b"123456789012345678901234,"), (i64::MAX, 24, true));
        assert_eq!(str2uint(b"+12", 62), (12, 3, false));
        assert_eq!(str2uint(b"4611686018427387904", 62), ((1 << 62) - 1, 19, true));
        // GT alleles wrap (506 bits): 2^32 + 1 is read, and C keeps its low 32 bits
        assert_eq!(str2uint(b"4294967297", 506).0 as u32, 1);
    }

    #[test]
    fn floats_as_strtod_reads_them() {
        let f = |s: &str| strtod(s.as_bytes());
        assert_eq!(f("0.5"), (0.5, 3));
        assert_eq!(f(" -1.5e2x"), (-150.0, 7));
        assert_eq!(f("1e"), (1.0, 1));
        assert_eq!(f("1e+"), (1.0, 1));
        assert_eq!(f(".5"), (0.5, 2));
        assert_eq!(f("5."), (5.0, 2));
        assert_eq!(f("."), (0.0, 0));
        assert_eq!(f("-"), (0.0, 0));
        assert_eq!(f("abc"), (0.0, 0));
        assert_eq!(f("Infinity"), (f64::INFINITY, 8));
        assert_eq!(f("-inf,"), (f64::NEG_INFINITY, 4));
        assert_eq!(f("0x1.8p1"), (3.0, 7));
        assert_eq!(f("0x"), (0.0, 1));
        assert_eq!(f("1e999").0, f64::INFINITY);
        let (n, k) = f("nan(12)x");
        assert!(n.is_nan() && k == 7);
        assert_eq!(to_f32(-f64::NAN).to_bits(), 0xffc0_0000);
        assert_eq!(to_f32(0.1), 0.1f32);
    }

    /// The fast path for short decimals gives the correctly rounded double
    /// Rust's parser gives, on random decimals of every shape.
    #[test]
    fn short_decimals_round_as_the_parser_does() {
        let mut seed = 0x853c_49e6_748f_ea9bu64;
        let mut rnd = |n: u64| {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed % n
        };
        for _ in 0..200_000 {
            let mut t = String::new();
            if rnd(4) == 0 {
                t.push('-');
            }
            for _ in 0..rnd(12) {
                t.push((b'0' + rnd(10) as u8) as char);
            }
            if rnd(2) == 0 {
                t.push('.');
                for _ in 0..rnd(14) {
                    t.push((b'0' + rnd(10) as u8) as char);
                }
            }
            if rnd(4) == 0 {
                t.push('e');
                if rnd(2) == 0 {
                    t.push('-');
                }
                t += &rnd(40).to_string();
            }
            let (v, used) = strtod(t.as_bytes());
            let want = if used == 0 { 0.0 } else { t[..used].parse::<f64>().unwrap() };
            assert_eq!(v.to_bits(), want.to_bits(), "{t}");
        }
    }
}
