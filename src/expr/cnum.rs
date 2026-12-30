//! C library behaviour the expression language depends on: `strtod` and
//! `strtol` as glibc reads numbers, x86's conversions of doubles to `int`
//! and the sign of a NaN made by an invalid operation (x86 sets it, ARM
//! does not: bcftools prints `-nan` there), and htslib's Fisher's exact
//! test.

/// C's `isspace` in the C locale.
#[inline]
pub(crate) fn is_space(c: u8) -> bool {
    matches!(c, b' ' | b'\t' | b'\n' | b'\x0b' | b'\x0c' | b'\r')
}

fn starts_ci(s: &[u8], p: &[u8]) -> bool {
    s.len() >= p.len() && s[..p.len()].eq_ignore_ascii_case(p)
}

/// glibc's `strtod`: the value, how many bytes it read (0: no number, as
/// `end == str`) and whether it set `ERANGE` (overflow, or a result too
/// small for a normal double).
pub(crate) fn strtod(s: &[u8]) -> (f64, usize, bool) {
    let n = s.len();
    let mut i = 0;
    while i < n && is_space(s[i]) {
        i += 1;
    }
    let mut neg = false;
    if i < n && (s[i] == b'+' || s[i] == b'-') {
        neg = s[i] == b'-';
        i += 1;
    }
    let sign = |v: f64| if neg { -v } else { v };
    let rest = &s[i..];
    if starts_ci(rest, b"inf") {
        let k = if starts_ci(rest, b"infinity") { 8 } else { 3 };
        return (sign(f64::INFINITY), i + k, false);
    }
    if starts_ci(rest, b"nan") {
        let mut k = 3;
        if rest.get(3) == Some(&b'(') {
            let mut j = 4;
            while j < rest.len() && (rest[j].is_ascii_alphanumeric() || rest[j] == b'_') {
                j += 1;
            }
            if rest.get(j) == Some(&b')') {
                k = j + 1;
            }
        }
        return (sign(f64::NAN), i + k, false);
    }
    if rest.len() > 2 && rest[0] == b'0' && (rest[1] | 0x20) == b'x' {
        if let Some((v, k, er)) = hex_float(&rest[2..]) {
            return (sign(v), i + 2 + k, er);
        }
        // "0x" without hex digits is the number 0, then "x..."
        return (sign(0.0), i + 1, false);
    }
    let ds = i;
    let mut digits = 0;
    let mut nonzero = false;
    while i < n && s[i].is_ascii_digit() {
        nonzero |= s[i] != b'0';
        i += 1;
        digits += 1;
    }
    let mut point = None;
    if i < n && s[i] == b'.' {
        point = Some(i);
        i += 1;
        while i < n && s[i].is_ascii_digit() {
            nonzero |= s[i] != b'0';
            i += 1;
            digits += 1;
        }
    }
    if digits == 0 {
        return (0.0, 0, false);
    }
    let mant_end = i;
    if i < n && (s[i] | 0x20) == b'e' {
        let mut j = i + 1;
        if j < n && (s[j] == b'+' || s[j] == b'-') {
            j += 1;
        }
        if j < n && s[j].is_ascii_digit() {
            while j < n && s[j].is_ascii_digit() {
                j += 1;
            }
            i = j;
        }
    }
    // Rust reads the same digits, correctly rounded as glibc does; it wants
    // a digit before an exponent, which "1.e5" lacks
    let mut text = String::with_capacity(i - ds + 1);
    for (k, &c) in s[ds..mant_end].iter().enumerate() {
        if Some(ds + k) == point && (k == 0 || ds + k + 1 == mant_end) {
            if k == 0 {
                text.push('0');
            }
            text.push('.');
            if ds + k + 1 == mant_end {
                text.push('0');
            }
            continue;
        }
        text.push(c as char);
    }
    text.push_str(std::str::from_utf8(&s[mant_end..i]).unwrap_or(""));
    let v: f64 = text.parse().unwrap_or(0.0);
    let erange = v.is_infinite() || (v == 0.0 && nonzero) || v.is_subnormal();
    (sign(v), i, erange)
}

/// The hex digits after `0x` (and an optional `p` exponent): the value,
/// bytes read, ERANGE; None without a hex digit.
fn hex_float(s: &[u8]) -> Option<(f64, usize, bool)> {
    let n = s.len();
    let hv = |c: u8| (c as char).to_digit(16);
    let mut i = 0;
    let mut mant: u64 = 0;
    let mut sticky = false;
    let mut exp: i64 = 0;
    let mut digits = 0;
    let mut sig = 0;
    let mut seen_point = false;
    while i < n {
        let c = s[i];
        if c == b'.' && !seen_point {
            seen_point = true;
            i += 1;
            continue;
        }
        let Some(d) = hv(c) else { break };
        digits += 1;
        if mant == 0 && d == 0 {
            if seen_point {
                exp -= 4;
            }
        } else if sig < 15 {
            mant = mant << 4 | d as u64;
            sig += 1;
            if seen_point {
                exp -= 4;
            }
        } else {
            sticky |= d != 0;
            if !seen_point {
                exp += 4;
            }
        }
        i += 1;
    }
    if digits == 0 {
        return None;
    }
    if i < n && (s[i] | 0x20) == b'p' {
        let mut j = i + 1;
        let mut eneg = false;
        if j < n && (s[j] == b'+' || s[j] == b'-') {
            eneg = s[j] == b'-';
            j += 1;
        }
        if j < n && s[j].is_ascii_digit() {
            let mut e: i64 = 0;
            while j < n && s[j].is_ascii_digit() {
                e = (e * 10 + (s[j] - b'0') as i64).min(1 << 40);
                j += 1;
            }
            exp += if eneg { -e } else { e };
            i = j;
        }
    }
    let m = (mant << 2) | sticky as u64;
    let mut v = m as f64;
    let mut e = exp - 2;
    while e > 0 && v.is_finite() {
        let k = e.min(1000);
        v *= 2f64.powi(k as i32);
        e -= k;
    }
    while e < 0 && v != 0.0 {
        let k = (-e).min(1000);
        v /= 2f64.powi(k as i32);
        e += k;
    }
    let erange = v.is_infinite() || (v == 0.0 && mant != 0) || v.is_subnormal();
    Some((v, i, erange))
}

/// C's `strtol(s, &end, 10)` for a 64-bit long: the value (clamped as
/// glibc clamps it) and how many bytes it read (0: no digits).
pub(crate) fn strtol(s: &[u8]) -> (i64, usize) {
    let n = s.len();
    let mut i = 0;
    while i < n && is_space(s[i]) {
        i += 1;
    }
    let mut neg = false;
    if i < n && (s[i] == b'+' || s[i] == b'-') {
        neg = s[i] == b'-';
        i += 1;
    }
    let ds = i;
    let mut v: i128 = 0;
    while i < n && s[i].is_ascii_digit() {
        v = (v * 10 + (s[i] - b'0') as i128).min(1 << 70);
        i += 1;
    }
    if i == ds {
        return (0, 0);
    }
    let v = if neg { -v } else { v };
    (v.clamp(i64::MIN as i128, i64::MAX as i128) as i64, i)
}

/// A C `int` from `long` (`int x = strtol(...)`): the low 32 bits.
#[inline]
pub(crate) fn long_to_int(v: i64) -> i32 {
    v as i32
}

/// x86's conversion of a double to `int` (`cvttsd2si`): truncated, and
/// INT_MIN for NaN and anything out of range.
#[inline]
pub(crate) fn c_int(x: f64) -> i32 {
    if x.is_nan() || x >= 2147483648.0 || x <= -2147483649.0 { i32::MIN } else { x as i32 }
}

/// A NaN made from operands that are not NaN gets the sign bit, as on x86.
#[inline]
fn x86(r: f64, a: f64, b: f64) -> f64 {
    if r.is_nan() && !a.is_nan() && !b.is_nan() { -f64::NAN } else { r }
}

#[inline]
pub(crate) fn add(a: f64, b: f64) -> f64 {
    x86(a + b, a, b)
}

#[inline]
pub(crate) fn sub(a: f64, b: f64) -> f64 {
    x86(a - b, a, b)
}

#[inline]
pub(crate) fn mul(a: f64, b: f64) -> f64 {
    x86(a * b, a, b)
}

#[inline]
pub(crate) fn div(a: f64, b: f64) -> f64 {
    x86(a / b, a, b)
}

/// `log`: glibc on x86 returns -nan for a negative argument.
#[inline]
pub(crate) fn ln(a: f64) -> f64 {
    x86(a.ln(), a, a)
}

/// `sqrt`, with x86's NaN for a negative argument.
#[inline]
pub(crate) fn sqrt(a: f64) -> f64 {
    x86(a.sqrt(), a, a)
}

unsafe extern "C" {
    // the C library's lgamma, as htslib's kfunc.c calls it
    fn lgamma(x: f64) -> f64;
}

fn c_lgamma(x: f64) -> f64 {
    // SAFETY: lgamma takes and returns a double and has no other effect
    // than setting `signgam`, which nothing here reads
    unsafe { lgamma(x) }
}

fn lbinom(n: i32, k: i32) -> f64 {
    if k == 0 || n == k {
        return 0.0;
    }
    c_lgamma(n as f64 + 1.0) - c_lgamma(k as f64 + 1.0) - c_lgamma(n.wrapping_sub(k) as f64 + 1.0)
}

fn hypergeo(n11: i32, n1_: i32, n_1: i32, n: i32) -> f64 {
    (lbinom(n1_, n11) + lbinom(n.wrapping_sub(n1_), n_1.wrapping_sub(n11)) - lbinom(n, n_1)).exp()
}

#[derive(Default)]
struct HgAcc {
    n11: i32,
    n1_: i32,
    n_1: i32,
    n: i32,
    p: f64,
}

fn hypergeo_acc(n11: i32, n1_: i32, n_1: i32, n: i32, aux: &mut HgAcc) -> f64 {
    if n1_ != 0 || n_1 != 0 || n != 0 {
        aux.n11 = n11;
        aux.n1_ = n1_;
        aux.n_1 = n_1;
        aux.n = n;
    } else {
        let d = n11.wrapping_add(aux.n).wrapping_sub(aux.n1_).wrapping_sub(aux.n_1);
        if n11 % 11 != 0 && d != 0 {
            if n11 == aux.n11.wrapping_add(1) {
                aux.p *= (aux.n1_ - aux.n11) as f64 / n11 as f64 * (aux.n_1 - aux.n11) as f64 / d as f64;
                aux.n11 = n11;
                return aux.p;
            }
            if n11 == aux.n11.wrapping_sub(1) {
                aux.p *= aux.n11 as f64 / (aux.n1_ - n11) as f64
                    * (aux.n11.wrapping_add(aux.n).wrapping_sub(aux.n1_).wrapping_sub(aux.n_1)) as f64
                    / (aux.n_1 - n11) as f64;
                aux.n11 = n11;
                return aux.p;
            }
        }
        aux.n11 = n11;
    }
    aux.p = hypergeo(aux.n11, aux.n1_, aux.n_1, aux.n);
    aux.p
}

/// htslib's `kt_fisher_exact`: the two-sided p-value.
pub(crate) fn fisher_two(n11: i32, n12: i32, n21: i32, n22: i32) -> f64 {
    let n1_ = n11.wrapping_add(n12);
    let n_1 = n11.wrapping_add(n21);
    let n = n11.wrapping_add(n12).wrapping_add(n21).wrapping_add(n22);
    let max = if n_1 < n1_ { n_1 } else { n1_ };
    let mut min = n1_.wrapping_add(n_1).wrapping_sub(n);
    if min < 0 {
        min = 0;
    }
    if min == max {
        return 1.0;
    }
    let mut aux = HgAcc::default();
    let q = hypergeo_acc(n11, n1_, n_1, n, &mut aux);
    if q == 0.0 {
        return 0.0;
    }
    let mut p = hypergeo_acc(min, 0, 0, 0, &mut aux);
    let mut left = 0.0;
    let mut i = min + 1;
    while p < 0.99999999 * q && i <= max {
        left += p;
        p = hypergeo_acc(i, 0, 0, 0, &mut aux);
        i += 1;
    }
    if p < 1.00000001 * q {
        left += p;
    }
    p = hypergeo_acc(max, 0, 0, 0, &mut aux);
    let mut right = 0.0;
    let mut j = max - 1;
    while p < 0.99999999 * q && j >= 0 {
        right += p;
        p = hypergeo_acc(j, 0, 0, 0, &mut aux);
        j -= 1;
    }
    if p < 1.00000001 * q {
        right += p;
    }
    let two = left + right;
    if two > 1.0 { 1.0 } else { two }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn strtod_reads_as_glibc() {
        assert_eq!(strtod(b"1.5x"), (1.5, 3, false));
        assert_eq!(strtod(b".5"), (0.5, 2, false));
        assert_eq!(strtod(b"1."), (1.0, 2, false));
        assert_eq!(strtod(b"1.e2"), (100.0, 4, false));
        assert_eq!(strtod(b"1e"), (1.0, 1, false));
        assert_eq!(strtod(b"1e+"), (1.0, 1, false));
        assert_eq!(strtod(b"0x10"), (16.0, 4, false));
        assert_eq!(strtod(b"0x1p3"), (8.0, 5, false));
        assert_eq!(strtod(b"0xg"), (0.0, 1, false));
        assert_eq!(strtod(b".").1, 0);
        assert_eq!(strtod(b"abc").1, 0);
        assert!(strtod(b"1e400").2);
        assert!(strtod(b"1e-400").2);
        assert_eq!(strtod(b"inf").1, 3);
        assert_eq!(strtod(b"Infinity").1, 8);
        assert!(strtod(b"nan(12)").0.is_nan());
        assert_eq!(strtod(b"nan(12)").1, 7);
        assert_eq!(strtod(b" -2"), (-2.0, 3, false));
    }

    #[test]
    fn strtol_reads_as_glibc() {
        assert_eq!(strtol(b"12a"), (12, 2));
        assert_eq!(strtol(b"a"), (0, 0));
        assert_eq!(strtol(b"-3"), (-3, 2));
        assert_eq!(strtol(b"99999999999999999999"), (i64::MAX, 20));
    }

    #[test]
    fn new_nans_are_negative_as_on_x86() {
        assert!(div(0.0, 0.0).is_sign_negative());
        assert!(sub(f64::INFINITY, f64::INFINITY).is_sign_negative());
        assert!(ln(-1.0).is_sign_negative());
        assert!(!add(f64::NAN, 1.0).is_sign_negative());
        assert_eq!(c_int(f64::NAN), i32::MIN);
        assert_eq!(c_int(3e9), i32::MIN);
        assert_eq!(c_int(-2.7), -2);
    }

    #[test]
    fn fisher_as_htslib() {
        assert_eq!(fisher_two(1, 1, 1, 1), 1.0);
        let p = fisher_two(10, 0, 0, 10);
        assert!((p - 1.0825088224469026e-05).abs() < 1e-15, "{p}");
    }
}
