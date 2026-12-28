//! Numbers as htslib writes them in VCF text: integers in decimal, and
//! floats (QUAL, `Type=Float` values) through htslib's `kputd`, which this
//! module ports line for line (htslib 1.20 to 1.24 have the same code).
//! A float goes through `f32` first, as htslib stores it.

/// Appends `n` in decimal.
#[inline]
pub fn put_int(out: &mut Vec<u8>, n: impl itoa::Integer) {
    out.extend_from_slice(itoa::Buffer::new().format(n).as_bytes());
}

/// Appends `x` as htslib writes a VCF float: 6 significant digits at most,
/// trailing zeros dropped, `%g`'s exponent form below 0.0001 and above
/// 999999.
#[inline]
pub fn put_float(out: &mut Vec<u8>, x: f32) {
    kputd(out, x as f64);
}

/// htslib's `kputd`.
pub fn kputd(out: &mut Vec<u8>, mut d: f64) {
    if d == 0.0 {
        out.extend_from_slice(if d.is_sign_negative() { b"-0" } else { b"0" });
        return;
    }
    if d < 0.0 {
        out.push(b'-');
        d = -d;
    }
    if !(0.0001..=999999.0).contains(&d) {
        // htslib lets stdio do these ("%g")
        put_g(out, d);
        return;
    }
    // 6 significant digits as an integer, and where the point goes: the
    // digits end `k` places before buf[20]
    let (scaled, k) = if d < 0.001 {
        (d * 1e9, 1)
    } else if d < 0.01 {
        (d * 1e8, 2)
    } else if d < 0.1 {
        (d * 1e7, 3)
    } else if d < 1.0 {
        (d * 1e6, 4)
    } else if d < 10.0 {
        (d * 1e5, 5)
    } else if d < 100.0 {
        (d * 1e4, 6)
    } else if d < 1000.0 {
        (d * 1e3, 7)
    } else if d < 10000.0 {
        (d * 1e2, 8)
    } else if d < 100000.0 {
        (d * 1e1, 9)
    } else {
        (d, 10)
    };
    // rint() in the default rounding mode: ties to even
    let mut i = scaled.round_ties_even() as u32;
    let mut buf = [0u8; 21];
    let mut cp: usize = 20 - k;
    for _ in 0..2 {
        cp -= 2;
        buf[cp..cp + 2].copy_from_slice(&DIG2[2 * (i % 100) as usize..][..2]);
        i /= 100;
    }
    cp -= 2;
    buf[cp..cp + 2].copy_from_slice(&DIG2[2 * (i % 100) as usize..][..2]);
    // except when it rounds up (d=0.009999999 is i=1000000)
    if i >= 100 {
        cp -= 1;
        buf[cp] = b'0' + (i / 100) as u8;
    }
    let mut p = 20 - cp;
    let mut ep;
    if p <= 10 {
        // d < 1: 0.00123 is 123, so add leading zeros and "0."
        ep = cp + 5;
        while p < 10 {
            cp -= 1;
            buf[cp] = b'0';
            p += 1;
        }
        cp -= 1;
        buf[cp] = b'.';
        cp -= 1;
        buf[cp] = b'0';
    } else {
        // 123.001 is 123001 with p == 13: move 123 down and add "."
        cp -= 1;
        let mut xp = cp;
        ep = cp + 6;
        while p > 10 {
            buf[xp] = buf[xp + 1];
            xp += 1;
            p -= 1;
        }
        buf[xp] = b'.';
    }
    // cull trailing zeros
    while buf[ep] == b'0' && ep > cp {
        ep -= 1;
    }
    // the end can be one out (7 digits when i rounded up); "123." is "123"
    if buf[ep] != 0 && buf[ep] != b'.' {
        ep += 1;
    }
    out.extend_from_slice(&buf[cp..ep]);
}

const DIG2: &[u8; 200] = b"0001020304050607080910111213141516171819\
2021222324252627282930313233343536373839\
4041424344454647484950515253545556575859\
6061626364656667686970717273747576777879\
8081828384858687888990919293949596979899";

/// C's `printf("%g", d)` for `d` > 0 (or NaN, or infinite).
fn put_g(out: &mut Vec<u8>, d: f64) {
    if d.is_nan() {
        out.extend_from_slice(if d.is_sign_negative() { b"-nan" } else { b"nan" });
        return;
    }
    if d.is_infinite() {
        out.extend_from_slice(b"inf");
        return;
    }
    // the exponent after rounding to 6 significant digits decides the form
    let e = format!("{d:.5e}");
    let (mant, exp) = e.split_once('e').expect("LowerExp has an exponent");
    let x: i32 = exp.parse().expect("LowerExp exponent");
    if (-4..6).contains(&x) {
        let s = format!("{d:.*}", (5 - x) as usize);
        out.extend_from_slice(strip_zeros(&s).as_bytes());
    } else {
        out.extend_from_slice(strip_zeros(mant).as_bytes());
        out.push(b'e');
        out.push(if x < 0 { b'-' } else { b'+' });
        let a = x.unsigned_abs();
        if a < 10 {
            out.push(b'0');
        }
        put_int(out, a);
    }
}

/// "1.50000" is "1.5", "2.00000" is "2" (`%g` drops trailing zeros).
fn strip_zeros(s: &str) -> &str {
    if s.contains('.') { s.trim_end_matches('0').trim_end_matches('.') } else { s }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn f(x: f32) -> String {
        let mut v = Vec::new();
        put_float(&mut v, x);
        String::from_utf8(v).unwrap()
    }

    #[test]
    fn floats_as_htslib_writes_them() {
        // values checked against `bcftools view` (htslib 1.24), see
        // tests/golden.rs for the end-to-end check
        let cases: &[(f32, &str)] = &[
            (0.0, "0"),
            (-0.0, "-0"),
            (1.0, "1"),
            (30.0, "30"),
            (12.345678, "12.3457"),
            (0.5, "0.5"),
            (0.1, "0.1"),
            (0.001, "0.001"),
            (0.0001, "0.0001"),
            (0.00001, "1e-05"),
            (999999.0, "999999"),
            (1000000.0, "1e+06"),
            (1234567.0, "1.23457e+06"),
            (-2.5, "-2.5"),
            (100.0, "100"),
            (99.99, "99.99"),
            (9.999999, "10"),
            (3.0e-7, "3e-07"),
            (1.0e30, "1e+30"),
        ];
        for &(x, want) in cases {
            assert_eq!(f(x), want, "{x}");
        }
    }

    #[test]
    fn integers() {
        let mut v = Vec::new();
        put_int(&mut v, -12i32);
        put_int(&mut v, 0u64);
        assert_eq!(v, b"-120");
    }
}
