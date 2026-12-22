//! Self-test of `exact_centering.rs`. Build and run:
//!     rustc --test -O --edition 2021 -C overflow-checks=on exact_selftest.rs -o exact_selftest && ./exact_selftest
//! It touches no stream.
mod exact_centering;
use exact_centering::*;
use std::cmp::Ordering;

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        self.0 = x;
        x
    }
}

/// Is r the nearest binary64 value to |num| / (den 10^p) up to the half-ulp inequality (no division)?
fn within_half_ulp(num: &Big, den: u64, p: u32, r: f64) -> bool {
    if r == 0.0 {
        return num.is_zero();
    }
    let bits = r.abs().to_bits();
    let exp_field = ((bits >> 52) & 0x7ff) as i64;
    assert!(exp_field != 0 && exp_field != 0x7ff, "test values are normal");
    let m = (bits & ((1u64 << 52) - 1)) | (1u64 << 52);
    let e = exp_field - 1075;
    let s = if e < 0 { (-e) as u32 + 1 } else { 1 };
    let dp = Big::from_u128(den as u128).times_pow10(p);
    let lhs_v = num.abs().shl(s);
    let rhs_v = Big::from_u128(m as u128).shl((e + s as i64) as u32).mul(&dp);
    let diff = if lhs_v.cmp_abs(&rhs_v) == Ordering::Less { rhs_v.sub(&lhs_v) } else { lhs_v.sub(&rhs_v) };
    let bound = dp.shl((e - 1 + s as i64) as u32);
    diff.cmp_abs(&bound) != Ordering::Greater
}

#[test]
fn big_arithmetic_matches_i128() {
    let mut rng = Rng(0x9e3779b97f4a7c15);
    for _ in 0..20000 {
        let a = (rng.next() >> 2) as i128 * if rng.next() & 1 == 0 { 1 } else { -1 };
        let b = (rng.next() >> 2) as i128 * if rng.next() & 1 == 0 { 1 } else { -1 };
        let c = (rng.next() >> 3) as i128 * if rng.next() & 1 == 0 { 1 } else { -1 };
        let (ba, bb, bc) = (Big::from_i128(a), Big::from_i128(b), Big::from_i128(c));
        assert_eq!(ba.mul(&bb).add(&bc), Big::from_i128(a * b + c), "a*b+c");
        assert_eq!(ba.sub(&bb), Big::from_i128(a - b), "a-b");
        assert_eq!(bc.sub(&bc), Big::zero());
    }
    // 10^k and 2^k against i128 where they fit
    assert_eq!(Big::from_i128(7).times_pow10(30), Big::from_i128(7 * 10i128.pow(30)));
    assert_eq!(Big::from_i128(-3).shl(100), Big::from_i128(-3 * (1i128 << 100)));
}

#[test]
fn parse_examples_and_consistency() {
    assert_eq!(D_DIGITS, 31);
    assert_eq!(parse_scaled("1.0000000000e0"), Some(10i128.pow(31)));
    assert_eq!(parse_scaled("-6.3261404873e1"), Some(-63_261_404_873 * 10i128.pow(22)));
    assert_eq!(parse_scaled("3.0000000000e-18"), Some(3 * 10i128.pow(13)));
    assert_eq!(parse_scaled("1.2345678901e-21"), Some(12_345_678_901));
    assert_eq!(parse_scaled("-4.6234678913e-19"), Some(-46_234_678_913 * 100));
    assert_eq!(parse_scaled("1.2345678901e-22"), None, "would need a 32nd decimal");
    assert_eq!(parse_scaled("0.0000000000e0"), Some(0));
    assert_eq!(parse_scaled("abc"), None);
    assert_eq!(parse_scaled("1.2.3e0"), None);
    let mut rng = Rng(12345);
    for _ in 0..50000 {
        let digits: Vec<u8> = (0..11).map(|_| (rng.next() % 10) as u8).collect();
        let exp = (rng.next() % 23) as i64 - 21;
        let sign = if rng.next() & 1 == 0 { "" } else { "-" };
        let tok = format!("{sign}{}.{}e{exp}", digits[0], digits[1..].iter().map(|d| d.to_string()).collect::<String>());
        let mant: i128 = digits.iter().fold(0i128, |s, &d| s * 10 + d as i128);
        let expected = (if sign == "-" { -mant } else { mant }) * 10i128.pow((exp - 10 + D_DIGITS as i64) as u32);
        assert_eq!(parse_scaled(&tok), Some(expected), "{tok}");
        assert_eq!(parse_checked(&tok), Ok(expected));
    }
}

#[test]
fn small_integer_ratios_equal_ieee_division() {
    // IEEE division is correctly rounded, so for integers below 2^53 the two must agree bit for bit.
    let mut rng = Rng(777);
    for _ in 0..200000 {
        let a = (rng.next() >> 11) as i128 * if rng.next() & 1 == 0 { 1 } else { -1 };
        let n = (rng.next() % 1_000_000 + 1) as u64;
        let got = ratio_to_f64(&Big::from_i128(a), n, 0);
        let want = a as f64 / n as f64;
        assert_eq!(got.to_bits(), want.to_bits(), "{a}/{n}");
    }
}

#[test]
fn large_ratios_are_nearest() {
    let mut rng = Rng(424242);
    for k in 0..40000u64 {
        // numerators of the size met in the replay: products of two 10^30 sums, differences of such products
        let a = ((rng.next() as u128) << 40 | rng.next() as u128) as i128 >> (k % 40) as u32;
        let b1 = ((rng.next() as u128) << 36) as i128 * if rng.next() & 1 == 0 { 1 } else { -1 };
        let b2 = ((rng.next() as u128) << 36) as i128;
        let n = rng.next() % 200_000 + 1;
        let num = Big::from_i128(a).mul(&Big::from_u128(n as u128).times_pow10(D_DIGITS)).sub(&Big::from_i128(b1).mul(&Big::from_i128(b2)));
        if num.is_zero() {
            continue;
        }
        let r = ratio_to_f64(&num, n * n, 2 * D_DIGITS);
        assert!(within_half_ulp(&num, n * n, 2 * D_DIGITS, r), "centered {a} {b1} {b2} {n} -> {r:e}");
        let r1 = ratio_to_f64(&Big::from_i128(a), n, D_DIGITS);
        if a != 0 {
            assert!(within_half_ulp(&Big::from_i128(a), n, D_DIGITS, r1), "mean {a} {n} -> {r1:e}");
        }
        assert_eq!(centered_f64(a, n, b1, b2), r);
        assert_eq!(mean_f64(a, n), r1);
    }
}

#[test]
fn exact_dyadic_cases() {
    let d = 10i128.pow(D_DIGITS);
    assert_eq!(mean_f64(3 * d, 4), 0.75);
    assert_eq!(mean_f64(-3 * d, 4), -0.75);
    // every measurement x = 0.5 with vacuum y = 0.25: C = x - y^2 = 0.4375, exactly representable
    for n in [1u64, 7, 600, 59_200] {
        let a = (n as i128) * d / 2;
        let b = (n as i128) * d / 4;
        assert_eq!(centered_f64(a, n, b, b), 0.4375, "n = {n}");
    }
    // an exactly zero numerator
    let n = 10u64;
    assert_eq!(centered_f64((n as i128) * d, n, (n as i128) * d, (n as i128) * d), 0.0);
}

#[test]
fn cancellation_example_is_exact() {
    // a near-cancelling pair: x = 1 + 3e-9 on average, vacuum y = 1 + 1e-9. The exact C is x - y^2 = 1 + 3e-9 - 1 - 2e-9 - 1e-18.
    let d = 10i128.pow(D_DIGITS);
    let n = 600u64;
    let a = (n as i128) * (d + 3 * d / 1_000_000_000);
    let b = (n as i128) * (d + d / 1_000_000_000);
    let exact = centered_f64(a, n, b, b);
    // 3e-9 - 2e-9 - 1e-18 = 1e-9 - 1e-18
    assert!((exact - (1e-9 - 1e-18)).abs() < 1e-24, "{exact:e}");
}
