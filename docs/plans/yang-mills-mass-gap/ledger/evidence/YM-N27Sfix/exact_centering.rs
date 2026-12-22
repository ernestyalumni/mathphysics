//! YM-N27Sfix: exact decimal sums and the exactly centered correlator, standard library only.
//!
//! The stream files print every sum with 11 significant digits and a decimal exponent of at least -21 (addendum A1 of
//! the registration; the first version assumed -18), so every printed number is an integer multiple of 10^-31.
//! `parse_scaled` returns that integer. Sums of such integers are exact in `i128` (the largest sum is below 10^36).
//! A mean is `a / (n D)` and the G0 centered matrix element is
//!
//!     C = (n D a - b_i b_j) / (n D)^2,    D = 10^31,
//!
//! the exact numerator `n D a - b_i b_j` formed in big-integer arithmetic before any division. `ratio_to_f64` turns a
//! big integer over `den * 10^pow10` into the nearest binary64 value through a decimal expansion with a sticky digit
//! and the standard library's correctly rounded decimal-to-binary conversion.
//!
//! Self-test: `exact_selftest.rs` (`rustc --test`), which checks the rounding without division, by a cross-multiplied
//! half-ulp inequality in big-integer arithmetic.

#![allow(dead_code)]

use std::cmp::Ordering;

pub const D_DIGITS: u32 = 31;

/// Signed big integer: sign and magnitude in 32-bit limbs, least significant first, no leading zero limbs.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Big {
    neg: bool,
    mag: Vec<u32>,
}

fn trim(mut m: Vec<u32>) -> Vec<u32> {
    while m.last() == Some(&0) {
        m.pop();
    }
    m
}

fn cmp_mag(a: &[u32], b: &[u32]) -> Ordering {
    if a.len() != b.len() {
        return a.len().cmp(&b.len());
    }
    for i in (0..a.len()).rev() {
        if a[i] != b[i] {
            return a[i].cmp(&b[i]);
        }
    }
    Ordering::Equal
}

fn add_mag(a: &[u32], b: &[u32]) -> Vec<u32> {
    let (long, short) = if a.len() >= b.len() { (a, b) } else { (b, a) };
    let mut out = Vec::with_capacity(long.len() + 1);
    let mut carry = 0u64;
    for i in 0..long.len() {
        let s = long[i] as u64 + if i < short.len() { short[i] as u64 } else { 0 } + carry;
        out.push(s as u32);
        carry = s >> 32;
    }
    if carry != 0 {
        out.push(carry as u32);
    }
    out
}

/// a - b for |a| >= |b|.
fn sub_mag(a: &[u32], b: &[u32]) -> Vec<u32> {
    let mut out = Vec::with_capacity(a.len());
    let mut borrow = 0i64;
    for i in 0..a.len() {
        let mut d = a[i] as i64 - borrow - if i < b.len() { b[i] as i64 } else { 0 };
        if d < 0 {
            d += 1 << 32;
            borrow = 1;
        } else {
            borrow = 0;
        }
        out.push(d as u32);
    }
    assert!(borrow == 0, "sub_mag: first operand smaller");
    trim(out)
}

fn mul_mag(a: &[u32], b: &[u32]) -> Vec<u32> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![0u32; a.len() + b.len()];
    for i in 0..a.len() {
        let mut carry = 0u64;
        for j in 0..b.len() {
            let t = a[i] as u64 * b[j] as u64 + out[i + j] as u64 + carry;
            out[i + j] = t as u32;
            carry = t >> 32;
        }
        out[i + b.len()] = carry as u32;
    }
    trim(out)
}

fn mul_small_mag(a: &mut Vec<u32>, m: u32) {
    let mut carry = 0u64;
    for x in a.iter_mut() {
        let t = *x as u64 * m as u64 + carry;
        *x = t as u32;
        carry = t >> 32;
    }
    if carry != 0 {
        a.push(carry as u32);
    }
}

/// Quotient and remainder of a magnitude by a nonzero 64-bit divisor.
fn divmod_mag(a: &[u32], d: u64) -> (Vec<u32>, u64) {
    assert!(d != 0);
    let mut q = vec![0u32; a.len()];
    let mut r = 0u128;
    for i in (0..a.len()).rev() {
        let cur = (r << 32) | a[i] as u128;
        q[i] = (cur / d as u128) as u32;
        r = cur % d as u128;
    }
    (trim(q), r as u64)
}

fn pow10_mag(k: u32) -> Vec<u32> {
    let mut m = vec![1u32];
    for _ in 0..k / 9 {
        mul_small_mag(&mut m, 1_000_000_000);
    }
    mul_small_mag(&mut m, 10u32.pow(k % 9));
    trim(m)
}

fn decimal_digits(a: &[u32]) -> String {
    if a.is_empty() {
        return "0".to_string();
    }
    let mut chunks: Vec<u32> = Vec::new();
    let mut cur = a.to_vec();
    while !cur.is_empty() {
        let (q, r) = divmod_mag(&cur, 1_000_000_000);
        chunks.push(r as u32);
        cur = q;
    }
    let mut s = format!("{}", chunks.pop().unwrap());
    while let Some(c) = chunks.pop() {
        s.push_str(&format!("{c:09}"));
    }
    s
}

impl Big {
    pub fn zero() -> Big {
        Big { neg: false, mag: Vec::new() }
    }
    pub fn from_u128(x: u128) -> Big {
        let mut mag = vec![x as u32, (x >> 32) as u32, (x >> 64) as u32, (x >> 96) as u32];
        mag = trim(mag);
        Big { neg: false, mag }
    }
    pub fn from_i128(x: i128) -> Big {
        let mut b = Big::from_u128(x.unsigned_abs());
        b.neg = x < 0 && !b.mag.is_empty();
        b
    }
    pub fn is_zero(&self) -> bool {
        self.mag.is_empty()
    }
    pub fn abs(&self) -> Big {
        Big { neg: false, mag: self.mag.clone() }
    }
    pub fn negated(&self) -> Big {
        Big { neg: !self.neg && !self.mag.is_empty(), mag: self.mag.clone() }
    }
    pub fn add(&self, o: &Big) -> Big {
        if self.neg == o.neg {
            return Big { neg: self.neg, mag: add_mag(&self.mag, &o.mag) };
        }
        match cmp_mag(&self.mag, &o.mag) {
            Ordering::Equal => Big::zero(),
            Ordering::Greater => Big { neg: self.neg, mag: sub_mag(&self.mag, &o.mag) },
            Ordering::Less => Big { neg: o.neg, mag: sub_mag(&o.mag, &self.mag) },
        }
    }
    pub fn sub(&self, o: &Big) -> Big {
        self.add(&o.negated())
    }
    pub fn mul(&self, o: &Big) -> Big {
        let mag = mul_mag(&self.mag, &o.mag);
        Big { neg: (self.neg != o.neg) && !mag.is_empty(), mag }
    }
    /// 10^k times this number.
    pub fn times_pow10(&self, k: u32) -> Big {
        self.mul(&Big { neg: false, mag: pow10_mag(k) })
    }
    /// 2^k times this number.
    pub fn shl(&self, k: u32) -> Big {
        let mut mag = self.mag.clone();
        if mag.is_empty() {
            return Big::zero();
        }
        for _ in 0..k / 31 {
            mul_small_mag(&mut mag, 1 << 31);
        }
        mul_small_mag(&mut mag, 1u32 << (k % 31));
        Big { neg: self.neg, mag: trim(mag) }
    }
    pub fn cmp_abs(&self, o: &Big) -> Ordering {
        cmp_mag(&self.mag, &o.mag)
    }
    pub fn bit_len(&self) -> u32 {
        match self.mag.last() {
            None => 0,
            Some(&top) => 32 * (self.mag.len() as u32 - 1) + (32 - top.leading_zeros()),
        }
    }
}

/// The nearest binary64 value to `num / (den * 10^pow10)`, den > 0.
pub fn ratio_to_f64(num: &Big, den: u64, pow10: u32) -> f64 {
    assert!(den > 0);
    if num.is_zero() {
        return 0.0;
    }
    let dig_num = (num.bit_len() as f64 * 0.30103) as i64;
    let dig_den = ((64 - den.leading_zeros()) as f64 * 0.30103) as i64;
    // enough digits that the quotient carries about 44 significant digits (a binary64 needs 17)
    let m = (46 - dig_num + dig_den).max(0) as u32;
    let mut scaled = num.mag.clone();
    for _ in 0..m / 9 {
        mul_small_mag(&mut scaled, 1_000_000_000);
    }
    mul_small_mag(&mut scaled, 10u32.pow(m % 9));
    let (q, r) = divmod_mag(&scaled, den);
    let mut digits = decimal_digits(&q);
    let mut exp10 = (m + pow10) as i64;
    if r != 0 {
        // sticky digit: the truncated expansion is below the exact value, which lies strictly between it and the next
        digits.push('1');
        exp10 += 1;
    }
    let text = format!("{}{}e-{}", if num.neg { "-" } else { "" }, digits, exp10);
    text.parse::<f64>().expect("decimal expansion parses")
}

/// Mean of a sum: `a / (n D)`, nearest binary64.
pub fn mean_f64(a: i128, n: u64) -> f64 {
    ratio_to_f64(&Big::from_i128(a), n, D_DIGITS)
}

/// Exactly centered element: `(n D a - b_i b_j) / (n D)^2`, nearest binary64.
pub fn centered_f64(a: i128, n: u64, bi: i128, bj: i128) -> f64 {
    let n_d_a = Big::from_i128(a).mul(&Big::from_u128(n as u128).times_pow10(D_DIGITS));
    let numerator = n_d_a.sub(&Big::from_i128(bi).mul(&Big::from_i128(bj)));
    assert!((n as u128) * (n as u128) < (1u128 << 64), "n too large");
    ratio_to_f64(&numerator, n * n, 2 * D_DIGITS)
}

/// A stream token such as `-6.3261404873e1` as the integer `value * 10^31`; `None` if it is malformed, needs more than
/// 31 decimals, or does not fit.
pub fn parse_scaled(tok: &str) -> Option<i128> {
    let b = tok.as_bytes();
    let mut i = 0;
    let neg = match b.first()? {
        b'-' => {
            i = 1;
            true
        }
        b'+' => {
            i = 1;
            false
        }
        _ => false,
    };
    let mut mant: u128 = 0;
    let (mut digits, mut frac, mut seen_dot) = (0u32, 0i64, false);
    while i < b.len() && (b[i].is_ascii_digit() || b[i] == b'.') {
        if b[i] == b'.' {
            if seen_dot {
                return None;
            }
            seen_dot = true;
        } else {
            mant = mant.checked_mul(10)?.checked_add((b[i] - b'0') as u128)?;
            digits += 1;
            if seen_dot {
                frac += 1;
            }
        }
        i += 1;
    }
    if digits == 0 {
        return None;
    }
    let mut exp: i64 = 0;
    if i < b.len() {
        if b[i] != b'e' && b[i] != b'E' {
            return None;
        }
        exp = tok[i + 1..].parse::<i64>().ok()?;
    }
    let shift = exp - frac + D_DIGITS as i64;
    let scaled: u128 = if shift >= 0 {
        let mut x = mant;
        for _ in 0..shift {
            x = x.checked_mul(10)?;
        }
        x
    } else {
        let mut x = mant;
        for _ in 0..(-shift) {
            if x % 10 != 0 {
                return None;
            }
            x /= 10;
        }
        x
    };
    let v = i128::try_from(scaled).ok()?;
    Some(if neg { -v } else { v })
}

/// For the replay readers: the exact integer of a token, as a `Result` that mirrors the original readers' skip rule.
/// `Err(())` where the original binary64 parse also fails (the original reader skips such a line). Panics where the
/// binary64 parse succeeds but the exact parse fails or disagrees with it, which would mean the data are not of the
/// registered form.
pub fn parse_checked(tok: &str) -> Result<i128, ()> {
    let f: f64 = tok.parse().map_err(|_| ())?;
    if !f.is_finite() {
        return Err(());
    }
    let x = parse_scaled(tok).unwrap_or_else(|| panic!("exact parse fails for a token that parses as binary64: {tok:?}"));
    let back = x as f64 / 10f64.powi(D_DIGITS as i32);
    assert!((back - f).abs() <= 1e-13 * f.abs() + 1e-45, "exact parse disagrees with binary64 for {tok:?}");
    Ok(x)
}
