//! Shared exact arithmetic for finite transfer-matrix checks.
use num_bigint::BigInt;
use num_rational::BigRational;
use num_traits::{One, Signed, ToPrimitive, Zero};

pub type Q = BigRational;
pub type IntMatrix = Vec<Vec<BigInt>>;
pub type QMatrix = Vec<Vec<Q>>;

/// Parse "3/2" or "4".
pub fn q(text: &str) -> Q {
    let (numerator, denominator) = text.split_once('/').unwrap_or((text, "1"));
    Q::new(
        numerator.trim().parse().expect("numerator"),
        denominator.trim().parse().expect("denominator"),
    )
}

pub fn integer(value: i64) -> Q {
    Q::from_integer(BigInt::from(value))
}

pub fn from_big(value: &BigInt) -> Q {
    Q::from_integer(value.clone())
}

/// Greatest common divisor. Operands of very different length first take division steps, which
/// cost the product of the two lengths; operands of comparable length go to the rational type's own
/// reduction, which measured three times faster there than division steps (and about six times
/// slower than CPython's integer gcd at 40,000 bits and above).
pub fn gcd(a: &BigInt, b: &BigInt) -> BigInt {
    let (mut x, mut y) = (a.abs(), b.abs());
    if x < y {
        std::mem::swap(&mut x, &mut y);
    }
    while !y.is_zero() && x.bits() > 2 * y.bits() {
        let remainder = &x % &y;
        x = y;
        y = remainder;
    }
    if y.is_zero() {
        return x;
    }
    let lowest_terms = Q::new(x.clone(), y);
    x / lowest_terms.numer()
}

/// The reduced fraction numerator / denominator, for a nonzero denominator.
pub fn reduced(numerator: BigInt, denominator: BigInt) -> Q {
    assert!(!denominator.is_zero());
    let divisor = gcd(&numerator, &denominator);
    let (mut n, mut d) = (numerator / &divisor, denominator / &divisor);
    if d.is_negative() {
        n = -n;
        d = -d;
    }
    Q::new_raw(n, d)
}

pub fn ratio(numerator: &BigInt, denominator: &BigInt) -> Q {
    reduced(numerator.clone(), denominator.clone())
}

pub fn power_q(base: &Q, exponent: usize) -> Q {
    Q::new_raw(base.numer().pow(exponent as u32), base.denom().pow(exponent as u32))
}

/// Least common multiple of two positive integers.
pub fn lcm(a: &BigInt, b: &BigInt) -> BigInt {
    a / gcd(a, b) * b
}

pub fn common_denominator<'a, I: IntoIterator<Item = &'a Q>>(values: I) -> BigInt {
    let mut common = BigInt::one();
    for value in values {
        common = lcm(&common, value.denom());
    }
    common
}

/// Natural logarithm of a positive integer of any length.
pub fn ln_integer(value: &BigInt) -> f64 {
    assert!(value.is_positive());
    let bits = value.bits();
    if bits <= 1000 {
        return value.to_f64().unwrap().ln();
    }
    let shift = bits - 64;
    (value >> shift).to_f64().unwrap().ln() + shift as f64 * std::f64::consts::LN_2
}

fn scale_by_power_of_two(mut value: f64, mut exponent: i64) -> f64 {
    while exponent > 0 {
        let step = exponent.min(1000);
        value *= 2f64.powi(step as i32);
        exponent -= step;
    }
    while exponent < 0 {
        let step = (-exponent).min(1000);
        value *= 2f64.powi(-(step as i32));
        exponent += step;
    }
    value
}

/// Nearest double to numerator / denominator; the integers may be very long and need not be coprime.
pub fn ratio_to_f64(numerator: &BigInt, denominator: &BigInt) -> f64 {
    if numerator.is_zero() {
        return 0.0;
    }
    let (n, d) = (numerator.abs(), denominator.abs());
    let shift = 128 + d.bits() as i64 - n.bits() as i64;
    let scaled = if shift >= 0 { (&n << shift as u64) / &d } else { &n / (&d << (-shift) as u64) };
    let magnitude = scale_by_power_of_two(scaled.to_f64().unwrap(), -shift);
    if numerator.is_negative() != denominator.is_negative() {
        -magnitude
    } else {
        magnitude
    }
}

/// Nearest double to a rational whose numerator and denominator may be very long.
pub fn to_f64(value: &Q) -> f64 {
    ratio_to_f64(value.numer(), value.denom())
}

/// Natural logarithm of a positive rational, accurate near one and for very long integers.
pub fn ln(value: &Q) -> f64 {
    assert!(value.is_positive(), "logarithm of a nonpositive rational");
    if *value > q("1/2") && *value < integer(2) {
        return to_f64(&(value - Q::one())).ln_1p();
    }
    ln_integer(value.numer()) - ln_integer(value.denom())
}

/// Natural logarithm of numerator / denominator for positive integers that need not be coprime.
pub fn ln_ratio(numerator: &BigInt, denominator: &BigInt) -> f64 {
    assert!(numerator.is_positive() && denominator.is_positive(), "logarithm of a nonpositive ratio");
    let two = BigInt::from(2);
    if &(numerator * &two) > denominator && numerator < &(denominator * &two) {
        return ratio_to_f64(&(numerator - denominator), denominator).ln_1p();
    }
    ln_integer(numerator) - ln_integer(denominator)
}

/// Sum of doubles without loss of low-order bits (Shewchuk partials).
pub fn fsum<I: IntoIterator<Item = f64>>(values: I) -> f64 {
    let mut partials: Vec<f64> = Vec::new();
    for mut x in values {
        let mut kept = 0;
        for index in 0..partials.len() {
            let mut y = partials[index];
            if x.abs() < y.abs() {
                std::mem::swap(&mut x, &mut y);
            }
            let high = x + y;
            let low = y - (high - x);
            if low != 0.0 {
                partials[kept] = low;
                kept += 1;
            }
            x = high;
        }
        partials.truncate(kept);
        partials.push(x);
    }
    partials.iter().sum()
}

fn exponent_text(exponent: i32) -> String {
    format!("e{}{:02}", if exponent < 0 { '-' } else { '+' }, exponent.abs())
}

fn strip_zeros(text: &str) -> String {
    if text.contains('.') {
        text.trim_end_matches('0').trim_end_matches('.').to_string()
    } else {
        text.to_string()
    }
}

/// Python's `format(x, ".{digits}e")`.
pub fn fmt_e(value: f64, digits: usize) -> String {
    if !value.is_finite() {
        return format!("{value}").to_lowercase();
    }
    let text = format!("{:.*e}", digits, value);
    let (mantissa, exponent) = text.split_once('e').unwrap();
    format!("{mantissa}{}", exponent_text(exponent.parse().unwrap()))
}

/// Python's `format(x, ".{digits}g")`.
pub fn fmt_g(value: f64, digits: usize) -> String {
    if value.is_nan() {
        return "nan".to_string();
    }
    if value.is_infinite() {
        return if value > 0.0 { "inf".to_string() } else { "-inf".to_string() };
    }
    if value == 0.0 {
        return if value.is_sign_negative() { "-0".to_string() } else { "0".to_string() };
    }
    let digits = digits.max(1);
    let text = format!("{:.*e}", digits - 1, value);
    let (mantissa, exponent) = text.split_once('e').unwrap();
    let exponent: i32 = exponent.parse().unwrap();
    if exponent < -4 || exponent >= digits as i32 {
        format!("{}{}", strip_zeros(mantissa), exponent_text(exponent))
    } else {
        let decimals = (digits as i32 - 1 - exponent).max(0) as usize;
        strip_zeros(&format!("{:.*}", decimals, value))
    }
}

pub fn identity(size: usize) -> IntMatrix {
    (0..size)
        .map(|i| (0..size).map(|j| if i == j { BigInt::one() } else { BigInt::zero() }).collect())
        .collect()
}

pub fn multiply(a: &IntMatrix, b: &IntMatrix) -> IntMatrix {
    let columns = b[0].len();
    a.iter()
        .map(|row| {
            (0..columns)
                .map(|j| row.iter().zip(b.iter()).map(|(x, b_row)| x * &b_row[j]).sum())
                .collect()
        })
        .collect()
}

pub fn power(a: &IntMatrix, exponent: usize) -> IntMatrix {
    let mut result = identity(a.len());
    for _ in 0..exponent {
        result = multiply(&result, a);
    }
    result
}

pub fn trace(a: &IntMatrix) -> BigInt {
    (0..a.len()).map(|i| a[i][i].clone()).sum()
}

/// Sum over u, v of a[u][v] * b[v][u].
pub fn trace_of_product(a: &IntMatrix, b: &IntMatrix) -> BigInt {
    let mut total = BigInt::zero();
    for (u, row) in a.iter().enumerate() {
        for (v, entry) in row.iter().enumerate() {
            total += entry * &b[v][u];
        }
    }
    total
}

/// Rational matrix = integers / common denominator.
pub fn to_integer_matrix(matrix: &QMatrix) -> (IntMatrix, BigInt) {
    let common = common_denominator(matrix.iter().flatten());
    let integers = matrix
        .iter()
        .map(|row| row.iter().map(|entry| (entry * from_big(&common)).to_integer()).collect())
        .collect();
    (integers, common)
}

pub fn rational_power(matrix: &QMatrix, exponent: usize) -> QMatrix {
    let (integers, common) = to_integer_matrix(matrix);
    let powered = power(&integers, exponent);
    let scale = common.pow(exponent as u32);
    powered
        .iter()
        .map(|row| row.iter().map(|entry| ratio(entry, &scale)).collect())
        .collect()
}
