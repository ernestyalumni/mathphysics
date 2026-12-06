//! Scalars and the ring interface shared by every computation in this crate.
//!
//! `Q` is an exact arbitrary-precision rational. `f64` is used only by the quadrature
//! module, whose results are always compared with an exact value or carry an error bound.
use num_bigint::BigInt;
use num_rational::BigRational;
use num_traits::ToPrimitive;

pub type Q = BigRational;

pub fn q(n: i64, d: i64) -> Q {
    Q::new(BigInt::from(n), BigInt::from(d))
}

pub fn qi(n: i64) -> Q {
    Q::from_integer(BigInt::from(n))
}

pub fn qf(x: &Q) -> f64 {
    let n = x.numer().to_f64().unwrap_or(f64::NAN);
    let d = x.denom().to_f64().unwrap_or(f64::NAN);
    if n.is_finite() && d.is_finite() {
        n / d
    } else {
        x.to_f64().unwrap_or(f64::NAN)
    }
}

/// A (possibly non-commutative) ring with an action of the rationals.
pub trait Ring: Clone + Send + Sync {
    fn zero() -> Self;
    fn one() -> Self;
    fn add(&self, o: &Self) -> Self;
    fn sub(&self, o: &Self) -> Self;
    fn mul(&self, o: &Self) -> Self;
    fn neg(&self) -> Self;
    fn scale(&self, x: &Q) -> Self;
    fn is_zero(&self) -> bool;
}

impl Ring for Q {
    fn zero() -> Self {
        <Q as num_traits::Zero>::zero()
    }
    fn one() -> Self {
        <Q as num_traits::One>::one()
    }
    fn add(&self, o: &Self) -> Self {
        self + o
    }
    fn sub(&self, o: &Self) -> Self {
        self - o
    }
    fn mul(&self, o: &Self) -> Self {
        self * o
    }
    fn neg(&self) -> Self {
        -self.clone()
    }
    fn scale(&self, x: &Q) -> Self {
        self * x
    }
    fn is_zero(&self) -> bool {
        num_traits::Zero::is_zero(self)
    }
}

impl Ring for f64 {
    fn zero() -> Self {
        0.0
    }
    fn one() -> Self {
        1.0
    }
    fn add(&self, o: &Self) -> Self {
        self + o
    }
    fn sub(&self, o: &Self) -> Self {
        self - o
    }
    fn mul(&self, o: &Self) -> Self {
        self * o
    }
    fn neg(&self) -> Self {
        -self
    }
    fn scale(&self, x: &Q) -> Self {
        self * qf(x)
    }
    fn is_zero(&self) -> bool {
        *self == 0.0
    }
}

/// Truncated power series in the coupling `b`, coefficients exact.
pub fn ser_mul(a: &[Q], b: &[Q]) -> Vec<Q> {
    let k = a.len().min(b.len());
    let mut c = vec![<Q as num_traits::Zero>::zero(); k];
    for i in 0..k {
        for j in 0..(k - i) {
            c[i + j] += &a[i] * &b[j];
        }
    }
    c
}

pub fn ser_div(a: &[Q], b: &[Q]) -> Vec<Q> {
    let k = a.len().min(b.len());
    assert!(!num_traits::Zero::is_zero(&b[0]), "series division by a series with zero constant term");
    let mut c: Vec<Q> = vec![<Q as num_traits::Zero>::zero(); k];
    for n in 0..k {
        let mut s = a[n].clone();
        for j in 1..=n {
            s -= &b[j] * &c[n - j];
        }
        c[n] = s / &b[0];
    }
    c
}

pub fn ser_shift(a: &[Q], by: usize) -> Vec<Q> {
    let k = a.len();
    let mut c = vec![<Q as num_traits::Zero>::zero(); k];
    for i in 0..k {
        if i + by < k {
            c[i + by] = a[i].clone();
        }
    }
    c
}

pub fn ser_add(a: &[Q], b: &[Q]) -> Vec<Q> {
    a.iter().zip(b.iter()).map(|(x, y)| x + y).collect()
}

pub fn ser_is_zero(a: &[Q]) -> bool {
    a.iter().all(num_traits::Zero::is_zero)
}

pub fn ser_fmt(a: &[Q]) -> String {
    let parts: Vec<String> = a
        .iter()
        .enumerate()
        .map(|(i, c)| format!("[b^{}] {}", i, c))
        .collect();
    parts.join(", ")
}
