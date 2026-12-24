//! Intervals with outward rounding after every operation, and the few functions the certificate needs.
//! IEEE addition, subtraction, multiplication, division and square root are correctly rounded, so one
//! step of `next_down`/`next_up` after each of them encloses the exact result.
use std::ops::{Add, Mul, Neg, Sub};
use std::sync::LazyLock;

static INV: LazyLock<Vec<I>> =
    LazyLock::new(|| (0..4096).map(|n| if n == 0 { ZERO } else { I::pt(n as f64).recip() }).collect());

#[derive(Clone, Copy, Debug)]
pub struct I {
    pub lo: f64,
    pub hi: f64,
}

pub const ZERO: I = I { lo: 0.0, hi: 0.0 };
pub const ONE: I = I { lo: 1.0, hi: 1.0 };
/// pi lies strictly between the double nearest to it and the next larger double.
pub const PI: I = I { lo: 3.141592653589793, hi: 3.1415926535897936 };

impl I {
    #[inline]
    pub fn pt(x: f64) -> I {
        I { lo: x, hi: x }
    }
    /// Quotient of two integers below 2^53.
    pub fn ratio(p: i64, q: i64) -> I {
        assert!(q > 0 && p.abs() < 1 << 53 && q < 1 << 53);
        let x = p as f64 / q as f64;
        I { lo: x.next_down(), hi: x.next_up() }
    }
    #[inline]
    pub fn mid(self) -> f64 {
        0.5 * (self.lo + self.hi)
    }
    #[inline]
    pub fn mag(self) -> f64 {
        self.lo.abs().max(self.hi.abs())
    }
    pub fn sqrt(self) -> I {
        assert!(self.lo >= 0.0);
        let l = self.lo.sqrt().next_down();
        I { lo: l.max(0.0), hi: self.hi.sqrt().next_up() }
    }
    /// Reciprocal of a positive interval.
    pub fn recip(self) -> I {
        assert!(self.lo > 0.0);
        I { lo: (1.0 / self.hi).next_down(), hi: (1.0 / self.lo).next_up() }
    }
    /// Division by a positive integer (reciprocals up to 4095 are tabulated).
    #[inline]
    pub fn div_int(self, n: u64) -> I {
        if (n as usize) < INV.len() {
            self * INV[n as usize]
        } else {
            self * I::pt(n as f64).recip()
        }
    }
    #[inline]
    pub fn scale(self, x: f64) -> I {
        let a = self.lo * x;
        let b = self.hi * x;
        I { lo: a.min(b).next_down(), hi: a.max(b).next_up() }
    }
    pub fn sqr(self) -> I {
        let r = self * self;
        I { lo: r.lo.max(0.0), hi: r.hi }
    }
    /// e^x for |x| <= 16: x/64, Taylor polynomial of degree 12, six squarings.
    pub fn exp(self) -> I {
        assert!(self.mag() <= 16.0);
        let y = self * I::pt(1.0 / 64.0); // |y| <= 1/4 up to rounding
        let mut s = ONE;
        for k in (1..=12u64).rev() {
            s = ONE + (y * s).div_int(k);
        }
        // remainder: |y|^13/13! e^{|y|} < 4e-18
        let e = 1e-17;
        let mut r = s + I { lo: -e, hi: e };
        for _ in 0..6 {
            r = r * r;
        }
        r
    }
}

impl Add for I {
    type Output = I;
    #[inline]
    fn add(self, o: I) -> I {
        I { lo: (self.lo + o.lo).next_down(), hi: (self.hi + o.hi).next_up() }
    }
}
impl Sub for I {
    type Output = I;
    #[inline]
    fn sub(self, o: I) -> I {
        I { lo: (self.lo - o.hi).next_down(), hi: (self.hi - o.lo).next_up() }
    }
}
impl Neg for I {
    type Output = I;
    #[inline]
    fn neg(self) -> I {
        I { lo: -self.hi, hi: -self.lo }
    }
}
impl Mul for I {
    type Output = I;
    #[inline]
    fn mul(self, o: I) -> I {
        let a = self.lo * o.lo;
        let b = self.lo * o.hi;
        let c = self.hi * o.lo;
        let d = self.hi * o.hi;
        I { lo: a.min(b).min(c.min(d)).next_down(), hi: a.max(b).max(c.max(d)).next_up() }
    }
}

/// cos(pi p/q) for integers, by exact reduction to [0, pi/4] and Taylor polynomials.
pub fn cos_pi(p: i64, q: i64) -> I {
    let mut n = p.rem_euclid(2 * q); // angle n/q in [0, 2)
    if n > q {
        n = 2 * q - n; // cos(2pi - x) = cos x, now n/q in [0, 1]
    }
    let neg = 2 * n > q; // cos(pi - x) = -cos x
    if neg {
        n = q - n;
    }
    // n/q in [0, 1/2]
    let r = if 4 * n <= q { taylor(n, q, false) } else { taylor(q - 2 * n, 2 * q, true) };
    if neg {
        -r
    } else {
        r
    }
}
pub fn sin_pi(p: i64, q: i64) -> I {
    // sin(pi p/q) = cos(pi (q - 2p)/(2q))
    cos_pi(q - 2 * p, 2 * q)
}
/// cos (sine = false) or sin (sine = true) of pi n/q in [0, pi/4].
fn taylor(n: i64, q: i64, sine: bool) -> I {
    let x = PI * I::ratio(n, q);
    let z = x.sqr();
    let mut s = ONE;
    let mut k = 22u64;
    while k >= 2 {
        let f = if sine { k * (k + 1) } else { k * (k - 1) };
        s = ONE - (z * s).div_int(f);
        k -= 2;
    }
    // first omitted term below (.7854)^24/24! < 5e-27
    let e = 1e-25;
    s = s + I { lo: -e, hi: e };
    if sine {
        s * x
    } else {
        s
    }
}

/// F(z) = E exp(h.Y) on S^3 with z = |h|^2: sum_k (z/4)^k / (k! (k+1)!), for 0 <= z <= 200.
pub fn moment(z: I) -> I {
    assert!(z.lo >= 0.0 && z.hi <= 200.0);
    let q = z * I::pt(0.25);
    let mut term = ONE;
    let mut s = ONE;
    let mut k = 1u64;
    loop {
        term = (term * q).div_int(k * (k + 1));
        s = s + term;
        // ratio of later terms below 1/2: the tail is at most the last term
        if (k * (k + 1)) as f64 > 2.0 * q.hi && term.hi < 1e-20 * s.lo {
            return s + I { lo: 0.0, hi: term.hi };
        }
        k += 1;
    }
}
/// The same series at a negative argument -z, |z| <= 16 (alternating, 40 terms).
pub fn moment_negative(z: I) -> I {
    assert!(z.lo >= 0.0 && z.hi <= 16.0);
    let q = z * I::pt(0.25);
    let mut s = ONE;
    for k in (1..=40u64).rev() {
        s = ONE - (q * s).div_int(k * (k + 1));
    }
    // remainder far below 4^41/(41! 42!)
    s + I { lo: -1e-40, hi: 1e-40 }
}
/// lambda_j = 2 I_{j+1}(beta)/beta = sum_k (beta/2)^{2k+j} / (k! (k+j+1)!).
pub fn lambda(j: u64, beta: I) -> I {
    let h = beta * I::pt(0.5);
    let mut lead = ONE;
    for i in 1..=j {
        lead = (lead * h).div_int(i + 1); // h^j/(j+1)!
    }
    let q = h.sqr();
    let mut term = lead;
    let mut s = lead;
    let mut k = 1u64;
    loop {
        term = (term * q).div_int(k * (k + j + 1));
        s = s + term;
        if (k * (k + j + 1)) as f64 > 2.0 * q.hi && term.hi < 1e-20 * s.lo {
            return s + I { lo: 0.0, hi: term.hi };
        }
        k += 1;
    }
}
