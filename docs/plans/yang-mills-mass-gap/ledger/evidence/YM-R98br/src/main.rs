//! YM-R98br: independent check of the YM-R98b column obstruction.
//!
//! The methods deliberately differ from those of the author's Python certificate:
//!  * Bessel ratios r_j = I_j/I_{j-1} come from the backward continued fraction
//!    r_j = x/(2j + x r_{j+1}), started from the termwise series bound
//!    0 < r_{D+1} <= x/(2(D+1)), in outward-rounded rational intervals;
//!  * the character series for J and c_n is closed by an absolute geometric tail,
//!    not by the alternating-series remainder;
//!  * pi comes from Euler's formula pi = 4 atan(1/2) + 4 atan(1/3);
//!  * c_0 is checked against an exact power-series identity (Beta integral) and
//!    c_1 against the closed convolution formula Z(|s 1 + t u|)/(Z(s) Z(t));
//!    neither uses the character expansion;
//!  * the exhibited exterior is built on actual periodic cubic slices, L = 2..6,
//!    in exact Hurwitz-quaternion arithmetic, with the canceling triple
//!    1, (-1+i+j+k)/2, (-1-i-j-k)/2 in place of the cube roots of unity, and the
//!    staple field is compared with the full slice action computed plaquette by
//!    plaquette in the standard orientation.
//!
//! Single thread, standard output only.

use num_bigint::BigInt;
use num_rational::{BigRational, Rational64};
use num_traits::{One, Signed, ToPrimitive};
use std::collections::{HashMap, HashSet};

type Q = BigRational;
const BITS: usize = 320;

fn qi(n: i64) -> Q {
    Q::from_integer(BigInt::from(n))
}
fn qf(n: i64, d: i64) -> Q {
    Q::new(BigInt::from(n), BigInt::from(d))
}
fn scale() -> Q {
    Q::from_integer(BigInt::one() << BITS)
}
fn round_down(x: &Q) -> Q {
    let s = scale();
    (x * &s).floor() / s
}
fn round_up(x: &Q) -> Q {
    let s = scale();
    (x * &s).ceil() / s
}

// ---------------------------------------------------------------------------
// Outward-rounded rational intervals.

#[derive(Clone, Debug)]
struct Iv {
    lo: Q,
    hi: Q,
}

impl Iv {
    fn new(lo: Q, hi: Q) -> Iv {
        assert!(lo <= hi, "inverted interval");
        Iv { lo: round_down(&lo), hi: round_up(&hi) }
    }
    fn exact(x: Q) -> Iv {
        Iv { lo: x.clone(), hi: x }
    }
    fn add(&self, o: &Iv) -> Iv {
        Iv::new(&self.lo + &o.lo, &self.hi + &o.hi)
    }
    fn sub(&self, o: &Iv) -> Iv {
        Iv::new(&self.lo - &o.hi, &self.hi - &o.lo)
    }
    fn mul(&self, o: &Iv) -> Iv {
        let c = [
            &self.lo * &o.lo,
            &self.lo * &o.hi,
            &self.hi * &o.lo,
            &self.hi * &o.hi,
        ];
        let lo = c.iter().min().unwrap().clone();
        let hi = c.iter().max().unwrap().clone();
        Iv::new(lo, hi)
    }
    fn recip(&self) -> Iv {
        assert!(self.lo.is_positive() || self.hi.is_negative());
        Iv::new(qi(1) / &self.hi, qi(1) / &self.lo)
    }
    fn div(&self, o: &Iv) -> Iv {
        self.mul(&o.recip())
    }
    fn widen(&self, e: &Q) -> Iv {
        assert!(!e.is_negative());
        Iv::new(&self.lo - e, &self.hi + e)
    }
    fn mid_f64(&self) -> f64 {
        ((&self.lo + &self.hi) / qi(2)).to_f64().unwrap()
    }
}

fn fixed(v: &BigInt, digits: u32) -> String {
    let neg = v.is_negative();
    let mut s = v.abs().to_string();
    while s.len() <= digits as usize {
        s.insert(0, '0');
    }
    let p = s.len() - digits as usize;
    format!("{}{}.{}", if neg { "-" } else { "" }, &s[..p], &s[p..])
}

fn show(iv: &Iv, digits: u32) -> String {
    let t = Q::from_integer(BigInt::from(10).pow(digits));
    let lo = (&iv.lo * &t).floor().to_integer();
    let hi = (&iv.hi * &t).ceil().to_integer();
    format!("[{}, {}]", fixed(&lo, digits), fixed(&hi, digits))
}

fn show_q(x: &Q) -> String {
    format!("{}/{}", x.numer(), x.denom())
}

// ---------------------------------------------------------------------------
// Bessel ratios by the backward continued fraction.
//
// I_{j-1}(x) - I_{j+1}(x) = (2j/x) I_j(x) gives r_j = x/(2j + x r_{j+1}),
// a decreasing function of r_{j+1}. Termwise comparison of the power series
// gives 0 < r_j <= x/(2j) for every j >= 1.

fn bessel_ratios(x: &Q, jmax: usize) -> Vec<Iv> {
    let xf = x.to_f64().unwrap();
    let depth = jmax.max((3.0 * xf).ceil() as usize) + 40;
    let mut r = Iv::new(qi(0), x / qi(2 * (depth as i64 + 1)));
    let mut out = vec![Iv::exact(qi(0)); jmax + 1];
    for j in (1..=depth).rev() {
        let tj = qi(2 * j as i64);
        let lo = x / (&tj + x * &r.hi);
        let hi_rec = x / (&tj + x * &r.lo);
        let hi_pri = x / &tj;
        let hi = if hi_rec < hi_pri { hi_rec } else { hi_pri };
        r = Iv::new(lo, hi);
        if j <= jmax {
            out[j] = r.clone();
        }
    }
    out
}

/// alpha_d(x) = I_d(x)/I_1(x) for d = 1..=dmax (index 0 unused).
fn alphas(x: &Q, dmax: usize) -> Vec<Iv> {
    let r = bessel_ratios(x, dmax);
    let mut a = vec![Iv::exact(qi(1)); dmax + 1];
    for d in 2..=dmax {
        a[d] = a[d - 1].mul(&r[d]);
    }
    a
}

// ---------------------------------------------------------------------------
// pi by Euler's arctangent formula.

fn atan_inv(q: i64, n: usize) -> Iv {
    assert!(n % 2 == 0);
    let qb = BigInt::from(q);
    let mut s = qi(0);
    for k in 0..n {
        let den = BigInt::from(2 * k as i64 + 1) * qb.pow((2 * k + 1) as u32);
        let term = Q::new(BigInt::one(), den);
        if k % 2 == 0 {
            s += term;
        } else {
            s -= term;
        }
    }
    let next = Q::new(
        BigInt::one(),
        BigInt::from(2 * n as i64 + 1) * qb.pow((2 * n + 1) as u32),
    );
    Iv { lo: s.clone(), hi: s + next }
}

fn pi_iv() -> Iv {
    Iv::exact(qi(4)).mul(&atan_inv(2, 120).add(&atan_inv(3, 80)))
}

// ---------------------------------------------------------------------------
// The character series of YM-R98b, rederived in the review:
//   c_n = (4/pi) sum_{d even} (-1)^{d/2-1} d^2/(d^2-1) alpha_d(s) alpha_d(t)^|n|,
//   J   = 12 sum_n c_n
//       = (48/pi) sum_{d even} (-1)^{d/2-1} d^2/(d^2-1) alpha_d(s) (1+alpha_d(t))/(1-alpha_d(t)).
// Tail beyond dmax (even): alpha_d(s) <= alpha_dmax(s) q^(d-dmax), q = s/(2(dmax+1)),
// d^2/(d^2-1) <= 4/3, alpha_d(t) <= alpha_2(t).

fn tail_q2(s: &Q, dmax: usize) -> Q {
    let q = s / qi(2 * (dmax as i64 + 1));
    assert!(q < qi(1));
    let q2 = &q * &q;
    &q2 / (qi(1) - &q2)
}

fn prefactor(d: usize) -> Iv {
    let dd = (d * d) as i64;
    Iv::exact(qf(dd, dd - 1))
}

fn row_from(a_s: &[Iv], a_t: &[Iv], s: &Q, dmax: usize, pi: &Iv) -> Iv {
    assert!(dmax % 2 == 0);
    let one = Iv::exact(qi(1));
    let mut sum = Iv::exact(qi(0));
    for d in (2..=dmax).step_by(2) {
        let k = one.add(&a_t[d]).div(&one.sub(&a_t[d]));
        let term = prefactor(d).mul(&a_s[d]).mul(&k);
        sum = if (d / 2) % 2 == 1 { sum.add(&term) } else { sum.sub(&term) };
    }
    let k2 = one.add(&a_t[2]).div(&one.sub(&a_t[2]));
    let tail = qf(4, 3) * &a_s[dmax].hi * &k2.hi * tail_q2(s, dmax);
    Iv::exact(qi(48)).mul(&sum.widen(&tail)).div(pi)
}

fn row_j(s: &Q, t: &Q, dmax: usize, pi: &Iv) -> Iv {
    let a_s = alphas(s, dmax);
    let a_t = if s == t { a_s.clone() } else { alphas(t, dmax) };
    row_from(&a_s, &a_t, s, dmax, pi)
}

fn c_n_from(a_s: &[Iv], a_t: &[Iv], s: &Q, n: usize, dmax: usize, pi: &Iv) -> Iv {
    let mut sum = Iv::exact(qi(0));
    for d in (2..=dmax).step_by(2) {
        let mut p = Iv::exact(qi(1));
        for _ in 0..n {
            p = p.mul(&a_t[d]);
        }
        let term = prefactor(d).mul(&a_s[d]).mul(&p);
        sum = if (d / 2) % 2 == 1 { sum.add(&term) } else { sum.sub(&term) };
    }
    let tail = qf(4, 3) * &a_s[dmax].hi * tail_q2(s, dmax);
    Iv::exact(qi(4)).mul(&sum.widen(&tail)).div(pi)
}

/// c_0 .. c_nmax with the powers alpha_d(t)^n updated incrementally.
fn c_seq(a_s: &[Iv], a_t: &[Iv], s: &Q, nmax: usize, dmax: usize, pi: &Iv) -> Vec<Iv> {
    let tail = qf(4, 3) * &a_s[dmax].hi * tail_q2(s, dmax);
    let four_over_pi = Iv::exact(qi(4)).div(pi);
    let base: Vec<Iv> = (0..=dmax)
        .map(|d| if d >= 2 && d % 2 == 0 { prefactor(d).mul(&a_s[d]) } else { Iv::exact(qi(0)) })
        .collect();
    let mut pows: Vec<Iv> = (0..=dmax).map(|_| Iv::exact(qi(1))).collect();
    let mut out = Vec::with_capacity(nmax + 1);
    for _ in 0..=nmax {
        let mut sum = Iv::exact(qi(0));
        for d in (2..=dmax).step_by(2) {
            let term = base[d].mul(&pows[d]);
            sum = if (d / 2) % 2 == 1 { sum.add(&term) } else { sum.sub(&term) };
        }
        out.push(four_over_pi.mul(&sum.widen(&tail)));
        for d in (2..=dmax).step_by(2) {
            pows[d] = pows[d].mul(&a_t[d]);
        }
    }
    out
}

// ---------------------------------------------------------------------------
// Independent routes to c_0 and c_1.

fn factorial(n: i64) -> BigInt {
    let mut f = BigInt::one();
    for k in 2..=n {
        f *= BigInt::from(k);
    }
    f
}

fn double_factorial(n: i64) -> BigInt {
    let mut f = BigInt::one();
    let mut k = n;
    while k > 1 {
        f *= BigInt::from(k);
        k -= 2;
    }
    f
}

fn binomial(n: i64, k: i64) -> BigInt {
    factorial(n) / (factorial(k) * factorial(n - k))
}

/// Exact coefficient identity behind c_0 = L_1(s)/I_1(s):
///   2/((2m+1)!!(2m+3)!!) = 4 sum_{d=2,4,..,2m+2} (-1)^{d/2-1} d^2/(d^2-1)
///                            / (2^{2m+2} (m+1-d/2)! (m+1+d/2)!)
/// for every m >= 0 (coefficient of s^{2m+2} in pi c_0 I_1(s)).
fn struve_identity(mmax: i64) -> i64 {
    let mut checked = 0;
    for m in 0..=mmax {
        let lhs = Q::new(
            BigInt::from(2),
            double_factorial(2 * m + 1) * double_factorial(2 * m + 3),
        );
        let mut rhs = qi(0);
        let mut d = 2;
        while d <= 2 * m + 2 {
            let k = m + 1 - d / 2;
            let num = BigInt::from(4 * d * d);
            let den = BigInt::from(d * d - 1)
                * (BigInt::one() << (2 * m + 2) as usize)
                * factorial(k)
                * factorial(k + d);
            let term = Q::new(num, den);
            if (d / 2) % 2 == 1 {
                rhs += term;
            } else {
                rhs -= term;
            }
            d += 2;
        }
        assert!(lhs == rhs, "coefficient identity fails at m = {}", m);
        checked += 1;
    }
    checked
}

/// Z(r) = 2 I_1(r)/r = sum_j (r^2/4)^j/(j!(j+1)!), as a function of r^2.
fn z_of_r2(r2: &Q, terms: i64) -> Iv {
    let quarter = r2 / qi(4);
    let mut sum = qi(0);
    let mut term = qi(1);
    for j in 0..terms {
        sum += &term;
        term = &term * &quarter / qi((j + 1) * (j + 2));
    }
    let rho = &quarter / qi((terms + 1) * (terms + 2));
    assert!(rho < qi(1));
    let tail = &term / (qi(1) - rho);
    Iv::new(sum.clone(), sum + tail)
}

/// c_0 from the Beta-integral series
///   c_0 = 4/(pi Z(s)) sum_m s^{2m+1}/((2m+1)!!(2m+3)!!).
fn c0_beta(s: &Q, pi: &Iv) -> Iv {
    let terms = 60;
    let mut sum = qi(0);
    let mut last = qi(0);
    for m in 0..terms {
        let t = Q::new(
            s.numer().pow((2 * m + 1) as u32),
            s.denom().pow((2 * m + 1) as u32)
                * double_factorial(2 * m + 1)
                * double_factorial(2 * m + 3),
        );
        sum += &t;
        last = t;
    }
    // ratio of consecutive terms is s^2/((2m+3)(2m+5)), decreasing in m.
    let rho = s * s / qi((2 * terms + 1) * (2 * terms + 3));
    assert!(rho < qi(1));
    let tail = &last * &rho / (qi(1) - &rho);
    let series = Iv::new(sum.clone(), sum + tail);
    let z = z_of_r2(&(s * s), 60);
    Iv::exact(qi(4)).mul(&series).div(&pi.mul(&z))
}

/// c_1 from the closed convolution density Z(sqrt(s^2+t^2+2st x))/(Z(s)Z(t)):
///   c_1 = 2/(pi Z(s) Z(t)) sum_j P_j/(4^j j!(j+1)!),
///   P_j = int_{-1}^{1} sgn(x) sqrt(1-x^2) (a+bx)^j dx, a = s^2+t^2, b = 2st,
///       = sum_{k odd} C(j,k) a^{j-k} b^k 2 M_k,  M_{2m+1} = m! 2^m/(2m+3)!!.
/// |P_j| <= (pi/2)(s+t)^{2j} <= 2 (s+t)^{2j} bounds the tail.
fn c1_closed(s: &Q, t: &Q, pi: &Iv) -> Iv {
    let a = s * s + t * t;
    let b = qi(2) * s * t;
    let terms: i64 = 70;
    let mut sum = qi(0);
    for j in 0..terms {
        let mut p = qi(0);
        let mut k = 1;
        while k <= j {
            let m = (k - 1) / 2;
            let mk = Q::new(
                factorial(m) * (BigInt::one() << m as usize),
                double_factorial(2 * m + 3),
            );
            let mut ap = qi(1);
            for _ in 0..(j - k) {
                ap *= &a;
            }
            let mut bp = qi(1);
            for _ in 0..k {
                bp *= &b;
            }
            p += Q::from_integer(binomial(j, k)) * ap * bp * qi(2) * mk;
            k += 2;
        }
        let den = (BigInt::one() << (2 * j) as usize) * factorial(j) * factorial(j + 1);
        sum += p / Q::from_integer(den);
    }
    let w = (s + t) * (s + t) / qi(4);
    let mut lead = qi(1);
    for j in 0..terms {
        lead = &lead * &w / qi((j + 1) * (j + 1));
        let _ = j;
    }
    // lead now bounds w^N/(N!)^2 >= w^N/(N!(N+1)!); geometric ratio below.
    let rho = &w / qi((terms + 1) * (terms + 2));
    assert!(rho < qi(1));
    let tail = qi(2) * &lead / (qi(1) - rho);
    let series = Iv::exact(sum).widen(&tail);
    let zs = z_of_r2(&(s * s), 60);
    let zt = z_of_r2(&(t * t), 60);
    Iv::exact(qi(2)).mul(&series).div(&pi.mul(&zs).mul(&zt))
}

// ---------------------------------------------------------------------------
// Exact Hurwitz-quaternion lattice check of the exhibited exterior.

type R = Rational64;

#[derive(Clone, Copy, PartialEq, Eq, Debug, Hash)]
struct Quat([R; 4]);

fn r(n: i64, d: i64) -> R {
    R::new(n, d)
}

impl Quat {
    fn one() -> Quat {
        Quat([r(1, 1), r(0, 1), r(0, 1), r(0, 1)])
    }
    fn zero() -> Quat {
        Quat([r(0, 1); 4])
    }
    fn mul(&self, o: &Quat) -> Quat {
        let (a, b) = (self.0, o.0);
        Quat([
            a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3],
            a[0] * b[1] + a[1] * b[0] + a[2] * b[3] - a[3] * b[2],
            a[0] * b[2] - a[1] * b[3] + a[2] * b[0] + a[3] * b[1],
            a[0] * b[3] + a[1] * b[2] - a[2] * b[1] + a[3] * b[0],
        ])
    }
    fn conj(&self) -> Quat {
        let a = self.0;
        Quat([a[0], -a[1], -a[2], -a[3]])
    }
    fn neg(&self) -> Quat {
        let a = self.0;
        Quat([-a[0], -a[1], -a[2], -a[3]])
    }
    fn add(&self, o: &Quat) -> Quat {
        let (a, b) = (self.0, o.0);
        Quat([a[0] + b[0], a[1] + b[1], a[2] + b[2], a[3] + b[3]])
    }
    fn sub(&self, o: &Quat) -> Quat {
        self.add(&o.neg())
    }
    fn dot(&self, o: &Quat) -> R {
        let (a, b) = (self.0, o.0);
        a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3]
    }
    fn re(&self) -> R {
        self.0[0]
    }
}

fn hurwitz_units() -> Vec<Quat> {
    let mut v = Vec::new();
    for i in 0..4 {
        for s in [1, -1] {
            let mut c = [r(0, 1); 4];
            c[i] = r(s, 1);
            v.push(Quat(c));
        }
    }
    for mask in 0..16 {
        let mut c = [r(0, 1); 4];
        for (i, ci) in c.iter_mut().enumerate() {
            *ci = if mask & (1 << i) == 0 { r(1, 2) } else { r(-1, 2) };
        }
        v.push(Quat(c));
    }
    for q in &v {
        assert!(q.dot(q) == r(1, 1));
    }
    v
}

#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
struct Link {
    site: [i64; 3],
    axis: usize,
}

fn shift(site: [i64; 3], axis: usize, d: i64, l: i64) -> [i64; 3] {
    let mut s = site;
    s[axis] = (s[axis] + d).rem_euclid(l);
    s
}

#[derive(Clone)]
struct Slice {
    l: i64,
    u: HashMap<Link, Quat>,
}

impl Slice {
    fn background(l: i64, salt: i64, units: &[Quat]) -> Slice {
        let mut u = HashMap::new();
        for x in 0..l {
            for y in 0..l {
                for z in 0..l {
                    for axis in 0..3 {
                        let h = (7 * x + 11 * y + 13 * z + 17 * axis as i64 + 5 * salt + 3)
                            .rem_euclid(24) as usize;
                        u.insert(Link { site: [x, y, z], axis }, units[h]);
                    }
                }
            }
        }
        Slice { l, u }
    }
    fn get(&self, k: &Link) -> Quat {
        self.u[k]
    }
    fn links_of_plaquette(&self, x: [i64; 3], a: usize, b: usize) -> [Link; 4] {
        let l = self.l;
        [
            Link { site: x, axis: a },
            Link { site: shift(x, a, 1, l), axis: b },
            Link { site: shift(x, b, 1, l), axis: a },
            Link { site: x, axis: b },
        ]
    }
    /// Standard orientation U(x,a) U(x+a,b) U(x+b,a)^-1 U(x,b)^-1.
    fn plaquette(&self, x: [i64; 3], a: usize, b: usize) -> Quat {
        let k = self.links_of_plaquette(x, a, b);
        self.get(&k[0])
            .mul(&self.get(&k[1]))
            .mul(&self.get(&k[2]).conj())
            .mul(&self.get(&k[3]).conj())
    }
    /// Sum of the half traces of all 3 L^3 spatial plaquettes.
    fn action(&self) -> R {
        let mut s = r(0, 1);
        for x in 0..self.l {
            for y in 0..self.l {
                for z in 0..self.l {
                    for (a, b) in [(0, 1), (0, 2), (1, 2)] {
                        s += self.plaquette([x, y, z], a, b).re();
                    }
                }
            }
        }
        s
    }
}

#[derive(Clone, Copy, Debug)]
struct Factor {
    link: Link,
    exp: i64,
}

/// The four faces containing e = ((0,0,0), axis 0), each oriented with e forward;
/// the returned factors are the remaining three in path order.
fn faces_of_e(l: i64) -> Vec<[Factor; 3]> {
    let x = [0, 0, 0];
    let mut faces = Vec::new();
    for a in [1usize, 2] {
        for sigma in [1i64, -1] {
            let f = if sigma == 1 {
                [
                    Factor { link: Link { site: shift(x, 0, 1, l), axis: a }, exp: 1 },
                    Factor { link: Link { site: shift(x, a, 1, l), axis: 0 }, exp: -1 },
                    Factor { link: Link { site: x, axis: a }, exp: -1 },
                ]
            } else {
                let xm = shift(x, a, -1, l);
                [
                    Factor { link: Link { site: shift(xm, 0, 1, l), axis: a }, exp: -1 },
                    Factor { link: Link { site: xm, axis: 0 }, exp: -1 },
                    Factor { link: Link { site: xm, axis: a }, exp: 1 },
                ]
            };
            faces.push(f);
        }
    }
    faces
}

fn factor_value(s: &Slice, f: &Factor) -> Quat {
    let u = s.get(&f.link);
    if f.exp == 1 {
        u
    } else {
        u.conj()
    }
}

fn staple(s: &Slice, face: &[Factor; 3]) -> Quat {
    factor_value(s, &face[0])
        .mul(&factor_value(s, &face[1]))
        .mul(&factor_value(s, &face[2]))
}

/// Field h with sum_faces tau(U V_i) = U . h, i.e. h = sum_i conj(V_i).
fn field(s: &Slice, faces: &[[Factor; 3]]) -> Quat {
    faces
        .iter()
        .fold(Quat::zero(), |acc, f| acc.add(&staple(s, f).conj()))
}

/// Set factor k of the face so that its staple equals `target`.
fn solve(s: &mut Slice, face: &[Factor; 3], k: usize, target: Quat) {
    let mut left = Quat::one();
    for f in face.iter().take(k) {
        left = left.mul(&factor_value(s, f));
    }
    let mut right = Quat::one();
    for f in face.iter().skip(k + 1) {
        right = right.mul(&factor_value(s, f));
    }
    let g = left.conj().mul(&target).mul(&right.conj());
    let u = if face[k].exp == 1 { g } else { g.conj() };
    s.u.insert(face[k].link, u);
    assert!(staple(s, face) == target);
}

/// S(slice with U_e = U) - S(slice with U_e = 1) = (U - 1) . h for all 24 units.
fn action_identity(s: &Slice, e: &Link, h: &Quat, units: &[Quat]) -> bool {
    let mut base = s.clone();
    base.u.insert(*e, Quat::one());
    let s1 = base.action();
    units.iter().all(|u| {
        let mut t = s.clone();
        t.u.insert(*e, *u);
        t.action() - s1 == u.sub(&Quat::one()).dot(h)
    })
}

fn differing_links(a: &Slice, b: &Slice) -> usize {
    a.u.iter().filter(|(k, v)| b.u[*k] != **v).count()
}

fn lattice_check(l: i64, units: &[Quat]) {
    let e = Link { site: [0, 0, 0], axis: 0 };
    let faces = faces_of_e(l);
    let neighbors: HashSet<Link> = faces
        .iter()
        .flat_map(|f| f.iter().map(|x| x.link))
        .collect();
    let probe = Slice::background(l, 0, units);
    let mut containing = 0;
    for x in 0..l {
        for y in 0..l {
            for z in 0..l {
                for (a, b) in [(0, 1), (0, 2), (1, 2)] {
                    if probe.links_of_plaquette([x, y, z], a, b).contains(&e) {
                        containing += 1;
                    }
                }
            }
        }
    }
    let distinct = neighbors.len() == 12 && !neighbors.contains(&e);
    print!(
        "L={}: plaquettes containing e = {}, distinct neighbor links = {}",
        l,
        containing,
        neighbors.len()
    );
    if !distinct || containing != 4 {
        println!("  -> construction not available (negative control)");
        return;
    }
    // Canceling triple 1 + h1 + h2 = 0 in Hurwitz units.
    let h1 = Quat([r(-1, 2), r(1, 2), r(1, 2), r(1, 2)]);
    let h2 = Quat([r(-1, 2), r(-1, 2), r(-1, 2), r(-1, 2)]);
    assert!(Quat::one().add(&h1).add(&h2) == Quat::zero());

    // Background slice: staple field from the actual action.
    let hb = field(&probe, &faces);
    assert!(action_identity(&probe, &e, &hb, units));

    // Edited time-zero slices: 4 faces x 3 links x 2 signs.
    let mut edits = 0;
    let mut readouts = 0;
    for j in 0..4 {
        for k in 0..3 {
            let edited = faces[j][k].link;
            let mut plus = Slice::background(l, (3 * j + k) as i64 + 1, units);
            let others: Vec<usize> = (0..4).filter(|&i| i != j).collect();
            for (idx, &i) in others.iter().enumerate() {
                let target = [Quat::one(), h1, h2][idx];
                solve(&mut plus, &faces[i], 1, target);
            }
            solve(&mut plus, &faces[j], k, Quat::one());
            let mut minus = plus.clone();
            minus.u.insert(edited, plus.get(&edited).neg());
            assert_eq!(differing_links(&plus, &minus), 1);
            assert!(field(&plus, &faces) == Quat::one());
            assert!(field(&minus, &faces) == Quat::one().neg());
            assert!(action_identity(&plus, &e, &Quat::one(), units));
            assert!(action_identity(&minus, &e, &Quat::one().neg(), units));
            let readout = &faces[others[0]];
            for u in units {
                for sl in [&plus, &minus] {
                    assert!(u.mul(&staple(sl, readout)).re() == u.re());
                    readouts += 1;
                }
            }
            edits += 2;
        }
    }
    // Canceling slice for every other time: staples (+1,+1,-1,-1), readout face 0.
    let mut cancel = Slice::background(l, 99, units);
    let targets = [Quat::one(), Quat::one(), Quat::one().neg(), Quat::one().neg()];
    for (i, f) in faces.iter().enumerate() {
        solve(&mut cancel, f, 1, targets[i]);
    }
    assert!(field(&cancel, &faces) == Quat::zero());
    assert!(action_identity(&cancel, &e, &Quat::zero(), units));
    for u in units {
        assert!(u.mul(&staple(&cancel, &faces[0])).re() == u.re());
    }
    // A strip of nine times: the two exteriors differ in exactly one link-time coordinate.
    let mut plus0 = Slice::background(l, 1, units);
    let others: Vec<usize> = (1..4).collect();
    for (idx, &i) in others.iter().enumerate() {
        solve(&mut plus0, &faces[i], 1, [Quat::one(), h1, h2][idx]);
    }
    solve(&mut plus0, &faces[0], 0, Quat::one());
    let mut minus0 = plus0.clone();
    minus0.u.insert(faces[0][0].link, plus0.get(&faces[0][0].link).neg());
    let strip_plus: Vec<&Slice> = (-4..=4).map(|t| if t == 0 { &plus0 } else { &cancel }).collect();
    let strip_minus: Vec<&Slice> = (-4..=4).map(|t| if t == 0 { &minus0 } else { &cancel }).collect();
    let mut diff = 0;
    let mut fields_ok = true;
    for (t, (p, m)) in strip_plus.iter().zip(strip_minus.iter()).enumerate() {
        diff += differing_links(p, m);
        let (hp, hm) = (field(p, &faces), field(m, &faces));
        let expect = if t == 4 { (Quat::one(), Quat::one().neg()) } else { (Quat::zero(), Quat::zero()) };
        fields_ok &= hp == expect.0 && hm == expect.1;
    }
    assert!(diff == 1 && fields_ok);
    println!(
        "  -> {} signed edits: field exactly +-1 at time 0, 0 elsewhere; one differing link-time \
         coordinate in a 9-time strip; slice action identity for 24 units; {} readout equalities",
        edits, readouts
    );
}

// ---------------------------------------------------------------------------

fn r98_delta(bsl: f64) -> f64 {
    let x: f64 = 1.0 / 400.0;
    let eps = (1.0 + x) / (1.0 - x).powi(3) - 1.0;
    let u = (1.0 + eps) * (4.0 * bsl).exp();
    let l = (1.0 - eps) * (-4.0 * bsl).exp();
    (u - l) / (u + l)
}

fn main() {
    let pi = pi_iv();
    println!("== pi (Euler, 4 atan 1/2 + 4 atan 1/3): {}", show(&pi, 30));

    // ---- (A) exact coefficient identity for c_0.
    let m = struve_identity(40);
    println!(
        "== (A) c_0 identity L_1/I_1 = character series: exact for the coefficients of s^2 .. s^{} ({} coefficients)",
        2 * 40 + 2,
        m
    );

    // ---- (B) c_0 and c_1 two ways.
    println!("== (B) independent routes to c_0 (Beta series) and c_1 (closed convolution)");
    for (s, t) in [(qf(18, 100), qf(18, 100)), (qf(4, 5), qf(7, 5)), (qi(1), qi(1)), (qi(3), qi(3))] {
        let dmax = 40;
        let a_s = alphas(&s, dmax);
        let a_t = alphas(&t, dmax);
        let c0c = c_n_from(&a_s, &a_t, &s, 0, dmax, &pi);
        let c0b = c0_beta(&s, &pi);
        let c1c = c_n_from(&a_s, &a_t, &s, 1, dmax, &pi);
        let c1z = c1_closed(&s, &t, &pi);
        let overlap0 = c0c.lo <= c0b.hi && c0b.lo <= c0c.hi;
        let overlap1 = c1c.lo <= c1z.hi && c1z.lo <= c1c.hi;
        assert!(overlap0 && overlap1);
        println!(
            "s={} t={}: c_0 characters {} Beta {} | c_1 characters {} closed {}",
            show_q(&s), show_q(&t), show(&c0c, 15), show(&c0b, 15), show(&c1c, 15), show(&c1z, 15)
        );
    }

    // ---- (C) the row J on the isotropic line, at the author's sample points.
    println!("== (C) J(beta, beta) by continued-fraction Bessel ratios and absolute tails");
    for (n, d) in [(4, 25), (21, 125), (17, 100), (9, 50), (361, 2000), (181, 1000), (19, 100), (1, 1), (3, 1)] {
        let b = qf(n, d);
        let j = row_j(&b, &b, 40, &pi);
        println!("beta={}: J {}", show_q(&b), show(&j, 12));
    }
    let three = qi(3);
    let j3 = row_j(&three, &three, 40, &pi);
    assert!(j3.lo > qf(4048, 100));
    println!("beta=3: J >= 40.48 certified (lower end {})", show(&j3, 12));

    // ---- (D) crossing by bisection.
    let (mut a, mut b) = (qf(17, 100), qf(18, 100));
    assert!(row_j(&a, &a, 24, &pi).hi < qi(1) && row_j(&b, &b, 24, &pi).lo > qi(1));
    for _ in 0..34 {
        let mid = (&a + &b) / qi(2);
        let j = row_j(&mid, &mid, 24, &pi);
        if j.hi < qi(1) {
            a = mid;
        } else {
            assert!(j.lo > qi(1), "bisection undecided");
            b = mid;
        }
    }
    let bracket = Iv { lo: a.clone(), hi: b.clone() };
    println!("== (D) isotropic crossing J = 1 in {}", show(&bracket, 13));
    assert!(a >= qf(179808108, 1_000_000_000) && b <= qf(179808110, 1_000_000_000));
    println!("    contained in the author's bracket [0.179808108, 0.179808110]: yes");

    // ---- (E) W1 linear-readout row 3 beta (1+r)/(1-r), r = I_2/I_1.
    let w1 = |x: &Q| -> Iv {
        let rr = bessel_ratios(x, 2);
        let one = Iv::exact(qi(1));
        Iv::exact(qi(3) * x).mul(&one.add(&rr[2]).div(&one.sub(&rr[2])))
    };
    let (mut a, mut b) = (qf(1, 4), qf(1, 3));
    assert!(w1(&a).hi < qi(1) && w1(&b).lo > qi(1));
    for _ in 0..36 {
        let mid = (&a + &b) / qi(2);
        let v = w1(&mid);
        if v.hi < qi(1) {
            a = mid;
        } else {
            assert!(v.lo > qi(1));
            b = mid;
        }
    }
    println!("== (E) W1 linear-readout isotropic crossing in {}", show(&Iv { lo: a, hi: b }, 13));

    // ---- (F) monotonicity sample on the isotropic line (illustration; the proof is on paper).
    let mut prev: Option<Iv> = None;
    let mut increasing = true;
    for k in 1..=60 {
        let x = qf(k, 20);
        let j = row_j(&x, &x, 40, &pi);
        if let Some(p) = &prev {
            increasing &= j.lo > p.hi;
        }
        prev = Some(j);
    }
    println!("== (F) J(beta,beta) strictly increasing on beta = 0.05, 0.10, ..., 3.00: {}", increasing);

    // ---- (G) continuous time beta_s = b h, beta_t = B/h, B = 1.
    println!("== (G) continuous-time scaling, B = 1; limit 64 b B/(3 pi)");
    for b in [qf(1, 384), qf(7, 50), qf(3, 20), qi(1)] {
        let lim = Iv::exact(qi(64) * &b).div(&Iv::exact(qi(3)).mul(&pi));
        let mut line = format!("b={} limit {}:", show_q(&b), show(&lim, 6));
        for h in [qf(1, 10), qf(1, 100), qf(1, 1000), qf(1, 10000)] {
            let s = &b * &h;
            let t = qi(1) / &h;
            let j = row_j(&s, &t, 8, &pi);
            line.push_str(&format!(" h={} J {}", show_q(&h), show(&j, 6)));
        }
        println!("{}", line);
    }
    let thr = Iv::exact(qi(3)).mul(&pi).div(&Iv::exact(qi(64)));
    println!(
        "    necessary bB < 3 pi/64 = {}; sufficient (YM-R98) bB < 1/384 = 0.002604166..; ratio {:.4}",
        show(&thr, 9),
        thr.mid_f64() * 384.0
    );

    // ---- (H) consistency with the YM-R98 coupling bound c_n <= tanh(beta_s) delta^floor(n/ell).
    println!("== (H) YM-R98 consistency at its boundary beta_s ell = 1/64 (float delta, interval c_n)");
    for bt in [qf(1, 10), qi(1), qi(10), qi(100)] {
        let btf = bt.to_f64().unwrap();
        let ell = (6.0 * (1.0 + btf)).ceil() as i64;
        let bs = qf(1, 64 * ell);
        let bsf = bs.to_f64().unwrap();
        let delta = r98_delta(1.0 / 64.0);
        let dmax = 12;
        let a_s = alphas(&bs, dmax);
        let a_t = alphas(&bt, dmax);
        let mut worst: f64 = 0.0;
        let cs = c_seq(&a_s, &a_t, &bs, 4 * ell as usize, dmax, &pi);
        for (n, c) in cs.iter().enumerate() {
            let bound = bsf.tanh() * delta.powi((n as i64 / ell) as i32);
            let ratio = c.hi.to_f64().unwrap() / bound;
            assert!(ratio < 1.0, "YM-R98 entry bound violated");
            worst = worst.max(ratio);
        }
        let j = row_from(&a_s, &a_t, &bs, dmax, &pi);
        let unweighted = 12.0 * bsf.tanh() * (2.0 * ell as f64 / (1.0 - delta) - 1.0);
        let weighted = 48.0 * bsf * ell as f64 / (1.0 - 2.0 * delta);
        println!(
            "beta_t={} ell={} beta_s=1/{}: max_n c_n/(tanh(beta_s) delta^floor(n/ell)) = {:.4}; J {} <= 12 tanh(beta_s) sum delta^.. = {:.6} <= 48 beta_s ell/(1-2 delta) = {:.6}",
            show_q(&bt), ell, 64 * ell, worst, show(&j, 6), unweighted, weighted
        );
    }

    // ---- (I) Perron window: Rayleigh quotient of the bulk Toeplitz block.
    println!("== (I) smallest window K with 12 sum_{{|n|<K}} (1-|n|/K) c_n > 1 (lower ends)");
    for (n, d) in [(181, 1000), (19, 100), (1, 1), (3, 1)] {
        let x = qf(n, d);
        let dmax = 30;
        let a = alphas(&x, dmax);
        let cs = c_seq(&a, &a, &x, 200, dmax, &pi);
        let mut found = None;
        for kw in 1..200usize {
            let mut sum = cs[0].lo.clone();
            for k in 1..kw {
                sum += qi(2) * qf((kw - k) as i64, kw as i64) * &cs[k].lo;
            }
            if qi(12) * sum > qi(1) {
                found = Some(kw);
                break;
            }
        }
        println!("beta={}: K = {:?}; c_0 {} c_1 {}", show_q(&x), found, show(&cs[0], 9), show(&cs[1], 9));
    }

    // ---- (J) lattice legality of the exhibited exterior.
    println!("== (J) exhibited exterior on periodic cubic slices, exact Hurwitz arithmetic");
    let units = hurwitz_units();
    for l in 2..=6 {
        lattice_check(l, &units);
    }
    println!("done");
}
