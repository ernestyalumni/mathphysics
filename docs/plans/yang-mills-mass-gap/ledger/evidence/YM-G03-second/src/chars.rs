//! Class-function expectations on T1 and T2 by the character expansion of
//! two-dimensional lattice gauge theory on a closed surface (Euler characteristic 0):
//!   T1: E_Haar[g(U_p)] = sum_J ghat(J) / d_J,
//!   T2: E_Haar[g1(U_p1) g2(U_p2)] = sum_J ghat1(J) ghat2(J) / d_J^2,
//! with d_J = J + 1 (J = 2j) and ghat(J) = E_Haar[g chi_J]. For g = tau^n (tau = cos theta)
//!   E_Haar[cos^n(theta) chi_J] = 2^-n [ C(n,(n-J)/2) - C(n,(n-J)/2 - 1) ]  (n-J even, >= 0).
//! These formulas are checked against direct quadrature in `numerics`.
use crate::field::{q, qf, qi, ser_div, ser_fmt, Ring, Q};
use num_bigint::BigInt;

fn binom(n: i64, k: i64) -> Q {
    if k < 0 || k > n {
        return qi(0);
    }
    let mut r = BigInt::from(1);
    for i in 0..k {
        r = r * BigInt::from(n - i) / BigInt::from(i + 1);
    }
    Q::from_integer(r)
}

pub fn m_nj(n: usize, j: usize) -> Q {
    if j > n || (n - j) % 2 != 0 {
        return qi(0);
    }
    let h = ((n - j) / 2) as i64;
    let num = binom(n as i64, h) - binom(n as i64, h - 1);
    num / Q::from_integer(BigInt::from(2).pow(n as u32))
}

pub fn mom1(n: usize) -> Q {
    let mut s = qi(0);
    for j in 0..=n {
        s += m_nj(n, j) / qi(j as i64 + 1);
    }
    s
}

pub fn mom2(n: usize, l: usize) -> Q {
    let mut s = qi(0);
    for j in 0..=n.min(l) {
        let a = m_nj(n, j);
        if a.is_zero() {
            continue;
        }
        let d = qi(j as i64 + 1);
        s += a * m_nj(l, j) / (&d * &d);
    }
    s
}

fn fact(n: usize) -> Q {
    let mut f = qi(1);
    for i in 1..=n {
        f *= qi(i as i64);
    }
    f
}

/// Series of <tau^k> on T1 (weight exp(b tau)) through order kmax.
pub fn t1_series(k: usize, kmax: usize) -> Vec<Q> {
    let z: Vec<Q> = (0..=kmax).map(|n| mom1(n) / fact(n)).collect();
    let num: Vec<Q> = (0..=kmax).map(|n| mom1(n + k) / fact(n)).collect();
    ser_div(&num, &z)
}

/// Series of <tau(U_p1)^k> on T2 (weight exp(b(tau1 + tau2))) through order kmax.
pub fn t2_series(k: usize, kmax: usize) -> Vec<Q> {
    let mut z = vec![qi(0); kmax + 1];
    let mut num = vec![qi(0); kmax + 1];
    for s in 0..=kmax {
        for n in 0..=s {
            let l = s - n;
            let w = fact(n) * fact(l);
            z[s] += mom2(n, l) / &w;
            num[s] += mom2(n + k, l) / &w;
        }
    }
    ser_div(&num, &z)
}

/// r(b) = b<tau> - (b^2/3)(1 - <tau^2>) = -D^2W(h e3, h e3)/h^2 for a single-plaquette
/// twist (the response); exact series.
pub fn response_series(t1: &[Q], t2: &[Q]) -> Vec<Q> {
    let k = t1.len();
    let mut r = vec![qi(0); k];
    for i in 0..k {
        if i + 1 < k {
            r[i + 1] += &t1[i];
        }
        if i + 2 < k {
            let one_minus = if i == 0 { qi(1) - &t2[0] } else { -t2[i].clone() };
            r[i + 2] -= one_minus * q(1, 3);
        }
    }
    r
}

pub fn eval_series(c: &[Q], b: f64) -> f64 {
    let mut s = 0.0;
    let mut p = 1.0;
    for x in c {
        s += qf(x) * p;
        p *= b;
    }
    s
}

/// Numerical values from the exact Taylor coefficients of Z and of the numerators,
/// summed through order nmax; the truncation error is bounded by the tail of
/// sum_n (c b)^n / n! with c = 1 (T1) or c = 2 (T2), since |E[tau^n ...]| <= 1.
pub struct Values {
    pub tau1: f64,
    pub tau2: f64,
    pub tail: f64,
}

/// Exact Taylor coefficients (converted to f64 only at the end) of Z, Z<tau>, Z<tau^2>.
pub struct Coeffs {
    z: Vec<f64>,
    a1: Vec<f64>,
    a2: Vec<f64>,
    c: f64,
}

fn m_table(nmax: usize) -> Vec<Vec<Q>> {
    (0..=nmax).map(|n| (0..=nmax).map(|j| m_nj(n, j)).collect()).collect()
}

pub fn t1_coeffs(nmax: usize) -> Coeffs {
    let (mut z, mut a1, mut a2) = (Vec::new(), Vec::new(), Vec::new());
    for n in 0..=nmax {
        let f = qi(1) / fact(n);
        z.push(qf(&(&f * mom1(n))));
        a1.push(qf(&(&f * mom1(n + 1))));
        a2.push(qf(&(&f * mom1(n + 2))));
    }
    Coeffs { z, a1, a2, c: 1.0 }
}

pub fn t2_coeffs(nmax: usize) -> Coeffs {
    let mt = m_table(nmax + 2);
    let mom2t = |n: usize, l: usize| -> Q {
        let mut s = qi(0);
        for j in 0..=n.min(l) {
            if mt[n][j].is_zero() || mt[l][j].is_zero() {
                continue;
            }
            let d = qi(j as i64 + 1);
            s += &mt[n][j] * &mt[l][j] / (&d * &d);
        }
        s
    };
    let facts: Vec<Q> = (0..=nmax + 2).map(fact).collect();
    let (mut z, mut a1, mut a2) = (Vec::new(), Vec::new(), Vec::new());
    for s in 0..=nmax {
        let (mut zs, mut x1, mut x2) = (qi(0), qi(0), qi(0));
        for n in 0..=s {
            let l = s - n;
            let w = &facts[n] * &facts[l];
            zs += mom2t(n, l) / &w;
            x1 += mom2t(n + 1, l) / &w;
            x2 += mom2t(n + 2, l) / &w;
        }
        z.push(qf(&zs));
        a1.push(qf(&x1));
        a2.push(qf(&x2));
    }
    Coeffs { z, a1, a2, c: 2.0 }
}

impl Coeffs {
    pub fn values(&self, b: f64) -> Values {
        let (mut z, mut n1, mut n2, mut p) = (0.0, 0.0, 0.0, 1.0);
        for i in 0..self.z.len() {
            z += self.z[i] * p;
            n1 += self.a1[i] * p;
            n2 += self.a2[i] * p;
            p *= b;
        }
        let nmax = self.z.len() - 1;
        let mut tail = (self.c * b).exp();
        for j in 1..=(nmax + 1) {
            tail *= self.c * b / j as f64;
        }
        Values { tau1: n1 / z, tau2: n2 / z, tail }
    }
}

/// Modified Bessel I_0 by its power series (all terms positive).
fn bessel_i0(b: f64) -> f64 {
    let mut s = 0.0;
    let mut t = 1.0;
    for k in 0..200 {
        if k > 0 {
            t *= (b / 2.0) * (b / 2.0) / (k as f64 * k as f64);
        }
        s += t;
    }
    s
}

pub fn run() -> bool {
    println!("== Class functions by character expansion (T1, T2) ==");
    let kmax = 8;
    let mut ok = true;
    let t1a = t1_series(1, kmax);
    let t1b = t1_series(2, kmax);
    let r1 = response_series(&t1a, &t1b);
    println!("T1 <tau> = {}", ser_fmt(&t1a));
    println!("T1 response r1(b) = b<tau> - (b^2/3)<1-tau^2> = {}", ser_fmt(&r1));
    let t2a = t2_series(1, kmax);
    let t2b = t2_series(2, kmax);
    let r2 = response_series(&t2a, &t2b);
    println!("T2 <tau_p1> = {}", ser_fmt(&t2a));
    println!("T2 response r2(b) = {}", ser_fmt(&r2));
    println!("T2 naive fixed coboundary h = dA = (eta, -eta) along e1:");
    println!("   D^2W(h e1, h e1) = -2 eta^2 r2(b) = {} * eta^2",
        ser_fmt(&r2.iter().map(|x| x * qi(-2)).collect::<Vec<_>>()));
    println!("RESULT T2 naive identity W(t dA) = 1 fails at second order: {}",
        r2.iter().any(|x| !x.is_zero()));
    // closed form on T1: Z1(b) = (e^b - I_0(b)) / b (density (pi - theta) sin(theta) / pi).
    let b0 = 1.0f64;
    let c1 = t1_coeffs(120);
    let c2 = t2_coeffs(100);
    let v = c1.values(b0);
    let h = 1e-4;
    let zf = |b: f64| (b.exp() - bessel_i0(b)) / b;
    let d1 = (zf(b0 + h) - zf(b0 - h)) / (2.0 * h) / zf(b0);
    println!("T1 closed form Z1 = (e^b - I0(b))/b: <tau> at b=1 from it (central difference, h=1e-4) {:.8}, from the character series {:.12}", d1, v.tau1);
    ok &= (d1 - v.tau1).abs() < 1e-7;
    println!("T1 / T2 response values (character series to order 120, truncation bound shown):");
    for b in [0.25f64, 0.5, 1.0, 2.0, 4.0, 8.0] {
        let a = c1.values(b);
        let c = c2.values(b);
        let r1v = b * a.tau1 - b * b / 3.0 * (1.0 - a.tau2);
        let r2v = b * c.tau1 - b * b / 3.0 * (1.0 - c.tau2);
        println!("  b = {:5.2}: r1 = {:.10}  r2 = {:.10}  (series tails <= {:.1e}, {:.1e})",
            b, r1v, r2v, a.tail, c.tail);
        ok &= r1v > 0.0 && r2v > 0.0;
    }
    println!("RESULT r1(b) > 0 and r2(b) > 0 at all listed b: {}", ok);
    ok
}
