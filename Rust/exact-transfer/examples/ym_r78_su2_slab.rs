//! YM-R78: marked width-one SU(2) slabs on the one-cell spatial two-torus.
//!
//! From Rust/exact-transfer:
//!     cargo run --release --offline --example ym_r78_su2_slab -- <mode>
//! Modes: closed | transfer N K | mc SAMPLES SEED | spectrum N K
//!
//! Lattice. One spatial vertex, two loop links x1, x2 and one spatial plaquette with holonomy
//! x1 x2 x1^{-1} x2^{-1}; periodic time with one temporal link g per step. Weights exp(beta tau)
//! on the two temporal plaquettes of each step and exp(lambda tau) on the spatial plaquette of
//! each slice, tau = tr/2 (real part of the unit quaternion), beta = lambda = 1. Haar measures
//! are normalized. Short circle: two slabs of width one. Double: the identical list twice.
//!
//! Marks (YM-R71 convention, left slice included). For slab b with left cut x_b, right cut
//! x_{b+1} and vertex gauge g_b:
//!     f_{b,e} = k(x_{b,e}^{-1} g_b x_{b+1,e} g_b^{-1}) - 1,  k = e^{beta tau}/a_0, a_0 = 2 I_1(beta)/beta,
//!     f_{b,p} = exp(lambda tau(x_{b,1} x_{b,2} x_{b,1}^{-1} x_{b,2}^{-1})) - 1.
//! Every mark of slab b carries the parameter z_b, shared by both copies on the double.
//! The slab kernel on gauge-invariant functions is T(z) = M_z (K_z x K_z) P with
//! M_z = 1 + z f_p (multiplication) and K_z the convolution with (1 - z) + z k, whose eigenvalue on
//! the degree-p harmonics of SU(2) = S^3 is 1 (p = 0) or z rho_p, rho_p = I_{p+1}(beta)/I_1(beta).
//!
//! Basis of the gauge-invariant space: Psi_{p,q,l} = G_{p,l}(cos t1) sin^l t1 G_{q,l}(cos t2) sin^l t2
//! P_l(cos phi), G_{p,l} = C^{(l+1)}_{p-l} (Gegenbauer), 0 <= l <= min(p, q); t1, t2 are the
//! class angles of x1, x2 and phi the angle between their axes. Psi_{p,q,l} is harmonic of degree
//! p in x1 and q in x2, so (K_z x K_z) P Psi = kappa_p kappa_q Psi. The plaquette weight is
//! exp(lambda) exp(-2 lambda w), w = sin^2 t1 sin^2 t2 sin^2 phi; its matrix is computed from the
//! Taylor series of exp(-2 lambda w) with exact rational moments, and every truncation (Taylor
//! order K, harmonic degree N, Bessel series) is bounded explicitly.
//!
//! Arithmetic. Moments, Bessel enclosures and constants are exact rationals; everything after
//! is outward-rounded f64 interval arithmetic (each operation widened by one ulp). Logarithms use
//! the platform ln, widened by eight ulps. "mc" is a statistical Monte Carlo check that integrates
//! the original link variables and uses none of the transfer machinery.
use std::env;

use exact_transfer::exact::{to_f64, Q};
use num_bigint::BigInt;
use num_traits::{One, Zero};

// ------------------------------------------------------------------------------------------
// Exact helpers

fn qi(n: i64) -> Q {
    Q::from_integer(BigInt::from(n))
}

fn qb(n: BigInt) -> Q {
    Q::from_integer(n)
}

fn fact(n: usize) -> BigInt {
    (1..=n).fold(BigInt::one(), |a, k| a * BigInt::from(k))
}

/// n!! for odd n >= -1.
fn dfact(n: i64) -> BigInt {
    let mut r = BigInt::one();
    let mut k = n;
    while k > 1 {
        r *= BigInt::from(k);
        k -= 2;
    }
    r
}

fn binom(n: usize, k: usize) -> BigInt {
    fact(n) / (fact(k) * fact(n - k))
}

fn pow2(n: usize) -> BigInt {
    BigInt::one() << n
}

fn qpow(x: &Q, n: usize) -> Q {
    let mut r = Q::one();
    for _ in 0..n {
        r *= x;
    }
    r
}

// ------------------------------------------------------------------------------------------
// Outward-rounded intervals

#[derive(Clone, Copy, Debug)]
struct Iv {
    lo: f64,
    hi: f64,
}

impl Iv {
    fn exact(x: f64) -> Iv {
        Iv { lo: x, hi: x }
    }
    fn zero() -> Iv {
        Iv::exact(0.0)
    }
    fn one() -> Iv {
        Iv::exact(1.0)
    }
    /// Smallest float interval containing the rational r.
    fn from_q(r: &Q) -> Iv {
        let a = to_f64(r);
        let mut lo = a;
        let mut hi = a;
        while Q::from_float(lo).expect("finite") > *r {
            lo = lo.next_down();
        }
        while Q::from_float(hi).expect("finite") < *r {
            hi = hi.next_up();
        }
        Iv { lo, hi }
    }
    fn hull_q(lo: &Q, hi: &Q) -> Iv {
        assert!(lo <= hi);
        Iv { lo: Iv::from_q(lo).lo, hi: Iv::from_q(hi).hi }
    }
    fn add(self, o: Iv) -> Iv {
        Iv { lo: (self.lo + o.lo).next_down(), hi: (self.hi + o.hi).next_up() }
    }
    fn sub(self, o: Iv) -> Iv {
        Iv { lo: (self.lo - o.hi).next_down(), hi: (self.hi - o.lo).next_up() }
    }
    fn neg(self) -> Iv {
        Iv { lo: -self.hi, hi: -self.lo }
    }
    fn mul(self, o: Iv) -> Iv {
        let a = self.lo * o.lo;
        let b = self.lo * o.hi;
        let c = self.hi * o.lo;
        let d = self.hi * o.hi;
        Iv { lo: a.min(b).min(c).min(d).next_down(), hi: a.max(b).max(c).max(d).next_up() }
    }
    fn sqr(self) -> Iv {
        if self.lo >= 0.0 {
            Iv { lo: (self.lo * self.lo).next_down().max(0.0), hi: (self.hi * self.hi).next_up() }
        } else if self.hi <= 0.0 {
            Iv { lo: (self.hi * self.hi).next_down().max(0.0), hi: (self.lo * self.lo).next_up() }
        } else {
            let m = self.lo.abs().max(self.hi.abs());
            Iv { lo: 0.0, hi: (m * m).next_up() }
        }
    }
    fn div(self, o: Iv) -> Iv {
        assert!(o.lo > 0.0 || o.hi < 0.0, "division by an interval containing zero");
        let a = self.lo / o.lo;
        let b = self.lo / o.hi;
        let c = self.hi / o.lo;
        let d = self.hi / o.hi;
        Iv { lo: a.min(b).min(c).min(d).next_down(), hi: a.max(b).max(c).max(d).next_up() }
    }
    fn sqrt(self) -> Iv {
        assert!(self.lo >= 0.0);
        Iv { lo: self.lo.sqrt().next_down().max(0.0), hi: self.hi.sqrt().next_up() }
    }
    fn ln(self) -> Iv {
        assert!(self.lo > 0.0);
        let mut lo = self.lo.ln();
        let mut hi = self.hi.ln();
        for _ in 0..8 {
            lo = lo.next_down();
            hi = hi.next_up();
        }
        Iv { lo, hi }
    }
    /// Add the error bound [-e, e].
    fn pm(self, e: f64) -> Iv {
        assert!(e >= 0.0);
        Iv { lo: (self.lo - e).next_down(), hi: (self.hi + e).next_up() }
    }
    fn mid(self) -> f64 {
        0.5 * self.lo + 0.5 * self.hi
    }
    fn mag(self) -> f64 {
        self.lo.abs().max(self.hi.abs())
    }
    fn contains(self, x: f64) -> bool {
        self.lo <= x && x <= self.hi
    }
    fn overlaps(self, o: Iv) -> bool {
        self.lo <= o.hi && o.lo <= self.hi
    }
}

fn show(x: Iv) -> String {
    format!("[{:.15e}, {:.15e}]", x.lo, x.hi)
}

// ------------------------------------------------------------------------------------------
// Bessel functions and exponentials: rational enclosures

/// [lo, hi] with lo <= I_n(x) <= hi for rational x > 0, by the positive series
/// sum_k (x/2)^{2k+n}/(k!(k+n)!) and the geometric tail bound t_K/(1-r).
fn bessel_i(n: usize, x: &Q, terms: usize) -> (Q, Q) {
    let h = x / qi(2);
    let h2 = &h * &h;
    let mut t = qpow(&h, n) / qb(fact(n));
    let mut s = Q::zero();
    for k in 0..terms {
        s += &t;
        t = t * &h2 / qi(((k + 1) * (k + 1 + n)) as i64);
    }
    let r = &h2 / qi(((terms + 1) * (terms + 1 + n)) as i64);
    assert!(r < Q::one());
    let tail = &t / (Q::one() - r);
    (s.clone(), s + tail)
}

/// [lo, hi] for exp(x), rational x > 0.
fn exp_q(x: &Q, terms: usize) -> (Q, Q) {
    let mut t = Q::one();
    let mut s = Q::zero();
    for k in 0..terms {
        s += &t;
        t = t * x / qi((k + 1) as i64);
    }
    let r = x / qi((terms + 1) as i64);
    assert!(r < Q::one());
    let tail = &t / (Q::one() - r);
    (s.clone(), s + tail)
}

struct Constants {
    beta: Q,
    lambda: Q,
    /// I_n(beta), n = 0..len
    ib: Vec<(Q, Q)>,
    /// I_n(lambda)
    il: Vec<(Q, Q)>,
    /// rho_p = I_{p+1}(beta)/I_1(beta), p = 0..len-1 (rho_0 = 1 exactly)
    rho: Vec<Iv>,
    /// rational [lo, hi] for rho_p
    rho_q: Vec<(Q, Q)>,
    e_lambda: (Q, Q),
}

fn constants(nmax: usize) -> Constants {
    let beta = qi(1);
    let lambda = qi(1);
    let ib: Vec<(Q, Q)> = (0..=nmax + 2).map(|n| bessel_i(n, &beta, 40)).collect();
    let il: Vec<(Q, Q)> = (0..=nmax + 2).map(|n| bessel_i(n, &lambda, 40)).collect();
    let mut rho_q = vec![(Q::one(), Q::one())];
    for p in 1..=nmax {
        rho_q.push((&ib[p + 1].0 / &ib[1].1, &ib[p + 1].1 / &ib[1].0));
    }
    let rho = rho_q.iter().map(|(a, b)| Iv::hull_q(a, b)).collect();
    let e_lambda = exp_q(&lambda, 60);
    Constants { beta, lambda, ib, il, rho, rho_q, e_lambda }
}

/// Rational upper bound B_n >= I_n(x) for rational 0 < x <= 2: (x/2)^n e^{x^2/4} / n!,
/// with e^{x^2/4} bounded above by the series enclosure.
fn bessel_upper_simple(n: usize, x: &Q) -> Q {
    let h = x / qi(2);
    let e = exp_q(&(&h * &h), 60).1;
    qpow(&h, n) * e / qb(fact(n))
}

// ------------------------------------------------------------------------------------------
// Polynomials and moments

/// Integer coefficients (by power) of the Gegenbauer polynomial C^{(l+1)}_n.
fn gegenbauer(n: usize, l: usize) -> Vec<BigInt> {
    let mut c = vec![BigInt::zero(); n + 1];
    for k in 0..=n / 2 {
        let v = fact(n - k + l) / (fact(l) * fact(k) * fact(n - 2 * k)) * pow2(n - 2 * k);
        c[n - 2 * k] = if k % 2 == 1 { -v } else { v };
    }
    c
}

/// Rational coefficients of the Legendre polynomial P_l.
fn legendre(l: usize) -> Vec<Q> {
    let mut c = vec![Q::zero(); l + 1];
    for k in 0..=l / 2 {
        let v = qb(binom(l, k) * binom(2 * l - 2 * k, l)) / qb(pow2(l));
        c[l - 2 * k] = if k % 2 == 1 { -v } else { v };
    }
    c
}

fn pmul_i(a: &[BigInt], b: &[BigInt]) -> Vec<BigInt> {
    let mut c = vec![BigInt::zero(); a.len() + b.len() - 1];
    for (i, x) in a.iter().enumerate() {
        if x.is_zero() {
            continue;
        }
        for (j, y) in b.iter().enumerate() {
            c[i + j] += x * y;
        }
    }
    c
}

fn pmul_q(a: &[Q], b: &[Q]) -> Vec<Q> {
    let mut c = vec![Q::zero(); a.len() + b.len() - 1];
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter().enumerate() {
            c[i + j] += x * y;
        }
    }
    c
}

/// E[cos^{2a} t sin^{2r} t] for the class angle t of a Haar element of SU(2),
/// density (2/pi) sin^2 t on [0, pi]: (2a-1)!! (2r+1)!! / (2^{a+r} (a+r+1)!).
fn mom_theta(a: usize, r: usize) -> Q {
    Q::new(dfact(2 * a as i64 - 1) * dfact(2 * r as i64 + 1), pow2(a + r) * fact(a + r + 1))
}

/// E[u^{2a} (1-u^2)^k] for u uniform on [-1, 1]: k! 2^k / prod_{i=0}^{k} (2a+1+2i).
fn mom_u(a: usize, k: usize) -> Q {
    let mut d = BigInt::one();
    for i in 0..=k {
        d *= BigInt::from(2 * a + 1 + 2 * i);
    }
    Q::new(fact(k) * pow2(k), d)
}

/// E[G_{p,l}(c) G_{p',l'}(c) s^{l+l'+2k}] (l + l' even), exact.
fn radial(p: usize, l: usize, pp: usize, ll: usize, k: usize, mt: &[Vec<Q>]) -> Q {
    assert!((l + ll) % 2 == 0);
    let g = pmul_i(&gegenbauer(p - l, l), &gegenbauer(pp - ll, ll));
    let r = (l + ll) / 2 + k;
    let mut s = Q::zero();
    for a in 0..=(g.len() - 1) / 2 {
        if !g[2 * a].is_zero() {
            s += qb(g[2 * a].clone()) * &mt[a][r];
        }
    }
    s
}

/// E[P_l(u) P_{l'}(u) (1-u^2)^k], u uniform on [-1, 1], exact.
fn angular(l: usize, ll: usize, k: usize) -> Q {
    let g = pmul_q(&legendre(l), &legendre(ll));
    let mut s = Q::zero();
    for a in 0..=(g.len() - 1) / 2 {
        if !g[2 * a].is_zero() {
            s += &g[2 * a] * mom_u(a, k);
        }
    }
    s
}

// ------------------------------------------------------------------------------------------
// Dense interval matrices

type M = Vec<Vec<Iv>>;

fn zeros(n: usize) -> M {
    vec![vec![Iv::zero(); n]; n]
}

fn matmul(a: &M, b: &M) -> M {
    let n = a.len();
    let mut c = zeros(n);
    for i in 0..n {
        for k in 0..n {
            let x = a[i][k];
            if x.lo == 0.0 && x.hi == 0.0 {
                continue;
            }
            let bk = &b[k];
            let ci = &mut c[i];
            for j in 0..n {
                let y = bk[j];
                if y.lo == 0.0 && y.hi == 0.0 {
                    continue;
                }
                ci[j] = ci[j].add(x.mul(y));
            }
        }
    }
    c
}

/// Tr(A B) = sum_ij A_ij B_ji.
fn trace_prod(a: &M, b: &M) -> Iv {
    let n = a.len();
    let mut s = Iv::zero();
    for i in 0..n {
        for j in 0..n {
            let x = a[i][j];
            let y = b[j][i];
            if (x.lo == 0.0 && x.hi == 0.0) || (y.lo == 0.0 && y.hi == 0.0) {
                continue;
            }
            s = s.add(x.mul(y));
        }
    }
    s
}

fn trace(a: &M) -> Iv {
    let mut s = Iv::zero();
    for (i, row) in a.iter().enumerate() {
        s = s.add(row[i]);
    }
    s
}

// ------------------------------------------------------------------------------------------
// Closed forms

struct Closed {
    a0: Iv,
    mu: Iv,
    c2: Iv,
    c2_neumann: Iv,
    c3: Iv,
    /// <chi_d(x1)^2, V> for d = 1..
    chi2v: Vec<Iv>,
}

/// Closed forms, with rational Bessel enclosures and explicit tails (P terms kept).
fn closed_forms(c: &Constants, p_keep: usize) -> Closed {
    assert!(c.ib.len() >= p_keep + 3);
    let lam = &c.lambda;
    let two_over_lam = qi(2) / lam;
    // a_0 = 2 I_1(beta)/beta
    let a0 = Iv::hull_q(&(qi(2) * &c.ib[1].0 / &c.beta), &(qi(2) * &c.ib[1].1 / &c.beta));
    // mu = int int exp(lambda tau([x1,x2])) = (2/lambda) sum_{n>=1} I_n(lambda) = (e^lambda - I_0(lambda))/lambda
    let mu = Iv::hull_q(
        &((&c.e_lambda.0 - &c.il[0].1) / lam),
        &((&c.e_lambda.1 - &c.il[0].0) / lam),
    );
    // Upper bound for sum_{n > n0} I_n(lambda): sum of simple bounds, geometric ratio <= 1/2.
    let tail_i = |n0: usize| -> Q { bessel_upper_simple(n0 + 1, lam) * qi(2) };
    // Upper bound for rho_p, p > p_keep: B_{p+1}(beta)/I_1(beta)_lo, ratio <= 1/4.
    let rho_up = |p: usize| -> Q { bessel_upper_simple(p + 1, &c.beta) / &c.ib[1].0 };
    let nmax = c.il.len() - 1;
    // S_tail = sum_{n > nmax} I_n(lambda) <= tail_i(nmax)
    let sum_i = |from: usize, to: usize| -> (Q, Q) {
        let mut lo = Q::zero();
        let mut hi = Q::zero();
        for n in from..=to.min(nmax) {
            lo += &c.il[n].0;
            hi += &c.il[n].1;
        }
        (lo, hi)
    };
    // c2 = 4 sum_{p>=1} rho_p^2
    let mut s2lo = Q::zero();
    let mut s2hi = Q::zero();
    for p in 1..=p_keep {
        s2lo += &c.rho_q[p].0 * &c.rho_q[p].0;
        s2hi += &c.rho_q[p].1 * &c.rho_q[p].1;
    }
    // tail sum_{p > p_keep} rho_p^2 <= (rho_up(p_keep+1))^2 * 16/15
    let r_t = rho_up(p_keep + 1);
    s2hi += &r_t * &r_t * qi(16) / qi(15);
    let c2 = Iv::hull_q(&(qi(4) * &s2lo), &(qi(4) * &s2hi));
    // Neumann: sum_{k in Z} I_k(x)^2 = I_0(2x). c2 = [2(I_0(2beta) - I_0(beta)^2) - 4 I_1(beta)^2]/I_1(beta)^2
    let i02 = bessel_i(0, &(qi(2) * &c.beta), 60);
    let num_lo = qi(2) * (&i02.0 - &c.ib[0].1 * &c.ib[0].1) - qi(4) * &c.ib[1].1 * &c.ib[1].1;
    let num_hi = qi(2) * (&i02.1 - &c.ib[0].0 * &c.ib[0].0) - qi(4) * &c.ib[1].0 * &c.ib[1].0;
    let c2_neumann = Iv::hull_q(
        &(&num_lo / (&c.ib[1].1 * &c.ib[1].1)),
        &(&num_hi / (&c.ib[1].0 * &c.ib[1].0)),
    );
    // <chi_d^2, V> = (2/lambda) sum_n min(d, n) I_n(lambda)
    let mut chi2v = Vec::new();
    let mut gq: Vec<(Q, Q)> = Vec::new(); // g_p = <chi_{p+1}^2, V> - mu, p >= 1
    for d in 1..=p_keep + 1 {
        let mut lo = Q::zero();
        let mut hi = Q::zero();
        for n in 1..=nmax {
            let m = qi(d.min(n) as i64);
            lo += &m * &c.il[n].0;
            hi += &m * &c.il[n].1;
        }
        hi += qi(d as i64) * tail_i(nmax);
        chi2v.push(Iv::hull_q(&(&two_over_lam * &lo), &(&two_over_lam * &hi)));
        if d >= 2 {
            // g = (2/lambda) [ sum_{n=2}^{d} (n-1) I_n + (d-1) sum_{n>d} I_n ]
            let mut glo = Q::zero();
            let mut ghi = Q::zero();
            for n in 2..=d {
                glo += qi((n - 1) as i64) * &c.il[n].0;
                ghi += qi((n - 1) as i64) * &c.il[n].1;
            }
            let (tlo, thi) = sum_i(d + 1, nmax);
            glo += qi((d - 1) as i64) * tlo;
            ghi += qi((d - 1) as i64) * (thi + tail_i(nmax));
            gq.push((&two_over_lam * glo, &two_over_lam * ghi));
        }
    }
    // c3 = 8 sum_{p>=1} rho_p^2 g_p
    let mut s3lo = Q::zero();
    let mut s3hi = Q::zero();
    for p in 1..=p_keep {
        let (glo, ghi) = &gq[p - 1];
        s3lo += &c.rho_q[p].0 * &c.rho_q[p].0 * glo;
        s3hi += &c.rho_q[p].1 * &c.rho_q[p].1 * ghi;
    }
    // tail: g_p <= p mu_hi, sum_{p>P} p rho_p^2 <= (P+1) r_t^2 * 8/7
    let mu_hi = (&c.e_lambda.1 - &c.il[0].0) / lam;
    s3hi += qi((p_keep + 1) as i64) * &r_t * &r_t * qi(8) / qi(7) * mu_hi;
    let c3 = Iv::hull_q(&(qi(8) * s3lo), &(qi(8) * s3hi));
    Closed { a0, mu, c2, c2_neumann, c3, chi2v }
}

fn run_closed() {
    let c = constants(30);
    let cl = closed_forms(&c, 28);
    println!("YM-R78 closed forms (beta = lambda = 1, weight exp(beta tr U / 2), normalized Haar)");
    println!("I_0(1) {}", show(Iv::hull_q(&c.ib[0].0, &c.ib[0].1)));
    println!("I_1(1) {}", show(Iv::hull_q(&c.ib[1].0, &c.ib[1].1)));
    println!("a_0 = int exp(tau) = 2 I_1(1)            {}", show(cl.a0));
    println!("mu = int int exp(tau([x1,x2])) = e - I_0(1) {}", show(cl.mu));
    for p in 1..=6 {
        println!("rho_{} = I_{}(1)/I_1(1)  {}", p, p + 1, show(c.rho[p]));
    }
    for (i, v) in cl.chi2v.iter().take(5).enumerate() {
        println!("<chi_{}(x1)^2, V> = 2 sum_n min({},n) I_n(1)  {}", i + 1, i + 1, show(*v));
    }
    println!("first winding coefficient c_2 = 4 sum_(p>=1) rho_p^2   {}", show(cl.c2));
    println!("same by Neumann's identity sum_k I_k(1)^2 = I_0(2)        {}", show(cl.c2_neumann));
    assert!(cl.c2.overlaps(cl.c2_neumann));
    println!("first magnetic coefficient c_3 = 8 sum_(p>=1) rho_p^2 (<chi_(p+1)^2,V> - mu)  {}", show(cl.c3));
}

// ------------------------------------------------------------------------------------------
// Transfer computation

#[derive(Clone, Copy, Debug)]
struct State {
    p: usize,
    q: usize,
    l: usize,
}

fn pl_index(p: usize, l: usize) -> usize {
    p * (p + 1) / 2 + l
}

struct Transfer {
    states: Vec<State>,
    /// <Psi_i, V_K Psi_j> / sqrt(n_i n_j), normalized basis, V_K = e^lambda * Taylor_K(e^{-2 lambda w})
    v: M,
    /// eigenvalues d_j = rho_p rho_q of (K x K) P
    d: Vec<Iv>,
    /// e_j = [p > 0] + [q > 0]
    e: Vec<usize>,
    /// bound on || D - D_N ||_1 (dropped harmonic degrees)
    tau_n: f64,
    /// bound on || V - V_K ||_inf
    eps_v: f64,
    /// bound on || D_N ||_1
    d_trace: f64,
    /// sup norm of V: e^lambda (upper bound)
    v_sup: f64,
}

fn build_transfer(c: &Constants, n: usize, kt: usize, verbose: bool) -> Transfer {
    assert!(c.lambda == qi(1) && c.beta == qi(1));
    let rmax = n + kt + 1;
    let mt: Vec<Vec<Q>> = (0..=n).map(|a| (0..=rmax).map(|r| mom_theta(a, r)).collect()).collect();
    // exact normalizations and orthogonality checks
    let npl = pl_index(n, n) + 1;
    let mut rnorm = vec![Q::zero(); npl];
    for p in 0..=n {
        for l in 0..=p {
            rnorm[pl_index(p, l)] = radial(p, l, p, l, 0, &mt);
            assert!(rnorm[pl_index(p, l)] > Q::zero());
            for pp in 0..p {
                if pp >= l {
                    assert!(radial(p, l, pp, l, 0, &mt).is_zero(), "radial orthogonality");
                }
            }
        }
        // class functions: G_{p,0} = U_p = chi_{p+1}, unit norm
        assert!(rnorm[pl_index(p, 0)] == Q::one());
    }
    for l in 0..=n {
        assert!(angular(l, l, 0) == Q::new(BigInt::one(), BigInt::from(2 * l + 1)));
        for ll in 0..l {
            assert!(angular(l, ll, 0).is_zero(), "Legendre orthogonality");
        }
    }
    if verbose {
        println!("basis checks: Gegenbauer radial orthogonality, unit-norm characters, Legendre orthogonality: exact");
    }
    // Taylor coefficients (-2 lambda)^k / k!
    let ck: Vec<Iv> = (0..kt)
        .map(|k| {
            let v = Q::new(pow2(k) * if k % 2 == 1 { -BigInt::one() } else { BigInt::one() }, fact(k));
            Iv::from_q(&v)
        })
        .collect();
    // normalized radial table rn[(p,l)][(p',l')][k], only for l+l' even and p+p' even
    let mut rn: Vec<Vec<Vec<Iv>>> = vec![vec![Vec::new(); npl]; npl];
    for p in 0..=n {
        for l in 0..=p {
            for pp in 0..=n {
                for ll in 0..=pp {
                    if (l + ll) % 2 == 1 || (p + pp) % 2 == 1 {
                        continue;
                    }
                    let i = pl_index(p, l);
                    let j = pl_index(pp, ll);
                    let norm = Iv::from_q(&(&rnorm[i] * &rnorm[j])).sqrt();
                    let row: Vec<Iv> =
                        (0..kt).map(|k| Iv::from_q(&radial(p, l, pp, ll, k, &mt)).div(norm)).collect();
                    rn[i][j] = row;
                }
            }
        }
    }
    let mut an: Vec<Vec<Vec<Iv>>> = vec![vec![Vec::new(); n + 1]; n + 1];
    for l in 0..=n {
        for ll in 0..=n {
            if (l + ll) % 2 == 1 {
                continue;
            }
            let norm = Iv::from_q(&Q::new(BigInt::one(), BigInt::from((2 * l + 1) * (2 * ll + 1)))).sqrt();
            an[l][ll] = (0..kt).map(|k| Iv::from_q(&angular(l, ll, k)).div(norm)).collect();
        }
    }
    let mut states = Vec::new();
    for p in 0..=n {
        for q in 0..=n {
            for l in 0..=p.min(q) {
                states.push(State { p, q, l });
            }
        }
    }
    let dim = states.len();
    let e_l = Iv::hull_q(&c.e_lambda.0, &c.e_lambda.1);
    let mut v = zeros(dim);
    for (i, si) in states.iter().enumerate() {
        for (j, sj) in states.iter().enumerate() {
            if (si.p + sj.p) % 2 == 1 || (si.q + sj.q) % 2 == 1 || (si.l + sj.l) % 2 == 1 {
                continue;
            }
            let a = &rn[pl_index(si.p, si.l)][pl_index(sj.p, sj.l)];
            let b = &rn[pl_index(si.q, si.l)][pl_index(sj.q, sj.l)];
            let g = &an[si.l][sj.l];
            let mut s = Iv::zero();
            for k in 0..kt {
                s = s.add(ck[k].mul(a[k]).mul(b[k]).mul(g[k]));
            }
            v[i][j] = e_l.mul(s);
        }
    }
    let d: Vec<Iv> = states.iter().map(|s| c.rho[s.p].mul(c.rho[s.q])).collect();
    let e: Vec<usize> = states.iter().map(|s| (s.p > 0) as usize + (s.q > 0) as usize).collect();
    // ---- truncation bounds (rational, then to f64 upper bounds)
    // ||D - D_N||_1 = sum_{max(p,q) > N} (min(p,q)+1) rho_p rho_q
    //               <= 2 (sum_{p>N} rho_p) (sum_q (q+1) rho_q)
    // with rho_p <= e^{1/4} / (2^{p+1} (p+1)! I_1(1)) and sum_q (q+1) rho_q <= e^{3/4} / (2 I_1(1)).
    let i1lo = &c.ib[1].0;
    let e14 = exp_q(&Q::new(BigInt::one(), BigInt::from(4)), 60).1;
    let e34 = exp_q(&Q::new(BigInt::from(3), BigInt::from(4)), 60).1;
    let first = Q::new(BigInt::one(), pow2(n + 2) * fact(n + 2));
    let geo = Q::new(BigInt::from(2 * (n + 3)), BigInt::from(2 * (n + 3) - 1));
    let sum_rho_tail = &e14 / i1lo * first * geo;
    let sum_qrho = &e34 / (qi(2) * i1lo);
    let tau_n_q = qi(2) * &sum_rho_tail * &sum_qrho;
    let tau_n = Iv::from_q(&tau_n_q).hi;
    // ||V - V_K||_inf <= e^lambda (2 lambda)^K / K!
    let eps_v_q = &c.e_lambda.1 * Q::new(pow2(kt), fact(kt));
    let eps_v = Iv::from_q(&eps_v_q).hi;
    let d_trace = Iv::from_q(&(&sum_qrho * &sum_qrho)).hi;
    let v_sup = Iv::from_q(&c.e_lambda.1).hi;
    if verbose {
        println!("harmonic degree N = {}, Taylor order K = {}, dimension {}", n, kt, dim);
        println!("bound ||D - D_N||_1 <= {:.3e}; ||V - V_K||_inf <= {:.3e}; ||D_N||_1 <= {:.4}", tau_n, eps_v, d_trace);
    }
    Transfer { states, v, d, e, tau_n, eps_v, d_trace, v_sup }
}

/// Error bound for |Tr (M D)^n - Tr (M_K D_N)^n| at operator norm bound m >= ||M||, ||D|| <= dmax,
/// with ||D - D_N||_1 <= tau and ||M - M_K|| <= eps, ||D_N||_1 <= dtr:
///   n m^n dmax^{n-1} tau + n (m + eps)^{n-1} eps dtr dmax^{n-1}.
fn trunc_err(nn: i32, m: f64, dmax: f64, tau: f64, eps: f64, dtr: f64) -> f64 {
    let a = nn as f64 * m.powi(nn) * dmax.powi(nn - 1) * tau;
    let b = nn as f64 * (m + eps).powi(nn - 1) * eps * dtr * dmax.powi(nn - 1);
    // inflate generously for float rounding in the bound itself
    (a + b) * (1.0 + 1e-10)
}

fn log_series(z: &[Iv]) -> Vec<Iv> {
    // z[0] = 1 assumed; L_k = z_k - (1/k) sum_{j=1}^{k-1} j L_j z_{k-j}
    let mut out = vec![Iv::zero()];
    for k in 1..z.len() {
        let mut corr = Iv::zero();
        for j in 1..k {
            corr = corr.add(Iv::exact(j as f64).mul(out[j]).mul(z[k - j]));
        }
        out.push(z[k].sub(corr.div(Iv::exact(k as f64))));
    }
    out
}

fn run_transfer(n: usize, kt: usize) {
    let c = constants(n + 30);
    let cl = closed_forms(&c, 28);
    let t = build_transfer(&c, n, kt, true);
    let dim = t.states.len();
    let sd: Vec<Iv> = t.d.iter().map(|x| x.sqrt()).collect();
    // ---- independent normalization tests inside the basis
    let j0 = 0usize;
    assert!(t.states[j0].p == 0 && t.states[j0].q == 0);
    let v00 = t.v[j0][j0].pm(t.eps_v);
    println!("<1, V 1> from Taylor moments       {}", show(v00));
    println!("mu = e - I_0(1) by characters      {}", show(cl.mu));
    assert!(v00.overlaps(cl.mu));
    for dd in 2..=5usize {
        let idx = t.states.iter().position(|s| s.p == dd - 1 && s.q == 0 && s.l == 0).unwrap();
        let x = t.v[idx][idx].pm(t.eps_v);
        println!("<chi_{}(x1)^2, V>: moments {}  characters {}", dd, show(x), show(cl.chi2v[dd - 1]));
        assert!(x.overlaps(cl.chi2v[dd - 1]));
        let idx2 = t.states.iter().position(|s| s.p == 0 && s.q == dd - 1 && s.l == 0).unwrap();
        assert!(t.v[idx2][idx2].overlaps(t.v[idx][idx]));
    }
    // symmetry of the normalized matrix
    for i in 0..dim {
        for j in 0..i {
            assert!(t.v[i][j].overlaps(t.v[j][i]));
        }
    }
    // ---- the endpoint z = 1: X = D^{1/2} V D^{1/2}
    let mut x = zeros(dim);
    for i in 0..dim {
        for j in 0..dim {
            x[i][j] = sd[i].mul(t.v[i][j]).mul(sd[j]);
        }
    }
    let x2 = matmul(&x, &x);
    let zs1 = trace(&x2);
    let zd1 = trace_prod(&x2, &x2);
    let err_s = trunc_err(2, t.v_sup, 1.0, t.tau_n, t.eps_v, t.d_trace);
    let err_d = trunc_err(4, t.v_sup, 1.0, t.tau_n, t.eps_v, t.d_trace);
    let zs = zs1.pm(err_s);
    let zd = zd1.pm(err_d);
    println!("z = 1 (unmodified Wilson): Z_short = Z_2 / a_0^4 = Tr[(V K P)^2]");
    println!("  truncated value {}  + truncation bound {:.3e}", show(zs1), err_s);
    println!("  enclosure       {}", show(zs));
    println!("z = 1: Z_double = Z_4 / a_0^8 = Tr[(V K P)^4]");
    println!("  truncated value {}  + truncation bound {:.3e}", show(zd1), err_d);
    println!("  enclosure       {}", show(zd));
    let ratio = zs.sqr().div(zd);
    let kappa = ratio.ln();
    println!("marked short/double ratio R(1) = Z_short^2 / Z_double  {}", show(ratio));
    println!("kappa = 2 log Z_short - log Z_double = log R(1)      {}", show(kappa));
    // pure electric control lambda = 0: Tr[(KP)^t] = sum (min(p,q)+1) (rho_p rho_q)^t
    // ---- polynomial in z
    // Y = D^{1/2} (V - I) D^{1/2}; T'(z) = (D + z Y) E(z), E(z) = diag(z^{e_j})
    let mut y = zeros(dim);
    for i in 0..dim {
        for j in 0..dim {
            let w = if i == j { t.v[i][j].sub(Iv::one()) } else { t.v[i][j] };
            y[i][j] = sd[i].mul(w).mul(sd[j]);
        }
    }
    // A(z) = T'(z)^2 = D E D E + z Y E D E + z D E Y E + z^2 Y E Y E
    let mut a: Vec<M> = (0..=6).map(|_| zeros(dim)).collect();
    for j in 0..dim {
        let dj2 = t.d[j].sqr();
        a[2 * t.e[j]][j][j] = a[2 * t.e[j]][j][j].add(dj2);
    }
    for i in 0..dim {
        for j in 0..dim {
            let yij = y[i][j];
            let c1 = 1 + 2 * t.e[j];
            a[c1][i][j] = a[c1][i][j].add(yij.mul(t.d[j]));
            let c2 = 1 + t.e[i] + t.e[j];
            a[c2][i][j] = a[c2][i][j].add(t.d[i].mul(yij));
        }
    }
    for deg in 0..=2usize {
        // Y E_deg Y: columns of the left factor restricted to e_k = deg
        let mut ye = zeros(dim);
        for i in 0..dim {
            for k in 0..dim {
                if t.e[k] == deg {
                    ye[i][k] = y[i][k];
                }
            }
        }
        let p = matmul(&ye, &y);
        for i in 0..dim {
            for j in 0..dim {
                let cc = 2 + deg + t.e[j];
                a[cc][i][j] = a[cc][i][j].add(p[i][j]);
            }
        }
    }
    let zs_poly: Vec<Iv> = (0..=6).map(|cdeg| trace(&a[cdeg])).collect();
    let mut zd_poly = vec![Iv::zero(); 13];
    for c1 in 0..=6 {
        for c2 in 0..=6 {
            zd_poly[c1 + c2] = zd_poly[c1 + c2].add(trace_prod(&a[c1], &a[c2]));
        }
    }
    // coefficient error bounds by Cauchy on |z| = R, best over several R <= 4 < 1/rho_1:
    // ||M_z|| <= 1 + R + R e^lambda, ||D(z)|| <= 1, ||D(z) - D_N(z)||_1 <= R^2 tau_N, ||D_N(z)||_1 <= R^2 ||D_N||_1.
    assert!(4.0 * c.rho[1].hi < 1.0);
    // For R <= 1 every dropped state has e_j >= 1, so ||D(z) - D_N(z)||_1 <= R tau_N.
    let radii = [0.125f64, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0];
    let cerr = |nn: i32, k: usize| -> f64 {
        radii
            .iter()
            .map(|&r| {
                // ||M_z|| = sup |1 + z (V - 1)| <= 1 + R (e^lambda - 1), since e^{-lambda} <= V <= e^lambda
                let mz = (1.0 + r * (t.v_sup - 1.0)) * (1.0 + 1e-15);
                let drop = if r <= 1.0 { r } else { r * r };
                let r2 = r.max(1.0) * r.max(1.0);
                trunc_err(nn, mz, 1.0, drop * t.tau_n, r * t.eps_v, r2 * t.d_trace) / r.powi(k as i32) * (1.0 + 1e-12)
            })
            .fold(f64::INFINITY, f64::min)
    };
    let zs_c: Vec<Iv> = zs_poly.iter().enumerate().map(|(k, x)| x.pm(cerr(2, k))).collect();
    let zd_c: Vec<Iv> = zd_poly.iter().enumerate().map(|(k, x)| x.pm(cerr(4, k))).collect();
    println!(
        "coefficient truncation bounds (Cauchy, best radius): Z_short z^0 {:.3e}, z^6 {:.3e}; Z_double z^0 {:.3e}, z^12 {:.3e}",
        cerr(2, 0), cerr(2, 6), cerr(4, 0), cerr(4, 12)
    );
    assert!(zs_poly[0].contains(1.0) && zd_poly[0].contains(1.0));
    println!("z = 0: Z_short(0) {}  Z_double(0) {}", show(zs_poly[0]), show(zd_poly[0]));
    for (k, x) in zs_c.iter().enumerate() {
        println!("[z^{}] Z_short  {}", k, show(*x));
    }
    for (k, x) in zd_c.iter().enumerate() {
        println!("[z^{}] Z_double {}", k, show(*x));
    }
    // consistency of the polynomial at z = 1 with the direct endpoint computation
    let sum_s = zs_poly.iter().fold(Iv::zero(), |s, x| s.add(*x));
    let sum_d = zd_poly.iter().fold(Iv::zero(), |s, x| s.add(*x));
    assert!(sum_s.overlaps(zs1) && sum_d.overlaps(zd1));
    println!("sum of truncated coefficients at z = 1 agrees with the endpoint traces");
    // series of F = 2 log Z_s - log Z_d (truncated model), up to degree 12
    let mut zs_ext = zs_poly.clone();
    zs_ext.resize(13, Iv::zero());
    let ls = log_series(&zs_ext);
    let ld = log_series(&zd_poly);
    let f: Vec<Iv> = (0..13).map(|k| Iv::exact(2.0).mul(ls[k]).sub(ld[k])).collect();
    for (k, x) in f.iter().enumerate() {
        println!("truncated model [z^{}] (2 log Z_short - log Z_double)  {}", k, show(*x));
    }
    assert!(f[0].contains(0.0) && f[1].contains(0.0));
    // truncated-model value of c_2 is 4 sum_{p=1}^{N} rho_p^2 exactly; compare with closed forms
    // within the truncation bound for the second-order coefficient
    println!("closed form c_2 {}   truncated model {}", show(cl.c2), show(f[2]));
    println!("closed form c_3 {}   truncated model {}", show(cl.c3), show(f[3]));
    let mut partial = Iv::zero();
    for k in 0..13 {
        partial = partial.add(f[k]);
        if k >= 2 {
            println!("partial sum of the truncated series through z^{}: {:.12}", k, partial.mid());
        }
    }
    // ---- rank-one cut checks at sample complex-free rational points (real parameters)
    // Electric parameter zeta and magnetic parameter eta per slab: T(zeta, eta) = (D + eta Y) E(zeta).
    let slab = |zeta: f64, eta: f64| -> M {
        let mut m = zeros(dim);
        for i in 0..dim {
            for j in 0..dim {
                let base = if i == j { t.d[i] } else { Iv::zero() };
                let ej = Iv::exact(zeta.powi(t.e[j] as i32));
                m[i][j] = base.add(Iv::exact(eta).mul(y[i][j])).mul(ej);
            }
        }
        m
    };
    let checks = [(0.0, 0.7, 0.6, -0.4), (0.0, -1.3, 1.0, 1.0), (0.0, 0.0, 0.9, 0.3)];
    for (z0e, z0m, z1e, z1m) in checks {
        let t0 = slab(z0e, z0m);
        let t1 = slab(z1e, z1m);
        let p01 = matmul(&t0, &t1);
        let s = trace(&p01);
        let dbl = trace_prod(&p01, &p01);
        println!(
            "cut slab 0 electric (zeta_0 = 0, eta_0 = {}), slab 1 (zeta, eta) = ({}, {}): Z_double - Z_short^2 in {}",
            z0m, z1e, z1m,
            show(dbl.sub(s.sqr()))
        );
        assert!(dbl.sub(s.sqr()).contains(0.0));
    }
    // a tied magnetic cut alone does not factorize: zeta_0 = 1, eta_0 = 0
    let t0 = slab(1.0, 0.0);
    let t1 = slab(1.0, 1.0);
    let p01 = matmul(&t0, &t1);
    let s = trace(&p01);
    let dbl = trace_prod(&p01, &p01);
    println!("magnetic parameter of slab 0 zero, electric one: Z_double - Z_short^2 in {}", show(dbl.sub(s.sqr())));
    // ---- zeros of the SU(2) polynomials (coefficients enclosed with the truncation bound)
    zeros_and_tail(&zs_c, &zd_c, kappa);
}

// ------------------------------------------------------------------------------------------
// Zeros: floating location, certified counts, and the finite tail inequality

#[derive(Clone, Copy, Debug)]
struct Cx {
    re: f64,
    im: f64,
}

impl Cx {
    fn add(self, o: Cx) -> Cx {
        Cx { re: self.re + o.re, im: self.im + o.im }
    }
    fn sub(self, o: Cx) -> Cx {
        Cx { re: self.re - o.re, im: self.im - o.im }
    }
    fn mul(self, o: Cx) -> Cx {
        Cx { re: self.re * o.re - self.im * o.im, im: self.re * o.im + self.im * o.re }
    }
    fn div(self, o: Cx) -> Cx {
        let d = o.re * o.re + o.im * o.im;
        Cx { re: (self.re * o.re + self.im * o.im) / d, im: (self.im * o.re - self.re * o.im) / d }
    }
    fn abs(self) -> f64 {
        self.re.hypot(self.im)
    }
}

/// Floating zeros of sum_k a_k z^k by the Weierstrass (Durand-Kerner) iteration; locates only.
fn floating_roots(a: &[f64]) -> Vec<Cx> {
    let n = a.len() - 1;
    let lead = a[n];
    let monic: Vec<f64> = a.iter().map(|x| x / lead).collect();
    let eval = |z: Cx| -> Cx {
        let mut s = Cx { re: 0.0, im: 0.0 };
        for k in (0..=n).rev() {
            s = s.mul(z).add(Cx { re: monic[k], im: 0.0 });
        }
        s
    };
    let r0 = monic[0].abs().powf(1.0 / n as f64).max(0.5);
    let mut z: Vec<Cx> = (0..n)
        .map(|k| {
            let t = 0.4 + 2.0 * std::f64::consts::PI * k as f64 / n as f64;
            Cx { re: r0 * t.cos(), im: r0 * t.sin() }
        })
        .collect();
    for _ in 0..2000 {
        let mut delta = 0.0f64;
        for i in 0..n {
            let mut den = Cx { re: 1.0, im: 0.0 };
            for j in 0..n {
                if j != i {
                    den = den.mul(z[i].sub(z[j]));
                }
            }
            let step = eval(z[i]).div(den);
            z[i] = z[i].sub(step);
            delta = delta.max(step.abs());
        }
        if delta < 1e-15 {
            break;
        }
    }
    z.sort_by(|x, y| x.abs().partial_cmp(&y.abs()).unwrap());
    z
}

fn iabs(x: Iv) -> Iv {
    if x.lo >= 0.0 {
        x
    } else if x.hi <= 0.0 {
        Iv { lo: -x.hi, hi: -x.lo }
    } else {
        Iv { lo: 0.0, hi: x.lo.abs().max(x.hi) }
    }
}

/// Certified number of zeros in |z| < r of the real polynomial with coefficient enclosures a
/// (formal degree a.len()-1), by the Schur-Cohn recursion T p = p(0) p - a_n p* in interval
/// arithmetic. None if some comparison |p(0)| vs |a_n| is undecided or the final constant may
/// vanish. A completed count also excludes zeros on |z| = r.
fn schur_cohn(a: &[Iv], r: f64) -> Option<usize> {
    let mut rk = Iv::one();
    let rr = Iv::exact(r);
    let mut p: Vec<Iv> = Vec::new();
    for x in a {
        p.push(x.mul(rk));
        rk = rk.mul(rr);
    }
    fn rec(p: &[Iv]) -> Option<usize> {
        let n = p.len() - 1;
        if n == 0 {
            return if p[0].lo > 0.0 || p[0].hi < 0.0 { Some(0) } else { None };
        }
        let a0 = iabs(p[0]);
        let an = iabs(p[n]);
        let case1 = if a0.lo > an.hi {
            true
        } else if an.lo > a0.hi {
            false
        } else {
            return None;
        };
        let mut b: Vec<Iv> = (0..n).map(|k| p[0].mul(p[k]).sub(p[n].mul(p[n - k]))).collect();
        let scale = b.iter().map(|x| x.mag()).fold(0.0f64, f64::max);
        if scale == 0.0 || !scale.is_finite() {
            return None;
        }
        let s = Iv::exact(scale);
        for x in b.iter_mut() {
            *x = x.div(s);
        }
        let sub = rec(&b)?;
        Some(if case1 { sub } else { n - sub })
    }
    rec(&p)
}

/// Certified number of zeros in |z| < r by Rouche's theorem against q(z) = a ∏ (z - zeta_i), where
/// a is the float midpoint of the leading coefficient and zeta_i are the floating roots:
/// if sum_k |p_k - q_k| r^k < |a| ∏ | r - |zeta_i| | then p and q have the same number of zeros in
/// |z| < r, namely #{i : |zeta_i| < r}, and p has no zero on |z| = r. The coefficients of q are
/// expanded in rectangular complex interval arithmetic. None if the inequality is not verified.
fn rouche_count(p: &[Iv], roots: &[Cx], r: f64) -> Option<usize> {
    let n = p.len() - 1;
    assert!(roots.len() == n);
    let lead = p[n].mid();
    // q coefficients (re, im) as intervals, starting from the constant lead
    let mut qre = vec![Iv::exact(lead)];
    let mut qim = vec![Iv::zero()];
    for z in roots {
        // multiply by (z - zeta): new_k = old_{k-1} - zeta old_k
        let zr = Iv::exact(z.re);
        let zi = Iv::exact(z.im);
        let m = qre.len();
        let mut nre = vec![Iv::zero(); m + 1];
        let mut nim = vec![Iv::zero(); m + 1];
        for k in 0..m {
            // -zeta * old_k
            let re = zr.mul(qre[k]).sub(zi.mul(qim[k])).neg();
            let im = zr.mul(qim[k]).add(zi.mul(qre[k])).neg();
            nre[k] = nre[k].add(re);
            nim[k] = nim[k].add(im);
            nre[k + 1] = nre[k + 1].add(qre[k]);
            nim[k + 1] = nim[k + 1].add(qim[k]);
        }
        qre = nre;
        qim = nim;
    }
    let rr = Iv::exact(r);
    let mut rk = Iv::one();
    let mut diff = Iv::zero();
    for k in 0..=n {
        let d = iabs(p[k].sub(qre[k])).add(iabs(qim[k]));
        diff = diff.add(d.mul(rk));
        rk = rk.mul(rr);
    }
    let mut low = Iv::exact(lead.abs());
    let mut inside = 0usize;
    for z in roots {
        let modulus = Iv::exact(z.re).sqr().add(Iv::exact(z.im).sqr()).sqrt();
        let gap = iabs(modulus.sub(rr));
        if gap.lo <= 0.0 {
            return None;
        }
        low = low.mul(Iv::exact(gap.lo));
        if modulus.hi < r {
            inside += 1;
        } else if modulus.lo <= r {
            return None;
        }
    }
    if diff.hi < low.lo {
        Some(inside)
    } else {
        None
    }
}

/// Report zeros of Z_short and Z_double and the tail inequality for F = 2 log Z_s - log Z_d.
fn zeros_and_tail(zs: &[Iv], zd: &[Iv], kappa: Iv) {
    let mut lower = Vec::new();
    for (name, p) in [("Z_short", zs), ("Z_double", zd)] {
        let mids: Vec<f64> = p.iter().map(|x| x.mid()).collect();
        let roots = floating_roots(&mids);
        println!("{}: degree {}; floating zeros (locate only), by modulus:", name, p.len() - 1);
        for z in &roots {
            println!("    {:+.9} {:+.9} i   |z| = {:.9}", z.re, z.im, z.abs());
        }
        let rmin = roots[0].abs();
        for r in [1.0f64, 1.5, 2.0, 3.0] {
            println!(
                "  certified zeros in |z| < {}: Schur-Cohn {:?}, Rouche {:?}",
                r,
                schur_cohn(p, r),
                rouche_count(p, &roots, r)
            );
        }
        // nearest-zero annulus
        let mut lo_cert = None;
        for f in [1e-6, 1e-5, 1e-4, 1e-3, 1e-2] {
            let a = rmin * (1.0 - f);
            let b = rmin * (1.0 + f);
            let ca = schur_cohn(p, a).or(rouche_count(p, &roots, a));
            let cb = schur_cohn(p, b).or(rouche_count(p, &roots, b));
            if ca == Some(0) && cb.map_or(false, |c| c >= 1) {
                println!(
                    "  certified: no zero in |z| < {:.9}, {} zero(s) in |z| < {:.9}",
                    a,
                    cb.unwrap(),
                    b
                );
                lo_cert = Some(a);
                break;
            }
        }
        // a real nearest zero: certify by a sign change
        if roots[0].im == 0.0 || roots[0].im.abs() < 1e-12 {
            let x0 = roots[0].re;
            let eval = |x: f64| -> Iv {
                let xx = Iv::exact(x);
                let mut s = Iv::zero();
                for k in (0..p.len()).rev() {
                    s = s.mul(xx).add(p[k]);
                }
                s
            };
            let (u, w) = (eval(x0 * (1.0 - 1e-7)), eval(x0 * (1.0 + 1e-7)));
            println!(
                "  sign change on the real axis: {}({:.10}) in {}, {}({:.10}) in {}",
                name,
                x0 * (1.0 - 1e-7),
                show(u),
                name,
                x0 * (1.0 + 1e-7),
                show(w)
            );
        }
        if lo_cert.is_none() {
            println!("  nearest-zero annulus not certified");
            for f in [1e-5, 1e-4, 1e-3, 1e-2, 3e-2, 1e-1, 2e-1] {
                let a = rmin * (1.0 - f);
                if schur_cohn(p, a).or(rouche_count(p, &roots, a)) == Some(0) {
                    println!("  certified zero-free disk |z| < {:.9}", a);
                    lo_cert = Some(a);
                    break;
                }
            }
        }
        match lo_cert {
            Some(a) => lower.push((a, p.len() - 1)),
            None => {
                println!("  no zero-free disk certified");
                return;
            }
        }
    }
    // Tail inequality. If Z(0) = 1, deg Z = d and Z has no zero in |z| < rho, then
    // log Z(z) = sum_i log(1 - z/zeta_i) and |[z^k] log Z| <= d rho^{-k} / k.
    let (rs, ds) = lower[0];
    let (rd, dd) = lower[1];
    println!(
        "tail inequality: |[z^k] F| <= ({} rho_s^-k + {} rho_d^-k)/k with rho_s = {:.9}, rho_d = {:.9}",
        2 * ds, dd, rs, rd
    );
    let r_f = rs.min(rd);
    if r_f > 1.0 {
        // series of F from the coefficient enclosures; partial sums at z = 1 with the tail bound
        let mut zs_ext = zs.to_vec();
        zs_ext.resize(zd.len(), Iv::zero());
        // the interval recursion for the log series overestimates rapidly beyond degree ~24
        let kmax = 24usize;
        let mut zs_k = zs_ext.clone();
        zs_k.resize(kmax + 1, Iv::zero());
        let mut zd_k = zd.to_vec();
        zd_k.resize(kmax + 1, Iv::zero());
        let ls = log_series(&zs_k);
        let ld = log_series(&zd_k);
        let f: Vec<Iv> = (0..=kmax).map(|k| Iv::exact(2.0).mul(ls[k]).sub(ld[k])).collect();
        let mut partial = Iv::zero();
        for k in 0..=kmax {
            partial = partial.add(f[k]);
            let kk = (k + 1) as f64;
            let tail = (2.0 * ds as f64) / kk * rs.powf(-kk) / (1.0 - 1.0 / rs)
                + (dd as f64) / kk * rd.powf(-kk) / (1.0 - 1.0 / rd);
            if k == 3 || k == 6 || k == 12 || k == 16 || k == 20 || k == 24 {
                let enc = partial.pm(tail);
                println!(
                    "  sum of c_k through k = {}: {}  tail bound {:.3e}  enclosure of kappa {}  contains direct enclosure: {}",
                    k,
                    show(partial),
                    tail,
                    show(enc),
                    enc.lo <= kappa.lo && kappa.hi <= enc.hi
                );
            }
        }
        for k in [13usize, 16, 20] {
            println!("  c_{} = {}", k, show(f[k]));
        }
    } else {
        println!("radius below one: the series of F about 0 does not converge at z = 1");
    }
}

// ------------------------------------------------------------------------------------------
// Generic marked analysis for m slabs (used for the YM-R78a review)

fn pmat_mul(a: &[M], b: &[M]) -> Vec<M> {
    let n = a[0].len();
    let mut c: Vec<M> = (0..a.len() + b.len() - 1).map(|_| zeros(n)).collect();
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter().enumerate() {
            let p = matmul(x, y);
            for r in 0..n {
                for s in 0..n {
                    c[i + j][r][s] = c[i + j][r][s].add(p[r][s]);
                }
            }
        }
    }
    c
}

/// T'(z) = (Delta + z Y) E(z), E(z) = diag(z^{e_j}); returns the polynomial coefficients of
/// Z_short = Tr T'^m and Z_double = Tr T'^{2m}, enclosed with the Cauchy truncation bound
/// (trace-norm tail tau at |z| = 1, dropped states with exponents in [e_lo, e_hi], ||M_z|| <=
/// 1 + R (v_sup - 1), ||D(z)|| <= 1 for R <= r_max, Taylor part eps of V), and the endpoint
/// traces at z = 1 with their bounds.
struct MarkedInput {
    delta: Vec<Iv>,
    e: Vec<usize>,
    y: M,
    x1: M,
    tau: f64,
    e_lo: i32,
    e_hi: i32,
    eps: f64,
    dtr: f64,
    v_sup: f64,
    r_max: f64,
}

fn marked_analysis(inp: &MarkedInput, m: usize, show_upto: usize) {
    let dim = inp.delta.len();
    let emax = *inp.e.iter().max().unwrap();
    let mut t: Vec<M> = (0..=emax + 1).map(|_| zeros(dim)).collect();
    for i in 0..dim {
        for j in 0..dim {
            if i == j {
                t[inp.e[j]][i][j] = t[inp.e[j]][i][j].add(inp.delta[j]);
            }
            t[inp.e[j] + 1][i][j] = t[inp.e[j] + 1][i][j].add(inp.y[i][j]);
        }
    }
    let mut pm = t.clone();
    for _ in 1..m {
        pm = pmat_mul(&pm, &t);
    }
    let zs_poly: Vec<Iv> = pm.iter().map(trace).collect();
    let mut zd_poly = vec![Iv::zero(); 2 * pm.len() - 1];
    for a in 0..pm.len() {
        for b in 0..pm.len() {
            zd_poly[a + b] = zd_poly[a + b].add(trace_prod(&pm[a], &pm[b]));
        }
    }
    // trim trailing coefficients that are exactly zero (formal degree = number of marks)
    let radii = [0.125f64, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0];
    let cerr = |nn: i32, k: usize| -> f64 {
        radii
            .iter()
            .filter(|&&r| r <= inp.r_max)
            .map(|&r| {
                let mz = (1.0 + r * (inp.v_sup - 1.0)) * (1.0 + 1e-15);
                let drop = r.powi(inp.e_lo).max(r.powi(inp.e_hi));
                let r2 = r.max(1.0).powi(inp.e_hi);
                trunc_err(nn, mz, 1.0, drop * inp.tau, r * inp.eps, r2 * inp.dtr) / r.powi(k as i32) * (1.0 + 1e-12)
            })
            .fold(f64::INFINITY, f64::min)
    };
    let zs_c: Vec<Iv> = zs_poly.iter().enumerate().map(|(k, x)| x.pm(cerr(m as i32, k))).collect();
    let zd_c: Vec<Iv> = zd_poly.iter().enumerate().map(|(k, x)| x.pm(cerr(2 * m as i32, k))).collect();
    let deg_s = zs_poly.iter().rposition(|x| !(x.lo == 0.0 && x.hi == 0.0)).unwrap();
    let deg_d = zd_poly.iter().rposition(|x| !(x.lo == 0.0 && x.hi == 0.0)).unwrap();
    let zs_c = zs_c[..=deg_s].to_vec();
    let zd_c = zd_c[..=deg_d].to_vec();
    println!("m = {} slabs; Z_short formal degree {}, Z_double formal degree {}", m, deg_s, deg_d);
    // endpoint
    let mut xp = inp.x1.clone();
    for _ in 1..m {
        xp = matmul(&xp, &inp.x1);
    }
    let zs1 = trace(&xp).pm(trunc_err(m as i32, inp.v_sup, 1.0, inp.tau, inp.eps, inp.dtr));
    let zd1 = trace_prod(&xp, &xp).pm(trunc_err(2 * m as i32, inp.v_sup, 1.0, inp.tau, inp.eps, inp.dtr));
    let ratio = zs1.sqr().div(zd1);
    let kappa = ratio.ln();
    println!("  z = 1: Z_short {}  Z_double {}", show(zs1), show(zd1));
    println!("  z = 1: Z_double / Z_short^2 {}", show(zd1.div(zs1.sqr())));
    println!("  z = 1: kappa = 2 log Z_short - log Z_double {}", show(kappa));
    let mut zs_ext = zs_c.clone();
    zs_ext.resize(zd_c.len().max(show_upto + 1), Iv::zero());
    let mut zd_ext = zd_c.clone();
    zd_ext.resize(zd_c.len().max(show_upto + 1), Iv::zero());
    let ls = log_series(&zs_ext);
    let ld = log_series(&zd_ext);
    for k in 0..=show_upto {
        let f = Iv::exact(2.0).mul(ls[k]).sub(ld[k]);
        if !f.contains(0.0) || k + 3 >= show_upto {
            println!("  [z^{}] F  {}", k, show(f));
        } else {
            println!("  [z^{}] F  contains 0 (width {:.1e})", k, f.hi - f.lo);
        }
    }
    zeros_and_tail(&zs_c, &zd_c, kappa);
}

/// The isolated four-edge square (YM-R78a): gauge-invariant functions are class functions of the
/// holonomy; basis chi_d, d = 1..dmax. E(z) = diag(1, z^4 r_d^4), r_d = I_d(1)/I_1(1), and V has
/// the finite character entries V_de = sum_{k=|d-e|+1, step 2}^{d+e-1} 2k I_k(1).
fn run_square(dmax: usize, m: usize) {
    let c = constants(dmax * 2 + 4);
    let mut v = zeros(dmax);
    for d in 1..=dmax {
        for e in 1..=dmax {
            let mut lo = Q::zero();
            let mut hi = Q::zero();
            let mut k = d.abs_diff(e) + 1;
            while k <= d + e - 1 {
                lo += qi(2 * k as i64) * &c.il[k].0;
                hi += qi(2 * k as i64) * &c.il[k].1;
                k += 2;
            }
            v[d - 1][e - 1] = Iv::hull_q(&lo, &hi);
        }
    }
    // r_d = rho_{d-1} in this program's indexing
    let delta: Vec<Iv> = (0..dmax).map(|i| c.rho[i].sqr().sqr()).collect();
    let e: Vec<usize> = (0..dmax).map(|i| if i == 0 { 0 } else { 4 }).collect();
    let sd: Vec<Iv> = delta.iter().map(|x| x.sqrt()).collect();
    let mut y = zeros(dmax);
    let mut x1 = zeros(dmax);
    for i in 0..dmax {
        for j in 0..dmax {
            let w = if i == j { v[i][j].sub(Iv::one()) } else { v[i][j] };
            y[i][j] = sd[i].mul(w).mul(sd[j]);
            x1[i][j] = sd[i].mul(v[i][j]).mul(sd[j]);
        }
    }
    // tail: sum_{d > dmax} r_d^4 with r_d <= e^{1/4} / (2^d d! I_1(1)), ratio <= 1/(2(d+1))^4
    let e14 = exp_q(&Q::new(BigInt::one(), BigInt::from(4)), 60).1;
    let first = &e14 / (qb(pow2(dmax + 1) * fact(dmax + 1)) * &c.ib[1].0);
    let first4 = qpow(&first, 4);
    let tau_q = first4 * Q::new(BigInt::from(16 * (dmax + 2).pow(4)), BigInt::from(16 * (dmax + 2).pow(4) - 1));
    let tau = Iv::from_q(&tau_q).hi;
    let v_sup = Iv::from_q(&c.e_lambda.1).hi;
    let d_trace = delta.iter().fold(Iv::zero(), |s, x| s.add(*x)).hi + tau;
    println!("isolated square, beta = lambda = 1, characters d <= {}; ||D - D_N||_1 <= {:.3e}", dmax, tau);
    let a0 = closed_forms(&c, 28).a0;
    println!("  check V_11 = int exp(tau) = 2 I_1(1): {}  (closed {})", show(v[0][0]), show(a0));
    assert!(v[0][0].overlaps(a0));
    // closed forms of YM-R78a for comparison: 2 sum r_d^{4m}, 2m sum r_d^{4m} sum_{j=1}^{d-1} 2(2j+1) I_{2j+1}(1)
    let mut lead = Iv::zero();
    let mut next = Iv::zero();
    for d in 2..=dmax {
        let r = c.rho[d - 1];
        let mut rp = Iv::one();
        for _ in 0..4 * m {
            rp = rp.mul(r);
        }
        lead = lead.add(Iv::exact(2.0).mul(rp));
        let mut b = Iv::zero();
        for j in 1..d {
            let k = 2 * j + 1;
            b = b.add(Iv::exact(2.0 * k as f64).mul(Iv::hull_q(&c.il[k].0, &c.il[k].1)));
        }
        next = next.add(Iv::exact(2.0 * m as f64).mul(rp).mul(b));
    }
    println!("  YM-R78a closed forms (truncated at d <= {}): degree {} {}  degree {} {}", dmax, 4 * m, show(lead), 4 * m + 1, show(next));
    let inp = MarkedInput { delta, e, y, x1, tau, e_lo: 4, e_hi: 4, eps: 0.0, dtr: d_trace, v_sup, r_max: 4.0 };
    marked_analysis(&inp, m, 4 * m + 3);
}

/// The one-cell torus of this packet with m width-one slabs.
fn run_site(n: usize, kt: usize, m: usize) {
    let c = constants(n + 30);
    let t = build_transfer(&c, n, kt, true);
    let dim = t.states.len();
    let sd: Vec<Iv> = t.d.iter().map(|x| x.sqrt()).collect();
    let mut y = zeros(dim);
    let mut x1 = zeros(dim);
    for i in 0..dim {
        for j in 0..dim {
            let w = if i == j { t.v[i][j].sub(Iv::one()) } else { t.v[i][j] };
            y[i][j] = sd[i].mul(w).mul(sd[j]);
            x1[i][j] = sd[i].mul(t.v[i][j]).mul(sd[j]);
        }
    }
    // closed forms: c_m = 4 sum rho_p^m, c_{m+1} = 4 m sum rho_p^m (<chi_{p+1}^2, V> - mu)
    let cl = closed_forms(&c, 28);
    let mut lead = Iv::zero();
    let mut next = Iv::zero();
    for p in 1..=28 {
        let mut rp = Iv::one();
        for _ in 0..m {
            rp = rp.mul(c.rho[p]);
        }
        lead = lead.add(Iv::exact(4.0).mul(rp));
        next = next.add(Iv::exact(4.0 * m as f64).mul(rp).mul(cl.chi2v[p].sub(cl.mu)));
    }
    println!("one-cell torus, m = {}: closed forms c_m {}  c_(m+1) {}", m, show(lead), show(next));
    let inp = MarkedInput {
        delta: t.d.clone(),
        e: t.e.clone(),
        y,
        x1,
        tau: t.tau_n,
        e_lo: 1,
        e_hi: 2,
        eps: t.eps_v,
        dtr: t.d_trace,
        v_sup: t.v_sup,
        r_max: 4.0,
    };
    marked_analysis(&inp, m, m + 3);
}

// ------------------------------------------------------------------------------------------
// Floating spectrum (exploratory)

fn jacobi_eigenvalues(a: &mut Vec<Vec<f64>>) -> Vec<f64> {
    let n = a.len();
    for _sweep in 0..60 {
        let mut off = 0.0;
        for i in 0..n {
            for j in 0..n {
                if i != j {
                    off += a[i][j] * a[i][j];
                }
            }
        }
        if off < 1e-30 {
            break;
        }
        for p in 0..n {
            for q in p + 1..n {
                if a[p][q].abs() < 1e-300 {
                    continue;
                }
                let theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
                let tt = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
                let tt = if theta == 0.0 { 1.0 } else { tt };
                let cs = 1.0 / (tt * tt + 1.0).sqrt();
                let sn = tt * cs;
                for k in 0..n {
                    let akp = a[k][p];
                    let akq = a[k][q];
                    a[k][p] = cs * akp - sn * akq;
                    a[k][q] = sn * akp + cs * akq;
                }
                for k in 0..n {
                    let apk = a[p][k];
                    let aqk = a[q][k];
                    a[p][k] = cs * apk - sn * aqk;
                    a[q][k] = sn * apk + cs * aqk;
                }
            }
        }
    }
    let mut ev: Vec<f64> = (0..n).map(|i| a[i][i]).collect();
    ev.sort_by(|x, y| y.partial_cmp(x).unwrap());
    ev
}

fn run_spectrum(n: usize, kt: usize) {
    let c = constants(n + 30);
    let t = build_transfer(&c, n, kt, true);
    let dim = t.states.len();
    let mut x = vec![vec![0.0; dim]; dim];
    for i in 0..dim {
        for j in 0..dim {
            x[i][j] = t.d[i].sqrt().mul(t.v[i][j]).mul(t.d[j].sqrt()).mid();
        }
    }
    let ev = jacobi_eigenvalues(&mut x);
    println!("floating eigenvalues of D^(1/2) V D^(1/2) (z = 1 transfer, exploratory):");
    for (k, e) in ev.iter().take(12).enumerate() {
        println!("  nu_{} = {:.12}  ratio to nu_1 {:.9}", k + 1, e, e / ev[0]);
    }
    let zs: f64 = ev.iter().map(|e| e * e).sum();
    let zd: f64 = ev.iter().map(|e| e.powi(4)).sum();
    println!("  from the spectrum: kappa = {:.12}", 2.0 * zs.ln() - zd.ln());
    // sectors by parity of p, q and l
    for sector in 0..8usize {
        let idx: Vec<usize> = (0..dim)
            .filter(|&i| {
                let s = t.states[i];
                (s.p % 2) + 2 * (s.q % 2) + 4 * (s.l % 2) == sector
            })
            .collect();
        if idx.is_empty() {
            continue;
        }
        let mut sub: Vec<Vec<f64>> = idx.iter().map(|&i| idx.iter().map(|&j| x_entry(&t, i, j)).collect()).collect();
        let ev = jacobi_eigenvalues(&mut sub);
        println!(
            "  sector (p mod 2, q mod 2, l mod 2) = ({}, {}, {}), dim {}: top {:.10} {:.10}",
            sector % 2,
            (sector / 2) % 2,
            sector / 4,
            idx.len(),
            ev[0],
            if ev.len() > 1 { ev[1] } else { 0.0 }
        );
    }
}

fn x_entry(t: &Transfer, i: usize, j: usize) -> f64 {
    t.d[i].sqrt().mul(t.v[i][j]).mul(t.d[j].sqrt()).mid()
}

// ------------------------------------------------------------------------------------------
// Monte Carlo over the original link variables (statistical check)

struct Rng(u64, u64, u64, u64);

impl Rng {
    fn new(seed: u64) -> Rng {
        let mut s = seed;
        let mut next = || {
            s = s.wrapping_add(0x9E3779B97F4A7C15);
            let mut z = s;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
            z ^ (z >> 31)
        };
        Rng(next(), next(), next(), next())
    }
    fn u64(&mut self) -> u64 {
        let result = self.1.wrapping_mul(5).rotate_left(7).wrapping_mul(9);
        let t = self.1 << 17;
        self.2 ^= self.0;
        self.3 ^= self.1;
        self.1 ^= self.2;
        self.0 ^= self.3;
        self.2 ^= t;
        self.3 = self.3.rotate_left(45);
        result
    }
    fn unif(&mut self) -> f64 {
        (self.u64() >> 11) as f64 * (1.0 / (1u64 << 53) as f64)
    }
    /// Haar SU(2) as a unit quaternion (Marsaglia 1972).
    fn su2(&mut self) -> [f64; 4] {
        let (x1, x2, s1) = loop {
            let a = 2.0 * self.unif() - 1.0;
            let b = 2.0 * self.unif() - 1.0;
            let s = a * a + b * b;
            if s < 1.0 {
                break (a, b, s);
            }
        };
        let (x3, x4, s2) = loop {
            let a = 2.0 * self.unif() - 1.0;
            let b = 2.0 * self.unif() - 1.0;
            let s = a * a + b * b;
            if s < 1.0 && s > 0.0 {
                break (a, b, s);
            }
        };
        let f = ((1.0 - s1) / s2).sqrt();
        [x1, x2, x3 * f, x4 * f]
    }
}

fn qmul(a: [f64; 4], b: [f64; 4]) -> [f64; 4] {
    [
        a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3],
        a[0] * b[1] + a[1] * b[0] + a[2] * b[3] - a[3] * b[2],
        a[0] * b[2] - a[1] * b[3] + a[2] * b[0] + a[3] * b[1],
        a[0] * b[3] + a[1] * b[2] - a[2] * b[1] + a[3] * b[0],
    ]
}

fn qinv(a: [f64; 4]) -> [f64; 4] {
    [a[0], -a[1], -a[2], -a[3]]
}

/// One sample of the periodic Wilson integrand for period t, divided by a_0^{2t}:
/// returns (full weight, weight with lambda = 0).
fn wilson_sample(rng: &mut Rng, t: usize, beta: f64, lambda: f64, a0: f64) -> (f64, f64) {
    let mut x = [[[0.0; 4]; 2]; 4];
    let mut g = [[0.0; 4]; 4];
    for s in 0..t {
        x[s][0] = rng.su2();
        x[s][1] = rng.su2();
        g[s] = rng.su2();
    }
    let mut electric = 0.0;
    let mut magnetic = 0.0;
    for s in 0..t {
        let s1 = (s + 1) % t;
        for e in 0..2 {
            let u = qmul(qmul(qmul(qinv(x[s][e]), g[s]), x[s1][e]), qinv(g[s]));
            electric += beta * u[0];
        }
        let c = qmul(qmul(qmul(x[s][0], x[s][1]), qinv(x[s][0])), qinv(x[s][1]));
        magnetic += lambda * c[0];
    }
    let norm = a0.powi(2 * t as i32);
    let w0 = electric.exp() / norm;
    (w0 * magnetic.exp(), w0)
}

fn run_mc(samples: u64, seed: u64) {
    let c = constants(30);
    let cl = closed_forms(&c, 28);
    let a0 = cl.a0.mid();
    let threads = 2u64;
    let per = samples / threads;
    let results: Vec<[f64; 16]> = std::thread::scope(|sc| {
        let hs: Vec<_> = (0..threads)
            .map(|th| {
                sc.spawn(move || {
                    let mut rng = Rng::new(seed.wrapping_mul(1000003).wrapping_add(th));
                    // sums and sums of squares: a0 test, mu, Z2, Z2(lambda=0), Z4, Z4(lambda=0)
                    let mut acc = [0.0f64; 16];
                    for _ in 0..per {
                        let u = rng.su2();
                        let w = u[0].exp();
                        acc[0] += w;
                        acc[1] += w * w;
                        let x1 = rng.su2();
                        let x2 = rng.su2();
                        let cm = qmul(qmul(qmul(x1, x2), qinv(x1)), qinv(x2));
                        let v = cm[0].exp();
                        acc[2] += v;
                        acc[3] += v * v;
                        let (z2, z20) = wilson_sample(&mut rng, 2, 1.0, 1.0, a0);
                        acc[4] += z2;
                        acc[5] += z2 * z2;
                        acc[6] += z20;
                        acc[7] += z20 * z20;
                        let (z4, z40) = wilson_sample(&mut rng, 4, 1.0, 1.0, a0);
                        acc[8] += z4;
                        acc[9] += z4 * z4;
                        acc[10] += z40;
                        acc[11] += z40 * z40;
                    }
                    acc
                })
            })
            .collect();
        hs.into_iter().map(|h| h.join().unwrap()).collect()
    });
    let mut acc = [0.0f64; 16];
    for r in &results {
        for k in 0..16 {
            acc[k] += r[k];
        }
    }
    let nn = (per * threads) as f64;
    let est = |k: usize| -> (f64, f64) {
        let m = acc[k] / nn;
        let v = acc[k + 1] / nn - m * m;
        (m, (v / nn).sqrt())
    };
    println!("Monte Carlo over the original link variables: {} samples per estimate, seed {}, two threads", nn, seed);
    let (m, s) = est(0);
    println!("E[exp(tau)]                 {:.7} +- {:.7}   closed 2 I_1(1) = {:.10}", m, s, cl.a0.mid());
    let (m, s) = est(2);
    println!("E[exp(tau([x1,x2]))]        {:.7} +- {:.7}   closed e - I_0(1) = {:.10}", m, s, cl.mu.mid());
    let (m2, s2) = est(4);
    println!("Z_2 / a_0^4 (t = 2)         {:.7} +- {:.7}", m2, s2);
    let (m, s) = est(6);
    println!("same at lambda = 0          {:.7} +- {:.7}", m, s);
    let (m4, s4) = est(8);
    println!("Z_4 / a_0^8 (t = 4)         {:.7} +- {:.7}", m4, s4);
    let (m, s) = est(10);
    println!("same at lambda = 0          {:.7} +- {:.7}", m, s);
    let kappa = 2.0 * m2.ln() - m4.ln();
    let sk = ((2.0 * s2 / m2).powi(2) + (s4 / m4).powi(2)).sqrt();
    println!("kappa = 2 log Z_2 - log Z_4 {:.6} +- {:.6} (independent samples, delta method)", kappa, sk);
    // exact lambda = 0 values: sum_{p,q} (min(p,q)+1) (rho_p rho_q)^t
    for tt in [2i32, 4] {
        let mut s = 0.0;
        for p in 0..25usize {
            for q in 0..25usize {
                s += (p.min(q) + 1) as f64 * (c.rho[p].mid() * c.rho[q].mid()).powi(tt);
            }
        }
        println!("exact lambda = 0, t = {}: sum (min(p,q)+1)(rho_p rho_q)^t = {:.10}", tt, s);
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mode = args.get(1).map(|s| s.as_str()).unwrap_or("closed");
    match mode {
        "closed" => run_closed(),
        "transfer" => {
            let n: usize = args.get(2).map(|s| s.parse().unwrap()).unwrap_or(8);
            let k: usize = args.get(3).map(|s| s.parse().unwrap()).unwrap_or(30);
            run_transfer(n, k);
        }
        "spectrum" => {
            let n: usize = args.get(2).map(|s| s.parse().unwrap()).unwrap_or(6);
            let k: usize = args.get(3).map(|s| s.parse().unwrap()).unwrap_or(30);
            run_spectrum(n, k);
        }
        "square" => {
            let d: usize = args.get(2).map(|s| s.parse().unwrap()).unwrap_or(12);
            let m: usize = args.get(3).map(|s| s.parse().unwrap()).unwrap_or(2);
            run_square(d, m);
        }
        "site" => {
            let n: usize = args.get(2).map(|s| s.parse().unwrap()).unwrap_or(6);
            let k: usize = args.get(3).map(|s| s.parse().unwrap()).unwrap_or(30);
            let m: usize = args.get(4).map(|s| s.parse().unwrap()).unwrap_or(3);
            run_site(n, k, m);
        }
        "mc" => {
            let samples: u64 = args.get(2).map(|s| s.parse().unwrap()).unwrap_or(10_000_000);
            let seed: u64 = args.get(3).map(|s| s.parse().unwrap()).unwrap_or(78);
            run_mc(samples, seed);
        }
        _ => eprintln!("modes: closed | transfer N K | spectrum N K | mc SAMPLES SEED"),
    }
}
