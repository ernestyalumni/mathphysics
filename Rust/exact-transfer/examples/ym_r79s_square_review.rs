//! YM-R79s review checker: the physical SU(2) Wilson transfer on one open spatial square.
//!
//! From Rust/exact-transfer:
//!     cargo run --release --offline --example ym_r79s_square_review -- exact <beta> [D]
//!     cargo run --release --offline --example ym_r79s_square_review -- float <beta> [D]
//!     cargo run --release --offline --example ym_r79s_square_review -- limit
//!
//! Equal electric and magnetic couplings beta (an integer here). Characters chi_d, d >= 1, of the
//! square holonomy are orthonormal; rho_d = I_d(beta)/I_1(beta) is the electric eigenvalue of one
//! link, and the physical transfer has the cyclic traces of K V, K = diag(rho_d^4), V the matrix of
//! multiplication by exp(beta cos theta). Everything below is divided by the vacuum entry V_11.
//!
//! The method is independent of ledger/evidence/YM-R79/square_spectrum.py:
//! * No power series. The ratios r_n = I_{n+1}/I_n come from the backward continued fraction
//!   r_{n-1} = 1/(2n/beta + r_n), started at depth N from 0 <= r_N <= beta/(2(N+1)). The map
//!   x -> 1/(c+x) is decreasing on x >= 0, so an enclosure of r_n gives one of r_{n-1}.
//!   Then rho_d = r_1 r_2 ... r_{d-1}.
//! * No differences of Bessel values. By chi_d chi_e = sum_n chi_n (n = |d-e|+1, step 2, up to
//!   d+e-1) and int exp(beta cos) chi_n dHaar = 2 n I_n/beta, the normalized multiplier is
//!       Vt_de = V_de / V_11 = sum_n n rho_n,
//!   a sum of positive terms.
//! * T = K^(1/2) Vt K^(1/2), T_de = rho_d^2 rho_e^2 Vt_de, is the physical transfer divided by its
//!   vacuum diagonal entry a_1 = 2 exp(-beta) I_1/beta (the note's A/a_1). T_11 = 1, and the
//!   electric-mark Gram is the Schur complement G = T_nn - m m^T, m_d = T_1d = d rho_d^3.
//! * Fixed-point enclosures on the grid 2^-P with outward rounding for rho and T; all later sums and
//!   products are exact integers, and final scalars exact rationals.
//! * Truncation d <= D. For closed paths of positive weights,
//!       Tr T^n - Tr T_D^n <= n sum_{i>D} (T^n)_ii <= n ||T||^(n-1) sum_{i>D} T_ii,
//!   with ||T|| <= S1 sum_e rho_e^2 (Schur test; Vt_de <= S1 = sum_n n rho_n; rho <= 1) and
//!   T_ii <= S1 rho_i^4. Beyond the last computed index L, rho_{n+1}/rho_n <= beta/(2(L+1)).
//! Lines marked "float" are double-precision locations, not certificates.
use std::env;
use std::f64::consts::PI;

use num_bigint::BigInt;
use num_rational::BigRational;
use num_traits::{One, Signed, ToPrimitive, Zero};

type Q = BigRational;

/// Fraction bits of the fixed-point grid.
const P: usize = 400;

fn big(v: u64) -> BigInt {
    BigInt::from(v)
}

fn qi(v: u64) -> Q {
    Q::from_integer(big(v))
}

fn floor_shift(x: &BigInt, s: usize) -> BigInt {
    x >> s
}

fn ceil_shift(x: &BigInt, s: usize) -> BigInt {
    -((-x) >> s)
}

fn div_floor(a: &BigInt, b: &BigInt) -> BigInt {
    assert!(!a.is_negative() && b.is_positive());
    a / b
}

fn div_ceil(a: &BigInt, b: &BigInt) -> BigInt {
    assert!(!a.is_negative() && b.is_positive());
    (a + b - BigInt::one()) / b
}

/// x / 2^s as an exact rational.
fn fx(x: &BigInt, s: usize) -> Q {
    Q::new(x.clone(), BigInt::one() << s)
}

fn to_f(x: &Q) -> f64 {
    let n = x.numer();
    let d = x.denom();
    if n.is_zero() {
        return 0.0;
    }
    let e = n.bits() as i64 - d.bits() as i64;
    let k = 64 - e;
    let t = if k >= 0 {
        (n << (k as usize)) / d
    } else {
        n / (d << ((-k) as usize))
    };
    t.to_f64().unwrap() * 2f64.powi(-(k as i32))
}

/// Decimal string of x with `digits` places, rounded down (up = false) or up (up = true).
fn dec(x: &Q, digits: u32, up: bool) -> String {
    let mut scale = BigInt::one();
    for _ in 0..digits {
        scale *= 10u32;
    }
    let y = x * Q::from_integer(scale.clone());
    let n = if up { y.ceil().to_integer() } else { y.floor().to_integer() };
    let sign = if n.is_negative() { "-" } else { "" };
    let a = n.abs();
    let ip = &a / &scale;
    let fp = (&a % &scale).to_string();
    format!("{}{}.{}{}", sign, ip, "0".repeat(digits as usize - fp.len()), fp)
}

fn qpow(x: &Q, n: u32) -> Q {
    let mut y = Q::one();
    for _ in 0..n {
        y = &y * x;
    }
    y
}

#[derive(Clone)]
struct Iv {
    lo: BigInt,
    hi: BigInt,
}

impl Iv {
    fn zero() -> Iv {
        Iv { lo: BigInt::zero(), hi: BigInt::zero() }
    }
}

/// Enclosures of r_n = I_{n+1}(beta)/I_n(beta), n = 0..=nmax, on the grid 2^-P.
fn bessel_ratios(beta: u64, nmax: usize, depth: usize) -> Vec<Iv> {
    assert!(depth > nmax + 1);
    let b = big(beta);
    let one2 = BigInt::one() << (2 * P);
    // 0 <= r_depth <= beta/(2(depth+1)), since r = 1/(c + r') with r' >= 0.
    let mut r = Iv { lo: BigInt::zero(), hi: div_ceil(&(big(beta) << P), &big(2 * (depth as u64 + 1))) };
    let mut out = vec![Iv::zero(); nmax + 1];
    for n in (1..=depth).rev() {
        let num = big(2 * n as u64) << P;
        let c_lo = div_floor(&num, &b);
        let c_hi = div_ceil(&num, &b);
        // r_{n-1} = 1/(c + r_n), decreasing in r_n and in c.
        r = Iv { lo: div_floor(&one2, &(&c_hi + &r.hi)), hi: div_ceil(&one2, &(&c_lo + &r.lo)) };
        if n - 1 <= nmax {
            out[n - 1] = r.clone();
        }
    }
    out
}

struct Square {
    beta: u64,
    d: usize,
    l: usize,
    r0: Iv,
    rho: Vec<Iv>,
    tlo: Vec<Vec<BigInt>>,
    thi: Vec<Vec<BigInt>>,
    /// >= sum_{i>D} rho_i^4
    tail_rho4: Q,
    /// >= sum_{n>=1} n rho_n
    s1: Q,
    /// >= sum_{e>=1} rho_e^2
    srho2: Q,
}

fn build(beta: u64, d: usize) -> Square {
    let l = std::cmp::max(2 * d + 2, beta as usize / 2 + 64);
    let depth = l + 2 * beta as usize + 600;
    let r = bessel_ratios(beta, l, depth);
    let mut rho = vec![Iv::zero(); l + 1];
    rho[1] = Iv { lo: BigInt::one() << P, hi: BigInt::one() << P };
    for k in 2..=l {
        rho[k] = Iv {
            lo: floor_shift(&(&rho[k - 1].lo * &r[k - 1].lo), P),
            hi: ceil_shift(&(&rho[k - 1].hi * &r[k - 1].hi), P),
        };
    }
    let sq: Vec<Iv> = rho
        .iter()
        .map(|x| Iv { lo: floor_shift(&(&x.lo * &x.lo), P), hi: ceil_shift(&(&x.hi * &x.hi), P) })
        .collect();
    let mut tlo = vec![vec![BigInt::zero(); d]; d];
    let mut thi = vec![vec![BigInt::zero(); d]; d];
    for a in 1..=d {
        for b in a..=d {
            let (mut vlo, mut vhi) = (BigInt::zero(), BigInt::zero());
            let mut n = a.abs_diff(b) + 1;
            while n < a + b {
                vlo += &rho[n].lo * big(n as u64);
                vhi += &rho[n].hi * big(n as u64);
                n += 2;
            }
            let lo = floor_shift(&(&(&sq[a].lo * &sq[b].lo) * &vlo), 2 * P);
            let hi = ceil_shift(&(&(&sq[a].hi * &sq[b].hi) * &vhi), 2 * P);
            assert!(!lo.is_negative() && lo <= hi);
            tlo[a - 1][b - 1] = lo.clone();
            tlo[b - 1][a - 1] = lo;
            thi[a - 1][b - 1] = hi.clone();
            thi[b - 1][a - 1] = hi;
        }
    }
    // The vacuum entry is exactly one.
    assert!(tlo[0][0] == BigInt::one() << P && thi[0][0] == BigInt::one() << P);
    let one = Q::one();
    let gamma = Q::new(big(beta), big(2 * (l as u64 + 1)));
    assert!(gamma < one);
    let rl = fx(&rho[l].hi, P);
    let mut s1 = Q::zero();
    for n in 1..=l {
        s1 += fx(&rho[n].hi, P) * qi(n as u64);
    }
    let lq = qi(l as u64);
    s1 += &rl * (&lq * &gamma / (&one - &gamma) + &gamma / ((&one - &gamma) * (&one - &gamma)));
    let mut srho2 = Q::zero();
    for e in 1..=l {
        srho2 += fx(&sq[e].hi, P);
    }
    srho2 += &rl * &rl * &gamma * &gamma / (&one - &gamma * &gamma);
    let mut tail = Q::zero();
    for i in d + 1..=l {
        let s = fx(&sq[i].hi, P);
        tail += &s * &s;
    }
    let g4 = qpow(&gamma, 4);
    tail += qpow(&rl, 4) * &g4 / (&one - &g4);
    Square { beta, d, l, r0: r[0].clone(), rho, tlo, thi, tail_rho4: tail, s1, srho2 }
}

/// (Tr T^2, Tr T^4) of a nonnegative symmetric integer matrix at scale 2^P: scales 2^2P, 2^4P.
fn traces(t: &[Vec<BigInt>]) -> (BigInt, BigInt) {
    let n = t.len();
    let mut z2 = BigInt::zero();
    for a in 0..n {
        for b in 0..n {
            z2 += &t[a][b] * &t[a][b];
        }
    }
    let mut z4 = BigInt::zero();
    for a in 0..n {
        for b in a..n {
            let mut acc = BigInt::zero();
            for k in 0..n {
                acc += &t[a][k] * &t[k][b];
            }
            let sq = &acc * &acc;
            if a == b {
                z4 += sq;
            } else {
                z4 += &sq + &sq;
            }
        }
    }
    (z2, z4)
}

fn to_float_matrix(t: &[Vec<BigInt>], s: usize) -> Vec<Vec<f64>> {
    let scale = 2f64.powi(-(s as i32));
    t.iter().map(|row| row.iter().map(|x| x.to_f64().unwrap() * scale).collect()).collect()
}

/// Cyclic Jacobi: eigenvalues (descending) and eigenvectors (columns of the returned matrix).
fn jacobi(mut a: Vec<Vec<f64>>) -> (Vec<f64>, Vec<Vec<f64>>) {
    let n = a.len();
    let mut v = vec![vec![0.0; n]; n];
    for (i, row) in v.iter_mut().enumerate() {
        row[i] = 1.0;
    }
    for _ in 0..100 {
        let mut off = 0.0;
        let mut diag = 0.0;
        for i in 0..n {
            diag += a[i][i] * a[i][i];
            for j in i + 1..n {
                off += a[i][j] * a[i][j];
            }
        }
        if off <= 1e-32 * diag {
            break;
        }
        for p in 0..n {
            for q in p + 1..n {
                if a[p][q].abs() < 1e-300 {
                    continue;
                }
                let theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
                let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for k in 0..n {
                    let (x, y) = (a[k][p], a[k][q]);
                    a[k][p] = c * x - s * y;
                    a[k][q] = s * x + c * y;
                }
                for k in 0..n {
                    let (x, y) = (a[p][k], a[q][k]);
                    a[p][k] = c * x - s * y;
                    a[q][k] = s * x + c * y;
                }
                for row in v.iter_mut() {
                    let (x, y) = (row[p], row[q]);
                    row[p] = c * x - s * y;
                    row[q] = s * x + c * y;
                }
            }
        }
    }
    let mut idx: Vec<usize> = (0..n).collect();
    idx.sort_by(|&i, &j| a[j][j].partial_cmp(&a[i][i]).unwrap());
    let vals = idx.iter().map(|&i| a[i][i]).collect();
    let vecs = idx.iter().map(|&i| (0..n).map(|k| v[k][i]).collect()).collect();
    (vals, vecs)
}

/// exp(-beta) I_n(beta) by the trapezoid rule on (1/pi) int_0^pi exp(beta(cos t - 1)) cos(n t) dt.
fn scaled_bessel(n: usize, beta: f64) -> f64 {
    let m = 8192;
    let h = PI / m as f64;
    let mut s = 0.0;
    for k in 0..=m {
        let t = k as f64 * h;
        let w = if k == 0 || k == m { 0.5 } else { 1.0 };
        s += w * (beta * (t.cos() - 1.0)).exp() * (n as f64 * t).cos();
    }
    s * h / PI
}

#[derive(Clone, Copy)]
struct C {
    re: f64,
    im: f64,
}

impl C {
    fn new(re: f64, im: f64) -> C {
        C { re, im }
    }
    fn add(self, o: C) -> C {
        C::new(self.re + o.re, self.im + o.im)
    }
    fn sub(self, o: C) -> C {
        C::new(self.re - o.re, self.im - o.im)
    }
    fn mul(self, o: C) -> C {
        C::new(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)
    }
    fn div(self, o: C) -> C {
        let d = o.re * o.re + o.im * o.im;
        C::new((self.re * o.re + self.im * o.im) / d, (self.im * o.re - self.re * o.im) / d)
    }
    fn abs(self) -> f64 {
        self.re.hypot(self.im)
    }
    fn scale(self, s: f64) -> C {
        C::new(self.re * s, self.im * s)
    }
}

/// Z_n(w) = Tr (Omega(w) T)^n, Omega = diag(1, w, w, ...), for n = 4, in double precision.
fn z4_at(t: &[Vec<f64>], w: C) -> C {
    let n = t.len();
    let m: Vec<Vec<C>> = (0..n)
        .map(|a| (0..n).map(|b| if a == 0 { C::new(t[a][b], 0.0) } else { w.mul(C::new(t[a][b], 0.0)) }).collect())
        .collect();
    let mut m2 = vec![vec![C::new(0.0, 0.0); n]; n];
    for a in 0..n {
        for k in 0..n {
            let x = m[a][k];
            for b in 0..n {
                m2[a][b] = m2[a][b].add(x.mul(m[k][b]));
            }
        }
    }
    let mut z = C::new(0.0, 0.0);
    for a in 0..n {
        for b in 0..n {
            z = z.add(m2[a][b].mul(m2[b][a]));
        }
    }
    z
}

/// Roots of sum_j c_j w^j by the Weierstrass (Durand-Kerner) iteration.
fn poly_roots(c: &[C]) -> Vec<C> {
    let deg = c.len() - 1;
    let lead = c[deg];
    let monic: Vec<C> = c.iter().map(|x| x.div(lead)).collect();
    let rad = (0..deg).map(|j| monic[j].abs().powf(1.0 / (deg - j) as f64)).fold(0.0, f64::max);
    let mut z: Vec<C> = (0..deg)
        .map(|k| {
            let a = 2.0 * PI * (k as f64 + 0.25) / deg as f64;
            C::new(a.cos(), a.sin()).scale(rad)
        })
        .collect();
    for _ in 0..2000 {
        for i in 0..deg {
            let mut p = C::new(1.0, 0.0);
            let mut acc = C::new(0.0, 0.0);
            for j in (0..=deg).rev() {
                acc = acc.mul(z[i]).add(monic[j]);
            }
            for k in 0..deg {
                if k != i {
                    p = p.mul(z[i].sub(z[k]));
                }
            }
            z[i] = z[i].sub(acc.div(p));
        }
    }
    z
}

fn isqrt(n: u64) -> u64 {
    let mut x = (n as f64).sqrt() as u64;
    while x * x > n {
        x -= 1;
    }
    while (x + 1) * (x + 1) <= n {
        x += 1;
    }
    x
}

/// Rational lower bound of the Rayleigh quotient <u, M u>/<u, u> for an integer vector u and an
/// entrywise enclosure lo <= M <= hi at scale 2^s.
fn rayleigh_lower(u: &[BigInt], lo: &[Vec<BigInt>], hi: &[Vec<BigInt>], s: usize) -> Q {
    let mut num = BigInt::zero();
    let mut den = BigInt::zero();
    for a in 0..u.len() {
        den += &u[a] * &u[a];
        for b in 0..u.len() {
            let w = &u[a] * &u[b];
            if w.is_negative() {
                num += &w * &hi[a][b];
            } else {
                num += &w * &lo[a][b];
            }
        }
    }
    Q::new(num, den << s)
}

fn int_vector(v: &[f64]) -> Vec<BigInt> {
    let s = 2f64.powi(52);
    let sign = if v.iter().map(|x| x.abs()).fold(0.0, f64::max) == v.iter().cloned().fold(f64::MIN, f64::max) {
        1.0
    } else {
        -1.0
    };
    v.iter().map(|x| BigInt::from((sign * x * s).round() as i64)).collect()
}

/// Smallest k/10^digits with (k/10^digits)^n * c >= target, for c > 0 (an upper bound of
/// (target/c)^(1/n)), found from a float guess and checked exactly.
fn root_upper(c: &Q, target: &Q, n: u32, digits: u32) -> Q {
    let scale = 10u64.pow(digits);
    let guess = (to_f(target) / to_f(c)).powf(1.0 / n as f64);
    let mut k = (guess * scale as f64).floor() as u64;
    k = k.saturating_sub(3);
    loop {
        let x = Q::new(big(k), big(scale));
        if qpow(&x, n) * c >= *target {
            return x;
        }
        k += 1;
    }
}

/// Largest k/10^digits with (k/10^digits)^n * c <= target.
fn root_lower(c: &Q, target: &Q, n: u32, digits: u32) -> Q {
    let scale = 10u64.pow(digits);
    let guess = (to_f(target) / to_f(c)).powf(1.0 / n as f64);
    let mut k = (guess * scale as f64).ceil() as u64 + 3;
    loop {
        let x = Q::new(big(k), big(scale));
        if qpow(&x, n) * c <= *target {
            return x;
        }
        k -= 1;
    }
}

fn exact(beta: u64, d: usize) {
    let sq = build(beta, d);
    let one = Q::one();
    println!(
        "beta={} D={} L={} grid=2^-{}  (continued-fraction Bessel ratios; positive character sums)",
        sq.beta, sq.d, sq.l, P
    );
    println!(
        "I1/I0 in [{}, {}]   rho_2 in [{}, {}]",
        dec(&fx(&sq.r0.lo, P), 15, false),
        dec(&fx(&sq.r0.hi, P), 15, true),
        dec(&fx(&sq.rho[2].lo, P), 15, false),
        dec(&fx(&sq.rho[2].hi, P), 15, true)
    );
    let (z2lo, z4lo) = traces(&sq.tlo);
    let (z2hi, z4hi) = traces(&sq.thi);
    let tcap = &sq.s1 * &sq.srho2;
    let base = &sq.s1 * &sq.tail_rho4;
    let tail2 = qi(2) * &tcap * &base;
    let tail4 = qi(4) * qpow(&tcap, 3) * &base;
    let z2 = (fx(&z2lo, 2 * P), fx(&z2hi, 2 * P) + &tail2);
    let z4 = (fx(&z4lo, 4 * P), fx(&z4hi, 4 * P) + &tail4);
    println!(
        "tails: sum_(i>D) rho^4 <= {:.3e}  S1 <= {:.4}  ||T|| <= {:.4}  added to Tr T^2: {:.3e}, to Tr T^4: {:.3e}",
        to_f(&sq.tail_rho4),
        to_f(&sq.s1),
        to_f(&tcap),
        to_f(&tail2),
        to_f(&tail4)
    );
    println!("Tr T^2 in [{}, {}]", dec(&z2.0, 12, false), dec(&z2.1, 12, true));
    println!("Tr T^4 in [{}, {}]", dec(&z4.0, 6, false), dec(&z4.1, 6, true));
    let p_lo = &z4.0 / (&z2.1 * &z2.1);
    let p_hi = &z4.1 / (&z2.0 * &z2.0);
    assert!(Q::zero() < p_lo && p_lo <= p_hi && p_hi < one);
    println!("purity Z4/Z2^2 in [{}, {}]", dec(&p_lo, 15, false), dec(&p_hi, 15, true));
    // -log(1-u) = u + u^2/2 + u^3/3 + ..., u = 1 - purity.
    let (u_lo, u_hi) = (&one - &p_hi, &one - &p_lo);
    let h_lo = &u_lo + &u_lo * &u_lo / qi(2) + qpow(&u_lo, 3) / qi(3);
    let h_hi = &u_hi + &u_hi * &u_hi / qi(2) + qpow(&u_hi, 3) / qi(3) + qpow(&u_hi, 4) / (qi(4) * (&one - &u_hi));
    println!("H_2 = -log purity in [{}, {}]", dec(&h_lo, 12, false), dec(&h_hi, 12, true));

    // Spectrum of T (float), top eigenvector, certified lower bound of eta_1(T).
    let tf = to_float_matrix(&sq.tlo, P);
    let (ev, evec) = jacobi(tf.clone());
    // Any integer vector gives a lower bound; rayleigh_lower handles signs.
    let u = int_vector(&evec[0]);
    let eta_lo = rayleigh_lower(&u, &sq.tlo, &sq.thi, P);
    let b2_hi = &z2.1 / (&eta_lo * &eta_lo) - &one;
    let b_hi = root_upper(&one, &b2_hi, 2, 6);
    // eta_1^4 <= Tr T^4 gives B^2 = Tr T^2/eta_1^2 - 1 >= Z2/sqrt(Z4) - 1 >= 1/sqrt(purity_hi) - 1.
    let s_lo = root_lower(&one, &(&one / &p_hi), 2, 12);
    let b2_lo = &s_lo - &one;
    println!(
        "eta_1(T) >= {}  (exact Rayleigh quotient of a rounded float eigenvector; float eta_1 = {:.12})",
        dec(&eta_lo, 9, false),
        ev[0]
    );
    println!(
        "B^2 = sum_(j>=2) (eta_j/eta_1)^2 in [{}, {}]; B <= {}; B < 0.03: {}",
        dec(&b2_lo, 9, false),
        dec(&b2_hi, 9, true),
        dec(&b_hi, 6, true),
        b2_hi < Q::new(big(9), big(10000))
    );
    println!(
        "float: eta_2/eta_1 = {:.9}  eta_3/eta_1 = {:.9}  B = {:.9}",
        ev[1] / ev[0],
        ev[2] / ev[0],
        (ev.iter().skip(1).map(|x| x * x).sum::<f64>()).sqrt() / ev[0]
    );
    let a1 = 2.0 * scaled_bessel(1, beta as f64) / beta as f64;
    println!(
        "float: a_1 = 2 e^-b I_1/b = {:.9e}; eigenvalues of A = a_1 T: {:.9e} {:.9e} {:.9e}",
        a1,
        a1 * ev[0],
        a1 * ev[1],
        a1 * ev[2]
    );

    // Electric-mark Gram G = T_nn - m m^T (d, e >= 2), at scale 2^2P.
    let n = sq.d - 1;
    let mut glo = vec![vec![BigInt::zero(); n]; n];
    let mut ghi = vec![vec![BigInt::zero(); n]; n];
    for a in 0..n {
        for b in 0..n {
            glo[a][b] = (&sq.tlo[a + 1][b + 1] << P) - &sq.thi[0][a + 1] * &sq.thi[0][b + 1];
            ghi[a][b] = (&sq.thi[a + 1][b + 1] << P) - &sq.tlo[0][a + 1] * &sq.tlo[0][b + 1];
        }
    }
    let r = isqrt(beta);
    let (d0, d1) = (std::cmp::max(2, r / 2) as usize, std::cmp::max(2, r) as usize);
    let flat: Vec<BigInt> = (2..=sq.d).map(|k| if k >= d0 && k <= d1 { BigInt::one() } else { BigInt::zero() }).collect();
    let lam_flat = rayleigh_lower(&flat, &glo, &ghi, 2 * P);
    let author = Q::new(big(372411), big(100000));
    println!(
        "G, flat vector on dimensions {}..{}: Rayleigh >= {}  (> 3.72411: {};  lambda^2 (4/5)^8 > 2: {})",
        d0,
        d1,
        dec(&lam_flat, 7, false),
        lam_flat > author,
        &lam_flat * &lam_flat * qpow(&Q::new(big(4), big(5)), 8) > qi(2)
    );
    let gf = to_float_matrix(&glo, 2 * P);
    let (gv, gvec) = jacobi(gf);
    let ug = int_vector(&gvec[0]);
    let lam_top = rayleigh_lower(&ug, &glo, &ghi, 2 * P);
    println!(
        "||G|| >= {}  (exact Rayleigh of the float top vector; float ||G|| = {:.9}, next {:.9}; ||G||/eta_1(T) = {:.9})",
        dec(&lam_top, 7, false),
        gv[0],
        gv[1],
        gv[0] / ev[0]
    );
    let mut trg2 = BigInt::zero();
    let mut trg2_up = BigInt::zero();
    for a in 0..n {
        for b in 0..n {
            if glo[a][b].is_positive() {
                trg2 += &glo[a][b] * &glo[a][b];
            } else if ghi[a][b].is_negative() {
                trg2 += &ghi[a][b] * &ghi[a][b];
            }
            let m = std::cmp::max(glo[a][b].abs(), ghi[a][b].abs());
            trg2_up += &m * &m;
        }
    }
    let trg2 = fx(&trg2, 4 * P);
    // Tail of sum G_de^2 over (d or e) > D: G^2 <= 2 T^2 + 2 m_d^2 m_e^2, with
    // sum_{d or e > D} T_de^2 <= tail2, sum_{d>D} m_d^2 <= sum_{d>D} T_dd <= base, sum m^2 <= S1 srho2.
    let trg2_up = fx(&trg2_up, 4 * P) + qi(2) * &tail2 + qi(4) * &base * &tcap;
    println!(
        "Tr G^2 in [{}, {}];  [z^8] H_2 = 2 Tr G^2 >= {}",
        dec(&trg2, 12, false),
        dec(&trg2_up, 12, true),
        dec(&(qi(2) * &trg2), 12, false)
    );
    // |[z^8] H_2| <= (32/8) R^-8, so R^8 <= 2 / Tr G^2.
    let rbound = root_upper(&trg2, &qi(2), 8, 4);
    println!("radius of the germ of H_2 at z = 0: R <= {}  (R^8 Tr G^2 <= 2)", dec(&rbound, 4, true));
    // Z_2(w) = 1 + 2 alpha w + tau w^2, w = z^4: alpha = sum_{d>=2} m_d^2, tau = sum_{d,e>=2} T_de^2.
    let (mut alo, mut ahi, mut tlo2, mut thi2) = (BigInt::zero(), BigInt::zero(), BigInt::zero(), BigInt::zero());
    for a in 1..sq.d {
        alo += &sq.tlo[0][a] * &sq.tlo[0][a];
        ahi += &sq.thi[0][a] * &sq.thi[0][a];
        for b in 1..sq.d {
            tlo2 += &sq.tlo[a][b] * &sq.tlo[a][b];
            thi2 += &sq.thi[a][b] * &sq.thi[a][b];
        }
    }
    let alpha = (fx(&alo, 2 * P), fx(&ahi, 2 * P) + &tail2 / qi(2));
    let tau = (fx(&tlo2, 2 * P), fx(&thi2, 2 * P) + &tail2);
    assert!(&alpha.1 * &alpha.1 < tau.0);
    let zr_lo = root_lower(&tau.1, &one, 8, 6);
    let zr_hi = root_upper(&tau.0, &one, 8, 6);
    println!(
        "Z_2(w) = 1 + 2 alpha w + tau w^2: alpha in [{}, {}], tau in [{}, {}]; alpha^2 < tau, so all 8 zeros of Z_2(z) lie on |z| = tau^(-1/8) in [{}, {}]",
        dec(&alpha.0, 12, false),
        dec(&alpha.1, 12, true),
        dec(&tau.0, 12, false),
        dec(&tau.1, 12, true),
        dec(&zr_lo, 6, false),
        dec(&zr_hi, 6, true)
    );
    // Float: zeros of Z_4(w) from five values on a circle.
    let a_f = to_f(&alpha.0);
    let t_f = to_f(&tau.0);
    let rad = 1.0 / t_f.sqrt();
    let vals: Vec<C> = (0..5)
        .map(|k| {
            let a = 2.0 * PI * k as f64 / 5.0;
            z4_at(&tf, C::new(a.cos(), a.sin()).scale(rad))
        })
        .collect();
    let coef: Vec<C> = (0..5)
        .map(|j| {
            let mut s = C::new(0.0, 0.0);
            for (k, v) in vals.iter().enumerate() {
                let a = -2.0 * PI * (j * k) as f64 / 5.0;
                s = s.add(v.mul(C::new(a.cos(), a.sin())));
            }
            s.scale(1.0 / (5.0 * rad.powi(j as i32)))
        })
        .collect();
    let roots = poly_roots(&coef);
    let w2 = C::new(-a_f / t_f, (t_f - a_f * a_f).sqrt() / t_f);
    let z4w2 = z4_at(&tf, w2);
    let mut mods: Vec<f64> = roots.iter().map(|w| w.abs().powf(0.25)).collect();
    mods.sort_by(|x, y| x.partial_cmp(y).unwrap());
    println!(
        "float: Z_4(w) coefficients {:.6e} {:.6e} {:.6e} {:.6e} {:.6e} (expect 1 and 4 alpha = {:.6e}); |z| of its zeros: {:.6} {:.6} {:.6} {:.6}; |Z_4| at the zero of Z_2: {:.3e}",
        coef[0].re,
        coef[1].re,
        coef[2].re,
        coef[3].re,
        coef[4].re,
        4.0 * a_f,
        mods[0],
        mods[1],
        mods[2],
        mods[3],
        z4w2.abs()
    );
}

/// Double-precision spectrum at larger beta, for the approach to the Gaussian limit.
fn float(beta: u64, d: usize) {
    let b = beta as f64;
    let l = std::cmp::max(2 * d + 2, beta as usize / 2 + 64);
    let depth = l + 2 * beta as usize + 600;
    let mut r = vec![0.0; l + 1];
    let mut x = 0.0;
    for n in (1..=depth).rev() {
        x = 1.0 / (2.0 * n as f64 / b + x);
        if n - 1 <= l {
            r[n - 1] = x;
        }
    }
    let mut rho = vec![0.0; l + 1];
    rho[1] = 1.0;
    for k in 2..=l {
        rho[k] = rho[k - 1] * r[k - 1];
    }
    let mut t = vec![vec![0.0; d]; d];
    for a in 1..=d {
        for c in 1..=d {
            let mut v = 0.0;
            let mut n = a.abs_diff(c) + 1;
            while n < a + c {
                v += n as f64 * rho[n];
                n += 2;
            }
            t[a - 1][c - 1] = rho[a] * rho[a] * rho[c] * rho[c] * v;
        }
    }
    let (ev, _) = jacobi(t.clone());
    let mut g = vec![vec![0.0; d - 1]; d - 1];
    for a in 0..d - 1 {
        for c in 0..d - 1 {
            g[a][c] = t[a + 1][c + 1] - t[0][a + 1] * t[0][c + 1];
        }
    }
    let (gv, _) = jacobi(g);
    let a1 = 2.0 * scaled_bessel(1, b) / b;
    let b2: f64 = ev.iter().skip(1).map(|x| (x / ev[0]).powi(2)).sum();
    let u2 = b2;
    let u4: f64 = ev.iter().skip(1).map(|x| (x / ev[0]).powi(4)).sum();
    let h2 = 2.0 * (1.0 + u2).ln() - (1.0 + u4).ln();
    println!(
        "float beta={} D={}: eta(A) = {:.9e} {:.9e} {:.9e}; eta2/eta1 = {:.9}; B = {:.9}; H_2 = {:.9e}; ||G|| = {:.6}; ||G||/eta1(T) = {:.9}; ||G|| beta^-3/2 = {:.9}; rho_(D+1) = {:.2e}",
        beta,
        d,
        a1 * ev[0],
        a1 * ev[1],
        a1 * ev[2],
        ev[1] / ev[0],
        b2.sqrt(),
        h2,
        gv[0],
        gv[0] / ev[0],
        gv[0] / b.powf(1.5),
        rho[d + 1]
    );
}

/// The Gaussian limit: odd Hermite spectrum, and the limit of the Schur complement a_1 G.
fn limit() {
    let q = 3.0 - 2.0 * 2f64.sqrt();
    let a = 8f64.sqrt();
    let r = q * q;
    let lam: Vec<f64> = (0..60).map(|j| q.powf(1.5 + 2.0 * j as f64)).collect();
    println!("q = 3 - 2 sqrt 2 = {:.15}; r = q^2 = {:.15}; eta_1 = q^(3/2) = {:.15}, eta_2 = q^(7/2) = {:.15}", q, r, lam[0], lam[1]);
    println!(
        "trace q^(3/2)/(1-q^2) = {:.15} vs (2 - sqrt 2)/8 = {:.15}",
        lam[0] / (1.0 - r),
        (2.0 - 2f64.sqrt()) / 8.0
    );
    println!("B_inf = (r^2/(1-r^2))^(1/2) = {:.12}", (r * r / (1.0 - r * r)).sqrt());
    for m in 2..=6 {
        let rm = r.powi(m);
        println!("H_{} -> log((1+r^m)/(1-r^m)) = {:.12e}", m, ((1.0 + rm) / (1.0 - rm)).ln());
    }
    println!("log(17/(12 sqrt 2)) = {:.12e}", (17.0 / (12.0 * 2f64.sqrt())).ln());
    // psi'_{2j+1}(0)^2 on the half line = (4 a^(3/2)/sqrt pi) (2j+1) C(2j,j)/4^j.
    let mut c = 1.0; // C(2j,j)/4^j
    let mut dsq = vec![0.0; 60];
    for j in 0..60 {
        if j > 0 {
            c *= (2 * j - 1) as f64 / (2 * j) as f64;
        }
        dsq[j] = 4.0 * a.powf(1.5) / PI.sqrt() * (2 * j + 1) as f64 * c;
    }
    let kappa: f64 = (0..60).map(|j| lam[j] * dsq[j]).sum();
    println!("kappa = sum lambda_j psi_j'(0)^2 = {:.15} vs 2/sqrt(2 pi) = {:.15}", kappa, 2.0 / (2.0 * PI).sqrt());
    // Limit of a_1 G: compression of diag(lambda) to the complement of w, w_j^2 = lambda_j psi_j'(0)^2.
    // Its eigenvalues mu solve sum_j w_j^2/(lambda_j - mu) = 0, one in each gap (lambda_{k+1}, lambda_k).
    let f = |mu: f64| -> f64 { (0..60).map(|j| lam[j] * dsq[j] / (lam[j] - mu)).sum() };
    for k in 0..3 {
        let (mut lo, mut hi) = (lam[k + 1], lam[k]);
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            if f(mid) < 0.0 {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let mu = 0.5 * (lo + hi);
        println!(
            "limit a_1 G eigenvalue {}: mu = {:.12e} = {:.9} eta_1 = {:.9} eta_{}; ||G|| beta^-3/2 -> mu sqrt(pi/2) = {:.9}",
            k + 1,
            mu,
            mu / lam[0],
            mu / lam[k + 1],
            k + 2,
            mu * (PI / 2.0).sqrt()
        );
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mode = args.get(1).map(|s| s.as_str()).unwrap_or("limit");
    let beta: u64 = args.get(2).map(|s| s.parse().unwrap()).unwrap_or(128);
    let default_d = (6.0 * (beta as f64).sqrt()).ceil() as usize + 12;
    let d: usize = args.get(3).map(|s| s.parse().unwrap()).unwrap_or(default_d);
    match mode {
        "exact" => exact(beta, d),
        "float" => float(beta, d),
        "limit" => limit(),
        _ => panic!("mode: exact | float | limit"),
    }
}
