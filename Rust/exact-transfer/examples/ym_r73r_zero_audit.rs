//! YM-R73r: independent audit of the YM-R73 slab-zero computations.
//!
//! From Rust/exact-transfer:
//!     cargo run --release --offline --example ym_r73r_zero_audit -- <mode>
//! Modes: selftest, control, normalize, s3norm, s3m8, segment, witness, equimodular, branch.
//!
//! This program shares no code with ym_r73_slab_zeros.rs. It works on the unreduced cut
//! configurations, averages the vertex gauge explicitly at the far end of each slab, obtains the
//! bridge-conditional magnetic moment as a ratio of matrix powers of the dressed and the free
//! one-step kernels, counts zeros in a disk by the inertia of the Hermite (Schur-Cohn) Bezoutian
//! matrix (Sylvester's law of inertia, exact rational elimination), and computes gcds by the
//! Euclidean algorithm over Q. Nearest-zero moduli are bracketed by exact bisection on the radius;
//! floating roots (marked "~") only describe locations.
//!
//! Slab kernel. For cut configurations x (left) and y (right, after the gauge average),
//!     T(x,y;z) = prod_e (1 + z (p_e - 1)) * (1 + z (G - 1)),
//! with p_e = |G_link| k^w(x_e, y_e) the electric bridge mass of link e relative to Haar and
//! G = [(D K)^w](x,y) / (c^w K^w(x,y)) the bridge-conditional magnetic weight; D is the slice weight
//! (left slice included, right cut excluded) and c a scalar normalization (c = 1: YM-R71/YM-R73).
//! A(z) = T P / |X| as a matrix; Z_s = Tr prod_b A_b, Z_d = Tr (prod_b A_b)^2.

use exact_transfer::exact::{lcm, ln, to_f64, Q};
use num_bigint::BigInt;
use num_traits::{One, Signed, Zero};
use std::env;

type P = Vec<Q>;
type PM = Vec<Vec<P>>;
type IP = Vec<BigInt>;
type IPM = Vec<Vec<IP>>;

fn qq(n: i64, d: i64) -> Q {
    Q::new(BigInt::from(n), BigInt::from(d))
}

fn qi(n: i64) -> Q {
    Q::from_integer(BigInt::from(n))
}

fn qs(x: &Q) -> String {
    if x.denom().is_one() {
        format!("{}", x.numer())
    } else {
        format!("{}/{}", x.numer(), x.denom())
    }
}

// ------------------------------------------------------------------ polynomials over Q

fn ptrim(mut p: P) -> P {
    while p.len() > 1 && p.last().unwrap().is_zero() {
        p.pop();
    }
    if p.is_empty() {
        p.push(Q::zero());
    }
    p
}

fn pdeg(p: &P) -> usize {
    p.len() - 1
}

fn pzero(p: &P) -> bool {
    p.iter().all(|c| c.is_zero())
}

fn pmul(a: &P, b: &P) -> P {
    let mut c = vec![Q::zero(); a.len() + b.len() - 1];
    for (i, x) in a.iter().enumerate() {
        if x.is_zero() {
            continue;
        }
        for (j, y) in b.iter().enumerate() {
            if !y.is_zero() {
                c[i + j] += x * y;
            }
        }
    }
    ptrim(c)
}

fn padd(a: &P, b: &P) -> P {
    let n = a.len().max(b.len());
    ptrim(
        (0..n)
            .map(|i| a.get(i).cloned().unwrap_or_else(Q::zero) + b.get(i).cloned().unwrap_or_else(Q::zero))
            .collect(),
    )
}

fn pscale(a: &P, c: &Q) -> P {
    ptrim(a.iter().map(|x| x * c).collect())
}

fn peval(p: &P, z: &Q) -> Q {
    let mut acc = Q::zero();
    for c in p.iter().rev() {
        acc = acc * z + c;
    }
    acc
}

/// Remainder of a by b over Q.
fn prem(a: &P, b: &P) -> P {
    let mut r = ptrim(a.clone());
    let db = pdeg(b);
    let lb = b[db].clone();
    while !pzero(&r) && pdeg(&r) >= db {
        let dr = pdeg(&r);
        let coef = &r[dr] / &lb;
        for j in 0..=db {
            let t = &coef * &b[j];
            r[dr - db + j] -= t;
        }
        assert!(r[dr].is_zero());
        r.pop();
        r = ptrim(r);
    }
    r
}

/// Monic gcd over Q (Euclid, remainders made monic at each step).
fn pgcd(a: &P, b: &P) -> P {
    let monic = |p: P| -> P {
        let lc = p.last().unwrap().clone();
        p.iter().map(|c| c / &lc).collect()
    };
    let (mut x, mut y) = (monic(ptrim(a.clone())), monic(ptrim(b.clone())));
    if pdeg(&x) < pdeg(&y) {
        std::mem::swap(&mut x, &mut y);
    }
    while !pzero(&y) {
        let r = prem(&x, &y);
        x = y;
        y = if pzero(&r) { r } else { monic(r) };
    }
    x
}

/// Formal log series of p with p(0) = 1, up to the given order.
fn log_series(p: &P, order: usize) -> Vec<Q> {
    assert!(p[0].is_one());
    let get = |k: usize| if k < p.len() { p[k].clone() } else { Q::zero() };
    let mut l = vec![Q::zero(); order + 1];
    // p' = p l'  =>  k p_k = sum_{j=1}^{k} j l_j p_{k-j}
    for k in 1..=order {
        let mut acc = qi(k as i64) * get(k);
        for j in 1..k {
            acc -= qi(j as i64) * &l[j] * get(k - j);
        }
        l[k] = acc / qi(k as i64);
    }
    l
}

// ------------------------------------------------------------------ zero counts in disks

/// Inertia (positive, negative, zero) of a real symmetric matrix by exact congruence elimination.
fn inertia(mut a: Vec<Vec<Q>>) -> (usize, usize, usize) {
    let n = a.len();
    let (mut pos, mut neg) = (0usize, 0usize);
    let mut k = 0;
    while k < n {
        let mut piv = (k..n).find(|&i| !a[i][i].is_zero());
        if piv.is_none() {
            let mut found = None;
            'outer: for i in k..n {
                for j in (i + 1)..n {
                    if !a[i][j].is_zero() {
                        found = Some((i, j));
                        break 'outer;
                    }
                }
            }
            match found {
                None => break,
                Some((i, j)) => {
                    // congruence by the elementary matrix adding coordinate j to coordinate i
                    for col in 0..n {
                        let t = a[j][col].clone();
                        a[i][col] += t;
                    }
                    for row in 0..n {
                        let t = a[row][j].clone();
                        a[row][i] += t;
                    }
                    assert!(!a[i][i].is_zero());
                    piv = Some(i);
                }
            }
        }
        let p = piv.unwrap();
        a.swap(p, k);
        for row in a.iter_mut() {
            row.swap(p, k);
        }
        let d = a[k][k].clone();
        if d.is_positive() {
            pos += 1;
        } else {
            neg += 1;
        }
        for i in (k + 1)..n {
            if a[i][k].is_zero() {
                continue;
            }
            let f = &a[i][k] / &d;
            for j in (k + 1)..n {
                if !a[k][j].is_zero() {
                    let t = &f * &a[k][j];
                    a[i][j] -= t;
                }
            }
            a[i][k] = Q::zero();
        }
        for j in (k + 1)..n {
            a[k][j] = Q::zero();
        }
        k += 1;
    }
    (pos, neg, n - pos - neg)
}

/// Inertia of an integer symmetric matrix by fraction-free (Bareiss) symmetric elimination with
/// diagonal pivoting: the pivots are ratios d_k / d_{k-1} of leading principal minors of the
/// permuted matrix (Jacobi). Returns None if every remaining diagonal entry vanishes while the
/// remaining block is nonzero (the caller then uses the rational congruence elimination).
fn inertia_bareiss(mut a: Vec<Vec<BigInt>>) -> Option<(usize, usize, usize)> {
    let n = a.len();
    let (mut pos, mut neg) = (0usize, 0usize);
    let mut prev = BigInt::one();
    for k in 0..n {
        let piv = match (k..n).find(|&i| !a[i][i].is_zero()) {
            Some(p) => p,
            None => {
                let rest_zero = (k..n).all(|i| (k..n).all(|j| a[i][j].is_zero()));
                return if rest_zero { Some((pos, neg, n - pos - neg)) } else { None };
            }
        };
        a.swap(piv, k);
        for row in a.iter_mut() {
            row.swap(piv, k);
        }
        let d = a[k][k].clone();
        if (d.is_positive()) == (prev.is_positive()) {
            pos += 1;
        } else {
            neg += 1;
        }
        for i in (k + 1)..n {
            for j in (k + 1)..n {
                let num = &d * &a[i][j] - &a[i][k] * &a[k][j];
                let (q, r) = (&num / &prev, &num % &prev);
                assert!(r.is_zero(), "Bareiss division must be exact");
                a[i][j] = q;
            }
        }
        for i in (k + 1)..n {
            a[i][k] = BigInt::zero();
            a[k][i] = BigInt::zero();
        }
        prev = d;
    }
    Some((pos, neg, 0))
}

/// Number of zeros of p (real coefficients, p(0) != 0) in |z| < r, counted with multiplicity.
/// Hermite: with q(z) = p(rz), q*(z) = z^n q(1/z) and
///     (q*(z) q*(w) - q(z) q(w)) / (1 - z w) = sum_{i,j<n} H_ij z^i w^j,
/// the matrix H has as many positive eigenvalues as q has zeros in |z| < 1 and as many negative
/// ones as zeros in |z| > 1, provided H is nonsingular. H is singular exactly when q and q* have a
/// common zero (a zero on |z| = 1 or a pair zeta, 1/conj(zeta)); then None is returned.
fn hermite_count(p: &P, r: &Q) -> Option<usize> {
    let p = ptrim(p.clone());
    assert!(!p[0].is_zero());
    let n = pdeg(&p);
    if n == 0 {
        return Some(0);
    }
    let mut coeff = Vec::with_capacity(n + 1);
    let mut rk = Q::one();
    for k in 0..=n {
        coeff.push(&p[k] * &rk);
        rk = rk * r;
    }
    // integer scaling (a positive factor leaves the inertia unchanged)
    let mut den = BigInt::one();
    for c in &coeff {
        den = lcm(&den, c.denom());
    }
    let ints: Vec<BigInt> = coeff.iter().map(|c| c.numer() * (&den / c.denom())).collect();
    let nij = |i: usize, j: usize| -> BigInt { &ints[n - i] * &ints[n - j] - &ints[i] * &ints[j] };
    let mut h = vec![vec![BigInt::zero(); n]; n];
    for i in 0..n {
        for j in 0..n {
            let prev = if i > 0 && j > 0 { h[i - 1][j - 1].clone() } else { BigInt::zero() };
            h[i][j] = prev + nij(i, j);
        }
    }
    let (pos, neg, zero) = match inertia_bareiss(h.clone()) {
        Some(t) => t,
        None => inertia(h.into_iter().map(|row| row.into_iter().map(Q::from_integer).collect()).collect()),
    };
    if zero > 0 {
        None
    } else {
        assert_eq!(pos + neg, n);
        Some(pos)
    }
}

/// The rational of smallest denominator in [lo, hi] (0 < lo < hi), by continued fractions.
fn simplest_between(lo: f64, hi: f64) -> Q {
    fn rec(lo: f64, hi: f64, depth: usize) -> (i128, i128) {
        let n = lo.ceil();
        if n <= hi || depth > 40 {
            return (n as i128, 1);
        }
        let f = lo.floor();
        let (a, b) = rec(1.0 / (hi - f), 1.0 / (lo - f), depth + 1);
        // f + b/a
        (f as i128 * a + b, a)
    }
    let (n, d) = rec(lo, hi, 0);
    Q::new(BigInt::from(n), BigInt::from(d))
}

/// Exact bracket [lo, hi) of the smallest modulus of a zero of p, by bisection on dyadic radii:
/// no zero in |z| <= lo (count 0 and nonsingular), at least one in |z| < hi. Relative width 2^-bits.
fn nearest_modulus(p: &P, bits: u32) -> Option<(Q, Q, usize)> {
    if pdeg(p) == 0 {
        return None;
    }
    let count = |r: &Q| -> Option<usize> {
        // nudge off a singular radius
        let mut rr = r.clone();
        for _ in 0..4 {
            if let Some(c) = hermite_count(p, &rr) {
                return Some(c);
            }
            rr = &rr * qq(1_000_000_007, 1_000_000_000);
        }
        None
    };
    // fast path: a floating proposal checked by two exact counts at relative distance ~2^-bits,
    // at the rationals of smallest denominator in the target intervals (small radii keep the
    // Bezoutian entries short)
    if let Some(r0) = float_roots(p).first() {
        let rho = r0.abs();
        if rho.is_finite() && rho > 0.0 {
            let eps = 2f64.powi(-(bits as i32) - 1);
            let (lo, hi) = (simplest_between(rho * (1.0 - 2.0 * eps), rho * (1.0 - eps)), simplest_between(rho * (1.0 + eps), rho * (1.0 + 2.0 * eps)));
            if let (Some(0), Some(c)) = (hermite_count(p, &lo), hermite_count(p, &hi)) {
                if c >= 1 {
                    return Some((lo, hi, c));
                }
            }
        }
    }
    let mut hi = Q::one();
    let mut lo = Q::zero();
    loop {
        match count(&hi) {
            Some(0) => {
                lo = hi.clone();
                hi = &hi * qi(2);
            }
            Some(_) => break,
            None => return None,
        }
        if hi > qi(1 << 20) {
            return None;
        }
    }
    if lo.is_zero() {
        // shrink until the count is zero
        let mut r = hi.clone();
        loop {
            r = &r / qi(2);
            match count(&r) {
                Some(0) => {
                    lo = r;
                    break;
                }
                Some(_) => hi = r.clone(),
                None => return None,
            }
        }
    }
    let target = &lo / Q::from_integer(BigInt::one() << bits);
    while &hi - &lo > target {
        let (a, b) = (to_f64(&lo), to_f64(&hi));
        let mut mid = simplest_between(a + 0.45 * (b - a), a + 0.55 * (b - a));
        if !(mid > lo && mid < hi) {
            mid = (&lo + &hi) / qi(2);
        }
        match count(&mid) {
            Some(0) => lo = mid,
            Some(_) => hi = mid,
            None => return None,
        }
    }
    let c = count(&hi)?;
    Some((lo, hi, c))
}

fn count_str(p: &P, r: i64) -> String {
    match hermite_count(p, &qi(r)) {
        Some(c) => c.to_string(),
        None => "singular".to_string(),
    }
}

// ------------------------------------------------------------------ floating roots (location only)

#[derive(Clone, Copy)]
struct C(f64, f64);

impl C {
    fn add(self, o: C) -> C {
        C(self.0 + o.0, self.1 + o.1)
    }
    fn sub(self, o: C) -> C {
        C(self.0 - o.0, self.1 - o.1)
    }
    fn mul(self, o: C) -> C {
        C(self.0 * o.0 - self.1 * o.1, self.0 * o.1 + self.1 * o.0)
    }
    fn div(self, o: C) -> C {
        let d = o.0 * o.0 + o.1 * o.1;
        C((self.0 * o.0 + self.1 * o.1) / d, (self.1 * o.0 - self.0 * o.1) / d)
    }
    fn abs(self) -> f64 {
        self.0.hypot(self.1)
    }
}

/// Aberth-Ehrlich iteration in the variable y = z / s (s the geometric mean of the root moduli),
/// with p/p' evaluated by Horner in y for |y| <= 1 and in 1/y otherwise; sorted by modulus.
fn float_roots(p: &P) -> Vec<C> {
    let n = pdeg(p);
    if n == 0 {
        return vec![];
    }
    // s = |p0/pn|^(1/n) from exact logarithms (coefficients may be far outside f64 range)
    let lmag = |x: &Q| ln(&x.abs());
    let s = ((lmag(&p[0]) - lmag(&p[n])) / n as f64).exp();
    // coefficients of p(s y), scaled by their largest modulus, in log form first
    let logs: Vec<f64> = (0..=n)
        .map(|k| if p[k].is_zero() { f64::NEG_INFINITY } else { lmag(&p[k]) + k as f64 * s.ln() })
        .collect();
    let top = logs.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    let c: Vec<f64> = (0..=n)
        .map(|k| if p[k].is_zero() { 0.0 } else { (logs[k] - top).exp() * if p[k].is_negative() { -1.0 } else { 1.0 } })
        .collect();
    let ratio = |y: C| -> C {
        if y.abs() <= 1.0 {
            let (mut f, mut d) = (C(c[n], 0.0), C(0.0, 0.0));
            for k in (0..n).rev() {
                d = d.mul(y).add(f);
                f = f.mul(y).add(C(c[k], 0.0));
            }
            f.div(d)
        } else {
            // p(y) = y^n R(x), x = 1/y, R(x) = sum c_k x^(n-k); p'(y) = y^(n-1) (n R - x R')
            let x = C(1.0, 0.0).div(y);
            let (mut f, mut d) = (C(c[0], 0.0), C(0.0, 0.0));
            for k in 1..=n {
                d = d.mul(x).add(f);
                f = f.mul(x).add(C(c[k], 0.0));
            }
            y.mul(f).div(f.mul(C(n as f64, 0.0)).sub(x.mul(d)))
        }
    };
    let mut y: Vec<C> = (0..n)
        .map(|k| {
            let a = 2.0 * std::f64::consts::PI * (k as f64 + 0.25) / n as f64 + 0.3;
            C(a.cos(), a.sin())
        })
        .collect();
    for _ in 0..5000 {
        let mut moved: f64 = 0.0;
        for k in 0..n {
            let nr = ratio(y[k]);
            let mut sum = C(0.0, 0.0);
            for j in 0..n {
                if j != k {
                    sum = sum.add(C(1.0, 0.0).div(y[k].sub(y[j])));
                }
            }
            let step = nr.div(C(1.0, 0.0).sub(nr.mul(sum)));
            if step.0.is_finite() && step.1.is_finite() {
                y[k] = y[k].sub(step);
                moved = moved.max(step.abs() / y[k].abs().max(1e-300));
            }
        }
        if moved < 1e-15 {
            break;
        }
    }
    let mut z: Vec<C> = y.into_iter().map(|v| C(v.0 * s, v.1 * s)).filter(|v| v.abs().is_finite()).collect();
    z.sort_by(|a, b| a.abs().total_cmp(&b.abs()));
    z
}

fn fmt_c(z: C) -> String {
    format!("{:+.6}{:+.6}i", z.0, z.1)
}

// ------------------------------------------------------------------ models

struct Model {
    nx: usize,
    link_of: Vec<Vec<usize>>,
    step: Vec<Vec<Q>>,
    gauge: Vec<Vec<usize>>,
    weight: Vec<Q>,
}

/// One Z2 plaquette: links 0..3 around the cycle, vertex i joins links i-1 and i; one-step link
/// law (1 + u s)/2, slice weight 1 + v * flux.
fn z2_square(u: &Q, v: &Q) -> Model {
    let half = qq(1, 2);
    let step = vec![
        vec![(Q::one() + u) * &half, (Q::one() - u) * &half],
        vec![(Q::one() - u) * &half, (Q::one() + u) * &half],
    ];
    let link_of = (0..16usize).map(|x| (0..4).map(|e| (x >> e) & 1).collect()).collect();
    let gauge = (0..16usize)
        .map(|g| {
            let mut mask = 0usize;
            for i in 0..4 {
                if (g >> i) & 1 == 1 {
                    mask ^= (1 << i) | (1 << ((i + 3) % 4));
                }
            }
            (0..16usize).map(|x| x ^ mask).collect()
        })
        .collect();
    let weight = (0..16usize)
        .map(|x| if x.count_ones() % 2 == 0 { Q::one() + v } else { Q::one() - v })
        .collect();
    Model { nx: 16, link_of, step, gauge, weight }
}

/// S3, two spatial holonomies a, b on the one-plaquette torus; one-step link law: keep with
/// probability 1/2, else Haar; slice weight 1 + v [ab != ba]; gauge: simultaneous conjugation.
fn s3_pair(v: &Q) -> Model {
    let mut els: Vec<[usize; 3]> = vec![];
    for a in 0..3 {
        for b in 0..3 {
            for c in 0..3 {
                if a != b && b != c && a != c {
                    els.push([a, b, c]);
                }
            }
        }
    }
    let index = |p: [usize; 3]| els.iter().position(|q| *q == p).unwrap();
    // (g h)(i) = g(h(i))
    let comp: Vec<Vec<usize>> = (0..6)
        .map(|g| (0..6).map(|h| index([els[g][els[h][0]], els[g][els[h][1]], els[g][els[h][2]]])).collect())
        .collect();
    let inv: Vec<usize> = (0..6)
        .map(|g| {
            let mut q = [0usize; 3];
            for i in 0..3 {
                q[els[g][i]] = i;
            }
            index(q)
        })
        .collect();
    let step: Vec<Vec<Q>> = (0..6)
        .map(|g| (0..6).map(|h| if g == h { qq(7, 12) } else { qq(1, 12) }).collect())
        .collect();
    let link_of = (0..36usize).map(|x| vec![x / 6, x % 6]).collect();
    let gauge = (0..6usize)
        .map(|h| {
            (0..36usize)
                .map(|x| {
                    let (a, b) = (x / 6, x % 6);
                    6 * comp[comp[h][a]][inv[h]] + comp[comp[h][b]][inv[h]]
                })
                .collect()
        })
        .collect();
    let weight = (0..36usize)
        .map(|x| {
            let (a, b) = (x / 6, x % 6);
            if comp[a][b] != comp[b][a] {
                Q::one() + v
            } else {
                Q::one()
            }
        })
        .collect();
    Model { nx: 36, link_of, step, gauge, weight }
}

fn qmat_mul(a: &[Vec<Q>], b: &[Vec<Q>]) -> Vec<Vec<Q>> {
    let n = a.len();
    let m = b[0].len();
    let mut out = vec![vec![Q::zero(); m]; n];
    for i in 0..n {
        for k in 0..b.len() {
            if a[i][k].is_zero() {
                continue;
            }
            for j in 0..m {
                if !b[k][j].is_zero() {
                    out[i][j] += &a[i][k] * &b[k][j];
                }
            }
        }
    }
    out
}

fn qmat_pow(a: &[Vec<Q>], mut e: usize) -> Vec<Vec<Q>> {
    let n = a.len();
    let mut result: Vec<Vec<Q>> = (0..n).map(|i| (0..n).map(|j| if i == j { Q::one() } else { Q::zero() }).collect()).collect();
    let mut base = a.to_vec();
    while e > 0 {
        if e & 1 == 1 {
            result = qmat_mul(&result, &base);
        }
        e >>= 1;
        if e > 0 {
            base = qmat_mul(&base, &base);
        }
    }
    result
}

/// Slab matrix A(z) = T P / |X| (polynomial entries over Q), width w, magnetic normalization c.
fn slab(model: &Model, w: usize, c: &Q) -> PM {
    let nx = model.nx;
    let gs = model.step.len();
    let links = model.link_of[0].len();
    let kw = qmat_pow(&model.step, w);
    let kfree: Vec<Vec<Q>> = (0..nx)
        .map(|x| {
            (0..nx)
                .map(|y| {
                    let mut t = Q::one();
                    for e in 0..links {
                        t *= &model.step[model.link_of[x][e]][model.link_of[y][e]];
                    }
                    t
                })
                .collect()
        })
        .collect();
    let dressed: Vec<Vec<Q>> = (0..nx)
        .map(|x| kfree[x].iter().map(|k| k * &model.weight[x] / c).collect())
        .collect();
    let dw = qmat_pow(&dressed, w);
    let ng = model.gauge.len();
    let norm = Q::one() / qi((nx * ng) as i64);
    let mut out: PM = vec![vec![vec![Q::zero()]; nx]; nx];
    for x in 0..nx {
        for y in 0..nx {
            let mut kf = Q::one();
            let mut poly: P = vec![Q::one()];
            for e in 0..links {
                let k = &kw[model.link_of[x][e]][model.link_of[y][e]];
                kf *= k;
                let pe = k * qi(gs as i64);
                poly = pmul(&poly, &vec![Q::one(), pe - Q::one()]);
            }
            let g = &dw[x][y] / &kf;
            poly = pmul(&poly, &vec![Q::one(), g - Q::one()]);
            // T(x, y) contributes to A(x, y') for every y' with gauge[h][y'] = y
            for h in 0..ng {
                for yp in 0..nx {
                    if model.gauge[h][yp] == y {
                        out[x][yp] = padd(&out[x][yp], &pscale(&poly, &norm));
                    }
                }
            }
        }
    }
    out
}

fn to_int(a: &PM) -> (IPM, BigInt) {
    let mut den = BigInt::one();
    for row in a {
        for p in row {
            for c in p {
                den = lcm(&den, c.denom());
            }
        }
    }
    let m = a
        .iter()
        .map(|row| row.iter().map(|p| p.iter().map(|c| c.numer() * (&den / c.denom())).collect()).collect())
        .collect();
    (m, den)
}

fn ipmul(a: &IP, b: &IP) -> IP {
    let mut c = vec![BigInt::zero(); a.len() + b.len() - 1];
    for (i, x) in a.iter().enumerate() {
        if x.is_zero() {
            continue;
        }
        for (j, y) in b.iter().enumerate() {
            if !y.is_zero() {
                c[i + j] += x * y;
            }
        }
    }
    c
}

fn ipadd(acc: &mut IP, b: &IP) {
    if acc.len() < b.len() {
        acc.resize(b.len(), BigInt::zero());
    }
    for (i, y) in b.iter().enumerate() {
        acc[i] += y;
    }
}

fn ipm_mul(a: &IPM, b: &IPM) -> IPM {
    let n = a.len();
    let mut out = vec![vec![vec![BigInt::zero()]; n]; n];
    for i in 0..n {
        for k in 0..n {
            if a[i][k].iter().all(|c| c.is_zero()) {
                continue;
            }
            for j in 0..n {
                if b[k][j].iter().all(|c| c.is_zero()) {
                    continue;
                }
                let prod = ipmul(&a[i][k], &b[k][j]);
                ipadd(&mut out[i][j], &prod);
            }
        }
    }
    out
}

fn to_q(p: &IP, den: &BigInt) -> P {
    ptrim(p.iter().map(|c| Q::new(c.clone(), den.clone())).collect())
}

/// Z_s and Z_d for the ordered list of slabs (same list, same z, on both copies of the double).
fn circle(model: &Model, widths: &[usize], c: &Q) -> (P, P) {
    let mut cache: std::collections::BTreeMap<usize, (IPM, BigInt)> = Default::default();
    let mut prod: Option<(IPM, BigInt)> = None;
    for &w in widths {
        let s = cache.entry(w).or_insert_with(|| to_int(&slab(model, w, c))).clone();
        prod = Some(match prod {
            None => s,
            Some((m, d)) => (ipm_mul(&m, &s.0), d * s.1),
        });
    }
    let (m, d) = prod.unwrap();
    let n = m.len();
    let mut zs: IP = vec![BigInt::zero()];
    let mut zd: IP = vec![BigInt::zero()];
    for i in 0..n {
        ipadd(&mut zs, &m[i][i]);
        for j in 0..n {
            ipadd(&mut zd, &ipmul(&m[i][j], &m[j][i]));
        }
    }
    let zs = to_q(&zs, &d);
    let zd = to_q(&zd, &(&d * &d));
    assert!(zs[0].is_one() && zd[0].is_one(), "Z(0) = 1");
    (zs, zd)
}

/// Trace and second trace power of one slab matrix: tau = Tr A, p2 = Tr A^2.
fn traces(model: &Model, w: usize, c: &Q) -> (P, P) {
    let (m, d) = to_int(&slab(model, w, c));
    let n = m.len();
    let mut p1: IP = vec![BigInt::zero()];
    let mut p2: IP = vec![BigInt::zero()];
    for i in 0..n {
        ipadd(&mut p1, &m[i][i]);
        for j in 0..n {
            ipadd(&mut p2, &ipmul(&m[i][j], &m[j][i]));
        }
    }
    (to_q(&p1, &d), to_q(&p2, &(&d * &d)))
}

// ------------------------------------------------------------------ reports

struct Zeros {
    bracket: Option<(Q, Q, usize)>,
    near: Vec<C>,
}

fn zeros(p: &P) -> Zeros {
    let bracket = nearest_modulus(p, 24);
    let roots = float_roots(p);
    let near: Vec<C> = match roots.first() {
        Some(r0) => roots.iter().cloned().filter(|z| z.abs() < r0.abs() * (1.0 + 1e-6)).collect(),
        None => vec![],
    };
    Zeros { bracket, near }
}

fn zeros_line(name: &str, p: &P, z: &Zeros) -> String {
    let loc: Vec<String> = z.near.iter().take(2).map(|c| fmt_c(*c)).collect();
    let br = match &z.bracket {
        Some((lo, hi, c)) => format!("exact: no zero in |z| <= {:.9}, {} zero(s) in |z| < {:.9}", to_f64(lo), c, to_f64(hi)),
        None => "exact bracket failed".to_string(),
    };
    format!(
        "    {:<8} deg {:>3}  nearest ~{}  {}; zeros in |z|<1: {}, |z|<2: {}",
        name,
        pdeg(p),
        loc.join(", "),
        br,
        count_str(p, 1),
        count_str(p, 2)
    )
}

/// Full analysis of one short circle and its exact double; returns (radius lower end, kappa).
fn analyze(label: &str, zs: &P, zd: &P, m: usize) -> (f64, f64) {
    let defect: Vec<Q> = {
        let (a, b) = (log_series(zs, m + 1), log_series(zd, m + 1));
        a.iter().zip(b.iter()).map(|(x, y)| x * qi(2) - y).collect()
    };
    let below = defect[..m].iter().all(|x| x.is_zero());
    let g = pgcd(zs, zd);
    let one = Q::one();
    let (s1, d1) = (peval(zs, &one), peval(zd, &one));
    let kappa = ln(&(&s1 * &s1 / &d1));
    println!(
        "{} | deg Zs={} Zd={} | gcd over Q: degree {} | defect zero below degree {}: {} | [z^{}] = {} | kappa(1) = {:.6e}",
        label,
        pdeg(zs),
        pdeg(zd),
        pdeg(&g),
        m,
        below,
        m,
        qs(&defect[m]),
        kappa
    );
    let (a, b) = (zeros(zs), zeros(zd));
    println!("{}", zeros_line("Z_short", zs, &a));
    println!("{}", zeros_line("Z_double", zd, &b));
    let lo = |z: &Zeros| z.bracket.as_ref().map(|(l, _, _)| to_f64(l)).unwrap_or(f64::NAN);
    let radius = lo(&a).min(lo(&b));
    println!("    radius of log(Zs^2/Zd) about 0 (gcd 1): in [{:.7}, {:.7}]", radius, radius * (1.0 + 1e-7));
    (radius, kappa)
}

// ------------------------------------------------------------------ modes

fn selftest() {
    println!("== Self-test of the Hermite inertia count against polynomials with known zeros");
    let lin = |a: Q| -> P { vec![-a, Q::one()] };
    let quad = |re: Q, abs2: Q| -> P { vec![abs2, -(re * qi(2)), Q::one()] };
    let cases: Vec<(&str, P, Q, Option<usize>)> = vec![
        ("(z-1/2)(z-3)", pmul(&lin(qq(1, 2)), &lin(qi(3))), Q::one(), Some(1)),
        ("(z+1/3)^2 (z-5/2)", pmul(&pmul(&lin(qq(-1, 3)), &lin(qq(-1, 3))), &lin(qq(5, 2))), Q::one(), Some(2)),
        ("conj pair |z|^2=1/2 times (z-2)", pmul(&quad(qq(1, 3), qq(1, 2)), &lin(qi(2))), Q::one(), Some(2)),
        ("conj pair |z|^2=1/2 at r=7/10", quad(qq(1, 3), qq(1, 2)), qq(7, 10), Some(0)),
        ("conj pair |z|^2=1/2 at r=71/100", quad(qq(1, 3), qq(1, 2)), qq(71, 100), Some(2)),
        ("(z-1)(z-1/3): zero on the circle", pmul(&lin(qi(1)), &lin(qq(1, 3))), Q::one(), None),
        ("(z-1/2)(z-2): reciprocal pair", pmul(&lin(qq(1, 2)), &lin(qi(2))), Q::one(), None),
        ("(z-1/2)^3 (z+3/2)^2 (z-1/5)", {
            let mut p = vec![Q::one()];
            for r in [qq(1, 2), qq(1, 2), qq(1, 2), qq(-3, 2), qq(-3, 2), qq(1, 5)] {
                p = pmul(&p, &lin(r));
            }
            p
        }, Q::one(), Some(4)),
    ];
    let mut ok = true;
    for (name, p, r, want) in cases {
        let got = hermite_count(&p, &r);
        println!("  {:<40} r={:<7} count {:?} (expected {:?})", name, qs(&r), got, want);
        ok &= got == want;
    }
    println!("  gcd((z-1)(z-2), (z-2)(z+5)) = {:?}", pgcd(&pmul(&lin(qi(1)), &lin(qi(2))), &pmul(&lin(qi(2)), &lin(qi(-5)))).iter().map(qs).collect::<Vec<_>>());
    println!("self-test {}", if ok { "passed" } else { "FAILED" });
    assert!(ok);
}

fn control() {
    println!("== Independent recomputation of the two YM-R73 decisive controls");
    let (u, v) = (qq(1, 2), qq(1, 3));
    let sq = z2_square(&u, &v);
    let ws = [2usize, 3, 2, 2, 3];
    let (zs, zd) = circle(&sq, &ws, &Q::one());
    println!("Z2 square u=1/2 v=1/3 widths (2,3,2,2,3): Z_short(1) = {}", qs(&peval(&zs, &Q::one())));
    analyze("Z2 square u=1/2 v=1/3 widths (2,3,2,2,3)", &zs, &zd, 5);
    let s3 = s3_pair(&Q::one());
    let ws3 = [2usize, 3, 2, 3, 2];
    let (zs, zd) = circle(&s3, &ws3, &Q::one());
    println!("S3 v=1 widths (2,3,2,3,2): Z_short(1) = {}", qs(&peval(&zs, &Q::one())));
    analyze("S3 v=1 widths (2,3,2,3,2)", &zs, &zd, 5);
    let (a, b) = (qq(-789127, 2000000), qq(-3945627, 10000000));
    println!(
        "    sign of Z_short at {} and {}: {} and {}; real zeros of Z_short in |z|<1/2: Z_short(-1/2) = {}",
        qs(&a),
        qs(&b),
        if peval(&zs, &a).is_positive() { "+" } else { "-" },
        if peval(&zs, &b).is_positive() { "+" } else { "-" },
        if peval(&zs, &qq(-1, 2)).is_positive() { "+" } else { "-" }
    );
    // value of Z_double at the bracketed real zero of Z_short (noncancellation without the gcd)
    println!(
        "    Z_double at {} is {} (nonzero)",
        qs(&a),
        if peval(&zd, &a).is_positive() { "positive" } else { "negative" }
    );
}

/// Scalar normalization of the magnetic slice weight: weight/c. kappa(1) must not change.
fn normalize() {
    println!("== Normalization: magnetic slice weight divided by a constant c on every slice of both copies");
    let s3 = |c: &Q| circle(&s3_pair(&Q::one()), &[2, 3, 2, 3, 2], c);
    let (zs0, zd0) = s3(&Q::one());
    let ratio0 = {
        let (a, b) = (peval(&zs0, &Q::one()), peval(&zd0, &Q::one()));
        &a * &a / b
    };
    for c in [qi(1), qq(5, 4), qq(3, 2), qq(7, 4), qi(2)] {
        let (zs, zd) = s3(&c);
        let ratio = {
            let (a, b) = (peval(&zs, &Q::one()), peval(&zd, &Q::one()));
            &a * &a / b
        };
        println!("-- S3 control (v=1, widths 2,3,2,3,2), c = {}: Z_s(1)^2/Z_d(1) identical to c=1: {}", qs(&c), ratio == ratio0);
        analyze(&format!("S3 v=1 c={}", qs(&c)), &zs, &zd, 5);
    }
    println!();
    println!("== One Z2 square, u=1/2: branch points (zeros of 2 Tr A^2 - (Tr A)^2) with c = 1 and c ~ lambda0");
    let u = qq(1, 2);
    let a = qq(17, 32);
    let u4 = qq(1, 16);
    for (v, w) in [(qq(9, 10), 12usize), (qq(2, 3), 24), (qq(1, 2), 48), (qq(9, 10), 24), (qq(9, 10), 64), (qq(1, 3), 64)] {
        let lam = to_f64(&a) + (to_f64(&(&a * &a)) - to_f64(&((Q::one() - &v * &v) * &u4))).sqrt();
        let lam_q = qq((lam * 1e6).round() as i64, 1_000_000);
        let sq = z2_square(&u, &v);
        let mut line = format!("v={} w={} lambda0~{:.6}:", qs(&v), w, lam);
        for (name, c) in [("c=1", Q::one()), ("c=lambda0", lam_q.clone())] {
            let (t, p2) = traces(&sq, w, &c);
            let disc = padd(&pscale(&p2, &qi(2)), &pscale(&pmul(&t, &t), &qi(-1)));
            let z = zeros(&disc);
            let br = match &z.bracket {
                Some((lo, hi, k)) => format!("|z_b| in [{:.7}, {:.7}) ({} zero(s))", to_f64(lo), to_f64(hi), k),
                None => "bracket failed".to_string(),
            };
            line += &format!(" | {}: {} ~{}", name, br, z.near.iter().take(1).map(|c| fmt_c(*c)).collect::<String>());
        }
        println!("{}", line);
    }
}

/// Perron eigenvalue of the one-step dressed transfer D K P (floating power iteration).
fn perron(model: &Model) -> f64 {
    let nx = model.nx;
    let links = model.link_of[0].len();
    let k: Vec<Vec<f64>> = (0..nx)
        .map(|x| {
            (0..nx)
                .map(|y| {
                    let mut t = 1.0;
                    for e in 0..links {
                        t *= to_f64(&model.step[model.link_of[x][e]][model.link_of[y][e]]);
                    }
                    t * to_f64(&model.weight[x])
                })
                .collect()
        })
        .collect();
    let mut f = vec![1.0f64; nx];
    let mut lam = 0.0;
    for _ in 0..2000 {
        let g: Vec<f64> = (0..nx).map(|x| (0..nx).map(|y| k[x][y] * f[y]).sum()).collect();
        // gauge average keeps the iterate gauge invariant (it starts invariant)
        let norm = g.iter().cloned().fold(0.0, f64::max);
        lam = norm / f.iter().cloned().fold(0.0, f64::max);
        f = g.iter().map(|x| x / norm).collect();
    }
    lam
}

/// S3: finer scan of the scalar normalization at the control, and equal-width slabs at larger w.
fn s3norm() {
    println!("== S3 (v=1): scalar normalization c of the commutator slice weight");
    let model1 = s3_pair(&Q::one());
    let lam = perron(&model1);
    println!("one-step Perron eigenvalue lambda0 ~ {:.9} (Haar mean of the slice weight 3/2)", lam);
    for c in [qq(7, 5), qq(29, 20), qq(31, 20), qq(8, 5), qq(33, 20)] {
        let (zs, zd) = circle(&model1, &[2, 3, 2, 3, 2], &c);
        analyze(&format!("S3 v=1 widths (2,3,2,3,2) c={}", qs(&c)), &zs, &zd, 5);
    }
    let lam_q = qq((lam * 1e9).round() as i64, 1_000_000_000);
    for w in [4usize, 8, 16] {
        for (name, c) in [("c=1", Q::one()), ("c=3/2", qq(3, 2)), ("c=lambda0", lam_q.clone())] {
            let (zs, zd) = circle(&model1, &vec![w; 4], &c);
            analyze(&format!("S3 v=1 widths {}x4 {}", w, name), &zs, &zd, 4);
        }
    }
}

/// Replay of the YM-R73 witness table: counts of zeros of Z_short in |z| < r for m = 1, 2, ...
fn witness() {
    println!("== One Z2 square, u=1/2, equal widths: counts of zeros of Z_short in |z|<r for m = 1..first");
    let u = qq(1, 2);
    for (v, w, r, first) in [
        (qq(9, 10), 4usize, 2i64, 8usize),
        (qq(1, 2), 24, 2, 2),
        (qq(9, 10), 12, 1, 6),
        (qq(9, 10), 16, 1, 1),
        (qq(2, 3), 24, 1, 2),
    ] {
        let sq = z2_square(&u, &v);
        let mut counts = vec![];
        for m in 1..=(first + 3) {
            let (zs, _) = circle(&sq, &vec![w; m], &Q::one());
            counts.push(match hermite_count(&zs, &qi(r)) {
                Some(c) => c.to_string(),
                None => "singular".to_string(),
            });
        }
        println!("v={} w={} r={}: counts for m=1..{}: [{}]", qs(&v), w, r, first + 3, counts.join(", "));
    }
    // noncancellation behind "log-ratio radius below one from m=3" at (9/10, 12)
    let sq = z2_square(&u, &qq(9, 10));
    let (zs, zd) = circle(&sq, &[12, 12, 12], &Q::one());
    println!(
        "v=9/10 w=12 m=3: gcd(Zs,Zd) degree {}; zeros of Z_double in |z|<1: {}; of Z_short: {}",
        pdeg(&pgcd(&zs, &zd)),
        count_str(&zd, 1),
        count_str(&zs, 1)
    );
    let (t, p2) = traces(&sq, 12, &Q::one());
    let delta = pscale(&padd(&pmul(&t, &t), &pscale(&p2, &qi(-1))), &qq(1, 2));
    println!("v=9/10 w=12: gcd(tau, delta) degree {}", pdeg(&pgcd(&t, &delta)));
}

/// Limits with equimodular transfer eigenvalues: v = 0 (pure electric) and u -> 1.
fn equimodular() {
    println!("== Equimodular limits on one Z2 square (equal widths w, m slabs)");
    for (u, v, w, m) in [
        (qq(1, 2), qi(0), 2usize, 5usize),
        (qq(9, 10), qi(0), 1, 8),
        (qq(99, 100), qi(0), 1, 8),
        (qq(9, 10), qq(1, 3), 1, 8),
        (qq(99, 100), qq(1, 3), 1, 8),
        (qq(99, 100), qq(1, 100), 1, 8),
    ] {
        let sq = z2_square(&u, &v);
        let (t, p2) = traces(&sq, w, &Q::one());
        let disc = padd(&pscale(&p2, &qi(2)), &pscale(&pmul(&t, &t), &qi(-1)));
        let disc_gcd = pgcd(&disc, &(1..disc.len()).map(|k| &disc[k] * qi(k as i64)).collect::<P>());
        let (zs, zd) = circle(&sq, &vec![w; m], &Q::one());
        let roots = float_roots(&zs);
        let to_one = roots.iter().map(|z| C(z.0 - 1.0, z.1).abs()).fold(f64::INFINITY, f64::min);
        let (n1, d1) = (peval(&t, &Q::one()), peval(&p2, &Q::one()));
        // nu1, nu2 at z = 1 from tau and p2
        let tau1 = to_f64(&n1);
        let del1 = (tau1 * tau1 - to_f64(&d1)) / 2.0;
        let sq_disc = (tau1 * tau1 - 4.0 * del1).max(0.0).sqrt();
        let ratio = (tau1 - sq_disc) / (tau1 + sq_disc);
        let s1 = peval(&zs, &Q::one());
        let kappa = ln(&(&s1 * &s1 / peval(&zd, &Q::one())));
        let z = zeros(&disc);
        println!(
            "u={} v={} w={} m={}: nu2/nu1 at z=1 = {:.6}; kappa(1) = {:.4e}; disc deg {} with repeated factor of degree {}; nearest disc zero ~{} bracket {}; Z_short: nearest zero modulus in {}, min |zero - 1| = {:.5}",
            qs(&u),
            qs(&v),
            w,
            m,
            ratio,
            kappa,
            pdeg(&disc),
            pdeg(&disc_gcd),
            z.near.first().map(|c| fmt_c(*c)).unwrap_or_default(),
            z.bracket.as_ref().map(|(l, h, k)| format!("[{:.6},{:.6}) {} zero(s)", to_f64(l), to_f64(h), k)).unwrap_or("failed".into()),
            nearest_modulus(&zs, 20).map(|(l, h, _)| format!("[{:.6},{:.6})", to_f64(&l), to_f64(&h))).unwrap_or("failed".into()),
            to_one
        );
    }
}

/// Independent replay of a few rows of the YM-R73 branch-point table (c = 1).
fn branch() {
    println!("== One Z2 square, u=1/2, c=1: nearest zero of tau^2 - 4 delta = 2 Tr A^2 - (Tr A)^2");
    let u = qq(1, 2);
    for (v, w) in [(qq(1, 10), 8usize), (qq(1, 3), 2), (qq(9, 10), 4), (qq(9, 10), 12), (qq(2, 3), 24), (qq(1, 2), 48), (qq(9, 10), 64)] {
        let sq = z2_square(&u, &v);
        let (t, p2) = traces(&sq, w, &Q::one());
        let disc = padd(&pscale(&p2, &qi(2)), &pscale(&pmul(&t, &t), &qi(-1)));
        let z = zeros(&disc);
        let deriv: P = (1..disc.len()).map(|k| &disc[k] * qi(k as i64)).collect();
        println!(
            "v={} w={}: deg tau {} deg disc {} gcd(disc, disc') degree {}; nearest ~{}; {}",
            qs(&v),
            w,
            pdeg(&t),
            pdeg(&disc),
            pdeg(&pgcd(&disc, &deriv)),
            z.near.iter().take(2).map(|c| fmt_c(*c)).collect::<Vec<_>>().join(", "),
            z.bracket.as_ref().map(|(l, h, k)| format!("|z_b| in [{:.7}, {:.7}) ({} zero(s))", to_f64(l), to_f64(h), k)).unwrap_or("failed".into())
        );
    }
}

fn main() {
    let mode = env::args().nth(1).unwrap_or_else(|| "selftest".to_string());
    match mode.as_str() {
        "selftest" => selftest(),
        "control" => control(),
        "normalize" => normalize(),
        "witness" => witness(),
        "equimodular" => equimodular(),
        "branch" => branch(),
        "s3norm" => s3norm(),
        "segment" => {
            // the three S3 schedules of YM-R74m at c = 1 and c = 3/2: disk counts about 0 and about 1/2
            println!("== S3 (v=1), three schedules, c = 1 and 3/2: zeros about 0 and in disks about z = 1/2");
            let shift = |p: &P, a: &Q| -> P {
                // coefficients of p(z + a) by Horner's rule in the variable z
                let mut acc: P = vec![Q::zero()];
                for c in p.iter().rev() {
                    acc = padd(&pmul(&acc, &vec![a.clone(), Q::one()]), &vec![c.clone()]);
                }
                acc
            };
            for ws in [vec![2usize, 3, 2, 3, 2], vec![2; 6], vec![3; 4]] {
                for c in [Q::one(), qq(3, 2)] {
                    let (zs, zd) = circle(&s3_pair(&Q::one()), &ws, &c);
                    for (name, p) in [("Z_short", &zs), ("Z_double", &zd)] {
                        let near = nearest_modulus(p, 16);
                        let sh = shift(p, &qq(1, 2));
                        let cen = nearest_modulus(&sh, 12);
                        println!(
                            "widths {:?} c={} {}: deg {}; |z|<1: {}, |z|<2: {}; nearest |z| in {}; zeros in D(1/2,33/64): {:?}, D(1/2,3/4): {:?}; nearest |z-1/2| in {}",
                            ws,
                            qs(&c),
                            name,
                            pdeg(p),
                            count_str(p, 1),
                            count_str(p, 2),
                            near.map(|(l, h, k)| format!("[{:.6},{:.6}) ({})", to_f64(&l), to_f64(&h), k)).unwrap_or("failed".into()),
                            hermite_count(&sh, &qq(33, 64)),
                            hermite_count(&sh, &qq(3, 4)),
                            cen.map(|(l, h, k)| format!("[{:.5},{:.5}) ({})", to_f64(&l), to_f64(&h), k)).unwrap_or("failed".into())
                        );
                    }
                }
            }
        }
        "s3m8" => {
            // the two S3 rows (m = 8 equal slabs) whose floating radii changed after 020cc19
            println!("== S3, eight equal slabs, c = 1: exact brackets for the rows of s3.txt that moved");
            for (v, w) in [(qq(1, 3), 3usize), (Q::one(), 2)] {
                let (zs, zd) = circle(&s3_pair(&v), &vec![w; 8], &Q::one());
                analyze(&format!("S3 v={} widths {}x8", qs(&v), w), &zs, &zd, 8);
            }
        }
        _ => panic!("unknown mode {}", mode),
    }
}
