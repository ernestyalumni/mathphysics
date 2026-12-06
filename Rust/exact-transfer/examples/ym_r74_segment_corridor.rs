//! YM-R74 checker: a certified segment corridor for the canceled temporal-slab defect.
//!
//! From Rust/exact-transfer:
//!     cargo run --release --offline --example ym_r74_segment_corridor -- <mode>
//! Modes: check, illustration, probe, roots, scan, certify, crosscheck, family.
//!
//! Model: the S3 two-holonomy model of YM-R71 on the one-plaquette torus, marked as in YM-R73
//! (`ym_r73_slab_zeros.rs`, whose S3 slab kernel is reproduced here with one extra scalar `c`
//! dividing every fine spatial factor; c = 1 is the YM-R71/YM-R73 marking, c = 3/2 the Haar-mean
//! marking of the PI's independent calculation). Z_s(z) = Tr prod_b T_b(z), Z_d(z) = Tr (prod_b
//! T_b(z))^2, Z_s(0) = Z_d(0) = 1, and
//!     H(z) = 2 log Z_s(z) - log Z_d(z),   branch fixed by H(0) = 0,   H(z) = O(z^m).
//!
//! Corridor inequality (Schwarz's lemma after a strip map). Let D = D(c0, R) be a closed disk
//! containing 0 and 1 on which Z_s Z_d has no zero, A_+ >= max over |z - c0| = R of Re H and
//! A_- >= max of -Re H there, rho = R / (R^2 + c0 (1 - c0)) (pseudo-hyperbolic distance of 0 and 1
//! in D) and s = rho^m. Then
//!     kappa = H(1) <= (2W/pi) arctan( s sin b / (1 - s cos b) ),  W = A_+ + A_-,  b = pi A_- / W,
//! and the one-sided form kappa <= 2 A_+ s / (1 + s).
//!
//! A priori form (Borel-Caratheodory): with K = sum over the marks of the short circle of
//! ln(1 + Rhat sup|f_i|), Rhat = sup |z| on the corridor, and q < r < 1,
//!     kappa <= (4 A(r)/pi) arctan((q/r)^m),   A(r) = 2K (1+r)/(1-r).
//!
//! "certified" below means: zero-freeness of the closed disk by an exact Schur-Cohn count after an
//! exact Taylor shift, and A_+- by exact evaluation at rational points of the circle, where the full
//! exact Taylor expansion of each polynomial at each point (Gaussian integers) bounds the variation
//! on every arc. Logarithms and arctangents of the resulting exact rational bounds are taken in
//! double precision with an added margin 1e-9. Numbers marked "~" are floating-point guidance.
use std::collections::HashMap;
use std::env;
use std::f64::consts::PI;

use exact_transfer::exact::{gcd, ln, ratio_to_f64, to_f64, Q};
use num_bigint::BigInt;
use num_traits::{One, Signed, Zero};

type IP = Vec<BigInt>;
type QP = Vec<Q>;
type QPM = Vec<Vec<QP>>;
type IPM = Vec<Vec<IP>>;

fn bi(v: i64) -> BigInt {
    BigInt::from(v)
}

fn qr(n: i64, d: i64) -> Q {
    Q::new(bi(n), bi(d))
}

fn qs(x: &Q) -> String {
    if x.denom().is_one() {
        format!("{}", x.numer())
    } else {
        format!("{}/{}", x.numer(), x.denom())
    }
}

// ---------------------------------------------------------------- integer polynomials (as YM-R73)

fn trim(mut p: IP) -> IP {
    while p.len() > 1 && p.last().unwrap().is_zero() {
        p.pop();
    }
    if p.is_empty() {
        p.push(BigInt::zero());
    }
    p
}

fn deg(p: &IP) -> usize {
    p.len() - 1
}

fn is_zero_poly(p: &IP) -> bool {
    p.iter().all(|c| c.is_zero())
}

fn pmul(a: &IP, b: &IP) -> IP {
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

fn padd_into(acc: &mut IP, b: &IP) {
    if acc.len() < b.len() {
        acc.resize(b.len(), BigInt::zero());
    }
    for (i, y) in b.iter().enumerate() {
        acc[i] += y;
    }
}

fn content(p: &IP) -> BigInt {
    let mut g = BigInt::zero();
    for c in p {
        if !c.is_zero() {
            g = gcd(&g, c);
            if g.is_one() {
                break;
            }
        }
    }
    g
}

fn primitive(p: &IP) -> IP {
    let c = content(p);
    if c.is_zero() || c.is_one() {
        return trim(p.clone());
    }
    trim(p.iter().map(|x| x / &c).collect())
}

fn peval_q(p: &IP, z: &Q) -> Q {
    let mut acc = Q::zero();
    for c in p.iter().rev() {
        acc = acc * z + Q::from_integer(c.clone());
    }
    acc
}

/// D^n p(c + R zeta) as an integer polynomial in zeta, for c = c.numer/c.denom, R likewise.
fn shift_scale(p: &IP, c: &Q, r: &Q) -> IP {
    let n = deg(p);
    let d = c.denom() * r.denom();
    let lin: IP = vec![c.numer() * r.denom(), r.numer() * c.denom()];
    let mut dpow = vec![BigInt::one(); n + 1];
    for k in 1..=n {
        dpow[k] = &dpow[k - 1] * &d;
    }
    let mut acc: IP = vec![p[n].clone()];
    for k in (0..n).rev() {
        acc = pmul(&acc, &lin);
        acc[0] += &p[k] * &dpow[n - k];
    }
    trim(acc)
}

// ---------------------------------------------------------------- Schur-Cohn counts (as YM-R73)

/// Number of zeros of p in |z| < rn/rd, or None if the Schur-Cohn recursion breaks down
/// (in particular when p has a zero on |z| = rn/rd). Requires p(0) != 0. A completed count also
/// excludes zeros on the circle (YM-R73, "Certification").
fn count_in_disk(p: &IP, rn: &BigInt, rd: &BigInt) -> Option<usize> {
    let p = trim(p.clone());
    assert!(!p[0].is_zero());
    let n = deg(&p);
    let mut pow_n = vec![BigInt::one(); n + 1];
    let mut pow_d = vec![BigInt::one(); n + 1];
    for k in 1..=n {
        pow_n[k] = &pow_n[k - 1] * rn;
        pow_d[k] = &pow_d[k - 1] * rd;
    }
    let mut q: IP = (0..=n).map(|k| &p[k] * &pow_n[k] * &pow_d[n - k]).collect();
    q = primitive(&q);
    let mut offset: i64 = 0;
    let mut sign: i64 = 1;
    let mut hint = BigInt::one();
    loop {
        let n = deg(&q);
        if n == 0 {
            assert!(offset >= 0);
            return Some(offset as usize);
        }
        let a0 = q[0].clone();
        let an = q[n].clone();
        let d = &a0 * &a0 - &an * &an;
        if d.is_zero() {
            return None;
        }
        let mut t: IP = trim((0..n).map(|k| &a0 * &q[k] - &an * &q[n - k]).collect());
        let g0 = gcd(&t[0], &hint);
        if !g0.is_one() && !g0.is_zero() && t.iter().all(|x| (x % &g0).is_zero()) {
            t = t.iter().map(|x| x / &g0).collect();
        }
        let t = primitive(&t);
        hint = a0.abs();
        if d.is_negative() {
            offset += sign * n as i64;
            sign = -sign;
        }
        q = t;
    }
}

/// Zeros of p in the open disk D(c, R); None on a breakdown (for example a zero on the circle).
fn count_in_shifted_disk(p: &IP, c: &Q, r: &Q) -> Option<usize> {
    let q = shift_scale(p, c, r);
    if q[0].is_zero() {
        return None;
    }
    count_in_disk(&q, &bi(1), &bi(1))
}

// ---------------------------------------------------------------- floating roots (guide only)

#[derive(Clone, Copy, Debug)]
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
    fn scale(self, s: f64) -> C {
        C::new(self.re * s, self.im * s)
    }
    fn abs(self) -> f64 {
        self.re.hypot(self.im)
    }
}

fn newton_ratio(c: &[f64], z: C) -> C {
    let n = c.len() - 1;
    if z.abs() <= 1.0 {
        let mut p = C::new(c[n], 0.0);
        let mut dp = C::new(0.0, 0.0);
        for k in (0..n).rev() {
            dp = dp.mul(z).add(p);
            p = p.mul(z).add(C::new(c[k], 0.0));
        }
        p.div(dp)
    } else {
        let y = C::new(1.0, 0.0).div(z);
        let mut p = C::new(c[0], 0.0);
        let mut dp = C::new(0.0, 0.0);
        for k in 1..=n {
            dp = dp.mul(y).add(p);
            p = p.mul(y).add(C::new(c[k], 0.0));
        }
        z.mul(p).div(p.scale(n as f64).sub(y.mul(dp)))
    }
}

fn aberth_f(c_in: &[f64]) -> Vec<C> {
    let big = c_in.iter().fold(0f64, |a, b| a.max(b.abs()));
    let mut c: Vec<f64> = c_in.to_vec();
    while c.len() > 1 && !(c.last().unwrap().abs() > 1e-200 * big) {
        c.pop();
    }
    let c = &c[..];
    let n = c.len() - 1;
    if n == 0 {
        return vec![];
    }
    let radius = (c[n].abs() / c[0].abs()).powf(-1.0 / n as f64);
    let mut z: Vec<C> = (0..n)
        .map(|k| {
            let a = 2.0 * PI * k as f64 / n as f64 + 0.4;
            C::new(radius * a.cos(), radius * a.sin())
        })
        .collect();
    for _ in 0..5000 {
        let mut worst: f64 = 0.0;
        for k in 0..n {
            let ratio = newton_ratio(c, z[k]);
            let mut s = C::new(0.0, 0.0);
            for j in 0..n {
                if j != k {
                    s = s.add(C::new(1.0, 0.0).div(z[k].sub(z[j])));
                }
            }
            let w = ratio.div(C::new(1.0, 0.0).sub(ratio.mul(s)));
            z[k] = z[k].sub(w);
            worst = worst.max(w.abs() / z[k].abs().max(1e-300));
        }
        if worst < 1e-15 {
            break;
        }
    }
    let mut z: Vec<C> = z.into_iter().filter(|r| r.abs().is_finite()).collect();
    z.sort_by(|a, b| a.abs().partial_cmp(&b.abs()).unwrap());
    z
}

fn roots_f(p: &IP) -> Vec<C> {
    let c: Vec<f64> = p.iter().map(|x| ratio_to_f64(x, &p[0])).collect();
    aberth_f(&c)
}

fn fmt_c(z: C) -> String {
    format!("{:+.6}{:+.6}i", z.re, z.im)
}

// ---------------------------------------------------------------- the S3 slab polynomials

fn to_int_matrix(m: &QPM) -> (IPM, BigInt) {
    let mut den = BigInt::one();
    for row in m {
        for p in row {
            for c in p {
                den = &den / gcd(&den, c.denom()) * c.denom();
            }
        }
    }
    let im = m
        .iter()
        .map(|row| {
            row.iter()
                .map(|p| trim(p.iter().map(|c| c.numer() * (&den / c.denom())).collect()))
                .collect()
        })
        .collect();
    (im, den)
}

fn mat_mul(a: &IPM, b: &IPM) -> IPM {
    let n = a.len();
    let mut out = vec![vec![vec![BigInt::zero()]; n]; n];
    for i in 0..n {
        for k in 0..n {
            if is_zero_poly(&a[i][k]) {
                continue;
            }
            for j in 0..n {
                if is_zero_poly(&b[k][j]) {
                    continue;
                }
                let prod = pmul(&a[i][k], &b[k][j]);
                padd_into(&mut out[i][j], &prod);
            }
        }
    }
    out.into_iter().map(|row| row.into_iter().map(trim).collect()).collect()
}

/// Exact short and doubled circle: Z_s = zs / den, Z_d = zd / den^2 (integer polynomials).
struct Circle {
    zs: IP,
    zd: IP,
    den: BigInt,
    m: usize,
    /// sup norms of the marks of the short circle (three per S3 slab), for the a priori bound
    sups: Vec<Q>,
}

fn circle(slabs: &[(IPM, BigInt)]) -> Circle {
    let mut mtx = slabs[0].0.clone();
    let mut den = slabs[0].1.clone();
    for (mat, d) in &slabs[1..] {
        mtx = mat_mul(&mtx, mat);
        den *= d;
    }
    let n = mtx.len();
    let mut zs = vec![BigInt::zero()];
    let mut zd = vec![BigInt::zero()];
    for i in 0..n {
        padd_into(&mut zs, &mtx[i][i]);
        for j in 0..n {
            padd_into(&mut zd, &pmul(&mtx[i][j], &mtx[j][i]));
        }
    }
    let (zs, zd) = (trim(zs), trim(zd));
    assert_eq!(zs[0], den, "Z_s(0) must be one");
    assert_eq!(zd[0], &den * &den, "Z_d(0) must be one");
    Circle { zs, zd, den, m: slabs.len(), sups: vec![] }
}

fn s3_tables() -> Vec<Vec<usize>> {
    let group: Vec<[usize; 3]> = vec![[0, 1, 2], [0, 2, 1], [1, 0, 2], [1, 2, 0], [2, 0, 1], [2, 1, 0]];
    let idx = |p: [usize; 3]| group.iter().position(|q| *q == p).unwrap();
    (0..6)
        .map(|g| (0..6).map(|h| idx([group[g][group[h][0]], group[g][group[h][1]], group[g][group[h][2]]])).collect())
        .collect()
}

/// The S3 slab kernel of YM-R73 (`s3_slab`), with every fine spatial factor 1 + v[ab != ba]
/// divided by the scalar `scale`. scale = 1 reproduces YM-R73 exactly.
fn s3_slab(v: &Q, scale: &Q, w: usize) -> (QPM, Q) {
    let mul = s3_tables();
    let inv: Vec<usize> = (0..6).map(|g| (0..6).find(|&h| mul[g][h] == 0).unwrap()).collect();
    let states: Vec<(usize, usize)> = (0..36).map(|i| (i / 6, i % 6)).collect();
    let mut orbit_of = vec![usize::MAX; 36];
    let mut orbits: Vec<Vec<usize>> = vec![];
    for i in 0..36 {
        if orbit_of[i] != usize::MAX {
            continue;
        }
        let (a, b) = states[i];
        let mut members: Vec<usize> = (0..6).map(|h| 6 * mul[mul[h][a]][inv[h]] + mul[mul[h][b]][inv[h]]).collect();
        members.sort();
        members.dedup();
        for &mbr in &members {
            orbit_of[mbr] = orbits.len();
        }
        orbits.push(members);
    }
    assert_eq!(orbits.len(), 11);
    let (va, vb) = (v.numer().clone(), v.denom().clone());
    let nc: Vec<bool> = states.iter().map(|&(a, b)| mul[a][b] != mul[b][a]).collect();
    let base: Vec<Vec<BigInt>> = (0..36)
        .map(|x| {
            (0..36)
                .map(|y| {
                    let (a, b) = states[x];
                    let (c, d) = states[y];
                    bi(if a == c { 7 } else { 1 }) * bi(if b == d { 7 } else { 1 })
                })
                .collect()
        })
        .collect();
    let dmul: Vec<BigInt> = (0..36).map(|x| if nc[x] { &vb + &va } else { vb.clone() }).collect();
    let mut free = (0..36).map(|i| (0..36).map(|j| bi((i == j) as i64)).collect::<Vec<_>>()).collect::<Vec<_>>();
    let mut full = free.clone();
    let mm = |a: &Vec<Vec<BigInt>>, b: &Vec<Vec<BigInt>>| -> Vec<Vec<BigInt>> {
        (0..36).map(|i| (0..36).map(|j| (0..36).map(|k| &a[i][k] * &b[k][j]).sum()).collect()).collect()
    };
    let dressed: Vec<Vec<BigInt>> = (0..36).map(|i| base[i].iter().map(|c| c * &dmul[i]).collect()).collect();
    for _ in 0..w {
        free = mm(&free, &base);
        full = mm(&full, &dressed);
    }
    let two_w = bi(2).pow(w as u32);
    let scale_w = scale.pow(w as i32);
    let mut out: QPM = vec![vec![vec![Q::zero(); 4]; 11]; 11];
    let mut bundle_sup = Q::zero();
    for (i, orb) in orbits.iter().enumerate() {
        let x = orb[0];
        for y in 0..36 {
            let (a, b) = states[x];
            let (c, d) = states[y];
            let d1 = Q::new(bi(if a == c { 5 } else { -1 }), two_w.clone());
            let d2 = Q::new(bi(if b == d { 5 } else { -1 }), two_w.clone());
            let bundle = Q::new(full[x][y].clone(), &free[x][y] * vb.pow(w as u32)) / &scale_w - Q::one();
            if bundle.abs() > bundle_sup {
                bundle_sup = bundle.abs();
            }
            let marks = [d1, d2, bundle];
            let mut p: QP = vec![Q::one()];
            for f in &marks {
                let mut q = vec![Q::zero(); p.len() + 1];
                for (k, c) in p.iter().enumerate() {
                    q[k] += c;
                    q[k + 1] += c * f;
                }
                p = q;
            }
            let target = &mut out[i][orbit_of[y]];
            for k in 0..4 {
                target[k] += &p[k] / Q::from_integer(bi(36));
            }
        }
    }
    // The bundle mark is the bridge-conditional mean of the magnetic mark; for x the orbit
    // representative it ranges over all endpoint pairs up to simultaneous conjugation.
    (out, bundle_sup)
}

fn s3_circle(v: &Q, scale: &Q, widths: &[usize]) -> Circle {
    let mut cache: HashMap<usize, ((IPM, BigInt), Q)> = HashMap::new();
    let mut sups = vec![];
    let mut slabs: Vec<(IPM, BigInt)> = vec![];
    for &w in widths {
        let (mat, bsup) = cache
            .entry(w)
            .or_insert_with(|| {
                let (kernel, bsup) = s3_slab(v, scale, w);
                (to_int_matrix(&kernel), bsup)
            })
            .clone();
        let esup = Q::new(bi(5), bi(2).pow(w as u32));
        sups.push(esup.clone());
        sups.push(esup);
        sups.push(bsup);
        slabs.push(mat);
    }
    let mut c = circle(&slabs);
    c.sups = sups;
    c
}

fn log_series(p: &[Q], order: usize) -> Vec<Q> {
    assert!(p[0].is_one());
    let get = |k: usize| if k < p.len() { p[k].clone() } else { Q::zero() };
    let mut out = vec![Q::zero(); order + 1];
    for n in 1..=order {
        let mut acc = get(n) * Q::from_integer(bi(n as i64));
        for j in 1..n {
            acc -= Q::from_integer(bi(j as i64)) * &out[j] * get(n - j);
        }
        out[n] = acc / Q::from_integer(bi(n as i64));
    }
    out
}

/// Taylor coefficients of H = 2 log Z_s - log Z_d up to `order`.
fn defect_series(c: &Circle, order: usize) -> Vec<Q> {
    let d2 = &c.den * &c.den;
    let s: Vec<Q> = c.zs.iter().map(|x| Q::new(x.clone(), c.den.clone())).collect();
    let d: Vec<Q> = c.zd.iter().map(|x| Q::new(x.clone(), d2.clone())).collect();
    let (ls, ld) = (log_series(&s, order), log_series(&d, order));
    ls.iter().zip(ld.iter()).map(|(a, b)| a * Q::from_integer(bi(2)) - b).collect()
}

/// Exact Z_s(1), Z_d(1) and kappa = log(Z_s(1)^2 / Z_d(1)).
fn kappa(c: &Circle) -> (Q, Q, f64) {
    let zs1 = peval_q(&c.zs, &Q::one()) / Q::from_integer(c.den.clone());
    let zd1 = peval_q(&c.zd, &Q::one()) / Q::from_integer(&c.den * &c.den);
    let k = ln(&(&zs1 * &zs1 / &zd1));
    (zs1, zd1, k)
}

// ---------------------------------------------------------------- corridor geometry

/// Pseudo-hyperbolic distance of 0 and 1 in the disk D(c, R) (requires c - R < 0 < 1 < c + R).
fn rho_disk(c: &Q, r: &Q) -> Q {
    assert!(c - r < Q::zero() && c + r > Q::one(), "0 and 1 must lie inside the disk");
    r / (r * r + c * (Q::one() - c))
}

/// Strip bound: the largest real kappa >= 0 with pseudo-hyperbolic distance <= s from 0 in the
/// strip -A_- < Re < A_+.
fn strip_bound(a_plus: f64, a_minus: f64, s: f64) -> f64 {
    let w = a_plus + a_minus;
    let b = PI * a_minus / w;
    (2.0 * w / PI) * (s * b.sin() / (1.0 - s * b.cos())).atan()
}

fn one_sided_bound(a_plus: f64, s: f64) -> f64 {
    2.0 * a_plus * s / (1.0 + s)
}

/// Koebe: if a zero lies at distance a from 0 (or from 1), every simply connected domain containing
/// 0 and 1 and no zero has pseudo-hyperbolic distance rho(0,1) >= 1 + 2a - 2 sqrt(a(1+a)).
fn koebe_floor(a: f64) -> f64 {
    1.0 + 2.0 * a - 2.0 * (a * (1.0 + a)).sqrt()
}

/// Lower bound, valid for every simply connected zero-free corridor, on the a priori bound of
/// Theorem 2: its K is at least K(1) (sup |z| >= 1 since 1 lies in the corridor), its q at least the
/// Koebe floor, and for every r in (q, 1) the bound (8K/pi) (1+r)/(1-r) arctan((q/r)^m) is
/// increasing in K and q. On [r_i, r_{i+1}] the first factor is >= its value at r_i and the
/// arctangent >= its value at r_{i+1}; the minimum over the grid cells is a lower bound.
fn apriori_floor(k1: f64, q: f64, m: i32) -> f64 {
    let n = 20000;
    let mut best = f64::INFINITY;
    for i in 0..n {
        let r0 = q + (1.0 - q) * i as f64 / n as f64;
        let r1 = q + (1.0 - q) * (i + 1) as f64 / n as f64;
        let a = 8.0 * k1 / PI * (1.0 + r0) / (1.0 - r0);
        let b = (q / r1).powi(m).atan();
        best = best.min(a * b);
    }
    best * (1.0 - 1e-9)
}

// ---------------------------------------------------------------- floating boundary scan

fn feval(c: &[f64], z: C) -> C {
    let mut acc = C::new(0.0, 0.0);
    for k in (0..c.len()).rev() {
        acc = acc.mul(z).add(C::new(c[k], 0.0));
    }
    acc
}

struct FloatPair {
    s: Vec<f64>,
    d: Vec<f64>,
}

impl FloatPair {
    fn new(c: &Circle) -> FloatPair {
        FloatPair {
            s: c.zs.iter().map(|x| ratio_to_f64(x, &c.zs[0])).collect(),
            d: c.zd.iter().map(|x| ratio_to_f64(x, &c.zd[0])).collect(),
        }
    }
    /// Re H(z) (the normalizations cancel: zs(0)^2 = zd(0)).
    fn re_h(&self, z: C) -> f64 {
        2.0 * feval(&self.s, z).abs().ln() - feval(&self.d, z).abs().ln()
    }
}

/// ~max and ~min of Re H on |z - c| = r (upper half suffices by conjugate symmetry).
fn float_extremes(fp: &FloatPair, c: f64, r: f64, n: usize) -> (f64, f64) {
    let (mut hi, mut lo) = (f64::NEG_INFINITY, f64::INFINITY);
    for k in 0..=n {
        let th = PI * k as f64 / n as f64;
        let v = fp.re_h(C::new(c + r * th.cos(), r * th.sin()));
        hi = hi.max(v);
        lo = lo.min(v);
    }
    (hi, lo)
}

// ---------------------------------------------------------------- exact boundary certificate

/// Nonnegative dyadic rational num / 2^exp.
#[derive(Clone, Debug)]
struct Dy {
    num: BigInt,
    exp: u32,
}

impl Dy {
    fn align(a: &Dy, b: &Dy) -> (BigInt, BigInt, u32) {
        let e = a.exp.max(b.exp);
        (&a.num << (e - a.exp), &b.num << (e - b.exp), e)
    }
    fn add(&self, o: &Dy) -> Dy {
        let (x, y, e) = Dy::align(self, o);
        Dy { num: x + y, exp: e }
    }
    fn sub(&self, o: &Dy) -> Dy {
        let (x, y, e) = Dy::align(self, o);
        Dy { num: x - y, exp: e }
    }
    fn is_positive(&self) -> bool {
        self.num.is_positive()
    }
    /// ln of a positive dyadic (double precision; callers add a margin).
    fn ln(&self) -> f64 {
        exact_transfer::exact::ln_integer(&self.num) - self.exp as f64 * std::f64::consts::LN_2
    }
}

/// floor(sqrt(s) * 2^k) and that plus one, as dyadics with exponent k, for an integer s >= 0;
/// k is chosen so that the result carries at least 70 bits.
fn sqrt_dy(s: &BigInt) -> (Dy, Dy) {
    let k = (((140i64 - s.bits() as i64).max(0) + 1) / 2) as u32;
    let r = (s << (2 * k)).sqrt();
    (Dy { num: r.clone(), exp: k }, Dy { num: r + 1, exp: k })
}

/// Smallest dyadic rational with about `prec` significant bits that is >= x (x > 0).
fn dyadic_up(x: &Q, prec: i64) -> Q {
    let (n, d) = (x.numer(), x.denom());
    let e = prec - (n.bits() as i64 - d.bits() as i64);
    if e >= 0 {
        Q::new(((n << e as u32) + d - 1) / d, BigInt::one() << e as u32)
    } else {
        Q::from_integer(((n + (d << (-e) as u32) - 1) / (d << (-e) as u32)) << (-e) as u32)
    }
}

/// Exact Taylor data of one integer polynomial at a boundary point z = w / D, w = u + i v:
/// with Pt(y) = D^n p(y / D) = sum a_j D^(n-j) y^j and Pt(w + y) = sum e_k y^k (Gaussian
/// integers), p(z + h) = D^(-n) sum e_k (D h)^k. Stored: bounds on |e_0| and upper bounds m_k on
/// |e_k| for k >= 1 (|e_1| through an integer square root, |Re| + |Im| for k >= 2).
#[derive(Clone)]
struct Taylor {
    e0: (Dy, Dy),
    mk: Vec<BigInt>,
}

fn taylor_at(p: &IP, u: &BigInt, v: &BigInt, d: &BigInt) -> Taylor {
    let n = deg(p);
    let mut re: Vec<BigInt> = vec![BigInt::zero(); n + 1];
    let mut im: Vec<BigInt> = vec![BigInt::zero(); n + 1];
    let mut dp = BigInt::one();
    for j in (0..=n).rev() {
        re[j] = &p[j] * &dp;
        dp *= d;
    }
    for i in 0..n {
        for j in (i..n).rev() {
            let (a, b) = (re[j + 1].clone(), im[j + 1].clone());
            re[j] += &a * u - &b * v;
            im[j] += &a * v + &b * u;
        }
    }
    let e0 = sqrt_dy(&(&re[0] * &re[0] + &im[0] * &im[0]));
    let mut mk = vec![BigInt::zero(); n + 1];
    for k in 1..=n {
        mk[k] = if k == 1 {
            (&re[1] * &re[1] + &im[1] * &im[1]).sqrt() + 1
        } else {
            re[k].abs() + im[k].abs()
        };
    }
    Taylor { e0, mk }
}

/// Upper bound, as a dyadic, of D^n max_{|h| <= delta} |p(z+h) - p(z)| = sum_{k>=1} m_k (D delta)^k,
/// for delta = dn / 2^de: sum m_k (D dn)^k 2^(de (n-k)) / 2^(de n).
fn remainder(t: &Taylor, d: &BigInt, dn: &BigInt, de: u32) -> Dy {
    let n = t.mk.len() - 1;
    let x = d * dn;
    let mut acc = BigInt::zero();
    for k in (1..=n).rev() {
        acc = acc * &x + (&t.mk[k] << (de * (n - k) as u32));
    }
    // acc now equals sum_k m_k x^(k-1) 2^(de (n-k)); multiply by x once more
    Dy { num: acc * &x, exp: de * n as u32 }
}

#[derive(Clone)]
struct PointData {
    u: BigInt,
    v: BigInt,
    d: BigInt,
    ts: Taylor,
    td: Taylor,
    re_h: f64, // ~Re H(z)
}

struct Certifier<'a> {
    zs: &'a IP,
    zd: &'a IP,
    c: Q,
    r: Q,
    cache: HashMap<(i8, Q), PointData>,
}

impl<'a> Certifier<'a> {
    fn new(circle: &'a Circle, c: &Q, r: &Q) -> Certifier<'a> {
        assert_eq!(deg(&circle.zd), 2 * deg(&circle.zs), "the D-scales cancel only for deg Z_d = 2 deg Z_s");
        Certifier { zs: &circle.zs, zd: &circle.zd, c: c.clone(), r: r.clone(), cache: HashMap::new() }
    }

    /// Point of the upper half circle: sigma = +1: c + R((1-t^2) + 2it)/(1+t^2), t in [0,1]
    /// (from c+R to c+iR); sigma = -1: c + R((t^2-1) + 2it)/(1+t^2) (from c-R to c+iR).
    fn point(&mut self, sigma: i8, t: &Q) -> PointData {
        let key = (sigma, t.clone());
        if let Some(p) = self.cache.get(&key) {
            return p.clone();
        }
        let (a, b) = (t.numer().clone(), t.denom().clone());
        let q2 = &a * &a + &b * &b;
        let re_unit = if sigma > 0 { &b * &b - &a * &a } else { &a * &a - &b * &b };
        let im_unit = bi(2) * &a * &b;
        let d = self.c.denom() * self.r.denom() * &q2;
        let u = self.c.numer() * self.r.denom() * &q2 + self.r.numer() * self.c.denom() * &re_unit;
        let v = self.r.numer() * self.c.denom() * &im_unit;
        let ts = taylor_at(self.zs, &u, &v, &d);
        let td = taylor_at(self.zd, &u, &v, &d);
        // 2 ln|zs| - ln|zd| = 2 ln|e0_s| - ln|e0_d| since D^(2 n_s) = D^(n_d)
        let re_h = 2.0 * ts.e0.1.ln() - td.e0.0.ln();
        let pd = PointData { u, v, d, ts, td, re_h };
        self.cache.insert(key, pd.clone());
        pd
    }

    /// Certified upper bounds on Re H and -Re H over the arc between two points (infinity if the
    /// remainder swamps the value). Every point of an arc of angle <= pi lies within
    /// (pi/4) * chord < (79/100) * chord of one endpoint.
    fn arc_bound(&self, p: &PointData, q: &PointData) -> (f64, f64) {
        let du = &p.u * &q.d - &q.u * &p.d;
        let dv = &p.v * &q.d - &q.v * &p.d;
        let chord2: BigInt = &du * &du + &dv * &dv;
        let chord_num: BigInt = chord2.sqrt() + 1; // chord <= chord_num / (D_p D_q)
        let den = &p.d * &q.d * bi(100);
        let numer = chord_num * bi(79);
        // delta = dn / 2^de >= numer / den
        let de = (64 + den.bits() as i64 - numer.bits() as i64).max(0) as u32;
        let dn = ((numer << de) + &den - 1) / &den;
        let mut plus = f64::NEG_INFINITY;
        let mut minus = f64::NEG_INFINITY;
        for e in [p, q] {
            let rs = remainder(&e.ts, &e.d, &dn, de);
            let rd = remainder(&e.td, &e.d, &dn, de);
            let us = e.ts.e0.1.add(&rs);
            let ls = e.ts.e0.0.sub(&rs);
            let ud = e.td.e0.1.add(&rd);
            let ld = e.td.e0.0.sub(&rd);
            let bp = if ld.is_positive() { 2.0 * us.ln() - ld.ln() } else { f64::INFINITY };
            let bm = if ls.is_positive() { ud.ln() - 2.0 * ls.ln() } else { f64::INFINITY };
            plus = plus.max(bp);
            minus = minus.max(bm);
        }
        (plus, minus)
    }

    /// Adaptive certificate on the whole circle. Returns (A_+ certified, A_- certified,
    /// ~max Re H at points, ~max -Re H at points, number of arcs). An arc is split while its bound
    /// exceeds the largest point value by more than tol * max(|value|, floor).
    fn certify(&mut self, tol: f64, floor: f64, max_arcs: usize) -> (f64, f64, f64, f64, usize) {
        let n0 = 128i64;
        let mut arcs: Vec<(i8, Q, Q, f64, f64)> = vec![];
        let mut pts_plus = f64::NEG_INFINITY;
        let mut pts_minus = f64::NEG_INFINITY;
        let mut fresh: Vec<(i8, Q, Q)> = vec![];
        for sigma in [1i8, -1] {
            for j in 0..n0 {
                fresh.push((sigma, qr(j, n0), qr(j + 1, n0)));
            }
        }
        loop {
            for (sigma, t0, t1) in fresh.drain(..) {
                let p = self.point(sigma, &t0);
                let q = self.point(sigma, &t1);
                pts_plus = pts_plus.max(p.re_h).max(q.re_h);
                pts_minus = pts_minus.max(-p.re_h).max(-q.re_h);
                let (bp, bm) = self.arc_bound(&p, &q);
                arcs.push((sigma, t0, t1, bp, bm));
            }
            let tp = tol * pts_plus.abs().max(floor);
            let tm = tol * pts_minus.abs().max(floor);
            let cert_plus = arcs.iter().fold(f64::NEG_INFINITY, |a, b| a.max(b.3));
            let cert_minus = arcs.iter().fold(f64::NEG_INFINITY, |a, b| a.max(b.4));
            let any = arcs.iter().any(|a| a.3 > pts_plus + tp || a.4 > pts_minus + tm);
            if !any || arcs.len() >= max_arcs {
                return (cert_plus + 1e-9, cert_minus + 1e-9, pts_plus, pts_minus, arcs.len());
            }
            let mut keep = Vec::with_capacity(arcs.len());
            for a in arcs.into_iter() {
                if a.3 > pts_plus + tp || a.4 > pts_minus + tm {
                    let mid = (&a.1 + &a.2) / Q::from_integer(bi(2));
                    fresh.push((a.0, a.1.clone(), mid.clone()));
                    fresh.push((a.0, mid, a.2));
                } else {
                    keep.push(a);
                }
            }
            arcs = keep;
        }
    }
}

// ---------------------------------------------------------------- modes

fn pinned(scale: &Q) -> Circle {
    s3_circle(&Q::one(), scale, &[2, 3, 2, 3, 2])
}

fn check() {
    println!("== Pinned S3 one-cell example (v = 1, widths (2,3,2,3,2), m = 5): replay of YM-R73 and of the PI's ARM calculation");
    let c1 = pinned(&Q::one());
    let (zs1, zd1, k1) = kappa(&c1);
    let defect = defect_series(&c1, 6);
    println!(
        "c=1: deg Zs={} Zd={}; Z_s(1) = {}; defect zero below degree 5: {}; [z^5] = {}",
        deg(&c1.zs),
        deg(&c1.zd),
        qs(&zs1),
        defect[..5].iter().all(|x| x.is_zero()),
        qs(&defect[5])
    );
    assert_eq!(qs(&zs1), "3212756570871804481/12173449145352192", "YM-R73 Z_s(1)");
    assert_eq!(qs(&defect[5]), "4734578257439990931827/535475251337913969159168", "YM-R73 [z^5]");
    println!("c=1: Z_d(1) = {}; kappa = log(Z_s(1)^2/Z_d(1)) = {:.12e}", qs(&zd1), k1);
    let c32 = pinned(&qr(3, 2));
    let (zs32, zd32, k32) = kappa(&c32);
    let defect32 = defect_series(&c32, 6);
    println!(
        "c=3/2: Z_s(1) = {}; Z_d(1) = {}; kappa = {:.12e}; defect zero below degree 5: {}; [z^5] = {}",
        qs(&zs32),
        qs(&zd32),
        k32,
        defect32[..5].iter().all(|x| x.is_zero()),
        qs(&defect32[5])
    );
    let exact_k1 = &zs1 * &zs1 / &zd1;
    let exact_k32 = &zs32 * &zs32 / &zd32;
    println!("exact ratio Z_s(1)^2/Z_d(1) identical for c=1 and c=3/2: {}", exact_k1 == exact_k32);
    assert_eq!(exact_k1, exact_k32);
    // The ARM calculation's annuli and disk counts, re-checked with this code.
    let ps1 = primitive(&c1.zs);
    let pd1 = primitive(&c1.zd);
    let ps32 = primitive(&c32.zs);
    let pd32 = primitive(&c32.zd);
    let cnt = |p: &IP, n: i64, d: i64| count_in_disk(p, &bi(n), &bi(d));
    println!(
        "c=3/2 Z_s: zeros in |z|<26793/16384: {:?}, in |z|<53589/32768: {:?}; Z_d: zeros in |z|<50733/32768: {:?}, in |z|<3171/2048: {:?}",
        cnt(&ps32, 26793, 16384),
        cnt(&ps32, 53589, 32768),
        cnt(&pd32, 50733, 32768),
        cnt(&pd32, 3171, 2048)
    );
    let half = qr(1, 2);
    for (name, p) in [("c=1 Z_s", &ps1), ("c=1 Z_d", &pd1), ("c=3/2 Z_s", &ps32), ("c=3/2 Z_d", &pd32)] {
        println!(
            "{}: zeros in D(1/2,33/64): {:?}, in D(1/2,3/4): {:?}",
            name,
            count_in_shifted_disk(p, &half, &qr(33, 64)),
            count_in_shifted_disk(p, &half, &qr(3, 4))
        );
    }
    // Positive test of the shifted count: the ARM calculation's brackets for the distance from 1/2
    // to the nearest zero (original marking).
    println!(
        "c=1 shifted counts about 1/2: Z_s in D(1/2,29313/32768): {:?}, in D(1/2,7329/8192): {:?}; Z_d in D(1/2,3633/4096): {:?}, in D(1/2,29067/32768): {:?}",
        count_in_shifted_disk(&ps1, &half, &qr(29313, 32768)),
        count_in_shifted_disk(&ps1, &half, &qr(7329, 8192)),
        count_in_shifted_disk(&pd1, &half, &qr(3633, 4096)),
        count_in_shifted_disk(&pd1, &half, &qr(29067, 32768))
    );
    // Self-test of the boundary certificate on a pair with a known answer: zs = (3+z)^2,
    // zd = (2+z)^4, so 2 log|zs| - log|zd| = 2 log((10 + 6 cos t)/(5 + 4 cos t)) on |z| = 1, which
    // decreases in cos t: maximum 2 log 4 at z = -1, minimum 2 log(16/9) at z = 1.
    let toy = Circle { zs: vec![bi(9), bi(6), bi(1)], zd: vec![bi(16), bi(32), bi(24), bi(8), bi(1)], den: bi(1), m: 1, sups: vec![] };
    let mut cert = Certifier::new(&toy, &Q::zero(), &Q::one());
    let (ap, am, pp, pm, arcs) = cert.certify(1e-5, 1.0, 1 << 16);
    println!(
        "self-test: toy pair on |z|=1: max certified <= {:.9} (points {:.9}, exact {:.9}); max of the negative certified <= {:.9} (points {:.9}, exact {:.9}); {} arcs",
        ap,
        pp,
        2.0 * 4.0f64.ln(),
        am,
        pm,
        -2.0 * (16.0f64 / 9.0).ln(),
        arcs
    );
    assert!(ap >= 2.0 * 4.0f64.ln() && am >= -2.0 * (16.0f64 / 9.0).ln());
}

fn roots() {
    for (label, scale) in [("c=1", Q::one()), ("c=3/2", qr(3, 2))] {
        let c = pinned(&scale);
        println!("== {} : floating roots (guide), sorted by modulus; dist0 = |z|, dist1 = |z-1|", label);
        for (name, p) in [("Z_s", &c.zs), ("Z_d", &c.zd)] {
            let rts = roots_f(p);
            for z in rts.iter().filter(|z| z.im >= -1e-12) {
                println!(
                    "  {} root ~{}  |z|~{:.6}  |z-1|~{:.6}  arg/pi~{:.4}",
                    name,
                    fmt_c(*z),
                    z.abs(),
                    z.sub(C::new(1.0, 0.0)).abs(),
                    z.im.atan2(z.re) / PI
                );
            }
        }
        // Koebe floor from certified upper bounds on the distances of the nearest zeros to 0 and 1.
        let prod = pmul(&primitive(&c.zs), &primitive(&c.zd));
        let all = roots_f(&prod);
        let a = all.iter().map(|z| z.abs()).fold(f64::INFINITY, f64::min);
        let b = all.iter().map(|z| z.sub(C::new(1.0, 0.0)).abs()).fold(f64::INFINITY, f64::min);
        let up = |x: f64| -> Q { dyadic_up(&Q::from_float(x * (1.0 + 1e-6)).unwrap(), 30) };
        let (a_hi, b_hi) = (up(a), up(b));
        let ca = count_in_shifted_disk(&prod, &Q::zero(), &a_hi).unwrap();
        let cb = count_in_shifted_disk(&prod, &Q::one(), &b_hi).unwrap();
        assert!(ca >= 1 && cb >= 1);
        let (fa, fb) = (koebe_floor(to_f64(&a_hi)), koebe_floor(to_f64(&b_hi)));
        println!(
            "  certified: {} zero(s) of Z_s Z_d in D(0,{:.7}), {} in D(1,{:.7}); Koebe floor for every simply connected zero-free corridor: rho >= max({:.6}, {:.6}) = {:.6}; rho^5 >= {:.4e}",
            ca,
            to_f64(&a_hi),
            cb,
            to_f64(&b_hi),
            fa,
            fb,
            fa.max(fb),
            fa.max(fb).powi(5)
        );
        let k1: f64 = c.sups.iter().map(|f| to_f64(f).ln_1p()).sum::<f64>() * (1.0 - 1e-12);
        let qf = fa.max(fb) * (1.0 - 1e-9);
        let floor = apriori_floor(k1, qf, c.m as i32);
        println!(
            "  a priori route (Theorem 2) on any corridor: K >= K(1) = {:.6}, q >= {:.6}: bound >= {:.6e} ({} 1/45 = {:.6e})",
            k1,
            qf,
            floor,
            if floor > 1.0 / 45.0 { "above" } else { "not above" },
            1.0 / 45.0
        );
    }
}

/// Margin of the disk D(c0, R) about the segment: the largest eta with D(0,eta), D(1,eta) inside.
fn margin(c0: f64, r: f64) -> f64 {
    r - c0.abs().max((1.0 - c0).abs())
}

/// Sum of ln(1 + rhat sup|f_i|) over the marks of the short circle: log|Z_s(z)| <= K_s for
/// |z| <= rhat, since |E prod(1 + z f_i)| <= prod(1 + |z| sup|f_i|). The double has every mark twice.
fn k_short(c: &Circle, rhat: f64) -> f64 {
    c.sups.iter().map(|f| (rhat * to_f64(f)).ln_1p()).sum::<f64>() * (1.0 + 1e-12)
}

/// A priori bound on a zero-free disk Omega' with pseudo-hyperbolic distance rho' of 0 and 1:
/// on the hyperbolic disk of radius r about 0 (Borel-Caratheodory, log Z(0) = 0),
///   Re H <= 2 K_s + 2 K_d r/(1-r),   -Re H <= K_d + 4 K_s r/(1-r),   K_d = 2 K_s,
/// and Schwarz's lemma on that disk gives kappa <= strip_bound(A_+(r), A_-(r), (rho'/r)^m).
/// Returns (min over a grid of r, minimizing r).
fn apriori_bound(ks: f64, rho: f64, m: i32) -> (f64, f64) {
    let kd = 2.0 * ks;
    let mut best = (f64::INFINITY, 0.0);
    for j in 1..4000 {
        let r = rho + (1.0 - rho) * j as f64 / 4000.0;
        let x = r / (1.0 - r);
        let ap = 2.0 * ks + 2.0 * kd * x;
        let am = kd + 4.0 * ks * x;
        let b = strip_bound(ap, am, (rho / r).powi(m));
        if b < best.0 {
            best = (b, r);
        }
    }
    best
}

/// Ratio-defect form: R = Z_s^2/Z_d - 1 = O(z^m) needs only Z_d zero-free; with
/// sup |Z_s^2/Z_d| <= e^{A_+} on the boundary, kappa <= ln(1 + s e^{A_+}) - ln(1 + s e^{-A_+}).
fn ratio_bound(a_plus: f64, s: f64) -> f64 {
    (s * a_plus.exp()).ln_1p() - (s * (-a_plus).exp()).ln_1p()
}

/// Floating scan of disks D(c0, R) (guide): oracle bounds from sampled A_+- in three margin classes,
/// and the a priori bound.
fn scan() {
    let etas = [0.125f64, 0.25, 0.5, 0.75];
    for (label, scale) in [("c=1", Q::one()), ("c=3/2", qr(3, 2))] {
        let c = pinned(&scale);
        let m = c.m as i32;
        let (_, _, kap) = kappa(&c);
        let fp = FloatPair::new(&c);
        let mut all = roots_f(&c.zs);
        all.extend(roots_f(&c.zd));
        println!("== {} : floating scan of corridor disks D(c0,R) (m = {}, exact kappa = {:.6e}, 1/45 = {:.6e})", label, m, kap, 1.0 / 45.0);
        let mut best_eta = vec![(f64::INFINITY, 0.0, 0.0, 0.0, 0.0, 0.0); etas.len()];
        let mut best_ap = (f64::INFINITY, 0.0, 0.0, 0.0, 0.0);
        for i in 0..=70 {
            let c0 = -0.5 + 0.05 * i as f64;
            let rmax = all.iter().map(|z| z.sub(C::new(c0, 0.0)).abs()).fold(f64::INFINITY, f64::min);
            let rmin = c0.abs().max((1.0 - c0).abs());
            if rmax <= rmin {
                continue;
            }
            for j in 1..100 {
                let r = rmin + (rmax - rmin) * j as f64 / 100.0;
                let rho = r / (r * r + c0 * (1.0 - c0));
                let s = rho.powi(m);
                let eta = margin(c0, r);
                let (hi, lo) = float_extremes(&fp, c0, r, 1500);
                let b2 = strip_bound(hi.max(1e-12), (-lo).max(1e-12), s);
                for (k, e) in etas.iter().enumerate() {
                    if eta >= *e && b2 < best_eta[k].0 {
                        best_eta[k] = (b2, c0, r, rho, hi, -lo);
                    }
                }
                let ks = k_short(&c, c0.abs() + r);
                let (ba, rr) = apriori_bound(ks, rho, m);
                if ba < best_ap.0 {
                    best_ap = (ba, c0, r, ks, rr);
                }
            }
        }
        for (k, e) in etas.iter().enumerate() {
            let b = best_eta[k];
            println!(
                "  oracle, margin >= {:.3}: best ~D({:.2},{:.4}) rho~{:.4} rho^m~{:.3e} A+~{:.4} A-~{:.4} strip bound~{:.4e} ({:.1} x kappa)",
                e, b.1, b.2, b.3, b.3.powi(m), b.4, b.5, b.0, b.0 / kap
            );
        }
        println!(
            "  a priori (Borel-Caratheodory from |Z| <= prod(1+|z| sup|f|)): best ~D({:.2},{:.4}) K_s~{:.3} r~{:.4} bound~{:.4e} ({:.1e} x kappa)",
            best_ap.1, best_ap.2, best_ap.3, best_ap.4, best_ap.0, best_ap.0 / kap
        );
    }
}

fn certify_disk(label: &str, c: &Circle, c0: &Q, r: &Q, kap: f64) {
    let clock = std::time::Instant::now();
    let ps = primitive(&c.zs);
    let pd = primitive(&c.zd);
    let ns = count_in_shifted_disk(&ps, c0, r);
    let nd = count_in_shifted_disk(&pd, c0, r);
    let rho = rho_disk(c0, r);
    let s_q = rho.pow(c.m as i32);
    let s = to_f64(&s_q) * (1.0 + 1e-12);
    let eta = margin(to_f64(c0), to_f64(r));
    print!("{} D({}, {}), margin {:.4}: zeros of Z_s, Z_d in the closed disk: {:?}, {:?}", label, qs(c0), qs(r), eta, ns, nd);
    if nd != Some(0) {
        println!(" -> not a zero-free corridor");
        return;
    }
    if ns != Some(0) {
        println!(" -> Z_d zero-free only (ratio form would apply; not certified here)");
        return;
    }
    let mut cert = Certifier::new(c, c0, r);
    let (ap, am, pp, pm, arcs) = cert.certify(1e-2, 2e-3, 1 << 17);
    let b1 = one_sided_bound(ap, s) + 1e-9;
    let b2 = strip_bound(ap, am, s) + 1e-9;
    let b3 = ratio_bound(ap, s) + 1e-9;
    let ks = k_short(c, to_f64(&(c0.abs() + r)));
    let (ba, rr) = apriori_bound(ks, to_f64(&rho), c.m as i32);
    println!(
        "\n    rho = {} ~{:.6}, rho^m ~{:.6e}; A_+ <= {:.6} (points ~{:.6}); A_- <= {:.6} (points ~{:.6}); {} arcs, {:.1} s",
        qs(&rho),
        to_f64(&rho),
        s,
        ap,
        pp,
        am,
        pm,
        arcs,
        clock.elapsed().as_secs_f64()
    );
    println!(
        "    oracle bounds: kappa <= {:.6e} (strip), {:.6e} (one-sided), {:.6e} (ratio form); exact kappa = {:.6e}; strip/kappa ~{:.2}; strip vs 1/45: {}",
        b2,
        b1,
        b3,
        kap,
        b2 / kap,
        if b2 <= 1.0 / 45.0 { "below" } else { "above" }
    );
    println!(
        "    a priori bound on this disk: K_s = {:.4} (rhat = {}), best r ~{:.4}: kappa <= {:.4e} ({:.2e} x kappa)",
        ks,
        qs(&(c0.abs() + r)),
        rr,
        ba * (1.0 + 1e-9),
        ba / kap
    );
}

fn certify(which: &str) {
    let c1 = pinned(&Q::one());
    let (_, _, k1) = kappa(&c1);
    let c32 = pinned(&qr(3, 2));
    let (_, _, k32) = kappa(&c32);
    println!("== Certified corridors on the pinned S3 example (m = 5); marks sup norms c=1: {:?}", c1.sups.iter().map(qs).collect::<Vec<_>>());
    println!("   marks sup norms c=3/2: {:?}", c32.sups.iter().map(qs).collect::<Vec<_>>());
    if which == "all" || which == "c1" {
        for (c0, r) in CORRIDORS_C1 {
            certify_disk("c=1", &c1, &qr(c0.0, c0.1), &qr(r.0, r.1), k1);
        }
    }
    if which == "all" || which == "c32" {
        for (c0, r) in CORRIDORS_C32 {
            certify_disk("c=3/2", &c32, &qr(c0.0, c0.1), &qr(r.0, r.1), k32);
        }
    }
}

const CORRIDORS_C1: [((i64, i64), (i64, i64)); 8] = [
    ((1, 2), (33, 64)),
    ((9, 20), (173, 256)),
    ((1, 2), (5, 8)),
    ((1, 2), (3, 4)),
    ((1, 2), (7, 8)),
    ((3, 4), (9, 8)),
    ((1, 1), (43, 32)),
    ((3, 2), (59, 32)),
];

const CORRIDORS_C32: [((i64, i64), (i64, i64)); 9] = [
    ((1, 2), (33, 64)),
    ((1, 2), (3, 4)),
    ((1, 5), (269, 256)),
    ((2, 5), (283, 256)),
    ((1, 2), (5, 4)),
    ((1, 2), (21, 16)),
    ((0, 1), (3, 2)),
    ((1, 4), (11, 8)),
    ((1, 1), (5, 4)),
];

/// Second method for the boundary extremes: dense double-precision sampling of Re H on each
/// certified circle (independent of the exact Taylor certificate; guidance, a lower estimate of the
/// true extremes, so it must not exceed the certified A_+-).
fn crosscheck() {
    for (label, scale, list) in [("c=1", Q::one(), &CORRIDORS_C1[..]), ("c=3/2", qr(3, 2), &CORRIDORS_C32[..])] {
        let c = pinned(&scale);
        let fp = FloatPair::new(&c);
        for (c0, r) in list {
            let (c0f, rf) = (c0.0 as f64 / c0.1 as f64, r.0 as f64 / r.1 as f64);
            let (hi, lo) = float_extremes(&fp, c0f, rf, 200000);
            println!("{} D({}/{}, {}/{}): sampled ~max Re H {:.6}, ~max -Re H {:.6} (200001 points)", label, c0.0, c0.1, r.0, r.1, hi, -lo);
        }
    }
}

/// Equal widths 2, growing m, at a fixed disk: exact zero counts in the closed disk, the a priori
/// bound (Theorem 2 of the note) against the exact kappa_m, and the oracle bound for small m.
/// The c = 3/2 rows use the Haar-mean marking of the PI's ARM calculation as input.
fn family(which: &str) {
    let cases: Vec<(&str, Q, Q, Q)> = vec![("c=1", Q::one(), qr(1, 2), qr(6, 5)), ("c=3/2", qr(3, 2), qr(0, 1), qr(3, 2))];
    for (label, scale, c0, r) in cases {
        if which != "all" && which != label {
            continue;
        }
        let rho = rho_disk(&c0, &r);
        println!(
            "== S3 v=1, equal widths 2, m slabs, {} marking, disk D({},{}), rho = {} ~{:.6}",
            label,
            qs(&c0),
            qs(&r),
            qs(&rho),
            to_f64(&rho)
        );
        let mut first_below: Option<usize> = None;
        let mut k_per_slab = 0.0;
        for m in [2usize, 3, 4, 5, 6, 8, 10, 12, 16] {
            let clock = std::time::Instant::now();
            let c = s3_circle(&Q::one(), &scale, &vec![2; m]);
            let (_, _, k) = kappa(&c);
            let ps = primitive(&c.zs);
            let pd = primitive(&c.zd);
            let near = |p: &IP| -> f64 {
                roots_f(p).iter().map(|z| z.sub(C::new(to_f64(&c0), 0.0)).abs()).fold(f64::INFINITY, f64::min)
            };
            // Floating roots are a guide only up to degree 40; beyond that the double-precision
            // Aberth iteration on these coefficient ranges is not trusted (see `probe`).
            let (fs, fd) = if deg(&c.zd) <= 40 { (near(&c.zs), near(&c.zd)) } else { (f64::NAN, f64::NAN) };
            let ns = count_in_shifted_disk(&ps, &c0, &r);
            let nd = count_in_shifted_disk(&pd, &c0, &r);
            let ks = k_short(&c, to_f64(&(c0.abs() + &r)));
            k_per_slab = ks / m as f64;
            let (ba, rr) = apriori_bound(ks, to_f64(&rho), m as i32);
            let free = ns == Some(0) && nd == Some(0);
            let mut line = format!(
                "m={:>2} t={:>3}: kappa_m = {:.6e}; ~nearest zero to the center: Z_s {:.5}, Z_d {:.5}; zeros in the closed disk (certified) {:?}, {:?}; K_s = {:.3}; a priori bound {:.4e} (r~{:.4}, {:.2e} x kappa)",
                m,
                2 * m,
                k,
                fs,
                fd,
                ns,
                nd,
                ks,
                ba * (1.0 + 1e-9),
                rr,
                ba / k
            );
            if free && ba <= 1.0 / 45.0 && first_below.is_none() {
                first_below = Some(m);
                line += " <= 1/45 (first)";
            }
            if !free {
                line += " [disk not zero-free: bound void]";
            }
            if free && m <= 6 {
                let mut cert = Certifier::new(&c, &c0, &r);
                let (ap, am, _, _, arcs) = cert.certify(1e-2, 2e-3, 1 << 17);
                let s = to_f64(&rho.pow(m as i32)) * (1.0 + 1e-12);
                line += &format!("; oracle A_+ <= {:.5}, A_- <= {:.5} ({} arcs), strip bound {:.4e}", ap, am, arcs, strip_bound(ap, am, s) + 1e-9);
            }
            line += &format!(" [{:.1} s]", clock.elapsed().as_secs_f64());
            println!("{}", line);
        }
        match first_below {
            Some(m) => println!("  first listed m with a certified zero-free disk and a priori bound <= 1/45: m = {}", m),
            None => println!("  no listed m reaches a priori bound <= 1/45"),
        }
        // Extrapolation (not certified): K = k m with the per-slab constant above, same disk.
        let mut m = 2usize;
        while apriori_bound(k_per_slab * m as f64, to_f64(&rho), m as i32).0 > 1.0 / 45.0 {
            m += 1;
        }
        println!(
            "  if the disk stayed zero-free for all m (not certified), Theorem 2 with K = {:.4} m would first give <= 1/45 at m = {} (t = {})",
            k_per_slab,
            m,
            2 * m
        );
    }
}

/// Exact test of the floating "roots" of Z_d near the disk D(1/2, 6/5) (original marking, equal
/// widths 2): |Z_d| at the dyadic rounding of each floating root, against the minimum of |Z_d| on
/// four neighbors at distance 1/100. A genuine simple zero gives a ratio near 1e-4 or less.
fn probe() {
    for m in [6usize, 10, 12] {
        let c = s3_circle(&Q::one(), &Q::one(), &vec![2; m]);
        let rts = roots_f(&c.zd);
        let abs_at = |x: f64, y: f64| -> f64 {
            let d = BigInt::one() << 30u32;
            let u = BigInt::from((x * 2f64.powi(30)).round() as i64);
            let v = BigInt::from((y * 2f64.powi(30)).round() as i64);
            let t = taylor_at(&c.zd, &u, &v, &d);
            // ln|Z_d| up to the common scale ln D^n (D = 2^30 at every probe point)
            t.e0.1.ln()
        };
        let mut shown = 0;
        for z in rts.iter().filter(|z| z.im >= 0.0 && z.sub(C::new(0.5, 0.0)).abs() < 1.3) {
            let at = abs_at(z.re, z.im);
            let nb = [(0.01, 0.0), (-0.01, 0.0), (0.0, 0.01), (0.0, -0.01)]
                .iter()
                .map(|(dx, dy)| abs_at(z.re + dx, z.im + dy))
                .fold(f64::INFINITY, f64::min);
            let at = (at - nb).exp();
            let nb = 1.0;
            println!(
                "m={} deg Z_d={}: floating root {} (|z-1/2|~{:.5}): |Z_d| there / min over 4 neighbors at 1e-2 = {:.3e}",
                m,
                deg(&c.zd),
                fmt_c(*z),
                z.sub(C::new(0.5, 0.0)).abs(),
                at / nb
            );
            shown += 1;
            if shown >= 4 {
                break;
            }
        }
    }
}

/// The illustration of the PI's refinement: smallest m with q^m <= 1/45 for the two disks
/// D(1/2, 3/4) and D(1/2, 33/64), q = R/(R^2 + 1/4), checked in exact rational arithmetic.
fn illustration() {
    for (rn, rd) in [(3i64, 4i64), (33, 64)] {
        let r = qr(rn, rd);
        let q = rho_disk(&qr(1, 2), &r);
        // q^m <= 1/45  <=>  45 numer(q)^m <= denom(q)^m, in integers
        let (qn, qd) = (q.numer().clone(), q.denom().clone());
        let mut m = 1usize;
        let (mut pn, mut pd) = (qn.clone(), qd.clone());
        while &pn * bi(45) > pd {
            m += 1;
            pn *= &qn;
            pd *= &qd;
        }
        println!("D(1/2,{}): q = R/(R^2+1/4) = {}; first m with q^m <= 1/45: {} (exact)", qs(&r), qs(&q), m);
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mode = args.get(1).cloned().unwrap_or_else(|| "check".to_string());
    match mode.as_str() {
        "check" => check(),
        "roots" => roots(),
        "scan" => scan(),
        "certify" => certify(args.get(2).map(|s| s.as_str()).unwrap_or("all")),
        "family" => family(args.get(2).map(|s| s.as_str()).unwrap_or("all")),
        "illustration" => illustration(),
        "probe" => probe(),
        "crosscheck" => crosscheck(),
        _ => panic!("unknown mode {}", mode),
    }
}
