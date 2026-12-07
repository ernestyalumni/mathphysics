//! YM-R74mr checker: an independent review of YM-R74m (scalar normalization of the square marks)
//! and YM-R73b (electric center sectors of the periodic 2x2 Z2 torus).
//!
//! From Rust/exact-transfer:
//!     cargo run --release --offline --example ym_r74mr_centering_review -- <mode> [file]
//! Modes:
//!     selftest   positive controls for the disk counts, the modular gcd and the Rouche test
//!     haar       slice Haar means on closed tori, and the S3 one-cell torus
//!     torus F    2x2 Z2 torus, three scalars; F is the dump written by dump_r74m_torus.py
//!     sectors    2x2 Z2 torus with c = 1: center-sector traces by projectors (YM-R73b claims)
//!     torus-scan 2x2 Z2 torus: zeros for rational per-face scalars alpha = c^-2 (counts exact,
//!                root locations by a floating Aberth iteration, guidance only)
//!     s3         S3 one-cell model, the three YM-R74m schedules and both scalars
//!     family     S3, equal widths two, Haar-mean scalar 3/2 (the YM-R74 periods m = 2..16)
//!
//! Conventions, from notes/YM-R71-temporal-slabs.md: every electric mark p_w(x^{-1}y) - 1 and every
//! square mark c^{-w} prod_s W_p(s) - 1 of a slab carries the factor z; the left slice of a slab
//! is included and the right cut excluded; on gauge orbits the slab matrix is
//!     A_ij(z) = |X|^{-1} sum_{y in O_j} E[prod (1 + z f) | x_i, y],
//! where |X| is the number of link configurations and the bridges are conditional on both ends;
//!     Z_s = Tr prod_b A_b,   Z_d = Tr (prod_b A_b)^2.
//! The code was written from these definitions without the YM-R73, YM-R73b or YM-R74m programs.
//! Arithmetic is exact (integers, rationals, Z[sqrt 97]). Numbers marked "~" are floating guidance.
use std::env;
use std::fs;
use std::time::Instant;

use exact_transfer::exact::{gcd, lcm, ratio_to_f64, Q};
use num_bigint::BigInt;
use num_traits::{One, Signed, ToPrimitive, Zero};

const D: i64 = 97;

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

fn qf(x: &Q) -> f64 {
    ratio_to_f64(x.numer(), x.denom())
}

fn sgn(x: &BigInt) -> i32 {
    if x.is_positive() {
        1
    } else if x.is_negative() {
        -1
    } else {
        0
    }
}

// ---------------------------------------------------------------- the ring Z[sqrt 97]

/// a + b sqrt(97) with integer a, b.
#[derive(Clone, Debug, PartialEq, Eq)]
struct R2 {
    a: BigInt,
    b: BigInt,
}

impl R2 {
    fn new(a: BigInt, b: BigInt) -> R2 {
        R2 { a, b }
    }
    fn int(a: BigInt) -> R2 {
        R2 { a, b: BigInt::zero() }
    }
    fn zero() -> R2 {
        R2::int(BigInt::zero())
    }
    fn is_zero(&self) -> bool {
        self.a.is_zero() && self.b.is_zero()
    }
    fn add(&self, o: &R2) -> R2 {
        R2::new(&self.a + &o.a, &self.b + &o.b)
    }
    fn sub(&self, o: &R2) -> R2 {
        R2::new(&self.a - &o.a, &self.b - &o.b)
    }
    fn mul(&self, o: &R2) -> R2 {
        if self.b.is_zero() && o.b.is_zero() {
            return R2::int(&self.a * &o.a);
        }
        R2::new(
            &self.a * &o.a + &self.b * &o.b * D,
            &self.a * &o.b + &self.b * &o.a,
        )
    }
    fn add_mul(&mut self, x: &R2, y: &R2) {
        if x.b.is_zero() && y.b.is_zero() {
            self.a += &x.a * &y.a;
        } else {
            self.a += &x.a * &y.a + &x.b * &y.b * D;
            self.b += &x.a * &y.b + &x.b * &y.a;
        }
    }
    fn scale(&self, k: &BigInt) -> R2 {
        R2::new(&self.a * k, &self.b * k)
    }
    fn conj(&self) -> R2 {
        R2::new(self.a.clone(), -&self.b)
    }
    fn norm(&self) -> BigInt {
        &self.a * &self.a - &self.b * &self.b * D
    }
    /// Exact sign of a + b sqrt(97); sqrt(97) is irrational, so a^2 = 97 b^2 forces a = b = 0.
    fn sign(&self) -> i32 {
        let (sa, sb) = (sgn(&self.a), sgn(&self.b));
        if sb == 0 {
            return sa;
        }
        if sa == 0 || sa == sb {
            return sb;
        }
        let lhs = &self.a * &self.a;
        let rhs = &self.b * &self.b * D;
        assert!(lhs != rhs);
        if lhs > rhs {
            sa
        } else {
            sb
        }
    }
    /// Quotient known to lie in Z[sqrt 97]; panics if the division is not exact.
    fn div_exact(&self, y: &R2) -> R2 {
        if y.b.is_zero() {
            assert!((&self.a % &y.a).is_zero() && (&self.b % &y.a).is_zero(), "inexact");
            return R2::new(&self.a / &y.a, &self.b / &y.a);
        }
        let n = y.norm();
        let t = self.mul(&y.conj());
        assert!((&t.a % &n).is_zero() && (&t.b % &n).is_zero(), "inexact");
        R2::new(&t.a / &n, &t.b / &n)
    }
    fn to_f64(&self) -> f64 {
        self.a.to_f64().unwrap() + self.b.to_f64().unwrap() * (D as f64).sqrt()
    }
}

// ---------------------------------------------------------------- polynomials over Z[sqrt 97]

type P2 = Vec<R2>;
type M2 = Vec<Vec<P2>>;

fn ptrim(mut p: P2) -> P2 {
    while p.len() > 1 && p.last().unwrap().is_zero() {
        p.pop();
    }
    if p.is_empty() {
        p.push(R2::zero());
    }
    p
}

fn padd(a: &P2, b: &P2) -> P2 {
    let n = a.len().max(b.len());
    (0..n)
        .map(|i| match (a.get(i), b.get(i)) {
            (Some(x), Some(y)) => x.add(y),
            (Some(x), None) => x.clone(),
            (None, Some(y)) => y.clone(),
            _ => unreachable!(),
        })
        .collect()
}

fn pmul(a: &P2, b: &P2) -> P2 {
    if a.is_empty() || b.is_empty() {
        return vec![];
    }
    let mut out = vec![R2::zero(); a.len() + b.len() - 1];
    for (i, x) in a.iter().enumerate() {
        if x.is_zero() {
            continue;
        }
        for (j, y) in b.iter().enumerate() {
            if !y.is_zero() {
                out[i + j].add_mul(x, y);
            }
        }
    }
    out
}

fn pconj(p: &P2) -> P2 {
    p.iter().map(|c| c.conj()).collect()
}

fn pvalue_one(p: &P2) -> R2 {
    p.iter().fold(R2::zero(), |acc, c| acc.add(c))
}

fn content(p: &P2) -> BigInt {
    let mut g = BigInt::zero();
    for c in p {
        g = gcd(&g, &c.a);
        g = gcd(&g, &c.b);
    }
    g.abs()
}

fn mmul(a: &M2, b: &M2) -> M2 {
    let n = a.len();
    let m = b[0].len();
    (0..n)
        .map(|i| {
            (0..m)
                .map(|j| {
                    let mut acc: P2 = vec![];
                    for (k, row) in b.iter().enumerate() {
                        let prod = pmul(&a[i][k], &row[j]);
                        if acc.len() < prod.len() {
                            acc.resize(prod.len(), R2::zero());
                        }
                        for (t, c) in prod.into_iter().enumerate() {
                            if !c.is_zero() {
                                acc[t] = acc[t].add(&c);
                            }
                        }
                    }
                    ptrim(acc)
                })
                .collect()
        })
        .collect()
}

fn trace(a: &M2) -> P2 {
    let mut acc: P2 = vec![];
    for (i, row) in a.iter().enumerate() {
        acc = padd(&acc, &row[i]);
    }
    ptrim(acc)
}

fn trace_prod(a: &M2, b: &M2) -> P2 {
    let mut acc: P2 = vec![];
    for (i, row) in a.iter().enumerate() {
        for (j, x) in row.iter().enumerate() {
            acc = padd(&acc, &pmul(x, &b[j][i]));
        }
    }
    ptrim(acc)
}

/// Coefficients of cd^n p(z + cn/cd) (Horner on cd^n p((cd z + cn)/cd)).
fn shift(p: &P2, cn: &BigInt, cd: &BigInt) -> P2 {
    let n = p.len() - 1;
    let lin: P2 = vec![R2::int(cn.clone()), R2::int(cd.clone())];
    let mut cdp = vec![BigInt::one(); n + 1];
    for k in 1..=n {
        cdp[k] = &cdp[k - 1] * cd;
    }
    let mut acc: P2 = vec![p[n].clone()];
    for k in (0..n).rev() {
        acc = pmul(&acc, &lin);
        acc[0] = acc[0].add(&p[k].scale(&cdp[n - k]));
    }
    acc
}

/// Coefficients in s of sum_k p_k rn^k rd^(n-k) (1-s)^k (1+s)^(n-k), i.e. of
/// rd^n (1+s)^n p(r (1-s)/(1+s)) with r = rn/rd. Its zeros with Re s > 0 are the zeros of p in |z| < r.
fn cayley(p: &P2, rn: &BigInt, rd: &BigInt) -> P2 {
    let n = p.len() - 1;
    let minus: P2 = vec![R2::int(rn.clone()), R2::int(-rn)];
    let plus: P2 = vec![R2::int(rd.clone()), R2::int(rd.clone())];
    let mut plus_pows: Vec<P2> = vec![vec![R2::int(BigInt::one())]];
    for _ in 0..n {
        let next = pmul(plus_pows.last().unwrap(), &plus);
        plus_pows.push(next);
    }
    let mut acc: P2 = vec![p[n].clone()];
    for k in (0..n).rev() {
        acc = pmul(&acc, &minus);
        let term: P2 = plus_pows[n - k].iter().map(|c| c.mul(&p[k])).collect();
        acc = padd(&acc, &term);
    }
    acc
}

/// Routh-Hurwitz count of zeros with Re s > 0 for a real polynomial q over Z[sqrt 97] of exact
/// degree d with q(0) != 0, by fraction-free rows (each row is divided exactly by the pivot three
/// rows above). None if a pivot vanishes (in particular if q has a zero on the imaginary axis).
fn routh_rhp(q: &P2) -> Option<usize> {
    let d = q.len() - 1;
    if q[d].is_zero() || q[0].is_zero() {
        return None;
    }
    if d == 0 {
        return Some(0);
    }
    let row = |start: usize| -> Vec<R2> {
        let mut out = vec![];
        let mut m = start as isize;
        while m >= 0 {
            out.push(q[m as usize].clone());
            m -= 2;
        }
        out
    };
    let get = |r: &Vec<R2>, i: usize| r.get(i).cloned().unwrap_or_else(R2::zero);
    let mut older = row(d);
    let mut newer = row(d - 1);
    let mut firsts: Vec<R2> = vec![older[0].clone(), newer[0].clone()];
    if newer[0].is_zero() {
        return None;
    }
    for k in 1..d {
        // older = F_{k-1}, newer = F_k; compute F_{k+1}.
        let len_next = (d - k - 1) / 2 + 1;
        let fk0 = newer[0].clone();
        let fkm0 = older[0].clone();
        let mut next = Vec::with_capacity(len_next);
        for i in 0..len_next {
            let v = fk0.mul(&get(&older, i + 1)).sub(&fkm0.mul(&get(&newer, i + 1)));
            next.push(if k >= 3 { v.div_exact(&firsts[k - 2]) } else { v });
        }
        if next[0].is_zero() {
            return None;
        }
        firsts.push(next[0].clone());
        older = newer;
        newer = next;
    }
    assert_eq!(firsts.len(), d + 1);
    let mut signs = vec![firsts[0].sign(), firsts[1].sign()];
    for k in 2..=d {
        signs.push(firsts[k].sign() * firsts[k - 1].sign());
    }
    Some(signs.windows(2).filter(|w| w[0] != w[1]).count())
}

/// Number of zeros of p (real coefficients in Q(sqrt 97)) in the open disk |z| < r; None if the
/// count degenerates. A completed count also excludes zeros on |z| = r.
fn count_disk(p: &P2, r: &Q) -> Option<usize> {
    let p = ptrim(p.clone());
    if p.len() == 1 {
        assert!(!p[0].is_zero());
        return Some(0);
    }
    let q = cayley(&p, r.numer(), r.denom());
    let g = content(&q);
    let q: P2 = q.iter().map(|c| R2::new(&c.a / &g, &c.b / &g)).collect();
    routh_rhp(&q)
}

/// Number of zeros of p in the disk |z - center| < r.
fn count_at(p: &P2, center: &Q, r: &Q) -> Option<usize> {
    if center.is_zero() {
        count_disk(p, r)
    } else {
        count_disk(&shift(&ptrim(p.clone()), center.numer(), center.denom()), r)
    }
}

fn primitive_int(p: &[BigInt]) -> Vec<BigInt> {
    let mut g = BigInt::zero();
    for c in p {
        g = gcd(&g, c);
    }
    let g = g.abs();
    p.iter().map(|c| c / &g).collect()
}

/// Second method, integer polynomials only: the Schur-Cohn recursion T p = p(0) p - a_n p*.
/// N(Tp) = N(p) if |p(0)| > |a_n| and N(Tp) = n - N(p) if |p(0)| < |a_n| (Rouche on |z| = 1).
/// Zeros at the origin are counted separately. None if some step has |p(0)| = |a_n|.
fn schur_cohn(p: &[BigInt], r: &Q) -> Option<usize> {
    let mut p: Vec<BigInt> = p.to_vec();
    while p.len() > 1 && p.last().unwrap().is_zero() {
        p.pop();
    }
    let origin = p.iter().take_while(|c| c.is_zero()).count();
    let p = &p[origin..];
    let n = p.len() - 1;
    let (rn, rd) = (r.numer(), r.denom());
    let mut q: Vec<BigInt> = (0..=n)
        .map(|k| &p[k] * rn.pow(k as u32) * rd.pow((n - k) as u32))
        .collect();
    q = primitive_int(&q);
    let mut steps: Vec<(usize, bool)> = vec![];
    loop {
        let n = q.len() - 1;
        if n == 0 {
            break;
        }
        let a0 = q[0].clone();
        let an = q[n].clone();
        let dd = &a0 * &a0 - &an * &an;
        if dd.is_zero() {
            return None;
        }
        let mut t: Vec<BigInt> = (0..n).map(|k| &a0 * &q[k] - &an * &q[n - k]).collect();
        while t.len() > 1 && t.last().unwrap().is_zero() {
            t.pop();
        }
        steps.push((n, dd.is_positive()));
        q = primitive_int(&t);
    }
    let mut count = 0usize;
    for (n, inside) in steps.iter().rev() {
        count = if *inside { count } else { n - count };
    }
    Some(count + origin)
}

fn rational_part(p: &P2) -> Vec<BigInt> {
    assert!(p.iter().all(|c| c.b.is_zero()));
    p.iter().map(|c| c.a.clone()).collect()
}

/// For p over Q(sqrt 97): count p and its conjugate by Routh, the norm p * conj(p) by Schur-Cohn.
fn cross_count(p: &P2, r: &Q) -> (Option<usize>, Option<usize>, Option<usize>) {
    let norm = ptrim(pmul(p, &pconj(p)));
    (
        count_disk(p, r),
        count_disk(&pconj(p), r),
        schur_cohn(&rational_part(&norm), r),
    )
}

// ---------------------------------------------------------------- modular gcd

fn modp(x: &BigInt, p: u64) -> u64 {
    let r = x % BigInt::from(p);
    let r = if r.is_negative() { r + BigInt::from(p) } else { r };
    r.to_u64().unwrap()
}

fn powmod(mut a: u64, mut e: u64, p: u64) -> u64 {
    let mut r = 1u64;
    a %= p;
    while e > 0 {
        if e & 1 == 1 {
            r = r * a % p;
        }
        a = a * a % p;
        e >>= 1;
    }
    r
}

/// Image of p under Z[sqrt 97] -> F_p, sqrt 97 -> s.
fn reduce(poly: &P2, p: u64, s: u64) -> Vec<u64> {
    poly.iter()
        .map(|c| (modp(&c.a, p) + modp(&c.b, p) * s) % p)
        .collect()
}

fn gcd_degree_mod(mut a: Vec<u64>, mut b: Vec<u64>, p: u64) -> usize {
    let trim = |v: &mut Vec<u64>| {
        while v.last() == Some(&0) {
            v.pop();
        }
    };
    trim(&mut a);
    trim(&mut b);
    while !b.is_empty() {
        let inv = powmod(*b.last().unwrap(), p - 2, p);
        while a.len() >= b.len() {
            let f = a.last().unwrap() * inv % p;
            let off = a.len() - b.len();
            for (j, t) in b.iter().enumerate() {
                a[off + j] = (a[off + j] + p - f * t % p) % p;
            }
            trim(&mut a);
            if a.is_empty() {
                break;
            }
        }
        std::mem::swap(&mut a, &mut b);
    }
    a.len() - 1
}

fn is_prime(n: u64) -> bool {
    n >= 2 && (2..).take_while(|d| d * d <= n).all(|d| n % d != 0)
}

struct GcdReport {
    pairs: usize,
    preserved: usize,
    coprime: usize,
    shared: usize,
    first: Option<(u64, u64)>,
    unlucky: Vec<(u64, u64, usize)>,
    dropped: Vec<(u64, u64)>,
}

/// gcd degree of the images of a, b at every prime 100 < p < limit with 97 a square mod p, both
/// square roots; only specializations that keep both exact degrees count.
fn gcd_scan(a: &P2, b: &P2, limit: u64) -> GcdReport {
    let a = ptrim(a.clone());
    let b = ptrim(b.clone());
    let mut rep = GcdReport {
        pairs: 0,
        preserved: 0,
        coprime: 0,
        shared: 0,
        first: None,
        unlucky: vec![],
        dropped: vec![],
    };
    for p in 101..limit {
        if !is_prime(p) {
            continue;
        }
        for s in 1..p {
            if s * s % p != (D as u64) % p {
                continue;
            }
            rep.pairs += 1;
            let ra = reduce(&a, p, s);
            let rb = reduce(&b, p, s);
            if *ra.last().unwrap() == 0 || *rb.last().unwrap() == 0 {
                rep.dropped.push((p, s));
                continue;
            }
            rep.preserved += 1;
            let g = gcd_degree_mod(ra, rb, p);
            if g == 0 {
                rep.coprime += 1;
                if rep.first.is_none() {
                    rep.first = Some((p, s));
                }
            } else {
                rep.shared += 1;
                rep.unlucky.push((p, s, g));
            }
        }
    }
    rep
}

// ---------------------------------------------------------------- Gaussian evaluation and Rouche

type G = (BigInt, BigInt);

/// Coefficients in t of S^n p((X + iY + rho t)/S) for an integer polynomial p of degree n.
fn disk_coeffs(p: &[BigInt], x: &BigInt, y: &BigInt, rho: &BigInt, s: &BigInt) -> Vec<G> {
    let n = p.len() - 1;
    let mut spow = vec![BigInt::one(); n + 1];
    for k in 1..=n {
        spow[k] = &spow[k - 1] * s;
    }
    let mut acc: Vec<G> = vec![(p[n].clone(), BigInt::zero())];
    for k in (0..n).rev() {
        let mut next: Vec<G> = vec![(BigInt::zero(), BigInt::zero()); acc.len() + 1];
        for (j, (re, im)) in acc.iter().enumerate() {
            next[j].0 += re * x - im * y;
            next[j].1 += re * y + im * x;
            next[j + 1].0 += re * rho;
            next[j + 1].1 += im * rho;
        }
        next[0].0 += &p[k] * &spow[n - k];
        acc = next;
    }
    acc
}

/// Rouche with exact integer square roots: if floor|q_j| > sum_{k != j} (floor|q_k| + 1) then
/// q has exactly j zeros in |t| < 1 and none on |t| = 1. Returns that j, or None.
fn rouche(p: &[BigInt], x: &BigInt, y: &BigInt, rho: &BigInt, s: &BigInt) -> Option<usize> {
    let q = disk_coeffs(p, x, y, rho, s);
    let lo: Vec<BigInt> = q.iter().map(|(re, im)| (re * re + im * im).sqrt()).collect();
    let total_hi: BigInt = lo.iter().map(|m| m + 1).sum();
    (0..q.len()).find(|&j| lo[j] > &total_hi - (&lo[j] + 1))
}

fn gauss_eval(p: &[BigInt], x: &BigInt, y: &BigInt, s: &BigInt) -> G {
    let q = disk_coeffs(p, x, y, &BigInt::zero(), s);
    q[0].clone()
}

fn round_div(a: &BigInt, b: &BigInt) -> BigInt {
    // nearest integer to a/b for b > 0
    let num: BigInt = a * 2 + b;
    let den: BigInt = b * 2;
    let q = &num / &den;
    if num.is_negative() && !(&num % &den).is_zero() {
        q - 1
    } else {
        q
    }
}

/// Newton iteration on the scaled grid (X + iY)/S, exact evaluation, exact rounding.
fn newton(p: &[BigInt], mut x: BigInt, mut y: BigInt, s: &BigInt) -> (BigInt, BigInt) {
    let dp: Vec<BigInt> = p.iter().enumerate().skip(1).map(|(k, c)| c * k).collect();
    for _ in 0..40 {
        let (nr, ni) = gauss_eval(p, &x, &y, s);
        let (mr, mi) = gauss_eval(&dp, &x, &y, s);
        let den = &mr * &mr + &mi * &mi;
        let dx = round_div(&(&nr * &mr + &ni * &mi), &den);
        let dy = round_div(&(&ni * &mr - &nr * &mi), &den);
        if dx.is_zero() && dy.is_zero() {
            break;
        }
        x -= dx;
        y -= dy;
    }
    (x, y)
}

// ---------------------------------------------------------------- bivariate rational polynomials

/// Bivariate polynomial: coefficient [k][n] of alpha^k z^n.
type BQ = Vec<Vec<Q>>;

fn bq_zero(ka: usize, nz: usize) -> BQ {
    vec![vec![Q::zero(); nz]; ka]
}

/// Specialize alpha in Q(sqrt 97): alpha^k = pows[k] = (rational, radical) parts.
fn specialize(b: &BQ, pows: &[(Q, Q)]) -> Vec<(Q, Q)> {
    let nz = b[0].len();
    (0..nz)
        .map(|n| {
            let mut ra = Q::zero();
            let mut rb = Q::zero();
            for (k, row) in b.iter().enumerate() {
                ra += &pows[k].0 * &row[n];
                rb += &pows[k].1 * &row[n];
            }
            (ra, rb)
        })
        .collect()
}

/// Integer form of a matrix of Q(sqrt 97) polynomials with one common positive denominator.
fn integerize(m: &[Vec<Vec<(Q, Q)>>]) -> (M2, BigInt) {
    let mut den = BigInt::one();
    for row in m {
        for p in row {
            for (a, b) in p {
                den = lcm(&den, a.denom());
                den = lcm(&den, b.denom());
            }
        }
    }
    let to_int = |x: &Q| -> BigInt {
        let v = x * Q::from_integer(den.clone());
        assert!(v.denom().is_one());
        v.numer().clone()
    };
    let out = m
        .iter()
        .map(|row| {
            row.iter()
                .map(|p| ptrim(p.iter().map(|(a, b)| R2::new(to_int(a), to_int(b))).collect()))
                .collect()
        })
        .collect();
    (out, den)
}

// ---------------------------------------------------------------- Z2 lattice tori

struct Torus {
    edges: usize,
    faces: Vec<Vec<usize>>,
    gauges: Vec<usize>,
    hor: Box<dyn Fn(usize, usize) -> usize>,
    ver: Box<dyn Fn(usize, usize) -> usize>,
}

/// Periodic l1 x l2 square lattice. h(i,j) joins (i,j),(i+1,j); v(i,j) joins (i,j),(i,j+1).
/// Face (i,j) has boundary h(i,j), v(i+1,j), h(i,j+1), v(i,j) and index l2*i + j.
fn z2_torus(l1: usize, l2: usize) -> Torus {
    let h = move |i: usize, j: usize| 2 * ((i % l1) + l1 * (j % l2));
    let v = move |i: usize, j: usize| 2 * ((i % l1) + l1 * (j % l2)) + 1;
    let mut faces = vec![];
    for i in 0..l1 {
        for j in 0..l2 {
            faces.push(vec![h(i, j), v(i + 1, j), h(i, j + 1), v(i, j)]);
        }
    }
    let mut gauges = vec![];
    for i in 0..l1 {
        for j in 0..l2 {
            let m = (1usize << h(i, j))
                ^ (1usize << h(i + l1 - 1, j))
                ^ (1usize << v(i, j))
                ^ (1usize << v(i, j + l2 - 1));
            gauges.push(m);
        }
    }
    Torus { edges: 2 * l1 * l2, faces, gauges, hor: Box::new(h), ver: Box::new(v) }
}

/// Product of the link signs around an edge list (bit set = link value -1).
fn flux(x: usize, face: &[usize]) -> i64 {
    let flips = face.iter().filter(|&&e| (x >> e) & 1 == 1).count();
    if flips % 2 == 0 {
        1
    } else {
        -1
    }
}

/// Gauge orbits: canonical representative = smallest element of the orbit.
fn z2_orbits(t: &Torus) -> (Vec<usize>, Vec<usize>) {
    let n = 1usize << t.edges;
    let ng = t.gauges.len();
    let mut canon = vec![usize::MAX; n];
    for x in 0..n {
        let mut best = x;
        for sub in 0..(1usize << ng) {
            let mut y = x;
            for (k, g) in t.gauges.iter().enumerate() {
                if (sub >> k) & 1 == 1 {
                    y ^= g;
                }
            }
            best = best.min(y);
        }
        canon[x] = best;
    }
    let mut reps: Vec<usize> = canon.clone();
    reps.sort();
    reps.dedup();
    let class_of = canon.iter().map(|c| reps.binary_search(c).unwrap()).collect();
    (reps, class_of)
}

/// The width-two marked slab of the 2x2 torus at u = 1/2, v = 2/3, as a bivariate polynomial in
/// alpha = c^{-2} and z, by summing all 256 midpoint slices for every pair of ends.
fn torus_slab(t: &Torus, reps: &[usize], class_of: &[usize]) -> Vec<Vec<BQ>> {
    assert_eq!(t.edges, 8);
    let nf = t.faces.len();
    assert_eq!(nf, 4);
    let norb = reps.len();
    // Face factor 9(1 - z) + alpha z (3W(x))(3W(h)), with 3W = 5 or 1, as [alpha^k][z^n] integers.
    let vals = [25i64, 5, 1];
    let mut tuple_poly: Vec<[[i64; 5]; 5]> = vec![];
    for t_idx in 0..81 {
        let mut poly = [[0i64; 5]; 5];
        poly[0][0] = 1;
        let mut code = t_idx;
        for _ in 0..4 {
            let val = vals[code % 3];
            code /= 3;
            let mut next = [[0i64; 5]; 5];
            for k in 0..5 {
                for n in 0..5 {
                    let c = poly[k][n];
                    if c == 0 {
                        continue;
                    }
                    next[k][n] += 9 * c;
                    if n + 1 < 5 {
                        next[k][n + 1] -= 9 * c;
                    }
                    if k + 1 < 5 && n + 1 < 5 {
                        next[k + 1][n + 1] += val * c;
                    }
                }
            }
            poly = next;
        }
        tuple_poly.push(poly);
    }
    let fluxes: Vec<Vec<i64>> = (0..256)
        .map(|x| t.faces.iter().map(|f| flux(x, f)).collect())
        .collect();
    // acc[i][j][ndis][k][n], integer sums of bridge weight times face product
    let mut acc = vec![vec![vec![[[0i128; 5]; 5]; 9]; norb]; norb];
    for (i, &x) in reps.iter().enumerate() {
        for y in 0..256usize {
            let ndis = (x ^ y).count_ones() as usize;
            let mut hist = [0i128; 81];
            for h in 0..256usize {
                // bridge weight prod_e (2 + x_e h_e)(2 + h_e y_e), from (1 + u x h)(1 + u h y)
                let mut w: i128 = 1;
                for e in 0..8 {
                    let a = ((x ^ h) >> e) & 1 == 0;
                    let b = ((h ^ y) >> e) & 1 == 0;
                    w *= match (a, b) {
                        (true, true) => 9,
                        (true, false) | (false, true) => 3,
                        (false, false) => 1,
                    };
                }
                let mut code = 0usize;
                for p in (0..4).rev() {
                    let minus = (fluxes[x][p] < 0) as usize + (fluxes[h][p] < 0) as usize;
                    code = code * 3 + minus;
                }
                hist[code] += w;
            }
            let j = class_of[y];
            for (code, &hw) in hist.iter().enumerate() {
                if hw == 0 {
                    continue;
                }
                let poly = &tuple_poly[code];
                for k in 0..5 {
                    for n in 0..5 {
                        acc[i][j][ndis][k][n] += hw * poly[k][n] as i128;
                    }
                }
            }
        }
    }
    // Electric factor (1 + z/4)^(8 - ndis) (1 - z/4)^ndis; bridge normalization
    // prod_e n_e = 10^(8-ndis) 6^ndis; face normalization 9^4; Haar prior 1/256.
    let mut elec: Vec<Vec<Q>> = vec![];
    for ndis in 0..9 {
        let mut p = vec![Q::one()];
        for f in 0..8 {
            let s = if f < ndis { qr(-1, 4) } else { qr(1, 4) };
            let mut next = vec![Q::zero(); p.len() + 1];
            for (k, c) in p.iter().enumerate() {
                next[k] += c;
                next[k + 1] += c * &s;
            }
            p = next;
        }
        elec.push(p);
    }
    let mut out = vec![vec![bq_zero(5, 13); norb]; norb];
    for i in 0..norb {
        for j in 0..norb {
            for ndis in 0..9 {
                let norm = Q::new(
                    BigInt::one(),
                    bi(256) * bi(10).pow((8 - ndis) as u32) * bi(6).pow(ndis as u32) * bi(6561),
                );
                for k in 0..5 {
                    for n in 0..5 {
                        let c = acc[i][j][ndis][k][n];
                        if c == 0 {
                            continue;
                        }
                        let cq = Q::from_integer(BigInt::from(c)) * &norm;
                        for (m, e) in elec[ndis].iter().enumerate() {
                            out[i][j][k][n + m] += &cq * e;
                        }
                    }
                }
            }
        }
    }
    out
}

/// One fine step of the native 2x2 transfer: start-slice face weights times link moves.
fn torus_fine(t: &Torus, reps: &[usize], class_of: &[usize]) -> Vec<Vec<Q>> {
    let n = reps.len();
    let mut b = vec![vec![Q::zero(); n]; n];
    for (i, &x) in reps.iter().enumerate() {
        let wx: Q = t
            .faces
            .iter()
            .map(|f| Q::one() + qr(2, 3) * Q::from_integer(bi(flux(x, f))))
            .fold(Q::one(), |a, c| a * c);
        for y in 0..256usize {
            let dis = (x ^ y).count_ones() as i32;
            // (1 + u x y)/2 per link with u = 1/2: 3/4 or 1/4
            let mv = Q::new(bi(3).pow((8 - dis) as u32), bi(4).pow(8));
            b[i][class_of[y]] += &wx * mv;
        }
    }
    b
}

fn qmat_mul(a: &[Vec<Q>], b: &[Vec<Q>]) -> Vec<Vec<Q>> {
    let n = a.len();
    let m = b[0].len();
    (0..n)
        .map(|i| {
            (0..m)
                .map(|j| {
                    let mut s = Q::zero();
                    for (k, row) in b.iter().enumerate() {
                        if !a[i][k].is_zero() && !row[j].is_zero() {
                            s += &a[i][k] * &row[j];
                        }
                    }
                    s
                })
                .collect()
        })
        .collect()
}

fn qtrace_pow(a: &[Vec<Q>], n: usize) -> Q {
    let mut p = a.to_vec();
    for _ in 1..n {
        p = qmat_mul(&p, a);
    }
    (0..a.len()).fold(Q::zero(), |s, i| s + &p[i][i])
}

/// Value of an integer-form polynomial at z = 1, divided by its scale; must be rational.
fn value_one(p: &P2, scale: &BigInt) -> Q {
    let v = pvalue_one(p);
    assert!(v.b.is_zero(), "radical part at z = 1");
    Q::new(v.a, scale.clone())
}

fn fmt_count(c: Option<usize>) -> String {
    match c {
        Some(n) => n.to_string(),
        None => "degenerate".to_string(),
    }
}

// ---------------------------------------------------------------- mode: selftest

fn selftest() {
    let ip = |v: &[i64]| -> P2 { v.iter().map(|&c| R2::int(bi(c))).collect() };
    // roots 1, -2, 3
    let cubic = ip(&[6, -5, -2, 1]);
    let counts: Vec<_> = [1, 3, 5, 7].iter().map(|&k| count_disk(&cubic, &qr(k, 2))).collect();
    assert_eq!(counts, vec![Some(0), Some(1), Some(2), Some(3)]);
    // roots +-i/2
    let quad = ip(&[1, 0, 4]);
    assert_eq!(count_disk(&quad, &qr(4, 10)), Some(0));
    assert_eq!(count_disk(&quad, &qr(6, 10)), Some(2));
    // a zero on the circle must not be counted silently
    assert_eq!(count_disk(&quad, &qr(1, 2)), None);
    // z - (sqrt 97 - 9): root 0.8488578...
    let rad: P2 = vec![R2::new(bi(9), bi(-1)), R2::int(bi(1))];
    assert_eq!(count_disk(&rad, &qr(84, 100)), Some(0));
    assert_eq!(count_disk(&rad, &qr(85, 100)), Some(1));
    // (z^2 + z + 1)(z - 2)(1 + 3z)(z^2 + 4), degree 6: a unit-circle pair, so radius one degenerates
    let prod = pmul(&pmul(&ip(&[1, 1, 1]), &ip(&[-2, 1])), &pmul(&ip(&[1, 3]), &ip(&[4, 0, 1])));
    assert_eq!(count_disk(&prod, &qr(1, 1)), None);
    assert_eq!(count_disk(&prod, &qr(3, 2)), Some(3));
    assert_eq!(count_disk(&prod, &qr(5, 2)), Some(6));
    for k in [1i64, 3, 5, 7] {
        assert_eq!(schur_cohn(&rational_part(&cubic), &qr(k, 2)), count_disk(&cubic, &qr(k, 2)));
    }
    assert_eq!(schur_cohn(&rational_part(&prod), &qr(5, 2)), Some(6));
    assert_eq!(schur_cohn(&rational_part(&prod), &qr(1, 1)), None);
    // shifted disk: zeros of the cubic within 1/2 of 3/2: none; within 2/3 of 3/2: one (z = 1)
    assert_eq!(count_at(&cubic, &qr(3, 2), &qr(1, 2)), None);
    assert_eq!(count_at(&cubic, &qr(3, 2), &qr(2, 3)), Some(1));
    // modular gcd: a common factor z^2 + sqrt97 z - 3 must be found at every prime
    let f: P2 = vec![R2::int(bi(-3)), R2::new(bi(0), bi(1)), R2::int(bi(1))];
    let a = pmul(&cubic, &f);
    let b = pmul(&quad, &f);
    let rep = gcd_scan(&a, &b, 400);
    assert!(rep.preserved > 0 && rep.shared == rep.preserved);
    let rep = gcd_scan(&cubic, &quad, 400);
    assert!(rep.coprime == rep.preserved && rep.preserved > 0);
    // Rouche: zero of z^2 + 1 at i, disk of radius 10^-3 about i(1 + 10^-4)
    let circ = vec![bi(1), bi(0), bi(1)];
    let s = bi(1_000_000);
    assert_eq!(rouche(&circ, &bi(0), &bi(1_000_100), &bi(1000), &s), Some(1));
    assert_eq!(rouche(&circ, &bi(0), &bi(1_100_000), &bi(1000), &s), Some(0));
    let (nx, ny) = newton(&circ, bi(10), bi(990_000), &s);
    assert_eq!((nx, ny), (bi(0), s.clone()));
    println!("selftest: Routh, Schur-Cohn, shifted counts, modular gcd and Rouche controls pass");
}

// ---------------------------------------------------------------- mode: haar

fn haar() {
    let v = qr(2, 3);
    println!("Z2 closed tori, slice weight prod_p (1 + v phi_p), v = 2/3, mean over independent links:");
    for (l1, l2) in [(1, 1), (1, 2), (2, 2), (2, 3), (3, 3)] {
        let t = z2_torus(l1, l2);
        let nf = t.faces.len();
        let mut total = BigInt::zero();
        for x in 0..(1usize << t.edges) {
            // prod_p (3 + 2 phi_p), scaled by 3^F
            let mut w = BigInt::one();
            for f in &t.faces {
                w *= 3 + 2 * flux(x, f);
            }
            total += w;
        }
        let mean = Q::new(total, bi(3).pow(nf as u32) * BigInt::one().pow(1) * (BigInt::one() << t.edges));
        let expect = Q::one() + num_traits::pow(v.clone(), nf);
        assert_eq!(mean, expect);
        println!("  {l1}x{l2}: F = {nf}, mean {} = 1 + v^F", qs(&mean));
    }
    // S3 one-cell torus: the single face holonomy is the commutator of the two winding links.
    let (perms, mul, inv) = s3_group();
    let comm_trivial = |a: usize, b: usize| mul[a][b] == mul[b][a];
    let mut closed = 0i64;
    for a in 0..6 {
        for b in 0..6 {
            closed += 1 + (!comm_trivial(a, b)) as i64;
        }
    }
    let closed = qr(closed, 36);
    // open square: four independent links, face holonomy Haar distributed
    let open = (0..6).fold(Q::zero(), |s, g| s + Q::one() + qr((g != 0) as i64, 1)) / Q::from_integer(bi(6));
    // Frobenius: integral of chi_rho(a b a^-1 b^-1) = 1/d_rho; characters by fixed points and sign
    let fixed = |g: usize| (0..3).filter(|&i| perms[g][i] == i).count() as i64;
    let sign = |g: usize| if fixed(g) == 1 { -1 } else { 1 };
    let chars: [(&str, i64, Box<dyn Fn(usize) -> i64>); 3] = [
        ("trivial", 1, Box::new(|_| 1)),
        ("sign", 1, Box::new(move |g| sign(g))),
        ("standard", 2, Box::new(move |g| fixed(g) - 1)),
    ];
    let mut frob = Q::zero();
    let mut winding = Q::zero();
    for (name, d, chi) in chars.iter() {
        let mut avg_comm = 0i64;
        for a in 0..6 {
            for b in 0..6 {
                let c = mul[mul[a][b]][mul[inv[a]][inv[b]]];
                avg_comm += chi(c);
            }
        }
        assert_eq!(qr(avg_comm, 36), qr(1, *d), "Frobenius formula for {name}");
        let what: Q = (0..6).fold(Q::zero(), |s, g| {
            s + (Q::one() + qr((g != 0) as i64, 1)) * Q::from_integer(bi(chi(g)))
        }) / Q::from_integer(bi(6));
        let term = &what / Q::from_integer(bi(*d));
        if *name != "trivial" {
            winding += &term;
        }
        frob += term;
        println!("  S3 {name}: d = {d}, mean of chi([a,b]) = 1/{d}, hat W = {}", qs(&what));
    }
    assert_eq!(frob, closed);
    assert_eq!(closed, qr(3, 2));
    assert_eq!(open, qr(11, 6));
    println!(
        "S3 one-cell torus, W = 1 + [ab != ba]: closed mean {} = open-face mean {} + winding terms {}",
        qs(&closed),
        qs(&open),
        qs(&winding)
    );
    // Width-two square marks c^{-2} W(x) W(h) - 1 on the Z2 torus: maximum modulus.
    let products = [qr(1, 9), qr(5, 9), qr(25, 9)];
    for (name, c2) in [("c = 1", Q::one()), ("c^2 = 1 + v^2", qr(13, 9))] {
        let m = products.iter().map(|p| (p / &c2 - Q::one()).abs()).max().unwrap();
        println!("  max |c^-2 W W - 1| at {name}: {}", qs(&m));
    }
    let full = products.iter().map(|p| (qf(p) * 9.0 / (D as f64).sqrt() - 1.0).abs()).fold(0.0, f64::max);
    println!("  max |c^-2 W W - 1| at c^4 = 1 + v^4: ~{full:.6}");
}

fn s3_group() -> (Vec<[usize; 3]>, Vec<Vec<usize>>, Vec<usize>) {
    let mut perms = vec![];
    for a in 0..3 {
        for b in 0..3 {
            for c in 0..3 {
                if a != b && b != c && a != c {
                    perms.push([a, b, c]);
                }
            }
        }
    }
    let index = |p: [usize; 3]| perms.iter().position(|q| *q == p).unwrap();
    let mul: Vec<Vec<usize>> = (0..6)
        .map(|a| (0..6).map(|b| index([perms[a][perms[b][0]], perms[a][perms[b][1]], perms[a][perms[b][2]]])).collect())
        .collect();
    let inv: Vec<usize> = (0..6).map(|a| (0..6).find(|&b| mul[a][b] == 0).unwrap()).collect();
    assert_eq!(perms[0], [0, 1, 2]);
    (perms, mul, inv)
}

// ---------------------------------------------------------------- mode: torus

struct Dump {
    scale: BigInt,
    comps: Vec<(usize, usize, usize, Vec<BigInt>)>,
    polys: Vec<(String, String, BigInt, Vec<BigInt>, Vec<BigInt>)>,
}

fn read_dump(path: &str) -> Dump {
    let text = fs::read_to_string(path).expect("dump file");
    let mut lines = text.lines();
    let mut d = Dump { scale: BigInt::zero(), comps: vec![], polys: vec![] };
    let ints = |it: std::str::SplitWhitespace| -> Vec<BigInt> { it.map(|s| s.parse::<BigInt>().unwrap()).collect() };
    while let Some(line) = lines.next() {
        let mut it = line.split_whitespace();
        match it.next() {
            Some("scale") => d.scale = it.next().unwrap().parse().unwrap(),
            Some("C") => {
                let k: usize = it.next().unwrap().parse().unwrap();
                let i: usize = it.next().unwrap().parse().unwrap();
                let j: usize = it.next().unwrap().parse().unwrap();
                d.comps.push((k, i, j, ints(it)));
            }
            Some("P") => {
                let name = it.next().unwrap().to_string();
                let geom = it.next().unwrap().to_string();
                let den: BigInt = it.next().unwrap().parse().unwrap();
                let r = ints(lines.next().unwrap().split_whitespace().skip(1).collect::<Vec<_>>().join(" ").split_whitespace());
                let s = ints(lines.next().unwrap().split_whitespace().skip(1).collect::<Vec<_>>().join(" ").split_whitespace());
                d.polys.push((name, geom, den, r, s));
            }
            _ => panic!("unexpected dump line"),
        }
    }
    d
}

/// The YM-R74m labeling of gauge orbits: parities of faces (0,0), (0,1), (1,0) and of the two
/// winding loops h(0,0)h(1,0), v(0,0)v(0,1), bit set for -1.
fn r74m_signature(t: &Torus, x: usize) -> usize {
    let h = &t.hor;
    let v = &t.ver;
    let mut sig = 0;
    for k in 0..3 {
        if flux(x, &t.faces[k]) < 0 {
            sig |= 1 << k;
        }
    }
    if flux(x, &[h(0, 0), h(1, 0)]) < 0 {
        sig |= 1 << 3;
    }
    if flux(x, &[v(0, 0), v(0, 1)]) < 0 {
        sig |= 1 << 4;
    }
    sig
}

struct Choice {
    name: &'static str,
    pows: Vec<(Q, Q)>,
    slice_mass: Q,
}

fn choices() -> Vec<Choice> {
    let rat = |x: Q| (0..5).map(|k| (num_traits::pow(x.clone(), k), Q::zero())).collect::<Vec<_>>();
    // alpha = c^{-2} = 9/sqrt 97 = 9 sqrt97/97
    let full: Vec<(Q, Q)> = (0..5)
        .map(|k| {
            let even = num_traits::pow(qr(81, 97), k / 2);
            if k % 2 == 0 {
                (even, Q::zero())
            } else {
                (Q::zero(), even * qr(9, 97))
            }
        })
        .collect();
    vec![
        Choice { name: "single", pows: rat(Q::one()), slice_mass: Q::one() },
        Choice { name: "rms", pows: rat(qr(9, 13)), slice_mass: qr(169, 81) },
        Choice { name: "full", pows: full, slice_mass: qr(97, 81) },
    ]
}

struct Expect {
    n1: usize,
    n2: usize,
    h33: usize,
    h34: usize,
    near: (Q, Q),
    half: (Q, Q),
}

fn torus_expectations() -> Vec<(&'static str, [Expect; 2])> {
    let e = |n1, n2, h33, h34, a: (i64, i64), b: (i64, i64), c: (i64, i64), d: (i64, i64)| Expect {
        n1,
        n2,
        h33,
        h34,
        near: (qr(a.0, a.1), qr(b.0, b.1)),
        half: (qr(c.0, c.1), qr(d.0, d.1)),
    };
    // ledger/evidence/YM-R74m/torus.txt
    vec![
        ("single", [
            e(2, 10, 0, 2, (3883, 4096), (1943, 2048), (20631, 32768), (41277, 65536)),
            e(2, 16, 0, 4, (1871, 2048), (3745, 4096), (39807, 65536), (19911, 32768)),
        ]),
        ("rms", [
            e(2, 6, 0, 2, (997, 1024), (3991, 4096), (37947, 65536), (18981, 32768)),
            e(2, 10, 0, 4, (3943, 4096), (1973, 2048), (18801, 32768), (37617, 65536)),
        ]),
        ("full", [
            e(2, 8, 0, 2, (1955, 2048), (3913, 4096), (40227, 65536), (20121, 32768)),
            e(2, 16, 0, 4, (1901, 2048), (3805, 4096), (39177, 65536), (4899, 8192)),
        ]),
    ]
}

fn torus_setup() -> (Torus, Vec<usize>, Vec<usize>, Vec<Vec<BQ>>) {
    let t = z2_torus(2, 2);
    let (reps, class_of) = z2_orbits(&t);
    assert_eq!(reps.len(), 32);
    for c in 0..32 {
        assert_eq!(class_of.iter().filter(|&&k| k == c).count(), 8);
    }
    let clock = Instant::now();
    let a = torus_slab(&t, &reps, &class_of);
    eprintln!("[torus slab by direct midpoint sums: {:.1} s]", clock.elapsed().as_secs_f64());
    // z = 0: the constant kernel; z = 1: only the all-face term, alpha^4 (c-scaling per slab).
    for i in 0..32 {
        for j in 0..32 {
            for k in 0..5 {
                let at_zero = &a[i][j][k][0];
                assert_eq!(*at_zero, if k == 0 { qr(1, 32) } else { Q::zero() });
                let at_one = a[i][j][k].iter().fold(Q::zero(), |s, c| s + c);
                if k < 4 {
                    assert!(at_one.is_zero());
                }
            }
        }
    }
    (t, reps, class_of, a)
}

fn specialized_matrix(a: &[Vec<BQ>], pows: &[(Q, Q)]) -> (M2, BigInt) {
    let m: Vec<Vec<Vec<(Q, Q)>>> = a
        .iter()
        .map(|row| row.iter().map(|b| specialize(b, pows)).collect())
        .collect();
    integerize(&m)
}

fn torus_mode(dump_path: &str) {
    let (t, reps, class_of, a) = torus_setup();
    println!("2x2 Z2 torus, u = 1/2, v = 2/3, width two: 32 gauge orbits of 8 configurations each.");
    println!("Slab by direct sums over all 256 midpoint slices for each of 32 x 256 pairs of ends.");
    println!("Checked: A(z=0) is the constant kernel 1/32; at z=1 every entry is alpha^4 times a constant (alpha = c^-2).");
    let dump = read_dump(dump_path);
    let sig_to_orbit: Vec<usize> = {
        let mut m = vec![usize::MAX; 32];
        for (o, &x) in reps.iter().enumerate() {
            let s = r74m_signature(&t, x);
            assert_eq!(m[s], usize::MAX);
            m[s] = o;
        }
        m
    };
    // all signatures in an orbit agree (gauge invariance of the labels)
    for x in 0..256 {
        assert_eq!(sig_to_orbit[r74m_signature(&t, x)], class_of[x]);
    }
    let mut compared = 0;
    for (k, i, j, coeffs) in &dump.comps {
        let mine = &a[sig_to_orbit[*i]][sig_to_orbit[*j]][*k];
        for (n, c) in coeffs.iter().enumerate() {
            assert_eq!(Q::new(c.clone(), dump.scale.clone()), mine[n], "component k={k} i={i} j={j} n={n}");
            compared += 1;
        }
    }
    assert_eq!(compared, 5 * 32 * 32 * 13);
    println!("YM-R74m weights(): all {compared} coefficients of the 5 x 32 x 32 component polynomials agree exactly.");

    let fine = torus_fine(&t, &reps, &class_of);
    let fine4 = qtrace_pow(&fine, 4);
    let fine8 = qtrace_pow(&fine, 8);
    println!("Independent fine transfer: Tr B^4 = {}, Tr B^8 = {}", qs(&fine4), qs(&fine8));
    let mut purity_all = vec![];
    for (ch, (ename, exps)) in choices().iter().zip(torus_expectations()) {
        assert_eq!(ch.name, ename);
        let clock = Instant::now();
        let (m, den) = specialized_matrix(&a, &ch.pows);
        let m2 = mmul(&m, &m);
        let zs = trace(&m2);
        let zd = trace_prod(&m2, &m2);
        eprintln!("[{}: traces {:.1} s]", ch.name, clock.elapsed().as_secs_f64());
        let (ds, dd) = (den.pow(2), den.pow(4));
        assert_eq!(zs[0], R2::int(ds.clone()));
        assert_eq!(zd[0], R2::int(dd.clone()));
        assert_eq!((zs.len() - 1, zd.len() - 1), (24, 48));
        // comparison with the YM-R74m polynomials
        for (geom, poly, scale) in [("short", &zs, &ds), ("double", &zd, &dd)] {
            let entry = dump.polys.iter().find(|p| p.0 == ch.name && p.1 == geom).unwrap();
            let (_, _, tden, tr, ts) = entry;
            assert_eq!(tr.len(), poly.len());
            for n in 0..poly.len() {
                assert_eq!(&tr[n] * scale, &poly[n].a * tden);
                assert_eq!(&ts[n] * scale, &poly[n].b * tden);
            }
            assert!(gcd(tden, &bi(101)).is_one());
        }
        println!("[{}] Z_s (deg 24), Z_d (deg 48) equal the YM-R74m polynomials coefficient by coefficient; 101 does not divide its denominators.", ch.name);
        let s1 = value_one(&zs, &ds);
        let d1 = value_one(&zd, &dd);
        let native = (&s1 * num_traits::pow(ch.slice_mass.clone(), 4), &d1 * num_traits::pow(ch.slice_mass.clone(), 8));
        assert_eq!(native.0, fine4);
        assert_eq!(native.1, fine8);
        let purity = &d1 / (&s1 * &s1);
        println!("[{}] Z_s(1) = {}, Z_d(1) = {}; times slice mass^t: the fine-transfer traces; purity {}", ch.name, qs(&s1), qs(&d1), qs(&purity));
        purity_all.push(purity);
        // leading coefficients and their images at (101, sqrt97 -> 20)
        for (geom, poly) in [("short", &zs), ("double", &zd)] {
            let lc = poly.last().unwrap();
            let im20 = (modp(&lc.a, 101) + 20 * modp(&lc.b, 101)) % 101;
            let im81 = (modp(&lc.a, 101) + 81 * modp(&lc.b, 101)) % 101;
            println!(
                "[{}] {geom} leading coefficient: rational part {} radical part {} (signs), ~{:.6e} after scaling; image mod (101, 20) = {im20}, (101, 81) = {im81}",
                ch.name,
                sgn(&lc.a),
                sgn(&lc.b),
                lc.to_f64() / ratio_to_f64(&if geom == "short" { ds.clone() } else { dd.clone() }, &BigInt::one()),
            );
        }
        // coprimality
        let rep = gcd_scan(&zs, &zd, 3000);
        println!(
            "[{}] gcd over F_p, 100 < p < 3000, both sqrt 97: {} specializations, {} keep both degrees, {} coprime, {} with a shared factor; first coprime {:?}; shared (p, s, gcd degree) {:?}; degree dropped (p, s) {:?}",
            ch.name, rep.pairs, rep.preserved, rep.coprime, rep.shared, rep.first, rep.unlucky, rep.dropped
        );
        // A common factor over Q(sqrt 97) would survive every degree-preserving specialization;
        // a single coprime one excludes it (the resultant maps to a nonzero element of F_p).
        assert!(rep.coprime > 0);
        for (p, s, _) in &rep.unlucky {
            let other = p - s;
            let ra = reduce(&zs, *p, other);
            let rb = reduce(&zd, *p, other);
            println!(
                "[{}] at p = {p} the other square root s = {other} gives gcd degree {}",
                ch.name,
                gcd_degree_mod(ra, rb, *p)
            );
        }
        let f: P2 = vec![R2::int(bi(-3)), R2::new(bi(0), bi(1)), R2::int(bi(1))];
        let ctl = gcd_scan(&pmul(&zs, &f), &pmul(&zd, &f), 400);
        assert!(ctl.preserved > 0 && ctl.shared == ctl.preserved);
        println!("[{}] control: after multiplying both by z^2 + sqrt97 z - 3 every degree-preserving specialization finds the shared factor ({} of {}).", ch.name, ctl.shared, ctl.preserved);
        // counts and the YM-R74m brackets
        for (geom, poly, ex) in [("short", &zs, &exps[0]), ("double", &zd, &exps[1])] {
            let half = qr(1, 2);
            let n1 = count_disk(poly, &Q::one());
            let n2 = count_disk(poly, &qr(2, 1));
            let h33 = count_at(poly, &half, &qr(33, 64));
            let h34 = count_at(poly, &half, &qr(3, 4));
            assert_eq!((n1, n2, h33, h34), (Some(ex.n1), Some(ex.n2), Some(ex.h33), Some(ex.h34)));
            let lo = count_disk(poly, &ex.near.0);
            let hi = count_disk(poly, &ex.near.1);
            assert_eq!(lo, Some(0));
            assert!(hi.unwrap() > 0);
            let clo = count_at(poly, &half, &ex.half.0);
            let chi = count_at(poly, &half, &ex.half.1);
            assert_eq!(clo, Some(0));
            assert!(chi.unwrap() > 0);
            let x1 = cross_count(poly, &Q::one());
            let x2 = cross_count(poly, &qr(2, 1));
            assert_eq!(x1.0.unwrap() + x1.1.unwrap(), x1.2.unwrap());
            assert_eq!(x2.0.unwrap() + x2.1.unwrap(), x2.2.unwrap());
            println!(
                "[{}] {geom}: N(1) {} N(2) {} N(1/2;33/64) {} N(1/2;3/4) {}; nearest zero in [{}, {}) ({} zeros below the upper end); distance from 1/2 in [{}, {}); conjugate counts N(1) {} N(2) {}, norm by Schur-Cohn {} {}",
                ch.name, ex.n1, ex.n2, ex.h33, ex.h34, qs(&ex.near.0), qs(&ex.near.1), hi.unwrap(),
                qs(&ex.half.0), qs(&ex.half.1), x1.1.unwrap(), x2.1.unwrap(), x1.2.unwrap(), x2.2.unwrap()
            );
        }
    }
    assert!(purity_all.windows(2).all(|w| w[0] == w[1]));
    assert_eq!(
        purity_all[0],
        Q::new(
            "856937444144951774219397797772802817".parse().unwrap(),
            "1133919866684730292245738069688075009".parse().unwrap()
        )
    );
    assert_eq!(fine4, Q::new("1064856735286362497".parse().unwrap(), "184884258895036416".parse().unwrap()));
    println!("Common purity equals YM-R74m: {}; native masses equal its printed values.", qs(&purity_all[0]));
}

// ---------------------------------------------------------------- mode: sectors

fn sectors() {
    let (t, reps, class_of, a) = torus_setup();
    let pows = choices().remove(0).pows;
    let (m, den) = specialized_matrix(&a, &pows);
    // center shifts: flip the links crossing a vertical dual cut (h(0,0), h(0,1)) or a horizontal
    // one (v(0,0), v(1,0)); each face contains an even number of them.
    let (h, v) = (&t.hor, &t.ver);
    let g1 = (1usize << h(0, 0)) | (1usize << h(0, 1));
    let g2 = (1usize << v(0, 0)) | (1usize << v(1, 0));
    for f in &t.faces {
        assert_eq!(f.iter().filter(|&&e| (g1 >> e) & 1 == 1).count() % 2, 0);
        assert_eq!(f.iter().filter(|&&e| (g2 >> e) & 1 == 1).count() % 2, 0);
    }
    let shifts = [0usize, g1, g2, g1 ^ g2];
    let act: Vec<Vec<usize>> = shifts
        .iter()
        .map(|&g| reps.iter().map(|&x| class_of[x ^ g]).collect())
        .collect();
    for (gi, row) in act.iter().enumerate().skip(1) {
        assert!(row.iter().enumerate().all(|(o, &go)| o != go), "free action {gi}");
        for o in 0..32 {
            for p in 0..32 {
                assert_eq!(a[row[o]][row[p]], a[o][p]);
            }
        }
    }
    println!("2x2 torus, c = 1: the three center shifts act freely on the 32 orbits and commute with the bivariate slab matrix entrywise.");
    let m2 = mmul(&m, &m);
    // Tr(U_g M) = sum_i M[g i][i]
    let tw: Vec<P2> = act.iter().map(|g| {
        let mut acc: P2 = vec![];
        for i in 0..32 {
            acc = padd(&acc, &m2[g[i]][i]);
        }
        ptrim(acc)
    }).collect();
    let tf: Vec<P2> = act.iter().map(|g| {
        let mut acc: P2 = vec![];
        for i in 0..32 {
            for j in 0..32 {
                acc = padd(&acc, &pmul(&m2[g[i]][j], &m2[j][i]));
            }
        }
        ptrim(acc)
    }).collect();
    let chi = |eta: usize, g: usize| -> i64 { if (eta & g).count_ones() % 2 == 0 { 1 } else { -1 } };
    let names = ["(0,0)", "(1,0)", "(0,1)", "(1,1)"];
    let mut ss: Vec<Vec<BigInt>> = vec![];
    let mut dsec: Vec<Vec<BigInt>> = vec![];
    for eta in 0..4 {
        let mut s: P2 = vec![];
        let mut d: P2 = vec![];
        for g in 0..4 {
            let c = R2::int(bi(chi(eta, g)));
            s = padd(&s, &tw[g].iter().map(|x| x.mul(&c)).collect());
            d = padd(&d, &tf[g].iter().map(|x| x.mul(&c)).collect());
        }
        ss.push(rational_part(&ptrim(s)));
        dsec.push(rational_part(&ptrim(d)));
    }
    // integer forms carry the factor 4 den^2, 4 den^4
    let (sc_s, sc_d) = (den.pow(2) * 4, den.pow(4) * 4);
    let full_s = rational_part(&tw[0]);
    let full_d = rational_part(&tf[0]);
    for n in 0..full_s.len() {
        let total: BigInt = ss.iter().map(|p| p.get(n).cloned().unwrap_or_default()).sum();
        assert_eq!(total, &full_s[n] * 4);
    }
    for n in 0..full_d.len() {
        let total: BigInt = dsec.iter().map(|p| p.get(n).cloned().unwrap_or_default()).sum();
        assert_eq!(total, &full_d[n] * 4);
    }
    assert_eq!(ss[0][0], sc_s);
    assert_eq!(dsec[0][0], sc_d);
    for eta in 1..4 {
        assert!(ss[eta][0].is_zero() && dsec[eta][0].is_zero());
    }
    assert_eq!(ss[1], ss[2]);
    assert_eq!(dsec[1], dsec[2]);
    println!("Sector traces by projectors (1/4) sum_g chi(g) Tr(U_g A^k): they add up to the full traces; neutral S(0) = D(0) = 1; the other sectors vanish at z = 0; (1,0) and (0,1) coincide.");
    let as_p2 = |p: &Vec<BigInt>| -> P2 { p.iter().map(|c| R2::int(c.clone())).collect() };
    let mut sector_s: Vec<P2> = ss.iter().map(as_p2).collect();
    let mut sector_d: Vec<P2> = dsec.iter().map(as_p2).collect();
    let fs: P2 = as_p2(&full_s);
    let fd: P2 = as_p2(&full_d);
    for p in sector_s.iter_mut().chain(sector_d.iter_mut()) {
        *p = ptrim(p.clone());
    }
    let (ns, nd) = (&sector_s[0], &sector_d[0]);
    assert_eq!((ns.len() - 1, nd.len() - 1), (24, 48));
    let rep = gcd_scan(ns, nd, 3000);
    assert!(rep.coprime > 0);
    println!(
        "Neutral S, D: degrees 24, 48; gcd over F_p (100 < p < 3000, degrees kept): {} of {} coprime, shared at (p, s, degree) {:?}, degree dropped at {:?}.",
        rep.coprime, rep.preserved, rep.unlucky, rep.dropped
    );
    // YM-R73b disk counts for the neutral traces
    for (center, r, expect) in [
        (Q::zero(), Q::one(), [2usize, 4]),
        (qr(3, 4), qr(1, 2), [0, 0]),
        (qr(3, 4), qr(3, 5), [0, 2]),
        (qr(3, 4), qr(5, 8), [2, 2]),
    ] {
        let got = [count_at(ns, &center, &r), count_at(nd, &center, &r)];
        assert_eq!(got, [Some(expect[0]), Some(expect[1])]);
        // second method on the shifted integer polynomial
        let sc: Vec<Option<usize>> = [ns, nd].iter().map(|p| {
            let q = if center.is_zero() { (*p).clone() } else { shift(p, center.numer(), center.denom()) };
            schur_cohn(&rational_part(&q), &r)
        }).collect();
        assert_eq!(sc, vec![Some(expect[0]), Some(expect[1])]);
        println!("  neutral: center {} radius {}: S {}, D {} (Routh and Schur-Cohn agree)", qs(&center), qs(&r), expect[0], expect[1]);
    }
    let order = |p: &P2| p.iter().take_while(|c| c.is_zero()).count();
    let strip = |p: &P2| -> P2 { p[order(p)..].to_vec() };
    for eta in 0..4 {
        let (ps, pd) = (&sector_s[eta], &sector_d[eta]);
        println!(
            "  sector {}: order at z = 0: S {}, D {}; zeros in |z|<1: S {}, D {}; in D(1/2,33/64): S {}, D {}; after removing z^order, in D(1/2,33/64): S {}, D {}; in D(1/2,3/4): S {}, D {}",
            names[eta],
            order(ps),
            order(pd),
            fmt_count(count_disk(ps, &Q::one())),
            fmt_count(count_disk(pd, &Q::one())),
            fmt_count(count_at(ps, &qr(1, 2), &qr(33, 64))),
            fmt_count(count_at(pd, &qr(1, 2), &qr(33, 64))),
            fmt_count(count_at(&strip(ps), &qr(1, 2), &qr(33, 64))),
            fmt_count(count_at(&strip(pd), &qr(1, 2), &qr(33, 64))),
            fmt_count(count_at(&strip(ps), &qr(1, 2), &qr(3, 4))),
            fmt_count(count_at(&strip(pd), &qr(1, 2), &qr(3, 4))),
        );
    }
    println!(
        "  full: zeros in |z|<1: S {}, D {}; in D(1/2,33/64): S {}, D {}",
        fmt_count(count_disk(&fs, &Q::one())),
        fmt_count(count_disk(&fd, &Q::one())),
        fmt_count(count_at(&fs, &qr(1, 2), &qr(33, 64))),
        fmt_count(count_at(&fd, &qr(1, 2), &qr(33, 64))),
    );
    // physical neutral ratio
    let s1 = Q::new(ss[0].iter().sum(), sc_s.clone());
    let d1 = Q::new(dsec[0].iter().sum(), sc_d.clone());
    let ratio = &s1 * &s1 / &d1;
    assert!(ratio > Q::one() && ratio < Q::one() + qr(13, 1_000_000));
    println!("  neutral S(1)^2/D(1) - 1 = ~{:.6e} (exactly in (0, 13e-6)); log = ~{:.6e}", qf(&(&ratio - Q::one())), qf(&ratio).ln());
    let full_ratio = Q::new(full_s.iter().sum::<BigInt>() * 4, sc_s.clone()).pow(2) / Q::new(full_d.iter().sum::<BigInt>() * 4, sc_d.clone());
    println!("  full Z_s(1)^2/Z_d(1): kappa = ~{:.6e}", qf(&full_ratio).ln());

    // Rouche at the YM-R73b disks, radius 10^-6, for every trace
    let s6 = bi(1_000_000);
    let one = bi(1);
    let all: Vec<(String, Vec<BigInt>)> = (0..4)
        .flat_map(|e| vec![(format!("S{}", names[e]), ss[e].clone()), (format!("D{}", names[e]), dsec[e].clone())])
        .chain(vec![("S full".to_string(), full_s.clone()), ("D full".to_string(), full_d.clone())])
        .collect();
    for (label, x, y) in [("c1 (neutral)", 721107i64, 567139i64), ("c2 (full)", 716467, 567534)] {
        let row: Vec<String> = all
            .iter()
            .map(|(n, p)| format!("{n} {}", fmt_count(rouche(p, &bi(x), &bi(y), &one, &s6))))
            .collect();
        println!("  YM-R73b disk {label} = ({x}+{y}i)/10^6, radius 10^-6: {}", row.join(", "));
    }
    let c1 = rouche(&dsec[0], &bi(721107), &bi(567139), &one, &s6);
    let c2 = rouche(&full_d, &bi(716467), &bi(567534), &one, &s6);
    assert_eq!((c1, c2), (Some(1), Some(1)));
    // refine both zeros on the grid 10^-15 and certify radius 10^-13
    let s15 = bi(10).pow(15);
    let up = bi(10).pow(9);
    let (x1, y1) = newton(&dsec[0], bi(721107) * &up, bi(567139) * &up, &s15);
    let (x2, y2) = newton(&full_d, bi(716467) * &up, bi(567534) * &up, &s15);
    let rho = bi(100);
    println!("  refined neutral double zero ~ ({x1} + {y1} i)/10^15; full double zero ~ ({x2} + {y2} i)/10^15");
    for (label, x, y) in [("neutral zero", &x1, &y1), ("full zero", &x2, &y2)] {
        let row: Vec<String> = all
            .iter()
            .map(|(n, p)| format!("{n} {}", fmt_count(rouche(p, x, y, &rho, &s15))))
            .collect();
        println!("  disk about the refined {label}, radius 10^-13: {}", row.join(", "));
    }
    assert_eq!(rouche(&dsec[0], &x1, &y1, &rho, &s15), Some(1));
    assert_eq!(rouche(&full_d, &x2, &y2, &rho, &s15), Some(1));
    let dist2 = (&x1 - &x2).pow(2) + (&y1 - &y2).pow(2);
    println!("  distance between the refined zeros ~{:.6e} (exact squared distance on the 10^-15 grid compared with (2 * 10^-6)^2: {})",
        ratio_to_f64(&dist2, &bi(10).pow(30)).sqrt(), dist2 > bi(4) * bi(10).pow(18));
    // the inside of the R73b disks
    let inside = |x: &BigInt, y: &BigInt, cx: i64, cy: i64| (x - bi(cx) * &up).pow(2) + (y - bi(cy) * &up).pow(2) < bi(10).pow(18);
    println!("  refined zeros lie in the YM-R73b disks: {} {}", inside(&x1, &y1, 721107, 567139), inside(&x2, &y2, 716467, 567534));
    // values of the four sector doubles at the full zero
    let vals: Vec<String> = (0..4).map(|e| {
        let (re, im) = gauss_eval(&dsec[e], &x2, &y2, &s15);
        let sc = s15.pow((dsec[e].len() - 1) as u32) * &sc_d;
        format!("{} ~{:.4e}{:+.4e}i", names[e], ratio_to_f64(&re, &sc), ratio_to_f64(&im, &sc))
    }).collect();
    println!("  sector doubles at the full zero (they sum to zero there): {}", vals.join(", "));
}

// ---------------------------------------------------------------- S3 one-cell model

struct S3Model {
    reps: Vec<usize>,
    class_of: Vec<usize>,
    noncomm: Vec<bool>,
}

fn s3_model() -> S3Model {
    let (_, mul, inv) = s3_group();
    let conj = |g: usize, a: usize| mul[mul[g][a]][inv[g]];
    let mut canon = vec![0usize; 36];
    for x in 0..36 {
        let (a, b) = (x / 6, x % 6);
        canon[x] = (0..6).map(|g| 6 * conj(g, a) + conj(g, b)).min().unwrap();
    }
    let mut reps = canon.clone();
    reps.sort();
    reps.dedup();
    assert_eq!(reps.len(), 11);
    let class_of = canon.iter().map(|c| reps.binary_search(c).unwrap()).collect();
    let noncomm = (0..36).map(|x| mul[x / 6][x % 6] != mul[x % 6][x / 6]).collect();
    S3Model { reps, class_of, noncomm }
}

/// Width-w slab of the S3 model at commutator weight 1 + [ab != ba], scalar c.
fn s3_slab(md: &S3Model, w: usize, c: &Q) -> (M2, BigInt) {
    let p1 = |a: usize, b: usize| qr((a == b) as i64, 2) + qr(1, 12);
    let pair: Vec<Vec<Q>> = (0..36)
        .map(|x| (0..36).map(|y| p1(x / 6, y / 6) * p1(x % 6, y % 6)).collect())
        .collect();
    let weighted: Vec<Vec<Q>> = (0..36)
        .map(|x| {
            let wx = if md.noncomm[x] { qr(2, 1) } else { Q::one() };
            pair[x].iter().map(|q| q * &wx).collect()
        })
        .collect();
    let mut pw = pair.clone();
    let mut mw = weighted.clone();
    for _ in 1..w {
        pw = qmat_mul(&pw, &pair);
        mw = qmat_mul(&mw, &weighted);
    }
    let half_w = Q::new(BigInt::one(), BigInt::one() << w);
    let dens = |a: usize, b: usize| -> Q {
        // density of the w-step link law with respect to Haar
        if a == b { Q::from_integer(bi(6)) * &half_w + Q::one() - &half_w } else { Q::one() - &half_w }
    };
    let cw = num_traits::pow(c.clone(), w);
    let n = md.reps.len();
    let mut a: Vec<Vec<Vec<(Q, Q)>>> = vec![vec![vec![(Q::zero(), Q::zero()); 4]; n]; n];
    for (i, &x) in md.reps.iter().enumerate() {
        for y in 0..36 {
            let (da, db) = (dens(x / 6, y / 6), dens(x % 6, y % 6));
            assert_eq!(pw[x][y], &da * &db / Q::from_integer(bi(36)));
            let fa = &da - Q::one();
            let fb = &db - Q::one();
            let fm = &mw[x][y] / &pw[x][y] / &cw - Q::one();
            let coeffs = [
                Q::one(),
                &fa + &fb + &fm,
                &fa * &fb + &fa * &fm + &fb * &fm,
                &fa * &fb * &fm,
            ];
            let j = md.class_of[y];
            for (k, cf) in coeffs.iter().enumerate() {
                a[i][j][k].0 += cf / Q::from_integer(bi(36));
            }
        }
    }
    integerize(&a)
}

fn schedule_polys(md: &S3Model, widths: &[usize], c: &Q) -> (P2, BigInt, P2, BigInt) {
    let mut prod: Option<M2> = None;
    let mut den = BigInt::one();
    for &w in widths {
        let (m, d) = s3_slab(md, w, c);
        den *= d;
        prod = Some(match prod {
            None => m,
            Some(p) => mmul(&p, &m),
        });
    }
    let prod = prod.unwrap();
    let zs = trace(&prod);
    let zd = trace_prod(&prod, &prod);
    let ds = den.clone();
    let dd = den.pow(2);
    assert_eq!(zs[0], R2::int(ds.clone()));
    assert_eq!(zd[0], R2::int(dd.clone()));
    (zs, ds, zd, dd)
}

fn s3_mode() {
    let md = s3_model();
    println!("S3 one-cell model: 36 holonomy pairs, 11 simultaneous-conjugacy orbits; link step keeps with probability 1/2, else redraws Haar.");
    for w in [2usize, 3] {
        let (m1, d1) = s3_slab(&md, w, &Q::one());
        let (m2, d2) = s3_slab(&md, w, &qr(3, 2));
        for i in 0..11 {
            for j in 0..11 {
                let v1 = value_one(&m1[i][j], &d1);
                let v2 = value_one(&m2[i][j], &d2);
                assert_eq!(v2, v1 * num_traits::pow(qr(2, 3), w));
            }
        }
    }
    println!("Checked: at z = 1 the c = 3/2 slab equals (2/3)^w times the c = 1 slab, entrywise.");
    // ledger/evidence/YM-R74m/s3.tsv
    let rows: Vec<(Vec<usize>, Q, &str, usize, usize, usize, (i64, i64), (i64, i64), usize, (i64, i64), (i64, i64))> = vec![
        (vec![2, 3, 2, 3, 2], qr(1, 1), "short", 5, 5, 15, (12927, 32768), (6465, 16384), 1, (29313, 32768), (7329, 8192)),
        (vec![2, 3, 2, 3, 2], qr(1, 1), "double", 10, 10, 30, (12693, 32768), (1587, 4096), 2, (3633, 4096), (29067, 32768)),
        (vec![2, 3, 2, 3, 2], qr(3, 2), "short", 0, 2, 15, (26793, 16384), (53589, 32768), 2, (24255, 16384), (48513, 32768)),
        (vec![2, 3, 2, 3, 2], qr(3, 2), "double", 0, 4, 30, (50733, 32768), (3171, 2048), 2, (45285, 32768), (5661, 4096)),
        (vec![2; 6], qr(1, 1), "short", 6, 6, 18, (23535, 32768), (11769, 16384), 2, (19905, 16384), (39813, 32768)),
        (vec![2; 6], qr(1, 1), "double", 12, 12, 36, (23433, 32768), (5859, 8192), 2, (2487, 2048), (39795, 32768)),
        (vec![2; 6], qr(3, 2), "short", 0, 4, 18, (12771, 8192), (51087, 32768), 2, (87, 64), (44547, 32768)),
        (vec![2; 6], qr(3, 2), "double", 0, 8, 36, (24699, 16384), (49401, 32768), 2, (21201, 16384), (42405, 32768)),
        (vec![3; 4], qr(1, 1), "short", 4, 4, 12, (11367, 32768), (5685, 16384), 2, (13329, 16384), (26661, 32768)),
        (vec![3; 4], qr(1, 1), "double", 8, 8, 24, (11361, 32768), (2841, 8192), 2, (26517, 32768), (3315, 4096)),
        (vec![3; 4], qr(3, 2), "short", 0, 2, 12, (28023, 16384), (56049, 32768), 2, (26949, 16384), (53901, 32768)),
        (vec![3; 4], qr(3, 2), "double", 0, 4, 24, (51921, 32768), (12981, 8192), 2, (24651, 16384), (49305, 32768)),
    ];
    let mut masses: Option<(Q, Q)> = None;
    let half = qr(1, 2);
    for chunk in rows.chunks(2) {
        let (ws, c) = (&chunk[0].0, &chunk[0].1);
        let (zs, ds, zd, dd) = schedule_polys(&md, ws, c);
        let t = ws.iter().sum::<usize>();
        let native = (
            value_one(&zs, &ds) * num_traits::pow(c.clone(), t),
            value_one(&zd, &dd) * num_traits::pow(c.clone(), 2 * t),
        );
        match &masses {
            None => masses = Some(native.clone()),
            Some(m) => assert_eq!(*m, native),
        }
        let rep = gcd_scan(&zs, &zd, 400);
        assert!(rep.coprime > 0);
        println!(
            "{:?} c={}: gcd(Z_s, Z_d) over F_p (100 < p < 400): {} of {} degree-preserving specializations coprime; shared at {:?}",
            ws, qs(c), rep.coprime, rep.preserved, rep.unlucky
        );
        for (row, poly) in chunk.iter().zip([&zs, &zd]) {
            let (_, _, geom, n1, n2, deg, lo, hi, mult, cl, ch) = row;
            assert_eq!(poly.len() - 1, *deg);
            let got = (
                count_disk(poly, &Q::one()),
                count_disk(poly, &qr(2, 1)),
                count_disk(poly, &qr(lo.0, lo.1)),
                count_disk(poly, &qr(hi.0, hi.1)),
                count_at(poly, &half, &qr(33, 64)),
                count_at(poly, &half, &qr(3, 4)),
                count_at(poly, &half, &qr(cl.0, cl.1)),
                count_at(poly, &half, &qr(ch.0, ch.1)),
            );
            assert_eq!(
                (got.0, got.1, got.2, got.3, got.4, got.5, got.6),
                (Some(*n1), Some(*n2), Some(0), Some(*mult), Some(0), Some(0), Some(0))
            );
            assert!(got.7.unwrap() > 0);
            let sc = (
                schur_cohn(&rational_part(poly), &Q::one()),
                schur_cohn(&rational_part(poly), &qr(2, 1)),
            );
            assert_eq!(sc, (Some(*n1), Some(*n2)));
            println!(
                "{:?} c={} {geom}: degree {deg}, N(1) {n1}, N(2) {n2} (Schur-Cohn agrees); nearest zero in [{}/{}, {}/{}) with {mult} below; D(1/2,33/64), D(1/2,3/4) zero-free; distance from 1/2 in [{}/{}, {}/{})",
                ws, qs(c), lo.0, lo.1, hi.0, hi.1, cl.0, cl.1, ch.0, ch.1
            );
        }
    }
    let (s, d) = masses.unwrap();
    assert_eq!(s, Q::new("3212756570871804481".parse().unwrap(), "12173449145352192".parse().unwrap()));
    let purity = &d / (&s * &s);
    assert_eq!(purity, Q::new("30843828394152184147366808771704515841".parse().unwrap(), "30965414351039868146809270179275038083".parse().unwrap()));
    println!("Native masses identical for all six schedule-scalar pairs; purity {} equals YM-R74m.", qs(&purity));
}

// ---------------------------------------------------------------- mode: family

fn nearest_bracket(p: &P2, lo: Q, hi: Q, steps: usize) -> Option<(Q, Q, usize)> {
    let (mut lo, mut hi) = (lo, hi);
    if count_disk(p, &lo)? != 0 || count_disk(p, &hi)? == 0 {
        return None;
    }
    for _ in 0..steps {
        let mid = (&lo + &hi) / Q::from_integer(bi(2));
        match count_disk(p, &mid) {
            Some(0) => lo = mid,
            Some(_) => hi = mid,
            None => return None,
        }
    }
    let k = count_disk(p, &hi)?;
    Some((lo, hi, k))
}

fn family() {
    let md = s3_model();
    let (a32, d32) = s3_slab(&md, 2, &qr(3, 2));
    let (a1, d1) = s3_slab(&md, 2, &Q::one());
    let nmax = 32;
    let mut traces: Vec<(P2, BigInt)> = vec![];
    let mut traces1: Vec<Q> = vec![];
    let mut pw = a32.clone();
    let mut pw1 = a1.clone();
    let mut den = d32.clone();
    let mut den1 = d1.clone();
    let clock = Instant::now();
    for n in 1..=nmax {
        if n > 1 {
            pw = mmul(&pw, &a32);
            pw1 = mmul(&pw1, &a1);
            den *= &d32;
            den1 *= &d1;
        }
        let tr = trace(&pw);
        assert_eq!(tr[0], R2::int(den.clone()));
        traces.push((tr, den.clone()));
        traces1.push(value_one(&trace(&pw1), &den1));
    }
    eprintln!("[family powers: {:.1} s]", clock.elapsed().as_secs_f64());
    let r = qr(3, 2);
    println!("S3, equal widths 2, Haar-mean scalar c = 3/2; Z_s(m) = Tr A^m, Z_d(m) = Tr A^(2m). Closed disk |z| <= 3/2:");
    let claimed: Vec<(usize, f64)> = vec![(2, 3.426810e-1), (3, 1.058866e-1), (4, 3.438809e-2), (5, 1.152119e-2), (6, 3.934237e-3), (8, 4.727366e-4), (10, 5.782213e-5), (12, 7.117508e-6), (16, 1.084172e-7)];
    for m in 2..=16usize {
        let (zs, ds) = &traces[m - 1];
        let (zd, dd) = &traces[2 * m - 1];
        let cs = count_disk(zs, &r);
        let cd = count_disk(zd, &r);
        let scs = schur_cohn(&rational_part(zs), &r);
        let scd = schur_cohn(&rational_part(zd), &r);
        assert_eq!((cs, cd), (scs, scd));
        assert!(cs.is_some() && cd.is_some());
        let s1 = value_one(zs, ds);
        let d1v = value_one(zd, dd);
        let kappa = 2.0 * qf(&s1).ln() - qf(&d1v).ln();
        // kappa is the same in the c = 1 marking
        let ratio_c = &s1 * &s1 / &d1v;
        let ratio_1 = &traces1[m - 1] * &traces1[m - 1] / &traces1[2 * m - 1];
        assert_eq!(ratio_c, ratio_1);
        let claim = claimed.iter().find(|(k, _)| *k == m).map(|(_, v)| *v);
        if let Some(v) = claim {
            assert!(((kappa - v) / v).abs() < 1e-6, "kappa at m = {m}");
        }
        println!(
            "  m = {m:2}: zeros of Z_s {}, Z_d {} (Routh = Schur-Cohn; no zero on |z| = 3/2); kappa_m ~{kappa:.6e}{}",
            cs.unwrap(), cd.unwrap(),
            if claim.is_some() { " (YM-R74 value reproduced)" } else { "" }
        );
    }
    println!("Nearest zero of Tr A^n (c = 3/2), certified bracket [lo, hi) with the number of zeros below hi:");
    for n in [4usize, 6, 8, 10, 12, 14, 16, 18, 20, 22, 24, 28, 32] {
        let (p, _) = &traces[n - 1];
        match nearest_bracket(p, Q::one(), qr(2, 1), 16) {
            Some((lo, hi, k)) => println!("  n = {n:2}: [{}, {}) ~[{:.6}, {:.6}), {k} zeros", qs(&lo), qs(&hi), qf(&lo), qf(&hi)),
            None => println!("  n = {n:2}: bracket degenerate"),
        }
    }
}

/// Floating Aberth iteration for a polynomial with rational integer coefficients (guidance only).
fn aberth(p: &[BigInt]) -> Vec<(f64, f64)> {
    let n = p.len() - 1;
    let big = p.iter().map(|c| c.bits()).max().unwrap();
    let shift = BigInt::one() << (big.saturating_sub(60)) as usize;
    let c: Vec<f64> = p.iter().map(|x| ratio_to_f64(x, &shift)).collect();
    let mul = |a: (f64, f64), b: (f64, f64)| (a.0 * b.0 - a.1 * b.1, a.0 * b.1 + a.1 * b.0);
    let div = |a: (f64, f64), b: (f64, f64)| {
        let d = b.0 * b.0 + b.1 * b.1;
        ((a.0 * b.0 + a.1 * b.1) / d, (a.1 * b.0 - a.0 * b.1) / d)
    };
    let eval = |z: (f64, f64)| {
        let mut v = (0.0, 0.0);
        let mut dv = (0.0, 0.0);
        for k in (0..=n).rev() {
            dv = mul(dv, z);
            dv = (dv.0 + v.0, dv.1 + v.1);
            v = mul(v, z);
            v = (v.0 + c[k], v.1);
        }
        (v, dv)
    };
    let rad = (c[0].abs() / c[n].abs()).powf(1.0 / n as f64);
    let mut z: Vec<(f64, f64)> = (0..n)
        .map(|k| {
            let t = 2.0 * std::f64::consts::PI * (k as f64 + 0.25) / n as f64;
            (rad * t.cos(), rad * t.sin())
        })
        .collect();
    for _ in 0..2000 {
        let mut moved = 0.0f64;
        for k in 0..n {
            let (v, dv) = eval(z[k]);
            if v.0 == 0.0 && v.1 == 0.0 {
                continue;
            }
            let ratio = div(v, dv);
            let mut s = (0.0, 0.0);
            for j in 0..n {
                if j != k {
                    let r = div((1.0, 0.0), (z[k].0 - z[j].0, z[k].1 - z[j].1));
                    s = (s.0 + r.0, s.1 + r.1);
                }
            }
            let den = (1.0 - mul(ratio, s).0, -mul(ratio, s).1);
            let w = div(ratio, den);
            z[k] = (z[k].0 - w.0, z[k].1 - w.1);
            moved = moved.max((w.0 * w.0 + w.1 * w.1).sqrt());
        }
        if moved < 1e-14 {
            break;
        }
    }
    z.sort_by(|a, b| (a.0.hypot(a.1)).partial_cmp(&b.0.hypot(b.1)).unwrap());
    z
}

/// Scan of the per-face scalar on the 2x2 torus: alpha = c^{-2} rational. The purity does not
/// depend on alpha; the zeros do.
fn torus_scan() {
    let (t, reps, class_of, a) = torus_setup();
    let fine = torus_fine(&t, &reps, &class_of);
    let fl: Vec<Vec<f64>> = fine.iter().map(|r| r.iter().map(qf).collect()).collect();
    let mut vec_ = vec![1.0f64; 32];
    let mut lambda = 0.0;
    for _ in 0..5000 {
        let w: Vec<f64> = (0..32).map(|i| (0..32).map(|j| fl[i][j] * vec_[j]).sum()).collect();
        let norm = w.iter().map(|x| x * x).sum::<f64>().sqrt();
        lambda = norm / vec_.iter().map(|x| x * x).sum::<f64>().sqrt();
        vec_ = w.iter().map(|x| x / norm).collect();
    }
    println!(
        "2x2 torus: Perron eigenvalue of the one-step transfer ~{lambda:.6}; the per-slice choice prod_p c_p = lambda0 is alpha = lambda0^(-1/2) ~{:.6}",
        lambda.powf(-0.5)
    );
    let mut alphas: Vec<Q> = vec![qr(1, 20), qr(1, 10), qr(3, 20), qr(1, 5), qr(1, 4)];
    alphas.extend((30..=130).step_by(5).map(|k| qr(k, 100)));
    alphas.extend([qr(36, 100), qr(37, 100), qr(38, 100), qr(39, 100)]);
    alphas.push(qr((lambda.powf(-0.5) * 10000.0).round() as i64, 10000));
    alphas.push(qr(9, 13));
    for al in alphas {
        let pows: Vec<(Q, Q)> = (0..5).map(|k| (num_traits::pow(al.clone(), k), Q::zero())).collect();
        let (m, _) = specialized_matrix(&a, &pows);
        let m2 = mmul(&m, &m);
        let zs = trace(&m2);
        let zd = trace_prod(&m2, &m2);
        let cell = |p: &P2| -> String {
            assert_eq!(count_disk(p, &Q::one()), schur_cohn(&rational_part(p), &Q::one()));
            let n1 = fmt_count(count_disk(p, &Q::one()));
            let h = fmt_count(count_at(p, &qr(1, 2), &qr(33, 64)));
            let bracket = nearest_bracket(p, qr(1, 64), qr(4, 1), 12);
            let near = match &bracket {
                Some((lo, hi, _)) => format!("[{:.4}, {:.4})", qf(lo), qf(hi)),
                None => "n/a".to_string(),
            };
            // exact distance from 1/2 to the nearest zero: D(1/2, r) contains [0,1] iff r > 1/2
            let shifted = shift(&ptrim(p.clone()), &bi(1), &bi(2));
            let half = match nearest_bracket(&shifted, qr(1, 64), qr(4, 1), 12) {
                Some((lo, hi, _)) => format!("[{:.4}, {:.4})", qf(&lo), qf(&hi)),
                None => "n/a".to_string(),
            };
            let roots = aberth(&rational_part(p));
            let z0 = roots[0];
            let modulus = z0.0.hypot(z0.1);
            let consistent = match &bracket {
                Some((lo, hi, _)) => modulus > qf(lo) - 1e-3 && modulus < qf(hi) + 1e-3,
                None => false,
            };
            let location = if consistent {
                format!("~{:.4}{:+.4}i", z0.0, z0.1)
            } else {
                "floating location contradicts the exact bracket (ill-conditioned)".to_string()
            };
            format!(
                "N(1) {n1}, N(1/2;33/64) {h}, nearest modulus {near} {location}, distance from 1/2 {half}"
            )
        };
        println!("  alpha = c^-2 = {} (~{:.4}): Z_s {}; Z_d {}", qs(&al), qf(&al), cell(&zs), cell(&zd));
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mode = args.get(1).map(|s| s.as_str()).unwrap_or("selftest");
    let clock = Instant::now();
    match mode {
        "selftest" => selftest(),
        "haar" => haar(),
        "torus" => torus_mode(args.get(2).expect("dump file")),
        "sectors" => sectors(),
        "torus-scan" => torus_scan(),
        "s3" => s3_mode(),
        "family" => family(),
        _ => panic!("unknown mode"),
    }
    eprintln!("[{mode}: {:.1} s]", clock.elapsed().as_secs_f64());
}
