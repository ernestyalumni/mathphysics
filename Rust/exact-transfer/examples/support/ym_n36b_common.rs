//! YM-N36b shared code: sparse integer polynomials in the 12 chord coordinates, the eight
//! degree-one SU(2) corner features, exact Haar moments, the registered multiset order, and
//! outward-rounded f64 intervals. Standard library only.
#![allow(dead_code)]

use std::cmp::Ordering;

pub const NF: usize = 8;
/// Loop lengths of the eight supports in mask order (mask 0 is the empty support).
pub const LOOP_LEN: [i32; NF] = [0, 4, 4, 6, 4, 6, 6, 6];
/// Registered primes, each below 2^31 with p = 4 mod 5, so that sqrt(5) exists mod p.
pub const PRIMES: [u64; 3] = [2147483629, 2147483579, 2147483549];
/// Largest number of non-constant features in a registered moment.
pub const MAX_R: usize = 6;
/// Common integer scale of a per-chord Haar moment: 2^4 * 5! with 4 = floor((MAX_R+2)/2).
pub const LAMBDA_CHORD: i128 = 1920;
/// Registered couplings beta = n/d (beta_s = beta_t = beta).
pub const BETAS: [(i128, i128); 3] = [(0, 1), (1, 10), (1, 2)];

pub fn beta_label(b: (i128, i128)) -> String {
    if b.0 == 0 {
        "0".to_string()
    } else {
        format!("{}/{}", b.0, b.1)
    }
}

// ---------------------------------------------------------------- polynomials

/// Monomial key: variable v = 4*chord + coordinate has a 4-bit exponent at bit 4*v.
pub type Poly = Vec<(u64, i64)>;

pub fn var(chord: usize, coord: usize) -> Poly {
    vec![(1u64 << (4 * (4 * chord + coord)), 1)]
}

pub fn normalize(mut p: Poly) -> Poly {
    p.sort_unstable_by_key(|t| t.0);
    let mut out: Poly = Vec::with_capacity(p.len());
    for (k, c) in p {
        if let Some(last) = out.last_mut() {
            if last.0 == k {
                last.1 += c;
                continue;
            }
        }
        out.push((k, c));
    }
    out.retain(|t| t.1 != 0);
    out
}

pub fn padd(a: &Poly, b: &Poly) -> Poly {
    let mut v = a.clone();
    v.extend_from_slice(b);
    normalize(v)
}

pub fn pscale(a: &Poly, s: i64) -> Poly {
    a.iter().map(|t| (t.0, t.1 * s)).collect()
}

pub fn pmul(a: &Poly, b: &Poly) -> Poly {
    let mut v: Poly = Vec::with_capacity(a.len() * b.len());
    for x in a {
        for y in b {
            // Exponents add nibble-wise; a carry would signal an exponent above 15.
            v.push((x.0 + y.0, x.1 * y.1));
        }
    }
    normalize(v)
}

type Quat = [Poly; 4];

fn qvar(chord: usize) -> Quat {
    [var(chord, 0), var(chord, 1), var(chord, 2), var(chord, 3)]
}

fn qconj(q: &Quat) -> Quat {
    [q[0].clone(), pscale(&q[1], -1), pscale(&q[2], -1), pscale(&q[3], -1)]
}

fn qmul(p: &Quat, q: &Quat) -> Quat {
    let m = |a: &Poly, b: &Poly| pmul(a, b);
    let sum = |terms: Vec<Poly>| terms.iter().fold(Vec::new(), |acc, t| padd(&acc, t));
    [
        sum(vec![m(&p[0], &q[0]), pscale(&m(&p[1], &q[1]), -1), pscale(&m(&p[2], &q[2]), -1), pscale(&m(&p[3], &q[3]), -1)]),
        sum(vec![m(&p[0], &q[1]), m(&p[1], &q[0]), m(&p[2], &q[3]), pscale(&m(&p[3], &q[2]), -1)]),
        sum(vec![m(&p[0], &q[2]), pscale(&m(&p[1], &q[3]), -1), m(&p[2], &q[0]), m(&p[3], &q[1])]),
        sum(vec![m(&p[0], &q[3]), m(&p[1], &q[2]), pscale(&m(&p[2], &q[1]), -1), m(&p[3], &q[0])]),
    ]
}

/// The eight loop characters f_S of N35D (mask order 0..7) as integer polynomials in the
/// coordinates of the three chords q1,q2,q3 (f_0 = 1, f_S = 2 Re(loop product)).
pub fn feature_polys() -> Vec<Poly> {
    let (q1, q2, q3) = (qvar(0), qvar(1), qvar(2));
    let (c1, c2, c3) = (qconj(&q1), qconj(&q2), qconj(&q3));
    let two_re = |q: &Quat| pscale(&q[0], 2);
    let pair13 = qmul(&c1, &c3);
    vec![
        vec![(0u64, 1i64)],
        two_re(&q1),
        two_re(&q2),
        two_re(&qmul(&q1, &c2)),
        two_re(&q3),
        two_re(&pair13),
        two_re(&qmul(&c2, &q3)),
        two_re(&qmul(&pair13, &q2)),
    ]
}

// ---------------------------------------------------------------- exact Haar moments

fn double_factorial_odd(h: u32) -> i128 {
    // (2h-1)!! with (-1)!! = 1.
    let mut r = 1i128;
    for k in 1..=h {
        r *= (2 * k - 1) as i128;
    }
    r
}

/// LAMBDA_CHORD times the Haar mean of u^(2h) on S^3 (N35C (5)); exponents `e` must be even.
pub fn scaled_chord_moment(e: [u32; 4]) -> i128 {
    let h: Vec<u32> = e.iter().map(|x| x / 2).collect();
    let n: u32 = h.iter().sum();
    let mut num = LAMBDA_CHORD;
    for &x in &h {
        num *= double_factorial_odd(x);
    }
    let mut den = 1i128 << n;
    for k in 1..=(n as i128 + 1) {
        den *= k;
    }
    assert!(num % den == 0, "chord moment scale not integral");
    num / den
}

/// tab[e][chord key (16 bits)] = scaled moment of the chord monomial times q0^e (e = 0,1,2).
pub fn chord_tables() -> Vec<Vec<i64>> {
    let mut tabs = vec![vec![0i64; 1 << 16]; 3];
    for key in 0..(1usize << 16) {
        let a = [(key & 15) as u32, ((key >> 4) & 15) as u32, ((key >> 8) & 15) as u32, ((key >> 12) & 15) as u32];
        if a.iter().any(|&x| x > 8) {
            continue;
        }
        for e in 0..3u32 {
            let b = [a[0] + e, a[1], a[2], a[3]];
            if b.iter().all(|x| x % 2 == 0) && b.iter().sum::<u32>() <= 8 {
                tabs[e as usize][key] = scaled_chord_moment(b) as i64;
            }
        }
    }
    tabs
}

/// J[e1][e2][e3] = sum over monomials of coef * prod_chords scaled moment(monomial * q0^e).
pub fn haar_j27(p: &Poly, tabs: &[Vec<i64>]) -> [i128; 27] {
    let mut out = [0i128; 27];
    for &(k, c) in p {
        let k0 = (k & 0xFFFF) as usize;
        let k1 = ((k >> 16) & 0xFFFF) as usize;
        let k2 = ((k >> 32) & 0xFFFF) as usize;
        for e1 in 0..3 {
            let m1 = tabs[e1][k0] as i128;
            if m1 == 0 {
                continue;
            }
            for e2 in 0..3 {
                let m2 = tabs[e2][k1] as i128;
                if m2 == 0 {
                    continue;
                }
                for e3 in 0..3 {
                    let m3 = tabs[e3][k2] as i128;
                    out[e1 * 9 + e2 * 3 + e3] += (c as i128) * m1 * m2 * m3;
                }
            }
        }
    }
    out
}

/// gamma_e: coefficients of (2d+n+n q0)^2 = g0 + g1 q0 + g2 q0^2, so h^2 = (that)/(2d)^2.
pub fn gammas(n: i128, d: i128) -> [i128; 3] {
    [(2 * d + n) * (2 * d + n), 2 * n * (2 * d + n), n * n]
}

/// Integer J = Lambda_c^3 (2d)^6 * (Haar mean of h^2 prod f) from the 27 chord-shift sums.
pub fn j_total(j27: &[i128; 27], n: i128, d: i128) -> i128 {
    let g = gammas(n, d);
    let mut t = 0i128;
    for e1 in 0..3 {
        for e2 in 0..3 {
            for e3 in 0..3 {
                t += g[e1] * g[e2] * g[e3] * j27[e1 * 9 + e2 * 3 + e3];
            }
        }
    }
    t
}

/// Denominator Lambda_c^3 (2d)^6 of the scaled moment integer.
pub fn j_denominator(d: i128) -> i128 {
    LAMBDA_CHORD.pow(3) * (2 * d).pow(6)
}

// ---------------------------------------------------------------- registered multiset order

/// All sorted tuples over features 1..7 of length 0..=MAX_R, ordered by length then
/// lexicographically.
pub fn multisets() -> Vec<Vec<u8>> {
    fn rec(len: usize, start: u8, cur: &mut Vec<u8>, out: &mut Vec<Vec<u8>>) {
        if cur.len() == len {
            out.push(cur.clone());
            return;
        }
        for s in start..8 {
            cur.push(s);
            rec(len, s, cur, out);
            cur.pop();
        }
    }
    let mut out = vec![];
    for len in 0..=MAX_R {
        rec(len, 1, &mut vec![], &mut out);
    }
    out
}

pub fn tuple_label(t: &[u8]) -> String {
    if t.is_empty() {
        "-".to_string()
    } else {
        t.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(".")
    }
}

pub fn parse_tuple(s: &str) -> Vec<u8> {
    if s == "-" {
        vec![]
    } else {
        s.split('.').map(|x| x.parse().unwrap()).collect()
    }
}

// ---------------------------------------------------------------- modular helpers

pub fn mulmod(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % p as u128) as u64
}

pub fn powmod(mut a: u64, mut e: u64, p: u64) -> u64 {
    let mut r = 1u64;
    a %= p;
    while e > 0 {
        if e & 1 == 1 {
            r = mulmod(r, a, p);
        }
        a = mulmod(a, a, p);
        e >>= 1;
    }
    r
}

pub fn invmod(a: u64, p: u64) -> u64 {
    powmod(a, p - 2, p)
}

pub fn i128_mod(x: i128, p: u64) -> u64 {
    x.rem_euclid(p as i128) as u64
}

pub fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    let mut i = 2u64;
    while i * i <= n {
        if n % i == 0 {
            return false;
        }
        i += 1;
    }
    true
}

// ---------------------------------------------------------------- outward-rounded intervals

/// 2^-960: smallest nonzero product magnitude accepted by `Iv::mul`.
pub const MIN_SAFE_PRODUCT: f64 = f64::from_bits(((1023 - 960) as u64) << 52);

// Exactly directed IEEE operations: the error term of each operation is recovered with
// TwoSum or a fused multiply-add, so a result is moved only when the rounded value is inexact.
fn add_lo(a: f64, b: f64) -> f64 {
    let s = a + b;
    let bb = s - a;
    let err = (a - (s - bb)) + (b - bb);
    if err < 0.0 { s.next_down() } else { s }
}
fn add_hi(a: f64, b: f64) -> f64 {
    let s = a + b;
    let bb = s - a;
    let err = (a - (s - bb)) + (b - bb);
    if err > 0.0 { s.next_up() } else { s }
}
fn mul_lo(a: f64, b: f64) -> f64 {
    let p = a * b;
    if a.mul_add(b, -p) < 0.0 { p.next_down() } else { p }
}
fn mul_hi(a: f64, b: f64) -> f64 {
    let p = a * b;
    if a.mul_add(b, -p) > 0.0 { p.next_up() } else { p }
}
fn div_lo(a: f64, b: f64) -> f64 {
    let q = a / b;
    let r = (-q).mul_add(b, a);
    let s = if b > 0.0 { r } else { -r };
    if s < 0.0 { q.next_down() } else { q }
}
fn div_hi(a: f64, b: f64) -> f64 {
    let q = a / b;
    let r = (-q).mul_add(b, a);
    let s = if b > 0.0 { r } else { -r };
    if s > 0.0 { q.next_up() } else { q }
}

#[derive(Clone, Copy, Debug)]
pub struct Iv {
    pub lo: f64,
    pub hi: f64,
}

impl Iv {
    pub fn pt(x: f64) -> Iv {
        Iv { lo: x, hi: x }
    }
    pub fn zero() -> Iv {
        Iv::pt(0.0)
    }
    pub fn is_zero(self) -> bool {
        self.lo == 0.0 && self.hi == 0.0
    }
    pub fn from_i128(x: i128) -> Iv {
        let f = x as f64;
        if f as i128 == x && f.abs() < 9.0e15 {
            Iv::pt(f)
        } else {
            Iv { lo: f.next_down(), hi: f.next_up() }
        }
    }
    pub fn ratio(n: i128, d: i128) -> Iv {
        Iv::from_i128(n).div(Iv::from_i128(d))
    }
    pub fn mid(self) -> f64 {
        0.5 * self.lo + 0.5 * self.hi
    }
    pub fn width(self) -> f64 {
        self.hi - self.lo
    }
    pub fn neg(self) -> Iv {
        Iv { lo: -self.hi, hi: -self.lo }
    }
    pub fn add(self, o: Iv) -> Iv {
        Iv { lo: add_lo(self.lo, o.lo), hi: add_hi(self.hi, o.hi) }
    }
    pub fn sub(self, o: Iv) -> Iv {
        self.add(o.neg())
    }
    pub fn mul(self, o: Iv) -> Iv {
        if self.is_zero() || o.is_zero() {
            return Iv::zero();
        }
        let a = [(self.lo, o.lo), (self.lo, o.hi), (self.hi, o.lo), (self.hi, o.hi)];
        // Review C6: the fused-multiply-add error term is exact only without underflow, so a
        // nonzero product below 2^-960 (or a non-finite one) aborts instead of being enclosed.
        for &(x, y) in &a {
            let p = x * y;
            assert!(p.is_finite() && ((p == 0.0 && (x == 0.0 || y == 0.0)) || p.abs() > MIN_SAFE_PRODUCT), "interval product {x:e} * {y:e} outside the safe range");
        }
        let lo = a.iter().map(|&(x, y)| mul_lo(x, y)).fold(f64::INFINITY, f64::min);
        let hi = a.iter().map(|&(x, y)| mul_hi(x, y)).fold(f64::NEG_INFINITY, f64::max);
        Iv { lo, hi }
    }
    pub fn recip(self) -> Iv {
        assert!(self.lo > 0.0 || self.hi < 0.0, "interval division by an interval containing zero");
        Iv { lo: div_lo(1.0, self.hi), hi: div_hi(1.0, self.lo) }
    }
    pub fn div(self, o: Iv) -> Iv {
        if self.is_zero() {
            return Iv::zero();
        }
        if self.lo == self.hi && o.lo == o.hi {
            return Iv { lo: div_lo(self.lo, o.lo), hi: div_hi(self.hi, o.hi) };
        }
        self.mul(o.recip())
    }
    pub fn scale(self, s: f64) -> Iv {
        self.mul(Iv::pt(s))
    }
    /// Upper bound of |x|.
    pub fn mag(self) -> f64 {
        self.lo.abs().max(self.hi.abs())
    }
    pub fn contains(self, x: f64) -> bool {
        self.lo <= x && x <= self.hi
    }
    pub fn hull(self, o: Iv) -> Iv {
        Iv { lo: self.lo.min(o.lo), hi: self.hi.max(o.hi) }
    }
    pub fn intersect(self, o: Iv) -> Iv {
        Iv { lo: self.lo.max(o.lo), hi: self.hi.min(o.hi) }
    }
    pub fn powi(self, k: u32) -> Iv {
        let mut r = Iv::pt(1.0);
        for _ in 0..k {
            r = r.mul(self);
        }
        r
    }
}

pub type Mat = [[Iv; NF]; NF];

pub fn mat_zero() -> Mat {
    [[Iv::zero(); NF]; NF]
}

pub fn mat_mul(a: &Mat, b: &Mat) -> Mat {
    let mut c = mat_zero();
    for i in 0..NF {
        for j in 0..NF {
            let mut s = Iv::zero();
            for k in 0..NF {
                s = s.add(a[i][k].mul(b[k][j]));
            }
            c[i][j] = s;
        }
    }
    c
}

pub fn mat_vec(a: &Mat, v: &[Iv; NF]) -> [Iv; NF] {
    let mut out = [Iv::zero(); NF];
    for i in 0..NF {
        let mut s = Iv::zero();
        for k in 0..NF {
            s = s.add(a[i][k].mul(v[k]));
        }
        out[i] = s;
    }
    out
}

/// Certifies positive definiteness of every symmetric matrix whose entries lie in the
/// symmetric intersection of `m`, by interval LDL^T after a positive diagonal scaling.
/// Returns true only if every pivot interval is strictly positive.
pub fn certify_pd(m: &Mat) -> bool {
    // Symmetrize by intersection (both triangles enclose the same true value).
    let mut a = mat_zero();
    for i in 0..NF {
        for j in 0..NF {
            // Review C6: f64::min/max drop NaN, so reject any non-finite endpoint explicitly.
            if !(m[i][j].lo.is_finite() && m[i][j].hi.is_finite() && m[j][i].lo.is_finite() && m[j][i].hi.is_finite()) {
                return false;
            }
            let x = m[i][j].intersect(m[j][i]);
            if x.lo > x.hi {
                return false;
            }
            a[i][j] = x;
        }
    }
    // Scale by s_i = 1/sqrt(|mid a_ii|); any positive scalars preserve definiteness.
    let mut s = [1.0f64; NF];
    for i in 0..NF {
        let d = a[i][i].mid().abs();
        if !(d > 0.0) || !d.is_finite() {
            return false;
        }
        s[i] = 1.0 / d.sqrt();
    }
    let mut b = mat_zero();
    for i in 0..NF {
        for j in 0..NF {
            b[i][j] = a[i][j].mul(Iv::pt(s[i])).mul(Iv::pt(s[j]));
        }
    }
    // LDL^T: d_k = b_kk - sum_j l_kj^2 d_j ; l_ik = (b_ik - sum_j l_ij l_kj d_j) / d_k
    let mut l = mat_zero();
    let mut dd = [Iv::zero(); NF];
    for k in 0..NF {
        let mut acc = b[k][k];
        for j in 0..k {
            acc = acc.sub(l[k][j].mul(l[k][j]).mul(dd[j]));
        }
        if !(acc.lo > 0.0) {
            return false;
        }
        dd[k] = acc;
        for i in (k + 1)..NF {
            let mut t = b[i][k];
            for j in 0..k {
                t = t.sub(l[i][j].mul(l[k][j]).mul(dd[j]));
            }
            l[i][k] = t.div(acc);
        }
    }
    true
}

pub fn cmp_f64(a: &f64, b: &f64) -> Ordering {
    a.partial_cmp(b).unwrap()
}
