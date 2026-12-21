//! YM-N39c shared code: data readers, outward-rounded chain A_l, c_l for the 47-state N38e basis,
//! and a small exact big-integer layer (fraction-free Bareiss pivots). Standard library only.
//! The directed interval type `Iv` is the verified layer of N36b (support/ym_n36b_common.rs).
#![allow(dead_code)]
use super::n36::Iv;
use std::collections::HashMap;
use std::fs;

pub const NS: usize = 47;
pub type Rat = (i128, i128);
pub const LENGTHS: [i32; 6] = [1, 1, 1, 2, 2, 2];
pub const BETAS: [(i128, i128); 3] = [(0, 1), (1, 10), (1, 2)];

pub fn beta_label(b: (i128, i128)) -> String {
    if b.0 == 0 { "0".to_string() } else if b.1 == 1 { format!("{}", b.0) } else { format!("{}/{}", b.0, b.1) }
}

/// Precondition failure of the interval layer (registration A1.3): abort with exit status 4.
pub fn abort_pre(msg: &str) -> ! {
    eprintln!("PRECONDITION VIOLATED: {}", msg);
    std::process::exit(4);
}

/// Every endpoint finite, lo <= hi, and no nonzero entry so small that a directed product could
/// underflow (the layer of N36b is exact only without underflow): magnitude at least 1e-250.
pub fn check_range(v: &[Iv], what: &str) {
    for (k, x) in v.iter().enumerate() {
        if !(x.lo.is_finite() && x.hi.is_finite()) || x.lo > x.hi {
            abort_pre(&format!("{}: entry {} is not a finite interval ({:e}, {:e})", what, k, x.lo, x.hi));
        }
        for e in [x.lo, x.hi] {
            if e != 0.0 && e.abs() < 1e-250 {
                abort_pre(&format!("{}: entry {} has magnitude {:e} below 1e-250 (underflow risk)", what, k, e));
            }
        }
    }
}

pub fn parse_rat(s: &str) -> Rat {
    let s = s.trim();
    let (n, d) = match s.split_once('/') {
        Some((a, b)) => (a.trim().parse::<i128>().unwrap(), b.trim().parse::<i128>().unwrap()),
        None => (s.parse::<i128>().unwrap(), 1),
    };
    assert!(d > 0);
    (n, d)
}

pub fn iv_rat(r: Rat) -> Iv {
    Iv::ratio(r.0, r.1)
}

// ------------------------------------------------------------------ data readers

pub struct Term {
    pub state: usize,
    pub coef: i64,
    pub e: [u8; 12],
}

pub struct Basis {
    pub terms: Vec<Term>,
    pub norms: Vec<Rat>,
    pub labels: Vec<[u8; 6]>,
    /// sum of absolute coefficients of each feature: |F_i(x)| <= L_i on the unit quaternions.
    pub l1: Vec<f64>,
}

pub fn read_basis(features: &str, states: &str) -> Basis {
    let text = fs::read_to_string(features).expect("features");
    let mut terms = vec![];
    for (k, line) in text.lines().enumerate() {
        if k == 0 {
            continue;
        }
        let f: Vec<&str> = line.split(',').collect();
        assert_eq!(f.len(), 4);
        let coef: i64 = f[2].parse().expect("integer coefficient");
        assert_eq!(f[3], "0");
        assert_eq!(f[1].len(), 12);
        let mut e = [0u8; 12];
        for (i, ch) in f[1].bytes().enumerate() {
            e[i] = ch - b'0';
        }
        for c in 0..3 {
            assert!(e[4 * c] + e[4 * c + 1] + e[4 * c + 2] + e[4 * c + 3] <= 2);
        }
        terms.push(Term { state: f[0].parse().unwrap(), coef, e });
    }
    let text = fs::read_to_string(states).expect("states");
    let mut norms = vec![(0, 1); NS];
    let mut labels = vec![[0u8; 6]; NS];
    let mut seen = 0;
    for (k, line) in text.lines().enumerate() {
        if k == 0 {
            continue;
        }
        let f: Vec<&str> = line.split(',').collect();
        let i: usize = f[0].parse().unwrap();
        assert_eq!(f[1].len(), 6);
        for (c, ch) in f[1].bytes().enumerate() {
            labels[i][c] = ch - b'0';
        }
        norms[i] = parse_rat(f[2]);
        seen += 1;
    }
    assert_eq!(seen, NS);
    let mut l1 = vec![0.0f64; NS];
    for t in &terms {
        l1[t.state] += (t.coef as f64).abs();
    }
    Basis { terms, norms, labels, l1 }
}

/// Exact raw Gram S per coupling label, flat row-major 47x47.
pub fn read_gram(path: &str) -> HashMap<String, Vec<Rat>> {
    let text = fs::read_to_string(path).expect("gram");
    let mut out: HashMap<String, Vec<Option<Rat>>> = HashMap::new();
    for (k, line) in text.lines().enumerate() {
        if k == 0 {
            continue;
        }
        let f: Vec<&str> = line.split(',').collect();
        let (n, d) = parse_rat(f[0]);
        let key = beta_label((n, d));
        let i: usize = f[1].parse().unwrap();
        let j: usize = f[2].parse().unwrap();
        let r = parse_rat(f[3]);
        assert_eq!(parse_rat(f[4]).0, 0);
        let m = out.entry(key).or_insert_with(|| vec![None; NS * NS]);
        assert!(i <= j && m[i * NS + j].is_none());
        m[i * NS + j] = Some(r);
        m[j * NS + i] = Some(r);
    }
    out.into_iter().map(|(k, v)| (k, v.into_iter().map(|x| x.expect("gram entry")).collect())).collect()
}

// ------------------------------------------------------------------ interval feature evaluation

pub fn feature_values(b: &Basis, x: &[Iv; 12]) -> Vec<Iv> {
    let mut pw = [[Iv::pt(1.0); 3]; 12];
    for k in 0..12 {
        pw[k][1] = x[k];
        pw[k][2] = x[k].mul(x[k]);
    }
    let mut out = vec![Iv::zero(); NS];
    for t in &b.terms {
        let mut v = Iv::pt(t.coef as f64);
        for k in 0..12 {
            if t.e[k] > 0 {
                v = v.mul(pw[k][t.e[k] as usize]);
            }
        }
        out[t.state] = out[t.state].add(v);
    }
    out
}

pub type Quat = [Iv; 4];
pub type Pin = [Quat; 3];

fn q(a: [i128; 4], d: i128) -> Quat {
    [Iv::ratio(a[0], d), Iv::ratio(a[1], d), Iv::ratio(a[2], d), Iv::ratio(a[3], d)]
}

/// The nine registered pins in the registered order: eight central sign triples, then generic.
pub fn pins() -> Vec<(String, Pin)> {
    let mut v = vec![];
    for m in 0..8 {
        let s: Vec<i128> = (0..3).map(|k| if (m >> (2 - k)) & 1 == 0 { 1 } else { -1 }).collect();
        let name: String = s.iter().map(|&x| if x == 1 { '+' } else { '-' }).collect();
        v.push((name, [q([s[0], 0, 0, 0], 1), q([s[1], 0, 0, 0], 1), q([s[2], 0, 0, 0], 1)]));
    }
    v.push((
        "generic".to_string(),
        [q([1, 1, 1, 1], 2), q([3, 4, 0, 0], 5), [Iv::zero(), Iv::ratio(1, 3), Iv::ratio(2, 3), Iv::ratio(2, 3)]],
    ));
    v
}

pub fn pin_coords(p: &Pin) -> [Iv; 12] {
    let mut x = [Iv::zero(); 12];
    for c in 0..3 {
        for k in 0..4 {
            x[4 * c + k] = p[c][k];
        }
    }
    x
}

/// h(x)=prod_k (1+beta/2 (1+q_k0)) for a chord triple given by its coordinates.
pub fn h_at(beta: (i128, i128), x: &[Iv; 12]) -> Iv {
    let half = Iv::ratio(beta.0, 2 * beta.1);
    let mut h = Iv::pt(1.0);
    for c in 0..3 {
        h = h.mul(Iv::pt(1.0).add(half.mul(Iv::pt(1.0).add(x[4 * c]))));
    }
    h
}

// ------------------------------------------------------------------ interval matrices

pub type Mat = Vec<Iv>; // flat NS*NS
pub fn zeros(n: usize) -> Vec<Iv> {
    vec![Iv::zero(); n * n]
}

pub fn mm(a: &[Iv], b: &[Iv], n: usize) -> Vec<Iv> {
    let mut out = vec![Iv::zero(); n * n];
    for i in 0..n {
        for k in 0..n {
            let x = a[i * n + k];
            if x.is_zero() {
                continue;
            }
            for j in 0..n {
                let y = b[k * n + j];
                if y.is_zero() {
                    continue;
                }
                out[i * n + j] = out[i * n + j].add(x.mul(y));
            }
        }
    }
    out
}

pub fn mv(a: &[Iv], v: &[Iv], n: usize) -> Vec<Iv> {
    (0..n)
        .map(|i| {
            let mut s = Iv::zero();
            for j in 0..n {
                if !a[i * n + j].is_zero() && !v[j].is_zero() {
                    s = s.add(a[i * n + j].mul(v[j]));
                }
            }
            s
        })
        .collect()
}

pub fn dot(a: &[Iv], b: &[Iv]) -> Iv {
    let mut s = Iv::zero();
    for (x, y) in a.iter().zip(b) {
        if !x.is_zero() && !y.is_zero() {
            s = s.add(x.mul(*y));
        }
    }
    s
}

// ------------------------------------------------------------------ the transfer chain

pub struct Chain {
    pub beta: (i128, i128),
    pub s: Mat,
    pub c_diag: Vec<Iv>,
    /// a[l] = A_l for l = 1..=18 (index 0 unused)
    pub a: Vec<Mat>,
}

pub fn build_chain(bs: &Basis, gram: &HashMap<String, Vec<Rat>>, beta: (i128, i128)) -> Chain {
    let (n, d) = beta;
    let s: Mat = gram[&beta_label(beta)].iter().map(|&r| iv_rat(r)).collect();
    let den = 8 * d * d + 8 * n * d + 5 * n * n;
    let a1 = Iv::ratio(2 * (n * d + n * n), den);
    let a2 = Iv::ratio(n * n, 3 * den);
    let rates = [Iv::pt(1.0), a1, a2];
    let mut c = vec![Iv::zero(); NS];
    for i in 0..NS {
        let mut v = Iv::pt(1.0);
        for k in 0..6 {
            v = v.mul(rates[bs.labels[i][k] as usize].powi(LENGTHS[k] as u32));
        }
        c[i] = v.div(iv_rat(bs.norms[i]));
    }
    // SC with C diagonal
    let mut sc = zeros(NS);
    for i in 0..NS {
        for j in 0..NS {
            sc[i * NS + j] = s[i * NS + j].mul(c[j]);
        }
    }
    let mut a: Vec<Mat> = vec![vec![]];
    let mut a1m = zeros(NS);
    for i in 0..NS {
        a1m[i * NS + i] = c[i];
    }
    a.push(a1m);
    check_range(&s, "S");
    check_range(&c, "C");
    for l in 2..=18 {
        let next = mm(&a[l - 1], &sc, NS);
        check_range(&next, &format!("A_{}", l));
        a.push(next);
    }
    Chain { beta, s, c_diag: c, a }
}

pub struct Job {
    pub id: usize,
    pub beta: (i128, i128),
    pub p: usize,
    pub t: usize,
    pub pin_name: String,
    pub c: Vec<Vec<Iv>>, // c[l] for l=1..=P (index 0 unused)
    pub z: Iv,
    pub fb: Vec<Iv>,
    pub hb: Iv,
    /// order: G num (c_{P-t}), G den (c_t), J1 num (c_{t-1}), J1 den (c_{P-t+1}), J2 num (c_{t-2}), J2 den (c_{P-t+2})
    pub vecs: [Vec<Iv>; 6],
    pub kappa: [f64; 3],
    pub eps: [f64; 3],
    pub num_ok: [bool; 3],
}

pub fn make_job(id: usize, bs: &Basis, ch: &Chain, p: usize, t: usize, name: &str, pin: &Pin) -> Job {
    let x = pin_coords(pin);
    let fb = feature_values(bs, &x);
    let hb = h_at(ch.beta, &x);
    let mut c: Vec<Vec<Iv>> = vec![vec![]];
    for l in 1..=p {
        let v = mv(&ch.a[l], &fb, NS);
        let cl: Vec<Iv> = v.iter().map(|y| hb.mul(*y)).collect();
        check_range(&cl, &format!("c_{}", l));
        c.push(cl);
    }
    let z = hb.mul(dot(&fb, &c[p]));
    assert!(z.lo > 0.0);
    let idx = [p - t, t, t - 1, p - t + 1, t - 2, p - t + 2];
    let vecs: [Vec<Iv>; 6] = std::array::from_fn(|k| c[idx[k]].clone());
    let mut kappa = [0.0; 3];
    let mut eps = [0.0; 3];
    let mut num_ok = [false; 3];
    for m in 0..3 {
        let num = &vecs[2 * m];
        let den = &vecs[2 * m + 1];
        let k = 1.0 / den[0].mid();
        kappa[m] = k;
        let kk = Iv::pt(k);
        let mut tail = Iv::zero();
        let mut ntail = Iv::zero();
        for i in 1..NS {
            let mag = Iv { lo: 0.0, hi: den[i].mag() };
            tail = tail.add(Iv::pt(bs.l1[i]).mul(mag));
            let nmag = Iv { lo: 0.0, hi: num[i].mag() };
            ntail = ntail.add(Iv::pt(bs.l1[i]).mul(nmag));
        }
        let lead = Iv::pt(1.0).sub(kk.mul(den[0])).mag();
        eps[m] = Iv::pt(lead).add(kk.mul(tail)).hi;
        num_ok[m] = num[0].sub(ntail).lo > 0.0;
    }
    Job { id, beta: ch.beta, p, t, pin_name: name.to_string(), c, z, fb, hb, vecs, kappa, eps, num_ok }
}

// ------------------------------------------------------------------ hex IO of binary64

pub fn f2h(x: f64) -> String {
    format!("{:016x}", x.to_bits())
}
pub fn h2f(s: &str) -> f64 {
    f64::from_bits(u64::from_str_radix(s, 16).expect("hex"))
}

// ------------------------------------------------------------------ exact big integers

use std::cmp::Ordering;

#[derive(Clone, Debug)]
pub struct Big {
    neg: bool,
    m: Vec<u32>,
}

fn trim(v: &mut Vec<u32>) {
    while v.last() == Some(&0) {
        v.pop();
    }
}
fn cmp_mag(a: &[u32], b: &[u32]) -> Ordering {
    if a.len() != b.len() {
        return a.len().cmp(&b.len());
    }
    for i in (0..a.len()).rev() {
        if a[i] != b[i] {
            return a[i].cmp(&b[i]);
        }
    }
    Ordering::Equal
}
fn add_mag(a: &[u32], b: &[u32]) -> Vec<u32> {
    let (a, b) = if a.len() >= b.len() { (a, b) } else { (b, a) };
    let mut out = Vec::with_capacity(a.len() + 1);
    let mut carry = 0u64;
    for i in 0..a.len() {
        let s = a[i] as u64 + if i < b.len() { b[i] as u64 } else { 0 } + carry;
        out.push(s as u32);
        carry = s >> 32;
    }
    if carry > 0 {
        out.push(carry as u32);
    }
    out
}
fn sub_mag(a: &[u32], b: &[u32]) -> Vec<u32> {
    // requires a >= b
    let mut out = Vec::with_capacity(a.len());
    let mut borrow = 0i64;
    for i in 0..a.len() {
        let mut d = a[i] as i64 - borrow - if i < b.len() { b[i] as i64 } else { 0 };
        if d < 0 {
            d += 1 << 32;
            borrow = 1;
        } else {
            borrow = 0;
        }
        out.push(d as u32);
    }
    assert_eq!(borrow, 0);
    trim(&mut out);
    out
}
fn mul_mag(a: &[u32], b: &[u32]) -> Vec<u32> {
    if a.is_empty() || b.is_empty() {
        return vec![];
    }
    let mut out = vec![0u32; a.len() + b.len()];
    for i in 0..a.len() {
        let mut carry = 0u64;
        let ai = a[i] as u64;
        for j in 0..b.len() {
            let t = ai * b[j] as u64 + out[i + j] as u64 + carry;
            out[i + j] = t as u32;
            carry = t >> 32;
        }
        out[i + b.len()] = carry as u32;
    }
    trim(&mut out);
    out
}
/// Quotient of magnitudes (Knuth algorithm D); v nonzero.
fn div_mag(u: &[u32], v: &[u32]) -> Vec<u32> {
    assert!(!v.is_empty());
    if cmp_mag(u, v) == Ordering::Less {
        return vec![];
    }
    if v.len() == 1 {
        let d = v[0] as u64;
        let mut q = vec![0u32; u.len()];
        let mut r = 0u64;
        for i in (0..u.len()).rev() {
            let cur = (r << 32) | u[i] as u64;
            q[i] = (cur / d) as u32;
            r = cur % d;
        }
        trim(&mut q);
        return q;
    }
    let n = v.len();
    let m = u.len();
    let s = v[n - 1].leading_zeros();
    let mut vn = vec![0u32; n];
    for i in (1..n).rev() {
        vn[i] = if s > 0 { (v[i] << s) | (v[i - 1] >> (32 - s)) } else { v[i] };
    }
    vn[0] = v[0] << s;
    let mut un = vec![0u32; m + 1];
    un[m] = if s > 0 { u[m - 1] >> (32 - s) } else { 0 };
    for i in (1..m).rev() {
        un[i] = if s > 0 { (u[i] << s) | (u[i - 1] >> (32 - s)) } else { u[i] };
    }
    un[0] = u[0] << s;
    let mut q = vec![0u32; m - n + 1];
    let base: u64 = 1 << 32;
    for j in (0..=(m - n)).rev() {
        let num = ((un[j + n] as u64) << 32) | un[j + n - 1] as u64;
        let mut qhat = num / vn[n - 1] as u64;
        let mut rhat = num % vn[n - 1] as u64;
        while qhat >= base || qhat * vn[n - 2] as u64 > ((rhat << 32) | un[j + n - 2] as u64) {
            qhat -= 1;
            rhat += vn[n - 1] as u64;
            if rhat >= base {
                break;
            }
        }
        let mut k: i64 = 0;
        for i in 0..n {
            let p = qhat * vn[i] as u64;
            let t = un[i + j] as i64 - k - (p & 0xFFFF_FFFF) as i64;
            un[i + j] = t as u32;
            k = (p >> 32) as i64 - (t >> 32);
        }
        let t = un[j + n] as i64 - k;
        un[j + n] = t as u32;
        q[j] = qhat as u32;
        if t < 0 {
            q[j] = q[j].wrapping_sub(1);
            let mut c: u64 = 0;
            for i in 0..n {
                let t2 = un[i + j] as u64 + vn[i] as u64 + c;
                un[i + j] = t2 as u32;
                c = t2 >> 32;
            }
            un[j + n] = (un[j + n] as u64 + c) as u32;
        }
    }
    trim(&mut q);
    q
}

impl Big {
    pub fn zero() -> Big {
        Big { neg: false, m: vec![] }
    }
    pub fn from_i128(x: i128) -> Big {
        let neg = x < 0;
        let mut u = x.unsigned_abs();
        let mut m = vec![];
        while u > 0 {
            m.push(u as u32);
            u >>= 32;
        }
        Big { neg, m }
    }
    pub fn is_zero(&self) -> bool {
        self.m.is_empty()
    }
    pub fn is_positive(&self) -> bool {
        !self.neg && !self.m.is_empty()
    }
    fn norm(mut self) -> Big {
        trim(&mut self.m);
        if self.m.is_empty() {
            self.neg = false;
        }
        self
    }
    pub fn add(&self, o: &Big) -> Big {
        if self.neg == o.neg {
            return Big { neg: self.neg, m: add_mag(&self.m, &o.m) }.norm();
        }
        match cmp_mag(&self.m, &o.m) {
            Ordering::Equal => Big::zero(),
            Ordering::Greater => Big { neg: self.neg, m: sub_mag(&self.m, &o.m) }.norm(),
            Ordering::Less => Big { neg: o.neg, m: sub_mag(&o.m, &self.m) }.norm(),
        }
    }
    pub fn neg(&self) -> Big {
        Big { neg: !self.neg && !self.m.is_empty(), m: self.m.clone() }
    }
    pub fn sub(&self, o: &Big) -> Big {
        self.add(&o.neg())
    }
    pub fn mul(&self, o: &Big) -> Big {
        Big { neg: self.neg != o.neg, m: mul_mag(&self.m, &o.m) }.norm()
    }
    /// Exact division: the caller guarantees that d divides self (Bareiss).
    pub fn div_exact(&self, d: &Big) -> Big {
        Big { neg: self.neg != d.neg, m: div_mag(&self.m, &d.m) }.norm()
    }
    pub fn to_i128(&self) -> Option<i128> {
        if self.m.len() > 4 {
            return None;
        }
        let mut u: u128 = 0;
        for (i, &w) in self.m.iter().enumerate() {
            u |= (w as u128) << (32 * i);
        }
        if u > i128::MAX as u128 {
            return None;
        }
        Some(if self.neg { -(u as i128) } else { u as i128 })
    }
    pub fn bits(&self) -> usize {
        match self.m.last() {
            None => 0,
            Some(&w) => 32 * (self.m.len() - 1) + (32 - w.leading_zeros() as usize),
        }
    }
}

/// Fraction-free Gaussian elimination (Bareiss) on a symmetric integer matrix: all leading
/// principal minors strictly positive (Sylvester) iff the matrix is positive definite.
pub fn bareiss_positive_definite(a: &[Vec<i128>]) -> bool {
    let n = a.len();
    let mut m: Vec<Vec<Big>> = a.iter().map(|r| r.iter().map(|&x| Big::from_i128(x)).collect()).collect();
    let mut prev = Big::from_i128(1);
    for k in 0..n {
        let pivot = m[k][k].clone();
        if !pivot.is_positive() {
            return false;
        }
        for i in (k + 1)..n {
            for j in i..n {
                let v = pivot.mul(&m[i][j]).sub(&m[i][k].mul(&m[k][j])).div_exact(&prev);
                m[i][j] = v.clone();
                m[j][i] = v;
            }
        }
        prev = pivot;
    }
    true
}

pub fn big_selftest() {
    // deterministic pseudo-random checks of mul, add, sub and exact division against i128
    let mut s: u64 = 0x9E3779B97F4A7C15;
    let mut next = || {
        s ^= s << 13;
        s ^= s >> 7;
        s ^= s << 17;
        s
    };
    for _ in 0..20000 {
        let a = ((next() as i128) << 20) ^ (next() as i128 >> 5);
        let b = (next() as i128 >> 3) | 1;
        let a = a % (1i128 << 90);
        let b = b % (1i128 << 62);
        if b == 0 {
            continue;
        }
        let ba = Big::from_i128(a);
        let bb = Big::from_i128(b);
        let prod = ba.mul(&bb);
        assert_eq!(ba.add(&bb).to_i128(), Some(a + b));
        assert_eq!(ba.sub(&bb).to_i128(), Some(a - b));
        if let Some(pr) = a.checked_mul(b) {
            assert_eq!(prod.to_i128(), Some(pr));
        }
        // exact division of a product by each factor, larger than one limb for the divisor
        assert_eq!(prod.div_exact(&bb).to_i128(), Some(a));
        if a != 0 {
            assert_eq!(prod.div_exact(&ba).to_i128(), Some(b));
        }
    }
    // multi-limb: (x*y*z)/(x*y) = z with 5-limb operands
    let x = Big::from_i128((1i128 << 100) + 12345);
    let y = Big::from_i128((1i128 << 99) - 777);
    let z = Big::from_i128(-(1i128 << 98) - 31337);
    let xy = x.mul(&y);
    let xyz = xy.mul(&z);
    let q = xyz.div_exact(&xy);
    assert_eq!(q.to_i128(), z.to_i128());
    let w = xyz.mul(&x).div_exact(&x.mul(&z));
    assert_eq!(w.bits(), xy.bits());
}
