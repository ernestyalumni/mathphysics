//! YM-N38ir-opus: blind checks for the proof review of N38i (registration in
//! docs/plans/yang-mills-mass-gap/ledger/evidence/YM-N38ir-opus/). Standard library only.
//!
//!   invariance FEATURES STATES           V1 exact conjugation invariance
//!   charts FEATURES STATES               V2 rotation reduction and rational charts
//!   moments FEATURES STATES GRAM         V3 magnetic Gram and expanded polynomial, V4 tail
//!   estimate FEATURES STATES GRAM        V5 largest ratio found, V6 cost of the interval test
//!   cost FEATURES STATES GRAM            V6b estimated number of boxes of a complete run
//!   leaves FEATURES STATES GRAM COVER    step 2: recorded cover
use std::collections::{BinaryHeap, HashMap, HashSet};
use std::fs;

const T: f64 = 11949.0 / 5000.0;
const D: f64 = 7116.0 / 1e6;
const N: usize = 47;

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E3779B97F4A7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
        z ^ (z >> 31)
    }
    fn unit(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64
    }
    fn gauss(&mut self) -> f64 {
        (-2.0 * (1.0 - self.unit()).ln()).sqrt() * (2.0 * std::f64::consts::PI * self.unit()).cos()
    }
    fn quat(&mut self) -> [f64; 4] {
        norm4([self.gauss(), self.gauss(), self.gauss(), self.gauss()])
    }
}
fn norm4(q: [f64; 4]) -> [f64; 4] {
    let n = q.iter().map(|x| x * x).sum::<f64>().sqrt();
    q.map(|x| x / n)
}

// ------------------------------------------------------------------ inputs

struct Input {
    poly: Vec<Vec<([u8; 12], i64)>>,
    label: Vec<[usize; 6]>,
    norm: Vec<(i64, i64)>,
}

fn load(features: &str, states: &str) -> Input {
    let mut poly = vec![vec![]; N];
    for line in fs::read_to_string(features).unwrap().lines().skip(1) {
        let c: Vec<&str> = line.split(',').collect();
        assert_eq!(c[3], "0");
        let e: Vec<u8> = c[1].bytes().map(|b| b - b'0').collect();
        poly[c[0].parse::<usize>().unwrap()].push((e.try_into().unwrap(), c[2].parse().unwrap()));
    }
    let (mut label, mut norm) = (vec![], vec![]);
    for line in fs::read_to_string(states).unwrap().lines().skip(1) {
        let c: Vec<&str> = line.split(',').collect();
        let l: Vec<usize> = c[1].bytes().map(|b| (b - b'0') as usize).collect();
        label.push(l.try_into().unwrap());
        let f: Vec<i64> = c[2].split('/').map(|x| x.parse().unwrap()).collect();
        norm.push((f[0], *f.get(1).unwrap_or(&1)));
    }
    assert_eq!(label.len(), N);
    Input { poly, label, norm }
}

fn values(inp: &Input, q: &[[f64; 4]; 3]) -> Vec<f64> {
    let mut pw = [[1.0; 3]; 12];
    for c in 0..3 {
        for k in 0..4 {
            pw[4 * c + k] = [1.0, q[c][k], q[c][k] * q[c][k]];
        }
    }
    inp.poly.iter().map(|p| p.iter().map(|(e, c)| (0..12).fold(*c as f64, |a, i| if e[i] > 0 { a * pw[i][e[i] as usize] } else { a })).sum()).collect()
}

// ------------------------------------------------------------------ V1

fn v1(inp: &Input) {
    let mul = |x: &[i128; 4], y: &[i128; 4]| {
        [
            x[0] * y[0] - x[1] * y[1] - x[2] * y[2] - x[3] * y[3],
            x[0] * y[1] + x[1] * y[0] + x[2] * y[3] - x[3] * y[2],
            x[0] * y[2] - x[1] * y[3] + x[2] * y[0] + x[3] * y[1],
            x[0] * y[3] + x[1] * y[2] - x[2] * y[1] + x[3] * y[0],
        ]
    };
    let mut r = Rng(38);
    let mut small = |m: i128| -> [i128; 4] { std::array::from_fn(|_| (r.next() % (2 * m as u64 + 1)) as i128 - m) };
    let ev = |p: &Vec<([u8; 12], i64)>, q: &[[i128; 4]; 3]| -> i128 { p.iter().map(|(e, c)| (0..12).fold(*c as i128, |a, i| a * q[i / 4][i % 4].pow(e[i] as u32))).sum() };
    let (mut fail, mut zero, mut homog) = (0, 0, 0);
    for (p, l) in inp.poly.iter().zip(&inp.label) {
        for (e, _) in p {
            homog += (0..3).any(|c| e[4 * c..4 * c + 4].iter().map(|x| *x as usize).sum::<usize>() != l[3 + c]) as u32;
        }
    }
    for _ in 0..20000 {
        let q = [small(3), small(3), small(3)];
        let g = small(2);
        let n: i128 = g.iter().map(|x| x * x).sum();
        let gb = [g[0], -g[1], -g[2], -g[3]];
        let w = q.map(|x| mul(&mul(&g, &x), &gb));
        for (p, l) in inp.poly.iter().zip(&inp.label) {
            let a = ev(p, &q);
            fail += (ev(p, &w) != a * n.pow((l[3] + l[4] + l[5]) as u32)) as u32;
            zero += (a == 0) as u32;
        }
    }
    println!("V1 monomials with chord degree different from the rim label {homog}; invariance failures {fail} of {} (zero values {zero})", 20000 * N);
}

// ------------------------------------------------------------------ V2

/// Common proper rotation, then chart parameters: (mask, z) with z in the six root coordinates.
fn chart(q: &[[f64; 4]; 3]) -> (usize, [f64; 6]) {
    let v = |i: usize| [q[i][1], q[i][2], q[i][3]];
    let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let cross = |a: [f64; 3], b: [f64; 3]| [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
    let unit = |a: [f64; 3]| {
        let n = dot(a, a).sqrt();
        if n > 1e-14 { Some(a.map(|x| x / n)) } else { None }
    };
    let e1 = unit(v(0)).or(unit(v(1))).unwrap_or([1.0, 0.0, 0.0]);
    let w = v(1);
    let k = dot(w, e1);
    let any = if e1[0].abs() < 0.6 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
    let perp = |a: [f64; 3]| {
        let k = dot(a, e1);
        [a[0] - k * e1[0], a[1] - k * e1[1], a[2] - k * e1[2]]
    };
    let e2 = unit([w[0] - k * e1[0], w[1] - k * e1[1], w[2] - k * e1[2]]).or(unit(perp(any))).unwrap();
    let e3 = cross(e1, e2);
    let r = |i: usize| [dot(v(i), e1), dot(v(i), e2), dot(v(i), e3)];
    let (a, b, c) = (r(0), r(1), r(2));
    let mut mask = 0;
    for i in 0..3 {
        if q[i][0] < 0.0 {
            mask |= 1 << i;
        }
    }
    let s = |i: usize| 1.0 + q[i][0].abs();
    (mask, [a[0] / s(0), b[0] / s(1), b[1] / s(1), c[0] / s(2), c[1] / s(2), c[2] / s(2)])
}
fn image_point(mask: usize, z: &[f64; 6]) -> [[f64; 4]; 3] {
    let f = |i: usize, w: [f64; 3]| {
        let n = w[0] * w[0] + w[1] * w[1] + w[2] * w[2];
        let s = if mask >> i & 1 == 1 { -1.0 } else { 1.0 };
        [s * (1.0 - n) / (1.0 + n), 2.0 * w[0] / (1.0 + n), 2.0 * w[1] / (1.0 + n), 2.0 * w[2] / (1.0 + n)]
    };
    [f(0, [z[0], 0.0, 0.0]), f(1, [z[1], z[2], 0.0]), f(2, [z[3], z[4], z[5]])]
}

fn v2(inp: &Input) {
    let mut r = Rng(1);
    let (mut worst, mut outside, mut seen) = (0f64, 0, [0u32; 8]);
    let total = 60000;
    for it in 0..total {
        let mut q = [r.quat(), r.quat(), r.quat()];
        let sg = if r.next() & 1 == 0 { 1.0 } else { -1.0 };
        match it % 6 {
            1 => q[0] = [sg, 0.0, 0.0, 0.0],
            2 => {
                // second collinear with the first
                let k = r.gauss();
                q[1] = norm4([r.gauss(), k * q[0][1], k * q[0][2], k * q[0][3]]);
            }
            3 => {
                q[0] = [sg, 0.0, 0.0, 0.0];
                q[1] = [-sg, 0.0, 0.0, 0.0];
            }
            4 => q[(it / 6 % 3) as usize][0] = 0.0,
            5 => {
                // coplanar imaginary parts
                let (a, b) = (r.gauss(), r.gauss());
                q[2] = norm4([r.gauss(), a * q[0][1] + b * q[1][1], a * q[0][2] + b * q[1][2], a * q[0][3] + b * q[1][3]]);
            }
            _ => {}
        }
        let q = q.map(norm4);
        let (mask, z) = chart(&q);
        seen[mask] += 1;
        let t = 1e-12;
        let ok = z[0] >= -t && z[0] <= 1.0 + t && z[1].abs() <= 1.0 + t && z[2] >= -t && z[1] * z[1] + z[2] * z[2] <= 1.0 + t && z[3..].iter().map(|x| x * x).sum::<f64>() <= 1.0 + t;
        outside += !ok as u32;
        let (a, b) = (values(inp, &q), values(inp, &image_point(mask, &z)));
        worst = a.iter().zip(&b).fold(worst, |w, (x, y)| w.max((x - y).abs()));
    }
    println!("V2 triples {total}, charts used {seen:?}, parameters outside the root {outside}, largest feature difference {worst:.2e}");
}

// ------------------------------------------------------------------ model in double precision

fn bessel_ratio(n: usize) -> f64 {
    let x = T / 2.0;
    let s = |n: usize| {
        let mut t = (1..=n + 1).fold(1.0, |a, k| if k <= n { a * x / k as f64 } else { a / k as f64 });
        let mut sum = 0.0;
        for k in 1..60 {
            sum += t;
            t *= x * x / (k as f64 * (k + n + 1) as f64);
        }
        sum
    };
    s(n) / s(0)
}

/// Unnormalized one-chord moment int q^a exp(s q0) dHaar, by the power series in s.
fn chord_moment(a: [u32; 4], s: f64) -> f64 {
    if a[1] % 2 + a[2] % 2 + a[3] % 2 > 0 {
        return 0.0;
    }
    let (mut sum, mut pre) = (0.0, 1.0);
    for k in 0..80u32 {
        let e = [a[0] + k, a[1], a[2], a[3]];
        if e[0] % 2 == 0 {
            // Haar moment: product of (e_i - 1)!! over 4 * 6 * ... * (2 + |e|)
            let mut m = 1.0;
            let mut den = 4.0;
            for x in e {
                let mut o = 1;
                while o < x {
                    m *= o as f64 / den;
                    den += 2.0;
                    o += 2;
                }
            }
            sum += pre * m;
        }
        pre *= s / (k + 1) as f64;
    }
    sum
}

struct Model {
    c: Vec<f64>,
    m: Vec<f64>,
    sigma: Vec<Vec<f64>>,
}

fn model(inp: &Input, gram: &[Vec<f64>]) -> Model {
    let c = (0..N).map(|i| (0..6).fold(inp.norm[i].1 as f64 / inp.norm[i].0 as f64, |a, e| a * bessel_ratio(inp.label[i][e]).powi(if e < 3 { 1 } else { 2 }))).collect();
    let m = gram[0].clone();
    let sigma = (0..N).map(|i| (0..N).map(|j| gram[i][j] - m[i] * m[j]).collect()).collect();
    Model { c, m, sigma }
}

/// (u, V) at a row.
fn row(md: &Model, f: &[f64]) -> (f64, f64) {
    let v: Vec<f64> = (0..N).map(|i| md.c[i] * f[i]).collect();
    let u = (0..N).map(|i| v[i] * md.m[i]).sum();
    let var = (1..N).map(|i| v[i] * (1..N).map(|j| md.sigma[i][j] * v[j]).sum::<f64>()).sum();
    (u, var)
}

fn own_gram(inp: &Input) -> (Vec<Vec<f64>>, Vec<Vec<f64>>) {
    let mut tab: HashMap<[u32; 4], f64> = HashMap::new();
    let z = chord_moment([0; 4], T);
    let mut g = vec![vec![0.0; N]; N];
    let mut ab = vec![vec![0.0; N]; N];
    for i in 0..N {
        for j in i..N {
            for (e, a) in &inp.poly[i] {
                for (f, b) in &inp.poly[j] {
                    let mut p = (*a * *b) as f64;
                    for c in 0..3 {
                        let k: [u32; 4] = std::array::from_fn(|t| (e[4 * c + t] + f[4 * c + t]) as u32);
                        p *= *tab.entry(k).or_insert_with(|| chord_moment(k, T) / z);
                        if p == 0.0 {
                            break;
                        }
                    }
                    g[i][j] += p;
                    ab[i][j] += p.abs();
                }
            }
            g[j][i] = g[i][j];
            ab[j][i] = ab[i][j];
        }
    }
    (g, ab)
}

// ------------------------------------------------------------------ intervals (unconditional outward steps)

#[derive(Clone, Copy, Debug)]
struct I(f64, f64);
const O: I = I(0.0, 0.0);
impl I {
    fn zero(self) -> bool {
        self.0 == 0.0 && self.1 == 0.0
    }
    fn parse(s: &str) -> I {
        let one = |t: &str| {
            let x: f64 = t.parse().unwrap();
            if x.abs() < 9e15 { I(x, x) } else { I(x.next_down(), x.next_up()) }
        };
        match s.split_once('/') {
            Some((a, b)) => one(a) / one(b),
            None => one(s),
        }
    }
    fn scale(self, k: i64) -> I {
        if k == 1 { self } else { self * I(k as f64, k as f64) }
    }
}
impl std::ops::Add for I {
    type Output = I;
    fn add(self, o: I) -> I {
        if self.zero() {
            return o;
        }
        if o.zero() {
            return self;
        }
        I((self.0 + o.0).next_down(), (self.1 + o.1).next_up())
    }
}
impl std::ops::Sub for I {
    type Output = I;
    fn sub(self, o: I) -> I {
        self + I(-o.1, -o.0)
    }
}
impl std::ops::Mul for I {
    type Output = I;
    fn mul(self, o: I) -> I {
        if self.zero() || o.zero() {
            return O;
        }
        let p = [self.0 * o.0, self.0 * o.1, self.1 * o.0, self.1 * o.1];
        I(p.iter().fold(f64::INFINITY, |a, b| a.min(*b)).next_down(), p.iter().fold(f64::NEG_INFINITY, |a, b| a.max(*b)).next_up())
    }
}
impl std::ops::Div for I {
    type Output = I;
    fn div(self, o: I) -> I {
        assert!(o.0 > 0.0);
        if self.zero() { O } else { self * I((1.0 / o.1).next_down(), (1.0 / o.0).next_up()) }
    }
}

fn load_gram(path: &str) -> Vec<Vec<I>> {
    let mut g = vec![vec![O; N]; N];
    let mut n = 0;
    for line in fs::read_to_string(path).unwrap().lines().skip(1) {
        let c: Vec<&str> = line.split(',').collect();
        if c[0] != "11949/5000" {
            continue;
        }
        let (i, j): (usize, usize) = (c[1].parse().unwrap(), c[2].parse().unwrap());
        let v = I(I::parse(c[3]).0, I::parse(c[4]).1);
        g[i][j] = v;
        g[j][i] = v;
        n += 1;
    }
    assert_eq!(n, 1128);
    g
}

/// Bessel ratio a_n as an interval, with a geometric remainder.
fn bessel_iv(n: usize) -> I {
    let p = |k: f64| I(k, k);
    let x = I::parse("11949/10000");
    let x2 = x * x;
    let s = |n: usize| {
        let mut t = p(1.0);
        for k in 1..=n {
            t = t * x / p(k as f64);
        }
        t = t / p((n + 1) as f64);
        let mut sum = t;
        for k in 1..40 {
            t = t * x2 / p((k * (k + n + 1)) as f64);
            sum = sum + t;
        }
        I(sum.0, (sum + t).1) // later ratios are below 1/2, so the remainder is below the last term
    };
    if n == 0 { p(1.0) } else { s(n) / s(0) }
}

type Sparse = Vec<([u8; 9], I)>;
const KEEP: [usize; 9] = [0, 1, 4, 5, 6, 8, 9, 10, 11];
const GROUP: [&[usize]; 3] = [&[0, 1], &[2, 3, 4], &[5, 6, 7, 8]];

/// P = (u-4d)^2 - 8V on the reduced domain, and the form with squares of the last coordinates removed.
fn expand(inp: &Input, g: &[Vec<I>]) -> (Sparse, Sparse) {
    let a: Vec<I> = (0..3).map(bessel_iv).collect();
    let c: Vec<I> = (0..N)
        .map(|i| {
            let mut v = I(inp.norm[i].1 as f64, inp.norm[i].1 as f64) / I(inp.norm[i].0 as f64, inp.norm[i].0 as f64);
            for e in 0..6 {
                for _ in 0..if e < 3 { 1 } else { 2 } {
                    if inp.label[i][e] > 0 {
                        v = v * a[inp.label[i][e]];
                    }
                }
            }
            if i == 0 { I(1.0, 1.0) } else { v }
        })
        .collect();
    let four_d = I(28464.0, 28464.0) / I(1e6, 1e6);
    let lin: Vec<I> = (0..N).map(|i| if i == 0 { I(1.0, 1.0) - four_d } else { c[i] * g[0][i] }).collect();
    let res: Vec<HashMap<[u8; 9], i64>> = inp
        .poly
        .iter()
        .map(|p| {
            let mut m = HashMap::new();
            for (e, k) in p {
                if e[2] + e[3] + e[7] == 0 {
                    *m.entry(KEEP.map(|i| e[i])).or_insert(0) += k;
                }
            }
            m
        })
        .collect();
    let mut acc: HashMap<[u8; 9], I> = HashMap::new();
    for i in 0..N {
        for j in i..N {
            let mut v = lin[i] * lin[j];
            if i > 0 {
                v = v - (c[i] * c[j] * (g[i][j] - g[0][i] * g[0][j])).scale(8);
            }
            let v = v.scale(if i == j { 1 } else { 2 });
            let mut m: HashMap<[u8; 9], i64> = HashMap::new();
            for (e, x) in &res[i] {
                for (f, y) in &res[j] {
                    *m.entry(std::array::from_fn(|k| e[k] + f[k])).or_insert(0) += x * y;
                }
            }
            for (e, k) in m {
                if k != 0 {
                    let t = acc.entry(e).or_insert(O);
                    *t = *t + v.scale(k);
                }
            }
        }
    }
    let mut red = acc.clone();
    for g in GROUP {
        let last = *g.last().unwrap();
        loop {
            let hit: Vec<[u8; 9]> = red.keys().filter(|e| e[last] >= 2).copied().collect();
            if hit.is_empty() {
                break;
            }
            for e in hit {
                let v = red.remove(&e).unwrap();
                let mut b = e;
                b[last] -= 2;
                let t = red.entry(b).or_insert(O);
                *t = *t + v;
                for &k in &g[..g.len() - 1] {
                    let mut f = b;
                    f[k] += 2;
                    let t = red.entry(f).or_insert(O);
                    *t = *t - v;
                }
            }
        }
    }
    let sorted = |m: HashMap<[u8; 9], I>| {
        let mut v: Sparse = m.into_iter().collect();
        v.sort_by_key(|x| x.0);
        v
    };
    (sorted(acc), sorted(red))
}

fn at(p: &Sparse, x: &[f64; 9]) -> f64 {
    p.iter().map(|(e, c)| (0..9).fold(0.5 * (c.0 + c.1), |a, i| a * x[i].powi(e[i] as i32))).sum()
}

// ------------------------------------------------------------------ registered box test

type Cell = [(f64, f64); 6];
const ROOT: Cell = [(0.0, 1.0), (-1.0, 1.0), (0.0, 1.0), (-1.0, 1.0), (-1.0, 1.0), (-1.0, 1.0)];

fn square(a: (f64, f64)) -> (f64, f64) {
    let (x, y) = (a.0 * a.0, a.1 * a.1);
    (if a.0 <= 0.0 && a.1 >= 0.0 { 0.0 } else { x.min(y) }, x.max(y))
}
/// Coordinate enclosures, or None if a whole group lies outside its unit ball. The cell endpoints are short
/// dyadics, so squares and their sums are exact in double precision.
fn image(mask: usize, b: &Cell) -> Option<[I; 9]> {
    let mut out = vec![];
    let mut o = 0;
    for (g, n) in [1usize, 2, 3].into_iter().enumerate() {
        let z = &b[o..o + n];
        o += n;
        let lo: f64 = z.iter().map(|x| square(*x).0).sum();
        let hi: f64 = z.iter().map(|x| square(*x).1).sum();
        if lo > 1.0 {
            return None;
        }
        let one = I(1.0, 1.0);
        let end = |n: f64| (one - I(n, n)) / (one + I(n, n));
        let mut q0 = I(end(hi).0.max(-1.0), end(lo).1.min(1.0));
        if mask >> g & 1 == 1 {
            q0 = I(-q0.1, -q0.0);
        }
        out.push(q0);
        for x in z {
            let v = I(2.0 * x.0, 2.0 * x.1) / (one + I(lo, hi));
            out.push(I(v.0.max(-1.0), v.1.min(1.0)));
        }
    }
    Some(out.try_into().unwrap())
}
fn lower(p: &Sparse, x: &[I; 9]) -> f64 {
    let mut pw = [[I(1.0, 1.0); 5]; 9];
    for i in 0..9 {
        for k in 1..5 {
            pw[i][k] = if k % 2 == 1 {
                let t = |v: f64| (1..k).fold(I(v, v), |a, _| a * I(v, v));
                I(t(x[i].0).0, t(x[i].1).1)
            } else {
                let s = square((x[i].0, x[i].1));
                let s = I(if s.0 == 0.0 { 0.0 } else { s.0.next_down() }, s.1.next_up());
                if k == 2 { s } else { I(if s.0 == 0.0 { 0.0 } else { (s.0 * s.0).next_down() }, (s.1 * s.1).next_up()) }
            };
        }
    }
    let mut sum = 0.0;
    for (e, c) in p {
        let mut v = *c;
        for i in 0..9 {
            if e[i] > 0 {
                v = v * pw[i][e[i] as usize];
            }
        }
        sum = (sum + v.0).next_down();
    }
    sum
}
fn split(b: &Cell) -> (Cell, Cell) {
    let k = (0..6).fold(0, |k, i| if b[i].1 - b[i].0 > b[k].1 - b[k].0 { i } else { k });
    let m = 0.5 * (b[k].0 + b[k].1);
    let (mut l, mut r) = (*b, *b);
    l[k].1 = m;
    r[k].0 = m;
    (l, r)
}

// ------------------------------------------------------------------ V3 - V6

fn mid(g: &[Vec<I>]) -> Vec<Vec<f64>> {
    g.iter().map(|r| r.iter().map(|x| 0.5 * (x.0 + x.1)).collect()).collect()
}
fn restrict(q: &[[f64; 4]; 3]) -> [f64; 9] {
    [q[0][0], q[0][1], q[1][0], q[1][1], q[1][2], q[2][0], q[2][1], q[2][2], q[2][3]]
}

fn v34(inp: &Input, gram: &str) {
    let g = load_gram(gram);
    let gm = mid(&g);
    let (own, ab) = own_gram(inp);
    let mut worst = 0f64;
    for i in 0..N {
        for j in 0..N {
            worst = worst.max((own[i][j] - gm[i][j]).abs() / ab[i][j].max(1e-300));
        }
    }
    println!("V3 own Gram against gram.csv: largest difference / absolute sum {worst:.2e}");
    let md = model(inp, &gm);
    let (raw, red) = expand(inp, &g);
    let mut r = Rng(5);
    let (mut a, mut b) = (0f64, 0f64);
    for _ in 0..2000 {
        let (mask, z) = chart(&[r.quat(), r.quat(), r.quat()]);
        let q = image_point(mask, &z);
        let (u, v) = row(&md, &values(inp, &q));
        let p = (u - 4.0 * D).powi(2) - 8.0 * v;
        a = a.max((at(&raw, &restrict(&q)) - p).abs());
        b = b.max((at(&red, &restrict(&q)) - p).abs());
    }
    println!("V3 expanded polynomial: raw {} terms, reduced {} terms; largest difference from (u-4d)^2-8V: {a:.2e}, {b:.2e}", raw.len(), red.len());
    // V4: omitted labels, squared coefficients times squared feature bounds
    let edges = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)];
    let len = [2, 2, 2, 4, 4, 4]; // exponent of a_n in C^2
    let an: Vec<f64> = (0..8).map(bessel_ratio).collect();
    let trees: Vec<[usize; 3]> = (0..6)
        .flat_map(|a| (a + 1..6).flat_map(move |b| (b + 1..6).map(move |c| [a, b, c])))
        .filter(|t| t.iter().flat_map(|&e| [edges[e].0, edges[e].1]).collect::<HashSet<_>>().len() == 4)
        .collect();
    let (mut kept, mut small, mut inside, mut through5) = (0, 0, 0.0, 0);
    for code in 0..8usize.pow(6) {
        let s: [usize; 6] = std::array::from_fn(|i| code / 8usize.pow(i as u32) % 8);
        let ok = (0..4).all(|v| {
            let t: Vec<usize> = (0..6).filter(|&e| edges[e].0 == v || edges[e].1 == v).map(|e| s[e]).collect();
            let sum: usize = t.iter().sum();
            sum % 2 == 0 && 2 * t.iter().max().unwrap() <= sum
        });
        if !ok {
            continue;
        }
        kept += 1;
        through5 += (*s.iter().max().unwrap() <= 5) as u32;
        if *s.iter().max().unwrap() <= 2 {
            small += 1;
            continue;
        }
        let all: f64 = s.iter().map(|n| (n + 1) as f64).product();
        let tree = trees.iter().map(|t| (0..6).filter(|e| !t.contains(e)).map(|e| (s[e] + 1) as f64).product::<f64>()).fold(f64::INFINITY, f64::min);
        inside += all.min(tree * tree) * (0..6).map(|e| an[s[e]].powi(len[e])).product::<f64>();
    }
    let x = T / 2.0;
    let first = x.powi(8) / (1..=9).map(|k| k as f64).product::<f64>();
    let tail = |p: i32| 9.0 * first.powi(p) / (1.0 - 10.0 / 9.0 * (x / 10.0).powi(p));
    let full = |p: i32| (0..8).map(|n| (n + 1) as f64 * an[n].powi(p)).sum::<f64>() + tail(p);
    let union = 3.0 * tail(2) * full(2).powi(2) * full(4).powi(3) + 3.0 * tail(4) * full(2).powi(3) * full(4).powi(2);
    let z = chord_moment([0; 4], T);
    let winf = (3.0 * T).exp() / z.powi(3);
    let delta = (winf * (inside + union)).sqrt();
    println!("V4 trees {}, labelings through 7: {kept}, through 5: {through5}, through 2: {small}; ||w|| = {winf:.6}; tail delta = {delta:.12} against d = {D}; below: {}", trees.len(), delta < D);
}

fn v56(inp: &Input, gram: &str) {
    let g = load_gram(gram);
    let md = model(inp, &mid(&g));
    let mut r = Rng(20261221);
    let score = |q: &[[f64; 4]; 3]| {
        let (u, v) = row(&md, &values(inp, q));
        (v / (u - 4.0 * D).powi(2), u, v)
    };
    let (mut best, mut negative, mut least_u): (Vec<(f64, [[f64; 4]; 3])>, u32, f64) = (vec![], 0, f64::INFINITY);
    let (mut sum_u, total) = (0.0, 300000);
    for _ in 0..total {
        let q = [r.quat(), r.quat(), r.quat()];
        let (e, u, v) = score(&q);
        negative += ((u - 4.0 * D).powi(2) - 8.0 * v < 0.0) as u32;
        least_u = least_u.min(u);
        sum_u += u;
        best.push((e, q));
        if best.len() > 4000 {
            best.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap());
            best.truncate(40);
        }
    }
    best.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap());
    best.truncate(40);
    for m in 0..8 {
        best.push((0.0, std::array::from_fn(|k| [if m >> k & 1 == 1 { -1.0 } else { 1.0 }, 0.0, 0.0, 0.0])));
    }
    println!("V5 random rows {total}: P < 0 at {negative}; largest V/(u-4d)^2 {:.6}; least u {least_u:.6}; mean of u {:.5}", best[0].0, sum_u / total as f64);
    for (e, q) in best.iter_mut() {
        *e = score(q).0;
        let mut step = 0.3;
        for _ in 0..4000 {
            let t = q.map(|x| norm4(std::array::from_fn(|k| x[k] + step * r.gauss())));
            let s = score(&t).0;
            if s > *e {
                *e = s;
                *q = t;
            } else {
                step = (step * 0.985f64).max(1e-6);
            }
        }
    }
    let central: Vec<String> = best[40..].iter().map(|b| format!("{:.5}", b.0)).collect();
    best.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap());
    let (e, q) = &best[0];
    let (_, u, v) = score(q);
    println!("V5 after climbing: largest V/(u-4d)^2 {e:.8} (threshold .125), P there {:.6}, u {u:.6}, at q = {q:.4?}", (u - 4.0 * D).powi(2) - 8.0 * v);
    println!("   from the eight central rows: {central:?}; 40th value {:.6}", best[39].0);
    // least P itself, by the same climbing
    let mut low = (f64::INFINITY, best[0].1);
    for s in 0..40 {
        let mut q = if s < 8 { std::array::from_fn(|k| [if s >> k & 1 == 1 { -1.0 } else { 1.0 }, 0.0, 0.0, 0.0]) } else { [r.quat(), r.quat(), r.quat()] };
        let p = |q: &[[f64; 4]; 3]| {
            let (_, u, v) = score(q);
            (u - 4.0 * D).powi(2) - 8.0 * v
        };
        let (mut e, mut step) = (p(&q), 0.3);
        for _ in 0..4000 {
            let t = q.map(|x| norm4(std::array::from_fn(|k| x[k] + step * r.gauss())));
            let s = p(&t);
            if s < e {
                e = s;
                q = t;
            } else {
                step = (step * 0.985f64).max(1e-6);
            }
        }
        if e < low.0 {
            low = (e, q);
        }
    }
    println!("V5 least P found {:.8} at q = {:.4?}", low.0, low.1);
    // V6
    let (raw, red) = expand(inp, &g);
    let size = |p: &Sparse| p.iter().map(|(_, c)| c.0.abs().max(c.1.abs())).sum::<f64>();
    println!("V6 sum of absolute coefficients: raw {:.3}, reduced {:.3}", size(&raw), size(&red));
    for k in 0..7 {
        let h = 2f64.powi(-k);
        let (mut pass, mut seen, mut ext) = (0u32, 0u32, 0u32);
        let samples = 2000;
        for _ in 0..samples {
            let mask = (r.next() % 8) as usize;
            let b: Cell = std::array::from_fn(|i| {
                let n = ((ROOT[i].1 - ROOT[i].0) / h) as u64;
                let lo = ROOT[i].0 + h * (r.next() % n) as f64;
                (lo, lo + h)
            });
            match image(mask, &b) {
                None => ext += 1,
                Some(x) => {
                    seen += 1;
                    pass += (lower(&raw, &x).max(lower(&red, &x)) >= 0.0) as u32;
                }
            }
        }
        let cells = 8.0 * ROOT.iter().map(|r| (r.1 - r.0) / h).product::<f64>();
        println!("V6 width 2^-{k}: cells {cells:.3e}, exterior {:.3}, pass fraction of the rest {:.4}", ext as f64 / samples as f64, pass as f64 / seen as f64);
    }
}

/// Addendum A1: Knuth estimate of the number of boxes processed by a complete run of the registered rule.
fn v6b(inp: &Input, gram: &str) {
    let (raw, red) = expand(inp, &load_gram(gram));
    let mut r = Rng(1975);
    let walks = 20000;
    let (mut sum, mut sq, mut deepest) = (0.0, 0.0, 0);
    let (mut level, mut done) = (vec![0.0; 80], vec![0.0; 80]);
    for _ in 0..walks {
        let mask = (r.next() % 8) as usize;
        let (mut b, mut depth, mut x) = (ROOT, 0usize, 0.0);
        loop {
            let w = 8.0 * 2f64.powi(depth as i32);
            x += w;
            level[depth] += w / walks as f64;
            let ok = image(mask, &b).is_none_or(|c| lower(&raw, &c).max(lower(&red, &c)) >= 0.0);
            if ok || depth == 79 {
                done[depth] += w / walks as f64;
                break;
            }
            let (p, q) = split(&b);
            b = if r.next() & 1 == 0 { p } else { q };
            depth += 1;
            deepest = deepest.max(depth);
        }
        sum += x;
        sq += x * x;
    }
    let mean = sum / walks as f64;
    let err = ((sq / walks as f64 - mean * mean) / walks as f64).sqrt();
    println!("V6b walks {walks}: estimated boxes processed by a complete run {mean:.0} +- {err:.0}; deepest walk {deepest}");
    for d in 0..=deepest {
        println!("   depth {d}: boxes {:.0}, closed {:.0}", level[d], done[d]);
    }
}

// ------------------------------------------------------------------ step 2

/// Reads [[mask,"path",...],...] after "key": in compact JSON.
fn entries(text: &str, key: &str) -> Vec<(usize, String, Option<f64>)> {
    let start = text.find(&format!("\"{key}\":[")).unwrap() + key.len() + 4;
    let body = &text[start..];
    let mut out = vec![];
    if body.starts_with(']') {
        return out;
    }
    let end = body.find("]]").unwrap();
    for item in body[1..end].split("],[") {
        let f: Vec<&str> = item.split(',').collect();
        let third = f.get(2).map(|x| x.parse::<f64>().unwrap() / 2f64.powi(80));
        out.push((f[0].parse().unwrap(), f[1].trim_matches('"').to_string(), third));
    }
    out
}
fn number(text: &str, key: &str) -> usize {
    let s = text.find(&format!("\"{key}\":")).unwrap() + key.len() + 3;
    text[s..].chars().take_while(|c| c.is_ascii_digit()).collect::<String>().parse().unwrap()
}

fn leaves(inp: &Input, gram: &str, cover: &str) {
    let g = load_gram(gram);
    let (raw, red) = expand(inp, &g);
    let text = fs::read_to_string(cover).unwrap();
    let status = if text.contains("\"status\":\"PASS\"") { "PASS" } else { "UNRESOLVED" };
    let lists = ["passed", "exterior", "depth_stop", "pending"].map(|k| entries(&text, k));
    println!("recorded status {status}, processed {}, cap {}, depth cap {}, lists {:?}", number(&text, "processed"), number(&text, "cap"), number(&text, "depth_cap"), lists.iter().map(|l| l.len()).collect::<Vec<_>>());
    // partition: no leaf is a prefix of another, and the volumes add to one in each chart
    let mut volume = [0u128; 8];
    let mut all: HashSet<(usize, String)> = HashSet::new();
    let mut repeated = 0;
    for l in &lists {
        for (m, p, _) in l {
            volume[*m] += 1u128 << (100 - p.len());
            repeated += !all.insert((*m, p.clone())) as u32;
        }
    }
    let nested = all.iter().filter(|(m, p)| (0..p.len()).any(|k| all.contains(&(*m, p[..k].to_string())))).count();
    println!("partition: repeated {repeated}, nested {nested}, complete charts {}", volume.iter().filter(|v| **v == 1u128 << 100).count());
    let cell = |p: &str| p.bytes().fold(ROOT, |b, c| if c == b'0' { split(&b).0 } else { split(&b).1 });
    let wrong_ext = lists[1].iter().filter(|(m, p, _)| image(*m, &cell(p)).is_some()).count();
    let (mut bad, mut tight, mut least, mut gap) = (0, 0, f64::INFINITY, 0f64);
    for (m, p, rec) in &lists[0] {
        match image(*m, &cell(p)) {
            None => bad += 1,
            Some(x) => {
                let v = lower(&raw, &x).max(lower(&red, &x));
                least = least.min(v);
                gap = gap.max((v - rec.unwrap()).abs());
                if v < -1e-9 {
                    bad += 1;
                } else if v < 0.0 {
                    tight += 1;
                }
            }
        }
    }
    println!("exterior boxes that are not exterior {wrong_ext}; passed boxes my evaluator rejects {bad}, within 1e-9 of zero {tight}; least lower bound {least:.6e}; largest difference from the recorded bound {gap:.2e}");
    // replay of the registered order: largest width first, then first in, first out
    let set = |k: usize| lists[k].iter().map(|(m, p, _)| (*m, p.clone())).collect::<HashSet<_>>();
    let (pass, ext, stop, pend) = (set(0), set(1), set(2), set(3));
    let width = |b: &Cell| b.iter().map(|x| x.1 - x.0).fold(0.0, f64::max);
    let mut heap = BinaryHeap::new();
    let mut store: Vec<(usize, String, Cell)> = vec![];
    let push = |heap: &mut BinaryHeap<(u64, std::cmp::Reverse<usize>)>, store: &mut Vec<(usize, String, Cell)>, m: usize, p: String, b: Cell| {
        heap.push(((width(&b) * 2f64.powi(40)) as u64, std::cmp::Reverse(store.len())));
        store.push((m, p, b));
    };
    for m in 0..8 {
        push(&mut heap, &mut store, m, String::new(), ROOT);
    }
    let (mut count, mut missed, mut split_but_passes) = (0, 0, 0);
    while count < number(&text, "processed") {
        let Some((_, std::cmp::Reverse(i))) = heap.pop() else { break };
        count += 1;
        let (m, p, b) = store[i].clone();
        let key = (m, p.clone());
        if pass.contains(&key) || ext.contains(&key) || stop.contains(&key) {
            continue;
        }
        if pend.contains(&key) {
            missed += 1;
            continue;
        }
        match image(m, &b) {
            None => split_but_passes += 1,
            Some(x) => split_but_passes += (lower(&raw, &x).max(lower(&red, &x)) > 1e-9) as u32,
        }
        let (l, r) = split(&b);
        push(&mut heap, &mut store, m, p.clone() + "0", l);
        push(&mut heap, &mut store, m, p + "1", r);
    }
    let left: HashSet<(usize, String)> = heap.into_iter().map(|(_, std::cmp::Reverse(i))| (store[i].0, store[i].1.clone())).collect();
    println!("replay: processed {count}, processed boxes recorded as pending {missed}, split boxes my evaluator accepts {split_but_passes}, pending set equal {}", left == pend);
    let expected = if pend.is_empty() && stop.is_empty() { "PASS" } else { "UNRESOLVED" };
    println!("status by the registered rule: {expected}; agrees: {}", expected == status);
    let vol = |k: usize| lists[k].iter().map(|(_, p, _)| 0.5f64.powi(p.len() as i32)).sum::<f64>() / 8.0;
    println!("parameter volume fractions: passed {:.5}, exterior {:.5}, pending {:.5}", vol(0), vol(1), vol(3));
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    if a.len() < 4 {
        eprintln!("usage: ym_n38ir_review invariance|charts FEATURES STATES | moments|estimate FEATURES STATES GRAM | leaves FEATURES STATES GRAM COVER");
        return;
    }
    let inp = load(&a[2], &a[3]);
    match a[1].as_str() {
        "invariance" => v1(&inp),
        "charts" => v2(&inp),
        "moments" => v34(&inp, &a[4]),
        "estimate" => v56(&inp, &a[4]),
        "cost" => v6b(&inp, &a[4]),
        "leaves" => leaves(&inp, &a[4], &a[5]),
        _ => eprintln!("unknown mode"),
    }
}
