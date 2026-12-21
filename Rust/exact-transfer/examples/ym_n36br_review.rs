//! YM-N36br-opus: checks R1-R7 for the review of N36b (registration in
//! docs/plans/yang-mills-mass-gap/ledger/evidence/YM-N36br-opus/). Standard library only.
//!
//!   moments ORACLE      R1  cubature on the generated binary icosahedral group mod a fresh prime
//!   guard ORACLE        R2  unprimed against primed matrices; mutations of the guard column
//!   hyper               R3  hyperplane lemma on random instances
//!   ops                 R4  the author's directed operations and certify_pd against exact integers
//!   reader ORACLE       R5  independent interval reader at the selected pins
//!   cover ORACLE        R6  breadth-first cover at eta = 0
//!   cover-small ORACLE  R6b the same at beta = 1/2, q0 = 1e-6 and 1e-8
//!   nodal JOBS GPU_CSV  R7  kernel B enclosed with an interval for sqrt 5
//!   nonfinite           R4b certify_pd on NaN and infinite entries
//!
//! Only R4 and R4b use the author's arithmetic. R1-R3 and R5-R7 share no code with it.
#[path = "support/ym_n36b_common.rs"]
mod author;

use std::collections::{HashMap, HashSet, VecDeque};
use std::fs;

const NF: usize = 8;
const LEN: [u32; NF] = [0, 4, 4, 6, 4, 6, 6, 6];
const PT: [(usize, usize); 2] = [(9, 3), (18, 6)];
const LADDER: [f64; 8] = [1e-8, 1e-6, 1e-4, 1e-3, 1e-2, 1e-1, 0.5, 0.9];

// ------------------------------------------------------------------ 600-cell by group closure

/// Quaternion with coordinates (a + b phi)/2, a and b integers.
type Ico = [(i64, i64); 4];

fn ico_mul(x: &Ico, y: &Ico) -> Ico {
    let m = |p: (i64, i64), q: (i64, i64)| (p.0 * q.0 + p.1 * q.1, p.0 * q.1 + p.1 * q.0 + p.1 * q.1);
    let s = |t: [((i64, i64), i64); 4]| {
        let (a, b) = t.iter().fold((0, 0), |acc, (v, g)| (acc.0 + g * v.0, acc.1 + g * v.1));
        assert!(a % 2 == 0 && b % 2 == 0, "not an icosian");
        (a / 2, b / 2)
    };
    [
        s([(m(x[0], y[0]), 1), (m(x[1], y[1]), -1), (m(x[2], y[2]), -1), (m(x[3], y[3]), -1)]),
        s([(m(x[0], y[1]), 1), (m(x[1], y[0]), 1), (m(x[2], y[3]), 1), (m(x[3], y[2]), -1)]),
        s([(m(x[0], y[2]), 1), (m(x[1], y[3]), -1), (m(x[2], y[0]), 1), (m(x[3], y[1]), 1)]),
        s([(m(x[0], y[3]), 1), (m(x[1], y[2]), 1), (m(x[2], y[1]), -1), (m(x[3], y[0]), 1)]),
    ]
}

fn icosians() -> Vec<Ico> {
    let gens: [Ico; 2] = [[(1, 0); 4], [(0, 1), (1, 0), (-1, 1), (0, 0)]];
    let one: Ico = [(2, 0), (0, 0), (0, 0), (0, 0)];
    let mut seen: HashSet<Ico> = HashSet::from([one]);
    let mut list = vec![one];
    let mut k = 0;
    while k < list.len() {
        for g in &gens {
            let y = ico_mul(&list[k], g);
            if seen.insert(y) {
                list.push(y);
            }
        }
        k += 1;
        assert!(list.len() <= 120, "closure larger than the binary icosahedral group");
    }
    assert_eq!(list.len(), 120);
    list
}

// ------------------------------------------------------------------ modular check (R1)

const P: u64 = 2147483399;

fn pw(mut a: u64, mut e: u64) -> u64 {
    let mut r = 1;
    a %= P;
    while e > 0 {
        if e & 1 == 1 {
            r = r * a % P;
        }
        a = a * a % P;
        e >>= 1;
    }
    r
}

fn load(path: &str) -> HashMap<String, HashMap<Vec<u8>, i128>> {
    let mut m: HashMap<String, HashMap<Vec<u8>, i128>> = HashMap::new();
    for line in fs::read_to_string(path).unwrap().lines().skip(1) {
        let c: Vec<&str> = line.split(',').collect();
        let key: Vec<u8> = if c[1] == "-" { vec![] } else { c[1].split('.').map(|x| x.parse().unwrap()).collect() };
        m.entry(c[0].to_string()).or_default().insert(key, c[2].parse().unwrap());
    }
    m
}

/// Multisets over 1..=7 of size <= max, by size then lexicographically, with (parent, last) links.
fn sets(max: usize) -> (Vec<Vec<u8>>, Vec<(usize, u8)>) {
    let mut all: Vec<Vec<u8>> = vec![vec![]];
    let mut link = vec![(0usize, 0u8)];
    let mut start = 0;
    for _ in 0..max {
        let end = all.len();
        for i in start..end {
            for s in all[i].last().copied().unwrap_or(1)..=7 {
                let mut t = all[i].clone();
                t.push(s);
                all.push(t);
                link.push((i, s));
            }
        }
        start = end;
    }
    (all, link)
}

fn r1(oracle: &str) {
    assert!((2..46341).all(|k| P % k != 0) && (P % 5 == 1 || P % 5 == 4) && P % 4 == 3);
    let r5 = pw(5, (P + 1) / 4);
    assert_eq!(r5 * r5 % P, 5);
    let half = (P + 1) / 2;
    let phi = (1 + r5) % P * half % P;
    let red = |x: i64| x.rem_euclid(P as i64) as u64;
    let pts: Vec<[u64; 4]> =
        icosians().iter().map(|q| std::array::from_fn(|k| (red(q[k].0) + red(q[k].1) * phi) % P * half % P)).collect();
    let mul = |x: &[u64; 4], y: &[u64; 4]| -> [u64; 4] {
        let n = |v: u64| P - v;
        [
            (x[0] * y[0] % P + n(x[1] * y[1] % P) + n(x[2] * y[2] % P) + n(x[3] * y[3] % P)) % P,
            (x[0] * y[1] % P + x[1] * y[0] % P + x[2] * y[3] % P + n(x[3] * y[2] % P)) % P,
            (x[0] * y[2] % P + n(x[1] * y[3] % P) + x[2] * y[0] % P + x[3] * y[1] % P) % P,
            (x[0] * y[3] % P + x[1] * y[2] % P + n(x[2] * y[1] % P) + x[3] * y[0] % P) % P,
        ]
    };
    let conj = |x: &[u64; 4]| [x[0], (P - x[1]) % P, (P - x[2]) % P, (P - x[3]) % P];
    let (all, link) = sets(6);
    let nb = [(0u64, 1u64), (1, 10), (1, 2)];
    let mut acc = vec![[0u64; 3]; all.len()];
    let mut prod = vec![1u64; all.len()];
    for q1 in &pts {
        let c1 = conj(q1);
        for q3 in &pts {
            let p13 = mul(&c1, &conj(q3));
            for q2 in &pts {
                let c2 = conj(q2);
                let d = |x: u64| 2 * x % P;
                let f = [1, d(q1[0]), d(q2[0]), d(mul(q1, &c2)[0]), d(q3[0]), d(p13[0]), d(mul(&c2, q3)[0]), d(mul(&p13, q2)[0])];
                let mut w = [0u64; 3];
                for (b, &(n, dd)) in nb.iter().enumerate() {
                    let h = |x: u64| (2 * dd + n + n * x) % P;
                    let t = h(q1[0]) * h(q2[0]) % P * h(q3[0]) % P;
                    w[b] = t * t % P;
                }
                for i in 0..all.len() {
                    if i > 0 {
                        prod[i] = prod[link[i].0] * f[link[i].1 as usize] % P;
                    }
                    for b in 0..3 {
                        acc[i][b] += prod[i] * w[b] % P;
                    }
                }
            }
        }
    }
    let mom = load(oracle);
    let scale = pw(1920, 3) * pw(pw(120, 3), P - 2) % P;
    let mut bad = 0;
    for (b, lab) in ["0", "1/10", "1/2"].iter().enumerate() {
        for (i, k) in all.iter().enumerate() {
            let j = mom[*lab][k].rem_euclid(P as i128) as u64;
            if acc[i][b] % P * scale % P != j {
                bad += 1;
            }
        }
    }
    println!("R1 prime {P}: residues {} mismatches {bad}", 3 * all.len());
}

// ------------------------------------------------------------------ double-precision model (R2, R5)

type M8 = [[f64; NF]; NF];
type V8 = [f64; NF];

fn mm(a: &M8, b: &M8) -> M8 {
    std::array::from_fn(|i| std::array::from_fn(|j| (0..NF).map(|k| a[i][k] * b[k][j]).sum()))
}
fn mv(a: &M8, v: &V8) -> V8 {
    std::array::from_fn(|i| (0..NF).map(|k| a[i][k] * v[k]).sum())
}
fn dot(a: &V8, b: &V8) -> f64 {
    (0..NF).map(|k| a[k] * b[k]).sum()
}

fn qm(x: &[f64; 4], y: &[f64; 4]) -> [f64; 4] {
    [
        x[0] * y[0] - x[1] * y[1] - x[2] * y[2] - x[3] * y[3],
        x[0] * y[1] + x[1] * y[0] + x[2] * y[3] - x[3] * y[2],
        x[0] * y[2] - x[1] * y[3] + x[2] * y[0] + x[3] * y[1],
        x[0] * y[3] + x[1] * y[2] - x[2] * y[1] + x[3] * y[0],
    ]
}
fn features(q1: &[f64; 4], q2: &[f64; 4], q3: &[f64; 4]) -> V8 {
    let c = |q: &[f64; 4]| [q[0], -q[1], -q[2], -q[3]];
    let p13 = qm(&c(q1), &c(q3));
    [1.0, 2.0 * q1[0], 2.0 * q2[0], 2.0 * qm(q1, &c(q2))[0], 2.0 * q3[0], 2.0 * p13[0], 2.0 * qm(&c(q2), q3)[0], 2.0 * qm(&p13, q2)[0]]
}

/// S from the one-chord moments of N35D; `power` is the power of h in the weight (2, or 1 for a mutation).
fn closed_s(beta: f64, power: u32) -> M8 {
    let (a, b) = (1.0 + beta / 2.0, beta / 2.0);
    // one-chord table: index 0 = no factor, 1..=4 = coordinate factor
    let (z, m0, m00, mii) = if power == 2 {
        (a * a + b * b / 4.0, a * b / 2.0, a * a / 4.0 + b * b / 8.0, a * a / 4.0 + b * b / 24.0)
    } else {
        (a, b / 4.0, a / 4.0, a / 4.0)
    };
    let one = |x: usize, y: usize| match (x, y) {
        (0, 0) => z,
        (0, 1) | (1, 0) => m0,
        (1, 1) => m00,
        (x, y) if x == y && x > 1 => mii,
        _ => 0.0,
    };
    let member = [[false, false, false], [true, false, false], [false, true, false], [true, true, false], [false, false, true], [true, false, true], [false, true, true], [true, true, true]];
    // every feature is multilinear in the chords it contains: read coefficients at basis quaternions
    let terms: Vec<Vec<([usize; 3], f64)>> = (0..NF)
        .map(|s| {
            let mut v = vec![];
            for k in 0..64 {
                let e = [k & 3, k >> 2 & 3, k >> 4 & 3];
                if (0..3).any(|c| !member[s][c] && e[c] != 0) {
                    continue;
                }
                let unit = |i: usize| std::array::from_fn(|j| if i == j { 1.0 } else { 0.0 });
                let c = features(&unit(e[0]), &unit(e[1]), &unit(e[2]))[s];
                if c != 0.0 {
                    v.push((std::array::from_fn(|i| if member[s][i] { e[i] + 1 } else { 0 }), c));
                }
            }
            v
        })
        .collect();
    std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            let mut t = 0.0;
            for (x, cx) in &terms[i] {
                for (y, cy) in &terms[j] {
                    t += cx * cy * one(x[0], y[0]) * one(x[1], y[1]) * one(x[2], y[2]);
                }
            }
            t
        })
    })
}

fn powers(beta: f64, s: &M8, long: u32) -> Vec<M8> {
    let a: f64 = beta / (4.0 * (1.0 + beta));
    let c: M8 = std::array::from_fn(|i| std::array::from_fn(|j| if i == j { a.powi(if LEN[i] == 6 { long as i32 } else { LEN[i] as i32 }) } else { 0.0 }));
    let sc = mm(s, &c);
    let mut v = vec![[[0.0; NF]; NF], c];
    for l in 1..18 {
        let n = mm(&v[l], &sc);
        v.push(n);
    }
    v
}

/// One Gram integral: scale * int (num.f / den.f) h^power f f^T, over the 120^3 nodes.
struct Job {
    num: V8,
    den: V8,
    power: i32,
    hb: Option<f64>, // Some(h(b)): build F, R, a_j, h_j and v with every factor of h kept
}

fn integrate(beta: f64, jobs: &[Job]) -> Vec<M8> {
    let phi = (1.0 + 5f64.sqrt()) / 2.0;
    let pts: Vec<[f64; 4]> = icosians().iter().map(|q| std::array::from_fn(|k| (q[k].0 as f64 + q[k].1 as f64 * phi) / 2.0)).collect();
    let (a, b) = (1.0 + beta / 2.0, beta / 2.0);
    let mut out = vec![[[0.0; NF]; NF]; jobs.len()];
    for q1 in &pts {
        let mut mid = vec![[[0.0; NF]; NF]; jobs.len()];
        for q2 in &pts {
            let mut inner = vec![[[0.0; NF]; NF]; jobs.len()];
            for q3 in &pts {
                let f = features(q1, q2, q3);
                let h = (a + b * q1[0]) * (a + b * q2[0]) * (a + b * q3[0]);
                for (j, o) in jobs.iter().zip(inner.iter_mut()) {
                    let (ratio, v): (f64, V8) = match j.hb {
                        Some(hb) => ((hb * h * dot(&j.num, &f)) / (h * hb * dot(&j.den, &f)), f.map(|x| h * x)),
                        None => (h.powi(j.power) * dot(&j.num, &f) / dot(&j.den, &f), f),
                    };
                    for x in 0..NF {
                        for y in x..NF {
                            o[x][y] += ratio * v[x] * v[y];
                        }
                    }
                }
            }
            for (m, i) in mid.iter_mut().zip(&inner) {
                for x in 0..NF {
                    for y in x..NF {
                        m[x][y] += i[x][y];
                    }
                }
            }
        }
        for (m, i) in out.iter_mut().zip(&mid) {
            for x in 0..NF {
                for y in x..NF {
                    m[x][y] += i[x][y];
                }
            }
        }
    }
    for m in out.iter_mut() {
        for x in 0..NF {
            for y in x..NF {
                m[x][y] /= 1728000.0;
                m[y][x] = m[x][y];
            }
        }
    }
    out
}

fn pin_list() -> Vec<(String, [[f64; 4]; 3], [([i64; 4], i64); 3])> {
    let mut v = vec![];
    let mut push = |name: String, q: [([i64; 4], i64); 3]| {
        let f = q.map(|(n, d)| n.map(|x| x as f64 / d as f64));
        v.push((name, f, q));
    };
    for mask in 0..8i64 {
        let s = |b: i64| ([1 - 2 * (mask >> b & 1), 0, 0, 0], 1);
        push(format!("center{}{}{}", mask & 1, mask >> 1 & 1, mask >> 2 & 1), [s(0), s(1), s(2)]);
    }
    push("generic".into(), [([1, 2, 2, 4], 5), ([2, 3, 6, 0], 7), ([2, 4, 5, 6], 9)]);
    push("ijk".into(), [([0, 1, 0, 0], 1), ([0, 0, 1, 0], 1), ([0, 0, 0, 1], 1)]);
    v
}

fn rel(a: &M8, b: &M8) -> f64 {
    let mut n = 0f64;
    let mut d = 0f64;
    for i in 0..NF {
        for j in 0..NF {
            n = n.max((a[i][j] - b[i][j]).abs());
            d = d.max(b[i][j].abs());
        }
    }
    n / d
}
fn scale(a: &M8, s: f64) -> M8 {
    a.map(|r| r.map(|x| x * s))
}
fn guard_defect(b: &M8, g: &M8, ct: &V8) -> f64 {
    let r = mv(b, &mv(g, ct));
    let n = (0..NF).map(|i| (r[i] - ct[i]).abs()).fold(0.0, f64::max);
    n / ct.iter().map(|x| x.abs()).fold(0.0, f64::max)
}

fn r2(oracle: &str) {
    let mom = load(oracle);
    for (beta, lab, den) in [(0.1, "1/10", 1920f64.powi(3) * 20f64.powi(6)), (0.5, "1/2", 1920f64.powi(3) * 4f64.powi(6))] {
        let s = closed_s(beta, 2);
        let mut worst = 0f64;
        for i in 0..NF {
            for j in 0..NF {
                let mut k: Vec<u8> = [i, j].iter().filter(|x| **x > 0).map(|x| *x as u8).collect();
                k.sort();
                worst = worst.max((s[i][j] - mom[lab][&k] as f64 / den).abs());
            }
        }
        println!("R2 beta={lab} closed one-chord S against moment table: max difference {worst:.2e}");
        let (p, t) = (9usize, 3usize);
        let a = powers(beta, &s, 6);
        let sh = closed_s(beta, 1);
        let a_h = powers(beta, &sh, 6);
        let a_4 = powers(beta, &s, 4);
        for (name, q, _) in pin_list().iter().filter(|x| ["center000", "generic", "ijk"].contains(&x.0.as_str())) {
            let phi = features(&q[0], &q[1], &q[2]);
            let hb: f64 = q.iter().map(|x| 1.0 + beta / 2.0 + beta / 2.0 * x[0]).product();
            let pair = |a: &Vec<M8>, power: i32, keep: Option<f64>| -> Vec<Job> {
                [(p - t, t), (t - 1, p - t + 1), (t - 2, p - t + 2)].iter().map(|&(n, d)| Job { num: mv(&a[n], &phi), den: mv(&a[d], &phi), power, hb: keep }).collect()
            };
            let mut jobs = pair(&a, 2, None); // 0..3 primed
            jobs.extend(pair(&a, 2, Some(hb))); // 3..6 unprimed
            jobs.extend(pair(&a, 1, None)); // 6..9 weight h instead of h^2
            jobs.extend(pair(&a_h, 1, None)); // 9..12 weight h everywhere
            jobs.extend(pair(&a_4, 2, None)); // 12..15 loop exponent mutated everywhere
            for j in 1..3 {
                jobs.push(Job { num: mv(&a[t - j + 1], &phi), den: mv(&a[p - t + j], &phi), power: 2, hb: None }); // 15, 16
            }
            let r = integrate(beta, &jobs);
            let z = dot(&phi, &mv(&a[p], &phi));
            let sand = |a: &Vec<M8>, j: usize, m: &M8| mm(&mm(&a[j], m), &a[j]);
            let (b1, b2) = (sand(&a, 1, &r[1]), sand(&a, 2, &r[2]));
            let ct = mv(&a[t], &phi);
            // (a): G_b = (1/Z_b) int (R/F) v v^T, B_j,b = Z_b A_j J_j A_j with Z_b = h(b)^2 z
            let zb = hb * hb * z;
            let da = rel(&scale(&scale(&r[3], 1.0 / zb), zb), &r[0]);
            let db = (1..3).map(|j| rel(&scale(&sand(&a, j, &r[3 + j]), zb), &scale(&sand(&a, j, &r[j]), zb))).fold(0.0, f64::max);
            // pencil identity: G_b B_b G_b (unprimed) against G' B' G' / (h(b)^2 z), at q0 = 1/2
            let gu = scale(&r[3], 1.0 / zb);
            let comb = |x: &M8, y: &M8| -> M8 { std::array::from_fn(|i| std::array::from_fn(|j| 1.5 * x[i][j] - y[i][j])) };
            let bu = comb(&scale(&sand(&a, 1, &r[4]), zb), &scale(&sand(&a, 2, &r[5]), zb));
            let bp = comb(&b1, &b2);
            let dp = rel(&mm(&mm(&gu, &bu), &gu), &scale(&mm(&mm(&r[0], &bp), &r[0]), 1.0 / zb));
            println!("R2 beta={lab} pin={name} z={z:.6e} h(b)={hb:.4} (a) G {da:.1e} B_j {db:.1e} pencil {dp:.1e}");
            let gd = |x: &M8, y: &M8, g: &M8, c: &V8| guard_defect(x, g, c).max(guard_defect(y, g, c));
            let base = gd(&b1, &b2, &r[0], &ct);
            let m1 = gd(&scale(&b1, z), &scale(&b2, z), &r[0], &ct);
            let m2 = gd(&sand(&a, 1, &r[7]), &sand(&a, 2, &r[8]), &r[0], &ct);
            let m3 = gd(&sand(&a_h, 1, &r[10]), &sand(&a_h, 2, &r[11]), &r[9], &mv(&a_h[t], &phi));
            let m4 = gd(&sand(&a_4, 1, &r[13]), &sand(&a_4, 2, &r[14]), &r[12], &mv(&a_4[t], &phi));
            let m5 = gd(&b2, &b1, &r[0], &ct);
            let n = mv(&r[0], &ct);
            let mut x = [0.0, 0.3, -0.7, 0.2, 0.5, -0.1, 0.4, 0.6];
            let k = dot(&x, &n) / dot(&n, &n);
            for i in 0..NF {
                x[i] -= k * n[i];
            }
            let b1e: M8 = std::array::from_fn(|i| std::array::from_fn(|j| b1[i][j] + x[i] * x[j]));
            let m6 = gd(&b1e, &b2, &r[0], &ct);
            let m7 = gd(&sand(&a, 1, &r[15]), &sand(&a, 2, &r[16]), &r[0], &ct);
            println!("   guard: base {base:.1e} m1(z) {m1:.4e} m2 {m2:.1e} m3 {m3:.1e} m4 {m4:.1e} m5(swap) {m5:.1e} m6 {m6:.1e} m7 {m7:.1e}  |z-1| {:.4e}", (z - 1.0).abs());
        }
    }
}

// ------------------------------------------------------------------ small dense linear algebra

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
}

/// Eigenvalues of a symmetric matrix (cyclic Jacobi).
fn eig(a: &[Vec<f64>]) -> Vec<f64> {
    let n = a.len();
    let mut m = a.to_vec();
    for _ in 0..80 {
        for p in 0..n {
            for q in p + 1..n {
                if m[p][q] == 0.0 {
                    continue;
                }
                let th = (m[q][q] - m[p][p]) / (2.0 * m[p][q]);
                let t = if th >= 0.0 { 1.0 } else { -1.0 } / (th.abs() + (th * th + 1.0).sqrt());
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for k in 0..n {
                    let (x, y) = (m[k][p], m[k][q]);
                    m[k][p] = c * x - s * y;
                    m[k][q] = s * x + c * y;
                }
                for k in 0..n {
                    let (x, y) = (m[p][k], m[q][k]);
                    m[p][k] = c * x - s * y;
                    m[q][k] = s * x + c * y;
                }
            }
        }
    }
    (0..n).map(|i| m[i][i]).collect()
}
fn matmul(a: &[Vec<f64>], b: &[Vec<f64>]) -> Vec<Vec<f64>> {
    a.iter().map(|r| (0..b[0].len()).map(|j| r.iter().zip(b).map(|(x, bk)| x * bk[j]).sum()).collect()).collect()
}
fn transpose(a: &[Vec<f64>]) -> Vec<Vec<f64>> {
    (0..a[0].len()).map(|j| a.iter().map(|r| r[j]).collect()).collect()
}
fn chol(a: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let n = a.len();
    let mut l = vec![vec![0.0; n]; n];
    for i in 0..n {
        for j in 0..=i {
            let s: f64 = a[i][j] - (0..j).map(|k| l[i][k] * l[j][k]).sum::<f64>();
            l[i][j] = if i == j { s.max(0.0).sqrt() } else { s / l[j][j] };
        }
    }
    l
}
/// Largest generalized eigenvalue of (x, y), y > 0.
fn gen_top(x: &[Vec<f64>], y: &[Vec<f64>]) -> f64 {
    let n = x.len();
    let l = chol(y);
    let solve = |m: &[Vec<f64>]| {
        let mut o = m.to_vec();
        for c in 0..m[0].len() {
            for i in 0..n {
                let s: f64 = o[i][c] - (0..i).map(|k| l[i][k] * o[k][c]).sum::<f64>();
                o[i][c] = s / l[i][i];
            }
        }
        o
    };
    let w = solve(&transpose(&solve(x)));
    let sym: Vec<Vec<f64>> = (0..n).map(|i| (0..n).map(|j| 0.5 * (w[i][j] + w[j][i])).collect()).collect();
    eig(&sym).into_iter().fold(f64::NEG_INFINITY, f64::max)
}

fn r3() {
    // After congruence G = I, the constant is a unit vector e, M = q0 e e^T + M0 with M0 e = 0.
    let mut r = Rng(20261221);
    let (mut weak, mut sharp, mut positive, mut wrong_plane) = (0, 0, 0, 0);
    let mut closest = f64::INFINITY;
    let (mut negative, mut last_negative, mut negative_above) = (0u32, 0u32, 0u32);
    let flipped = |now: u32, last: &mut u32| {
        let f = now > *last;
        *last = now;
        f
    };
    let total = 20000;
    for it in 0..total {
        let n = 3 + (it % 6) as usize;
        let d = [1e-3, 0.03, 0.3][(it / 6 % 3) as usize];
        let q0 = [1e-3, 0.1, 0.5][(r.next() % 3) as usize];
        let mut e: Vec<f64> = (0..n).map(|_| r.gauss()).collect();
        let ne = e.iter().map(|x| x * x).sum::<f64>().sqrt();
        e.iter_mut().for_each(|x| *x /= ne);
        let rs = |r: &mut Rng| {
            let mut m = vec![vec![0.0; n]; n];
            for i in 0..n {
                for j in 0..=i {
                    m[i][j] = r.gauss();
                    m[j][i] = m[i][j];
                }
            }
            m
        };
        // M0 = top * (P X P) / max eigenvalue, top in (0, 2 q0)
        let x = rs(&mut r);
        let proj: Vec<Vec<f64>> = (0..n).map(|i| (0..n).map(|j| if i == j { 1.0 } else { 0.0 } - e[i] * e[j]).collect()).collect();
        let pxp = matmul(&matmul(&proj, &x), &proj);
        // Correction after the first run: when the block of P X P orthogonal to e has no positive
        // eigenvalue, its maximum is the rounding noise of the eigenvalue at e and `top` is not
        // lambda_c. Such draws are counted and replaced by -X (first output kept as r3-first.txt).
        let mut pxp = pxp;
        let mut big = eig(&pxp).into_iter().fold(0.0, f64::max);
        if big < 1e-6 {
            negative += 1;
            pxp.iter_mut().for_each(|row| row.iter_mut().for_each(|v| *v = -*v));
            big = eig(&pxp).into_iter().fold(0.0, f64::max);
        }
        let top = 2.0 * q0 * r.unit();
        negative_above += (flipped(negative, &mut last_negative) && top > q0) as u32;
        let m: Vec<Vec<f64>> = (0..n).map(|i| (0..n).map(|j| q0 * e[i] * e[j] + top * pxp[i][j] / big).collect()).collect();
        // G-hat = I + E, spectral norm of E equal to d
        let y = rs(&mut r);
        let ny = eig(&y).into_iter().fold(0.0, |a: f64, b| a.max(b.abs()));
        let gh: Vec<Vec<f64>> = (0..n).map(|i| (0..n).map(|j| if i == j { 1.0 } else { 0.0 } + d * y[i][j] / ny).collect()).collect();
        let x_mat = matmul(&matmul(&gh, &m), &gh);
        // basis of the hyperplane orthogonal to v
        let eta_on = |v: &[f64]| -> f64 {
            let k = (0..n).max_by(|&a, &b| v[a].abs().partial_cmp(&v[b].abs()).unwrap()).unwrap();
            let basis: Vec<Vec<f64>> = (0..n).filter(|&i| i != k).map(|i| (0..n).map(|j| if j == i { 1.0 } else if j == k { -v[i] / v[k] } else { 0.0 }).collect()).collect();
            let bt = transpose(&basis);
            let xr = matmul(&matmul(&basis, &x_mat), &bt);
            let gr: Vec<Vec<f64>> = matmul(&matmul(&basis, &gh), &bt).iter().map(|w| w.iter().map(|z| z * (1.0 - d)).collect()).collect();
            (gen_top(&xr, &gr) - q0).max(0.0)
        };
        let eta = eta_on(&e); // author's hyperplane: n = G c_F
        let s2 = d * d * (1.0 + d) / (1.0 - d);
        if top > q0 + eta * (1.0 + s2) + 1e-9 {
            weak += 1;
        }
        if top > q0 + eta + 1e-9 {
            sharp += 1;
        }
        if eta > 0.0 {
            positive += 1;
            closest = closest.min(q0 + eta - top);
        }
        // N35Cr hyperplane: n = G-hat c_F
        let ge: Vec<f64> = gh.iter().map(|row| row.iter().zip(&e).map(|(a, b)| a * b).sum()).collect();
        if top > q0 + eta_on(&ge) + 1e-9 {
            wrong_plane += 1;
        }
    }
    println!("R3 instances {total}, with eta > 0: {positive}; draws without a positive eigenvalue {negative}, of these lambda_c > q0 {negative_above}");
    println!("   author's hyperplane: violations of q0+eta(1+s^2) {weak}; violations of q0+eta {sharp}; least margin q0+eta-lambda_c {closest:.3e}");
    println!("   N35Cr hyperplane G-hat c_F: violations of q0+eta {wrong_plane}");
}

// ------------------------------------------------------------------ exact checks of the author's arithmetic (R4)

/// x = m 2^e exactly, m odd or zero.
fn split(x: f64) -> (i128, i32) {
    if x == 0.0 {
        return (0, 0);
    }
    let b = x.to_bits();
    let ex = (b >> 52 & 0x7ff) as i32;
    let fr = (b & ((1u64 << 52) - 1)) as i128;
    let (mut m, mut e) = if ex == 0 { (fr, -1074) } else { (fr | 1i128 << 52, ex - 1075) };
    let tz = m.trailing_zeros() as i32;
    m >>= tz;
    e += tz;
    (if b >> 63 == 1 { -m } else { m }, e)
}
/// Sign of x - y for exact dyadics.
fn cmp(x: (i128, i32), y: (i128, i32)) -> std::cmp::Ordering {
    if x.0 == 0 || y.0 == 0 || (x.0 > 0) != (y.0 > 0) {
        return x.0.signum().cmp(&y.0.signum());
    }
    let e = x.1.min(y.1);
    // Correction after the first run (limit was 74): checked_mul already guards the shifted value.
    assert!(x.1 - e < 126 && y.1 - e < 126, "exact comparison out of range");
    let s = |v: (i128, i32)| v.0.checked_mul(1i128 << (v.1 - e)).expect("exact comparison overflow");
    s(x).cmp(&s(y))
}

fn r4() {
    use author::{certify_pd, mat_zero, Iv};
    let mut r = Rng(36);
    let rnd = |r: &mut Rng| {
        let m = (r.next() >> (r.next() % 40)) as f64;
        let x = (1.0 + (m / 2f64.powi(64))) * 2f64.powi((r.next() % 61) as i32 - 30);
        if r.next() & 1 == 0 { x } else { -x }
    };
    let ulp = |i: &Iv| i.lo == i.hi || i.lo.next_up() == i.hi;
    let (mut bad, mut wide) = ([0u64; 4], [0u64; 4]);
    let count = 10_000_000u64;
    for _ in 0..count {
        let (a, b) = (rnd(&mut r), rnd(&mut r));
        let (pa, pb) = (Iv::pt(a), Iv::pt(b));
        let (sa, sb) = (split(a), split(b));
        let low = sa.1.min(sb.1);
        for (k, sg) in [(0usize, 1i128), (1, -1)] {
            let s = if k == 0 { pa.add(pb) } else { pa.sub(pb) };
            let ex = ((sa.0 << (sa.1 - low)) + sg * (sb.0 << (sb.1 - low)), low);
            if cmp(split(s.lo), ex).is_gt() || cmp(split(s.hi), ex).is_lt() {
                bad[k] += 1;
            }
            wide[k] += !ulp(&s) as u64;
        }
        let m = pa.mul(pb);
        let ex = (sa.0 * sb.0, sa.1 + sb.1);
        if cmp(split(m.lo), ex).is_gt() || cmp(split(m.hi), ex).is_lt() {
            bad[2] += 1;
        }
        wide[2] += !ulp(&m) as u64;
        // lo <= a/b <= hi  <=>  lo*b <= a <= hi*b for b > 0, reversed for b < 0
        let q = pa.div(pb);
        let t = |x: f64| {
            let s = split(x);
            cmp((s.0 * sb.0, s.1 + sb.1), sa)
        };
        let (l, h) = (t(q.lo), t(q.hi));
        if (b > 0.0 && (l.is_gt() || h.is_lt())) || (b < 0.0 && (l.is_lt() || h.is_gt())) {
            bad[3] += 1;
        }
        wide[3] += !ulp(&q) as u64;
    }
    println!("R4 pairs {count}: enclosure failures add/sub/mul/div {bad:?}; wider than one ulp {wide:?}");
    let u = Iv::pt(1e-200).mul(Iv::pt(1e-200));
    let v = Iv::pt(1e-200).mul(Iv { lo: 1e-200, hi: 2e-200 });
    println!("   underflow: 1e-200*1e-200 -> [{:e},{:e}]; 1e-200*[1e-200,2e-200] -> [{:e},{:e}] (exact values are positive)", u.lo, u.hi, v.lo, v.hi);
    // certify_pd
    let (mut pd, mut cert, mut wrong, mut singular) = (0u64, 0u64, 0u64, 0u64);
    let trials = 1_000_000u64;
    for _ in 0..trials {
        let k = 6 + (r.next() % 4) as usize;
        let x: Vec<[i128; 8]> = (0..k).map(|_| std::array::from_fn(|_| (r.next() % 5) as i128 - 2)).collect();
        let mut a = [[0i128; 8]; 8];
        for i in 0..8 {
            for j in 0..8 {
                a[i][j] = x.iter().map(|w| w[i] * w[j]).sum();
            }
        }
        for i in 0..8 {
            a[i][i] += (r.next() % 3) as i128 - (r.next() % 2) as i128;
        }
        // fraction-free elimination: the pivots are the leading principal minors
        let mut w = a;
        let mut prev = 1i128;
        let mut minors_ok = true;
        let mut last = 0;
        for c in 0..8 {
            last = w[c][c];
            if w[c][c] <= 0 {
                minors_ok = false;
                break;
            }
            for i in c + 1..8 {
                for j in c + 1..8 {
                    w[i][j] = (w[i][j] * w[c][c] - w[i][c] * w[c][j]) / prev;
                }
            }
            prev = w[c][c];
        }
        singular += (!minors_ok && last == 0) as u64;
        let sc: [f64; 8] = std::array::from_fn(|_| 2f64.powi((r.next() % 21) as i32 - 10));
        let mut m = mat_zero();
        for i in 0..8 {
            for j in 0..8 {
                m[i][j] = Iv::pt(a[i][j] as f64 * sc[i] * sc[j]);
            }
        }
        let c = certify_pd(&m);
        pd += minors_ok as u64;
        cert += c as u64;
        wrong += (c && !minors_ok) as u64;
    }
    println!("R4 certify_pd: matrices {trials}, positive definite {pd}, zero leading minor {singular}, certified {cert}, wrongly certified {wrong}");
}

// ------------------------------------------------------------------ independent interval reader (R5, R6, R7)

/// Closed interval; every inexact operation steps outward unconditionally, so underflow is covered.
#[derive(Clone, Copy, Debug)]
struct I(f64, f64);
const O: I = I(0.0, 0.0);

impl I {
    fn p(x: f64) -> I {
        I(x, x)
    }
    fn zero(self) -> bool {
        self.0 == 0.0 && self.1 == 0.0
    }
    fn int(n: i128) -> I {
        let f = n as f64;
        if n.abs() < 1 << 53 { I(f, f) } else { I(f.next_down(), f.next_up()) }
    }
    fn mag(self) -> f64 {
        self.0.abs().max(self.1.abs())
    }
    fn sqrt5() -> I {
        let s = 5f64.sqrt();
        I(s.next_down(), s.next_up())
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
impl std::ops::Neg for I {
    type Output = I;
    fn neg(self) -> I {
        I(-self.1, -self.0)
    }
}
impl std::ops::Sub for I {
    type Output = I;
    fn sub(self, o: I) -> I {
        self + (-o)
    }
}
impl std::ops::Mul for I {
    type Output = I;
    fn mul(self, o: I) -> I {
        if self.zero() || o.zero() {
            return O;
        }
        let (a, b, c, d) = (self.0 * o.0, self.0 * o.1, self.1 * o.0, self.1 * o.1);
        I(a.min(b).min(c.min(d)).next_down(), a.max(b).max(c.max(d)).next_up())
    }
}
impl std::ops::Div for I {
    type Output = I;
    fn div(self, o: I) -> I {
        assert!(o.0 > 0.0 || o.1 < 0.0, "division by an interval containing zero");
        if self.zero() {
            return O;
        }
        self * I((1.0 / o.1).next_down(), (1.0 / o.0).next_up())
    }
}

type Im = [[I; NF]; NF];
type Vi = [I; NF];

fn imm(a: &Im, b: &Im) -> Im {
    std::array::from_fn(|i| std::array::from_fn(|j| (0..NF).fold(O, |s, k| s + a[i][k] * b[k][j])))
}
fn imv(a: &Im, v: &Vi) -> Vi {
    std::array::from_fn(|i| (0..NF).fold(O, |s, k| s + a[i][k] * v[k]))
}

struct Model {
    label: &'static str,
    /// mu[K][i][j]: moment of the multiset K together with features i and j, for |K| <= 4.
    mu: Vec<Im>,
    /// next[K][s]: index of K with feature s added (s = 0 keeps K), for |K| <= 3.
    next: Vec<[usize; NF]>,
    a: Vec<Im>,
    s: Im,
}

fn model(label: &'static str, n: i128, d: i128, mom: &HashMap<Vec<u8>, i128>) -> Model {
    let den = I::int(1920i128.pow(3) * (2 * d).pow(6));
    let (all, _) = sets(4);
    let index: HashMap<Vec<u8>, usize> = all.iter().cloned().enumerate().map(|(i, k)| (k, i)).collect();
    let with = |k: &[u8], extra: &[usize]| {
        let mut v = k.to_vec();
        v.extend(extra.iter().filter(|x| **x > 0).map(|x| *x as u8));
        v.sort();
        v
    };
    let mu: Vec<Im> = all.iter().map(|k| std::array::from_fn(|i| std::array::from_fn(|j| I::int(mom[&with(k, &[i, j])]) / den))).collect();
    let next = all.iter().filter(|k| k.len() < 4).map(|k| std::array::from_fn(|s| index[&with(k, &[s])])).collect();
    let av = I::int(n) / I::int(4 * (d + n));
    let c: Im = std::array::from_fn(|i| std::array::from_fn(|j| if i == j { (0..LEN[i]).fold(I::p(1.0), |x, _| x * av) } else { O }));
    let s = mu[0];
    let sc = imm(&s, &c);
    let mut a = vec![[[O; NF]; NF], c];
    for l in 1..18 {
        let m = imm(&a[l], &sc);
        a.push(m);
    }
    Model { label, mu, next, a, s }
}

/// int (num.f) p(den.f) h^2 f f^T with p the Neumann polynomial of n terms; returns (matrix, residual).
fn gram(m: &Model, num: &Vi, den: &Vi, n: usize) -> Option<(Im, f64)> {
    let spread = (1..NF).fold(O, |s, k| s + I::p(2.0 * den[k].mag()));
    let (lo, hi) = ((den[0] - spread).0, (den[0] + spread).1);
    if !(lo > 0.0) {
        return None;
    }
    let x0 = 0.5 * lo + 0.5 * hi;
    let r = (hi - x0).next_up().max((x0 - lo).next_up());
    let y = I(0.0, r) / I::p(x0);
    let delta = (0..n).fold(I::p(1.0), |s, _| s * y).1;
    let mut w = *den;
    w[0] = w[0] - I::p(x0);
    let minus = I::p(-1.0) / I::p(x0);
    let size = m.mu.len();
    let mut cur = vec![O; size]; // coefficients of (num.f) (-(den.f - x0)/x0)^k / x0
    let mut sum = vec![O; size];
    for s in 0..NF {
        cur[m.next[0][s]] = num[s] / I::p(x0);
    }
    for k in 0..n {
        for i in 0..size {
            sum[i] = sum[i] + cur[i];
        }
        if k + 1 < n {
            let mut nx = vec![O; size];
            for i in 0..m.next.len() {
                if cur[i].zero() {
                    continue;
                }
                for s in 0..NF {
                    let t = m.next[i][s];
                    nx[t] = nx[t] + cur[i] * w[s] * minus;
                }
            }
            cur = nx;
        }
    }
    let mut g = [[O; NF]; NF];
    for i in 0..NF {
        for j in i..NF {
            g[i][j] = (0..size).fold(O, |s, k| s + sum[k] * m.mu[k][i][j]);
            g[j][i] = g[i][j];
        }
    }
    Some((g, delta))
}

struct Pencil {
    g: Im,
    b1: Im,
    b2: Im,
    d: [f64; 3],
    ct: Vi,
    exact_n: Vi,
}

fn pencil(m: &Model, p: usize, t: usize, phi: &Vi, n: usize) -> Option<Pencil> {
    let c = |l: usize| imv(&m.a[l], phi);
    let (g, d0) = gram(m, &c(p - t), &c(t), n)?;
    let (j1, d1) = gram(m, &c(t - 1), &c(p - t + 1), n)?;
    let (j2, d2) = gram(m, &c(t - 2), &c(p - t + 2), n)?;
    let sand = |k: usize, j: &Im| imm(&imm(&m.a[k], j), &m.a[k]);
    Some(Pencil { g, b1: sand(1, &j1), b2: sand(2, &j2), d: [d0, d1, d2], ct: c(t), exact_n: imv(&m.s, &c(p - t)) })
}

/// Certifies (1-dG)(q0+eta) G - G Bbar G > 0 on the hyperplane orthogonal to `nv`.
fn certify(x: &Pencil, nv: &Vi, q0: f64, eta: f64) -> bool {
    if x.d.iter().any(|d| !(*d < 0.5)) {
        return false;
    }
    let one = I::p(1.0);
    let c1 = (one + I::p(q0)) / (one - I::p(x.d[1]));
    let c2 = one / (one + I::p(x.d[2]));
    let bar: Im = std::array::from_fn(|i| std::array::from_fn(|j| c1 * x.b1[i][j] - c2 * x.b2[i][j]));
    let gbg = imm(&imm(&x.g, &bar), &x.g);
    let s = (I::p(q0) + I::p(eta)) * (one - I::p(x.d[0]));
    let k = (0..NF).max_by(|&a, &b| nv[a].mag().partial_cmp(&nv[b].mag()).unwrap()).unwrap();
    if !(nv[k].0 > 0.0 || nv[k].1 < 0.0) {
        return false;
    }
    let id: Vec<usize> = (0..NF).filter(|&i| i != k).collect();
    let r: Vec<I> = id.iter().map(|&i| nv[i] / nv[k]).collect();
    let e = |i: usize, j: usize| {
        let (i, j) = (i.min(j), i.max(j));
        s * x.g[i][j] - gbg[i][j]
    };
    let n = NF - 1;
    let mut h = vec![vec![O; n]; n];
    for a in 0..n {
        for b in 0..=a {
            h[a][b] = e(id[a], id[b]) - r[b] * e(id[a], k) - r[a] * e(k, id[b]) + r[a] * r[b] * e(k, k);
        }
    }
    // interval LDL^T of the lower triangle
    let mut l = vec![vec![O; n]; n];
    let mut dd = vec![O; n];
    for c in 0..n {
        let piv = (0..c).fold(h[c][c], |acc, j| acc - l[c][j] * l[c][j] * dd[j]);
        if !(piv.0 > 0.0) {
            return false;
        }
        dd[c] = piv;
        for i in c + 1..n {
            let num = (0..c).fold(h[i][c], |acc, j| acc - l[i][j] * l[c][j] * dd[j]);
            l[i][c] = num / piv;
        }
    }
    true
}

fn exact_phi(q: &[([i64; 4], i64); 3]) -> Vi {
    let v: Vec<[I; 4]> = q.iter().map(|(n, d)| n.map(|x| I::int(x as i128) / I::int(*d as i128))).collect();
    let c = |q: &[I; 4]| [q[0], -q[1], -q[2], -q[3]];
    let mul = |x: &[I; 4], y: &[I; 4]| {
        [
            x[0] * y[0] - x[1] * y[1] - x[2] * y[2] - x[3] * y[3],
            x[0] * y[1] + x[1] * y[0] + x[2] * y[3] - x[3] * y[2],
            x[0] * y[2] - x[1] * y[3] + x[2] * y[0] + x[3] * y[1],
            x[0] * y[3] + x[1] * y[2] - x[2] * y[1] + x[3] * y[0],
        ]
    };
    let two = I::p(2.0);
    let p13 = mul(&c(&v[0]), &c(&v[2]));
    [I::p(1.0), two * v[0][0], two * v[1][0], two * mul(&v[0], &c(&v[1]))[0], two * v[2][0], two * p13[0], two * mul(&c(&v[1]), &v[2])[0], two * mul(&p13, &v[1])[0]]
}

/// Top eigenvalue of (1+q0) K1 - K2 on centered functions, double precision, true reciprocals.
fn lambda_c(beta: f64, p: usize, t: usize, phi: &V8, q0: f64) -> f64 {
    let a = powers(beta, &closed_s(beta, 2), 6);
    let c = |l: usize| mv(&a[l], phi);
    let jobs: Vec<Job> = [(p - t, t), (t - 1, p - t + 1), (t - 2, p - t + 2)].iter().map(|&(n, d)| Job { num: c(n), den: c(d), power: 2, hb: None }).collect();
    let r = integrate(beta, &jobs);
    let sand = |k: usize, j: &M8| mm(&mm(&a[k], j), &a[k]);
    let (b1, b2) = (sand(1, &r[1]), sand(2, &r[2]));
    let g: Vec<Vec<f64>> = r[0].iter().map(|x| x.to_vec()).collect();
    let l = chol(&g);
    let b: Vec<Vec<f64>> = (0..NF).map(|i| (0..NF).map(|j| (1.0 + q0) * b1[i][j] - b2[i][j]).collect()).collect();
    let w = matmul(&matmul(&transpose(&l), &b), &l);
    let ct = c(t);
    let mut e: Vec<f64> = (0..NF).map(|j| (0..NF).map(|i| l[i][j] * ct[i]).sum()).collect();
    let ne = e.iter().map(|x| x * x).sum::<f64>().sqrt();
    e.iter_mut().for_each(|x| *x /= ne);
    let proj: Vec<Vec<f64>> = (0..NF).map(|i| (0..NF).map(|j| if i == j { 1.0 } else { 0.0 } - e[i] * e[j]).collect()).collect();
    let c = matmul(&matmul(&proj, &w), &proj);
    let s: Vec<Vec<f64>> = (0..NF).map(|i| (0..NF).map(|j| 0.5 * (c[i][j] + c[j][i])).collect()).collect();
    eig(&s).into_iter().fold(f64::NEG_INFINITY, f64::max)
}

fn r5(oracle: &str) {
    let mom = load(oracle);
    for (label, n, d) in [("1/10", 1i128, 10i128), ("1/2", 1, 2)] {
        let m = model(label, n, d, &mom[label]);
        let beta = n as f64 / d as f64;
        for (p, t) in PT {
            for (name, q, exact) in pin_list() {
                let phi = exact_phi(&exact);
                let x = pencil(&m, p, t, &phi, 4).expect("range");
                let ghat = imv(&x.g, &x.ct);
                let run = |q0: f64| (certify(&x, &ghat, q0, 0.0), certify(&x, &x.exact_n, q0, 0.0));
                let ok = LADDER.iter().filter(|&&q0| run(q0) == (true, true)).count();
                let show: Vec<String> = [1e-9, 2e-9, 3e-9, 5e-9].iter().map(|&q0| format!("{q0:e}:{:?}", run(q0))).collect();
                let lam = lambda_c(beta, p, t, &features(&q[0], &q[1], &q[2]), 1e-8);
                println!("R5 beta={label} P={p} pin={name} dmax={:.2e} ladder certified {ok}/8 lambda_c(1e-8)={lam:.4e} {}", x.d[0].max(x.d[1]).max(x.d[2]), show.join(" "));
            }
        }
    }
}

/// Addendum A3: certify_pd on non-finite input.
fn r4b() {
    use author::{certify_pd, mat_zero, Iv};
    let nan = Iv { lo: f64::NAN, hi: f64::NAN };
    let (mut pairs, mut taken) = (0, 0);
    for i in 0..NF {
        for j in 0..=i {
            let mut m = mat_zero();
            for k in 0..NF {
                m[k][k] = Iv::pt(1.0);
            }
            m[i][j] = nan;
            m[j][i] = nan;
            pairs += 1;
            taken += certify_pd(&m) as u32;
        }
    }
    let mut one_sided = 0;
    let mut infinite = 0;
    for i in 0..NF {
        let mut m = mat_zero();
        for k in 0..NF {
            m[k][k] = Iv::pt(1.0);
        }
        let mut inf = m;
        inf[i][i] = Iv { lo: f64::INFINITY, hi: f64::INFINITY };
        infinite += certify_pd(&inf) as u32;
        // one triangle NaN, the other a valid enclosure of 0
        m[i][(i + 1) % NF] = nan;
        one_sided += certify_pd(&m) as u32;
    }
    println!("R4b certify_pd: NaN in a symmetric pair, {taken} of {pairs} certified; infinite diagonal, {infinite} of 8; NaN in one triangle only, {one_sided} of 8");
}

fn r6(oracle: &str, unresolved_by_author: bool) {
    let mom = load(oracle);
    for (label, n, d) in [("1/10", 1i128, 10i128), ("1/2", 1, 2)] {
        let m = model(label, n, d, &mom[label]);
        for (p, t) in PT {
            for q0 in LADDER {
                if (label == "1/2" && q0 < 1e-4) != unresolved_by_author {
                    continue;
                }
                let mut queue: VecDeque<[I; 7]> = VecDeque::from([[I(-2.0, 2.0); 7]]);
                let (mut seen, mut done) = (0usize, 0usize);
                while seen < 6000 {
                    let Some(b) = queue.pop_front() else { break };
                    seen += 1;
                    let mut phi = [I::p(1.0); NF];
                    phi[1..].copy_from_slice(&b);
                    let ok = pencil(&m, p, t, &phi, 3).is_some_and(|x| certify(&x, &imv(&x.g, &x.ct), q0, 0.0));
                    if ok {
                        done += 1;
                        continue;
                    }
                    let k = (0..7).max_by(|&a, &c| (b[a].1 - b[a].0).partial_cmp(&(b[c].1 - b[c].0)).unwrap().then(c.cmp(&a))).unwrap();
                    let mid = 0.5 * (b[k].0 + b[k].1);
                    let (mut l, mut r) = (b, b);
                    l[k].1 = mid;
                    r[k].0 = mid;
                    queue.push_back(l);
                    queue.push_back(r);
                }
                println!("R6 beta={} P={p} q0={q0:e} eta=0 boxes {seen} certified {done} open {} complete {}", m.label, queue.len(), queue.is_empty());
            }
        }
    }
}

fn r7(jobs_path: &str, gpu: &str) {
    // node coordinates as intervals: (a + b phi)/2 with phi = (1 + sqrt 5)/2
    let phi = (I::p(1.0) + I::sqrt5()) * I::p(0.5);
    let pts: Vec<[I; 4]> = icosians().iter().map(|q| std::array::from_fn(|k| (I::p(q[k].0 as f64) + I::p(q[k].1 as f64) * phi) * I::p(0.5))).collect();
    let want: Vec<String> = [0, 8].iter().flat_map(|p| [1, 4].iter().map(move |n| format!("1/2|P=9|pin={p}|n={n}"))).collect();
    struct Mat {
        tag: String,
        idx: usize,
        u: Vi,
        w: Vi,
        q: Vec<f64>,
    }
    let mut mats = vec![];
    let (mut beta_n, mut beta_d) = (0.0, 0.0);
    for line in fs::read_to_string(jobs_path).unwrap().lines() {
        let mut it = line.split_whitespace();
        let tag = it.next().unwrap().to_string();
        if !want.contains(&tag) {
            continue;
        }
        let v: Vec<f64> = it.map(|x| x.parse().unwrap()).collect();
        beta_n = v[0];
        beta_d = v[1];
        let mut k = 2;
        for idx in 0..3 {
            let np = v[k] as usize;
            k += 1;
            let u = std::array::from_fn(|s| I::p(v[k + s]));
            let w = std::array::from_fn(|s| I::p(v[k + 8 + s]));
            let q = v[k + 16..k + 16 + np].to_vec();
            k += 16 + np;
            mats.push(Mat { tag: tag.clone(), idx, u, w, q });
        }
    }
    assert_eq!(mats.len(), 12);
    let (base, dn, two_d) = (I::p(2.0 * beta_d + beta_n), I::p(beta_n), I::p(2.0 * beta_d));
    let mut out = vec![[O; 36]; mats.len()];
    let two = I::p(2.0);
    for q1 in &pts {
        let mut mid = vec![[O; 36]; mats.len()];
        for q2 in &pts {
            let mut inn = vec![[O; 36]; mats.len()];
            let d3 = |x: &[I; 4], y: &[I; 4]| x[0] * y[0] + x[1] * y[1] + x[2] * y[2] + x[3] * y[3];
            let f3 = two * d3(q1, q2);
            for q3 in &pts {
                // p13 = conj(q1) conj(q3) = conj(q3 q1)
                let p = [
                    q3[0] * q1[0] - q3[1] * q1[1] - q3[2] * q1[2] - q3[3] * q1[3],
                    -(q3[0] * q1[1] + q3[1] * q1[0] + q3[2] * q1[3] - q3[3] * q1[2]),
                    -(q3[0] * q1[2] - q3[1] * q1[3] + q3[2] * q1[0] + q3[3] * q1[1]),
                    -(q3[0] * q1[3] + q3[1] * q1[2] - q3[2] * q1[1] + q3[3] * q1[0]),
                ];
                let f = [I::p(1.0), two * q1[0], two * q2[0], f3, two * q3[0], two * p[0], two * d3(q2, q3), two * (p[0] * q2[0] - p[1] * q2[1] - p[2] * q2[2] - p[3] * q2[3])];
                let h = (base + dn * q1[0]) * (base + dn * q2[0]) * (base + dn * q3[0]) / (two_d * two_d * two_d);
                let h2 = h * h;
                for (m, o) in mats.iter().zip(inn.iter_mut()) {
                    let gu = (0..NF).fold(O, |s, k| s + m.u[k] * f[k]);
                    let gw = (0..NF).fold(O, |s, k| s + m.w[k] * f[k]);
                    let pol = m.q.iter().rev().fold(O, |s, &c| s * gw + I::p(c));
                    let wt = h2 * gu * pol;
                    let mut e = 0;
                    for i in 0..NF {
                        let wi = wt * f[i];
                        for j in i..NF {
                            o[e] = o[e] + wi * f[j];
                            e += 1;
                        }
                    }
                }
            }
            for (a, b) in mid.iter_mut().zip(&inn) {
                for e in 0..36 {
                    a[e] = a[e] + b[e];
                }
            }
        }
        for (a, b) in out.iter_mut().zip(&mid) {
            for e in 0..36 {
                a[e] = a[e] + b[e];
            }
        }
    }
    let mut table: HashMap<(String, usize, usize, usize), (f64, f64)> = HashMap::new();
    for line in fs::read_to_string(gpu).unwrap().lines() {
        let c: Vec<&str> = line.split(',').collect();
        table.insert((c[0].into(), c[1].parse().unwrap(), c[2].parse().unwrap(), c[3].parse().unwrap()), (c[4].parse().unwrap(), c[5].parse().unwrap()));
    }
    let (mut worst, mut outside, mut width, mut ratio, mut fails) = (0f64, 0f64, 0f64, 0f64, 0);
    for (m, o) in mats.iter().zip(&out) {
        let ab = |i: usize, j: usize| table[&(m.tag.clone(), m.idx, i.min(j), i.max(j))].1;
        let mut e = 0;
        for i in 0..NF {
            for j in i..NF {
                let (v, abs) = table[&(m.tag.clone(), m.idx, i, j)];
                let x = o[e] / I::p(1728000.0);
                e += 1;
                let far = (v - x.0).abs().max((x.1 - v).abs()) / abs;
                worst = worst.max(far);
                outside = outside.max((x.0 - v).max(v - x.1).max(0.0) / abs);
                width = width.max((x.1 - x.0) / abs);
                fails += (far > 8e-13) as u32;
                // moment ratio used in the a priori bound: sum w (|f_i| + |f_j|) / sum w |f_i f_j|
                ratio = ratio.max((ab(0, i) + ab(0, j)) / abs);
            }
        }
    }
    println!("R7 matrices {} entries {}: GPU value to farthest endpoint / abs {worst:.2e}; outside the enclosure by {outside:.2e}; enclosure width / abs {width:.2e}; beyond 8e-13: {fails}", mats.len(), 36 * mats.len());
    println!("   largest (sum w|f_i| + sum w|f_j|)/sum w|f_i f_j| = {ratio:.3}");
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let t0 = std::time::Instant::now();
    match a.get(1).map(|s| s.as_str()) {
        Some("moments") => r1(&a[2]),
        Some("guard") => r2(&a[2]),
        Some("hyper") => r3(),
        Some("ops") => r4(),
        Some("reader") => r5(&a[2]),
        Some("cover") => r6(&a[2], false),
        Some("cover-small") => r6(&a[2], true),
        Some("nonfinite") => r4b(),
        Some("nodal") => r7(&a[2], &a[3]),
        _ => eprintln!("usage: ym_n36br_review moments|guard|reader|cover ORACLE | hyper | ops | nodal JOBS GPU_CSV"),
    }
    eprintln!("elapsed {:.1} s", t0.elapsed().as_secs_f64());
}
