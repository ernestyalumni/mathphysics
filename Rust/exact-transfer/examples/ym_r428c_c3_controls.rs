//! YM-R428c C3 review controls (Claude), written from the note at 436213bd.
//! (a) Geometry of the periodic 2^3 graph with distinct positive bonds: distinct plaquette
//!     supports, wrapping faces that share vertices but not bonds, the closed mod-two plaquette
//!     subsets by size (all 2^24 subsets), and the sign pattern that negates every plaquette.
//! (b) Equation (2) as an operator identity on V_i (x) V_l, with the projector P_{i,e}, for all
//!     twice-spins i, l <= 7 and shifts e, g; hand tests on a single-plaquette graph.
//! (c) The s^2 coefficient (1) of Tr (D e^{sX/2})^q on random matrices, with negative controls.

use std::ops::{Add, Mul, Sub};

#[derive(Clone, Copy, Debug, PartialEq)]
struct C { re: f64, im: f64 }
impl Add for C { type Output = C; fn add(self, o: C) -> C { C { re: self.re + o.re, im: self.im + o.im } } }
impl Sub for C { type Output = C; fn sub(self, o: C) -> C { C { re: self.re - o.re, im: self.im - o.im } } }
impl Mul for C { type Output = C; fn mul(self, o: C) -> C { C { re: self.re * o.re - self.im * o.im, im: self.re * o.im + self.im * o.re } } }
const Z0: C = C { re: 0.0, im: 0.0 };
fn r(x: f64) -> C { C { re: x, im: 0.0 } }

type M = Vec<Vec<C>>;
fn zeros(n: usize) -> M { vec![vec![Z0; n]; n] }
fn eye(n: usize) -> M { let mut m = zeros(n); for i in 0..n { m[i][i] = r(1.0); } m }
fn mm(a: &M, b: &M) -> M { let n = a.len(); let mut c = zeros(n); for i in 0..n { for k in 0..n { if a[i][k] == Z0 { continue; } for j in 0..n { c[i][j] = c[i][j] + a[i][k] * b[k][j]; } } } c }
fn madd(a: &M, b: &M, s: f64) -> M { a.iter().zip(b).map(|(x, y)| x.iter().zip(y).map(|(u, v)| *u + r(s) * *v).collect()).collect() }
fn scale(a: &M, s: f64) -> M { a.iter().map(|x| x.iter().map(|u| r(s) * *u).collect()).collect() }
fn kron(a: &M, b: &M) -> M { let (n, m) = (a.len(), b.len()); let mut c = zeros(n * m); for i in 0..n { for j in 0..n { for k in 0..m { for l in 0..m { c[i * m + k][j * m + l] = a[i][j] * b[k][l]; } } } } c }
fn maxdiff(a: &M, b: &M) -> f64 { a.iter().zip(b).flat_map(|(x, y)| x.iter().zip(y).map(|(u, v)| ((u.re - v.re).powi(2) + (u.im - v.im).powi(2)).sqrt())).fold(0.0, f64::max) }

/// Spin matrices (Jx, Jy, Jz) for twice-spin i, basis m = j, j-1, ..., -j.
fn spin(i: usize) -> [M; 3] {
    let n = i + 1; let j = i as f64 / 2.0;
    let mut jp = zeros(n); let mut jz = zeros(n);
    for k in 0..n { let m = j - k as f64; jz[k][k] = r(m); if k > 0 { jp[k - 1][k] = r((j * (j + 1.0) - m * (m + 1.0)).sqrt()); } }
    let jm: M = (0..n).map(|a| (0..n).map(|b| jp[b][a]).collect()).collect();
    let jx = scale(&madd(&jp, &jm, 1.0), 0.5);
    let jy: M = (0..n).map(|a| (0..n).map(|b| { let d = jp[a][b] - jm[a][b]; C { re: d.im / 2.0, im: -d.re / 2.0 } }).collect()).collect();
    [jx, jy, jz]
}

fn graph_checks() {
    // sites v = x + 2y + 4z; bond (v,a) id 3v+a; plaquette (v,a,b)
    let sh = |v: usize, a: usize| v ^ (1 << a);
    let bond = |v: usize, a: usize| 3 * v + a;
    let mut plaq: Vec<(u32, u8, String)> = Vec::new();
    for v in 0..8 { for a in 0..3 { for b in a + 1..3 {
        let bs = [bond(v, a), bond(sh(v, a), b), bond(sh(v, b), a), bond(v, b)];
        let mask = bs.iter().fold(0u32, |m, &x| m | (1 << x));
        let verts = [v, sh(v, a), sh(v, b), sh(sh(v, a), b)].iter().fold(0u8, |m, &x| m | (1 << x));
        plaq.push((mask, verts, format!("v{v} plane{a}{b}")));
    } } }
    let mut masks: Vec<u32> = plaq.iter().map(|p| p.0).collect(); masks.sort(); masks.dedup();
    let four = plaq.iter().all(|p| p.0.count_ones() == 4);
    let mut same_vertices = 0; let mut example = String::new();
    for i in 0..24 { for j in i + 1..24 { if plaq[i].1 == plaq[j].1 && plaq[i].0 != plaq[j].0 { same_vertices += 1; if example.is_empty() { example = format!("{} and {}", plaq[i].2, plaq[j].2); } } } }
    println!("2^3 graph: 24 bonds, {} plaquettes, {} distinct supports, four distinct bonds each: {four}; pairs with equal vertex sets but different bonds: {same_vertices} (e.g. {example})", plaq.len(), masks.len());
    // all 2^24 subsets by Gray code
    let mut count = [0u64; 25];
    let (mut boundary, mut size) = (0u32, 0usize);
    count[0] += 1;
    for k in 1u32..(1 << 24) {
        let bit = k.trailing_zeros() as usize;
        boundary ^= plaq[bit].0;
        if (k ^ (k >> 1)) >> bit & 1 == 1 { size += 1 } else { size -= 1 }
        if boundary == 0 { count[size] += 1; }
    }
    let nz: Vec<(usize, u64)> = (0..25).filter(|&j| count[j] > 0).map(|j| (j, count[j])).collect();
    println!("closed mod-two plaquette subsets by size: {:?}; total {}", nz, count.iter().sum::<u64>());
    // sign (-1)^{sum_{b<a} v_b} on the positive a-bond from v
    let eta = |v: usize, a: usize| -> i32 { let s: usize = (0..a).map(|b| (v >> b) & 1).sum(); if s % 2 == 0 { 1 } else { -1 } };
    let mut all_negated = true;
    for v in 0..8 { for a in 0..3 { for b in a + 1..3 { if eta(v, a) * eta(sh(v, a), b) * eta(sh(v, b), a) * eta(v, b) != -1 { all_negated = false; } } } }
    println!("the staggered sign negates every plaquette: {all_negated}");
}

fn eq2_checks() {
    let sig = [vec![vec![Z0, r(1.0)], vec![r(1.0), Z0]], vec![vec![Z0, C { re: 0.0, im: -1.0 }], vec![C { re: 0.0, im: 1.0 }, Z0]], vec![vec![r(1.0), Z0], vec![Z0, r(-1.0)]]];
    let proj = |i: usize, e: i32| -> M {
        let js = spin(i); let d = (i + 1) as f64;
        let mut p = scale(&kron(&eye(i + 1), &eye(2)), (d + e as f64) / 2.0);
        for u in 0..3 { p = madd(&p, &kron(&js[u], &sig[u]), e as f64); }
        scale(&p, 1.0 / d)
    };
    let mut worst_proj: f64 = 0.0;
    for i in 0..=7 { for e in [-1i32, 1] { if i == 0 && e == -1 { continue; } let p = proj(i, e); worst_proj = worst_proj.max(maxdiff(&mm(&p, &p), &p)); } }
    let mut worst: f64 = 0.0; let mut cases = 0; let mut cases_k5 = 0;
    for i in 0..=7usize { for l in 0..=7usize { for e in [-1i32, 1] { for g in [-1i32, 1] {
        if (i == 0 && e == -1) || (l == 0 && g == -1) { continue; }
        let (di, dl) = (i + 1, l + 1);
        // space ordering: V_i (x) C2 (x) V_l (x) C2; contract the two C2 with eps = |01> - |10>
        let big = kron(&proj(i, e), &proj(l, g));
        let n = di * dl;
        let idx = |a: usize, s: usize, b: usize, t: usize| ((a * 2 + s) * dl + b) * 2 + t;
        let eps = |s: usize, t: usize| -> f64 { if s == 0 && t == 1 { 1.0 } else if s == 1 && t == 0 { -1.0 } else { 0.0 } };
        let mut o = zeros(n);
        for a in 0..di { for b in 0..dl { for a2 in 0..di { for b2 in 0..dl {
            let mut acc = Z0;
            for s in 0..2 { for t in 0..2 { let e1 = eps(s, t); if e1 == 0.0 { continue; } for s2 in 0..2 { for t2 in 0..2 { let e2 = eps(s2, t2); if e2 == 0.0 { continue; }
                acc = acc + r(e1 * e2) * big[idx(a, s, b, t)][idx(a2, s2, b2, t2)];
            } } } }
            o[a * dl + b][a2 * dl + b2] = acc;
        } } } }
        // sum_a R(a) Pi_a via the Casimir on V_i (x) V_l
        let (ji, jl) = (spin(i), spin(l));
        let mut jtot2 = zeros(n);
        for u in 0..3 { let t = madd(&kron(&ji[u], &eye(dl)), &kron(&eye(di), &jl[u]), 1.0); jtot2 = madd(&jtot2, &mm(&t, &t), 1.0); }
        let chans: Vec<usize> = ((i as i64 - l as i64).unsigned_abs() as usize..=i + l).step_by(2).collect();
        let cas = |a: usize| (a * (a + 2)) as f64 / 4.0;
        let mut rhs = zeros(n);
        for &a in &chans {
            let mut pa = eye(n);
            for &b in &chans { if b != a { pa = mm(&pa, &scale(&madd(&jtot2, &eye(n), -cas(b)), 1.0 / (cas(a) - cas(b)))); } }
            let (cc, ci, cl) = ((a * (a + 2)) as f64, (i * (i + 2)) as f64, (l * (l + 2)) as f64);
            let u = 2.0 * (di as f64 + e as f64) * (dl as f64 + g as f64) - (e * g) as f64 * (cc - ci - cl);
            rhs = madd(&rhs, &pa, u / (4.0 * di as f64 * dl as f64));
            cases += 1; if i <= 5 && l <= 5 { cases_k5 += 1; }
        }
        worst = worst.max(maxdiff(&o, &rhs));
    } } } }
    println!("P_(i,e) idempotent for i <= 7: worst |P^2 - P| {worst_proj:.1e}");
    println!("equation (2) as an operator identity on V_i (x) V_l, i,l <= 7, all shifts and channels ({cases} channel values; {cases_k5} with i,l <= 5): worst entry error {worst:.1e}");
    // hand tests on a single plaquette graph (four 2-valent vertices)
    let u = |i: f64, e: f64, l: f64, g: f64, a: f64| 2.0 * (i + 1.0 + e) * (l + 1.0 + g) - e * g * (a * (a + 2.0) - i * (i + 2.0) - l * (l + 2.0));
    let rr = |i: f64, e: f64, l: f64, g: f64, a: f64| u(i, e, l, g, a) / (4.0 * (i + 1.0) * (l + 1.0));
    let t1 = (1.0f64 / 2.0).powi(4) * rr(0.0, 1.0, 0.0, 1.0, 0.0).powi(4);
    let t2 = (2.0f64 / 1.0).powi(4) * rr(1.0, -1.0, 1.0, -1.0, 0.0).powi(4);
    let t3 = (2.0f64 / 3.0).powi(4) * rr(1.0, 1.0, 1.0, 1.0, 0.0).powi(4);
    let t4 = u(1.0, 1.0, 1.0, -1.0, 0.0);
    println!("single plaquette: |<loop 1|X|0>|^2 = {t1} (exact 1); |<0|X|loop 1>|^2 = {t2} (exact 1); |<loop 2|X|loop 1>|^2 = {t3} (exact 1); mixed shift at a two-valent vertex U = {t4} (exact 0)");
}

fn coefficient_checks() {
    // random positive diagonal D and real symmetric X, q = 6; exact s^2 coefficient by truncated products
    let n = 7usize; let q = 6usize;
    let mut seed = 12345u64; let mut rnd = || { seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); ((seed >> 11) as f64) / ((1u64 << 53) as f64) };
    let dvals: Vec<f64> = (0..n).map(|_| 0.2 + rnd()).collect();
    let mut x = zeros(n); for a in 0..n { for b in a..n { let v = rnd() * 2.0 - 1.0; x[a][b] = r(v); x[b][a] = r(v); } }
    let d = { let mut m = zeros(n); for a in 0..n { m[a][a] = r(dvals[a]); } m };
    let x2 = scale(&x, 0.5);
    let e = [eye(n), x2.clone(), scale(&mm(&x2, &x2), 0.5)]; // e^{sX/2} through s^2
    let de: Vec<M> = e.iter().map(|m| mm(&d, m)).collect();
    let mut acc = [eye(n), zeros(n), zeros(n)];
    for _ in 0..q { let mut nx = [zeros(n), zeros(n), zeros(n)]; for p in 0..3 { for s in 0..3 - p { nx[p + s] = madd(&nx[p + s], &mm(&acc[p], &de[s]), 1.0); } } acc = nx; }
    let exact: f64 = (0..n).map(|a| acc[2][a][a].re).sum();
    let dp = |k: usize| { let mut m = zeros(n); for a in 0..n { m[a][a] = r(dvals[a].powi(k as i32)); } m };
    let g = |dd: usize| -> f64 { let m = mm(&mm(&mm(&x, &dp(dd)), &x), &dp(q - dd)); (0..n).map(|a| m[a][a].re).sum() };
    let formula = q as f64 / 8.0 * (0..q).map(g).sum::<f64>();
    let folded = q as f64 / 8.0 * (0..=q / 2).map(|dd| if dd == 0 || dd == q / 2 { 1.0 } else { 2.0 } * g(dd)).sum::<f64>();
    let wrong_c = q as f64 / 8.0 * (0..=q / 2).map(|dd| if dd == 0 { 1.0 } else { 2.0 } * g(dd)).sum::<f64>();
    let wrong_q = q as f64 / 4.0 * (0..q).map(g).sum::<f64>();
    println!("s^2 coefficient, q=6, random D and X: exact {exact:.15}; (1) unfolded {formula:.15}; (1) folded {folded:.15}; negative controls: c_(q/2)=2 gives {wrong_c:.6}, factor q/4 gives {wrong_q:.6}");
}

fn main() {
    println!("YM-R428c C3 review controls (Claude; from the note at 436213bd)");
    graph_checks();
    eq2_checks();
    coefficient_checks();
}
