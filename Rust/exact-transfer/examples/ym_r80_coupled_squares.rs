//! YM-R80: the Wilson transfer on two adjacent spatial squares (open 1-by-2 rectangle,
//! seven links, two plaquettes), periodic time, equal couplings.
//!
//! From Rust/exact-transfer:
//!     cargo run --release --offline --example ym_r80_coupled_squares -- <mode>
//! Modes:
//!   shared-edge GROUP A B
//!       Exact check of the reduced two-holonomy kernel
//!           K((A,B),(A',B')) = sum_{h,h'} k(h' h^-1) k3(A h' A'^-1 h^-1) k3(B h' B'^-1 h^-1)
//!       (shared link = one kernel between the two trivalent-vertex time links, residual color =
//!       the sum over h) against the original seven-link transfer with all six vertex averages,
//!       over a finite subgroup of SU(2): GROUP = q8 (quaternion group) or dic3 (binary dihedral,
//!       order 12). Plaquette weight w(g) = (A/B)^{2(1 - tau(g))}, tau = tr/2, scaled to integers.
//!       Method 1: seven-link temporal-gauge transfer V * (x)_e conv_e on gauge-orbit indicators;
//!                 orbits found by union-find under single-vertex gauge moves (no tree gauge).
//!       Method 2: the reduced kernel above on G x G.
//!       Method 3 (period 1 only): brute-force sum of the full period-one lattice in a maximal
//!                 spatial-tree gauge (no transfer matrix).
//!       Controls: shared-link kernel replaced by 1 or by k*k; residual color sum omitted.
//!   gauss
//!       Closed-form Gaussian spectra for the rectangle, the square and the 1-by-n strips.
//!
//! All Z_m are exact rationals with normalized Haar measure; the common constant of the
//! integer weights cancels from the purity Z_{2m}/Z_m^2.
use std::env;

use exact_transfer::exact::{ratio_to_f64, Q};
use num_bigint::BigInt;
use num_traits::{One, Zero};

// ---------------------------------------------------------------- finite subgroups of SU(2)

struct Group {
    n: usize,
    mul: Vec<Vec<usize>>,
    inv: Vec<usize>,
    /// e(g) = 2 (1 - tau(g)) in {0, 1, 2, 3, 4}
    e: Vec<u32>,
    gens: Vec<usize>,
    id: usize,
}

fn qmul(a: [f64; 4], b: [f64; 4]) -> [f64; 4] {
    [
        a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3],
        a[0] * b[1] + a[1] * b[0] + a[2] * b[3] - a[3] * b[2],
        a[0] * b[2] - a[1] * b[3] + a[2] * b[0] + a[3] * b[1],
        a[0] * b[3] + a[1] * b[2] - a[2] * b[1] + a[3] * b[0],
    ]
}

fn find(elems: &[[f64; 4]], x: [f64; 4]) -> Option<usize> {
    elems.iter().position(|y| (0..4).all(|k| (x[k] - y[k]).abs() < 1e-9))
}

fn build_group(name: &str) -> Group {
    let gens_q: Vec<[f64; 4]> = match name {
        "q8" => vec![[0.0, 1.0, 0.0, 0.0], [0.0, 0.0, 1.0, 0.0]],
        "dic3" => {
            let t = std::f64::consts::PI / 3.0;
            vec![[t.cos(), t.sin(), 0.0, 0.0], [0.0, 0.0, 1.0, 0.0]]
        }
        _ => panic!("group must be q8 or dic3"),
    };
    let mut elems: Vec<[f64; 4]> = vec![[1.0, 0.0, 0.0, 0.0]];
    let mut k = 0;
    while k < elems.len() {
        for g in &gens_q {
            let p = qmul(elems[k], *g);
            if find(&elems, p).is_none() {
                elems.push(p);
            }
        }
        k += 1;
    }
    let n = elems.len();
    let mul: Vec<Vec<usize>> = (0..n)
        .map(|a| (0..n).map(|b| find(&elems, qmul(elems[a], elems[b])).expect("closure")).collect())
        .collect();
    let id = 0;
    let inv: Vec<usize> = (0..n).map(|a| (0..n).find(|&b| mul[a][b] == id).expect("inverse")).collect();
    let e: Vec<u32> = elems
        .iter()
        .map(|x| {
            let v = 2.0 * (1.0 - x[0]);
            let r = v.round();
            assert!((v - r).abs() < 1e-9);
            r as u32
        })
        .collect();
    let gens: Vec<usize> = gens_q.iter().map(|g| find(&elems, *g).unwrap()).collect();
    Group { n, mul, inv, e, gens, id }
}

// ---------------------------------------------------------------- exact helpers

fn big(x: u128) -> BigInt {
    BigInt::from(x)
}

fn matmul(a: &[Vec<BigInt>], b: &[Vec<BigInt>]) -> Vec<Vec<BigInt>> {
    let n = a.len();
    let mut c = vec![vec![BigInt::zero(); n]; n];
    for i in 0..n {
        for k in 0..n {
            if a[i][k].is_zero() {
                continue;
            }
            for j in 0..n {
                c[i][j] += &a[i][k] * &b[k][j];
            }
        }
    }
    c
}

fn trace(a: &[Vec<BigInt>]) -> BigInt {
    (0..a.len()).fold(BigInt::zero(), |s, i| s + &a[i][i])
}

/// Tr(M^m) for m = 1..=4.
fn power_traces(m: &[Vec<BigInt>]) -> Vec<BigInt> {
    let m2 = matmul(m, m);
    let m3 = matmul(&m2, m);
    let m4 = matmul(&m2, &m2);
    vec![trace(m), trace(&m2), trace(&m3), trace(&m4)]
}

fn pow_big(base: usize, exp: usize) -> BigInt {
    let mut r = BigInt::one();
    for _ in 0..exp {
        r *= BigInt::from(base);
    }
    r
}

fn qf(x: &Q) -> f64 {
    ratio_to_f64(x.numer(), x.denom())
}

fn show(x: &Q) -> String {
    format!("{:.15}", qf(x))
}

// ---------------------------------------------------------------- the rectangle

// Vertices: v00=0, v10=1, v20=2, v01=3, v11=4, v21=5.
// Links (source, target): b1, b2, t1, t2, l, s (shared), r.
const LINKS: [(usize, usize); 7] = [(0, 1), (1, 2), (3, 4), (4, 5), (0, 3), (1, 4), (2, 5)];
const B1: usize = 0;
const B2: usize = 1;
const T1: usize = 2;
const T2: usize = 3;
const L: usize = 4;
const S: usize = 5;
const R: usize = 6;

fn plaquettes(g: &Group, u: &[usize; 7]) -> (usize, usize) {
    let m = |a: usize, b: usize| g.mul[a][b];
    let i = |a: usize| g.inv[a];
    // P_L = b1 s t1^-1 l^-1, P_R = b2 r t2^-1 s^-1 (counterclockwise)
    let pl = m(m(m(u[B1], u[S]), i(u[T1])), i(u[L]));
    let pr = m(m(m(u[B2], u[R]), i(u[T2])), i(u[S]));
    (pl, pr)
}

fn decode(n: usize, mut idx: usize) -> [usize; 7] {
    let mut u = [0usize; 7];
    for slot in u.iter_mut() {
        *slot = idx % n;
        idx /= n;
    }
    u
}

fn encode(n: usize, u: &[usize; 7]) -> usize {
    u.iter().rev().fold(0, |acc, &x| acc * n + x)
}

fn uf_find(p: &mut [u32], mut x: usize) -> usize {
    while p[x] as usize != x {
        let nx = p[x] as usize;
        p[x] = p[nx];
        x = nx;
    }
    x
}

/// Method 1: orbit-indicator matrix of V * (tensor of link convolutions) on the seven-link space.
fn method_seven_link(g: &Group, w: &[u128]) -> (usize, Vec<Vec<BigInt>>) {
    let n = g.n;
    let total = n.pow(7);
    let mut parent: Vec<u32> = (0..total as u32).collect();
    for idx in 0..total {
        let u = decode(n, idx);
        for v in 0..6 {
            for &gamma in &g.gens {
                let mut u2 = u;
                for (e, &(s, t)) in LINKS.iter().enumerate() {
                    if s == v {
                        u2[e] = g.mul[gamma][u2[e]];
                    }
                    if t == v {
                        u2[e] = g.mul[u2[e]][g.inv[gamma]];
                    }
                }
                let j = encode(n, &u2);
                let (ra, rb) = (uf_find(&mut parent, idx), uf_find(&mut parent, j));
                if ra != rb {
                    parent[ra.max(rb)] = ra.min(rb) as u32;
                }
            }
        }
    }
    let mut orbit_of = vec![u32::MAX; total];
    let mut reps: Vec<[usize; 7]> = Vec::new();
    let mut root_id: std::collections::HashMap<usize, u32> = std::collections::HashMap::new();
    for idx in 0..total {
        let r = uf_find(&mut parent, idx);
        let next = root_id.len() as u32;
        let id = *root_id.entry(r).or_insert(next);
        if id as usize == reps.len() {
            reps.push(decode(n, idx));
        }
        orbit_of[idx] = id;
    }
    drop(parent);
    let norb = reps.len();
    // wd[x][y] = w(x y^-1)
    let wd: Vec<Vec<u64>> = (0..n).map(|x| (0..n).map(|y| w[g.mul[x][g.inv[y]]] as u64).collect()).collect();
    let mut sums = vec![vec![0u128; norb]; norb];
    for idx in 0..total {
        let up = decode(n, idx);
        let o = orbit_of[idx] as usize;
        for (op, rep) in reps.iter().enumerate() {
            let mut prod: u64 = 1;
            for e in 0..7 {
                prod *= wd[rep[e]][up[e]];
            }
            sums[op][o] += prod as u128;
        }
    }
    let mat: Vec<Vec<BigInt>> = (0..norb)
        .map(|op| {
            let (pl, pr) = plaquettes(g, &reps[op]);
            let v = w[pl] * w[pr];
            (0..norb).map(|o| big(v) * big(sums[op][o])).collect()
        })
        .collect();
    (norb, mat)
}

#[derive(Clone, Copy, PartialEq)]
enum Variant {
    Correct,
    SharedUniform,
    SharedDoubled,
    NoColorAverage,
}

/// Method 2: the reduced kernel (2) on G x G, with V(A,B) = w(A) w(B).
fn method_reduced(g: &Group, w: &[u128], variant: Variant) -> Vec<Vec<BigInt>> {
    let n = g.n;
    let conv = |f: &[u128], h: &[u128]| -> Vec<u128> {
        (0..n).map(|x| (0..n).map(|y| f[g.mul[x][g.inv[y]]] * h[y]).sum()).collect()
    };
    let w2 = conv(w, w);
    let w3 = conv(&w2, w);
    let shared: Vec<u128> = match variant {
        Variant::SharedUniform => vec![1; n],
        Variant::SharedDoubled => w2.clone(),
        _ => w.to_vec(),
    };
    let m = |a: usize, b: usize| g.mul[a][b];
    let hs: Vec<usize> = if variant == Variant::NoColorAverage { vec![g.id] } else { (0..n).collect() };
    let dim = n * n;
    let mut mat = vec![vec![BigInt::zero(); dim]; dim];
    for a in 0..n {
        for b in 0..n {
            let v = w[a] * w[b];
            for ap in 0..n {
                for bp in 0..n {
                    let mut s: u128 = 0;
                    for &h in &hs {
                        let hi = g.inv[h];
                        for hp in 0..n {
                            let x = m(m(m(a, hp), g.inv[ap]), hi);
                            let y = m(m(m(b, hp), g.inv[bp]), hi);
                            s += shared[m(hp, hi)] * w3[x] * w3[y];
                        }
                    }
                    mat[a * n + b][ap * n + bp] = big(v) * big(s);
                }
            }
        }
    }
    mat
}

/// Method 3: period-one lattice, brute force. Spatial tree links b1, l, b2, r, s fixed to 1;
/// free: t1, t2 and the six temporal loops g_v. Returns the integer sum (normalize by n^8).
fn method_period_one(g: &Group, w: &[u128]) -> u128 {
    let n = g.n;
    let mut total: u128 = 0;
    let free = n.pow(8);
    for idx in 0..free {
        let mut k = idx;
        let mut u = [g.id; 7];
        u[T1] = k % n;
        k /= n;
        u[T2] = k % n;
        k /= n;
        let mut gv = [0usize; 6];
        for slot in gv.iter_mut() {
            *slot = k % n;
            k /= n;
        }
        let (pl, pr) = plaquettes(g, &u);
        let mut prod: u128 = w[pl] * w[pr];
        for (e, &(s, t)) in LINKS.iter().enumerate() {
            // temporal plaquette U_e g_t U_e^-1 g_s^-1
            let p = g.mul[g.mul[g.mul[u[e]][gv[t]]][g.inv[u[e]]]][g.inv[gv[s]]];
            prod *= w[p];
        }
        total += prod;
    }
    total
}

fn run_shared_edge(name: &str, a: u128, b: u128) {
    let g = build_group(name);
    let n = g.n;
    let w: Vec<u128> = g.e.iter().map(|&e| a.pow(e) * b.pow(4 - e)).collect();
    println!("YM-R80 shared-edge check: group {} of order {}, weight (a/b)^(2(1-tau)) with a/b = {}/{}", name, n, a, b);
    let mut counts = [0usize; 5];
    for &e in &g.e {
        counts[e as usize] += 1;
    }
    println!("class counts by 2(1-tau) = 0..4: {:?}", counts);

    let (norb, m1) = method_seven_link(&g, &w);
    println!("method 1 (seven-link transfer, union-find orbits): {} gauge orbits of G^7", norb);
    let t1 = power_traces(&m1);
    let z1: Vec<Q> = (0..4).map(|k| Q::new(t1[k].clone(), pow_big(n, 7 * (k + 1)))).collect();

    let m2 = method_reduced(&g, &w, Variant::Correct);
    let t2 = power_traces(&m2);
    let z2: Vec<Q> = (0..4).map(|k| Q::new(t2[k].clone(), pow_big(n, 8 * (k + 1)))).collect();

    for k in 0..4 {
        println!(
            "Z_{}: seven-link {} | reduced {} | equal: {}",
            k + 1,
            show(&z1[k]),
            show(&z2[k]),
            z1[k] == z2[k]
        );
    }
    println!("Z_1 exact (reduced) = {}", z2[0]);
    println!("Z_2 exact (reduced) = {}", z2[1]);

    let s3 = method_period_one(&g, &w);
    let z3 = Q::new(big(s3), pow_big(n, 8));
    println!("method 3 (period-one lattice, brute force over n^8 = {} terms): Z_1 = {} | equals method 1: {} | equals method 2: {}",
        n.pow(8), show(&z3), z3 == z1[0], z3 == z2[0]);

    let purity = |z: &[Q], m: usize| -> Q { z[2 * m - 1].clone() / (z[m - 1].clone() * z[m - 1].clone()) };
    let p1 = purity(&z2, 1);
    let p2 = purity(&z2, 2);
    println!(
        "purity Z_2/Z_1^2 = {} (H_1 = {:.12}); Z_4/Z_2^2 = {} (H_2 = {:.12})",
        show(&p1),
        -qf(&p1).ln(),
        show(&p2),
        -qf(&p2).ln()
    );
    for (label, var) in [
        ("shared-link kernel replaced by 1", Variant::SharedUniform),
        ("shared-link kernel replaced by k*k", Variant::SharedDoubled),
        ("residual color average omitted", Variant::NoColorAverage),
    ] {
        let mc = method_reduced(&g, &w, var);
        let tc = power_traces(&mc);
        // normalization of the control is irrelevant for the purity
        let zc: Vec<Q> = (0..4).map(|k| Q::new(tc[k].clone(), BigInt::one())).collect();
        let pc1 = purity(&zc, 1);
        let pc2 = purity(&zc, 2);
        println!(
            "control ({}): Z_2/Z_1^2 = {} (differs: {}), Z_4/Z_2^2 = {} (differs: {})",
            label,
            show(&pc1),
            pc1 != p1,
            show(&pc2),
            pc2 != p2
        );
    }
}

// ---------------------------------------------------------------- Gaussian closed forms

fn t_of(mu: f64) -> f64 {
    ((mu + 2.0) - (mu * (mu + 4.0)).sqrt()) / 2.0
}

fn run_gauss() {
    let (t3, t4, t5) = (t_of(3.0), t_of(4.0), t_of(5.0));
    println!("YM-R80 Gaussian limit (closed forms, f64)");
    println!("t_3 = {:.12}  t_4 = q = {:.12}  t_5 = {:.12}", t3, t4, t5);
    println!("checks: (5-sqrt21)/2 = {:.12}, 3-2sqrt2 = {:.12}, (7-3sqrt5)/2 = {:.12}",
        (5.0 - 21f64.sqrt()) / 2.0, 3.0 - 2.0 * 2f64.sqrt(), (7.0 - 3.0 * 5f64.sqrt()) / 2.0);
    let levels = [("t3^2", t3 * t3), ("t3 t5", t3 * t5), ("t5^2", t5 * t5), ("square q^2", t4 * t4)];
    for (name, x) in levels {
        println!("ratio {:<10} = {:.10}   energy = {:.6}", name, x, -x.ln());
    }
    println!("soft/square ratio t3^2/q^2 = {:.6}; gap difference = {:.6}", t3 * t3 / (t4 * t4), (t3 * t3 / (t4 * t4)).ln());
    let ztil = |k: i32| 1.0 / ((1.0 - t3.powi(2 * k)) * (1.0 - (t3 * t5).powi(k)) * (1.0 - t5.powi(2 * k)));
    let b2 = ztil(2) - 1.0;
    let b2sq = 1.0 / (1.0 - t4.powi(4)) - 1.0;
    println!("B_inf^2 rectangle = {:.10} (B = {:.8}); square = {:.10} (B = {:.8})", b2, b2.sqrt(), b2sq, b2sq.sqrt());
    for m in 2..=6 {
        let hr: f64 = [t3 * t3, t3 * t5, t5 * t5].iter().map(|x| ((1.0 + x.powi(m)) / (1.0 - x.powi(m))).ln()).sum();
        let hz = 2.0 * ztil(m).ln() - ztil(2 * m).ln();
        let hs = ((1.0 + (t4 * t4).powi(m)) / (1.0 - (t4 * t4).powi(m))).ln();
        println!("m = {}: H_m rectangle = {:.10e} (from Z-tilde: {:.10e}), square = {:.10e}, 2 B^m = {:.4e}", m, hr, hz, hs, 2.0 * b2.sqrt().powi(m));
    }
    println!("open 1-by-n strips: mu_1 = 4 - 2 cos(pi/(n+1)), lowest singlet ratio t(mu_1)^2, gap");
    for nn in [1usize, 2, 3, 4, 5, 6, 8, 10, 20, 100] {
        let mu = 4.0 - 2.0 * (std::f64::consts::PI / (nn as f64 + 1.0)).cos();
        let t = t_of(mu);
        println!("n = {:>3}: mu_1 = {:.8}  ratio = {:.8}  gap = {:.6}", nn, mu, t * t, -2.0 * t.ln());
    }
    let t = t_of(2.0);
    println!("n = inf: mu_1 = 2  ratio = {:.8} (7-4sqrt3 = {:.8})  gap = {:.6}", t * t, 7.0 - 4.0 * 3f64.sqrt(), -2.0 * t.ln());
    for ll in [2usize, 4, 8, 16, 32] {
        let mu = 4.0 - 4.0 * (std::f64::consts::PI / (ll as f64 + 1.0)).cos();
        let t = t_of(mu);
        println!("open L-by-L grid, L = {:>2}: mu_min = {:.8}  gap = {:.6}  (2 sqrt2 pi/(L+1) = {:.6})",
            ll, mu, -2.0 * t.ln(), 2.0 * 2f64.sqrt() * std::f64::consts::PI / (ll as f64 + 1.0));
    }
}

// ---------------------------------------------------------------- SU(2) spin-network transfer (f64)
//
// Basis |a,J,b> (doubled spins of the left path, the shared link and the right path; triangle
// rule, a+J+b even), orthonormal. K|a,J,b> = rho_{a+1}^3 rho_{J+1} rho_{b+1}^3 |a,J,b>. The
// multiplication by chi_k(A) has the nonnegative elements
//     <a',J',b| chi_k(A) |a,J,b> = sqrt(d_a d_a' d_J d_J') {a J b; J' a' k}^2,
// taken from the unmerged two-square calculation of YM-R72 and checked here again against
// explicit Clebsch-Gordan sums. V_A = exp((beta/2) chi_{1/2}(A)) is summed as a Taylor series with
// nonnegative terms on an extended domain; V = V_A V_B. The transfer is A = K^{1/2} V K^{1/2}
// (same nonzero spectrum as T_beta), truncated to the states with K >= eps.

#[path = "../../lattice-gauge/src/character.rs"]
#[allow(dead_code)]
mod character;
use character::bessel_i_scaled;
use std::collections::HashMap;

struct LogFact {
    t: Vec<f64>,
}
impl LogFact {
    fn new(n: usize) -> Self {
        let mut t = vec![0.0; n + 1];
        for k in 1..=n {
            t[k] = t[k - 1] + (k as f64).ln();
        }
        LogFact { t }
    }
    fn f(&self, n: i64) -> f64 {
        assert!(n >= 0);
        self.t[n as usize]
    }
}

fn tri(a: i64, b: i64, c: i64) -> bool {
    a >= 0 && b >= 0 && c >= 0 && a + b >= c && a + c >= b && b + c >= a && (a + b + c) % 2 == 0
}

/// Wigner 6j symbol, doubled arguments, Racah sum.
fn six_j(lf: &LogFact, j: [i64; 6]) -> f64 {
    let [j1, j2, j3, j4, j5, j6] = j;
    if !(tri(j1, j2, j3) && tri(j1, j5, j6) && tri(j4, j2, j6) && tri(j4, j5, j3)) {
        return 0.0;
    }
    let delta = |a: i64, b: i64, c: i64| -> f64 {
        0.5 * (lf.f((a + b - c) / 2) + lf.f((a - b + c) / 2) + lf.f((-a + b + c) / 2) - lf.f((a + b + c) / 2 + 1))
    };
    let pre = delta(j1, j2, j3) + delta(j1, j5, j6) + delta(j4, j2, j6) + delta(j4, j5, j3);
    let al = [(j1 + j2 + j3) / 2, (j1 + j5 + j6) / 2, (j4 + j2 + j6) / 2, (j4 + j5 + j3) / 2];
    let be = [(j1 + j2 + j4 + j5) / 2, (j2 + j3 + j5 + j6) / 2, (j3 + j1 + j6 + j4) / 2];
    let tmin = *al.iter().max().unwrap();
    let tmax = *be.iter().min().unwrap();
    let mut s = 0.0;
    for t in tmin..=tmax {
        let mut l = lf.f(t + 1) + pre;
        for a in al {
            l -= lf.f(t - a);
        }
        for b in be {
            l -= lf.f(b - t);
        }
        let term = l.exp();
        s += if t % 2 == 0 { term } else { -term };
    }
    s
}

/// Clebsch-Gordan coefficient <j1 m1 j2 m2 | J M>, doubled arguments, Racah formula.
fn cg(lf: &LogFact, j1: i64, m1: i64, j2: i64, m2: i64, jj: i64, mm: i64) -> f64 {
    if m1 + m2 != mm || !tri(j1, j2, jj) || m1.abs() > j1 || m2.abs() > j2 || mm.abs() > jj {
        return 0.0;
    }
    if (j1 + m1) % 2 != 0 || (j2 + m2) % 2 != 0 || (jj + mm) % 2 != 0 {
        return 0.0;
    }
    let h = |x: i64| -> i64 { x / 2 };
    let pre = 0.5
        * (((jj + 1) as f64).ln() + lf.f(h(j1 + j2 - jj)) + lf.f(h(j1 - j2 + jj)) + lf.f(h(-j1 + j2 + jj))
            - lf.f(h(j1 + j2 + jj) + 1)
            + lf.f(h(j1 + m1))
            + lf.f(h(j1 - m1))
            + lf.f(h(j2 + m2))
            + lf.f(h(j2 - m2))
            + lf.f(h(jj + mm))
            + lf.f(h(jj - mm)));
    let mut s = 0.0;
    let kmin = 0.max(-h(jj - j2 + m1)).max(-h(jj - j1 - m2));
    let kmax = h(j1 + j2 - jj).min(h(j1 - m1)).min(h(j2 + m2));
    for k in kmin..=kmax {
        let args = [k, h(j1 + j2 - jj) - k, h(j1 - m1) - k, h(j2 + m2) - k, h(jj - j2 + m1) + k, h(jj - j1 - m2) + k];
        let l: f64 = args.iter().map(|&x| lf.f(x)).sum();
        let term = (pre - l).exp();
        s += if k % 2 == 0 { term } else { -term };
    }
    s
}

/// <a',J',b| chi_{1/2}(A) |a,J,b> from the 6j formula.
fn x_half(lf: &LogFact, ap: i64, jp: i64, a: i64, j: i64, s: i64) -> f64 {
    if !(tri(a, j, s) && tri(ap, jp, s)) || (ap - a).abs() != 1 || (jp - j).abs() != 1 {
        return 0.0;
    }
    let w = six_j(lf, [a, j, s, jp, ap, 1]);
    (((a + 1) * (ap + 1) * (j + 1) * (jp + 1)) as f64).sqrt() * w * w
}

/// The same element from explicit Clebsch-Gordan sums: chi_{1/2}(A) psi_{aJb} expanded with the
/// isometry V_1 (x) V_a -> V_a', then the overlap with psi_{a'J'b}, normalized.
fn x_half_cg(lf: &LogFact, ap: i64, jp: i64, a: i64, j: i64, b: i64) -> f64 {
    if !(tri(a, j, b) && tri(ap, jp, b)) {
        return 0.0;
    }
    let mut total = 0.0;
    for s in [-1i64, 1] {
        for al in (-a..=a).step_by(2) {
            for alp in (-a..=a).step_by(2) {
                let (be, bep) = (s + al, s + alp);
                if be.abs() > ap || bep.abs() > ap {
                    continue;
                }
                let c1 = cg(lf, 1, s, a, al, ap, be);
                let c2 = cg(lf, 1, s, a, alp, ap, bep);
                if c1 == 0.0 || c2 == 0.0 {
                    continue;
                }
                for ga in (-b..=b).step_by(2) {
                    for gap in (-b..=b).step_by(2) {
                        if al + ga != alp + gap || (al + ga).abs() > j {
                            continue;
                        }
                        let pj = cg(lf, a, al, b, ga, j, al + ga) * cg(lf, a, alp, b, gap, j, alp + gap);
                        if be + ga != bep + gap || (be + ga).abs() > jp {
                            continue;
                        }
                        let pjp = cg(lf, ap, be, b, ga, jp, be + ga) * cg(lf, ap, bep, b, gap, jp, bep + gap);
                        total += pj * pjp * c1 * c2;
                    }
                }
            }
        }
    }
    let raw = total / (((ap + 1) * (b + 1)) as f64);
    let n = ((j + 1) as f64 / ((a + 1) * (b + 1)) as f64).sqrt();
    let np = ((jp + 1) as f64 / ((ap + 1) * (b + 1)) as f64).sqrt();
    raw / (n * np)
}

/// exp(t chi_{1/2}) on the pairs (x, y) = (path spin, shared spin) with spectator s, restricted to
/// x <= xin, computed on the extended domain x <= xin + ext (nonnegative Taylor terms).
struct Fs {
    index: HashMap<(i64, i64), usize>,
    m: Vec<Vec<f64>>,
}

fn build_fs(lf: &LogFact, s: i64, xin: i64, ext: i64, t: f64) -> Fs {
    let xe = xin + ext;
    let mut dom: Vec<(i64, i64)> = Vec::new();
    for x in 0..=xe {
        for y in (x - s).abs()..=(x + s) {
            if tri(x, y, s) {
                dom.push((x, y));
            }
        }
    }
    let idx: HashMap<(i64, i64), usize> = dom.iter().enumerate().map(|(k, &v)| (v, k)).collect();
    let nbr: Vec<Vec<(usize, f64)>> = dom
        .iter()
        .map(|&(x, y)| {
            let mut v = Vec::new();
            for dx in [-1i64, 1] {
                for dy in [-1i64, 1] {
                    if let Some(&k) = idx.get(&(x + dx, y + dy)) {
                        let e = x_half(lf, x + dx, y + dy, x, y, s);
                        if e != 0.0 {
                            v.push((k, e));
                        }
                    }
                }
            }
            v
        })
        .collect();
    let inner: Vec<(i64, i64)> = dom.iter().cloned().filter(|&(x, _)| x <= xin).collect();
    let index: HashMap<(i64, i64), usize> = inner.iter().enumerate().map(|(k, &v)| (v, k)).collect();
    let n = dom.len();
    let mut m = vec![vec![0.0; inner.len()]; inner.len()];
    for (ci, c) in inner.iter().enumerate() {
        let mut term = vec![0.0; n];
        term[idx[c]] = 1.0;
        let mut acc = term.clone();
        let mut k = 0.0;
        loop {
            k += 1.0;
            let mut next = vec![0.0; n];
            for (i, row) in nbr.iter().enumerate() {
                let ti = term[i];
                if ti == 0.0 {
                    continue;
                }
                for &(j, e) in row {
                    next[j] += e * ti * t / k;
                }
            }
            let sn: f64 = next.iter().sum();
            let sa: f64 = acc.iter().sum();
            for i in 0..n {
                acc[i] += next[i];
            }
            term = next;
            if (sn < 1e-18 * sa && k > 4.0 * t + 10.0) || k > 3000.0 {
                break;
            }
        }
        for (ri, r) in inner.iter().enumerate() {
            m[ri][ci] = acc[idx[r]];
        }
    }
    Fs { index, m }
}

fn rho(beta: f64, n: i64) -> f64 {
    bessel_i_scaled(n as u32, beta) / bessel_i_scaled(1, beta)
}

fn matvec(a: &[Vec<f64>], v: &[f64]) -> Vec<f64> {
    a.iter().map(|row| row.iter().zip(v).map(|(x, y)| x * y).sum()).collect()
}

/// Top `count` eigenvalues of a symmetric positive matrix by deflated power iteration.
fn top_eigen(a: &[Vec<f64>], count: usize, iters: usize) -> Vec<f64> {
    let n = a.len();
    let mut found: Vec<(f64, Vec<f64>)> = Vec::new();
    for _ in 0..count.min(n) {
        let mut v: Vec<f64> = (0..n).map(|i| 1.0 + 0.001 * ((i * 7919 % 101) as f64)).collect();
        let mut lam = 0.0;
        for _ in 0..iters {
            for (_, u) in &found {
                let d: f64 = u.iter().zip(&v).map(|(x, y)| x * y).sum();
                for i in 0..n {
                    v[i] -= d * u[i];
                }
            }
            let w = matvec(a, &v);
            let norm = w.iter().map(|x| x * x).sum::<f64>().sqrt();
            let vn = v.iter().map(|x| x * x).sum::<f64>().sqrt();
            lam = w.iter().zip(&v).map(|(x, y)| x * y).sum::<f64>() / (vn * vn);
            v = w.iter().map(|x| x / norm).collect();
        }
        for (_, u) in &found {
            let d: f64 = u.iter().zip(&v).map(|(x, y)| x * y).sum();
            for i in 0..n {
                v[i] -= d * u[i];
            }
        }
        let vn = v.iter().map(|x| x * x).sum::<f64>().sqrt();
        let v: Vec<f64> = v.iter().map(|x| x / vn).collect();
        found.push((lam, v));
    }
    found.into_iter().map(|(l, _)| l).collect()
}

fn run_spectrum(eps: f64, betas: &[f64]) {
    let lf = LogFact::new(4000);
    println!("YM-R80 two-square SU(2) transfer at lambda = beta, spin-network basis truncated at K >= {:.1e}", eps);
    let mut count = 0;
    let mut maxdiff: f64 = 0.0;
    for a in 0..=6i64 {
        for b in 0..=6i64 {
            for j in 0..=12i64 {
                for ap in [a - 1, a + 1] {
                    for jp in [j - 1, j + 1] {
                        if ap < 0 || jp < 0 || !tri(a, j, b) || !tri(ap, jp, b) {
                            continue;
                        }
                        let d = (x_half(&lf, ap, jp, a, j, b) - x_half_cg(&lf, ap, jp, a, j, b)).abs();
                        maxdiff = maxdiff.max(d);
                        count += 1;
                    }
                }
            }
        }
    }
    println!("check: chi_1/2 elements, 6j formula vs Clebsch-Gordan sums: {} elements, max |diff| = {:.3e}", count, maxdiff);
    let (t3, t5, q) = (t_of(3.0), t_of(5.0), t_of(4.0));
    println!("Gaussian limits: r2 -> t3^2 = {:.6}, r3 -> t3 t5 = {:.6}, r4 -> t5^2 = {:.6}, r5 -> t3^4 = {:.6}; B^2 -> {:.7}; H_2 -> {:.7}; square r -> {:.6}",
        t3 * t3, t3 * t5, t5 * t5, t3.powi(4),
        1.0 / ((1.0 - t3.powi(4)) * (1.0 - (t3 * t5).powi(2)) * (1.0 - t5.powi(4))) - 1.0,
        [t3 * t3, t3 * t5, t5 * t5].iter().map(|x| ((1.0 + x * x) / (1.0 - x * x)).ln()).sum::<f64>(),
        q * q);
    for &beta in betas {
        let r = |n: i64| rho(beta, n);
        let mut xmax = 0i64;
        while r(xmax + 2).powi(3) >= eps {
            xmax += 1;
        }
        let mut basis = Vec::new();
        let mut kappa = Vec::new();
        for a in 0..=xmax {
            for b in 0..=xmax {
                for j in (a - b).abs()..=(a + b) {
                    if !tri(a, j, b) {
                        continue;
                    }
                    let k = r(a + 1).powi(3) * r(j + 1) * r(b + 1).powi(3);
                    if k >= eps {
                        basis.push((a, j, b));
                        kappa.push(k);
                    }
                }
            }
        }
        let n = basis.len();
        let xin = basis.iter().map(|s| s.0.max(s.2)).max().unwrap();
        let ext = (6.0 * beta + 30.0) as i64;
        let f: Vec<Fs> = (0..=xin).map(|s| build_fs(&lf, s, xin, ext, 0.5 * beta)).collect();
        let get = |fs: &Fs, row: (i64, i64), col: (i64, i64)| -> f64 {
            match (fs.index.get(&row), fs.index.get(&col)) {
                (Some(&i), Some(&j)) => fs.m[i][j],
                _ => 0.0,
            }
        };
        let mut v = vec![vec![0.0; n]; n];
        for (i, &(ap, jp, bp)) in basis.iter().enumerate() {
            for (k, &(a, j, b)) in basis.iter().enumerate() {
                // V_A V_B: |a,J,b> -> V_B (spectator a) -> |a,Y,b'> -> V_A (spectator b') -> |a',J',b'>
                let mut s1 = 0.0;
                for y in (a - bp).abs()..=(a + bp) {
                    if !tri(a, y, bp) {
                        continue;
                    }
                    s1 += get(&f[bp as usize], (ap, jp), (a, y)) * get(&f[a as usize], (bp, y), (b, j));
                }
                v[i][k] = s1;
            }
        }
        let mut asym: f64 = 0.0;
        for i in 0..n {
            for k in 0..i {
                let s = v[i][k].abs().max(v[k][i].abs());
                if s > 1e-200 {
                    asym = asym.max((v[i][k] - v[k][i]).abs() / s);
                }
            }
        }
        let d: Vec<f64> = kappa.iter().map(|k| k.sqrt()).collect();
        let amat: Vec<Vec<f64>> = (0..n).map(|i| (0..n).map(|k| d[i] * 0.5 * (v[i][k] + v[k][i]) * d[k]).collect()).collect();
        let eig = top_eigen(&amat, 7, 900);
        let frob: f64 = amat.iter().map(|row| row.iter().map(|x| x * x).sum::<f64>()).sum();
        let l0 = eig[0];
        let rr: Vec<f64> = eig.iter().map(|x| x / l0).collect();
        let b2 = frob / (l0 * l0) - 1.0;
        let head2: f64 = rr[1..].iter().map(|x| x * x).sum();
        let head4: f64 = rr[1..].iter().map(|x| x.powi(4)).sum();
        let tail4 = rr[rr.len() - 1].powi(2) * (b2 - head2).max(0.0);
        let h2_lo = 2.0 * b2.ln_1p() - (head4 + tail4).ln_1p();
        let h2_hi = 2.0 * b2.ln_1p() - head4.ln_1p();
        // single square at the same coupling: A_de = rho_d^2 rho_e^2 e^{-beta}[I_{|d-e|} - I_{d+e}]
        let dsq = (2 * xmax + 8) as usize;
        let sq: Vec<Vec<f64>> = (1..=dsq)
            .map(|dd| {
                (1..=dsq)
                    .map(|ee| {
                        let diff = if dd > ee { dd - ee } else { ee - dd };
                        r(dd as i64).powi(2)
                            * r(ee as i64).powi(2)
                            * (bessel_i_scaled(diff as u32, beta) - bessel_i_scaled((dd + ee) as u32, beta))
                    })
                    .collect()
            })
            .collect();
        let se = top_eigen(&sq, 2, 900);
        println!(
            "beta {:>5.1} | basis {:>5} | r2 {:.6} r3 {:.6} r4 {:.6} r5 {:.6} r6 {:.6} r7 {:.6} | B^2 {:.7} (B {:.5}) | H_2 in [{:.7}, {:.7}] | square r {:.6} | V asym {:.1e}",
            beta, n, rr[1], rr[2], rr[3], rr[4], rr[5], rr[6], b2, b2.sqrt(), h2_lo, h2_hi, se[1] / se[0], asym
        );
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    match args.get(1).map(|s| s.as_str()) {
        Some("spectrum") => {
            let eps: f64 = args.get(2).map(|s| s.parse().unwrap()).unwrap_or(1e-22);
            let betas: Vec<f64> = args[3..].iter().map(|s| s.parse().unwrap()).collect();
            run_spectrum(eps, &betas);
        }
        Some("shared-edge") => {
            let name = args.get(2).map(|s| s.as_str()).unwrap_or("q8");
            let a: u128 = args.get(3).map(|s| s.parse().unwrap()).unwrap_or(1);
            let b: u128 = args.get(4).map(|s| s.parse().unwrap()).unwrap_or(2);
            run_shared_edge(name, a, b);
        }
        Some("gauss") => run_gauss(),
        _ => eprintln!("usage: ym_r80_coupled_squares shared-edge GROUP A B | gauss | spectrum EPS BETA..."),
    }
}
