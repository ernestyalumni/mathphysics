//! YM-N23 (producer implementation, Claude Opus 5.5): Kaufman's exact partition function of the 2D
//! Ising model on an m x n torus, the seed cost kappa = 2 log Z(p x 2p) - log Z(2p x 2p), and the
//! exact seed analog at fixed physical size (amendment 1 of the YM-N23 registration).
//!
//! Z(m,n) = 1/2 (2 sinh 2K)^{mn/2} [ P1 + P2 + P3 + P4 ],
//!   P1 = prod_{k odd} 2 cosh(m g_k/2),  P2 = prod_{k odd} 2 sinh(m g_k/2),
//!   P3 = prod_{k even} 2 cosh(m g_k/2), P4 = prod_{k even} 2 sinh(m g_k/2),   k in [0, 2n),
//!   cosh g_k = cosh 2K* cosh 2K - cos(pi k/n),  tanh K* = e^{-2K},  g_0 = 2(K - K*) (signed; the opposite sign fails the brute-force check by about log 2).
//! For k >= 1 use cosh g_k - 1 = 2 sinh^2(K* - K) + 2 sin^2(pi k/(2n)) to keep precision near K_c.
//! The convention is checked against brute-force enumeration below.

fn kstar(k: f64) -> f64 { -0.5 * k.tanh().ln() }

fn gammas(n: usize, k: f64) -> Vec<f64> {
    let d = kstar(k) - k;
    (0..2 * n).map(|j| {
        if j == 0 { -2.0 * d } else {
            let x = 2.0 * d.sinh().powi(2) + 2.0 * (std::f64::consts::PI * j as f64 / (2.0 * n as f64)).sin().powi(2);
            (x + (x * (x + 2.0)).sqrt()).ln_1p() // acosh(1 + x)
        }
    }).collect()
}

/// log|2 cosh(y)| and log|2 sinh(y)| with sign.
fn l2cosh(y: f64) -> f64 { y.abs() + (-2.0 * y.abs()).exp().ln_1p() }
fn l2sinh(y: f64) -> (f64, f64) { if y == 0.0 { (f64::NEG_INFINITY, 0.0) } else { (y.abs() + (-(-2.0 * y.abs()).exp()).ln_1p(), y.signum()) } }

/// log of P1+P2+P3+P4 minus (m/2) * sum_{k odd} g_k (the common linear part), with that part returned too.
fn log_bracket(m: usize, g: &[f64]) -> (f64, f64) {
    let mf = m as f64;
    let mut lin = 0.0; // (m/2) sum over odd k of g_k
    for (j, &gk) in g.iter().enumerate() { if j % 2 == 1 { lin += mf * gk / 2.0; } }
    // each term: (log|P_i| - lin, sign)
    let mut terms: Vec<(f64, f64)> = Vec::new();
    let (mut a1, mut a2, mut s2) = (0.0, 0.0, 1.0);
    let (mut a3, mut a4, mut s4) = (0.0, 0.0, 1.0);
    for (j, &gk) in g.iter().enumerate() {
        let y = mf * gk / 2.0;
        let c = l2cosh(y); let (s, sg) = l2sinh(y);
        if j % 2 == 1 { a1 += c - y; a2 += s - y; s2 *= sg; } // y > 0 for odd k
        else { a3 += c - y; a4 += s - y; s4 *= sg; }
    }
    // even terms carry exp(sum_even y - lin) relative to lin
    // Pairwise differences of neighboring momenta with Neumaier summation. The first version took the
    // difference of two sums of size ~1e7 at p = 4096 and lost about 1e-8 (found against Grok's oracle).
    let (mut even_lin, mut comp) = (0.0f64, 0.0f64);
    for r in 0..g.len() / 2 {
        let v = mf * (g[2 * r] - g[2 * r + 1]) / 2.0;
        let t = even_lin + v;
        comp += if even_lin.abs() >= v.abs() { (even_lin - t) + v } else { (v - t) + even_lin };
        even_lin = t;
    }
    let even_lin = even_lin + comp;
    let sg = 1.0;
    terms.push((a1, 1.0)); terms.push((a2, sg * s2)); terms.push((a3 + even_lin, 1.0)); terms.push((a4 + even_lin, sg * s4));
    let mx = terms.iter().map(|t| t.0).fold(f64::NEG_INFINITY, f64::max);
    let sum: f64 = terms.iter().map(|&(l, s)| s * (l - mx).exp()).sum();
    assert!(sum > 0.0);
    (mx + sum.ln(), lin)
}

fn log_z(m: usize, n: usize, k: f64) -> f64 {
    let g = gammas(n, k);
    let (lb, lin) = log_bracket(m, &g);
    -(2f64).ln() + (m * n) as f64 / 2.0 * (2.0 * (2.0 * k).sinh()).ln() + lin + lb
}

/// kappa = 2 log Z(p x 2p) - log Z(2p x 2p): rows m in {p, 2p}, columns n = 2p; prefactor and linear parts cancel exactly.
fn kappa(p: usize, k: f64) -> f64 {
    let g = gammas(2 * p, k);
    let (b1, _) = log_bracket(p, &g);
    let (b2, _) = log_bracket(2 * p, &g);
    -(2f64).ln() + 2.0 * b1 - b2
}

fn brute(m: usize, n: usize, k: f64) -> f64 {
    let nsite = m * n;
    let mut terms: Vec<f64> = Vec::with_capacity(1 << nsite);
    for c in 0u32..(1u32 << nsite) {
        let s = |r: usize, q: usize| if (c >> (r * n + q)) & 1 == 1 { 1.0 } else { -1.0 };
        let mut e = 0.0;
        for r in 0..m { for q in 0..n { e += s(r, q) * s(r, (q + 1) % n) + s(r, q) * s((r + 1) % m, q); } }
        terms.push(k * e);
    }
    let mx = terms.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    mx + terms.iter().map(|t| (t - mx).exp()).sum::<f64>().ln()
}

fn solve(target: f64, ordered: bool) -> f64 {
    // disordered: 2(K* - K) = target on (0, K_c); ordered: 2(K - K*) = target on (K_c, 20)
    let kc = 0.5 * (1.0 + 2f64.sqrt()).ln();
    let f = |k: f64| if ordered { 2.0 * (k - kstar(k)) - target } else { 2.0 * (kstar(k) - k) - target };
    let (mut lo, mut hi) = if ordered { (kc, 20.0) } else { (1e-12, kc) };
    for _ in 0..200 { let mid = 0.5 * (lo + hi); let fm = f(mid); if ordered { if fm > 0.0 { hi = mid } else { lo = mid } } else if fm > 0.0 { lo = mid } else { hi = mid } }
    0.5 * (lo + hi)
}

fn main() {
    println!("# YM-N23 Kaufman producer (Claude Opus 5.5)");
    let mut worst: f64 = 0.0;
    for k in [0.1, 0.3, 0.44068679350977147, 0.6, 1.0] { for m in 2..=10usize { for n in 2..=10usize { if m * n > 20 { continue; }
        let d = (log_z(m, n, k) - brute(m, n, k)).abs(); worst = worst.max(d); if d > 1e-10 && std::env::var("KDEBUG").is_ok() { println!("diff K={k} m={m} n={n} kaufman={:.12} brute={:.12} d={d:.6}", log_z(m, n, k), brute(m, n, k)); }
    } } }
    println!("validation brute-force max |dlogZ| over m,n>=2, mn<=20, five K: {worst:.3e} {}", if worst < 1e-10 { "PASS" } else { "FAIL" });
    if worst >= 1e-10 { std::process::exit(1); }
    for k in [0.3, 0.44068679350977147, 0.6] {
        let mut l = 2; while l <= 256 { println!("fsq {k} {l} {:.17e}", log_z(l, l, k)); l *= 2; }
        let mut p = 1; while p <= 128 { let a = log_z(p, 2 * p, k); let b = log_z(2 * p, 2 * p, k); println!("kappa {k} {p} {a:.17e} {b:.17e} {:.17e} {:.17e}", 2.0 * a - b, kappa(p, k)); p *= 2; }
    }
    // E2-Ising
    for ordered in [false, true] {
        for z in 1..=12usize {
            for p in [16usize, 64, 256, 1024, 4096] {
                let k = solve(z as f64 / p as f64, ordered);
                println!("seed {} z {z} p {p} K {k:.17e} kappa {:.17e}", if ordered { "ordered" } else { "disordered" }, kappa(p, k));
            }
        }
    }
}
