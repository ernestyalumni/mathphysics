//! YM-AM1: variance of the coarse plaquette angle of the block variables in the free gauge
//! field on a four-dimensional periodic box, by exact momentum sums (registration of YM-AM1).
//!
//! One real component A_mu(x) with weight exp(-(kappa/2) sum_p F_p^2). For a closed current
//! J with zero total charge, Var(sum_l J_l A_l) = I(J) / kappa with
//!   I(J) = N^-4 sum_{p != 0} sum_mu |J_mu(p)|^2 / phat^2,   phat^2 = sum_nu 4 sin^2(p_nu/2).
//!
//! straight: J is the boundary of the b x b square in the plane (0,1); this is the coarse
//!   plaquette of the straight-path map with blocks of side b.
//! averaged: the uniform average of that boundary over the b^4 translates by offsets in
//!   {0..b-1}^4; this is the coarse plaquette of the k-fold block average, b = 2^k, in the
//!   quadratic approximation.
//!
//! |J_0(p)|^2 = D_b(p_0) * 4 sin^2(b p_1 / 2), |J_1(p)|^2 = D_b(p_1) * 4 sin^2(b p_0 / 2),
//! with D_b(t) = sin^2(b t / 2) / sin^2(t / 2); the average multiplies both by
//! prod_nu D_b(p_nu) / b^2.

use std::f64::consts::PI;
use std::time::Instant;

struct Checks {
    passed: usize,
    failed: usize,
}

impl Checks {
    fn tag(&mut self, ok: bool) -> &'static str {
        if ok {
            self.passed += 1;
            "[pass]"
        } else {
            self.failed += 1;
            "[FAIL]"
        }
    }
}

/// (I_straight(b), I_averaged(b)) on the box of side n.
fn sums(n: usize, b: usize) -> (f64, f64) {
    // Per coordinate value j: sin^2(p/2), the kernel D_b(p), and 4 sin^2(b p / 2).
    let half: Vec<f64> = (0..n).map(|j| (PI * j as f64 / n as f64).sin().powi(2)).collect();
    let wide: Vec<f64> = (0..n).map(|j| 4.0 * (PI * (b * j) as f64 / n as f64).sin().powi(2)).collect();
    let kernel: Vec<f64> = (0..n)
        .map(|j| if (b * j) % n == 0 && j % n != 0 { 0.0 } else if j == 0 { (b * b) as f64 } else { wide[j] / (4.0 * half[j]) })
        .collect();
    let weight: Vec<f64> = kernel.iter().map(|&d| d / (b * b) as f64).collect();
    let (mut straight, mut averaged) = (0.0f64, 0.0f64);
    for j0 in 0..n {
        for j1 in 0..n {
            let numerator = kernel[j0] * wide[j1] + kernel[j1] * wide[j0];
            if numerator == 0.0 {
                continue;
            }
            let w01 = weight[j0] * weight[j1];
            let h01 = 4.0 * (half[j0] + half[j1]);
            for j2 in 0..n {
                let h012 = h01 + 4.0 * half[j2];
                let w012 = w01 * weight[j2];
                for j3 in 0..n {
                    let denominator = h012 + 4.0 * half[j3];
                    if denominator == 0.0 {
                        continue;
                    }
                    let term = numerator / denominator;
                    straight += term;
                    averaged += term * w012 * weight[j3];
                }
            }
        }
    }
    let volume = (n as f64).powi(4);
    (straight / volume, averaged / volume)
}

fn main() {
    let start = Instant::now();
    let mut checks = Checks { passed: 0, failed: 0 };
    println!("YM-AM1: variance of the coarse plaquette angle in the free field (times kappa)");
    println!();
    let mut table: Vec<(usize, usize, f64, f64)> = Vec::new();
    for n in [32usize, 64] {
        println!("## Box of side {n}");
        println!("  b     I_straight      I_straight/b    I_averaged      I_averaged/I(1)");
        let mut fine = 0.0;
        for b in [1usize, 2, 4, 8, 16, 32] {
            if b * 2 > n {
                continue;
            }
            let (s, a) = sums(n, b);
            if b == 1 {
                fine = s;
            }
            println!("  {b:<4}  {s:<14.8}  {:<14.8}  {a:<14.8}  {:.6}", s / b as f64, a / fine);
            table.push((n, b, s, a));
        }
        let exact = 0.5 * (1.0 - (n as f64).powi(-4));
        println!("  {} the fine plaquette: I(1) = {fine:.12}, exact value {exact:.12}", checks.tag((fine - exact).abs() < 1.0e-10));
        let (s1, a1) = table.iter().find(|r| r.0 == n && r.1 == 1).map(|r| (r.2, r.3)).unwrap();
        println!("  {} at b = 1 the two currents are the same ({:.3e})", checks.tag((s1 - a1).abs() < 1.0e-12), (s1 - a1).abs());
        println!();
    }
    let value = |n: usize, b: usize| table.iter().find(|r| r.0 == n && r.1 == b).map(|r| (r.2, r.3)).unwrap();
    println!("## Registered predictions");
    let ratio16 = value(64, 16).0 / 16.0;
    let increasing = [1usize, 2, 4, 8].iter().all(|&b| value(64, 2 * b).0 / (2 * b) as f64 > value(64, b).0 / b as f64);
    println!("  2. I_straight/b at b = 16, N = 64: {ratio16:.6}; increasing in b: {increasing}; predicted between 0.8 and 1.02: {}", ratio16 > 0.8 && ratio16 < 1.02 && increasing);
    let inside = [2usize, 4, 8, 16, 32].iter().all(|&b| value(64, b).1 > 0.1 && value(64, b).1 < 1.0);
    let step_a = (value(64, 16).1 - value(64, 8).1).abs();
    let step_b = (value(64, 8).1 - value(64, 4).1).abs();
    println!("  3. I_averaged between 0.1 and 1 for b >= 2: {inside}; successive differences {step_b:.6}, {step_a:.6}; halving: {}", step_a < 0.5 * step_b);
    let mut worst = 0.0f64;
    for b in [1usize, 2, 4, 8] {
        let (s32, a32) = value(32, b);
        let (s64, a64) = value(64, b);
        worst = worst.max((s32 / s64 - 1.0).abs()).max((a32 / a64 - 1.0).abs());
    }
    println!("  4. largest relative difference between N = 32 and N = 64 for b <= 8: {worst:.3e}; below 2 percent: {}", worst < 0.02);
    println!("  ratio I_averaged/I_straight at b = 16, N = 64: {:.6}", value(64, 16).1 / value(64, 16).0);
    println!();
    println!("## For SU(2) at coupling beta (kappa = beta/4, three components)");
    println!("  lowest order: 1 - <tr W/2> = (3/8) Var = 1.5 I / beta");
    println!("  b     straight: 1.5 I/beta at beta = 2.3    averaged: 1.5 I/beta at beta = 2.3");
    for b in [1usize, 2, 4, 8, 16, 32] {
        let (s, a) = value(64, b);
        println!("  {b:<4}  {:<36.4}  {:.4}", 1.5 * s / 2.3, 1.5 * a / 2.3);
    }
    println!();
    println!("Summary: {} passed, {} failed; wall time {:.0} s", checks.passed, checks.failed, start.elapsed().as_secs_f64());
    if checks.failed > 0 {
        std::process::exit(1);
    }
}
