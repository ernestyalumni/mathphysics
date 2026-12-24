//! YM-TW1. Numbers behind the twisted-continuum note. Standard library only.
//! Part A: Gaussian sector cost kappa_G(3l; 6l, l, l) of YM-R107, Theorem 8, for growing l and its limit.
//! Part B: size condition of the November source against the errors it allows on the whole twisted box.
//! Part C: how small the remaining budget 1/19 - kappa_G is.
use std::f64::consts::PI;

/// Lattice frequency: 2 sinh(omega/2) = |k-hat|.
fn omega_lattice(khat2: f64) -> f64 {
    2.0 * (khat2.sqrt() / 2.0).asinh()
}

/// log coth(x/2) for x > 0, stable for large x.
fn log_coth_half(x: f64) -> f64 {
    let q = (-x).exp();
    q.ln_1p() - (-q).ln_1p()
}

/// kappa_G(n; m, l, l): two polarizations, three colors with half-integer compact momenta.
fn kappa_lattice(n: usize, m: usize, l: usize) -> f64 {
    let shifts = [(0.5, 0.0), (0.0, 0.5), (0.5, 0.5)];
    let s2 = |k: f64| 4.0 * (k / 2.0).sin().powi(2);
    let mut total = 0.0;
    for (a, b) in shifts {
        for j2 in 0..m {
            let e2 = s2(2.0 * PI * j2 as f64 / m as f64);
            for j3 in 0..l {
                let e3 = s2(2.0 * PI * (j3 as f64 + a) / l as f64);
                for j4 in 0..l {
                    let e4 = s2(2.0 * PI * (j4 as f64 + b) / l as f64);
                    total += 2.0 * log_coth_half(omega_lattice(e2 + e3 + e4) * n as f64);
                }
            }
        }
    }
    total
}

/// The same sum for the continuum torus with sides t, u, 1, 1 (small side as unit of length).
fn kappa_continuum(t: f64, u: f64, cut: i64) -> f64 {
    let shifts = [(0.5, 0.0), (0.0, 0.5), (0.5, 0.5)];
    let mut total = 0.0;
    for (a, b) in shifts {
        for j2 in -cut * 6..=cut * 6 {
            for j3 in -cut..=cut {
                for j4 in -cut..=cut {
                    let k2 = 2.0 * PI * j2 as f64 / u;
                    let k3 = 2.0 * PI * (j3 as f64 + a);
                    let k4 = 2.0 * PI * (j4 as f64 + b);
                    total += 2.0 * log_coth_half((k2 * k2 + k3 * k3 + k4 * k4).sqrt() * t);
                }
            }
        }
    }
    total
}

fn main() {
    println!("A. kappa_G(3l; 6l, l, l), sides 3, 6, 1, 1 in units of the small torus");
    for l in [1usize, 2, 4, 8, 16, 32] {
        println!("   l = {:2}: {:.6}", l, kappa_lattice(3 * l, 6 * l, l));
    }
    let limit = kappa_continuum(3.0, 6.0, 6);
    println!("   continuum: {:.6}   (cut 4: {:.6})", limit, kappa_continuum(3.0, 6.0, 4));
    println!("   threshold 1/19 = {:.6}, budget left in the continuum = {:.6}", 1.0 / 19.0, 1.0 / 19.0 - limit);
    println!("   other shapes, continuum: t = 2, u = 4: {:.6};  t = 2.5, u = 5: {:.6};  t = 4, u = 8: {:.6}",
        kappa_continuum(2.0, 4.0, 6), kappa_continuum(2.5, 5.0, 6), kappa_continuum(4.0, 8.0, 6));

    println!("B. l(b) = 100 (ceil((ln b)^2) + 1); sites of the box (6l, 6l, l, l);");
    println!("   regular part  sites * b^(-11/10);  forced part  sites * exp(-M^(1/5)), M = exp((ln ln b)^2)");
    for p in [6, 10, 20, 24, 28, 32, 40, 100, 1000, 10000] {
        let lnb = p as f64 * std::f64::consts::LN_10;
        let l = 100.0 * ((lnb * lnb).ceil() + 1.0);
        let ln_sites = (36.0f64).ln() + 4.0 * l.ln();
        let ln_reg = ln_sites - 1.1 * lnb;
        let m_fifth = (0.2 * lnb.ln().powi(2)).exp();
        let ln_forced = ln_sites - m_fifth;
        println!("   b = 1e{:<5} l = {:.3e}  log10 regular = {:9.2}  log10 forced = {:9.2}  log10 wrapping (exp(-l/100) per site) = {:9.2}",
            p, l, ln_reg / std::f64::consts::LN_10, ln_forced / std::f64::consts::LN_10,
            (ln_sites - l / 100.0) / std::f64::consts::LN_10);
    }
    println!("C. coupling lost between the unit scale and the torus size, K ln l with K = 11*2/(24 pi^2) = {:.4}:", 22.0 / (24.0 * PI * PI));
    for p in [6, 28, 100] {
        let lnb = p as f64 * std::f64::consts::LN_10;
        let l = 100.0 * ((lnb * lnb).ceil() + 1.0);
        println!("   b = 1e{:<4} K ln l = {:.3}", p, 22.0 / (24.0 * PI * PI) * l.ln());
    }
}
