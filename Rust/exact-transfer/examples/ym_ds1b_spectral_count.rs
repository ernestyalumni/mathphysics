//! YM-DS1b heuristic: the purity cost kappa = 2 log Z(6x12^3) - log Z(12^4)
//! of the G6 box from a model spectrum of the transfer matrix on the periodic
//! 12^3 slice. HEURISTIC: the inputs are assumptions, not measurements.
//!
//! With the ground state normalized to eigenvalue one and g(t) = sum over
//! excited states of exp(-t E), kappa = 2 log(1 + g(6)) - log(1 + g(12)).
//! States: single particles of the listed species with all lattice momenta
//! p = 2 pi n / 12, lattice dispersion 4 sinh^2(E/2) = 4 sinh^2(m/2) +
//! sum_i 4 sin^2(p_i/2). Multi-particle states are added as a free gas to
//! second order (pairs), which is the next term of log(1 + g).
//!
//! Inputs (assumptions): a sqrt(sigma) = 2.05/6 (the nominal x of cell G6);
//! glueball masses in units of sqrt(sigma) (0++, 2++ with five states, 0-+);
//! the torelon energy sigma L - pi/(3L) in each of the three directions.
//!
//! Standard library only. Run from Rust/exact-transfer:
//!   nice -n 19 cargo run -q --offline --release --example ym_ds1b_spectral_count

static CONTINUUM: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);

fn sum_tower(m: f64, l: i64, t: f64) -> f64 {
    let pi = std::f64::consts::PI;
    let cont = CONTINUUM.load(std::sync::atomic::Ordering::Relaxed);
    let s0 = 4.0 * (m / 2.0).sinh().powi(2);
    let mut g = 0.0;
    for n0 in 0..l {
        for n1 in 0..l {
            for n2 in 0..l {
                let e = if cont {
                    // continuum dispersion, momenta folded into (-pi, pi]
                    let mut p2 = m * m;
                    for &n in &[n0, n1, n2] {
                        let nn = if n > l / 2 { n - l } else { n };
                        let p = 2.0 * pi * (nn as f64) / (l as f64);
                        p2 += p * p;
                    }
                    p2.sqrt()
                } else {
                    let mut s = s0;
                    for &n in &[n0, n1, n2] {
                        let p = 2.0 * pi * (n as f64) / (l as f64);
                        s += 4.0 * (p / 2.0).sin().powi(2);
                    }
                    2.0 * (s.sqrt() / 2.0).asinh()
                };
                g += (-t * e).exp();
            }
        }
    }
    g
}

fn main() {
    let l = 12i64;
    let a_sqrt_sigma = 2.05 / 6.0;
    let sigma = a_sqrt_sigma * a_sqrt_sigma;
    let lf = l as f64;
    let e_torelon = sigma * lf - std::f64::consts::PI / (3.0 * lf);
    println!("YM-DS1b heuristic spectral count (inputs are assumptions)");
    println!("a sqrt(sigma) = {:.4}; torelon energy sigma L - pi/(3L) = {:.4}", a_sqrt_sigma, e_torelon);
    for &cont in &[false, true] {
    CONTINUUM.store(cont, std::sync::atomic::Ordering::Relaxed);
    println!(
        "\ndispersion: {}",
        if cont { "continuum E^2 = m^2 + p^2" } else { "free lattice 4 sinh^2(E/2) = 4 sinh^2(m/2) + sum 4 sin^2(p/2)" }
    );
    println!("case | m0++/sqrt(s) | g(6) glueballs | g(6) torelons | g(6) | kappa");
    for &(name, r0, with_heavy, with_tor) in &[
        ("0++ only", 3.7, false, false),
        ("0++ only", 4.0, false, false),
        ("glueballs", 3.7, true, false),
        ("glueballs + torelons", 3.7, true, true),
        ("glueballs + torelons", 4.0, true, true),
    ] {
        let mut g6_glue = sum_tower(r0 * a_sqrt_sigma, l, 6.0);
        let mut g12 = sum_tower(r0 * a_sqrt_sigma, l, 12.0);
        if with_heavy {
            // 2++ (five states), 0-+ (one state): ratios 5.5 and 6.0 (assumptions)
            g6_glue += 5.0 * sum_tower(5.5 * a_sqrt_sigma, l, 6.0) + sum_tower(6.0 * a_sqrt_sigma, l, 6.0);
            g12 += 5.0 * sum_tower(5.5 * a_sqrt_sigma, l, 12.0) + sum_tower(6.0 * a_sqrt_sigma, l, 12.0);
        }
        let mut g6_tor = 0.0;
        if with_tor {
            g6_tor = 3.0 * sum_tower(e_torelon, l, 6.0);
            g12 += 3.0 * sum_tower(e_torelon, l, 12.0);
        }
        let g6 = g6_glue + g6_tor;
        // pairs of free particles to second order: g -> g + g^2/2 (bosonic gas)
        let g6p = g6 + 0.5 * g6 * g6;
        let g12p = g12 + 0.5 * g12 * g12;
        let kappa = 2.0 * (1.0 + g6p).ln() - (1.0 + g12p).ln();
        println!(
            "{} | {:.1} | {:.5} | {:.5} | {:.5} | {:.5}",
            name, r0, g6_glue, g6_tor, g6, kappa
        );
    }
    }
    println!("reference lines: 1/45 = {:.5}, 1/80 = {:.5}", 1.0 / 45.0, 1.0 / 80.0);
}
