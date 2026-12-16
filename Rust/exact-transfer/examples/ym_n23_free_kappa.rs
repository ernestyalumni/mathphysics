//! YM-N23 analytic companion (Claude Opus 5.5; heuristic, not a registered decision):
//! kappa = 2 log Z(p x 2p) - log Z(2p x 2p) for N free massive bosons of mass m on a ring of
//! circumference 2p, time extent p, in the continuum (z = m p). With q_n = exp(-z sqrt(1+(pi n/z)^2))
//! for momenta k_n = 2 pi n / (2p), the Fock-space traces give
//!   kappa_free(z) = N sum_n log((1 + q_n)/(1 - q_n)).
//! This is the large-z O(3) prediction (N = 3, the triplet) up to interaction corrections, which
//! vanish exponentially in m L. The N = 1 boson is printed for comparison with the exact
//! Ising (free Majorana) result of the producer's Kaufman table.

fn kappa_free(nflav: f64, z: f64) -> f64 {
    let mut s = 0.0;
    for n in -2000i64..=2000 {
        let e = (1.0 + (std::f64::consts::PI * n as f64 / z).powi(2)).sqrt();
        let q = (-z * e).exp();
        if q < 1e-300 { continue; }
        s += ((1.0 + q) / (1.0 - q)).ln();
    }
    nflav * s
}

fn threshold(nflav: f64, target: f64) -> f64 {
    let (mut lo, mut hi) = (0.5, 40.0);
    for _ in 0..200 { let mid = 0.5 * (lo + hi); if kappa_free(nflav, mid) > target { lo = mid } else { hi = mid } }
    0.5 * (lo + hi)
}

fn main() {
    println!("# YM-N23 free-boson kappa (analytic companion)");
    for z in [2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0] {
        println!("z {z:4.1}  N=1 {:.6e}  N=3 {:.6e}", kappa_free(1.0, z), kappa_free(3.0, z));
    }
    for nf in [1.0, 3.0] {
        println!("N={nf}: z*_45 = {:.4}  z*_80 = {:.4}", threshold(nf, 1.0 / 45.0), threshold(nf, 1.0 / 80.0));
    }
}
