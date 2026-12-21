//! YM-NONAB: closed formulas for the four-dimensional Maxwell theory with
//! integer flux sectors on the seed box (n, 2n, 2n, 2n).
//! Registration: docs/plans/yang-mills-mass-gap/ledger/evidence/YM-NONAB/registration.md
//! Standard library only. Deterministic; no random numbers.

use std::f64::consts::PI;

/// Ratio of the half-flux to the integer-flux partition function, direct sum.
fn ratio_direct(coupling: f64) -> f64 {
    let weight = |m: f64| (-4.0 * PI * PI * coupling * m * m).exp();
    let mut twisted = 0.0;
    let mut periodic = 0.0;
    for index in (-400i32..=400).rev() {
        let m = f64::from(index);
        twisted += weight(m + 0.5);
        periodic += weight(m);
    }
    twisted / periodic
}

/// The same ratio after Poisson summation.
fn ratio_dual(coupling: f64) -> f64 {
    let mut twisted = 0.0;
    let mut periodic = 0.0;
    for index in -400i32..=400 {
        let k = f64::from(index);
        let term = (-k * k / (4.0 * coupling)).exp();
        twisted += if index % 2 == 0 { term } else { -term };
        periodic += term;
    }
    twisted / periodic
}

/// Oscillator part of the cost for one photon, |m_i| <= cutoff.
fn oscillator_cost(cutoff: i32) -> f64 {
    let mut sum = 0.0;
    for x in -cutoff..=cutoff {
        for y in -cutoff..=cutoff {
            for z in -cutoff..=cutoff {
                let square = x * x + y * y + z * z;
                if square == 0 {
                    continue;
                }
                let decay = (-PI * f64::from(square).sqrt()).exp();
                // -log tanh(u/2) = log((1 + e^-u)/(1 - e^-u))
                sum += decay.ln_1p() - (-decay).ln_1p();
            }
        }
    }
    2.0 * sum
}

fn main() {
    println!("F1 coupling r_direct r_dual difference");
    let couplings = [
        0.02, 0.04, 0.048, 0.05, 0.1, 0.2, 0.371, 0.381, 0.4325, 0.713, 1.0,
    ];
    let mut worst = 0.0f64;
    let mut decreasing = true;
    let mut previous = f64::INFINITY;
    for &coupling in &couplings {
        let direct = ratio_direct(coupling);
        let dual = ratio_dual(coupling);
        worst = worst.max((direct - dual).abs());
        decreasing &= direct < previous;
        previous = direct;
        println!("{coupling:.4} {direct:.12} {dual:.12} {:.2e}", (direct - dual).abs());
    }
    println!("F1 worst difference {worst:.2e} decreasing {decreasing}");

    let allowed = 1.0 - (2.0 * (-1.0f64 / 45.0).exp() - 1.0).sqrt();
    let (mut low, mut high) = (0.02f64, 0.2f64);
    for _ in 0..80 {
        let middle = 0.5 * (low + high);
        if 1.0 - ratio_direct(middle) <= allowed {
            low = middle;
        } else {
            high = middle;
        }
    }
    println!("F2 allowed 1-r {allowed:.7} threshold coupling {low:.9}");

    for &coupling in &[0.371, 0.381, 0.4325] {
        let ratio = ratio_direct(coupling);
        let flux = -3.0 * ((1.0 + ratio * ratio) / 2.0).ln();
        println!("F3 coupling {coupling:.4} flux part of the cost {flux:.9}");
    }

    for cutoff in [6, 8, 10] {
        println!("F4 cutoff {cutoff} oscillator cost {:.12}", oscillator_cost(cutoff));
    }

    let budget = 32.0 / 21.0 - 2.0 / 3.0;
    println!(
        "F5 largest 16 d3 + 6 d4 = {budget:.12} (6/7 = {:.12}); common value {:.12}",
        6.0 / 7.0,
        budget / 22.0
    );

    let agree = worst < 1e-12;
    let rule = ratio_direct(0.371) < 0.1 && low < 0.2;
    println!("agreement {agree}; decision rule satisfied {rule}");
}
