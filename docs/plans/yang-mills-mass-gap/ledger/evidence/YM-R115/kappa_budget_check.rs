// Independent check of the Gaussian doubling cost used as k in the ultraviolet budget,
// and of the algebraic relation between that cost, the factor 1/2, and the two signs.
// Standard library only. Momenta follow the color table of the twisted complex:
// color 1 periodic in direction 3 and antiperiodic in 4, color 2 the opposite, color 3 both antiperiodic.
// Direction 2 is periodic. kappa_G(n; L2, l3, l4) = -2 * sum log tanh(n * omega / 2),
// cosh omega = 1 + sum_{j=2,3,4} (1 - cos p_j).

use std::f64::consts::{LN_2, PI};

fn momenta(len: usize, antiperiodic: bool) -> Vec<f64> {
    let shift = if antiperiodic { 0.5 } else { 0.0 };
    (0..len)
        .map(|k| 2.0 * PI * (k as f64 + shift) / len as f64)
        .collect()
}

fn mode_sum<F: Fn(f64) -> f64>(n: usize, l2: usize, l3: usize, l4: usize, term: F) -> f64 {
    let colors = [(false, true), (true, false), (true, true)];
    let mut total = 0.0;
    for (a3, a4) in colors {
        for p2 in momenta(l2, false) {
            for p3 in momenta(l3, a3) {
                for p4 in momenta(l4, a4) {
                    let c = 1.0 + (1.0 - p2.cos()) + (1.0 - p3.cos()) + (1.0 - p4.cos());
                    let y = c + (c * c - 1.0).sqrt(); // e^omega
                    total += term(y.powi(n as i32));
                }
            }
        }
    }
    total
}

/// -log tanh(n omega / 2) = log((y^n + 1)/(y^n - 1)), y = e^omega.
fn kappa_gauss(n: usize, l2: usize, l3: usize, l4: usize) -> f64 {
    2.0 * mode_sum(n, l2, l3, l4, |yn| (1.0 + yn.recip()).ln() - (1.0 - yn.recip()).ln())
}

fn min_omega(l2: usize, l3: usize, l4: usize) -> f64 {
    let colors = [(false, true), (true, false), (true, true)];
    let mut best = f64::INFINITY;
    for (a3, a4) in colors {
        for p2 in momenta(l2, false) {
            for p3 in momenta(l3, a3) {
                for p4 in momenta(l4, a4) {
                    let c = 1.0 + (1.0 - p2.cos()) + (1.0 - p3.cos()) + (1.0 - p4.cos());
                    let y = c + (c * c - 1.0).sqrt();
                    best = best.min(y.ln());
                }
            }
        }
    }
    best
}

fn det_ratio(n: usize, l2: usize, l3: usize, l4: usize) -> f64 {
    // Product over modes of tanh^2(n omega / 2) = exp(-kappa_G), from the identity in Theorem 8 (h).
    mode_sum(n, l2, l3, l4, |yn| {
        let tanh = (yn - 1.0) / (yn + 1.0);
        2.0 * tanh.ln()
    })
    .exp()
}

fn budget_identity(g_b: f64, g_d: f64, d_b: f64, d_d: f64, r_b: f64, r_d: f64, t: f64) -> f64 {
    let z = |g: f64, d: f64| 2.0 * g * d.exp();
    let a = |g: f64, d: f64, r: f64| z(g, d) * (1.0 + t * r) / 2.0;
    let cost = 2.0 * a(g_b, d_b, r_b).ln() - a(g_d, d_d, r_d).ln();
    let k = 2.0 * g_b.ln() - g_d.ln();
    let corr = 2.0 * d_b - d_d + ((1.0 + t * r_b).powi(2) / (1.0 + t * r_d)).ln();
    (cost - (k + corr)).abs()
}

fn sharp_max(r_b: f64, r_d: f64) -> f64 {
    let term = |t: f64| ((1.0 + t * r_b).powi(2) / (1.0 + t * r_d)).ln();
    term(1.0).max(term(-1.0))
}

fn main() {
    let mut failed = false;
    let fail = |msg: &str| {
        println!("FAIL {msg}");
    };

    let omega_l2 = min_omega(8, 2, 2);
    let arcosh2 = 2.0_f64.acosh();
    println!("min omega at l=2: computed {omega_l2:.12}  arcosh(2) {arcosh2:.12}");
    if (omega_l2 - arcosh2).abs() > 1e-12 {
        fail("lowest frequency at l=2");
        failed = true;
    }

    // Certified enclosure lower endpoints from the interval report, used only as comparison targets.
    let certified = [
        (4usize, 1usize, 0.025254061171324537472493130127_f64),
        (6, 2, 0.019421608955962923550345584370),
        (8, 3, 0.020458744770369317538691478456),
        (9, 3, 0.007994372492076259623440596564),
        (9, 4, 0.049264726314597832114156489664),
        (10, 4, 0.023791183353988703566974341069),
        (2, 2, 4.199288497994710753319483330797),
    ];
    println!("n l kappa_G difference_from_enclosure_lower");
    for (n, l, target) in certified {
        let k = kappa_gauss(n, 2 * n, l, l);
        let diff = (k - target).abs();
        println!("{n:2} {l} {k:.16} {diff:.3e}");
        if diff > 1e-12 {
            fail("kappa_G disagrees with the enclosure");
            failed = true;
        }
        let ratio = det_ratio(n, 2 * n, l, l);
        let from_kappa = (-k).exp();
        if (ratio - from_kappa).abs() > 1e-12 * from_kappa.max(1.0) {
            fail("determinant ratio is not exp(-kappa_G)");
            failed = true;
        }
    }

    let k62 = kappa_gauss(6, 12, 2, 2);
    let margin = (1.0 / 19.0) - k62;
    println!("coarse box (6,12,2,2): k={k62:.16}  1/19-k={margin:.16}");
    if !(k62 < 1.0 / 19.0) {
        fail("k is not below 1/19");
        failed = true;
    }
    let unprojected = LN_2 + k62;
    println!("unprojected weak-coupling cost on that box, log(2)+k = {unprojected:.16}");
    println!("difference unprojected minus sector = {:.16} (log 2)", unprojected - k62);

    println!("shape (3l, 6l, l, l)");
    for l in 1..=6 {
        let n = 3 * l;
        let k = kappa_gauss(n, 6 * l, l, l);
        println!(
            "l={l} n={n} k={k:.12} below_1/19={}",
            if k < 1.0 / 19.0 { "yes" } else { "no" }
        );
    }

    let samples = [
        (1.5, 2.5, 0.01, -0.02, 0.05, 0.2, 1.0),
        (1.5, 2.5, 0.01, -0.02, 0.05, 0.2, -1.0),
        (0.3, 4.0, -0.4, 0.7, 0.0, 0.9, 1.0),
        (0.3, 4.0, -0.4, 0.7, 0.0, 0.9, -1.0),
        (8.0, 0.25, 1.2, 1.2, 0.5, 0.5, 1.0),
        (8.0, 0.25, 1.2, 1.2, 0.5, 0.5, -1.0),
    ];
    for (i, s) in samples.iter().enumerate() {
        let err = budget_identity(s.0, s.1, s.2, s.3, s.4, s.5, s.6);
        println!("identity sample {i} abs error {err:.3e}");
        if err > 1e-9 {
            fail("budget identity");
            failed = true;
        }
    }

    println!("q sufficient_majorant sharp_at_worst_corner");
    for q in [0.01_f64, 0.1, 0.5, 0.9] {
        let sufficient = 2.0 * (1.0 + q).ln() - (1.0 - q).ln();
        let mut sharp_worst = f64::NEG_INFINITY;
        let mut steps = 0;
        let grid = 21;
        for i in 0..grid {
            for j in 0..grid {
                let r_b = q * i as f64 / (grid - 1) as f64;
                let r_d = q * j as f64 / (grid - 1) as f64;
                let sharp = sharp_max(r_b, r_d);
                sharp_worst = sharp_worst.max(sharp);
                steps += 1;
                if sharp > sufficient + 1e-12 {
                    fail("sufficient majorant exceeded");
                    failed = true;
                }
            }
        }
        let corner = sharp_max(q, 0.0).max(sharp_max(0.0, q));
        println!("{q:.2} {sufficient:.12} {corner:.12} grid_max {sharp_worst:.12} points {steps}");
        if corner > sufficient + 1e-12 {
            fail("corner exceeds sufficient majorant");
            failed = true;
        }
    }

    if failed {
        println!("A CHECK FAILED");
    } else {
        println!("ALL CHECKS PASSED");
    }
}
