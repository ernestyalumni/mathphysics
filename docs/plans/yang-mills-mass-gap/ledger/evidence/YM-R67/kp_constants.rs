//! YM-R67: constants of the Kotecky-Preiss tail bound for the four-dimensional Wilson cover.
//! Hypothesis: x = 80 eps e^(a+b) < 1 and (3/10) x/(1-x) <= a. Conclusion (note, item 3):
//!   0 <= kappa(t) <= (2t)^3 a e^(-4bt) = 8 a t^3 e^(-4bt),  t >= 2.
//! eps = e^(2 beta) - 1 for every admitted group (price in [0,2]); eps = e^beta - 1 for a centered
//! price 1 - a(U) with a in [-1,1] of Haar mean zero (e.g. SU(N), a = Re tr / N).
//! For each beta the program minimizes the bound over x on a grid (a is taken with equality),
//! prints the bound for t = 2..12, the first t certifying kappa <= 1/45, and the threshold eps.
//! Build: rustc --edition 2021 -O kp_constants.rs
fn bound(eps: f64, x: f64, t: f64) -> Option<(f64, f64, f64)> {
    let a = 0.3 * x / (1.0 - x);
    let b = (x / (80.0 * eps * a.exp())).ln();
    if b <= 0.0 {
        return None;
    }
    Some((8.0 * a * t.powi(3) * (-4.0 * b * t).exp(), a, b))
}

fn main() {
    let grid: Vec<f64> = (1..20000).map(|i| i as f64 / 20000.0).collect();
    let thr = grid.iter().map(|&x| x * (-0.3 * x / (1.0 - x)).exp() / 80.0).fold(0.0f64, f64::max);
    println!("# eps threshold for positive decay: max_x x e^(-a(x))/80 = {thr:.6}");
    println!("# general group (eps = e^(2beta)-1): beta < {:.6};  centered price (eps = e^beta - 1): beta < {:.6}", (1.0 + thr).ln() / 2.0, (1.0 + thr).ln());
    let target = 1.0 / 45.0;
    for (label, two) in [("general", 2.0), ("centered", 1.0)] {
        for beta in [0.0005f64, 0.001, 0.0015, 0.002] {
            let eps = (two * beta).exp() - 1.0;
            let mut line = format!("{label}\tbeta={beta}\teps={eps:.6e}");
            let mut first = None;
            for t in 2..=12 {
                let best = grid.iter().filter_map(|&x| bound(eps, x, t as f64).map(|v| (v, x))).fold(None, |acc: Option<((f64, f64, f64), f64)>, v| match acc {
                    Some(a) if a.0 .0 <= v.0 .0 => Some(a),
                    _ => Some(v),
                });
                match best {
                    Some(((v, a, b), x)) => {
                        line += &format!("\tt={t}:{v:.3e}");
                        if v <= target && first.is_none() {
                            // the bound at fixed x decreases for t > 3/(4b); check the tail at that x
                            let tail_ok = (t..=200).all(|s| bound(eps, x, s as f64).map(|w| w.0 <= target).unwrap_or(false));
                            first = Some((t, x, a, b, tail_ok));
                        }
                    }
                    None => line += &format!("\tt={t}:none"),
                }
            }
            println!("{line}");
            if let Some((t, x, a, b, ok)) = first {
                println!("  first certified t = {t} at x = {x:.4} (a = {a:.5}, b = {b:.5}); bound <= 1/45 for all t in [{t},200] at this x: {ok}");
            } else {
                println!("  no t <= 12 certified");
            }
        }
    }
}
