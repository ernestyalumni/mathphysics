//! Quadrature check for YM-N09 (exploratory; not part of any registered reading).
//!
//! Build and run (standard library only):
//!   rustc -O -o quadrature_check quadrature_check.rs
//!   twist_reduce nodes > nodes.txt
//!   ./quadrature_check nodes.txt report.txt report-d6.txt report-f6.txt
//!
//! The registered estimate is log r = -beta * sum over the six positive nodes z_k of w_k g(z_k), where
//! g(z) = <X>_z + <X>_{-z} is the even part and (z_k, w_k) the 12-point Gauss-Legendre rule on [-1, 1].
//! For every label of a report with one twisted plane on the finer lattice (n = 6), this program fits
//! g(z) = g0 / (1 + z^2/z0^2) + c to the six even-part values printed by `twist_reduce report`
//! (weighted least squares in g0 and c, logarithmic grid of 601 widths z0 from 0.01 to 4), and prints
//! the relative error eps = Q/E - 1 of the rule for the fitted shape (Q the rule, E the exact integral
//! over [0, 1]), at the best width and over the widths with chi^2 within 1 of the minimum, together
//! with the shift of 1 - r that the error of the best fit would imply. It also prints eps for the pure
//! peak (c = 0) at a list of widths. A peak narrower than the innermost node is not constrained by the
//! six values; the fit says nothing about it.

use std::fs;

fn read_nodes(path: &str) -> Vec<(f64, f64)> {
    let text = fs::read_to_string(path).expect("nodes file");
    let mut rule: Vec<(f64, f64)> = text
        .lines()
        .skip(1)
        .filter_map(|line| {
            let f: Vec<&str> = line.split_whitespace().collect();
            if f.len() == 3 { Some((f[1].parse().ok()?, f[2].parse().ok()?)) } else { None }
        })
        .filter(|&(z, _): &(f64, f64)| z > 0.0)
        .collect();
    rule.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
    assert_eq!(rule.len(), 6, "expected six positive nodes");
    rule
}

struct Label {
    name: String,
    n: usize,
    even: Vec<(f64, f64)>,
    log_r: f64,
    log_r_error: f64,
}

/// Labels of a `twist_reduce report`: name, lattice n (from the label), even part, integrated log r.
fn read_report(path: &str) -> Vec<Label> {
    let text = fs::read_to_string(path).expect("report file");
    let mut labels: Vec<Label> = Vec::new();
    for line in text.lines() {
        let t = line.trim();
        if let Some(i) = t.find(": beta=") {
            let name = t[..i].to_string();
            let n = name.chars().nth(1).and_then(|c| c.to_digit(10)).unwrap_or(0) as usize;
            labels.push(Label { name, n, even: Vec::new(), log_r: f64::NAN, log_r_error: f64::NAN });
        } else if let (Some(label), Some(rest)) = (labels.last_mut(), t.strip_prefix("z=")) {
            let f: Vec<&str> = rest.split_whitespace().collect();
            // "0.12523: +0.021866 +- 0.006474"
            if f.len() == 4 && f[2] == "+-" {
                label.even.push((f[1].parse().unwrap(), f[3].parse().unwrap()));
            }
        } else if let (Some(label), Some(rest)) = (labels.last_mut(), t.strip_prefix("integrated: log r = ")) {
            let f: Vec<&str> = rest.split_whitespace().collect();
            label.log_r = f[0].parse().unwrap();
            label.log_r_error = f[2].parse().unwrap();
        }
    }
    labels
}

fn shape(z: f64, z0: f64) -> f64 {
    1.0 / (1.0 + (z / z0).powi(2))
}

fn rule_error(rule: &[(f64, f64)], z0: f64, g0: f64, c: f64) -> f64 {
    let exact = g0 * z0 * (1.0 / z0).atan() + c;
    let q: f64 = rule.iter().map(|&(z, w)| w * (g0 * shape(z, z0) + c)).sum();
    q / exact - 1.0
}

/// Weighted least squares for g0 and c at fixed z0; returns (chi2, g0, c).
fn fit_at(points: &[(f64, f64, f64)], z0: f64) -> (f64, f64, f64) {
    let (mut saa, mut sab, mut sbb, mut say, mut sby) = (0.0, 0.0, 0.0, 0.0, 0.0);
    for &(z, g, e) in points {
        let (a, u) = (shape(z, z0), 1.0 / (e * e));
        saa += u * a * a;
        sab += u * a;
        sbb += u;
        say += u * a * g;
        sby += u * g;
    }
    let det = saa * sbb - sab * sab;
    let g0 = (say * sbb - sby * sab) / det;
    let c = (saa * sby - sab * say) / det;
    let chi2 = points.iter().map(|&(z, g, e)| ((g - g0 * shape(z, z0) - c) / e).powi(2)).sum();
    (chi2, g0, c)
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 3 {
        eprintln!("usage: quadrature_check <nodes file> <report> [<report> ...]");
        std::process::exit(2);
    }
    let rule = read_nodes(&args[1]);
    println!("# quadrature_check (YM-N09, exploratory): 12-point rule against fitted shapes of the even part");
    println!("\npure peak 1/(1 + z^2/z0^2) on [0, 1]: relative error of the rule");
    for z0 in [0.05, 0.10, 0.15, 0.19, 0.22, 0.30, 0.50, 1.00] {
        println!("  z0 = {z0:.2}: eps = {:+.5}", rule_error(&rule, z0, 1.0, 0.0));
    }
    println!("\nfit g0/(1 + z^2/z0^2) + c to the six even-part values (one plane, n = 6)");
    println!("(shift of 1-r: value under the fitted shape minus the registered value; best fit, then the range)");
    println!("label     z0(best)  chi2   g0        c         eps(best)  eps range (chi2 <= min+1)   z0 range         shift of 1-r (best, range)      SE of 1-r");
    for path in &args[2..] {
        for label in read_report(path) {
            if label.n != 6 || !label.name.ends_with("-a0") || label.even.len() != 6 {
                continue;
            }
            let points: Vec<(f64, f64, f64)> =
                rule.iter().zip(&label.even).map(|(&(z, _), &(g, e))| (z, g, e)).collect();
            let grid: Vec<(f64, f64, f64, f64, f64)> = (0..=600)
                .map(|i| {
                    let z0 = 0.01 * 400f64.powf(i as f64 / 600.0);
                    let (chi2, g0, c) = fit_at(&points, z0);
                    (z0, chi2, g0, c, rule_error(&rule, z0, g0, c))
                })
                .collect();
            let best = *grid.iter().min_by(|a, b| a.1.partial_cmp(&b.1).unwrap()).unwrap();
            let near: Vec<_> = grid.iter().filter(|p| p.1 <= best.1 + 1.0).collect();
            let eps_lo = near.iter().map(|p| p.4).fold(f64::INFINITY, f64::min);
            let eps_hi = near.iter().map(|p| p.4).fold(f64::NEG_INFINITY, f64::max);
            let z0_lo = near.iter().map(|p| p.0).fold(f64::INFINITY, f64::min);
            let z0_hi = near.iter().map(|p| p.0).fold(f64::NEG_INFINITY, f64::max);
            // Registered l = -log r is the rule value; the shape's exact value is l / (1 + eps).
            let l = -label.log_r;
            let r_registered = (-l).exp();
            let shift = |eps: f64| r_registered - (-l / (1.0 + eps)).exp();
            println!(
                "{:<9} {:7.3} {:7.2} {:+.5} {:+.5}  {:+.5}   [{:+.5}, {:+.5}]   [{:.3}, {:.3}]   {:+.5} [{:+.5}, {:+.5}]   {:.5}",
                label.name, best.0, best.1, best.2, best.3, best.4, eps_lo, eps_hi, z0_lo, z0_hi, shift(best.4),
                shift(eps_hi), shift(eps_lo), r_registered * label.log_r_error
            );
        }
    }
}
