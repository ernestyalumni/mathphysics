//! Shared routines of the center-twist studies (YM-N09, YM-N09c, YM-N13).
//!
//! The ratio r = Z(twisted)/Z(untwisted) of the short Wilson box is obtained from
//! log r = -beta int_{-1}^{1} <X>_z dz, where X is the sum of a0 over the twist stacks and z their
//! coupling sign (see the example `twist_node`). This module holds what the reducers have in common:
//! quadrature rules in z, the reading of `twist_node` output, the pooled block statistics, and the
//! scalar model of the winding line.
use crate::stats::{mean, tau_int};
use std::path::Path;

/// Gauss-Legendre nodes (increasing) and weights on [-1, 1].
pub fn gauss_legendre(count: usize) -> Vec<(f64, f64)> {
    let n = count as f64;
    let mut rule: Vec<(f64, f64)> = (0..count)
        .map(|i| {
            let mut x = (std::f64::consts::PI * (i as f64 + 0.75) / (n + 0.5)).cos();
            let mut derivative = 0.0;
            for _ in 0..100 {
                let (mut p0, mut p1) = (1.0, x);
                for k in 2..=count {
                    let p2 = ((2 * k - 1) as f64 * x * p1 - (k - 1) as f64 * p0) / k as f64;
                    p0 = p1;
                    p1 = p2;
                }
                derivative = n * (x * p1 - p0) / (x * x - 1.0);
                let step = p1 / derivative;
                x -= step;
                if step.abs() < 1e-15 {
                    break;
                }
            }
            (x, 2.0 / ((1.0 - x * x) * derivative * derivative))
        })
        .collect();
    rule.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
    rule
}

/// Composite rule on [0, 1]: Gauss-Legendre with `points` nodes on each panel [b_i, b_{i+1}] of
/// `breaks` (increasing, from 0 to 1). Returns the nodes in increasing order with their weights; the
/// weights sum to 1.
pub fn composite_half_rule(breaks: &[f64], points: usize) -> Vec<(f64, f64)> {
    let base = gauss_legendre(points);
    let mut rule = Vec::new();
    for pair in breaks.windows(2) {
        let (a, b) = (pair[0], pair[1]);
        for &(t, w) in &base {
            rule.push((0.5 * (a + b) + 0.5 * (b - a) * t, 0.5 * (b - a) * w));
        }
    }
    rule
}

/// The symmetric rule on [-1, 1] made of a rule on [0, 1] with positive nodes and its mirror image,
/// nodes increasing. Node j and node len - 1 - j are opposite, and carry the same weight.
pub fn symmetric_rule(half: &[(f64, f64)]) -> Vec<(f64, f64)> {
    let mut rule: Vec<(f64, f64)> = half.iter().rev().map(|&(z, w)| (-z, w)).collect();
    rule.extend(half.iter().copied());
    rule
}

/// Block means (plain, integrated) of one run of `twist_node`; None if the file is missing or not
/// complete.
pub fn read_run(path: &Path) -> Option<(Vec<f64>, Vec<f64>)> {
    let text = std::fs::read_to_string(path).ok()?;
    if !text.lines().any(|line| line.starts_with("# done")) {
        return None;
    }
    let (mut plain, mut integrated) = (Vec::new(), Vec::new());
    for line in text.lines() {
        if line.starts_with('#') || line.starts_with("block") {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        plain.push(f[1].parse().ok()?);
        integrated.push(f[2].parse().ok()?);
    }
    Some((plain, integrated))
}

/// Mean, standard error and autocorrelation time of pooled block series: the standard deviation over
/// all blocks divided by the square root of their number, multiplied by sqrt(2 tau) when the largest
/// integrated autocorrelation time tau of the series exceeds 1/2.
pub fn summary(series: &[Vec<f64>]) -> (f64, f64, f64) {
    let all: Vec<f64> = series.iter().flatten().copied().collect();
    let m = mean(&all);
    let variance = all.iter().map(|v| (v - m) * (v - m)).sum::<f64>() / (all.len() as f64 - 1.0);
    let tau = series.iter().map(|s| tau_int(s, 6.0)).fold(0.5, f64::max);
    (m, (variance / all.len() as f64 * (2.0 * tau).max(1.0)).sqrt(), tau)
}

/// Scalar model of the first addendum of YM-N09: the winding line of the short direction as a free
/// real scalar field of mass M on the three-torus of side 2n, antiperiodic along the twisted axes.
/// With v = 2 n M = 2 x^2 sqrt(1 - 2 pi / (3 x^2)) and A(l) = (1 + v l) exp(-v l) / (2 pi l^3),
///     -log r_k = sum over w in Z^3 with k.w odd of A(|w|),   k = 1, 2, 3 twisted planes.
/// Returns (v, [-log r_1, -log r_2, -log r_3]), or None below the Hagedorn size x^2 = 2 pi / 3.
pub fn scalar_model(x: f64) -> Option<(f64, [f64; 3])> {
    let pi = std::f64::consts::PI;
    let inside = 1.0 - 2.0 * pi / (3.0 * x * x);
    if inside <= 0.0 {
        return None;
    }
    let v = 2.0 * x * x * inside.sqrt();
    let mut sums = [0.0f64; 3];
    for a in -30i32..=30 {
        for b in -30i32..=30 {
            for c in -30i32..=30 {
                if a == 0 && b == 0 && c == 0 {
                    continue;
                }
                let l = ((a * a + b * b + c * c) as f64).sqrt();
                let amplitude = (1.0 + v * l) * (-v * l).exp() / (2.0 * pi * l * l * l);
                for (planes, sum) in sums.iter_mut().enumerate() {
                    let parity = match planes { 0 => a, 1 => a + b, _ => a + b + c };
                    if parity.rem_euclid(2) == 1 {
                        *sum += amplitude;
                    }
                }
            }
        }
    }
    Some((v, sums))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn composite_rule_integrates_polynomials_and_is_symmetric() {
        let half = composite_half_rule(&[0.0, 0.25, 1.0], 6);
        assert_eq!(half.len(), 12);
        assert!(half.windows(2).all(|p| p[0].0 < p[1].0));
        assert!((half.iter().map(|p| p.1).sum::<f64>() - 1.0).abs() < 1e-14);
        // Exact for polynomials of degree at most 11 on each panel: check z^10 on [0, 1].
        let integral: f64 = half.iter().map(|&(z, w)| w * z.powi(10)).sum();
        assert!((integral - 1.0 / 11.0).abs() < 1e-14);
        let rule = symmetric_rule(&half);
        assert_eq!(rule.len(), 24);
        for j in 0..rule.len() {
            let (z, w) = rule[j];
            let (zm, wm) = rule[rule.len() - 1 - j];
            assert!((z + zm).abs() < 1e-15 && (w - wm).abs() < 1e-15);
        }
        // An odd function integrates to zero and an even one to twice its half integral.
        let odd: f64 = rule.iter().map(|&(z, w)| w * z.powi(3)).sum();
        let even: f64 = rule.iter().map(|&(z, w)| w * z.powi(2)).sum();
        assert!(odd.abs() < 1e-15 && (even - 2.0 / 3.0).abs() < 1e-14);
    }

    #[test]
    fn scalar_model_matches_the_registered_values() {
        // Values printed in the first addendum of YM-N09 (design, December 5, 2026).
        let (_, sums) = scalar_model(1.65).unwrap();
        assert!((1.0 - (-sums[0]).exp() - 0.1446).abs() < 5e-5);
        assert!(scalar_model(1.35).is_none());
    }
}
