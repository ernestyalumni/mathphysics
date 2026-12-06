//! Error and cost budget for a measurement of the three center-twist ratios at x = 2.05 (YM-N09b).
//! Design and costing only: this program reads completed YM-N09 run files and prints a budget. It
//! starts no simulation.
//!
//! Usage: three_ratio_budget <folder of the complete N09 labels> <pilot folder> [<pilot folder> ...]
//!
//! The reading of one label replicates the registered reducer `twist_reduce` (same quadrature, same
//! pooled standard error with the factor sqrt(2 tau)); `twist_reduce` itself is left unchanged because
//! the registered cell F6 is read with it. Printed log r values can be compared line by line with
//! `ledger/evidence/YM-N09/report.txt` and `report-d6.txt`.
//!
//! Notation. l_j = -log r_j for j = 1, 2, 3 twisted planes, U = (1 + 3 r1^2 + 3 r2^2 + r3^2) / 8 the sum
//! of the squared sector weights, threshold exp(-1/45). For one label with node means m_k, standard
//! errors e_k and N_k updates at node k, s_k = e_k sqrt(N_k) is the effective standard deviation per
//! update (autocorrelation included). With weights w_k of the rule, the error of l at N updates in all
//! is K / sqrt(N), with K_eq = beta sqrt(12 sum w_k^2 s_k^2) for equal updates per node and
//! K_ney = beta sum w_k s_k for updates proportional to w_k s_k (Neyman allocation).
use lattice_gauge::stats::{mean, tau_int};
use std::path::Path;

const NODES: usize = 12;
/// (label, n, beta, x, twisted planes); couplings as registered for YM-N08 and YM-N09.
const LABELS: [(&str, usize, f64, f64, usize); 11] = [
    ("B4-a0", 4, 2.3273, 1.35, 1),
    ("B4-a01", 4, 2.3273, 1.35, 2),
    ("B4-a012", 4, 2.3273, 1.35, 3),
    ("C4-a0", 4, 2.2796, 1.55, 1),
    ("C4-a01", 4, 2.2796, 1.55, 2),
    ("C4-a012", 4, 2.2796, 1.55, 3),
    ("D4-a0", 4, 2.2535, 1.65, 1),
    ("E4-a0", 4, 2.2290, 1.75, 1),
    ("B6-a0", 6, 2.4483, 1.35, 1),
    ("C6-a0", 6, 2.4084, 1.55, 1),
    ("D6-a0", 6, 2.3898, 1.65, 1),
];
/// Target cell: G6 of the YM-N08 third addendum and of `twist_reduce`, n = 6, x = 2.05.
const TARGET: (f64, f64) = (2.3235, 2.05);
/// Reference cells at n = 6 for a small-twist pilot (from `twist_reduce`): E6 and F6.
const PILOT_CELLS: [(&str, f64, f64); 2] = [("E6", 2.3719, 1.75), ("F6", 2.3467, 1.90)];
/// Teper, hep-th/9812187, Table 10, as quoted in the YM-N08 design: a sqrt(sigma) at beta = 2.2..2.7.
const SCALE_TABLE: [(f64, f64); 6] = [(2.2, 0.4690), (2.3, 0.3690), (2.4, 0.2660), (2.5, 0.1881), (2.6, 0.1326), (2.7, 0.1005)];
/// Updates per second per card with three runs sharing it, n = 6, GPU path of `twist_node`:
/// executor's figures (1.2 ms per update on the RTX 3060, 2.6 ms on the laptop RTX 3070).
const RATE_3060: f64 = 3.0 / 1.2e-3;
const RATE_3070: f64 = 3.0 / 2.6e-3;
/// Two-sided 95% quantile and the one-sided quantiles for power 0.5, 0.8, 0.9.
const Z_CALL: f64 = 1.959964;
const POWERS: [(f64, f64); 3] = [(0.5, 0.0), (0.8, 0.841621), (0.9, 1.281552)];

fn threshold() -> f64 {
    (-1.0f64 / 45.0).exp()
}

/// Gauss-Legendre nodes (increasing) and weights on [-1, 1]; same routine as `twist_reduce`.
fn gauss_legendre(count: usize) -> Vec<(f64, f64)> {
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

/// A rule on [0, 1] for the even part g(z) = <X>_z + <X>_{-z}: (z_i, u_i). The 12-point rule on [-1, 1]
/// gives the six positive nodes with their weights.
fn half_rule_gl12() -> Vec<(f64, f64)> {
    gauss_legendre(NODES).into_iter().filter(|p| p.0 > 0.0).collect()
}

/// Composite rule on [0, 1]: Gauss-Legendre with `points` nodes on each panel [b_i, b_{i+1}].
fn composite_rule(breaks: &[f64], points: usize) -> Vec<(f64, f64)> {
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

/// One complete run: (measured updates, integrated-estimator block means, seconds per update).
struct Run {
    updates: usize,
    blocks: Vec<f64>,
    seconds_per_update: f64,
}

fn header_value(header: &str, key: &str) -> Option<f64> {
    header.split_whitespace().find_map(|field| field.strip_prefix(key).and_then(|v| v.parse().ok()))
}

fn read_run(path: &Path) -> Option<Run> {
    let text = std::fs::read_to_string(path).ok()?;
    let header = text.lines().next()?;
    let done = text.lines().find(|line| line.starts_with("# done"))?;
    let (burn, meas) = (header_value(header, "burn=")?, header_value(header, "meas=")?);
    let seconds = header_value(done, "seconds=")?;
    let mut blocks = Vec::new();
    for line in text.lines() {
        if line.starts_with('#') || line.starts_with("block") {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        blocks.push(f[2].parse().ok()?);
    }
    Some(Run { updates: meas as usize, blocks, seconds_per_update: seconds / (burn + meas) })
}

/// Pooled mean, standard error and largest autocorrelation time, exactly as in `twist_reduce`.
fn summary(series: &[Vec<f64>]) -> (f64, f64, f64) {
    let all: Vec<f64> = series.iter().flatten().copied().collect();
    let m = mean(&all);
    let variance = all.iter().map(|v| (v - m) * (v - m)).sum::<f64>() / (all.len() as f64 - 1.0);
    let tau = series.iter().map(|s| tau_int(s, 6.0)).fold(0.5, f64::max);
    (m, (variance / all.len() as f64 * (2.0 * tau).max(1.0)).sqrt(), tau)
}

/// Per node: (mean, standard error, tau, updates).
struct Node {
    mean: f64,
    error: f64,
    tau: f64,
    updates: usize,
}

fn read_node(folder: &Path, label: &str, node: usize) -> Option<Node> {
    let runs: Vec<Run> = (0..64).filter_map(|r| read_run(&folder.join(format!("{label}-k{node}-r{r}.tsv")))).collect();
    if runs.is_empty() {
        return None;
    }
    let series: Vec<Vec<f64>> = runs.iter().map(|r| r.blocks.clone()).collect();
    let (m, e, tau) = summary(&series);
    Some(Node { mean: m, error: e, tau, updates: runs.iter().map(|r| r.updates).sum() })
}

/// Reading of one label: l = -log r, its error, and the constants K_eq, K_ney.
struct Reading {
    l: f64,
    error: f64,
    tau: f64,
    updates: usize,
    k_eq: f64,
    k_ney: f64,
    /// (|z|, s at -z, s at +z) for the six positive nodes.
    profile: Vec<(f64, f64, f64)>,
    /// (z, g, error of g) for the six positive nodes.
    even: Vec<(f64, f64, f64)>,
}

fn read_label(folder: &Path, label: &str, beta: f64) -> Option<Reading> {
    let rule = gauss_legendre(NODES);
    let nodes: Vec<Node> = (0..NODES).map(|k| read_node(folder, label, k)).collect::<Option<Vec<_>>>()?;
    let integral: f64 = nodes.iter().zip(&rule).map(|(n, p)| p.1 * n.mean).sum();
    let variance: f64 = nodes.iter().zip(&rule).map(|(n, p)| (p.1 * n.error).powi(2)).sum();
    let updates: usize = nodes.iter().map(|n| n.updates).sum();
    let s: Vec<f64> = nodes.iter().map(|n| n.error * (n.updates as f64).sqrt()).collect();
    let k_eq = beta * (NODES as f64 * rule.iter().zip(&s).map(|(p, s)| (p.1 * s).powi(2)).sum::<f64>()).sqrt();
    let k_ney = beta * rule.iter().zip(&s).map(|(p, s)| p.1 * s).sum::<f64>();
    let profile = (NODES / 2..NODES).map(|k| (rule[k].0, s[NODES - 1 - k], s[k])).collect();
    let even = (NODES / 2..NODES)
        .map(|k| {
            let (a, b) = (&nodes[k], &nodes[NODES - 1 - k]);
            (rule[k].0, a.mean + b.mean, (a.error.powi(2) + b.error.powi(2)).sqrt())
        })
        .collect();
    Some(Reading {
        l: beta * integral,
        error: beta * variance.sqrt(),
        tau: nodes.iter().map(|n| n.tau).fold(0.0, f64::max),
        updates,
        k_eq,
        k_ney,
        profile,
        even,
    })
}

/// Weighted fit of g(z) = g0 / (1 + z^2 / z0^2) + c over a logarithmic grid of z0. Returns, for the
/// best z0 and for the range of z0 with chi^2 within 1 of the minimum: (z0, chi^2, g0, c, relative
/// error of the given half rule for the fitted shape), and the range (min, max) of that relative error.
fn lorentz_fit(points: &[(f64, f64, f64)], rule: &[(f64, f64)]) -> ((f64, f64, f64, f64, f64), (f64, f64)) {
    let mut grid = Vec::new();
    for i in 0..=600 {
        let z0 = 0.01 * (400.0f64).powf(i as f64 / 600.0);
        // Linear least squares in (g0, c) with weights 1 / error^2.
        let (mut saa, mut sab, mut sbb, mut say, mut sby) = (0.0, 0.0, 0.0, 0.0, 0.0);
        for &(z, g, e) in points {
            let a = 1.0 / (1.0 + (z / z0).powi(2));
            let w = 1.0 / (e * e);
            saa += w * a * a;
            sab += w * a;
            sbb += w;
            say += w * a * g;
            sby += w * g;
        }
        let det = saa * sbb - sab * sab;
        let g0 = (say * sbb - sab * sby) / det;
        let c = (saa * sby - sab * say) / det;
        let chi2: f64 = points.iter().map(|&(z, g, e)| ((g - g0 / (1.0 + (z / z0).powi(2)) - c) / e).powi(2)).sum();
        let exact = g0 * z0 * (1.0 / z0).atan() + c;
        let quadrature: f64 = rule.iter().map(|&(z, u)| u * (g0 / (1.0 + (z / z0).powi(2)) + c)).sum();
        grid.push((z0, chi2, g0, c, quadrature / exact - 1.0));
    }
    let best = *grid.iter().min_by(|a, b| a.1.partial_cmp(&b.1).unwrap()).unwrap();
    let within: Vec<f64> = grid.iter().filter(|p| p.1 <= best.1 + 1.0).map(|p| p.4).collect();
    (best, (within.iter().copied().fold(f64::INFINITY, f64::min), within.iter().copied().fold(f64::NEG_INFINITY, f64::max)))
}

/// Relative error of a half rule for the pure shape 1 / (1 + z^2 / z0^2) on [0, 1].
fn lorentz_rule_error(rule: &[(f64, f64)], z0: f64) -> f64 {
    let exact = z0 * (1.0 / z0).atan();
    rule.iter().map(|&(z, u)| u / (1.0 + (z / z0).powi(2))).sum::<f64>() / exact - 1.0
}

/// Scalar model of the YM-N09 addendum: (l1, l2, l3), or None below the Hagedorn size.
fn scalar(x: f64) -> Option<[f64; 3]> {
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
                    let parity = match planes {
                        0 => a,
                        1 => a + b,
                        _ => a + b + c,
                    };
                    if parity.rem_euclid(2) == 1 {
                        *sum += amplitude;
                    }
                }
            }
        }
    }
    Some(sums)
}

fn ratios(l: &[f64; 3]) -> [f64; 3] {
    [(-l[0]).exp(), (-l[1]).exp(), (-l[2]).exp()]
}

/// The three-ratio statistic U.
fn u_three(l: &[f64; 3]) -> f64 {
    let r = ratios(l);
    (1.0 + 3.0 * r[0] * r[0] + 3.0 * r[1] * r[1] + r[2] * r[2]) / 8.0
}

/// Range of r3 allowed by nonnegative sector weights under cubic symmetry, given r1 and r2.
fn r3_range(r1: f64, r2: f64) -> (f64, f64) {
    let lo = (r1 + r2 - 1.0).max(-1.0 - 3.0 * r1 - 3.0 * r2);
    let hi = (1.0 + r1 - r2).min(1.0 - 3.0 * r1 + 3.0 * r2);
    (lo, hi)
}

/// Bounds on U from r1 and r2 alone (nonnegative weights, cubic symmetry).
fn u_two(l: &[f64; 3], upper: bool) -> f64 {
    let r = ratios(l);
    let (lo, hi) = r3_range(r[0], r[1]);
    let (min_sq, max_sq) = if lo <= 0.0 && hi >= 0.0 { (0.0, lo.powi(2).max(hi.powi(2))) } else { (lo.powi(2).min(hi.powi(2)), lo.powi(2).max(hi.powi(2))) };
    (1.0 + 3.0 * r[0] * r[0] + 3.0 * r[1] * r[1] + if upper { max_sq } else { min_sq }) / 8.0
}

/// Bounds on U from r1 alone (nonnegative weights, cubic symmetry): the minimum is at the vertex
/// w2 = w3 = 0, the maximum (1 + r1^2) / 2 at w1 = w2 = 0. `brute_min_u` checks the minimum.
fn u_one(l: &[f64; 3], upper: bool) -> f64 {
    let r1 = (-l[0]).exp();
    if upper {
        (1.0 + r1 * r1) / 2.0
    } else {
        ((3.0 * r1 - 1.0).powi(2) + 3.0 * (1.0 - r1).powi(2)) / 4.0
    }
}

/// Minimum of w0^2 + 3 w1^2 + 3 w2^2 + w3^2 over nonnegative cubic-symmetric weights with sum one and
/// one-plane ratio r1, by a grid over (w2, w3).
fn brute_min_u(r1: f64) -> f64 {
    let half = (1.0 - r1) / 2.0;
    let mut best = f64::INFINITY;
    let steps = 2000;
    for i in 0..=steps {
        for j in 0..=steps {
            let w2 = half / 2.0 * i as f64 / steps as f64;
            let w3 = half * j as f64 / steps as f64;
            let w1 = half - 2.0 * w2 - w3;
            if w1 < 0.0 {
                continue;
            }
            let w0 = r1 - w1 + w2 + w3;
            if w0 < 0.0 {
                continue;
            }
            best = best.min(w0 * w0 + 3.0 * w1 * w1 + 3.0 * w2 * w2 + w3 * w3);
        }
    }
    best
}

/// Decision statistics: (name, planes measured, statistic as a function of (l1, l2, l3)).
type Statistic = (&'static str, usize, fn(&[f64; 3]) -> f64);
const STATISTICS: [Statistic; 5] = [
    ("1P lower bound (r1 only)", 1, |l| u_one(l, false)),
    ("1P upper bound (r1 only)", 1, |l| u_one(l, true)),
    ("2P lower bound (r1, r2)", 2, |l| u_two(l, false)),
    ("2P upper bound (r1, r2)", 2, |l| u_two(l, true)),
    ("3P U (r1, r2, r3)", 3, u_three),
];

/// Magnitudes of the derivatives of a statistic with respect to l1, l2, l3 (central differences).
fn sensitivities(f: fn(&[f64; 3]) -> f64, l: &[f64; 3], planes: usize) -> [f64; 3] {
    let mut c = [0.0; 3];
    for j in 0..planes {
        let h = 1e-6;
        let (mut up, mut down) = (*l, *l);
        up[j] += h;
        down[j] -= h;
        c[j] = ((f(&up) - f(&down)) / (2.0 * h)).abs();
    }
    c
}

/// Smallest x in [lo, hi] at which the statistic of the model reaches the threshold (bisection).
fn crossing(f: fn(&[f64; 3]) -> f64, lo: f64, hi: f64) -> f64 {
    let g = |x: f64| f(&scalar(x).unwrap()) - threshold();
    let (mut a, mut b) = (lo, hi);
    for _ in 0..60 {
        let m = 0.5 * (a + b);
        if (g(m) > 0.0) == (g(b) > 0.0) {
            b = m;
        } else {
            a = m;
        }
    }
    0.5 * (a + b)
}

/// Standard normal distribution function (complementary error function of Numerical Recipes,
/// relative error below 1.2e-7).
fn normal_cdf(x: f64) -> f64 {
    let z = x.abs() / std::f64::consts::SQRT_2;
    let t = 1.0 / (1.0 + 0.5 * z);
    let erfc = t * (-z * z - 1.26551223 + t * (1.00002368 + t * (0.37409196 + t * (0.09678418 + t * (-0.18628806 + t * (0.27886807 + t * (-1.13520398 + t * (1.48851587 + t * (-0.82215223 + t * 0.17087277))))))))).exp();
    if x >= 0.0 { 1.0 - 0.5 * erfc } else { 0.5 * erfc }
}

/// Nodes and weights of a standard normal on [-6, 6] (trapezoid, normalized).
fn normal_grid(count: usize) -> Vec<(f64, f64)> {
    let step = 12.0 / (count - 1) as f64;
    let raw: Vec<(f64, f64)> = (0..count).map(|i| {
        let t = -6.0 + step * i as f64;
        (t, (-0.5 * t * t).exp())
    }).collect();
    let total: f64 = raw.iter().map(|p| p.1).sum();
    raw.into_iter().map(|(t, w)| (t, w / total)).collect()
}

/// a sqrt(sigma) at beta: linear interpolation in the logarithm (registered rule), or a quadratic in
/// the logarithm through the three table entries starting at index `first`.
fn scale_linear(beta: f64) -> f64 {
    let i = SCALE_TABLE.windows(2).position(|w| beta >= w[0].0 && beta <= w[1].0).unwrap();
    let ((b0, a0), (b1, a1)) = (SCALE_TABLE[i], SCALE_TABLE[i + 1]);
    (a0.ln() + (beta - b0) / (b1 - b0) * (a1.ln() - a0.ln())).exp()
}

fn scale_quadratic(beta: f64, first: usize) -> f64 {
    let p = &SCALE_TABLE[first..first + 3];
    let mut value = 0.0;
    for i in 0..3 {
        let mut basis = 1.0;
        for j in 0..3 {
            if i != j {
                basis *= (beta - p[j].0) / (p[i].0 - p[j].0);
            }
        }
        value += basis * p[i].1.ln();
    }
    value.exp()
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 3 {
        eprintln!("usage: three_ratio_budget <folder of the complete N09 labels> <pilot folder> [<pilot folder> ...]");
        std::process::exit(2);
    }
    let folder = Path::new(&args[1]);
    let thr = threshold();
    let gl12 = half_rule_gl12();
    println!("# three_ratio_budget (YM-N09b): design and costing only; no simulation is started");
    println!("threshold exp(-1/45) = {thr:.6}; one-ratio bound 1 - r <= {:.5}", 1.0 - (2.0 * thr - 1.0).sqrt());

    // 1. Inputs from the completed labels.
    println!("\n## 1. Completed labels, primary (link-integrated) estimator");
    println!("label     n     x    beta   -log r     error   tau_max   updates   K_eq    K_ney  (K_ney/K_eq)^2  g(0.368)/g(0.125)");
    let mut readings = Vec::new();
    for (label, n, beta, x, planes) in LABELS {
        let reading = read_label(folder, label, beta).unwrap_or_else(|| panic!("label {label} incomplete"));
        let shape = reading.even[1].1 / reading.even[0].1;
        println!(
            "{label:<8} {n:>2} {x:5.2} {beta:.4} {:9.5} {:9.5} {:7.2} {:11} {:7.3} {:7.3} {:9.3} {:13.2}",
            reading.l, reading.error, reading.tau, reading.updates, reading.k_eq, reading.k_ney, (reading.k_ney / reading.k_eq).powi(2), shape
        );
        readings.push((label, n, beta, x, planes, reading));
    }
    let find = |name: &str| &readings.iter().find(|r| r.0 == name).unwrap().5;

    println!("\nPer-update standard deviation s at the nodes (mean of -z and +z), n = 6:");
    print!("label   ");
    for (z, _) in &gl12 {
        print!(" z={z:.3}");
    }
    println!();
    for name in ["B6-a0", "C6-a0", "D6-a0"] {
        print!("{name:<8}");
        for p in &find(name).profile {
            print!(" {:7.2}", 0.5 * (p.1 + p.2));
        }
        println!();
    }

    // 1b. Pilot at C6 (single replica per node, nodes at +-z).
    println!("\n## 1b. Exploratory small-twist pilot at C6 (GPU path, one run per node)");
    let pilot_z = [0.005, 0.015, 0.03, 0.06, 0.09, 0.2];
    let pilot_pairs = [(0usize, 1usize), (6, 7), (2, 3), (8, 9), (4, 5), (10, 11)];
    let mut pilot_runs: Vec<Option<Run>> = (0..12).map(|_| None).collect();
    for extra in &args[2..] {
        for (k, slot) in pilot_runs.iter_mut().enumerate() {
            if slot.is_none() {
                *slot = read_run(&Path::new(extra).join(format!("P6-k{k}-r0.tsv")));
            }
        }
    }
    let mut pilot_even = Vec::new();
    let mut pilot_s = Vec::new();
    for (i, &(minus, plus)) in pilot_pairs.iter().enumerate() {
        let (a, b) = (pilot_runs[minus].as_ref().expect("pilot run missing"), pilot_runs[plus].as_ref().expect("pilot run missing"));
        let (ma, ea, _) = summary(&[a.blocks.clone()]);
        let (mb, eb, _) = summary(&[b.blocks.clone()]);
        let s = 0.5 * (ea * (a.updates as f64).sqrt() + eb * (b.updates as f64).sqrt());
        println!(
            "  z={:.3}: g = {:+.4} +- {:.4}; s = {s:.2}; seconds per update per run: {:.3e}, {:.3e}",
            pilot_z[i], ma + mb, (ea * ea + eb * eb).sqrt(), a.seconds_per_update, b.seconds_per_update
        );
        pilot_even.push((pilot_z[i], ma + mb, (ea * ea + eb * eb).sqrt()));
        pilot_s.push(s);
    }
    let desktop_seconds = mean(&[0usize, 1, 2, 3, 4, 5].iter().map(|&k| pilot_runs[k].as_ref().unwrap().seconds_per_update).collect::<Vec<_>>());
    let rate_pilot = 3.0 / desktop_seconds;
    println!("  desktop card, three runs at a time (progress log of the pilot): {:.3} ms per update per run, {rate_pilot:.0} updates per second per card", desktop_seconds * 1e3);

    // 1c. Shape of the even part and the quadrature error of the shape fitted to it.
    println!("\n## 1c. Even part g(z): fit g0 / (1 + z^2/z0^2) + c; relative error of the 12-point rule for the fitted shape");
    println!("label      points   z0    chi2   g0       c       GL12 error (best)  range for chi2 <= min + 1");
    let mut c6_all = find("C6-a0").even.clone();
    c6_all.extend(pilot_even.iter().copied());
    let mut fits: Vec<(String, Vec<(f64, f64, f64)>)> = readings.iter().map(|r| (r.0.to_string(), r.5.even.clone())).collect();
    fits.push(("C6+pilot".to_string(), c6_all.clone()));
    for (name, points) in &fits {
        let (best, range) = lorentz_fit(points, &gl12);
        println!(
            "{name:<10} {:>4}  {:6.3} {:6.2} {:+.4} {:+.4}  {:+.4}            [{:+.4}, {:+.4}]",
            points.len(), best.0, best.1, best.2, best.3, best.4, range.0, range.1
        );
    }

    // 1d. Rules for the even part: error for a pure Lorentzian peak, and statistical cost.
    println!("\n## 1d. Rules for the even part on [0, 1]: relative error for the pure peak 1/(1 + z^2/z0^2)");
    let rules: Vec<(&str, Vec<(f64, f64)>)> = vec![
        ("GL12 on [-1,1] (registered, 6 pairs)", gl12.clone()),
        ("GL6 on [0,0.25] + GL6 on [0.25,1] (12 pairs)", composite_rule(&[0.0, 0.25, 1.0], 6)),
        ("GL4 on [0,0.1],[0.1,0.35],[0.35,1] (12 pairs)", composite_rule(&[0.0, 0.1, 0.35, 1.0], 4)),
    ];
    print!("rule                                              ");
    let widths = [0.02, 0.03, 0.05, 0.1, 0.2, 0.36];
    for z0 in widths {
        print!(" z0={z0:<5}");
    }
    println!();
    for (name, rule) in &rules {
        print!("{name:<50}");
        for z0 in widths {
            print!(" {:+.5}", lorentz_rule_error(rule, z0));
        }
        println!();
    }
    // Statistical cost of a rule under Neyman allocation: (sum over nodes of u s(z))^2 with s(z)
    // interpolated linearly from the D6 node profile, extended flat below the innermost node with the
    // ratio measured by the C6 pilot.
    let d6 = find("D6-a0");
    let c6 = find("C6-a0");
    let small_ratio = mean(&pilot_s) / (0.5 * (c6.profile[0].1 + c6.profile[0].2));
    let s_of = |z: f64| -> f64 {
        let p: Vec<(f64, f64)> = d6.profile.iter().map(|q| (q.0, 0.5 * (q.1 + q.2))).collect();
        if z <= p[0].0 {
            return p[0].1 * (1.0 + (small_ratio - 1.0) * (1.0 - z / p[0].0));
        }
        for w in p.windows(2) {
            if z <= w[1].0 {
                return w[0].1 + (z - w[0].0) / (w[1].0 - w[0].0) * (w[1].1 - w[0].1);
            }
        }
        p[p.len() - 1].1
    };
    println!("  pilot s at |z| <= 0.2 relative to C6 s at z = 0.125: {small_ratio:.3}");
    let cost_gl12: f64 = gl12.iter().map(|&(z, u)| 2.0 * u * s_of(z)).sum::<f64>().powi(2);
    for (name, rule) in &rules {
        let cost: f64 = rule.iter().map(|&(z, u)| 2.0 * u * s_of(z)).sum::<f64>().powi(2);
        println!("  Neyman cost relative to GL12, s(z) from D6: {:.3}   {name}", cost / cost_gl12);
    }

    // 2. Variance per update for two and three planes relative to one plane.
    println!("\n## 2. Variance per update relative to one plane (K_ney^2 ratios, n = 4)");
    let mut plane_ratio = [1.0f64, 0.0, 0.0];
    for cell in ["B4", "C4"] {
        let one = find(&format!("{cell}-a0")).k_ney;
        let two = find(&format!("{cell}-a01")).k_ney;
        let three = find(&format!("{cell}-a012")).k_ney;
        println!("  {cell}: two planes {:.3}, three planes {:.3}", (two / one).powi(2), (three / one).powi(2));
        plane_ratio[1] = plane_ratio[1].max(two / one);
        plane_ratio[2] = plane_ratio[2].max(three / one);
    }
    println!("  planning ratios of K (larger of B4, C4): {:.3}, {:.3}", plane_ratio[1], plane_ratio[2]);

    // 3. Data against the scalar model.
    println!("\n## 3. Measured -log r against the scalar model (x >= 1.55)");
    let (mut sum_sq, mut sum_stat, mut count) = (0.0, 0.0, 0.0);
    for (label, _, _, x, planes, reading) in &readings {
        if *x < 1.5 {
            continue;
        }
        let model = scalar(*x).unwrap()[*planes - 1];
        let log_ratio = (reading.l / model).ln();
        println!("  {label:<8} measured {:.5} +- {:.5}, model {model:.5}, log(measured/model) = {log_ratio:+.4}", reading.l, reading.error);
        sum_sq += log_ratio * log_ratio;
        sum_stat += (reading.error / reading.l).powi(2);
        count += 1.0;
    }
    let rms = (sum_sq / count).sqrt();
    let excess = (sum_sq / count - sum_stat / count).max(0.0).sqrt();
    println!("  rms of log(measured/model) = {rms:.4}; mean statistical part = {:.4}; excess = {excess:.4}", (sum_stat / count).sqrt());

    // 4. The model at the target and the decision statistics.
    let (beta_t, x_t) = TARGET;
    let lt = scalar(x_t).unwrap();
    let rt = ratios(&lt);
    let u_t = u_three(&lt);
    println!("\n## 4. Scalar model at x = {x_t} (cell G6, n = 6, beta = {beta_t})");
    println!("  -log r = {:.5}, {:.5}, {:.5}; 1 - r = {:.5}, {:.5}, {:.5}", lt[0], lt[1], lt[2], 1.0 - rt[0], 1.0 - rt[1], 1.0 - rt[2]);
    println!("  -log r2 / -log r1 = {:.3}, -log r3 / -log r1 = {:.3} (independent axes: 2, 3)", lt[1] / lt[0], lt[2] / lt[0]);
    println!("  U = {u_t:.6}; U - threshold = {:+.6}; -log U = {:.6}", u_t - thr, -u_t.ln());
    let w = [
        (1.0 + 3.0 * rt[0] + 3.0 * rt[1] + rt[2]) / 8.0,
        (1.0 + rt[0] - rt[1] - rt[2]) / 8.0,
        (1.0 - rt[0] - rt[1] + rt[2]) / 8.0,
        (1.0 - 3.0 * rt[0] + 3.0 * rt[1] - rt[2]) / 8.0,
    ];
    let flux_squares = 3.0 * w[1] * w[1] + 3.0 * w[2] * w[2] + w[3] * w[3];
    println!("  sector weights w0 = {:.6}, w1 = {:.3e}, w2 = {:.3e}, w3 = {:.3e} (multiplicities 1, 3, 3, 1)", w[0], w[1], w[2], w[3]);
    let pi_necessary = (thr - flux_squares) / (w[0] * w[0]);
    let pi_sufficient = thr / (w[0] * w[0]);
    println!("  purity of the zero-flux sector needed for kappa <= 1/45: pi_0 >= {pi_necessary:.5} (necessary), pi_0 >= {pi_sufficient:.5} (sufficient)");
    println!("  that is -log pi_0 <= {:.5} (necessary) or {:.5} (sufficient), against 1/45 = {:.5}", -pi_necessary.ln(), -pi_sufficient.ln(), 1.0 / 45.0);
    println!("  check of the one-plane minimum: closed form {:.7}, grid {:.7}", u_one(&lt, false), brute_min_u(rt[0]));
    let a_star = (3.0 - (9.0 - 12.0 * (1.0 - thr)).sqrt()) / 6.0;
    println!("  r1 alone decides U >= threshold if 1 - r1 <= {a_star:.5}; U < threshold if 1 - r1 > {:.5}", 1.0 - (2.0 * thr - 1.0).sqrt());
    let (r3lo, r3hi) = r3_range(rt[0], rt[1]);
    println!("  r1, r2 bound r3 to [{r3lo:.5}, {r3hi:.5}] (model r3 = {:.5}); U in [{:.6}, {:.6}]", rt[2], u_two(&lt, false), u_two(&lt, true));
    println!("  statistic                     value      - threshold   c1      c2      c3     sum c_j l_j   model crossing x");
    let mut stat_rows = Vec::new();
    for (name, planes, f) in STATISTICS {
        let value = f(&lt);
        let c = sensitivities(f, &lt, planes);
        let linear: f64 = (0..3).map(|j| c[j] * lt[j]).sum();
        let x_cross = crossing(f, 1.6, 2.6);
        println!("  {name:<28} {value:.6} {:+.6}   {:.4}  {:.4}  {:.4}   {linear:.5}      {x_cross:.4}", value - thr, c[0], c[1], c[2]);
        stat_rows.push((name, planes, f, value - thr, c, linear));
    }
    let dx = 1e-4;
    let (lp, lm) = (scalar(x_t + dx).unwrap(), scalar(x_t - dx).unwrap());
    let du_dx = (u_three(&lp) - u_three(&lm)) / (2.0 * dx);
    print!("  d log l_j / d log x at x = {x_t}:");
    for j in 0..3 {
        print!(" {:.2}", x_t * (lp[j].ln() - lm[j].ln()) / (2.0 * dx));
    }
    println!("; dU/dx = {du_dx:.4}; d log(1 - U) / d log x = {:.2}", x_t * ((1.0 - u_three(&lp)).ln() - (1.0 - u_three(&lm)).ln()) / (2.0 * dx));
    for relative in [0.005, 0.01, 0.02] {
        let shift = relative * x_t;
        println!(
            "  scale error {:.1}%: U(x - dx) = {:.6}, U(x + dx) = {:.6}  (dx = {shift:.4})",
            relative * 100.0,
            u_three(&scalar(x_t - shift).unwrap()),
            u_three(&scalar(x_t + shift).unwrap())
        );
    }

    // 4b. Scale table.
    println!("\n## 4b. Scale: x = n a sqrt(sigma) from the comparison table, three interpolations");
    for (cell, n, beta) in [("F6", 6.0, 2.3467), ("G6", 6.0, beta_t)] {
        let lin = n * scale_linear(beta);
        let q1 = n * scale_quadratic(beta, 0);
        let q2 = n * scale_quadratic(beta, 1);
        println!("  {cell} beta = {beta}: x = {lin:.4} (linear in log, registered), {q1:.4} (quadratic 2.2-2.4, {:+.2}%), {q2:.4} (quadratic 2.3-2.5, {:+.2}%)", 100.0 * (q1 / lin - 1.0), 100.0 * (q2 / lin - 1.0));
    }

    // 5. Planning constants at G6.
    println!("\n## 5. Planning constants at G6 (per-update K for -log r, n = 6)");
    let k1_hi = d6.k_ney;
    let k1_lo = 0.9 * d6.k_ney;
    let k1_eq = d6.k_eq;
    println!("  one plane, Neyman over nodes: K = {k1_hi:.3} (D6, upper planning value), {k1_lo:.3} (0.9 x D6, lower)");
    println!("  one plane, equal updates per node: K = {k1_eq:.3} (D6)");
    let k_of = |k1: f64| [k1, k1 * plane_ratio[1], k1 * plane_ratio[2]];

    // 6. Budget.
    println!("\n## 6. Updates and card-hours needed (cell G6, model truth, Neyman over nodes and over labels)");
    println!("  card rates: RTX 3060 {RATE_3060:.0}/s (executor's figure), {rate_pilot:.0}/s (C6 pilot); RTX 3070 {RATE_3070:.0}/s; both cards {:.0}/s", RATE_3060 + RATE_3070);
    println!("  The call 'satisfies' uses the lower bounds; eps is a coherent relative quadrature bias of every -log r_j,");
    println!("  subtracted from the margin as eps sum c_j l_j. K = D6 value; with 0.9 x D6 every cost is multiplied by 0.81.");
    println!("  statistic                     eps   margin    power  sigma needed  updates      3060 h (nominal)  3060 h (pilot rate)  days on both cards");
    for (name, planes, _, margin, c, linear) in &stat_rows {
        if name.contains("upper") {
            continue;
        }
        for eps in [0.0, 0.02, 0.05] {
            let effective = margin - eps * linear;
            for (power, z_power) in POWERS {
                let k = k_of(k1_hi);
                let spread: f64 = (0..*planes).map(|j| c[j] * k[j]).sum();
                let updates = (spread * (Z_CALL + z_power) / effective).powi(2);
                println!(
                    "  {name:<28} {eps:.2} {effective:.6}  {power:.1}  {:.6}     {updates:10.3e}   {:10.0}        {:10.0}          {:6.1}",
                    effective / (Z_CALL + z_power),
                    updates / RATE_3060 / 3600.0,
                    updates / rate_pilot / 3600.0,
                    updates / (RATE_3060 + RATE_3070) / 86400.0
                );
            }
        }
    }
    let c3 = stat_rows[4].4;
    let spread3 = |k1: f64| -> f64 { let k = k_of(k1); (0..3).map(|j| c3[j] * k[j]).sum() };
    let spread3_eq: f64 = (0..3).map(|j| c3[j] * k1_eq * [1.0, plane_ratio[1], plane_ratio[2]][j]).sum();
    println!("  three planes: sigma(U) sqrt(N) = {:.3} (Neyman, D6), {:.3} (Neyman, 0.9 D6), {:.3} (equal updates per node, D6)", spread3(k1_hi), spread3(k1_lo), spread3_eq);
    let k = k_of(k1_hi);
    let total: f64 = (0..3).map(|j| c3[j] * k[j]).sum();
    println!("  Neyman fractions of the updates over one, two, three planes: {:.3}, {:.3}, {:.3}", c3[0] * k[0] / total, c3[1] * k[1] / total, c3[2] * k[2] / total);

    // 7. Realistic allocations.
    println!("\n## 7. Allocations: three planes, D6 planning constant, eps = 0.02");
    let margin3 = stat_rows[4].3 - 0.02 * stat_rows[4].5;
    let allocations = [
        ("one RTX 3060, 3 days", RATE_3060 * 3.0 * 86400.0),
        ("one RTX 3060, 7 days", RATE_3060 * 7.0 * 86400.0),
        ("both cards, 7 days", (RATE_3060 + RATE_3070) * 7.0 * 86400.0),
        ("both cards, 14 days", (RATE_3060 + RATE_3070) * 14.0 * 86400.0),
        ("both cards, 7 days, pilot rate", (rate_pilot + RATE_3070 * rate_pilot / RATE_3060) * 7.0 * 86400.0),
    ];
    let mut sigma_week = 0.0;
    for (name, updates) in allocations {
        let sigma = spread3(k1_hi) / updates.sqrt();
        let power = normal_cdf(margin3 / sigma - Z_CALL);
        println!("  {name:<32} updates {updates:.3e}: sigma(U) = {sigma:.5}, sigma(-log r1, r2, r3) = {:.5}, {:.5}, {:.5}; margin/sigma = {:.2}; power at the model = {power:.3}",
            k[0] / (updates * c3[0] * k[0] / total).sqrt(), k[1] / (updates * c3[1] * k[1] / total).sqrt(), k[2] / (updates * c3[2] * k[2] / total).sqrt(), margin3 / sigma);
        if name == "both cards, 7 days" {
            sigma_week = sigma;
        }
    }

    // 8. Predictive: the model with an unknown normalization (1 + eta) of every l_j and an unknown scale.
    println!("\n## 8. Outcome probabilities at G6 under the model with normalization and scale uncertainty");
    println!("  l_j = l_j^model(x (1 + delta)) (1 + eta), eta ~ N(0, s_eta^2), delta ~ N(0, s_x^2); a call needs the 95% interval plus 0.02 sum c_j l_j to clear the threshold");
    println!("  The no-run option has P(undecided) = 1 at the box; its column is the model-based P(U < thr).");
    println!("  s_eta  s_x    sd(U)     P(U < thr) | one week, both cards: P(satisfies) P(violates) P(undecided) | perfect flux data: P(|U - thr| < 0.02 sum c l)");
    let grid = normal_grid(121);
    for s_x in [0.005, 0.01, 0.02] {
        let bases: Vec<[f64; 3]> = grid.iter().map(|&(tx, _)| scalar(x_t * (1.0 + s_x * tx)).unwrap()).collect();
        for s_eta in [0.05, 0.08, 0.15] {
            let (mut m1, mut m2, mut below, mut sat, mut vio, mut floor) = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
            for &(te, we) in &grid {
                for (base, &(_, wx)) in bases.iter().zip(&grid) {
                    let weight = we * wx;
                    let l = [base[0] * (1.0 + s_eta * te), base[1] * (1.0 + s_eta * te), base[2] * (1.0 + s_eta * te)];
                    let u = u_three(&l);
                    let systematic = 0.02 * (0..3).map(|j| c3[j] * l[j]).sum::<f64>();
                    m1 += weight * u;
                    m2 += weight * u * u;
                    if u < thr {
                        below += weight;
                    }
                    sat += weight * normal_cdf((u - thr - systematic) / sigma_week - Z_CALL);
                    vio += weight * normal_cdf((thr - u - systematic) / sigma_week - Z_CALL);
                    if (u - thr).abs() < systematic {
                        floor += weight;
                    }
                }
            }
            println!("  {s_eta:.2}   {s_x:.3}  {:.5}   {below:.3}      |            {sat:.3}          {vio:.3}          {:.3}     |   {floor:.3}", (m2 - m1 * m1).sqrt(), 1.0 - sat - vio);
        }
    }

    // 8b. What the registered F6 reading can add (projection; F6 is not read here).
    println!("\n## 8b. Projection: calibration of the model by the registered F6 reading (F6 not read)");
    let lf = scalar(1.90).unwrap();
    let (lfp, lfm) = (scalar(1.90 + dx).unwrap(), scalar(1.90 - dx).unwrap());
    let a_f = 1.90 * (lfp[0].ln() - lfm[0].ln()) / (2.0 * dx);
    let a_g = x_t * ((1.0 - u_three(&lp)).ln() - (1.0 - u_three(&lm)).ln()) / (2.0 * dx);
    let s_f = 0.004 / (1.0 - (-lf[0]).exp());
    println!("  F6: model 1 - r1 = {:.5}, registered expected error 0.004, relative {s_f:.3}; d log l1 / d log x = {a_f:.2} at 1.90; d log(1 - U) / d log x = {a_g:.2} at 2.05", 1.0 - (-lf[0]).exp());
    println!("  s_eta  s_x    relative sd of 1 - U at G6: before F6   after F6 (scale common to both cells)   after F6 (independent scale)");
    for s_eta in [0.05, 0.08, 0.15] {
        for s_x in [0.005, 0.01, 0.02] {
            let prior = s_eta * s_eta + a_g * a_g * s_x * s_x;
            let common = {
                let var_y = s_eta * s_eta + a_f * a_f * s_x * s_x + s_f * s_f;
                let cov = s_eta * s_eta + a_g * a_f * s_x * s_x;
                prior - cov * cov / var_y
            };
            let independent = {
                let var_y = s_eta * s_eta + a_f * a_f * s_x * s_x + s_f * s_f;
                let cov = s_eta * s_eta;
                prior - cov * cov / var_y
            };
            println!("  {s_eta:.2}   {s_x:.3}           {:.3}                 {:.3}                                    {:.3}", prior.sqrt(), common.sqrt(), independent.sqrt());
        }
    }
    println!("  model 1 - U at G6 = {:.5}; margin U - threshold = {:.5} = {:.3} of 1 - U", 1.0 - u_t, u_t - thr, (u_t - thr) / (1.0 - u_t));

    // 9. Small-twist pilot.
    println!("\n## 9. Small-twist pilot: updates for an error of g at one small z equal to a quarter of the planning value g(0) = 2 (-log r) / beta");
    let s_small = d6.profile[0].1.max(d6.profile[0].2) * small_ratio;
    for (cell, beta, x, planes) in [("G6", beta_t, x_t, 3usize), ("G6", beta_t, x_t, 1), (PILOT_CELLS[1].0, PILOT_CELLS[1].1, PILOT_CELLS[1].2, 1), (PILOT_CELLS[0].0, PILOT_CELLS[0].1, PILOT_CELLS[0].2, 1)] {
        let l = scalar(x).unwrap()[planes - 1];
        let g0 = 2.0 * l / beta;
        let s = s_small * [1.0, plane_ratio[1], plane_ratio[2]][planes - 1];
        // g needs one run at +z and one at -z; error of g = sqrt(2) s / sqrt(N per node).
        let per_node = (std::f64::consts::SQRT_2 * s / (0.25 * g0)).powi(2);
        println!(
            "  {cell} ({planes} plane(s), x = {x}): -log r = {l:.5}, g(0) planning value {g0:.5}, s = {s:.2}; {per_node:.3e} updates per node, {:.1} card-hours (3060 nominal) per value of z",
            2.0 * per_node / RATE_3060 / 3600.0
        );
    }

    // 10. Pilot costs of the candidate design.
    println!("\n## 10. Pilot costs (card-hours on the RTX 3060 at the nominal rate and at the C6 pilot rate)");
    let d6_g = find("D6-a0").even[0];
    let target = 0.015;
    let per_node = (std::f64::consts::SQRT_2 * s_small / target).powi(2);
    let small = 4.0 * 2.0 * (per_node + 3000.0);
    println!(
        "  small-twist pilot at D6 (z = 0.01, 0.03, 0.06, 0.09; error of g {target} against the registered g(0.125) = {:.3} +- {:.3}): {per_node:.3e} updates per node, {:.1} h, {:.1} h",
        d6_g.1, d6_g.2, small / RATE_3060 / 3600.0, small / rate_pilot / 3600.0
    );
    let variance = 3.0 * 12.0 * 2.0 * (50_000.0 + 3000.0);
    println!(
        "  variance pilot at G6 (three labels, 12 nodes, hot and cold replica, 50,000 updates after 3,000): {variance:.3e} updates, {:.1} h, {:.1} h",
        variance / RATE_3060 / 3600.0,
        variance / rate_pilot / 3600.0
    );
    let fractions: Vec<f64> = {
        let p: Vec<f64> = gl12.iter().zip(&d6.profile).map(|(q, s)| q.1 * 0.5 * (s.1 + s.2)).collect();
        let total: f64 = p.iter().sum();
        p.iter().map(|v| v / total).collect()
    };
    print!("  Neyman share of the updates of one label at each pair of nodes (D6 profile), |z| = ");
    for ((z, _), f) in gl12.iter().zip(&fractions) {
        print!("{z:.3}: {f:.3}  ");
    }
    println!();
    let f6_break = (1.0 - thr) / (1.0 - u_t) * lf[0];
    println!(
        "  F6 value of 1 - r1 at which the model rescaled by F6 puts G6 at the threshold: {:.4} (model at F6: {:.4})",
        1.0 - (-f6_break).exp(),
        1.0 - (-lf[0]).exp()
    );
}
