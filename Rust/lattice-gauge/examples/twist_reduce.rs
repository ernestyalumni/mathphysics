//! Design table and reduction for the center-twist ratios of the short Wilson box (YM-N09).
//!
//! Usage: twist_reduce nodes
//!        twist_reduce jobs <cells, e.g. B4,C4> <axes, e.g. 0> <first replica> <replicas>
//!        twist_reduce report <folder> [<label> <beta> <size> <runs per node>]
//!
//! The ratio r = Z(twisted)/Z(untwisted) is obtained from log r = -beta int_{-1}^{1} <X>_z dz, where
//! X is the sum of a0 over the twist stacks and z their coupling sign (see `twist_node`). The integral
//! is taken with the Gauss-Legendre rule of NODES points on [-1, 1]. The rule is symmetric, so the
//! part of <X>_z that is odd in z cancels exactly; only the even part contributes.
//!
//! `nodes` prints the rule. `jobs` prints one line per run: label, n, beta, axes, node index, z,
//! seed, replica. `report` reads `<folder>/<label>-k<node>-r<replica>.tsv` for the registered cells
//! and the axes sets `0`, `01`, `012` (label `<cell>-a<axes>`), or for one given label, and prints for
//! both estimators of `twist_node` the node means, their standard errors, log r, r and 1 - r.
//!
//! Standard errors: for each node the block means of all replicas are pooled; the error of the mean
//! is the standard deviation over blocks divided by the square root of their number, multiplied by
//! sqrt(2 tau) when the integrated autocorrelation time tau of the block series exceeds 1/2.
use lattice_gauge::stats::{mean, tau_int};
use std::path::Path;

const NODES: usize = 12;
/// (cell, n, beta, physical size x = n a sqrt(sigma)); couplings as registered for YM-N08.
const CELLS: [(&str, usize, f64, f64); 10] = [
    ("B4", 4, 2.3273, 1.35),
    ("C4", 4, 2.2796, 1.55),
    ("D4", 4, 2.2535, 1.65),
    ("E4", 4, 2.2290, 1.75),
    ("C6", 6, 2.4084, 1.55),
    ("E6", 6, 2.3719, 1.75),
    ("F6", 6, 2.3467, 1.90),
    ("G6", 6, 2.3235, 2.05),
    ("B6", 6, 2.4483, 1.35),
    ("D6", 6, 2.3898, 1.65),
];
const AXES: [&str; 3] = ["0", "01", "012"];

/// Gauss-Legendre nodes (increasing) and weights on [-1, 1].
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

fn seed(cell: usize, axes: &str, node: usize, replica: usize) -> u64 {
    140_000_000 + 1_000_000 * cell as u64 + 10_000 * axes.len() as u64 + 100 * node as u64 + replica as u64
}

/// Block means (plain, integrated) of one run; None if the file is missing or not complete.
fn read_run(path: &Path) -> Option<(Vec<f64>, Vec<f64>)> {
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

/// Mean, standard error and autocorrelation time of pooled block series.
fn summary(series: &[Vec<f64>]) -> (f64, f64, f64) {
    let all: Vec<f64> = series.iter().flatten().copied().collect();
    let m = mean(&all);
    let variance = all.iter().map(|v| (v - m) * (v - m)).sum::<f64>() / (all.len() as f64 - 1.0);
    let tau = series.iter().map(|s| tau_int(s, 6.0)).fold(0.5, f64::max);
    (m, (variance / all.len() as f64 * (2.0 * tau).max(1.0)).sqrt(), tau)
}

/// Unnormalized weight of one unit of flux along one axis, relative to the sector without flux:
/// one state of energy E with E t = u (`momenta` false), or the states of all transverse momenta
/// (pi m / t, m in Z^2) with the relativistic dispersion (`momenta` true). u = 2 x^2 - pi/6.
fn flux_weight(x: f64, momenta: bool) -> f64 {
    let u = 2.0 * x * x - std::f64::consts::PI / 6.0;
    if !momenta {
        return (-u).exp();
    }
    let mut total = 0.0;
    for a in -40i32..=40 {
        for b in -40i32..=40 {
            total += (-(u * u + std::f64::consts::PI.powi(2) * (a * a + b * b) as f64).sqrt()).exp();
        }
    }
    total
}

/// Added after the first reading; not part of the registered design. The weight of the sectors that
/// are odd under the center flip of one axis, in the crossed channel: the twisted axis (length 2n) is
/// taken as time, and the lightest odd states are a string wound once around the short direction
/// (length n) with the Nambu-Goto ground energy E, n E = x^2 sqrt(1 - 2 pi / (3 x^2)), at the
/// transverse momenta 2 pi m / (2n), m in Z^2. Returns sum_m exp(-sqrt(v^2 + 4 pi^2 |m|^2)) with
/// v = 2 n E, or None below the Hagedorn size x^2 = 2 pi / 3. Windings of the world sheet around the
/// transverse directions (diagonal flux in the other channel) are included by the discrete momenta.
fn dual_weight(x: f64) -> Option<f64> {
    let pi = std::f64::consts::PI;
    let inside = 1.0 - 2.0 * pi / (3.0 * x * x);
    if inside <= 0.0 {
        return None;
    }
    let v = 2.0 * x * x * inside.sqrt();
    let mut total = 0.0;
    for a in -40i32..=40 {
        for b in -40i32..=40 {
            total += (-(v * v + 4.0 * pi * pi * (a * a + b * b) as f64).sqrt()).exp();
        }
    }
    Some(total)
}

/// `expected` is the registered number of complete runs per node. A label that has another number at
/// some node is printed with a warning and returns no ratio, so that it cannot enter a combined bound.
fn report_label(folder: &Path, label: &str, beta: f64, size: Option<f64>, axes_count: usize, expected: usize) -> Option<f64> {
    let rule = gauss_legendre(NODES);
    let mut rows = Vec::new();
    for node in 0..NODES {
        let runs: Vec<(Vec<f64>, Vec<f64>)> = (0..64).filter_map(|r| read_run(&folder.join(format!("{label}-k{node}-r{r}.tsv")))).collect();
        if runs.is_empty() {
            if node > 0 || (0..NODES).any(|k| (0..64).any(|r| folder.join(format!("{label}-k{k}-r{r}.tsv")).exists())) {
                println!("{label}: node {node} has no complete run; no result");
            }
            return None;
        }
        let plain: Vec<Vec<f64>> = runs.iter().map(|r| r.0.clone()).collect();
        let integrated: Vec<Vec<f64>> = runs.iter().map(|r| r.1.clone()).collect();
        rows.push((runs.len(), plain.iter().map(Vec::len).sum::<usize>(), summary(&plain), summary(&integrated)));
    }
    println!("\n{label}: beta={beta:.4} nodes={NODES}");
    let fewest = rows.iter().map(|row| row.0).min().unwrap();
    let most = rows.iter().map(|row| row.0).max().unwrap();
    let complete = fewest == expected && most == expected;
    if !complete {
        println!("  PARTIAL, NOT A REGISTERED READING: the nodes have between {fewest} and {most} complete runs; {expected} are registered");
    }
    println!("   k        z        w  runs blocks        plain        se   tau   integrated        se   tau");
    for (node, (runs, blocks, p, i)) in rows.iter().enumerate() {
        println!(
            "  {node:>2} {:+.5} {:.5} {runs:>5} {blocks:>6} {:+12.6} {:9.6} {:5.2} {:+12.6} {:9.6} {:5.2}",
            rule[node].0, rule[node].1, p.0, p.1, p.2, i.0, i.1, i.2
        );
    }
    println!("  even part (X at z plus X at -z), integrated estimator:");
    for node in NODES / 2..NODES {
        let (a, b) = (&rows[node].3, &rows[NODES - 1 - node].3);
        println!("     z={:.5}: {:+.6} +- {:.6}", rule[node].0, a.0 + b.0, (a.1 * a.1 + b.1 * b.1).sqrt());
    }
    let mut result = None;
    for (name, pick) in [("plain", 0usize), ("integrated", 1)] {
        let value = |row: &(usize, usize, (f64, f64, f64), (f64, f64, f64))| if pick == 0 { row.2 } else { row.3 };
        let integral: f64 = rows.iter().zip(&rule).map(|(row, node)| node.1 * value(row).0).sum();
        let error: f64 = rows.iter().zip(&rule).map(|(row, node)| (node.1 * value(row).1).powi(2)).sum::<f64>().sqrt();
        let (log_r, log_error) = (-beta * integral, beta * error);
        let r = log_r.exp();
        println!("  {name:>10}: log r = {log_r:+.5} +- {log_error:.5}   r = {r:.5}   1 - r = {:+.5} +- {:.5}", 1.0 - r, r * log_error);
        if pick == 1 {
            result = Some(r);
        }
    }
    if let Some(x) = size {
        let line: Vec<String> = [false, true]
            .iter()
            .map(|&momenta| {
                let q = flux_weight(x, momenta);
                let single = (1.0 - q) / (1.0 + q);
                format!("{} 1 - r = {:.5}", if momenta { "all transverse momenta" } else { "one state" }, 1.0 - single.powi(axes_count as i32))
            })
            .collect();
        println!("  models at x={x:.2} (independent axes): {}", line.join("; "));
        if axes_count == 1 {
            match dual_weight(x) {
                Some(q) => println!("  not registered, crossed channel (string of length n, Nambu-Goto ground energy): 1 - r = {:.5}", 2.0 * q / (1.0 + q)),
                None => println!("  not registered, crossed channel: x is below the Hagedorn size sqrt(2 pi / 3) = 1.447"),
            }
        }
    }
    if complete { result } else { None }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    match args.get(1).map(String::as_str) {
        Some("nodes") => {
            println!("node\tz\tweight");
            for (k, (z, w)) in gauss_legendre(NODES).iter().enumerate() {
                println!("{k}\t{z:+.12}\t{w:.12}");
            }
        }
        Some("jobs") if args.len() == 6 => {
            let rule = gauss_legendre(NODES);
            let (first, replicas): (usize, usize) = (args[4].parse().unwrap(), args[5].parse().unwrap());
            for name in args[2].split(',') {
                let index = CELLS.iter().position(|c| c.0 == name).expect("unknown cell");
                let (_, n, beta, _) = CELLS[index];
                for replica in first..first + replicas {
                    for (node, (z, _)) in rule.iter().enumerate() {
                        println!("{name}-a{} {n} {beta:.4} {} {node} {z:+.12} {} {replica}", args[3], args[3], seed(index, &args[3], node, replica));
                    }
                }
            }
        }
        Some("report") if args.len() == 3 => {
            let folder = Path::new(&args[2]);
            let threshold = 1.0 - (2.0 * (-1.0f64 / 45.0).exp() - 1.0).sqrt();
            println!("necessary for a short-side cost of at most 1/45: (1 + r^2)/2 >= exp(-1/45) for every twist, that is 1 - r <= {threshold:.5};");
            println!("with the three ratios r1, r2, r3 of one, two and three twisted planes: (1 + 3 r1^2 + 3 r2^2 + r3^2)/8 >= exp(-1/45) = {:.5}", (-1.0f64 / 45.0).exp());
            for (name, _, beta, x) in CELLS {
                let ratios: Vec<Option<f64>> = AXES.iter().map(|axes| report_label(folder, &format!("{name}-a{axes}"), beta, Some(x), axes.len(), if name == "F6" { 8 } else { 2 })).collect();
                if let [Some(r1), Some(r2), Some(r3)] = ratios[..] {
                    let sum = (1.0 + 3.0 * r1 * r1 + 3.0 * r2 * r2 + r3 * r3) / 8.0;
                    println!("{name}: sum of squared sector weights = {sum:.5}; lower bound for the cost = {:.5}; w_0 = {:.5}", -sum.ln(), (1.0 + 3.0 * r1 + 3.0 * r2 + r3) / 8.0);
                } else if let Some(r1) = ratios[0] {
                    println!("{name}: one ratio only: lower bound for the cost = {:.5}", -((1.0 + r1 * r1) / 2.0).ln());
                }
            }
        }
        Some("report") if args.len() == 7 => {
            let axes_count = args[3].rsplit("-a").next().map(str::len).unwrap_or(1);
            report_label(Path::new(&args[2]), &args[3], args[4].parse().unwrap(), args[5].parse().ok(), axes_count, args[6].parse().unwrap());
        }
        Some("scalar") if args.len() == 3 => {
            // Model of the addendum: the winding line of the short direction as a free real scalar field of
            // mass M on the three-torus of side 2n, antiperiodic along the twisted axes. With v = 2 n M =
            // 2 x^2 sqrt(1 - 2 pi / (3 x^2)) and A(l) = (1 + v l) exp(-v l) / (2 pi l^3),
            //     -log r_k = sum over w in Z^3 with k.w odd of A(|w|).
            let x: f64 = args[2].parse().unwrap();
            let pi = std::f64::consts::PI;
            let inside = 1.0 - 2.0 * pi / (3.0 * x * x);
            if inside <= 0.0 {
                println!("x={x}: below the Hagedorn size sqrt(2 pi / 3) = 1.447; no value");
                return;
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
            println!("x={x} v={v:.5}");
            for (planes, sum) in sums.iter().enumerate() {
                println!("  {} twisted plane(s): -log r = {sum:.5}   r = {:.5}   1 - r = {:.5}", planes + 1, (-sum).exp(), 1.0 - (-sum).exp());
            }
            let (r1, r2, r3) = ((-sums[0]).exp(), (-sums[1]).exp(), (-sums[2]).exp());
            let weights = (1.0 + 3.0 * r1 * r1 + 3.0 * r2 * r2 + r3 * r3) / 8.0;
            println!("  sum of squared sector weights = {weights:.5}; lower bound for the cost = {:.5}", -weights.ln());
        }
        _ => {
            eprintln!("usage: twist_reduce nodes | jobs <cells> <axes> <first replica> <replicas> | report <folder> [<label> <beta> <size> <runs per node>] | scalar <size>");
            std::process::exit(2);
        }
    }
}
