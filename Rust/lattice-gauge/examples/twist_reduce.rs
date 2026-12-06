//! Design table and reduction for the center-twist ratios of the short Wilson box (YM-N09).
//!
//! Usage: twist_reduce nodes
//!        twist_reduce jobs <cells, e.g. B4,C4> <axes, e.g. 0> <first replica> <replicas>
//!        twist_reduce report <folder> [<label> <beta> <size> <runs per node>]
//!        twist_reduce inner-nodes | inner-jobs <first replica> <replicas> | inner <folder> <runs per node> [<F6 folder>]
//!
//! The `inner` forms belong to YM-N09c (nine signed nodes on the inner interval of F6; see
//! `report_inner`). They leave the output of `nodes`, `jobs` and `report` unchanged.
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

/// YM-N09c, an exploratory cell registered on December 6, 2026: the inner interval [-a, a] of F6,
/// a = the innermost positive node of the 12-point rule (written with 12 decimals, as in the F6 job
/// lines), sampled at nine signed nodes -a, -3/32, -2/32, -1/32, 0, 1/32, 2/32, 3/32, a.
const INNER_LABEL: &str = "F6in-a0";
const INNER_CELL: usize = 6;

fn inner_nodes() -> Vec<f64> {
    let a: f64 = format!("{:.12}", gauss_legendre(NODES)[NODES / 2].0).parse().unwrap();
    let h = 1.0 / 32.0;
    vec![-a, -3.0 * h, -2.0 * h, -h, 0.0, h, 2.0 * h, 3.0 * h, a]
}

/// Composite trapezoid weights t on [-a, a] over the nine nodes (a node shared by two intervals is
/// counted once, with the sum of its two half-widths), and the contrast weights d = t - a at the two
/// end nodes and d = t elsewhere. D = sum_j d_j <X>_{z_j} is the trapezoid integral of <X> over
/// [-a, a] minus 2a times the mean of the two end values; sum_j d_j = 0.
fn inner_weights(z: &[f64]) -> (Vec<f64>, Vec<f64>) {
    let m = z.len();
    let mut t = vec![0.0; m];
    for j in 0..m - 1 {
        let h = z[j + 1] - z[j];
        t[j] += h / 2.0;
        t[j + 1] += h / 2.0;
    }
    let a = z[m - 1];
    let mut d = t.clone();
    d[0] -= a;
    d[m - 1] -= a;
    (t, d)
}

/// Seeds of YM-N09c: disjoint from every seed of YM-N09, which lie in [140 000 000, 150 000 000), and
/// from the seeds 156 010 000 + 100 node (replica 0) that the pre-registration smoke test used.
fn inner_seed(node: usize, replica: usize) -> u64 {
    156_020_000 + 100 * node as u64 + replica as u64
}

/// Reading of YM-N09c (`expected` complete runs per node are registered); optional F6 folder for the
/// comparison of the end nodes with the F6 nodes at the same z.
fn report_inner(folder: &Path, expected: usize, f6: Option<&Path>) {
    let beta = CELLS[INNER_CELL].2;
    let z = inner_nodes();
    let (t, d) = inner_weights(&z);
    let mut rows = Vec::new();
    for node in 0..z.len() {
        let runs: Vec<(usize, (Vec<f64>, Vec<f64>))> =
            (0..64).filter_map(|r| read_run(&folder.join(format!("{INNER_LABEL}-k{node}-r{r}.tsv"))).map(|run| (r, run))).collect();
        if runs.is_empty() {
            println!("{INNER_LABEL}: node {node} has no complete run; no result");
            return;
        }
        rows.push(runs);
    }
    println!("{INNER_LABEL}: beta={beta:.4}, nine nodes on [-a, a], a = {:.12}", z[z.len() - 1]);
    let fewest = rows.iter().map(Vec::len).min().unwrap();
    let most = rows.iter().map(Vec::len).max().unwrap();
    if fewest != expected || most != expected {
        println!("  PARTIAL, DESCRIPTIVE ONLY: the nodes have between {fewest} and {most} complete runs; {expected} are registered");
    }
    println!("   j        z    trapezoid     contrast  runs blocks        plain        se   tau   integrated        se   tau");
    let mut stats = Vec::new();
    for (j, runs) in rows.iter().enumerate() {
        let plain: Vec<Vec<f64>> = runs.iter().map(|r| r.1 .0.clone()).collect();
        let integrated: Vec<Vec<f64>> = runs.iter().map(|r| r.1 .1.clone()).collect();
        let (p, i) = (summary(&plain), summary(&integrated));
        println!(
            "  {j:>2} {:+.5} {:.10} {:+.10} {:>5} {:>6} {:+12.6} {:9.6} {:5.2} {:+12.6} {:9.6} {:5.2}",
            z[j], t[j], d[j], runs.len(), plain.iter().map(Vec::len).sum::<usize>(), p.0, p.1, p.2, i.0, i.1, i.2
        );
        stats.push((p, i));
    }
    let mid = z.len() / 2;
    println!("  even part g(z) = X(z) + X(-z), integrated estimator (g(0) = 2 X(0)):");
    for j in mid..z.len() {
        let (a, b) = (stats[j].1, stats[z.len() - 1 - j].1);
        let (g, e) = if j == mid { (2.0 * a.0, 2.0 * a.1) } else { (a.0 + b.0, (a.1 * a.1 + b.1 * b.1).sqrt()) };
        println!("     z={:.5}: {g:+.6} +- {e:.6}", z[j]);
    }
    for (name, pick) in [("plain", 0usize), ("integrated", 1)] {
        let value = |s: &((f64, f64, f64), (f64, f64, f64))| if pick == 0 { s.0 } else { s.1 };
        let total: f64 = stats.iter().zip(&t).map(|(s, w)| w * value(s).0).sum();
        let ends = z[z.len() - 1] * (value(&stats[0]).0 + value(&stats[z.len() - 1]).0);
        let contrast: f64 = stats.iter().zip(&d).map(|(s, w)| w * value(s).0).sum();
        let error: f64 = stats.iter().zip(&d).map(|(s, w)| (w * value(s).1).powi(2)).sum::<f64>().sqrt();
        println!(
            "  {name:>10}: inner trapezoid integral T = {total:+.6}; end-pair constant C = {ends:+.6}; D = T - C = {contrast:+.6} +- {error:.6} (blocked); -beta D = {:+.6} +- {:.6}",
            -beta * contrast,
            beta * error
        );
    }
    // Replica-based error: D from the runs of one replica index at every node; replicas independent.
    let replicas: Vec<usize> = rows[0].iter().map(|r| r.0).filter(|r| rows.iter().all(|runs| runs.iter().any(|x| x.0 == *r))).collect();
    let per_replica: Vec<f64> = replicas
        .iter()
        .map(|r| {
            rows.iter().zip(&d).map(|(runs, w)| w * mean(&runs.iter().find(|x| x.0 == *r).unwrap().1 .1)).sum::<f64>()
        })
        .collect();
    if per_replica.len() >= 2 {
        let m = mean(&per_replica);
        let sd = (per_replica.iter().map(|v| (v - m) * (v - m)).sum::<f64>() / (per_replica.len() as f64 - 1.0)).sqrt();
        let list: Vec<String> = replicas.iter().zip(&per_replica).map(|(r, v)| format!("r{r} {v:+.6}")).collect();
        println!("  integrated, replica-based: {}; mean {m:+.6} +- {:.6} ({} replicas, {} degrees of freedom)", list.join(", "), sd / (per_replica.len() as f64).sqrt(), per_replica.len(), per_replica.len() - 1);
    }
    if let Some(f6) = f6 {
        println!("  end nodes against F6 at the same z (integrated estimator; F6 nodes 5 and 6, all complete runs):");
        let mut f6_values = Vec::new();
        for (j, k) in [(0usize, NODES / 2 - 1), (z.len() - 1, NODES / 2)] {
            let runs: Vec<Vec<f64>> = (0..64).filter_map(|r| read_run(&f6.join(format!("F6-a0-k{k}-r{r}.tsv")))).map(|run| run.1).collect();
            let old = summary(&runs);
            let new = stats[j].1;
            println!(
                "     z={:+.5}: new {:+.6} +- {:.6}; F6 ({} runs) {:+.6} +- {:.6}; difference {:+.6} +- {:.6}",
                z[j], new.0, new.1, runs.len(), old.0, old.1, new.0 - old.0, (new.1 * new.1 + old.1 * old.1).sqrt()
            );
            f6_values.push(old);
        }
        let (n0, n1) = (stats[0].1, stats[z.len() - 1].1);
        let (o0, o1) = (f6_values[0], f6_values[1]);
        println!(
            "     even part g(a): new {:+.6} +- {:.6}; F6 {:+.6} +- {:.6}",
            n0.0 + n1.0,
            (n0.1 * n0.1 + n1.1 * n1.1).sqrt(),
            o0.0 + o1.0,
            (o0.1 * o0.1 + o1.1 * o1.1).sqrt()
        );
    }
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
        Some("inner-nodes") => {
            let z = inner_nodes();
            let (t, d) = inner_weights(&z);
            println!("node\tz\ttrapezoid\tcontrast");
            for j in 0..z.len() {
                println!("{j}\t{:+.12}\t{:.12}\t{:+.12}", z[j], t[j], d[j]);
            }
            println!("sum\t\t{:.12}\t{:+.12}", t.iter().sum::<f64>(), d.iter().sum::<f64>());
        }
        Some("inner-jobs") if args.len() == 4 => {
            let (first, replicas): (usize, usize) = (args[2].parse().unwrap(), args[3].parse().unwrap());
            let (_, n, beta, _) = CELLS[INNER_CELL];
            for replica in first..first + replicas {
                for (node, z) in inner_nodes().iter().enumerate() {
                    println!("{INNER_LABEL} {n} {beta:.4} 0 {node} {z:+.12} {} {replica}", inner_seed(node, replica));
                }
            }
        }
        Some("inner") if args.len() == 4 || args.len() == 5 => {
            report_inner(Path::new(&args[2]), args[3].parse().unwrap(), args.get(4).map(Path::new));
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
            eprintln!("usage: twist_reduce nodes | jobs <cells> <axes> <first replica> <replicas> | report <folder> [<label> <beta> <size> <runs per node>] | scalar <size> | inner-nodes | inner-jobs <first replica> <replicas> | inner <folder> <runs per node> [<F6 folder>]");
            std::process::exit(2);
        }
    }
}
