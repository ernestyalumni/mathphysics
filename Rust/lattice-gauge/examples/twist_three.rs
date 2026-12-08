//! Three center-twist ratios on one box beyond the model threshold (YM-N13).
//!
//! Usage: twist_three nodes
//!        twist_three jobs <axes: 0 | 01 | 012> <first replica> <replicas>
//!        twist_three report <folder>
//!
//! Cell H6: lattice 12^3 x 6, SU(2) Wilson action at beta = 2.2841, physical size x = 2.30 by the scale
//! table used since YM-N06. For one, two and three twisted planes (axes `0`, `01`, `012`; labels
//! `H6-a<axes>`) the ratio r = Z(twisted)/Z(untwisted) is obtained from
//! log r = -beta int_{-1}^{1} <X>_z dz with the runs of `twist_node`, as in YM-N09.
//!
//! Quadrature. Unlike YM-N09 (12-point Gauss-Legendre on [-1, 1]) the integral over z is taken with a
//! composite rule: Gauss-Legendre with six nodes on each of [0, 1/4] and [1/4, 1], mirrored to
//! negative z; 24 nodes in all. The rule is symmetric, so the odd part of <X>_z cancels exactly. Half of
//! the nodes lie in |z| < 1/4, where the even part of <X>_z has its structure on the boxes measured
//! so far; the innermost node is at |z| = 0.0084.
//!
//! `nodes` prints the rule. `jobs` prints one line per run: label, n, beta, axes, node index, z, seed,
//! replica. `report` reads `<folder>/H6-a<axes>-k<node>-r<replica>.tsv` and prints, for each label and
//! both estimators of `twist_node`, the node means with standard errors, log r, r and 1 - r; then the
//! registered decisions. A label whose nodes do not all have the registered number of complete runs
//! is printed as partial and enters no decision.
//!
//! Standard errors are those of YM-N09 (`lattice_gauge::twist::summary`): blocks of all replicas of
//! a node pooled; the error of log r is the weighted quadrature sum over the independent nodes.
use lattice_gauge::twist::{composite_half_rule, read_run, scalar_model, summary, symmetric_rule};
use std::path::Path;

const CELL: &str = "H6";
const N: usize = 6;
const BETA: f64 = 2.2841;
const SIZE: f64 = 2.30;
const AXES: [&str; 3] = ["0", "01", "012"];
/// Registered number of complete runs per node and label.
const EXPECTED: usize = 4;
/// Normal quantile of the registered decision rule.
const QUANTILE: f64 = 1.96;

fn rule() -> Vec<(f64, f64)> {
    symmetric_rule(&composite_half_rule(&[0.0, 0.25, 1.0], 6))
}

/// Seeds of YM-N13: the rule of YM-N09 continued to an eleventh cell (index 10). They lie in
/// [150 010 000, 150 032 400), which no earlier study of the program has used.
fn seed(axes: &str, node: usize, replica: usize) -> u64 {
    150_000_000 + 10_000 * axes.len() as u64 + 100 * node as u64 + replica as u64
}

type Stat = (f64, f64, f64);

struct Label {
    complete: bool,
    /// log r and its standard error, plain and integrated estimator.
    log_r: [(f64, f64); 2],
}

/// log r and its error from per-node (mean, error) pairs.
fn integrate(rule: &[(f64, f64)], nodes: &[(f64, f64)]) -> (f64, f64) {
    let integral: f64 = rule.iter().zip(nodes).map(|(r, v)| r.1 * v.0).sum();
    let error: f64 = rule.iter().zip(nodes).map(|(r, v)| (r.1 * v.1).powi(2)).sum::<f64>().sqrt();
    (-BETA * integral, BETA * error)
}

fn report_label(folder: &Path, axes: &str) -> Option<Label> {
    let label = format!("{CELL}-a{axes}");
    let rule = rule();
    let mut runs_at: Vec<Vec<(usize, (Vec<f64>, Vec<f64>))>> = Vec::new();
    for node in 0..rule.len() {
        let runs: Vec<(usize, (Vec<f64>, Vec<f64>))> =
            (0..64).filter_map(|r| read_run(&folder.join(format!("{label}-k{node}-r{r}.tsv"))).map(|run| (r, run))).collect();
        runs_at.push(runs);
    }
    if runs_at.iter().all(Vec::is_empty) {
        return None;
    }
    println!("\n{label}: beta={BETA:.4} nodes={}", rule.len());
    if let Some(node) = runs_at.iter().position(Vec::is_empty) {
        println!("  node {node} has no complete run; no result");
        return Some(Label { complete: false, log_r: [(f64::NAN, f64::NAN); 2] });
    }
    let fewest = runs_at.iter().map(Vec::len).min().unwrap();
    let most = runs_at.iter().map(Vec::len).max().unwrap();
    let complete = fewest == EXPECTED && most == EXPECTED;
    if !complete {
        println!("  PARTIAL, NOT A REGISTERED READING: the nodes have between {fewest} and {most} complete runs; {EXPECTED} are registered");
    }
    // Per-node statistics of a selection of runs and blocks: `keep` chooses replicas, `half` the first
    // (Some(false)) or second (Some(true)) half of every run, or all blocks (None).
    let stats = |pick: usize, keep: &dyn Fn(usize) -> bool, half: Option<bool>| -> Option<Vec<Stat>> {
        runs_at
            .iter()
            .map(|runs| {
                let series: Vec<Vec<f64>> = runs
                    .iter()
                    .filter(|r| keep(r.0))
                    .map(|r| {
                        let s = if pick == 0 { &r.1 .0 } else { &r.1 .1 };
                        let m = s.len() / 2;
                        match half {
                            None => s.clone(),
                            Some(false) => s[..m].to_vec(),
                            Some(true) => s[m..].to_vec(),
                        }
                    })
                    .collect();
                if series.is_empty() { None } else { Some(summary(&series)) }
            })
            .collect()
    };
    let all = |_: usize| true;
    let plain = stats(0, &all, None).unwrap();
    let integrated = stats(1, &all, None).unwrap();
    println!("   k        z        w  runs blocks        plain        se   tau   integrated        se   tau");
    for node in 0..rule.len() {
        let blocks: usize = runs_at[node].iter().map(|r| r.1 .0.len()).sum();
        let (p, i) = (plain[node], integrated[node]);
        println!(
            "  {node:>2} {:+.5} {:.5} {:>5} {blocks:>6} {:+12.6} {:9.6} {:5.2} {:+12.6} {:9.6} {:5.2}",
            rule[node].0, rule[node].1, runs_at[node].len(), p.0, p.1, p.2, i.0, i.1, i.2
        );
    }
    println!("  even part (X at z plus X at -z), integrated estimator:");
    for node in rule.len() / 2..rule.len() {
        let (a, b) = (integrated[node], integrated[rule.len() - 1 - node]);
        println!("     z={:.5}: {:+.6} +- {:.6}", rule[node].0, a.0 + b.0, (a.1 * a.1 + b.1 * b.1).sqrt());
    }
    let pairs = |s: &[Stat]| -> Vec<(f64, f64)> { s.iter().map(|v| (v.0, v.1)).collect() };
    let mut log_r = [(0.0, 0.0); 2];
    for (pick, (name, s)) in [("plain", &plain), ("integrated", &integrated)].into_iter().enumerate() {
        let (l, e) = integrate(&rule, &pairs(s));
        let r = l.exp();
        println!("  {name:>10}: log r = {l:+.5} +- {e:.5}   r = {r:.5}   1 - r = {:+.5} +- {:.5}", 1.0 - r, r * e);
        log_r[pick] = (l, e);
    }
    // Diagnostics, not registered readings.
    let difference = |name: &str, a: Option<Vec<Stat>>, b: Option<Vec<Stat>>| {
        if let (Some(a), Some(b)) = (a, b) {
            let ((la, ea), (lb, eb)) = (integrate(&rule, &pairs(&a)), integrate(&rule, &pairs(&b)));
            let combined = (ea * ea + eb * eb).sqrt();
            println!("  diagnostic, {name}: log r = {la:+.5} +- {ea:.5} against {lb:+.5} +- {eb:.5}; difference {:+.2} combined errors", (la - lb) / combined);
        }
    };
    difference("hot against cold starts (even against odd replicas)", stats(1, &|r| r % 2 == 0, None), stats(1, &|r| r % 2 == 1, None));
    difference("replicas 0-1 against 2-3 (the two machines)", stats(1, &|r| r < 2, None), stats(1, &|r| r >= 2, None));
    difference("first against second half of every run", stats(1, &all, Some(false)), stats(1, &all, Some(true)));
    Some(Label { complete, log_r })
}

fn decide(low: f64, high: f64, threshold: f64, small_is_good: bool) -> &'static str {
    let (satisfied, violated) = if small_is_good { (high <= threshold, low > threshold) } else { (low >= threshold, high < threshold) };
    if satisfied { "SATISFIES" } else if violated { "VIOLATES" } else { "UNDECIDED" }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    match args.get(1).map(String::as_str) {
        Some("nodes") => {
            println!("node\tz\tweight");
            for (k, (z, w)) in rule().iter().enumerate() {
                println!("{k}\t{z:+.12}\t{w:.12}");
            }
        }
        Some("jobs") if args.len() == 5 && AXES.contains(&args[2].as_str()) => {
            let (first, replicas): (usize, usize) = (args[3].parse().unwrap(), args[4].parse().unwrap());
            for replica in first..first + replicas {
                for (node, (z, _)) in rule().iter().enumerate() {
                    println!("{CELL}-a{} {N} {BETA:.4} {} {node} {z:+.12} {} {replica}", args[2], args[2], seed(&args[2], node, replica));
                }
            }
        }
        Some("report") if args.len() == 3 => {
            let folder = Path::new(&args[2]);
            let cost = (-1.0f64 / 45.0).exp();
            let one = 1.0 - (2.0 * cost - 1.0).sqrt();
            println!("YM-N13, cell {CELL}: lattice {}^3 x {N}, beta = {BETA:.4}, x = {SIZE:.2}; composite rule of 24 nodes; {EXPECTED} runs per node registered", 2 * N);
            println!("necessary for a short-side cost of at most 1/45: 1 - r <= {one:.5} for every twist, and (1 + 3 r1^2 + 3 r2^2 + r3^2)/8 >= exp(-1/45) = {cost:.5}");
            let labels: Vec<Option<Label>> = AXES.iter().map(|axes| report_label(folder, axes)).collect();
            println!("\nregistered decisions (primary estimator: integrated; interval of {QUANTILE} standard errors)");
            let mut ratios = Vec::new();
            for (axes, label) in AXES.iter().zip(&labels) {
                match label {
                    Some(l) if l.complete => {
                        let (log_r, e) = l.log_r[1];
                        let r = log_r.exp();
                        let (low, high) = (1.0 - r - QUANTILE * r * e, 1.0 - r + QUANTILE * r * e);
                        println!("  {CELL}-a{axes}: 1 - r = {:+.5} +- {:.5}; interval [{low:+.5}, {high:+.5}]; one-ratio condition {}", 1.0 - r, r * e, decide(low, high, one, true));
                        ratios.push(Some((r, e)));
                    }
                    Some(_) => {
                        println!("  {CELL}-a{axes}: partial; no decision");
                        ratios.push(None);
                    }
                    None => {
                        println!("  {CELL}-a{axes}: no run found");
                        ratios.push(None);
                    }
                }
            }
            if let [Some((r1, e1)), Some((r2, e2)), Some((r3, e3))] = ratios[..] {
                let u = (1.0 + 3.0 * r1 * r1 + 3.0 * r2 * r2 + r3 * r3) / 8.0;
                let error = ((6.0 * r1 * r1 * e1).powi(2) + (6.0 * r2 * r2 * e2).powi(2) + (2.0 * r3 * r3 * e3).powi(2)).sqrt() / 8.0;
                let (low, high) = (u - QUANTILE * error, u + QUANTILE * error);
                println!("  three ratios: U = sum of squared sector weights = {u:.5} +- {error:.5}; interval [{low:.5}, {high:.5}]; three-ratio condition {}", decide(low, high, cost, false));
                println!("  estimated lower bound for the cost from the flux sectors: -log U = {:+.5} +- {:.5} (1/45 = {:.5}); w_0 = {:.5}", -u.ln(), error / u, 1.0 / 45.0, (1.0 + 3.0 * r1 + 3.0 * r2 + r3) / 8.0);
            } else {
                println!("  three ratios: not all three labels are complete; no decision");
            }
            if let Some((_, sums)) = scalar_model(SIZE) {
                let r: Vec<f64> = sums.iter().map(|s| (-s).exp()).collect();
                let u = (1.0 + 3.0 * r[0] * r[0] + 3.0 * r[1] * r[1] + r[2] * r[2]) / 8.0;
                println!("\nscalar model of YM-N09 at x = {SIZE:.2} (registered for comparison): 1 - r = {:.5}, {:.5}, {:.5}; U = {u:.5}", 1.0 - r[0], 1.0 - r[1], 1.0 - r[2]);
            }
        }
        _ => {
            eprintln!("usage: twist_three nodes | jobs <axes: 0 | 01 | 012> <first replica> <replicas> | report <folder>");
            std::process::exit(2);
        }
    }
}
