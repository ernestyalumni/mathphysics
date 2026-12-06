//! f6_audit: an independent reduction and audit of the cell F6 of YM-N09 (task YM-N09r).
//!
//! Written from the definitions of ledger/evidence/YM-N09/design.md and from the file format of
//! `twist_node` (a header line, a column line, one row per block of updates holding the block means
//! of the plain and of the link-integrated estimator of X, and a completion line). Standard library
//! only; it does not use the crate lattice-gauge.
//!
//!   rustc --edition 2021 -O -o f6_audit f6_audit.rs
//!   f6_audit <jobs file> <run folder> [<jobs file> <run folder> ...]
//!
//! Each jobs file lists the runs expected in the folder that follows it, one run per line:
//!   burn meas label n beta axes node z seed replica
//! The folder index (0, 1, ...) is called the machine below.
//!
//! Quantity: log r = -beta int_{-1}^{1} <X>_z dz with the Gauss-Legendre rule of 12 points. The nodes
//! are computed here by bracketing and bisection of the Legendre polynomial and checked against the
//! moments of the rule, the z of every job line and the z of every file header.
//!
//! Error methods for the mean of one node (all blocks of all runs of the node pooled):
//!   naive       standard deviation of the blocks over the square root of their number;
//!   registered  the same, times sqrt(2 tau) if tau > 1/2, tau the largest integrated
//!               autocorrelation time of the block series of the runs (window: stop at the first
//!               lag t with t >= 6 tau), as stated in the design;
//!   binned(b)   the same as naive, for the means of bins of b consecutive blocks within each run;
//!   replica     standard deviation of the run means over the square root of the number of runs
//!               (between-run error, 7 degrees of freedom for 8 runs; equal to binned(run length)).
//! The error of log r is beta times the quadrature sum of weight times node error.

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::Path;

const NODES: usize = 12;

// ---------------------------------------------------------------------------------------------
// Gauss-Legendre rule by bisection.

/// (P_n(x), P_{n-1}(x)) by the three-term recurrence.
fn legendre(n: usize, x: f64) -> (f64, f64) {
    let (mut previous, mut current) = (1.0, x);
    for k in 2..=n {
        let next = ((2 * k - 1) as f64 * x * current - (k - 1) as f64 * previous) / k as f64;
        previous = current;
        current = next;
    }
    (current, previous)
}

fn gauss_legendre_by_bisection(n: usize) -> Vec<(f64, f64)> {
    let grid = 200_000;
    let mut roots = Vec::new();
    let mut a = -1.0f64;
    let mut fa = legendre(n, a).0;
    for i in 1..=grid {
        let b = -1.0 + 2.0 * i as f64 / grid as f64;
        let fb = legendre(n, b).0;
        if fa == 0.0 {
            roots.push(a);
        } else if fa * fb < 0.0 {
            let (mut lo, mut hi, mut flo) = (a, b, fa);
            for _ in 0..200 {
                let mid = 0.5 * (lo + hi);
                if mid <= lo || mid >= hi {
                    break;
                }
                let fm = legendre(n, mid).0;
                if fm == 0.0 {
                    lo = mid;
                    hi = mid;
                    break;
                }
                if flo * fm < 0.0 {
                    hi = mid;
                } else {
                    lo = mid;
                    flo = fm;
                }
            }
            roots.push(0.5 * (lo + hi));
        }
        a = b;
        fa = fb;
    }
    assert_eq!(roots.len(), n, "bisection found {} roots", roots.len());
    roots
        .into_iter()
        .map(|x| {
            let (pn, pn1) = legendre(n, x);
            let derivative = n as f64 * (x * pn - pn1) / (x * x - 1.0);
            (x, 2.0 / ((1.0 - x * x) * derivative * derivative))
        })
        .collect()
}

// ---------------------------------------------------------------------------------------------
// Input.

struct Job {
    burn: u64,
    meas: u64,
    label: String,
    n: u64,
    beta: String,
    axes: String,
    node: usize,
    z: String,
    seed: u64,
    replica: usize,
}

struct Run {
    machine: usize,
    node: usize,
    replica: usize,
    z: f64,
    plain: Vec<f64>,
    integrated: Vec<f64>,
    seconds: f64,
    plaquette: f64,
    fingerprint: u64,
}

fn read_jobs(path: &str) -> Vec<Job> {
    let text = fs::read_to_string(path).unwrap_or_else(|e| panic!("{path}: {e}"));
    text.lines()
        .filter(|l| !l.trim().is_empty())
        .map(|line| {
            let f: Vec<&str> = line.split_whitespace().collect();
            assert_eq!(f.len(), 10, "job line with {} fields: {line}", f.len());
            Job {
                burn: f[0].parse().unwrap(),
                meas: f[1].parse().unwrap(),
                label: f[2].to_string(),
                n: f[3].parse().unwrap(),
                beta: f[4].to_string(),
                axes: f[5].to_string(),
                node: f[6].parse().unwrap(),
                z: f[7].to_string(),
                seed: f[8].parse().unwrap(),
                replica: f[9].parse().unwrap(),
            }
        })
        .collect()
}

/// FNV-1a hash of the data rows, to detect duplicated runs.
fn fnv1a(bytes: &[u8], mut hash: u64) -> u64 {
    for &b in bytes {
        hash ^= b as u64;
        hash = hash.wrapping_mul(0x100000001b3);
    }
    hash
}

/// Reads one run file and checks it against its job line. Returns the run or a list of problems.
fn read_run(folder: &str, machine: usize, job: &Job, rule: &[(f64, f64)]) -> Result<Run, Vec<String>> {
    let name = format!("{}-k{}-r{}.tsv", job.label, job.node, job.replica);
    let path = Path::new(folder).join(&name);
    let text = fs::read_to_string(&path).map_err(|e| vec![format!("{name}: {e}")])?;
    let lines: Vec<&str> = text.lines().collect();
    let mut problems = Vec::new();
    let expected_blocks = (job.meas / 100) as usize;
    if lines.len() != expected_blocks + 3 {
        problems.push(format!("{name}: {} lines, expected {}", lines.len(), expected_blocks + 3));
    }
    // Header.
    let header = lines.first().copied().unwrap_or("");
    let mut fields: BTreeMap<String, String> = BTreeMap::new();
    if let Some(rest) = header.strip_prefix("# twist_node ") {
        let (sides, others) = match (rest.find("sides=["), rest.find(']')) {
            (Some(i), Some(j)) if j > i => (rest[i + 7..j].to_string(), rest[j + 1..].to_string()),
            _ => (String::new(), rest.to_string()),
        };
        fields.insert("sides".into(), sides.replace(' ', ""));
        for token in others.split_whitespace() {
            if let Some((k, v)) = token.split_once('=') {
                fields.insert(k.to_string(), v.to_string());
            }
        }
    } else {
        problems.push(format!("{name}: header missing"));
    }
    let side = 2 * job.n;
    let want: Vec<(&str, String)> = vec![
        ("sides", format!("{side},{side},{side},{}", job.n)),
        ("beta", job.beta.clone()),
        ("axes", job.axes.clone()),
        ("seed", job.seed.to_string()),
        ("replica", job.replica.to_string()),
        ("burn", job.burn.to_string()),
        ("meas", job.meas.to_string()),
        ("overrelax", "1".into()),
        ("block", "100".into()),
        ("stack", (side * side).to_string()),
    ];
    for (key, value) in &want {
        match fields.get(*key) {
            Some(v) if v == value => {}
            other => problems.push(format!("{name}: header {key}={other:?}, expected {value}")),
        }
    }
    let z_header: f64 = fields.get("z").and_then(|v| v.parse().ok()).unwrap_or(f64::NAN);
    let z_job: f64 = job.z.parse().unwrap();
    if z_header != z_job {
        problems.push(format!("{name}: header z={z_header} differs from job z={z_job}"));
    }
    if (z_job - rule[job.node].0).abs() > 1e-12 {
        problems.push(format!("{name}: job z={z_job} is not node {} of the rule ({:.15})", job.node, rule[job.node].0));
    }
    if lines.get(1).copied() != Some("block\tplain\tintegrated") {
        problems.push(format!("{name}: column line {:?}", lines.get(1)));
    }
    // Rows.
    let (mut plain, mut integrated) = (Vec::with_capacity(expected_blocks), Vec::with_capacity(expected_blocks));
    let mut fingerprint = 0xcbf29ce484222325u64;
    for (i, line) in lines.iter().enumerate().skip(2).take(lines.len().saturating_sub(3)) {
        let f: Vec<&str> = line.split('\t').collect();
        let index_ok = f.first().and_then(|v| v.parse::<usize>().ok()) == Some(i - 2);
        let p = f.get(1).and_then(|v| v.parse::<f64>().ok());
        let q = f.get(2).and_then(|v| v.parse::<f64>().ok());
        match (f.len(), index_ok, p, q) {
            (3, true, Some(p), Some(q)) if p.is_finite() && q.is_finite() => {
                plain.push(p);
                integrated.push(q);
                fingerprint = fnv1a(line.as_bytes(), fingerprint);
            }
            _ => {
                problems.push(format!("{name}: bad row {} {:?}", i + 1, line));
                break;
            }
        }
    }
    if plain.len() != expected_blocks {
        problems.push(format!("{name}: {} rows, expected {expected_blocks}", plain.len()));
    }
    let last = lines.last().copied().unwrap_or("");
    let (mut seconds, mut plaquette) = (f64::NAN, f64::NAN);
    if let Some(rest) = last.strip_prefix("# done ") {
        for token in rest.split_whitespace() {
            if let Some(v) = token.strip_prefix("seconds=") {
                seconds = v.parse().unwrap_or(f64::NAN);
            }
            if let Some(v) = token.strip_prefix("plaquette=") {
                plaquette = v.parse().unwrap_or(f64::NAN);
            }
        }
    } else {
        problems.push(format!("{name}: last line is not the completion marker: {last:?}"));
    }
    if problems.is_empty() {
        Ok(Run { machine, node: job.node, replica: job.replica, z: z_job, plain, integrated, seconds, plaquette, fingerprint })
    } else {
        Err(problems)
    }
}

// ---------------------------------------------------------------------------------------------
// Statistics.

fn mean(x: &[f64]) -> f64 {
    x.iter().sum::<f64>() / x.len() as f64
}

/// Integrated autocorrelation time with the self-consistent window t >= c tau.
fn tau_window(x: &[f64], c: f64) -> f64 {
    let n = x.len();
    let m = mean(x);
    let c0 = x.iter().map(|v| (v - m).powi(2)).sum::<f64>() / n as f64;
    if c0 == 0.0 {
        return 0.5;
    }
    let mut tau = 0.5;
    let mut t = 1;
    while t < n / 2 {
        let ct = (0..n - t).map(|i| (x[i] - m) * (x[i + t] - m)).sum::<f64>() / (n - t) as f64;
        tau += ct / c0;
        if t as f64 >= c * tau {
            break;
        }
        t += 1;
    }
    tau
}

#[derive(Clone, Copy, Debug)]
struct NodeStat {
    mean: f64,
    naive: f64,
    registered: f64,
    tau: f64,
    replica: f64,
    runs: usize,
    blocks: usize,
}

/// Series selector: 0 plain, 1 integrated, 2 plain minus integrated.
fn series(run: &Run, which: usize, from: usize, to: usize) -> Vec<f64> {
    match which {
        0 => run.plain[from..to].to_vec(),
        1 => run.integrated[from..to].to_vec(),
        _ => (from..to).map(|i| run.plain[i] - run.integrated[i]).collect(),
    }
}

fn node_stat(runs: &[&Run], which: usize, from: usize, to: usize) -> NodeStat {
    let all: Vec<Vec<f64>> = runs.iter().map(|r| series(r, which, from, to)).collect();
    let pooled: Vec<f64> = all.iter().flatten().copied().collect();
    let n = pooled.len() as f64;
    let m = mean(&pooled);
    let variance = pooled.iter().map(|v| (v - m).powi(2)).sum::<f64>() / (n - 1.0);
    let naive = (variance / n).sqrt();
    let tau = all.iter().map(|s| tau_window(s, 6.0)).fold(0.5, f64::max);
    let registered = naive * (2.0 * tau).max(1.0).sqrt();
    let run_means: Vec<f64> = all.iter().map(|s| mean(s)).collect();
    let k = run_means.len() as f64;
    let rm = mean(&run_means);
    let replica = if run_means.len() > 1 {
        (run_means.iter().map(|v| (v - rm).powi(2)).sum::<f64>() / (k - 1.0) / k).sqrt()
    } else {
        f64::NAN
    };
    NodeStat { mean: m, naive, registered, tau, replica, runs: runs.len(), blocks: pooled.len() }
}

/// Error of the node mean from bins of `b` consecutive blocks within each run (pooled about the
/// grand mean of the node).
fn binned_error(runs: &[&Run], which: usize, b: usize) -> f64 {
    let mut bins = Vec::new();
    for r in runs {
        let s = series(r, which, 0, r.plain.len());
        for chunk in s.chunks_exact(b) {
            bins.push(mean(chunk));
        }
    }
    let n = bins.len() as f64;
    let m = mean(&bins);
    (bins.iter().map(|v| (v - m).powi(2)).sum::<f64>() / (n - 1.0) / n).sqrt()
}

/// (log r, error) from node means and node errors.
fn log_ratio(beta: f64, rule: &[(f64, f64)], means: &[f64], errors: &[f64]) -> (f64, f64) {
    let integral: f64 = rule.iter().zip(means).map(|(node, m)| node.1 * m).sum();
    let variance: f64 = rule.iter().zip(errors).map(|(node, e)| (node.1 * e).powi(2)).sum();
    (-beta * integral, beta * variance.sqrt())
}

/// Welch-Satterthwaite degrees of freedom of a quadrature sum of node errors, each with `dof`.
fn effective_dof(rule: &[(f64, f64)], errors: &[f64], dof: f64) -> f64 {
    let a: Vec<f64> = rule.iter().zip(errors).map(|(node, e)| (node.1 * e).powi(2)).collect();
    a.iter().sum::<f64>().powi(2) / a.iter().map(|v| v * v / dof).sum::<f64>()
}

fn normal_upper_tail(z: f64) -> f64 {
    // 0.5 erfc(z / sqrt 2) by the continued fraction of Lentz for z > 0 and a series otherwise.
    0.5 * erfc(z / std::f64::consts::SQRT_2)
}

fn erfc(x: f64) -> f64 {
    if x < 0.0 {
        return 2.0 - erfc(-x);
    }
    if x < 2.5 {
        // erf by its Taylor series.
        let mut term = x;
        let mut sum = x;
        let mut k = 0.0;
        loop {
            k += 1.0;
            term *= -x * x / k;
            let add = term / (2.0 * k + 1.0);
            sum += add;
            if add.abs() < 1e-17 * sum.abs() {
                break;
            }
        }
        1.0 - 2.0 / std::f64::consts::PI.sqrt() * sum
    } else {
        // Continued fraction erfc(x) = exp(-x^2)/sqrt(pi) * 1/(x + 1/2/(x + 1/(x + 3/2/(x + ...)))).
        let mut f = 0.0;
        for k in (1..200).rev() {
            f = (k as f64 / 2.0) / (x + f);
        }
        (-x * x).exp() / std::f64::consts::PI.sqrt() / (x + f)
    }
}

/// SplitMix64, for a reproducible bootstrap.
struct SplitMix(u64);
impl SplitMix {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e3779b97f4a7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
        z ^ (z >> 31)
    }
    fn below(&mut self, n: usize) -> usize {
        (self.next() % n as u64) as usize
    }
}

// ---------------------------------------------------------------------------------------------
// Quadrature shapes.

fn simpson(f: &dyn Fn(f64) -> f64, a: f64, b: f64, intervals: usize) -> f64 {
    let h = (b - a) / intervals as f64;
    let mut s = f(a) + f(b);
    for i in 1..intervals {
        s += f(a + i as f64 * h) * if i % 2 == 1 { 4.0 } else { 2.0 };
    }
    s * h / 3.0
}

#[derive(Clone, Copy)]
enum Shape {
    Lorentz,
    Gauss,
}

fn shape(kind: Shape, z: f64, width: f64) -> f64 {
    match kind {
        Shape::Lorentz => 1.0 / (1.0 + (z / width).powi(2)),
        Shape::Gauss => (-(z * z) / (2.0 * width * width)).exp(),
    }
}

/// Weighted least squares of g = g0 shape + c (or c = 0) at fixed width: (chi2, g0, c).
fn fit_linear(points: &[(f64, f64, f64)], kind: Shape, width: f64, constant: bool) -> (f64, f64, f64) {
    let (mut saa, mut sab, mut sbb, mut say, mut sby) = (0.0, 0.0, 0.0, 0.0, 0.0);
    for &(z, g, e) in points {
        let (a, u) = (shape(kind, z, width), 1.0 / (e * e));
        saa += u * a * a;
        sab += u * a;
        sbb += u;
        say += u * a * g;
        sby += u * g;
    }
    let (g0, c) = if constant {
        let det = saa * sbb - sab * sab;
        ((say * sbb - sby * sab) / det, (saa * sby - sab * say) / det)
    } else {
        (say / saa, 0.0)
    };
    let chi2 = points.iter().map(|&(z, g, e)| ((g - g0 * shape(kind, z, width) - c) / e).powi(2)).sum();
    (chi2, g0, c)
}

/// Relative error Q/E - 1 of the rule (positive nodes) for g0 shape + c on [0, 1].
fn rule_error(positive: &[(f64, f64)], kind: Shape, width: f64, g0: f64, c: f64) -> f64 {
    let exact = g0 * simpson(&|z| shape(kind, z, width), 0.0, 1.0, 20_000) + c;
    let rule: f64 = positive.iter().map(|&(z, w)| w * (g0 * shape(kind, z, width) + c)).sum();
    rule / exact - 1.0
}

// ---------------------------------------------------------------------------------------------
// Models at size x (design and first addendum).

fn model_values(x: f64) -> (f64, f64, Option<[f64; 3]>) {
    let pi = std::f64::consts::PI;
    let u = 2.0 * x * x - pi / 6.0;
    let q1 = (-u).exp();
    let mut q_all = 0.0;
    for a in -60i64..=60 {
        for b in -60i64..=60 {
            q_all += (-(u * u + pi * pi * (a * a + b * b) as f64).sqrt()).exp();
        }
    }
    let one_state = 2.0 * q1 / (1.0 + q1);
    let all_momenta = 2.0 * q_all / (1.0 + q_all);
    let inside = 1.0 - 2.0 * pi / (3.0 * x * x);
    let scalar = if inside > 0.0 {
        let v = 2.0 * x * x * inside.sqrt();
        let mut minus_log = [0.0f64; 3];
        for a in -25i64..=25 {
            for b in -25i64..=25 {
                for c in -25i64..=25 {
                    if a == 0 && b == 0 && c == 0 {
                        continue;
                    }
                    let l = ((a * a + b * b + c * c) as f64).sqrt();
                    let amplitude = (1.0 + v * l) * (-v * l).exp() / (2.0 * pi * l.powi(3));
                    for (k, parity) in [a, a + b, a + b + c].iter().enumerate() {
                        if parity.rem_euclid(2) == 1 {
                            minus_log[k] += amplitude;
                        }
                    }
                }
            }
        }
        Some([(-minus_log[0]).exp(), (-minus_log[1]).exp(), (-minus_log[2]).exp()])
    } else {
        None
    };
    (one_state, all_momenta, scalar)
}

/// Largest Parseval sum w0^2 + 3 w1^2 + 3 w2^2 + w3^2 over sector weights w >= 0 of the four classes
/// (no flux, one, two, three units) with w0 + 3 w1 + 3 w2 + w3 = 1 and r1 = w0 + w1 - w2 - w3 given;
/// optionally under the ordering w1 >= w2, w1 >= w3. Grid search over (w1, w2).
fn parseval_max(r1: f64, ordered: bool, grid: usize) -> (f64, [f64; 4]) {
    let mut best = (f64::NEG_INFINITY, [0.0; 4]);
    for i in 0..=grid {
        let w1 = i as f64 / grid as f64 / 3.0;
        for j in 0..=grid {
            let w2 = j as f64 / grid as f64 / 3.0;
            let a = 1.0 - 3.0 * w1 - 3.0 * w2;
            let b = r1 - w1 + w2;
            let (w0, w3) = ((a + b) / 2.0, (a - b) / 2.0);
            if w0 < 0.0 || w3 < 0.0 {
                continue;
            }
            if ordered && (w2 > w1 || w3 > w1) {
                continue;
            }
            let s = w0 * w0 + 3.0 * w1 * w1 + 3.0 * w2 * w2 + w3 * w3;
            if s > best.0 {
                best = (s, [w0, w1, w2, w3]);
            }
        }
    }
    best
}

// ---------------------------------------------------------------------------------------------

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 3 || (args.len() - 1) % 2 != 0 {
        eprintln!("usage: f6_audit <jobs file> <run folder> [<jobs file> <run folder> ...]");
        std::process::exit(2);
    }
    let rule = gauss_legendre_by_bisection(NODES);
    // One-ratio bound: (1 + r^2)/2 >= exp(-1/45), that is r >= threshold_r.
    let threshold_r = (2.0 * (-1.0f64 / 45.0).exp() - 1.0).sqrt();
    println!("# f6_audit (YM-N09r): independent reduction of one twist label; standard library only");

    // ---- A. The rule.
    println!("\n## A. Gauss-Legendre rule of {NODES} points, by bisection");
    let mut moment_error: f64 = 0.0;
    for p in 0..2 * NODES {
        let q: f64 = rule.iter().map(|(x, w)| w * x.powi(p as i32)).sum();
        let exact = if p % 2 == 0 { 2.0 / (p as f64 + 1.0) } else { 0.0 };
        moment_error = moment_error.max((q - exact).abs());
    }
    let symmetry: f64 = (0..NODES).map(|k| (rule[k].0 + rule[NODES - 1 - k].0).abs() + (rule[k].1 - rule[NODES - 1 - k].1).abs()).fold(0.0, f64::max);
    println!("largest error of the moments x^0 .. x^{}: {moment_error:.2e}; largest asymmetry of nodes and weights: {symmetry:.2e}", 2 * NODES - 1);
    for (k, (z, w)) in rule.iter().enumerate() {
        println!("  node {k:>2}  z = {z:+.15}  w = {w:.15}");
    }

    // ---- B. Jobs and files.
    println!("\n## B. Jobs and files");
    let mut runs: Vec<Run> = Vec::new();
    let mut problems: Vec<String> = Vec::new();
    let mut seen: BTreeSet<(usize, usize)> = BTreeSet::new();
    let mut seeds: BTreeSet<u64> = BTreeSet::new();
    let mut betas: BTreeSet<String> = BTreeSet::new();
    let mut labels: BTreeSet<String> = BTreeSet::new();
    let mut seed_formula_ok = true;
    for (machine, pair) in args[1..].chunks(2).enumerate() {
        let jobs = read_jobs(&pair[0]);
        let mut listed: BTreeSet<String> = BTreeSet::new();
        for job in &jobs {
            if !seen.insert((job.node, job.replica)) {
                problems.push(format!("duplicate job node {} replica {}", job.node, job.replica));
            }
            if !seeds.insert(job.seed) {
                problems.push(format!("duplicate seed {}", job.seed));
            }
            if job.seed != 146_010_000 + 100 * job.node as u64 + job.replica as u64 {
                seed_formula_ok = false;
            }
            betas.insert(job.beta.clone());
            labels.insert(job.label.clone());
            listed.insert(format!("{}-k{}-r{}.tsv", job.label, job.node, job.replica));
            match read_run(&pair[1], machine, job, &rule) {
                Ok(run) => runs.push(run),
                Err(p) => problems.extend(p),
            }
        }
        let present: Vec<String> = fs::read_dir(&pair[1])
            .map(|d| d.filter_map(|e| e.ok()).map(|e| e.file_name().to_string_lossy().to_string()).collect())
            .unwrap_or_default();
        let unlisted: Vec<&String> = present.iter().filter(|f| f.ends_with(".tsv") && !listed.contains(*f)).collect();
        let partial: Vec<&String> = present.iter().filter(|f| f.contains(".part")).collect();
        println!(
            "machine {machine}: {} job lines, {} files read and checked; run files in the folder not in the job list: {}; partial files: {}",
            jobs.len(),
            runs.iter().filter(|r| r.machine == machine).count(),
            unlisted.len(),
            partial.len()
        );
    }
    assert_eq!(betas.len(), 1, "several couplings");
    assert_eq!(labels.len(), 1, "several labels");
    let beta: f64 = betas.iter().next().unwrap().parse().unwrap();
    let label = labels.iter().next().unwrap().clone();
    let replicas: BTreeSet<usize> = runs.iter().map(|r| r.replica).collect();
    let nodes: BTreeSet<usize> = runs.iter().map(|r| r.node).collect();
    let fingerprints: BTreeSet<u64> = runs.iter().map(|r| r.fingerprint).collect();
    println!("label {label}, beta {beta}; {} runs; nodes {:?}; replicas {:?}", runs.len(), nodes, replicas);
    println!("distinct seeds: {}; seed = 146010000 + 100 node + replica for every job: {seed_formula_ok}", seeds.len());
    println!("distinct data fingerprints (FNV-1a of the rows): {}", fingerprints.len());
    let pair_ok = runs.iter().all(|r| runs.iter().any(|s| s.node == NODES - 1 - r.node && s.replica == r.replica && s.z == -r.z));
    println!("every run at node k has a partner at node 11-k with exactly the opposite z (as written in the job lines): {pair_ok}");
    for node in 0..NODES {
        let hot = runs.iter().filter(|r| r.node == node && r.replica % 2 == 0).count();
        let cold = runs.iter().filter(|r| r.node == node && r.replica % 2 == 1).count();
        if hot != 4 || cold != 4 {
            problems.push(format!("node {node}: {hot} even (hot) and {cold} odd (cold) replicas"));
        }
    }
    println!("problems found: {}", problems.len());
    for p in &problems {
        println!("  PROBLEM {p}");
    }
    let hot_plaq: Vec<f64> = runs.iter().filter(|r| r.replica % 2 == 0).map(|r| r.plaquette).collect();
    let cold_plaq: Vec<f64> = runs.iter().filter(|r| r.replica % 2 == 1).map(|r| r.plaquette).collect();
    println!(
        "final plaquette, mean over runs: even replicas (hot start) {:.6}, odd replicas (cold start) {:.6}",
        mean(&hot_plaq),
        mean(&cold_plaq)
    );
    for machine in 0..args.len() / 2 {
        let s: Vec<f64> = runs.iter().filter(|r| r.machine == machine).map(|r| r.seconds).collect();
        if !s.is_empty() {
            println!("machine {machine}: run time per run from {:.0} s to {:.0} s", s.iter().cloned().fold(f64::INFINITY, f64::min), s.iter().cloned().fold(0.0, f64::max));
        }
    }
    let blocks = runs[0].plain.len();
    let by_node = |filter: &dyn Fn(&Run) -> bool| -> Vec<Vec<&Run>> {
        (0..NODES).map(|k| runs.iter().filter(|r| r.node == k && filter(r)).collect()).collect()
    };
    let all_runs = by_node(&|_| true);

    // ---- C. The registered reduction, in the format of the registered report.
    println!("\n## C. Registered reduction, recomputed (same column format as twist_reduce report)");
    println!("{label}: beta={beta:.4} nodes={NODES}");
    println!("   k        z        w  runs blocks        plain        se   tau   integrated        se   tau");
    let plain: Vec<NodeStat> = all_runs.iter().map(|r| node_stat(r, 0, 0, blocks)).collect();
    let integrated: Vec<NodeStat> = all_runs.iter().map(|r| node_stat(r, 1, 0, blocks)).collect();
    let difference: Vec<NodeStat> = all_runs.iter().map(|r| node_stat(r, 2, 0, blocks)).collect();
    for k in 0..NODES {
        let (p, i) = (&plain[k], &integrated[k]);
        println!(
            "  {k:>2} {:+.5} {:.5} {:>5} {:>6} {:+12.6} {:9.6} {:5.2} {:+12.6} {:9.6} {:5.2}",
            rule[k].0, rule[k].1, p.runs, p.blocks, p.mean, p.registered, p.tau, i.mean, i.registered, i.tau
        );
    }
    println!("  even part (X at z plus X at -z), integrated estimator:");
    for k in NODES / 2..NODES {
        let (a, b) = (&integrated[k], &integrated[NODES - 1 - k]);
        println!("     z={:.5}: {:+.6} +- {:.6}", rule[k].0, a.mean + b.mean, (a.registered.powi(2) + b.registered.powi(2)).sqrt());
    }
    let reg = |s: &[NodeStat], f: &dyn Fn(&NodeStat) -> f64| -> (f64, f64) {
        log_ratio(beta, &rule, &s.iter().map(|x| x.mean).collect::<Vec<_>>(), &s.iter().map(f).collect::<Vec<_>>())
    };
    let (lp, ep) = reg(&plain, &|x| x.registered);
    let (li, ei) = reg(&integrated, &|x| x.registered);
    for (name, l, e) in [("plain", lp, ep), ("integrated", li, ei)] {
        let r = l.exp();
        println!("  {name:>10}: log r = {l:+.5} +- {e:.5}   r = {r:.5}   1 - r = {:+.5} +- {:.5}", 1.0 - r, r * e);
    }
    let r1 = li.exp();
    println!("{}: one ratio only: lower bound for the cost = {:.5}", &label[..2], -((1.0 + r1 * r1) / 2.0).ln());
    println!("unrounded: log r1 = {li:.8} +- {ei:.8}; 1 - r1 = {:.8} +- {:.8}", 1.0 - r1, r1 * ei);

    // ---- D. Error methods.
    println!("\n## D. Error of the integrated estimator under several methods");
    println!("node   naive      registered  tau   bin 25     bin 125    bin 625    bin 4375   replica    replica/registered");
    let bin_sizes = [1usize, 2, 5, 10, 25, 50, 125, 250, 625, 1250, 4375, 8750];
    let mut binned: BTreeMap<usize, Vec<f64>> = BTreeMap::new();
    for &b in &bin_sizes {
        binned.insert(b, all_runs.iter().map(|r| binned_error(r, 1, b)).collect());
    }
    for k in 0..NODES {
        let s = &integrated[k];
        println!(
            "  {k:>2}  {:.6}   {:.6}   {:.2}  {:.6}   {:.6}   {:.6}   {:.6}   {:.6}   {:.2}",
            s.naive, s.registered, s.tau, binned[&25][k], binned[&125][k], binned[&625][k], binned[&4375][k], s.replica, s.replica / s.registered
        );
    }
    let means_i: Vec<f64> = integrated.iter().map(|s| s.mean).collect();
    let error_of = |errors: &[f64]| log_ratio(beta, &rule, &means_i, errors).1;
    let tau_mean_errors: Vec<f64> = all_runs
        .iter()
        .zip(&integrated)
        .map(|(r, s)| {
            let t = mean(&r.iter().map(|run| tau_window(&run.integrated, 6.0)).collect::<Vec<_>>());
            s.naive * (2.0 * t).max(1.0).sqrt()
        })
        .collect();
    println!("error of log r1 (integrated estimator):");
    println!("  naive (no autocorrelation factor)            {:.5}", error_of(&integrated.iter().map(|s| s.naive).collect::<Vec<_>>()));
    println!("  registered (sqrt(2 tau), tau largest of 8)   {:.5}", error_of(&integrated.iter().map(|s| s.registered).collect::<Vec<_>>()));
    println!("  sqrt(2 tau) with tau the mean over 8 runs    {:.5}", error_of(&tau_mean_errors));
    for &b in &bin_sizes {
        println!("  binned, bins of {b:>4} blocks ({:>6} updates)  {:.5}", b * 100, error_of(&binned[&b]));
    }
    let replica_errors: Vec<f64> = integrated.iter().map(|s| s.replica).collect();
    println!(
        "  replica level (between runs, 8 per node)     {:.5}   effective degrees of freedom {:.0}",
        error_of(&replica_errors),
        effective_dof(&rule, &replica_errors, 7.0)
    );
    let ratios: Vec<f64> = integrated.iter().map(|s| (s.replica / s.registered).powi(2)).collect();
    println!(
        "  sum over nodes of (replica/registered)^2 = {:.2} for 12 nodes (chi-square with 84 degrees of freedom divided by 7 has mean 12, sd 1.85)",
        ratios.iter().sum::<f64>()
    );
    // Whole-label estimate per replica index.
    println!("whole-label estimates from one replica index at every node (8 independent estimates):");
    let mut per_replica = Vec::new();
    for &r in &replicas {
        let m: Vec<f64> = (0..NODES).map(|k| mean(&all_runs[k].iter().find(|x| x.replica == r).unwrap().integrated)).collect();
        let l = -beta * rule.iter().zip(&m).map(|(n, v)| n.1 * v).sum::<f64>();
        per_replica.push(l);
        println!("  replica {r}: log r1 = {l:+.5}");
    }
    let pm = mean(&per_replica);
    let psd = (per_replica.iter().map(|v| (v - pm).powi(2)).sum::<f64>() / 7.0).sqrt();
    println!("  mean {pm:+.5}, standard deviation {psd:.5}, error of the mean {:.5} (7 degrees of freedom)", psd / 8f64.sqrt());

    // ---- E. Plain against integrated.
    println!("\n## E. Plain against integrated estimator");
    println!("node  correlation of block means  var(integrated)/var(plain)  mean(plain - integrated)  registered se  replica se  z (replica)");
    for k in 0..NODES {
        let (p, q): (Vec<f64>, Vec<f64>) = (
            all_runs[k].iter().flat_map(|r| r.plain.iter().copied()).collect(),
            all_runs[k].iter().flat_map(|r| r.integrated.iter().copied()).collect(),
        );
        let (mp, mq) = (mean(&p), mean(&q));
        let cov = p.iter().zip(&q).map(|(a, b)| (a - mp) * (b - mq)).sum::<f64>();
        let vp = p.iter().map(|a| (a - mp).powi(2)).sum::<f64>();
        let vq = q.iter().map(|b| (b - mq).powi(2)).sum::<f64>();
        let d = &difference[k];
        println!(
            "  {k:>2}        {:.4}                    {:.4}                 {:+.6}             {:.6}       {:.6}    {:+.2}",
            cov / (vp * vq).sqrt(),
            vq / vp,
            d.mean,
            d.registered,
            d.replica,
            d.mean / d.replica
        );
    }
    let (ld, ed_reg) = reg(&difference, &|x| x.registered);
    let (_, ed_rep) = reg(&difference, &|x| x.replica);
    let chi_d: f64 = difference.iter().map(|d| (d.mean / d.registered).powi(2)).sum();
    println!("log r (plain) - log r (integrated) = {ld:+.5}");
    println!("  registered convention (larger of the two errors, {:.5}): {:.2} errors", ep.max(ei), ld.abs() / ep.max(ei));
    println!("  error of the difference from the paired block series, registered rule: {ed_reg:.5}: {:.2} errors", ld.abs() / ed_reg);
    println!("  error of the difference, replica level: {ed_rep:.5}: {:.2} errors", ld.abs() / ed_rep);
    println!("  chi-square of the 12 node differences (registered errors): {chi_d:.1} for 12 degrees of freedom");
    let cov_pi = (ep * ep + ei * ei - ed_reg * ed_reg) / 2.0;
    println!("  implied correlation of the two estimates of log r: {:.3}", cov_pi / (ep * ei));
    let lambda = (ei * ei - cov_pi) / (ep * ep + ei * ei - 2.0 * cov_pi);
    let combined = lambda * lp + (1.0 - lambda) * li;
    let combined_error = (lambda * lambda * ep * ep + (1.0 - lambda).powi(2) * ei * ei + 2.0 * lambda * (1.0 - lambda) * cov_pi).sqrt();
    println!(
        "  least-variance combination (not registered): weight {lambda:.3} on plain: log r = {combined:+.5} +- {combined_error:.5}, 1 - r = {:.5}",
        1.0 - combined.exp()
    );

    // ---- F. Splits.
    println!("\n## F. Splits of the integrated estimator");
    let half = blocks / 2;
    let quarter = blocks / 4;
    // Paired differences within each run.
    println!("(node z below is a t statistic: with 8 runs per node it has 7 degrees of freedom, and the sum of 12 squares has mean 16.8 and standard deviation 9.7;");
    println!(" with 4 runs per node, 3 degrees of freedom, mean 36 and a standard deviation that is not finite)");
    let paired = |a: (usize, usize), b: (usize, usize), title: &str, filter: &dyn Fn(&Run) -> bool, detail: bool| {
        let mut diff_means = Vec::new();
        let mut diff_errors = Vec::new();
        let mut node_z = Vec::new();
        let mut count = 0;
        for k in 0..NODES {
            let chosen: Vec<&&Run> = all_runs[k].iter().filter(|r| filter(r)).collect();
            count = chosen.len();
            let d: Vec<f64> = chosen.iter().map(|r| mean(&r.integrated[b.0..b.1]) - mean(&r.integrated[a.0..a.1])).collect();
            let m = mean(&d);
            let se = (d.iter().map(|v| (v - m).powi(2)).sum::<f64>() / (d.len() as f64 - 1.0) / d.len() as f64).sqrt();
            diff_means.push(m);
            diff_errors.push(se);
            node_z.push(m / se);
        }
        let (l, e) = log_ratio(beta, &rule, &diff_means, &diff_errors);
        let part = |range: (usize, usize)| -> Vec<f64> {
            (0..NODES)
                .map(|k| mean(&all_runs[k].iter().filter(|r| filter(r)).map(|r| mean(&r.integrated[range.0..range.1])).collect::<Vec<_>>()))
                .collect()
        };
        let l_first = log_ratio(beta, &rule, &part(a), &diff_errors).0;
        let l_second = log_ratio(beta, &rule, &part(b), &diff_errors).0;
        let largest = node_z.iter().cloned().fold(0.0f64, |m, z| m.max(z.abs()));
        let chi: f64 = node_z.iter().map(|z| z * z).sum();
        println!(
            "{title}: log r1 {l_first:+.5} and {l_second:+.5}; paired difference (second minus first) {l:+.5} +- {e:.5} ({:+.2} errors, between-run error per node with {count} runs, {:.0} effective degrees of freedom); largest node |z| {largest:.2}; sum of node z^2 {chi:.1} for 12",
            l / e,
            effective_dof(&rule, &diff_errors, count as f64 - 1.0)
        );
        if detail {
            let line: Vec<String> = node_z.iter().enumerate().map(|(k, z)| format!("k{k} {z:+.2}")).collect();
            println!("  node z: {}", line.join(", "));
        }
    };
    paired((0, half), (half, blocks), "halves (blocks 0-4374 against 4375-8749), paired within each run", &|_| true, true);
    paired((0, quarter), (quarter, blocks), "first quarter (blocks 0-2186) against the rest, paired within each run", &|_| true, true);
    paired((0, blocks / 8), (blocks / 8, blocks), "first eighth (blocks 0-1092) against the rest, paired within each run", &|_| true, false);
    paired((0, half), (half, blocks), "halves, hot starts only", &|r| r.replica % 2 == 0, false);
    paired((0, half), (half, blocks), "halves, cold starts only", &|r| r.replica % 2 == 1, false);
    paired((0, quarter), (quarter, blocks), "first quarter against the rest, hot starts only", &|r| r.replica % 2 == 0, false);
    paired((0, quarter), (quarter, blocks), "first quarter against the rest, cold starts only", &|r| r.replica % 2 == 1, false);
    // A longer burn-in, not registered: the first quarter of every run dropped.
    {
        let s: Vec<NodeStat> = all_runs.iter().map(|r| node_stat(r, 1, quarter, blocks)).collect();
        let m: Vec<f64> = s.iter().map(|x| x.mean).collect();
        let (l, e_reg) = log_ratio(beta, &rule, &m, &s.iter().map(|x| x.registered).collect::<Vec<_>>());
        let e_rep = log_ratio(beta, &rule, &m, &s.iter().map(|x| x.replica).collect::<Vec<_>>()).1;
        let r = l.exp();
        println!(
            "first quarter of every run dropped (a longer burn-in; not registered): log r1 = {l:+.5} +- {e_reg:.5} (registered rule), +- {e_rep:.5} (replica level); 1 - r1 = {:.5} +- {:.5}; distance to the one-ratio bound {:+.2} registered errors",
            1.0 - r,
            r * e_reg,
            ((threshold_r).ln() - l) / e_reg
        );
    }
    // Unpaired groups of runs.
    let group = |filter_a: &dyn Fn(&Run) -> bool, filter_b: &dyn Fn(&Run) -> bool, title: &str, from: usize, to: usize| {
        let a = by_node(filter_a);
        let b = by_node(filter_b);
        let sa: Vec<NodeStat> = a.iter().map(|r| node_stat(r, 1, from, to)).collect();
        let sb: Vec<NodeStat> = b.iter().map(|r| node_stat(r, 1, from, to)).collect();
        let (la, ea) = log_ratio(beta, &rule, &sa.iter().map(|s| s.mean).collect::<Vec<_>>(), &sa.iter().map(|s| s.registered).collect::<Vec<_>>());
        let (lb, eb) = log_ratio(beta, &rule, &sb.iter().map(|s| s.mean).collect::<Vec<_>>(), &sb.iter().map(|s| s.registered).collect::<Vec<_>>());
        let ra = log_ratio(beta, &rule, &sa.iter().map(|s| s.mean).collect::<Vec<_>>(), &sa.iter().map(|s| s.replica).collect::<Vec<_>>()).1;
        let rb = log_ratio(beta, &rule, &sb.iter().map(|s| s.mean).collect::<Vec<_>>(), &sb.iter().map(|s| s.replica).collect::<Vec<_>>()).1;
        let node_z: Vec<f64> = (0..NODES).map(|k| (sa[k].mean - sb[k].mean) / (sa[k].registered.powi(2) + sb[k].registered.powi(2)).sqrt()).collect();
        let largest = node_z.iter().cloned().fold(0.0f64, |m, z| m.max(z.abs()));
        let chi: f64 = node_z.iter().map(|z| z * z).sum();
        println!(
            "{title}: log r1 {la:+.5} +- {ea:.5} and {lb:+.5} +- {eb:.5} (registered errors); difference {:+.5}: {:+.2} combined registered errors, {:+.2} combined replica-level errors (3 degrees of freedom per node and group); largest node |z| {largest:.2}; sum of node z^2 {chi:.1} for 12",
            la - lb,
            (la - lb) / (ea * ea + eb * eb).sqrt(),
            (la - lb) / (ra * ra + rb * rb).sqrt()
        );
    };
    group(&|r| r.replica % 2 == 0, &|r| r.replica % 2 == 1, "hot (even replicas) against cold (odd replicas), whole runs", 0, blocks);
    group(&|r| r.replica % 2 == 0, &|r| r.replica % 2 == 1, "hot against cold, first quarter of each run only", 0, quarter);
    group(&|r| r.replica % 2 == 0, &|r| r.replica % 2 == 1, "hot against cold, last three quarters of each run", quarter, blocks);
    group(&|r| r.machine == 0, &|r| r.machine == 1, "machine 0 (replicas 0-3) against machine 1 (replicas 4-7)", 0, blocks);
    println!("two by two (start, machine), whole runs, registered errors:");
    for (name, f) in [
        ("hot,  machine 0", Box::new(|r: &Run| r.replica % 2 == 0 && r.machine == 0) as Box<dyn Fn(&Run) -> bool>),
        ("cold, machine 0", Box::new(|r: &Run| r.replica % 2 == 1 && r.machine == 0)),
        ("hot,  machine 1", Box::new(|r: &Run| r.replica % 2 == 0 && r.machine == 1)),
        ("cold, machine 1", Box::new(|r: &Run| r.replica % 2 == 1 && r.machine == 1)),
    ] {
        let g = by_node(&*f);
        let s: Vec<NodeStat> = g.iter().map(|r| node_stat(r, 1, 0, blocks)).collect();
        let (l, e) = log_ratio(beta, &rule, &s.iter().map(|x| x.mean).collect::<Vec<_>>(), &s.iter().map(|x| x.registered).collect::<Vec<_>>());
        println!("  {name}: log r1 = {l:+.5} +- {e:.5}   ({} runs per node)", s[0].runs);
    }

    // ---- G. Bootstrap over runs.
    println!("\n## G. Bootstrap over the runs of each node (20000 resamples, fixed seed)");
    let run_means: Vec<Vec<f64>> = all_runs.iter().map(|r| r.iter().map(|x| mean(&x.integrated)).collect()).collect();
    let mut rng = SplitMix(0x5eed_f6_2026_1206);
    let mut samples: Vec<f64> = Vec::with_capacity(20000);
    for _ in 0..20000 {
        let m: Vec<f64> = run_means
            .iter()
            .map(|v| {
                let mut s = 0.0;
                for _ in 0..v.len() {
                    s += v[rng.below(v.len())];
                }
                s / v.len() as f64
            })
            .collect();
        let l = -beta * rule.iter().zip(&m).map(|(n, v)| n.1 * v).sum::<f64>();
        samples.push(1.0 - l.exp());
    }
    samples.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let bm = mean(&samples);
    let bsd = (samples.iter().map(|v| (v - bm).powi(2)).sum::<f64>() / (samples.len() as f64 - 1.0)).sqrt();
    let below = samples.iter().filter(|&&v| v <= 1.0 - threshold_r).count() as f64 / samples.len() as f64;
    println!(
        "1 - r1: bootstrap mean {bm:.5}, standard deviation {bsd:.5} (times sqrt(8/7): {:.5}); 2.5% and 97.5% points {:.5}, {:.5}; fraction at or below the one-ratio bound {:.4}",
        bsd * (8.0f64 / 7.0).sqrt(),
        samples[500],
        samples[19499],
        below
    );

    // ---- H. Quadrature.
    println!("\n## H. Quadrature: shapes fitted to the six even-part values (exploratory)");
    let positive: Vec<(f64, f64)> = rule[NODES / 2..].to_vec();
    let even: Vec<(f64, f64, f64, f64)> = (NODES / 2..NODES)
        .map(|k| {
            let (a, b) = (&integrated[k], &integrated[NODES - 1 - k]);
            (rule[k].0, a.mean + b.mean, (a.registered.powi(2) + b.registered.powi(2)).sqrt(), (a.replica.powi(2) + b.replica.powi(2)).sqrt())
        })
        .collect();
    println!("even part g(z) = <X>_z + <X>_-z: z, g, registered error, replica-level error");
    for (z, g, e, f) in &even {
        println!("  {z:.5}  {g:+.6}  {e:.6}  {f:.6}");
    }
    let rule_integral: f64 = positive.iter().zip(&even).map(|((_, w), (_, g, _, _))| w * g).sum();
    println!("rule value of int_0^1 g = {rule_integral:.6} (log r1 = -beta times it = {:+.5})", -beta * rule_integral);
    let l_threshold = threshold_r.ln();
    println!(
        "the one-ratio bound corresponds to int_0^1 g = {:.6}; a change of {:+.6} in the integral would reach it",
        -l_threshold / beta,
        -l_threshold / beta - rule_integral
    );
    for (error_name, use_replica) in [("registered errors", false), ("replica-level errors", true)] {
        let points: Vec<(f64, f64, f64)> = even.iter().map(|&(z, g, e, f)| (z, g, if use_replica { f } else { e })).collect();
        println!("fits with {error_name}:");
        println!("  shape             width(best)  chi2   eps(best)   eps over chi2 <= min + 1      width range        1 - r1 corrected (best; range)");
        for (name, kind, constant) in [
            ("Lorentz + const", Shape::Lorentz, true),
            ("Lorentz        ", Shape::Lorentz, false),
            ("Gauss + const  ", Shape::Gauss, true),
            ("Gauss          ", Shape::Gauss, false),
        ] {
            let grid: Vec<(f64, f64, f64)> = (0..=800)
                .map(|i| {
                    let width = 0.01 * 400f64.powf(i as f64 / 800.0);
                    let (chi2, g0, c) = fit_linear(&points, kind, width, constant);
                    (width, chi2, rule_error(&positive, kind, width, g0, c))
                })
                .collect();
            let best = *grid.iter().min_by(|a, b| a.1.partial_cmp(&b.1).unwrap()).unwrap();
            let near: Vec<&(f64, f64, f64)> = grid.iter().filter(|p| p.1 <= best.1 + 1.0).collect();
            let eps_lo = near.iter().map(|p| p.2).fold(f64::INFINITY, f64::min);
            let eps_hi = near.iter().map(|p| p.2).fold(f64::NEG_INFINITY, f64::max);
            let w_lo = near.iter().map(|p| p.0).fold(f64::INFINITY, f64::min);
            let w_hi = near.iter().map(|p| p.0).fold(f64::NEG_INFINITY, f64::max);
            let corrected = |eps: f64| 1.0 - (li / (1.0 + eps)).exp();
            println!(
                "  {name}   {:.3}       {:6.2}  {:+.5}   [{:+.5}, {:+.5}]        [{:.3}, {:.3}]     {:.5}; [{:.5}, {:.5}]",
                best.0, best.1, best.2, eps_lo, eps_hi, w_lo, w_hi, corrected(best.2), corrected(eps_hi), corrected(eps_lo)
            );
        }
        for width in [0.19, 0.22] {
            let (chi2, g0, c) = fit_linear(&points, Shape::Lorentz, width, true);
            let eps = rule_error(&positive, Shape::Lorentz, width, g0, c);
            println!(
                "  Lorentz + const with the width fixed at {width} (the shapes fitted at B6 and C6): chi2 {chi2:.2}, eps {eps:+.5}, 1 - r1 corrected {:.5}",
                1.0 - (li / (1.0 + eps)).exp()
            );
        }
    }
    println!("narrow dip needed to bring the value to the one-ratio bound (pure Lorentz dip -h/(1+z^2/z0^2) not seen by the rule):");
    for z0 in [0.02f64, 0.05, 0.08, 0.1] {
        let exact = z0 * (1.0 / z0).atan();
        let seen: f64 = positive.iter().map(|&(z, w)| w / (1.0 + (z / z0).powi(2))).sum();
        let missed = exact - seen;
        let h = (rule_integral - (-l_threshold / beta)) / missed;
        let at_inner = h / (1.0 + (positive[0].0 / z0).powi(2));
        println!("  width {z0:.2}: depth h = {h:.4}; it lowers g at the innermost node by {at_inner:.4} (seen in the data) and g(0) to about {:.4}", even[0].1 + at_inner - h);
    }

    // ---- I. Thresholds, conditions and predictions.
    println!("\n## I. Conditions and predictions at x = 1.90");
    let thr_one = 1.0 - threshold_r;
    let parseval_needed = (-1.0f64 / 45.0).exp();
    let r_ordered = ((8.0 * parseval_needed - 1.0) / 7.0).sqrt();
    println!("one-ratio necessary condition: (1 + r1^2)/2 >= exp(-1/45), i.e. 1 - r1 <= {thr_one:.6}, log r1 >= {l_threshold:.6}");
    println!("three-ratio necessary condition: (1 + 3 r1^2 + 3 r2^2 + r3^2)/8 >= exp(-1/45) = {parseval_needed:.6}");
    let (smax, wmax) = parseval_max(r1, false, 3000);
    println!(
        "  largest Parseval sum compatible with the measured r1 and nonnegative sector weights (grid): {smax:.6} at w = ({:.4}, {:.4}, {:.4}, {:.4}); (1 + r1^2)/2 = {:.6}",
        wmax[0], wmax[1], wmax[2], wmax[3], (1.0 + r1 * r1) / 2.0
    );
    let (smax_o, wmax_o) = parseval_max(r1, true, 3000);
    println!(
        "  the same under w1 >= w2 and w1 >= w3 (each one-flux sector at least as heavy as each two- and three-flux sector): {smax_o:.6} at w = ({:.4}, {:.4}, {:.4}, {:.4}); (1 + 7 r1^2)/8 = {:.6}",
        wmax_o[0], wmax_o[1], wmax_o[2], wmax_o[3], (1.0 + 7.0 * r1 * r1) / 8.0
    );
    println!("  under that ordering the three-ratio condition requires 1 - r1 <= {:.6}, log r1 >= {:.6}", 1.0 - r_ordered, r_ordered.ln());
    let se_r1 = r1 * ei;
    let cost_one = -((1.0 + r1 * r1) / 2.0).ln();
    let cost_ordered = -((1.0 + 7.0 * r1 * r1) / 8.0).ln();
    println!(
        "  estimated lower bounds for the cost of this box (first-order errors from the registered error of r1): one ratio {cost_one:.5} +- {:.5}; three ratios under the ordering {cost_ordered:.5} +- {:.5}; 1/45 = {:.5}",
        2.0 * r1 / (1.0 + r1 * r1) * se_r1,
        14.0 * r1 / (1.0 + 7.0 * r1 * r1) * se_r1,
        1.0 / 45.0
    );
    let methods: Vec<(&str, f64)> = vec![
        ("registered", ei),
        ("replica level", error_of(&replica_errors)),
        ("bins of 625 blocks", error_of(&binned[&625])),
        ("whole-label replica estimates", psd / 8f64.sqrt()),
    ];
    println!("distance of the measured log r1 = {li:+.5} from each bound, in standard errors of log r1 (positive: the measurement lies on the violating side):");
    for (name, e) in &methods {
        let d1 = (l_threshold - li) / e;
        let d3 = (r_ordered.ln() - li) / e;
        println!(
            "  {name:<30} error {e:.5}: one-ratio {d1:+.2} (one-sided normal probability of an excess at least this large if the true value were at the bound: {:.3}); three-ratio under the ordering {d3:+.2} ({:.4})",
            normal_upper_tail(d1),
            normal_upper_tail(d3)
        );
    }
    let se_1mr = r1 * ei;
    println!(
        "registered decision rule: 1 - r1 +- 1.96 SE = [{:.5}, {:.5}] against {thr_one:.5}: {}",
        1.0 - r1 - 1.96 * se_1mr,
        1.0 - r1 + 1.96 * se_1mr,
        if 1.0 - r1 - 1.96 * se_1mr > thr_one { "violates" } else if 1.0 - r1 + 1.96 * se_1mr < thr_one { "satisfies" } else { "undecided" }
    );
    let needed = ((1.0 - r1 - thr_one) / (1.96 * se_1mr)).powi(-2);
    println!("at the same central value the error would have to shrink by {:.2}, that is {needed:.1} times the statistics, for the rule to decide", 1.0 / needed.sqrt());
    let (one_state, all_momenta, scalar) = model_values(1.90);
    println!("models at x = 1.90 (recomputed here): one state 1 - r1 = {one_state:.5}; all transverse momenta {all_momenta:.5}");
    if let Some([s1, s2, s3]) = scalar {
        let s = (1.0 + 3.0 * s1 * s1 + 3.0 * s2 * s2 + s3 * s3) / 8.0;
        println!(
            "scalar model: 1 - r1 = {:.5}, 1 - r2 = {:.5}, 1 - r3 = {:.5}; Parseval sum {s:.6} (needs {parseval_needed:.6}); lower bound for the cost {:.5}",
            1.0 - s1,
            1.0 - s2,
            1.0 - s3,
            -s.ln()
        );
        let with_measured = (1.0 + 3.0 * r1 * r1 + 3.0 * s2 * s2 + s3 * s3) / 8.0;
        println!("measured r1 with the model's r2, r3: Parseval sum {with_measured:.6}; lower bound for the cost {:.5}", -with_measured.ln());
        let dev = ((1.0 - r1) - 0.0219).abs();
        println!(
            "prediction 10 (|(1 - r1) - 0.0219| <= 0.0044 + 2 SE): deviation {dev:.5}, allowance {:.5}: {}; with the model value recomputed ({:.5}): deviation {:.5}, 20% band {:.5}",
            0.0044 + 2.0 * se_1mr,
            if dev <= 0.0044 + 2.0 * se_1mr { "holds" } else { "fails" },
            1.0 - s1,
            ((1.0 - r1) - (1.0 - s1)).abs(),
            0.2 * (1.0 - s1)
        );
        let rep = r1 * error_of(&replica_errors);
        println!(
            "  with the replica-level error ({rep:.5}) the allowance is {:.5}: {}",
            0.0044 + 2.0 * rep,
            if dev <= 0.0044 + 2.0 * rep { "holds" } else { "fails" }
        );
    }
    println!(
        "prediction 11 (1 - r1 above {one_state:.5} by more than 2 SE): {:.2} registered SE, {:.2} replica-level SE",
        ((1.0 - r1) - 0.0025) / se_1mr,
        ((1.0 - r1) - 0.0025) / (r1 * error_of(&replica_errors))
    );
    println!(
        "prediction 1 (estimators within 3 errors, error the larger of the two): {:.2}; with the paired error {:.2}",
        ld.abs() / ep.max(ei),
        ld.abs() / ed_reg
    );
}
