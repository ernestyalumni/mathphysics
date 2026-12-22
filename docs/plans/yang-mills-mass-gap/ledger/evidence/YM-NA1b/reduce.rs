//! YM-NA1, producer reducer. Standard library only. Build: rustc -O --edition 2021 reduce.rs
//!
//! Input: files written by Rust/lattice-gauge/examples/ym_na1_window.rs, one per window. Definitions follow
//! registration.md, Section 5. Usage: reduce FILE...; files of one law and block side form one trend, in the order of J.
use std::collections::BTreeMap;

const TESTS: usize = 6;
/// Widths of the clamped ramps, in standard deviations.
const WIDTHS: [f64; 3] = [1.0, 0.5, 0.25];
const BLOCKS: usize = 25; // per fold
const THETA: f64 = 0.5;

struct Cube {
    q: f64,
    half: Vec<f64>,
    full: Vec<f64>,
}
struct Config {
    plaquette: f64,
    x0: Vec<f64>,
    cubes: Vec<Cube>,
}
struct Run {
    key: BTreeMap<String, String>,
    n: usize,
    window: usize,
    levels: usize,
    configs: Vec<Config>,
}

fn read(path: &str) -> Run {
    let text = std::fs::read_to_string(path).unwrap_or_else(|e| panic!("cannot read {path}: {e}"));
    assert!(text.ends_with("# END\n"), "{path} is incomplete");
    let mut key = BTreeMap::new();
    let mut configs: Vec<Config> = Vec::new();
    let mut lines = text.lines();
    assert_eq!(lines.next(), Some("# YM-NA1 window v1"), "unknown format of {path}");
    for l in lines {
        let w: Vec<&str> = l.split_whitespace().collect();
        let nums = |k: usize| -> Vec<f64> { w[k..].iter().map(|x| x.parse().unwrap()).collect() };
        match w[0] {
            "#" if w[1] != "columns:" && w[1] != "END" => {
                for p in w[1..].chunks(2) {
                    key.insert(p[0].to_string(), p[1].to_string());
                }
            }
            "O" => {
                assert_eq!(w[1].parse::<usize>().unwrap(), configs.len(), "configurations out of order");
                configs.push(Config { plaquette: w[2].parse().unwrap(), x0: nums(3), cubes: vec![] });
            }
            "Z" => {
                let c = configs.last_mut().unwrap();
                let q: f64 = w[6].parse().unwrap();
                match w[7] {
                    "half" => c.cubes.push(Cube { q, half: nums(8), full: vec![] }),
                    "full" => {
                        if c.cubes.last().map_or(true, |k| !k.full.is_empty()) {
                            c.cubes.push(Cube { q, half: vec![], full: vec![] });
                        }
                        c.cubes.last_mut().unwrap().full = nums(8);
                    }
                    t => panic!("unknown tag {t}"),
                }
            }
            _ => {}
        }
    }
    let get = |k: &str| -> usize { key[k].parse().unwrap() };
    let levels = key["steps"].split(',').count();
    let (n, window, count, cubes) = (get("n"), get("window"), get("configs"), get("cubes"));
    assert_eq!(configs.len(), count);
    assert!(configs.iter().all(|c| c.cubes.len() == cubes && c.x0.len() == levels * TESTS && c.cubes.iter().all(|k| k.full.len() == c.x0.len())));
    Run { key, n, window, levels, configs }
}

/// Components pooled in one family.
fn components(kind: usize) -> std::ops::Range<usize> {
    match kind { 0 => 0..1, 1 => 1..2, _ => 2..6 }
}
const KINDS: [&str; 3] = ["center", "broad", "momentum"];

#[derive(Clone, Copy, PartialEq)]
struct Test {
    level: usize,
    kind: usize,
    /// index into WIDTHS; None is the linear test
    width: Option<usize>,
}
/// Center and scale of the ramps, from a training fold.
struct Frame(Vec<(f64, f64)>);
fn frame(run: &Run, train: &[usize]) -> Frame {
    Frame((0..run.levels * TESTS).map(|k| {
        let mut v: Vec<f64> = train.iter().map(|&i| run.configs[i].x0[k]).collect();
        v.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let m = v.iter().sum::<f64>() / v.len() as f64;
        let s = (v.iter().map(|x| (x - m).powi(2)).sum::<f64>() / (v.len() - 1) as f64).sqrt();
        (0.5 * (v[(v.len() - 1) / 2] + v[v.len() / 2]), s)
    }).collect())
}
fn apply(t: Test, f: &Frame, k: usize, x: f64) -> f64 {
    let (med, s) = f.0[k];
    match t.width {
        None => (x - med) / s,
        Some(w) => (0.5 + (x - med) / (2.0 * WIDTHS[w] * s)).clamp(0.0, 1.0),
    }
}

/// Per-configuration values that determine 4 Var(u) and 4 E_J(u), averaged over the components of the family.
struct Values {
    u: Vec<Vec<f64>>, // [component][config]
    e: Vec<f64>,      // [config]
    e_half: Vec<f64>,
}
fn values(run: &Run, t: Test, f: &Frame, on: &[usize]) -> Values {
    let comp: Vec<usize> = components(t.kind).map(|c| t.level * TESTS + c).collect();
    let norm = 4.0 / (run.n as f64).powi(4) / comp.len() as f64;
    let u: Vec<Vec<f64>> = comp.iter().map(|&k| on.iter().map(|&i| apply(t, f, k, run.configs[i].x0[k])).collect()).collect();
    let energy = |i: usize, half: bool| -> f64 {
        let c = &run.configs[i];
        let mut s = 0.0;
        for z in &c.cubes {
            let x = if half { &z.half } else { &z.full };
            for &k in &comp {
                s += (apply(t, f, k, c.x0[k]) - apply(t, f, k, x[k])).powi(2) / (2.0 * z.q);
            }
        }
        norm * s / c.cubes.len() as f64
    };
    let checked = run.configs.iter().all(|c| c.cubes.iter().all(|z| !z.half.is_empty()));
    Values { u, e: on.iter().map(|&i| energy(i, false)).collect(), e_half: if checked { on.iter().map(|&i| energy(i, true)).collect() } else { vec![] } }
}
impl Values {
    /// (4 Var, 4 E) leaving out one block (or none).
    fn pair(&self, skip: Option<usize>) -> (f64, f64) {
        let n = self.e.len();
        let keep: Vec<usize> = (0..n).filter(|&i| skip != Some(i * BLOCKS / n)).collect();
        let m = keep.len() as f64;
        let var: f64 = self.u.iter().map(|u| {
            let a = keep.iter().map(|&i| u[i]).sum::<f64>() / m;
            keep.iter().map(|&i| (u[i] - a).powi(2)).sum::<f64>() / (m - 1.0)
        }).sum::<f64>() / self.u.len() as f64;
        (4.0 * var, keep.iter().map(|&i| self.e[i]).sum::<f64>() / m)
    }
    fn jackknife(&self, f: &dyn Fn((f64, f64)) -> f64) -> (f64, f64) {
        let full = f(self.pair(None));
        let v: Vec<f64> = (0..BLOCKS).map(|b| f(self.pair(Some(b)))).collect();
        let m = v.iter().sum::<f64>() / BLOCKS as f64;
        (full, ((BLOCKS - 1) as f64 / BLOCKS as f64 * v.iter().map(|x| (x - m).powi(2)).sum::<f64>()).sqrt())
    }
}

fn mean_error(v: &[f64]) -> (f64, f64) {
    let n = v.len() as f64;
    let m = v.iter().sum::<f64>() / n;
    (m, (v.iter().map(|x| (x - m).powi(2)).sum::<f64>() / (n - 1.0) / n).sqrt())
}

struct Point {
    j: f64,
    label: String,
    log_omega: (f64, f64),
    log_ratio: (f64, f64),
}

fn reduce(path: &str, kinds: &[usize]) -> Point {
    let run = read(path);
    let k = |s: &str| run.key[s].clone();
    let j = run.window as f64 / run.n as f64;
    println!("\nRUN {} beta {} n {} W {} L {} J {} configs {} cubes {} steps {} seed {}", k("group"), k("beta"), run.n, run.window, k("side"), j, run.configs.len(), k("cubes"), k("steps"), k("seed"));
    let half = run.configs.len() / 2;
    let folds: [Vec<usize>; 2] = [(0..half).collect(), (half..run.configs.len()).collect()];
    let all: Vec<usize> = (0..run.configs.len()).collect();
    let frames = [frame(&run, &folds[0]), frame(&run, &folds[1])];
    let whole = frame(&run, &all);
    // diagnostics: the resampled observable has the law of the original one; the inner chain is long enough
    let mut worst = 0.0f64;
    for t in 0..run.levels * TESTS {
        let d: Vec<f64> = run.configs.iter().map(|c| c.cubes.iter().map(|z| (z.full[t] - c.x0[t]) / z.q).sum::<f64>()).collect();
        let (m, e) = mean_error(&d);
        if e > 0.0 { worst = worst.max((m / e).abs()); }
    }
    println!("  stationarity: largest |z| of the weighted mean change over {} observables {:.2}{}", run.levels * TESTS, worst, if worst > 4.5 { "  VOID" } else { "" });
    println!("  linear tests: ratio R = E_J / Var, integrated autocorrelation of X, change of E_J from half to full inner chain");
    let mut linear = Vec::new();
    for level in 0..run.levels {
        for kind in 0..3 {
            let t = Test { level, kind, width: None };
            let v = values(&run, t, &whole, &all);
            let (r, s) = v.jackknife(&|(a, e)| (e / a).ln());
            let tau = autocorrelation(&v.u[0]);
            let growth = if v.e_half.is_empty() { "not recorded".to_string() } else {
                let d: Vec<f64> = v.e.iter().zip(&v.e_half).map(|(a, b)| a - b).collect();
                let (m, e) = mean_error(&d);
                let b = v.e.iter().sum::<f64>() / v.e.len() as f64;
                format!("{:+.4} +- {:.4}{}", m / b, e / b, if m / b > 0.05 && m > 3.0 * e { "  INNER CHAIN TOO SHORT" } else { "" })
            };
            let long = if tau > (run.configs.len() / 2 / BLOCKS) as f64 / 4.0 { "  FEWER BLOCKS NEEDED" } else { "" };
            println!("    level {level} {:8}: R = {:.5} (log error {:.4}) tau {:.2}{long} growth {growth}", KINDS[kind], r.exp(), s, tau);
            linear.push((t, r));
        }
    }
    // selection on one fold, evaluation on the other
    let mut tests = Vec::new();
    for level in 0..run.levels { for &kind in kinds { for w in 0..WIDTHS.len() { tests.push(Test { level, kind, width: Some(w) }); } } }
    let (mut lo, mut lr) = (Vec::new(), Vec::new());
    for f in 0..2 {
        let (train, eval) = (&folds[f], &folds[1 - f]);
        let omega = |(a, e): (f64, f64)| if a > THETA { (e / (a - THETA)).ln() } else { f64::INFINITY };
        let mut best = (f64::INFINITY, tests[0]);
        for &t in &tests {
            let p = values(&run, t, &frames[f], train).pair(None);
            if p.0 >= 0.6 && omega(p) < best.0 { best = (omega(p), t); }
        }
        let v = values(&run, best.1, &frames[f], eval);
        let (a, e) = v.pair(None);
        let o = v.jackknife(&omega);
        println!("  fold {f}: selected level {} {} width {}; 4 Var = {a:.4}, 4 E = {e:.4}, Omega(1/2) = {:.4} (log error {:.3})", best.1.level, KINDS[best.1.kind], WIDTHS[best.1.width.unwrap()], o.0.exp(), o.1);
        lo.push(o);
        let mut best = (f64::INFINITY, linear[0].0);
        for &(t, _) in linear.iter().filter(|x| kinds.contains(&x.0.kind)) {
            let (a, e) = values(&run, t, &frames[f], train).pair(None);
            if (e / a).ln() < best.0 { best = ((e / a).ln(), t); }
        }
        let r = values(&run, best.1, &frames[f], eval).jackknife(&|(a, e)| (e / a).ln());
        println!("          selected linear test level {} {}; R = {:.4} (log error {:.3})", best.1.level, KINDS[best.1.kind], r.0.exp(), r.1);
        lr.push(r);
    }
    // folds averaged; the errors are added linearly
    let join = |v: &[(f64, f64)]| (0.5 * (v[0].0 + v[1].0), 0.5 * (v[0].1 + v[1].1));
    let (o, r) = (join(&lo), join(&lr));
    println!("  RESULT J {} Omega(1/2) {:.4} upper limit (3 sigma) {:.4} | R {:.4} upper limit (3 sigma) {:.4}", j, o.0.exp(), (o.0 + 3.0 * o.1).exp(), r.0.exp(), (r.0 + 3.0 * r.1).exp());
    Point { j, label: format!("{} beta {} n {}", k("group"), k("beta"), run.n), log_omega: o, log_ratio: r }
}

/// Integrated autocorrelation time in units of the separation, window 5 tau.
fn autocorrelation(x: &[f64]) -> f64 {
    let n = x.len();
    let m = x.iter().sum::<f64>() / n as f64;
    let c = |t: usize| x[..n - t].iter().zip(&x[t..]).map(|(a, b)| (a - m) * (b - m)).sum::<f64>() / (n - t) as f64;
    let c0 = c(0);
    let mut tau = 0.5;
    for t in 1..n / 4 {
        tau += c(t) / c0;
        if t as f64 >= 5.0 * tau { break; }
    }
    tau
}

/// Fixture of addendum 1: two runs with equal parameters and different seeds, compared in the average plaquette and in
/// ln R of every linear family.
fn compare(a: &str, b: &str) {
    let runs = [read(a), read(b)];
    for k in ["group", "beta", "n", "window", "side", "configs", "cubes", "steps", "inner", "inner_or", "outer_or", "separation", "eps"] {
        assert_eq!(runs[0].key[k], runs[1].key[k], "the runs differ in {k}");
    }
    assert_ne!(runs[0].key["seed"], runs[1].key["seed"], "equal seeds");
    let mut worst = 0.0f64;
    let mut line = |name: String, x: [(f64, f64); 2]| {
        let z = (x[0].0 - x[1].0) / (x[0].1.powi(2) + x[1].1.powi(2)).sqrt();
        worst = worst.max(z.abs());
        println!("{name}: {:.6} +- {:.6} against {:.6} +- {:.6}, z = {z:.2}", x[0].0, x[0].1, x[1].0, x[1].1);
    };
    line("plaquette".into(), [0, 1].map(|r| {
        let p: Vec<f64> = runs[r].configs.iter().map(|c| c.plaquette).collect();
        let size = p.len() / BLOCKS;
        mean_error(&p.chunks_exact(size).map(|b| b.iter().sum::<f64>() / size as f64).collect::<Vec<_>>())
    }));
    for level in 0..runs[0].levels {
        for kind in 0..3 {
            line(format!("ln R level {level} {}", KINDS[kind]), [0, 1].map(|r| {
                let all: Vec<usize> = (0..runs[r].configs.len()).collect();
                values(&runs[r], Test { level, kind, width: None }, &frame(&runs[r], &all), &all).jackknife(&|(a, e)| (e / a).ln())
            }));
        }
    }
    println!("largest |z| {worst:.2}: {}", if worst < 4.0 { "PASS" } else { "FAIL" });
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.first().map(|s| s.as_str()) == Some("--compare") {
        return compare(&args[1], &args[2]);
    }
    // YM-NA1b: the primary class omits the center family; the secondary class is that of YM-NA1.
    let (kinds, files): (&[usize], &[String]) = if args.first().map(|s| s.as_str()) == Some("--without-center") { (&[1, 2], &args[1..]) } else { (&[0, 1, 2], &args) };
    println!("CLASS {}", kinds.iter().map(|&k| KINDS[k]).collect::<Vec<_>>().join(" "));
    let points: Vec<Point> = files.iter().map(|p| reduce(p, kinds)).collect();
    let mut groups: BTreeMap<String, Vec<&Point>> = BTreeMap::new();
    for p in &points { groups.entry(p.label.clone()).or_default().push(p); }
    for (label, mut g) in groups {
        g.sort_by(|a, b| a.j.partial_cmp(&b.j).unwrap());
        println!("\nTREND {label}: local exponents alpha = -d ln / d ln J between consecutive windows");
        for w in g.windows(2) {
            let d = (w[1].j / w[0].j).ln();
            let slope = |a: (f64, f64), b: (f64, f64)| (-(b.0 - a.0) / d, (a.1 * a.1 + b.1 * b.1).sqrt() / d);
            let (o, r) = (slope(w[0].log_omega, w[1].log_omega), slope(w[0].log_ratio, w[1].log_ratio));
            println!("  J {} to {}: alpha_Omega {:.2} +- {:.2}, alpha_R {:.2} +- {:.2}", w[0].j, w[1].j, o.0, o.1, r.0, r.1);
        }
        for a in &g {
            for b in g.iter().filter(|b| b.j == 2.0 * a.j) {
                let two = 2.0f64.ln();
                let alpha = -(b.log_ratio.0 - a.log_ratio.0) / two;
                let s = (a.log_ratio.1.powi(2) + b.log_ratio.1.powi(2)).sqrt() / two;
                let class = if alpha - 3.0 * s > 1.0 { "FALLING" } else if alpha + 3.0 * s < 1.0 { "LEVEL" } else { "UNDECIDED" };
                println!("  REGISTERED PAIR J {} and {}: alpha {alpha:.3} +- {s:.3}: {class}", a.j, b.j);
            }
        }
    }
}
