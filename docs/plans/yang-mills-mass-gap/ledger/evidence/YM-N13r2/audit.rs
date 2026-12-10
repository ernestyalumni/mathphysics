// Blind stage-2 replay. Grid, pooling and autocorrelation from the standalone YM-N13r audit.
use std::collections::{BTreeMap, BTreeSet};
use std::{env, fs, path::Path};
const BETA: f64 = 2.2841;
const N: usize = 8750;
const CUT: f64 = 0.02222;
const REPS: [usize; 4] = [0, 1, 2, 3];
type Run = [Vec<f64>; 2];
type Node = Vec<Run>;

#[derive(Clone, Copy, Default)]
struct Estimate {
    value: f64,
    se: f64,
}
#[derive(Clone, Copy, Default)]
struct Stats {
    mean: Estimate,
    tau: f64,
}
#[derive(Clone, Copy)]
struct Point {
    z: f64,
    w: f64,
}
fn mean(v: &[f64]) -> f64 {
    v.iter().sum::<f64>() / v.len() as f64
}
fn ss(v: &[f64], center: f64) -> f64 {
    v.iter().map(|x| (x - center).powi(2)).sum()
}

fn legendre6(x: f64) -> (f64, f64) {
    // Explicit P6 and derivative. The three positive roots are bracketed separately.
    let y = x * x;
    (
        ((231. * y - 315.) * y * y + 105. * y - 5.) / 16.,
        x * ((1386. * y - 1260.) * y + 210.) / 16.,
    )
}
fn rule() -> Vec<Point> {
    let mut grid = Vec::new();
    for (mut a, mut b) in [(0., 0.4), (0.5, 0.8), (0.85, 1.)] {
        for _ in 0..60 {
            let m = (a + b) * 0.5;
            if legendre6(a).0 * legendre6(m).0 <= 0. {
                b = m
            } else {
                a = m
            }
        }
        let root = (a + b) * 0.5;
        let w = 2. / ((1. - root * root) * legendre6(root).1.powi(2));
        for x in [-root, root] {
            for (lo, hi) in [(0., 0.25), (0.25, 1.)] {
                let z = lo + 0.5 * (hi - lo) * (1. + x);
                for sign in [-1., 1.] {
                    grid.push(Point {
                        z: sign * z,
                        w: 0.5 * (hi - lo) * w,
                    });
                }
            }
        }
    }
    grid.sort_by(|p, q| p.z.total_cmp(&q.z));
    for d in 0..=11 {
        let exact = if d % 2 == 0 {
            2. / f64::from(d + 1)
        } else {
            0.
        };
        assert!((grid.iter().map(|p| p.w * p.z.powi(d)).sum::<f64>() - exact).abs() < 1e-13);
    }
    grid
}

fn integrated_time(v: &[f64]) -> f64 {
    let m = mean(v);
    let var = ss(v, m) / v.len() as f64;
    let mut tau = 0.5;
    if var > 0. {
        for lag in 1..v.len() {
            let cov = v[lag..]
                .iter()
                .zip(v)
                .map(|(a, b)| (a - m) * (b - m))
                .sum::<f64>()
                / (v.len() - lag) as f64;
            tau += cov / var;
            if lag as f64 >= 6. * tau {
                break;
            }
        }
    }
    tau.max(0.5)
}

fn pooled(node: &Node, col: usize, reps: &[usize], start: usize, end: usize) -> Stats {
    let series: Vec<_> = reps.iter().map(|&r| &node[r][col][start..end]).collect();
    let count = ((end - start) * reps.len()) as f64;
    let m = series.iter().map(|v| mean(v)).sum::<f64>() / reps.len() as f64;
    let squares = series.iter().map(|v| ss(v, m)).sum::<f64>();
    let tau = series
        .iter()
        .map(|v| integrated_time(v))
        .fold(0.5, f64::max);
    Stats {
        mean: Estimate {
            value: m,
            se: (2. * tau * squares / (count * (count - 1.))).sqrt(),
        },
        tau,
    }
}
fn integral(grid: &[Point], values: impl Iterator<Item = Estimate>) -> Estimate {
    let mut value = 0.;
    let mut variance = 0.;
    for (node, v) in grid.iter().zip(values) {
        value -= BETA * node.w * v.value;
        variance += (BETA * node.w * v.se).powi(2);
    }
    Estimate {
        value,
        se: variance.sqrt(),
    }
}
#[link(name = "m")]
extern "C" {
    fn erfc(x: f64) -> f64;
}
fn normal_upper(z: f64) -> f64 {
    0.5 * unsafe { erfc(z / std::f64::consts::SQRT_2) }
}

const LABELS: [&str; 3] = ["H6-a0", "H6-a01", "H6-a012"];
const AXES: [&str; 3] = ["0", "01", "012"];
const ESTIMATORS: [&str; 2] = ["plain", "integrated"];
const TARGETS: [f64; 3] = [0.00084, 0.00163, 0.00237];
const MULT: [f64; 3] = [3., 3., 1.];
const Z95: f64 = 1.96;

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct Slot {
    label: usize,
    node: usize,
    replica: usize,
}
impl Slot {
    fn name(self) -> String {
        format!(
            "{}-k{}-r{}.tsv",
            LABELS[self.label], self.node, self.replica
        )
    }
    fn seed(self) -> usize {
        150_000_000 + 10_000 * (self.label + 1) + 100 * self.node + self.replica
    }
}
fn all_slots() -> impl Iterator<Item = Slot> {
    (0..3).flat_map(|label| {
        (0..24).flat_map(move |node| {
            REPS.map(|replica| Slot {
                label,
                node,
                replica,
            })
        })
    })
}

fn finite(s: &str) -> Option<f64> {
    s.parse::<f64>().ok().filter(|v| v.is_finite())
}

#[derive(Default)]
struct Failures {
    slots: BTreeSet<Slot>,
    labels: [bool; 3],
}
impl Failures {
    fn slot(&mut self, slot: Slot, reason: &str) {
        eprintln!("{}: {reason}", slot.name());
        self.slots.insert(slot);
        self.labels[slot.label] = true;
    }
    fn unknown(&mut self, label: Option<usize>, reason: &str) {
        eprintln!("{reason}");
        match label {
            Some(k) => self.labels[k] = true,
            None => self.labels.fill(true),
        }
    }
}
fn check_seed(
    seen: &mut BTreeMap<usize, Slot>,
    seed: usize,
    slot: Slot,
    errors: &mut Failures,
    source: &str,
) {
    if let Some(other) = seen.insert(seed, slot) {
        let msg = format!("duplicate {source} seed {seed}");
        errors.slot(slot, &msg);
        errors.slot(other, &msg);
    }
}

fn jobs(paths: &[String], grid: &[Point], errors: &mut Failures) -> BTreeMap<Slot, f64> {
    let mut result = BTreeMap::new();
    let mut seeds = BTreeMap::new();
    for (group, path) in paths.iter().enumerate() {
        let list = fs::read_to_string(path).expect("read designated job list");
        println!("validation.jobs.group{group}={}", list.lines().count());
        for (line, row) in list.lines().enumerate() {
            let f: Vec<_> = row.split_whitespace().collect();
            let label = LABELS.iter().position(|v| Some(v) == f.get(2));
            let node = f
                .get(6)
                .and_then(|v| v.parse::<usize>().ok())
                .filter(|&j| j < 24);
            let replica = f
                .get(9)
                .and_then(|v| v.parse::<usize>().ok())
                .filter(|&r| r < 4);
            let (Some(k), Some(j), Some(r)) = (label, node, replica) else {
                errors.unknown(
                    label,
                    &format!("unregistered slot in job list {group} line {}", line + 1),
                );
                continue;
            };
            let slot = Slot {
                label: k,
                node: j,
                replica: r,
            };
            let Some(z) = finite(f[7]) else {
                errors.slot(slot, "invalid job z");
                continue;
            };
            let seed = f[8].parse::<usize>().ok();
            if let Some(seed) = seed {
                check_seed(&mut seeds, seed, slot, errors, "job");
            }
            if result.insert(slot, z).is_some() {
                errors.slot(slot, "repeated job slot");
            }
            if f.len() != 10
                || r / 2 != group
                || f[..2] != ["3000", "875000"]
                || f[3] != "6"
                || finite(f[4]) != Some(BETA)
                || f[5] != AXES[k]
                || seed != Some(slot.seed())
                || (z - grid[j].z).abs() > 0.5001e-12
            {
                errors.slot(slot, "job disagrees with registration");
            }
        }
    }
    println!("validation.jobs.distinct_seeds={}", seeds.len());
    result
}

fn read_run(text: &str, slot: Slot, job_z: f64) -> Result<Run, String> {
    let mut lines = text.lines();
    let head = lines
        .next()
        .and_then(|v| v.strip_prefix("# twist_node sides=[12, 12, 12, 6] "))
        .ok_or("missing header or incorrect lattice sides")?;
    let pairs: Vec<_> = head
        .split_whitespace()
        .map(|v| v.split_once('=').ok_or("bad header field"))
        .collect::<Result<_, _>>()?;
    let fields: BTreeMap<_, _> = pairs.iter().copied().collect();
    if pairs.len() != 10 || fields.len() != 10 {
        return Err("incorrect header field count or repeated field".into());
    }
    for (key, expected) in [
        ("burn", "3000"),
        ("meas", "875000"),
        ("block", "100"),
        ("overrelax", "1"),
        ("axes", AXES[slot.label]),
    ] {
        if fields.get(key) != Some(&expected) {
            return Err(format!("header {key}"));
        }
    }
    for (key, expected) in [
        ("seed", slot.seed()),
        ("replica", slot.replica),
        ("stack", 144 * (1 + slot.label)),
    ] {
        if fields.get(key).and_then(|s| s.parse::<usize>().ok()) != Some(expected) {
            return Err(format!("header {key}"));
        }
    }
    if fields.get("z").and_then(|s| finite(s)) != Some(job_z)
        || fields.get("beta").and_then(|s| finite(s)) != Some(BETA)
    {
        return Err("header z or beta".into());
    }
    if lines.next() != Some("block\tplain\tintegrated") {
        return Err("block column names".into());
    }
    let mut run = [Vec::with_capacity(N), Vec::with_capacity(N)];
    for i in 0..N {
        let mut f = lines
            .next()
            .ok_or_else(|| format!("missing row {i}"))?
            .split_whitespace();
        if f.next().and_then(|s| s.parse::<usize>().ok()) != Some(i) {
            return Err(format!("row {i} index"));
        }
        for column in &mut run {
            column.push(
                f.next()
                    .and_then(finite)
                    .ok_or_else(|| format!("row {i} missing or nonfinite observation"))?,
            );
        }
        if f.next().is_some() {
            return Err(format!("row {i} extra field"));
        }
    }
    let mut end = lines
        .next()
        .ok_or("missing completion marker")?
        .split_whitespace();
    if end.next() != Some("#") || end.next() != Some("done") {
        return Err("missing terminal completion marker".into());
    }
    for key in ["seconds=", "plaquette="] {
        if end
            .next()
            .and_then(|s| s.strip_prefix(key))
            .and_then(finite)
            .is_none()
        {
            return Err(format!("completion record {key}"));
        }
    }
    if end.next().is_some() || lines.next().is_some() {
        return Err("trailing content".into());
    }
    Ok(run)
}

fn load(dir: &Path, lists: &[String], grid: &[Point]) -> ([Vec<Node>; 3], [bool; 3]) {
    let mut errors = Failures::default();
    let jobs = jobs(lists, grid, &mut errors);
    let expected: BTreeSet<_> = all_slots().map(Slot::name).collect();
    let mut count = 0;
    for e in fs::read_dir(dir).expect("read input inventory") {
        let file = e.expect("inventory entry").file_name();
        let name = file.to_string_lossy();
        count += 1;
        if !expected.contains(name.as_ref()) {
            let label = LABELS
                .iter()
                .position(|v| name.split("-k").next() == Some(*v));
            errors.unknown(label, &format!("unexpected input filename {name}"));
        }
    }
    println!("validation.inventory={count}");
    let mut seeds = BTreeMap::new();
    let mut runs = BTreeMap::new();
    for slot in all_slots() {
        let Some(z) = jobs.get(&slot) else {
            errors.slot(slot, "missing job");
            continue;
        };
        let Ok(raw) = fs::read_to_string(dir.join(slot.name())) else {
            errors.slot(slot, "missing or unreadable file");
            continue;
        };
        if let Some(seed) = raw
            .lines()
            .next()
            .into_iter()
            .flat_map(str::split_whitespace)
            .find_map(|s| s.strip_prefix("seed="))
            .and_then(|s| s.parse::<usize>().ok())
        {
            check_seed(&mut seeds, seed, slot, &mut errors, "header");
        }
        match read_run(&raw, slot, *z) {
            Ok(run) => {
                runs.insert(slot, run);
            }
            Err(why) => errors.slot(slot, &why),
        }
    }
    let mut data: [Vec<Node>; 3] = std::array::from_fn(|_| (0..24).map(|_| Vec::new()).collect());
    let mut valid = [0usize; 3];
    for (slot, run) in runs {
        if !errors.slots.contains(&slot) {
            data[slot.label][slot.node].push(run);
            valid[slot.label] += 1;
        }
    }
    println!("validation.headers.distinct_seeds={}", seeds.len());
    let total: usize = valid.iter().sum();
    println!("validation.valid_files={total}");
    println!("validation.block_rows={}", total * N);
    println!("validation.terminal_markers={total}");
    for k in 0..3 {
        let label = LABELS[k];
        println!("validation.{label}.valid_files={}", valid[k]);
        let status = if errors.labels[k] {
            "incomplete"
        } else {
            "complete"
        };
        println!("validation.{label}.status={status}");
        if !errors.labels[k] {
            assert!(data[k].iter().all(|node| node.len() == 4));
        }
    }
    (data, errors.labels.map(|invalid| !invalid))
}

fn number(name: &str, value: f64) {
    assert!(value.is_finite(), "nonfinite output {name}");
    println!("{name}={value:.17e}");
}
fn estimate(name: &str, e: Estimate) {
    number(name, e.value);
    number(&format!("{name}.se"), e.se);
}
fn interval(name: &str, e: Estimate) -> (f64, f64) {
    estimate(name, e);
    let lo = e.value - Z95 * e.se;
    let hi = e.value + Z95 * e.se;
    number(&format!("{name}.lo"), lo);
    number(&format!("{name}.hi"), hi);
    (lo, hi)
}
fn below_interval(lo: f64, hi: f64, cut: f64) -> &'static str {
    if hi <= cut {
        "satisfied"
    } else if lo > cut {
        "violated"
    } else {
        "undecided"
    }
}
fn chi12_tail(q: f64) -> f64 {
    // Upper tail of chi-square with 12 degrees of freedom.
    let x = q / 2.;
    let mut term = (-x).exp();
    let mut sum = term;
    for j in 1..6 {
        term *= x / f64::from(j);
        sum += term;
    }
    sum
}
fn difference(a: Estimate, b: Estimate) -> Estimate {
    Estimate {
        value: a.value - b.value,
        se: a.se.hypot(b.se),
    }
}
fn split(name: &str, a: Estimate, b: Estimate) {
    estimate(&format!("{name}.first"), a);
    estimate(&format!("{name}.second"), b);
    let d = difference(a, b);
    estimate(&format!("{name}.difference"), d);
    number(&format!("{name}.pull"), d.value / d.se);
}
fn trap_weights(grid: &[Point]) -> Vec<f64> {
    let z = &grid[12..];
    let mut w = vec![0.; 12];
    w[0] = z[0].z;
    w[11] = 1. - z[11].z;
    for i in 0..11 {
        let half_gap = (z[i + 1].z - z[i].z) / 2.;
        w[i] += half_gap;
        w[i + 1] += half_gap;
    }
    assert!((w.iter().sum::<f64>() - 1.).abs() < 1e-14);
    w
}

fn parity_and_quadrature(name: &str, grid: &[Point], stats: &[Stats]) -> Estimate {
    let trap = trap_weights(grid);
    let mut chi = 0.;
    let mut quad = [Estimate::default(); 2];
    for i in 0..12 {
        let pos = stats[12 + i].mean;
        let neg = stats[11 - i].mean;
        let even_sum = Estimate {
            value: pos.value + neg.value,
            se: pos.se.hypot(neg.se),
        };
        let key = format!("{name}.mirror.{i:02}");
        estimate(&format!("{key}.sum"), even_sum);
        let pull = even_sum.value / even_sum.se;
        number(&format!("{key}.pull"), pull);
        chi += pull * pull;
        for (q, weight) in quad.iter_mut().zip([trap[i], trap[i] - grid[12 + i].w]) {
            q.value -= BETA * weight * even_sum.value;
            q.se = q.se.hypot(BETA * weight * even_sum.se);
        }
    }
    number(&format!("{name}.oddness.chi2"), chi);
    number(&format!("{name}.oddness.p"), chi12_tail(chi));
    estimate(&format!("{name}.trapezoid.log_r"), quad[0]);
    estimate(&format!("{name}.trapezoid.difference"), quad[1]);
    number(
        &format!("{name}.trapezoid.pull"),
        quad[1].value / quad[1].se,
    );
    quad[0]
}

fn deficit_decisions(name: &str, log: Estimate, cuts: [f64; 2], complete: bool) {
    estimate(&format!("{name}.log_r"), log);
    let r = log.value.exp();
    let se = r * log.se;
    interval(&format!("{name}.r"), Estimate { value: r, se });
    let (lo, hi) = interval(&format!("{name}.deficit"), Estimate { value: 1. - r, se });
    for (which, cut) in ["written", "algebraic"].iter().zip(cuts) {
        let verdict = if complete {
            below_interval(lo, hi, cut)
        } else {
            "partial"
        };
        println!("{name}.decision.{which}={verdict}");
    }
}

fn reduce(
    k: usize,
    col: usize,
    grid: &[Point],
    nodes: &[Node],
    cuts: [f64; 2],
    complete: bool,
) -> (Estimate, Estimate) {
    let name = format!("{}.{}", ESTIMATORS[col], LABELS[k]);
    let stats: Vec<_> = nodes
        .iter()
        .map(|node| pooled(node, col, &REPS, 0, N))
        .collect();
    for (j, s) in stats.iter().enumerate() {
        let key = format!("{name}.node.{j:02}");
        estimate(&format!("{key}.mean"), s.mean);
        number(&format!("{key}.tau"), s.tau);
    }
    number(
        &format!("{name}.tau_max"),
        stats.iter().map(|s| s.tau).fold(0.5, f64::max),
    );
    let full = integral(grid, stats.iter().map(|s| s.mean));
    deficit_decisions(&name, full, cuts, complete);
    let trap = parity_and_quadrature(&name, grid, &stats);
    let subset = |reps: &[usize], begin, end| {
        integral(
            grid,
            nodes
                .iter()
                .map(|node| pooled(node, col, reps, begin, end).mean),
        )
    };
    for (test, a, b) in [
        ("machine", subset(&[0, 1], 0, N), subset(&[2, 3], 0, N)),
        ("start", subset(&[0, 2], 0, N), subset(&[1, 3], 0, N)),
        ("half", subset(&REPS, 0, N / 2), subset(&REPS, N / 2, N)),
    ] {
        split(&format!("{name}.split.{test}"), a, b);
    }
    for (j, node) in nodes.iter().enumerate() {
        for r in REPS {
            let a = pooled(node, col, &[r], 0, N / 2).mean;
            let b = pooled(node, col, &[r], N / 2, N).mean;
            let d = difference(a, b);
            number(
                &format!("{name}.half.node{j:02}.rep{r}.pull"),
                d.value / d.se,
            );
        }
    }
    (full, trap)
}

fn u(logs: [f64; 3]) -> f64 {
    (1. + logs
        .iter()
        .zip(MULT)
        .map(|(l, m)| m * (2. * l).exp())
        .sum::<f64>())
        / 8.
}
fn u_estimate(logs: [Estimate; 3]) -> Estimate {
    let variance = logs
        .iter()
        .zip(MULT)
        .map(|(l, m)| (m / 4. * (2. * l.value).exp() * l.se).powi(2))
        .sum::<f64>();
    Estimate {
        value: u(logs.map(|l| l.value)),
        se: variance.sqrt(),
    }
}
const BATCH: usize = 625;
fn jackknife_u(logs: [f64; 3], col: usize, grid: &[Point], data: &[Vec<Node>; 3]) -> f64 {
    let mut variance = 0.;
    for (k, label) in data.iter().enumerate() {
        for (p, node) in grid.iter().zip(label) {
            for run in node {
                let series = &run[col];
                let center = mean(series);
                let groups = series.len() / BATCH;
                let reduced: Vec<_> = series
                    .chunks_exact(BATCH)
                    .map(|batch| {
                        // Deleting a batch shifts this one chain mean by (center - batch)/(groups-1).
                        let mut deleted = logs;
                        deleted[k] -=
                            BETA * p.w / 4. * (center - mean(batch)) / (groups - 1) as f64;
                        u(deleted)
                    })
                    .collect();
                variance += (groups - 1) as f64 / groups as f64 * ss(&reduced, mean(&reduced));
            }
        }
    }
    variance.sqrt()
}
fn paired_log_difference_se(nodes: &[Node], grid: &[Point]) -> f64 {
    let mut variance = 0.;
    for (node, p) in nodes.iter().zip(grid) {
        for run in node {
            let diff: Vec<_> = run[0]
                .chunks_exact(BATCH)
                .zip(run[1].chunks_exact(BATCH))
                .map(|(a, b)| mean(a) - mean(b))
                .collect();
            let n = diff.len();
            variance += (BETA * p.w / 4.).powi(2) * ss(&diff, mean(&diff)) / (n * (n - 1)) as f64;
        }
    }
    variance.sqrt()
}

fn main() {
    let args: Vec<_> = env::args().skip(1).collect();
    assert_eq!(args.len(), 3, "usage: audit INPUT_DIR JOBS_01 JOBS_23");
    let grid = rule();
    for (j, p) in grid.iter().enumerate() {
        number(&format!("grid.{j:02}.z"), p.z);
        number(&format!("grid.{j:02}.weight"), p.w);
    }
    let (data, accepted) = load(Path::new(&args[0]), &args[1..], &grid);
    let complete = accepted.iter().all(|ok| *ok);
    let threshold = (-1.0_f64 / 45.).exp();
    let cuts = [CUT, 1. - (2. * threshold - 1.).sqrt()];
    number("threshold.U", threshold);
    number("threshold.deficit.written", cuts[0]);
    number("threshold.deficit.algebraic", cuts[1]);
    let mut logs = [[Estimate::default(); 3]; 2];
    let mut traps = logs;
    for k in 0..3 {
        if !accepted[k] {
            for est in ESTIMATORS {
                println!("{est}.{}.decision=incomplete", LABELS[k]);
            }
            continue;
        }
        for col in 0..2 {
            (logs[col][k], traps[col][k]) = reduce(k, col, &grid, &data[k], cuts, complete);
        }
        let label = LABELS[k];
        let plain = logs[0][k];
        let primary = logs[1][k];
        let diff = plain.value - primary.value;
        let paired = paired_log_difference_se(&data[k], &grid);
        estimate(
            &format!("paired.{label}.difference"),
            Estimate {
                value: diff,
                se: paired,
            },
        );
        number(&format!("paired.{label}.pull"), diff / paired);
        for (prediction, distance, limit) in [
            (3, diff.abs(), 3. * primary.se.max(plain.se)),
            (
                4,
                (-primary.value - TARGETS[k]).abs(),
                0.002 + 2. * primary.se,
            ),
        ] {
            let key = format!("prediction.{prediction}.{label}");
            number(&format!("{key}.distance"), distance);
            number(&format!("{key}.limit"), limit);
            if complete {
                let holds = if prediction == 3 {
                    distance < limit
                } else {
                    distance <= limit
                };
                println!("{key}.holds={holds}");
            }
        }
    }
    if !complete {
        println!("decision.stage2=incomplete");
        std::process::exit(2);
    }
    println!("decision.stage2=complete");
    for (col, name) in ESTIMATORS.iter().enumerate() {
        let log = logs[col];
        let values = log.map(|l| l.value);
        let combined = u_estimate(log);
        let (lo, hi) = interval(&format!("{name}.U"), combined);
        let decision = if lo >= threshold {
            "satisfied"
        } else if hi < threshold {
            "violated"
        } else {
            "undecided"
        };
        println!("{name}.U.decision={decision}");
        let z = (combined.value - threshold) / combined.se;
        number(&format!("{name}.U.z_above_threshold"), z);
        number(&format!("{name}.U.p_below"), normal_upper(z));
        number(
            &format!("{name}.U.jackknife_se"),
            jackknife_u(values, col, &grid, &data),
        );
        number(
            &format!("{name}.U.constrained_mle"),
            u(values.map(|l| l.min(0.))),
        );
        estimate(&format!("{name}.U.trapezoid"), u_estimate(traps[col]));
    }
}
