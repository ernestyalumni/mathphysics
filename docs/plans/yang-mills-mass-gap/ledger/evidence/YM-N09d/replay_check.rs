//! Independent checks of the YM-N09d replay (reviewer side; standard library only).
//!
//! Build: rustc -O -o replay_check replay_check.rs
//!
//!   replay_check control
//!       The exact three-state control of the registration, in exact rational arithmetic: X in {-1, 0, 2}
//!       with weights 3, 2, 1, tilt k log 2, nodes k = -2, 0, 2, joining points -2, -1, 1, 2. Prints every
//!       A_i, B_i and the product of B_i / A_i, which must equal Z(-2)/Z(2) = 3/4.
//!
//!   replay_check gate <original folder> <replay folder> <tolerance>
//!       For every file *.tsv of the replay folder (recording interval 1), the file of the same name in
//!       the original folder (interval 100) must have the same header apart from `block`, both must end
//!       with the completion marker, and the means of consecutive groups of 100 replay rows must agree
//!       with the original block values in both columns within the tolerance; the final plaquettes printed
//!       on the two completion lines must be identical. Prints, per file, the
//!       largest absolute differences, the number of blocks outside the tolerance and the first of them,
//!       and PASS or FAIL; exit status 1 if any file fails.
//!
//!   replay_check inner <manifest> <beta>
//!       A second calculation of the totals of the registered reduction (L, the plain and integrated
//!       trapezoid log contributions and the two contrasts), from the single-update files of the manifest;
//!       see `inner` below. It shares no code with the registered reducer.
//!
//!   replay_check factor <replay folder> <label> <node> <beta> <delta>
//!       A second calculation of one factor: the mean of exp(beta * delta * X) over all rows of all
//!       complete runs <label>-k<node>-r*.tsv (plain column, interval 1), pooled with equal weight per
//!       row, and its naive standard error (rows treated as independent; a lower bound in the presence
//!       of autocorrelation). For node x_i, delta = t_i - x_i gives A_i and delta = t_{i-1} - x_i gives B_i.

use std::collections::BTreeMap;
use std::fs;
use std::path::Path;

fn gcd(a: i128, b: i128) -> i128 {
    if b == 0 { a.abs() } else { gcd(b, a % b) }
}

#[derive(Clone, Copy, Debug, PartialEq)]
struct Q(i128, i128);

impl Q {
    fn new(n: i128, d: i128) -> Q {
        let g = gcd(n, d).max(1) * if d < 0 { -1 } else { 1 };
        Q(n / g, d / g)
    }
    fn add(self, o: Q) -> Q { Q::new(self.0 * o.1 + o.0 * self.1, self.1 * o.1) }
    fn mul(self, o: Q) -> Q { Q::new(self.0 * o.0, self.1 * o.1) }
    fn div(self, o: Q) -> Q { Q::new(self.0 * o.1, self.1 * o.0) }
}

/// 2^e for an integer e, as a rational.
fn pow2(e: i32) -> Q {
    if e >= 0 { Q::new(1i128 << e, 1) } else { Q::new(1, 1i128 << (-e)) }
}

fn control() {
    let states = [(-1i32, 3i128), (0, 2), (2, 1)];
    // Z(k) = sum_X w_X 2^(k X)
    let z = |k: i32| states.iter().fold(Q::new(0, 1), |s, &(x, w)| s.add(Q::new(w, 1).mul(pow2(k * x))));
    // E_k f(X) under the normalized measure at node k
    let expect = |k: i32, e: i32| {
        let num = states.iter().fold(Q::new(0, 1), |s, &(x, w)| s.add(Q::new(w, 1).mul(pow2(k * x)).mul(pow2(e * x))));
        num.div(z(k))
    };
    let nodes = [-2i32, 0, 2];
    let joins = [-2i32, -1, 1, 2]; // t_{-1}, t_0, t_1, t_2
    println!("Z(-2) = {}/{}, Z(2) = {}/{}", z(-2).0, z(-2).1, z(2).0, z(2).1);
    let mut product = Q::new(1, 1);
    for (i, &k) in nodes.iter().enumerate() {
        let a = expect(k, joins[i + 1] - k); // Z(t_i)/Z(x_i)
        let b = expect(k, joins[i] - k); // Z(t_{i-1})/Z(x_i)
        println!("node k={k:+}: A = {}/{} (Z(t)/Z(x) = {}/{}), B = {}/{}", a.0, a.1, z(joins[i + 1]).div(z(k)).0, z(joins[i + 1]).div(z(k)).1, b.0, b.1);
        product = product.mul(b.div(a));
    }
    let exact = z(-2).div(z(2));
    println!("product of B/A = {}/{}; Z(-2)/Z(2) = {}/{}; {}", product.0, product.1, exact.0, exact.1, if product == exact { "EQUAL" } else { "DIFFERENT" });
    if product != exact {
        std::process::exit(1);
    }
}

struct Run {
    header: BTreeMap<String, String>,
    rows: Vec<(f64, f64)>,
    done: bool,
    /// The final plaquette printed (six decimals) on the completion line.
    plaquette: Option<String>,
}

fn read(path: &Path) -> Option<Run> {
    let text = fs::read_to_string(path).ok()?;
    let mut header = BTreeMap::new();
    let mut rows = Vec::new();
    let mut done = false;
    let mut plaquette = None;
    for line in text.lines() {
        if line.starts_with("# done") {
            plaquette = line.split_whitespace().find_map(|f| f.strip_prefix("plaquette=")).map(str::to_string);
        }
        if let Some(rest) = line.strip_prefix("# twist_node ") {
            // sides=[12, 12, 12, 6] contains spaces: join it back before splitting on spaces
            let rest = rest.replace(", ", ",");
            for field in rest.split_whitespace() {
                if let Some((k, v)) = field.split_once('=') {
                    header.insert(k.to_string(), v.to_string());
                }
            }
        } else if line.starts_with("# done") {
            done = true;
        } else if !line.starts_with("block") && !line.starts_with('#') {
            let f: Vec<&str> = line.split('\t').collect();
            rows.push((f[1].parse().ok()?, f[2].parse().ok()?));
        }
    }
    Some(Run { header, rows, done, plaquette })
}

fn gate(original: &Path, replay: &Path, tolerance: f64) {
    let mut names: Vec<String> = fs::read_dir(replay)
        .expect("replay folder")
        .filter_map(|e| e.ok().map(|e| e.file_name().to_string_lossy().to_string()))
        .filter(|n| n.ends_with(".tsv"))
        .collect();
    names.sort();
    let mut failed = 0;
    for name in &names {
        let (o, r) = match (read(&original.join(name)), read(&replay.join(name))) {
            (Some(o), Some(r)) => (o, r),
            _ => {
                println!("{name}: FAIL (missing or unreadable original or replay)");
                failed += 1;
                continue;
            }
        };
        let mut problems = Vec::new();
        for key in ["sides", "beta", "axes", "z", "seed", "replica", "burn", "meas", "overrelax", "stack"] {
            if o.header.get(key) != r.header.get(key) {
                problems.push(format!("header {key}: {:?} vs {:?}", o.header.get(key), r.header.get(key)));
            }
        }
        if o.header.get("block").map(String::as_str) != Some("100") || r.header.get("block").map(String::as_str) != Some("1") {
            problems.push(format!("block sizes {:?} and {:?}", o.header.get("block"), r.header.get("block")));
        }
        if !o.done || !r.done {
            problems.push("completion marker missing".to_string());
        } else if o.plaquette != r.plaquette {
            problems.push(format!("final plaquette {:?} vs {:?}", o.plaquette, r.plaquette));
        }
        if r.rows.len() != 100 * o.rows.len() {
            problems.push(format!("rows {} against 100 x {}", r.rows.len(), o.rows.len()));
        }
        let (mut max_p, mut max_i, mut bad, mut first) = (0.0f64, 0.0f64, 0usize, None);
        for (b, block) in o.rows.iter().enumerate() {
            if 100 * (b + 1) > r.rows.len() {
                break;
            }
            let group = &r.rows[100 * b..100 * (b + 1)];
            let p = group.iter().map(|v| v.0).sum::<f64>() / 100.0;
            let i = group.iter().map(|v| v.1).sum::<f64>() / 100.0;
            let (dp, di) = ((p - block.0).abs(), (i - block.1).abs());
            max_p = max_p.max(dp);
            max_i = max_i.max(di);
            if dp > tolerance || di > tolerance {
                bad += 1;
                first.get_or_insert(b);
            }
        }
        let pass = problems.is_empty() && bad == 0;
        if !pass {
            failed += 1;
        }
        println!(
            "{name}: max |diff| plain {max_p:.3e}, integrated {max_i:.3e}; blocks outside {tolerance:.0e}: {bad}{}{}; {}",
            first.map(|b| format!(" (first: block {b})")).unwrap_or_default(),
            if problems.is_empty() { String::new() } else { format!("; {}", problems.join("; ")) },
            if pass { "PASS" } else { "FAIL" }
        );
    }
    println!("{} files, {} failed", names.len(), failed);
    if failed > 0 {
        std::process::exit(1);
    }
}

fn factor(folder: &Path, label: &str, node: usize, beta: f64, delta: f64) {
    let mut values = Vec::new();
    let mut runs = 0;
    for r in 0..64 {
        if let Some(run) = read(&folder.join(format!("{label}-k{node}-r{r}.tsv"))) {
            if run.done && run.header.get("block").map(String::as_str) == Some("1") {
                runs += 1;
                values.extend(run.rows.iter().map(|v| (beta * delta * v.0).exp()));
            }
        }
    }
    let n = values.len() as f64;
    let m = values.iter().sum::<f64>() / n;
    let var = values.iter().map(|v| (v - m) * (v - m)).sum::<f64>() / (n - 1.0);
    println!("{label} node {node}, {runs} runs, {} rows: E exp(beta delta X) = {m:.10} (naive se {:.3e}); log = {:+.10}", values.len(), (var / n).sqrt(), m.ln());
}

/// Second calculation of the totals of the registered reduction, from the single-update files named in
/// the manifest (rows: node replica seed fine original; only `fine` is read here). For node x_i with
/// joining points t_{-1} = x_0, t_i = (x_i + x_{i+1})/2, t_8 = x_8, and E_i the mean over all rows of
/// the four chains of node i (equal weight per row):
///   A_i = E_i exp(beta (t_i - x_i) X),  B_i = E_i exp(beta (t_{i-1} - x_i) X),  L = sum_i log B_i - log A_i,
///   P = -beta sum_i w_i E_i X (plain column), I = the same with the integrated column,
/// with trapezoid weights w on the nine nodes. Prints log A_i and log B_i per node, L, P, I, L - P, L - I.
fn inner(manifest: &Path, beta: f64) {
    let a = 0.125233408511f64;
    let x = [-a, -0.09375, -0.0625, -0.03125, 0.0, 0.03125, 0.0625, 0.09375, a];
    let mut w = [0.0f64; 9];
    for i in 0..8 {
        let h = x[i + 1] - x[i];
        w[i] += h / 2.0;
        w[i + 1] += h / 2.0;
    }
    let text = fs::read_to_string(manifest).expect("manifest");
    // per node, the rows of each replica index
    let mut by_replica: Vec<BTreeMap<usize, Vec<(f64, f64)>>> = vec![BTreeMap::new(); 9];
    let mut chains = [0usize; 9];
    for line in text.lines().filter(|l| !l.trim().is_empty()) {
        let f: Vec<&str> = line.split_whitespace().collect();
        let node: usize = f[0].parse().unwrap();
        let replica: usize = f[1].parse().unwrap();
        let run = read(Path::new(f[3])).expect("fine file");
        assert!(run.done && run.header.get("block").map(String::as_str) == Some("1") && run.rows.len() == 150_000, "fine file {}", f[3]);
        by_replica[node].insert(replica, run.rows.clone());
        chains[node] += 1;
    }
    // (L, P, I) from the rows of all replicas except `skip`
    let totals = |skip: Option<usize>| -> (f64, f64, f64) {
        let (mut l, mut p, mut q) = (0.0f64, 0.0f64, 0.0f64);
        for i in 0..9 {
            let rows: Vec<(f64, f64)> = by_replica[i].iter().filter(|(r, _)| Some(**r) != skip).flat_map(|(_, v)| v.iter().copied()).collect();
            let n = rows.len() as f64;
            let right = if i < 8 { (x[i] + x[i + 1]) / 2.0 } else { x[8] };
            let left = if i > 0 { (x[i - 1] + x[i]) / 2.0 } else { x[0] };
            let a = rows.iter().map(|v| (beta * (right - x[i]) * v.0).exp()).sum::<f64>() / n;
            let b = rows.iter().map(|v| (beta * (left - x[i]) * v.0).exp()).sum::<f64>() / n;
            l += b.ln() - a.ln();
            p += -beta * w[i] * rows.iter().map(|v| v.0).sum::<f64>() / n;
            q += -beta * w[i] * rows.iter().map(|v| v.1).sum::<f64>() / n;
        }
        (l, p, q)
    };
    let nodes: Vec<Vec<(f64, f64)>> = by_replica.iter().map(|m| m.values().flat_map(|v| v.iter().copied()).collect()).collect();
    let (mut l, mut p, mut q) = (0.0f64, 0.0f64, 0.0f64);
    println!("node        x   chains      rows        log A_i        log B_i      E X (plain)  E X (integrated)");
    for i in 0..9 {
        let rows = &nodes[i];
        let n = rows.len() as f64;
        let right = if i < 8 { (x[i] + x[i + 1]) / 2.0 } else { x[8] };
        let left = if i > 0 { (x[i - 1] + x[i]) / 2.0 } else { x[0] };
        let log_a = (rows.iter().map(|v| (beta * (right - x[i]) * v.0).exp()).sum::<f64>() / n).ln();
        let log_b = (rows.iter().map(|v| (beta * (left - x[i]) * v.0).exp()).sum::<f64>() / n).ln();
        let mean_p = rows.iter().map(|v| v.0).sum::<f64>() / n;
        let mean_q = rows.iter().map(|v| v.1).sum::<f64>() / n;
        println!("{i:>4} {:+.6} {:>6} {:>9} {log_a:+.10} {log_b:+.10} {mean_p:+.8} {mean_q:+.8}", x[i], chains[i], rows.len());
        l += log_b - log_a;
        p += -beta * w[i] * mean_p;
        q += -beta * w[i] * mean_q;
    }
    println!("L = log Z(x_0)/Z(x_8) = {l:+.10}");
    println!("plain trapezoid P = {p:+.10}; integrated trapezoid I = {q:+.10}");
    println!("L - P = {:+.10}; L - I = {:+.10}", l - p, l - q);
    // Delete-one-replica jackknife over the replica indices present at every node.
    let replicas: Vec<usize> = by_replica[0].keys().copied().filter(|r| by_replica.iter().all(|m| m.contains_key(r))).collect();
    let g = replicas.len() as f64;
    let leave: Vec<(f64, f64, f64)> = replicas.iter().map(|r| totals(Some(*r))).collect();
    let jack = |f: &dyn Fn(&(f64, f64, f64)) -> f64| {
        let vals: Vec<f64> = leave.iter().map(f).collect();
        let m = vals.iter().sum::<f64>() / g;
        ((g - 1.0) / g * vals.iter().map(|v| (v - m) * (v - m)).sum::<f64>()).sqrt()
    };
    println!(
        "delete-one-replica jackknife ({} groups): se(L) = {:.10}; se(L - P) = {:.10}; se(L - I) = {:.10}",
        replicas.len(),
        jack(&|t| t.0),
        jack(&|t| t.0 - t.1),
        jack(&|t| t.0 - t.2)
    );
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    match a.get(1).map(String::as_str) {
        Some("control") => control(),
        Some("inner") if a.len() == 4 => inner(Path::new(&a[2]), a[3].parse().unwrap()),
        Some("gate") if a.len() == 5 => gate(Path::new(&a[2]), Path::new(&a[3]), a[4].parse().unwrap()),
        Some("factor") if a.len() == 7 => factor(Path::new(&a[2]), &a[3], a[4].parse().unwrap(), a[5].parse().unwrap(), a[6].parse().unwrap()),
        _ => {
            eprintln!("usage: replay_check control | gate <original> <replay> <tolerance> | factor <replay> <label> <node> <beta> <delta> | inner <manifest> <beta>");
            std::process::exit(2);
        }
    }
}
