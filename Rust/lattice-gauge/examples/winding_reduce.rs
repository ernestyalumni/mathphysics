//! Design table and reduction for the registered scaling test of the center-winding condition (YM-N08).
//!
//! Usage: winding_reduce design
//!        winding_reduce report <folder>
//!
//! `design` prints the cells: for each physical size x = n a sqrt(sigma) and each n, the coupling at
//! which the comparison scale gives that size. The scale is the table used since YM-N06 (Teper,
//! hep-th/9812187, Table 10), interpolated linearly in log(a sqrt(sigma)) between neighboring
//! couplings and continued with the last slope above 2.7.
//!
//! `report` reads `<folder>/<cell>-r<replica>.tsv` written by `winding_scale` and prints, for each
//! cell and smearing level, the chain means of the opposite-slice sign correlation (averaged over
//! the three axes and all slice pairs), their equal-weight mean, the interchain standard error, the
//! two-sided 95% Student interval, the three axis means, the hot-minus-cold difference, the pooled
//! linear correlation of the unbinned winding sums and the number of ties.
use std::collections::BTreeMap;
use std::path::Path;

const SCALE: [(f64, f64); 6] = [(2.2, 0.4690), (2.3, 0.3690), (2.4, 0.2660), (2.5, 0.1881), (2.6, 0.1326), (2.7, 0.1005)];
/// The necessary threshold of the eight-sector test for a short-side cost of at most 1/45.
const THRESHOLD: f64 = 0.122;
/// Two-sided 95% Student quantiles for 1 to 11 degrees of freedom.
const STUDENT: [f64; 11] = [12.706205, 4.302653, 3.182446, 2.776445, 2.570582, 2.446912, 2.364624, 2.306004, 2.262157, 2.228139, 2.200985];
const SIZES: [usize; 4] = [4, 6, 8, 12];

fn scale(beta: f64) -> f64 {
    let mut k = 0;
    while k + 2 < SCALE.len() && beta > SCALE[k + 1].0 {
        k += 1;
    }
    let (b0, a0) = SCALE[k];
    let (b1, a1) = SCALE[k + 1];
    (a0.ln() + (beta - b0) / (b1 - b0) * (a1.ln() - a0.ln())).exp()
}

/// Coupling with a sqrt(sigma) equal to `target` (bisection; the scale decreases in beta).
fn coupling(target: f64) -> f64 {
    let (mut low, mut high) = (2.2, 2.9);
    for _ in 0..80 {
        let middle = 0.5 * (low + high);
        if scale(middle) > target { low = middle } else { high = middle }
    }
    (0.5 * (low + high) * 1e4).round() / 1e4
}

/// (cell name, n, beta, physical size) in the registered order.
fn cells() -> Vec<(String, usize, f64, f64)> {
    let anchor = 4.0 * scale(2.375);
    let mut out = Vec::new();
    for (label, size) in [("A", anchor), ("B", 1.35), ("C", 1.55)] {
        for n in SIZES {
            let beta = if label == "A" && n == 4 { 2.375 } else { coupling(size / n as f64) };
            out.push((format!("{label}{n}"), n, beta, size));
        }
    }
    // Addendum of December 3 (cells 12 to 15): two larger sizes at n = 4 and 6.
    for (label, size) in [("D", 1.65), ("E", 1.75)] {
        for n in [4usize, 6] {
            out.push((format!("{label}{n}"), n, coupling(size / n as f64), size));
        }
    }
    // Second addendum of December 3 (cells 16 to 19): the same two sizes at n = 8 and 12.
    for n in [8usize, 12] {
        for (label, size) in [("D", 1.65), ("E", 1.75)] {
            out.push((format!("{label}{n}"), n, coupling(size / n as f64), size));
        }
    }
    // Third addendum of December 4 (cells 20 to 28): three larger sizes at n = 6, 8 and 12.
    for n in [6usize, 8, 12] {
        for (label, size) in [("F", 1.90), ("G", 2.05), ("H", 2.20)] {
            out.push((format!("{label}{n}"), n, coupling(size / n as f64), size));
        }
    }
    out
}

fn mean(values: &[f64]) -> f64 {
    values.iter().sum::<f64>() / values.len() as f64
}

fn standard_error(values: &[f64]) -> f64 {
    let m = mean(values);
    let k = values.len() as f64;
    (values.iter().map(|v| (v - m) * (v - m)).sum::<f64>() / (k - 1.0) / k).sqrt()
}

struct Chain {
    replica: usize,
    /// per level: (sign correlation by axis, sum xy by axis, sum xx by axis, ties, pairs, counts by difference pattern)
    levels: BTreeMap<usize, ([f64; 3], [f64; 3], [f64; 3], u64, u64, [i64; 8])>,
    complete: bool,
}

fn read_chain(path: &Path, replica: usize) -> Option<Chain> {
    let text = std::fs::read_to_string(path).ok()?;
    let complete = text.lines().any(|line| line.starts_with("# done"));
    let mut sums: BTreeMap<usize, ([i64; 8], [f64; 3], [f64; 3], u64)> = BTreeMap::new();
    for line in text.lines() {
        if line.starts_with('#') || line.starts_with("meas") {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() != 18 {
            continue; // a partial last line of a live run
        }
        let level: usize = f[1].parse().ok()?;
        let entry = sums.entry(level).or_insert(([0; 8], [0.0; 3], [0.0; 3], 0));
        for k in 0..8 {
            entry.0[k] += f[2 + k].parse::<i64>().ok()?;
        }
        entry.3 += f[10].parse::<u64>().ok()?;
        for axis in 0..3 {
            entry.1[axis] += f[11 + axis].parse::<f64>().ok()?;
            entry.2[axis] += f[14 + axis].parse::<f64>().ok()?;
        }
    }
    let mut levels = BTreeMap::new();
    for (level, (counts, xy, xx, ties)) in sums {
        let pairs: i64 = counts.iter().sum();
        if pairs == 0 {
            return None;
        }
        let mut sign = [0.0; 3];
        for (axis, value) in sign.iter_mut().enumerate() {
            let signed: i64 = counts.iter().enumerate().map(|(k, &c)| if k & (1 << axis) != 0 { -c } else { c }).sum();
            *value = signed as f64 / pairs as f64;
        }
        levels.insert(level, (sign, xy, xx, ties, pairs as u64, counts));
    }
    Some(Chain { replica, levels, complete })
}

/// Coarse purity of the eight-sector table with difference law `counts / total`: with v_x = sqrt(p_x),
/// P_c = (1/8) sum_d (sum_x v_x v_{x xor d})^2. The full purity is at most P_c, so the short-side cost is at
/// least -log P_c. Not a registered statistic of YM-N08; the plug-in value is biased downward at finite samples.
fn coarse_purity(counts: &[i64; 8]) -> f64 {
    let total: i64 = counts.iter().sum();
    let v: Vec<f64> = counts.iter().map(|&c| (c as f64 / total as f64).sqrt()).collect();
    (0..8).map(|d| (0..8).map(|x| v[x] * v[x ^ d]).sum::<f64>().powi(2)).sum::<f64>() / 8.0
}

fn report(folder: &Path) {
    println!("threshold {THRESHOLD}; a flag needs the whole 95% Student interval above it");
    for (name, n, beta, size) in cells() {
        let chains: Vec<Chain> = (0..16).filter_map(|r| read_chain(&folder.join(format!("{name}-r{r}.tsv")), r)).collect();
        if chains.is_empty() {
            continue;
        }
        let complete = chains.iter().filter(|c| c.complete).count();
        println!("\ncell {name}: n={n} beta={beta:.4} size={size:.4}; chains found {} complete {complete}", chains.len());
        let levels: Vec<usize> = chains[0].levels.keys().copied().collect();
        for level in levels {
            let used: Vec<&Chain> = chains.iter().filter(|c| c.levels.contains_key(&level)).collect();
            let values: Vec<f64> = used.iter().map(|c| mean(&c.levels[&level].0)).collect();
            let axis: Vec<f64> = (0..3).map(|a| mean(&used.iter().map(|c| c.levels[&level].0[a]).collect::<Vec<_>>())).collect();
            let hot: Vec<f64> = used.iter().zip(&values).filter(|(c, _)| c.replica % 2 == 0).map(|(_, v)| *v).collect();
            let cold: Vec<f64> = used.iter().zip(&values).filter(|(c, _)| c.replica % 2 == 1).map(|(_, v)| *v).collect();
            let ties: u64 = used.iter().map(|c| c.levels[&level].3).sum();
            let pairs: u64 = used.iter().map(|c| c.levels[&level].4).sum();
            let xy: f64 = used.iter().map(|c| c.levels[&level].1.iter().sum::<f64>()).sum();
            let xx: f64 = used.iter().map(|c| c.levels[&level].2.iter().sum::<f64>()).sum();
            let m = mean(&values);
            let line = format!(
                "  level {level:>3}: r = {m:.6}  axes {:.6} {:.6} {:.6}  linear {:.6}  pairs {pairs} ties {ties}",
                axis[0], axis[1], axis[2], xy / xx
            );
            if values.len() < 2 || values.len() > 12 {
                println!("{line}  (interval needs 2 to 12 chains)");
                continue;
            }
            let se = standard_error(&values);
            let t = STUDENT[values.len() - 2];
            let (low, high) = (m - t * se, m + t * se);
            let difference = if hot.is_empty() || cold.is_empty() { f64::NAN } else { mean(&hot) - mean(&cold) };
            println!("{line}\n             SE {se:.6}  95% [{low:.6}, {high:.6}]  hot-cold {difference:+.6}  flag {}  below {}", low > THRESHOLD, high < THRESHOLD);
            println!("             chains {}", values.iter().map(|v| format!("{v:.6}")).collect::<Vec<_>>().join(" "));
            let purities: Vec<f64> = used.iter().map(|c| coarse_purity(&c.levels[&level].5)).collect();
            let mut pooled = [0i64; 8];
            for c in &used {
                for k in 0..8 {
                    pooled[k] += c.levels[&level].5[k];
                }
            }
            let (pm, pse, pp) = (mean(&purities), standard_error(&purities), coarse_purity(&pooled));
            println!(
                "             coarse purity (unregistered): chain mean {pm:.6} SE {pse:.6} upper 95% {:.6}; pooled {pp:.6}, -log pooled {:.6}; seed line {:.6}",
                pm + t * pse,
                -pp.ln(),
                (-1.0f64 / 45.0).exp()
            );
        }
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    match args.get(1).map(String::as_str) {
        Some("design") => {
            println!("cell\tn\tbeta\tsize\ta_sqrt_sigma\tlattice\tlevels");
            for (name, n, beta, size) in cells() {
                println!("{name}\t{n}\t{beta:.4}\t{size:.4}\t{:.5}\t{}^3x{n}\t0,{},{}", scale(beta), 2 * n, n * n / 4, n * n / 2);
            }
        }
        Some("report") if args.len() == 3 => report(Path::new(&args[2])),
        _ => panic!("usage: winding_reduce design | report <folder>"),
    }
}
