//! Registered reduction of the YM-N17 time series. Build with rustc -O.
use std::error::Error;
use std::fs;
use std::path::Path;

type Result<T> = std::result::Result<T, Box<dyn Error>>;
const BETA: &str = "1.87331";
const OBS: [&str; 4] = ["P", "absP", "P2", "P4"];

#[derive(Clone, Copy)]
struct Moments {
    n: usize,
    p2: f64,
    p4: f64,
}

impl Moments {
    fn of(data: &[f64]) -> Self {
        let mut out = Self {
            n: data.len(),
            p2: 0.0,
            p4: 0.0,
        };
        for p in data {
            let sq = p * p;
            out.p2 += sq;
            out.p4 += sq * sq;
        }
        out
    }

    fn binder(self) -> Result<f64> {
        if self.n == 0 || self.p2 <= 0.0 {
            return Err("zero sample count or second moment".into());
        }
        Ok(1.0 - self.p4 * self.n as f64 / (3.0 * self.p2 * self.p2))
    }
}

fn read(
    dir: &Path,
    phase: &str,
    side: usize,
    seed: usize,
    start: &str,
    thermal: usize,
    n: usize,
) -> Result<Vec<f64>> {
    let file = dir.join(format!("{phase}-L{side}-{start}-{seed}.txt"));
    let bytes = fs::read_to_string(&file)?;
    let mut rows = bytes.lines();
    let expected = format!("# L={side} Nt=2 beta={BETA} seed={seed} start={start} thermal={thermal} stride=4 readings={n}");
    if rows.next() != Some(expected.as_str()) {
        return Err(format!("wrong metadata: {}", file.display()).into());
    }
    let mut data = Vec::with_capacity(n);
    for row in rows {
        let mut cols = row.split_whitespace();
        let i: usize = cols.next().ok_or("missing index")?.parse()?;
        let p: f64 = cols.next().ok_or("missing P")?.parse()?;
        if cols.next().is_some() || i != data.len() + 1 || !p.is_finite() || p.abs() > 1.000001 {
            return Err(format!("invalid row in {} at {}", file.display(), data.len() + 1).into());
        }
        data.push(p);
    }
    if data.len() != n {
        return Err(format!(
            "incomplete chain: {} of {n} in {}",
            data.len(),
            file.display()
        )
        .into());
    }
    Ok(data)
}

fn autocorr(values: &[f64]) -> Option<f64> {
    let n = values.len();
    let mean = values.iter().sum::<f64>() / n as f64;
    let centered: Vec<_> = values.iter().map(|x| x - mean).collect();
    let variance = centered.iter().map(|x| x * x).sum::<f64>() / n as f64;
    if variance <= 0.0 {
        return None;
    }
    let rho = |lag: usize| -> f64 {
        let cov: f64 = centered[..n - lag]
            .iter()
            .zip(&centered[lag..])
            .map(|(a, b)| a * b)
            .sum();
        cov / (n - lag) as f64 / variance
    };
    let mut tau = 0.5;
    for upper in (2..=n / 4).step_by(2) {
        let pair = rho(upper - 1) + rho(upper);
        if pair <= 0.0 {
            return Some(tau);
        }
        tau += pair;
        if upper as f64 >= 8.0 * tau {
            return Some(tau);
        }
    }
    None
}

fn taus(data: &[f64], label: &str) -> Option<f64> {
    let mut max_tau = 0.5_f64;
    let mut closed = true;
    for (k, name) in OBS.iter().enumerate() {
        let obs: Vec<f64> = data
            .iter()
            .map(|p| match k {
                0 => *p,
                1 => p.abs(),
                2 => p * p,
                _ => (p * p) * (p * p),
            })
            .collect();
        match autocorr(&obs) {
            Some(tau) => {
                println!("tau {label} {name} {tau:.12}");
                max_tau = max_tau.max(tau);
            }
            None => {
                println!("tau {label} {name} UNCLOSED_OR_CONSTANT");
                closed = false;
            }
        }
    }
    closed.then_some(max_tau)
}

fn mean_se(v: &[f64]) -> (f64, f64) {
    let n = v.len() as f64;
    let mean = v.iter().sum::<f64>() / n;
    let se = (v.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / (n * (n - 1.0))).sqrt();
    (mean, se)
}

fn hot_cold(label: &str, hot: &[Moments], cold: &[Moments]) -> bool {
    let mut passed = true;
    for fourth in [false, true] {
        let means = |data: &[Moments]| -> Vec<f64> {
            data.iter()
                .map(|m| (if fourth { m.p4 } else { m.p2 }) / m.n as f64)
                .collect()
        };
        let (h, sh) = mean_se(&means(hot));
        let (c, sc) = mean_se(&means(cold));
        let delta = (h - c).abs();
        let limit = 4.0 * sh.hypot(sc);
        let obs = if fourth { "P4" } else { "P2" };
        println!("starts {label} {obs} hot {h:.12} se {sh:.12} cold {c:.12} se {sc:.12} delta {delta:.12} limit {limit:.12}");
        passed &= delta <= limit;
    }
    passed
}

fn pilot(dir: &Path) -> Result<()> {
    let mut by_start = Vec::new();
    let mut max_tau = 0.5_f64;
    let mut closed = true;
    for (seed, start) in [(17001601, "hot"), (17001602, "cold")] {
        let data = read(dir, "pilot", 16, seed, start, 2048, 4096)?;
        match taus(&data, &format!("L16-{start}-{seed}")) {
            Some(value) => max_tau = max_tau.max(value),
            None => closed = false,
        }
        by_start.push(data.chunks_exact(512).map(Moments::of).collect::<Vec<_>>());
    }
    let starts_ok = hot_cold("pilot-L16", &by_start[0], &by_start[1]);
    if !closed {
        println!("pilot HOLD unclosed or constant autocorrelation series");
        return Ok(());
    }
    let mut block = 32;
    while (block as f64) < 16.0 * max_tau {
        block *= 2;
    }
    println!("pilot tau_max {max_tau:.12} B {block} starts_ok {starts_ok}");
    if block > 512 || !starts_ok {
        println!("pilot HOLD");
    } else {
        println!("pilot ELIGIBLE B {block} subject_to_capacity");
    }
    Ok(())
}

fn jackknife(units: &[Moments]) -> Result<(f64, f64)> {
    let pooled = Moments {
        n: units.iter().map(|m| m.n).sum(),
        p2: units.iter().map(|m| m.p2).sum(),
        p4: units.iter().map(|m| m.p4).sum(),
    };
    let leave_one = units
        .iter()
        .map(|m| {
            Moments {
                n: pooled.n - m.n,
                p2: pooled.p2 - m.p2,
                p4: pooled.p4 - m.p4,
            }
            .binder()
        })
        .collect::<Result<Vec<_>>>()?;
    let n = units.len() as f64;
    let mean = leave_one.iter().sum::<f64>() / n;
    let variance = (n - 1.0) / n * leave_one.iter().map(|x| (x - mean).powi(2)).sum::<f64>();
    Ok((pooled.binder()?, variance.sqrt()))
}

fn production(
    dir: &Path,
    block: usize,
    phase: &str,
    seed_base: usize,
    tau_multiple: f64,
) -> Result<()> {
    let count = usize::max(4096, 32 * block);
    let mut all_inside = true;
    let mut any_disjoint = false;
    let mut all_gates = true;
    for side in [10, 16] {
        let mut hot = Vec::new();
        let mut cold = Vec::new();
        let mut chains = Vec::new();
        let mut blocks = Vec::new();
        let mut tau_ok = true;
        for j in 1..=6 {
            let start = if j % 2 == 1 { "hot" } else { "cold" };
            let seed = seed_base + 100 * side + j;
            let data = read(dir, phase, side, seed, start, count, count)?;
            let label = format!("L{side}-{start}-{seed}");
            tau_ok &= taus(&data, &label)
                .map(|t| tau_multiple * t <= block as f64)
                .unwrap_or(false);
            let m = Moments::of(&data);
            chains.push(m);
            if j % 2 == 1 {
                hot.push(m);
            } else {
                cold.push(m);
            }
            blocks.extend(data.chunks_exact(block).map(Moments::of));
        }
        let starts_ok = hot_cold(&format!("production-L{side}"), &hot, &cold);
        let (g, chain_se) = jackknife(&chains)?;
        let (_, block_se) = jackknife(&blocks)?;
        let radius = 4.04 * chain_se.max(block_se);
        let low = g - radius;
        let high = g + radius;
        println!("result L{side} g4 {g:.12} chain_se {chain_se:.12} block_se {block_se:.12} interval {low:.12} {high:.12} tau_ok {tau_ok} starts_ok {starts_ok}");
        all_gates &= tau_ok && starts_ok;
        all_inside &= low >= 0.4358 && high <= 0.4758;
        any_disjoint |= high < 0.4358 || low > 0.4758;
    }
    let verdict = if !all_gates {
        "INCONCLUSIVE"
    } else if all_inside {
        "PASS"
    } else if any_disjoint {
        "TENSION"
    } else {
        "INCONCLUSIVE"
    };
    println!("{phase} {verdict}");
    Ok(())
}

fn controls() -> Result<()> {
    let close = |a: f64, b: f64| (a - b).abs() < 1.0e-12;
    let m = Moments::of(&[0.0, 1.0, 0.0, -1.0]);
    let (estimate, se) = jackknife(&[Moments::of(&[0.0, 1.0]), Moments::of(&[1.0, 1.0])])?;
    let constant = [1.0; 16];
    let alternating: Vec<f64> = (0..16)
        .map(|i| if i % 2 == 0 { 1.0 } else { -1.0 })
        .collect();
    let (mean, group_se) = mean_se(&[1.0, 2.0, 3.0]);
    if !(close(m.binder()?, 1.0 / 3.0)
        && close(estimate, 5.0 / 9.0)
        && close(se, 1.0 / 6.0)
        && autocorr(&constant).is_none()
        && autocorr(&alternating) == Some(0.5)
        && close(mean, 2.0)
        && close(group_se, 1.0 / 3.0_f64.sqrt()))
    {
        return Err("analytic control failed".into());
    }
    println!(
        "controls PASS moments, jackknife, constant and alternating series, independent means"
    );
    Ok(())
}

fn run() -> Result<()> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    match args.as_slice() {
        [phase, dir] if phase == "pilot" => pilot(Path::new(dir)),
        [phase, dir, block] if phase == "production" => {
            let block: usize = block.parse()?;
            if ![32, 64, 128, 256, 512].contains(&block) {
                return Err("unregistered block size".into());
            }
            production(Path::new(dir), block, "production", 17100000, 8.0)
        }
        [phase, dir] if phase == "replication" => {
            production(Path::new(dir), 2048, "replication", 17830000, 16.0)
        }
        [phase] if phase == "controls" => controls(),
        _ => Err(
            "expected pilot RAW_DIR, production RAW_DIR B, replication RAW_DIR or controls".into(),
        ),
    }
}

fn main() {
    if let Err(e) = run() {
        eprintln!("INCOMPLETE_OR_INVALID: {e}");
        std::process::exit(2);
    }
}
