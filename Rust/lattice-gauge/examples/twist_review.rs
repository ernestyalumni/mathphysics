//! Independent YM-N09 reduction of the registered complete labels.
//! Run with `twist_review <result-folder>`. Errors use contiguous batch means
//! within each run, with variances combined across independent runs and nodes.

use std::{error::Error, fs, path::Path};

const RULE: [(f64, f64); 6] = [
    (0.125_233_408_511_469_2, 0.249_147_045_813_402_8),
    (0.367_831_498_998_180_2, 0.233_492_536_538_354_8),
    (0.587_317_954_286_617_5, 0.203_167_426_723_065_9),
    (0.769_902_674_194_304_7, 0.160_078_328_543_346_2),
    (0.904_117_256_370_474_9, 0.106_939_325_995_318_4),
    (0.981_560_634_246_719_2, 0.047_175_336_386_511_8),
];

// Label, schedule cell index, beta, retained blocks per run, burn-in updates.
const CELLS: [(&str, u64, f64, usize, usize); 10] = [
    ("B4-a0", 0, 2.3273, 400, 5000),
    ("B4-a01", 0, 2.3273, 800, 5000),
    ("B4-a012", 0, 2.3273, 1200, 5000),
    ("B6-a0", 8, 2.4483, 1000, 3000),
    ("C4-a0", 1, 2.2796, 1000, 5000),
    ("C4-a01", 1, 2.2796, 2000, 5000),
    ("C4-a012", 1, 2.2796, 3000, 5000),
    ("C6-a0", 4, 2.4084, 2600, 3000),
    ("D4-a0", 2, 2.2535, 2400, 5000),
    ("E4-a0", 3, 2.2290, 6000, 5000),
];

type Block = [f64; 3]; // Plain, integrated, and paired plain-minus-integrated.

fn read_series(text: &str) -> Result<Vec<Block>, Box<dyn Error>> {
    let mut lines = text.lines();
    lines.next().ok_or("missing metadata")?;
    if lines.next() != Some("block\tplain\tintegrated") {
        return Err("unexpected column headers".into());
    }
    if !lines
        .next_back()
        .is_some_and(|line| line.starts_with("# done "))
    {
        return Err("run lacks final completion record".into());
    }
    lines
        .enumerate()
        .map(|(index, line)| {
            let fields: Vec<_> = line.split('\t').collect();
            let [block, plain, integrated] = fields.as_slice() else {
                return Err("unexpected block row".into());
            };
            let plain: f64 = plain.parse()?;
            let integrated: f64 = integrated.parse()?;
            if block.parse::<usize>()? != index || !plain.is_finite() || !integrated.is_finite() {
                return Err("invalid block index or value".into());
            }
            Ok([plain, integrated, plain - integrated])
        })
        .collect()
}

#[derive(Clone, Copy, Default)]
struct Estimate {
    mean: f64,
    variance: f64,
}

impl Estimate {
    fn add_scaled(&mut self, scale: f64, other: Self) {
        self.mean += scale * other.mean;
        self.variance += scale.powi(2) * other.variance;
    }

    fn error(self) -> f64 {
        self.variance.sqrt()
    }

    fn z_score(self) -> f64 {
        self.mean / self.error()
    }
}

fn batch_estimates(series: &[Block], size: usize) -> [Estimate; 3] {
    assert_eq!(series.len() % size, 0);
    let count = series.len() / size;
    assert!(count > 1);
    std::array::from_fn(|column| {
        let means: Vec<_> = series
            .chunks_exact(size)
            .map(|bin| bin.iter().map(|row| row[column]).sum::<f64>() / size as f64)
            .collect();
        let mean = means.iter().sum::<f64>() / count as f64;
        let variance =
            means.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / ((count - 1) * count) as f64;
        Estimate { mean, variance }
    })
}

fn reduce(data: &Path, cell: (&str, u64, f64, usize, usize)) -> Result<(), Box<dyn Error>> {
    let (label, cell_index, beta, blocks, burn) = cell;
    let axes = label.split_once("-a").ok_or("missing axes")?.1;
    let n = if label.as_bytes()[1] == b'4' { 4 } else { 6 };
    let mut pooled = [Estimate::default(); 3];
    let mut sensitivity = [Estimate::default(); 2];
    let mut replicas = [Estimate::default(); 2];
    let mut time_split = [Estimate::default(); 2];
    let mut replica_max: f64 = 0.0;
    let mut time_max: f64 = 0.0;

    for node in 0..12 {
        let (abs_z, weight) = RULE[if node < 6 { 5 - node } else { node - 6 }];
        let z = if node < 6 { -abs_z } else { abs_z };
        let scale = -beta * weight;
        let mut replica_delta = Estimate::default();
        for (replica, total) in replicas.iter_mut().enumerate() {
            let filename = format!("{label}-k{node}-r{replica}.tsv");
            let text = fs::read_to_string(data.join(&filename))?;
            let header = text.lines().next().ok_or("missing metadata")?;
            let seed = 140_000_000
                + 1_000_000 * cell_index
                + 10_000 * axes.len() as u64
                + 100 * node as u64
                + replica as u64;
            let registered = format!(
                "# twist_node sides=[{s}, {s}, {s}, {n}] beta={beta} axes={axes} z=",
                s = 2 * n
            );
            let (file_z, settings) = header
                .strip_prefix(&registered)
                .and_then(|s| s.split_once(' '))
                .ok_or("unexpected header prefix")?;
            let suffix = format!(
                "seed={seed} replica={replica} burn={burn} meas={} overrelax=1 block=100 stack={}",
                100 * blocks,
                axes.len() * (2 * n) * (2 * n)
            );
            let file_z: f64 = file_z.parse()?;
            if !file_z.is_finite() || (file_z - z).abs() > 1e-12 || settings != suffix {
                return Err(format!("registration mismatch in {filename}").into());
            }
            let series = read_series(&text)?;
            if series.len() != blocks {
                return Err(format!("block count mismatch in {filename}").into());
            }
            let estimates = batch_estimates(&series, 20);
            for (combined, estimate) in pooled.iter_mut().zip(estimates) {
                combined.add_scaled(scale / 2.0, estimate);
            }
            let integrated = estimates[1];
            total.add_scaled(scale, integrated);
            let sign = if replica == 0 { 1.0 } else { -1.0 };
            replica_delta.add_scaled(sign, integrated);
            for (other_size, other) in [5, 50].into_iter().zip(&mut sensitivity) {
                other.add_scaled(scale / 2.0, batch_estimates(&series, other_size)[1]);
            }
            let (first, last) = series.split_at(blocks / 2);
            let early = batch_estimates(first, 20)[1];
            let late = batch_estimates(last, 20)[1];
            time_split[0].add_scaled(scale / 2.0, early);
            time_split[1].add_scaled(scale / 2.0, late);
            time_max = time_max.max(difference(early, late).z_score().abs());
        }
        replica_max = replica_max.max(replica_delta.z_score().abs());
    }

    let [plain, integrated, paired] = pooled;
    let hot_cold = difference(replicas[0], replicas[1]);
    let early_late = difference(time_split[0], time_split[1]);
    let r = integrated.mean.exp();
    println!(
        "{label:8} plain={:+.6}({:.6}) integrated={:+.6}({:.6}) loss={:.6}({:.6})",
        plain.mean,
        plain.error(),
        integrated.mean,
        integrated.error(),
        1.0 - r,
        r * integrated.error()
    );
    println!(
        "  log SE (5/20/50 blocks): {:.6}/{:.6}/{:.6}; paired estimator z={:+.2}",
        sensitivity[0].error(),
        integrated.error(),
        sensitivity[1].error(),
        paired.z_score()
    );
    println!(
        "  hot={:+.6} cold={:+.6} delta={:+.6}({:.6}) z={:+.2} max node |z|={:.2}",
        replicas[0].mean,
        replicas[1].mean,
        hot_cold.mean,
        hot_cold.error(),
        hot_cold.z_score(),
        replica_max
    );
    println!(
        "  early-late={:+.6}({:.6}) z={:+.2} max run |z|={:.2}",
        early_late.mean,
        early_late.error(),
        early_late.z_score(),
        time_max
    );
    Ok(())
}

fn difference(a: Estimate, b: Estimate) -> Estimate {
    let mut result = a;
    result.add_scaled(-1.0, b);
    result
}

fn main() -> Result<(), Box<dyn Error>> {
    let data = std::env::args_os()
        .nth(1)
        .ok_or("usage: twist_review <result-folder>")?;
    for cell in CELLS {
        reduce(Path::new(&data), cell)?;
    }
    Ok(())
}
