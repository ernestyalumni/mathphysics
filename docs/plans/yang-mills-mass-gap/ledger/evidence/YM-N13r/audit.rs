// Standalone staged audit. All uncertainties in the output are one standard error.
use std::collections::BTreeSet;
use std::env;
use std::fs::{self, File};
use std::io::{BufRead, BufReader};
use std::path::Path;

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

fn read_run(dir: &Path, j: usize, r: usize, z: f64, seed: usize) -> Run {
    let name = format!("H6-a0-k{j}-r{r}.tsv");
    let raw = fs::read_to_string(dir.join(&name)).expect("read registered run");
    let mut lines = raw.lines();
    let prefix = "# twist_node sides=[12, 12, 12, 6] ";
    let header = lines
        .next()
        .and_then(|line| line.strip_prefix(prefix))
        .expect("run header and sides");
    let fields: std::collections::BTreeMap<_, _> = header
        .split_whitespace()
        .map(|kv| kv.split_once('=').unwrap())
        .collect();
    for (key, want) in [
        ("axes", "0"),
        ("burn", "3000"),
        ("meas", "875000"),
        ("overrelax", "1"),
        ("block", "100"),
        ("stack", "144"),
    ] {
        assert_eq!(fields[key], want, "{name} {key}");
    }
    assert_eq!(fields["z"].parse::<f64>().unwrap(), z, "{name} z");
    assert_eq!(fields["beta"].parse::<f64>().unwrap(), BETA, "{name} beta");
    assert_eq!(
        fields["replica"].parse::<usize>().unwrap(),
        r,
        "{name} replica"
    );
    assert_eq!(
        fields["seed"].parse::<usize>().unwrap(),
        seed,
        "{name} seed"
    );
    assert_eq!(lines.next(), Some("block\tplain\tintegrated"));
    let mut run = [Vec::with_capacity(N), Vec::with_capacity(N)];
    for i in 0..N {
        let mut row = lines.next().expect("missing block").split_whitespace();
        assert_eq!(
            row.next().unwrap().parse::<usize>().unwrap(),
            i,
            "{name} block"
        );
        for col in &mut run {
            let v: f64 = row.next().unwrap().parse().unwrap();
            assert!(v.is_finite(), "{name} nonfinite block at {i}");
            col.push(v);
        }
        assert!(row.next().is_none(), "{name} extra field");
    }
    let mut end = lines
        .next()
        .expect("missing completion marker")
        .split_whitespace();
    assert_eq!(end.next(), Some("#"));
    assert_eq!(end.next(), Some("done"));
    for key in ["seconds=", "plaquette="] {
        let v: f64 = end
            .next()
            .and_then(|s| s.strip_prefix(key))
            .unwrap()
            .parse()
            .unwrap();
        assert!(v.is_finite());
    }
    assert!(
        end.next().is_none() && lines.next().is_none(),
        "{name} trailing content"
    );
    run
}

fn load(dir: &Path, jobs: &[String], grid: &[Point]) -> Vec<Node> {
    let mut slots: Vec<Vec<Option<Run>>> =
        (0..24).map(|_| (0..4).map(|_| None).collect()).collect();
    let names: BTreeSet<_> = fs::read_dir(dir)
        .unwrap()
        .map(|e| e.unwrap().file_name().into_string().unwrap())
        .collect();
    let expected: BTreeSet<_> = (0..24)
        .flat_map(|j| (0..4).map(move |r| format!("H6-a0-k{j}-r{r}.tsv")))
        .collect();
    assert!(
        names == expected,
        "stage-1 folder membership differs from the registered 96 names"
    );
    let mut seeds = BTreeSet::new();
    let mut worst_z = 0f64;
    for (group, list) in jobs.iter().enumerate() {
        let mut count = 0;
        for line in BufReader::new(File::open(list).unwrap()).lines().take(48) {
            let line = line.unwrap();
            let f: Vec<_> = line.split_whitespace().collect();
            assert_eq!(f.len(), 10);
            assert_eq!(&f[..6], &["3000", "875000", "H6-a0", "6", "2.2841", "0"]);
            let j: usize = f[6].parse().unwrap();
            let z: f64 = f[7].parse().unwrap();
            let seed: usize = f[8].parse().unwrap();
            let r: usize = f[9].parse().unwrap();
            assert!(
                j < 24 && r < 4 && r / 2 == group && slots[j][r].is_none(),
                "duplicate or misassigned job"
            );
            assert_eq!(seed, 150_010_000 + 100 * j + r);
            assert!(seeds.insert(seed));
            let dz = (z - grid[j].z).abs();
            assert!(dz <= 0.51e-12, "job z differs from independent rule");
            worst_z = worst_z.max(dz);
            slots[j][r] = Some(read_run(dir, j, r, z, seed));
            count += 1;
        }
        assert_eq!(count, 48);
    }
    assert_eq!(seeds.len(), 96);
    println!("H6-a0 validated: 96 jobs, 96 unique seeds and slots, 840000 block rows, 96 final markers; max |job z - rule z| {worst_z:.3e}");
    slots
        .into_iter()
        .map(|node| node.into_iter().map(Option::unwrap).collect())
        .collect()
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
fn report(grid: &[Point], data: &[Node]) {
    let stats: Vec<[Stats; 2]> = data
        .iter()
        .map(|node| [0, 1].map(|col| pooled(node, col, &REPS, 0, N)))
        .collect();
    println!("node j z weight runs blocks plain se tau integrated se tau");
    for (j, (p, s)) in grid.iter().zip(&stats).enumerate() {
        println!(
            "node {j} {:.12} {:.12} 4 35000 {:.10} {:.10} {:.10} {:.10} {:.10} {:.10}",
            p.z,
            p.w,
            s[0].mean.value,
            s[0].mean.se,
            s[0].tau,
            s[1].mean.value,
            s[1].mean.se,
            s[1].tau
        );
    }
    println!("pair z integrated_sum se");
    for j in 12..24 {
        let a = stats[j][1].mean;
        let b = stats[23 - j][1].mean;
        println!(
            "pair {:.12} {:.10} {:.10}",
            grid[j].z,
            a.value + b.value,
            a.se.hypot(b.se)
        );
    }
    println!("summary estimator log_r se r se deficit se");
    for (col, label) in ["plain", "integrated"].iter().enumerate() {
        let l = integral(grid, stats.iter().map(|s| s[col].mean));
        let r = l.value.exp();
        println!(
            "summary {label} {:.10} {:.10} {r:.10} {:.10} {:.10} {:.10}",
            l.value,
            l.se,
            r * l.se,
            1. - r,
            r * l.se
        );
        if col == 1 {
            let low = 1. - r - 1.96 * r * l.se;
            let high = 1. - r + 1.96 * r * l.se;
            let decision = if high <= CUT {
                "SATISFIES"
            } else if low > CUT {
                "VIOLATES"
            } else {
                "UNDECIDED"
            };
            println!("decision H6-a0 {low:.10} {high:.10} {decision}");
        }
    }
    let split = |reps: &[usize], start, end| {
        integral(
            grid,
            data.iter()
                .map(|node| pooled(node, 1, reps, start, end).mean),
        )
    };
    println!("split group first se second se standardized_difference");
    for (label, a, b) in [
        ("even_odd", split(&[0, 2], 0, N), split(&[1, 3], 0, N)),
        ("replica_pairs", split(&[0, 1], 0, N), split(&[2, 3], 0, N)),
        ("halves", split(&REPS, 0, N / 2), split(&REPS, N / 2, N)),
    ] {
        println!(
            "split {label} {:.10} {:.10} {:.10} {:.10} {:.10}",
            a.value,
            a.se,
            b.value,
            b.se,
            (a.value - b.value) / a.se.hypot(b.se)
        );
    }
}

fn main() {
    let args: Vec<_> = env::args().skip(1).collect();
    assert_eq!(
        args.len(),
        3,
        "usage: audit STAGE1_FOLDER JOB_LIST_01 JOB_LIST_23"
    );
    let grid = rule();
    let data = load(Path::new(&args[0]), &args[1..], &grid);
    report(&grid, &data);
}
