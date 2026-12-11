//! Registered YM-N19 reducer. The observation codec, score and pilot convention follow YM-N18.
use std::path::Path;
use std::process::Command;

#[derive(Clone, Copy)]
struct Score {
    center: f64,
    median: f64,
}

struct Chain {
    n: usize,
    times: usize,
    draws: usize,
    blocks: Vec<f32>,
    abs_time: Vec<f64>,
    mean_blocks: Vec<f64>,
}

impl Chain {
    fn slice(&self, draw: usize, time: usize) -> &[f32] {
        let size = self.n.pow(3);
        let start = (draw * self.times + time) * size;
        &self.blocks[start..start + size]
    }
}

fn read_chain(raw: &Path, stage: &str, n: usize, b: usize, j: usize, block: usize) -> Chain {
    let (s, warm, draws, stride, single) = match stage {
        "train" => (
            1,
            if b == 1 { 2048 } else { 2 },
            512,
            if b == 1 { 8 } else { 1 },
            true,
        ),
        "lambda" => (2, 4096, 1024, 4, false),
        "pilot" => (3, 4096, 2048, 4, false),
        "control" => (4, 2, 512, 1, false),
        "prod" => (
            5,
            4096.max(32 * block),
            (if n == 4 { 4096usize } else { 2048usize }).max(16 * block),
            4,
            false,
        ),
        _ => panic!("unregistered stage"),
    };
    let seed = 3908110000u64 + (1000000 * n + 100000 * b + 1000 * s + j) as u64;
    let start = if (if single { j } else { j / 2 }) % 2 == 0 {
        "hot"
    } else {
        "cold"
    };
    let beta = if b == 0 {
        "0"
    } else {
        match n {
            4 => "2.3",
            6 => "2.3898",
            8 => "2.4734",
            _ => panic!("unregistered n"),
        }
    };
    let mode = if single { "single" } else { "full" };
    let header=format!("N18v1 n={n} beta={beta} seed={seed} start={start} warm={warm} draws={draws} stride={stride} mode={mode}\n");
    let file = raw.join(format!("{stage}-n{n}-b{b}-c{j:02}.zst"));
    let result = Command::new("zstd")
        .arg("-qdc")
        .arg(&file)
        .output()
        .expect("zstd");
    assert!(result.status.success(), "reading {}", file.display());
    let bytes = &result.stdout;
    assert!(
        bytes.starts_with(header.as_bytes()),
        "raw header differs for {}",
        file.display()
    );
    let times = if single { 1 } else { n };
    let volume = n.pow(3);
    let framesize = 12 + times * (1 + 4 * volume);
    assert_eq!(bytes.len(), header.len() + draws * framesize);
    let mut blocks = Vec::with_capacity(draws * times * volume);
    let mut abs_time = Vec::with_capacity(draws);
    let mut mean_blocks = Vec::with_capacity(draws);
    for (i, obs) in bytes[header.len()..].chunks_exact(framesize).enumerate() {
        let unit = u32::from_le_bytes(obs[0..4].try_into().unwrap()) as usize;
        assert_eq!(unit, warm + (i + 1) * stride);
        let time = f64::from_le_bytes(obs[4..12].try_into().unwrap());
        assert!(if single {
            time == -1.0
        } else {
            time.is_finite() && (0.0..=1.00001).contains(&time)
        });
        abs_time.push(time);
        let mut sum = 0.0;
        for slice in obs[12..].chunks_exact(1 + 4 * volume) {
            assert!(slice[0] < 8);
            for v in slice[1..].chunks_exact(4) {
                let x = f32::from_le_bytes(v.try_into().unwrap());
                assert!(x.is_finite() && x.abs() <= 1.000001);
                blocks.push(x);
                sum += x as f64;
            }
        }
        mean_blocks.push(sum / (times * volume) as f64);
    }
    Chain {
        n,
        times,
        draws,
        blocks,
        abs_time,
        mean_blocks,
    }
}

fn mean(x: &[f64]) -> f64 {
    assert!(!x.is_empty());
    x.iter().sum::<f64>() / x.len() as f64
}

fn covariance(a: &[f32], b: &[f32], center: f64) -> f64 {
    assert_eq!(a.len(), b.len());
    a.iter()
        .zip(b)
        .map(|(&x, &y)| (x as f64 - center) * (y as f64 - center))
        .sum::<f64>()
        / a.len() as f64
}

fn freeze(raw: &Path, n: usize, b: usize) -> Score {
    let c: Vec<_> = (0..4)
        .map(|j| read_chain(raw, "train", n, b, j, 0))
        .collect();
    let center = (mean(&c[0].mean_blocks) + mean(&c[1].mean_blocks)) / 2.0;
    let mut x: Vec<_> = (0..c[2].draws)
        .map(|i| covariance(c[2].slice(i, 0), c[3].slice(i, 0), center))
        .collect();
    x.sort_unstable_by(f64::total_cmp);
    let middle = x.len() / 2;
    let median = (x[middle - 1] + x[middle]) / 2.0;
    Score { center, median }
}

// Five bins count 2D = -2,-1,0,1,2. Convert each cut to an exponential
// before taking the within-draw time average.
struct Cuts {
    bins: Vec<[usize; 5]>,
    cross: Vec<f64>,
    neutral: Vec<f64>,
    winding: Vec<f64>,
    n: usize,
}
impl Cuts {
    fn weighted(&self, lambda: f64, odd: bool) -> Vec<f64> {
        let weights: [f64; 5] = std::array::from_fn(|i| {
            let d = (i as f64 - 2.0) / 2.0;
            if odd {
                (lambda * d).sinh()
            } else {
                (-lambda * d).exp()
            }
        });
        self.bins
            .iter()
            .map(|row| {
                row.iter()
                    .zip(weights.iter())
                    .map(|(num, weight)| *num as f64 * weight)
                    .sum::<f64>()
                    / self.n as f64
            })
            .collect()
    }
}
fn cuts(x: &Chain, y: &Chain, z: &Chain, w: &Chain, score: Score) -> Cuts {
    let mut out = Cuts {
        bins: Vec::with_capacity(x.draws),
        cross: Vec::new(),
        neutral: Vec::new(),
        winding: Vec::new(),
        n: x.n,
    };
    let event = |a, b| i32::from(covariance(a, b, score.center) > score.median);
    for i in 0..x.draws {
        let mut bins = [0; 5];
        let mut crossed = 0;
        for t in 0..x.n {
            let opp = (t + x.n / 2) % x.n;
            let (a, b, c, d) = (
                x.slice(i, t),
                y.slice(i, opp),
                z.slice(i, t),
                w.slice(i, opp),
            );
            let matches = event(a, b) + event(c, d);
            let mismatches = event(a, d) + event(c, b);
            bins[(2 + matches - mismatches) as usize] += 1;
            crossed += mismatches;
        }
        out.bins.push(bins);
        out.cross.push(crossed as f64 / (2 * x.n) as f64);
        out.neutral
            .push((x.mean_blocks[i] + z.mean_blocks[i]) / 2.0);
        out.winding.push((x.abs_time[i] + z.abs_time[i]) / 2.0);
    }
    out
}
fn fit_lambda(raw: &Path, n: usize, score: Score) {
    let mut grid = [0.0; 8];
    for pair in 0..4 {
        let a = read_chain(raw, "lambda", n, 1, 2 * pair, 0);
        let c = read_chain(raw, "lambda", n, 1, 2 * pair + 1, 0);
        let series = cuts(&a, &a, &c, &c, score);
        for (i, v) in grid.iter_mut().enumerate() {
            *v += mean(&series.weighted((i + 1) as f64 / 8.0, false)) / 4.0;
        }
    }
    let mut winner = 0;
    for i in 0..8 {
        println!(
            "GRID n={n} lambda={:.3} mean_W={:.12}",
            (i + 1) as f64 / 8.0,
            grid[i]
        );
        if grid[i] < grid[winner] {
            winner = i;
        }
    }
    println!("LAMBDA n={n} value={:.3}", (winner + 1) as f64 / 8.0);
}
fn pick_lambda(file: &Path, n: usize) -> f64 {
    let raw = std::fs::read_to_string(file).unwrap();
    let head = format!("LAMBDA n={n} value=");
    let num: f64 = raw
        .lines()
        .last()
        .unwrap()
        .strip_prefix(&head)
        .unwrap()
        .parse()
        .unwrap();
    assert!((1..=8).any(|i| num == i as f64 / 8.0));
    num
}
struct Tau {
    tau: f64,
    lag: usize,
    constant: bool,
    censored: bool,
}

fn autocorrelation(x: &[f64]) -> Tau {
    let mid = mean(x);
    let residual: Vec<_> = x.iter().map(|v| v - mid).collect();
    let v = residual.iter().map(|r| r * r).sum::<f64>();
    if v == 0. {
        return Tau {
            tau: 0.5,
            lag: 0,
            constant: true,
            censored: false,
        };
    }
    let gamma = |k: usize| {
        residual[k..]
            .iter()
            .zip(&residual[..x.len() - k])
            .map(|(a, b)| a * b)
            .sum::<f64>()
            / v
    };
    let mut tau = 0.5;
    for k in (1..256).step_by(2) {
        let q = gamma(k) + gamma(k + 1);
        if q <= 0. {
            return Tau {
                tau,
                lag: k + 1,
                constant: false,
                censored: false,
            };
        }
        tau += q;
    }
    Tau {
        tau,
        lag: 256,
        constant: false,
        censored: true,
    }
}

fn report_pilot(raw: &Path, n: usize, s: Score, lambda: f64) {
    let mut largest: f64 = 0.5;
    let mut censored = false;
    let mut variable_w = false;
    for pair in 0..2 {
        let x = read_chain(raw, "pilot", n, 1, 2 * pair, 0);
        let y = read_chain(raw, "pilot", n, 1, 2 * pair + 1, 0);
        let v = cuts(&x, &x, &y, &y, s).weighted(lambda, false);
        for (name, sample) in [
            ("W", &v),
            ("left-block", &x.mean_blocks),
            ("right-block", &y.mean_blocks),
            ("left-winding", &x.abs_time),
            ("right-winding", &y.abs_time),
        ] {
            let a = autocorrelation(sample);
            censored |= a.censored;
            variable_w |= name == "W" && !a.constant;
            largest = largest.max(a.tau);
            println!(
                "PILOT n={n} pair={pair} series={name} tau={:.6} lag={} constant={} censored={}",
                a.tau, a.lag, a.constant, a.censored
            );
        }
    }
    let block = ((8. * largest).ceil() as usize).max(4).next_power_of_two();
    if !censored && variable_w && block <= 512 {
        println!(
            "WARM {} DRAWS {} STRIDE 4",
            4096.max(32 * block),
            (if n == 4 { 4096usize } else { 2048usize }).max(16 * block)
        );
        println!("ELIGIBLE block={block}");
    } else {
        println!(
            "DECISION HOLD proposed_block={block} censored={censored} variable_W={variable_w}"
        );
    }
}

fn se(x: &[f64]) -> f64 {
    assert!(x.len() >= 2);
    let m = mean(x);
    (x.iter().map(|v| (v - m).powi(2)).sum::<f64>() / ((x.len() - 1) * x.len()) as f64).sqrt()
}

struct Series {
    w: Vec<f64>,
    odd: Vec<f64>,
    cross: Vec<f64>,
    neutral: Vec<f64>,
    winding: Vec<f64>,
}
impl Series {
    fn new(c: Cuts, l: f64) -> Self {
        Self {
            w: c.weighted(l, false),
            odd: c.weighted(l, true),
            cross: c.cross,
            neutral: c.neutral,
            winding: c.winding,
        }
    }
}
fn load(
    raw: &Path,
    n: usize,
    b: usize,
    block: usize,
    score: Score,
    lambda: f64,
) -> (Vec<Series>, Vec<Series>) {
    let stage = if b == 0 { "control" } else { "prod" };
    let count = if b == 0 {
        16
    } else if n == 4 {
        64
    } else {
        48
    };
    let mut physical = Vec::new();
    let mut null = Vec::new();
    for j in (0..count).step_by(4) {
        let a = read_chain(raw, stage, n, b, j, block);
        let c = read_chain(raw, stage, n, b, j + 1, block);
        let d = read_chain(raw, stage, n, b, j + 2, block);
        let f = read_chain(raw, stage, n, b, j + 3, block);
        physical.push(Series::new(cuts(&a, &a, &c, &c, score), lambda));
        physical.push(Series::new(cuts(&d, &d, &f, &f, score), lambda));
        null.push(Series::new(cuts(&a, &c, &d, &f, score), lambda));
    }
    (physical, null)
}
struct Summary {
    center: f64,
    errs: [f64; 3],
}
impl Summary {
    fn err(&self) -> f64 {
        self.errs.iter().copied().fold(0., f64::max)
    }
}
fn summary(series: &[Series], f: fn(&Series) -> &[f64], block: usize) -> Summary {
    let pair: Vec<_> = series.iter().map(|s| mean(f(s))).collect();
    let mut errs = [se(&pair), 0., 0.];
    for (i, b) in [block, block * 2].into_iter().enumerate() {
        let mut pooled = Vec::new();
        for s in series {
            assert_eq!(f(s).len() % b, 0);
            pooled.extend(f(s).chunks_exact(b).map(mean));
        }
        errs[i + 1] = se(&pooled);
    }
    Summary {
        center: mean(&pair),
        errs,
    }
}
fn w(s: &Series) -> &[f64] {
    &s.w
}
fn odd(s: &Series) -> &[f64] {
    &s.odd
}
fn neutral(s: &Series) -> &[f64] {
    &s.neutral
}
fn winding(s: &Series) -> &[f64] {
    &s.winding
}
fn null_gate(tag: &str, data: &[Series], b: usize) -> bool {
    let x = summary(data, w, b);
    let s = summary(data, odd, b);
    let valid = s.center.abs() <= (3.8 * s.err()).max(0.008) && x.center + 3.8 * x.err() >= 1.0;
    println!(
        "{tag} W={:.10} SE_W={:.10} S={:.10} SE_S={:.10} pass={valid}",
        x.center,
        x.err(),
        s.center,
        s.err()
    );
    valid
}
fn starts(series: &[Series], f: fn(&Series) -> &[f64], floor: f64, name: &str) -> bool {
    let h: Vec<_> = series.iter().step_by(2).map(|s| mean(f(s))).collect();
    let c: Vec<_> = series
        .iter()
        .skip(1)
        .step_by(2)
        .map(|s| mean(f(s)))
        .collect();
    let delta = (mean(&h) - mean(&c)).abs();
    let limit = (3.8 * se(&h).hypot(se(&c))).max(floor);
    println!(
        "START {name} hot={:.10} cold={:.10} diff={delta:.10} limit={limit:.10}",
        mean(&h),
        mean(&c)
    );
    delta <= limit
}
fn report(raw: &Path, n: usize, b: usize, block: usize, s: Score, lambda: f64, haar_pass: bool) {
    let (main, product) = load(raw, n, b, block, s, lambda);
    let est = summary(&main, w, block);
    let cross = mean(&main.iter().map(|s| mean(&s.cross)).collect::<Vec<_>>());
    let se = est.err();
    let center = est.center;
    let (lo, up) = (center - 3.8 * se, center + 3.8 * se);
    println!("OBS n={n} b={b} lambda={lambda:.3} pairs={} draws={} B={block} W={center:.10} SE={se:.10} pair={:.10} batch={:.10} double={:.10} low={lo:.10} high={up:.10} cross={cross:.10}",main.len(),main[0].w.len(),est.errs[0],est.errs[1],est.errs[2]);
    if b == 0 {
        let ok = null_gate("HAAR_NULL", &main, block) && (0.35..=0.65).contains(&cross);
        println!("HAAR {}", if ok { "PASS" } else { "FAIL" });
        return;
    }
    for (i, v) in main.iter().enumerate() {
        println!(
            "PAIR {i:02} W={:.10} S={:.10} cross={:.10} feature={:.10} abs_temporal={:.10}",
            mean(&v.w),
            mean(&v.odd),
            mean(&v.cross),
            mean(&v.neutral),
            mean(&v.winding)
        );
    }
    let prod = null_gate("PRODUCT_NULL", &product, block);
    let st = [
        starts(&main, w, 0.008, "W"),
        starts(&main, neutral, 0.002, "neutral"),
        starts(&main, winding, 0.015, "temporal"),
    ];
    let precision = se > 0.0 && 3.8 * se <= if n == 4 { 0.006 } else { 0.008 };
    let prevalence = (0.30..=0.70).contains(&cross);
    let pass = haar_pass && prod && precision && prevalence && st.into_iter().all(|x| x);
    println!("GATES haar={haar_pass} product={prod} precision={precision} prevalence={prevalence} start_weight={} start_feature={} start_winding={}",st[0],st[1],st[2]);
    for j in [45usize, 80] {
        let threshold = (-1.0 / j as f64).exp();
        let call = if !pass {
            "INCONCLUSIVE_GATES"
        } else if up < threshold {
            "EXCLUDES"
        } else if lo > threshold {
            "WITNESS_ABOVE"
        } else {
            "INCONCLUSIVE_INTERVAL"
        };
        println!("DECISION d=1/{j} threshold={threshold:.10} {call}");
    }
    if pass {
        println!("KAPPA_LOWER {:.10}", (-up.ln()).max(0.0));
    }
}
fn parse_score(path: &Path, n: usize, b: usize) -> Score {
    let text = std::fs::read_to_string(path).unwrap();
    let mut lines = text.lines();
    assert_eq!(lines.next().unwrap(), format!("N19-score n={n} b={b}"));
    let center = lines
        .next()
        .unwrap()
        .strip_prefix("center ")
        .unwrap()
        .parse()
        .unwrap();
    let median = lines
        .next()
        .unwrap()
        .strip_prefix("median ")
        .unwrap()
        .parse()
        .unwrap();
    Score { center, median }
}

fn main() {
    let a: Vec<_> = std::env::args().collect();
    let raw = Path::new(&a[2]);
    let n: usize = a[3].parse().unwrap();
    let b: usize = a[4].parse().unwrap();
    assert!([4, 6, 8].contains(&n) && b <= 1);
    if a[1] == "freeze" {
        let v = freeze(raw, n, b);
        println!(
            "N19-score n={n} b={b}\ncenter {:.17}\nmedian {:.17e}",
            v.center, v.median
        );
        return;
    }
    let score = parse_score(Path::new(&a[5]), n, b);
    if a[1] == "lambda" && b == 1 {
        fit_lambda(raw, n, score);
        return;
    }
    let l = pick_lambda(Path::new(&a[6]), n);
    match a[1].as_str() {
        "pilot" if b == 1 => report_pilot(raw, n, score, l),
        "control" if b == 0 => report(raw, n, 0, 8, score, l, true),
        "prod" if b == 1 => {
            let block = a[7].parse().unwrap();
            assert!([4, 8, 16, 32, 64, 128, 256, 512].contains(&block));
            let ctl = std::fs::read_to_string(Path::new(&a[8])).unwrap();
            assert!(ctl.contains(&format!("OBS n={n} b=0 ")));
            report(
                raw,
                n,
                1,
                block,
                score,
                l,
                ctl.lines().any(|v| v == "HAAR PASS"),
            );
        }
        _ => panic!("unregistered operation"),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn signs(values: [f32; 4]) -> Chain {
        let mut blocks = Vec::new();
        for x in values {
            blocks.extend(std::iter::repeat(x).take(64));
        }
        Chain {
            n: 4,
            times: 4,
            draws: 1,
            blocks,
            abs_time: vec![0.0],
            mean_blocks: vec![0.0],
        }
    }

    #[test]
    fn exponentiate_each_time_origin() {
        let a = signs([1., 1., 1., -1.]);
        let b = signs([-1., -1., -1., 1.]);
        let score = Score {
            center: 0.,
            median: 0.,
        };
        let c = cuts(&a, &a, &b, &b, score);
        assert_eq!(c.bins, vec![[2, 0, 0, 0, 2]]);
        let lambda = 0.625_f64;
        assert!((c.weighted(lambda, false)[0] - lambda.cosh()).abs() < 1e-14);
        assert!(c.weighted(lambda, false)[0] > 1.1);
        assert_eq!(c.weighted(lambda, true)[0], 0.0);
    }
    #[test]
    fn swapping_only_the_second_boundaries_reverses_sign() {
        let a = signs([1.; 4]);
        let b = signs([-1.; 4]);
        let score = Score {
            center: 0.,
            median: 0.,
        };
        let real = cuts(&a, &a, &b, &b, score);
        let swap = cuts(&a, &b, &b, &a, score);
        assert_eq!(real.bins, vec![[0, 0, 0, 0, 4]]);
        assert_eq!(swap.bins, vec![[4, 0, 0, 0, 0]]);
        let l = 0.5;
        assert!((real.weighted(l, false)[0] * swap.weighted(l, false)[0] - 1.0).abs() < 1e-14);
        assert_eq!(real.weighted(l, true)[0], -swap.weighted(l, true)[0]);
    }
}

#[cfg(test)]
mod affinity_control {
    #[test]
    fn full_binary_swap_affinity_equals_an_optimal_exponential_witness() {
        // The positive amplitude has entries sqrt(3/8) on the diagonal
        // and sqrt(1/8) off it. The score H tests equality of the two bits.
        let probability = |x, y| if x == y { 3.0_f64 / 8.0 } else { 1.0_f64 / 8.0 };
        let event = |x, y| i32::from(x == y);
        let lambda = 3.0_f64.ln();
        let mut affinity = 0.0;
        let mut witness = 0.0;
        for x in 0..2 {
            for y in 0..2 {
                for a in 0..2 {
                    for b in 0..2 {
                        let p = probability(x, y) * probability(a, b);
                        let swapped = probability(x, b) * probability(a, y);
                        let d =
                            (event(x, y) + event(a, b) - event(x, b) - event(a, y)) as f64 / 2.0;
                        affinity += (p * swapped).sqrt();
                        witness += p * (-lambda * d).exp();
                    }
                }
            }
        }
        assert!((affinity - 7.0 / 8.0).abs() < 1e-14);
        assert!((witness - affinity).abs() < 1e-14);
    }
}
