//! Registered reducer for the YM-N18 native boundary information study.
//! Build with rustc --edition=2021 -O reduce.rs. The raw directory holds
//! one zstd-compressed stream per chain. See design.md for stage separation.
use std::fmt::Write as FmtWrite;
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
            if b == 1 { 1024 } else { 2 },
            512,
            if b == 1 { 8 } else { 1 },
            true,
        ),
        "control" => (4, 2, 256, 1, false),
        "pilot" => (2, 2048, 2048, 4, false),
        "prod" => (3, 2048.max(32 * block), 1024.max(16 * block), 4, false),
        _ => panic!("unknown stage"),
    };
    let seed = 3402110000u64 + (1000000 * n + 100000 * b + 1000 * s + j) as u64;
    let start = if (if single { j } else { j / 2 }) % 2 == 0 {
        "hot"
    } else {
        "cold"
    };
    let beta = if b == 0 { "0" } else { "2.3" };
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

struct Series {
    d: Vec<f64>,
    cross: Vec<f64>,
    neutral: Vec<f64>,
    winding: Vec<f64>,
}

fn statistics(x: &Chain, y: &Chain, z: &Chain, w: &Chain, s: Score) -> Series {
    assert!(x.draws == y.draws && x.draws == z.draws && x.draws == w.draws);
    let mut out = Series {
        d: Vec::new(),
        cross: Vec::new(),
        neutral: Vec::new(),
        winding: Vec::new(),
    };
    let event = |a, b| {
        if covariance(a, b, s.center) > s.median {
            1.0
        } else {
            0.0
        }
    };
    for i in 0..x.draws {
        let mut matched = 0.0;
        let mut crossed = 0.0;
        for t in 0..x.n {
            let op = (t + x.n / 2) % x.n;
            let x0 = x.slice(i, t);
            let x1 = z.slice(i, t);
            let y0 = y.slice(i, op);
            let y1 = w.slice(i, op);
            matched += event(x0, y0) + event(x1, y1);
            crossed += event(x0, y1) + event(x1, y0);
        }
        let den = (2 * x.n) as f64;
        out.d.push((matched - crossed) / den);
        out.cross.push(crossed / den);
        out.neutral.push((x.mean_blocks[i] + z.mean_blocks[i]) / 2.);
        out.winding.push((x.abs_time[i] + z.abs_time[i]) / 2.);
    }
    out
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

fn report_pilot(raw: &Path, n: usize, s: Score) {
    let mut largest: f64 = 0.5;
    let mut censored = false;
    let mut variable_d = false;
    for pair in 0..2 {
        let x = read_chain(raw, "pilot", n, 1, 2 * pair, 0);
        let y = read_chain(raw, "pilot", n, 1, 2 * pair + 1, 0);
        let v = statistics(&x, &x, &y, &y, s);
        for (name, sample) in [
            ("D", &v.d),
            ("left-block", &x.mean_blocks),
            ("right-block", &y.mean_blocks),
            ("left-winding", &x.abs_time),
            ("right-winding", &y.abs_time),
        ] {
            let a = autocorrelation(sample);
            censored |= a.censored;
            variable_d |= name == "D" && !a.constant;
            largest = largest.max(a.tau);
            println!(
                "PILOT n={n} pair={pair} series={name} tau={:.6} lag={} constant={} censored={}",
                a.tau, a.lag, a.constant, a.censored
            );
        }
    }
    let block = ((8. * largest).ceil() as usize).max(4).next_power_of_two();
    if !censored && variable_d && block <= 512 {
        println!(
            "WARM {} DRAWS {} STRIDE 4",
            2048.max(32 * block),
            1024.max(16 * block)
        );
        println!("DECISION ELIGIBLE BLOCK {block}");
    } else {
        println!(
            "DECISION HOLD proposed_block={block} censored={censored} variable_D={variable_d}"
        );
    }
}

fn se(x: &[f64]) -> f64 {
    assert!(x.len() >= 2);
    let m = mean(x);
    (x.iter().map(|v| (v - m).powi(2)).sum::<f64>() / ((x.len() - 1) * x.len()) as f64).sqrt()
}

struct Summary {
    estimate: f64,
    errors: [f64; 3],
}
impl Summary {
    fn err(&self) -> f64 {
        self.errors.iter().copied().fold(0., f64::max)
    }
}

fn summarize(xs: &[Series], f: fn(&Series) -> &[f64], block: usize) -> Summary {
    let group: Vec<_> = xs.iter().map(|s| mean(f(s))).collect();
    let mut errors = [se(&group), 0., 0.];
    for (i, b) in [block, block * 2].into_iter().enumerate() {
        let mut means = Vec::new();
        for x in xs {
            assert_eq!(f(x).len() % b, 0);
            means.extend(f(x).chunks_exact(b).map(mean));
        }
        errors[i + 1] = se(&means);
    }
    Summary {
        estimate: mean(&group),
        errors,
    }
}

fn contrast(xs: &[Series], f: fn(&Series) -> &[f64], floor: f64, label: &str) -> bool {
    let a: Vec<_> = xs.iter().step_by(2).map(|x| mean(f(x))).collect();
    let b: Vec<_> = xs.iter().skip(1).step_by(2).map(|x| mean(f(x))).collect();
    let difference = (mean(&a) - mean(&b)).abs();
    let gate = floor.max(3.5 * se(&a).hypot(se(&b)));
    println!(
        "START {label} hot={:.9} cold={:.9} difference={difference:.9} gate={gate:.9}",
        mean(&a),
        mean(&b)
    );
    difference <= gate
}

fn load_series(
    raw: &Path,
    stage: &str,
    n: usize,
    b: usize,
    block: usize,
    s: Score,
) -> (Vec<Series>, Vec<Series>) {
    let count = if stage == "control" { 16 } else { 32 };
    let mut main = Vec::new();
    let mut null = Vec::new();
    for j in (0..count).step_by(4) {
        let a = read_chain(raw, stage, n, b, j, block);
        let c = read_chain(raw, stage, n, b, j + 1, block);
        let d = read_chain(raw, stage, n, b, j + 2, block);
        let e = read_chain(raw, stage, n, b, j + 3, block);
        main.push(statistics(&a, &a, &c, &c, s));
        main.push(statistics(&d, &d, &e, &e, s));
        null.push(statistics(&a, &c, &d, &e, s));
    }
    (main, null)
}

fn d(s: &Series) -> &[f64] {
    &s.d
}
fn neutral(s: &Series) -> &[f64] {
    &s.neutral
}
fn winding(s: &Series) -> &[f64] {
    &s.winding
}

fn report(raw: &Path, n: usize, b: usize, block: usize, s: Score, haar_ok: bool) {
    let stage = if b == 0 { "control" } else { "prod" };
    let (main, null) = load_series(raw, stage, n, b, block, s);
    let obs = summarize(&main, d, block);
    let cross = mean(&main.iter().map(|v| mean(&v.cross)).collect::<Vec<_>>());
    let err = obs.err();
    let lo = obs.estimate - 3.5 * err;
    let hi = obs.estimate + 3.5 * err;
    println!("OBS n={n} beta_flag={b} pair_count={} draws_per_pair={} B={block} v={:.9} SE={err:.9} SE_pair={:.9} SE_B={:.9} SE_2B={:.9} low={lo:.9} high={hi:.9} cross={cross:.9}",main.len(),main[0].d.len(),obs.estimate,obs.errors[0],obs.errors[1],obs.errors[2]);
    if b == 0 {
        let ok = obs.estimate.abs() <= 0.03_f64.max(3.5 * err) && (0.35..=0.65).contains(&cross);
        println!("HAAR {}", if ok { "PASS" } else { "FAIL" });
        return;
    }
    for (j, x) in main.iter().enumerate() {
        println!(
            "PAIR {j:02} v={:.9} cross={:.9} neutral={:.9} abs_winding={:.9}",
            mean(&x.d),
            mean(&x.cross),
            mean(&x.neutral),
            mean(&x.winding)
        );
    }
    let ctrl = summarize(&null, d, block);
    let nullpass = ctrl.estimate.abs() <= 0.03_f64.max(3.5 * ctrl.err());
    println!(
        "PRODUCT_NULL v={:.9} SE={:.9} pass={nullpass}",
        ctrl.estimate,
        ctrl.err()
    );
    let starts = [
        contrast(&main, d, 0.03, "D"),
        contrast(&main, neutral, 0.002, "neutral"),
        contrast(&main, winding, 0.015, "abs-time-line"),
    ];
    let crossok = (0.30..=0.70).contains(&cross);
    let prec = err > 0. && 3.5 * err <= 0.025;
    let pass = haar_ok && nullpass && crossok && prec && starts.into_iter().all(|v| v);
    println!("GATES haar={haar_ok} product_null={nullpass} cross={crossok} precision={prec} start_D={} start_neutral={} start_winding={}",starts[0],starts[1],starts[2]);
    for (label, cutoff) in [("1/45", 1.0f64 / 45.), ("1/80", 1.0f64 / 80.)] {
        for (kind, budget) in [
            ("swap", -0.5 * ((1. + (-cutoff).exp()) / 2.).ln()),
            ("product", cutoff / 2.),
        ] {
            let thresh = (budget / 2.).sqrt();
            let verdict = if !pass {
                "INCONCLUSIVE_GATES"
            } else if lo > thresh {
                "EXCEEDS"
            } else if hi < thresh {
                "EVENT_BELOW"
            } else {
                "INCONCLUSIVE_INTERVAL"
            };
            println!("COMPARISON kind={kind} d={label} allowance={budget:.10} threshold={thresh:.10} {verdict}");
        }
    }
    if pass {
        println!("ENTROPY_LOWER {:.10}", 2. * lo.max(0.).powi(2));
    }
}

fn parse_score(path: &Path, n: usize, b: usize) -> Score {
    let text = std::fs::read_to_string(path).unwrap();
    let mut lines = text.lines();
    assert_eq!(lines.next().unwrap(), format!("N18-score n={n} b={b}"));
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
    assert!(
        a.len() >= 5,
        "reduce freeze|pilot|control|prod raw n b [score-file] [B haar-report]"
    );
    let raw = Path::new(&a[2]);
    let n: usize = a[3].parse().unwrap();
    let b: usize = a[4].parse().unwrap();
    assert!([4, 6].contains(&n) && b <= 1);
    if a[1] == "freeze" {
        let s = freeze(raw, n, b);
        let mut text = String::new();
        writeln!(text, "N18-score n={n} b={b}").unwrap();
        writeln!(text, "center {:.17}", s.center).unwrap();
        writeln!(text, "median {:.17e}", s.median).unwrap();
        print!("{text}");
        return;
    }
    let s = parse_score(Path::new(&a[5]), n, b);
    match a[1].as_str() {
        "pilot" if b == 1 => report_pilot(raw, n, s),
        "control" if b == 0 => report(raw, n, b, 8, s, true),
        "prod" if b == 1 => {
            let block: usize = a[6].parse().unwrap();
            assert!([4, 8, 16, 32, 64, 128, 256, 512].contains(&block));
            let control = std::fs::read_to_string(&a[7]).unwrap();
            assert!(control.contains(&format!("OBS n={n} beta_flag=0 ")));
            report(
                raw,
                n,
                b,
                block,
                s,
                control.lines().any(|s| s == "HAAR PASS"),
            );
        }
        _ => panic!("unregistered reduction"),
    }
}
