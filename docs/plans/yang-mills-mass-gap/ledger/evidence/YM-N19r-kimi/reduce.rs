//! Usage: reduce RAW_DIR N   (N = 4, 6, or 8); only `zstd -dc FILE` is invoked.

use std::env;
use std::io::{BufReader, Read};
use std::path::Path;
use std::process::{Command, Stdio};

const MULTIPLIER: f64 = 3.8;
const MAX_LAG: usize = 256;
const GRID: usize = 8;

type Result<T> = std::result::Result<T, String>;

#[derive(Clone, Copy)]
struct Score {
    m: f64,
    u: f64,
}

struct Stream {
    n: usize,
    draws: usize,
    times: usize,
    poly: Vec<f64>,
    // Layout: draw, then time, then the native aligned-block index.
    feat: Vec<f32>,
}

impl Stream {
    fn block(&self, draw: usize, time: usize) -> &[f32] {
        let blocks = self.n * self.n * self.n;
        let start = (draw * self.times + time) * blocks;
        &self.feat[start..start + blocks]
    }
}

#[derive(Clone, Copy)]
struct Spec {
    stage_index: u64,
    warm: u64,
    draws: usize,
    stride: u64,
    full: bool,
}

fn beta_for(n: usize, flag: usize) -> Result<f64> {
    match (n, flag) {
        (_, 0) => Ok(0.0),
        (4, 1) => Ok(2.3000),
        (6, 1) => Ok(2.3898),
        (8, 1) => Ok(2.4734),
        _ => Err(format!("invalid size/coupling combination n={n} b={flag}")),
    }
}

fn seed(n: usize, flag: usize, stage: u64, chain: usize) -> u64 {
    3_908_110_000
        + 1_000_000 * n as u64
        + 100_000 * flag as u64
        + 1_000 * stage
        + chain as u64
}

fn spec_for(stage: &str, n: usize, flag: usize, block: Option<usize>) -> Result<Spec> {
    let (stage_index, warm, draws, stride, full): (u64, u64, usize, u64, bool) =
        match (stage, flag) {
            ("train", 0) => (1, 2, 512, 1, false),
            ("train", 1) => (1, 2048, 512, 8, false),
            ("lambda", 1) => (2, 4096, 1024, 4, true),
            ("pilot", 1) => (3, 4096, 2048, 4, true),
            ("control", 0) => (4, 2, 512, 1, true),
            ("prod", 1) => {
                let b = block.ok_or_else(|| "production requires a frozen pilot B".to_string())?;
                if b == 0 || b > 512 || !b.is_power_of_two() {
                    return Err(format!("invalid production block B={b}"));
                }
                let m0 = if n == 4 { 4096 } else { 2048 };
                (
                    5,
                    4096usize.max(32 * b) as u64,
                    m0.max(16 * b),
                    4,
                    true,
                )
            }
            _ => return Err(format!("unknown stage/coupling combination {stage} b={flag}")),
        };
    Ok(Spec {
        stage_index,
        warm,
        draws,
        stride,
        full,
    })
}

fn read_header<R: Read>(reader: &mut R, name: &str) -> Result<String> {
    let mut bytes = Vec::new();
    loop {
        let mut byte = [0u8; 1];
        let count = reader
            .read(&mut byte)
            .map_err(|e| format!("{name}: cannot read header: {e}"))?;
        if count == 0 {
            return Err(format!("{name}: missing LF-terminated header"));
        }
        if byte[0] == b'\n' {
            break;
        }
        bytes.push(byte[0]);
        if bytes.len() > 4096 {
            return Err(format!("{name}: unreasonably long header"));
        }
    }
    if !bytes.is_ascii() {
        return Err(format!("{name}: header is not ASCII"));
    }
    String::from_utf8(bytes).map_err(|e| format!("{name}: invalid header: {e}"))
}

fn validate_header(
    header: &str,
    name: &str,
    stage: &str,
    n: usize,
    flag: usize,
    chain: usize,
    spec: Spec,
) -> Result<()> {
    let fields: Vec<&str> = header.split_whitespace().collect();
    if fields.len() != 9 || fields[0] != "N18v1" {
        return Err(format!("{name}: invalid N18v1 header `{header}`"));
    }
    let keys = [
        "n=", "beta=", "seed=", "start=", "warm=", "draws=", "stride=", "mode=",
    ];
    let mut values = Vec::with_capacity(keys.len());
    for (i, key) in keys.iter().enumerate() {
        let value = fields[i + 1]
            .strip_prefix(key)
            .ok_or_else(|| format!("{name}: header field {} is not {key}…", i + 2))?;
        values.push(value);
    }
    let number = |i: usize, what: &str| -> Result<u64> {
        values[i]
            .parse::<u64>()
            .map_err(|_| format!("{name}: invalid {what} in header"))
    };

    let got_n = number(0, "n")?;
    let got_beta = values[1]
        .parse::<f64>()
        .map_err(|_| format!("{name}: invalid beta in header"))?;
    let got_seed = number(2, "seed")?;
    let got_warm = number(4, "warm")?;
    let got_draws = number(5, "draws")?;
    let got_stride = number(6, "stride")?;

    // Compare beta as a binary64 value: 2.3 and 2.3000 denote the same registered
    // coupling, while every other header field is checked against its exact value.
    let expected_beta = beta_for(n, flag)?;
    if got_n != n as u64 || !got_beta.is_finite() || got_beta != expected_beta {
        return Err(format!(
            "{name}: wrong n/beta header (n={}, beta={})",
            values[0], values[1]
        ));
    }
    let expected_seed = seed(n, flag, spec.stage_index, chain);
    if got_seed != expected_seed {
        return Err(format!(
            "{name}: seed {got_seed}, expected {expected_seed}"
        ));
    }
    let expected_start = if stage == "train" {
        if chain % 2 == 0 { "hot" } else { "cold" }
    } else if (chain / 2) % 2 == 0 {
        "hot"
    } else {
        "cold"
    };
    if values[3] != expected_start {
        return Err(format!(
            "{name}: start={}, expected {expected_start}",
            values[3]
        ));
    }
    if got_warm != spec.warm || got_draws != spec.draws as u64 || got_stride != spec.stride {
        return Err(format!(
            "{name}: warm/draws/stride = {got_warm}/{got_draws}/{got_stride}, expected {}/{}/{}",
            spec.warm, spec.draws, spec.stride
        ));
    }
    let expected_mode = if spec.full { "full" } else { "single" };
    if values[7] != expected_mode {
        return Err(format!(
            "{name}: mode={}, expected {expected_mode}",
            values[7]
        ));
    }
    Ok(())
}

fn load(
    raw: &str,
    stage: &str,
    n: usize,
    flag: usize,
    chain: usize,
    block: Option<usize>,
) -> Result<Stream> {
    let spec = spec_for(stage, n, flag, block)?;
    let name = format!("{stage}-n{n}-b{flag}-c{chain:02}.zst");
    let path = Path::new(raw).join(&name);

    let mut child = Command::new("zstd")
        .arg("-dc")
        .arg(&path)
        .stdout(Stdio::piped())
        .stderr(Stdio::inherit())
        .spawn()
        .map_err(|e| format!("{}: cannot invoke zstd: {e}", path.display()))?;
    let stdout = child
        .stdout
        .take()
        .ok_or_else(|| format!("{name}: cannot obtain zstd stdout"))?;
    let mut reader = BufReader::new(stdout);

    let parsed = (|| -> Result<Stream> {
        let header = read_header(&mut reader, &name)?;
        validate_header(&header, &name, stage, n, flag, chain, spec)?;

        let blocks = n * n * n;
        let times = if spec.full { n } else { 1 };
        let record_size = 12 + times * (1 + 4 * blocks);
        let feature_count = spec
            .draws
            .checked_mul(times)
            .and_then(|v| v.checked_mul(blocks))
            .ok_or_else(|| format!("{name}: feature allocation overflow"))?;
        let mut poly = Vec::with_capacity(spec.draws);
        let mut feat = Vec::with_capacity(feature_count);
        let mut record = vec![0u8; record_size];

        for draw in 0..spec.draws {
            reader
                .read_exact(&mut record)
                .map_err(|e| format!("{name}: incomplete record {draw}: {e}"))?;
            let units = u32::from_le_bytes([record[0], record[1], record[2], record[3]]) as u64;
            let expected_units = spec.warm + (draw as u64 + 1) * spec.stride;
            if units != expected_units {
                return Err(format!(
                    "{name}: draw {draw} has units {units}, expected {expected_units}"
                ));
            }
            let p = f64::from_le_bytes(
                record[4..12]
                    .try_into()
                    .map_err(|_| format!("{name}: short diagnostic field"))?,
            );
            if spec.full {
                if !p.is_finite() || p < 0.0 || p > 1.0 + 1e-12 {
                    return Err(format!("{name}: invalid absolute temporal line at draw {draw}: {p}"));
                }
            } else if p != -1.0 {
                return Err(format!("{name}: training sentinel is not -1 at draw {draw}"));
            }
            poly.push(p);

            let mut offset = 12;
            for time in 0..times {
                let winding = record[offset];
                offset += 1;
                if winding & !0x07 != 0 {
                    return Err(format!(
                        "{name}: reserved winding bits set at draw {draw}, time {time}"
                    ));
                }
                for _ in 0..blocks {
                    let value = f32::from_le_bytes(
                        record[offset..offset + 4]
                            .try_into()
                            .map_err(|_| format!("{name}: short feature field"))?,
                    );
                    offset += 4;
                    if !value.is_finite() {
                        return Err(format!(
                            "{name}: nonfinite feature at draw {draw}, time {time}"
                        ));
                    }
                    feat.push(value);
                }
            }
        }

        let mut extra = [0u8; 1];
        let trailing = reader
            .read(&mut extra)
            .map_err(|e| format!("{name}: error after final registered record: {e}"))?;
        if trailing != 0 {
            return Err(format!("{name}: trailing bytes or extra records"));
        }
        Ok(Stream {
            n,
            draws: spec.draws,
            times,
            poly,
            feat,
        })
    })();
    drop(reader);

    match parsed {
        Ok(stream) => {
            let status = child
                .wait()
                .map_err(|e| format!("{name}: cannot wait for zstd: {e}"))?;
            if !status.success() {
                return Err(format!("{name}: zstd failed with status {status}"));
            }
            Ok(stream)
        }
        Err(error) => {
            let _ = child.kill();
            let _ = child.wait();
            Err(error)
        }
    }
}

fn covariance(a: &[f32], b: &[f32], m: f64) -> f64 {
    let mut sum = 0.0;
    for (&x, &y) in a.iter().zip(b.iter()) {
        sum += (x as f64 - m) * (y as f64 - m);
    }
    sum / a.len() as f64
}

fn mean(values: &[f64]) -> Result<f64> {
    if values.is_empty() {
        return Err("mean of an empty series".to_string());
    }
    let mut sum = 0.0;
    for &x in values {
        if !x.is_finite() {
            return Err("nonfinite coordinate in a series".to_string());
        }
        sum += x;
    }
    let answer = sum / values.len() as f64;
    if answer.is_finite() {
        Ok(answer)
    } else {
        Err("nonfinite mean".to_string())
    }
}

fn sample_se(values: &[f64]) -> Result<f64> {
    if values.len() < 2 {
        return Err("standard error needs at least two independent values".to_string());
    }
    let center = mean(values)?;
    let mut sum = 0.0;
    for &x in values {
        sum += (x - center) * (x - center);
    }
    let variance = sum / (values.len() as f64 - 1.0);
    let se = (variance / values.len() as f64).sqrt();
    if se.is_finite() {
        Ok(se)
    } else {
        Err("nonfinite standard error".to_string())
    }
}

#[derive(Clone)]
struct Estimate {
    value: f64,
    se: f64,
    parts: [f64; 3],
}

fn batch_se(series: &[&[f64]], size: usize) -> Result<f64> {
    let mut batches = Vec::new();
    for values in series {
        if values.len() % size != 0 {
            return Err(format!(
                "series length {} is not divisible by batch size {size}",
                values.len()
            ));
        }
        for chunk in values.chunks_exact(size) {
            batches.push(mean(chunk)?);
        }
    }
    // Batches remain contiguous within a chain pair; only their means are pooled.
    sample_se(&batches)
}

fn estimate(series: &[&[f64]], block: usize) -> Result<Estimate> {
    if series.len() < 2 || block == 0 {
        return Err("invalid independent-series count or block length".to_string());
    }
    let draws = series[0].len();
    if draws == 0 || series.iter().any(|s| s.len() != draws) {
        return Err("empty or unequal draw series in an estimate".to_string());
    }
    let mut pair_means = Vec::with_capacity(series.len());
    for values in series {
        pair_means.push(mean(values)?);
    }
    let parts = [
        sample_se(&pair_means)?,
        batch_se(series, block)?,
        batch_se(series, 2 * block)?,
    ];
    let se = parts.iter().copied().fold(0.0, f64::max);
    if !se.is_finite() {
        return Err("nonfinite maximum standard error".to_string());
    }
    Ok(Estimate {
        value: mean(&pair_means)?,
        se,
        parts,
    })
}

fn print_estimate(label: &str, quantity: &str, e: &Estimate, block: usize) {
    println!(
        "{label} {quantity}: mean={:.17e} SE={:.17e} SE_independent={:.17e} SE_B{}={:.17e} SE_2B{}={:.17e}",
        e.value, e.se, e.parts[0], block, e.parts[1], 2 * block, e.parts[2]
    );
}

fn train_score(raw: &str, n: usize, flag: usize) -> Result<Score> {
    // Chains 0/1 alone define the grand scalar center. Their complete feature
    // ordering is retained in the binary64 summation.
    let a = load(raw, "train", n, flag, 0, None)?;
    let b = load(raw, "train", n, flag, 1, None)?;
    let mut sum = 0.0;
    for &x in a.feat.iter().chain(b.feat.iter()) {
        sum += x as f64;
    }
    let center_count = a.feat.len() + b.feat.len();
    let m = sum / center_count as f64;
    if !m.is_finite() {
        return Err(format!("n={n} b={flag}: nonfinite training center"));
    }
    drop(a);
    drop(b);

    // Chains 2/3 are disjoint from the centering chains. The midpoint median is
    // over the 512 synchronized, aligned independent block covariances.
    let c = load(raw, "train", n, flag, 2, None)?;
    let d = load(raw, "train", n, flag, 3, None)?;
    let mut products = Vec::with_capacity(c.draws);
    for draw in 0..c.draws {
        let value = covariance(c.block(draw, 0), d.block(draw, 0), m);
        if !value.is_finite() {
            return Err(format!("n={n} b={flag}: nonfinite training covariance"));
        }
        products.push(value);
    }
    products.sort_by(|x, y| x.total_cmp(y));
    let half = products.len() / 2;
    if half == 0 || products.len() % 2 != 0 {
        return Err("training median requires a nonempty even number of draws".to_string());
    }
    let u = (products[half - 1] + products[half]) / 2.0;
    if !u.is_finite() {
        return Err("nonfinite training threshold".to_string());
    }
    println!(
        "TRAIN n={n} b={flag}: m={m:.17e} u={u:.17e} center_scalars={center_count} covariance_draws={}",
        products.len()
    );
    Ok(Score { m, u })
}

struct DrawData {
    w: Vec<f64>,
    s: Vec<f64>,
    mismatched: Vec<f64>,
    matched: Vec<f64>,
}

fn check_observation_streams(a: &Stream, b: &Stream, c: &Stream, d: &Stream) -> Result<()> {
    let n = a.n;
    let draws = a.draws;
    if a.times != n
        || b.n != n
        || c.n != n
        || d.n != n
        || b.times != n
        || c.times != n
        || d.times != n
        || b.draws != draws
        || c.draws != draws
        || d.draws != draws
    {
        return Err("incompatible full streams in a paired observation".to_string());
    }
    Ok(())
}

fn observations(
    a: &Stream,
    b: &Stream,
    c: &Stream,
    d: &Stream,
    score: Score,
    lambda: f64,
) -> Result<DrawData> {
    check_observation_streams(a, b, c, d)?;
    let n = a.n;
    let mut result = DrawData {
        w: Vec::with_capacity(a.draws),
        s: Vec::with_capacity(a.draws),
        mismatched: Vec::with_capacity(a.draws),
        matched: Vec::with_capacity(a.draws),
    };

    for draw in 0..a.draws {
        let mut sum_w = 0.0;
        let mut sum_s = 0.0;
        let mut sum_mismatched = 0.0;
        let mut sum_matched = 0.0;
        for t in 0..n {
            let opposite = (t + n / 2) % n;
            let h = |p: &Stream, q: &Stream| -> f64 {
                if covariance(p.block(draw, t), q.block(draw, opposite), score.m) > score.u {
                    1.0
                } else {
                    0.0
                }
            };
            let matched_1 = h(a, b);
            let matched_2 = h(c, d);
            let crossed_1 = h(a, d);
            let crossed_2 = h(c, b);
            let delta = (matched_1 + matched_2 - crossed_1 - crossed_2) / 2.0;

            // Exponentiation and sinh are performed at each origin, before the
            // origin average. A paired draw, not an origin, is one statistical draw.
            sum_w += (-lambda * delta).exp();
            sum_s += (lambda * delta).sinh();
            sum_matched += (matched_1 + matched_2) / 2.0;
            sum_mismatched += (crossed_1 + crossed_2) / 2.0;
        }
        let values = [
            sum_w / n as f64,
            sum_s / n as f64,
            sum_mismatched / n as f64,
            sum_matched / n as f64,
        ];
        if values.iter().any(|v| !v.is_finite()) {
            return Err(format!("nonfinite paired observable at draw {draw}"));
        }
        result.w.push(values[0]);
        result.s.push(values[1]);
        result.mismatched.push(values[2]);
        result.matched.push(values[3]);
    }
    Ok(result)
}

fn physical_pair(a: &Stream, b: &Stream, score: Score, lambda: f64) -> Result<DrawData> {
    // The two matched terms use opposite times within each chain. The crossed
    // terms exchange those boundary observations between the independent chains.
    observations(a, a, b, b, score, lambda)
}

fn accumulate_lambda_pair(
    a: &Stream,
    b: &Stream,
    score: Score,
    sums: &mut [f64; GRID],
) -> Result<()> {
    check_observation_streams(a, a, b, b)?;
    let n = a.n;
    for draw in 0..a.draws {
        let mut origin_w = [0.0; GRID];
        for t in 0..n {
            let opposite = (t + n / 2) % n;
            let h = |p: &Stream, q: &Stream| -> f64 {
                if covariance(p.block(draw, t), q.block(draw, opposite), score.m) > score.u {
                    1.0
                } else {
                    0.0
                }
            };
            let delta = (h(a, a) + h(b, b) - h(a, b) - h(b, a)) / 2.0;
            for j in 0..GRID {
                let lambda = (j + 1) as f64 / 8.0;
                origin_w[j] += (-lambda * delta).exp();
            }
        }
        for j in 0..GRID {
            let draw_w = origin_w[j] / n as f64;
            if !draw_w.is_finite() {
                return Err("nonfinite lambda-selection weight".to_string());
            }
            sums[j] += draw_w;
        }
    }
    Ok(())
}

fn select_lambda(raw: &str, n: usize, score: Score) -> Result<f64> {
    let mut sums = [0.0; GRID];
    let mut total_draws = 0usize;
    for pair in 0..4 {
        let a = load(raw, "lambda", n, 1, 2 * pair, None)?;
        let b = load(raw, "lambda", n, 1, 2 * pair + 1, None)?;
        total_draws += a.draws;
        accumulate_lambda_pair(&a, &b, score, &mut sums)?;
    }
    let mut means = [0.0; GRID];
    for j in 0..GRID {
        means[j] = sums[j] / total_draws as f64;
        if !means[j].is_finite() {
            return Err("nonfinite lambda grid mean".to_string());
        }
        println!(
            "LAMBDA_GRID n={n} numerator={} lambda={:.17e} mean_W={:.17e}",
            j + 1,
            (j + 1) as f64 / 8.0,
            means[j]
        );
    }
    // Ascending grid order plus strict improvement preserves the smaller value
    // on an exact numerical tie.
    let mut best = 0usize;
    for j in 1..GRID {
        if means[j] < means[best] {
            best = j;
        }
    }
    let lambda = (best + 1) as f64 / 8.0;
    println!(
        "FREEZE n={n}: lambda={lambda:.17e} lambda_mean_W={:.17e} stage2_draws={total_draws}",
        means[best]
    );
    Ok(lambda)
}

fn block_mean_series(stream: &Stream) -> Result<Vec<f64>> {
    let per_draw = stream.times * stream.n * stream.n * stream.n;
    if per_draw == 0 || stream.feat.len() != stream.draws * per_draw {
        return Err("invalid feature layout for block means".to_string());
    }
    let mut result = Vec::with_capacity(stream.draws);
    for draw in 0..stream.draws {
        let values = &stream.feat[draw * per_draw..(draw + 1) * per_draw];
        let mut sum = 0.0;
        for &x in values {
            sum += x as f64;
        }
        let value = sum / per_draw as f64;
        if !value.is_finite() {
            return Err("nonfinite mean block feature".to_string());
        }
        result.push(value);
    }
    Ok(result)
}

fn chain_feature_average(stream: &Stream) -> Result<f64> {
    mean(&block_mean_series(stream)?)
}

enum Tau {
    Closed(f64),
    Censored,
    Constant,
}

fn integrated_tau(values: &[f64]) -> Result<Tau> {
    if values.len() <= MAX_LAG {
        return Err("pilot series is too short for the registered lag window".to_string());
    }
    if values.iter().all(|&x| x == values[0]) {
        return Ok(Tau::Constant);
    }
    let center = mean(values)?;
    let count = values.len();
    let covariance_at = |lag: usize| -> f64 {
        let mut sum = 0.0;
        for i in 0..count - lag {
            sum += (values[i] - center) * (values[i + lag] - center);
        }
        // Registered biased covariance: denominator N, not N-lag.
        sum / count as f64
    };
    let c0 = covariance_at(0);
    if c0 == 0.0 {
        return Ok(Tau::Constant);
    }
    if !c0.is_finite() || c0 < 0.0 {
        return Err("invalid pilot zero-lag covariance".to_string());
    }

    let mut tau = 0.5;
    let mut upper = 2usize;
    while upper <= MAX_LAG {
        let pair = (covariance_at(upper - 1) + covariance_at(upper)) / c0;
        if !pair.is_finite() {
            return Err("nonfinite pilot autocorrelation pair".to_string());
        }
        if pair <= 0.0 {
            return Ok(Tau::Closed(tau));
        }
        tau += pair;
        upper += 2;
    }
    Ok(Tau::Censored)
}

fn pilot_series(
    label: &str,
    values: &[f64],
    is_w: bool,
    taus: &mut Vec<f64>,
    hold: &mut bool,
    constant_w: &mut usize,
) -> Result<()> {
    match integrated_tau(values)? {
        Tau::Closed(tau) => {
            if !tau.is_finite() {
                return Err(format!("nonfinite pilot tau for {label}"));
            }
            println!("PILOT {label}: tau={tau:.17e}");
            taus.push(tau);
        }
        Tau::Censored => {
            println!("PILOT {label}: CENSORED_AT_256");
            *hold = true;
        }
        Tau::Constant => {
            println!("PILOT {label}: CONSTANT_OR_ZERO_VARIANCE");
            if is_w {
                *constant_w += 1;
            }
        }
    }
    Ok(())
}

fn run_pilot(raw: &str, n: usize, score: Score, lambda: f64) -> Result<Option<usize>> {
    let mut taus = Vec::new();
    let mut hold = false;
    let mut constant_w = 0usize;

    for pair in 0..2 {
        let a = load(raw, "pilot", n, 1, 2 * pair, None)?;
        let b = load(raw, "pilot", n, 1, 2 * pair + 1, None)?;
        let paired = physical_pair(&a, &b, score, lambda)?;
        pilot_series(
            &format!("pair={pair} W"),
            &paired.w,
            true,
            &mut taus,
            &mut hold,
            &mut constant_w,
        )?;
        for (chain, stream) in [(2 * pair, &a), (2 * pair + 1, &b)] {
            let feature = block_mean_series(stream)?;
            pilot_series(
                &format!("chain={chain:02} mean_block_feature"),
                &feature,
                false,
                &mut taus,
                &mut hold,
                &mut constant_w,
            )?;
            pilot_series(
                &format!("chain={chain:02} absolute_temporal_line"),
                &stream.poly,
                false,
                &mut taus,
                &mut hold,
                &mut constant_w,
            )?;
        }
    }

    if constant_w == 2 {
        hold = true;
    }
    let max_tau = taus.iter().copied().fold(0.0, f64::max);
    let target = (8.0 * max_tau).max(4.0);
    if !target.is_finite() {
        return Err("nonfinite pilot block target".to_string());
    }

    // "The pilot starts at 8": the power-of-two search starts at B=8, while the
    // registered max(4, 8*max_tau) target can only increase it.
    let mut block = 8usize;
    while (block as f64) < target && block <= 512 {
        block *= 2;
    }
    if block > 512 {
        hold = true;
    }
    println!(
        "PILOT_SUMMARY n={n}: closed_taus={} max_tau={max_tau:.17e} target={target:.17e} B_candidate={block} constant_W={constant_w} censored_or_other_hold={hold}",
        taus.len()
    );
    if hold {
        println!("PILOT_DECISION n={n}: HOLD");
        Ok(None)
    } else {
        let warm = 4096usize.max(32 * block);
        let m0 = if n == 4 { 4096 } else { 2048 };
        let draws = m0.max(16 * block);
        println!(
            "PILOT_DECISION n={n}: FREEZE B={block} production_warm={warm} production_draws={draws}"
        );
        Ok(Some(block))
    }
}

fn prevalences(data: &[DrawData]) -> Result<(f64, f64)> {
    let mut mismatched = Vec::with_capacity(data.len());
    let mut matched = Vec::with_capacity(data.len());
    for draw in data {
        mismatched.push(mean(&draw.mismatched)?);
        matched.push(mean(&draw.matched)?);
    }
    Ok((mean(&mismatched)?, mean(&matched)?))
}

fn run_control(raw: &str, n: usize, haar_score: Score, lambda: f64) -> Result<bool> {
    let mut pairs = Vec::with_capacity(8);
    for pair in 0..8 {
        let a = load(raw, "control", n, 0, 2 * pair, None)?;
        let b = load(raw, "control", n, 0, 2 * pair + 1, None)?;
        pairs.push(physical_pair(&a, &b, haar_score, lambda)?);
    }
    let w_series: Vec<&[f64]> = pairs.iter().map(|x| x.w.as_slice()).collect();
    let s_series: Vec<&[f64]> = pairs.iter().map(|x| x.s.as_slice()).collect();
    let w = estimate(&w_series, 8)?;
    let s = estimate(&s_series, 8)?;
    let (mismatched, matched) = prevalences(&pairs)?;

    print_estimate("HAAR", "W", &w, 8);
    print_estimate("HAAR", "S", &s, 8);
    println!(
        "HAAR prevalence: mismatched={mismatched:.17e} matched={matched:.17e}"
    );
    let se_ok = w.se > 0.0;
    let symmetry_ok = s.value.abs() <= 0.008f64.max(MULTIPLIER * s.se);
    let weight_ok = w.value + MULTIPLIER * w.se >= 1.0;
    let prevalence_ok = (0.35..=0.65).contains(&mismatched);
    let ok = se_ok && symmetry_ok && weight_ok && prevalence_ok;
    println!(
        "HAAR_GATES: SE_W_positive={se_ok} symmetric_S={symmetry_ok} null_W={weight_ok} mismatched_prevalence={prevalence_ok} all={ok}"
    );
    Ok(ok)
}

#[derive(Clone, Copy)]
struct PairDiagnostic {
    w: f64,
    feature: f64,
    line: f64,
}

fn hot_cold(label: &str, floor: f64, values: &[f64]) -> Result<bool> {
    if values.len() < 4 || values.len() % 2 != 0 {
        return Err(format!("invalid hot/cold pair-mean count for {label}"));
    }
    let hot: Vec<f64> = values.iter().step_by(2).copied().collect();
    let cold: Vec<f64> = values.iter().skip(1).step_by(2).copied().collect();
    let hot_mean = mean(&hot)?;
    let cold_mean = mean(&cold)?;
    let hot_se = sample_se(&hot)?;
    let cold_se = sample_se(&cold)?;
    let difference = hot_mean - cold_mean;
    let limit = floor.max(MULTIPLIER * (hot_se * hot_se + cold_se * cold_se).sqrt());
    let ok = difference.abs() <= limit;
    println!(
        "HOT_COLD {label}: hot={hot_mean:.17e} cold={cold_mean:.17e} SE_hot={hot_se:.17e} SE_cold={cold_se:.17e} difference={difference:.17e} limit={limit:.17e} pass={ok}"
    );
    Ok(ok)
}

struct ProductionSummary {
    w: Estimate,
    core_gates_ok: bool,
}

fn run_production(
    raw: &str,
    n: usize,
    score: Score,
    lambda: f64,
    block: usize,
) -> Result<ProductionSummary> {
    let chains = if n == 4 { 64 } else { 48 };
    let pair_count = chains / 2;
    let quadruple_count = chains / 4;
    let mut physical = Vec::with_capacity(pair_count);
    let mut product = Vec::with_capacity(quadruple_count);
    let mut diagnostics = Vec::with_capacity(pair_count);

    println!(
        "PRODUCTION n={n}: chains={chains} pairs={pair_count} quadruples={quadruple_count} B={block}"
    );

    for q in 0..quadruple_count {
        // Exactly one disjoint raw quadruple is resident. Scalar per-draw series
        // from earlier quadruples do not contain raw configurations or features.
        let mut streams = Vec::with_capacity(4);
        for j in 0..4 {
            streams.push(load(raw, "prod", n, 1, 4 * q + j, Some(block))?);
        }
        let first = physical_pair(&streams[0], &streams[1], score, lambda)?;
        let second = physical_pair(&streams[2], &streams[3], score, lambda)?;

        // Artificial matched pairs are (Xa,Yb) and (Xc,Yd); crossed pairs are
        // (Xa,Yd) and (Xc,Yb). No within-chain physical matched H enters this null.
        let null = observations(
            &streams[0],
            &streams[1],
            &streams[2],
            &streams[3],
            score,
            lambda,
        )?;

        let mut feature_means = [0.0; 4];
        let mut line_means = [0.0; 4];
        for j in 0..4 {
            feature_means[j] = chain_feature_average(&streams[j])?;
            line_means[j] = mean(&streams[j].poly)?;
        }
        diagnostics.push(PairDiagnostic {
            w: mean(&first.w)?,
            feature: (feature_means[0] + feature_means[1]) / 2.0,
            line: (line_means[0] + line_means[1]) / 2.0,
        });
        diagnostics.push(PairDiagnostic {
            w: mean(&second.w)?,
            feature: (feature_means[2] + feature_means[3]) / 2.0,
            line: (line_means[2] + line_means[3]) / 2.0,
        });
        physical.push(first);
        physical.push(second);
        product.push(null);
    }

    let physical_w: Vec<&[f64]> = physical.iter().map(|x| x.w.as_slice()).collect();
    let physical_s: Vec<&[f64]> = physical.iter().map(|x| x.s.as_slice()).collect();
    let product_w: Vec<&[f64]> = product.iter().map(|x| x.w.as_slice()).collect();
    let product_s: Vec<&[f64]> = product.iter().map(|x| x.s.as_slice()).collect();
    let w = estimate(&physical_w, block)?;
    let s = estimate(&physical_s, block)?;
    let null_w = estimate(&product_w, block)?;
    let null_s = estimate(&product_s, block)?;
    let (mismatched, matched) = prevalences(&physical)?;
    let (null_mismatched, null_matched) = prevalences(&product)?;

    print_estimate("PROD", "W", &w, block);
    print_estimate("PROD", "S_diagnostic", &s, block);
    print_estimate("PRODUCT", "W", &null_w, block);
    print_estimate("PRODUCT", "S", &null_s, block);
    println!(
        "PROD prevalence: mismatched={mismatched:.17e} matched={matched:.17e}"
    );
    println!(
        "PRODUCT prevalence_descriptive: mismatched={null_mismatched:.17e} matched={null_matched:.17e}"
    );

    let production_se_ok = w.se > 0.0;
    let prevalence_ok = (0.30..=0.70).contains(&mismatched);
    let product_se_ok = null_w.se > 0.0;
    let product_symmetry_ok =
        null_s.value.abs() <= 0.008f64.max(MULTIPLIER * null_s.se);
    let product_weight_ok = null_w.value + MULTIPLIER * null_w.se >= 1.0;
    let product_ok = product_se_ok && product_symmetry_ok && product_weight_ok;

    let w_values: Vec<f64> = diagnostics.iter().map(|x| x.w).collect();
    let feature_values: Vec<f64> = diagnostics.iter().map(|x| x.feature).collect();
    let line_values: Vec<f64> = diagnostics.iter().map(|x| x.line).collect();
    let hot_cold_w = hot_cold("W", 0.008, &w_values)?;
    let hot_cold_feature = hot_cold("mean_block_feature", 0.002, &feature_values)?;
    let hot_cold_line = hot_cold("absolute_temporal_line", 0.015, &line_values)?;
    let hot_cold_ok = hot_cold_w && hot_cold_feature && hot_cold_line;

    let half_width = MULTIPLIER * w.se;
    let half_width_limit = if n == 4 { 0.006 } else { 0.008 };
    let half_width_ok = production_se_ok && half_width <= half_width_limit;

    println!(
        "PRODUCT_GATES: SE_W_positive={product_se_ok} symmetric_S={product_symmetry_ok} null_W={product_weight_ok} all={product_ok}"
    );
    println!(
        "PROD_GATES: SE_W_positive={production_se_ok} mismatched_prevalence={prevalence_ok} hot_cold={hot_cold_ok} half_width={half_width:.17e} limit={half_width_limit:.17e} half_width_pass={half_width_ok}"
    );

    Ok(ProductionSummary {
        w,
        core_gates_ok: production_se_ok
            && prevalence_ok
            && product_ok
            && hot_cold_ok
            && half_width_ok,
    })
}

fn classification(lower: f64, upper: f64, threshold: f64) -> &'static str {
    if upper < threshold {
        "EXCLUDES"
    } else if lower > threshold {
        "WITNESS_ABOVE"
    } else {
        "INCONCLUSIVE_INTERVAL"
    }
}

fn run() -> Result<()> {
    let args: Vec<String> = env::args().skip(1).collect();
    if args.len() != 2 || args[0].is_empty() {
        return Err("usage: reduce RAW_DIR N, with N equal to 4, 6, or 8".to_string());
    }
    let n = args[1]
        .parse::<usize>()
        .map_err(|_| "N must be 4, 6, or 8".to_string())?;
    if !matches!(n, 4 | 6 | 8) {
        return Err(format!("unsupported N={n}; expected 4, 6, or 8"));
    }
    let raw = &args[0];
    println!(
        "N19_REDUCTION n={n} interacting_beta={:.17e}",
        beta_for(n, 1)?
    );

    // Both scores are reconstructed before any stage-2 stream is touched.
    let haar_score = train_score(raw, n, 0)?;
    let interacting_score = train_score(raw, n, 1)?;
    let lambda = select_lambda(raw, n, interacting_score)?;

    let Some(block) = run_pilot(raw, n, interacting_score, lambda)? else {
        println!("PRIMARY INCONCLUSIVE_GATES (pilot HOLD; no held-out decision)");
        println!("SECONDARY INCONCLUSIVE_GATES (pilot HOLD; no held-out decision)");
        return Ok(());
    };

    let haar_ok = run_control(raw, n, haar_score, lambda)?;
    let production = run_production(raw, n, interacting_score, lambda, block)?;
    let gates_ok = haar_ok && production.core_gates_ok;

    let half_width = MULTIPLIER * production.w.se;
    let lower = production.w.value - half_width;
    let upper = production.w.value + half_width;
    let primary_threshold = (-1.0f64 / 45.0).exp();
    let secondary_threshold = (-1.0f64 / 80.0).exp();
    println!(
        "INTERVAL: L={lower:.17e} U={upper:.17e} half_width={half_width:.17e} primary_threshold={primary_threshold:.17e} secondary_threshold={secondary_threshold:.17e}"
    );

    if upper > 0.0 {
        let kappa_lower = (-upper.ln()).max(0.0);
        if !kappa_lower.is_finite() {
            return Err("nonfinite one-sided kappa estimate".to_string());
        }
        println!("KAPPA_LOWER max(0,-log(U))={kappa_lower:.17e}");
    } else {
        println!("KAPPA_LOWER UNDEFINED: U is nonpositive, so real -log(U) is unavailable");
        if gates_ok {
            return Err("all statistical gates passed but the registered kappa estimate is undefined"
                .to_string());
        }
    }

    println!(
        "GATES_SUMMARY: Haar={haar_ok} production_product_and_hot_cold={} all={gates_ok}",
        production.core_gates_ok
    );
    if gates_ok {
        println!(
            "PRIMARY {}",
            classification(lower, upper, primary_threshold)
        );
        println!(
            "SECONDARY {}",
            classification(lower, upper, secondary_threshold)
        );
    } else {
        println!("PRIMARY INCONCLUSIVE_GATES");
        println!("SECONDARY INCONCLUSIVE_GATES");
    }
    Ok(())
}

fn main() {
    if let Err(error) = run() {
        eprintln!("FATAL: exact N19 reduction impossible: {error}");
        std::process::exit(1);
    }
}
