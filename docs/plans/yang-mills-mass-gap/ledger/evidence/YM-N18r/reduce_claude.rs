//! YM-N18r: an independent reduction of YM-N18 (Claude), written from `design.md` and the raw
//! format in `README.md` only, before the producer's reducer, numbers or disposition were read.
//! Standard library only; streams are decompressed by the external `zstd -dc`.
//!
//! Usage: reduce_claude RAW_DIR [FROZEN_PARAMETERS]
//! FROZEN_PARAMETERS, if given, holds lines `n b m u` (decimal binary64) that replace the
//! parameters derived here from the training chains; the derived ones are printed either way.
use std::collections::BTreeMap;
use std::fs;
use std::process::Command;

const SIZES: [usize; 2] = [4, 6];
const MULTIPLIER: f64 = 3.5;
const HALF_WIDTH_GATE: f64 = 0.025;
const MAX_LAG: usize = 256;

struct Stream {
    name: String,
    n: usize,
    draws: usize,
    times: usize,
    poly: Vec<f64>,
    feat: Vec<f32>, // draws * times * n^3, time-major within a draw
}

impl Stream {
    fn block(&self, draw: usize, time: usize) -> &[f32] {
        let b = self.n * self.n * self.n;
        let start = (draw * self.times + time) * b;
        &self.feat[start..start + b]
    }
}

fn seed(n: usize, flag: usize, stage: usize, chain: usize) -> u64 {
    3_402_110_000 + 1_000_000 * n as u64 + 100_000 * flag as u64 + 1_000 * stage as u64 + chain as u64
}

/// Expected header for a stream; `prod_block` is the production block length B for production.
fn expected(stage: &str, n: usize, flag: usize, chain: usize, prod_block: usize) -> String {
    let (s, warm, draws, stride, mode, start) = match (stage, flag) {
        ("train", 1) => (1, 1024, 512, 8, "single", if chain % 2 == 0 { "hot" } else { "cold" }),
        ("train", 0) => (1, 2, 512, 1, "single", if chain % 2 == 0 { "hot" } else { "cold" }),
        ("pilot", 1) => (2, 2048, 2048, 4, "full", if (chain / 2) % 2 == 0 { "hot" } else { "cold" }),
        ("prod", 1) => (3, (32 * prod_block).max(2048), (16 * prod_block).max(1024), 4, "full", if (chain / 2) % 2 == 0 { "hot" } else { "cold" }),
        ("control", 0) => (4, 2, 256, 1, "full", if (chain / 2) % 2 == 0 { "hot" } else { "cold" }),
        _ => panic!("unknown stage {stage} flag {flag}"),
    };
    let beta = if flag == 1 { "2.3" } else { "0" };
    format!("N18v1 n={n} beta={beta} seed={} start={start} warm={warm} draws={draws} stride={stride} mode={mode}", seed(n, flag, s, chain))
}

fn load(raw: &str, stage: &str, n: usize, flag: usize, chain: usize, prod_block: usize) -> Stream {
    let name = format!("{stage}-n{n}-b{flag}-c{chain:02}.zst");
    let out = Command::new("zstd").args(["-dc", &format!("{raw}/{name}")]).output().expect("zstd");
    assert!(out.status.success(), "{name}: zstd failed");
    let bytes = out.stdout;
    let eol = bytes.iter().position(|&c| c == b'\n').expect("header");
    let header = std::str::from_utf8(&bytes[..eol]).expect("ascii header");
    let want = expected(stage, n, flag, chain, prod_block);
    assert_eq!(header, want, "{name}: header");
    let field = |key: &str| -> u64 {
        header.split_whitespace().find_map(|f| f.strip_prefix(&format!("{key}="))).unwrap().parse().unwrap()
    };
    let (warm, draws, stride) = (field("warm"), field("draws") as usize, field("stride"));
    let times = if header.ends_with("mode=full") { n } else { 1 };
    let b = n * n * n;
    let record = 12 + times * (1 + 4 * b);
    let body = &bytes[eol + 1..];
    assert_eq!(body.len(), draws * record, "{name}: record count");
    let mut poly = Vec::with_capacity(draws);
    let mut feat = Vec::with_capacity(draws * times * b);
    for k in 0..draws {
        let r = &body[k * record..(k + 1) * record];
        let units = u32::from_le_bytes(r[0..4].try_into().unwrap()) as u64;
        assert_eq!(units, warm + (k as u64 + 1) * stride, "{name}: units at draw {k}");
        let p = f64::from_le_bytes(r[4..12].try_into().unwrap());
        if times == 1 {
            assert_eq!(p, -1.0, "{name}: training sentinel");
        } else {
            assert!(p.is_finite() && (0.0..=1.0 + 1e-12).contains(&p), "{name}: |P| at draw {k}");
        }
        poly.push(p);
        for t in 0..times {
            let base = 12 + t * (1 + 4 * b) + 1;
            for i in 0..b {
                let v = f32::from_le_bytes(r[base + 4 * i..base + 4 * i + 4].try_into().unwrap());
                assert!(v.is_finite(), "{name}: feature");
                feat.push(v);
            }
        }
    }
    Stream { name, n, draws, times, poly, feat }
}

fn score(a: &[f32], b: &[f32], m: f64) -> f64 {
    a.iter().zip(b).map(|(&x, &y)| (x as f64 - m) * (y as f64 - m)).sum::<f64>() / a.len() as f64
}

fn mean(v: &[f64]) -> f64 {
    v.iter().sum::<f64>() / v.len() as f64
}

fn sample_se(v: &[f64]) -> f64 {
    let m = mean(v);
    let var = v.iter().map(|x| (x - m) * (x - m)).sum::<f64>() / (v.len() as f64 - 1.0);
    (var / v.len() as f64).sqrt()
}

/// Pooled standard error of nonoverlapping successive batch means of size `size` within each series.
fn batch_se(series: &[Vec<f64>], size: usize) -> f64 {
    let batches: Vec<f64> = series.iter().flat_map(|s| s.chunks_exact(size).map(mean)).collect();
    sample_se(&batches)
}

/// Pilot rule: biased covariances (denominator N), pairs of lags added while positive, up to lag 256.
enum Tau {
    Closed(f64),
    Unclosed,
    ZeroVariance,
}

fn tau(x: &[f64]) -> Tau {
    let n = x.len();
    let m = mean(x);
    let c = |l: usize| (0..n - l).map(|i| (x[i] - m) * (x[i + l] - m)).sum::<f64>() / n as f64;
    let c0 = c(0);
    if c0 == 0.0 {
        return Tau::ZeroVariance;
    }
    let mut t = 0.5;
    let mut upper = 2;
    while upper <= MAX_LAG {
        let pair = (c(upper - 1) + c(upper)) / c0;
        if pair <= 0.0 {
            return Tau::Closed(t);
        }
        t += pair;
        upper += 2;
    }
    Tau::Unclosed
}

struct Draws {
    d: Vec<f64>,          // the matched-minus-crossed event per draw, averaged over origins
    crossed: Vec<f64>,    // the crossed (mismatched) prevalence per draw
    matched: Vec<f64>,    // the matched prevalence per draw
}

/// One D per draw for the observations (X from `a`, Y from `b`) and (X from `c`, Y from `d`),
/// against the crossed pairs (X from a, Y from d) and (X from c, Y from b).
fn events(a: &Stream, b: &Stream, c: &Stream, d: &Stream, m: f64, u: f64) -> Draws {
    let n = a.n;
    let (mut dd, mut cross, mut mat) = (Vec::new(), Vec::new(), Vec::new());
    for k in 0..a.draws {
        let (mut s, mut x, mut y) = (0.0, 0.0, 0.0);
        for t in 0..n {
            let t2 = (t + n / 2) % n;
            let h = |p: &Stream, q: &Stream| if score(p.block(k, t), q.block(k, t2), m) > u { 1.0 } else { 0.0 };
            let (m1, m2, c1, c2) = (h(a, b), h(c, d), h(a, d), h(c, b));
            s += (m1 + m2 - c1 - c2) / 2.0;
            x += (c1 + c2) / 2.0;
            y += (m1 + m2) / 2.0;
        }
        dd.push(s / n as f64);
        cross.push(x / n as f64);
        mat.push(y / n as f64);
    }
    Draws { d: dd, crossed: cross, matched: mat }
}

fn block_mean_series(s: &Stream) -> Vec<f64> {
    let per = s.times * s.n * s.n * s.n;
    (0..s.draws).map(|k| s.feat[k * per..(k + 1) * per].iter().map(|&v| v as f64).sum::<f64>() / per as f64).collect()
}

struct Estimate {
    value: f64,
    se: f64,
    se_parts: [f64; 3],
}

fn estimate(series: &[Vec<f64>], block: usize) -> Estimate {
    let means: Vec<f64> = series.iter().map(|s| mean(s)).collect();
    let parts = [sample_se(&means), batch_se(series, block), batch_se(series, 2 * block)];
    Estimate { value: mean(&means), se: parts.iter().cloned().fold(0.0, f64::max), se_parts: parts }
}

fn allowance(d: f64) -> f64 {
    -0.5 * ((1.0 + (-d).exp()) / 2.0).ln()
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let raw = args.first().expect("RAW_DIR").clone();
    let overrides: BTreeMap<(usize, usize), (f64, f64)> = args.get(1).map(|p| {
        fs::read_to_string(p).unwrap().lines().filter(|l| !l.trim().is_empty() && !l.starts_with('#')).map(|l| {
            let f: Vec<&str> = l.split_whitespace().collect();
            ((f[0].parse().unwrap(), f[1].parse().unwrap()), (f[2].parse().unwrap(), f[3].parse().unwrap()))
        }).collect()
    }).unwrap_or_default();
    println!("YM-N18r independent reduction (Claude); design.md and README.md at c2b46188");

    // Training: the frozen center m and median u for each (n, flag).
    let mut params: BTreeMap<(usize, usize), (f64, f64)> = BTreeMap::new();
    for &n in &SIZES {
        for flag in [1usize, 0] {
            let chains: Vec<Stream> = (0..4).map(|j| load(&raw, "train", n, flag, j, 0)).collect();
            let all: Vec<f64> = chains[0].feat.iter().chain(chains[1].feat.iter()).map(|&v| v as f64).collect();
            let m = all.iter().sum::<f64>() / all.len() as f64;
            let mut products: Vec<f64> = (0..chains[2].draws).map(|k| score(chains[2].block(k, 0), chains[3].block(k, 0), m)).collect();
            products.sort_by(|x, y| x.partial_cmp(y).unwrap());
            let half = products.len() / 2;
            let u = (products[half - 1] + products[half]) / 2.0;
            println!("training n={n} flag={flag}: m = {m:.17e}  u = {u:.17e}  ({} products, {} center observations)", products.len(), all.len());
            let used = *overrides.get(&(n, flag)).unwrap_or(&(m, u));
            if overrides.contains_key(&(n, flag)) {
                println!("  frozen parameters used: m = {:.17e}  u = {:.17e}", used.0, used.1);
            }
            params.insert((n, flag), used);
        }
    }

    // Pilot: ten estimates per size and the block length.
    let mut blocks: BTreeMap<usize, Option<usize>> = BTreeMap::new();
    for &n in &SIZES {
        let (m, u) = params[&(n, 1)];
        let chains: Vec<Stream> = (0..4).map(|j| load(&raw, "pilot", n, 1, j, 0)).collect();
        let mut taus = Vec::new();
        let mut hold = false;
        let mut constant_d = 0;
        for p in 0..2 {
            let (a, b) = (&chains[2 * p], &chains[2 * p + 1]);
            let ev = events(a, a, b, b, m, u);
            let mut series = vec![(format!("pair {p} D"), ev.d)];
            for s in [a, b] {
                series.push((format!("{} block mean", s.name), block_mean_series(s)));
                series.push((format!("{} |P|", s.name), s.poly.clone()));
            }
            for (label, x) in series {
                match tau(&x) {
                    Tau::Closed(t) => {
                        println!("pilot n={n} {label}: tau = {t:.6}");
                        taus.push(t);
                    }
                    Tau::Unclosed => {
                        println!("pilot n={n} {label}: window not closed by lag {MAX_LAG}: HOLD");
                        hold = true;
                    }
                    Tau::ZeroVariance => {
                        println!("pilot n={n} {label}: zero variance (flagged)");
                        if label.ends_with(" D") {
                            constant_d += 1;
                        }
                    }
                }
            }
        }
        if constant_d == 2 {
            hold = true;
        }
        let largest = taus.iter().cloned().fold(0.0, f64::max);
        let target = (8.0 * largest).max(4.0);
        let mut b = 1usize;
        while (b as f64) < target {
            b *= 2;
        }
        let decision = if hold || b > 512 { None } else { Some(b) };
        println!("pilot n={n}: {} estimates, largest tau = {largest:.6}, B = {b}, M = {}, warm-up = {}{}", taus.len(), (16 * b).max(1024), (32 * b).max(2048), if decision.is_none() { ": HOLD" } else { "" });
        blocks.insert(n, decision);
    }

    // Haar control, production, product null, hot-cold, decision.
    let primary = (allowance(1.0 / 45.0) / 2.0).sqrt();
    let secondary = [("product reference d/2 at 1/45", ((1.0 / 45.0) / 4.0f64).sqrt()), ("swap B(d,0) at 1/80", (allowance(1.0 / 80.0) / 2.0).sqrt()), ("product reference d/2 at 1/80", ((1.0 / 80.0) / 4.0f64).sqrt())];
    println!("\nthresholds for v: primary sqrt(B(1/45,0)/2) = {primary:.10}; {}", secondary.iter().map(|(l, t)| format!("{l}: {t:.10}")).collect::<Vec<_>>().join("; "));
    for &n in &SIZES {
        println!("\n== size n = {n}");
        let (m0, u0) = params[&(n, 0)];
        let control: Vec<Stream> = (0..16).map(|j| load(&raw, "control", n, 0, j, 0)).collect();
        let ctrl: Vec<Draws> = (0..8).map(|p| events(&control[2 * p], &control[2 * p], &control[2 * p + 1], &control[2 * p + 1], m0, u0)).collect();
        let e0 = estimate(&ctrl.iter().map(|x| x.d.clone()).collect::<Vec<_>>(), 8);
        let prev0 = mean(&ctrl.iter().map(|x| mean(&x.crossed)).collect::<Vec<_>>());
        let haar_ok = e0.value.abs() <= (0.03f64).max(MULTIPLIER * e0.se) && (0.35..=0.65).contains(&prev0);
        println!("Haar control: v0 = {:+.6}  SE0 = {:.6} (pairs {:.6}, B=8 {:.6}, 16 {:.6})  crossed prevalence {prev0:.4}: {}", e0.value, e0.se, e0.se_parts[0], e0.se_parts[1], e0.se_parts[2], if haar_ok { "passes" } else { "FAILS" });
        let Some(b) = blocks[&n] else {
            println!("size held at the pilot: INCONCLUSIVE (no production decision)");
            continue;
        };
        let (m, u) = params[&(n, 1)];
        let prod: Vec<Stream> = (0..32).map(|j| load(&raw, "prod", n, 1, j, b)).collect();
        println!("production: 32 chains, {} draws each, block B = {b}", prod[0].draws);
        let pairs: Vec<Draws> = (0..16).map(|p| events(&prod[2 * p], &prod[2 * p], &prod[2 * p + 1], &prod[2 * p + 1], m, u)).collect();
        let e = estimate(&pairs.iter().map(|x| x.d.clone()).collect::<Vec<_>>(), b);
        let prev = mean(&pairs.iter().map(|x| mean(&x.crossed)).collect::<Vec<_>>());
        let matched = mean(&pairs.iter().map(|x| mean(&x.matched)).collect::<Vec<_>>());
        let nulls: Vec<Draws> = (0..8).map(|q| events(&prod[4 * q], &prod[4 * q + 1], &prod[4 * q + 2], &prod[4 * q + 3], m, u)).collect();
        let en = estimate(&nulls.iter().map(|x| x.d.clone()).collect::<Vec<_>>(), b);
        let null_ok = en.value.abs() <= (0.03f64).max(MULTIPLIER * en.se);
        let prev_ok = (0.30..=0.70).contains(&prev);
        println!("primary: v = {:+.6}  SE = {:.6} (pairs {:.6}, B {:.6}, 2B {:.6})  interval [{:+.6}, {:+.6}]  half-width {:.6}", e.value, e.se, e.se_parts[0], e.se_parts[1], e.se_parts[2], e.value - MULTIPLIER * e.se, e.value + MULTIPLIER * e.se, MULTIPLIER * e.se);
        println!("prevalences: matched {matched:.4}, crossed {prev:.4} (gate [0.30, 0.70]: {})", if prev_ok { "passes" } else { "FAILS" });
        println!("product null: v_null = {:+.6}  SE_null = {:.6} (quadruples {:.6}, B {:.6}, 2B {:.6}): {}", en.value, en.se, en.se_parts[0], en.se_parts[1], en.se_parts[2], if null_ok { "passes" } else { "FAILS" });
        // Hot-cold contrasts on independent pair means.
        let mut contrasts_ok = true;
        for (label, floor) in [("D", 0.03f64), ("block feature", 0.002f64), ("|P|", 0.015f64)] {
            let pair_value = |p: usize| -> f64 {
                match label {
                    "D" => mean(&pairs[p].d),
                    "block feature" => (mean(&block_mean_series(&prod[2 * p])) + mean(&block_mean_series(&prod[2 * p + 1]))) / 2.0,
                    _ => (mean(&prod[2 * p].poly) + mean(&prod[2 * p + 1].poly)) / 2.0,
                }
            };
            let hot: Vec<f64> = (0..16).filter(|p| p % 2 == 0).map(pair_value).collect();
            let cold: Vec<f64> = (0..16).filter(|p| p % 2 == 1).map(pair_value).collect();
            let diff = mean(&hot) - mean(&cold);
            let limit = floor.max(MULTIPLIER * (sample_se(&hot).powi(2) + sample_se(&cold).powi(2)).sqrt());
            let ok = diff.abs() <= limit;
            contrasts_ok &= ok;
            println!("hot-cold {label}: hot {:.6} cold {:.6} difference {diff:+.6} limit {limit:.6}: {}", mean(&hot), mean(&cold), if ok { "passes" } else { "FAILS" });
        }
        let half_ok = e.se > 0.0 && MULTIPLIER * e.se <= HALF_WIDTH_GATE;
        let gates = haar_ok && null_ok && prev_ok && contrasts_ok && half_ok;
        let (low, high) = (e.value - MULTIPLIER * e.se, e.value + MULTIPLIER * e.se);
        let side = |thr: f64| if low > thr { "exceeds" } else if high < thr { "below" } else { "straddles" };
        println!("gates: Haar {haar_ok}, null {null_ok}, prevalence {prev_ok}, hot-cold {contrasts_ok}, half-width {half_ok}");
        if gates {
            let primary_text = match side(primary) {
                "exceeds" => "the event statistically EXCEEDS the largest swap-based allowance on this box",
                "below" => "the registered positive-direction event did NOT REACH the budget",
                _ => "INCONCLUSIVE at this precision",
            };
            println!("classification n={n}: {primary_text} (primary threshold {primary:.6})");
            println!("secondary: {}", secondary.iter().map(|(l, t)| format!("{l} ({t:.6}): {}", side(*t))).collect::<Vec<_>>().join("; "));
            println!("one-sided lower estimate of the discarded relative entropy: 2 max(0, v_low)^2 = {:.6e}", 2.0 * low.max(0.0).powi(2));
        } else {
            println!("classification n={n}: INCONCLUSIVE (a gate fails)");
        }
    }
}
