//! YM-N19r: an independent reduction of YM-N19 (Claude), written from the registration
//! `ledger/evidence/YM-N19/design.md` (commit ba1451f7), the N18v1 raw format of
//! `ledger/evidence/YM-N18/README.md` and the sealed checksums only, before the producer's
//! implementation, frozen values or outcomes were read. Standard library only; streams are
//! decompressed by the external `zstd -dc`.
//!
//! Usage: reduce_claude RAW_DIR [n ...]   (default sizes 4 6 8)
use std::collections::BTreeMap;
use std::process::Command;

const MULTIPLIER: f64 = 3.8;
const MAX_LAG: usize = 256;

fn beta_of(n: usize) -> f64 {
    match n { 4 => 2.3, 6 => 2.3898, 8 => 2.4734, _ => panic!("size") }
}

fn seed(n: usize, flag: usize, stage: usize, chain: usize) -> u64 {
    3_908_110_000 + 1_000_000 * n as u64 + 100_000 * flag as u64 + 1_000 * stage as u64 + chain as u64
}

struct Stream {
    n: usize,
    draws: usize,
    times: usize,
    poly: Vec<f64>,
    feat: Vec<f32>,
}

impl Stream {
    fn block(&self, draw: usize, time: usize) -> &[f32] {
        let b = self.n * self.n * self.n;
        let start = (draw * self.times + time) * b;
        &self.feat[start..start + b]
    }
    fn block_mean_series(&self) -> Vec<f64> {
        let per = self.times * self.n * self.n * self.n;
        (0..self.draws).map(|k| self.feat[k * per..(k + 1) * per].iter().map(|&v| v as f64).sum::<f64>() / per as f64).collect()
    }
}

/// Registered (stage number, warm-up, draws, stride, mode) for a stage name, size and flag.
fn stage_parameters(stage: &str, n: usize, flag: usize, block: usize) -> (usize, u64, usize, u64, &'static str) {
    let m0 = if n == 4 { 4096 } else { 2048 };
    match (stage, flag) {
        ("train", 0) => (1, 2, 512, 1, "single"),
        ("train", 1) => (1, 2048, 512, 8, "single"),
        ("lambda", 1) => (2, 4096, 1024, 4, "full"),
        ("pilot", 1) => (3, 4096, 2048, 4, "full"),
        ("control", 0) => (4, 2, 512, 1, "full"),
        ("prod", 1) => (5, (32 * block as u64).max(4096), (16 * block).max(m0), 4, "full"),
        _ => panic!("stage {stage} flag {flag}"),
    }
}

fn load(raw: &str, stage: &str, n: usize, flag: usize, chain: usize, block: usize) -> Stream {
    let name = format!("{stage}-n{n}-b{flag}-c{chain:02}.zst");
    let out = Command::new("zstd").args(["-dc", &format!("{raw}/{name}")]).output().expect("zstd");
    assert!(out.status.success(), "{name}: zstd failed");
    let bytes = out.stdout;
    let eol = bytes.iter().position(|&c| c == b'\n').expect("header");
    let header = std::str::from_utf8(&bytes[..eol]).expect("ascii header");
    let field = |key: &str| -> String {
        header.split_whitespace().find_map(|f| f.strip_prefix(&format!("{key}="))).unwrap_or_else(|| panic!("{name}: no {key}")).to_string()
    };
    let (s, warm, draws, stride, mode) = stage_parameters(stage, n, flag, block);
    let start = if mode == "single" {
        if chain % 2 == 0 { "hot" } else { "cold" }
    } else if (chain / 2) % 2 == 0 { "hot" } else { "cold" };
    let beta: f64 = field("beta").parse().unwrap();
    let want_beta = if flag == 1 { beta_of(n) } else { 0.0 };
    assert!(header.starts_with("N18v1 "), "{name}: format tag");
    assert!((beta - want_beta).abs() < 1e-12, "{name}: beta {beta}");
    assert_eq!(field("n").parse::<usize>().unwrap(), n, "{name}: n");
    assert_eq!(field("seed").parse::<u64>().unwrap(), seed(n, flag, s, chain), "{name}: seed");
    assert_eq!(field("start"), start, "{name}: start");
    assert_eq!(field("warm").parse::<u64>().unwrap(), warm, "{name}: warm-up");
    assert_eq!(field("draws").parse::<usize>().unwrap(), draws, "{name}: draws");
    assert_eq!(field("stride").parse::<u64>().unwrap(), stride, "{name}: stride");
    assert_eq!(field("mode"), mode, "{name}: mode");
    let times = if mode == "full" { n } else { 1 };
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
    Stream { n, draws, times, poly, feat }
}

fn score(a: &[f32], b: &[f32], m: f64) -> f64 {
    a.iter().zip(b).map(|(&x, &y)| (x as f64 - m) * (y as f64 - m)).sum::<f64>() / a.len() as f64
}

fn mean(v: &[f64]) -> f64 {
    v.iter().sum::<f64>() / v.len() as f64
}

fn sample_se(v: &[f64]) -> f64 {
    let m = mean(v);
    ((v.iter().map(|x| (x - m) * (x - m)).sum::<f64>() / (v.len() as f64 - 1.0)) / v.len() as f64).sqrt()
}

fn batch_se(series: &[Vec<f64>], size: usize) -> f64 {
    let batches: Vec<f64> = series.iter().flat_map(|s| s.chunks_exact(size).map(mean)).collect();
    sample_se(&batches)
}

/// (mean of pair means, SE = max of pair, B and 2B batch errors, the three parts)
fn estimate(series: &[Vec<f64>], block: usize) -> (f64, f64, [f64; 3]) {
    let means: Vec<f64> = series.iter().map(|s| mean(s)).collect();
    let parts = [sample_se(&means), batch_se(series, block), batch_se(series, 2 * block)];
    (mean(&means), parts.iter().cloned().fold(0.0, f64::max), parts)
}

enum Tau {
    Closed(f64),
    Censored,
    Constant,
}

fn tau(x: &[f64]) -> Tau {
    let n = x.len();
    let m = mean(x);
    let c = |l: usize| (0..n - l).map(|i| (x[i] - m) * (x[i + l] - m)).sum::<f64>() / n as f64;
    let c0 = c(0);
    if c0 == 0.0 {
        return Tau::Constant;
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
    Tau::Censored
}

/// Per draw: the D(t) values over the n origins for observations (Xa,Yb), (Xc,Yd) against
/// the swapped pairs (Xa,Yd), (Xc,Yb); and the crossed prevalence per draw.
fn d_values(a: &Stream, b: &Stream, c: &Stream, d: &Stream, m: f64, u: f64) -> (Vec<Vec<f64>>, Vec<f64>) {
    let n = a.n;
    let mut all = Vec::with_capacity(a.draws);
    let mut crossed = Vec::with_capacity(a.draws);
    for k in 0..a.draws {
        let mut ds = Vec::with_capacity(n);
        let mut x = 0.0;
        for t in 0..n {
            let t2 = (t + n / 2) % n;
            let h = |p: &Stream, q: &Stream| if score(p.block(k, t), q.block(k, t2), m) > u { 1.0 } else { 0.0 };
            let (m1, m2, c1, c2) = (h(a, b), h(c, d), h(a, d), h(c, b));
            ds.push((m1 + m2 - c1 - c2) / 2.0);
            x += (c1 + c2) / 2.0;
        }
        all.push(ds);
        crossed.push(x / n as f64);
    }
    (all, crossed)
}

fn weight(ds: &[Vec<f64>], lambda: f64) -> Vec<f64> {
    ds.iter().map(|d| d.iter().map(|&x| (-lambda * x).exp()).sum::<f64>() / d.len() as f64).collect()
}

fn sinh_series(ds: &[Vec<f64>], lambda: f64) -> Vec<f64> {
    ds.iter().map(|d| d.iter().map(|&x| (lambda * x).sinh()).sum::<f64>() / d.len() as f64).collect()
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let raw = args.first().expect("RAW_DIR").clone();
    let sizes: Vec<usize> = if args.len() > 1 { args[1..].iter().map(|s| s.parse().unwrap()).collect() } else { vec![4, 6, 8] };
    let threshold = (-1.0f64 / 45.0).exp();
    let secondary = (-1.0f64 / 80.0).exp();
    println!("YM-N19r independent reduction (Claude); registration ba1451f7, N18v1 format; thresholds exp(-1/45) = {threshold:.10}, exp(-1/80) = {secondary:.10}");
    for &n in &sizes {
        println!("\n== size n = {n}, beta = {}", beta_of(n));
        // Stage 1: scores.
        let mut params: BTreeMap<usize, (f64, f64)> = BTreeMap::new();
        for flag in [1usize, 0] {
            let chains: Vec<Stream> = (0..4).map(|j| load(&raw, "train", n, flag, j, 0)).collect();
            let all: Vec<f64> = chains[0].feat.iter().chain(chains[1].feat.iter()).map(|&v| v as f64).collect();
            let m = all.iter().sum::<f64>() / all.len() as f64;
            let mut products: Vec<f64> = (0..chains[2].draws).map(|k| score(chains[2].block(k, 0), chains[3].block(k, 0), m)).collect();
            products.sort_by(|x, y| x.partial_cmp(y).unwrap());
            let half = products.len() / 2;
            let u = (products[half - 1] + products[half]) / 2.0;
            println!("score flag={flag}: m = {m:.17e}  u = {u:.17e}");
            params.insert(flag, (m, u));
        }
        let (m1, u1) = params[&1];
        let (m0, u0) = params[&0];
        // Stage 2: lambda on four independent matched pairs.
        let lam_chains: Vec<Stream> = (0..8).map(|j| load(&raw, "lambda", n, 1, j, 0)).collect();
        let lam_d: Vec<Vec<Vec<f64>>> = (0..4).map(|p| d_values(&lam_chains[2 * p], &lam_chains[2 * p], &lam_chains[2 * p + 1], &lam_chains[2 * p + 1], m1, u1).0).collect();
        drop(lam_chains);
        let mut best = (f64::INFINITY, 0.0);
        let mut row = Vec::new();
        for k in 1..=8 {
            let lambda = k as f64 / 8.0;
            let all: Vec<f64> = lam_d.iter().flat_map(|ds| weight(ds, lambda)).collect();
            let w = mean(&all);
            row.push(format!("{k}/8:{w:.8}"));
            if w < best.0 {
                best = (w, lambda);
            }
        }
        let lambda = best.1;
        println!("lambda grid (mean W over the four stage-2 pairs): {}", row.join(" "));
        println!("lambda = {lambda} (smallest mean W; ties to the smaller value by strict comparison in increasing order)");
        // Stage 3: pilot.
        let pilot: Vec<Stream> = (0..4).map(|j| load(&raw, "pilot", n, 1, j, 0)).collect();
        let mut taus = Vec::new();
        let (mut hold, mut constant_w) = (false, 0);
        for p in 0..2 {
            let (a, b) = (&pilot[2 * p], &pilot[2 * p + 1]);
            let w = weight(&d_values(a, a, b, b, m1, u1).0, lambda);
            let mut series = vec![(format!("pair {p} W"), w)];
            for (side, s) in [("left", a), ("right", b)] {
                series.push((format!("pair {p} {side} block mean"), s.block_mean_series()));
                series.push((format!("pair {p} {side} |P|"), s.poly.clone()));
            }
            for (label, x) in series {
                match tau(&x) {
                    Tau::Closed(t) => { println!("pilot {label}: tau = {t:.6}"); taus.push(t); }
                    Tau::Censored => { println!("pilot {label}: censored at lag {MAX_LAG}: HOLD"); hold = true; }
                    Tau::Constant => { println!("pilot {label}: constant (flagged)"); if label.ends_with(" W") { constant_w += 1; } }
                }
            }
        }
        drop(pilot);
        if constant_w == 2 { hold = true; }
        let largest = taus.iter().cloned().fold(0.0, f64::max);
        let mut block = 1usize;
        while (block as f64) < (8.0 * largest).max(4.0) { block *= 2; }
        if block > 512 { hold = true; }
        let m0size = if n == 4 { 4096 } else { 2048 };
        println!("pilot: largest tau = {largest:.6}; B = {block}; production draws {} and warm-up {}{}", (16 * block).max(m0size), (32 * block).max(4096), if hold { ": HOLD" } else { "" });
        // Stage 4: Haar null.
        let control: Vec<Stream> = (0..16).map(|j| load(&raw, "control", n, 0, j, 0)).collect();
        let (mut hw, mut hs, mut hx) = (Vec::new(), Vec::new(), Vec::new());
        for p in 0..8 {
            let (ds, cross) = d_values(&control[2 * p], &control[2 * p], &control[2 * p + 1], &control[2 * p + 1], m0, u0);
            hw.push(weight(&ds, lambda));
            hs.push(sinh_series(&ds, lambda));
            hx.push(mean(&cross));
        }
        drop(control);
        let (w0, sew0, _) = estimate(&hw, 8);
        let (s0, ses0, _) = estimate(&hs, 8);
        let prev0 = mean(&hx);
        let haar_ok = s0.abs() <= (0.008f64).max(MULTIPLIER * ses0) && w0 + MULTIPLIER * sew0 >= 1.0 && (0.35..=0.65).contains(&prev0);
        println!("Haar null: mean W = {w0:.6} (SE {sew0:.6}), mean S = {s0:+.6} (SE {ses0:.6}), crossed prevalence {prev0:.4}: {}", if haar_ok { "passes" } else { "FAILS" });
        if hold {
            println!("classification n={n}: INCONCLUSIVE (held at the pilot)");
            continue;
        }
        // Stage 5: production, by quadruples.
        let chains_total = if n == 4 { 64 } else { 48 };
        let (mut pw, mut px, mut nw, mut ns) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
        let (mut feature, mut polys) = (Vec::new(), Vec::new());
        for q in 0..chains_total / 4 {
            let c: Vec<Stream> = (0..4).map(|i| load(&raw, "prod", n, 1, 4 * q + i, block)).collect();
            for p in 0..2 {
                let (a, b) = (&c[2 * p], &c[2 * p + 1]);
                let (ds, cross) = d_values(a, a, b, b, m1, u1);
                pw.push(weight(&ds, lambda));
                px.push(mean(&cross));
                feature.push((mean(&a.block_mean_series()) + mean(&b.block_mean_series())) / 2.0);
                polys.push((mean(&a.poly) + mean(&b.poly)) / 2.0);
            }
            let (ds, _) = d_values(&c[0], &c[1], &c[2], &c[3], m1, u1);
            nw.push(weight(&ds, lambda));
            ns.push(sinh_series(&ds, lambda));
        }
        let (w, se, parts) = estimate(&pw, block);
        let (lo, hi) = (w - MULTIPLIER * se, w + MULTIPLIER * se);
        let half_gate = if n == 4 { 0.006 } else { 0.008 };
        let half_ok = se > 0.0 && MULTIPLIER * se <= half_gate;
        let prev = mean(&px);
        let prev_ok = (0.30..=0.70).contains(&prev);
        let (wn, sewn, _) = estimate(&nw, block);
        let (sn, sesn, _) = estimate(&ns, block);
        let null_ok = sn.abs() <= (0.008f64).max(MULTIPLIER * sesn) && wn + MULTIPLIER * sewn >= 1.0;
        println!("production: {} pairs, {} draws per chain, B = {block}", pw.len(), pw[0].len());
        println!("mean W = {w:.8}  SE = {se:.8} (pairs {:.8}, B {:.8}, 2B {:.8})  interval [{lo:.8}, {hi:.8}]  half-width {:.6} (gate {half_gate}): {}", parts[0], parts[1], parts[2], MULTIPLIER * se, if half_ok { "passes" } else { "FAILS" });
        println!("crossed prevalence {prev:.4} (gate [0.30, 0.70]): {}", if prev_ok { "passes" } else { "FAILS" });
        println!("product null: mean W = {wn:.6} (SE {sewn:.6}), mean S = {sn:+.6} (SE {sesn:.6}): {}", if null_ok { "passes" } else { "FAILS" });
        let mut hc_ok = true;
        for (label, values, floor) in [("W", pw.iter().map(|s| mean(s)).collect::<Vec<_>>(), 0.008f64), ("block feature", feature.clone(), 0.002f64), ("|P|", polys.clone(), 0.015f64)] {
            let hot: Vec<f64> = values.iter().enumerate().filter(|(p, _)| p % 2 == 0).map(|(_, v)| *v).collect();
            let cold: Vec<f64> = values.iter().enumerate().filter(|(p, _)| p % 2 == 1).map(|(_, v)| *v).collect();
            let diff = mean(&hot) - mean(&cold);
            let limit = floor.max(MULTIPLIER * (sample_se(&hot).powi(2) + sample_se(&cold).powi(2)).sqrt());
            let ok = diff.abs() <= limit;
            hc_ok &= ok;
            println!("hot-cold {label}: hot {:.6} cold {:.6} difference {diff:+.6} limit {limit:.6}: {}", mean(&hot), mean(&cold), if ok { "passes" } else { "FAILS" });
        }
        let gates = haar_ok && null_ok && prev_ok && hc_ok && half_ok;
        let classify = |thr: f64| if !gates { "INCONCLUSIVE_GATES" } else if hi < thr { "EXCLUDES" } else if lo > thr { "WITNESS_ABOVE" } else { "INCONCLUSIVE_INTERVAL" };
        println!("gates: Haar {haar_ok}, null {null_ok}, prevalence {prev_ok}, hot-cold {hc_ok}, half-width {half_ok}");
        println!("classification n={n}: primary (exp(-1/45)) {}; secondary (exp(-1/80)) {}", classify(threshold), classify(secondary));
        if gates {
            println!("one-sided lower estimate for kappa: max(0, -log U) = {:.6e}", (-hi.ln()).max(0.0));
        }
    }
}
