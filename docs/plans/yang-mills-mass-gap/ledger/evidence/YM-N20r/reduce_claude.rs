//! YM-N20r: an independent reduction of YM-N20 (Claude), written from the registration
//! `ledger/evidence/YM-N20/design.md` (7918a94f), the frozen record format `format.md`
//! (0cc7145a) and the sealed blind list only, before the producer's reducer, frozen marginals,
//! fits, pilot or outcomes were read. Standard library only; `zstd -dc` decompresses.
//!
//! Usage: reduce_claude RAW_DIR n
use std::process::Command;

const MULTIPLIER: f64 = 3.8;
const CAP: usize = 128;
const A_GRID: [f64; 8] = [0.0, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0];
const B_GRID: [f64; 6] = [0.0, 0.125, 0.25, 0.5, 0.75, 1.0];

fn beta_text(n: usize, c: usize) -> &'static str {
    match (n, c) { (_, 0) => "0", (6, 1) => "2.3898", (8, 1) => "2.4734", _ => panic!("cell") }
}

struct Chain {
    n: usize,
    draws: usize,
    diag: Vec<[f64; 3]>,
    sums: Vec<[[f64; 3]; 2]>, // per draw, slice 0 and slice n/2
    blocks: Vec<f32>,         // per draw: slice 0 then slice n/2, n^3 each
}

impl Chain {
    fn block(&self, draw: usize, slice: usize) -> &[f32] {
        let b = self.n * self.n * self.n;
        let start = (2 * draw + slice) * b;
        &self.blocks[start..start + b]
    }
}

fn stage_parameters(stage: usize, c: usize, block: usize) -> (u64, usize, u64) {
    match (stage, c) {
        (1, 0) => (2, 256, 1),
        (1, 1) => (4096, 256, 8),
        (2, 1) => (4096, 512, 8),
        (3, 1) => (4096, 1024, 8),
        (4, 0) => (2, 256, 1),
        (5, 1) => ((32 * block as u64).max(4096), (16 * block).max(1024), 8),
        _ => panic!("stage {stage} coupling {c}"),
    }
}

fn load(raw: &str, stage: usize, n: usize, c: usize, j: usize, block: usize) -> Chain {
    let name = format!("s{stage}-n{n}-c{c}-j{j:02}.zst");
    let out = Command::new("zstd").args(["-dc", &format!("{raw}/{name}")]).output().expect("zstd");
    assert!(out.status.success(), "{name}: zstd failed");
    let bytes = out.stdout;
    let eol = bytes.iter().position(|&x| x == b'\n').expect("header");
    let header = std::str::from_utf8(&bytes[..eol]).unwrap();
    let (warm, draws, stride) = stage_parameters(stage, c, block);
    let seed = 6_202_600_000u64 + 1_000_000 * n as u64 + 100_000 * c as u64 + 1_000 * stage as u64 + j as u64;
    let start = if (j / 2) % 2 == 0 { "hot" } else { "cold" };
    let want = format!("N20v1 n={n} beta={} seed={seed} start={start} warm={warm} draws={draws} stride={stride}", beta_text(n, c));
    assert_eq!(header, want, "{name}: header");
    let b = n * n * n;
    let record = 76 + 8 * b;
    let body = &bytes[eol + 1..];
    assert_eq!(body.len(), draws * record, "{name}: record count");
    let f64at = |r: &[u8], o: usize| f64::from_le_bytes(r[o..o + 8].try_into().unwrap());
    let (mut diag, mut sums, mut blocks) = (Vec::new(), Vec::new(), Vec::with_capacity(draws * 2 * b));
    for k in 0..draws {
        let r = &body[k * record..(k + 1) * record];
        let units = u32::from_le_bytes(r[0..4].try_into().unwrap()) as u64;
        assert_eq!(units, warm + (k as u64 + 1) * stride, "{name}: units at draw {k}");
        let d = [f64at(r, 4), f64at(r, 12), f64at(r, 20)];
        assert!(d.iter().all(|v| v.is_finite()), "{name}: diagnostics");
        diag.push(d);
        let mut s = [[0.0; 3]; 2];
        for slice in 0..2 {
            let base = 28 + slice * (24 + 4 * b);
            for axis in 0..3 {
                s[slice][axis] = f64at(r, base + 8 * axis);
                assert!(s[slice][axis].is_finite(), "{name}: winding sum");
            }
            for i in 0..b {
                let o = base + 24 + 4 * i;
                let v = f32::from_le_bytes(r[o..o + 4].try_into().unwrap());
                assert!(v.is_finite(), "{name}: block");
                blocks.push(v);
            }
        }
        sums.push(s);
    }
    Chain { n, draws, diag, sums, blocks }
}

fn mean(v: &[f64]) -> f64 { v.iter().sum::<f64>() / v.len() as f64 }

fn midpoint_median(mut v: Vec<f64>) -> f64 {
    v.sort_by(|x, y| x.partial_cmp(y).unwrap());
    let h = v.len() / 2;
    if v.len() % 2 == 0 { (v[h - 1] + v[h]) / 2.0 } else { v[h] }
}

fn sample_se(v: &[f64]) -> f64 {
    let m = mean(v);
    ((v.iter().map(|x| (x - m) * (x - m)).sum::<f64>() / (v.len() as f64 - 1.0)) / v.len() as f64).sqrt()
}

fn batch_se(series: &[Vec<f64>], size: usize) -> f64 {
    sample_se(&series.iter().flat_map(|s| s.chunks_exact(size).map(mean)).collect::<Vec<_>>())
}

fn estimate(series: &[Vec<f64>], block: usize) -> (f64, f64) {
    let means: Vec<f64> = series.iter().map(|s| mean(s)).collect();
    let se = [sample_se(&means), batch_se(series, block), batch_se(series, 2 * block)].iter().cloned().fold(0.0, f64::max);
    (mean(&means), se)
}

enum Tau { Closed(f64), Censored, Constant }

fn tau(x: &[f64]) -> Tau {
    let n = x.len();
    let m = mean(x);
    let c = |l: usize| (0..n - l).map(|i| (x[i] - m) * (x[i + l] - m)).sum::<f64>() / n as f64;
    let c0 = c(0);
    if c0 == 0.0 { return Tau::Constant; }
    let mut t = 0.5;
    let mut upper = 2;
    while upper <= CAP {
        let pair = (c(upper - 1) + c(upper)) / c0;
        if pair <= 0.0 { return Tau::Closed(t); }
        t += pair;
        upper += 2;
    }
    Tau::Censored
}

#[derive(Clone, Copy)]
struct Marginal { m: f64, u: f64, vs: f64 }

#[derive(Clone, Copy, PartialEq)]
struct Score { clipped: bool, a: f64, b: f64 }

fn h(x: &[f32], y: &[f32], mg: Marginal) -> f64 {
    let c = x.iter().zip(y).map(|(&p, &q)| (p as f64 - mg.m) * (q as f64 - mg.m)).sum::<f64>() / x.len() as f64;
    if c > mg.u { 1.0 } else { 0.0 }
}

fn z(s: &[f64; 3], clipped: bool, vs: f64) -> [f64; 3] {
    let f = |v: f64| if clipped { (v / vs).clamp(-2.0, 2.0) / 2.0 } else if v > 0.0 { 1.0 } else if v < 0.0 { -1.0 } else { 0.0 };
    [f(s[0]), f(s[1]), f(s[2])]
}

/// Per-draw components for observations (X from a, Y from b), (X from c, Y from d), against
/// the crossed (X_a, Y_d), (X_c, Y_b): the winding part and the H part of D for each
/// observable type, and the crossed H prevalence.
struct Parts { wind: [Vec<f64>; 2], hpart: Vec<f64>, crossed_h: Vec<f64> }

fn parts(a: &Chain, b: &Chain, c: &Chain, d: &Chain, mg: Marginal) -> Parts {
    let (mut w0, mut w1, mut hp, mut ch) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    let n2 = a.n / 2;
    let _ = n2;
    for k in 0..a.draws {
        let pairs = [(a, b), (c, d), (a, d), (c, b)]; // F11, F22, F12, F21 with X from slice 0 and Y from slice n/2
        let hv: Vec<f64> = pairs.iter().map(|(x, y)| h(x.block(k, 0), y.block(k, 1), mg)).collect();
        hp.push(0.5 * (hv[0] + hv[1] - hv[2] - hv[3]));
        ch.push(0.5 * (hv[2] + hv[3]));
        for (t, out) in [(false, &mut w0), (true, &mut w1)] {
            let wv: Vec<f64> = pairs.iter().map(|(x, y)| {
                let (zx, zy) = (z(&x.sums[k][0], t, mg.vs), z(&y.sums[k][1], t, mg.vs));
                (zx[0] * zy[0] + zx[1] * zy[1] + zx[2] * zy[2]) / 3.0
            }).collect();
            out.push(0.5 * (wv[0] + wv[1] - wv[2] - wv[3]));
        }
    }
    Parts { wind: [w0, w1], hpart: hp, crossed_h: ch }
}

fn d_series(p: &Parts, s: Score) -> Vec<f64> {
    let w = &p.wind[s.clipped as usize];
    w.iter().zip(&p.hpart).map(|(&x, &y)| s.a * x + s.b * y).collect()
}

fn fit(stage2: &[Parts], winding_only: bool) -> (Score, f64) {
    let mut grid = Vec::new();
    for clipped in [false, true] {
        for &a in &A_GRID {
            for &b in &B_GRID {
                if winding_only && b != 0.0 { continue; }
                let s = Score { clipped, a, b };
                let all: Vec<f64> = stage2.iter().flat_map(|p| d_series(p, s)).map(|d| (-d).exp()).collect();
                grid.push((s, mean(&all)));
            }
        }
    }
    let best = grid.iter().map(|g| g.1).fold(f64::INFINITY, f64::min);
    *grid.iter().find(|g| g.1 <= best + 1e-12).unwrap()
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let raw = args[0].clone();
    let n: usize = args[1].parse().unwrap();
    let line = (-1.0f64 / 45.0).exp();
    let line80 = (-1.0f64 / 80.0).exp();
    println!("YM-N20r independent reduction (Claude); design 7918a94f, format 0cc7145a; n = {n}; exp(-1/45) = {line:.10}, exp(-1/80) = {line80:.10}");
    // Stage 1 marginals.
    let mut marg = [Marginal { m: 0.0, u: 0.0, vs: 0.0 }; 2];
    for c in 0..2 {
        let ch: Vec<Chain> = (0..8).map(|j| load(&raw, 1, n, c, j, 0)).collect();
        let m = mean(&ch[0..4].iter().flat_map(|x| x.blocks.iter().map(|&v| v as f64)).collect::<Vec<_>>());
        let vs = midpoint_median(ch[0..4].iter().flat_map(|x| x.sums.iter().flat_map(|s| s.iter().flat_map(|a| a.iter().map(|v| v.abs())))).collect());
        let mut cov = Vec::new();
        for (p, q) in [(4, 5), (6, 7)] {
            for k in 0..ch[p].draws {
                for (x, y) in [(&ch[p], &ch[q]), (&ch[q], &ch[p])] {
                    let (xb, yb) = (x.block(k, 0), y.block(k, 1));
                    cov.push(xb.iter().zip(yb).map(|(&a, &b)| (a as f64 - m) * (b as f64 - m)).sum::<f64>() / xb.len() as f64);
                }
            }
        }
        let u = midpoint_median(cov);
        println!("marginal c={c}: m = {m:.17e}  u = {u:.17e}  v_s = {vs:.17e}");
        marg[c] = Marginal { m, u, vs };
    }
    // Stage 2 fits.
    let s2: Vec<Chain> = (0..8).map(|j| load(&raw, 2, n, 1, j, 0)).collect();
    let p2: Vec<Parts> = (0..4).map(|p| parts(&s2[2 * p], &s2[2 * p], &s2[2 * p + 1], &s2[2 * p + 1], marg[1])).collect();
    drop(s2);
    let (joint, wj) = fit(&p2, false);
    let (wind, ww) = fit(&p2, true);
    let describe = |s: Score| format!("{} a={} b={}", if s.clipped { "clipped" } else { "sign" }, s.a, s.b);
    let trivial = |s: Score| s.a == 0.0 && s.b == 0.0;
    println!("fit joint: {} (training mean W {wj:.10}){}", describe(joint), if trivial(joint) { " TRIVIAL" } else { "" });
    println!("fit winding-only: {} (training mean W {ww:.10}){}", describe(wind), if trivial(wind) { " TRIVIAL" } else { "" });
    let instruments: Vec<(&str, Score)> = [("joint", joint), ("winding", wind)].into_iter().filter(|(_, s)| !trivial(*s)).collect();
    // Stage 3 pilot.
    let s3: Vec<Chain> = (0..8).map(|j| load(&raw, 3, n, 1, j, 0)).collect();
    let mut taus = Vec::new();
    let (mut censored, mut primary_nonconstant) = (false, false);
    for p in 0..4 {
        let pp = parts(&s3[2 * p], &s3[2 * p], &s3[2 * p + 1], &s3[2 * p + 1], marg[1]);
        for (label, s) in &instruments {
            let w: Vec<f64> = d_series(&pp, *s).iter().map(|d| (-d).exp()).collect();
            match tau(&w) {
                Tau::Closed(t) => { taus.push(t); if *label == "joint" { primary_nonconstant = true; } println!("pilot pair {p} {label} W: tau = {t:.6}"); }
                Tau::Censored => { censored = true; println!("pilot pair {p} {label} W: CENSORED"); }
                Tau::Constant => println!("pilot pair {p} {label} W: constant (flagged)"),
            }
        }
    }
    for (j, ch) in s3.iter().enumerate() {
        for (i, name) in ["|temporal|", "mean block", "mean |winding|"].iter().enumerate() {
            let x: Vec<f64> = ch.diag.iter().map(|d| d[i]).collect();
            match tau(&x) {
                Tau::Closed(t) => { taus.push(t); println!("pilot chain {j} {name}: tau = {t:.6}"); }
                Tau::Censored => { censored = true; println!("pilot chain {j} {name}: CENSORED"); }
                Tau::Constant => println!("pilot chain {j} {name}: constant (flagged)"),
            }
        }
    }
    drop(s3);
    let largest = taus.iter().cloned().fold(0.0, f64::max);
    let mut block = 1usize;
    while (block as f64) < (8.0 * largest).max(4.0) { block *= 2; }
    let eligible = primary_nonconstant && !censored && block <= 256 && !trivial(joint);
    println!("pilot: {} estimates, largest tau = {largest:.6}, B = {block}, draws {}, warm-up {}: {}", taus.len(), (16 * block).max(1024), (32 * block).max(4096), if eligible { "eligible" } else { "NOT ELIGIBLE" });
    // Stage 4 Haar null with the interacting fit and the Haar marginal.
    let s4: Vec<Chain> = (0..16).map(|j| load(&raw, 4, n, 0, j, 0)).collect();
    let p4: Vec<Parts> = (0..8).map(|p| parts(&s4[2 * p], &s4[2 * p], &s4[2 * p + 1], &s4[2 * p + 1], marg[0])).collect();
    drop(s4);
    let mut nulls_ok = true;
    let prev4 = mean(&p4.iter().map(|p| mean(&p.crossed_h)).collect::<Vec<_>>());
    let prev4_ok = (0.30..=0.70).contains(&prev4);
    nulls_ok &= prev4_ok;
    println!("Haar null: crossed H prevalence {prev4:.4}: {}", if prev4_ok { "passes" } else { "FAILS" });
    for (label, s) in &instruments {
        let w: Vec<Vec<f64>> = p4.iter().map(|p| d_series(p, *s).iter().map(|d| (-d).exp()).collect()).collect();
        let sh: Vec<Vec<f64>> = p4.iter().map(|p| d_series(p, *s).iter().map(|d| d.sinh()).collect()).collect();
        let ((wm, wse), (sm, sse)) = (estimate(&w, 8), estimate(&sh, 8));
        let ok = sm.abs() <= (0.008f64).max(MULTIPLIER * sse) && wm + MULTIPLIER * wse >= 1.0;
        nulls_ok &= ok;
        println!("Haar null {label}: mean W = {wm:.6} (SE {wse:.6}), mean S = {sm:+.6} (SE {sse:.6}): {}", if ok { "passes" } else { "FAILS" });
    }
    if !eligible {
        println!("classification n={n}: INCONCLUSIVE (pilot not eligible)");
        return;
    }
    // Stage 5 production, by quadruples.
    let mut pairs: Vec<Parts> = Vec::new();
    let mut nullp: Vec<Parts> = Vec::new();
    let mut diag_pairs: Vec<[f64; 3]> = Vec::new();
    for q in 0..8 {
        let c: Vec<Chain> = (0..4).map(|i| load(&raw, 5, n, 1, 4 * q + i, block)).collect();
        for p in 0..2 {
            let (a, b) = (&c[2 * p], &c[2 * p + 1]);
            pairs.push(parts(a, a, b, b, marg[1]));
            let dm = |i: usize| (mean(&a.diag.iter().map(|d| d[i]).collect::<Vec<_>>()) + mean(&b.diag.iter().map(|d| d[i]).collect::<Vec<_>>())) / 2.0;
            diag_pairs.push([dm(0), dm(1), dm(2)]);
        }
        nullp.push(parts(&c[0], &c[1], &c[2], &c[3], marg[1]));
    }
    println!("production: {} pairs, {} draws per chain, B = {block}", pairs.len(), pairs[0].hpart.len());
    let weights = |s: Score, set: &[Parts]| -> Vec<Vec<f64>> { set.iter().map(|p| d_series(p, s).iter().map(|d| (-d).exp()).collect()).collect() };
    let wj_series = weights(joint, &pairs);
    let (wjm, wjse) = estimate(&wj_series, block);
    let (lo, hi) = (wjm - MULTIPLIER * wjse, wjm + MULTIPLIER * wjse);
    let half_ok = wjse > 0.0 && MULTIPLIER * wjse <= 0.006;
    println!("primary joint: mean W = {wjm:.8}  SE = {wjse:.8}  interval [{lo:.8}, {hi:.8}]  half-width {:.6} (gate 0.006): {}", MULTIPLIER * wjse, if half_ok { "passes" } else { "FAILS" });
    let ww_series = weights(wind, &pairs);
    let (wwm, wwse) = estimate(&ww_series, block);
    println!("winding-only (descriptive): mean W = {wwm:.8}  SE = {wwse:.8}  interval [{:.8}, {:.8}]", wwm - MULTIPLIER * wwse, wwm + MULTIPLIER * wwse);
    let diff: Vec<Vec<f64>> = wj_series.iter().zip(&ww_series).map(|(a, b)| a.iter().zip(b).map(|(x, y)| x - y).collect()).collect();
    let (dm, dse) = estimate(&diff, block);
    println!("paired difference joint - winding (descriptive): {dm:+.8}  SE = {dse:.8}  interval [{:+.8}, {:+.8}]", dm - MULTIPLIER * dse, dm + MULTIPLIER * dse);
    let prev5 = mean(&nullp.iter().map(|p| mean(&p.crossed_h)).collect::<Vec<_>>());
    let prev5_ok = (0.30..=0.70).contains(&prev5);
    nulls_ok &= prev5_ok;
    println!("product null: crossed H prevalence {prev5:.4}: {}", if prev5_ok { "passes" } else { "FAILS" });
    for (label, s) in &instruments {
        let w = weights(*s, &nullp);
        let sh: Vec<Vec<f64>> = nullp.iter().map(|p| d_series(p, *s).iter().map(|d| d.sinh()).collect()).collect();
        let ((wm, wse), (sm, sse)) = (estimate(&w, block), estimate(&sh, block));
        let ok = sm.abs() <= (0.008f64).max(MULTIPLIER * sse) && wm + MULTIPLIER * wse >= 1.0;
        nulls_ok &= ok;
        println!("product null {label}: mean W = {wm:.6} (SE {wse:.6}), mean S = {sm:+.6} (SE {sse:.6}): {}", if ok { "passes" } else { "FAILS" });
    }
    let mut hc_ok = true;
    let mut checks: Vec<(String, Vec<f64>, f64)> = Vec::new();
    for (label, s) in &instruments {
        checks.push((format!("{label} W"), weights(*s, &pairs).iter().map(|x| mean(x)).collect(), 0.008));
    }
    checks.push(("mean neutral block".into(), diag_pairs.iter().map(|d| d[1]).collect(), 0.002));
    checks.push(("absolute temporal line".into(), diag_pairs.iter().map(|d| d[0]).collect(), 0.015));
    checks.push(("mean absolute spatial line / v_s".into(), diag_pairs.iter().map(|d| d[2] / marg[1].vs).collect(), 0.05));
    for (label, values, floor) in checks {
        let hot: Vec<f64> = values.iter().enumerate().filter(|(p, _)| p % 2 == 0).map(|(_, v)| *v).collect();
        let cold: Vec<f64> = values.iter().enumerate().filter(|(p, _)| p % 2 == 1).map(|(_, v)| *v).collect();
        let d = mean(&hot) - mean(&cold);
        let limit = floor.max(MULTIPLIER * (sample_se(&hot).powi(2) + sample_se(&cold).powi(2)).sqrt());
        let ok = d.abs() <= limit;
        hc_ok &= ok;
        println!("hot-cold {label}: hot {:.6} cold {:.6} difference {d:+.6} limit {limit:.6}: {}", mean(&hot), mean(&cold), if ok { "passes" } else { "FAILS" });
    }
    let gates = nulls_ok && hc_ok && half_ok;
    let classify = |thr: f64| if !gates { "INCONCLUSIVE (gates)" } else if hi < thr { "EXCLUDES" } else if lo > thr { "ABOVE (witness above the line)" } else { "INCONCLUSIVE (interval overlaps)" };
    println!("gates: nulls {nulls_ok}, hot-cold {hc_ok}, half-width {half_ok}");
    println!("classification n={n}: primary 1/45: {}; descriptive 1/80: {}", classify(line), classify(line80));
}
