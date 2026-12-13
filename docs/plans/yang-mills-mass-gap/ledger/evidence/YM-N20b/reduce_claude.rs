//! YM-N20b: the producer's frozen reducer (Claude), for the registered replication of the N20
//! side-six cell (`notes/YM-N20b-replication-design.md`). Adapted from YM-N20r `reduce_claude.rs`:
//! the marginal and fitting stages are removed and N20's committed constants are used verbatim.
//! Standard library only; `zstd -dc` decompresses.
//!
//! Usage: reduce_claude RAW_DIR pilot      (stage 3: B and eligibility)
//!        reduce_claude RAW_DIR full B     (stages 4 and 5 with the frozen block B)
//!        reduce_claude RAW_DIR n20 B      (validation on the sealed N20 side-six files)
use std::process::Command;

const MULTIPLIER: f64 = 3.8;
const CAP: usize = 128;
const N: usize = 6;
const BETA: &str = "2.3898";
const GATE: f64 = 0.006;
const MAX_BLOCK: usize = 64; // N20b eligibility: every production pair keeps N20's chain length

#[derive(Clone, Copy)]
struct Marginal { m: f64, u: f64, vs: f64 }

// N20 committed constants (ledger/evidence/YM-N20/marginal-n6-c0.txt, marginal-n6-c1.txt).
const HAAR: Marginal = Marginal { m: 5.29357776289425930e-1, u: -3.60954057097145056e-6, vs: 9.24938255707963819e0 };
const NATIVE: Marginal = Marginal { m: 8.95884617689902130e-1, u: -6.61476627962111564e-6, vs: 1.88246527048978614e1 };

#[derive(Clone, Copy, PartialEq)]
struct Score { clipped: bool, a: f64, b: f64 }

// N20 committed fit (ledger/evidence/YM-N20/fit-n6.txt): clipped, a = 3/2, b = 1/8; comparator b = 0.
const JOINT: Score = Score { clipped: true, a: 1.5, b: 0.125 };
const WINDING: Score = Score { clipped: true, a: 1.5, b: 0.0 };

#[derive(Clone, Copy, PartialEq)]
enum Layout { N20b, N20 }

struct Chain { draws: usize, diag: Vec<[f64; 3]>, sums: Vec<[[f64; 3]; 2]>, blocks: Vec<f32> }

impl Chain {
    fn block(&self, draw: usize, slice: usize) -> &[f32] {
        let b = N * N * N;
        let start = (2 * draw + slice) * b;
        &self.blocks[start..start + b]
    }
}

fn stage_parameters(stage: usize, block: usize) -> (u64, usize, u64) {
    match stage {
        3 => (4096, 1024, 8),
        4 => (2, 256, 1),
        5 => ((32 * block as u64).max(4096), (16 * block).max(1024), 8),
        _ => panic!("stage {stage}"),
    }
}

fn load(raw: &str, layout: Layout, stage: usize, j: usize, block: usize) -> Chain {
    let c = if stage == 4 { 0 } else { 1 };
    let (name, seed) = match layout {
        Layout::N20b => (format!("s{stage}-n6-c{c}-j{j:03}.zst"), 6_230_000_000u64 + 100_000 * c as u64 + 1_000 * stage as u64 + j as u64),
        Layout::N20 => (format!("s{stage}-n6-c{c}-j{j:02}.zst"), 6_202_600_000u64 + 1_000_000 * N as u64 + 100_000 * c as u64 + 1_000 * stage as u64 + j as u64),
    };
    let out = Command::new("zstd").args(["-dc", &format!("{raw}/{name}")]).output().expect("zstd");
    assert!(out.status.success(), "{name}: zstd failed");
    let bytes = out.stdout;
    let eol = bytes.iter().position(|&x| x == b'\n').expect("header");
    let header = std::str::from_utf8(&bytes[..eol]).unwrap();
    let (warm, draws, stride) = stage_parameters(stage, block);
    let start = if (j / 2) % 2 == 0 { "hot" } else { "cold" };
    let beta = if c == 0 { "0" } else { BETA };
    let want = format!("N20v1 n={N} beta={beta} seed={seed} start={start} warm={warm} draws={draws} stride={stride}");
    assert_eq!(header, want, "{name}: header");
    let b = N * N * N;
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
                assert!(v.is_finite() && v.abs() <= 1.000001, "{name}: block");
                blocks.push(v);
            }
        }
        sums.push(s);
    }
    Chain { draws, diag, sums, blocks }
}

fn mean(v: &[f64]) -> f64 { v.iter().sum::<f64>() / v.len() as f64 }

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

fn h(x: &[f32], y: &[f32], mg: Marginal) -> f64 {
    let c = x.iter().zip(y).map(|(&p, &q)| (p as f64 - mg.m) * (q as f64 - mg.m)).sum::<f64>() / x.len() as f64;
    if c > mg.u { 1.0 } else { 0.0 }
}

fn z(s: &[f64; 3], clipped: bool, vs: f64) -> [f64; 3] {
    let f = |v: f64| if clipped { (v / vs).clamp(-2.0, 2.0) / 2.0 } else if v > 0.0 { 1.0 } else if v < 0.0 { -1.0 } else { 0.0 };
    [f(s[0]), f(s[1]), f(s[2])]
}

/// Observations (X from a, Y from b) and (X from c, Y from d) against the crossed (X_a, Y_d),
/// (X_c, Y_b); X from slice 0, Y from slice n/2.
struct Parts { wind: [Vec<f64>; 2], hpart: Vec<f64>, crossed_h: Vec<f64> }

fn parts(a: &Chain, b: &Chain, c: &Chain, d: &Chain, mg: Marginal) -> Parts {
    let (mut w0, mut w1, mut hp, mut ch) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    for k in 0..a.draws {
        let pairs = [(a, b), (c, d), (a, d), (c, b)];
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
    p.wind[s.clipped as usize].iter().zip(&p.hpart).map(|(&x, &y)| s.a * x + s.b * y).collect()
}

fn pilot(raw: &str, layout: Layout) -> (usize, bool) {
    let s3: Vec<Chain> = (0..8).map(|j| load(raw, layout, 3, j, 0)).collect();
    let mut taus = Vec::new();
    let (mut censored, mut primary_nonconstant) = (false, false);
    for p in 0..4 {
        let pp = parts(&s3[2 * p], &s3[2 * p], &s3[2 * p + 1], &s3[2 * p + 1], NATIVE);
        for (label, s) in [("joint", JOINT), ("winding", WINDING)] {
            let w: Vec<f64> = d_series(&pp, s).iter().map(|d| (-d).exp()).collect();
            match tau(&w) {
                Tau::Closed(t) => { taus.push(t); if label == "joint" { primary_nonconstant = true; } println!("pilot pair {p} {label} W: tau = {t:.6}"); }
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
    let largest = taus.iter().cloned().fold(0.0, f64::max);
    let mut block = 1usize;
    while (block as f64) < (8.0 * largest).max(4.0) { block *= 2; }
    let eligible = primary_nonconstant && !censored && block <= MAX_BLOCK;
    println!("pilot: {} estimates, largest tau = {largest:.6}, B = {block}, draws {}, warm-up {}: {}",
        taus.len(), (16 * block).max(1024), (32 * block).max(4096), if eligible { "ELIGIBLE" } else { "NOT ELIGIBLE" });
    (block, eligible)
}

fn full(raw: &str, layout: Layout, block: usize) {
    let line = (-1.0f64 / 45.0).exp();
    let line80 = (-1.0f64 / 80.0).exp();
    let instruments = [("joint", JOINT), ("winding", WINDING)];
    // Stage 4 Haar null (N20b: 16 fresh chains; N20 validation: its stage 4).
    let s4: Vec<Chain> = (0..16).map(|j| load(raw, layout, 4, j, 0)).collect();
    let p4: Vec<Parts> = (0..8).map(|p| parts(&s4[2 * p], &s4[2 * p], &s4[2 * p + 1], &s4[2 * p + 1], HAAR)).collect();
    drop(s4);
    let mut nulls_ok = true;
    let prev4 = mean(&p4.iter().map(|p| mean(&p.crossed_h)).collect::<Vec<_>>());
    let prev4_ok = (0.30..=0.70).contains(&prev4);
    nulls_ok &= prev4_ok;
    println!("Haar null: crossed H prevalence {prev4:.4}: {}", if prev4_ok { "passes" } else { "FAILS" });
    for (label, s) in instruments {
        let w: Vec<Vec<f64>> = p4.iter().map(|p| d_series(p, s).iter().map(|d| (-d).exp()).collect()).collect();
        let sh: Vec<Vec<f64>> = p4.iter().map(|p| d_series(p, s).iter().map(|d| d.sinh()).collect()).collect();
        let ((wm, wse), (sm, sse)) = (estimate(&w, 8), estimate(&sh, 8));
        let ok = sm.abs() <= (0.008f64).max(MULTIPLIER * sse) && wm + MULTIPLIER * wse >= 1.0;
        nulls_ok &= ok;
        println!("Haar null {label}: mean W = {wm:.6} (SE {wse:.6}), mean S = {sm:+.6} (SE {sse:.6}): {}", if ok { "passes" } else { "FAILS" });
    }
    let chains = match layout { Layout::N20b => 384, Layout::N20 => 32 };
    let (mut pairs, mut nullp, mut diag_pairs) = (Vec::new(), Vec::new(), Vec::new());
    for q in 0..chains / 4 {
        let c: Vec<Chain> = (0..4).map(|i| load(raw, layout, 5, 4 * q + i, block)).collect();
        for p in 0..2 {
            let (a, b) = (&c[2 * p], &c[2 * p + 1]);
            pairs.push(parts(a, a, b, b, NATIVE));
            let dm = |i: usize| (mean(&a.diag.iter().map(|d| d[i]).collect::<Vec<_>>()) + mean(&b.diag.iter().map(|d| d[i]).collect::<Vec<_>>())) / 2.0;
            diag_pairs.push([dm(0), dm(1), dm(2)]);
        }
        nullp.push(parts(&c[0], &c[1], &c[2], &c[3], NATIVE));
    }
    println!("production: {} pairs, {} draws per chain, B = {block}", pairs.len(), pairs[0].hpart.len());
    let weights = |s: Score, set: &[Parts]| -> Vec<Vec<f64>> { set.iter().map(|p| d_series(p, s).iter().map(|d| (-d).exp()).collect()).collect() };
    let wj_series = weights(JOINT, &pairs);
    let (wjm, wjse) = estimate(&wj_series, block);
    let (lo, hi) = (wjm - MULTIPLIER * wjse, wjm + MULTIPLIER * wjse);
    let half_ok = wjse > 0.0 && MULTIPLIER * wjse <= GATE;
    println!("primary joint: mean W = {wjm:.8}  SE = {wjse:.8}  interval [{lo:.8}, {hi:.8}]  half-width {:.6} (gate {GATE}): {}", MULTIPLIER * wjse, if half_ok { "passes" } else { "FAILS" });
    let ww_series = weights(WINDING, &pairs);
    let (wwm, wwse) = estimate(&ww_series, block);
    println!("winding-only (descriptive): mean W = {wwm:.8}  SE = {wwse:.8}  interval [{:.8}, {:.8}]", wwm - MULTIPLIER * wwse, wwm + MULTIPLIER * wwse);
    let diff: Vec<Vec<f64>> = wj_series.iter().zip(&ww_series).map(|(a, b)| a.iter().zip(b).map(|(x, y)| x - y).collect()).collect();
    let (dm, dse) = estimate(&diff, block);
    println!("paired difference joint - winding (descriptive): {dm:+.8}  SE = {dse:.8}  interval [{:+.8}, {:+.8}]", dm - MULTIPLIER * dse, dm + MULTIPLIER * dse);
    let prev5 = mean(&nullp.iter().map(|p| mean(&p.crossed_h)).collect::<Vec<_>>());
    let prev5_ok = (0.30..=0.70).contains(&prev5);
    nulls_ok &= prev5_ok;
    println!("product null: crossed H prevalence {prev5:.4}: {}", if prev5_ok { "passes" } else { "FAILS" });
    for (label, s) in instruments {
        let w = weights(s, &nullp);
        let sh: Vec<Vec<f64>> = nullp.iter().map(|p| d_series(p, s).iter().map(|d| d.sinh()).collect()).collect();
        let ((wm, wse), (sm, sse)) = (estimate(&w, block), estimate(&sh, block));
        let ok = sm.abs() <= (0.008f64).max(MULTIPLIER * sse) && wm + MULTIPLIER * wse >= 1.0;
        nulls_ok &= ok;
        println!("product null {label}: mean W = {wm:.6} (SE {wse:.6}), mean S = {sm:+.6} (SE {sse:.6}): {}", if ok { "passes" } else { "FAILS" });
    }
    let mut hc_ok = true;
    let mut checks: Vec<(String, Vec<f64>, f64)> = Vec::new();
    for (label, s) in instruments {
        checks.push((format!("{label} W"), weights(s, &pairs).iter().map(|x| mean(x)).collect(), 0.008));
    }
    checks.push(("mean neutral block".into(), diag_pairs.iter().map(|d| d[1]).collect(), 0.002));
    checks.push(("absolute temporal line".into(), diag_pairs.iter().map(|d| d[0]).collect(), 0.015));
    checks.push(("mean absolute spatial line / v_s".into(), diag_pairs.iter().map(|d| d[2] / NATIVE.vs).collect(), 0.05));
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
    println!("classification: primary 1/45: {}; descriptive 1/80: {}", classify(line), classify(line80));
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let raw = args[0].as_str();
    println!("YM-N20b producer reduction (Claude); frozen N20 instrument; exp(-1/45) = {:.10}", (-1.0f64 / 45.0).exp());
    match args[1].as_str() {
        "pilot" => { pilot(raw, Layout::N20b); }
        "full" => full(raw, Layout::N20b, args[2].parse().unwrap()),
        "n20" => { pilot(raw, Layout::N20); full(raw, Layout::N20, args[2].parse().unwrap()); }
        m => panic!("mode {m}"),
    }
}
