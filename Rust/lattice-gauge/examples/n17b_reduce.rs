//! Independent reduction of YM-N17b, by its registered design
//! (docs/plans/yang-mills-mass-gap/ledger/evidence/YM-N17b/design.md, commit 2b608864): twelve
//! chains on the periodic L^3 x 2 torus at beta = 1.87331, L = 16 and 10, six chains each.
//!
//! Usage: n17b_reduce controls
//!        n17b_reduce replication RAW_DIR
//!
//! `controls` checks the registered analytic fixtures with the routines used below. The
//! reduction validates every chain, computes the 48 windows, the hot-cold gate per size, the
//! pooled Binder cumulant with its delete-one-chain and delete-one-block jackknife errors, the
//! two intervals and the classification. Nothing is printed about estimates unless all twelve
//! chains are present and valid.
use lattice_gauge::stats::{jackknife, mean, mean_and_standard_error, tau_int_paired, PairedWindow};
use std::error::Error;
use std::fs;
use std::path::Path;

const BETA: &str = "1.87331";
const THERMAL: usize = 65_536;
const STRIDE: usize = 4;
const READINGS: usize = 65_536;
const SIDES: [usize; 2] = [16, 10];
const ORDINALS: usize = 6;
const BLOCK: usize = 2_048;
const LARGEST_SIXTEEN_TAU: f64 = 2_048.0;
const WINDOW_FACTOR: f64 = 8.0;
const GATE_SIGMAS: f64 = 4.0;
const RADIUS: f64 = 4.04;
const BAND: (f64, f64) = (0.4358, 0.4758);

fn seed(side: usize, j: usize) -> usize {
    17_830_000 + 100 * side + j
}

fn start(j: usize) -> &'static str {
    if j % 2 == 1 { "hot" } else { "cold" }
}

fn file_name(side: usize, j: usize) -> String {
    format!("replication-L{side}-{}-{}.txt", start(j), seed(side, j))
}

/// The Binder cumulant from the means [<P^2>, <P^4>].
fn binder(m: &[f64]) -> f64 {
    1.0 - m[1] / (3.0 * m[0] * m[0])
}

fn read_chain(path: &Path, side: usize, j: usize) -> Result<Vec<f64>, String> {
    let text = fs::read_to_string(path).map_err(|e| format!("cannot read: {e}"))?;
    let mut lines = text.lines();
    let header = lines.next().ok_or("empty file")?;
    let expected = format!(
        "# L={side} Nt=2 beta={BETA} seed={} start={} thermal={THERMAL} stride={STRIDE} readings={READINGS}",
        seed(side, j),
        start(j)
    );
    if header != expected {
        return Err(format!("header {header:?} differs from {expected:?}"));
    }
    let mut values = Vec::with_capacity(READINGS);
    for (row, line) in lines.enumerate() {
        let mut parts = line.split_whitespace();
        let index: Option<usize> = parts.next().and_then(|s| s.parse().ok());
        let value: Option<f64> = parts.next().and_then(|s| s.parse().ok());
        match (index, value, parts.next()) {
            (Some(i), Some(p), None) if i == row + 1 && p.is_finite() && p.abs() <= 1.000001 => values.push(p),
            _ => return Err(format!("invalid reading line {}: {line:?}", row + 2)),
        }
    }
    if values.len() != READINGS {
        return Err(format!("{} readings, expected {READINGS}", values.len()));
    }
    Ok(values)
}

fn window(series: &[f64], after_pair: bool) -> Option<f64> {
    match tau_int_paired(series, WINDOW_FACTOR, series.len() / 4, after_pair) {
        PairedWindow::Closed { tau, .. } => Some(tau),
        _ => None,
    }
}

fn controls() -> Result<(), Box<dyn Error>> {
    let close = |a: f64, b: f64| (a - b).abs() <= 1e-12 * b.abs().max(1.0);
    let readings = [0.0, 1.0, 0.0, -1.0];
    let p2: Vec<f64> = readings.iter().map(|p| p * p).collect();
    let p4: Vec<f64> = readings.iter().map(|p| p * p * p * p).collect();
    let b = binder(&[mean(&p2), mean(&p4)]);
    println!("control 1: Binder value of (0,1,0,-1) = {b:.15} (registered 1/3)");
    if !close(b, 1.0 / 3.0) {
        return Err("control 1 fails".into());
    }
    let units = [0.0, 1.0, 1.0, 1.0];
    let u2: Vec<f64> = units.iter().map(|p| p * p).collect();
    let u4: Vec<f64> = units.iter().map(|p| p * p * p * p).collect();
    let (estimate, error) = jackknife(&[&u2, &u4], 2, binder);
    println!("control 2: units (0,1),(1,1): pooled {estimate:.15}, delete-one-unit SE {error:.15} (registered 5/9, 1/6)");
    if !close(estimate, 5.0 / 9.0) || !close(error, 1.0 / 6.0) {
        return Err("control 2 fails".into());
    }
    let constant = vec![0.25; 64];
    let closes = window(&constant, true).is_some() || window(&constant, false).is_some();
    println!("control 3: a constant series fails the covariance gate: {}", !closes);
    if closes {
        return Err("control 3 fails".into());
    }
    let alternating: Vec<f64> = (0..64).map(|i| if i % 2 == 0 { 1.0 } else { -1.0 }).collect();
    let tau = window(&alternating, true);
    println!("control 4: a balanced alternating series gives tau = {tau:?} (registered 1/2)");
    if tau != Some(0.5) || window(&alternating, false) != Some(0.5) {
        return Err("control 4 fails".into());
    }
    let (_, se) = mean_and_standard_error(&[1.0, 2.0, 3.0]);
    println!("control 5: independent-group SE of (1,2,3) = {se:.15} (registered 1/sqrt 3 = {:.15})", 1.0 / 3f64.sqrt());
    if !close(se, 1.0 / 3f64.sqrt()) {
        return Err("control 5 fails".into());
    }
    println!("all five controls pass");
    Ok(())
}

fn replication(raw: &Path) -> Result<(), Box<dyn Error>> {
    println!("YM-N17b, independent reduction (Claude); design: ledger/evidence/YM-N17b/design.md at 2b608864");
    let mut names: Vec<String> = fs::read_dir(raw)?.filter_map(|e| e.ok()).map(|e| e.file_name().to_string_lossy().into_owned()).collect();
    names.sort();
    let expected: Vec<String> = SIDES.iter().flat_map(|&s| (1..=ORDINALS).map(move |j| file_name(s, j))).collect();
    let extra: Vec<&String> = names.iter().filter(|n| !expected.contains(n)).collect();
    println!("files in the raw folder: {}; not among the twelve registered names: {:?}", names.len(), extra);

    let mut chains: Vec<(usize, usize, Vec<f64>)> = Vec::new();
    let mut complete = true;
    for &side in &SIDES {
        for j in 1..=ORDINALS {
            let name = file_name(side, j);
            match read_chain(&raw.join(&name), side, j) {
                Ok(values) => {
                    println!("  valid   {name}");
                    chains.push((side, j, values));
                }
                Err(why) => {
                    println!("  INVALID {name}: {why}");
                    complete = false;
                }
            }
        }
    }
    if !complete {
        println!("\nresult: INCOMPLETE OR MALFORMED ACQUISITION, no calibration verdict; estimates withheld");
        return Ok(());
    }
    println!("all twelve chains present and valid; seeds distinct by construction of the validated headers");

    let observables: [(&str, fn(f64) -> f64); 4] = [
        ("P", |p| p),
        ("|P|", |p: f64| p.abs()),
        ("P^2", |p| p * p),
        ("P^4", |p| p * p * p * p),
    ];
    println!("\nwindows (paired lags, c = 8, search to N/4 = {}); gate: every window closes and 16 tau <= 2048", READINGS / 4);
    let mut windows_pass = true;
    let mut readings_agree = true;
    let mut largest = 0.0f64;
    for (side, j, values) in &chains {
        let mut row = Vec::new();
        for (name, f) in observables {
            let series: Vec<f64> = values.iter().map(|&p| f(p)).collect();
            let after = window(&series, true);
            let before = window(&series, false);
            readings_agree &= after == before;
            match after {
                Some(tau) => {
                    largest = largest.max(tau);
                    windows_pass &= 16.0 * tau <= LARGEST_SIXTEEN_TAU;
                    row.push(format!("{name} {tau:8.3}"));
                }
                None => {
                    windows_pass = false;
                    row.push(format!("{name} FAILS"));
                }
            }
        }
        println!("  L={side:2} j={j} {:4}  {}", start(*j), row.join("  "));
    }
    println!("largest tau = {largest:.3} (16 tau = {:.1}); window gate: {}; the two readings of the stop agree: {readings_agree}", 16.0 * largest, if windows_pass { "passes" } else { "FAILS" });

    println!("\nhot-cold gate per size (chain means of P^2 and P^4, three chains per start, SE = sd / sqrt 3):");
    let mut moments_pass = true;
    for &side in &SIDES {
        for (name, f) in [("P^2", observables[2].1), ("P^4", observables[3].1)] {
            let group = |parity: usize| -> Vec<f64> {
                chains.iter().filter(|(s, j, _)| *s == side && j % 2 == parity).map(|(_, _, v)| mean(&v.iter().map(|&p| f(p)).collect::<Vec<f64>>())).collect()
            };
            let (hot, cold) = (group(1), group(0));
            let (mh, sh) = mean_and_standard_error(&hot);
            let (mc, sc) = mean_and_standard_error(&cold);
            let limit = GATE_SIGMAS * (sh * sh + sc * sc).sqrt();
            let difference = mh - mc;
            let passes = difference.abs() <= limit;
            moments_pass &= passes;
            println!("  L={side:2} {name}: hot {mh:.8} ({sh:.8}) cold {mc:.8} ({sc:.8}) difference {difference:+.8} limit {limit:.8}: {}", if passes { "passes" } else { "FAILS" });
            println!("         chain means hot {:?} cold {:?}", hot.iter().map(|v| format!("{v:.8}")).collect::<Vec<_>>(), cold.iter().map(|v| format!("{v:.8}")).collect::<Vec<_>>());
        }
    }

    println!("\nestimates (six chains pooled per size, chains in ordinal order; 192 blocks of {BLOCK} readings aligned with the chains):");
    let mut inside = true;
    let mut disjoint = false;
    for &side in &SIDES {
        let mut p2 = Vec::with_capacity(ORDINALS * READINGS);
        let mut p4 = Vec::with_capacity(ORDINALS * READINGS);
        for (_, _, values) in chains.iter().filter(|(s, _, _)| *s == side) {
            p2.extend(values.iter().map(|p| p * p));
            p4.extend(values.iter().map(|p| p * p * p * p));
        }
        let plug_in = binder(&[mean(&p2), mean(&p4)]);
        let (by_chain, se_chain) = jackknife(&[&p2, &p4], ORDINALS, binder);
        let (by_block, se_block) = jackknife(&[&p2, &p4], ORDINALS * READINGS / BLOCK, binder);
        let se = se_chain.max(se_block);
        let (low, high) = (plug_in - RADIUS * se, plug_in + RADIUS * se);
        inside &= low >= BAND.0 && high <= BAND.1;
        disjoint |= high < BAND.0 || low > BAND.1;
        println!("  L={side:2}: g4 = {plug_in:.6}  SE(chains) = {se_chain:.6}  SE(blocks) = {se_block:.6}  interval [{low:.6}, {high:.6}]  (jackknife centers {by_chain:.6}, {by_block:.6})");
    }
    println!("band [{}, {}]", BAND.0, BAND.1);
    let gates = windows_pass && moments_pass;
    let verdict = if gates && inside {
        "PASS"
    } else if gates && disjoint {
        "TENSION"
    } else {
        "INCONCLUSIVE"
    };
    println!("\nclassification: {verdict} (window gate {}, hot-cold gate {})", if windows_pass { "passes" } else { "fails" }, if moments_pass { "passes" } else { "fails" });
    Ok(())
}

fn main() -> Result<(), Box<dyn Error>> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    match args.as_slice() {
        [mode] if mode == "controls" => controls(),
        [mode, raw] if mode == "replication" => replication(Path::new(raw)),
        _ => Err("usage: n17b_reduce controls | n17b_reduce replication RAW_DIR".into()),
    }
}
