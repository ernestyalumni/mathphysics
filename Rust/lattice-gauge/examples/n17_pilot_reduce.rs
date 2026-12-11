//! Independent reduction of the two YM-N17 pilots, by the registered design
//! (docs/plans/yang-mills-mass-gap/ledger/evidence/YM-N17/design.md): the metadata and the
//! contiguity of the raw files, the eight integrated autocorrelation times, the block length B,
//! the hot-cold comparisons of P^2 and P^4 in contiguous 512-reading blocks, the capacity
//! estimate from the pilot timings, and the branch decision.
//!
//! Usage: n17_pilot_reduce HOT_RAW COLD_RAW HOT_TIMING COLD_TIMING
//! A timing file holds the lines `start <epoch> ...` and `finish <epoch> ...`.
use lattice_gauge::stats::{block_means, mean_and_standard_error, tau_int, tau_int_paired, PairedWindow};
use std::collections::HashMap;
use std::error::Error;
use std::fs;

const SIDE: &str = "16";
const TEMPORAL: &str = "2";
const BETA: &str = "1.87331";
const THERMAL: usize = 2048;
const STRIDE: usize = 4;
const READINGS: usize = 4096;
const SEEDS: [(&str, &str); 2] = [("hot", "17001601"), ("cold", "17001602")];
const WINDOW_FACTOR: f64 = 8.0;
const GATE_BLOCK: usize = 512;
const GATE_SIGMAS: f64 = 4.0;
const LARGEST_BLOCK: usize = 512;
const CHAINS: usize = 12;
/// 2026-12-12T00:00:00Z minus the 15-minute reduction reserve.
const DEADLINE: i64 = 1_797_033_600 - 15 * 60;

struct Pilot {
    start: String,
    readings: Vec<f64>,
}

fn read_pilot(path: &str, start: &str, seed: &str) -> Result<Pilot, Box<dyn Error>> {
    let text = fs::read_to_string(path)?;
    let mut lines = text.lines();
    let header = lines.next().ok_or("empty file")?;
    let fields: HashMap<&str, &str> = header
        .trim_start_matches('#')
        .split_whitespace()
        .filter_map(|f| f.split_once('='))
        .collect();
    let thermal = THERMAL.to_string();
    let stride = STRIDE.to_string();
    let readings = READINGS.to_string();
    let expected = [
        ("L", SIDE),
        ("Nt", TEMPORAL),
        ("beta", BETA),
        ("seed", seed),
        ("start", start),
        ("thermal", thermal.as_str()),
        ("stride", stride.as_str()),
        ("readings", readings.as_str()),
    ];
    for (key, value) in expected {
        if fields.get(key) != Some(&value) {
            return Err(format!("{path}: header field {key} is {:?}, expected {value}", fields.get(key)).into());
        }
    }
    if fields.len() != expected.len() {
        return Err(format!("{path}: header has {} fields, expected {}", fields.len(), expected.len()).into());
    }
    let mut values = Vec::with_capacity(READINGS);
    for (row, line) in lines.enumerate() {
        let mut parts = line.split_whitespace();
        let index: usize = parts.next().ok_or("missing index")?.parse()?;
        let value: f64 = parts.next().ok_or("missing value")?.parse()?;
        if parts.next().is_some() || index != row + 1 || !value.is_finite() || value.abs() > 1.000001 {
            return Err(format!("{path}: bad reading line {}: {line}", row + 2).into());
        }
        values.push(value);
    }
    if values.len() != READINGS {
        return Err(format!("{path}: {} readings, expected {READINGS}", values.len()).into());
    }
    Ok(Pilot { start: start.to_string(), readings: values })
}

fn read_timing(path: &str) -> Result<(i64, i64), Box<dyn Error>> {
    let text = fs::read_to_string(path)?;
    let field = |name: &str| -> Result<i64, Box<dyn Error>> {
        let line = text.lines().find(|l| l.starts_with(name)).ok_or(format!("{path}: no {name} line"))?;
        Ok(line.split_whitespace().nth(1).ok_or("missing epoch")?.parse()?)
    };
    Ok((field("start ")?, field("finish ")?))
}

fn clock(epoch: i64) -> String {
    let s = epoch.rem_euclid(86_400);
    format!("{:02}:{:02}:{:02} UTC", s / 3600, (s / 60) % 60, s % 60)
}

fn window_text(w: PairedWindow) -> (Option<f64>, String) {
    match w {
        PairedWindow::Closed { tau, last_lag, nonpositive_pair } => {
            let how = if nonpositive_pair { "before a nonpositive pair" } else { "on upper lag >= 8 tau" };
            (Some(tau), format!("tau {tau:9.4}  last lag {last_lag:4}  closed {how}"))
        }
        PairedWindow::Unclosed { tau } => (None, format!("tau {tau:9.4}  UNCLOSED by lag {}", READINGS / 4)),
        PairedWindow::ZeroVariance => (None, "ZERO VARIANCE".to_string()),
    }
}

fn block_length(tau_star: f64) -> usize {
    let target = (16.0 * tau_star).max(32.0);
    let mut b = 1usize;
    while (b as f64) < target {
        b *= 2;
    }
    b
}

fn main() -> Result<(), Box<dyn Error>> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.len() != 4 {
        return Err("usage: n17_pilot_reduce HOT_RAW COLD_RAW HOT_TIMING COLD_TIMING".into());
    }
    let pilots = [
        read_pilot(&args[0], SEEDS[0].0, SEEDS[0].1)?,
        read_pilot(&args[1], SEEDS[1].0, SEEDS[1].1)?,
    ];
    println!("YM-N17 pilots, independent reduction (Claude); design: ledger/evidence/YM-N17/design.md at 9ec9e1c3");
    println!("metadata: L={SIDE} Nt={TEMPORAL} beta={BETA} thermal={THERMAL} stride={STRIDE} readings={READINGS}; seeds hot {} cold {}", SEEDS[0].1, SEEDS[1].1);
    println!("contiguity: indices 1..{READINGS} in order, all finite, |P| <= 1.000001, in both files");

    let observables: [(&str, fn(f64) -> f64); 4] = [
        ("P", |p| p),
        ("|P|", |p: f64| p.abs()),
        ("P^2", |p| p * p),
        ("P^4", |p| p * p * p * p),
    ];
    let max_lag = READINGS / 4;
    let mut conclusive = true;
    let mut tau_star = 0.0f64;
    let mut tau_star_before = 0.0f64;
    println!("\nintegrated autocorrelation times in readings (paired lags, c = 8, search to lag {max_lag}):");
    for pilot in &pilots {
        for (name, f) in observables {
            let series: Vec<f64> = pilot.readings.iter().map(|&p| f(p)).collect();
            let (tau, text) = window_text(tau_int_paired(&series, WINDOW_FACTOR, max_lag, true));
            let (tau_before, text_before) = window_text(tau_int_paired(&series, WINDOW_FACTOR, max_lag, false));
            match (tau, tau_before) {
                (Some(t), Some(tb)) => {
                    tau_star = tau_star.max(t);
                    tau_star_before = tau_star_before.max(tb);
                }
                _ => conclusive = false,
            }
            println!("  {:4} {:4}  {text}", pilot.start, name);
            println!("            (reading with the estimate before the pair: {text_before})");
            println!("            (cross-check, not registered: automatic window of Madras and Sokal, c = 8: tau {:.4})", tau_int(&series, WINDOW_FACTOR));
        }
    }
    let block = block_length(tau_star);
    let block_before = block_length(tau_star_before);
    println!("\ntau* = {tau_star:.4}  ->  B = {block}   (16 tau* = {:.2}; with the other reading of the stop: tau* = {tau_star_before:.4}, B = {block_before})", 16.0 * tau_star);
    let block_gate = block <= LARGEST_BLOCK;
    println!("gate B <= {LARGEST_BLOCK}: {}", if block_gate { "passes" } else { "FAILS (no production)" });

    println!("\nequilibration gate: hot against cold, contiguous {GATE_BLOCK}-reading blocks per start, {} blocks each:", READINGS / GATE_BLOCK);
    let mut hold = false;
    for (name, f) in [("P^2", observables[2].1), ("P^4", observables[3].1)] {
        let mut stats = Vec::new();
        for pilot in &pilots {
            let series: Vec<f64> = pilot.readings.iter().map(|&p| f(p)).collect();
            let blocks = block_means(&series, GATE_BLOCK);
            let (m, se) = mean_and_standard_error(&blocks);
            let list: Vec<String> = blocks.iter().map(|b| format!("{b:.6}")).collect();
            println!("  {name} {:4} block means {}", pilot.start, list.join(" "));
            println!("  {name} {:4} mean {m:.6} +- {se:.6}", pilot.start);
            stats.push((m, se));
        }
        let difference = stats[0].0 - stats[1].0;
        let combined = (stats[0].1 * stats[0].1 + stats[1].1 * stats[1].1).sqrt();
        let ratio = difference.abs() / combined;
        let fails = ratio > GATE_SIGMAS;
        hold |= fails;
        println!(
            "  {name} hot - cold = {difference:+.6}, combined block standard error {combined:.6}, ratio {ratio:.2} ({})",
            if fails { "EXCEEDS 4: pilot hold" } else { "within 4" }
        );
    }

    let (hot_start, hot_finish) = read_timing(&args[2])?;
    let (cold_start, cold_finish) = read_timing(&args[3])?;
    let updates = THERMAL + STRIDE * READINGS;
    let longest = (hot_finish - hot_start).max(cold_finish - cold_start);
    let per_update = longest as f64 / updates as f64;
    let count = (32 * block).max(4096);
    let production_updates = CHAINS * (count + STRIDE * count);
    let predicted = production_updates as f64 * per_update;
    println!("\ncapacity: pilots took {} s (hot) and {} s (cold) for {updates} updates each; {:.3} ms per update (the longer, applied to L = 10 as well)",
        hot_finish - hot_start, cold_finish - cold_start, 1e3 * per_update);
    println!("  production at B = {block}: {CHAINS} chains x ({count} + {STRIDE} x {count}) updates = {production_updates}; predicted {:.0} s ({:.1} min)", predicted, predicted / 60.0);
    let latest_start = DEADLINE - predicted.ceil() as i64;
    println!("  latest start for completion by {} (deadline 00:00 UTC less 15 min): {}; pilots finished {}", clock(DEADLINE), clock(latest_start), clock(cold_finish));
    let capacity = cold_finish <= latest_start;

    let decision = if !conclusive {
        "INCONCLUSIVE pilot: a window did not close or a variance vanished"
    } else if !block_gate {
        "NO PRODUCTION: B > 512"
    } else if hold {
        "PILOT HOLD: a hot-cold moment difference exceeds four combined block standard errors"
    } else if !capacity {
        "CAPACITY HOLD"
    } else {
        "PROCEED to production with the block length above"
    };
    println!("\nbranch decision: {decision}");
    Ok(())
}
