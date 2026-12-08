//! Reduce the two fixed-box energy series. The grid is indexed in tenths of beta.
use std::collections::BTreeMap;
use std::{env, fs};

#[derive(Clone, Copy)]
struct Row {
    energy: f64,
    error: f64,
    beta_action: f64,
}

type Lines = BTreeMap<(u32, u32), Row>;

fn number(line: &str, field: &str) -> f64 {
    line.split_once(field)
        .unwrap()
        .1
        .split_whitespace()
        .next()
        .unwrap()
        .parse()
        .unwrap()
}

fn read(path: &str) -> Lines {
    let mut result = Lines::new();
    for line in fs::read_to_string(path).unwrap().lines() {
        let extent = if line.starts_with("ti dims=[2, 4, 2, 2]") {
            2
        } else {
            assert!(line.starts_with("ti dims=[4, 4, 2, 2]"));
            4
        };
        assert!(line.contains("orth=false") && line.contains("sweeps=1000000"));
        let beta = 10.0 * number(line, " beta=");
        assert!((beta.round() - beta).abs() < 1e-10);
        let row = Row {
            energy: number(line, " E="),
            error: number(line, " err="),
            beta_action: number(line, " betaS_per_site="),
        };
        assert!(result.insert((beta.round() as u32, extent), row).is_none());
    }
    result
}

fn integrate(rows: &Lines) {
    let grid: Vec<u32> = (0..=40).chain((42..=120).step_by(2)).collect();
    assert_eq!(rows.len(), 2 * grid.len());
    let mut weights = vec![0.0; grid.len()];
    let sample_variance: Vec<_> = grid
        .iter()
        .map(|&key| (2.0 * rows[&(key, 2)].error).powi(2) + rows[&(key, 4)].error.powi(2))
        .collect();
    let mut weights_at_six = Vec::new();
    let mut at_six = 0.0;
    println!("beta cost stderr cost-log2 integrand betaS/site(A)");
    for i in (2..grid.len()).step_by(2) {
        let width = f64::from(grid[i] - grid[i - 2]) / 10.0;
        assert_eq!(2 * grid[i - 1], grid[i] + grid[i - 2]);
        for (w, coeff) in weights[i - 2..=i].iter_mut().zip([1., 4., 1.]) {
            *w += width * coeff / 6.0;
        }
        if ![10, 20, 30, 40, 60, 80, 100, 120].contains(&grid[i]) {
            continue;
        }
        let mut cost = 0.0;
        let mut variance = 0.0;
        for j in 0..=i {
            let (key, w) = (grid[j], weights[j]);
            let (a, b) = (rows[&(key, 2)], rows[&(key, 4)]);
            cost += w * (2.0 * a.energy - b.energy);
            variance += w * w * sample_variance[j];
        }
        let (a, b) = (rows[&(grid[i], 2)], rows[&(grid[i], 4)]);
        println!(
            "{} {cost:.8} {:.8} {:.8} {:.8} {:.8}",
            grid[i] / 10,
            variance.sqrt(),
            cost - std::f64::consts::LN_2,
            2.0 * a.energy - b.energy,
            a.beta_action
        );
        if grid[i] == 60 {
            at_six = cost;
            weights_at_six.clone_from(&weights);
        }
        if grid[i] == 120 {
            let intercept_variance: f64 = (0..grid.len())
                .map(|j| (2.0 * weights[j] - weights_at_six[j]).powi(2) * sample_variance[j])
                .sum();
            println!(
                "intercept {:.8} coefficient {:.8} intercept_stderr {:.8}",
                2.0 * cost - at_six,
                12.0 * (at_six - cost),
                intercept_variance.sqrt()
            );
        }
    }
}

fn compare(reference: &Lines, paths: &[String]) {
    let mut rerun = read(&paths[0]);
    for (key, row) in read(&paths[1]) {
        assert!(rerun.insert(key, row).is_none());
    }
    assert_eq!(rerun.len(), 22);
    println!("beta L1 author_E author_SE replay_E replay_SE delta/combined_SE");
    for (key, value) in rerun {
        let old = reference[&key];
        let diff = (value.energy - old.energy) / value.error.hypot(old.error);
        println!(
            "{:.1} {} {:.6} {:.6} {:.6} {:.6} {diff:.3}",
            f64::from(key.0) / 10.0,
            key.1,
            old.energy,
            old.error,
            value.energy,
            value.error
        );
    }
}

fn main() {
    let paths: Vec<_> = env::args().skip(1).collect();
    let reference = read(&paths[0]);
    match paths.len() {
        1 => integrate(&reference),
        3 => compare(&reference, &paths[1..]),
        _ => panic!("usage: reduce committed-lines [rerun-small rerun-large]"),
    }
}
