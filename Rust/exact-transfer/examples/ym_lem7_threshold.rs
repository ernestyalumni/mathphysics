//! YM-LEM7: extrapolation of the bound of Lemma 7 of YM-AXP to larger cubes.
//!
//! Inputs (command line): eps1 = the screening constant at a collar of one fine layer, ratio =
//! its factor per further fine layer, gamma = the growth power of the layer loss. Model:
//!   eps(j) = eps1 * ratio^(j-1),   delta(j, n') = 1 - (1 - 2j/(n'+2))^gamma,
//! for collars j = 1, 2, ... with 2j < n'. Two bounds on the averaged constant are evaluated:
//!   registered:  eps + sqrt(delta)                                   (Lemma 7 as first stated)
//!   sharper:     eps sqrt(1-delta) + sqrt(1-eps^2) sqrt(delta) if eps^2 + delta <= 1, else 1
//!                                                                     (from the review of YM-AXP)
//! For each cube side n' the program prints the collar that minimizes each bound and the
//! minimum, and reports the smallest even n' at which each minimum is below one and below 1/2.
//!
//! This is arithmetic on fitted parameters, not a computation in the model. The inputs come
//! from `ym_lem7_collar.rs`.

use std::env;
use std::process;

fn registered(eps: f64, delta: f64) -> f64 {
    eps + delta.sqrt()
}

fn sharper(eps: f64, delta: f64) -> f64 {
    if eps * eps + delta <= 1.0 {
        eps * (1.0 - delta).sqrt() + (1.0 - eps * eps).sqrt() * delta.sqrt()
    } else {
        1.0
    }
}

/// (best collar, minimum) of the bound over the collars that fit in a cube of this side.
fn best(eps1: f64, ratio: f64, gamma: f64, side: usize, bound: fn(f64, f64) -> f64) -> (usize, f64) {
    let mut result = (0usize, f64::INFINITY);
    let mut collar = 1usize;
    while 2 * collar < side {
        let eps = eps1 * ratio.powi(collar as i32 - 1);
        let kept = 1.0 - 2.0 * collar as f64 / (side as f64 + 2.0);
        let delta = 1.0 - kept.powf(gamma);
        let value = bound(eps, delta);
        if value < result.1 {
            result = (collar, value);
        }
        collar += 1;
    }
    result
}

fn main() {
    let arguments: Vec<String> = env::args().collect();
    if arguments.len() != 4 {
        eprintln!("usage: ym_lem7_threshold <eps1> <ratio> <gamma>");
        process::exit(2);
    }
    let parse = |text: &String| -> f64 {
        text.parse::<f64>().unwrap_or_else(|_| {
            eprintln!("not a number: {text}");
            process::exit(2);
        })
    };
    let eps1 = parse(&arguments[1]);
    let ratio = parse(&arguments[2]);
    let gamma = parse(&arguments[3]);
    if !(eps1 > 0.0 && eps1 <= 1.0 && ratio > 0.0 && ratio < 1.0 && gamma > 0.0) {
        eprintln!("need 0 < eps1 <= 1, 0 < ratio < 1, gamma > 0");
        process::exit(2);
    }
    println!("YM-LEM7 threshold: eps(j) = {eps1} * {ratio}^(j-1), delta(j, n') = 1 - (1 - 2j/(n'+2))^{gamma}");
    println!("  n'      registered: collar, bound, bound^2          sharper: collar, bound, bound^2");
    let mut first: [[Option<usize>; 2]; 2] = [[None; 2]; 2];
    let mut side = 4usize;
    while side <= 1 << 20 {
        let (collar_r, value_r) = best(eps1, ratio, gamma, side, registered);
        let (collar_s, value_s) = best(eps1, ratio, gamma, side, sharper);
        for (which, value) in [value_r, value_s].into_iter().enumerate() {
            if first[which][0].is_none() && value < 1.0 {
                first[which][0] = Some(side);
            }
            if first[which][1].is_none() && value < 0.5 {
                first[which][1] = Some(side);
            }
        }
        if side.is_power_of_two() {
            println!(
                "  {side:<8}{collar_r:<4}{value_r:<10.5}{:<28.5}{collar_s:<4}{value_s:<10.5}{:.5}",
                value_r * value_r,
                value_s * value_s
            );
        }
        if first[0][1].is_some() && first[1][1].is_some() && side.is_power_of_two() && side >= 1024 {
            break;
        }
        side += 2;
    }
    for (which, name) in ["registered", "sharper"].into_iter().enumerate() {
        for (level, label) in ["1", "1/2"].into_iter().enumerate() {
            match first[which][level] {
                Some(side) => println!("{name} bound: smallest even n' with minimum below {label}: {side}"),
                None => println!("{name} bound: the minimum stays at or above {label} up to n' = 2^20"),
            }
        }
    }
}
