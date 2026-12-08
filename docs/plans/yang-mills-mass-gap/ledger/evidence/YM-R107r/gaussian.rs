//! Check the periodic/antiperiodic time determinant ratio by its transfer polynomial.
//! Real quantities use integer fixed-point arithmetic with 80 decimal places.
use num_bigint::BigInt;

fn atan_inverse(one: &BigInt, base: u32) -> BigInt {
    let mut power = one / base;
    let mut sum = BigInt::ZERO;
    for k in 0u32.. {
        let term = &power / (2 * k + 1);
        if term == BigInt::ZERO {
            break;
        }
        sum += term;
        power = -power / (base * base);
    }
    sum
}

fn link_eigenvalues(length: u32, anti: bool, pi: &BigInt, one: &BigInt) -> Vec<BigInt> {
    (0..length)
        .map(|k| {
            let index = 2 * k + u32::from(anti);
            let angle = pi * index.min(2 * length - index) / length;
            let angle_sq = &angle * &angle / one;
            let mut term = one.clone();
            let mut cosine = term.clone();
            for j in 1u32.. {
                term = -term * &angle_sq / one / ((2 * j - 1) * (2 * j));
                if term == BigInt::ZERO {
                    break;
                }
                cosine += &term;
            }
            2 * (one - cosine)
        })
        .collect()
}

// b_j = 2 cosh(j omega). The two time products at length n are b_n -/+ 2.
fn log_ratio(time: u32, trace: &BigInt, one: &BigInt) -> BigInt {
    let mut previous = one * 2;
    let mut current = trace.clone();
    for _ in 1..time {
        let next = trace * &current / one - previous;
        previous = current;
        current = next;
    }
    // log[(b_n+2)/(b_n-2)] = 2 atanh(2/b_n).
    let z = 2u32 * one * one / current;
    let z_sq = &z * &z / one;
    let mut power = z;
    let mut sum = BigInt::ZERO;
    for j in 0u32.. {
        let term = &power / (2 * j + 1);
        if term == BigInt::ZERO {
            break;
        }
        sum += term;
        power = power * &z_sq / one;
    }
    2 * sum
}

fn cost(n: u32, sides: [u32; 3], pi: &BigInt, one: &BigInt) -> BigInt {
    let mut result = BigInt::ZERO;
    for color in 0..3 {
        // Rotations by pi about axes 0 and 1 fix only the corresponding axis.
        let spectra = [
            link_eigenvalues(sides[0], false, pi, one),
            link_eigenvalues(sides[1], color != 0, pi, one),
            link_eigenvalues(sides[2], color != 1, pi, one),
        ];
        for a in &spectra[0] {
            for b in &spectra[1] {
                for c in &spectra[2] {
                    result += log_ratio(n, &(2 * one + a + b + c), one);
                }
            }
        }
    }
    result
}

// The winding line selects its axial color and zero momentum along the line.
// The slice sum also sets p2=0. The remaining small momentum is antiperiodic.
fn periodic_correlator(time_length: usize, thickness: usize, lag: usize) -> f64 {
    let mut result = 0.0;
    for t in 0..time_length {
        let p_time = std::f64::consts::TAU * t as f64 / time_length as f64;
        for m in 0..thickness {
            let p_small = std::f64::consts::PI * (2 * m + 1) as f64 / thickness as f64;
            result +=
                (p_time * lag as f64).cos() / (4.0 - 2.0 * p_time.cos() - 2.0 * p_small.cos());
        }
    }
    result
}

fn main() {
    let one = BigInt::from(10u32).pow(80);
    let pi = 16 * atan_inverse(&one, 5) - 4 * atan_inverse(&one, 239);
    println!("n L2 l3 l4 kappa (rounded to 30 decimal places)");
    for (n, l3, l4) in [
        (4, 1, 1),
        (6, 2, 2),
        (8, 3, 3),
        (9, 4, 4),
        (10, 4, 4),
        (2, 2, 2),
        (6, 1, 2),
        (6, 2, 1),
    ] {
        let value = cost(n, [2 * n, l3, l4], &pi, &one);
        let unit = BigInt::from(10u32).pow(50);
        let rounded: BigInt = (value + &unit / 2u32) / unit;
        let digits = format!("{:0>31}", rounded.to_string());
        let split = digits.len() - 30;
        println!(
            "{n} {} {l3} {l4} {}.{}",
            2 * n,
            &digits[..split],
            &digits[split..]
        );
    }
    println!("L1 l lag finite-period Gaussian effective mass");
    for (l, lag) in [(2, 0), (4, 3)] {
        let mass = (periodic_correlator(16, l, lag) / periodic_correlator(16, l, lag + 1)).ln();
        println!("16 {l} {lag} {mass:.9}");
    }
}
