//! YM-R124r: checks of the finite-box certificate and of the sector-sum thresholds of YM-R124.
//!
//! 1. The Taylor truncation: eps_k = x^(k+1) / ((k+1)! (1 - x/(k+2))) with x = 2 beta, as an exact
//!    rational, and the envelope 2 m eps_k >= 2 m log(1 + eps_k) for the box (n, 2n, 2n, 2n),
//!    m = 6 n (2n)^3; the least degree k reaching a target envelope, for growing n.
//! 2. The thresholds on the excited-state sum s at the costs 1/80 and 1/45.
//! 3. The cost of one free oscillator with L omega = pi.
//! 4. The moments of a unit quaternion, (1/2)_r / (2)_r = Catalan(r) / 4^r, and two mixed moments.
//! 5. The rank of the truncated one-link kernel in the character basis and the size of the exact
//!    contraction on the box n = 6.
use exact_transfer::exact::{fmt_e, to_f64, Q};
use num_bigint::BigInt;
use num_traits::{One, Zero};

fn factorial(n: u64) -> BigInt {
    (1..=n).fold(BigInt::one(), |acc, i| acc * BigInt::from(i))
}

/// eps_k for x = p/q, exact; requires k + 2 > x.
fn eps(x: &Q, k: u64) -> Q {
    let mut power = Q::one();
    for _ in 0..=k {
        power = &power * x;
    }
    let denominator = Q::from_integer(factorial(k + 1)) * (Q::one() - x / Q::from_integer(BigInt::from(k + 2)));
    power / denominator
}

/// Pochhammer (a)_r for rational a.
fn pochhammer(a: &Q, r: u64) -> Q {
    (0..r).fold(Q::one(), |acc, i| acc * (a + Q::from_integer(BigInt::from(i))))
}

fn moment(exponents: [u64; 4]) -> Q {
    let half = Q::new(BigInt::one(), BigInt::from(2));
    let two = Q::from_integer(BigInt::from(2));
    let numerator = exponents.iter().fold(Q::one(), |acc, &r| acc * pochhammer(&half, r));
    numerator / pochhammer(&two, exponents.iter().sum())
}

fn main() {
    println!("YM-R124r certificate checks (Claude)");
    // 1. Taylor truncation.
    let x = Q::new(BigInt::from(23), BigInt::from(5)); // 2 beta with beta = 23/10
    for n in [6u64] {
        let m = 6 * n * (2 * n).pow(3);
        let e24 = eps(&x, 24);
        let envelope = Q::from_integer(BigInt::from(2 * m)) * &e24;
        println!("box n={n}: m={m} plaquettes; eps_24 = {}; 2 m eps_24 = {} (an upper bound for 2 m log(1+eps))", fmt_e(to_f64(&e24), 6), fmt_e(to_f64(&envelope), 9));
    }
    for target in [1e-3f64, 1e-6] {
        let mut row = Vec::new();
        for n in [6u64, 12, 24, 48, 96] {
            let m = 6 * n * (2 * n).pow(3);
            let mut k = 5u64;
            loop {
                let envelope = Q::from_integer(BigInt::from(2 * m)) * eps(&x, k);
                if to_f64(&envelope) <= target {
                    break;
                }
                k += 1;
            }
            row.push(format!("n={n}:k={k}"));
        }
        println!("least degree with 2 m eps_k <= {target:e} at beta = 23/10: {}", row.join(" "));
    }
    // 2. Thresholds on s.
    for (name, d) in [("1/80", 1.0f64 / 80.0), ("1/45", 1.0 / 45.0)] {
        let sufficient = (d / 2.0).exp() - 1.0;
        let y = d.exp() - 1.0;
        let necessary = y / (1.0 + (1.0 - y * y).sqrt());
        println!("cost {name}: sufficient s <= {}; necessary s <= {} (weaker necessary bound from q <= s: s <= {})", fmt_e(sufficient, 10), fmt_e(necessary, 10), fmt_e(y, 10));
    }
    // 3. One free oscillator, L omega = pi.
    let r = (-std::f64::consts::PI).exp();
    println!("one oscillator with L omega = pi: cost log((1+e^-pi)/(1-e^-pi)) = {}", fmt_e(((1.0 + r) / (1.0 - r)).ln(), 10));
    // 4. Quaternion moments.
    let mut ok = true;
    for rr in 0..=8u64 {
        let catalan = Q::new(factorial(2 * rr), factorial(rr) * factorial(rr + 1));
        let semicircle = catalan / Q::from_integer(BigInt::from(4u64.pow(rr as u32)));
        ok &= moment([rr, 0, 0, 0]) == semicircle;
    }
    println!("E[q0^(2r)] = Catalan(r)/4^r (the semicircle law of half the trace) for r = 0..8: {ok}");
    println!("E[q0^2] = {}, E[q0^4] = {}, E[q0^2 q1^2] = {}, E[q0^2 q1^2 q2^2 q3^2] = {}", moment([1, 0, 0, 0]), moment([2, 0, 0, 0]), moment([1, 1, 0, 0]), moment([1, 1, 1, 1]));
    // 5. Size of the exact contraction.
    let k = 24u64;
    let rank: u64 = (1..=(k + 1)).map(|dim| dim * dim).sum();
    let n = 6u64;
    let slice_links = 3 * (2 * n).pow(3);
    let digits = slice_links as f64 * (rank as f64).log10();
    println!("degree {k}: one-link kernel rank sum_(j<=k/2) (2j+1)^2 = {rank}; a slice of the box n={n} has {slice_links} links; rank of the truncated slice kernel ~ 10^{digits:.0}");
    let _ = BigInt::zero();
}
