// Usage: cargo run --release (Rust 2021). Cargo.toml dependencies:
// num-bigint = "0.4", num-rational = "0.4", num-traits = "0.2".

use num_bigint::BigInt;
use num_rational::Ratio;
use num_traits::{One, Zero};
use std::collections::BTreeMap;

type Rational = Ratio<BigInt>;

const SITES: usize = 4 * 4 * 4;
const BONDS: usize = 3 * SITES;
const SCALE: i64 = 1_000_000_000_000;

fn integer(n: i64) -> Rational {
    Rational::from_integer(BigInt::from(n))
}

// Enumerate the 4^3 discrete momenta. For n=0,1,2,3, quarter-turn
// symmetry gives cos(2*pi*n/4) exactly, without floating-point arithmetic.
fn momentum_eigenvalues() -> BTreeMap<i64, u32> {
    fn cosine(n: u32) -> i64 {
        if n % 2 == 1 {
            0
        } else if n % 4 == 0 {
            1
        } else {
            -1
        }
    }

    let mut multiplicities = BTreeMap::new();
    for nx in 0..4 {
        for ny in 0..4 {
            for nz in 0..4 {
                let lambda = 2 * (cosine(nx) + cosine(ny) + cosine(nz));
                *multiplicities.entry(lambda).or_insert(0) += 1;
            }
        }
    }
    assert_eq!(
        multiplicities.values().sum::<u32>() as usize,
        SITES,
        "there must be 64 counted momenta"
    );
    multiplicities
}

fn rational_pow(base: Rational, mut exponent: u32) -> Rational {
    let mut result = Rational::one();
    let mut b = base;
    while exponent != 0 {
        if exponent & 1 == 1 {
            result = result * b.clone();
        }
        exponent >>= 1;
        if exponent != 0 {
            b = b.clone() * b;
        }
    }
    result
}

// Return (D(t), C(t)), evaluating the Ihara-Bass product directly.
fn evaluate(eigenvalues: &BTreeMap<i64, u32>, t: &Rational) -> (Rational, Rational) {
    let one = Rational::one();
    let t2 = t.clone() * t.clone();
    let mut d = rational_pow(
        one.clone() - t2.clone(),
        (BONDS - SITES) as u32,
    );

    for (&lambda, &multiplicity) in eigenvalues {
        let factor = one.clone() - t.clone() * integer(lambda) + integer(5) * t2.clone();
        d = d * rational_pow(factor, multiplicity);
    }

    let d2 = d.clone() * d.clone();
    let x = one.clone() / d2 - one;
    let c = integer(2) * x.clone() * x;
    (d, c)
}

fn t_value(beta: &Rational, choice: usize) -> Rational {
    if choice == 0 {
        beta.clone() / integer(4)
    } else {
        let beta2 = beta.clone() * beta.clone();
        // Kept directly in the requested continued-fraction form.
        beta.clone()
            / (integer(4)
                + beta2.clone() / (integer(6) + beta2 / integer(8)))
    }
}

fn floor_ceiling(c: &Rational) -> (BigInt, BigInt) {
    // C is nonnegative, so positive BigInt division gives the floor.
    let scaled_numerator = c.numer().clone() * BigInt::from(SCALE);
    let floor = scaled_numerator.clone() / c.denom().clone();
    let remainder = scaled_numerator % c.denom().clone();
    let ceiling = if remainder.is_zero() {
        floor.clone()
    } else {
        floor.clone() + BigInt::one()
    };
    (floor, ceiling)
}

fn pass_fail(flag: bool) -> &'static str {
    if flag { "PASS" } else { "FAIL" }
}

fn main() {
    let eigenvalues = momentum_eigenvalues();

    // Compact t=0 check: D(0)=1 and C(0)=0.
    assert_eq!(
        evaluate(&eigenvalues, &Rational::zero()),
        (Rational::one(), Rational::zero())
    );

    for &milli in &[367_i64, 368, 370, 371, 392, 393, 395, 396] {
        let beta = Rational::new(BigInt::from(milli), BigInt::from(1000));
        for choice in 0..2 {
            let t = t_value(&beta, choice);
            let (_, c) = evaluate(&eigenvalues, &t);
            let (floor, ceiling) = floor_ceiling(&c);

            // Exact cross multiplication: C>1/80 and C<1/45 respectively.
            let pass_80 = c.numer().clone() * BigInt::from(80) > c.denom().clone();
            let pass_45 = c.numer().clone() * BigInt::from(45) < c.denom().clone();
            let label = if choice == 0 {
                "beta/4"
            } else {
                "beta/(4+beta^2/(6+beta^2/8))"
            };

            println!(
                "beta={}/1000 t={} C=[{}*10^-12,{}*10^-12] gt_1/80={} lt_1/45={}",
                milli,
                label,
                floor,
                ceiling,
                pass_fail(pass_80),
                pass_fail(pass_45)
            );
        }
    }
}
