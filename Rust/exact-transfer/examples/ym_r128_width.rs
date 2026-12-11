use exact_transfer::exact::{power, trace};
use num_bigint::BigInt;
use num_rational::BigRational;
use num_traits::{One, Zero};

fn cleared_trace(s: usize, t: usize) -> BigInt {
    let diagonal = BigInt::one() << (15 * s);
    let off: BigInt = BigInt::one() << (8 * s);
    let matrix = vec![vec![diagonal, off.clone()], vec![off, BigInt::from(4)]];
    trace(&power(&matrix, 2 * t))
}

fn pair(s: usize, t: usize) -> BigInt {
    cleared_trace(s, t) * cleared_trace(t, s)
}

fn partition(x: [usize; 4]) -> BigInt {
    let mut value = BigInt::one();
    for i in 0..4 {
        for j in i + 1..4 {
            let copies: usize = (0..4).filter(|&k| k != i && k != j).map(|k| x[k]).product();
            value *= pair(x[i], x[j]).pow(copies as u32);
        }
    }
    value
}

fn full_ratio(x: [usize; 4], axis: usize) -> BigRational {
    let mut doubled = x;
    doubled[axis] *= 2;
    BigRational::new(partition(x).pow(2), partition(doubled))
}

fn pair_ratio(s: usize, t: usize) -> BigRational {
    BigRational::new(pair(s, t).pow(2), pair(2 * s, t))
}

fn main() {
    let one = BigRational::one();
    let small = pair_ratio(1, 2);
    let slack = one.clone() - (small.clone() - &one) * BigInt::from(960);
    assert!(small > one && slack > BigRational::zero());
    let seed = small.pow(12);
    for axis in 0..4 {
        let mut x = [2; 4];
        x[axis] = 1;
        assert_eq!(full_ratio(x, axis), seed);
    }
    println!("seed: four equal costs; exact sufficient upper-bound slack positive");
    let shape = [2, 4, 3, 2];
    let expected = partition(shape);
    let mut checked = 0;
    for i in 0..4 {
        for j in 0..4 {
            for k in 0..4 {
                if i == j || i == k || j == k { continue; }
                let l = 6 - i - j - k;
                assert_eq!(partition([shape[i], shape[j], shape[k], shape[l]]), expected);
                checked += 1;
            }
        }
    }
    assert_eq!(checked, 24);
    println!("permutation checks: {checked}");
    for y in [3, 4] {
        let pair_delta = pair_ratio(2, y).pow(2) / pair_ratio(2, 2).pow(y as i32);
        let full_delta = full_ratio([2, 4, y, 2], 0).pow(2)
            / full_ratio([2, 4, 2, 2], 0).pow(y as i32);
        assert!(pair_delta > one);
        assert_eq!(full_delta, pair_delta.pow(8));
        let witness = pair_delta.numer() - pair_delta.denom();
        println!("width {y}: positive exact difference; pair witness {} bits, denominator {} bits; full ratio equals pair ratio to power 8",
            witness.bits(), pair_delta.denom().bits());
    }
}
