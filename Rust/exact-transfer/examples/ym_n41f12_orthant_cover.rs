//! YM-N41F12: exact cover of the cap-two corner inequalities of YM-N41F11 by 128 orthant boxes.
//!
//!   cargo run --release --offline --example ym_n41f12_orthant_cover -- invariant.csv
//!
//! Arithmetic: 128-bit integers with overflow checks. See ledger/evidence/YM-N41F12/registration.md.

use num_bigint::BigInt;
use num_rational::BigRational;
use num_traits::{One, Signed, ToPrimitive, Zero};
use std::collections::BTreeMap;
use std::process::Command;

const DIGEST: &str = "335d5959bc144cbfd152715ab286122b51a8f996e8f193d43d88aa3311a3e49c";
const SHIFT: u32 = 28;
const SIDE: usize = 9;
const CELLS: usize = 531441;
/// Variables s, u, v, w, z, h; the last one is fastest.
const STRIDES: [usize; 6] = [59049, 6561, 729, 81, 9, 1];
/// Exponents of a_1, a_2, a_3, p = v1.v2, q = v1.v3, r = v2.v3, omega = v1.(v2 x v3).
type Exponent = [usize; 7];
type Polynomial = BTreeMap<Exponent, i128>;

struct Target {
    name: &'static str,
    /// scale * [ threshold M^2 + sum_k weights_k m_k ] with m = (Z, U, V, U0, V0); all entries integer.
    square: i128,
    weights: [i128; 5],
    certify: bool,
}

fn binomial(n: usize, k: usize) -> i128 {
    (0..k).fold(1, |b, i| b * (n - i) as i128 / (i + 1) as i128)
}

fn read_table(path: &str) -> [Polynomial; 6] {
    let output = Command::new("sha256sum").arg(path).output().expect("sha256sum");
    assert!(String::from_utf8_lossy(&output.stdout).starts_with(DIGEST), "unexpected input digest");
    let names = ["M", "Z", "U", "V", "U0", "V0"];
    let mut table: [Polynomial; 6] = Default::default();
    for line in std::fs::read_to_string(path).unwrap().lines().skip(1) {
        let f: Vec<&str> = line.split(',').collect();
        let key: Exponent = std::array::from_fn(|i| f[i].parse().unwrap());
        let (num, den): (BigInt, BigInt) = (f[8].parse().unwrap(), f[9].parse().unwrap());
        assert!(den.is_positive());
        // Nearest integer to 2^SHIFT num/den.
        let two = BigInt::from(2);
        let doubled: BigInt = (num << (SHIFT + 1)) + &den;
        let below = &two * &den;
        let mut value = &doubled / &below;
        if doubled.is_negative() && !(&doubled % &below).is_zero() {
            value -= 1;
        }
        let slot = names.iter().position(|n| *n == f[7]).unwrap();
        assert!(table[slot].insert(key, value.to_i128().unwrap()).is_none(), "duplicate entry");
    }
    table
}

/// Power coefficients in the chart variables after clearing (1+r_1)^4 (1+r_2)^4 (1+r_3)^4.
fn chart_polynomial(terms: &Polynomial, chart: usize) -> Vec<i128> {
    let radial = |a: usize, b: usize| -> Vec<i128> {
        let mut out = vec![0; a + b + 1];
        for i in 0..=a {
            for j in 0..=b {
                out[i + j] += binomial(a, i) * binomial(b, j) * if i % 2 == 0 { 1 } else { -1 };
            }
        }
        out
    };
    let mut out = vec![0i128; CELLS];
    for (e, coefficient) in terms {
        let weight = [e[0] + e[3] + e[4] + e[6], e[1] + e[3] + e[5] + e[6], e[2] + e[4] + e[5] + e[6]];
        assert!(weight.iter().all(|&w| w <= 4), "degree above four");
        let odd = (0..3).filter(|i| chart >> i & 1 == 1 && e[*i] % 2 == 1).count();
        let scale = coefficient * if odd % 2 == 1 { -1 } else { 1 } * 4i128.pow((e[3] + e[4] + e[5]) as u32) * 8i128.pow(e[6] as u32);
        let factors: [Vec<i128>; 3] = std::array::from_fn(|i| radial(e[i], 4 - weight[i]));
        // t1.t2 = s u, t1.t3 = s w, t2.t3 = u w + v z, t1.(t2 x t3) = s v h.
        for j in 0..=e[5] {
            let c = scale * binomial(e[5], j);
            for (i1, a) in factors[0].iter().enumerate() {
                let s = 2 * i1 + e[3] + e[4] + e[6];
                for (i2, b) in factors[1].iter().enumerate() {
                    for k in 0..=i2 {
                        let u = 2 * k + e[3] + e[5] - j;
                        let v = 2 * (i2 - k) + j + e[6];
                        let cb = c * a * b * binomial(i2, k);
                        for (i3, d) in factors[2].iter().enumerate() {
                            for l in 0..=i3 {
                                for m in 0..=i3 - l {
                                    let w = 2 * l + e[4] + e[5] - j;
                                    let z = 2 * m + j;
                                    let h = 2 * (i3 - l - m) + e[6];
                                    let powers = [s, u, v, w, z, h];
                                    assert!(powers.iter().all(|&p| p < SIDE));
                                    let cell: usize = powers.iter().zip(STRIDES).map(|(p, q)| p * q).sum();
                                    out[cell] += cb * d * binomial(i3, l) * binomial(i3 - l, m);
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    out
}

/// In each variable replace p_j by sum_(j<=k) C(8-j,k-j) p_j = C(8,k) b_k.
fn scaled_bernstein(p: &mut [i128]) {
    let matrix: [[i128; SIDE]; SIDE] = std::array::from_fn(|k| std::array::from_fn(|j| if j <= k { binomial(8 - j, k - j) } else { 0 }));
    for stride in STRIDES {
        for base in (0..CELLS).filter(|b| b / stride % SIDE == 0) {
            let line: [i128; SIDE] = std::array::from_fn(|j| p[base + j * stride]);
            for k in 0..SIDE {
                p[base + k * stride] = (0..=k).map(|j| matrix[k][j] * line[j]).sum();
            }
        }
    }
}

/// Number of boxes without a negative coefficient, number of coefficients read, least unscaled coefficient.
fn cover(charts: &[Vec<i128>], unit: f64) -> (usize, usize, f64) {
    let next = std::sync::atomic::AtomicUsize::new(0);
    let results = std::sync::Mutex::new(vec![]);
    std::thread::scope(|scope| {
        for _ in 0..4 {
            scope.spawn(|| loop {
                let index = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                if index >= 128 {
                    break;
                }
                let mut p = charts[index / 16].clone();
                for (cell, value) in p.iter_mut().enumerate() {
                    // Reflect u, w, z, h according to the four bits of the orthant.
                    let odd = [1usize, 3, 4, 5].iter().enumerate().filter(|(bit, axis)| index >> bit & 1 == 1 && cell / STRIDES[**axis] % SIDE % 2 == 1).count();
                    if odd % 2 == 1 {
                        *value = -*value;
                    }
                }
                scaled_bernstein(&mut p);
                let pass = p.iter().all(|&v| v >= 0);
                let least = p
                    .iter()
                    .enumerate()
                    .map(|(cell, &v)| v as f64 / unit / STRIDES.iter().map(|s| binomial(8, cell / s % SIDE) as f64).product::<f64>())
                    .fold(f64::MAX, f64::min);
                results.lock().unwrap().push((pass, p.len(), least));
            });
        }
    });
    let results = results.into_inner().unwrap();
    assert_eq!(results.len(), 128);
    (results.iter().filter(|r| r.0).count(), results.iter().map(|r| r.1).sum(), results.iter().map(|r| r.2).fold(f64::MAX, f64::min))
}

/// Double-precision comparison of the chart polynomials with the invariant form at random points.
fn mismatch(terms: &Polynomial, charts: &[Vec<i128>], unit: f64) -> f64 {
    let mut state = 88172645463325252u64;
    let mut random = || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state >> 11) as f64 / (1u64 << 53) as f64
    };
    let mut worst = 0.0f64;
    for (chart, p) in charts.iter().enumerate() {
        for _ in 0..3 {
            let y: [f64; 6] = std::array::from_fn(|i| if i == 0 || i == 2 { 0.7 * random() } else { 1.4 * random() - 0.7 });
            let t = [[y[0], 0.0, 0.0], [y[1], y[2], 0.0], [y[3], y[4], y[5]]];
            let r = t.map(|v| v.iter().map(|x| x * x).sum::<f64>());
            let x: [[f64; 4]; 3] = std::array::from_fn(|i| {
                let sign = if chart >> i & 1 == 1 { -1.0 } else { 1.0 };
                [sign * (1.0 - r[i]) / (1.0 + r[i]), 2.0 * t[i][0] / (1.0 + r[i]), 2.0 * t[i][1] / (1.0 + r[i]), 2.0 * t[i][2] / (1.0 + r[i])]
            });
            let dot = |a: [f64; 4], b: [f64; 4]| a[1] * b[1] + a[2] * b[2] + a[3] * b[3];
            let volume = x[0][1] * (x[1][2] * x[2][3] - x[1][3] * x[2][2]) - x[0][2] * (x[1][1] * x[2][3] - x[1][3] * x[2][1]) + x[0][3] * (x[1][1] * x[2][2] - x[1][2] * x[2][1]);
            let arguments = [x[0][0], x[1][0], x[2][0], dot(x[0], x[1]), dot(x[0], x[2]), dot(x[1], x[2]), volume];
            let direct: f64 = terms.iter().map(|(e, c)| *c as f64 / unit * (0..7).map(|i| arguments[i].powi(e[i] as i32)).product::<f64>()).sum();
            let cleared: f64 = p
                .iter()
                .enumerate()
                .filter(|(_, c)| **c != 0)
                .map(|(cell, c)| *c as f64 / unit * (0..6).map(|i| y[i].powi((cell / STRIDES[i] % SIDE) as i32)).product::<f64>())
                .sum();
            let factor: f64 = r.iter().map(|r| (1.0 + r).powi(4)).product();
            worst = worst.max((cleared / factor - direct).abs());
        }
    }
    worst
}

fn rational(text: &str) -> BigRational {
    let (whole, fraction) = text.split_once('.').unwrap_or((text, ""));
    BigRational::new(format!("{whole}{fraction}").parse().unwrap(), BigInt::from(10).pow(fraction.len() as u32))
}

/// Smallest multiple of 1e-12 whose square is at least the argument.
fn upper_root(value: &BigRational) -> BigRational {
    let unit = BigInt::from(10).pow(12);
    let mut root = (value * BigRational::from_integer(&unit * &unit)).ceil().to_integer().sqrt();
    while BigRational::new(&root * &root, &unit * &unit) < *value {
        root += 1;
    }
    BigRational::new(root, unit)
}

/// Full-spin consequence of finite bounds (u, ell, S) by C0s and C0u.
fn propagate(label: &str, finite: [&str; 3], full: [&str; 3], lambda: &str, floor: &str) {
    let (h, m) = (rational("0.002078"), rational("0.000424"));
    let one = BigRational::one();
    let two = rational("2");
    let floor = rational(floor);
    let [upper_u, upper_ell, joined] = full.map(rational);
    let lambda = rational(lambda);
    let weights = [
        &two * (&one + &lambda) + &upper_ell,
        &two * (&one + &one / &lambda) * &upper_u + &upper_ell,
        rational("0.6") * &upper_ell,
    ];
    let largest = weights.iter().max().unwrap().clone();
    let bound = |v: &str, tail: BigRational| {
        let root = (&one + &m / &floor) * upper_root(&rational(v)) + tail / &floor;
        &root * &root
    };
    let u = bound(finite[0], m.clone());
    let ell = bound(finite[1], h.clone());
    let s = bound(finite[2], upper_root(&largest) * &h);
    let e = &s / ((&one - &upper_u) * (&one - &upper_u));
    let q = &e / (&one - rational("3") * &e + &e * &e);
    let contraction = &e / ((&one - &e) * (&one - &e));
    let show = |v: &BigRational| format!("{:.9}", v.to_f64().unwrap());
    println!("{label}: weights {:?}", weights.iter().map(&show).collect::<Vec<_>>());
    println!("  u < {} (needs {})  ell < {} (needs {})  S < {}  e_join < {}  q >= {}  K_1 <= {}", show(&u), full[0], show(&ell), full[1], show(&s), show(&e), show(&q), show(&contraction));
    println!("  hypotheses {}  e_join below {}: {}", if u <= upper_u && ell <= upper_ell { "hold" } else { "FAIL" }, full[2], e < joined);
}

fn main() {
    let path = std::env::args().nth(1).expect("invariant.csv");
    let table = read_table(&path);
    println!("coefficients per moment {:?}", table.iter().map(|p| p.len()).collect::<Vec<_>>());
    assert!(table.iter().all(|p| p.len() <= 1359));
    // Charge per moment: 1359 half units from rounding, and 2e-14 < 1 unit from the physical coefficients.
    let charge: i128 = 1359 / 2 + 1 + 1;
    let one = 1i128 << SHIFT;
    println!("charge per moment {:.3e}", charge as f64 / one as f64);

    let floor = |numerator: i128, denominator: i128| -> Polynomial {
        let mut terms: Polynomial = table[0].iter().map(|(e, c)| (*e, c * denominator)).collect();
        *terms.entry([0; 7]).or_insert(0) -= numerator * one + denominator * charge;
        terms
    };
    let run = |name: &str, terms: &Polynomial, unit: f64, certify: bool| -> bool {
        let charts: Vec<Vec<i128>> = (0..8).map(|chart| chart_polynomial(terms, chart)).collect();
        let (pass, read, least) = cover(&charts, unit);
        let verdict = if pass == 128 { "CERTIFIED" } else { "UNRESOLVED" };
        println!("{name}: boxes {pass}/128, {read} integer controls, least coefficient {least:.6e}, chart mismatch {:.1e}: {verdict}{}", mismatch(terms, &charts, unit), if certify { "" } else { " (control: must be UNRESOLVED)" });
        (pass == 128) == certify
    };
    let mut expected = run("mean M >= 7/10", &floor(7, 10), 10.0 * one as f64, true);

    // The table lists explicit zeros up to degree four; only the nonzero part of M may be squared.
    let mut lower: Polynomial = table[0].iter().filter(|(_, c)| **c != 0).map(|(e, c)| (*e, *c)).collect();
    *lower.entry([0; 7]).or_insert(0) -= charge;
    let mut square: Polynomial = BTreeMap::new();
    for (e, a) in &lower {
        for (f, b) in &lower {
            *square.entry(std::array::from_fn(|i| e[i] + f[i])).or_insert(0) += a * b;
        }
    }
    let targets = [
        Target { name: "published u <= .074", square: 1074, weights: [-1000, 0, 0, 0, 0], certify: true },
        Target { name: "published ell <= .245", square: 49, weights: [200, 0, -120, 0, -80], certify: true },
        Target { name: "published S <= .171", square: 1921, weights: [1000, 0, -150, -1750, -850], certify: true },
        Target { name: "tight u <= .057", square: 1057, weights: [-1000, 0, 0, 0, 0], certify: true },
        Target { name: "tight ell <= .094", square: 47, weights: [500, 0, -300, 0, -200], certify: true },
        Target { name: "tight S' <= .084", square: 31405, weights: [18605, 0, -1158, -29725, -17447], certify: true },
        Target { name: "control u <= .0536", square: 10536, weights: [-10000, 0, 0, 0, 0], certify: false },
        Target { name: "control ell <= .0899", square: 899, weights: [10000, 0, -6000, 0, -4000], certify: false },
    ];
    for target in &targets {
        let mut terms: Polynomial = square.iter().map(|(e, c)| (*e, target.square * c)).collect();
        for (k, weight) in target.weights.iter().enumerate() {
            for (e, c) in &table[k + 1] {
                *terms.entry(*e).or_insert(0) += weight * c * one;
            }
        }
        *terms.entry([0; 7]).or_insert(0) -= target.weights.iter().map(|w| w.abs()).sum::<i128>() * charge * one;
        // Report in units of M^2: the weight of Z is common to every target up to the scale below.
        let scale = match target.weights[0].abs() {
            18605 => 20000.0,
            500 => 500.0,
            w => w as f64,
        };
        expected &= run(target.name, &terms, scale * one as f64 * one as f64, target.certify);
    }
    propagate("published, mean floor .56", ["0.074", "0.245", "0.171"], ["0.075", "0.25", "0.20616"], "0.25", "0.56");
    propagate("tight, mean floor .56", ["0.057", "0.094", "0.084"], ["0.0575", "0.0965", "0.0986"], "0.16", "0.56");
    propagate("tight, mean floor .699576", ["0.057", "0.094", "0.084"], ["0.0575", "0.0965", "0.0978"], "0.16", "0.699576");
    println!("registered outcome: {}", if expected { "as predicted" } else { "NOT as predicted" });
}
