//! Second implementation of the side-6 certificate of YM-R552star, Theorem 4.1, written from the
//! note alone (weights, atoms and masses as printed there; no code of the producer was read).
//!
//! Exact integer arithmetic for the offsets 0 and {0,1}^4 and for kappa, loss and the threshold;
//! double precision for the far offsets, where only the sign of 1 - M C - b is needed.
//!
//! Build: `rustc -O --edition 2021 -C overflow-checks=on ym_r552starr_check.rs`

const N: i128 = 991_967_816_189;
const M: i128 = 4_329; // over N
const MASS: [i128; 3] = [400_251_153_328, 143_333_475_675, 110_223_015_408]; // over N
const ATOM: [[(i128, i128); 4]; 3] = [
    [(-1, 1), (-1, 1), (1, 2), (1, 2)],
    [(-1, 1), (-1, 1), (3, 5), (3, 5)],
    [(-4, 9), (-4, 9), (-4, 9), (-4, 9)],
];

fn weight(z: [i64; 4]) -> i128 {
    let mut d = z.map(|x| x.min(5 - x));
    d.sort();
    match d {
        [0, 0, 0, 0] => 226, [0, 0, 0, 1] => 238, [0, 0, 0, 2] => 241, [0, 0, 1, 1] => 287, [0, 0, 1, 2] => 302,
        [0, 0, 2, 2] => 324, [0, 1, 1, 1] => 403, [0, 1, 1, 2] => 429, [0, 1, 2, 2] => 472, [0, 2, 2, 2] => 530,
        [1, 1, 1, 1] => 627, [1, 1, 1, 2] => 670, [1, 1, 2, 2] => 752, [1, 2, 2, 2] => 859, [2, 2, 2, 2] => 1000,
        _ => unreachable!(),
    }
}

fn points(r: i64) -> Vec<[i64; 4]> {
    (0..r.pow(4)).map(|i| [i % r, i / r % r, i / r / r % r, i / r / r / r]).collect()
}

fn correlation(delta: [i64; 4]) -> i128 {
    points(6)
        .into_iter()
        .filter_map(|z| {
            let y: [i64; 4] = std::array::from_fn(|m| z[m] + delta[m]);
            y.iter().all(|c| (0..6).contains(c)).then(|| weight(z) * weight(y))
        })
        .sum()
}

fn permutations() -> Vec<[usize; 4]> {
    points(4).into_iter().map(|p| p.map(|x| x as usize)).filter(|p| (0..4).all(|a| p.contains(&a))).collect()
}

/// Orbit average of prod cos(k_mu delta_mu) times mass times N, for delta in {0,1}^4, over 24*900*6561.
fn near_moment(delta: [i64; 4]) -> i128 {
    let den = 24 * 900 * 6561;
    let mut total = 0;
    for (atom, mass) in ATOM.iter().zip(MASS) {
        for p in permutations() {
            let (mut a, mut b) = (1, 1);
            for m in 0..4 {
                if delta[m] == 1 {
                    a *= atom[p[m]].0;
                    b *= atom[p[m]].1;
                }
            }
            assert_eq!(den / 24 % b, 0);
            total += mass * a * (den / 24 / b);
        }
    }
    total
}

fn far_moment(delta: [i64; 4]) -> f64 {
    let perms = permutations();
    let sum: f64 = ATOM
        .iter()
        .zip(MASS)
        .map(|(atom, mass)| {
            let s: f64 = perms
                .iter()
                .map(|p| (0..4).map(|m| ((atom[p[m]].0 as f64 / atom[p[m]].1 as f64).acos() * delta[m] as f64).cos()).product::<f64>())
                .sum();
            mass as f64 * s / 24.0
        })
        .sum();
    sum / N as f64
}

fn gcd(a: i128, b: i128) -> i128 {
    if b == 0 { a.abs() } else { gcd(b, a % b) }
}

fn main() {
    let den = 24 * 900 * 6561_i128;
    let mut ok = true;
    // Coefficient identity: M C + b = 1 exactly at the fifteen adjacent offsets (up to signs).
    for delta in points(2).into_iter().filter(|d| d != &[0; 4]) {
        let gap = M * correlation(delta) * den + near_moment(delta) - N * den;
        ok &= gap == 0;
        if delta.windows(2).all(|p| p[0] >= p[1]) {
            println!("near {delta:?}: C = {}, M C + b - 1 = {gap} (over N*{den})", correlation(delta));
        }
    }
    // Far offsets in range: positive margin.
    let mut least = (f64::INFINITY, [0; 4]);
    let far: Vec<_> = points(6).into_iter().filter(|d| d.iter().any(|&x| x >= 2)).collect();
    for &delta in &far {
        let margin = 1.0 - M as f64 / N as f64 * correlation(delta) as f64 - far_moment(delta);
        if margin < least.0 {
            least = (margin, delta);
        }
    }
    ok &= least.0 > 1e-6;
    println!("far offsets in range: {}, least margin {:.9} at {:?}", far.len(), least.0, least.1);
    let b0: i128 = MASS.iter().sum();
    ok &= b0 <= N && M > 0 && MASS.iter().all(|&m| m > 0);
    println!("b_0 = {b0}/N, at most one: {}", b0 <= N);
    let total: i128 = points(6).into_iter().map(weight).sum();
    let (kappa_n, loss_n) = (M * total * total, M * correlation([0; 4]) + b0 - N); // kappa = kappa_n/(1296 N)
    let (p, q) = (loss_n * 1296, kappa_n);
    let g = gcd(p, q);
    ok &= (p / g, q / g) == (37_388_479_795, 43_172_762_984);
    println!("W = {total}, C_0 = {}, kappa = {:.6}, loss = {:.6}", correlation([0; 4]), kappa_n as f64 / 1296.0 / N as f64, loss_n as f64 / N as f64);
    println!("threshold = {}/{} = {:.9}", p / g, q / g, p as f64 / q as f64);
    println!("{}", if ok { "ALL CHECKS PASS" } else { "CHECK FAILED" });
}
