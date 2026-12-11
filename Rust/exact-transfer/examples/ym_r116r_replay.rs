//! YM-R116r: an independent recomputation of the exact Z2 tables of YM-R116, from the
//! definitions only. The Z2 gauge theory on the torus n0 x n1 x n2 has the plaquette weight
//! A + B sigma; the vortex reverses the sign of B on the 01-plaquette at spatial position (0,0)
//! in every slice of the third side. The transfer matrix along the third side is
//! T(s, s') = W(s) Gamma(s xor s'), with W the 01-plaquette weight of a slice and Gamma the sum
//! over the temporal links between two slices of the temporal-plaquette weights, so that
//! Tr T^n2 is the sum over all link configurations. The 2 x 2 plane is computed by exact
//! 256-state matrix powers; the 2 x 3 plane by the exact sums Tr T^2 = sum W(s) W(s') G(s^s')^2
//! and Tr T^4 = sum W(a) W(c) K(a,c)^2 with K(a,c) = sum_b W(b) G(a^b) G(b^c) in u128.
//! Every trace is divided by 2^(3 n0 n1 n2) after an exact divisibility check.
use exact_transfer::exact::{fmt_e, ln_ratio, multiply, trace, trace_of_product, IntMatrix};
use num_bigint::BigInt;
use num_traits::{One, Signed, Zero};
use std::collections::BTreeMap;

const COUPLINGS: [(u64, u64); 4] = [(2, 1), (3, 1), (5, 1), (5, 4)];
const THREADS: usize = 6;

/// (plane, A, B, side n) -> (delta, Delta) as printed in the note YM-R116.
const PRINTED: [(&str, u64, u64, usize, f64, f64); 20] = [
    ("2x2", 2, 1, 1, 1.251631429540e-1, 2.357917588982e-1),
    ("2x2", 3, 1, 1, 2.469261259037e-2, 1.114296376247e-2),
    ("2x2", 5, 1, 1, 3.200002730671e-3, 1.737281801938e-4),
    ("2x2", 5, 4, 1, 8.702609818957e-1, 1.215649395023),
    ("2x2", 2, 1, 2, 4.861180448063e-1, -9.339216742916e-2),
    ("2x2", 3, 1, 2, 6.052818894321e-2, -8.078656932463e-3),
    ("2x2", 5, 1, 2, 6.573733641536e-3, -1.067775233979e-4),
    ("2x2", 5, 4, 2, 2.956171358814, 1.157003589134),
    ("2x2", 2, 1, 3, 7.075027981747e-1, -1.678132885037e-1),
    ("2x2", 3, 1, 3, 8.589653391349e-2, -2.790369267026e-3),
    ("2x2", 5, 1, 3, 9.786288746671e-3, -1.226793774570e-5),
    ("2x2", 5, 4, 3, 5.041513459479, 8.789740166036e-1),
    ("2x2", 2, 1, 4, 8.788439221833e-1, -1.109813570922e-1),
    ("2x2", 3, 1, 4, 1.129777209540e-1, -6.327852327967e-4),
    ("2x2", 5, 1, 4, 1.304068975967e-2, -9.693652513399e-7),
    ("2x2", 5, 4, 4, 7.069346306763, 5.402240265010e-1),
    ("2x3", 2, 1, 2, 2.031114134804e-1, -3.837909667738e-2),
    ("2x3", 3, 1, 2, 7.626411108573e-3, -1.400189370714e-3),
    ("2x3", 5, 1, 2, 2.667778016737e-4, -6.188454539202e-6),
    ("2x3", 5, 4, 2, 2.551299513474, 1.557222627245),
];

struct Plane {
    n0: usize,
    n1: usize,
}

impl Plane {
    fn sites(&self) -> usize {
        self.n0 * self.n1
    }
    fn site(&self, i: usize, j: usize) -> usize {
        (i % self.n0) + self.n0 * (j % self.n1)
    }
    /// Link from site x in direction dir (0 or 1); bit index in a slice configuration.
    fn link(&self, x: usize, dir: usize) -> usize {
        2 * x + dir
    }
    /// Weight of the 01-plaquettes of one slice; a set bit is a link with sigma = -1.
    fn slice_weight(&self, s: usize, a: u64, b: u64, vortex: bool) -> u64 {
        let mut weight = 1u64;
        for j in 0..self.n1 {
            for i in 0..self.n0 {
                let x = self.site(i, j);
                let links = [self.link(x, 0), self.link(self.site(i + 1, j), 1), self.link(self.site(i, j + 1), 0), self.link(x, 1)];
                let negative = links.iter().map(|&l| (s >> l) & 1).sum::<usize>() % 2 == 1;
                let flipped = vortex && i == 0 && j == 0;
                weight *= if negative == flipped { a + b } else { a - b };
            }
        }
        weight
    }
    /// Sum over the temporal links between two slices of the product of the temporal-plaquette
    /// weights; the plaquette of the spatial link l from x to y carries s_l s'_l tau_x tau_y,
    /// so only mu = s xor s' enters.
    fn gamma(&self, mu: usize, a: u64, b: u64) -> u64 {
        let mut total = 0u64;
        for tau in 0..(1usize << self.sites()) {
            let mut weight = 1u64;
            for j in 0..self.n1 {
                for i in 0..self.n0 {
                    let x = self.site(i, j);
                    for (dir, y) in [(0, self.site(i + 1, j)), (1, self.site(i, j + 1))] {
                        let negative = ((mu >> self.link(x, dir)) ^ (tau >> x) ^ (tau >> y)) & 1 == 1;
                        weight *= if negative { a - b } else { a + b };
                    }
                }
            }
            total += weight;
        }
        total
    }
}

/// Exact traces Tr T^n for the requested sides on a plane, unreduced.
fn traces(plane: &Plane, a: u64, b: u64, vortex: bool, sides: &[usize]) -> BTreeMap<usize, BigInt> {
    let states = 1usize << (2 * plane.sites());
    let w: Vec<u64> = (0..states).map(|s| plane.slice_weight(s, a, b, vortex)).collect();
    let g: Vec<u64> = (0..states).map(|mu| plane.gamma(mu, a, b)).collect();
    let mut out = BTreeMap::new();
    if states <= 256 {
        let t: IntMatrix = (0..states).map(|s| (0..states).map(|r| BigInt::from(w[s]) * BigInt::from(g[s ^ r])).collect()).collect();
        let t2 = multiply(&t, &t);
        let t4 = multiply(&t2, &t2);
        for &n in sides {
            let value = match n {
                1 => trace(&t),
                2 => trace(&t2),
                3 => trace_of_product(&t, &t2),
                4 => trace(&t4),
                6 => trace_of_product(&t2, &t4),
                8 => trace_of_product(&t4, &t4),
                _ => panic!("side {n} not provided"),
            };
            out.insert(n, value);
        }
        return out;
    }
    // Larger plane: sides 2 and 4 by the two exact sums.
    let mut two = BigInt::zero();
    for s in 0..states {
        let inner: u128 = (0..states).map(|r| w[r] as u128 * (g[s ^ r] as u128) * (g[s ^ r] as u128)).sum();
        two += BigInt::from(inner) * BigInt::from(w[s]);
    }
    let four: BigInt = std::thread::scope(|scope| {
        let handles: Vec<_> = (0..THREADS)
            .map(|k| {
                let (w, g) = (&w, &g);
                scope.spawn(move || {
                    let mut partial = BigInt::zero();
                    let mut f = vec![0u64; states];
                    for a_state in (k..states).step_by(THREADS) {
                        for bb in 0..states {
                            f[bb] = w[bb].checked_mul(g[a_state ^ bb]).expect("u64 overflow");
                        }
                        let mut row = BigInt::zero();
                        for c in a_state..states {
                            let kac: u128 = (0..states).map(|bb| f[bb] as u128 * g[bb ^ c] as u128).sum();
                            let kac = BigInt::from(kac);
                            let term = &kac * &kac * BigInt::from(w[c]);
                            row += if c == a_state { term } else { term * 2 };
                        }
                        partial += row * BigInt::from(w[a_state]);
                    }
                    partial
                })
            })
            .collect();
        handles.into_iter().map(|h| h.join().unwrap()).sum()
    });
    for &n in sides {
        out.insert(n, match n { 2 => two.clone(), 4 => four.clone(), _ => panic!("side {n} not provided") });
    }
    out
}

fn reduce(value: &BigInt, links: usize) -> BigInt {
    let divisor = BigInt::one() << links;
    assert!((value % &divisor).is_zero(), "trace not divisible by 2^{links}");
    value >> links
}

fn main() {
    println!("YM-R116r independent replay (Claude): weight A + B sigma; vortex = sign of B reversed on the 01-plaquette at (0,0) of every slice");
    let planes = [("2x2", Plane { n0: 2, n1: 2 }, vec![1usize, 2, 3, 4, 6, 8]), ("2x3", Plane { n0: 2, n1: 3 }, vec![2usize, 4])];
    let mut worst_delta = 0.0f64;
    let mut worst_cost_difference = 0.0f64;
    let mut sign_agreements = 0;
    for (name, plane, sides) in &planes {
        for &(a, b) in &COUPLINGS {
            let plain = traces(plane, a, b, false, sides);
            let twisted = traces(plane, a, b, true, sides);
            // Volume convention: reduced sums z = Tr T^n / 2^(3 n0 n1 n); costs and delta are the same from either.
            let links = |n: usize| 3 * plane.sites() * n;
            let z: BTreeMap<usize, BigInt> = plain.iter().map(|(&n, v)| (n, reduce(v, links(n)))).collect();
            let zv: BTreeMap<usize, BigInt> = twisted.iter().map(|(&n, v)| (n, reduce(v, links(n)))).collect();
            for (&n, value) in &z {
                assert!(value.is_positive() && zv[&n].is_positive(), "nonpositive reduced sum");
            }
            if z.contains_key(&8) {
                // The dyadic expansion along one side: delta(8) = 8 delta(1) + 4 Delta(1) + 2 Delta(2) + Delta(4).
                let d = |n: usize| ln_ratio(&z[&n], &zv[&n]);
                let dd = |n: usize| ln_ratio(&(&zv[&n] * &zv[&n] * &z[&(2 * n)]), &(&z[&n] * &z[&n] * &zv[&(2 * n)]));
                let expansion = 8.0 * d(1) + 4.0 * dd(1) + 2.0 * dd(2) + dd(4);
                println!("CHAIN {name} A={a} B={b}: delta(8) = {}, 8 delta(1) + 4 Delta(1) + 2 Delta(2) + Delta(4) = {}, difference {}", fmt_e(d(8), 12), fmt_e(expansion, 12), fmt_e(d(8) - expansion, 2));
            }
            for &n in sides.iter() {
                let doubled = 2 * n;
                if !z.contains_key(&doubled) {
                    continue;
                }
                // The power of two cancels: z(n)^2 / z(2n) equals the unreduced ratio exactly.
                assert_eq!(&plain[&n] * &plain[&n] * &z[&doubled], &z[&n] * &z[&n] * &plain[&doubled], "volume convention");
                let delta = ln_ratio(&z[&n], &zv[&n]);
                let delta_doubled = ln_ratio(&z[&doubled], &zv[&doubled]);
                let p = ln_ratio(&(&z[&n] * &z[&n]), &z[&doubled]);
                let pv = ln_ratio(&(&zv[&n] * &zv[&n]), &zv[&doubled]);
                let numerator = &zv[&n] * &zv[&n] * &z[&doubled];
                let denominator = &z[&n] * &z[&n] * &zv[&doubled];
                let cost_difference = ln_ratio(&numerator, &denominator);
                let sign = match numerator.cmp(&denominator) {
                    std::cmp::Ordering::Greater => "positive",
                    std::cmp::Ordering::Less => "negative",
                    std::cmp::Ordering::Equal => "zero",
                };
                let residual = delta_doubled - 2.0 * delta - cost_difference;
                let triple = cost_difference.abs() / (delta * (p + pv));
                print!(
                    "ROW {name} A={a} B={b} {n}->{doubled} delta={} p={} pv={} Delta={} Delta/delta={} triple={} sign={sign} residual={}",
                    fmt_e(delta, 12), fmt_e(p, 12), fmt_e(pv, 12), fmt_e(cost_difference, 12), fmt_e(cost_difference / delta, 12), fmt_e(triple, 12), fmt_e(residual, 2)
                );
                if let Some(&(_, _, _, _, printed_delta, printed_difference)) =
                    PRINTED.iter().find(|r| r.0 == *name && r.1 == a && r.2 == b && r.3 == n)
                {
                    let rd = (delta - printed_delta).abs() / printed_delta.abs();
                    let rc = (cost_difference - printed_difference).abs() / printed_difference.abs();
                    worst_delta = worst_delta.max(rd);
                    worst_cost_difference = worst_cost_difference.max(rc);
                    let printed_sign = if printed_difference > 0.0 { "positive" } else { "negative" };
                    if printed_sign == sign {
                        sign_agreements += 1;
                    }
                    println!(" | note: relative differences delta {} Delta {}, sign {}", fmt_e(rd, 1), fmt_e(rc, 1), if printed_sign == sign { "agrees" } else { "DISAGREES" });
                } else {
                    println!();
                }
            }
        }
    }
    println!("compared with the note: 20 rows; signs agree on {sign_agreements}; largest relative differences delta {} Delta {}", fmt_e(worst_delta, 1), fmt_e(worst_cost_difference, 1));
}
