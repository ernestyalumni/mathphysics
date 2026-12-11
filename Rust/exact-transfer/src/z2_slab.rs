//! Exact partition functions of the Z2 lattice gauge theory on a slab n0 x n1 x n2, by the transfer
//! matrix along the third side. The plaquette weight is A + B sigma; the optional vortex reverses
//! the sign of B on the 01-plaquette at (0,0) of every slice. T(s, s') = W(s) Gamma(s xor s'),
//! with W the 01-plaquette weight of a slice and Gamma the sum over the temporal links between two
//! slices of the temporal-plaquette weights, so that Tr T^n2 is the sum over all link
//! configurations (2^(3 n0 n1 n2) times the reduced sum over closed surfaces).
use crate::exact::{multiply, trace, trace_of_product, IntMatrix};
use num_bigint::BigInt;
use num_traits::{One, Zero};
use std::collections::BTreeMap;

pub struct Plane {
    pub n0: usize,
    pub n1: usize,
}

impl Plane {
    pub fn sites(&self) -> usize {
        self.n0 * self.n1
    }
    fn site(&self, i: usize, j: usize) -> usize {
        (i % self.n0) + self.n0 * (j % self.n1)
    }
    /// Link from site x in direction dir (0 or 1); its bit in a slice configuration.
    fn link(&self, x: usize, dir: usize) -> usize {
        2 * x + dir
    }
    /// Weight of the 01-plaquettes of one slice; a set bit is a link with sigma = -1.
    pub fn slice_weight(&self, s: usize, a: u64, b: u64, vortex: bool) -> u64 {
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
    /// Sum over the temporal links between two slices of the temporal-plaquette weights; the
    /// plaquette of the spatial link l from x to y carries s_l s'_l tau_x tau_y, so only
    /// mu = s xor s' enters.
    pub fn gamma(&self, mu: usize, a: u64, b: u64) -> u64 {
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

/// Exact traces Tr T^n (unreduced) for the requested sides. Planes with at most 256 slice states
/// use exact matrix powers and allow the sides 1, 2, 3, 4, 6, 8; larger planes allow the sides
/// 2 and 4, by Tr T^2 = sum W(s) W(s') G(s^s')^2 and Tr T^4 = sum W(a) W(c) K(a,c)^2 with
/// K(a,c) = sum_b W(b) G(a^b) G(b^c) accumulated in 128-bit integers on `threads` threads.
pub fn traces(plane: &Plane, a: u64, b: u64, vortex: bool, sides: &[usize], threads: usize) -> BTreeMap<usize, BigInt> {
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
    let mut two = BigInt::zero();
    for s in 0..states {
        let inner: u128 = (0..states).map(|r| w[r] as u128 * (g[s ^ r] as u128) * (g[s ^ r] as u128)).sum();
        two += BigInt::from(inner) * BigInt::from(w[s]);
    }
    let four: BigInt = std::thread::scope(|scope| {
        let handles: Vec<_> = (0..threads)
            .map(|k| {
                let (w, g) = (&w, &g);
                scope.spawn(move || {
                    let mut partial = BigInt::zero();
                    let mut f = vec![0u64; states];
                    for a_state in (k..states).step_by(threads) {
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

/// The reduced sum: the trace divided by 2^links, after an exact divisibility check.
pub fn reduce(value: &BigInt, links: usize) -> BigInt {
    let divisor = BigInt::one() << links;
    assert!((value % &divisor).is_zero(), "trace not divisible by 2^{links}");
    value >> links
}
