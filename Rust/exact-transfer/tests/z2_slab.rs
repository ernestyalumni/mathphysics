//! Oracle for z2_slab: on small tori the transfer traces equal the direct sum over all link
//! configurations of the product of the plaquette weights A + B sigma, with the sign of B reversed
//! on the 01-plaquettes at (0,0,k) for every k when the vortex is present.
use exact_transfer::z2_slab::{traces, Plane};
use num_bigint::BigInt;

fn direct(n0: usize, n1: usize, n2: usize, a: i64, b: i64, vortex: bool) -> BigInt {
    let index = |i: usize, j: usize, k: usize| (i % n0) + n0 * ((j % n1) + n1 * (k % n2));
    let links = 3 * n0 * n1 * n2;
    let mut total = BigInt::from(0);
    for config in 0u64..(1u64 << links) {
        let sigma = |x: usize, d: usize| if (config >> (3 * x + d)) & 1 == 1 { -1i64 } else { 1 };
        let mut weight = BigInt::from(1);
        for k in 0..n2 {
            for j in 0..n1 {
                for i in 0..n0 {
                    let x = index(i, j, k);
                    let next = [index(i + 1, j, k), index(i, j + 1, k), index(i, j, k + 1)];
                    for (d1, d2) in [(0usize, 1usize), (0, 2), (1, 2)] {
                        let s = sigma(x, d1) * sigma(next[d1], d2) * sigma(next[d2], d1) * sigma(x, d2);
                        let flipped = vortex && (d1, d2) == (0, 1) && i == 0 && j == 0;
                        let bb = if flipped { -b } else { b };
                        weight *= BigInt::from(a + bb * s);
                    }
                }
            }
        }
        total += weight;
    }
    total
}

#[test]
fn transfer_traces_equal_direct_sums() {
    for (n0, n1, n2) in [(1usize, 1usize, 1usize), (1, 1, 2), (1, 2, 1), (1, 2, 2), (2, 2, 1), (1, 1, 4)] {
        for (a, b) in [(2i64, 1i64), (5, 4)] {
            for vortex in [false, true] {
                let plane = Plane { n0, n1 };
                let t = traces(&plane, a as u64, b as u64, vortex, &[n2], 1);
                assert_eq!(t[&n2], direct(n0, n1, n2, a, b, vortex), "torus {n0}x{n1}x{n2}, A={a}, B={b}, vortex {vortex}");
            }
        }
    }
}
