//! YM-R126r: exact controls for the cost inequalities of YM-R126, on positive-trace models.
//!
//! (A) The two-dimensional Z2 gauge theory, reduced sum Z(k,l) = A^(kl) + B^(kl): the exchange
//!     identity p_i(D_j X) - 2 p_i(X) = p_j(D_i X) - 2 p_j(X), and the form printed in YM-R126,
//!     p_i(D_j X) = 2 p_i(X) + p_j(X) - p_j(D_i X).
//! (B) The three-dimensional Z2 gauge theory on slabs with frozen short sides 1 and 2 and a long
//!     side n: the inequality p_i(D_j X) <= 2 p_i(X) + p_j(X) of YM-R126, step 1, in both
//!     orders of a short and the long direction, and the growth of the cost of a short direction
//!     with the long side.
//! Every cost is the logarithm of a ratio of exact integers.
use exact_transfer::exact::{fmt_e, ln_ratio};
use exact_transfer::z2_slab::{reduce, traces, Plane};
use num_bigint::BigInt;
use num_traits::Pow;
use std::collections::BTreeMap;

const COUPLINGS: [(u64, u64); 4] = [(2, 1), (3, 1), (5, 1), (5, 4)];

/// p = ln(Z(X)^2 / Z(D X)).
fn cost(z: &BigInt, doubled: &BigInt) -> f64 {
    ln_ratio(&(z * z), doubled)
}

fn two_dimensional() {
    println!("(A) two-dimensional Z2 gauge theory, Z(k,l) = A^(kl) + B^(kl)");
    for &(a, b) in &COUPLINGS {
        for (k, l) in [(1usize, 1usize), (1, 2), (2, 3), (3, 3)] {
            let z = |k: usize, l: usize| BigInt::from(a).pow(k * l) + BigInt::from(b).pow(k * l);
            let pi = cost(&z(k, l), &z(2 * k, l));
            let pj = cost(&z(k, l), &z(k, 2 * l));
            let pi_dj = cost(&z(k, 2 * l), &z(2 * k, 2 * l));
            let pj_di = cost(&z(2 * k, l), &z(2 * k, 2 * l));
            let exchange = (pi_dj - 2.0 * pi) - (pj_di - 2.0 * pj);
            let printed_form = pi_dj - (2.0 * pi + pj - pj_di);
            println!(
                "  A={a} B={b} (k,l)=({k},{l}): p_i(D_jX)={} | exchange identity residual {} | YM-R126 form residual {} | step-1 bound 2p_i+p_j={} holds: {}",
                fmt_e(pi_dj, 6), fmt_e(exchange, 1), fmt_e(printed_form, 6), fmt_e(2.0 * pi + pj, 6), pi_dj <= 2.0 * pi + pj
            );
        }
    }
}

fn three_dimensional() {
    println!("(B) three-dimensional Z2 gauge theory on the slabs n0 x n1 x n (exact transfer along the third side)");
    let sides = [1usize, 2, 3, 4, 6, 8];
    for &(a, b) in &COUPLINGS {
        let mut z: BTreeMap<(usize, usize), BTreeMap<usize, BigInt>> = BTreeMap::new();
        for (n0, n1) in [(1usize, 1usize), (1, 2), (2, 2)] {
            let plane = Plane { n0, n1 };
            let full = traces(&plane, a, b, false, &sides, 1);
            z.insert((n0, n1), full.iter().map(|(&n, v)| (n, reduce(v, 3 * n0 * n1 * n))).collect());
        }
        // Z(2,1,n) = Z(1,2,n) by the exchange of the first two axes.
        let get = |n0: usize, n1: usize, n: usize| -> &BigInt { if (n0, n1) == (2, 1) { &z[&(1, 2)][&n] } else { &z[&(n0, n1)][&n] } };
        for n in [1usize, 2, 3, 4] {
            // X = (1,2,n): direction 0 short (1), direction 2 long (n).
            let p0 = cost(get(1, 2, n), get(2, 2, n));
            let p2 = cost(get(1, 2, n), get(1, 2, 2 * n));
            let p0_d2 = cost(get(1, 2, 2 * n), get(2, 2, 2 * n));
            let p2_d0 = cost(get(2, 2, n), get(2, 2, 2 * n));
            let residual = (p0_d2 - 2.0 * p0) - (p2_d0 - 2.0 * p2);
            println!(
                "  A={a} B={b} X=(1,2,{n}): p0={} p2={} p0(D2X)={} p2(D0X)={} | ratios p2(D0X)/p2={} p0(D2X)/p0={} | step 1 (i,j)=(0,2): {} (2,0): {} | identity residual {}",
                fmt_e(p0, 4), fmt_e(p2, 4), fmt_e(p0_d2, 4), fmt_e(p2_d0, 4), fmt_e(p2_d0 / p2, 4), fmt_e(p0_d2 / p0, 4),
                p0_d2 <= 2.0 * p0 + p2, p2_d0 <= 2.0 * p2 + p0, fmt_e(residual, 1)
            );
            // X = (1,1,n): the two short directions are equal; the cube-like doubling of one of them.
            let q0 = cost(get(1, 1, n), get(2, 1, n));
            let q0_d1 = cost(get(1, 2, n), get(2, 2, n));
            println!(
                "  A={a} B={b} X=(1,1,{n}): p0={} p0(D1X)={} ratio {} | step 1 (i,j)=(0,1), i.e. p0(D1X) <= 3 p0(X): {}",
                fmt_e(q0, 4), fmt_e(q0_d1, 4), fmt_e(q0_d1 / q0, 4), q0_d1 <= 3.0 * q0
            );
        }
        let short: Vec<String> = [1usize, 2, 3, 4, 6, 8].iter().map(|&n| fmt_e(cost(get(1, 2, n), get(2, 2, n)), 3)).collect();
        println!("  A={a} B={b} long-thin: cost of the short direction 0 on (1,2,n), n = 1,2,3,4,6,8: {}", short.join(" "));
    }
}

fn main() {
    println!("YM-R126r controls (Claude)");
    two_dimensional();
    three_dimensional();
}
