// Dominant multiplicity forces the doubling cost to be at least log 2.
// A pure spectrum of multiplicity 2 meets log 2 and does not exceed it.
// The symmetric sum of one-side powers is checked only as a seed, and it lies above log 2.
// Build and run from the repository root:
//   rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R120/dominant_mult.rs \
//        -o build/dominant_mult
//   nice -n 19 build/dominant_mult
// The binary is written in a scratch folder outside the repository.
// Every witness fits in a 128-bit integer.

use std::io::{self, Write};

fn check(cond: bool, name: &str, failed: &mut u32) {
    if cond {
        println!("ok {name}");
    } else {
        *failed += 1;
        println!("FAIL {name}");
    }
    let _ = io::stdout().flush();
}

fn main() {
    let mut failed: u32 = 0;

    // Pure multiplicity 2: Z = 2 * 3^s. Equality e^p = 2, not a strict excess.
    let z2 = 2u128 * 9;
    let z4 = 2u128 * 81;
    check(z2 == 18 && z4 == 162, "pure double: 2*3^2=18 and 2*3^4=162", &mut failed);
    check(z2 * z2 == 2 * z4, "pure double: 18^2 = 2*162, so e^p = 2", &mut failed);

    // Pure multiplicity 3: e^p = 3 > 2.
    let z3 = 3u128 * 2;
    let z6 = 3u128 * 4;
    check(z3 == 6 && z6 == 12, "pure triple: 3*2=6 and 3*4=12", &mut failed);
    check(z3 * z3 == 3 * z6 && z3 * z3 > 2 * z6, "pure triple: 6^2 = 3*12 > 2*12", &mut failed);

    // Multiplicity 2 plus a strictly smaller eigenvalue. The gap is strict.
    // s=2, eigenvalues 3,3,1. Z=2*9+1=19, Z doubled = 2*81+1=163.
    check(19u128 * 19 == 361, "perturbed double: 19^2 = 361", &mut failed);
    check(2 * 163 == 326, "perturbed double: 2*163 = 326", &mut failed);
    check(361 > 326, "perturbed double: 361 > 326, so e^p > 2", &mut failed);

    // The same gap in the normalized form used in the proof.
    // epsilon = 1/18, delta = 1/162, (1+epsilon)^2 = 361/324, 1+delta = 163/162.
    check(361 * 162 > 163 * 324, "normalized gap: 361*162 > 163*324", &mut failed);
    check(9 * 18 == 162, "1/18 = 9/162", &mut failed);
    check(1 < 9, "delta < epsilon: 1/162 < 9/162", &mut failed);

    // Simple dominant eigenvalue, small perturbation, seed screen 80 Z^2 < 81 Z_d.
    // Z = 1000 + 1, doubled = 1000^2 + 1.
    let zs = 1001u128;
    let zd = 1_000_000u128 + 1;
    check(zs * zs == 1_002_001, "simple: 1001^2 = 1002001", &mut failed);
    check(80 * zs * zs < 81 * zd, "simple: 80*1001^2 < 81*(1000^2+1)", &mut failed);
    check(zs * zs < 2 * zd, "simple: 1001^2 < 2*(1000^2+1), so e^p < 2", &mut failed);

    // A simple eigenvalue with a larger perturbation can sit below log 2 and still miss 1/80.
    // This row is not charged against the seed screen.
    check(101u128 * 101 == 10_201, "wide simple: 101^2 = 10201", &mut failed);
    check(10_201 < 2 * 10_001, "wide simple: 10201 < 2*10001, so e^p < 2", &mut failed);
    check(80 * 10_201 > 81 * 10_001, "wide simple misses 80 Z^2 < 81 Z_d", &mut failed);

    // Pure multiplicity 2 misses the same screen, as e^p = 2 > 81/80.
    check(80 * 4 > 81 * 2, "pure double misses 80*4 > 81*2", &mut failed);

    // Symmetrizing R^{x_1} to sum_j R^{x_j}, plus the four face powers at base 2.
    // On (1,2,2,2) and (2,2,2,2) the seed cost is above log 2. Not charged.
    let sym_s = 318u128;
    let sym_d = 1040u128;
    check(sym_s == 2 + 3 * 4 + 256 + 3 * 16, "symmetric R=2: seed numerator 318", &mut failed);
    check(sym_d == 4 * 4 + 4 * 256, "symmetric R=2: doubled value 1040", &mut failed);
    check(sym_s * sym_s == 101_124, "symmetric R=2: 318^2 = 101124", &mut failed);
    check(2 * sym_d == 2_080, "symmetric R=2: 2*1040 = 2080", &mut failed);
    check(101_124 > 2_080, "symmetric R=2: seed cost above log 2", &mut failed);

    let r: u128 = 1 << 16;
    let sym_s_hi = r + 3 * r * r + 304;
    let sym_d_hi = 4 * r * r + 1024;
    check(sym_s_hi * sym_s_hi > 2 * sym_d_hi, "symmetric R=2^16: seed cost above log 2", &mut failed);

    if failed == 0 {
        println!("ALL CHECKS PASSED");
    } else {
        println!("A CHECK FAILED");
        std::process::exit(1);
    }
}
