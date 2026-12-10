// Integer checks for a seed-scale trace that breaks ell/L below
// that scale, and for the constants in the one-side comparison.
//
// The trace is Z = 2^V + sum_i 3^{V/x_i}.
// No floating point is used. Standard library only.
//
// Build and run from the repository root:
//   rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R120/offgrid_period.rs
//        -o build/offgrid_period
//   nice -n 19 build/offgrid_period

fn check(cond: bool, name: &str, failed: &mut u32) {
    if cond {
        println!("ok {name}");
    } else {
        *failed += 1;
        println!("FAIL {name}");
    }
}

fn pow_u128(base: u128, exp: u32) -> u128 {
    let mut acc = 1u128;
    for _ in 0..exp {
        acc = acc.checked_mul(base).expect("power");
    }
    acc
}

fn main() {
    let mut failed: u32 = 0;

    // 3^5 < 2^8, 81 < 2^7, and 27 < 2^5. These start the seed bound.
    check(pow_u128(3, 5) == 243, "3^5 = 243", &mut failed);
    check(243 < 256, "243 < 256", &mut failed);
    check(81 < 128, "81 < 128", &mut failed);
    check(27 < 32, "27 < 32", &mut failed);
    check(1u32 << 8 == 256, "2^8 = 256", &mut failed);
    check(1u32 << 7 == 128, "2^7 = 128", &mut failed);
    check(1u32 << 5 == 32, "2^5 = 32", &mut failed);

    // 2^{29}(2^{19} - 5) > 80, so 80(2^{128} + 2^{104})^2 < 81 * 2^{256}.
    let gap: u128 = (1u128 << 29) * ((1u128 << 19) - 5);
    check((1u128 << 19) > 5, "2^19 > 5", &mut failed);
    check(gap > 80, "2^{29}(2^{19}-5) > 80", &mut failed);

    // The factor 3/2 fails at (1,2,2,2) against (1,2,2,3).
    let z_l: u128 = (1u128 << 8) + pow_u128(3, 8) + 3 * pow_u128(3, 4);
    let z_ld: u128 = (1u128 << 16) + 4 * pow_u128(3, 8);
    let z_c: u128 = (1u128 << 12) + pow_u128(3, 12) + 2 * pow_u128(3, 6) + pow_u128(3, 4);
    let z_cd: u128 = (1u128 << 24) + 3 * pow_u128(3, 12) + pow_u128(3, 8);
    check(z_l == 7060, "Z(1,2,2,2) = 7060", &mut failed);
    check(z_ld == 91_780, "Z(2,2,2,2) = 91780", &mut failed);
    check(z_c == 537_076, "Z(1,2,2,3) = 537076", &mut failed);
    check(z_cd == 18_378_100, "Z(2,2,2,3) = 18378100", &mut failed);

    let left = pow_u128(z_c, 4)
        .checked_mul(pow_u128(z_ld, 3))
        .expect("left");
    let right = pow_u128(z_cd, 2)
        .checked_mul(pow_u128(z_l, 6))
        .expect("right");
    check(left > right, "3/2 fails at (1,2,2,3)", &mut failed);

    // 5 * (27/40) = 27/8, and 24 + 27/8 = 219/8.
    check(5 * 27 == 135, "5 * 27 = 135", &mut failed);
    check(40 * 27 == 1080, "40 * 27 = 1080", &mut failed);
    check(135 * 8 == 1080, "135 * 8 = 1080", &mut failed);
    check(24 * 8 + 27 == 219, "24 * 8 + 27 = 219", &mut failed);

    // At h/t >= 16 and theta <= 1/2, (27/40) theta^{h/t} <= (27/40)/2^{16} < 1/5.
    check(27 * 5 < 40 * (1u32 << 16), "27/40 * 2^{-16} < 1/5", &mut failed);

    // At k >= 2 and M = 2t, the extra term at kappa = 1/80 is at least 49/160 > 1/5.
    check((1u32 << 3) - 1 == 7, "2^3 - 1 = 7", &mut failed);
    check(7 * 7 == 49, "7^2 = 49", &mut failed);
    check(2 * 80 == 160, "2 * 80 = 160", &mut failed);
    check(49 > 32, "49/160 > 1/5", &mut failed);

    if failed == 0 {
        println!("ALL CHECKS PASSED");
    } else {
        println!("A CHECK FAILED");
    }
}
