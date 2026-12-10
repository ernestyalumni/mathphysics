// Integer checks for the seed-scale monotonicity counter-models
// and for the multiplier-one case of the extra-cost bound.
//
// The gas threshold is u = 1/1280 at t = 1, and a second value
// u = 1/2048 that was not used to choose the factor 16.
// The four-power sums use K = 2 and K = 3.
// No floating point is used. Standard library only.
//
// Build and run from the repository root:
//   rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R120/seed_monotone.rs
//        -o build/seed_monotone
//   nice -n 19 build/seed_monotone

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

fn volume(x: [u32; 4]) -> u32 {
    let mut v = 1u32;
    for xi in &x {
        v *= *xi;
    }
    v
}

fn partition(x: [u32; 4], k: u128) -> u128 {
    let vol = volume(x);
    let mut z = 0u128;
    for xi in x {
        z = z.checked_add(pow_u128(k, vol / xi)).expect("partition");
    }
    z
}

/// Compare p_3(box) with kappa of the seed box (1, 2, 2, 2).
/// p <= kappa iff Z(box)^2 * Z(D_1 seed) <= Z(D_3 box) * Z(seed)^2.
fn cost_at_most_seed(sides: [u32; 4], k: u128) -> bool {
    let seed = [1u32, 2, 2, 2];
    let mut doubled = sides;
    doubled[2] *= 2;
    let mut seed_doubled = seed;
    seed_doubled[0] *= 2;
    let z_box = partition(sides, k);
    let z_d = partition(doubled, k);
    let z_s = partition(seed, k);
    let z_sd = partition(seed_doubled, k);
    z_box.checked_mul(z_box).unwrap().checked_mul(z_sd).unwrap()
        <= z_d.checked_mul(z_s).unwrap().checked_mul(z_s).unwrap()
}

fn main() {
    let mut failed: u32 = 0;

    // 16/1280 = 1/80, and 16/2048 = 1/128 < 1/80.
    check(16 * 80 == 1280, "16 * 80 = 1280", &mut failed);
    check(16 * 128 == 2048, "16 * 128 = 2048", &mut failed);
    check(80 < 128, "80 < 128", &mut failed);
    check(1u32 << 7 == 128, "2^7 = 128", &mut failed);

    // (2^{4} + 3)^2 / 4 = 361/4 > 2, and 1/2 > 1/80.
    check(19 * 19 == 361, "19^2 = 361", &mut failed);
    check(361 > 8, "361/4 > 2", &mut failed);
    check(80 > 2, "80 > 2", &mut failed);

    // Factor count at the sample scales. These are not trace values.
    check((4u32 - 1).pow(2) * (2 - 1) == 9, "k=1, M=2t gives 9", &mut failed);
    check((2u32 - 1).pow(2) * (2 - 1) == 1, "k=0, M=2t gives 1", &mut failed);

    check(
        cost_at_most_seed([2, 2, 2, 2], 2),
        "K=2, p_3(2,2,2,2) <= kappa(1)",
        &mut failed,
    );
    check(
        cost_at_most_seed([2, 2, 2, 2], 3),
        "K=3, p_3(2,2,2,2) <= kappa(1)",
        &mut failed,
    );

    if failed == 0 {
        println!("ALL CHECKS PASSED");
    } else {
        println!("A CHECK FAILED");
    }
}
