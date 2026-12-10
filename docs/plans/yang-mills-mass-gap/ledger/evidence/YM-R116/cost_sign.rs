// YM-R116. The two purity costs are not ordered, and no constant
// multiple of delta times (p + p^v) bounds their difference.
//
// Both comparisons are integer. The unbounded ratio is the paper
// argument in the note: on Z = 1 + 2 gamma^s and Z^v = 1 the ratio
// equals 1/log(1+2 gamma).
//
// Build and run from the repository root:
//   rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R116/cost_sign.rs
//        -o grok-desk/build/cost_sign
//   nice -n 19 grok-desk/build/cost_sign

fn main() {
    let mut failures = 0u32;
    let mut check = |name: &str, ok: bool| {
        println!("{}: {}", if ok { "ok" } else { "FAIL" }, name);
        if !ok {
            failures += 1;
        }
    };

    // Delta < 0. gamma = 1/2, s = 1, Z = 2, Z(2) = 3/2, Z^v = 1.
    // p > p^v iff Z^2 / Z(2) > (Z^v)^2 / Z^v(2), iff 8 > 3.
    let neg = 8u64 > 3u64;
    println!("negative witness cross-multiplication: 8 > 3 is {}", neg);
    check("Delta < 0 for Z = 1 + 2*(1/2)^s at s = 1", neg);

    // Delta > 0. Weights (200, 2) and (200, 0) on eigenvalues 1 and 100.
    // Z(1) = 400, Z(2) = 20200, Z^v(1) = 200, Z^v(2) = 200.
    // p^v > p iff 200^2 * 20200 > 400^2 * 200.
    let left = 200u64 * 200 * 20200;
    let right = 400u64 * 400 * 200;
    println!("positive witness: {} > {} is {}", left, right, left > right);
    check("Delta > 0 for weights (200, 2) against (200, 0)", left > right);

    if failures == 0 {
        println!("ALL CHECKS PASSED");
    } else {
        println!("A CHECK FAILED ({} failures)", failures);
    }
}
