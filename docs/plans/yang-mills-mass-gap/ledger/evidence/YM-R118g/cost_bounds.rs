// YM-R118g. Integer checks for the cost conditions (C1)--(C4).
//
// The comparisons are the ones in Section 4 of the review note.
// They bound the costs for every k >= 0 and every theta <= 1/2
// by powers of two. This program checks those comparisons for
// k = 0..=40, where every power that appears fits in u128.
//
// Build and run from the repository root. Binaries are built in a
// scratch folder outside the repository:
//   rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R118g/cost_bounds.rs
//        -o build/cost_bounds
//   nice -n 19 build/cost_bounds

fn pow2(exp: u32) -> u128 {
    1u128 << exp
}

fn main() {
    let mut failures = 0u32;
    let mut check = |name: &str, ok: bool| {
        println!("{}: {}", if ok { "ok" } else { "FAIL" }, name);
        if !ok {
            failures += 1;
        }
    };

    // (C1) at k = 0: 5 * 7^2 = 245 < 256 = 2^8.
    check("(C1) at k=0: 5*49 < 2^8", 5 * 49 < 256);
    // 49/10240 < 1/200.
    check("(C1) fraction: 200*49 < 40*256", 200 * 49 < 40 * 256);

    let mut exponent_failures = 0u32;
    for k in 0u32..=40 {
        // (C1) for k >= 1 reduces to 2k+9 <= 2^{k+3}. At k=0 the direct check is above.
        if k >= 1 {
            let ok = u128::from(2 * k + 9) <= pow2(k + 3);
            if !ok {
                println!("FAIL (C1) exponent at k={}", k);
                exponent_failures += 1;
            }
        }
        // (C2): (k-1) 2^{k+1} + 4 <= 2^{2k+4}. At k=0 this is 2 <= 16.
        let c2_left: u128 = if k == 0 {
            2
        } else {
            (k as u128 - 1) * pow2(k + 1) + 4
        };
        let c2_ok = c2_left <= pow2(2 * k + 4);
        // (C3): (k+1) 2^{k+1} + 4 <= 2^{2k+4}.
        let c3_left = (k as u128 + 1) * pow2(k + 1) + 4;
        let c3_ok = c3_left <= pow2(2 * k + 4);
        // (C4): k * 2^{k+2} + 4 <= 2^{2k+4}.
        let c4_left = (k as u128) * pow2(k + 2) + 4;
        let c4_ok = c4_left <= pow2(2 * k + 4);
        // e_0 < 1/9 reduces to k+3 <= 2^{k+4} for (C2), k+5 <= 2^{k+4} for (C3),
        // and k+4 <= 2^{k+3} for (C4).
        let e2_ok = u128::from(k + 3) <= pow2(k + 4);
        let e3_ok = u128::from(k + 5) <= pow2(k + 4);
        let e4_ok = u128::from(k + 4) <= pow2(k + 3);
        if !(c2_ok && c3_ok && c4_ok && e2_ok && e3_ok && e4_ok) {
            println!(
                "FAIL k={} c2={} c3={} c4={} e2={} e3={} e4={}",
                k, c2_ok, c3_ok, c4_ok, e2_ok, e3_ok, e4_ok
            );
            exponent_failures += 1;
        }
    }
    check(
        "exponent comparisons for k=0..=40",
        exponent_failures == 0,
    );

    // Exponents of the width ratios, split into the coefficient of k and the constant.
    // 2 w_k / n_k = 2^{k+3}:  (2k+5)+1 - (k+3).
    // w_k / N = 2^{k+1}, with N = n_{k+1} = 2^{k+4} t.
    // 8 w_k / N = 2^{k+4}.  w_k / n_k = 2^{k+2}.  2 w_k / N = 2^{k+2}.
    check(
        "2 w_k / n_k = 2^{k+3}",
        (2 - 1) == 1 && (5 + 1 - 3) == 3,
    );
    check("w_k / N = 2^{k+1}", (2 - 1) == 1 && (5 - 4) == 1);
    check(
        "8 w_k / N = 2^{k+4}",
        (2 - 1) == 1 && (3 + 5 - 4) == 4,
    );
    check("w_k / n_k = 2^{k+2}", (2 - 1) == 1 && (5 - 3) == 2);
    check(
        "2 w_k / N = 2^{k+2}",
        (2 - 1) == 1 && (1 + 5 - 4) == 2,
    );

    if failures == 0 {
        println!("ALL CHECKS PASSED");
    } else {
        println!("A CHECK FAILED ({} failures)", failures);
    }
}
