// YM-R118g. Integer checks for the constants in Proposition 5.
//
// Build and run from the repository root. Binaries are built in a
// scratch folder outside the repository:
//   rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R118g/prop5_arith.rs
//        -o build/prop5_arith
//   nice -n 19 build/prop5_arith

fn main() {
    let mut failures = 0u32;
    let mut check = |name: &str, ok: bool| {
        println!("{}: {}", if ok { "ok" } else { "FAIL" }, name);
        if !ok {
            failures += 1;
        }
    };

    // 2/(1 - (1/300)^2) = 180000/89999 <= 201/100, so 2 artanh(r) <= 2.01 r
    // for every r <= 1/300, once artanh(r) <= r/(1-r^2).
    check(
        "2/(1-1/90000) <= 2.01",
        180_000u128 * 100 <= 201 * 89_999,
    );
    // R_k <= 1/300 because 27 R^4 < R whenever R <= 1/300.
    check("27 < 300^3", 27u128 < 300 * 300 * 300);

    // r^2 + (201/100) r <= (151/75) r for r <= 1/300, and 151/75 < 2.02.
    check(
        "1/300 + 2.01 = 151/75",
        1 + 201 * 3 == 604 && 604 == 151 * 4 && 300 == 75 * 4,
    );
    check("151/75 < 101/50", 151u128 * 50 < 101 * 75);
    // (151/75)/300 = 151/22500 is below 1/9 and below 1/19.
    check("75*300 = 22500", 75 * 300 == 22_500);
    check("(151/75)/300 < 1/9", 151u128 * 9 < 22_500);
    check("(151/75)/300 < 1/19", 151u128 * 19 < 22_500);
    check("2.02/300 < 1/19", 101u128 * 19 < 15_000);

    // (3/10)(2.02 r)^2 <= r/100 for r <= 1/300, so d + (3/10) Q^2 <= 2.02 r.
    check(
        "(3/10)(2.02)^2 / 300 <= 1/100",
        30_603u128 <= 75_000,
    );

    // 2c + (29/50) c^2 < 1/9 at c = 1/19.
    check(
        "2/19 + (29/50)/19^2 < 1/9",
        36_651u128 * 9 < 342_950,
    );
    // (29/50)(2c + (29/50) c^2)^2 <= (12/5) c^2 at c = 1/19.
    check(
        "(29/50)(1929/950)^2 <= 12/5",
        145u128 * 1_929 * 1_929 <= 600 * 950 * 950,
    );
    // (12/5)/19 < 1, so the transverse recurrence stays inside its hypothesis.
    check("(12/5) < 19", 12u32 < 95);

    // The square tail is strictly below 0.9 Q^2 for Q <= 1/19.
    check(
        "0.89 / (1 - (2.4/19)^2/4) < 0.9",
        89u128 * 9_025 < 90 * 8_989,
    );
    // (29/50) <= 3/5, the gap used when a square cost is added to a square.
    check("29/50 <= 3/5", 29u32 * 5 <= 50 * 3);
    // A cost at most 1/9 does not increase under (S^v): (29/50)/9 < 1.
    check("(29/50) < 9", 29u32 < 450);

    // Q <= 2.02 r implies Q^2 <= 4.1 r^2 <= 0.014 r at r <= 1/300.
    check("2.02^2 <= 4.1", 10_201u128 * 10 <= 41 * 2_500);
    check("4.1/300 <= 0.014", 41u128 * 1_000 <= 14 * 3_000);
    // 2.01 r + 1.5 * 0.014 r = 2.031 r <= 2.04 r.
    check("2.01 + 0.021 <= 2.04", 2_010u32 + 21 <= 2_040);
    // The area remark uses 2.04/4 = 0.51.
    check("2.04/4 = 0.51", 204u32 == 4 * 51);

    if failures == 0 {
        println!("ALL CHECKS PASSED");
    } else {
        println!("A CHECK FAILED ({} failures)", failures);
    }
}
