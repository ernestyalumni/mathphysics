// YM-R118g. Integer checks for the arithmetic of the grid induction.
//
// The comparisons are the ones in Section 6 of the review note.
// They replace the decimal chain D = 2.0502 x^2, Q <= 1.000025 x,
// Q' <= 1.001 x, E < 38.9 r^4, and rho < 19.5 r^4 <= 27 r^4.
//
// Build and run from the repository root. Binaries are built in a
// scratch folder outside the repository:
//   rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R118g/induction_arith.rs
//        -o build/induction_arith
//   nice -n 19 build/induction_arith

fn main() {
    let mut failures = 0u32;
    let mut check = |name: &str, ok: bool| {
        println!("{}: {}", if ok { "ok" } else { "FAIL" }, name);
        if !ok {
            failures += 1;
        }
    };

    // (201/100)*(102/100) = 20502/10000 = 2.0502.
    check("201*102 = 20502", 201u128 * 102 == 20_502);

    // D = 2.0502 x^2 <= x/40000 for x <= 1/90000, because 82008 <= 90000.
    // 2.0502/40000 = 82008/10000, and 82008 * x <= 1.
    check("4*20502 = 82008", 4 * 20_502 == 82_008);
    check("82008 <= 90000", 82_008 <= 90_000);

    // 1 + 1/40000 = 40001/40000 = 1.000025.
    check(
        "40001/40000 = 1.000025",
        40_001u128 * 1_000_000 == 40_000 * 1_000_025,
    );

    // Q <= 1.000025 x <= 1.000025/90000 < 1/9.
    check(
        "1.000025/90000 < 1/9",
        40_001u128 * 9 < 40_000 * 90_000,
    );

    // (102/100)*(1/300)^4 <= 1/100, since 102 <= 300^4.
    let m4 = 300u128 * 300 * 300 * 300;
    println!("300^4 = {}", m4);
    check("102 <= 300^4", 102 < m4);

    // H coefficient:
    // 4*(20502/10000) + (6/5)*(40001/40000)^2
    // = 75206880006/8000000000 = 9.40086000075.
    check(
        "40001^2 = 1600080001",
        40_001u128 * 40_001 == 1_600_080_001,
    );
    let h_num = 75_206_880_006u128;
    let h_den = 8_000_000_000u128;
    check(
        "H coefficient numerator",
        82_008u128 * 800_000 + 6 * 1_600_080_001 == h_num,
    );
    // H <= (h_num/h_den) x^2 <= x/1000 when x <= 1/90000,
    // i.e. h_num * 1000 <= h_den * 90000.
    check(
        "H <= x/1000 for x <= 1/90000",
        h_num * 1_000 <= h_den * 90_000,
    );

    // Q' <= 1.001 x <= 1.001/90000 < 1/9.
    check("1.001/90000 < 1/9", 1_001u128 * 9 < 1_000 * 90_000);

    // 16 * 2.0502 = 32.8032 <= 32.81.
    check("16*20502 = 328032", 16u128 * 20_502 == 328_032);
    check("32.8032 <= 32.81", 328_032u128 * 100 <= 3_281 * 10_000);

    // (24/5)*(40001/40000)^2 <= 4.81.
    // (24/5)*1600080001 / 1600000000 <= 481/100.
    check(
        "(24/5)(1.000025)^2 <= 4.81",
        24u128 * 1_600_080_001 * 100 <= 481 * 5 * 1_600_000_000,
    );

    // (6/5)*(1001/1000)^2 <= 1.21.
    check("1001^2 = 1002001", 1_001u128 * 1_001 == 1_002_001);
    check(
        "(6/5)(1.001)^2 <= 1.21",
        6u128 * 1_002_001 * 100 <= 121 * 5 * 1_000_000,
    );

    // 32.81 + 4.81 + 1.21 = 38.83 <= 38.9.
    check("32.81 + 4.81 + 1.21 = 38.83", 3_281 + 481 + 121 == 3_883);
    check("38.83 <= 38.9", 3_883u128 * 10 <= 389 * 100);

    // (1/2)*38.9 = 19.45 <= 19.5 <= 27.
    check("19.45 <= 19.5", 389u128 * 10 <= 195 * 20);
    check("19.5 <= 27", 195u128 <= 27 * 10);

    // 27 * (1/3)^4 = 1/3, so 27 R_k^4 = R_{k+1}.
    check("27*3 = 81", 27 * 3 == 81);

    // If 0 < r <= 1/300 then 27 r^4 < r, because 27 < 300^3.
    let m3 = 300u128 * 300 * 300;
    println!("300^3 = {}", m3);
    check("27 < 300^3", 27 < m3);

    if failures == 0 {
        println!("ALL CHECKS PASSED");
    } else {
        println!("A CHECK FAILED ({} failures)", failures);
    }
}
