// YM-R118g. Integer checks for the attempt on Lemma 1, written
// before the proof in the note under review was read.
//
// Build and run from the repository root. Binaries are built in a
// scratch folder outside the repository:
//   rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R118g/lemma1_attempt.rs
//        -o build/lemma1_attempt
//   nice -n 19 build/lemma1_attempt

fn main() {
    let mut failures = 0u32;
    let mut check = |name: &str, ok: bool| {
        println!("{}: {}", if ok { "ok" } else { "FAIL" }, name);
        if !ok {
            failures += 1;
        }
    };

    // e > 1 + 1 + 1/2 + 1/6 + 1/24 + 1/120 + 1/720 = 1957/720 > 2.
    let series_num: u128 = 720 + 720 + 360 + 120 + 30 + 6 + 1;
    println!("exp series through 1/720: {}/720", series_num);
    check("1957/720 > 2", series_num == 1957 && series_num > 2 * 720);

    // Counterexample. Z = 1 and Z^v = 2, one common eigenvalue.
    // The i = 2 bound becomes 5 <= 3 log 2, hence e^{5/3} <= 2.
    // e^{5/3} > e > 2, so the bound fails. Q = -log 2 <= 1/9
    // because e < 2^9.
    check("e > 2, so 5 <= 3 log 2 is false", series_num > 2 * 720);
    check("3 < 2^9", 3u128 < (1u128 << 9));

    // Witness Z = 1 + 2*(1/2)^s at s = 6. Q = 2 log(33/32).
    // (33/32)^18 <= e if 33^18 * 720 <= 1957 * 2^90.
    let mut pow33: u128 = 1;
    for _ in 0..18 {
        pow33 *= 33;
    }
    let two90: u128 = 1u128 << 90;
    let left = pow33.saturating_mul(720);
    let right = two90.saturating_mul(1957);
    println!("33^18 = {}", pow33);
    println!("33^18 * 720 = {}", left);
    println!("2^90 * 1957 = {}", right);
    let overflow = pow33 > u128::MAX / 720 || two90 > u128::MAX / 1957;
    check("no overflow in the witness comparison", !overflow);
    check("(33/32)^18 <= 1957/720 < e", !overflow && left <= right);

    // The same witness at i = 2: log(1+2^{-23}) <= 2 log(2049/2048)
    // because (2049/2048)^2 = 1 + 2^{-10} + 2^{-22}.
    let sq = 2049u128 * 2049;
    let expected = (1u128 << 22) + (1u128 << 12) + 1;
    println!("2049^2 = {}, 2^22 + 2^12 + 1 = {}", sq, expected);
    check("2049^2 = 2^22 + 2^12 + 1", sq == expected);

    // Opposite-sign witness. Q = log 800. 800 > 3 > e > e^{1/9}.
    check("800 > 3", 800u32 > 3);

    // Budget. alpha = 29/50, Q <= 1/9.
    // alpha^2 / 81 = 841/202500 < 1/200.
    check("841 * 200 < 202500", 841u32 * 200 < 202500);
    // sum <= (116/399) Q^2 and 116/399 <= 3/10.
    check("116 * 10 < 399 * 3", 116u32 * 10 < 399 * 3);

    if failures == 0 {
        println!("ALL CHECKS PASSED");
    } else {
        println!("A CHECK FAILED ({} failures)", failures);
    }
}
