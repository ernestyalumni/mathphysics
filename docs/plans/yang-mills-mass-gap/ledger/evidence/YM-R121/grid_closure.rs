//! Integer comparisons for the charged-sum grid step.
//! Standard library only. No floating point.

fn fail(msg: &str) {
    println!("FAIL {msg}");
}

fn main() {
    let mut failed = false;
    let mut check = |ok: bool, msg: &str| {
        if ok {
            println!("ok {msg}");
        } else {
            failed = true;
            fail(msg);
        }
    };

    // Bookkeeping in the doubling lemma.
    // (15/29)*(29/50) = 3/10, and (29/50)*(29/4050) < 1/15, and 29/4050 < 1/9.
    check(15 * 10 == 50 * 3, "15/50 = 3/10");
    check(841 * 15 < 202_500, "841/202500 < 1/15");
    check(29 * 9 < 4_050, "29/4050 < 1/9");

    // R_0 = 1/300 and R_{k+1} = 27 R_k^4, since 27/81 = 1/3.
    check(3 * 100 == 300, "R_0 = 1/300");
    check(27 * 1 == 27 && 81 / 3 == 27, "27 * (1/3)^4 = 1/3");
    check(4 * 941 > 27 * 100, "4*(941/100) > 27");

    let p300: u128 = 300;
    let p300_4 = p300 * p300 * p300 * p300;
    check(p300_4 == 8_100_000_000, "300^4 = 8100000000");
    check(27 <= p300 * p300 * p300, "27 <= 300^3");

    // 2S/(1-S) and S/(1-S) at S = (51/50) / 300^4.
    // Max coefficient 102 * 300^4 / (50*300^4 - 51) <= 41/20.
    let num_max = 102 * p300_4 * 20;
    let den_max = 41 * (50 * p300_4 - 51);
    check(num_max <= den_max, "max coefficient <= 41/20");
    // Mean coefficient 51 * 300^4 / (50*300^4 - 51) <= 103/100.
    let num_mean = 51 * p300_4 * 100;
    let den_mean = 103 * (50 * p300_4 - 51);
    check(num_mean <= den_mean, "mean coefficient <= 103/100");

    // Q/x <= 1800041/1800000 and Q < 1/9.
    let q_num: u128 = 1_800_041;
    let q_den: u128 = 1_800_000;
    check(9 * q_num < 90_000 * q_den, "Q < 1/9");
    // (1800041/1800000)^2 <= 121/120, which gives both ceilings 941/100 and 533/100.
    let left_sq = 120 * q_num * q_num;
    let right_sq = 121 * q_den * q_den;
    check(left_sq <= right_sq, "third-side square <= 121/120");

    // Q'/x <= 9000941/9000000 < 1/9, and the final mean coefficient is at most 23.
    let qp_num: u128 = 9_000_941;
    let qp_den: u128 = 9_000_000;
    check(9 * qp_num < 90_000 * qp_den, "Q' < 1/9");
    check(
        5 * qp_num * qp_num <= 7 * qp_den * qp_den,
        "final mean coefficient <= 23",
    );

    // S <= 24 r^4 at the worst gate r = 1/300, and 24 <= 27.
    check(p300_4 >= 552, "23/(1 - 23/300^4) <= 24");
    check(24 <= 27, "24 <= 27");
    // The third-side mean is below 1/2, so the conversion stays inside S < 1.
    check(533 < 50 * p300_4, "533/100 / 300^4 < 1/2");

    // (C1): 5*49 < 256, and 2k+9 <= 2^{k+3} for 1 <= k <= 40.
    check(5 * 49 < 256, "C1 at k=0: 5*49 < 256");
    let mut c1_ok = true;
    for k in 1u32..=40 {
        let left = u128::from(2 * k + 9);
        let right = 1u128 << (k + 3);
        if left > right {
            c1_ok = false;
            println!("FAIL C1 exponent at k={k}");
        }
    }
    check(c1_ok, "C1 exponent for k=1..=40");

    // (C2) and (C3), reduced to a power of two, for 0 <= k <= 40.
    // The note proves that these reduced inequalities imply the costs.
    let mut c2_ok = true;
    let mut c3_ok = true;
    let mut gate_ok = true;
    for k in 0u32..=40 {
        let pow = 1u128 << (2 * k + 4);
        // (C2) asks for (k-1) 2^{k+1} + 4 <= 2^{2k+4}. At k=0 this is 2.
        let c2_left = if k == 0 {
            2u128
        } else {
            u128::from(k - 1) * (1u128 << (k + 1)) + 4
        };
        let c3_left = u128::from(k + 1) * (1u128 << (k + 1)) + 4;
        if c2_left > pow {
            c2_ok = false;
            println!("FAIL C2 reduced at k={k}");
        }
        if c3_left > pow {
            c3_ok = false;
            println!("FAIL C3 reduced at k={k}");
        }
        let gate = 1u128 << (k + 4);
        if u128::from(k + 6) > gate || u128::from(k + 8) > gate {
            gate_ok = false;
            println!("FAIL cost gate at k={k}");
        }
    }
    check(c2_ok, "C2 reduced for k=0..=40");
    check(c3_ok, "C3 reduced for k=0..=40");
    check(gate_ok, "C2 and C3 gates for k=0..=40");

    if failed {
        println!("A CHECK FAILED");
    } else {
        println!("ALL CHECKS PASSED");
    }
}
