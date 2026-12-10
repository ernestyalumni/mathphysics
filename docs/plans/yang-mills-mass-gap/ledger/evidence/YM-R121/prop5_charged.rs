//! Integer comparisons for the charged-sum form of the wide transverse bound.
//! Standard library only. No floating point.
//! Products use checked multiplication. An overflow fails the check.

fn fail(msg: &str) {
    println!("FAIL {msg}");
}

fn prod(xs: &[u128]) -> Option<u128> {
    let mut acc = 1u128;
    for v in xs {
        acc = acc.checked_mul(*v)?;
    }
    Some(acc)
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

    let le = |left: &[u128], right: &[u128]| -> bool {
        match (prod(left), prod(right)) {
            (Some(a), Some(b)) => a <= b,
            _ => false,
        }
    };
    let lt = |left: &[u128], right: &[u128]| -> bool {
        match (prod(left), prod(right)) {
            (Some(a), Some(b)) => a < b,
            _ => false,
        }
    };

    // On the grid, max deficit / r = 2/(1-r) at r = 1/300 is 600/299,
    // and 600/299 <= 51/25.
    check(le(&[600, 25], &[51, 299]), "600/299 <= 51/25");

    // Q_* at r = 1/300 is 1/90000 + 2/299 = 180299/26910000.
    // It lies strictly below 1/9 and strictly below 1/19.
    check(
        lt(&[9, 180_299], &[26_910_000]),
        "Q_* < 1/9 at r = 1/300",
    );
    check(
        lt(&[19, 180_299], &[26_910_000]),
        "Q_* < 1/19 at r = 1/300",
    );

    // Q_* = 1/90000 + 2/299 = 180299/26910000,
    // and beta = Q_*/r = 180299/89700 because 300 * 89700 = 26910000.
    check(180_299 == 299 + 2 * 90_000, "180299 = 299 + 2*90000");
    check(300 * 89_700 == 26_910_000, "300 * 89700 = 26910000");
    check(
        26_910_000u128 == 90_000 * 299,
        "90000 * 299 = 26910000",
    );

    // The gate u = 1/19 supports the recurrence constant 12/5:
    // (29/50) (2 + (29/50)/19)^2 <= 12/5,
    // which is 145 * 1929^2 <= 600 * 950^2.
    check(
        le(&[145, 1_929, 1_929], &[600, 950, 950]),
        "contraction 12/5 at u = 1/19",
    );
    // And 2/19 + 29/(50*19^2) < 1/9, so the sharp estimate applies.
    // The left side is 36651/342950.
    check(2 * 18_050 + 29 * 19 == 36_651, "numerator 36651");
    check(19 * 18_050 == 342_950, "denominator 342950");
    check(lt(&[36_651, 9], &[342_950]), "intermediate cost < 1/9");

    // Tail factor at Q = 1/19: (89/100) / (1 - (12/95)^2/4) = 32129/35956 <= 9/10.
    // The identity 2*(29/50) + 12/5 = 89/25 is multiplied through by 50.
    check(29 * 2 * 5 + 12 * 50 == 89 * 10, "2*(29/50)+12/5 = 89/25");
    check(4 * 36 == 144, "144/4 = 36");
    check(4 * 9_025 == 36_100, "36100/4 = 9025");
    check(9_025 - 36 == 8_989, "9025 - 36 = 8989");
    check(9_025 * 4 == 361 * 100, "9025/100 = 361/4");
    check(4 * 8_989 == 35_956, "4*8989 = 35956");
    check(89 * 361 == 32_129, "89*361 = 32129");
    check(le(&[32_129, 10], &[35_956, 9]), "tail factor <= 9/10");
    check(12 < 95, "12/95 < 1");
    // (29/50) * (1/19)^2 = 29/18050 < 1/9, so a square cost below Q_* is below 1/9.
    check(9 * 29 < 18_050, "(29/50)/19^2 < 1/9");
    // 9/10 + 29/50 = 37/25.
    check(9 * 5 + 29 == 37 * 2, "9/10 + 29/50 = 37/25");

    // Both-sides coefficient at r = 1/300:
    // 600/299 + (37/25) * beta^2 / 300 <= 51/25,
    // with beta = 180299/89700.
    // Equivalent: 25 * (299 * B + 600 * A) <= 51 * 299 * A,
    // where A = 7500 * 89700^2 and B = 37 * 180299^2.
    let sq_beta_den = 89_700u128 * 89_700;
    let sq_beta_num = 180_299u128 * 180_299;
    let a_both = 7_500u128 * sq_beta_den;
    let b_both = 37u128 * sq_beta_num;
    let left_both = 299u128 * b_both + 600 * a_both;
    check(
        le(&[25, left_both], &[51, 299, a_both]),
        "both-sides coefficient <= 51/25",
    );

    // One-side coefficient: 600/299 + (3/10) * beta^2 / 300 <= 51/25.
    // (3/10)/300 = 1/1000, so A = 1000 * 89700^2 and B = 180299^2.
    let a_one = 1_000u128 * sq_beta_den;
    let b_one = sq_beta_num;
    let left_one = 299u128 * b_one + 600 * a_one;
    check(
        le(&[25, left_one], &[51, 299, a_one]),
        "one-side coefficient <= 51/25",
    );

    // mu <= 1/2 gives 1/(1-mu) <= 2, and 2*(51/25) = 102/25.
    check(2 * 51 == 102, "2*(51/25) = 102/25");

    // (C4), reduced form (k-2) 2^{k+2} + 4 <= 2^{2k+4}, for 0 <= k <= 40.
    // For k < 2 the left side of that display is negative, so the program
    // checks the rearranged form 4 <= 2^{2k+4} + (2-k) 2^{k+2}.
    let mut c4_ok = true;
    for k in 0u32..=40 {
        let right = 1u128 << (2 * k + 4);
        let shift = 1u128 << (k + 2);
        let ok = if k >= 2 {
            u128::from(k - 2) * shift + 4 <= right
        } else {
            4 <= right + u128::from(2 - k) * shift
        };
        if !ok {
            c4_ok = false;
            println!("FAIL C4 reduced at k={k}");
        }
        // The gate k+7 <= 2^{k+3}.
        if u128::from(k + 7) > (1u128 << (k + 3)) {
            c4_ok = false;
            println!("FAIL C4 gate at k={k}");
        }
    }
    check(c4_ok, "C4 reduced inequality and gate for k=0..=40");
    check(40u128 >= 32, "40 >= 32, so 1/40 <= 1/32");
    check(9u128 <= 16, "9 <= 16");
    check(100u128 <= 128, "100 <= 2^7");

    // Equal-sector witness. N = 6, a_0 = 5, every charged weight 4.
    // Z = 25 and Z^{(k)} = 1 for k not 0, by the character sum.
    // S = 4. The series for e^4 exceeds 25, so 4 > log 25.
    check(5 + 5 * 4 == 25, "Z = 25");
    check(5 - 4 == 1, "Z^{(k)} = 1");
    check(4 * 5 == 20, "five charged weights of 4 sum to 20");
    let den = (1u128..=12).product::<u128>();
    let mut series = 0u128;
    for n in 0u32..=12 {
        let mut add = den;
        for j in 1..=n {
            add /= u128::from(j);
        }
        for _ in 0..n {
            add *= 4;
        }
        series += add;
    }
    check(den == 479_001_600, "12! = 479001600");
    check(series > 25 * den, "partial sum of e^4 exceeds 25");
    // The same weights meet the character bound with equality:
    // (5 * 24/25) / (30/25) = 4.
    check(5 * 24 == 120, "character numerator 120/25");
    check(25 + 5 == 30, "character denominator 30/25");
    check(120 / 30 == 4, "character bound equals S");

    if failed {
        println!("A CHECK FAILED");
    } else {
        println!("ALL CHECKS PASSED");
    }
}
