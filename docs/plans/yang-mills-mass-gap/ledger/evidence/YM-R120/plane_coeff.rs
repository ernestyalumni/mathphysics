// Integer checks for the coefficient in the dominating-plane bound.
//
// No floating point is used. Standard library only.
//
// Build and run from the repository root:
//   rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R120/plane_coeff.rs
//        -o build/plane_coeff
//   nice -n 19 build/plane_coeff

fn check(cond: bool, name: &str, failed: &mut u32) {
    if cond {
        println!("ok {name}");
    } else {
        *failed += 1;
        println!("FAIL {name}");
    }
}

fn factorial(n: u32) -> u128 {
    let mut acc = 1u128;
    let mut k = 1u32;
    while k <= n {
        acc = acc.checked_mul(u128::from(k)).expect("factorial");
        k += 1;
    }
    acc
}

fn pow_u128(base: u128, exp: u32) -> u128 {
    let mut acc = 1u128;
    let mut e = 0u32;
    while e < exp {
        acc = acc.checked_mul(base).expect("power");
        e += 1;
    }
    acc
}

fn main() {
    let mut failed: u32 = 0;

    // 2 n_k^2 = 128 * 4^k t^2, and the top of I_k is twice w_k.
    let mut k = 0u32;
    while k <= 10 {
        let nk = 1u64 << (k + 3);
        let left = 2u64 * nk * nk;
        let right = 128u64 * (1u64 << (2 * k));
        check(left == right, "2*(2^{k+3})^2 = 128*4^k", &mut failed);
        let two_w = 2u64 * (1u64 << (2 * k + 5));
        let big_w = 1u64 << (2 * k + 6);
        check(two_w == big_w, "2*2^{2k+5} = 2^{2k+6}", &mut failed);
        k += 1;
    }

    // The dilated rectangle of aspect 2 has area 4^j * d, with d = 2 n^2.
    let mut j = 0u32;
    while j <= 4 {
        let area_over_n2 = 1u64 << (2 * j + 1);
        let four_j_times_two = (1u64 << (2 * j)) * 2;
        check(
            area_over_n2 == four_j_times_two,
            "2^{2j+1} = 2*4^j",
            &mut failed,
        );
        j += 1;
    }

    // (C1) is at most 1/200, and Theorem 1 of YM-R107b assumes at most 1/19.
    check(200 > 19, "200 > 19", &mut failed);
    check(5 * 19 == 95, "5*19 = 95", &mut failed);

    // (17/60) * (12/5) = 17/25.
    check(17 * 12 == 204, "17*12 = 204", &mut failed);
    check(60 * 5 == 300, "60*5 = 300", &mut failed);
    check(204 * 25 == 5100, "204*25 = 5100", &mut failed);
    check(300 * 17 == 5100, "300*17 = 5100", &mut failed);

    // 1/200 < 1/2 and 1/200 < 2/3. Also 2/200 = 1/100.
    check(2 < 200, "1/200 < 1/2", &mut failed);
    check(3 < 400, "1/200 < 2/3", &mut failed);
    check(2 * 100 == 200, "2/200 = 1/100", &mut failed);
    check(1 < 200, "1 < 200", &mut failed);
    check(1 < 3, "1/3 < 1", &mut failed);

    // (17/25)/200 = 17/5000, and that value lies under 1/2, under 2/3, and under log 3.
    check(25 * 200 == 5000, "25*200 = 5000", &mut failed);
    check(17 * 2 == 34, "17*2 = 34", &mut failed);
    check(34 < 5000, "17/5000 < 1/2", &mut failed);
    check(3 * 17 == 51, "3*17 = 51", &mut failed);
    check(2 * 5000 == 10000, "2*5000 = 10000", &mut failed);
    check(51 < 10000, "17/5000 < 2/3", &mut failed);
    check(5000 + 34 == 5034, "5000+34 = 5034", &mut failed);
    check(5034 < 10000, "5034 < 10000", &mut failed);
    check(2 < 3, "2 < 3", &mut failed);

    // The degree-3 factorial is already larger than 2, so the exponential tail is strict.
    check(factorial(2) == 2, "2! = 2", &mut failed);
    check(factorial(3) == 6, "3! = 6", &mut failed);
    check(6 > 2, "3! > 2", &mut failed);

    // The first omitted factor in the series for e^4 is already strict.
    check(16 * 16 == 256, "16^2 = 256", &mut failed);
    check(16 * 17 == 272, "16*17 = 272", &mut failed);
    check(272 > 256, "16*17 > 16^2", &mut failed);
    check(4 - 1 == 3, "4-1 = 3", &mut failed);

    // 4^15 = 2^30, and 15! by the product through 10!.
    check(pow_u128(4, 15) == (1u128 << 30), "4^15 = 2^30", &mut failed);
    check(factorial(5) == 120, "5! = 120", &mut failed);
    check(factorial(10) == 3_628_800, "10! = 3628800", &mut failed);
    let tail_block: u128 = 11 * 12 * 13 * 14 * 15;
    check(tail_block == 360_360, "11*12*13*14*15 = 360360", &mut failed);
    let fact15 = factorial(15);
    check(
        fact15 == 3_628_800 * 360_360,
        "15! = 10! * 360360",
        &mut failed,
    );
    check(fact15 == 1_307_674_368_000, "15! = 1307674368000", &mut failed);

    // Two evaluations of sum_{m=0}^{15} 4^m * 15! / m!.
    let mut direct = 0u128;
    let mut m = 0u32;
    while m <= 15 {
        let denom = factorial(m);
        check(fact15 % denom == 0, "m! divides 15!", &mut failed);
        let term = pow_u128(4, m) * (fact15 / denom);
        direct = direct.checked_add(term).expect("direct sum");
        m += 1;
    }
    let mut successive = fact15;
    let mut rolling = fact15;
    m = 0;
    while m < 15 {
        let step = u128::from(m + 1);
        check(rolling % step == 0, "(m+1) divides the rolling term", &mut failed);
        rolling = (rolling / step).checked_mul(4).expect("rolling term");
        successive = successive.checked_add(rolling).expect("successive sum");
        m += 1;
    }
    check(direct == successive, "the two partial sums agree", &mut failed);

    let four15 = pow_u128(4, 15);
    let majorant = direct
        .checked_mul(3)
        .expect("3*sum")
        .checked_add(four15)
        .expect("majorant");
    let ceiling = fact15.checked_mul(55 * 3).expect("55*3*15!");
    println!("majorant {majorant}");
    println!("ceiling {ceiling}");
    check(majorant < ceiling, "3*sum + 4^15 < 55*3*15!", &mut failed);

    // (20/11)^7 > 55, and 55*(20/11) = 100.
    check(pow_u128(20, 2) == 400, "20^2 = 400", &mut failed);
    check(pow_u128(20, 3) == 8_000, "20^3 = 8000", &mut failed);
    check(pow_u128(20, 7) == 1_280_000_000, "20^7 = 1280000000", &mut failed);
    check(pow_u128(11, 2) == 121, "11^2 = 121", &mut failed);
    check(pow_u128(11, 3) == 1_331, "11^3 = 1331", &mut failed);
    check(pow_u128(11, 7) == 19_487_171, "11^7 = 19487171", &mut failed);
    let eleven_block = pow_u128(11, 7).checked_mul(55).expect("55*11^7");
    check(eleven_block == 1_071_794_405, "55*11^7 = 1071794405", &mut failed);
    check(1_280_000_000 > 1_071_794_405, "20^7 > 55*11^7", &mut failed);
    check(55 * 20 == 1_100, "55*20 = 1100", &mut failed);
    check(11 * 100 == 1_100, "11*100 = 1100", &mut failed);

    if failed == 0 {
        println!("ALL CHECKS PASSED");
    } else {
        println!("A CHECK FAILED");
    }
}
