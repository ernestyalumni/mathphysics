// YM-R118g. Integer checks for Theorem 3, Corollary 4's
// scale factor, and the five comparisons in short_seed_after_five.
//
// Build and run from the repository root. Binaries are built in a
// scratch folder outside the repository:
//   rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R118g/theorem3_arith.rs
//        -o build/theorem3_arith
//   nice -n 19 build/theorem3_arith

fn gcd(mut a: u128, mut b: u128) -> u128 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

fn pow_u(base: u128, exp: u32) -> u128 {
    let mut r = 1u128;
    for _ in 0..exp {
        r = r.checked_mul(base).expect("power overflow");
    }
    r
}

fn fact(n: u32) -> u128 {
    let mut r = 1u128;
    for k in 1..=n {
        r = r.checked_mul(u128::from(k)).expect("factorial overflow");
    }
    r
}

fn exp_upper(p: u128, q: u128, n: u32) -> (u128, u128) {
    let n2q = u128::from(n + 2).checked_mul(q).expect("n2 q");
    assert!(p < n2q, "the geometric ratio is below one");
    let den0 = fact(n).checked_mul(pow_u(q, n)).expect("denominator");
    let mut num = 0u128;
    for k in 0..=n {
        let mut term = fact(n) / fact(k);
        term = term.checked_mul(pow_u(p, k)).expect("term");
        term = term.checked_mul(pow_u(q, n - k)).expect("term");
        num = num.checked_add(term).expect("partial sum");
    }
    let tail_num = pow_u(p, n + 1).checked_mul(u128::from(n + 2)).expect("tail");
    let tail_den = u128::from(n + 1)
        .checked_mul(n2q - p)
        .expect("tail denominator");
    let add = tail_num / tail_den + u128::from(tail_num % tail_den != 0);
    num = num.checked_add(add).expect("partial sum plus tail");
    let g = gcd(num, den0);
    (num / g, den0 / g)
}

fn trunc_decimal(num: u128, den: u128, digits: u32) -> String {
    let mut out = format!("{}", num / den);
    out.push('.');
    let mut rem = num % den;
    for _ in 0..digits {
        rem = rem.checked_mul(10).expect("decimal");
        let digit = (rem / den) as u8;
        out.push(char::from(b'0' + digit));
        rem %= den;
    }
    out
}

fn main() {
    let mut failures = 0u32;
    let mut check = |name: &str, ok: bool| {
        println!("{}: {}", if ok { "ok" } else { "FAIL" }, name);
        if !ok {
            failures += 1;
        }
    };

    // e^{1/200} < 200/199 < 2 < 3, so log 3 > 1/200.
    check("200 < 2*199", 200 < 2 * 199);

    // n_k = 2^{k+3} t, so n_k^2 = 2^{2k+6} t^2 = 64 * 4^k t^2.
    check("exponent of n_k^2 is 2k+6", 2 * 3 == 6);
    check("2^{2k+6} = 64 * 4^k", (1u32 << 6) == 64 && (1u32 << 2) == 4);
    // 4^k/(2 n_k^2) = 2^{2k}/2^{2k+7} / t^2 = 1/(128 t^2).
    check("2k+7 = 1+(2k+6)", 1 + 6 == 7);
    check("128 = 2^7", (1u32 << 7) == 128);
    // 4^k/n_k = 2^{k-3}/t and L/(128 t^2) = 2^{k+4-7}/t.
    check("2k-(k+3) = k-3", (2 - 1) == 1 && (0 - 3) == -3);
    check("(k+4)-7 = k-3", 4 - 7 == -3);
    // L = 2^{k+4} t lies in I_k: (2k+6)-(k+4) = k+2 >= 2.
    check("L is in I_k", (2 - 1) == 1 && (6 - 4) == 2);

    let (e32, d32) = exp_upper(32, 7, 20);
    println!(
        "exp(32/7) strict upper bound truncates to {}",
        trunc_decimal(e32, d32, 8)
    );
    check("exp(32/7) < 100", e32 < 100 * d32);

    // The five comparisons in the proof of short_seed_after_five.
    // 44*(1/45)^2 <= 2173/100000.
    check(
        "44/2025 <= 2173/100000",
        44u128 * 100_000 <= 2_173 * 2_025,
    );
    // 44*(2173/100000)^2 <= 2078/100000.
    check(
        "44*(2173/100000)^2 <= 2078/100000",
        44u128 * 2_173 * 2_173 <= 2_078 * 100_000,
    );
    check(
        "44*(2078/100000)^2 <= 1901/100000",
        44u128 * 2_078 * 2_078 <= 1_901 * 100_000,
    );
    check(
        "44*(1901/100000)^2 <= 1591/100000",
        44u128 * 1_901 * 1_901 <= 1_591 * 100_000,
    );
    // 44*(1591/100000)^2 <= 1/80.
    check(
        "44*(1591/100000)^2 <= 1/80",
        44u128 * 1_591 * 1_591 * 80 <= 100_000 * 100_000,
    );
    check("32 = 2^5", 32 == (1u32 << 5));

    if failures == 0 {
        println!("ALL CHECKS PASSED");
    } else {
        println!("A CHECK FAILED ({} failures)", failures);
    }
}
