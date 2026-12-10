// YM-R118g. Integer checks for the inputs (B), (F), and (W)
// as YM-R118 uses them.
//
// The comparisons are the ones in Section 5 of the review note.
// An exponential is replaced by a partial sum plus a geometric tail,
// and every comparison is a cross-multiplication of positive integers.
//
// Build and run from the repository root. Binaries are built in a
// scratch folder outside the repository:
//   rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R118g/inputs_bfw.rs
//        -o build/inputs_bfw
//   nice -n 19 build/inputs_bfw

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

/// Strict upper bound: exp(p/q) < num/den.
/// The tail after n terms is smaller than the geometric majorant.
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

    check("4*(17/25) = 68/25", 4 * 17 == 68);
    // 2 + (29/50)*(1/19) = 1929/950.
    check(
        "one-step loss at 1/19: 2*950 + 29 = 1929",
        2 * 950 + 29 == 1929,
    );
    check("1929/950 < 68/25", 1929u128 * 25 < 68 * 950);
    // 2 + (29/50)*(1/200) = 20029/10000.
    check(
        "one-step loss at 1/200: 2*10000 + 29 = 20029",
        2 * 10_000 + 29 == 20_029,
    );
    check("20029/10000 < 68/25", 20_029u128 * 25 < 68 * 10_000);

    let (e19n, e19d) = exp_upper(1, 19, 8);
    println!(
        "exp(1/19) strict upper bound truncates to {}",
        trunc_decimal(e19n, e19d, 12)
    );
    check("exp(1/19) < 2", e19n < 2 * e19d);
    // 4 (1 + exp) exp < 9, with exp < e19n/e19d.
    let nine_left = 4u128
        .checked_mul(e19n)
        .unwrap()
        .checked_mul(e19n + e19d)
        .unwrap();
    let nine_right = 9u128.checked_mul(e19d).unwrap().checked_mul(e19d).unwrap();
    println!(
        "4(1+exp(1/19))exp(1/19) strict upper bound truncates to {}",
        trunc_decimal(nine_left, e19d.checked_mul(e19d).unwrap(), 12)
    );
    check("4(1+exp(1/19))exp(1/19) < 9", nine_left < nine_right);

    let (e200n, e200d) = exp_upper(1, 200, 8);
    println!(
        "exp(1/200) strict upper bound truncates to {}",
        trunc_decimal(e200n, e200d, 14)
    );
    check("exp(1/200) < 300", e200n < 300 * e200d);

    // y < (e200n - e200d)/e200d. Round the numerator up at SCALE.
    let scale: u128 = 100_000_000_000;
    let y_num = e200n - e200d;
    let prod = y_num.checked_mul(scale).expect("y scale");
    let y_ceil = prod / e200d + u128::from(prod % e200d != 0);
    println!("y < {}/{}", y_ceil, scale);
    let y2 = y_ceil.checked_mul(y_ceil).unwrap();
    let s2 = scale.checked_mul(scale).unwrap();
    let cubic_num = y_ceil.checked_mul(y2.checked_add(s2).unwrap()).unwrap();
    let cubic_den = 2u128.checked_mul(s2).unwrap().checked_mul(scale).unwrap();
    println!(
        "(y/2)(1+y^2) strict upper bound truncates to {}",
        trunc_decimal(cubic_num, cubic_den, 12)
    );
    // Printed ceiling 0.0025064 = 25064/10000000.
    check(
        "(y/2)(1+y^2) < 0.0025064",
        cubic_num.checked_mul(10_000_000).unwrap() < 25_064u128.checked_mul(cubic_den).unwrap(),
    );
    check(
        "(y/2)(1+y^2) < 1/300",
        cubic_num.checked_mul(300).unwrap() < cubic_den,
    );

    let (e68n, e68d) = exp_upper(17, 1250, 8);
    println!(
        "exp((68/25)/200) strict upper bound truncates to {}",
        trunc_decimal(e68n, e68d, 12)
    );
    check(
        "exp((68/25)/200) < 1.0137",
        e68n.checked_mul(10_000).unwrap() < 10_137u128.checked_mul(e68d).unwrap(),
    );
    check("1.0137 < 102/100", 10_137u128 * 100 < 102 * 10_000);
    check(
        "exp((68/25)/200) < 102/100",
        e68n.checked_mul(100).unwrap() < 102u128.checked_mul(e68d).unwrap(),
    );

    // 2 artanh rho <= 2 rho/(1-rho^2) <= (201/100) rho for rho <= 1/100.
    // The second step at the endpoint is 20000/9999 <= 201/100.
    check(
        "20000/9999 <= 201/100",
        20_000u128 * 100 <= 201 * 9_999,
    );
    check("(1/100)^2 <= 1/201", 201u128 <= 10_000);
    check("1/300 <= 1/100", 100 < 300);

    // (102/100) * (1/300)^4 <= 1/100, since 102 <= 300^4.
    let three_hundred_fourth = 300u128 * 300 * 300 * 300;
    println!("300^4 = {}", three_hundred_fourth);
    check("102 <= 300^4", 102 < three_hundred_fourth);

    if failures == 0 {
        println!("ALL CHECKS PASSED");
    } else {
        println!("A CHECK FAILED ({} failures)", failures);
    }
}
