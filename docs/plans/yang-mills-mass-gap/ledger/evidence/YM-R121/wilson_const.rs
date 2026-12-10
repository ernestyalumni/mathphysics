//! Integer checks for the Wilson prefactor and the constant 1/28.
//! Standard library only. No floating point.
//! Scaled bounds use one unit in 10^18.

const SCALE: u128 = 1_000_000_000_000_000_000;

fn fail(msg: &str) {
    println!("FAIL {msg}");
}

fn div_ceil(prod: u128, step: u128) -> u128 {
    let mut q = prod / step;
    if prod % step != 0 {
        q += 1;
    }
    q
}

/// Upper bound of exp(numer/denom), scaled by SCALE. Requires numer < denom.
fn exp_ratio_upper(numer: u128, denom: u128, terms: u32) -> u128 {
    assert!(numer < denom);
    let mut term: u128 = SCALE;
    let mut sum: u128 = 0;
    for n in 0..terms {
        sum = sum.checked_add(term).expect("sum");
        let step = denom.checked_mul(u128::from(n) + 1).expect("step");
        let prod = term.checked_mul(numer).expect("term");
        term = div_ceil(prod, step);
    }
    let gap = denom - numer;
    let prod = term.checked_mul(denom).expect("rem");
    sum.checked_add(div_ceil(prod, gap)).expect("sum+rem")
}

/// Upper bound of exp(k), scaled by SCALE.
/// `crude` must satisfy exp(k) < crude. The tail is at most crude times the next term.
fn exp_int_upper(k: u128, terms: u32, crude: u128) -> u128 {
    let mut term: u128 = SCALE;
    let mut sum: u128 = 0;
    for n in 0..terms {
        sum = sum.checked_add(term).expect("sum");
        let step = u128::from(n) + 1;
        let prod = term.checked_mul(k).expect("term");
        term = div_ceil(prod, step);
    }
    sum.checked_add(crude.checked_mul(term).expect("tail")).expect("sum+tail")
}

fn product_upper(a: u128, b: u128) -> u128 {
    div_ceil(a.checked_mul(b).expect("product"), SCALE)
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

    // c(1/19) > 357/100 > 1/19, so the floor exceeds the cost at the gate.
    check(357 * 19 > 100, "357/100 > 1/19");

    // exp(1/19)(1 + exp(1/19)) < 9/4, hence N^2 times that factor is < 9 N^2/4.
    let u = exp_ratio_upper(1, 19, 32);
    let uu = u.checked_mul(SCALE + u).expect("u(1+u)");
    let left = 4 * uu;
    let right = 9 * SCALE * SCALE;
    check(u > SCALE, "exp(1/19) > 1");
    check(left < right, "exp(1/19)(1+exp(1/19)) < 9/4");

    // log 100 > 32/7 iff exp(32/7) < 100 iff (log 100)/128 > 1/28.
    // e < 3 gives exp(4) < 81.
    let e4 = exp_int_upper(4, 40, 81);
    let e47 = exp_ratio_upper(4, 7, 32);
    let e327 = product_upper(e4, e47);
    check(e327 < 100 * SCALE, "exp(32/7) < 100");

    if failed {
        println!("A CHECK FAILED");
    } else {
        println!("ALL CHECKS PASSED");
    }
}
