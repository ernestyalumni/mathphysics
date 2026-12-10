// The ratio 1/log(1+2 gamma^s) depends on the side.
// Also the coefficient cancellation and two printed integer comparisons.
// Standard library only.

fn fail(msg: &str) -> ! {
    println!("A CHECK FAILED: {msg}");
    std::process::exit(1);
}

fn pow2(k: u32) -> u32 {
    1u32 << k
}

fn main() {
    // gamma = 1/2. Arguments 1 + 2*gamma^s, written over 2^s.
    // s=1: 1 + 1 = 2. s=2: 1 + 2*(1/4) = 3/2.
    let arg1_num = 2i64;
    let arg1_den = 1i64;
    let arg2_num = 3i64;
    let arg2_den = 2i64;
    if arg1_num * arg2_den == arg2_num * arg1_den {
        fail("arguments agree");
    }
    println!("at gamma=1/2 the arguments are 2 and 3/2");

    // 1 + 2*(1/2)^s is strictly decreasing in s for this gamma:
    // s=3 gives 1 + 2/8 = 5/4, and 5/4 < 3/2.
    if 5 * 2 >= 3 * 4 {
        fail("side 3");
    }
    println!("at s=3 the argument is 5/4, smaller than 3/2");

    for a in 0u32..4 {
        for b in 0u32..4 {
            for k in 0..a {
                let coeff = pow2(b) * pow2(a - 1 - k);
                let allowance = pow2(k + 1);
                if coeff.checked_mul(allowance) != Some(pow2(a + b)) {
                    fail("side-3 coefficient");
                }
            }
            for r in 0..b {
                let coeff = pow2(b - 1 - r);
                let allowance = pow2(a + r + 1);
                if coeff.checked_mul(allowance) != Some(pow2(a + b)) {
                    fail("side-4 coefficient");
                }
            }
        }
    }
    println!("coefficients times the allowances equal 2^(a+b) for a,b <= 3");

    let mut p3 = 1i64;
    for _ in 0..10 {
        p3 *= 3;
    }
    let mut p2 = 1i64;
    for _ in 0..10 {
        p2 *= 2;
    }
    if p3 != 59049 || 50 * p2 != 51200 || p3 <= 50 * p2 {
        fail("constant ratio");
    }
    println!("3^10 = {p3} > 50 * 2^10 = {}", 50 * p2);

    if 4 * 10 >= 3 * 45 {
        fail("hand remainder");
    }
    // 6*(1/5)*(1/4) = 3/10. Cross multiplication: 6*10 against 3*5*4.
    if 6 * 10 != 3 * 5 * 4 {
        fail("allowance");
    }
    println!("4/45 < 3/10 and 6*(1/5)*(1/4) = 3/10");

    println!("ALL CHECKS PASSED");
}
