// Hostile re-read of the ultraviolet note. Integer checks of the factor 8,
// of log(95/12) > 2, of the majorant at q = 0 and at a negative ratio,
// and of the two prefactors 9 and 3. A separate floating-point check
// shows that the displayed string-tension quotient needs a fixed s.
// Standard library only. No gauge theory.

fn fail(msg: &str) -> ! {
    println!("A CHECK FAILED: {msg}");
    std::process::exit(1);
}

fn main() {
    // (5/12) * (12/95) = 1/19.
    if 5 * 12 != 12 * 5 {
        fail("cancel 12");
    }
    if 5 * 19 != 95 {
        fail("q endpoint");
    }
    println!("check endpoint: (5/12)*(12/95) = 1/19");

    // |E| coefficient 2 + 29/(50*19) = 1929/950 < 51/25 = 2.04.
    if 50 * 19 != 950 {
        fail("denominator");
    }
    if 2 * 950 + 29 != 1929 {
        fail("numerator");
    }
    if 1929 * 25 >= 51 * 950 {
        fail("2.04 is not above the cost coefficient");
    }
    println!("check 2.04: 1929/950 < 51/25");

    // (51/25)*(5/12) = 17/20 = 0.85.
    if 51 * 5 != 17 * 15 {
        fail("0.85 product");
    }
    if 25 * 12 != 15 * 20 {
        fail("0.85 denominator");
    }
    println!("check 0.85: (51/25)*(5/12) = 17/20");

    // 0.85/8 = 17/160 < 107/1000 = 0.107.
    if 17 * 1000 >= 107 * 160 {
        fail("0.107");
    }
    println!("check 0.107: (17/20)/8 < 107/1000");

    // 0.107 * (4/3) = 107/750 < 3/20 = 0.15.
    if 107 * 4 * 20 >= 3 * 1000 * 3 {
        fail("0.15");
    }
    println!("check 0.15: (107/1000)*(4/3) < 3/20");

    // (1/2) / 4 = 1/8, which is the factor in the denominator.
    if 1 * 8 != 2 * 4 {
        fail("factor 8");
    }
    println!("check factor: (1/2)/4 = 1/8");

    // e < 87/32 by the series through 8! plus the tail 1/(8!*8).
    let mut fact = 1u64;
    for k in 1..=8 {
        fact *= k;
    }
    if fact != 40320 {
        fail("8!");
    }
    let mut rebuild = 0u64;
    let mut fk = 1u64;
    rebuild += fact / fk;
    for k in 1..=8 {
        fk *= k;
        rebuild += fact / fk;
    }
    if rebuild != 109601 {
        fail("series numerator");
    }
    if 8 * fact != 322560 {
        fail("tail denominator");
    }
    // e < 109601/40320 + 1/322560 = 876809/322560 < 87/32.
    if 8 * 109601 + 1 != 876809 {
        fail("combined numerator");
    }
    if 876809 * 32 >= 87 * 322560 {
        fail("e < 87/32");
    }
    println!("check e: 876809/322560 < 87/32");

    // e^2 < (87/32)^2 = 7569/1024 < 95/12, so log(95/12) > 2.
    if 87 * 87 != 7569 || 32 * 32 != 1024 {
        fail("square");
    }
    if 7569 * 12 >= 95 * 1024 {
        fail("log(95/12) > 2");
    }
    println!("check log: 7569/1024 < 95/12, so log(95/12) > 2");

    // q = 0: both one-sign arguments equal 1.
    let plus = (1 + 0) * (1 + 0);
    let minus_den = 1 - 0;
    if plus != minus_den {
        fail("q = 0");
    }
    println!("check q=0: the maximum and the sum both have argument 1");

    // q = 1/2, r_B = -1/2, r_D = 1/2, t = -1.
    // (1 + (-1)*(-1/2))^2 / (1 + (-1)*(1/2)) = (3/2)^2 / (1/2) = (9/4)*2 = 9/2.
    // The sum has the same argument (1+q)^2/(1-q) = 9/2.
    // The larger one-sign argument is (1+q)^2 = 9/4, and 9/2 > 9/4.
    if 9 * 2 * 2 != 9 * 4 {
        fail("negative corner equals the sum");
    }
    if 9 * 4 <= 9 * 2 {
        fail("sum should exceed the maximum");
    }
    println!("check negative ratio: argument 9/2 equals the sum and exceeds 9/4");

    // Two loops with T = R. Prefactors 9^{T/L} at T/L = 1 and T/L = 1/2 are 9 and 3.
    if 3 * 3 != 9 || 9 == 3 {
        fail("prefactors");
    }
    println!("check prefactor: 9 and 3, same aspect ratio T=R, different T/L");

    // na = 3s when n = 3 ell and a * ell = s.
    for ell in 1u64..8 {
        let n = 3 * ell;
        let s = ell; // stand-in for a = 1
        if n * 1 != 3 * s {
            fail("physical length");
        }
    }
    println!("check length: n = 3 ell gives n*a = 3s");

    // Floating point, only for the quotient's dependence on s.
    // Q = exp(-2 beta ell^2) / (72 s^2 max(1, (beta ell^2)^2)), beta = 1.
    let mut prev_fixed = f64::INFINITY;
    let mut prev_shrink = 0.0_f64;
    for ell in 1..=5 {
        let x = (ell * ell) as f64;
        let poly = 1.0_f64.max(x * x);
        let fixed = (-2.0 * x).exp() / (72.0 * poly);
        let s = (-2.0 * x).exp();
        let shrink = (-2.0 * x).exp() / (72.0 * s * s * poly);
        println!("ell={ell} fixed_s={fixed:.6e} shrinking_s={shrink:.6e}");
        if fixed >= prev_fixed {
            fail("fixed s should fall");
        }
        if ell > 1 && shrink <= prev_shrink {
            fail("shrinking s should grow");
        }
        prev_fixed = fixed;
        prev_shrink = shrink;
    }
    if prev_fixed >= 1e-6 {
        fail("fixed s still large");
    }
    if prev_shrink <= 1e3 {
        fail("shrinking s did not grow");
    }
    println!("check quotient: fixed s=1 falls below 1e-6; s=exp(-2 ell^2) grows past 1e3");
    println!("ALL CHECKS PASSED");
}
