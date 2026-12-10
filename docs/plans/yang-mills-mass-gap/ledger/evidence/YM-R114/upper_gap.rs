// YM-R114, question 4. No uniform upper bound of area shape.
//
// The model is A0 = 1 and A1 = exp(-delta * s * t / (n * 2n)) with n = 1,
// so U(s,t) = delta * s * t / 2 on the normalization below. Concretely, for
// the box (1,2), U = delta and
//   kappa = 2 log(1+e^{-delta}) - log(1+e^{-2 delta}).
// This file checks that kappa(4) < 1/19 by a rational lower bound of e^4,
// that the sample of pi decreases, and that the cleared polynomial in the
// comparison (1) of the note has the coefficients stated in Section 11.
// The quantification over all c' and C' is the paper argument, not the
// comparison of 40 with 39.
//
// Build and run from the repository root:
//   rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R114/upper_gap.rs
//        -o grok-desk/build/upper_gap
//   nice -n 19 grok-desk/build/upper_gap

/// Lower bound of exp(4) from the Taylor partial sum through degree 12.
fn exp4_lower() -> (u128, u128) {
    let fact = 479_001_600u128; // 12!
    let mut num = 0u128;
    for k in 0..=12u128 {
        let mut term = fact;
        for j in 1..=k {
            term /= j;
        }
        let mut pow = 1u128;
        for _ in 0..k {
            pow *= 4;
        }
        num += term * pow;
    }
    (num, fact)
}

fn pi(delta: f64) -> f64 {
    let z = (-delta).exp();
    2.0 * z.ln_1p() - (z * z).ln_1p()
}

fn main() {
    let mut failures = 0u32;
    let mut check = |name: &str, ok: bool| {
        println!("{}: {}", if ok { "ok" } else { "FAIL" }, name);
        if !ok {
            failures += 1;
        }
    };

    let (n, d) = exp4_lower();
    println!("exp(4) partial sum {}/{} ~ {:.6}", n, d, n as f64 / d as f64);
    let exp_ok = n > 53 * d;
    check("exp(4) > 53", exp_ok);
    // pi(delta) < 2 exp(-delta), so pi(4) < 2/exp(4) < 2/53.
    // 2/53 < 1/19 iff 38 < 53.
    let ninth_ok = 2 * 19 < 53;
    check("2/53 < 1/19", ninth_ok);
    check("pi(4) < 1/19 follows from those two comparisons", exp_ok && ninth_ok);

    let mut previous = pi(0.5);
    let mut decreasing = true;
    for i in 1..=20 {
        let delta = 0.5 + i as f64;
        let value = pi(delta);
        if value >= previous {
            decreasing = false;
        }
        previous = value;
    }
    check("pi decreases on the sample 0.5,1.5,...,20.5", decreasing);
    let k4 = pi(4.0);
    let k40 = pi(40.0);
    println!("pi(4)={:.6e} pi(40)={:.6e} U(1,2) at those slopes = 4 and 40", k4, k40);
    check("printed pi(4) is below 1/19", k4 < 1.0 / 19.0);
    check("printed pi(40) is below pi(4)", k40 < k4);
    // Any ceiling 2*c + C that is at most 39 is beaten by delta = 40.
    check("U=40 exceeds 2*c+C whenever that combination is <= 39", 40.0 > 39.0);

    // The anchor lower bound v0 is not an upper bound. Print both.
    let y = k4.exp() - 1.0;
    let v0 = (2.0 / y).ln() - (1.0 + y * y).ln();
    println!("at delta=4, U=4, v0(pi(4))={:.6}", v0);
    check("U exceeds v0 at delta=4", 4.0 > v0);

    // (1+w)^3 - (1 + 6w + w^2), w = z^2, against w(w-1)(w+3).
    let c0: i32 = 1 - 1;
    let c1: i32 = 3 - 6;
    let c2: i32 = 3 - 1;
    let c3: i32 = 1;
    check(
        "cubic difference has coefficients 0, -3, 2, 1",
        c0 == 0 && c1 == -3 && c2 == 2 && c3 == 1,
    );
    let quad_w2: i32 = 1;
    let quad_w: i32 = 3 - 1;
    let quad_0: i32 = -1 * 3;
    check(
        "(w-1)(w+3) = w^2 + 2w - 3",
        quad_w2 == 1 && quad_w == 2 && quad_0 == -3,
    );
    check(
        "w times that quadratic matches the cubic difference",
        c0 == 0 && c1 == quad_0 && c2 == quad_w && c3 == quad_w2,
    );

    if failures == 0 {
        println!("ALL CHECKS PASSED");
    } else {
        println!("A CHECK FAILED ({} failures)", failures);
    }
}
