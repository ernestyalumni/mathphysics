// YM-R118g. The final comparison in grid_step, and the square sequence.
//
// Build and run from the repository root. Binaries are built in a
// scratch folder outside the repository:
//   rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R118g/linarith_tail.rs
//        -o build/linarith_tail
//   nice -n 19 build/linarith_tail

fn main() {
    let mut failures = 0u32;
    let mut check = |name: &str, ok: bool| {
        println!("{}: {}", if ok { "ok" } else { "FAIL" }, name);
        if !ok {
            failures += 1;
        }
    };

    // The new-fourth-side bound of grid_step is
    //   4 * (4 * (D + (3/10) Q2) + (3/10) Qp2)
    // and the quantity E is
    //   16 D + (24/5) Q2 + (6/5) Qp2.
    // Clearing the denominator 10 makes the two polynomials identical.
    check("10 * 24 = 48 * 5", 10 * 24 == 48 * 5);
    check("10 * 6 = 12 * 5", 10 * 6 == 12 * 5);
    check("4 * 4 * 10 = 160", 4 * 4 * 10 == 160);
    check("4 * 4 * 3 = 48", 4 * 4 * 3 == 48);
    check("4 * 3 = 12", 4 * 3 == 12);

    let samples: &[(u128, u128, u128)] = &[
        (0, 0, 0),
        (1, 0, 0),
        (0, 1, 0),
        (0, 0, 1),
        (1, 1, 1),
        (29, 4050, 50),
        (10000, 81, 9),
        (90000, 1, 1),
    ];
    for (d, q2, qp2) in samples {
        let left = 4 * (4 * (10 * d + 3 * q2) + 3 * qp2);
        let right = 160 * d + 48 * q2 + 12 * qp2;
        check("cleared step4 equals E", left == right);
    }

    // Old pair: E - D = 15 D + (24/5) Q2 + (6/5) Qp2.
    // One new third side: E - 4 (D + (3/10) Q2) = 12 D + (18/5) Q2 + (6/5) Qp2.
    check("5 * 15 = 75", 5 * 15 == 75);
    check("5 * 12 = 60", 5 * 12 == 60);
    check("24 - 6 = 18", 24 - 6 == 18);
    for (d, q2, qp2) in samples {
        let slack_old = 75 * d + 24 * q2 + 6 * qp2;
        let slack_one = 60 * d + 18 * q2 + 6 * qp2;
        check("old-pair slack nonnegative", slack_old >= 15 * d);
        check("one-new slack nonnegative", slack_one >= 12 * d);
    }

    // The potential step used by grow3 and grow4.
    // (15/29) * (1/15) = 1/29, and 2 * (15/29) = 1 + 1/29.
    check("2 * 15 = 29 + 1", 2 * 15 == 29 + 1);
    // cost <= 29/4050 implies cost <= 1/9 and (29/50) cost^2 <= cost/15.
    check("29 * 9 <= 4050", 29u128 * 9 <= 4050);
    check("29 * 29 = 841", 29u128 * 29 == 841);
    check("50 * 4050 = 202500", 50u128 * 4050 == 202_500);
    check("841 * 15 <= 202500", 841u128 * 15 <= 202_500);
    // At cost 1/19 the rectangle before the second sharp estimate is below 1/9:
    // 2/19 + (29/50)/19^2 = 1929/18050.
    check("19 * 19 = 361", 19u128 * 19 == 361);
    check("50 * 361 = 18050", 50u128 * 361 == 18_050);
    check("2 * 950 + 29 = 1929", 2 * 950 + 29 == 1929);
    check("1929 * 9 < 18050", 1929u128 * 9 < 18_050);
    check("(12/5) * (1/19) < 1", 12u128 < 5 * 19);

    // If each of the four costs is at most 1/9, the combination is at most 2/3,
    // so |u(2a) - u(a)| <= (2/3) / (4 a^2). Along a = 2^j the sum from j onward
    // is at most (2/9) 4^{-j}.
    check("2 + 1 + 2 + 1 = 6", 2 + 1 + 2 + 1 == 6);
    check("6/9 = 2/3", 6 * 3 == 9 * 2);
    check("(2/3)/4 = 1/6", 2 * 6 == 12 && 3 * 4 == 12);
    check("(1/6)*(4/3) = 2/9", 4 * 9 == 18 * 2);
    // |Δu| <= 6Q / (4 a_j^2) = 3Q / (2 * 4^j w^2), and Σ_{j≥1} 4^{-j} = 1/3,
    // so the sum of the differences is Q / (2 w^2).
    check("6 * 2 = 3 * 4", 6 * 2 == 3 * 4);
    check("(3/2)*(1/3) = 1/2", 3 * 2 == 6 && 2 * 3 == 6);
    let mut geom = 0u128;
    let mut p4 = 1u128;
    for _ in 0..8 {
        geom += p4;
        p4 *= 4;
    }
    check("3 * (1 + 4 + ... + 4^7) = 4^8 - 1", 3 * geom + 1 == p4);

    // Alternating values 2ε and 3ε, with 3ε = (51/100)/300 and ε = 17/30000.
    // The identity then requires a cost larger than 1/9 once 4^{j+1} * 51 > 30000.
    // 0.51/300 = (51/100)/300 = 51/30000, and 3*(17/30000) = 51/30000.
    check("100 * 300 = 30000", 100u128 * 300 == 30_000);
    check("3 * 17 = 51", 3u128 * 17 == 51);
    let mut exceeded = false;
    let mut first_j = 0u32;
    for j in 0u32..8 {
        let mut p = 1u128;
        for _ in 0..(j + 1) {
            p *= 4;
        }
        let over = p * 51 > 30_000;
        println!("ALT j={} 4^(j+1)={} over_one_ninth={}", j, p, over);
        if over && !exceeded {
            exceeded = true;
            first_j = j;
        }
    }
    check("alternating pattern exceeds 1/9 by j=4", exceeded && first_j == 4);
    check("at j=3 the same pattern is still at most 1/9", {
        let p = 4u128.pow(4);
        p * 51 <= 30_000
    });

    // Genuine traces. Z = 2^{ab} + 1 and Z^v = 2^{ab}, so
    // δ(a,b) = log(1 + 2^{-ab}). The equal pair Z^v = Z has δ = 0.
    // The small term is computed by log1p, not by subtracting two large logs.
    let ln2 = 2.0_f64.ln();
    let mut trace_ok = true;
    let mut previous = f64::INFINITY;
    for j in 1u32..8 {
        let a = 1u32 << j;
        let u = square_ratio(a, ln2);
        let (residual, low) = identity_residual(a, ln2);
        let sym = delta(a, 2 * a, ln2) - delta(2 * a, a, ln2);
        println!(
            "TRACE j={} a={} u={:.16e} residual={:.3e} symmetry={:.3e} min_cost={:.3e}",
            j, a, u, residual, sym, low
        );
        if sym.abs() > 0.0 || low < -1e-15 || u < 0.0 {
            trace_ok = false;
        }
        if j <= 2 {
            let scale = delta(a, a, ln2);
            if residual.abs() > 1e-9 * scale {
                trace_ok = false;
            }
        }
        // Once 2^{-a^2} underflows, the printed ratio is 0 and stays 0.
        if previous > 0.0 {
            if !(u < previous) {
                trace_ok = false;
            }
        } else if u != 0.0 {
            trace_ok = false;
        }
        previous = u;
        if j == 1 && !(u > 0.51 / 300.0) {
            trace_ok = false;
        }
        if j >= 2 && !(u < 0.51 / 300.0) {
            trace_ok = false;
        }
    }
    check(
        "dropped trace: identity, nonnegative costs, strictly decreasing ratio",
        trace_ok,
    );

    if failures == 0 {
        println!("ALL CHECKS PASSED");
    } else {
        println!("A CHECK FAILED");
        println!("failures {}", failures);
    }
}

/// δ(a,b) = log(1 + 2^{-ab}) for Z = 2^{ab} + 1 and Z^v = 2^{ab}.
fn delta(a: u32, b: u32, ln2: f64) -> f64 {
    let ab = (a as f64) * (b as f64);
    (-ab * ln2).exp().ln_1p()
}

fn square_ratio(a: u32, ln2: f64) -> f64 {
    delta(a, a, ln2) / ((a as f64) * (a as f64))
}

/// Cost of the plain trace. The pure exponential has cost 0, so this is
/// 2δ(a,b) - δ(2a,b).
fn cost_plain(a: u32, b: u32, ln2: f64) -> f64 {
    2.0 * delta(a, b, ln2) - delta(2 * a, b, ln2)
}

/// Residual of δ(2a,2a) = 4δ(a,a) - 2 s(a) - p_3(a,2a), and the smallest cost.
fn identity_residual(a: u32, ln2: f64) -> (f64, f64) {
    let s = cost_plain(a, a, ln2);
    let p = cost_plain(a, 2 * a, ln2);
    let left = delta(2 * a, 2 * a, ln2);
    let right = 4.0 * delta(a, a, ln2) - 2.0 * s - p;
    (left - right, s.min(p))
}
