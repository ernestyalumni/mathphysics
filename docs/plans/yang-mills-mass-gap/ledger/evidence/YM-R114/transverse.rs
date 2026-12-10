// YM-R114, question 2. Monotonicity and sub-multiplicativity of p1 in a transverse side.
//
// Two families from YM-R112, both permutation symmetric and, at positive integer sides,
// traces of powers in every direction:
//   gas:      Z = prod_i (1 + u^{x_i})^{V/x_i}
//   surface:  Z = R^V + 2 sum_{i<j} D^{x_i x_j},  1 < R < D < R^2
//
// The gas cost is exactly x2*x3*x4*pi(x1), proved by expanding 2F-F(D1). The program
// checks that identity, the increase in a transverse side, and the failure of
// p1(...,2*ell,...) <= p1(...,ell,...)^2 when the cost is below 2.
// The surface program checks one strict decrease.
//
// Build and run from the repository root:
//   rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R114/transverse.rs
//        -o grok-desk/build/transverse
//   nice -n 19 grok-desk/build/transverse

fn log_sum_exp(terms: &[f64]) -> f64 {
    let m = terms.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    m + terms.iter().map(|t| (t - m).exp()).sum::<f64>().ln()
}

fn f_gas(x: [i32; 4], u: f64) -> f64 {
    let v: f64 = x.iter().map(|&t| t as f64).product();
    x.iter()
        .map(|&xi| (v / xi as f64) * (u.powi(xi)).ln_1p())
        .sum()
}

fn pi(u: f64, a: i32) -> f64 {
    2.0 * (u.powi(a)).ln_1p() - (u.powi(2 * a)).ln_1p()
}

fn f_surface(x: [i32; 4], r: f64, d: f64) -> f64 {
    let v: f64 = x.iter().map(|&t| t as f64).product();
    let mut terms = vec![v * r.ln()];
    for i in 0..4 {
        for j in (i + 1)..4 {
            terms.push(2f64.ln() + (x[i] as f64) * (x[j] as f64) * d.ln());
        }
    }
    log_sum_exp(&terms)
}

fn p1_of(f: &dyn Fn([i32; 4]) -> f64, x: [i32; 4]) -> f64 {
    let mut y = x;
    y[0] *= 2;
    2.0 * f(x) - f(y)
}

fn main() {
    let mut failures = 0;
    let mut check = |name: &str, ok: bool| {
        if !ok {
            failures += 1;
            println!("FAIL {}", name);
        } else {
            println!("ok {}", name);
        }
    };

    // Gas identity and increase. u = 1/2, box (2,4,c,4).
    let u = 0.5;
    let mut previous = 0.0;
    for c in 2..=8 {
        let x = [2, 4, c, 4];
        let numerical = p1_of(&|z| f_gas(z, u), x);
        let closed = (4.0) * (c as f64) * 4.0 * pi(u, 2);
        let id_ok = (numerical - closed).abs() <= 1e-9 * (1.0 + closed.abs());
        check(&format!("gas identity at c={}", c), id_ok);
        if c > 2 {
            check(
                &format!("gas increases from c={} to {}", c - 1, c),
                numerical > previous + 1e-9,
            );
        }
        println!("gas c={} p1={:.6e} closed={:.6e}", c, numerical, closed);
        previous = numerical;
    }

    // Sub-multiplicativity fails when the cost is positive and less than 2.
    let u_small = 0.3;
    let x = [6, 6, 2, 2];
    let mut y = x;
    y[2] *= 2;
    let p = p1_of(&|z| f_gas(z, u_small), x);
    let p2 = p1_of(&|z| f_gas(z, u_small), y);
    println!("gas sub p1(6,6,2,2)={:.6e} p1(6,6,4,2)={:.6e} square={:.6e}", p, p2, p * p);
    check("gas cost positive and below 2", p > 1e-6 && p < 2.0);
    check("gas doubles the transverse cost", (p2 - 2.0 * p).abs() <= 1e-9 * (1.0 + p));
    check("gas fails p(2 ell) <= p(ell)^2", p2 > p * p + 1e-12);

    // Surface: one strict decrease. R=6/5, D=13/10, and 1 < R < D < R^2.
    let r = 1.2;
    let d = 1.3;
    check("surface parameters 1<R<D<R^2", 1.0 < r && r < d && d < r * r);
    let s2 = p1_of(&|z| f_surface(z, r, d), [2, 4, 2, 4]);
    let s3 = p1_of(&|z| f_surface(z, r, d), [2, 4, 3, 4]);
    println!("surface p1(2,4,2,4)={:.6e} p1(2,4,3,4)={:.6e}", s2, s3);
    check("surface decreases in the transverse side", s2 > s3 + 1e-8 && s3 > 0.0);

    // Symmetry samples and nonnegative costs, on the boxes used above.
    let mut sym_ok = true;
    let mut nonneg_ok = true;
    for (name, f) in [
        ("gas", &(|z: [i32; 4]| f_gas(z, u)) as &dyn Fn([i32; 4]) -> f64),
        ("surface", &(|z: [i32; 4]| f_surface(z, r, d)) as &dyn Fn([i32; 4]) -> f64),
    ] {
        for x in [[2, 4, 3, 4], [6, 6, 2, 2], [2, 4, 2, 4]] {
            let perm = [x[2], x[0], x[3], x[1]];
            if (f(x) - f(perm)).abs() > 1e-8 * (1.0 + f(x).abs()) {
                sym_ok = false;
                println!("FAIL {} symmetry {:?}", name, x);
            }
            for i in 0..4 {
                let mut y = x;
                y[i] *= 2;
                let cost = 2.0 * f(x) - f(y);
                if cost < -1e-8 {
                    nonneg_ok = false;
                    println!("FAIL {} cost dir {} at {:?}", name, i, x);
                }
            }
        }
    }
    check("symmetry on the tested boxes", sym_ok);
    check("nonnegative costs on the tested boxes", nonneg_ok);

    if failures == 0 {
        println!("ALL CHECKS PASSED");
    } else {
        println!("A CHECK FAILED ({} items)", failures);
    }
}
