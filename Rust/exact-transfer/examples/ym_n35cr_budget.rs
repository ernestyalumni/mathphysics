//! YM-N35Cr-opus review checks H1-H4 (registration in
//! docs/plans/yang-mills-mass-gap/ledger/evidence/YM-N35Cr-opus/registration.md).
//! Whole-ring Hellinger budget, degree, fundamental eigenvalue and the
//! degree-one corner Birkhoff bound. Standard library, f64.

fn sech(x: f64) -> f64 {
    1.0 / x.cosh()
}
/// sqrt(2(1 - sech(L/4))) in a cancellation-free form.
fn h_sech(l: f64) -> f64 {
    if !l.is_finite() {
        return 2f64.sqrt();
    }
    let x = l / 4.0;
    // 1 - sech x = 2 sinh^2(x/2) / cosh x
    (4.0 * (x / 2.0).sinh().powi(2) / x.cosh()).sqrt()
}
fn h_note(l: f64) -> f64 {
    if !l.is_finite() {
        return f64::INFINITY;
    }
    (l / 2.0).exp_m1()
}
fn fact(n: u32) -> f64 {
    (1..=n).map(|k| k as f64).product()
}
/// N35C (2)
fn delta_note(d: u32, a: f64) -> f64 {
    if a == 0.0 {
        return 0.0;
    }
    if (d as f64) + 2.0 <= a {
        return 1.0;
    }
    let v = a.powi(d as i32 + 1) / fact(d + 1) / (1.0 - a / (d as f64 + 2.0));
    v.min(1.0)
}
/// exact 1 - p_d(a) e^{-a} = e^{-a} sum_{n>d} a^n/n!
fn delta_poisson(d: u32, a: f64) -> f64 {
    if a == 0.0 {
        return 0.0;
    }
    let mut term = a.powi(d as i32 + 1) / fact(d + 1);
    let mut s = 0.0;
    let mut n = d + 1;
    while term > 1e-300 && n < 400 {
        s += term;
        n += 1;
        term *= a / n as f64;
    }
    (s * (-a).exp()).min(1.0)
}
fn big_l(p: f64, e: f64, s: f64, dt: f64, ds: f64) -> f64 {
    if dt >= 1.0 || ds >= 1.0 {
        return f64::INFINITY;
    }
    -p * (e * (-dt).ln_1p() + 2.0 * s * (-ds).ln_1p())
}

fn main() {
    // ---------------- H1 ----------------
    let mut h1_fail = 0;
    let mut h1_maxrel: f64 = 0.0;
    for k in 0..=200 {
        let l = 10f64.powf(-6.0 + k as f64 * ((50f64).log10() + 6.0) / 200.0);
        let lhs = h_sech(l).powi(2);
        let rhs = h_note(l).powi(2);
        if lhs > rhs * (1.0 + 1e-12) {
            h1_fail += 1;
        }
        // two-point law: r in {e^{-L/2}, e^{L/2}}, P(high) = 1/(1+e^{L/2})
        let kk = (l / 2.0).exp();
        let p = 1.0 / (1.0 + kk);
        let lo = -(-l / 4.0).exp_m1(); // 1 - e^{-L/4}
        let hi = (l / 4.0).exp_m1(); // e^{L/4} - 1
        let mean = (1.0 - p) * (-l / 2.0).exp() + p * kk;
        let direct = (1.0 - p) * lo * lo + p * hi * hi;
        let rel = (direct - lhs).abs() / lhs;
        h1_maxrel = h1_maxrel.max(rel);
        if rel > 1e-12 || (mean - 1.0).abs() > 1e-12 {
            h1_fail += 1;
        }
    }
    println!("H1: sech bound <= note bound and two-point attainment: failures {}, max rel diff {:.2e}", h1_fail, h1_maxrel);

    // ---------------- H2 ----------------
    let (e, s) = (9.0, 3.0);
    let betas: [(&str, f64); 4] = [("1/10", 0.1), ("1/2", 0.5), ("1", 1.0), ("11949/5000", 11949.0 / 5000.0)];
    println!("H2: N35D corner E=9 S=3; columns: beta P (dt,ds) | L_note H_note H_sech | L_poisson H_note H_sech");
    for &(bl, b) in &betas {
        for &p in &[9.0, 18.0] {
            for &(dt, ds) in &[(1u32, 1u32), (2, 1), (2, 2), (3, 3), (4, 4)] {
                let ln = big_l(p, e, s, delta_note(dt, 2.0 * b), delta_note(ds, b));
                let lp = big_l(p, e, s, delta_poisson(dt, 2.0 * b), delta_poisson(ds, b));
                println!(
                    "  beta {:>10} P {:>2} ({},{}) | {:>10.4e} {:>10.4e} {:>8.4e} | {:>10.4e} {:>10.4e} {:>8.4e}",
                    bl, p, dt, ds, ln, h_note(ln), h_sech(ln), lp, h_note(lp), h_sech(lp)
                );
            }
            for &budget in &[0.05f64, 0.005] {
                let mut least = [None, None, None, None];
                for d in 0..=40u32 {
                    let ln = big_l(p, e, s, delta_note(d, 2.0 * b), delta_note(d, b));
                    let lp = big_l(p, e, s, delta_poisson(d, 2.0 * b), delta_poisson(d, b));
                    let vals = [h_note(ln), h_sech(ln), h_note(lp), h_sech(lp)];
                    for (i, v) in vals.iter().enumerate() {
                        if least[i].is_none() && *v <= budget {
                            least[i] = Some(d);
                        }
                    }
                }
                // Section 6 degree rule: m >= max(1, 6a, ceil(log2(2K/eps))), d = m - 1, H <= eps
                let a = (2.0 * b).max(b);
                let kf = p * (e + 2.0 * s);
                let m = (1f64).max((6.0 * a).ceil()).max((2.0 * kf / budget).log2().ceil());
                println!(
                    "  beta {:>10} P {:>2} budget {}: least common degree note/H_note {:?}, note/H_sech {:?}, poisson/H_note {:?}, poisson/H_sech {:?}; Section 6 rule d = {}",
                    bl, p, budget, least[0], least[1], least[2], least[3], m - 1.0
                );
            }
        }
    }
    // the registered predictions
    let lp = big_l(9.0, e, s, delta_note(2, 0.2), delta_note(2, 0.1));
    println!(
        "H2 prediction check beta 1/10 P 9 (2,2): H_note {:.4e} (fail 1/20 predicted), H_sech {:.4e} (pass predicted)",
        h_note(lp), h_sech(lp)
    );
    // Wilson defect from N35 (9) for q0 = 1/2, q = 3/4, delta0 = 0
    for &hv in &[0.05f64, 0.0085, 0.005] {
        let (q0, q) = (0.5f64, 0.75f64);
        let a0 = (1.0 + q0).sqrt();
        let eps = (1.0 + q) / (q - q0) * ((2.0 + 2.0 * a0) * hv).powi(2);
        println!("N35 (9) with q0=1/2, q=3/4, delta0=0: H = {} gives Wilson defect {:.4e}", hv, eps);
    }

    // ---------------- H3 ----------------
    // m_n = E[w^n], w ~ Beta(3/2,3/2): (3/2)_n/(3)_n
    let mom = |n: u32| -> f64 { (0..n).map(|k| (1.5 + k as f64) / (3.0 + k as f64)).product() };
    let lam = |d: u32, g: f64| -> f64 {
        let mut num = 0.0;
        let mut den = 0.0;
        let mut c = 1.0;
        for n in 0..=d {
            if n > 0 {
                c *= g / n as f64;
            }
            let pw = 2f64.powi(n as i32);
            num += c * pw * (2.0 * mom(n + 1) - mom(n));
            den += c * pw * mom(n);
        }
        num / den
    };
    let bessel = |nu: u32, x: f64| -> f64 {
        let mut s = 0.0;
        for k in 0..200u32 {
            let t = (x / 2.0).powi((2 * k + nu) as i32) / (fact(k) * fact(k + nu));
            s += t;
            if t < 1e-18 * s {
                break;
            }
        }
        s
    };
    let mut h3_fail = 0;
    for d in 1..=16u32 {
        let cap = d as f64 / (d as f64 + 3.0);
        let mut worst: f64 = f64::NEG_INFINITY;
        for k in 0..=300 {
            let g = if k == 0 { 0.0 } else { 10f64.powf(-3.0 + 6.0 * k as f64 / 300.0) };
            let v = lam(d, g);
            worst = worst.max(v - cap);
            if v > cap + 1e-12 {
                h3_fail += 1;
            }
        }
        if d <= 4 || d == 8 || d == 16 {
            println!("H3 d {:>2}: cap d/(d+3) = {:.6}, max(lambda_d - cap) on grid {:.3e}, lambda_d(1e3) {:.6}", d, cap, worst, lam(d, 1e3));
        }
    }
    for &g in &[0.1f64, 0.5, 1.0, 11949.0 / 5000.0] {
        if (lam(1, g) - g / (4.0 * (1.0 + g))).abs() > 1e-14 {
            h3_fail += 1;
        }
    }
    println!("H3 failures {}", h3_fail);
    for &g in &[0.1f64, 0.5, 1.0, 11949.0 / 5000.0, 5.0, 10.0] {
        println!(
            "H3 gamma {:>8.4}: Wilson I2/I1 {:.6}, degree-1 {:.6}, degree-2 {:.6}, degree-4 {:.6}, degree-8 {:.6}",
            g, bessel(2, g) / bessel(1, g), lam(1, g), lam(2, g), lam(4, g), lam(8, g)
        );
    }

    // ---------------- H4 ----------------
    let mut h4_fail = 0;
    let mut grid: Vec<f64> = (0..=400).map(|k| if k == 0 { 0.0 } else { 10f64.powf(-3.0 + 7.0 * k as f64 / 400.0) }).collect();
    grid.push(f64::INFINITY);
    let mut worst = [0f64; 2];
    for &bt in &grid {
        let a = if bt.is_infinite() { 0.25 } else { bt / (4.0 * (1.0 + bt)) };
        let e0 = 4.0 * (3.0 * a.powi(4) + 4.0 * a.powi(6));
        let sigma = 2.0 * ((1.0 + e0) / (1.0 - e0)).ln();
        let rho = sigma.exp_m1();
        for (i, &q0) in [0.5f64, 1.0 / 15.0].iter().enumerate() {
            let bound = (1.0 + q0) * rho * rho;
            worst[i] = worst[i].max(bound);
            if bound >= q0 {
                h4_fail += 1;
            }
        }
    }
    println!("H4 degree-one corner: sup over beta_t of the lambda_c bound: q0=1/2 {:.6e}, q0=1/15 {:.6e}; failures {}", worst[0], worst[1], h4_fail);
    for &bt in &[0.1f64, 0.5, 1.0, 11949.0 / 5000.0, f64::INFINITY] {
        let a = if bt.is_infinite() { 0.25 } else { bt / (4.0 * (1.0 + bt)) };
        let e0 = 4.0 * (3.0 * a.powi(4) + 4.0 * a.powi(6));
        let sigma = 2.0 * ((1.0 + e0) / (1.0 - e0)).ln();
        let rho = sigma.exp_m1();
        println!(
            "H4 beta_t {:>8}: a {:.6e}, e0 {:.6e}, sigma {:.6e}, rho <= {:.6e}, lambda_c <= {:.6e} (q0=1/2), pin kappa <= 2 sigma = {:.6e}",
            if bt.is_infinite() { "inf".to_string() } else { format!("{:.4}", bt) }, a, e0, sigma, rho, 1.5 * rho * rho, 2.0 * sigma
        );
    }
    let _ = sech(0.0);
}
