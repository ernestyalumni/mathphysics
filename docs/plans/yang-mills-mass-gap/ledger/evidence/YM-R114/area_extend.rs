// YM-R114, question 1. Checks for the extension of -log rho off the rectangles (2^m n, 2^{m+1} n).
//
// The certificate proves alpha(1/19) > 333/100 by integer upper bounds, with
//   alpha(kappa) = v0(kappa) - 5 kappa - (29/25) kappa^2,
//   v0(kappa) = log(2/y) - log(1+y^2),  y = exp(kappa) - 1.
// The model checks are double precision. They were not used to choose the coefficients
// 5 and 29/25. A model is used only after the run prints that it is a sum of terms
// theta^{x y} or the gas form, each of which is a trace of powers in each side and is
// symmetric under exchange of the sides.
//
// Build and run from the repository root:
//   rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R114/area_extend.rs
//        -o grok-desk/build/area_extend
//   nice -n 19 grok-desk/build/area_extend

fn gcd(mut a: u128, mut b: u128) -> u128 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

/// Shrink n/d to an upper bound whose parts fit in 60 bits.
/// ceil(n/2)/floor(d/2) is at least n/d whenever floor(d/2) >= 1.
fn shrink(n: u128, d: u128) -> (u128, u128) {
    assert!(d >= 1, "zero denominator");
    if n == 0 {
        return (0, 1);
    }
    let g = gcd(n, d);
    let mut n = n / g;
    let mut d = d / g;
    while (n > (1 << 60) || d > (1 << 60)) && d >= 2 {
        n = (n + 1) / 2;
        d /= 2;
    }
    (n, d)
}

fn mul_upper(n1: u128, d1: u128, n2: u128, d2: u128) -> (u128, u128) {
    let (n1, d1) = shrink(n1, d1);
    let (n2, d2) = shrink(n2, d2);
    shrink(n1 * n2, d1 * d2)
}

fn add_upper(n1: u128, d1: u128, n2: u128, d2: u128) -> (u128, u128) {
    let (n1, d1) = shrink(n1, d1);
    let (n2, d2) = shrink(n2, d2);
    shrink(n1 * d2 + n2 * d1, d1 * d2)
}

fn leq(n1: u128, d1: u128, n2: u128, d2: u128) -> bool {
    let (n1, d1) = shrink(n1, d1);
    let (n2, d2) = shrink(n2, d2);
    n1 * d2 <= n2 * d1
}

/// Upper bound of exp(p/q) from the Taylor series, remainder included.
fn exp_upper(p: u128, q: u128, terms: u32) -> (u128, u128) {
    // term_0 = 1. term_m = term_{m-1} * (p/q) / m.
    let mut sum_n = 1u128;
    let mut sum_d = 1u128;
    let mut term_n = 1u128;
    let mut term_d = 1u128;
    for m in 1..=terms {
        let (tn, td) = mul_upper(term_n, term_d, p, q);
        let (tn, td) = mul_upper(tn, td, 1, m as u128);
        term_n = tn;
        term_d = td;
        let (sn, sd) = add_upper(sum_n, sum_d, term_n, term_d);
        sum_n = sn;
        sum_d = sd;
    }
    // R < term_N * t / (N + 1 - t), t = p/q < N + 1.
    let n1 = (terms as u128) + 1;
    let denom_factor = n1 * q - p;
    assert!(denom_factor > 0, "series not past the radius used for the remainder");
    let (rn, rd) = mul_upper(term_n, term_d, p, denom_factor);
    add_upper(sum_n, sum_d, rn, rd)
}

fn certify_alpha() -> bool {
    // y = exp(1/19) - 1 < 541/10000.
    let (en, ed) = exp_upper(1, 19, 12);
    // exp < en/ed, so exp - 1 < (en - ed)/ed. Compare with 541/10000.
    let y_num = en - ed;
    let y_den = ed;
    let y_ok = leq(y_num, y_den, 541, 10_000);
    println!(
        "exp(1/19) upper {}/{} = {:.12}",
        en,
        ed,
        en as f64 / ed as f64
    );
    println!(
        "y upper {}/{} = {:.12}, at most 541/10000: {}",
        y_num,
        y_den,
        y_num as f64 / y_den as f64,
        y_ok
    );

    // exp(18/5) = exp(3.6). Upper bound E.
    let (e36n, e36d) = exp_upper(18, 5, 40);
    println!(
        "exp(3.6) upper {}/{} = {:.8}",
        e36n,
        e36d,
        e36n as f64 / e36d as f64
    );

    // y_hi = 541/10000. Check y_hi (1 + y_hi^2) exp(3.6) < 2.
    // y_hi^2 = 541^2 / 10^8. 1 + y_hi^2 = (10^8 + 541^2) / 10^8.
    let y2 = 541u128 * 541;
    let one_plus = 100_000_000u128 + y2;
    // product = 541/10000 * one_plus/1e8 * e36n/e36d
    // = 541 * one_plus * e36n / (10000 * 1e8 * e36d)
    let (pn, pd) = mul_upper(541, 10_000, one_plus, 100_000_000);
    let (pn, pd) = mul_upper(pn, pd, e36n, e36d);
    let prod_ok = leq(pn, pd, 2, 1) && pn * 1 < pd * 2;
    println!(
        "y_hi(1+y_hi^2) exp(3.6) upper {}/{} = {:.8}, below 2: {}",
        pn,
        pd,
        pn as f64 / pd as f64,
        prod_ok
    );

    // v0(1/19) > log(2 / (y_hi(1+y_hi^2))) > 3.6, because the product above is < 2/e^{3.6}
    // only if product < 2 and we used an upper bound of e^{3.6}. Yes: product_upper < 2
    // implies true y(1+y^2) e^{3.6} < 2, so 2/(y(1+y^2)) > e^{3.6}, so v0 > 3.6.
    // 5/19 + (29/25)/19^2 = 9616/36100.
    // alpha > 3.6 - 9616/36100 = (18/5) - 9616/36100.
    let num = 18u128 * 36100 - 5 * 9616;
    let den = 5u128 * 36100;
    // Compare num/den with 333/100: num/den > 333/100 iff 100 num > 333 den.
    let above = num * 100 > 333 * den;
    println!(
        "alpha(1/19) > {}/{} = {:.6}, above 333/100: {}",
        num,
        den,
        num as f64 / den as f64,
        above
    );
    let ok = y_ok && prod_ok && above;
    if ok {
        println!("certificate: alpha(1/19) > 333/100");
    } else {
        println!("certificate FAILED");
    }
    ok
}

fn v0(kappa: f64) -> f64 {
    let y = kappa.exp() - 1.0;
    (2.0 / y).ln() - (1.0 + y * y).ln()
}

fn alpha(kappa: f64) -> f64 {
    v0(kappa) - 5.0 * kappa - (29.0 / 25.0) * kappa * kappa
}

fn c_of(kappa: f64) -> f64 {
    // The constant of YM-R107b, for comparison only.
    v0(kappa) - (17.0 / 25.0) * kappa
}

/// Gas plus an area term. ell >= 0, 0 < u < 1, gamma real.
fn f_gas(s: i32, t: i32, ell: f64, u: f64, gamma: f64) -> f64 {
    let sf = s as f64;
    let tf = t as f64;
    ell * (sf * (u.powf(tf)).ln_1p() + tf * (u.powf(sf)).ln_1p()) + gamma * sf * tf
}

fn p_dir1(f: &dyn Fn(i32, i32) -> f64, s: i32, t: i32) -> f64 {
    2.0 * f(s, t) - f(2 * s, t)
}

fn p_dir2(f: &dyn Fn(i32, i32) -> f64, s: i32, t: i32) -> f64 {
    2.0 * f(s, t) - f(s, 2 * t)
}

struct Report {
    failures: i32,
}

impl Report {
    fn check(&mut self, name: &str, ok: bool) {
        if !ok {
            self.failures += 1;
            println!("FAIL {}", name);
        }
    }
}

fn check_trace_family(name: &str, f0: &dyn Fn(i32, i32) -> f64, f1: &dyn Fn(i32, i32) -> f64, n: i32, rep: &mut Report) {
    // Symmetry, nonnegative costs, and the quadratic contraction on a window that covers
    // the boxes where the bound is tested. The window is a numerical sample, not a proof.
    // The closed forms are traces of powers and are symmetric for every positive side.
    let mut sym = true;
    let mut nonneg = true;
    let mut sharp = true;
    let mut worst_neg = 0.0f64;
    let window = 4 * n;
    for s in 1..=window {
        for t in 1..=window {
            for f in [f0, f1] {
                let d = (f(s, t) - f(t, s)).abs();
                if d > 1e-8 * (1.0 + f(s, t).abs()) {
                    sym = false;
                }
                let p1 = p_dir1(f, s, t);
                let p2 = p_dir2(f, s, t);
                if p1 < -1e-8 || p2 < -1e-8 {
                    nonneg = false;
                    worst_neg = worst_neg.min(p1.min(p2));
                }
                if p1 <= 1.0 / 9.0 + 1e-9 {
                    let p1d = p_dir1(f, 2 * s, t);
                    if p1d > (29.0 / 50.0) * p1.max(0.0).powi(2) + 1e-7 {
                        sharp = false;
                    }
                }
                if p2 <= 1.0 / 9.0 + 1e-9 {
                    let p2d = p_dir2(f, s, 2 * t);
                    if p2d > (29.0 / 50.0) * p2.max(0.0).powi(2) + 1e-7 {
                        sharp = false;
                    }
                }
            }
        }
    }
    println!(
        "{} symmetry {} nonnegative {} sharp-contraction {} worst-neg-cost {:.3e}",
        name, sym, nonneg, sharp, worst_neg
    );
    rep.check(&format!("{} structure", name), sym && nonneg && sharp);

    let z = |s, t| {
        let a = f0(s, t).max(f1(s, t));
        a + ((f0(s, t) - a).exp() + (f1(s, t) - a).exp()).ln()
    };
    let kappa = 2.0 * z(n, 2 * n) - z(2 * n, 2 * n);
    let kappa0 = p_dir1(f0, n, 2 * n);
    let u_anchor = f0(n, 2 * n) - f1(n, 2 * n);
    println!(
        "{} n={} kappa={:.6} kappa0={:.6} U(n,2n)={:.6} v0(kappa)={:.6}",
        name,
        n,
        kappa,
        kappa0,
        u_anchor,
        if kappa > 0.0 && kappa < 1.0 { v0(kappa) } else { f64::NAN }
    );
    if !(kappa > 0.0 && kappa <= 1.0 / 19.0 + 1e-9 && kappa0 <= kappa + 1e-8 && u_anchor + 1e-8 >= v0(kappa)) {
        println!("{} does not meet the seed-box hypotheses; bound not applied", name);
        return;
    }
    let a = alpha(kappa);
    rep.check(&format!("{} alpha positive", name), a > 0.0);
    let mut margin = f64::INFINITY;
    let mut worst = (0, 0, 0.0);
    for x in n..=4 * n {
        for y in (2 * n)..=4 * n {
            let u = f0(x, y) - f1(x, y);
            let bound = a / (2.0 * (n as f64) * (n as f64)) * (x as f64) * (y as f64);
            let gap = u - bound;
            if gap < margin {
                margin = gap;
                worst = (x, y, gap);
            }
        }
    }
    println!(
        "{} pure bound on x in [n,4n], y in [2n,4n]: worst gap {:.6} at ({},{})",
        name, worst.2, worst.0, worst.1
    );
    rep.check(&format!("{} pure bound", name), margin >= -1e-6);

    // The subtracted form on the whole square, using 0 < rho, hence U > 0, only where the
    // right-hand side is negative. Where max(x,y) >= 2n the pure bound is the one checked.
    let mut sub_ok = true;
    for x in n..=4 * n {
        for y in n..=4 * n {
            let u = f0(x, y) - f1(x, y);
            let bound = a / (2.0 * (n as f64) * (n as f64)) * (x as f64) * (y as f64) - 2.0 * a;
            if u + 1e-6 < bound {
                sub_ok = false;
                println!("FAIL {} subtracted at ({},{}): U {:.6} bound {:.6}", name, x, y, u, bound);
                break;
            }
        }
        if !sub_ok {
            break;
        }
    }
    rep.check(&format!("{} subtracted form", name), sub_ok);

    // Rectangle coefficient of YM-R107b is larger than alpha.
    rep.check(
        &format!("{} below the rectangle constant", name),
        alpha(kappa) < c_of(kappa),
    );
}

fn multiplicity_counterexample(rep: &mut Report) {
    // Sector 0: one area mode, costs identically zero, so TwoDir holds.
    // Sector 1: one slightly weaker area mode plus N copies of a negative-tension mode.
    // log N = M + gamma n^2 and gamma n^2 = M + 40, so at area 2 n^2 the extra mode is
    // e^{-40}, while at area n^2 it contributes e^M. Raising M sends U(n,n) to -infinity
    // and leaves the seed boxes (n,2n) and (2n,2n) unchanged up to e^{-40}.
    let n = 2i32;
    let sigma = 1.0;
    let eps = 0.5;
    let m_target = 80.0;
    let extra = 40.0;
    let gamma_use = (m_target + extra) / ((n * n) as f64);
    let log_n = m_target + gamma_use * ((n * n) as f64);
    let f0 = |s, t| sigma * (s as f64) * (t as f64);
    let f1 = |s, t| {
        let area = (s as f64) * (t as f64);
        let a = (sigma - eps) * area;
        let b = log_n - gamma_use * area;
        let m = a.max(b);
        m + ((a - m).exp() + (b - m).exp()).ln()
    };
    // Sample of symmetry, nonnegative costs, and the quadratic contraction.
    let mut sharp = true;
    let mut nonneg = true;
    for s in 1..=12 {
        for t in 1..=12 {
            for f in [&f0 as &dyn Fn(i32, i32) -> f64, &f1] {
                let p1 = p_dir1(f, s, t);
                let p2 = p_dir2(f, s, t);
                if p1 < -1e-8 || p2 < -1e-8 {
                    nonneg = false;
                }
                if p1 <= 1.0 / 9.0 + 1e-9 && p_dir1(f, 2 * s, t) > (29.0 / 50.0) * p1.max(0.0).powi(2) + 1e-6 {
                    sharp = false;
                }
                if p2 <= 1.0 / 9.0 + 1e-9 && p_dir2(f, s, 2 * t) > (29.0 / 50.0) * p2.max(0.0).powi(2) + 1e-6 {
                    sharp = false;
                }
            }
        }
    }
    let u_anchor = f0(n, 2 * n) - f1(n, 2 * n);
    let u_square = f0(n, n) - f1(n, n);
    let kappa0 = 2.0 * f0(n, 2 * n) - f0(2 * n, 2 * n);
    let z = |s: i32, t: i32| {
        let a = f0(s, t).max(f1(s, t));
        a + ((f0(s, t) - a).exp() + (f1(s, t) - a).exp()).ln()
    };
    let kappa = 2.0 * z(n, 2 * n) - z(2 * n, 2 * n);
    println!(
        "multiplicity n={} logN={:.3} gamma={:.4} U(n,2n)={:.4} U(n,n)={:.4} kappa0={:.3e} kappa={:.6} nonnegative {} contraction {}",
        n, log_n, gamma_use, u_anchor, u_square, kappa0, kappa, nonneg, sharp
    );
    let rho_square = (f1(n, n) - f0(n, n)).exp();
    let v = v0(kappa);
    let a = alpha(kappa);
    println!(
        "multiplicity rho(n,n)={:.6e} v0={:.6} alpha={:.6}",
        rho_square, v, a
    );
    let in_class = nonneg
        && sharp
        && kappa > 0.0
        && kappa <= 1.0 / 19.0 + 1e-12
        && kappa0.abs() < 1e-8
        && u_anchor + 1e-8 >= v;
    let kills = in_class && rho_square > 1.0 && u_square < a * ((n * n) as f64) / (2.0 * (n * n) as f64) - 2.0 * a;
    println!(
        "multiplicity in the class except rho(n,n)<1: {}, and U(n,n) is below the subtracted form: {}",
        in_class, kills
    );
    rep.check("multiplicity lies in the class except the global sign", in_class);
    rep.check("multiplicity makes the subtracted form false at (n,n)", kills);
    // The oriented bound does not use rho < 1 away from the anchor. On this model it still holds.
    if in_class {
        let mut margin = f64::INFINITY;
        let mut at = (0, 0);
        for x in n..=4 * n {
            for y in (2 * n)..=4 * n {
                let u = f0(x, y) - f1(x, y);
                let bound = a / (2.0 * (n as f64) * (n as f64)) * (x as f64) * (y as f64);
                let gap = u - bound;
                if gap < margin {
                    margin = gap;
                    at = (x, y);
                }
            }
        }
        println!(
            "multiplicity pure bound worst gap {:.6} at ({},{})",
            margin, at.0, at.1
        );
        rep.check("multiplicity pure bound", margin >= -1e-6);
    }
}

fn main() {
    let mut rep = Report { failures: 0 };
    let cert = certify_alpha();
    rep.check("alpha certificate", cert);

    // alpha positive on a grid inside (0, 1/19].
    let mut grid_ok = true;
    for i in 1..=19 {
        let k = (i as f64) / (19.0 * 19.0);
        if alpha(k) <= 0.0 {
            grid_ok = false;
            println!("FAIL alpha({}) = {}", k, alpha(k));
        }
    }
    if alpha(1.0 / 19.0) <= 3.33 {
        grid_ok = false;
    }
    println!("alpha(1/19) float {:.6}", alpha(1.0 / 19.0));
    println!("c(1/19) float {:.6}", c_of(1.0 / 19.0));
    rep.check("alpha grid", grid_ok);

    // Model 1: two pure area modes. Costs vanish, so the contraction is vacuous.
    // Not used to choose 5 or 29/25. Slopes 1 and 1/2, n=2, so U(n,2n)=4.
    let n = 2i32;
    let f0 = |s: i32, t: i32| (s as f64) * (t as f64);
    let f1 = |s: i32, t: i32| 0.5 * (s as f64) * (t as f64);
    check_trace_family("two-mode", &f0, &f1, n, &mut rep);

    // Model 2: the same gas in both sectors, area coefficients 1/2 and -3/2.
    // The gas is a tensor product of 2 by 2 nonnegative diagonals. The coefficients
    // 5 and 29/25 were fixed before this model was evaluated.
    let f0g = |s, t| f_gas(s, t, 1.0, 0.05, 0.5);
    let f1g = |s, t| f_gas(s, t, 1.0, 0.05, 0.5 - 2.0);
    check_trace_family("gas", &f0g, &f1g, n, &mut rep);

    multiplicity_counterexample(&mut rep);

    if rep.failures == 0 {
        println!("ALL CHECKS PASSED");
    } else {
        println!("A CHECK FAILED ({} items)", rep.failures);
    }
}
