// YM-R114, question 3. The November form of Lemma 2.
//
// The map phi(E) = 2 E + (29/50) E^2 is the one-side enlargement. At E = 1/45
// the third image exceeds 1/9, so the contraction (S) does not close the step.
// wide_box_short_recurrence uses a second contraction on that image: if a cost
// is at most 3/16, the next doubling in the same direction is at most (5/8)
// of its square. This program checks the scalar bookkeeping of that step at
// every E in [0, 1/45], by evaluating the increasing majorants at E = 1/45,
// and it checks the resulting bound on two trace models.
//
// Build and run from the repository root:
//   rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R114/november_lemma.rs
//        -o grok-desk/build/november_lemma
//   nice -n 19 grok-desk/build/november_lemma

fn gcd(mut a: u128, mut b: u128) -> u128 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

fn reduce(n: u128, d: u128) -> (u128, u128) {
    let g = gcd(n, d);
    (n / g, d / g)
}

fn phi(n: u128, d: u128) -> (u128, u128) {
    reduce(100 * d * n + 29 * n * n, 50 * d * d)
}

fn mul256(a: u128, b: u128) -> (u128, u128) {
    let mask = (1u128 << 64) - 1;
    let (a0, a1) = (a & mask, a >> 64);
    let (b0, b1) = (b & mask, b >> 64);
    let p00 = a0 * b0;
    let p01 = a0 * b1;
    let p10 = a1 * b0;
    let p11 = a1 * b1;
    let mid = (p00 >> 64) + (p01 & mask) + (p10 & mask);
    let lo = (p00 & mask) | ((mid & mask) << 64);
    let hi = p11 + (p01 >> 64) + (p10 >> 64) + (mid >> 64);
    (hi, lo)
}

fn prod_leq(a: u128, b: u128, c: u128, d: u128) -> bool {
    mul256(a, b) <= mul256(c, d)
}

fn leq(n1: u128, d1: u128, n2: u128, d2: u128) -> bool {
    prod_leq(n1, d2, n2, d1)
}

fn scale256(h: u128, l: u128, m: u128) -> (u128, u128) {
    let (ph, pl) = mul256(l, m);
    let (qh, ql) = mul256(h, m);
    assert!(qh == 0, "scale overflow");
    let (high, carry) = ql.overflowing_add(ph);
    assert!(!carry, "scale carry");
    (high, pl)
}

fn scale_leq(h1: u128, l1: u128, m1: u128, h2: u128, l2: u128, m2: u128) -> bool {
    scale256(h1, l1, m1) <= scale256(h2, l2, m2)
}

/// Shrink n/d to an upper bound whose parts fit in 60 bits.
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

fn leq_small(n1: u128, d1: u128, n2: u128, d2: u128) -> bool {
    let (n1, d1) = shrink(n1, d1);
    let (n2, d2) = shrink(n2, d2);
    n1 * d2 <= n2 * d1
}

fn exp_upper(p: u128, q: u128, terms: u32) -> (u128, u128) {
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
    let n1 = (terms as u128) + 1;
    let denom_factor = n1 * q - p;
    assert!(denom_factor > 0, "series not past the radius");
    let (rn, rd) = mul_upper(term_n, term_d, p, denom_factor);
    add_upper(sum_n, sum_d, rn, rd)
}

fn show(label: &str, n: u128, d: u128) {
    println!(
        "{} = {}/{} ~ {:.10}",
        label,
        n,
        d,
        n as f64 / d as f64
    );
}

/// Lower bound of log 2 from the series sum_{k=1}^{20} 1/(k 2^k).
fn log2_lower() -> (u128, u128) {
    // lcm(1..=20) = 232792560, times 2^20.
    let lcm = 232_792_560u128;
    let pow = 1u128 << 20;
    let den = lcm * pow;
    let mut num = 0u128;
    for k in 1..=20u128 {
        num += den / (k * (1u128 << k));
    }
    reduce(num, den)
}

fn scalar_checks(check: &mut dyn FnMut(&str, bool)) {
    // Majorants used by wide_short_side_recurrence, checked at E = 1/45.
    // Each left side increases with E, so the endpoint covers [0, 1/45].
    check(
        "phi(E) <= (2013/1000) E at E=1/45",
        leq(4529, 2250, 2013, 1000),
    );
    // 2*(2013/1000) + (29/50)*(2013/1000)^2*(1/45) <= 408/100
    let a = 2013u128;
    let left2_n = 2 * a * 50 * 1_000_000 * 45 + 29 * a * a * 1000;
    let left2_d = 1000 * 50 * 1_000_000 * 45;
    check(
        "second majorant <= 408/100 E",
        leq(left2_n, left2_d, 408, 100),
    );
    let b = 408u128;
    let left3_n = 2 * b * 50 * 10_000 * 45 + 29 * b * b * 100;
    let left3_d = 100 * 50 * 10_000 * 45;
    check(
        "third majorant <= 838/100 E",
        leq(left3_n, left3_d, 838, 100),
    );
    check(
        "(2013/1000)/45 <= 1/9",
        leq(2013, 45_000, 1, 9),
    );
    check("(408/100)/45 <= 1/9", leq(408, 4500, 1, 9));
    check("(838/100)/45 <= 3/16", leq(838, 4500, 3, 16));
    check(
        "(5/8)*(838/100)^2 <= 44",
        5 * 838 * 838 <= 8 * 44 * 100 * 100,
    );
    check("44/2025 < 1/45", 44 * 45 < 2025);
    check("1/22 <= 1/19", 19 <= 22);

    let mut f = (1u128, 45u128);
    for step in 1..=3 {
        f = phi(f.0, f.1);
        show(&format!("phi^{}(1/45)", step), f.0, f.1);
    }
    check("phi^2(1/45) <= 1/9", leq(phi(phi(1, 45).0, phi(1, 45).1).0, phi(phi(1, 45).0, phi(1, 45).1).1, 1, 9));
    check("phi^3(1/45) > 1/9", !leq(f.0, f.1, 1, 9));
    check("phi^3(1/45) <= 3/16", leq(f.0, f.1, 3, 16));
    let (hn, ln) = mul256(f.0, f.0);
    let (hd, ld) = mul256(f.1, f.1);
    // (5/8) (n/d)^2 <= 44/2025 iff 10125 n^2 <= 352 d^2.
    let quad = scale_leq(hn, ln, 10_125, hd, ld, 352);
    println!("(5/8) phi^3(1/45)^2 <= 44/2025 by 256-bit comparison: {}", quad);
    check("terminal square of the exact third image is <= 44/2025", quad);

    // c(1/19) > 356/100 iff y(1+y^2) exp(1708/475) < 2,
    // with y = exp(1/19)-1 and 1708/475 = 356/100 + 17/475.
    let (en, ed) = exp_upper(1, 19, 16);
    let y_ok = leq_small(en - ed, ed, 541, 10_000);
    println!(
        "exp(1/19) upper {}/{} ~ {:.12}, y <= 541/10000: {}",
        en,
        ed,
        en as f64 / ed as f64,
        y_ok
    );
    check("y(1/19) <= 541/10000", y_ok);
    let (e_loss_n, e_loss_d) = exp_upper(1708, 475, 48);
    println!(
        "exp(1708/475) upper {}/{} ~ {:.8}",
        e_loss_n,
        e_loss_d,
        e_loss_n as f64 / e_loss_d as f64
    );
    let y2 = 541u128 * 541;
    let one_plus = 100_000_000 + y2;
    let (pn, pd) = mul_upper(541, 10_000, one_plus, 100_000_000);
    let (pn, pd) = mul_upper(pn, pd, e_loss_n, e_loss_d);
    println!(
        "y(1+y^2) exp(loss) upper {}/{} ~ {:.8}",
        pn,
        pd,
        pn as f64 / pd as f64
    );
    check("c(1/19) > 356/100", {
        let (pn, pd) = shrink(pn, pd);
        pn < pd * 2
    });

    // c(z) - log(1/z) >= log 2 - (42/25) z - y^2, and y^2 <= z^2 exp(2z).
    // At z = 1/19 the right side is positive, and it decreases on (0, 1/19].
    let (l2n, l2d) = log2_lower();
    println!("log 2 lower {}/{} ~ {:.12}", l2n, l2d, l2n as f64 / l2d as f64);
    let (e2n, e2d) = exp_upper(2, 19, 16);
    // loss = 42/(25*19) + exp(2/19)/19^2 = 42/475 + exp/361
    let (loss_n, loss_d) = add_upper(42, 475, e2n, e2d * 361);
    println!(
        "endpoint loss upper {}/{} ~ {:.8}",
        loss_n,
        loss_d,
        loss_n as f64 / loss_d as f64
    );
    check(
        "log 2 exceeds the endpoint loss, so c(z) >= log(1/z) on (0, 1/19]",
        leq_small(loss_n, loss_d, l2n, l2d),
    );
}

fn log_sum_exp(a: f64, b: f64) -> f64 {
    let m = a.max(b);
    m + ((a - m).exp() + (b - m).exp()).ln()
}

fn pi_gas(u: f64, t: i32) -> f64 {
    2.0 * (u.powi(t)).ln_1p() - (u.powi(2 * t)).ln_1p()
}

fn p1_gas(x: [i32; 4], u: f64) -> f64 {
    (x[1] as f64) * (x[2] as f64) * (x[3] as f64) * pi_gas(u, x[0])
}

fn f_two(x: [i32; 4], sigma: f64, tau: f64) -> f64 {
    let v: f64 = x.iter().map(|&t| t as f64).product();
    log_sum_exp(sigma * v, tau * v)
}

fn p1_of(f: &dyn Fn([i32; 4]) -> f64, x: [i32; 4]) -> f64 {
    let mut y = x;
    y[0] *= 2;
    2.0 * f(x) - f(y)
}

fn check_model(
    name: &str,
    kappa: f64,
    samples: &[([i32; 4], [i32; 4], f64, f64)],
    check: &mut dyn FnMut(&str, bool),
) -> bool {
    println!("model {} kappa={:.6e}", name, kappa);
    if !(kappa > 0.0 && kappa <= 1.0 / 45.0) {
        println!("hypothesis kappa <= 1/45 not met; sample not used");
        return false;
    }
    for (src, dst, p_src, p_dst) in samples {
        let bound = 44.0 * p_src * p_src;
        let ok = *p_src <= 1.0 / 45.0 + 1e-12 && *p_dst <= bound * (1.0 + 1e-8) + 1e-18;
        println!(
            "  {:?} -> {:?} p_src={:.6e} p_dst={:.6e} 44 p_src^2={:.6e}",
            src, dst, p_src, p_dst, bound
        );
        check(&format!("{} step {:?}", name, src), ok);
    }
    true
}

fn area_factor_ok(p_wide: f64, p_seed: f64, n: i32, l3: i32, l4: i32) -> bool {
    let f3 = if l3 <= 2 * n {
        1.0
    } else {
        (l3 as f64) / (n as f64) - 1.0
    };
    let f4 = if l4 <= 2 * n {
        1.0
    } else {
        (l4 as f64) / (n as f64) - 1.0
    };
    // At scale n = t (k = 0), epsilon_0 = kappa, and the wide cost is at most
    // the product of the factors times kappa. For k = 0 the box (n,2n,l3,l4)
    // has not yet been through the quadratic step.
    p_wide <= f3 * f4 * p_seed * (1.0 + 1e-8) + 1e-18
}

fn main() {
    let mut failures = 0u32;
    let mut check = |name: &str, ok: bool| {
        println!("{}: {}", if ok { "ok" } else { "FAIL" }, name);
        if !ok {
            failures += 1;
        }
    };
    scalar_checks(&mut check);

    let mut met = 0u32;

    // Gas. Closed form, so the doubling step is not a finite-difference of logs.
    for u in [1.0 / 800.0, 1.0 / 2000.0] {
        let kappa = p1_gas([1, 2, 2, 2], u);
        let src = [1, 2, 2, 2];
        let dst = [2, 4, 4, 4];
        let samples = [(src, dst, p1_gas(src, u), p1_gas([2, 4, 4, 4], u))];
        // Also a frozen transverse side: l4 stays 2, l3 grows from 2 to 4.
        let src_f = [1, 2, 2, 2];
        let dst_f = [2, 4, 4, 2];
        let samples_f = [(src_f, dst_f, p1_gas(src_f, u), p1_gas(dst_f, u))];
        if check_model(&format!("gas u={}", u), kappa, &samples, &mut check) {
            met += 1;
            check_model(&format!("gas frozen u={}", u), kappa, &samples_f, &mut check);
            for (l3, l4) in [(2, 2), (2, 4), (4, 4), (4, 8), (8, 8)] {
                let wide = p1_gas([1, 2, l3, l4], u);
                let ok = area_factor_ok(wide, kappa, 1, l3, l4);
                println!(
                    "  gas area ({},{}) p={:.6e} factor bound holds: {}",
                    l3, l4, wide, ok
                );
                check(&format!("gas area u={} ({},{})", u, l3, l4), ok);
            }
        }
    }

    // Two exponentials of the volume. In each direction this is a sum of two
    // geometric terms, and the slopes are symmetric under every permutation.
    // p1 = 2 log(1+e^{-δ V}) - log(1+e^{-2 δ V}), with δ = 1 and V the volume.
    // For δ V > 40 the double-precision value underflows. The comparison then
    // uses 0 < p1 < 2 e^{-δ V}, checked by logarithms.
    let kappa = p1_of(&|z| f_two(z, 1.0, 0.0), [1, 2, 2, 2]);
    println!("model two-mode slopes 1 and 0 kappa={:.6e}", kappa);
    let meet = kappa > 0.0 && kappa <= 1.0 / 45.0;
    check("two-mode seed cost is positive and <= 1/45", meet);
    if meet {
        met += 1;
        for (label, v_dst) in [("doubled cube", 128.0), ("frozen side", 64.0)] {
            let bound = 44.0 * kappa * kappa;
            // 2 exp(-v) <= bound iff -v <= log(bound/2), for v > 0 and bound > 0.
            let ok = v_dst > 0.0 && -v_dst <= (bound / 2.0).ln();
            println!(
                "  two-mode {} volume {} : 2 exp(-volume) <= 44 kappa^2={:.6e}: {}",
                label, v_dst, bound, ok
            );
            check(&format!("two-mode log step {}", label), ok);
        }
        for (l3, l4) in [(2, 4), (4, 4)] {
            let wide = p1_of(&|z| f_two(z, 1.0, 0.0), [1, 2, l3, l4]);
            let ok = wide > 0.0 && area_factor_ok(wide, kappa, 1, l3, l4);
            println!(
                "  two-mode area ({},{}) p={:.6e} holds: {}",
                l3, l4, wide, ok
            );
            check(&format!("two-mode area ({},{})", l3, l4), ok);
        }
    }

    check("at least two models meet kappa <= 1/45 and pass", met >= 2);

    if failures == 0 {
        println!("ALL CHECKS PASSED");
    } else {
        println!("A CHECK FAILED ({} failures)", failures);
    }
}
