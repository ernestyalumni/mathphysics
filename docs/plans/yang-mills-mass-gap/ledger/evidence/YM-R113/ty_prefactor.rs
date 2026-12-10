// Integer and floating checks for the comparison of Tomboulis–Yaffe
// (A1.6)–(A1.8) with the later prefactors and with the factor 9^{T/L}.
// No input. Prints one line per check and ends with ALL CHECKS PASSED
// or A CHECK FAILED.

fn fail(msg: &str) -> ! {
    println!("A CHECK FAILED: {msg}");
    std::process::exit(1);
}

fn main() {
    // (2 * G^{1/2})^{2/L} = (4 G)^{1/L}, because 2^2 = 4.
    if 2u32 * 2 != 4 {
        fail("factor 4");
    }
    for &g in &[1.0f64 / 8.0, 0.25, 0.5, 1.0, 1.5] {
        for &l in &[2.0f64, 4.0, 8.0, 16.0] {
            let left = (2.0 * g.sqrt()).powf(2.0 / l);
            let right = (4.0 * g).powf(1.0 / l);
            if (left - right).abs() > 1e-12 * right.max(1.0) {
                fail("A1.6 to A1.7");
            }
        }
    }
    println!("check A1.6-to-A1.7: (2 G^{{1/2}})^{{2/L}} = (4 G)^{{1/L}}");

    // 4 I (L_s + J) <= 3 L_t L_s for 1 <= I <= L_t/2 and 1 <= J <= L_s/2,
    // with equality at the corner. This is 2^{2 I/L_t + 2 f} <= 2^{3/2}.
    for &lt in &[2u64, 4, 8, 16, 32] {
        for &ls in &[2u64, 4, 8, 16, 32] {
            for i in 1..=lt / 2 {
                for j in 1..=ls / 2 {
                    let left = 4 * i * (ls + j);
                    let right = 3 * lt * ls;
                    if left > right {
                        fail("exponent 3/2");
                    }
                    let corner = i == lt / 2 && j == ls / 2;
                    if corner && left != right {
                        fail("corner equality");
                    }
                    if !corner && left == right {
                        fail("equality off the corner");
                    }
                }
            }
        }
    }
    println!("check exponent: 2^{{2 I/L_t + 2 f}} <= 2^{{3/2}}, equal only at I=L_t/2, J=L_s/2");

    // Closed form against the expanded substitution, on the equality case
    // G_{L_s/2} = 2 E^{1/2}.
    for &lt in &[4.0f64, 8.0, 16.0] {
        for &ls in &[4.0f64, 8.0, 16.0] {
            for i in 1..=(lt as u32) / 2 {
                for j in 1..=(ls as u32) / 2 {
                    let i = i as f64;
                    let j = j as f64;
                    let f = (i * j) / (lt * ls);
                    for &e in &[0.05f64, 0.2, 0.5, 1.0] {
                        let g_half = 2.0 * e.sqrt();
                        let g_j = g_half.powf(2.0 * j / ls);
                        let expanded = (4.0 * g_j).powf(i / lt);
                        let closed = 2.0f64.powf(2.0 * i / lt + 2.0 * f) * e.powf(f);
                        let scale = expanded.max(closed).max(1e-30);
                        if (expanded - closed).abs() > 1e-9 * scale {
                            fail("closed form");
                        }
                    }
                }
            }
        }
    }
    println!("check closed form: W <= 2^{{2 I/L_t + 2 f}} E^f on the equality case of (A1.8)");

    // At time extent L_t/2 the closed form is 4^f times 2 E^f.
    for &lt in &[4.0f64, 8.0, 16.0] {
        for &ls in &[4.0f64, 8.0, 16.0] {
            let i = lt / 2.0;
            for j in 1..=(ls as u32) / 2 {
                let j = j as f64;
                let f = (i * j) / (lt * ls);
                for &e in &[0.05f64, 0.2, 0.5] {
                    let closed = 2.0f64.powf(2.0 * i / lt + 2.0 * f) * e.powf(f);
                    let kanazawa = 2.0 * e.powf(f);
                    let ratio = closed / kanazawa;
                    let four_f = 4.0f64.powf(f);
                    if (ratio - four_f).abs() > 1e-9 * four_f {
                        fail("half-time ratio");
                    }
                }
            }
        }
    }
    println!("check half-time: closed form = 4^f * (2 E^f)");

    // 4^m * 2 = 2^{2 m + 1}, so 4^m * (loop area) / (2^{2 m + 1} n^2) = (loop area) / (2 n^2).
    for m in 0u32..12 {
        let left = 4u64.pow(m) * 2;
        let right = 1u64 << (2 * m + 1);
        if left != right {
            fail("area exponent");
        }
    }
    println!("check exponent match: 4^m / 2^{{2 m + 1}} = 1/2");

    // 9^{1/2} is not 2^{3/2}: their squares are 9 and 8.
    if 9u32 == 8 {
        fail("nine versus two");
    }
    println!("check prefactors: 9 is not 8, so 9^{{1/2}} is not 2^{{3/2}}");

    // (1 - r)/2 = exp(-alpha) when 1 - r = 2 exp(-alpha). The factor 2 cancels.
    // The value alpha = 1/4 makes 1 - r greater than 1 and is only arithmetic.
    for &alpha in &[0.25f64, 1.0, 3.57] {
        let one_minus_r = 2.0 * (-alpha).exp();
        let e_bound = one_minus_r / 2.0;
        let target = (-alpha).exp();
        if (e_bound - target).abs() > 1e-12 * target {
            fail("factor cancellation");
        }
    }
    println!("check cancellation: ((1-r)/2) = exp(-alpha) when 1-r = 2 exp(-alpha)");

    println!("ALL CHECKS PASSED");
}
