// Integer checks for the constant 27 in the dyadic cost bound, for the
// larger class on which the same argument still gives that constant, and
// for one dilute-gas box outside the stated hypothesis.
// Binaries are built in a scratch folder outside the repository.

fn main() {
    let mut failed: u32 = 0;
    failed += proof_constants();
    failed += growth_factors();
    failed += width_factors();
    failed += class_census();
    failed += gas_box();
    if failed == 0 {
        println!("ALL CHECKS PASSED");
    } else {
        println!("A CHECK FAILED count={failed}");
    }
}

fn proof_constants() -> u32 {
    // One doubling of a transverse side, from 2h to 4h, has factor 3.
    // Each (star) factor at a side of length 4h is 4 - 1 = 3.
    let growth = 3u32;
    let star = 3u32;
    let product = growth * star * star;
    println!("corner_product={product}");
    let mut bad = 0u32;
    if product != 27 {
        bad += 1;
    }
    // (29/50) * (theta^m / 40)^2 <= theta^(2m) / 40, for every theta and m,
    // once the input is at most theta^m / 40. Cross-multiplication is 29 <= 2000.
    println!("sharp_square_fits={}", 29u32 <= 50 * 40);
    if 29u32 > 50 * 40 {
        bad += 1;
    }
    // theta^(n/t) / 40 <= 1/80 <= 1/9 when theta <= 1/2 and n >= t.
    println!("below_one_ninth={}", 9u32 <= 80);
    if 9u32 > 80 {
        bad += 1;
    }
    bad
}

fn growth_factors() -> u32 {
    // Q_{a+1} <= 2 Q_a + Q_0, Q_0 = 1, so Q_a = 2^{a+1} - 1.
    // a = 0 is the base side 2n. a = 1 is the side 4n.
    let mut q: u32 = 1;
    let mut bad = 0u32;
    for a in 0u32..=4 {
        let closed = (1u32 << (a + 1)) - 1;
        println!("growth_a={a} Q={q} closed={closed}");
        if q != closed {
            bad += 1;
        }
        q = 2 * q + 1;
    }
    bad
}

fn width_factors() -> u32 {
    // wfac: 1 when the exponent c is at most k + 1 (side at most 2n),
    // and 2^{c-k} - 1 otherwise. That second value is side/n - 1.
    let mut bad = 0u32;
    let k = 3u32;
    let n = 1u32 << k;
    for c in 1u32..=8 {
        let side = 1u32 << c;
        let wfac = if c <= k + 1 {
            1u32
        } else {
            (1u32 << (c - k)) - 1
        };
        // side/n - 1 is negative when side < n. The factor in (star) is the
        // maximum of 1 and that difference, which is 1 on this range.
        let expected = if side <= 2 * n {
            1u32
        } else {
            side / n - 1
        };
        if side <= 2 * n {
            println!("wfac c={c} value={wfac} capped=1");
        } else {
            println!("wfac c={c} value={wfac} side_over_n_minus={}", side / n - 1);
        }
        if wfac != expected {
            bad += 1;
        }
    }
    // At side 4n the factor is 3, not 4 and not 1.
    if ((1u32 << 2) - 1) != 3 {
        bad += 1;
    }
    bad
}

fn alpha(exponent: u32) -> u32 {
    // max(1, side/h - 1) for side = h * 2^exponent.
    if exponent <= 1 {
        1
    } else {
        (1u32 << exponent) - 1
    }
}

fn mu(e: u32, f: u32, g: u32) -> u32 {
    // e >= f >= g. The largest side is grown from 2h; the other two
    // contribute the factors from (star).
    let growth = if e <= 1 { 1 } else { (1u32 << e) - 1 };
    growth * alpha(f) * alpha(g)
}

fn class_census() -> u32 {
    let mut bad = 0u32;
    let mut stated = 0u32;
    let mut stated_max = 0u32;
    let mut extra = 0u32;
    for e in 0u32..=5 {
        for f in 0u32..=e {
            for g in 0u32..=f {
                let m = mu(e, f, g);
                let inside = e <= 2;
                if inside {
                    stated += 1;
                    if m > stated_max {
                        stated_max = m;
                    }
                    if m > 27 {
                        bad += 1;
                        println!("stated overflow {e},{f},{g} mu={m}");
                    }
                } else if m <= 27 {
                    extra += 1;
                    println!("extra_class {e},{f},{g} mu={m}");
                }
            }
        }
    }
    println!("stated_shapes={stated} stated_max_mu={stated_max} extra_shapes={extra}");
    if stated_max != 27 || extra == 0 {
        bad += 1;
    }
    // Just outside the argument: one step past an extra shape.
    let stop = mu(3, 3, 1);
    println!("argument_stops_at_8_8_2 mu={stop}");
    if stop <= 27 {
        bad += 1;
    }
    bad
}

fn gas_box() -> u32 {
    // p_1 = (product of the other three sides) * phi(first side).
    // At first side t = 1 the ratio to the seed box (1, 2, 2, 2) is the
    // ratio of those products. The seed product is 8.
    let mut bad = 0u32;
    let ratios = [
        ("inside_4_4_4", 4u32 * 4 * 4 / 8),
        ("inside_argument_8_2_2", 8 * 2 * 2 / 8),
        ("outside_8_8_2", 8 * 8 * 2 / 8),
        ("outside_8_8_4", 8 * 8 * 4 / 8),
        ("outside_8_8_8", 8 * 8 * 8 / 8),
    ];
    for (name, ratio) in ratios {
        println!("gas_ratio {name}={ratio}");
    }
    if ratios[0].1 != 8 || ratios[1].1 != 4 || ratios[2].1 != 16 || ratios[3].1 != 32 || ratios[4].1 != 64
    {
        bad += 1;
    }
    // u = 1/1400. x = 2u/(1+u^2) = 2800/1960001.
    // log(1+x) < x, and log(1+x) > x - x^2/2 because 1/(1+t) > 1 - t for t > 0.
    // kappa = 8 log(1+x) on the seed box (1, 2, 2, 2).
    let x_num: u128 = 2800;
    let x_den: u128 = 1_960_001;
    let seed_upper_ok = x_num * 8 * 80 < x_den;
    println!("seed_kappa_below_one_eightieth={seed_upper_ok}");
    if !seed_upper_ok {
        bad += 1;
    }
    // x - x^2/2 = x(1 - x/2) = 2800 * 1958601 / 1960001^2.
    let lower_num = 8 * x_num * 1_958_601u128;
    let lower_den = x_den * x_den;
    // 8 * kappa_lower < 27/80, so the corner (4,4,4) stays under the bound
    // even if kappa were as large as 8x. Use the strict upper 8x.
    let corner_under = 8 * (8 * x_num) * 80 < 27 * x_den;
    println!("corner_under_bound={corner_under}");
    if !corner_under {
        bad += 1;
    }
    // 64 * kappa_lower > 27/80, with kappa_0 = 1/80 and theta = 1/2.
    // (27/40) * theta = 27/80.
    let beat_64 = 64 * lower_num * 80 > 27 * lower_den;
    let beat_32 = 32 * lower_num * 80 > 27 * lower_den;
    println!("outside_8_8_8_beats_bound={beat_64}");
    println!("outside_8_8_4_beats_bound={beat_32}");
    if !beat_64 || !beat_32 {
        bad += 1;
    }
    // (S) at the seed box: the doubled cost is 8 phi(2), and
    // phi(2) = log(1+y) with y = 2 u^2 / (1+u^4) = 3920000 / (1400^4 + 1).
    let y_den = 1400u128.pow(4) + 1;
    let doubled_upper_num = 8 * 3_920_000u128;
    // (29/50) * kappa_lower^2 > 8y.
    let left = 29u128 * lower_num * lower_num * y_den;
    let right = 50u128 * doubled_upper_num * lower_den * lower_den;
    let sharp_ok = left > right;
    println!("seed_sharp_holds={sharp_ok}");
    if !sharp_ok {
        bad += 1;
    }
    bad
}
