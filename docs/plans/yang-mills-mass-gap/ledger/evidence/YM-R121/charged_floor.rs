//! Exact comparisons for the corrected charged-sum floor.
//! Standard library only. Fixed-point bounds use one unit in 10^15.

const SCALE: u128 = 1_000_000_000_000_000;

fn div_ceil(prod: u128, step: u128) -> u128 {
    let mut q = prod / step;
    if prod % step != 0 {
        q += 1;
    }
    q
}

/// Upper bound of exp(numer/denom), scaled by SCALE. Requires numer < denom.
fn exp_ratio_upper(numer: u128, denom: u128, terms: u32) -> u128 {
    assert!(numer < denom);
    let mut term: u128 = SCALE;
    let mut sum: u128 = 0;
    for n in 0..terms {
        sum = sum.checked_add(term).expect("sum");
        let step = denom.checked_mul(u128::from(n) + 1).expect("step");
        let prod = term.checked_mul(numer).expect("term");
        term = div_ceil(prod, step);
    }
    let gap = denom - numer;
    let prod = term.checked_mul(denom).expect("rem");
    sum.checked_add(div_ceil(prod, gap)).expect("sum+rem")
}

/// Lower bound of exp(numer/denom), scaled by SCALE. Requires numer < denom.
fn exp_ratio_lower(numer: u128, denom: u128, terms: u32) -> u128 {
    assert!(numer < denom);
    let mut term: u128 = SCALE;
    let mut sum: u128 = 0;
    for n in 0..terms {
        sum = sum.checked_add(term).expect("sum");
        let step = denom.checked_mul(u128::from(n) + 1).expect("step");
        term = term.checked_mul(numer).expect("term") / step;
    }
    sum
}

/// Upper bound of exp(k) for a small integer k, scaled by SCALE.
/// `crude` must satisfy exp(k) < crude. The tail is at most crude times the next term.
fn exp_int_upper(k: u128, terms: u32, crude: u128) -> u128 {
    let mut term: u128 = SCALE;
    let mut sum: u128 = 0;
    for n in 0..terms {
        sum = sum.checked_add(term).expect("sum");
        let step = u128::from(n) + 1;
        let prod = term.checked_mul(k).expect("term");
        term = div_ceil(prod, step);
    }
    sum.checked_add(crude.checked_mul(term).expect("tail")).expect("sum+tail")
}

fn product_upper(a: u128, b: u128) -> u128 {
    div_ceil(a.checked_mul(b).expect("product"), SCALE)
}

/// Upper bound, in units of SCALE, of exp(integer + numer/denom) * y * (1+y^2),
/// where y = exp(1/m) - 1.
fn floor_left(integer: u128, numer: u128, denom: u128, m: u128, crude: u128) -> u128 {
    let e_int = exp_int_upper(integer, 48, crude);
    let e_frac = exp_ratio_upper(numer, denom, 24);
    let e = product_upper(e_int, e_frac);
    let z = exp_ratio_upper(1, m, 24);
    assert!(z > SCALE);
    let y = z - SCALE;
    let y2 = div_ceil(y.checked_mul(y).expect("y2"), SCALE);
    let one_plus = SCALE.checked_add(y2).expect("1+y2");
    let y_factor = div_ceil(y.checked_mul(one_plus).expect("y factor"), SCALE);
    product_upper(e, y_factor)
}

fn main() {
    let mut failed = false;

    // 1/19 < 2/29, the gate on which 2κ + (29/50)κ^2 ≤ (51/25)κ.
    let ok_gate = 29 < 2 * 19;
    println!("check 1/19 < 2/29: {ok_gate}");
    failed |= !ok_gate;

    // 51/25 < 68/25, so the one-step loss implies the loss in (F).
    let ok_loss = 51 < 68;
    println!("check 51/25 < 68/25: {ok_loss}");
    failed |= !ok_loss;

    // At κ = 1/200, y < 1/199, and (y/2)(1+y^2) < 1/300.
    let s199 = 199u128 * 199;
    let ok_300 = (s199 + 1) * 300 < 398 * s199;
    println!("check (1/199)/2 * (1 + 1/199^2) < 1/300: {ok_300}");
    failed |= !ok_300;

    // exp(68/5000) < 5000/4932 < 51/50.
    let ok_102 = 5000u128 * 50 < 4932 * 51;
    println!("check 5000/4932 < 51/50: {ok_102}");
    failed |= !ok_102;

    // Equality case of 2S = y(1+S^2) at S = 1/10, y = 20/101.
    let ok_eq = 2 * 101 * 100 == 20 * 101 * 10;
    println!("check equality case S=1/10: {ok_eq}");
    failed |= !ok_eq;

    // e^3 < 27 and e^4 < 81 are used as the tail constants. Both follow from e < 3.
    // The series bound itself is in the note. Here only the integers are stored.
    let left_19 = floor_left(3, 1151, 1900, 19, 27);
    let slack_19 = (2 * SCALE).saturating_sub(left_19);
    let ok_19 = slack_19 > SCALE / 1000;
    println!("floor 1/19 left={left_19} slack={slack_19} ok={ok_19}");
    failed |= !ok_19;

    let left_45 = floor_left(4, 2183, 4500, 45, 81);
    let slack_45 = (2 * SCALE).saturating_sub(left_45);
    let ok_45 = slack_45 > SCALE / 1000;
    println!("floor 1/45 left={left_45} slack={slack_45} ok={ok_45}");
    failed |= !ok_45;

    // The 1x1 doubling of the weight-(5,2,2) torus: 45^2/891 = 25/11 > exp(1/19).
    let z_hi = exp_ratio_upper(1, 19, 24);
    let z_lo = exp_ratio_lower(1, 19, 24);
    let ok_z = z_lo < z_hi;
    println!("exp(1/19) lower={z_lo} upper={z_hi} ordered={ok_z}");
    failed |= !ok_z;

    let ok_25 = 45u128 * 45 * 11 == 891 * 25;
    let above = 25 * SCALE > 11 * z_hi;
    println!("check 45^2/891 = 25/11 > exp(1/19): {ok_25} {above}");
    failed |= !ok_25 || !above;

    let above_mid = 891u128 * 891 * SCALE > 544563 * z_hi;
    println!("check 891^2/544563 > exp(1/19): {above_mid}");
    failed |= !above_mid;

    let inside = 544563u128 * 544563 * SCALE < 282515629923 * z_lo;
    println!("check 544563^2/282515629923 < exp(1/19): {inside}");
    failed |= !inside;

    if failed {
        println!("A CHECK FAILED");
    } else {
        println!("ALL CHECKS PASSED");
    }
}
