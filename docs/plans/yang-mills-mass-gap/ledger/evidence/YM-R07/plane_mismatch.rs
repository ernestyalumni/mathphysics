// Hostile check of the prefactor comparison in the YM-R07 note.
// The constant c is the lower bound stated for c(kappa) on (0, 1/19]
// in YM-R107b. This file does not recompute c(kappa).
//
// On the plane of area |B_m| = 2 * 4^m * n^2, saturating
// 1 - r = 2 exp(-c * 4^m) makes N equal 2 exp(-c * R * T / (2 n^2)).
// The same 1 - r, inserted with area fraction R*T/L^2 on the square
// torus of side L = 2^(m+1) n, makes N equal 2 exp(-c * R * T / (4 n^2)),
// which is larger than 2 exp(-c * R * T / (2 n^2)).

fn main() {
    let mut failed = false;
    let cs = [3.57_f64, 4.47_f64];
    let cases = [(0_i32, 1_i32, 1_i32, 1_i32), (2, 3, 2, 4), (1, 2, 3, 1)];

    for &c in &cs {
        let cap = 2.0 * (-c).exp();
        println!("c={:.2} two_exp_neg_c={:.12e} below_one={}", c, cap, cap < 1.0);
        if !(cap < 1.0) {
            failed = true;
        }
        for &(m, n, rside, tside) in &cases {
            let four_m = 4.0_f64.powi(m);
            let n2 = (n as f64) * (n as f64);
            let area_b = 2.0 * four_m * n2;
            let l = 2.0_f64.powi(m + 1) * (n as f64);
            let area_l = l * l;
            let alpha = c * four_m;
            let one_minus_r = 2.0 * (-alpha).exp();
            let rt = (rside as f64) * (tside as f64);
            if rt > area_b {
                println!("skip m={m} n={n} R={rside} T={tside}: loop larger than |B_m|");
                continue;
            }
            let f_b = rt / area_b;
            let f_l = rt / area_l;
            let n_b = 2.0 * (one_minus_r / 2.0).powf(f_b);
            let k_b = one_minus_r.powf(f_b);
            let n_l = 2.0 * (one_minus_r / 2.0).powf(f_l);
            let claimed = 2.0 * (-c * rt / (2.0 * n2)).exp();
            let half_exp = 2.0 * (-c * rt / (4.0 * n2)).exp();
            let n_over_k = n_b / k_b;
            let predicted_ratio = 2.0_f64.powf(1.0 - f_b);
            println!(
                "c={c:.2} m={m} n={n} R={rside} T={tside} area_b={area_b:.1} area_l={area_l:.1} f_b={f_b:.6} N_b={n_b:.12e} claimed={claimed:.12e} N_l={n_l:.12e} half={half_exp:.12e}"
            );
            if (n_b - claimed).abs() > 1e-9 * claimed {
                failed = true;
            }
            if (n_l - half_exp).abs() > 1e-9 * half_exp {
                failed = true;
            }
            if n_l <= claimed * (1.0 + 1e-9) {
                failed = true;
            }
            if k_b > 2.0_f64.powf(f_b) * (-c * rt / (2.0 * n2)).exp() * (1.0 + 1e-9) {
                failed = true;
            }
            if (n_over_k - predicted_ratio).abs() > 1e-9 * predicted_ratio {
                failed = true;
            }
        }
        // f > 1 is outside the loop fraction. The factor 2^f then exceeds 2.
        let f_big = 1.5_f64;
        let alpha0 = c;
        let one_minus = 2.0 * (-alpha0).exp();
        let k_big = one_minus.powf(f_big);
        let two_times = 2.0 * (-c * f_big).exp();
        println!("f_above_one c={c:.2} K={k_big:.12e} two_exp={two_times:.12e}");
        if k_big <= two_times {
            failed = true;
        }
    }

    // Dropping the item-2 bound: 1-r = 1/2 on |B_0| = 2, n = 1, R = T = 1, c = 3.57.
    let c = 3.57_f64;
    let one_minus_r = 0.5_f64;
    let n_free = 2.0 * (one_minus_r / 2.0).powf(0.5);
    let claimed = 2.0 * (-c / 2.0).exp();
    println!("dropped_hypothesis N={n_free:.12e} claimed={claimed:.12e}");
    if n_free <= claimed {
        failed = true;
    }

    // (A1.4) rearranges to a lower bound. A value above that floor and above
    // an area-law ceiling shows the floor is not an upper bound of the K, N type.
    let w11 = 0.5_f64;
    let ij = 4.0_f64;
    let floor = w11.powf(ij);
    let w = 0.9_f64;
    let area_ceiling = (-ij).exp();
    println!("A14_floor={floor:.12e} sample={w:.3} area_ceiling={area_ceiling:.12e}");
    if w < floor || w <= area_ceiling {
        failed = true;
    }
    if w11 > w.powf(1.0 / ij) {
        failed = true;
    }

    // (A1.6) to (A1.7): (2 G^{1/2})^{2/L_t} = (4 G)^{1/L_t}.
    let gs = [1e-6_f64, 0.25, 1.0, 2.0];
    let lts = [2.0_f64, 4.0, 8.0, 16.0];
    for &g in &gs {
        for &lt in &lts {
            let from_a16 = (2.0 * g.sqrt()).powf(2.0 / lt);
            let from_a17 = (4.0 * g).powf(1.0 / lt);
            if (from_a16 - from_a17).abs() > 1e-9 * from_a17.max(1.0) {
                failed = true;
            }
        }
    }
    println!("factor_identity_checked=true");

    if failed {
        println!("A CHECK FAILED");
    } else {
        println!("ALL CHECKS PASSED");
    }
}
