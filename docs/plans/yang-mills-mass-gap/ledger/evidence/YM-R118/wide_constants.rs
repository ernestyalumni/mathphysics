// wide_constants.rs — the arithmetic behind the hypotheses of YMR118.wide_induction for the
// scales n_k = 2^(k+3) t and w_k = 2^(2k+5) t of YM-R118, under the seed kappa(t) <= 1/80
// (theta = 40 kappa_0 <= 1/2). Everything is computed in base-2 logarithms.
//
// Build and run:  rustc -O wide_constants.rs -o wide_constants && ./wide_constants
//
// The three cost conditions, with (star) the bound of Lemma 2 of YM-R112,
//     p1(n, 2n, l3, l4) <= max(1, l3/n - 1) max(1, l4/n - 1) theta^(n/t) / 40,
// and (S) the sharp estimate (cost <= 1/9 implies cost after doubling <= (29/50) cost^2):
//
//  (C1) p1(n_k, 2 n_k, a, b) <= (2^(k+3) - 1)^2 theta^(2^(k+3)) / 40      for a, b in {w_k, 2 w_k};
//  (C2) p3(n_{k+1}, 2 n_{k+1}, w_k, b), b in {w_k, 2 w_k}: by symmetry the cost of the first side
//       of (w_k, 2N, N, b), N = n_{k+1}; at first side N (star) gives
//       e0 = (2^(k+2) - 1) theta^(2^(k+4)) / 40, and k+1 doublings by (S) give
//       (50/29) ((29/50) e0)^(2^(k+1));
//  (C3) p4(n_{k+1}, 2 n_{k+1}, a, w_k), a in {4 w_k, 8 w_k}: the same with
//       e0 = (2^(k+4) - 1) theta^(2^(k+4)) / 40.
//
//  (C4) (used only for the statement about all wider tori) p3(n_k, 2 n_k, w_k, b), b in
//       {w_k, 2 w_k}: the cost of the first side of (w_k, 2 n_k, n_k, b); at first side n_k (star)
//       gives e0 = (2^(k+3) - 1) theta^(2^(k+3)) / 40, and k+2 doublings give
//       (50/29) ((29/50) e0)^(2^(k+2)).
//
// Required: (C1) <= 1/200, and (C2), (C3), (C4) <= R_k^2 with R_k = (1/3) 100^(-4^k).

fn main() {
    let mut ok = true;
    let log2 = |x: f64| x.ln() / std::f64::consts::LN_2;

    println!("# constants taken from the tube theorem (YM-R107b) at cost kappa <= 1/200");
    let kappa = 1.0f64 / 200.0;
    let y = kappa.exp() - 1.0;
    let base = 0.5 * y * (1.0 + y * y);
    println!("(y/2)(1+y^2) at kappa = 1/200: {:.9}  <= 1/300 = {:.9}: {}", base, 1.0 / 300.0, base <= 1.0 / 300.0);
    ok &= base <= 1.0 / 300.0;
    let fac = (68.0f64 / 25.0 * kappa).exp();
    println!("exp((68/25)/200) = {:.9}  <= 102/100: {}", fac, fac <= 1.02);
    ok &= fac <= 1.02;
    let at = 2.0 * (0.01f64).atanh() / 0.01;
    println!("2 artanh(rho)/rho at rho = 1/100: {:.9}  <= 201/100: {}", at, at <= 2.01);
    ok &= at <= 2.01;
    let ex = (100.0f64).ln() / 128.0;
    println!("log(100)/128 = {:.9}  >= 1/28 = {:.9}: {}", ex, 1.0 / 28.0, ex >= 1.0 / 28.0);
    ok &= ex >= 1.0 / 28.0;

    for &theta in [0.5f64, 0.25, 0.05].iter() {
        let lt = log2(theta); // negative
        println!();
        println!("# theta = {}", theta);
        println!("# k  log2(C1)  [need <= {:.4}]   e0(C2)  log2(C2)   e0(C3)  log2(C3)   log2(R_k^2)   margins C2, C3 (bits)   log2(C4)", log2(1.0 / 200.0));
        for k in 0..=12u32 {
            let kf = k as f64;
            let two_k = 2f64.powf(kf);
            let four_k = 4f64.powf(kf);
            // (C1)
            let c1 = 2.0 * log2(8.0 * two_k - 1.0) + 8.0 * two_k * lt - log2(40.0);
            // (C2)
            let e0_2 = log2(4.0 * two_k - 1.0) + 16.0 * two_k * lt - log2(40.0);
            let c2 = log2(50.0 / 29.0) + 2.0 * two_k * (log2(29.0 / 50.0) + e0_2);
            // (C3)
            let e0_3 = log2(16.0 * two_k - 1.0) + 16.0 * two_k * lt - log2(40.0);
            let c3 = log2(50.0 / 29.0) + 2.0 * two_k * (log2(29.0 / 50.0) + e0_3);
            // (C4)
            let e0_4 = log2(8.0 * two_k - 1.0) + 8.0 * two_k * lt - log2(40.0);
            let c4 = log2(50.0 / 29.0) + 4.0 * two_k * (log2(29.0 / 50.0) + e0_4);
            // R_k^2
            let r2 = -2.0 * four_k * log2(100.0) - 2.0 * log2(3.0);
            let good = c1 <= log2(1.0 / 200.0)
                && e0_2 <= log2(1.0 / 9.0)
                && e0_3 <= log2(1.0 / 9.0)
                && e0_4 <= log2(1.0 / 9.0)
                && c2 <= r2
                && c3 <= r2
                && c4 <= r2;
            ok &= good;
            println!(
                "{:>2}  {:>14.3}  {:>12.3} {:>16.3}  {:>12.3} {:>16.3}  {:>16.3}  {:>14.3} {:>14.3}  C4 {:>16.3}  {}",
                k, c1, e0_2, c2, e0_3, c3, r2, r2 - c2, r2 - c3, c4, if good { "ok" } else { "FAIL" }
            );
        }
    }
    println!();
    if ok {
        println!("ALL CONDITIONS HOLD for k = 0..12 at the three values of theta");
    } else {
        println!("SOME CONDITION FAILS");
    }
}
