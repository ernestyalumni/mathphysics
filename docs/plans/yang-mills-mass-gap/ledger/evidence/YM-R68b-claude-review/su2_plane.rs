// SU(2) character coefficients of k_beta(g) = exp(beta chi_{1/2}(g)/2) and the decoupled-plane
// purity of YM-R68b, by two independent numerical methods (floating point, not exact):
//   (1) Weyl integration: a_j = (2/(pi d_j)) int_0^pi sin(t) sin(d_j t) e^{beta cos t} dt,
//   (2) Bessel series:    a_j = 2 I_{d_j}(beta)/beta.
// Checks the sum rule sum_j d_j^2 a_j = e^beta, the bound a_j <= a_0, and computes the
// stack cost of the pair B = (6,12,12,12), D = (12,12,12,12): 144 planes of A = 72 and 144 fine faces.
//
// Build and run (standard library only):
//   rustc --edition=2021 -C opt-level=2 su2_plane.rs -o <private>/su2_plane

use std::f64::consts::PI;

/// ln I_n(beta) by the power series, summed in scaled form.
fn ln_bessel_i(n: usize, beta: f64) -> f64 {
    let h = beta / 2.0;
    let ln_first = n as f64 * h.ln() - (1..=n).map(|k| (k as f64).ln()).sum::<f64>();
    let mut term = 1.0f64; // relative to the k = 0 term
    let mut sum = 1.0f64;
    let mut ln_scale = 0.0f64;
    let mut k = 0usize;
    loop {
        term *= h * h / (((k + 1) * (k + 1 + n)) as f64);
        sum += term;
        k += 1;
        if term < 1e-18 * sum && k as f64 > h {
            break;
        }
        if sum > 1e200 {
            sum *= 1e-200;
            term *= 1e-200;
            ln_scale += 200.0 * 10f64.ln();
        }
    }
    ln_first + ln_scale + sum.ln()
}

/// ratio a_j / a_0 = I_n / I_1 by quadrature (Simpson), scaled by e^{-beta}.
fn ratio_quadrature(n: usize, beta: f64) -> f64 {
    let m = 400_000usize; // even
    let f = |t: f64, n: usize| t.sin() * ((n as f64) * t).sin() * (beta * (t.cos() - 1.0)).exp();
    let simpson = |n: usize| {
        let h = PI / m as f64;
        let mut s = f(0.0, n) + f(PI, n);
        for i in 1..m {
            let w = if i % 2 == 1 { 4.0 } else { 2.0 };
            s += w * f(i as f64 * h, n);
        }
        s * h / 3.0
    };
    // a_j proportional to (1/n) * integral; a_0 has n = 1
    (simpson(n) / n as f64) / simpson(1)
}

fn ratios(beta: f64, jmax: usize) -> Vec<f64> {
    let l1 = ln_bessel_i(1, beta);
    (1..=jmax).map(|n| (ln_bessel_i(n, beta) - l1).exp()).collect()
}

/// -log of the plane purity Z_{2A}/Z_A^2 with Z_A = sum_j a_j^A (a_0 factors cancel).
fn plane_cost(r: &[f64], area: usize) -> f64 {
    // r[0] = 1; write Z_A = 1 + e1, Z_2A = 1 + e2 and use ln_1p to avoid cancellation
    let e1: f64 = r[1..].iter().map(|x| x.powi(area as i32)).sum();
    let e2: f64 = r[1..].iter().map(|x| x.powi(2 * area as i32)).sum();
    2.0 * e1.ln_1p() - e2.ln_1p()
}

fn main() {
    // 1. sum rule and two-method agreement
    for beta in [0.5f64, 2.5, 10.0, 40.0] {
        let nmax = (beta as usize) * 4 + 60;
        let lnsum = {
            // sum n^2 a_n = sum n^2 2 I_n / beta, relative to e^beta
            let s: f64 = (1..=nmax).map(|n| ((n * n) as f64) * 2.0 / beta * (ln_bessel_i(n, beta) - beta).exp()).sum();
            s
        };
        let r = ratios(beta, 4);
        let q: Vec<f64> = (1..=4).map(|n| ratio_quadrature(n, beta)).collect();
        let worst = r.iter().zip(&q).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
        println!("beta {beta:5.1}: sum d^2 a / e^beta = {lnsum:.15}; a_j/a_0 (j=0,1/2,1,3/2) series {:?}; max |series - quadrature| = {worst:.2e}",
                 r.iter().map(|x| format!("{x:.12}")).collect::<Vec<_>>());
        assert!((lnsum - 1.0).abs() < 1e-12);
        assert!(worst < 1e-10);
        assert!(r.windows(2).all(|w| w[1] <= w[0]) && r[0] <= 1.0 + 1e-15);
    }
    // 2. stack of 144 planes, A = 72 on B and 144 on D
    let cost = |beta: f64| {
        let r = ratios(beta, (8.0 * beta.sqrt()) as usize + 40);
        assert!(r[r.len() - 1].powi(72) < 1e-30, "truncation of the j sum");
        (r[1], 144.0 * plane_cost(&r, 72))
    };
    for beta in [2.0f64, 2.5, 3.0, 5.0, 8.0, 10.0, 12.0, 15.0, 20.0, 50.0, 100.0, 200.0] {
        let (r1, k) = cost(beta);
        println!("beta {beta:6.1}: a_(1/2)/a_0 = {r1:.10}, (a_(1/2)/a_0)^72 = {:.6e}, stack kappa = {k:.6e}", r1.powi(72));
    }
    // 3. thresholds by bisection
    let bisect = |f: &dyn Fn(f64) -> f64, mut lo: f64, mut hi: f64| {
        for _ in 0..80 {
            let mid = 0.5 * (lo + hi);
            if f(mid) > 0.0 { hi = mid } else { lo = mid }
        }
        0.5 * (lo + hi)
    };
    let b45 = bisect(&|b| cost(b).1 - 1.0 / 45.0, 2.0, 50.0);
    let bhalf = bisect(&|b| cost(b).0.powi(72) - 0.5, 2.0, 600.0);
    let b32 = bisect(&|b| cost(b).1 / 144.0 - (1.5f64).ln(), 2.0, 600.0);
    println!("stack kappa = 1/45 at beta = {b45:.6}");
    println!("(a_(1/2)/a_0)^72 = 1/2 at beta = {bhalf:.6}; single-plane cost = log(3/2) at beta = {b32:.6}");
}
