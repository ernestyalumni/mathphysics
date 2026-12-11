// purity_bounds.rs — evidence for the review YM-R115r.
//
// Build and run:  rustc -O purity_bounds.rs -o purity_bounds && ./purity_bounds
//
// (1) The short-side cost in terms of the excited-state sum. For a transfer operator with energies
//     E_0 < E_1 <= E_2 <= ... above the vacuum, s_t = sum_{i>=1} exp(-t (E_i - E_0)) and
//     kappa(n) = 2 log(1 + s_n) - log(1 + s_{2n}). Since 0 <= s_{2n} <= s_n^2,
//         log(1 + s_n) <= kappa(n) <= 2 log(1 + s_n)   whenever s_n <= 1.
//     Checked on random finite spectra (several shapes of spectrum, up to 2,000 levels).
//
// (2) Free fields on the lattice torus (2n)^3, Euclidean time n, Gaussian transfer matrices. A mode of
//     lattice energy w has single-mode spectrum exp(-w m), m = 0, 1, ..., and contributes
//     2 log Z(n) - log Z(2n) = -log tanh(n w / 2) to the cost. So
//         kappa(n) = g * sum_k -log tanh(n w_k / 2),  cosh w_k = 1 + mu^2/2 + sum_j (1 - cos k_j),
//     with k = pi m / n, m in Z_{2n}^3. g = 2 polarizations and mu = 0, without k = 0, for free photons
//     (the non-compact part of the Coulomb phase of U(1)); g = 1 and mass mu > 0, with k = 0, for one
//     species of free massive boson (a crude model of a glueball gas).

fn lcg(state: &mut u64) -> f64 {
    *state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
    ((*state >> 11) as f64) / ((1u64 << 53) as f64)
}

fn kappa_from_levels(gaps: &[f64], n: f64) -> (f64, f64, f64) {
    let sn: f64 = gaps.iter().map(|e| (-n * e).exp()).sum();
    let s2n: f64 = gaps.iter().map(|e| (-2.0 * n * e).exp()).sum();
    (sn, s2n, 2.0 * (1.0 + sn).ln() - (1.0 + s2n).ln())
}

fn free_field_kappa(n: usize, mu: f64, g: f64, skip_zero: bool) -> f64 {
    let l = 2 * n;
    let mut total = 0.0;
    for m1 in 0..l {
        for m2 in 0..l {
            for m3 in 0..l {
                if skip_zero && m1 == 0 && m2 == 0 && m3 == 0 {
                    continue;
                }
                let k = |m: usize| std::f64::consts::PI * m as f64 / n as f64;
                let c = 1.0 + 0.5 * mu * mu + (1.0 - k(m1).cos()) + (1.0 - k(m2).cos()) + (1.0 - k(m3).cos());
                let w = c.acosh();
                let x = (0.5 * n as f64 * w).tanh();
                total += -x.ln();
            }
        }
    }
    g * total
}

fn main() {
    // (1)
    let mut st = 0x5eed_115u64;
    let mut checked = 0usize;
    let mut fails = 0usize;
    let mut worst_lo = f64::INFINITY;
    let mut worst_hi = f64::INFINITY;
    for trial in 0..20000 {
        let count = 1 + (lcg(&mut st) * 2000.0) as usize;
        let shape = trial % 4;
        let gaps: Vec<f64> = (0..count)
            .map(|i| match shape {
                0 => 0.05 + 3.0 * lcg(&mut st),                 // uniform band above a gap
                1 => 0.5 + (i as f64).powf(0.3) * lcg(&mut st), // slowly growing density of states
                2 => -(lcg(&mut st).max(1e-300)).ln(),           // exponential, many small gaps
                _ => 1.0 + 0.001 * i as f64,                      // a dense ladder above a gap of 1
            })
            .collect();
        let n = 0.5 + 10.0 * lcg(&mut st);
        let (sn, s2n, kappa) = kappa_from_levels(&gaps, n);
        if !(s2n <= sn * sn * (1.0 + 1e-12) + 1e-300) {
            fails += 1;
        }
        if sn <= 1.0 {
            checked += 1;
            let lo = (1.0 + sn).ln();
            let hi = 2.0 * (1.0 + sn).ln();
            worst_lo = worst_lo.min(kappa - lo);
            worst_hi = worst_hi.min(hi - kappa);
            if kappa < lo - 1e-14 || kappa > hi + 1e-14 {
                fails += 1;
            }
        }
    }
    println!("(1) random spectra: {} cases with s_n <= 1; smallest kappa - log(1+s_n) = {:.3e}; smallest 2 log(1+s_n) - kappa = {:.3e}; failures {}", checked, worst_lo, worst_hi, fails);
    println!("    thresholds: kappa_0 = 1/80 needs s_n <= {:.6} (necessary) and is implied by s_n <= {:.6} (sufficient); kappa_0 = 1/45: {:.6} and {:.6}",
        (1.0f64 / 80.0).exp() - 1.0, (1.0f64 / 160.0).exp() - 1.0, (1.0f64 / 45.0).exp() - 1.0, (1.0f64 / 90.0).exp() - 1.0);

    // (2) free photons
    println!();
    println!("(2a) free photons (two polarizations, no zero mode) on (2n)^3 x n: kappa(n)");
    for &n in [1usize, 2, 3, 4, 6, 8, 12, 16, 24].iter() {
        println!("     n = {:2}: kappa = {:.6}", n, free_field_kappa(n, 0.0, 2.0, true));
    }
    // (2b) one species of free massive boson, at n = 16 (close to the continuum dispersion)
    println!();
    println!("(2b) one free massive boson (one polarization, zero mode included), n = 16: kappa against m n");
    let n = 16usize;
    let mut cross80 = f64::NAN;
    let mut cross45 = f64::NAN;
    let mut prev: Option<(f64, f64)> = None;
    let mut mn = 1.0f64;
    while mn <= 12.0 + 1e-9 {
        let mu_lat = 2.0 * (0.5 * mn / n as f64).sinh(); // lattice mass with cosh w(0) = 1 + mu^2/2 and w(0) = mn/n
        let k = free_field_kappa(n, mu_lat, 1.0, false);
        if (mn * 4.0).round() as i64 % 2 == 0 {
            println!("     m n = {:5.2}: kappa = {:.6}", mn, k);
        }
        if let Some((pm, pk)) = prev {
            if pk > 1.0 / 80.0 && k <= 1.0 / 80.0 {
                cross80 = pm + (mn - pm) * (pk - 1.0 / 80.0) / (pk - k);
            }
            if pk > 1.0 / 45.0 && k <= 1.0 / 45.0 {
                cross45 = pm + (mn - pm) * (pk - 1.0 / 45.0) / (pk - k);
            }
        }
        prev = Some((mn, k));
        mn += 0.25;
    }
    println!("     kappa = 1/45 at m n = {:.3}; kappa = 1/80 at m n = {:.3}", cross45, cross80);
    println!();
    println!("{}", if fails == 0 { "ALL CHECKS PASSED" } else { "SOME CHECK FAILED" });
}
