//! Second computation of the constants of YM-R110t (Propositions 2, 3 and 9, and the table of
//! Section 1), written from the statements only. Build: rustc -O continuum_constants.rs
//!
//! Table: Q_c = -(12/5) log(2 exp(-kappa_c) - 1), kappa_c = sum over x of 2 log coth(c|x|/2),
//! x = pi (m2/c, m3, m4), (m3, m4) not both even.

fn kappa(c: f64) -> f64 {
    let pi = std::f64::consts::PI;
    let mut total = 0.0;
    for m3 in -8i64..=8 {
        for m4 in -8i64..=8 {
            if m3 % 2 == 0 && m4 % 2 == 0 {
                continue;
            }
            let r2 = (m3 * m3 + m4 * m4) as f64;
            let reach = (12.0 * c) as i64;
            for m2 in -reach..=reach {
                let m = m2 as f64 / c;
                let y = (-c * pi * (r2 + m * m).sqrt()).exp();
                // 2 log((1+y)/(1-y))
                total += 2.0 * (y.ln_1p() - (-y).ln_1p());
            }
        }
    }
    total
}

/// Trace excess s for K copies from the excess s0 of one copy.
fn copies(k_times_s0: f64) -> f64 {
    k_times_s0.exp_m1()
}

fn main() {
    println!("c      K       Q_c          -log(Q_c)/c   3 K Q_c");
    for c in [3.0f64, 5.0, 7.0, 15.0, 31.0, 101.0] {
        let kappa_c = kappa(c);
        // 2 exp(-kappa) - 1 = 1 + 2 expm1(-kappa)
        let q = -2.4 * (2.0 * (-kappa_c).exp_m1()).ln_1p();
        let k = 4.0 * c * c;
        println!("{:<6} {:<7} {:.3e}    {:.3}         {:.2e}", c, k, q, -q.ln() / c, 3.0 * k * q);
    }

    // Proposition 2. Lemma 2 of the text: s/(1+s) <= .502 p for p <= 1/9.
    let s_of = |p: f64| 0.502 * p / (1.0 - 0.502 * p);
    let slope = s_of(1.0 / 9.0) * 9.0;
    println!("\nLemma 2: s <= {:.4} p for p <= 1/9 (text .54)", slope);
    let k0 = 1.0 / 19.0;
    let grow = 2.0 + 2.0 * 0.54 * 0.54 * k0;
    println!("p_1(M,y) <= {:.4} kappa_i (text 2.031), at most {:.4} < 1/9 = {:.4}", grow, grow * k0, 1.0 / 9.0);
    let any = 0.54 * grow * 5.0 / 12.0;
    let square = 0.54 * 5.0 / 12.0;
    println!("s(M;y) <= {:.4} Q^(2^i) (text .46); s(M;2M) <= {:.4} Q^(2^i) (text .2251)", any, square);

    // Proposition 3. u = K Q^(2^i) <= 1/10, all bounds are increasing in u after division by u.
    let u = 0.1;
    let s1 = copies(any * u) / u;
    let s2 = copies(square * u) / u;
    let two = |s: f64| 2.0 * s + 2.0 * s * s * u;
    let four = |s: f64| s + s * s * u + s * s * s * u * u + s * s * s * s * u * u * u;
    let ratio = 12.0 / 95.0;
    let sum = (four(s1) + four(s2)) / (1.0 - ratio);
    println!("\nProposition 3 (u = .1): sigma = {:.4} u and {:.4} u", s1, s2);
    println!("steps {:.4} + {:.4} + {:.4} = {:.4} (text .98 + .47 + .83 = 2.28, claimed 3)", two(s1), two(s2), sum, two(s1) + two(s2) + sum);

    // Proposition 9. c0 = kappa_i <= 1/100, c_{n+1} = 2 c_n + .58 c_n^2.
    let mut worst_c3: f64 = 0.0;
    let mut worst_next: f64 = 0.0;
    let mut worst_volume: f64 = 0.0;
    let mut worst_gap: f64 = 0.0;
    let mut kap = 0.01;
    for _ in 0..60 {
        let mut c = [kap, 0.0, 0.0, 0.0];
        for n in 0..3 {
            c[n + 1] = 2.0 * c[n] + 0.58 * c[n] * c[n];
        }
        worst_c3 = worst_c3.max(c[3] / kap);
        worst_next = worst_next.max(0.58 * c[3] * c[3] / (kap * kap));
        worst_gap = worst_gap.max(0.54 * c[3] / (40.0 * kap));
        // volume error from the scale i on, for a sequence that starts at kap
        let mut x = kap;
        let mut total = 0.0;
        for _ in 0..12 {
            let mut d = x;
            for _ in 0..4 {
                let sigma = 0.54 * d;
                total += sigma / (1.0 - sigma);
                d = 2.0 * d + 0.58 * d * d;
            }
            x = 40.0 * x * x;
        }
        worst_volume = worst_volume.max(total / kap);
        kap *= 0.8;
    }
    println!("\nProposition 9 (kappa <= .01): c_3 <= {:.3} kappa_i (text 8.2), {:.4} < 1/9", worst_c3, worst_c3 * 0.01);
    println!("next kappa <= {:.2} kappa_i^2 (text 40); volume error {:.2} kappa_i (text 15); gap factor {:.3} (must be <= 1)", worst_next, worst_volume, worst_gap);
}
