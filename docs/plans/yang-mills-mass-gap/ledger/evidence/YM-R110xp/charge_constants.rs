//! Second computation of the constants of YM-R110n (Propositions 1, 3 and 4 and the lower ends of
//! the brackets), written from the statements only. Build: rustc -O charge_constants.rs
//!
//! Colors a = 1, 2, 3 have the momenta (m3, m4) = (even, odd), (odd, even), (odd, odd).

const PI: f64 = std::f64::consts::PI;

/// Sum over x of 2 log coth(c|x|/2) for one color; x1 = step*(n + shift)/c in units of pi.
fn color_sum(c: f64, color: usize, step: f64, shift: f64) -> f64 {
    let odd = [(false, true), (true, false), (true, true)][color - 1];
    let reach = (14.0 * c / step) as i64;
    let mut total = 0.0;
    for m3 in -9i64..=9 {
        for m4 in -9i64..=9 {
            if (m3.rem_euclid(2) == 1) != odd.0 || (m4.rem_euclid(2) == 1) != odd.1 {
                continue;
            }
            for n in -reach..=reach {
                let x1 = step * (n as f64 + shift) / c;
                let r = ((m3 * m3 + m4 * m4) as f64 + x1 * x1).sqrt();
                let y = (-c * PI * r).exp();
                total += 2.0 * (y.ln_1p() - (-y).ln_1p());
            }
        }
    }
    total
}

fn main() {
    println!("lower ends -log(rho_c)/c and -log(r_a)/c, before the limit b -> infinity is relaxed");
    println!("c     charge 1   charge 2   charge 3   charge 0   largest entry of kappa^E_k");
    for c in [3.0f64, 5.0, 7.0, 15.0, 31.0, 101.0] {
        let kappa: Vec<f64> = (1..=3).map(|a| color_sum(c, a, 1.0, 0.0)).collect();
        let all: f64 = kappa.iter().sum();
        let q = 2.4 * all;
        // kappa^E_k: colors flipped by u_k = 1, e2, e1, e3
        let flipped = [vec![], vec![1usize, 3], vec![2, 3], vec![1, 2]];
        let mut p_star: f64 = 0.0;
        for set in &flipped {
            let value: f64 = (1..=3)
                .map(|a| color_sum(c, a, 2.0, if set.contains(&a) { 0.5 } else { 0.0 }))
                .sum();
            p_star = p_star.max(value);
        }
        let u: Vec<f64> = kappa.iter().map(|k| k / 2.0).collect();
        let w = (1.0 + (0.54 * all).powi(2)).sqrt();
        // expm1 forms keep the small differences
        let w1 = (0.5 * (0.54 * all).powi(2).ln_1p()).exp_m1();
        let ch: Vec<f64> = u.iter().map(|x| x.cosh()).collect();
        let sh: Vec<f64> = u.iter().map(|x| x.sinh()).collect();
        let cosh_minus = |x: f64| 2.0 * (x / 2.0).sinh().powi(2);
        let logs: f64 = u.iter().map(|x| cosh_minus(*x).ln_1p()).sum();
        let neutral = w1 + w * (logs.exp_m1() + sh[0] * sh[1] * sh[2]);
        let single = |a: usize| {
            let (b, d) = ((a + 1) % 3, (a + 2) % 3);
            w * (sh[a] * ch[b] * ch[d] + ch[a] * sh[b] * sh[d])
        };
        let rho = (2.0 * q * q).max(10.0 * neutral);
        let q_star = q.max(2.0 * p_star);
        let rate = |r: f64| -r.ln() / c;
        let r: Vec<f64> = (0..3).map(|a| (4.0 * q_star * q_star).max(5.0 * single(a))).collect();
        println!("{:<5} {:.3}      {:.3}      {:.3}      {:.3}      {:.2e}", c, rate(r[0]), rate(r[1]), rate(r[2]), rate(rho), p_star);
    }
    println!("limits {:.3}      {:.3}      {:.3}      {:.3}", PI, PI, 2f64.sqrt() * PI, 2.0 * PI);

    // The two recursions with the constants of the proofs, at the largest allowed arguments.
    // Largest ratio of the new bound to the claimed one over a grid of admissible (Q, rho).
    let mut worst_neutral: f64 = 0.0;
    let mut worst_charged: f64 = 0.0;
    for i in 1..=400 {
        let r = 0.1 * i as f64 / 400.0;
        let q = r / 2.0;
        let kappa_i = q.sqrt() * 5.0 / 12.0;
        let s = 0.54 * kappa_i;
        let p = 0.58 * kappa_i * kappa_i;
        let next = 0.54 * 0.58 * kappa_i * kappa_i;
        let right = (1.0 + 0.2 * r + s * s) * (p / 2.0).exp() * (1.0 + next).sqrt() - 1.0;
        worst_neutral = worst_neutral.max(right * right / (r * r / 10.0));
        let q = r / 4.0;
        let kappa_i = q.sqrt() * 5.0 / 12.0;
        let s = 0.54 * kappa_i;
        let p = 0.58 * kappa_i * kappa_i;
        let next = 0.54 * 0.58 * kappa_i * kappa_i;
        let eta = 0.1 * q;
        let right = (0.4 * r + 0.5 * s * s + eta * (1.0 + s) * (1.0 + s)) * (p / 2.0).exp() * (1.0 + next).sqrt();
        worst_charged = worst_charged.max(right * right / (r * r / 5.0));
    }
    println!("\nrecursion: worst ratio new/claimed: neutral {:.3}, charged {:.3} (must be <= 1)", worst_neutral, worst_charged);
}
