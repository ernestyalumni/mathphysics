//! CC-X2: the averaged two-slice comparison R552bp (1) and the single-slice resampling gap for the
//! two-state semigroup that violates the weak three-step angle of R552bs.
//!
//! Registered in docs/plans/yang-mills-mass-gap/notes/YM-R552cc-opus-review.md before running.
//! Standard library only, f64.

fn pt(z: f64, p: f64, k: i32, i: usize, j: usize) -> f64 {
    let zk = z.powi(k);
    let pj = if j == 1 { p } else { 1.0 - p };
    (if i == j { zk } else { 0.0 }) + (1.0 - zk) * pj
}

/// max over the early cut b of D_2/D_1 - (1 + z^2) for f = 1{X_t = 1}, with return arc of length back
fn averaged_excess(z: f64, p: f64, t: i32, back: i32) -> f64 {
    let mut worst = f64::NEG_INFINITY;
    for b in 0..2 {
        let d = |j: i32| -> f64 {
            // E[Var(1{X_t=1} | b, X_{t-j}) | b], unnormalized by the ring mass at b
            let mut s = 0.0;
            for x in 0..2 {
                let one = pt(z, p, j, x, 1) * pt(z, p, back, 1, b);
                let zero = pt(z, p, j, x, 0) * pt(z, p, back, 0, b);
                s += pt(z, p, t - j, b, x) * one * zero / (one + zero);
            }
            s
        };
        worst = worst.max(d(2) / d(1) - 1.0 - z * z);
    }
    worst
}

/// weak defect of the three-step bridge at pins (1,1), averaged with the ring weight
fn pinned_defect(z: f64, p: f64, m: i32, rho: f64) -> f64 {
    let c = z * (z + (1.0 - z) * p) / ((1.0 + z) * (z * z + (1.0 - z * z) * p));
    let k = pt(z, p, 1, 1, 1) * pt(z, p, 2, 1, 1) / pt(z, p, 3, 1, 1);
    let w = p * pt(z, p, 3, 1, 1) * pt(z, p, m - 3, 1, 1) / (p * (1.0 + z.powi(m)));
    w * 4.0 * k * (1.0 - k) * (c - rho)
}

/// smallest nonzero eigenvalue of sum_i (1 - P_i) on the ring of m sites, by power iteration
fn glauber_gap(z: f64, p: f64, m: usize) -> f64 {
    let n = 1usize << m;
    let bit = |s: usize, i: usize| (s >> (i % m)) & 1;
    let mut w = vec![0.0; n];
    for (s, wi) in w.iter_mut().enumerate() {
        let mut x = 1.0;
        for i in 0..m {
            x *= pt(z, p, 1, bit(s, i), bit(s, i + 1));
        }
        *wi = x;
    }
    let tot: f64 = w.iter().sum();
    for x in w.iter_mut() {
        *x /= tot;
    }
    let mut f: Vec<f64> = (0..n).map(|s| (0..m).map(|i| bit(s, i) as f64 * (1.0 + 0.01 * i as f64)).sum::<f64>() + 1e-3 * ((s * 7919) % 101) as f64).collect();
    let mut lam = 0.0;
    for _ in 0..20000 {
        let mean: f64 = (0..n).map(|s| w[s] * f[s]).sum();
        for x in f.iter_mut() {
            *x -= mean;
        }
        let nr = (0..n).map(|s| w[s] * f[s] * f[s]).sum::<f64>().sqrt();
        for x in f.iter_mut() {
            *x /= nr;
        }
        // g = (sum_i P_i) f, which has top eigenvalue m - gap on centered functions
        let mut g = vec![0.0; n];
        for i in 0..m {
            for s in 0..n {
                let o = s ^ (1 << i);
                g[s] += (w[s] * f[s] + w[o] * f[o]) / (w[s] + w[o]);
            }
        }
        let new: f64 = (0..n).map(|s| w[s] * f[s] * g[s]).sum();
        f = g;
        if (new - lam).abs() < 1e-13 {
            lam = new;
            break;
        }
        lam = new;
    }
    m as f64 - lam
}

fn main() {
    let mut ok = true;
    for (z, p) in [(0.5f64, 0.125f64), (0.25, 1.0 / 64.0)] {
        println!("z={z} p={p} gap*h={:.6}", -z.ln());
        let mut prev = f64::INFINITY;
        for t in [3, 5, 8, 12, 18] {
            let e = averaged_excess(z, p, t, t);
            println!("  t=back={t}: max_b D2/D1-(1+z^2)={e:.3e}   mean weak defect(rho=0.49) at m=2t: {:.3e}", pinned_defect(z, p, 2 * t, 0.49));
            ok &= e < prev || e.abs() < 1e-12;
            prev = e;
        }
        ok &= prev < 1e-4;
        let gaps: Vec<f64> = [6usize, 8, 10, 12].iter().map(|m| glauber_gap(z, p, *m)).collect();
        println!("  resampling gap for m=6,8,10,12: {gaps:.6?}");
        ok &= gaps.iter().all(|g| *g > 0.0) && (gaps[3] / gaps[1] - 1.0).abs() < 0.05;
    }
    println!("verdict={ok}");
}
