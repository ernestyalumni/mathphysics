//! YM-R700: the short-side cost of the four-dimensional Wilson theory when the four cross couplings vanish.
//!
//! Shen (arXiv:2611.39042, Theorem `theo:high-dim`) proves exponential clustering on free-boundary boxes
//! for arbitrary couplings in the paired orientations 12 and 34 and small couplings in 13, 14, 23, 24.
//! At the corner of that region where the four cross couplings vanish, every link of direction 1 or 2
//! lies in exactly one 12-plane with nonzero coupling, and every link of direction 3 or 4 in exactly one
//! 34-plane. On a periodic box the Wilson measure is then a product of independent two-dimensional Wilson
//! theories on two-dimensional tori. For the seed boxes t x (2t)^3 (short side in direction a) and (2t)^4,
//! the planes that do not contain direction a have the same number and size in both boxes and cancel; with
//! Z(V) = 1 + eps(V) the normalized two-dimensional torus sum on V plaquettes (`torus_flux_sum_2d`),
//!     kappa_a = 2 log Z_short - log Z_long = 4 t^2 [ 2 log Z(2 t^2) - log Z(4 t^2) ],
//! where beta is the coupling of the paired plane that contains direction a. kappa_a >= 0 by Cauchy-Schwarz
//! (Z(2t^2)^2 >= Z(4t^2)), and it does not depend on the other paired coupling.
//!
//! Conventions: SU(2) action S = beta sum_p (1 - a0(U_p)), a0 = (1/2) tr U (the program's convention);
//! U(1) action S = beta sum_p (1 - cos theta_p). Shen's weight is exp(N beta_p Re tr Q_p); for SU(2),
//! N beta_p Re tr = 4 beta_p a0, so beta = 4 beta_p = N^2 beta_p and his hypothesis N^2 beta_r <= b_*(n)
//! reads beta_r <= b_*(n) in the program's convention.
//!
//! Sections: A, an independent Haar Monte Carlo check of the two-dimensional torus sums; B, Shen's
//! constant b_*(4); C and D, the smallest t with kappa <= 1/45 for SU(2) and U(1); E, the largest paired
//! coupling with kappa <= 1/45 at fixed t; F, kappa at fixed t as the paired coupling grows.
//! Run: cargo run --release --offline --example ym_r700_decoupled_planes
use lattice_gauge::character::{bessel_i, bessel_i_scaled, torus_flux_sum_2d};
use lattice_gauge::philox::Stream;
use lattice_gauge::su2::{haar, Quaternion};
use lattice_gauge::u1::torus_flux_sum_u1_2d;

const THRESHOLD: f64 = 1.0 / 45.0;

#[derive(Clone, Copy, PartialEq)]
enum Group {
    Su2,
    U1,
}

impl Group {
    fn name(self) -> &'static str {
        match self {
            Group::Su2 => "SU(2)",
            Group::U1 => "U(1)",
        }
    }
    fn eps(self, beta: f64, plaquettes: u64) -> f64 {
        match self {
            Group::Su2 => torus_flux_sum_2d(beta, plaquettes),
            Group::U1 => torus_flux_sum_u1_2d(beta, plaquettes),
        }
    }
    /// Leading weight w of the lightest nontrivial representation: I_2/I_1 (SU(2), j = 1/2) or I_1/I_0 (U(1), n = 1),
    /// and its multiplicity in eps (1 for SU(2), 2 for U(1): charges +1 and -1).
    fn leading(self, beta: f64) -> (f64, f64) {
        match self {
            Group::Su2 => (bessel_i_scaled(2, beta) / bessel_i_scaled(1, beta), 1.0),
            Group::U1 => (bessel_i_scaled(1, beta) / bessel_i_scaled(0, beta), 2.0),
        }
    }
}

/// kappa_a = 4 t^2 [2 log(1 + eps(2t^2)) - log(1 + eps(4t^2))].
fn kappa(group: Group, beta: f64, t: u64) -> f64 {
    let t2 = (t * t) as f64;
    4.0 * t2 * (2.0 * group.eps(beta, 2 * t * t).ln_1p() - group.eps(beta, 4 * t * t).ln_1p())
}

/// Smallest t >= 1 with kappa <= 1/45 (None if none up to t_max).
fn t_min(group: Group, beta: f64, t_max: u64) -> Option<u64> {
    (1..=t_max).find(|&t| kappa(group, beta, t) <= THRESHOLD)
}

/// Smallest t with the leading term 4 t^2 * 2 m w^{2t^2} <= 1/45 (the asymptotic form of kappa).
fn t_leading(group: Group, beta: f64, t_max: u64) -> Option<u64> {
    let (w, m) = group.leading(beta);
    (1..=t_max).find(|&t| {
        let t2 = (t * t) as f64;
        8.0 * m * t2 * (2.0 * t2 * w.ln()).exp() <= THRESHOLD
    })
}

/// Monte Carlo estimate of E_Haar[exp(beta sum_p a0(U_p))] (SU(2)) or E[exp(beta sum_p cos theta_p)] (U(1))
/// on an lx x ly periodic 2D torus, and its standard error. Independent of the character sums.
fn haar_torus(group: Group, beta: f64, lx: usize, ly: usize, samples: usize, seed: u64) -> (f64, f64) {
    let mut s = Stream::new(seed, 0, 0, 0);
    let links = 2 * lx * ly;
    let (mut sum, mut sum2) = (0.0, 0.0);
    let mut q = vec![Quaternion::new(1.0, 0.0, 0.0, 0.0); links];
    let mut th = vec![0.0f64; links];
    // link index: horizontal (i,j) -> 2*(j*lx+i), vertical (i,j) -> 2*(j*lx+i)+1
    let hor = |i: usize, j: usize| 2 * (j * lx + i);
    let ver = |i: usize, j: usize| 2 * (j * lx + i) + 1;
    for _ in 0..samples {
        let mut action = 0.0;
        match group {
            Group::Su2 => {
                for l in q.iter_mut() {
                    *l = haar(&mut s);
                }
                for j in 0..ly {
                    for i in 0..lx {
                        let (ip, jp) = ((i + 1) % lx, (j + 1) % ly);
                        let p = q[hor(i, j)].mul(q[ver(ip, j)]).mul(q[hor(i, jp)].conj()).mul(q[ver(i, j)].conj());
                        action += p.half_trace();
                    }
                }
            }
            Group::U1 => {
                for a in th.iter_mut() {
                    *a = 2.0 * std::f64::consts::PI * s.next_f64_open01();
                }
                for j in 0..ly {
                    for i in 0..lx {
                        let (ip, jp) = ((i + 1) % lx, (j + 1) % ly);
                        action += (th[hor(i, j)] + th[ver(ip, j)] - th[hor(i, jp)] - th[ver(i, j)]).cos();
                    }
                }
            }
        }
        let x = (beta * action).exp();
        sum += x;
        sum2 += x * x;
    }
    let n = samples as f64;
    let mean = sum / n;
    (mean, ((sum2 / n - mean * mean) / (n - 1.0)).sqrt())
}

/// Exact E_Haar[...] from the character sums: SU(2) sum_{n>=1} (2 I_n(beta)/beta)^V; U(1) sum_{n in Z} I_n(beta)^V.
fn exact_torus(group: Group, beta: f64, plaquettes: u64) -> f64 {
    let v = plaquettes as i32;
    match group {
        Group::Su2 => (1..=40).map(|n| (2.0 * bessel_i(n, beta) / beta).powi(v)).sum(),
        Group::U1 => bessel_i(0, beta).powi(v) + 2.0 * (1..=40).map(|n| bessel_i(n, beta).powi(v)).sum::<f64>(),
    }
}

fn main() {
    let mut failed = 0usize;
    let mut check = |ok: bool, what: String| {
        println!("  [{}] {what}", if ok { "pass" } else { "FAIL" });
        if !ok {
            failed += 1;
        }
    };

    println!("# YM-R700: short-side cost of the decoupled-plane Wilson theory (cross couplings zero)");
    println!("\n## A. Independent check: Haar Monte Carlo against the 2D torus character sums");
    for group in [Group::Su2, Group::U1] {
        for &(lx, ly) in &[(2usize, 1usize), (2, 2)] {
            for &beta in &[1.0, 2.3467] {
                let v = (lx * ly) as u64;
                let (mc, se) = haar_torus(group, beta, lx, ly, 4_000_000, 700 + (lx * 10 + ly) as u64);
                let exact = exact_torus(group, beta, v);
                let z = (mc - exact) / se;
                check(z.abs() < 5.0, format!(
                    "{} {lx}x{ly} torus, beta={beta}: Monte Carlo {mc:.6} +- {se:.6}, character sum {exact:.6}, deviation {z:+.2} SE",
                    group.name()
                ));
            }
        }
    }

    println!("\n## B. Shen's cross-coupling constant in four dimensions (Theorem theo:high-dim, eq. for D_n)");
    let binom = 6.0f64; // C(4,2)
    let d4 = 2.0 * (16.0 * binom).powi(2) * (3f64.powi(4) * binom).powi(2);
    let q = 1.0 / (2.0 * d4);
    let b_star = -0.25 * (-q).ln_1p();
    println!("  D_4 = 2 (16 C(4,2))^2 (3^4 C(4,2))^2 = {d4:.6e}; q_* = 1/(2 D_4) = {q:.6e}; b_*(4) = -log(1-q_*)/4 = {b_star:.6e}");
    println!("  For SU(2) in the program's convention the hypothesis N^2 beta_r <= b_*(4) reads beta_r <= {b_star:.3e} on 13, 14, 23, 24.");
    check(b_star > 0.0 && b_star < 1e-10, format!("b_*(4) = {b_star:.3e} lies in (0, 1e-10)"));

    for group in [Group::Su2, Group::U1] {
        println!("\n## {}. {}: smallest t with kappa_a <= 1/45 in the decoupled theory (beta = paired coupling containing a)",
            if group == Group::Su2 { "C" } else { "D" }, group.name());
        println!("  beta        w=leading  sigma=-ln w   t_min  kappa(t_min-1)  kappa(t_min)   t_min^2/beta  2 t_min^2 sigma  t_leading");
        for &beta in &[0.5, 1.0, 2.0, 2.3467, 4.0, 8.0, 16.0, 32.0, 64.0, 128.0, 256.0, 512.0] {
            let (w, _) = group.leading(beta);
            let sigma = -w.ln();
            match t_min(group, beta, 4000) {
                Some(t) => {
                    let before = if t > 1 { kappa(group, beta, t - 1) } else { f64::NAN };
                    let at = kappa(group, beta, t);
                    let tl = t_leading(group, beta, 4000).map(|x| x.to_string()).unwrap_or("-".into());
                    println!("  {beta:<10} {w:.6}   {sigma:.6e}  {t:>6}  {before:>13.6e}  {at:>12.6e}  {:>12.4}  {:>14.4}  {tl:>9}",
                        (t * t) as f64 / beta, 2.0 * (t * t) as f64 * sigma);
                }
                None => println!("  {beta:<10} {w:.6}   none up to t = 4000"),
            }
        }
        // kappa >= 0 everywhere on a grid (Cauchy-Schwarz).
        let mut min_kappa = f64::INFINITY;
        for &beta in &[0.5, 2.3467, 16.0, 256.0] {
            for t in 1..=60u64 {
                min_kappa = min_kappa.min(kappa(group, beta, t));
            }
        }
        check(min_kappa >= 0.0, format!("{}: kappa_a >= 0 on the grid (minimum {min_kappa:.3e})", group.name()));
    }

    println!("\n## E. Largest paired coupling with kappa_a <= 1/45 at fixed t (bisection after a monotonicity scan)");
    println!("  leading form: 8 m t^2 exp(-2 c t^2/beta) = 1/45, i.e. beta = 2 c t^2 / ln(360 m t^2); SU(2): c = 3/2, m = 1; U(1): c = 1/2, m = 2");
    println!("  group   t     beta_c(t)     beta_c/t^2    beta_c / leading form   kappa increasing on grid");
    for group in [Group::Su2, Group::U1] {
        for &t in &[3u64, 6, 12, 24, 48] {
            let grid: Vec<f64> = (0..=60).map(|k| 0.05 * (12000.0f64).powf(k as f64 / 60.0)).collect();
            let ks: Vec<f64> = grid.iter().map(|&b| kappa(group, b, t)).collect();
            let increasing = ks.windows(2).all(|p| p[1] >= p[0] * (1.0 - 1e-12));
            // beta_c: last grid point with kappa <= threshold, then bisection to the next grid point.
            let last_ok = ks.iter().rposition(|&k| k <= THRESHOLD);
            let text = match last_ok {
                Some(i) if i + 1 < grid.len() => {
                    let (mut lo, mut hi) = (grid[i], grid[i + 1]);
                    for _ in 0..60 {
                        let mid = 0.5 * (lo + hi);
                        if kappa(group, mid, t) <= THRESHOLD { lo = mid } else { hi = mid }
                    }
                    let (c, m) = match group { Group::Su2 => (1.5, 1.0), Group::U1 => (0.5, 2.0) };
                    let t2 = (t * t) as f64;
                    // leading form: 8 m t^2 exp(-2 t^2 c / beta) = 1/45  =>  beta = 2 c t^2 / ln(360 m t^2)
                    let pred = 2.0 * c * t2 / (8.0 * m * t2 * 45.0).ln();
                    format!("{lo:>12.5}  {:>12.5}  {:>12.5} (ratio to the leading form)", lo / t2, lo / pred)
                }
                Some(_) => "beyond the grid (beta > 600)".into(),
                None => "kappa > 1/45 at every grid point".into(),
            };
            println!("  {:<6} {t:<4}  {text}   {increasing}", group.name());
            check(increasing, format!("{} t={t}: kappa_a increases with the paired coupling on the grid 0.05..600", group.name()));
        }
    }

    println!("\n## F. kappa_a at fixed t as the paired coupling grows (no bound uniform in the paired coupling)");
    for group in [Group::Su2, Group::U1] {
        let t = 6u64;
        let row: Vec<String> = [1.0, 10.0, 50.0, 100.0, 300.0, 600.0].iter()
            .map(|&b| format!("beta={b}: {:.4e}", kappa(group, b, t))).collect();
        println!("  {} t={t}: {}", group.name(), row.join("; "));
        let (k100, k600) = (kappa(group, 100.0, t), kappa(group, 600.0, t));
        check(k600 > k100 && k100 > THRESHOLD, format!("{} t=6: kappa(600) = {k600:.3} > kappa(100) = {k100:.3} > 1/45", group.name()));
    }

    println!();
    if failed == 0 {
        println!("ALL CHECKS PASSED");
    } else {
        println!("A CHECK FAILED ({failed})");
    }
}
