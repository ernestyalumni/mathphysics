//! YM-R72: rank-one slab references on one spatial SU(2) square.
//!
//! Gauge-invariant states on one square are class functions of the plaquette holonomy U,
//! U ~ diag(e^{i theta}, e^{-i theta}), Haar measure (2/pi) sin^2(theta) d theta on [0, pi].
//! One step of the symmetric transfer is T = V^{1/2} K V^{1/2}, where V multiplies by
//! exp(lambda cos theta) (unshifted spatial Wilson weight) and K is convolution by k_beta^{*4}
//! (four temporal walls), k_beta = exp(beta tau)/a_0.  A slab of width w has kernel T^w.
//!
//! Method 1 (characters): chi_n = sin(n theta)/sin(theta) is orthonormal; K chi_n = rho_n^4 chi_n
//! with rho_n = I_n(beta)/I_1(beta); <chi_n, e^{x cos} chi_m> = I_{|n-m|}(x) - I_{n+m}(x).  The
//! nonzero spectrum of T is that of A = D V D, D = diag(rho_n^2), truncated at n <= N with
//! operator error at most 2 e^lambda rho_{N+1}^2 (Weyl).
//!
//! Method 2 (positive kernels, no Bessel functions): the class kernel of one link is
//! kbar(theta, theta') = exp(beta c c') sinh(beta s s')/(beta s s') / a_0, composed four times by
//! the trapezoid rule on theta_k = k pi / G (all arithmetic on positive numbers, so tiny kernel
//! values near theta = pi keep their relative accuracy).
//!
//! References: h_mu = exp((mu/2) cos theta)/sqrt(N_mu), N_mu = I_0(mu) - I_2(mu), and the exact
//! one-square vacuum psi_0 (benchmark only).  Residuals:
//!   spectral  eps_op(w)  = min_c || T^w / c - |h><h| ||          (method 1)
//!   kernel    eps_sup(w) = min_c sup |T^w(x,y)/(c h(x) h(y)) - 1| (method 2, grid sup)
//! For a positive kernel, eps_sup = (M - m)/(M + m) with M, m the extreme values of T^w/(h h).
#![allow(dead_code)]
#[path = "../../../../../../Rust/lattice-gauge/src/character.rs"]
mod character;
use character::bessel_i;
use std::f64::consts::PI;

// ---------- linear algebra ----------

/// Cyclic Jacobi eigen-decomposition of a symmetric matrix; returns (values, vectors as rows),
/// sorted by decreasing value.
fn jacobi(mut a: Vec<Vec<f64>>) -> (Vec<f64>, Vec<Vec<f64>>) {
    let n = a.len();
    let mut v = vec![vec![0.0; n]; n];
    for i in 0..n {
        v[i][i] = 1.0;
    }
    for _sweep in 0..100 {
        let mut off = 0.0;
        let mut diag = 0.0;
        for i in 0..n {
            diag += a[i][i] * a[i][i];
            for j in 0..n {
                if i != j {
                    off += a[i][j] * a[i][j];
                }
            }
        }
        if off <= 1e-32 * diag {
            break;
        }
        for p in 0..n {
            for q in (p + 1)..n {
                let apq = a[p][q];
                if apq.abs() < 1e-300 {
                    continue;
                }
                let theta = (a[q][q] - a[p][p]) / (2.0 * apq);
                let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
                let t = if theta == 0.0 { 1.0 } else { t };
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for k in 0..n {
                    let akp = a[k][p];
                    let akq = a[k][q];
                    a[k][p] = c * akp - s * akq;
                    a[k][q] = s * akp + c * akq;
                }
                for k in 0..n {
                    let apk = a[p][k];
                    let aqk = a[q][k];
                    a[p][k] = c * apk - s * aqk;
                    a[q][k] = s * apk + c * aqk;
                }
                for k in 0..n {
                    let vkp = v[k][p];
                    let vkq = v[k][q];
                    v[k][p] = c * vkp - s * vkq;
                    v[k][q] = s * vkp + c * vkq;
                }
            }
        }
    }
    let mut idx: Vec<usize> = (0..n).collect();
    idx.sort_by(|&i, &j| a[j][j].partial_cmp(&a[i][i]).unwrap());
    let vals = idx.iter().map(|&i| a[i][i]).collect();
    let vecs = idx.iter().map(|&i| (0..n).map(|k| v[k][i]).collect()).collect();
    (vals, vecs)
}

/// Norm of diag(d) - b b^T (all d >= 0, |b| = 1) through the secular equation.
fn rank_one_update_norm(d: &[f64], b: &[f64]) -> f64 {
    let g = |x: f64| -> f64 { d.iter().zip(b).map(|(di, bi)| bi * bi / (di - x)).sum::<f64>() };
    // smallest eigenvalue: unique root of g(x) = 1 below min d
    let dmin = d.iter().cloned().fold(f64::INFINITY, f64::min);
    let (mut lo, mut hi) = (dmin - 2.0, dmin);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if g(mid) < 1.0 {
            lo = mid
        } else {
            hi = mid
        }
    }
    let lmin = 0.5 * (lo + hi);
    // largest eigenvalue: between the two largest d (root of g = 1), or the top d if b vanishes there
    let mut order: Vec<usize> = (0..d.len()).collect();
    order.sort_by(|&i, &j| d[j].partial_cmp(&d[i]).unwrap());
    let (d1, d2) = (d[order[0]], d[order[1]]);
    let lmax = if b[order[0]].abs() < 1e-300 {
        d1
    } else {
        let (mut lo, mut hi) = (d2, d1);
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            if g(mid) < 1.0 {
                lo = mid
            } else {
                hi = mid
            }
        }
        0.5 * (lo + hi)
    };
    lmax.max(-lmin)
}

/// Golden-section minimization of a unimodal function on [a, b].
fn golden<F: Fn(f64) -> f64>(f: F, mut a: f64, mut b: f64, iters: usize) -> (f64, f64) {
    let r = (5f64.sqrt() - 1.0) / 2.0;
    let mut x1 = b - r * (b - a);
    let mut x2 = a + r * (b - a);
    let (mut f1, mut f2) = (f(x1), f(x2));
    for _ in 0..iters {
        if f1 < f2 {
            b = x2;
            x2 = x1;
            f2 = f1;
            x1 = b - r * (b - a);
            f1 = f(x1);
        } else {
            a = x1;
            x1 = x2;
            f1 = f2;
            x2 = a + r * (b - a);
            f2 = f(x2);
        }
    }
    if f1 < f2 {
        (x1, f1)
    } else {
        (x2, f2)
    }
}

// ---------- method 1: characters ----------

struct CharSpec {
    rho: Vec<f64>,       // rho[n] for n = 0..=N+1 (rho[0] unused)
    vals: Vec<f64>,      // eigenvalues of T (descending)
    vecs: Vec<Vec<f64>>, // u_i[n-1]
    trunc_err: f64,      // Weyl bound on eigenvalue errors
}

fn char_method(beta: f64, lam: f64, n: usize) -> CharSpec {
    let i1 = bessel_i(1, beta);
    let rho: Vec<f64> = (0..=n + 1).map(|k| if k == 0 { 0.0 } else { bessel_i(k as u32, beta) / i1 }).collect();
    let vm = |a: usize, b: usize| -> f64 {
        let d = if a > b { a - b } else { b - a };
        bessel_i(d as u32, lam) - bessel_i((a + b) as u32, lam)
    };
    let mut a = vec![vec![0.0; n]; n];
    for i in 1..=n {
        for j in 1..=n {
            a[i - 1][j - 1] = rho[i] * rho[i] * vm(i, j) * rho[j] * rho[j];
        }
    }
    let (vals, vecs) = jacobi(a);
    let trunc_err = 2.0 * lam.exp() * rho[n + 1] * rho[n + 1];
    CharSpec { rho, vals, vecs, trunc_err }
}

/// Overlaps <psi_i, h_mu> for all i, from method 1.  Uses <chi_n, e^{s cos}> = (2n/s) I_n(s)
/// and N_mu = 2 I_1(mu)/mu with exponentially scaled Bessel functions (common factor e^{lambda/2}).
fn overlaps(cs: &CharSpec, lam: f64, mu: f64) -> Vec<f64> {
    use character::bessel_i_scaled;
    let s = 0.5 * (lam + mu);
    let n = cs.vals.len();
    if s > 590.0 || mu > 590.0 || s <= 0.0 {
        return vec![f64::NAN; n];
    }
    let norm_mu_scaled = if mu == 0.0 { 1.0 } else { 2.0 * bessel_i_scaled(1, mu) / mu };
    let e: Vec<f64> = (1..=n).map(|k| 2.0 * k as f64 / s * bessel_i_scaled(k as u32, s)).collect();
    (0..n)
        .map(|i| {
            if cs.vals[i] <= 1e-250 {
                return 0.0;
            }
            let mut acc = 0.0;
            for k in 1..=n {
                acc += cs.rho[k] * cs.rho[k] * cs.vecs[i][k - 1] * e[k - 1];
            }
            (0.5 * lam).exp() * acc / (cs.vals[i] * norm_mu_scaled).sqrt()
        })
        .collect()
}

// ---------- method 2: positive kernels on a grid ----------

struct Grid {
    theta: Vec<f64>,
    w: Vec<f64>,
}

fn grid(g: usize) -> Grid {
    let theta: Vec<f64> = (0..=g).map(|k| PI * k as f64 / g as f64).collect();
    let w = theta.iter().map(|t| 2.0 / g as f64 * t.sin().powi(2)).collect();
    Grid { theta, w }
}

fn sinhc(x: f64) -> f64 {
    if x.abs() < 1e-4 {
        1.0 + x * x / 6.0 + x.powi(4) / 120.0
    } else {
        x.sinh() / x
    }
}

fn compose(a: &[Vec<f64>], gr: &Grid, b: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let n = a.len();
    let mut c = vec![vec![0.0; n]; n];
    for i in 0..n {
        for k in 0..n {
            let aw = a[i][k] * gr.w[k];
            if aw == 0.0 {
                continue;
            }
            for j in 0..n {
                c[i][j] += aw * b[k][j];
            }
        }
    }
    c
}

fn normalize_max(m: &mut [Vec<f64>]) {
    let mx = m.iter().flat_map(|r| r.iter()).cloned().fold(0.0, f64::max);
    for r in m.iter_mut() {
        for x in r.iter_mut() {
            *x /= mx;
        }
    }
}

/// One-step transfer kernel T(theta_i, theta_j) w.r.t. Haar on classes; also a_0 by quadrature.
fn transfer_kernel(beta: f64, lam: f64, gr: &Grid) -> Vec<Vec<f64>> {
    let n = gr.theta.len();
    // a_0 by a fine independent quadrature
    let fine = grid(4096);
    let a0: f64 = fine.theta.iter().zip(&fine.w).map(|(t, w)| w * (beta * t.cos()).exp()).sum();
    let mut k1 = vec![vec![0.0; n]; n];
    for i in 0..n {
        for j in 0..n {
            let (ci, si) = (gr.theta[i].cos(), gr.theta[i].sin());
            let (cj, sj) = (gr.theta[j].cos(), gr.theta[j].sin());
            k1[i][j] = (beta * ci * cj).exp() * sinhc(beta * si * sj) / a0;
        }
    }
    let k2 = compose(&k1, gr, &k1);
    let k4 = compose(&k2, gr, &k2);
    let mut t = k4;
    for i in 0..n {
        for j in 0..n {
            t[i][j] *= (0.5 * lam * (gr.theta[i].cos() + gr.theta[j].cos())).exp();
        }
    }
    t
}

/// Eigen-decomposition of T from the grid (symmetrized with sqrt weights, interior points only).
/// Returns (values, vectors over interior points, interior indices).
fn grid_spectrum(t: &[Vec<f64>], gr: &Grid) -> (Vec<f64>, Vec<Vec<f64>>, Vec<usize>) {
    let n = t.len();
    let idx: Vec<usize> = (0..n).filter(|&k| gr.w[k] > 0.0).collect();
    let m: Vec<Vec<f64>> = idx
        .iter()
        .map(|&i| idx.iter().map(|&j| gr.w[i].sqrt() * t[i][j] * gr.w[j].sqrt()).collect())
        .collect();
    let (vals, vecs) = jacobi(m);
    (vals, vecs, idx)
}

/// Coordinates of the normalized grid function h (given as log h) in the grid eigenbasis.
fn grid_coordinates(logh: &[f64], gr: &Grid, vecs: &[Vec<f64>], idx: &[usize]) -> Vec<f64> {
    let shift = idx.iter().map(|&k| logh[k]).fold(f64::NEG_INFINITY, f64::max);
    let b: Vec<f64> = idx.iter().map(|&k| gr.w[k].sqrt() * (logh[k] - shift).exp()).collect();
    let norm = b.iter().map(|x| x * x).sum::<f64>().sqrt();
    vecs.iter().map(|v| v.iter().zip(&b).map(|(x, y)| x * y).sum::<f64>() / norm).collect()
}

/// min_c || T^w/c - |h><h| || from grid eigenvalues and coordinates of h (method 2).
fn spectral_residual_grid(vals: &[f64], b: &[f64], w: u32) -> f64 {
    let l0 = vals[0];
    let rel: Vec<f64> = vals.iter().map(|x| (x / l0).max(0.0).powi(w as i32)).collect();
    let f = |s: f64| -> f64 {
        let d: Vec<f64> = rel.iter().map(|x| x * s).collect();
        rank_one_update_norm(&d, b)
    };
    let smax = 4.0 / (b[0] * b[0]).max(1e-3);
    golden(f, 0.0, smax, 200).1
}

/// (M, m) of log of P(x,y)/(h(x)h(y)), given log h on the grid.
fn log_extremes(p: &[Vec<f64>], logh: &[f64]) -> (f64, f64) {
    let mut hi = f64::NEG_INFINITY;
    let mut lo = f64::INFINITY;
    for i in 0..p.len() {
        for j in 0..p.len() {
            let v = p[i][j].ln() - logh[i] - logh[j];
            hi = hi.max(v);
            lo = lo.min(v);
        }
    }
    (hi, lo)
}

fn eps_from_osc(osc: f64) -> f64 {
    (0.5 * osc).tanh()
}

fn kernel_residual(p: &[Vec<f64>], logh: &[f64]) -> f64 {
    let (hi, lo) = log_extremes(p, logh);
    eps_from_osc(hi - lo)
}

fn logh_mu(gr: &Grid, mu: f64) -> Vec<f64> {
    gr.theta.iter().map(|t| 0.5 * mu * t.cos()).collect()
}

/// Best member of the family h_mu at a given kernel: minimize the oscillation over mu (convex).
fn best_mu(p: &[Vec<f64>], gr: &Grid, mu_max: f64) -> (f64, f64) {
    let f = |mu: f64| -> f64 {
        let (hi, lo) = log_extremes(p, &logh_mu(gr, mu));
        hi - lo
    };
    let (mu, osc) = golden(f, -1.0, mu_max, 120);
    (mu, eps_from_osc(osc))
}

fn fmt(x: f64) -> String {
    if x == 0.0 {
        "0".into()
    } else if x.abs() >= 1e-3 && x.abs() < 1e4 {
        format!("{:.6}", x)
    } else {
        format!("{:.4e}", x)
    }
}

fn run(beta: f64, lam: f64, g: usize, ntrunc: usize, delta: f64, wmax: usize) {
    println!("\n=== beta = {}  lambda = {}  (grid G = {}, characters N = {}) ===", beta, lam, g, ntrunc);
    // method 1
    let cs = char_method(beta, lam, ntrunc);
    let r1 = cs.vals[1] / cs.vals[0];
    let rho2_4 = cs.rho[2].powi(4);
    let mu1 = lam * (1.0 + rho2_4) / (1.0 - rho2_4);
    println!(
        "method 1: lambda_0 = {}  lambda_1/lambda_0 = {}  E_1 = {}  truncation bound {}",
        fmt(cs.vals[0]),
        fmt(r1),
        fmt(-r1.ln()),
        fmt(cs.trunc_err)
    );
    // method 2
    let gr = grid(g);
    let t = transfer_kernel(beta, lam, &gr);
    let (ev, evecs, interior) = grid_spectrum(&t, &gr);
    println!(
        "method 2: lambda_0 = {}  lambda_1/lambda_0 = {}  lambda_2/lambda_0 = {}  (|diff| lambda_0 rel {}, ratio {})",
        fmt(ev[0]),
        fmt(ev[1] / ev[0]),
        fmt(ev[2] / ev[0]),
        fmt((ev[0] - cs.vals[0]).abs() / cs.vals[0]),
        fmt((ev[1] / ev[0] - r1).abs())
    );
    // vacuum on the grid by positive power iteration (squaring)
    let mut pw = t.clone();
    normalize_max(&mut pw);
    for _ in 0..14 {
        pw = compose(&pw, &gr, &pw);
        normalize_max(&mut pw);
    }
    // psi_0(theta) proportional to P(theta, theta_ref); reference at theta = 0
    let logpsi: Vec<f64> = (0..pw.len()).map(|i| 0.5 * (pw[i][i].ln())).collect();
    // family floor at w = infinity: P_inf = psi psi, so osc(P_inf/(h h)) = 2 osc(log psi - log h)
    let floor = |mu: f64| -> f64 {
        let v: Vec<f64> = (0..logpsi.len()).map(|i| logpsi[i] - 0.5 * mu * gr.theta[i].cos()).collect();
        let hi = v.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        let lo = v.iter().cloned().fold(f64::INFINITY, f64::min);
        2.0 * (hi - lo)
    };
    let mu_max = 4.0 * beta.max(lam).max(1.0) + 4.0 * mu1;
    let (mu_inf, osc_inf) = golden(floor, -1.0, mu_max, 150);
    println!(
        "references: mu_1 = lambda(1+rho_2^4)/(1-rho_2^4) = {}   mu_inf (best floor) = {}",
        fmt(mu1),
        fmt(mu_inf)
    );
    println!(
        "kernel-residual floors (w -> inf): h=1 {}  h_lambda {}  h_mu1 {}  h_mu_inf {}",
        fmt(eps_from_osc(floor(0.0))),
        fmt(eps_from_osc(floor(lam))),
        fmt(eps_from_osc(floor(mu1))),
        fmt(eps_from_osc(osc_inf))
    );
    println!(
        "log-oscillations: osc log psi_0 = {}   min_mu osc log(psi_0/h_mu) = {}",
        fmt(floor(0.0) / 2.0),
        fmt(osc_inf / 2.0)
    );
    // overlaps <h, psi_0>: method 1 (characters) and method 2 (grid eigenvectors)
    let mus = [("h=1", 0.0), ("h_lambda", lam), ("h_mu1", mu1), ("h_mu_inf", mu_inf)];
    let ovs: Vec<Vec<f64>> = mus.iter().map(|(_, m)| grid_coordinates(&logh_mu(&gr, *m), &gr, &evecs, &interior)).collect();
    print!("overlap <h,psi_0> (method 1 | method 2):");
    for (k, (name, m)) in mus.iter().enumerate() {
        let a1 = overlaps(&cs, lam, *m)[0].abs();
        print!("  {} {} | {}", name, fmt(a1), fmt(ovs[k][0].abs()));
    }
    println!();
    // best spectral floor in the family: maximize |<h_mu, psi_0>| (floor = sqrt(1 - a_0^2))
    let neg_overlap = |mu: f64| -> f64 { -grid_coordinates(&logh_mu(&gr, mu), &gr, &evecs, &interior)[0].abs() };
    let (mu_op, a_op) = golden(neg_overlap, -1.0, mu_max, 150);
    println!(
        "best spectral member: mu_op = {}  overlap {}  spectral floor sqrt(1-a^2) = {}",
        fmt(mu_op),
        fmt(-a_op),
        fmt((1.0 - a_op * a_op).max(0.0).sqrt())
    );
    let b_psi = grid_coordinates(&logpsi, &gr, &evecs, &interior);
    // width scan
    println!(
        "{:>5} | {:>11} {:>11} {:>11} {:>11} {:>11} | {:>11} {:>11} {:>11} {:>11} {:>11} | {:>9}",
        "w", "op h=1", "op h_lam", "op h_mu1", "op h_muinf", "op EY", "sup h=1", "sup h_lam", "sup h_mu1", "sup best", "sup psi0", "best mu"
    );
    let mut p = t.clone();
    normalize_max(&mut p);
    let mut first: [Option<usize>; 6] = [None; 6];
    let names = ["h=1", "h_lambda", "h_mu1", "best h_mu", "psi_0", "EY floor"];
    let logpsi_h: Vec<f64> = logpsi.clone();
    for w in 1..=wmax {
        if w > 1 {
            p = compose(&p, &gr, &t);
            normalize_max(&mut p);
        }
        let s_one = kernel_residual(&p, &logh_mu(&gr, 0.0));
        let s_lam = kernel_residual(&p, &logh_mu(&gr, lam));
        let s_mu1 = kernel_residual(&p, &logh_mu(&gr, mu1));
        let (bm, s_best) = best_mu(&p, &gr, mu_max);
        let s_psi = kernel_residual(&p, &logpsi_h);
        let rw = r1.powi(w as i32);
        let ey = rw / (1.0 + rw);
        let vals = [s_one, s_lam, s_mu1, s_best, s_psi, ey];
        for k in 0..6 {
            if first[k].is_none() && vals[k] <= delta {
                first[k] = Some(w);
            }
        }
        if w.is_power_of_two() || w == wmax {
            let o: Vec<f64> = ovs.iter().map(|b| spectral_residual_grid(&ev, b, w as u32)).collect();
            let o_psi = spectral_residual_grid(&ev, &b_psi, w as u32);
            if (o_psi - ey).abs() > 1e-9 + 1e-6 * ey {
                println!("  [check] spectral residual of psi_0 {} differs from r^w/(1+r^w) {}", fmt(o_psi), fmt(ey));
            }
            println!(
                "{:>5} | {:>11} {:>11} {:>11} {:>11} {:>11} | {:>11} {:>11} {:>11} {:>11} {:>11} | {:>9}",
                w,
                fmt(o[0]),
                fmt(o[1]),
                fmt(o[2]),
                fmt(o[3]),
                fmt(ey),
                fmt(s_one),
                fmt(s_lam),
                fmt(s_mu1),
                fmt(s_best),
                fmt(s_psi),
                fmt(bm)
            );
        }
    }
    print!("first width with kernel residual <= {}:", fmt(delta));
    for k in 0..6 {
        match first[k] {
            Some(w) => print!("  {} {}", names[k], w),
            None => print!("  {} >{}", names[k], wmax),
        }
    }
    println!();
}

/// Floor (w -> infinity) of the best kernel residual in the Wilson family, at isotropy lambda = beta.
fn isotropic_family_floor(beta: f64, g: usize) -> (f64, f64) {
    let gr = grid(g);
    let t = transfer_kernel(beta, beta, &gr);
    let mut pw = t.clone();
    normalize_max(&mut pw);
    for _ in 0..14 {
        pw = compose(&pw, &gr, &pw);
        normalize_max(&mut pw);
    }
    let logpsi: Vec<f64> = (0..pw.len()).map(|i| 0.5 * (pw[i][i].ln())).collect();
    let floor = |mu: f64| -> f64 {
        let v: Vec<f64> = (0..logpsi.len()).map(|i| logpsi[i] - 0.5 * mu * gr.theta[i].cos()).collect();
        let hi = v.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        let lo = v.iter().cloned().fold(f64::INFINITY, f64::min);
        2.0 * (hi - lo)
    };
    let (mu, osc) = golden(floor, -1.0, 8.0 * beta + 4.0, 150);
    (mu, eps_from_osc(osc))
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.get(1).map(|s| s == "threshold").unwrap_or(false) {
        // bisection in beta for the isotropic crossing of the best family floor with a target
        let g = 128;
        let delta = 1.0 / (100.0 * 257.0 * 257.0);
        for &(target, lo0, hi0) in &[(delta, 0.5, 1.0), (0.01, 0.5, 4.0), (0.5, 2.0, 16.0)] {
            let (mut lo, mut hi) = (lo0, hi0);
            for _ in 0..30 {
                let mid = 0.5 * (lo + hi);
                if isotropic_family_floor(mid, g).1 <= target {
                    lo = mid
                } else {
                    hi = mid
                }
            }
            let (mu, f) = isotropic_family_floor(lo, g);
            println!(
                "isotropic best-family kernel floor crosses {} at beta = {} (floor {} at mu = {}; G = {})",
                fmt(target),
                fmt(lo),
                fmt(f),
                fmt(mu),
                g
            );
        }
        return;
    }
    let g: usize = args.get(1).map(|s| s.parse().unwrap()).unwrap_or(128);
    let wmax: usize = args.get(2).map(|s| s.parse().unwrap()).unwrap_or(256);
    let ntrunc = 120;
    let delta = 1.0 / (100.0 * 257.0 * 257.0); // the delta of YM-R71, equation (1)
    println!("YM-R72 one-square slab references; delta = 1/(100*257^2) = {}", fmt(delta));
    println!("-- equal bare couplings lambda = beta --");
    for &b in &[0.5, 1.0, 2.0, 4.0, 8.0, 16.0, 32.0] {
        run(b, b, g, ntrunc, delta, wmax);
    }
    println!("\n-- weak magnetic coupling lambda = 1/(1+beta) and 0.1/(1+beta) --");
    for &b in &[1.0, 4.0, 16.0] {
        run(b, 1.0 / (1.0 + b), g, ntrunc, delta, wmax);
        run(b, 0.1 / (1.0 + b), g, ntrunc, delta, wmax);
    }
}
