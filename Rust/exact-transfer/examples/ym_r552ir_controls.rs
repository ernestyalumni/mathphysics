//! YM-R552ir controls (standard library only).
//!
//! T1. Patch-size floor of the R552bg/R552bi weighted gate.
//!     For r >= 3 the gate is g*kappa_r > B_r. Since g <= 1 for every law
//!     (single-block core test), the gate is impossible unless B_r < kappa_r.
//!     kappa_r and the offset-one overlap c are computed twice: from the
//!     closed forms of R552bg and from direct sine sums.
//!
//! T2. Bridge likelihood of R552bx (2) in the product family of R552btr
//!     Section 5: n independent sign coordinates, K_t(s,s') = 1 + rho_t s s',
//!     rho_t = n^(-t/tau), so the normalized trace S(tau) = (1+1/n)^n.
//!     Per coordinate the four values (x,U,V,y) are enumerated exactly.
//!     The log likelihood l = log dJ/dR is computed by two methods (kernel
//!     formula of R552bx and direct conditional ratio). Its mean and variance
//!     under the product reading R are multiplied by n.
//!     Also the exact per-coordinate maximal correlation of the two inner
//!     slices of a three-step bridge (R552bs input 2), maximized over pins.
//!
//! T3. Seam obstruction for disjoint blocks versus overlapping blocks, for the
//!     one-dimensional lattice Gaussian with Dirichlet pins, in continuum
//!     normalization (precision (1/a) tridiag(-1,2,-1) + a m^2). The block
//!     heat-bath constant of a Gaussian law equals lambda_min(B Q), with
//!     B = sum_i R_i^T (Q_ii)^(-1) R_i (attained on linear tests).
//!
//! Build and run (one core, small memory):
//!   rustc -O --edition 2021 ym_r552ir_controls.rs -o ym_r552ir_controls
//!   nice -n 19 ./ym_r552ir_controls

use std::f64::consts::PI;

// ---------------------------------------------------------------- T1

fn gate_closed_form(r: usize) -> (f64, f64, f64) {
    let rf = r as f64;
    let theta = PI / (rf + 1.0);
    let c = theta.cos();
    let c2 = c * c;
    let c3 = c2 * c;
    let c4 = c3 * c;
    let b = 1.0 - c3 + 8.0 * (c - c3) + 24.0 * (c2 - c3) + 16.0 * (c3 - c4);
    let cot = 1.0 / (theta / 2.0).tan();
    let k1 = 2.0 * cot * cot / (rf * (rf + 1.0));
    let kappa = k1.powi(4);
    (b, kappa, c)
}

fn gate_direct_sums(r: usize) -> (f64, f64) {
    // kappa = S1^2 / (r^4 S2) with S_i = (sum_j w_j^i)^4, and c = offset-one overlap.
    let theta = PI / (r as f64 + 1.0);
    let w: Vec<f64> = (1..=r).map(|j| (theta * j as f64).sin()).collect();
    let s1: f64 = w.iter().sum();
    let s2: f64 = w.iter().map(|x| x * x).sum();
    let ov1: f64 = (0..r - 1).map(|j| w[j] * w[j + 1]).sum::<f64>() / s2;
    let kappa_1d = s1 * s1 / (r as f64 * s2);
    (kappa_1d.powi(4), ov1)
}

fn run_t1() {
    println!("# T1 gate floor: r, B_r, kappa_r, B_r/kappa_r, (r+1)^2 B_r/kappa_r, |dkappa|, |dc|");
    let mut r0: Option<usize> = None;
    let mut max_dk: f64 = 0.0;
    let mut max_dc: f64 = 0.0;
    for r in 3..=400usize {
        let (b, kappa, c) = gate_closed_form(r);
        let (kappa_d, c_d) = gate_direct_sums(r);
        let dk = ((kappa - kappa_d) / kappa).abs();
        let dc = (c - c_d).abs();
        max_dk = max_dk.max(dk);
        max_dc = max_dc.max(dc);
        let ratio = b / kappa;
        if r0.is_none() && ratio < 1.0 {
            r0 = Some(r);
        }
        if r <= 30 || r % 50 == 0 {
            let rp = (r as f64 + 1.0).powi(2);
            println!(
                "T1 {:4} {:.9} {:.9} {:.9} {:.6} {:.1e} {:.1e}",
                r, b, kappa, ratio, rp * ratio, dk, dc
            );
        }
    }
    let lim = 59.0 * PI * PI / 2.0 * (PI * PI / 8.0).powi(4);
    println!("T1 r0 (smallest r with B_r<kappa_r) = {:?}", r0);
    println!("T1 asymptotic (r+1)^2 B/kappa limit 59 pi^2/2 (pi^2/8)^4 = {:.6}", lim);
    println!("T1 max relative kappa discrepancy = {:.2e}, max |c - overlap| = {:.2e}", max_dk, max_dc);
}

// ---------------------------------------------------------------- T2

fn kern(rho: f64, s: i32, t: i32) -> f64 {
    1.0 + rho * (s * t) as f64
}

/// Post-registration diagnostic (added after the first run): log of the
/// kernel by ln_1p, to test whether the case (ii) mean at n = 1e8 is a
/// rounding artifact of ln(1 + x). Not part of the registered decision rules.
fn log_kern(rho: f64, s: i32, t: i32) -> f64 {
    (rho * (s * t) as f64).ln_1p()
}

struct BridgeStats {
    mean_n: f64,
    var_n: f64,
    norm_check: f64,
    method_gap: f64,
}

/// Durations a,b,c,e in units of the stride; tau the trace time; n coordinates.
fn bridge_stats(a: f64, b: f64, c: f64, e: f64, tau: f64, n: f64) -> BridgeStats {
    let rho = |t: f64| n.powf(-t / tau);
    let (ra, rb, rc, re) = (rho(a), rho(b), rho(c), rho(e));
    let (rd, rbc, rab) = (rho(a + b + c), rho(b + c), rho(a + b));
    let sv = [-1i32, 1];
    // joint weights w[x][u][v][y]
    let mut w = [[[[0.0f64; 2]; 2]; 2]; 2];
    let mut z = 0.0;
    for (ix, &x) in sv.iter().enumerate() {
        for (iu, &u) in sv.iter().enumerate() {
            for (iv, &v) in sv.iter().enumerate() {
                for (iy, &y) in sv.iter().enumerate() {
                    let val = kern(re, y, x) * kern(ra, x, u) * kern(rb, u, v) * kern(rc, v, y);
                    w[ix][iu][iv][iy] = val;
                    z += val;
                }
            }
        }
    }
    let mut mean = 0.0;
    let mut second = 0.0;
    let mut norm = 0.0;
    let mut gap: f64 = 0.0;
    for ix in 0..2 {
        for iy in 0..2 {
            let pxy: f64 = (0..2)
                .flat_map(|iu| (0..2).map(move |iv| (iu, iv)))
                .map(|(iu, iv)| w[ix][iu][iv][iy])
                .sum::<f64>()
                / z;
            let pu = |iu: usize| (w[ix][iu][0][iy] + w[ix][iu][1][iy]) / (z * pxy);
            let pv = |iv: usize| (w[ix][0][iv][iy] + w[ix][1][iv][iy]) / (z * pxy);
            for iu in 0..2 {
                for iv in 0..2 {
                    let (x, u, v, y) = (sv[ix], sv[iu], sv[iv], sv[iy]);
                    // method 1: R552bx kernel formula
                    let l1 = kern(rb, u, v).ln() + kern(rd, x, y).ln()
                        - kern(rbc, u, y).ln()
                        - kern(rab, x, v).ln();
                    // method 2: direct conditional ratio
                    let puv = w[ix][iu][iv][iy] / (z * pxy);
                    let l2 = (puv / (pu(iu) * pv(iv))).ln();
                    gap = gap.max((l1 - l2).abs());
                    let rw = pxy * pu(iu) * pv(iv); // product reading R
                    mean += rw * l1;
                    second += rw * l1 * l1;
                    norm += rw * l1.exp();
                }
            }
        }
    }
    BridgeStats {
        mean_n: n * mean,
        var_n: n * (second - mean * mean),
        norm_check: norm,
        method_gap: gap,
    }
}

/// Exact maximal correlation of the two inner slices of a three-step bridge,
/// one coordinate, maximized over the four pin pairs.
fn bridge_angle(a: f64, b: f64, c: f64, tau: f64, n: f64) -> f64 {
    let rho = |t: f64| n.powf(-t / tau);
    let (ra, rb, rc) = (rho(a), rho(b), rho(c));
    let sv = [-1i32, 1];
    let mut best: f64 = 0.0;
    for &x in &sv {
        for &y in &sv {
            let mut p = [[0.0f64; 2]; 2];
            let mut z = 0.0;
            for (iu, &u) in sv.iter().enumerate() {
                for (iv, &v) in sv.iter().enumerate() {
                    let val = kern(ra, x, u) * kern(rb, u, v) * kern(rc, v, y);
                    p[iu][iv] = val;
                    z += val;
                }
            }
            for row in p.iter_mut() {
                for e in row.iter_mut() {
                    *e /= z;
                }
            }
            let p0 = p[0][0] + p[0][1];
            let q0 = p[0][0] + p[1][0];
            let det = p[0][0] * p[1][1] - p[0][1] * p[1][0];
            let corr = det.abs() / (p0 * (1.0 - p0) * q0 * (1.0 - q0)).sqrt();
            best = best.max(corr);
        }
    }
    best
}

fn normal_cdf(x: f64) -> f64 {
    // Abramowitz-Stegun 7.1.26 erf approximation (abs error < 1.5e-7).
    let t = 1.0 / (1.0 + 0.3275911 * (x.abs() / 2f64.sqrt()));
    let y = 1.0
        - (((((1.061405429 * t - 1.453152027) * t) + 1.421413741) * t - 0.284496736) * t
            + 0.254829592)
            * t
            * (-(x * x) / 2.0).exp();
    if x >= 0.0 {
        0.5 * (1.0 + y)
    } else {
        0.5 * (1.0 - y)
    }
}

fn run_t2() {
    println!("# T2 product family: case, tau, (a,b,c,e), n, n*Var_R(l), n*rho_b^2, n*E_R(l), -Var/2, norm-1, method gap, Phi-approx R(r<0.01)");
    let ns = [1e2, 1e4, 1e6, 1e8];
    let period = 24.0; // m = 24 sample spacings of unit stride
    let cases: [(&str, f64, f64, f64, f64); 5] = [
        ("i  node3 tau=2", 2.0, 1.0, 1.0, 1.0),
        ("ii node4 tau=2", 2.0, 1.0, 2.0, 1.0),
        ("iii node4 tau=4", 4.0, 1.0, 2.0, 1.0),
        ("iv node4 tau=3.9", 3.9, 1.0, 2.0, 1.0),
        ("v  node4 tau=6", 6.0, 1.0, 2.0, 1.0),
    ];
    for (name, tau, a, b, c) in cases.iter() {
        let e = period - a - b - c;
        for &n in ns.iter() {
            let s = bridge_stats(*a, *b, *c, e, *tau, n);
            let rb = n.powf(-b / tau);
            let sigma = s.var_n.sqrt();
            let prob = if sigma > 0.0 {
                normal_cdf(((0.01f64).ln() - s.mean_n) / sigma)
            } else {
                0.0
            };
            println!(
                "T2 {} tau={} ({},{},{},{}) n={:.0e} var={:.6e} n*rho_b^2={:.6e} mean={:.6e} -var/2={:.6e} norm-1={:.1e} gap={:.1e} R(r<0.01)~{:.4}",
                name, tau, a, b, c, e, n, s.var_n, n * rb * rb, s.mean_n, -s.var_n / 2.0,
                s.norm_check - 1.0, s.method_gap, prob
            );
        }
    }
    println!("# T2 short-bridge angle (a=b=c=1): tau, n, max-pin maximal correlation, n^(-1/tau)");
    for &tau in [2.0f64, 4.0].iter() {
        for &n in ns.iter() {
            println!(
                "T2angle tau={} n={:.0e} angle={:.6e} n^(-1/tau)={:.6e}",
                tau,
                n,
                bridge_angle(1.0, 1.0, 1.0, tau, n),
                n.powf(-1.0 / tau)
            );
        }
    }
}

// ---------------------------------------------------------------- T3

/// Dense symmetric eigenvalues by cyclic Jacobi rotations.
fn jacobi_min_eig(mut a: Vec<Vec<f64>>) -> f64 {
    let n = a.len();
    for _sweep in 0..100 {
        let mut off = 0.0;
        for i in 0..n {
            for j in (i + 1)..n {
                off += a[i][j] * a[i][j];
            }
        }
        if off < 1e-26 {
            break;
        }
        for p in 0..n {
            for q in (p + 1)..n {
                if a[p][q].abs() < 1e-300 {
                    continue;
                }
                let theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
                let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
                let t = if theta == 0.0 { 1.0 } else { t };
                let cs = 1.0 / (t * t + 1.0).sqrt();
                let sn = t * cs;
                for k in 0..n {
                    let akp = a[k][p];
                    let akq = a[k][q];
                    a[k][p] = cs * akp - sn * akq;
                    a[k][q] = sn * akp + cs * akq;
                }
                for k in 0..n {
                    let apk = a[p][k];
                    let aqk = a[q][k];
                    a[p][k] = cs * apk - sn * aqk;
                    a[q][k] = sn * apk + cs * aqk;
                }
            }
        }
    }
    (0..n).map(|i| a[i][i]).fold(f64::INFINITY, f64::min)
}

fn cholesky(q: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let n = q.len();
    let mut l = vec![vec![0.0; n]; n];
    for i in 0..n {
        for j in 0..=i {
            let mut s = q[i][j];
            for k in 0..j {
                s -= l[i][k] * l[j][k];
            }
            if i == j {
                l[i][j] = s.sqrt();
            } else {
                l[i][j] = s / l[j][j];
            }
        }
    }
    l
}

fn spd_inverse(q: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let n = q.len();
    let l = cholesky(q);
    let mut inv = vec![vec![0.0; n]; n];
    for col in 0..n {
        // solve L y = e_col, then L^T x = y
        let mut y = vec![0.0; n];
        for i in 0..n {
            let mut s = if i == col { 1.0 } else { 0.0 };
            for k in 0..i {
                s -= l[i][k] * y[k];
            }
            y[i] = s / l[i][i];
        }
        let mut x = vec![0.0; n];
        for i in (0..n).rev() {
            let mut s = y[i];
            for k in (i + 1)..n {
                s -= l[k][i] * x[k];
            }
            x[i] = s / l[i][i];
        }
        for i in 0..n {
            inv[i][col] = x[i];
        }
    }
    inv
}

/// Block heat-bath constant lambda_min(B Q) for a 1D Dirichlet chain.
/// Cells of n sites, physical cell side 1 (a = 1/n), r cells.
/// overlap=false: disjoint cells; overlap=true: R552bi blocks of n + n/2 sites.
fn block_constant_1d(n: usize, r: usize, mass: f64, overlap: bool) -> f64 {
    let h = if overlap { n / 2 } else { 0 };
    let size = r * n + h;
    let a = 1.0 / n as f64;
    let mut q = vec![vec![0.0; size]; size];
    for i in 0..size {
        q[i][i] = 2.0 / a + a * mass * mass;
        if i + 1 < size {
            q[i][i + 1] = -1.0 / a;
            q[i + 1][i] = -1.0 / a;
        }
    }
    let mut bmat = vec![vec![0.0; size]; size];
    for i in 0..r {
        let lo = i * n;
        let hi = lo + n + h;
        let sub: Vec<Vec<f64>> = (lo..hi).map(|s| q[s][lo..hi].to_vec()).collect();
        let inv = spd_inverse(&sub);
        for (ii, s) in (lo..hi).enumerate() {
            for (jj, t) in (lo..hi).enumerate() {
                bmat[s][t] += inv[ii][jj];
            }
        }
    }
    // M = C^T B C with Q = C C^T; eigenvalues of M are those of B Q.
    let c = cholesky(&q);
    let mut bc = vec![vec![0.0; size]; size];
    for i in 0..size {
        for j in 0..size {
            let mut s = 0.0;
            for k in j..size {
                s += bmat[i][k] * c[k][j];
            }
            bc[i][j] = s;
        }
    }
    let mut m = vec![vec![0.0; size]; size];
    for i in 0..size {
        for j in 0..size {
            let mut s = 0.0;
            for k in i..size {
                s += c[k][i] * bc[k][j];
            }
            m[i][j] = s;
        }
    }
    for i in 0..size {
        for j in (i + 1)..size {
            let avg = 0.5 * (m[i][j] + m[j][i]);
            m[i][j] = avg;
            m[j][i] = avg;
        }
    }
    jacobi_min_eig(m)
}

fn run_t3() {
    println!("# T3 1D Dirichlet chain: form, mass, r, n, g = lambda_min(BQ), n*g, r^2*g");
    for &(mass, r) in [(0.0f64, 4usize), (5.0, 4), (0.0, 8)].iter() {
        for &overlap in [false, true].iter() {
            for &n in [4usize, 8, 16, 32].iter() {
                if r * n + n / 2 > 300 {
                    continue;
                }
                let g = block_constant_1d(n, r, mass, overlap);
                println!(
                    "T3 {} m={} r={} n={} g={:.6e} n*g={:.4} r^2*g={:.4}",
                    if overlap { "overlap" } else { "disjoint" },
                    mass,
                    r,
                    n,
                    g,
                    n as f64 * g,
                    (r * r) as f64 * g
                );
            }
        }
    }
}

/// Post-registration diagnostic T2b: case (ii) mean with ln_1p logs.
fn run_t2b() {
    println!("# T2b post-registration diagnostic: case ii mean with ln_1p, n, n*E_R(l), -n*Var_R(l)/2");
    let (a, b, c, tau) = (1.0f64, 2.0f64, 1.0f64, 2.0f64);
    for &n in [1e6f64, 1e8].iter() {
        let rho = |t: f64| n.powf(-t / tau);
        let (ra, rb, rc, re) = (rho(a), rho(b), rho(c), rho(24.0 - a - b - c));
        let (rd, rbc, rab) = (rho(a + b + c), rho(b + c), rho(a + b));
        let sv = [-1i32, 1];
        let mut w = [[[[0.0f64; 2]; 2]; 2]; 2];
        let mut z = 0.0;
        for (ix, &x) in sv.iter().enumerate() {
            for (iu, &u) in sv.iter().enumerate() {
                for (iv, &v) in sv.iter().enumerate() {
                    for (iy, &y) in sv.iter().enumerate() {
                        let val = kern(re, y, x) * kern(ra, x, u) * kern(rb, u, v) * kern(rc, v, y);
                        w[ix][iu][iv][iy] = val;
                        z += val;
                    }
                }
            }
        }
        let (mut mean, mut second) = (0.0, 0.0);
        for ix in 0..2 {
            for iy in 0..2 {
                let pxy: f64 = (0..2)
                    .flat_map(|iu| (0..2).map(move |iv| (iu, iv)))
                    .map(|(iu, iv)| w[ix][iu][iv][iy])
                    .sum::<f64>()
                    / z;
                for iu in 0..2 {
                    for iv in 0..2 {
                        let (x, u, v, y) = (sv[ix], sv[iu], sv[iv], sv[iy]);
                        let pu = (w[ix][iu][0][iy] + w[ix][iu][1][iy]) / (z * pxy);
                        let pv = (w[ix][0][iv][iy] + w[ix][1][iv][iy]) / (z * pxy);
                        let l = log_kern(rb, u, v) + log_kern(rd, x, y)
                            - log_kern(rbc, u, y)
                            - log_kern(rab, x, v);
                        let rw = pxy * pu * pv;
                        mean += rw * l;
                        second += rw * l * l;
                    }
                }
            }
        }
        println!(
            "T2b n={:.0e} mean={:.6e} -var/2={:.6e}",
            n,
            n * mean,
            -n * (second - mean * mean) / 2.0
        );
    }
}

// ---------------------------------------------------------------- T4
// Registered after T1-T3 and before its own run. Four-dimensional seam test.

/// 1D Dirichlet data on a box of side `len`: for each mode k, the squared
/// coefficient of the observable profile and the eigenvalue 4 sin^2(pi k/(2(len+1))).
/// `profile[x-1]` is the weight at site x (1-based); zero outside its support.
fn dirichlet_1d(len: usize, profile: &[f64]) -> (Vec<f64>, Vec<f64>) {
    let l1 = (len + 1) as f64;
    let norm = (2.0 / l1).sqrt();
    let mut coef2 = Vec::with_capacity(len);
    let mut eig = Vec::with_capacity(len);
    for k in 1..=len {
        let mut s = 0.0;
        for (i, &w) in profile.iter().enumerate() {
            if w != 0.0 {
                let x = (i + 1) as f64;
                s += w * norm * (PI * k as f64 * x / l1).sin();
            }
        }
        coef2.push(s * s);
        let e = (PI * k as f64 / (2.0 * l1)).sin();
        eig.push(4.0 * e * e);
    }
    (coef2, eig)
}

/// Variance (up to the common factor a^4) of sum_x c(x) X_x for a Dirichlet
/// box with separable coefficients: direction 1 a point mass at `s`,
/// directions 2..4 the smearing profile. Precision L + mass2 (lattice units).
fn box_variance(len1: usize, s: usize, len_t: usize, profile_t: &[f64], mass2: f64) -> f64 {
    let mut point = vec![0.0; len1];
    point[s - 1] = 1.0;
    let (a1, e1) = dirichlet_1d(len1, &point);
    let (at, et) = dirichlet_1d(len_t, profile_t);
    let mut total = 0.0;
    for k1 in 0..len1 {
        if a1[k1] == 0.0 {
            continue;
        }
        for k2 in 0..len_t {
            let p12 = a1[k1] * at[k2];
            let d12 = e1[k1] + et[k2] + mass2;
            for k3 in 0..len_t {
                let p123 = p12 * at[k3];
                let d123 = d12 + et[k3];
                let mut inner = 0.0;
                for k4 in 0..len_t {
                    inner += at[k4] / (d123 + et[k4]);
                }
                total += p123 * inner;
            }
        }
    }
    total
}

fn run_t4() {
    println!("# T4 4D seam test: mass m (cell side 1), n, R_disj, R_ov, ratios to previous n");
    for &m in [0.0f64, 5.0].iter() {
        let mut prev: Option<(f64, f64)> = None;
        for &n in [4usize, 8, 16, 32, 64].iter() {
            let mass2 = (m / n as f64).powi(2);
            let beta: Vec<f64> = (1..=n)
                .map(|j| (PI * j as f64 / (n as f64 + 1.0)).sin().powi(2))
                .collect();
            // disjoint cell: box side n, face layer s = n, smearing on 1..n
            let v_cell = box_variance(n, n, n, &beta, mass2);
            // R552bi block: side n + n/2, face layer s = n, smearing on 1..n
            let side_ov = n + n / 2;
            let mut prof_ov = vec![0.0; side_ov];
            prof_ov[..n].copy_from_slice(&beta);
            let v_ov = box_variance(side_ov, n, side_ov, &prof_ov, mass2);
            // reference box B: side 3n, cell at n+1..2n, face layer s = 2n
            let side_b = 3 * n;
            let mut prof_b = vec![0.0; side_b];
            prof_b[n..2 * n].copy_from_slice(&beta);
            let v_b = box_variance(side_b, 2 * n, side_b, &prof_b, mass2);
            let rd = v_cell / v_b;
            let ro = v_ov / v_b;
            let (qd, qo) = match prev {
                Some((pd, po)) => (rd / pd, ro / po),
                None => (f64::NAN, f64::NAN),
            };
            println!(
                "T4 m={} n={} R_disj={:.6e} R_ov={:.6e} R_disj(n)/R_disj(n/2)={:.4} R_ov(n)/R_ov(n/2)={:.4} n*R_disj={:.4}",
                m, n, rd, ro, qd, qo, n as f64 * rd
            );
            prev = Some((rd, ro));
        }
    }
}

/// Post-registration diagnostic T4b (added after the T4 run): one more mesh
/// point n = 128, massless, to separate R_disj ~ c/n from (log n)/n.
fn run_t4b() {
    println!("# T4b post-registration diagnostic: m=0, n=128, n*R_disj");
    let n = 128usize;
    let beta: Vec<f64> = (1..=n)
        .map(|j| (PI * j as f64 / (n as f64 + 1.0)).sin().powi(2))
        .collect();
    let v_cell = box_variance(n, n, n, &beta, 0.0);
    let side_b = 3 * n;
    let mut prof_b = vec![0.0; side_b];
    prof_b[n..2 * n].copy_from_slice(&beta);
    let v_b = box_variance(side_b, 2 * n, side_b, &prof_b, 0.0);
    let rd = v_cell / v_b;
    println!("T4b m=0 n={} R_disj={:.6e} n*R_disj={:.4}", n, rd, n as f64 * rd);
}

fn main() {
    run_t1();
    run_t2();
    run_t3();
    run_t2b();
    run_t4();
    if std::env::args().any(|a| a == "--t4b") {
        run_t4b();
    }
}
