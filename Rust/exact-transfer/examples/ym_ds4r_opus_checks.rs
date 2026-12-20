//! YM-DS4r-opus review checks (registration
//! docs/plans/yang-mills-mass-gap/ledger/evidence/YM-DS4r-opus/registration.md).
//!
//! Standard library only, double precision. These are validations of the DS4/DS4b
//! analytic inequalities and an independent recomputation of the DS4c/DS4d size
//! arithmetic. They are not certificates and do not recompute the hereditary rows.

use std::f64::consts::PI;

type V4 = [f64; 4];
type M4 = [[f64; 4]; 4];

fn dot(a: &V4, b: &V4) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3]
}
fn norm(a: &V4) -> f64 {
    dot(a, a).sqrt()
}
fn add(a: &V4, b: &V4) -> V4 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2], a[3] + b[3]]
}
fn sub(a: &V4, b: &V4) -> V4 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2], a[3] - b[3]]
}
fn scale(k: f64, a: &V4) -> V4 {
    [k * a[0], k * a[1], k * a[2], k * a[3]]
}
/// P_u v for a unit vector u.
fn project(u: &V4, v: &V4) -> V4 {
    sub(v, &scale(dot(u, v), u))
}

/// Z(s) and its first three derivatives, Z(s)=sum_m s^m/(4^m m!(m+1)!), 80 terms.
fn z_series(s: f64) -> [f64; 4] {
    let mut z = [0.0f64; 4];
    let mut a = 1.0f64;
    let (mut p0, mut p1, mut p2, mut p3) = (1.0f64, 0.0f64, 0.0f64, 0.0f64);
    for m in 0..80u32 {
        let mf = m as f64;
        z[0] += a * p0;
        z[1] += a * mf * p1;
        z[2] += a * mf * (mf - 1.0) * p2;
        z[3] += a * mf * (mf - 1.0) * (mf - 2.0) * p3;
        p3 = p2;
        p2 = p1;
        p1 = p0;
        p0 *= s;
        a /= 4.0 * (mf + 1.0) * (mf + 2.0);
    }
    z
}

/// (phi, phi', phi'', phi''') at s, phi = log Z.
fn phi_derivs(s: f64) -> [f64; 4] {
    let z = z_series(s);
    let p1 = z[1] / z[0];
    let r2 = z[2] / z[0];
    let r3 = z[3] / z[0];
    [z[0].ln(), p1, r2 - p1 * p1, r3 - 3.0 * p1 * r2 + 2.0 * p1 * p1 * p1]
}

/// (phi, phi') at s with 24 terms, for s <= 10 (quadrature use).
fn phi01(s: f64) -> (f64, f64) {
    let mut z0 = 0.0f64;
    let mut z1 = 0.0f64;
    let mut a = 1.0f64;
    let mut p0 = 1.0f64;
    let mut p1 = 0.0f64;
    for m in 0..24u32 {
        let mf = m as f64;
        z0 += a * p0;
        z1 += a * mf * p1;
        p1 = p0;
        p0 *= s;
        a /= 4.0 * (mf + 1.0) * (mf + 2.0);
    }
    (z0.ln(), z1 / z0)
}

fn hess_apply(x: &V4, v: &V4) -> V4 {
    let d = phi_derivs(dot(x, x));
    add(&scale(2.0 * d[1], v), &scale(4.0 * d[2] * dot(x, v), x))
}

fn l_diff(rho: f64, beta: f64) -> f64 {
    rho / 48.0 + beta / 96.0 + rho.powi(3) / 384.0 + rho * rho * beta / 256.0
        + rho * beta * beta / 384.0 + beta.powi(3) / 1536.0
}

struct Rng(u64);
impl Rng {
    fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    fn uniform(&mut self) -> f64 {
        ((self.next_u64() >> 11) as f64) * (1.0 / (1u64 << 53) as f64)
    }
    fn gauss(&mut self) -> f64 {
        let u1 = self.uniform().max(1e-300);
        let u2 = self.uniform();
        (-2.0 * u1.ln()).sqrt() * (2.0 * PI * u2).cos()
    }
    fn unit(&mut self) -> V4 {
        loop {
            let v = [self.gauss(), self.gauss(), self.gauss(), self.gauss()];
            let n = norm(&v);
            if n > 1e-12 {
                return scale(1.0 / n, &v);
            }
        }
    }
}

/// Largest eigenvalue of a symmetric 4x4 matrix by cyclic Jacobi rotations.
fn sym_max_eig(m: &M4) -> f64 {
    let mut a = *m;
    for _ in 0..100 {
        let mut off = 0.0;
        for p in 0..4 {
            for q in (p + 1)..4 {
                off += a[p][q] * a[p][q];
            }
        }
        if off < 1e-32 {
            break;
        }
        for p in 0..4 {
            for q in (p + 1)..4 {
                if a[p][q].abs() < 1e-300 {
                    continue;
                }
                let theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
                let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for k in 0..4 {
                    let akp = a[k][p];
                    let akq = a[k][q];
                    a[k][p] = c * akp - s * akq;
                    a[k][q] = s * akp + c * akq;
                }
                for k in 0..4 {
                    let apk = a[p][k];
                    let aqk = a[q][k];
                    a[p][k] = c * apk - s * aqk;
                    a[q][k] = s * apk + c * aqk;
                }
            }
        }
    }
    (0..4).map(|i| a[i][i]).fold(f64::NEG_INFINITY, f64::max)
}

/// Largest singular value of a 4x4 matrix.
fn max_singular(b: &M4) -> f64 {
    let mut btb = [[0.0f64; 4]; 4];
    for i in 0..4 {
        for j in 0..4 {
            for k in 0..4 {
                btb[i][j] += b[k][i] * b[k][j];
            }
        }
    }
    sym_max_eig(&btb).max(0.0).sqrt()
}

// ---------------------------------------------------------------- A
struct TrueConstants {
    lambda_true: f64,
}

fn check_a(beta: f64) -> (bool, TrueConstants) {
    let r6 = 6.0 * beta;
    let r5 = 5.0 * beta;
    let u = 1.0 + (r6 * r6 + 9.0).sqrt();
    let lam_lb = (8.0 - u) / (u * u);
    let grad_ub = r5 / (1.0 + (r5 * r5 + 9.0).sqrt());
    let m_ub = r6 / 16.0;
    let n = 20000;
    let mut lam_true = f64::INFINITY;
    let mut eig_max = f64::NEG_INFINITY;
    let mut third_max = 0.0f64;
    let mut sign_ok = true;
    for i in 0..=n {
        let r = r6 * i as f64 / n as f64;
        let s = r * r;
        let d = phi_derivs(s);
        let e1 = 2.0 * d[1];
        let e2 = 2.0 * d[1] + 4.0 * s * d[2];
        lam_true = lam_true.min(e1.min(e2));
        eig_max = eig_max.max(e1.max(e2));
        let p = 12.0 * r * d[2];
        let gam = 8.0 * r * r * r * d[3];
        if p > 0.0 || gam < 0.0 {
            sign_ok = false;
        }
        let mut tm = (p + gam).abs();
        for k in 0..=2000 {
            let t = k as f64 / 2000.0;
            tm = tm.max((p * t + gam * t * t * t).abs());
        }
        if gam > 0.0 {
            let t2 = -p / (3.0 * gam);
            if t2 > 0.0 && t2 <= 1.0 {
                let t = t2.sqrt();
                tm = tm.max((p * t + gam * t * t * t).abs());
            }
        }
        third_max = third_max.max(tm);
    }
    let mut grad_max = 0.0f64;
    for i in 0..=n {
        let r = r5 * i as f64 / n as f64;
        let d = phi_derivs(r * r);
        grad_max = grad_max.max(2.0 * r * d[1]);
    }
    let ok = sign_ok
        && lam_true >= lam_lb
        && eig_max <= 0.25 + 1e-15
        && grad_max <= grad_ub
        && third_max <= m_ub;
    println!(
        "A beta={beta} lambda_true={lam_true:.12} lambda_lb={lam_lb:.12} eig_max={eig_max:.15} \
         grad_true={grad_max:.12} grad_ub={grad_ub:.12} third_true={third_max:.12} third_ub={m_ub:.12} \
         signs_P<=0<=Gamma={sign_ok} pass={ok}"
    );
    (ok, TrueConstants { lambda_true: lam_true })
}

// ---------------------------------------------------------------- B
fn dh_proj_norm(x: &V4, delta: &V4, u: &V4) -> f64 {
    let d = phi_derivs(dot(x, x));
    let xd = dot(x, delta);
    let xu = dot(x, u);
    let du = dot(delta, u);
    let mut v = scale(4.0 * d[2] * xd, u);
    v = add(&v, &scale(8.0 * d[3] * xd * xu, x));
    v = add(&v, &scale(4.0 * d[2] * xu, delta));
    v = add(&v, &scale(4.0 * d[2] * du, x));
    norm(&project(u, &v))
}

fn check_b(rng: &mut Rng) -> bool {
    let mut worst = 0.0f64;
    let mut worst_r = 0.0;
    let bound = |r: f64| r / 48.0 + r.powi(3) / 384.0;
    for _ in 0..2_000_000 {
        let r = 2.6 * rng.uniform();
        if r < 1e-9 {
            continue;
        }
        let x = scale(r, &rng.unit());
        let u = rng.unit();
        let delta = rng.unit();
        let ratio = dh_proj_norm(&x, &delta, &u) / bound(r);
        if ratio > worst {
            worst = ratio;
            worst_r = r;
        }
    }
    // Structured cases: u=e0, w=e1 orthogonal, x at angles 0, pi/4, pi/2 to u.
    let e = [[1.0, 0.0, 0.0, 0.0], [0.0, 1.0, 0.0, 0.0], [0.0, 0.0, 1.0, 0.0]];
    let mut worst_struct = 0.0f64;
    for k in 1..=520 {
        let r = 0.005 * k as f64;
        for &ang in &[0.0, PI / 4.0, PI / 2.0, 0.3, 1.2] {
            let x = add(&scale(r * f64::cos(ang), &e[0]), &scale(r * f64::sin(ang), &e[1]));
            for delta in [e[0], e[1], e[2], scale(0.5f64.sqrt(), &add(&e[0], &e[1]))] {
                let ratio = dh_proj_norm(&x, &delta, &e[0]) / bound(r);
                worst_struct = worst_struct.max(ratio);
            }
        }
    }
    let ok = worst <= 1.0 + 1e-9 && worst_struct <= 1.0 + 1e-9;
    println!(
        "B random_max_ratio={worst:.12} at |x|={worst_r:.6} structured_max_ratio={worst_struct:.12} pass={ok}"
    );
    ok
}

// ---------------------------------------------------------------- C
fn check_c(beta: f64, rng: &mut Rng) -> bool {
    let mut worst = 0.0f64;
    let mut worst_rho = 0.0;
    for _ in 0..1_000_000 {
        let rho = 5.0 * beta * rng.uniform();
        let c = scale(rho, &rng.unit());
        let cdot = rng.unit();
        let u = rng.unit();
        let y = add(&c, &scale(beta, &u));
        let diff = sub(&hess_apply(&y, &cdot), &hess_apply(&c, &cdot));
        let grad = project(&u, &scale(beta, &diff));
        let ratio = norm(&grad) / (beta * beta * l_diff(rho, beta));
        if ratio > worst {
            worst = ratio;
            worst_rho = rho;
        }
    }
    let ok = worst <= 1.0 + 1e-9;
    println!("C beta={beta} max_ratio={worst:.12} at rho={worst_rho:.6} pass={ok}");
    ok
}

// ---------------------------------------------------------------- D
fn check_d(beta: f64, lambda_true: f64) -> bool {
    let w_rad = 121.0 * beta.powi(4) / 384.0;
    let w_hess = beta * beta * (0.25 - lambda_true) / 2.0;
    let mut worst_rad = 0.0f64;
    let mut worst_osc = 0.0f64;
    for i in 0..=2000 {
        let rho = 5.0 * beta * i as f64 / 2000.0;
        let d0 = phi_derivs(rho * rho);
        let mut lo = f64::INFINITY;
        let mut hi = f64::NEG_INFINITY;
        for k in 0..=4000 {
            let th = PI * k as f64 / 4000.0;
            let cs = th.cos();
            let s = rho * rho + beta * beta + 2.0 * beta * rho * cs;
            let r = phi_derivs(s)[0] - d0[0] - beta * 2.0 * d0[1] * rho * cs;
            lo = lo.min(r);
            hi = hi.max(r);
        }
        let osc = hi - lo;
        worst_osc = worst_osc.max(osc);
        worst_rad = worst_rad.max(osc / w_rad);
    }
    let ok = worst_osc <= w_rad * (1.0 + 1e-9) && worst_osc <= w_hess * (1.0 + 1e-9);
    println!(
        "D beta={beta} max_osc={worst_osc:.6e} omega_rad={w_rad:.6e} omega_hess_true={w_hess:.6e} \
         max_osc/omega_rad={worst_rad:.6} pass={ok}"
    );
    ok
}

// ---------------------------------------------------------------- E
/// Author's 10^-6 rounded square-root enclosure: floor(sqrt(q) 10^6)/10^6 and +10^-6.
fn sqrt_lo_hi(q: f64) -> (f64, f64) {
    let y = q * 1e12;
    let mut lo = y.sqrt().floor();
    while lo * lo > y {
        lo -= 1.0;
    }
    while (lo + 1.0) * (lo + 1.0) <= y {
        lo += 1.0;
    }
    (lo / 1e6, (lo + 1.0) / 1e6)
}

#[derive(Clone, Copy)]
struct Coeffs {
    direct: [f64; 7],
    same: [f64; 7],
    different: [f64; 7],
    s: [f64; 7],
}

fn author_style_params(beta: f64, exact_exp: bool) -> (Coeffs, [f64; 7]) {
    let radius = 6.0 * beta;
    let upper_u = 1.0 + sqrt_lo_hi(9.0 + radius * radius).1;
    let lower_hessian = (8.0 - upper_u) / (upper_u * upper_u);
    let gradient = 5.0 * beta / (1.0 + sqrt_lo_hi(9.0 + 25.0 * beta * beta).0);
    let mut third = radius / 16.0;
    if radius <= 2.088 {
        let (lv, uv) = sqrt_lo_hi(radius * radius + 6.25);
        let (lower_v, upper_v) = (1.5 + lv, 1.5 + uv);
        let source_third = (radius / 24.0)
            .max(radius * (5.0 * upper_v + 8.0) / ((lower_v + 1.0) * lower_v.powi(3)));
        third = third.min(source_third);
    }
    let omega = (beta * beta * (0.25 - lower_hessian) / 2.0).min(121.0 * beta.powi(4) / 384.0);
    let tangent_same =
        11.0 * beta / 96.0 + (25.0 / 768.0 + 5.0 / 576.0 + 1.0 / 1536.0) * beta.powi(3);
    let mut bins = Vec::new();
    for i in 0..64 {
        let lower = 5.0 * beta * i as f64 / 64.0;
        let upper = 5.0 * beta * (i + 1) as f64 / 64.0;
        let field = 1.0 / (1.0 + sqrt_lo_hi(9.0 + lower * lower).0);
        bins.push((field, l_diff(upper, beta)));
    }
    let mut co = Coeffs { direct: [0.0; 7], same: [0.0; 7], different: [0.0; 7], s: [0.0; 7] };
    let mut fine_sup = [0.0f64; 7];
    for r in 0..7 {
        let x = r as f64 * omega;
        let (e, root) = if exact_exp {
            (x.exp(), (1.0f64 / 12.0).sqrt())
        } else {
            (1.0 + x + x * x, 0.289)
        };
        let s = 0.25 + (e - 1.0) * e * root;
        co.s[r] = s;
        co.direct[r] = beta * s;
        co.same[r] = beta * s * gradient + 5.0 / 3.0 * beta.powi(3) * tangent_same * e;
        let original = beta * beta * s / 4.0 + beta.powi(3) * third * e / 3.0;
        let radius_bound = bins
            .iter()
            .map(|&(f, l)| beta * beta * s * f + beta.powi(3) * e * l / 3.0)
            .fold(f64::NEG_INFINITY, f64::max);
        co.different[r] = original.min(radius_bound);
        let n = 200_000;
        let mut sup = f64::NEG_INFINITY;
        for i in 0..=n {
            let rho = 5.0 * beta * i as f64 / n as f64;
            let val = beta * beta * s / (1.0 + (rho * rho + 9.0).sqrt())
                + beta.powi(3) * e * l_diff(rho, beta) / 3.0;
            sup = sup.max(val);
        }
        fine_sup[r] = sup;
        if !exact_exp {
            let ok = radius_bound >= sup;
            println!(
                "E beta={beta} r={r} t={:.15} C={:.15} D_64bin={radius_bound:.15} D_fine_sup={sup:.15} \
                 D_original={original:.15} D_used={:.15} slack_rel={:.3e} enclosure_ok={ok}",
                co.direct[r],
                co.same[r],
                co.different[r],
                radius_bound / sup - 1.0
            );
        }
    }
    (co, fine_sup)
}

fn check_e() -> (bool, Coeffs, Coeffs) {
    let (c32, _) = author_style_params(0.32, false);
    let (c37, _) = author_style_params(0.37, false);
    let mut ok = true;
    // Enclosure verdict: the 64-bin maximum must dominate the fine-grid supremum.
    for beta in [0.32, 0.37] {
        let (co, fine) = author_style_params(beta, false);
        for r in 0..7 {
            // different = min(original, 64-bin); compare the 64-bin part again
            let radius = 5.0 * beta;
            let mut bin_max = f64::NEG_INFINITY;
            let e = {
                let x = r as f64 * omega_of(beta);
                1.0 + x + x * x
            };
            for i in 0..64 {
                let lower = radius * i as f64 / 64.0;
                let upper = radius * (i + 1) as f64 / 64.0;
                let field = 1.0 / (1.0 + sqrt_lo_hi(9.0 + lower * lower).0);
                bin_max = bin_max
                    .max(beta * beta * co.s[r] * field + beta.powi(3) * e * l_diff(upper, beta) / 3.0);
            }
            if bin_max < fine[r] {
                ok = false;
            }
        }
    }
    let printed = [0.081907530394901f64, 0.031904000183736, 0.006654503919191];
    let mine = [c32.direct[6], c32.same[6], c32.different[6]];
    let mut agree = true;
    for k in 0..3 {
        if ((mine[k] - printed[k]) / printed[k]).abs() > 1e-12 {
            agree = false;
        }
    }
    let (x32, _) = author_style_params(0.32, true);
    let (x37, _) = author_style_params(0.37, true);
    println!(
        "E printed .32 r=6 t,C,D agree to 1e-12: {agree} (mine {:.15} {:.15} {:.15})",
        mine[0], mine[1], mine[2]
    );
    println!(
        "E exact-exponential .32 r=6 t={:.15} C={:.15} D={:.15}; .37 r=6 t={:.15} C={:.15} D={:.15}",
        x32.direct[6], x32.same[6], x32.different[6], x37.direct[6], x37.same[6], x37.different[6]
    );
    println!(
        "E universal .32 margin 2(C-t)+15D conservative={:.6e} exact-exp={:.6e}",
        2.0 * (c32.same[6] - c32.direct[6]) + 15.0 * c32.different[6],
        2.0 * (x32.same[6] - x32.direct[6]) + 15.0 * x32.different[6]
    );
    let pass = ok && agree;
    println!("E pass={pass}");
    (pass, c32, c37)
}

fn omega_of(beta: f64) -> f64 {
    let radius = 6.0 * beta;
    let upper_u = 1.0 + sqrt_lo_hi(9.0 + radius * radius).1;
    let lower_hessian = (8.0 - upper_u) / (upper_u * upper_u);
    (beta * beta * (0.25 - lower_hessian) / 2.0).min(121.0 * beta.powi(4) / 384.0)
}

// ---------------------------------------------------------------- F
struct Quad {
    pts: Vec<V4>,
    w: Vec<f64>,
}

/// Gauss-Legendre nodes and weights on [-1,1] (Newton iteration on P_n).
fn gauss_legendre(n: usize) -> Vec<(f64, f64)> {
    let mut out = Vec::with_capacity(n);
    for i in 0..n {
        let mut x = (PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos();
        let mut dp = 1.0;
        for _ in 0..100 {
            let mut p0 = 1.0f64;
            let mut p1 = x;
            for k in 2..=n {
                let kf = k as f64;
                let p2 = ((2.0 * kf - 1.0) * x * p1 - (kf - 1.0) * p0) / kf;
                p0 = p1;
                p1 = p2;
            }
            dp = n as f64 * (x * p1 - p0) / (x * x - 1.0);
            let dx = p1 / dp;
            x -= dx;
            if dx.abs() < 1e-16 {
                break;
            }
        }
        out.push((x, 2.0 / ((1.0 - x * x) * dp * dp)));
    }
    out
}

/// Midpoint in psi (weight sin^2 psi) and phi; Gauss-Legendre in w = cos(theta).
fn build_quad(np: usize, nt: usize, nf: usize) -> Quad {
    let mut pts = Vec::with_capacity(np * nt * nf);
    let mut w = Vec::with_capacity(np * nt * nf);
    let gl = gauss_legendre(nt);
    for i in 0..np {
        let psi = (i as f64 + 0.5) * PI / np as f64;
        for &(ct, wt) in &gl {
            let st = (1.0 - ct * ct).sqrt();
            for k in 0..nf {
                let ph = (k as f64 + 0.5) * 2.0 * PI / nf as f64;
                pts.push([
                    psi.cos(),
                    psi.sin() * ct,
                    psi.sin() * st * ph.cos(),
                    psi.sin() * st * ph.sin(),
                ]);
                w.push(psi.sin().powi(2) * wt);
            }
        }
    }
    Quad { pts, w }
}

struct Response {
    f1: f64,
    f2: f64,
    f3: f64,
}

fn one_site(q: &Quad, beta: f64, a: &V4, cs: &[V4]) -> Response {
    let n = q.pts.len();
    let mut expo = vec![0.0f64; n];
    let mut grads = vec![[0.0f64; 4]; n];
    for i in 0..n {
        let x = &q.pts[i];
        let mut e = dot(x, a);
        for (m, c) in cs.iter().enumerate() {
            let y = add(c, &scale(beta, x));
            let (ph, d1) = phi01(dot(&y, &y));
            e += ph;
            if m == 0 {
                grads[i] = scale(2.0 * d1, &y);
            }
        }
        expo[i] = e;
    }
    let emax = expo.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    let mut p = vec![0.0f64; n];
    let mut total = 0.0;
    for i in 0..n {
        p[i] = q.w[i] * (expo[i] - emax).exp();
        total += p[i];
    }
    let mut mx = [0.0f64; 4];
    let mut mg = [0.0f64; 4];
    for i in 0..n {
        p[i] /= total;
        mx = add(&mx, &scale(p[i], &q.pts[i]));
        mg = add(&mg, &scale(p[i], &grads[i]));
    }
    let mut cxx = [[0.0f64; 4]; 4];
    let mut cxg = [[0.0f64; 4]; 4];
    for i in 0..n {
        let dx = sub(&q.pts[i], &mx);
        let dg = sub(&grads[i], &mg);
        for r in 0..4 {
            for s in 0..4 {
                cxx[r][s] += p[i] * dx[r] * dx[s];
                cxg[r][s] += p[i] * dx[r] * dg[s];
            }
        }
    }
    let f1 = sym_max_eig(&cxx);
    let c1 = cs[0];
    let rho = norm(&c1);
    let f2 = if rho > 0.0 {
        let chat = scale(1.0 / rho, &c1);
        let mut b = [[0.0f64; 4]; 4];
        for r in 0..4 {
            for s in 0..4 {
                let mut v = 0.0;
                for k in 0..4 {
                    let pks = if k == s { 1.0 } else { 0.0 } - chat[k] * chat[s];
                    v += cxg[r][k] * pks;
                }
                b[r][s] = v;
            }
        }
        rho * max_singular(&b)
    } else {
        0.0
    };
    let f3 = beta * max_singular(&cxg);
    Response { f1, f2, f3 }
}

fn check_f(c32: &Coeffs, c37: &Coeffs, rng: &mut Rng) -> bool {
    let q = build_quad(64, 48, 96);
    // Self-test: uniform law has covariance I/4.
    let uni = one_site(&q, 0.0, &[0.0; 4], &[[0.0; 4]]);
    println!("F self-test uniform max eigenvalue of Cov(x) = {:.15} (exact 0.25)", uni.f1);
    let mut ok = (uni.f1 - 0.25).abs() < 1e-12;
    let e = [
        [1.0, 0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0, 0.0],
        [0.0, 0.0, 1.0, 0.0],
        [0.0, 0.0, 0.0, 1.0],
    ];
    for (beta, co) in [(0.32, c32), (0.37, c37)] {
        for r in [1usize, 6] {
            let mut worst = [0.0f64; 3];
            let mut cfg_count = 0;
            for &mag in &[0.0, 2.5 * beta, 5.0 * beta] {
                for mode in 0..5 {
                    let mut cs = Vec::new();
                    for i in 0..r {
                        let dir = match mode {
                            0 => e[0],
                            1 => {
                                if i % 2 == 0 {
                                    e[0]
                                } else {
                                    scale(-1.0, &e[0])
                                }
                            }
                            2 => e[1],
                            _ => rng.unit(),
                        };
                        cs.push(scale(mag, &dir));
                    }
                    let amag = (6 - r) as f64 * beta;
                    let a_list: Vec<V4> = if r == 6 {
                        vec![[0.0; 4]]
                    } else {
                        vec![
                            [0.0; 4],
                            scale(amag, &e[0]),
                            scale(-amag, &e[0]),
                            scale(amag, &e[1]),
                        ]
                    };
                    for a in &a_list {
                        let resp = one_site(&q, beta, a, &cs);
                        cfg_count += 1;
                        let ratios = [
                            resp.f1 / co.s[r],
                            resp.f2 / co.same[r],
                            resp.f3 / co.different[r],
                        ];
                        for k in 0..3 {
                            worst[k] = worst[k].max(ratios[k]);
                        }
                    }
                }
            }
            let pass = worst.iter().all(|&w| w <= 1.0 + 1e-8);
            ok &= pass;
            println!(
                "F beta={beta} r={r} configs={cfg_count} max observed/bound: direct(s)={:.6} same(C)={:.6} \
                 distinct(D)={:.6} pass={pass}",
                worst[0], worst[1], worst[2]
            );
        }
    }
    ok
}

// ---------------------------------------------------------------- G
fn exp_up(x: f64) -> f64 {
    1.0 + x + x * x
}

struct SizeOut {
    k0: f64,
    kl: f64,
    sl: f64,
    rtail: f64,
    j: u64,
    n_c: f64,
    r0: u64,
    s_star: u64,
    deficit: f64,
    n_d: u64,
    cf: f64,
    rn4: f64,
    delta: f64,
}

fn r_over_n4(n: f64, r0: f64, q: f64) -> f64 {
    let m = n + 1.0 + r0;
    let s0 = q / (1.0 - q);
    let s1 = q / (1.0 - q).powi(2);
    let s2 = q * (1.0 + q) / (1.0 - q).powi(3);
    let s3 = q * (1.0 + 4.0 * q + q * q) / (1.0 - q).powi(4);
    ((2.0 * n + 2.0 * r0 + 3.0).powi(4)
        + 80.0 * (m.powi(3) * s0 + 3.0 * m * m * s1 + 3.0 * m * s2 + s3))
        / n.powi(4)
}

fn sizes(beta: f64, alpha: f64, zeta: f64, ell: f64, big_t: f64) -> SizeOut {
    let t = beta / 4.0;
    let i_inj = zeta * alpha.max(18.0 * big_t);
    let e1 = exp_up(ell);
    let e2 = exp_up(2.0 * ell);
    let k0 = (1.0 + 6.0 * t) * i_inj / (1.0 - alpha) + 6.0 * t;
    let kl = (1.0 + 6.0 * t * e1) * i_inj * e2 / (1.0 - alpha * e2) + 6.0 * t * e1;
    let q = 1.0 / (1.0 + ell);
    let sl = 2.0 * kl * exp_up(1.5 * ell) / (1.0 - q).powi(2);
    let s3 = (1.0 + 4.0 * q + q * q) / (1.0 - q).powi(4) - 1.0;
    let rtail = 640.0 * kl * exp_up(ell / 2.0) * s3;
    let lq = q.ln();
    let first = |thr: f64, offset: u64, minimum: u64| -> u64 {
        // smallest integer n>=minimum with kl q^(n-offset) <= thr
        let mut n = minimum;
        while kl * ((n as f64 - offset as f64) * lq).exp() > thr {
            n += 1;
        }
        n
    };
    let j = first(0.01, 1, 1);
    let n_c_raw = 30f64.max(36.0 * k0).max(rtail).max(sl + 2.0 * j as f64 - 1.0 + 80000.0 * j as f64);
    let mut n_c = n_c_raw.ceil();
    if n_c % 2.0 != 0.0 {
        n_c += 1.0;
    }
    let r0 = first(1.0, 1, 1);
    let s_star = first(ell, 4, 4);
    let deficit = s_star as f64 - 1.0 + 2.0 * ell * q / (1.0 - q).powi(2);
    let thr = (198.0 * k0).max(deficit + 2.0 * j as f64 - 1.0 + 8.0 * j as f64 / (0.19f64 * 0.19));
    let mut n_d = thr.ceil() as u64;
    if n_d % 2 == 1 {
        n_d += 1;
    }
    while r_over_n4(n_d as f64, r0 as f64, q) > 18.0 {
        n_d += 2;
    }
    let nf = n_d as f64;
    let cf = 1.0 / (1.0 - k0 * (18.0 / nf - 3.0 / (nf * nf)));
    let rn4 = r_over_n4(nf, r0 as f64, q);
    let delta = 8.0 * j as f64 / (nf - 2.0 * j as f64 + 1.0 - deficit);
    SizeOut { k0, kl, sl, rtail, j, n_c, r0, s_star, deficit, n_d, cf, rn4, delta }
}

fn check_g(c32: &Coeffs, c37: &Coeffs) -> bool {
    let mut ok = 100000u64 * 20 <= 27 * 74156;
    println!("G 100000/74156 <= 27/20: {ok}");
    let cases = [
        ("universal .32", 0.32, 0.983, 1.0, 0.005, c32.direct[6],
         (128.83391821883254, 312.6629331478261, 25454689.839847963, 1954855585091144.2, 2077u64,
          1954855585091146f64, 1153u64, 2219u64, 2620.0, 467052u64)),
        ("W4F .37", 0.37, 0.965, 1.35, 0.012, c37.direct[6],
         (104.81019642558655, 333.31246963041275, 4827986.748781516, 64361055658928.03, 875u64,
          64361055658930f64, 488u64, 862u64, 1029.6666666666667, 196686u64)),
    ];
    for (name, beta, alpha, zeta, ell, big_t, auth) in cases {
        let o = sizes(beta, alpha, zeta, ell, big_t);
        let rel = |a: f64, b: f64| ((a - b) / b).abs();
        let agree = rel(o.k0, auth.0) < 1e-9
            && rel(o.kl, auth.1) < 1e-9
            && rel(o.sl, auth.2) < 1e-9
            && rel(o.rtail, auth.3) < 1e-9
            && o.j == auth.4
            && rel(o.n_c, auth.5) < 1e-12
            && o.r0 == auth.6
            && o.s_star == auth.7
            && rel(o.deficit, auth.8) < 1e-12
            && o.n_d == auth.9;
        let eps_c = o.kl * ((o.j as f64 - 1.0) * (1.0 / (1.0 + ell)).ln()).exp();
        let rho_bar = eps_c + o.delta.sqrt();
        let eta = rho_bar * (o.cf * o.rn4).sqrt();
        let chain = o.cf <= 1.1
            && o.rn4 <= 18.0
            && o.delta <= 0.19 * 0.19
            && eps_c <= 0.01
            && rho_bar * rho_bar + eta < 1.0;
        // Informational: does N-2 also satisfy the DS4d conditions?
        let n2 = (o.n_d - 2) as f64;
        let q = 1.0 / (1.0 + ell);
        let n2_ok = n2 >= 198.0 * o.k0
            && n2 >= o.deficit + 2.0 * o.j as f64 - 1.0 + 8.0 * o.j as f64 / (0.19f64 * 0.19)
            && r_over_n4(n2, o.r0 as f64, q) <= 18.0;
        println!(
            "G {name} K0={:.12} Kell={:.12} Sell={:.6} Rtail={:.6} j={} N_DS4c={:.1} r0={} s*={} S={:.6} \
             N_DS4d={} Cf={:.12} R/N^4={:.12} delta={:.12} eps_c={:.6} eta={:.6} agree={agree} chain={chain} \
             N-2_also_ok={n2_ok}",
            o.k0, o.kl, o.sl, o.rtail, o.j, o.n_c, o.r0, o.s_star, o.deficit, o.n_d, o.cf, o.rn4,
            o.delta, eps_c, eta
        );
        ok &= agree && chain;
    }
    println!("G pass={ok}");
    ok
}

fn main() {
    let mut rng = Rng(20261220);
    let mut all = true;
    let (a32, t32) = check_a(0.32);
    let (a37, t37) = check_a(0.37);
    all &= a32 && a37;
    all &= check_b(&mut rng);
    all &= check_c(0.32, &mut rng);
    all &= check_c(0.37, &mut rng);
    all &= check_d(0.32, t32.lambda_true);
    all &= check_d(0.37, t37.lambda_true);
    let (e_ok, c32, c37) = check_e();
    all &= e_ok;
    all &= check_f(&c32, &c37, &mut rng);
    all &= check_g(&c32, &c37);
    println!("ALL pass={all}");
}
