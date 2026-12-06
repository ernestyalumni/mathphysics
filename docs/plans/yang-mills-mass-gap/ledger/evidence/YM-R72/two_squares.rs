//! YM-R72: product references on two adjacent SU(2) squares.
//!
//! Two squares share one spatial link.  After contracting degree-two vertices the spatial graph
//! is a theta graph: a left path of three links, a middle link, a right path of three links.
//! Gauge-invariant states have the orthonormal spin-network basis |a, J, b> (doubled spins of the
//! left path, middle link and right path; triangle rule and a + J + b even).  The electric operator
//! is diagonal, K|a,J,b> = rho_{a+1}^3 rho_{J+1} rho_{b+1}^3 |a,J,b>, rho_n = I_n(beta)/I_1(beta).
//! Multiplication by the spin-k character of the left plaquette holonomy A has matrix elements
//!     <a',J',b| chi_k(A) |a,J,b> = sqrt(d_a d_a' d_J d_J') {a J b; J' a' k}^2   (d_x = x + 1),
//! nonnegative because they are traces of products of two projections (the note gives the
//! recoupling derivation); the code checks them against explicit Clebsch-Gordan sums.
//! The magnetic factor exp(lambda tau(A)) is exp((lambda/2) chi_{1/2}(A)), computed by a Taylor
//! series with nonnegative terms on an extended domain (no cancellation), and V = V_A V_B with the
//! exact finite intermediate sum over the middle label.
//!
//! The nonzero spectrum of T = V^{1/2} K V^{1/2} is that of A = K^{1/2} V K^{1/2} on the basis
//! truncated by K >= eps; Weyl error <= 2 e^{2 lambda} sqrt(eps).  The vacuum is
//! psi_0 = V^{1/2} K^{1/2} u_0 / sqrt(nu_0).  For class functions f, g,
//!     <e_{a,J,b}, f(A) g(B)> = f_a g_b sqrt(d_J / (d_a d_b)),
//! so <psi_0, f(A) g(B)> = (e^{lambda tau/2} f)^T M (e^{lambda tau/2} g), with
//!     M_{ab} = sum_J u_0[a,J,b] K^{1/2}[a,J,b] sqrt(d_J/(d_a d_b)) / sqrt(nu_0),
//! and the best product reference has overlap equal to the top singular value of W M W,
//! W = multiplication by e^{lambda cos(theta)/2} in the character basis.
#![allow(dead_code)]
#[path = "../../../../../../Rust/lattice-gauge/src/character.rs"]
mod character;
use character::{bessel_i, bessel_i_scaled};
use std::collections::HashMap;

// ---------- angular momentum (doubled integers) ----------

struct LogFact {
    t: Vec<f64>,
}
impl LogFact {
    fn new(n: usize) -> Self {
        let mut t = vec![0.0; n + 1];
        for k in 1..=n {
            t[k] = t[k - 1] + (k as f64).ln();
        }
        LogFact { t }
    }
    fn f(&self, n: i64) -> f64 {
        assert!(n >= 0);
        self.t[n as usize]
    }
}

fn tri(a: i64, b: i64, c: i64) -> bool {
    a >= 0 && b >= 0 && c >= 0 && a + b >= c && a + c >= b && b + c >= a && (a + b + c) % 2 == 0
}

/// Wigner 6j symbol {j1 j2 j3; j4 j5 j6}, arguments doubled, by the Racah sum.
fn six_j(lf: &LogFact, j: [i64; 6]) -> f64 {
    let [j1, j2, j3, j4, j5, j6] = j;
    if !(tri(j1, j2, j3) && tri(j1, j5, j6) && tri(j4, j2, j6) && tri(j4, j5, j3)) {
        return 0.0;
    }
    let delta = |a: i64, b: i64, c: i64| -> f64 {
        0.5 * (lf.f((a + b - c) / 2) + lf.f((a - b + c) / 2) + lf.f((-a + b + c) / 2) - lf.f((a + b + c) / 2 + 1))
    };
    let pre = delta(j1, j2, j3) + delta(j1, j5, j6) + delta(j4, j2, j6) + delta(j4, j5, j3);
    let al = [(j1 + j2 + j3) / 2, (j1 + j5 + j6) / 2, (j4 + j2 + j6) / 2, (j4 + j5 + j3) / 2];
    let be = [(j1 + j2 + j4 + j5) / 2, (j2 + j3 + j5 + j6) / 2, (j3 + j1 + j6 + j4) / 2];
    let tmin = *al.iter().max().unwrap();
    let tmax = *be.iter().min().unwrap();
    let mut s = 0.0;
    for t in tmin..=tmax {
        let mut l = lf.f(t + 1) + pre;
        for a in al {
            l -= lf.f(t - a);
        }
        for b in be {
            l -= lf.f(b - t);
        }
        let term = l.exp();
        s += if t % 2 == 0 { term } else { -term };
    }
    s
}

/// Clebsch-Gordan coefficient <j1 m1 j2 m2 | J M>, all doubled, Racah formula.
fn cg(lf: &LogFact, j1: i64, m1: i64, j2: i64, m2: i64, jj: i64, mm: i64) -> f64 {
    if m1 + m2 != mm || !tri(j1, j2, jj) || m1.abs() > j1 || m2.abs() > j2 || mm.abs() > jj {
        return 0.0;
    }
    if (j1 + m1) % 2 != 0 || (j2 + m2) % 2 != 0 || (jj + mm) % 2 != 0 {
        return 0.0;
    }
    let h = |x: i64| -> i64 { x / 2 };
    let pre = 0.5
        * (((jj + 1) as f64).ln() + lf.f(h(j1 + j2 - jj)) + lf.f(h(j1 - j2 + jj)) + lf.f(h(-j1 + j2 + jj))
            - lf.f(h(j1 + j2 + jj) + 1)
            + lf.f(h(j1 + m1))
            + lf.f(h(j1 - m1))
            + lf.f(h(j2 + m2))
            + lf.f(h(j2 - m2))
            + lf.f(h(jj + mm))
            + lf.f(h(jj - mm)));
    let mut s = 0.0;
    let kmin = 0.max(-h(jj - j2 + m1)).max(-h(jj - j1 - m2));
    let kmax = h(j1 + j2 - jj).min(h(j1 - m1)).min(h(j2 + m2));
    for k in kmin..=kmax {
        let args = [k, h(j1 + j2 - jj) - k, h(j1 - m1) - k, h(j2 + m2) - k, h(jj - j2 + m1) + k, h(jj - j1 - m2) + k];
        let l: f64 = args.iter().map(|&x| lf.f(x)).sum();
        let term = (pre - l).exp();
        s += if k % 2 == 0 { term } else { -term };
    }
    s
}

/// <a',J',b| chi_{1/2}(A) |a,J,b> from the 6j formula.
fn x_half(lf: &LogFact, ap: i64, jp: i64, a: i64, j: i64, s: i64) -> f64 {
    if !(tri(a, j, s) && tri(ap, jp, s)) || (ap - a).abs() != 1 || (jp - j).abs() != 1 {
        return 0.0;
    }
    let w = six_j(lf, [a, j, s, jp, ap, 1]);
    (((a + 1) * (ap + 1) * (j + 1) * (jp + 1)) as f64).sqrt() * w * w
}

/// The same matrix element from explicit Clebsch-Gordan sums (independent check).
fn x_half_cg(lf: &LogFact, ap: i64, jp: i64, a: i64, j: i64, b: i64) -> f64 {
    if !(tri(a, j, b) && tri(ap, jp, b)) {
        return 0.0;
    }
    let mut total = 0.0;
    for s in [-1i64, 1] {
        for al in (-a..=a).step_by(2) {
            for alp in (-a..=a).step_by(2) {
                let (be, bep) = (s + al, s + alp);
                if be.abs() > ap || bep.abs() > ap {
                    continue;
                }
                let c1 = cg(lf, 1, s, a, al, ap, be);
                let c2 = cg(lf, 1, s, a, alp, ap, bep);
                if c1 == 0.0 || c2 == 0.0 {
                    continue;
                }
                for ga in (-b..=b).step_by(2) {
                    for gap in (-b..=b).step_by(2) {
                        // [P_J]_{(al ga),(alp gap)}: M = al + ga = alp + gap
                        if al + ga != alp + gap || (al + ga).abs() > j {
                            continue;
                        }
                        let pj = cg(lf, a, al, b, ga, j, al + ga) * cg(lf, a, alp, b, gap, j, alp + gap);
                        if be + ga != bep + gap || (be + ga).abs() > jp {
                            continue;
                        }
                        let pjp = cg(lf, ap, be, b, ga, jp, be + ga) * cg(lf, ap, bep, b, gap, jp, bep + gap);
                        total += pj * pjp * c1 * c2;
                    }
                }
            }
        }
    }
    let raw = total / (((ap + 1) * (b + 1)) as f64);
    let n = ((j + 1) as f64 / ((a + 1) * (b + 1)) as f64).sqrt();
    let np = ((jp + 1) as f64 / ((ap + 1) * (b + 1)) as f64).sqrt();
    raw / (n * np)
}

// ---------- the magnetic factor ----------

/// F_s = exp(t chi_{1/2}) restricted to the inner domain {(x,Y): x <= xin}, spectator s, computed on
/// the extended domain x <= xin + ext by a Taylor series with nonnegative terms.
struct Fs {
    index: HashMap<(i64, i64), usize>, // inner domain
    m: Vec<Vec<f64>>,
}

fn build_fs(lf: &LogFact, s: i64, xin: i64, ext: i64, t: f64) -> Fs {
    let xe = xin + ext;
    let mut dom: Vec<(i64, i64)> = Vec::new();
    for x in 0..=xe {
        for y in (x - s).abs()..=(x + s) {
            if tri(x, y, s) {
                dom.push((x, y));
            }
        }
    }
    let idx: HashMap<(i64, i64), usize> = dom.iter().enumerate().map(|(k, &v)| (v, k)).collect();
    // sparse chi_{1/2}
    let nbr: Vec<Vec<(usize, f64)>> = dom
        .iter()
        .map(|&(x, y)| {
            let mut v = Vec::new();
            for dx in [-1i64, 1] {
                for dy in [-1i64, 1] {
                    if let Some(&k) = idx.get(&(x + dx, y + dy)) {
                        let e = x_half(lf, x + dx, y + dy, x, y, s);
                        if e != 0.0 {
                            v.push((k, e));
                        }
                    }
                }
            }
            v
        })
        .collect();
    let inner: Vec<(i64, i64)> = dom.iter().cloned().filter(|&(x, _)| x <= xin).collect();
    let index: HashMap<(i64, i64), usize> = inner.iter().enumerate().map(|(k, &v)| (v, k)).collect();
    let n = dom.len();
    let mut m = vec![vec![0.0; inner.len()]; inner.len()];
    for (ci, c) in inner.iter().enumerate() {
        let mut term = vec![0.0; n];
        term[idx[c]] = 1.0;
        let mut acc = term.clone();
        let mut k = 0.0;
        loop {
            k += 1.0;
            let mut next = vec![0.0; n];
            for (i, row) in nbr.iter().enumerate() {
                let ti = term[i];
                if ti == 0.0 {
                    continue;
                }
                for &(j, e) in row {
                    next[j] += e * ti * t / k;
                }
            }
            let sn: f64 = next.iter().sum();
            let sa: f64 = acc.iter().sum();
            for i in 0..n {
                acc[i] += next[i];
            }
            term = next;
            if sn < 1e-18 * sa && k > 4.0 * t + 10.0 {
                break;
            }
            if k > 2000.0 {
                break;
            }
        }
        for (ri, r) in inner.iter().enumerate() {
            m[ri][ci] = acc[idx[r]];
        }
    }
    Fs { index, m }
}

// ---------- the two-square problem ----------

struct Params {
    beta: f64,
    lam: f64,
    eps: f64,
    right_frozen: bool, // reduction check: right path at zero temporal coupling, lambda_B = 0
}

struct Result2 {
    basis: Vec<(i64, i64, i64)>,
    kappa: Vec<f64>,
    nu: Vec<f64>,
    u0: Vec<f64>,
    weyl: f64,
    comm: f64,
    v000: f64,
}

fn rho(beta: f64, n: i64) -> f64 {
    bessel_i_scaled(n as u32, beta) / bessel_i_scaled(1, beta)
}

fn power_top(a: &[Vec<f64>], deflate: &[(f64, Vec<f64>)], iters: usize) -> (f64, Vec<f64>) {
    let n = a.len();
    let mut v: Vec<f64> = (0..n).map(|i| 1.0 + 0.001 * ((i * 7919 % 101) as f64)).collect();
    let mut lam = 0.0;
    for _ in 0..iters {
        let mut w = vec![0.0; n];
        for i in 0..n {
            let mut s = 0.0;
            for j in 0..n {
                s += a[i][j] * v[j];
            }
            w[i] = s;
        }
        for (l, u) in deflate {
            let d: f64 = u.iter().zip(&v).map(|(x, y)| x * y).sum();
            for i in 0..n {
                w[i] -= l * d * u[i];
            }
        }
        let norm = w.iter().map(|x| x * x).sum::<f64>().sqrt();
        lam = w.iter().zip(&v).map(|(x, y)| x * y).sum::<f64>();
        for i in 0..n {
            v[i] = w[i] / norm;
        }
    }
    (lam, v)
}

fn solve(lf: &LogFact, p: &Params) -> Result2 {
    let rl = |n: i64| rho(p.beta, n);
    let rr = |n: i64| if p.right_frozen { if n == 1 { 1.0 } else { 0.0 } } else { rho(p.beta, n) };
    let lam_b = if p.right_frozen { 0.0 } else { p.lam };
    // basis by K >= eps
    let mut xmax = 0i64;
    while rl(xmax + 2).powi(3) >= p.eps {
        xmax += 1;
    }
    let mut basis = Vec::new();
    let mut kappa = Vec::new();
    for a in 0..=xmax {
        for b in 0..=xmax {
            for j in (a - b).abs()..=(a + b) {
                if !tri(a, j, b) {
                    continue;
                }
                let k = rl(a + 1).powi(3) * rl(j + 1) * rr(b + 1).powi(3);
                if k >= p.eps {
                    basis.push((a, j, b));
                    kappa.push(k);
                }
            }
        }
    }
    let n = basis.len();
    let bmax = basis.iter().map(|s| s.2).max().unwrap();
    let amax = basis.iter().map(|s| s.0).max().unwrap();
    let xin = amax.max(bmax);
    let ext = (6.0 * p.lam + 30.0) as i64;
    let smax = xin;
    let fa: Vec<Fs> = (0..=smax).map(|s| build_fs(lf, s, xin, ext, 0.5 * p.lam)).collect();
    let fb: Vec<Fs> = (0..=smax).map(|s| build_fs(lf, s, xin, ext, 0.5 * lam_b)).collect();
    // V = V_A V_B and V_B V_A (commutation check)
    let get = |f: &Fs, r: (i64, i64), c: (i64, i64)| -> f64 {
        match (f.index.get(&r), f.index.get(&c)) {
            (Some(&i), Some(&j)) => f.m[i][j],
            _ => 0.0,
        }
    };
    let mut v = vec![vec![0.0; n]; n];
    let mut comm: f64 = 0.0;
    for (i, &(ap, jp, bp)) in basis.iter().enumerate() {
        for (k, &(a, j, b)) in basis.iter().enumerate() {
            // V_A V_B: |a,J,b> -> V_B (spectator a) -> |a,Y,b'> -> V_A (spectator b') -> |a',J',b'>
            let mut s1 = 0.0;
            for y in (a - bp).abs()..=(a + bp) {
                if !tri(a, y, bp) {
                    continue;
                }
                s1 += get(&fa[bp as usize], (ap, jp), (a, y)) * get(&fb[a as usize], (bp, y), (b, j));
            }
            // V_B V_A: |a,J,b> -> V_A (spectator b) -> |a',Y,b> -> V_B (spectator a') -> |a',J',b'>
            let mut s2 = 0.0;
            for y in (ap - b).abs()..=(ap + b) {
                if !tri(ap, y, b) {
                    continue;
                }
                s2 += get(&fb[ap as usize], (bp, jp), (b, y)) * get(&fa[b as usize], (ap, y), (a, j));
            }
            v[i][k] = s1;
            let scale = s1.abs().max(s2.abs()).max(1e-300);
            comm = comm.max((s1 - s2).abs() / scale * if scale > 1e-200 { 1.0 } else { 0.0 });
        }
    }
    let i000 = basis.iter().position(|&s| s == (0, 0, 0)).unwrap();
    let v000 = v[i000][i000];
    let d: Vec<f64> = kappa.iter().map(|k| k.sqrt()).collect();
    let amat: Vec<Vec<f64>> = (0..n).map(|i| (0..n).map(|k| d[i] * v[i][k] * d[k]).collect()).collect();
    let (l0, u0) = power_top(&amat, &[], 400);
    let (l1, u1) = power_top(&amat, &[(l0, u0.clone())], 600);
    let (l2, _u2) = power_top(&amat, &[(l0, u0.clone()), (l1, u1.clone())], 600);
    let weyl = 2.0 * (p.lam + lam_b).exp() * p.eps.sqrt();
    Result2 { basis, kappa, nu: vec![l0, l1, l2], u0, weyl, comm, v000 }
}

// ---------- one-square data in the character basis ----------

fn vmat(lam: f64, n: usize) -> Vec<Vec<f64>> {
    // <chi_i, e^{lam cos} chi_k>, i,k = 1..n (dimension labels)
    (1..=n)
        .map(|i| {
            (1..=n)
                .map(|k| {
                    let d = if i > k { i - k } else { k - i };
                    bessel_i(d as u32, lam) - bessel_i((i + k) as u32, lam)
                })
                .collect()
        })
        .collect()
}

/// One-square vacuum: returns (nu_0, nu_1/nu_0, coefficients of e^{lam cos/2} phi_0 = V K^{1/2} u / sqrt(nu)).
fn one_square(beta: f64, lam: f64, n: usize) -> (f64, f64, Vec<f64>) {
    let v = vmat(lam, n);
    let r2: Vec<f64> = (1..=n).map(|k| rho(beta, k as i64).powi(2)).collect();
    let a: Vec<Vec<f64>> = (0..n).map(|i| (0..n).map(|k| r2[i] * v[i][k] * r2[k]).collect()).collect();
    let (l0, u) = power_top(&a, &[], 400);
    let (l1, _) = power_top(&a, &[(l0, u.clone())], 1500);
    let tilde: Vec<f64> = (0..n).map(|i| (0..n).map(|k| v[i][k] * r2[k] * u[k]).sum::<f64>() / l0.sqrt()).collect();
    (l0, l1 / l0, tilde)
}

/// One-square overlap <phi_0, h_mu> = <K^{1/2} u, V^{1/2} h_mu>/sqrt(nu) = sum_n rho_n^2 u_n (e^{lam cos/2} h_mu)_n / sqrt(nu).
struct OneSquare {
    r2: Vec<f64>,
    u: Vec<f64>,
    l0: f64,
    lam: f64,
}

fn one_square_vacuum(beta: f64, lam: f64, n: usize) -> OneSquare {
    let v = vmat(lam, n);
    let r2: Vec<f64> = (1..=n).map(|k| rho(beta, k as i64).powi(2)).collect();
    let a: Vec<Vec<f64>> = (0..n).map(|i| (0..n).map(|k| r2[i] * v[i][k] * r2[k]).collect()).collect();
    let (l0, u) = power_top(&a, &[], 400);
    OneSquare { r2, u, l0, lam }
}

impl OneSquare {
    fn overlap(&self, mu: f64) -> f64 {
        let n = self.u.len();
        let t = h_mu_tilde(self.lam, mu, n);
        ((0..n).map(|k| self.r2[k] * self.u[k] * t[k]).sum::<f64>() / self.l0.sqrt()).abs()
    }
}

fn one_square_overlap(beta: f64, lam: f64, mu: f64, n: usize) -> f64 {
    one_square_vacuum(beta, lam, n).overlap(mu)
}

/// Overlap <psi_0, f(A) g(B)> given tilde coefficients e^{lam cos/2} f and e^{lam cos/2} g
/// (indexed by dimension - 1) and the norms of f, g.
fn product_overlap(r: &Result2, nu0: f64, ft: &[f64], gt: &[f64]) -> f64 {
    let mut s = 0.0;
    for (i, &(a, j, b)) in r.basis.iter().enumerate() {
        let c = ft[a as usize] * gt[b as usize] * (((j + 1) as f64) / (((a + 1) * (b + 1)) as f64)).sqrt();
        s += r.u0[i] * r.kappa[i].sqrt() * c;
    }
    s / nu0.sqrt()
}

/// tilde coefficients of h_mu = e^{mu cos/2}/sqrt(N_mu), N_mu = 2 I_1(mu)/mu:
/// e^{lam cos/2} h_mu = e^{s cos}/sqrt(N_mu), s = (lam+mu)/2, with <chi_n, e^{s cos}> = (2n/s) I_n(s).
/// Exponentially scaled Bessel functions leave the common factor e^{s - mu/2} = e^{lam/2}.
fn h_mu_tilde(lam: f64, mu: f64, n: usize) -> Vec<f64> {
    let s = 0.5 * (lam + mu);
    let norm_scaled = if mu == 0.0 { 1.0 } else { 2.0 * bessel_i_scaled(1, mu) / mu };
    (1..=n)
        .map(|k| {
            let e = if s == 0.0 { if k == 1 { 1.0 } else { 0.0 } } else { 2.0 * k as f64 / s * bessel_i_scaled(k as u32, s) };
            (0.5 * lam).exp() * e / norm_scaled.sqrt()
        })
        .collect()
}

/// Best product overlap: top singular value of W M W, W = e^{lam cos/2} in characters (n_ext).
fn best_product(r: &Result2, nu0: f64, lam: f64, n_ext: usize) -> f64 {
    let nb = (r.basis.iter().map(|s| s.0.max(s.2)).max().unwrap() + 1) as usize;
    let mut m = vec![vec![0.0; nb]; nb];
    for (i, &(a, j, b)) in r.basis.iter().enumerate() {
        m[a as usize][b as usize] += r.u0[i] * r.kappa[i].sqrt() * (((j + 1) as f64) / (((a + 1) * (b + 1)) as f64)).sqrt() / nu0.sqrt();
    }
    let w = vmat(0.5 * lam, n_ext);
    // G = W[0..nb, :]^T M W[0..nb, :]
    let mut g = vec![vec![0.0; n_ext]; n_ext];
    for p in 0..n_ext {
        for q in 0..n_ext {
            let mut s = 0.0;
            for a in 0..nb {
                if w[a][p] == 0.0 {
                    continue;
                }
                for b in 0..nb {
                    s += w[a][p] * m[a][b] * w[b][q];
                }
            }
            g[p][q] = s;
        }
    }
    // top singular value via power iteration on G^T G
    let gtg: Vec<Vec<f64>> = (0..n_ext).map(|p| (0..n_ext).map(|q| (0..n_ext).map(|k| g[k][p] * g[k][q]).sum()).collect()).collect();
    let (l, _) = power_top(&gtg, &[], 2000);
    l.sqrt()
}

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

fn fmt(x: f64) -> String {
    if x == 0.0 {
        "0".into()
    } else if x.abs() >= 1e-3 && x.abs() < 1e4 {
        format!("{:.6}", x)
    } else {
        format!("{:.4e}", x)
    }
}

fn checks(lf: &LogFact) {
    // 1. 6j formula versus Clebsch-Gordan sums for all small spins
    let mut worst: f64 = 0.0;
    let mut count = 0;
    for b in 0..=6 {
        for a in 0..=6 {
            for j in 0..=12 {
                if !tri(a, j, b) {
                    continue;
                }
                for ap in [a - 1, a + 1] {
                    for jp in [j - 1, j + 1] {
                        if ap < 0 || jp < 0 || !tri(ap, jp, b) {
                            continue;
                        }
                        let x1 = x_half(lf, ap, jp, a, j, b);
                        let x2 = x_half_cg(lf, ap, jp, a, j, b);
                        worst = worst.max((x1 - x2).abs());
                        count += 1;
                    }
                }
            }
        }
    }
    println!("check 1: chi_1/2 matrix elements, 6j formula vs Clebsch-Gordan sums: {} elements, max |diff| = {}", count, fmt(worst));
}

fn report(lf: &LogFact, beta: f64, lam: f64, eps: f64) {
    let p = Params { beta, lam, eps, right_frozen: false };
    let r = solve(lf, &p);
    let n1 = 120;
    let (o0, or1, phi_t) = one_square(beta, lam, n1);
    let nb = (r.basis.iter().map(|s| s.0.max(s.2)).max().unwrap() + 2) as usize;
    let nu0 = r.nu[0];
    // overlaps
    let ov_mu = |mu: f64| -> f64 {
        let t = h_mu_tilde(lam, mu, nb);
        product_overlap(&r, nu0, &t, &t)
    };
    let (mu_best, neg) = golden(|mu| -ov_mu(mu).abs(), 0.0, 4.0 * beta + 4.0, 120);
    let ov_best_mu = -neg;
    let ov_phi = product_overlap(&r, nu0, &phi_t[..nb], &phi_t[..nb]).abs();
    let ov_one = ov_mu(0.0).abs();
    let sig = best_product(&r, nu0, lam, nb + 40);
    let osq = one_square_vacuum(beta, lam, n1);
    let (mu1_best, neg1) = golden(|mu| -osq.overlap(mu), 0.0, 4.0 * beta + 4.0, 120);
    let one_best = -neg1;
    println!(
        "beta {:>5} lambda {:>8} | basis {:>5} | nu0 {} nu1/nu0 {} nu2/nu0 {} (E_1 {}) | one square: nu1/nu0 {} | Weyl {} | comm {} | <000|V|000> - (2I_1/l)^2 = {}",
        fmt(beta),
        fmt(lam),
        r.basis.len(),
        fmt(nu0),
        fmt(r.nu[1] / nu0),
        fmt(r.nu[2] / nu0),
        fmt(-(r.nu[1] / nu0).ln()),
        fmt(or1),
        fmt(r.weyl),
        fmt(r.comm),
        fmt(r.v000 - (2.0 * bessel_i(1, lam) / lam).powi(2))
    );
    let fl = |o: f64| (1.0 - o * o).max(0.0).sqrt();
    println!(
        "    overlaps with the two-square vacuum: h=1 x h=1 {} (floor {}) | best h_mu x h_mu {} at mu {} (floor {}) | phi_0 x phi_0 {} (floor {}) | best product f x g {} (floor {}) | one-square nu0 {}",
        fmt(ov_one),
        fmt(fl(ov_one)),
        fmt(ov_best_mu),
        fmt(mu_best),
        fmt(fl(ov_best_mu)),
        fmt(ov_phi),
        fmt(fl(ov_phi)),
        fmt(sig),
        fmt(fl(sig)),
        fmt(o0)
    );
    println!(
        "    one square at the same couplings: best <h_mu, phi_0> {} at mu {}; its square {} (two-square best h_mu x h_mu {}; ratio {})",
        fmt(one_best),
        fmt(mu1_best),
        fmt(one_best * one_best),
        fmt(ov_best_mu),
        fmt(ov_best_mu / (one_best * one_best))
    );
}

fn main() {
    let lf = LogFact::new(4000);
    let args: Vec<String> = std::env::args().collect();
    let eps: f64 = args.get(1).map(|s| s.parse().unwrap()).unwrap_or(1e-22);
    let betas: Vec<f64> = match args.get(2) {
        Some(list) => list.split(',').map(|s| s.parse().unwrap()).collect(),
        None => vec![0.5, 1.0, 2.0, 4.0, 6.0, 8.0, 12.0, 16.0],
    };
    println!("YM-R72 two adjacent SU(2) squares; basis truncated at K >= {}", fmt(eps));
    checks(&lf);
    // 2. reduction: right path frozen and lambda_B = 0 reproduces one square
    for &(b, l) in &[(1.0, 1.0), (4.0, 4.0), (4.0, 0.2)] {
        let r = solve(&lf, &Params { beta: b, lam: l, eps, right_frozen: true });
        let (o0, or1, _) = one_square(b, l, 120);
        let nb = (r.basis.iter().map(|s| s.0).max().unwrap() + 2) as usize;
        let mut e1 = vec![0.0; nb];
        e1[0] = 1.0;
        let ov2 = product_overlap(&r, r.nu[0], &h_mu_tilde(l, l, nb), &e1).abs();
        let ov1 = one_square_overlap(b, l, l, 120);
        println!(
            "check 2 (reduction to one square) beta {} lambda {}: nu0 {} vs {} (rel {}), nu1/nu0 {} vs {}, <psi_0,h_lambda x 1> {} vs {}",
            fmt(b),
            fmt(l),
            fmt(r.nu[0]),
            fmt(o0),
            fmt((r.nu[0] - o0).abs() / o0),
            fmt(r.nu[1] / r.nu[0]),
            fmt(or1),
            fmt(ov2),
            fmt(ov1)
        );
    }
    println!("-- equal bare couplings lambda = beta --");
    for &b in &betas {
        report(&lf, b, b, eps);
    }
    println!("-- weak magnetic coupling lambda = 1/(1+beta) and 0.1/(1+beta) --");
    for &b in betas.iter().filter(|&&b| b >= 1.0 && (b == 1.0 || b == 4.0 || b == 16.0)) {
        report(&lf, b, 1.0 / (1.0 + b), eps);
        report(&lf, b, 0.1 / (1.0 + b), eps);
    }
}
