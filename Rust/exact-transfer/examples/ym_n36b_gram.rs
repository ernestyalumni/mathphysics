//! YM-N36b reciprocal-normalized 8x8 prediction Gram of N35C (6)-(7) and the directed relative
//! PSD cost of N36b (1), for the degree-one SU(2) corner of N35D.
//!
//! Reduction (registration.md, section 2): the spatial polynomial h cancels in every ratio, so
//!   G'   = int (g_{P-t}/g_t) h^2 f f^T,        J'_j = int (g_{t-j}/g_{P-t+j}) h^2 f f^T,
//!   B'_j = A_j J'_j A_j,                        g_l(y) = (A_l phi)^T f(y),
//! with phi = f(b) the feature vector of the pin and z = phi^T A_P phi (z enters only through
//! G = G'/(h(b)^2 z) and B_j = h(b)^2 z B'_j and cancels in the pencil; an earlier draft had a
//! spurious factor z in B'_j, see the registration erratum). Each reciprocal is the
//! Chebyshev residual polynomial of N35C (8) on a coefficient-sum range. All integrals are
//! contractions of the exact Haar moment table. All arithmetic after the moments is outward
//! rounded f64 interval arithmetic.
//!
//!   ym_n36b_gram selftest MOM            Haar fixture and Chebyshev residual checks
//!   ym_n36b_gram selected MOM OUTDIR     selected pins: evals.csv, cost.csv
//!   ym_n36b_gram jobs MOM JOBS           job file for the CUDA nodal kernel
//!   ym_n36b_gram nodal MOM GPU_CSV       compare CUDA nodal Gram matrices with the contraction
//!   ym_n36b_gram cover MOM OUT           interval cover of the pin feature box
//!   ym_n36b_gram guards MOM OUT          K_2 <= K_1 order guard (detects a B'_1/B'_2 exchange)
//!                                        and the failing/passing controls q0 = 1e-9, 3e-9
#[path = "support/ym_n36b_common.rs"]
mod common;
use common::*;
use std::collections::HashMap;
use std::fs;
use std::io::Write;

const PT: [(usize, usize); 2] = [(9, 3), (18, 6)];
const ORDERS: [usize; 4] = [1, 2, 3, 4];
const Q0S: [f64; 8] = [1e-8, 1e-6, 1e-4, 1e-3, 1e-2, 1e-1, 0.5, 0.9];
const NODAL_TOLERANCE: f64 = 1e-11;

// ------------------------------------------------------------------ moments and setup

type Moments = HashMap<String, HashMap<Vec<u8>, i128>>;

fn load_moments(path: &str) -> Moments {
    let mut m: Moments = HashMap::new();
    for line in fs::read_to_string(path).unwrap().lines().skip(1) {
        let c: Vec<&str> = line.split(',').collect();
        m.entry(c[0].to_string()).or_default().insert(parse_tuple(c[1]), c[2].parse().unwrap());
    }
    m
}

struct Setup {
    label: String,
    tens: Vec<Vec<Iv>>, // tens[m][(i*8+j)*8^(m+1) + tuple], tuple = base-8 digits (s, r1..rm)
    s: Mat,
    a: Vec<Mat>, // a[l] = C (S C)^(l-1), l = 1..=18
}

fn sorted_key(digits: &[usize]) -> Vec<u8> {
    let mut v: Vec<u8> = digits.iter().filter(|x| **x != 0).map(|x| *x as u8).collect();
    v.sort();
    v
}

fn build_setup(n: i128, d: i128, js: &HashMap<Vec<u8>, i128>) -> Setup {
    let den = j_denominator(d);
    let mu = |digits: &[usize]| -> Iv {
        let key = sorted_key(digits);
        let j = *js.get(&key).unwrap_or_else(|| panic!("missing moment {:?}", key));
        Iv::ratio(j, den)
    };
    let mut tens = vec![];
    for m in 0..4usize {
        let len = 8usize.pow(m as u32 + 1);
        let mut t = vec![Iv::zero(); 64 * len];
        for i in 0..8 {
            for j in 0..8 {
                for tup in 0..len {
                    let mut digits = vec![0usize; m + 3];
                    let mut x = tup;
                    for k in (0..m + 1).rev() {
                        digits[k] = x % 8;
                        x /= 8;
                    }
                    digits[m + 1] = i;
                    digits[m + 2] = j;
                    t[(i * 8 + j) * len + tup] = mu(&digits);
                }
            }
        }
        tens.push(t);
    }
    let mut s = mat_zero();
    for i in 0..8 {
        for j in 0..8 {
            s[i][j] = mu(&[i, j]);
        }
    }
    let a_val = Iv::ratio(n, 4 * (d + n));
    let mut c = mat_zero();
    for i in 0..8 {
        c[i][i] = a_val.powi(LOOP_LEN[i] as u32);
    }
    let sc = mat_mul(&s, &c);
    let mut a = vec![mat_zero(), c];
    for l in 1..18 {
        let next = mat_mul(&a[l], &sc);
        a.push(next);
    }
    Setup { label: beta_label((n, d)), tens, s, a }
}

// ------------------------------------------------------------------ reciprocal polynomial

struct Recip {
    q: Vec<Iv>, // p(g) = sum_m q_m (g - x0)^m
    x0: Iv,
    delta: f64, // |1 - g p(g)| <= delta on [lo, hi]
    lo: f64,
    hi: f64,
}

fn cheb_int_coeffs(n: usize) -> Vec<i64> {
    let mut t0 = vec![1i64];
    let mut t1 = vec![0i64, 1];
    if n == 0 {
        return t0;
    }
    for k in 2..=n {
        let mut t2 = vec![0i64; k + 1];
        for (i, c) in t1.iter().enumerate() {
            t2[i + 1] += 2 * c;
        }
        for (i, c) in t0.iter().enumerate() {
            t2[i] -= c;
        }
        t0 = t1;
        t1 = t2;
    }
    t1
}

/// Chebyshev residual reciprocal of order n for a denominator g = den0 + sum_S den_S f_S with
/// |f_S| <= 2: range [lo, hi] = den0 -/+ 2 sum|den_S|.
fn recip_poly(den0: Iv, tail: Iv, n: usize) -> Recip {
    let twice = tail.mul(Iv::pt(2.0));
    let lo = den0.sub(twice).lo;
    let hi = den0.add(twice).hi;
    assert!(lo > 0.0 && hi.is_finite(), "denominator range not positive and finite: [{lo}, {hi}]");
    if tail.hi == 0.0 && den0.lo == den0.hi {
        return Recip { q: vec![den0.recip()], x0: den0, delta: 0.0, lo, hi };
    }
    let x0 = Iv::pt(lo).add(Iv::pt(hi)).scale(0.5);
    let r = Iv::pt(hi).sub(Iv::pt(lo)).scale(0.5);
    let kappa = x0.div(r);
    let (mut a, mut b) = (Iv::pt(1.0), kappa);
    if n == 0 {
        b = a;
    }
    for _ in 2..=n {
        let c = kappa.scale(2.0).mul(b).sub(a);
        a = b;
        b = c;
    }
    let tn = b;
    let t = cheb_int_coeffs(n);
    let neg_inv_r = r.recip().neg();
    let tn_inv = tn.recip();
    let mut qq = vec![Iv::zero(); n + 1];
    for k in 0..=n {
        let coef = Iv::from_i128(t[k] as i128).mul(neg_inv_r.powi(k as u32)).mul(tn_inv);
        qq[k] = if k == 0 { Iv::pt(1.0).sub(coef) } else { coef.neg() };
    }
    let mut q = vec![Iv::zero(); n];
    let mut carry = Iv::zero();
    for k in (1..=n).rev() {
        let v = qq[k].sub(x0.mul(carry));
        q[k - 1] = v;
        carry = v;
    }
    // Review C6: 1/(1-delta_1) must be positive, so delta < 1 is a precondition of the test.
    assert!(tn_inv.hi.is_finite() && tn_inv.hi < 1.0, "Chebyshev residual bound delta = {} is not below 1", tn_inv.hi);
    Recip { q, x0, delta: tn_inv.hi, lo, hi }
}

// ------------------------------------------------------------------ Gram contraction

fn gram_matrix(su: &Setup, n: usize, u: &[Iv; NF], den: &[Iv; NF]) -> (Mat, Recip) {
    let mut tail = Iv::zero();
    for s in 1..NF {
        tail = tail.add(Iv::pt(den[s].mag()));
    }
    let rc = recip_poly(den[0], tail, n);
    let mut w = *den;
    w[0] = den[0].sub(rc.x0);
    let mut vecm: Vec<Iv> = u.to_vec();
    let mut out = mat_zero();
    for m in 0..rc.q.len().min(n) {
        if m > 0 {
            let mut next = Vec::with_capacity(vecm.len() * 8);
            for x in &vecm {
                for r in 0..8 {
                    next.push(x.mul(w[r]));
                }
            }
            vecm = next;
        }
        if rc.q[m].is_zero() {
            continue;
        }
        let len = vecm.len();
        for i in 0..8 {
            for j in i..8 {
                let row = &su.tens[m][(i * 8 + j) * len..(i * 8 + j + 1) * len];
                let mut acc = Iv::zero();
                for (x, mom) in vecm.iter().zip(row) {
                    if x.is_zero() || mom.is_zero() {
                        continue;
                    }
                    acc = acc.add(x.mul(*mom));
                }
                let term = acc.mul(rc.q[m]);
                out[i][j] = out[i][j].add(term);
            }
        }
    }
    for i in 0..8 {
        for j in 0..i {
            out[i][j] = out[j][i];
        }
    }
    (out, rc)
}

struct Eval {
    g: Mat,
    b1: Mat,
    b2: Mat,
    gj: [Mat; 3],
    rc: [Recip; 3],
    z: Iv,
    c_den: [[Iv; NF]; 3],
    c_num: [[Iv; NF]; 3],
}

fn eval(su: &Setup, p: usize, t: usize, phi: &[Iv; NF], n: usize) -> Eval {
    let c = |l: usize| mat_vec(&su.a[l], phi);
    let c_num = [c(p - t), c(t - 1), c(t - 2)];
    let c_den = [c(t), c(p - t + 1), c(p - t + 2)];
    let z = {
        let ap = mat_vec(&su.a[p], phi);
        let mut s = Iv::zero();
        for k in 0..NF {
            s = s.add(phi[k].mul(ap[k]));
        }
        s
    };
    let mut gj = [mat_zero(); 3];
    let mut rcs = vec![];
    for k in 0..3 {
        let (m, rc) = gram_matrix(su, n, &c_num[k], &c_den[k]);
        gj[k] = m;
        rcs.push(rc);
    }
    let b = |j: usize, jm: &Mat| {
        let aj = &su.a[j];
        let inner = mat_mul(&mat_mul(aj, jm), aj);
        let mut o = mat_zero();
        for i in 0..8 {
            for k in 0..8 {
                // B_j = Z_b A_j J_j A_j = h(b)^2 z A_j J'_j A_j and G = G'/(h(b)^2 z), so in the
                // primed matrices (G', A_j J'_j A_j) the pencil (7) is q0 G' - G' B'' G' with no z.
                o[i][k] = inner[i][k];
            }
        }
        o
    };
    let b1 = b(1, &gj[1]);
    let b2 = b(2, &gj[2]);
    let rc: [Recip; 3] = [rcs.remove(0), rcs.remove(0), rcs.remove(0)];
    Eval { g: gj[0], b1, b2, gj, rc, z, c_den, c_num }
}

// ------------------------------------------------------------------ directed cost

fn scaled(m: &Mat, s: Iv) -> Mat {
    let mut o = mat_zero();
    for i in 0..8 {
        for j in 0..8 {
            o[i][j] = m[i][j].mul(s);
        }
    }
    o
}

fn msub(a: &Mat, b: &Mat) -> Mat {
    let mut o = mat_zero();
    for i in 0..8 {
        for j in 0..8 {
            o[i][j] = a[i][j].sub(b[i][j]);
        }
    }
    o
}

fn bbar(ev: &Eval, q0: f64) -> Mat {
    let one = Iv::pt(1.0);
    let c1 = one.add(Iv::pt(q0)).div(one.sub(Iv::pt(ev.rc[1].delta)));
    let c2 = one.div(one.add(Iv::pt(ev.rc[2].delta)));
    msub(&scaled(&ev.b1, c1), &scaled(&ev.b2, c2))
}

/// N36b (1): (q0+eta)(1-dG) G - G Bbar G is certified positive definite.
fn pass(ev: &Eval, q0: f64, eta: f64) -> bool {
    let bar = bbar(ev, q0);
    let x = mat_mul(&mat_mul(&ev.g, &bar), &ev.g);
    let s = Iv::pt(q0).add(Iv::pt(eta)).mul(Iv::pt(1.0).sub(Iv::pt(ev.rc[0].delta)));
    certify_pd(&msub(&scaled(&ev.g, s), &x))
}

/// Addendum A1 (centered hyperplane test). The same matrix M(eta) of (1), restricted to the
/// hyperplane c . n = 0 with n = S c_{P-t}, which is proportional to the exact null vector G c_F
/// (no reciprocal). N35Cr C2 states the test on c-hat orthogonal to G-hat c_F, which differs from
/// this hyperplane at order delta_G. The review of N36b (Lemma H, conjectured, one more family
/// needed) shows that the exact hyperplane is sufficient, at eta = 0 and at eta > 0, using
/// B G c_F = q0 c_F (the null-vector identity of the `null_defect` column).
/// The restriction uses the basis e_i - (n_i/n_k) e_k, i != k, padded with a unit entry.
fn pass_centered(su: &Setup, ev: &Eval, q0: f64, eta: f64) -> bool {
    let bar = bbar(ev, q0);
    let x = mat_mul(&mat_mul(&ev.g, &bar), &ev.g);
    let s = Iv::pt(q0).add(Iv::pt(eta)).mul(Iv::pt(1.0).sub(Iv::pt(ev.rc[0].delta)));
    let m = msub(&scaled(&ev.g, s), &x);
    let nv = mat_vec(&su.s, &ev.c_num[0]);
    let k = (0..NF).max_by(|&a, &b| nv[a].mid().abs().partial_cmp(&nv[b].mid().abs()).unwrap()).unwrap();
    if !(nv[k].lo > 0.0 || nv[k].hi < 0.0) {
        return false;
    }
    let idx: Vec<usize> = (0..NF).filter(|&i| i != k).collect();
    let rho: Vec<Iv> = idx.iter().map(|&i| nv[i].div(nv[k])).collect();
    let mut h = mat_zero();
    for (a, &i) in idx.iter().enumerate() {
        for (b, &j) in idx.iter().enumerate() {
            let t = m[i][j]
                .sub(rho[b].mul(m[i][k]))
                .sub(rho[a].mul(m[k][j]))
                .add(rho[a].mul(rho[b]).mul(m[k][k]));
            h[a][b] = t;
        }
    }
    h[NF - 1][NF - 1] = Iv::pt(1.0);
    certify_pd(&h)
}

fn rho_cert(ev: &Eval, q0: f64) -> Option<f64> {
    rho_search(&|eta| pass(ev, q0, eta), q0)
}

fn rho_cert_centered(su: &Setup, ev: &Eval, q0: f64) -> Option<f64> {
    rho_search(&|eta| pass_centered(su, ev, q0, eta), q0)
}

/// Smallest tested eta/q0 for which the test certifies, to within a factor 1.01; None if none up to 1e4.
fn rho_search(test: &dyn Fn(f64) -> bool, q0: f64) -> Option<f64> {
    if test(0.0) {
        return Some(0.0);
    }
    let mut hi = None;
    let mut lo = 0.0f64;
    for k in -16..=4 {
        let r = 10f64.powi(k);
        if test(r * q0) {
            hi = Some(r);
            break;
        }
        lo = r;
    }
    let mut hi = hi?;
    if lo == 0.0 {
        lo = hi / 10.0;
    }
    while hi / lo > 1.01 {
        let mid = (lo * hi).sqrt();
        if test(mid * q0) {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    Some(hi)
}

// plain f64 helpers for the non-rigorous pencil estimate and the identity diagnostics

fn mid_mat(m: &Mat) -> [[f64; 8]; 8] {
    let mut o = [[0.0; 8]; 8];
    for i in 0..8 {
        for j in 0..8 {
            o[i][j] = m[i][j].mid();
        }
    }
    o
}

fn fmul(a: &[[f64; 8]; 8], b: &[[f64; 8]; 8]) -> [[f64; 8]; 8] {
    let mut c = [[0.0; 8]; 8];
    for i in 0..8 {
        for j in 0..8 {
            for k in 0..8 {
                c[i][j] += a[i][k] * b[k][j];
            }
        }
    }
    c
}

fn jacobi_max(a: &[[f64; 8]; 8]) -> f64 {
    let mut m = *a;
    for _ in 0..60 {
        let mut off = 0.0;
        for i in 0..8 {
            for j in 0..i {
                off += m[i][j] * m[i][j];
            }
        }
        if off < 1e-300 {
            break;
        }
        for p in 0..8 {
            for q in (p + 1)..8 {
                if m[p][q].abs() < 1e-300 {
                    continue;
                }
                let theta = (m[q][q] - m[p][p]) / (2.0 * m[p][q]);
                let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
                let t = if theta == 0.0 { 1.0 } else { t };
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for k in 0..8 {
                    let (kp, kq) = (m[k][p], m[k][q]);
                    m[k][p] = c * kp - s * kq;
                    m[k][q] = s * kp + c * kq;
                }
                for k in 0..8 {
                    let (pk, qk) = (m[p][k], m[q][k]);
                    m[p][k] = c * pk - s * qk;
                    m[q][k] = s * pk + c * qk;
                }
            }
        }
    }
    (0..8).map(|i| m[i][i]).fold(f64::NEG_INFINITY, f64::max)
}

/// Largest generalized eigenvalue of (G Bbar G, G) in midpoint f64, divided by q0 (info only).
fn pencil_max_over_q0(ev: &Eval, q0: f64) -> f64 {
    let g = mid_mat(&ev.g);
    let one = |x: f64| x;
    let b1 = mid_mat(&ev.b1);
    let b2 = mid_mat(&ev.b2);
    let mut b = [[0.0; 8]; 8];
    for i in 0..8 {
        for j in 0..8 {
            b[i][j] = one((1.0 + q0) * b1[i][j] - b2[i][j]);
        }
    }
    let w = fmul(&fmul(&g, &b), &g);
    // Cholesky G = L L^T
    let mut l = [[0.0f64; 8]; 8];
    for i in 0..8 {
        for j in 0..=i {
            let mut s = g[i][j];
            for k in 0..j {
                s -= l[i][k] * l[j][k];
            }
            l[i][j] = if i == j { s.sqrt() } else { s / l[j][j] };
        }
    }
    // N = L^-1 W L^-T
    let mut y = [[0.0f64; 8]; 8]; // L^-1 W
    for c in 0..8 {
        for i in 0..8 {
            let mut s = w[i][c];
            for k in 0..i {
                s -= l[i][k] * y[k][c];
            }
            y[i][c] = s / l[i][i];
        }
    }
    let mut nmat = [[0.0f64; 8]; 8];
    for r in 0..8 {
        for i in 0..8 {
            let mut s = y[r][i];
            for k in 0..i {
                s -= l[i][k] * nmat[r][k];
            }
            nmat[r][i] = s / l[i][i];
        }
    }
    for i in 0..8 {
        for j in 0..i {
            let m = 0.5 * (nmat[i][j] + nmat[j][i]);
            nmat[i][j] = m;
            nmat[j][i] = m;
        }
    }
    jacobi_max(&nmat) / q0
}

// ------------------------------------------------------------------ pins

fn qmul_iv(p: &[Iv; 4], q: &[Iv; 4]) -> [Iv; 4] {
    let m = |a: Iv, b: Iv| a.mul(b);
    [
        m(p[0], q[0]).sub(m(p[1], q[1])).sub(m(p[2], q[2])).sub(m(p[3], q[3])),
        m(p[0], q[1]).add(m(p[1], q[0])).add(m(p[2], q[3])).sub(m(p[3], q[2])),
        m(p[0], q[2]).sub(m(p[1], q[3])).add(m(p[2], q[0])).add(m(p[3], q[1])),
        m(p[0], q[3]).add(m(p[1], q[2])).sub(m(p[2], q[1])).add(m(p[3], q[0])),
    ]
}

fn qconj_iv(q: &[Iv; 4]) -> [Iv; 4] {
    [q[0], q[1].neg(), q[2].neg(), q[3].neg()]
}

/// phi = f(b) for a pin b = (q1, q2, q3).
fn pin_phi(q1: [Iv; 4], q2: [Iv; 4], q3: [Iv; 4]) -> [Iv; NF] {
    let two = Iv::pt(2.0);
    let (c1, c2) = (qconj_iv(&q1), qconj_iv(&q2));
    let pair13 = qmul_iv(&c1, &qconj_iv(&q3));
    [
        Iv::pt(1.0),
        two.mul(q1[0]),
        two.mul(q2[0]),
        two.mul(qmul_iv(&q1, &c2)[0]),
        two.mul(q3[0]),
        two.mul(pair13[0]),
        two.mul(qmul_iv(&c2, &q3)[0]),
        two.mul(qmul_iv(&pair13, &q2)[0]),
    ]
}

fn quat(a: [i128; 4], den: i128) -> [Iv; 4] {
    [Iv::ratio(a[0], den), Iv::ratio(a[1], den), Iv::ratio(a[2], den), Iv::ratio(a[3], den)]
}

fn pins() -> Vec<(String, [Iv; NF])> {
    let mut v = vec![];
    for mask in 0..8 {
        let s = |b: usize| if mask >> b & 1 == 1 { -1i128 } else { 1 };
        let q = |b: usize| quat([s(b), 0, 0, 0], 1);
        v.push((format!("center{}{}{}", mask & 1, mask >> 1 & 1, mask >> 2 & 1), pin_phi(q(0), q(1), q(2))));
    }
    v.push((
        "generic".to_string(),
        pin_phi(quat([1, 2, 2, 4], 5), quat([2, 3, 6, 0], 7), quat([2, 4, 5, 6], 9)),
    ));
    v.push(("ijk".to_string(), pin_phi(quat([0, 1, 0, 0], 1), quat([0, 0, 1, 0], 1), quat([0, 0, 0, 1], 1))));
    v
}

fn setups(mom: &Moments, only_haar: bool) -> Vec<(i128, i128, Setup)> {
    BETAS
        .iter()
        .filter(|b| !only_haar || b.0 == 0)
        .map(|&(n, d)| (n, d, build_setup(n, d, &mom[&beta_label((n, d))])))
        .collect()
}

// ------------------------------------------------------------------ modes

fn selftest(mom_path: &str) {
    let mom = load_moments(mom_path);
    let mut fails = 0;
    let su = setups(&mom, true);
    let s = &su[0].2;
    // Haar fixture: S = I exactly, A_l = e0 e0^T, every denominator is the constant one.
    for i in 0..8 {
        for j in 0..8 {
            let want = if i == j { 1.0 } else { 0.0 };
            if s.s[i][j].lo != want || s.s[i][j].hi != want {
                fails += 1;
                eprintln!("S[{i}][{j}] not exact: {:?}", s.s[i][j]);
            }
        }
    }
    for (name, phi) in pins() {
        for &(p, t) in &PT {
            for n in ORDERS {
                let ev = eval(s, p, t, &phi, n);
                let exact_const = ev.rc.iter().all(|r| r.delta == 0.0);
                let g_is_i = (0..8).all(|i| (0..8).all(|j| ev.g[i][j].lo == if i == j { 1.0 } else { 0.0 } && ev.g[i][j].hi == if i == j { 1.0 } else { 0.0 }));
                if !(exact_const && g_is_i) {
                    fails += 1;
                    eprintln!("Haar eval not exact for pin {name} P={p} n={n}");
                }
                for &q0 in &Q0S {
                    match rho_cert(&ev, q0) {
                        Some(r) if r <= 1e-13 / q0 + 1e-15 => {}
                        other => {
                            fails += 1;
                            eprintln!("Haar cost {other:?} at pin {name} q0={q0}");
                        }
                    }
                    match rho_cert_centered(s, &ev, q0) {
                        Some(r) if r == 0.0 => {}
                        other => {
                            fails += 1;
                            eprintln!("Haar centered cost {other:?} at pin {name} q0={q0}");
                        }
                    }
                }
            }
        }
    }
    // Chebyshev residual: |1 - x p(x)| <= delta on a synthetic range, checked on a fine grid.
    for n in 1..=4usize {
        let den0 = Iv::pt(1.25);
        let tail = Iv::pt(0.0625);
        let rc = recip_poly(den0, tail, n);
        let (lo, hi) = (rc.lo, rc.hi);
        let mut worst = 0.0f64;
        for k in 0..=2000 {
            let x = lo + (hi - lo) * (k as f64) / 2000.0;
            let w = x - rc.x0.mid();
            let mut p = 0.0;
            for m in (0..n).rev() {
                p = p * w + rc.q[m].mid();
            }
            worst = worst.max((1.0 - x * p).abs());
        }
        println!("Chebyshev n={n}: range [{lo:.4},{hi:.4}] delta={:.3e} grid max residual={:.3e}", rc.delta, worst);
        if worst > rc.delta * (1.0 + 1e-9) {
            fails += 1;
        }
    }
    println!("{}", if fails == 0 { "SELFTEST PASS" } else { "SELFTEST FAIL" });
    if fails > 0 {
        std::process::exit(1);
    }
}

fn selected(mom_path: &str, out: &str) {
    let mom = load_moments(mom_path);
    let su = setups(&mom, false);
    let pin_list = pins();
    let mut evals = fs::File::create(format!("{out}/evals.csv")).unwrap();
    let mut costs = fs::File::create(format!("{out}/cost.csv")).unwrap();
    writeln!(evals, "beta,P,t,pin,n,dG,d1,d2,rangeG_lo,rangeG_hi,range1_lo,range1_hi,range2_lo,range2_hi,z_mid,Gtrace_mid,B1trace_mid,B2trace_mid,max_rel_width,identity_defect,null_defect").unwrap();
    writeln!(costs, "beta,P,t,pin,n,q0,rho_full,rho_centered,pencil_max_over_q0").unwrap();
    for (n_b, d_b, s) in &su {
        let _ = (n_b, d_b);
        for &(p, t) in &PT {
            for (name, phi) in &pin_list {
                for n in ORDERS {
                    let ev = eval(s, p, t, phi, n);
                    let tr = |m: &Mat| (0..8).map(|i| m[i][i].mid()).sum::<f64>();
                    let mut maxw = 0.0f64;
                    for i in 0..8 {
                        for j in 0..8 {
                            let d = ev.g[i][j].mid().abs();
                            if d > 0.0 {
                                maxw = maxw.max(ev.g[i][j].width() / d);
                            }
                        }
                    }
                    // identity G' c_F = S c_{P-t}, c_F = A_t phi (exact for the exact reciprocal)
                    let cf = &ev.c_den[0];
                    let sc = mat_vec(&s.s, &ev.c_num[0]);
                    let gc = mat_vec(&ev.g, cf);
                    let mut defect = 0.0f64;
                    let mut nrm = 0.0f64;
                    for i in 0..8 {
                        defect = defect.max((gc[i].mid() - sc[i].mid()).abs());
                        nrm = nrm.max(sc[i].mid().abs());
                    }
                    // null-vector identity: (1+q0) B1 G' c_F - B2 G' c_F = q0... checked as B_j G' c_F = c_F
                    // (relative infinity-norm defect, midpoints), for j = 1, 2.
                    let gcf = mat_vec(&ev.g, cf);
                    let mut nd = 0.0f64;
                    for bm in [&ev.b1, &ev.b2] {
                        let r = mat_vec(bm, &gcf);
                        let mut num = 0.0f64;
                        let mut den = 0.0f64;
                        for i in 0..8 {
                            num = num.max((r[i].mid() - cf[i].mid()).abs());
                            den = den.max(cf[i].mid().abs());
                        }
                        nd = nd.max(num / den);
                    }
                    writeln!(
                        evals,
                        "{},{},{},{},{},{:e},{:e},{:e},{:e},{:e},{:e},{:e},{:e},{:e},{:e},{:e},{:e},{:e},{:e},{:e},{:e}",
                        s.label, p, t, name, n, ev.rc[0].delta, ev.rc[1].delta, ev.rc[2].delta,
                        ev.rc[0].lo, ev.rc[0].hi, ev.rc[1].lo, ev.rc[1].hi, ev.rc[2].lo, ev.rc[2].hi,
                        ev.z.mid(), tr(&ev.g), tr(&ev.b1), tr(&ev.b2), maxw, defect / nrm, nd
                    )
                    .unwrap();
                    for &q0 in &Q0S {
                        let r = rho_cert(&ev, q0).map(|x| x as f64).unwrap_or(-1.0);
                        let pm = pencil_max_over_q0(&ev, q0);
                        let rc = rho_cert_centered(s, &ev, q0).map(|x| x as f64).unwrap_or(-1.0);
                        writeln!(costs, "{},{},{},{},{},{:e},{:e},{:e},{:e}", s.label, p, t, name, n, q0, r, rc, pm).unwrap();
                    }
                }
            }
        }
    }
}

fn mid_vec(v: &[Iv; NF]) -> Vec<f64> {
    v.iter().map(|x| x.mid()).collect()
}

fn job_line(tag: &str, n_b: i128, d_b: i128, ev: &Eval) -> String {
    let mut s = format!("{tag} {n_b} {d_b}");
    for k in 0..3 {
        let rc = &ev.rc[k];
        let mut w = ev.c_den[k];
        w[0] = w[0].sub(rc.x0);
        s += &format!(" {}", rc.q.len());
        for x in mid_vec(&ev.c_num[k]).iter().chain(mid_vec(&w).iter()) {
            s += &format!(" {:e}", x);
        }
        for q in &rc.q {
            s += &format!(" {:e}", q.mid());
        }
    }
    s
}

fn jobs(mom_path: &str, out: &str) {
    let mom = load_moments(mom_path);
    let su = setups(&mom, false);
    let mut f = fs::File::create(out).unwrap();
    for (n_b, d_b, s) in &su {
        for &(p, t) in &PT {
            for (pi, (_, phi)) in pins().iter().enumerate() {
                for n in ORDERS {
                    let ev = eval(s, p, t, phi, n);
                    let tag = format!("{}|P={}|pin={}|n={}", s.label, p, pi, n);
                    writeln!(f, "{}", job_line(&tag, *n_b, *d_b, &ev)).unwrap();
                }
            }
        }
    }
}

fn nodal(mom_path: &str, gpu: &str) {
    let mom = load_moments(mom_path);
    let su = setups(&mom, false);
    let pin_list = pins();
    let mut groups: HashMap<String, Vec<(usize, usize, usize, f64, f64)>> = HashMap::new();
    for line in fs::read_to_string(gpu).unwrap().lines() {
        let c: Vec<&str> = line.split(',').collect();
        if c.len() != 6 || c[0] == "tag" {
            continue;
        }
        groups.entry(c[0].to_string()).or_default().push((c[1].parse().unwrap(), c[2].parse().unwrap(), c[3].parse().unwrap(), c[4].parse().unwrap(), c[5].parse().unwrap()));
    }
    let (mut worst, mut bad, mut rows) = (0.0f64, 0usize, 0usize);
    for (tag, entries) in &groups {
        let parts: Vec<&str> = tag.split('|').collect();
        let s = &su.iter().find(|x| x.2.label == parts[0]).unwrap().2;
        let p: usize = parts[1][2..].parse().unwrap();
        let pi: usize = parts[2][4..].parse().unwrap();
        let n: usize = parts[3][2..].parse().unwrap();
        let t = PT.iter().find(|x| x.0 == p).unwrap().1;
        let ev = eval(s, p, t, &pin_list[pi].1, n);
        for &(m, i, j, sum, abs) in entries {
            let iv = ev.gj[m][i][j];
            rows += 1;
            let tol = NODAL_TOLERANCE * abs.max(1e-300);
            let dev = if sum < iv.lo { iv.lo - sum } else if sum > iv.hi { sum - iv.hi } else { 0.0 };
            worst = worst.max(dev / abs.max(1e-300));
            if dev > tol {
                bad += 1;
                if bad < 10 {
                    eprintln!("{tag} m={m} ({i},{j}) nodal {sum:e} interval [{:e},{:e}] abs {abs:e}", iv.lo, iv.hi);
                }
            }
        }
    }
    println!("jobs {}, entries {}, outside enclosure+tolerance {}, worst relative-to-abs deviation {:e}", groups.len(), rows, bad, worst);
    println!("{}", if bad == 0 && rows > 0 { "NODAL PASS" } else { "NODAL FAIL" });
}

struct BoxCell {
    lo: [f64; 7],
    hi: [f64; 7],
    depth: u32,
}

/// Extremes of the generalized eigenvalues of (W, G) on the centered hyperplane c . n = 0, in
/// midpoint f64 (a guard, not a certificate). The hyperplane basis is e_i - (n_i/n_k) e_k.
fn hyperplane_extremes(su: &Setup, ev: &Eval, w_full: &[[f64; 8]; 8]) -> (f64, f64) {
    let g = mid_mat(&ev.g);
    let nv = mat_vec(&su.s, &ev.c_num[0]);
    let k = (0..NF).max_by(|&a, &b| nv[a].mid().abs().partial_cmp(&nv[b].mid().abs()).unwrap()).unwrap();
    let idx: Vec<usize> = (0..NF).filter(|&i| i != k).collect();
    let rho: Vec<f64> = idx.iter().map(|&i| nv[i].mid() / nv[k].mid()).collect();
    let restrict = |m: &[[f64; 8]; 8], pad: f64| {
        let mut h = [[0.0f64; 8]; 8];
        for (a, &i) in idx.iter().enumerate() {
            for (b, &j) in idx.iter().enumerate() {
                h[a][b] = m[i][j] - rho[b] * m[i][k] - rho[a] * m[k][j] + rho[a] * rho[b] * m[k][k];
            }
        }
        h[7][7] = pad;
        h
    };
    let gh = restrict(&g, 1.0);
    let extreme = |pad: f64, negate: bool| {
        let mut wh = restrict(w_full, pad);
        if negate {
            for r in wh.iter_mut() {
                for x in r.iter_mut() {
                    *x = -*x;
                }
            }
        }
        // Cholesky gh = L L^T, N = L^-1 wh L^-T
        let mut l = [[0.0f64; 8]; 8];
        for i in 0..8 {
            for j in 0..=i {
                let mut s = gh[i][j];
                for q in 0..j {
                    s -= l[i][q] * l[j][q];
                }
                l[i][j] = if i == j { s.sqrt() } else { s / l[j][j] };
            }
        }
        let mut y = [[0.0f64; 8]; 8];
        for c in 0..8 {
            for i in 0..8 {
                let mut s = wh[i][c];
                for q in 0..i {
                    s -= l[i][q] * y[q][c];
                }
                y[i][c] = s / l[i][i];
            }
        }
        let mut nm = [[0.0f64; 8]; 8];
        for r in 0..8 {
            for i in 0..8 {
                let mut s = y[r][i];
                for q in 0..i {
                    s -= l[i][q] * nm[r][q];
                }
                nm[r][i] = s / l[i][i];
            }
        }
        for i in 0..8 {
            for j in 0..i {
                let m = 0.5 * (nm[i][j] + nm[j][i]);
                nm[i][j] = m;
                nm[j][i] = m;
            }
        }
        jacobi_max(&nm)
    };
    // max uses pad -1e30 (never the largest), min = -max of the negated matrix with pad +1e30 -> -1e30.
    let max = extreme(-1e30, false);
    let min = -extreme(1e30, true);
    (min, max)
}

/// Review C2 and the guard against an exchange of B'_1 and B'_2. Markov property: K_2 <= K_1 on
/// centered functions, so the pencil (G (B'_1 - B'_2) G, G) on the centered hyperplane has
/// smallest eigenvalue >= 0 (up to rounding). An exchange of B'_1 and B'_2 turns it into -max.
/// `null_defect` is blind to this exchange because B'_j G' c_F = c_F holds for each j separately.
/// The controls are the centered test at beta = 1/2 for q0 = 1e-9 (fails) and 3e-9 (passes).
fn guards(mom_path: &str, out: &str) {
    let mom = load_moments(mom_path);
    let su = setups(&mom, false);
    let pin_list = pins();
    let mut gf = fs::File::create(format!("{out}/guards.csv")).unwrap();
    let mut cf = fs::File::create(format!("{out}/controls.csv")).unwrap();
    writeln!(gf, "beta,P,pin,n,order_min_correct,order_max_correct,order_min_if_exchanged").unwrap();
    writeln!(cf, "beta,P,pin,n,q0,rho_centered,rho_full").unwrap();
    for (n_b, _, s) in &su {
        if *n_b == 0 {
            continue;
        }
        for &(p, t) in &PT {
            for (name, phi) in &pin_list {
                for n in ORDERS {
                    let ev = eval(s, p, t, phi, n);
                    let g = mid_mat(&ev.g);
                    let b1 = mid_mat(&ev.b1);
                    let b2 = mid_mat(&ev.b2);
                    let mut d = [[0.0f64; 8]; 8];
                    for i in 0..8 {
                        for j in 0..8 {
                            d[i][j] = b1[i][j] - b2[i][j];
                        }
                    }
                    let w = fmul(&fmul(&g, &d), &g);
                    let (mn, mx) = hyperplane_extremes(s, &ev, &w);
                    writeln!(gf, "{},{},{},{},{:e},{:e},{:e}", s.label, p, name, n, mn, mx, -mx).unwrap();
                    if n == 4 && s.label == "1/2" {
                        for q0 in [1e-9f64, 3e-9] {
                            let rc = rho_cert_centered(s, &ev, q0).map(|x| x as f64).unwrap_or(-1.0);
                            let rf = rho_cert(&ev, q0).map(|x| x as f64).unwrap_or(-1.0);
                            writeln!(cf, "{},{},{},{},{:e},{:e},{:e}", s.label, p, name, n, q0, rc, rf).unwrap();
                        }
                    }
                }
            }
        }
    }
}

fn cover(mom_path: &str, out: &str) {
    std::panic::set_hook(Box::new(|_| {}));
    let mom = load_moments(mom_path);
    let su = setups(&mom, false);
    let mut f = fs::File::create(out).unwrap();
    writeln!(f, "beta,P,t,n,q0,rho_target,certified_volume_fraction,unresolved_boxes,boxes_evaluated,max_depth,all_certified").unwrap();
    let rho_target = 0.1;
    let cap = 6000usize;
    for (n_b, _, s) in &su {
        if *n_b == 0 {
            continue;
        }
        for &(p, t) in &PT {
            for n in [2usize, 3] {
                for &q0 in &Q0S {
                    let mut stack = vec![BoxCell { lo: [-2.0; 7], hi: [2.0; 7], depth: 0 }];
                    let (mut cert_vol, mut unresolved, mut evaluated, mut max_depth) = (0.0f64, 0usize, 0usize, 0u32);
                    while let Some(b) = stack.pop() {
                        evaluated += 1;
                        max_depth = max_depth.max(b.depth);
                        let mut phi = [Iv::pt(1.0); NF];
                        for k in 0..7 {
                            phi[k + 1] = Iv { lo: b.lo[k], hi: b.hi[k] };
                        }
                        let ok = std::panic::catch_unwind(|| {
                            let ev = eval(s, p, t, &phi, n);
                            pass_centered(s, &ev, q0, rho_target * q0)
                        })
                        .unwrap_or(false);
                        let vol: f64 = (0..7).map(|k| (b.hi[k] - b.lo[k]) / 4.0).product();
                        if ok {
                            cert_vol += vol;
                        } else if evaluated + stack.len() >= cap {
                            unresolved += 1;
                        } else {
                            let k = (0..7).max_by(|&a, &c| (b.hi[a] - b.lo[a]).partial_cmp(&(b.hi[c] - b.lo[c])).unwrap()).unwrap();
                            let m = 0.5 * (b.lo[k] + b.hi[k]);
                            let (mut l, mut r) = (BoxCell { lo: b.lo, hi: b.hi, depth: b.depth + 1 }, BoxCell { lo: b.lo, hi: b.hi, depth: b.depth + 1 });
                            l.hi[k] = m;
                            r.lo[k] = m;
                            stack.push(l);
                            stack.push(r);
                        }
                    }
                    writeln!(f, "{},{},{},{},{:e},{},{:.9},{},{},{},{}", s.label, p, t, n, q0, rho_target, cert_vol, unresolved, evaluated, max_depth, unresolved == 0).unwrap();
                    f.flush().unwrap();
                }
            }
        }
    }
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    match a.get(1).map(|s| s.as_str()) {
        Some("selftest") => selftest(&a[2]),
        Some("selected") => selected(&a[2], &a[3]),
        Some("jobs") => jobs(&a[2], &a[3]),
        Some("nodal") => nodal(&a[2], &a[3]),
        Some("cover") => cover(&a[2], &a[3]),
        Some("guards") => guards(&a[2], &a[3]),
        _ => eprintln!("usage: ym_n36b_gram selftest|selected|jobs|nodal|cover ..."),
    }
}
