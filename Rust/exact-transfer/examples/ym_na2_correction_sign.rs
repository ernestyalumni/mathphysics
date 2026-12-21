//! YM-NA2. First correction in 1/beta to the corner-pair gate of the pinned
//! SU(2) and U(1) Wilson laws. Standard library only.
//!
//! The exact two-block gate for pins y is 1 - rho(y), with rho(y) the maximal
//! correlation of the links exclusive to the two blocks. This program computes
//! the Gaussian value rho_0 and the coefficient of 1/beta on the branch that
//! starts at the top canonical pair, for flat pins and averaged over pins drawn
//! from the massless Gaussian exterior. See the registration in
//! ledger/evidence/YM-NA2/registration.md for the formulas.
//!
//! Conventions: SU(2) link = exp(x/sqrt(beta)), x a pure quaternion; action
//! beta (1 - Re U_p). U(1) link = exp(i x/sqrt(beta)); action beta (1 - cos).

use std::collections::HashMap;
use std::f64::consts::PI;

#[path = "ym_na2/cluster.rs"]
mod cluster;

// ---------------------------------------------------------------- packed symmetric matrices

struct Packed {
    dim: usize,
    a: Vec<f64>,
}

#[inline]
fn row_start(i: usize) -> usize {
    i * (i + 1) / 2
}

impl Packed {
    fn zeros(dim: usize) -> Self {
        Packed { dim, a: vec![0.0; row_start(dim)] }
    }
    #[inline]
    fn get(&self, i: usize, j: usize) -> f64 {
        if i >= j {
            self.a[row_start(i) + j]
        } else {
            self.a[row_start(j) + i]
        }
    }
    #[inline]
    fn add(&mut self, i: usize, j: usize, v: f64) {
        let k = if i >= j { row_start(i) + j } else { row_start(j) + i };
        self.a[k] += v;
    }
    fn row(&self, i: usize, out: &mut [f64]) {
        let s = row_start(i);
        out[..=i].copy_from_slice(&self.a[s..s + i + 1]);
        for k in i + 1..self.dim {
            out[k] = self.a[row_start(k) + i];
        }
    }
    /// y = self * x
    fn mul(&self, x: &[f64]) -> Vec<f64> {
        let mut y = vec![0.0; self.dim];
        for i in 0..self.dim {
            let s = row_start(i);
            let r = &self.a[s..s + i + 1];
            let xi = x[i];
            let mut acc = 0.0;
            if xi != 0.0 {
                for j in 0..i {
                    acc += r[j] * x[j];
                    y[j] += r[j] * xi;
                }
            } else {
                for j in 0..i {
                    acc += r[j] * x[j];
                }
            }
            y[i] += acc + r[i] * xi;
        }
        y
    }
    /// In-place Cholesky factorization, lower triangle by rows.
    fn cholesky(&mut self) {
        for i in 0..self.dim {
            let si = row_start(i);
            let (head, tail) = self.a.split_at_mut(si);
            let ri = &mut tail[..i + 1];
            for j in 0..i {
                let sj = row_start(j);
                let rj = &head[sj..sj + j + 1];
                let d = dot(&ri[..j], &rj[..j]);
                ri[j] = (ri[j] - d) / rj[j];
            }
            let d = dot(&ri[..i], &ri[..i]);
            let p = ri[i] - d;
            assert!(p > 0.0, "matrix not positive definite at row {} ({})", i, p);
            ri[i] = p.sqrt();
        }
    }
    /// In-place inverse of a positive definite matrix.
    fn invert(&mut self) {
        self.cholesky();
        // inverse of the lower factor, row by row
        let mut tmp = vec![0.0; self.dim];
        for i in 0..self.dim {
            let si = row_start(i);
            let (head, tail) = self.a.split_at_mut(si);
            let ri = &mut tail[..i + 1];
            let inv = 1.0 / ri[i];
            for t in tmp[..i].iter_mut() {
                *t = 0.0;
            }
            for k in 0..i {
                let f = ri[k];
                if f != 0.0 {
                    let sk = row_start(k);
                    axpy(f, &head[sk..sk + k + 1], &mut tmp[..k + 1]);
                }
            }
            for j in 0..i {
                ri[j] = -inv * tmp[j];
            }
            ri[i] = inv;
        }
        // product (L^-T)(L^-1)
        for k in 0..self.dim {
            let sk = row_start(k);
            let (head, tail) = self.a.split_at_mut(sk);
            let rk = &mut tail[..k + 1];
            for i in 0..k {
                let f = rk[i];
                if f != 0.0 {
                    let si = row_start(i);
                    axpy(f, &rk[..i + 1], &mut head[si..si + i + 1]);
                }
            }
            let f = rk[k];
            for v in rk.iter_mut() {
                *v *= f;
            }
        }
    }
}

#[inline]
fn dot(a: &[f64], b: &[f64]) -> f64 {
    let n = a.len();
    let mut s = [0.0f64; 8];
    let m = n / 8 * 8;
    let (a0, a1) = a.split_at(m);
    let (b0, b1) = b[..n].split_at(m);
    for (x, y) in a0.chunks_exact(8).zip(b0.chunks_exact(8)) {
        for k in 0..8 {
            s[k] += x[k] * y[k];
        }
    }
    let mut t: f64 = s.iter().sum();
    for (x, y) in a1.iter().zip(b1) {
        t += x * y;
    }
    t
}

#[inline]
fn axpy(f: f64, x: &[f64], y: &mut [f64]) {
    for (a, b) in x.iter().zip(y.iter_mut()) {
        *b += f * a;
    }
}

// ---------------------------------------------------------------- small dense matrices

#[derive(Clone)]
struct Mat {
    r: usize,
    c: usize,
    a: Vec<f64>,
}

impl Mat {
    fn zeros(r: usize, c: usize) -> Self {
        Mat { r, c, a: vec![0.0; r * c] }
    }
    fn at(&self, i: usize, j: usize) -> f64 {
        self.a[i * self.c + j]
    }
    fn set(&mut self, i: usize, j: usize, v: f64) {
        self.a[i * self.c + j] = v;
    }
    fn mul(&self, o: &Mat) -> Mat {
        assert_eq!(self.c, o.r);
        let mut m = Mat::zeros(self.r, o.c);
        for i in 0..self.r {
            for k in 0..self.c {
                let f = self.at(i, k);
                if f != 0.0 {
                    for j in 0..o.c {
                        m.a[i * o.c + j] += f * o.a[k * o.c + j];
                    }
                }
            }
        }
        m
    }
    fn t(&self) -> Mat {
        let mut m = Mat::zeros(self.c, self.r);
        for i in 0..self.r {
            for j in 0..self.c {
                m.a[j * self.r + i] = self.at(i, j);
            }
        }
        m
    }
    fn sub(&self, o: &Mat) -> Mat {
        let mut m = self.clone();
        for (x, y) in m.a.iter_mut().zip(&o.a) {
            *x -= y;
        }
        m
    }
    fn sym(&self) -> Mat {
        let mut m = self.clone();
        for i in 0..self.r {
            for j in 0..self.r {
                m.set(i, j, 0.5 * (self.at(i, j) + self.at(j, i)));
            }
        }
        m
    }
    fn inverse_spd(&self) -> Mat {
        let mut p = Packed::zeros(self.r);
        for i in 0..self.r {
            for j in 0..=i {
                p.add(i, j, 0.5 * (self.at(i, j) + self.at(j, i)));
            }
        }
        p.invert();
        let mut m = Mat::zeros(self.r, self.r);
        for i in 0..self.r {
            for j in 0..self.r {
                m.set(i, j, p.get(i, j));
            }
        }
        m
    }
    fn chol_lower(&self) -> Mat {
        let mut p = Packed::zeros(self.r);
        for i in 0..self.r {
            for j in 0..=i {
                p.add(i, j, self.at(i, j));
            }
        }
        p.cholesky();
        let mut m = Mat::zeros(self.r, self.r);
        for i in 0..self.r {
            for j in 0..=i {
                m.set(i, j, p.get(i, j));
            }
        }
        m
    }
    fn lower_inverse(&self) -> Mat {
        let n = self.r;
        let mut m = Mat::zeros(n, n);
        for c in 0..n {
            for i in c..n {
                let mut s = if i == c { 1.0 } else { 0.0 };
                for k in c..i {
                    s -= self.at(i, k) * m.at(k, c);
                }
                m.set(i, c, s / self.at(i, i));
            }
        }
        m
    }
}

/// Jacobi eigenvalue method; returns eigenvalues in descending order and the
/// eigenvectors as columns.
fn jacobi(m: &Mat) -> (Vec<f64>, Mat) {
    let n = m.r;
    let mut a = m.sym();
    let mut v = Mat::zeros(n, n);
    for i in 0..n {
        v.set(i, i, 1.0);
    }
    for _sweep in 0..60 {
        let mut off = 0.0;
        let mut dia = 0.0;
        for i in 0..n {
            dia += a.at(i, i) * a.at(i, i);
            for j in 0..i {
                off += a.at(i, j) * a.at(i, j);
            }
        }
        if off <= 1e-30 * (dia + 1e-300) {
            break;
        }
        for p in 0..n {
            for q in p + 1..n {
                let apq = a.at(p, q);
                if apq == 0.0 {
                    continue;
                }
                let th = (a.at(q, q) - a.at(p, p)) / (2.0 * apq);
                let t = th.signum() / (th.abs() + (1.0 + th * th).sqrt());
                let t = if th == 0.0 { 1.0 } else { t };
                let c = 1.0 / (1.0 + t * t).sqrt();
                let s = t * c;
                for k in 0..n {
                    let x = a.at(k, p);
                    let y = a.at(k, q);
                    a.set(k, p, c * x - s * y);
                    a.set(k, q, s * x + c * y);
                }
                for k in 0..n {
                    let x = a.at(p, k);
                    let y = a.at(q, k);
                    a.set(p, k, c * x - s * y);
                    a.set(q, k, s * x + c * y);
                }
                for k in 0..n {
                    let x = v.at(k, p);
                    let y = v.at(k, q);
                    v.set(k, p, c * x - s * y);
                    v.set(k, q, s * x + c * y);
                }
            }
        }
    }
    let mut idx: Vec<usize> = (0..n).collect();
    idx.sort_by(|&x, &y| a.at(y, y).partial_cmp(&a.at(x, x)).unwrap());
    let vals = idx.iter().map(|&i| a.at(i, i)).collect();
    let mut w = Mat::zeros(n, n);
    for (c, &i) in idx.iter().enumerate() {
        for k in 0..n {
            w.set(k, c, v.at(k, i));
        }
    }
    (vals, w)
}

// ---------------------------------------------------------------- the model

/// A plaquette: the legs that are not identically zero, in cyclic order.
/// Index below `nu` is an unknown link; `nu + j` is collar link j.
#[derive(Clone)]
struct Plaquette {
    legs: Vec<(usize, f64)>,
}

struct Model {
    na: usize,
    no: usize,
    nb: usize,
    nc: usize,
    plaq: Vec<Plaquette>,
}

impl Model {
    fn nu(&self) -> usize {
        self.na + self.no + self.nb
    }
    fn label(&self, i: usize) -> u8 {
        if i < self.na {
            0
        } else if i < self.na + self.no {
            1
        } else {
            2
        }
    }
}

struct Csr {
    rows: Vec<Vec<(usize, f64)>>,
}

impl Csr {
    fn mul(&self, x: &[f64]) -> Vec<f64> {
        self.rows.iter().map(|r| r.iter().map(|&(k, v)| v * x[k]).sum()).collect()
    }
    fn nnz(&self) -> usize {
        self.rows.iter().map(|r| r.len()).sum()
    }
}

fn compress(rows: Vec<HashMap<usize, f64>>) -> Csr {
    let rows = rows
        .into_iter()
        .map(|h| {
            let mut r: Vec<(usize, f64)> = h.into_iter().filter(|x| x.1 != 0.0).collect();
            r.sort_by_key(|x| x.0);
            r
        })
        .collect();
    Csr { rows }
}

/// Sparse quadratic form sum_p s_p s_p^T: (unknown-unknown, unknown-collar).
fn quadratic_form(m: &Model) -> (Csr, Csr) {
    let nu = m.nu();
    let mut q: Vec<HashMap<usize, f64>> = vec![HashMap::new(); nu];
    let mut qc: Vec<HashMap<usize, f64>> = vec![HashMap::new(); nu];
    for p in &m.plaq {
        for &(i, si) in &p.legs {
            if i >= nu {
                continue;
            }
            for &(j, sj) in &p.legs {
                if j < nu {
                    *q[i].entry(j).or_insert(0.0) += si * sj;
                } else {
                    *qc[i].entry(j - nu).or_insert(0.0) += si * sj;
                }
            }
        }
    }
    (compress(q), compress(qc))
}

/// The antisymmetric matrix t(w, ., .) of the cubic vertex
/// S_3 = sum_p sum_{i<j<k} det(X_i, X_j, X_k), restricted to unknown links.
/// `w` is indexed by unknown links and, if longer, by collar links as well.
fn cubic_matrix(m: &Model, w: &[f64]) -> Csr {
    let nu = m.nu();
    let mut t: Vec<HashMap<usize, f64>> = vec![HashMap::new(); nu];
    for p in &m.plaq {
        let l = p.legs.len();
        for a in 0..l {
            for b in a + 1..l {
                for c in b + 1..l {
                    let (ia, sa) = p.legs[a];
                    let (ib, sb) = p.legs[b];
                    let (ic, sc) = p.legs[c];
                    let s = sa * sb * sc;
                    let wa = if ia < w.len() { w[ia] } else { 0.0 };
                    let wb = if ib < w.len() { w[ib] } else { 0.0 };
                    let wc = if ic < w.len() { w[ic] } else { 0.0 };
                    let mut put = |i: usize, j: usize, v: f64| {
                        if v != 0.0 && i < nu && j < nu {
                            *t[i].entry(j).or_insert(0.0) += v;
                            *t[j].entry(i).or_insert(0.0) -= v;
                        }
                    };
                    put(ib, ic, s * wa);
                    put(ia, ic, -s * wb);
                    put(ia, ib, s * wc);
                }
            }
        }
    }
    compress(t)
}

/// Quartic monomials -Re(X_i1 X_i2 X_i3 X_i4) / prod m! with i1 <= i2 <= i3 <= i4.
fn quartic_monomials(l: usize) -> Vec<([usize; 4], f64)> {
    let mut v = Vec::new();
    for a in 0..l {
        for b in a..l {
            for c in b..l {
                for d in c..l {
                    let mut f = 1.0;
                    for k in 0..l {
                        let mult = [a, b, c, d].iter().filter(|&&x| x == k).count();
                        f *= [1.0, 1.0, 2.0, 6.0, 24.0][mult];
                    }
                    v.push(([a, b, c, d], -1.0 / f));
                }
            }
        }
    }
    v
}

/// Bilinear forms of the Wick-contracted quartic vertex of one plaquette with
/// color-diagonal covariance g (legs with signs included). Returns
/// (SU(2) full Wilson, SU(2) artifact -|s|^4/24, U(1) artifact).
fn quartic_bilinear(l: usize, g: &[[f64; 4]; 4], p: &[f64; 4], q: &[f64; 4]) -> (f64, f64, f64) {
    let mut full = 0.0;
    for (m, k) in quartic_monomials(l) {
        let pair = |i: usize, j: usize| p[m[i]] * q[m[j]] + p[m[j]] * q[m[i]];
        let gg = |i: usize, j: usize| g[m[i]][m[j]];
        full += k
            * (3.0 * gg(0, 1) * pair(2, 3)
                + 3.0 * gg(2, 3) * pair(0, 1)
                + 3.0 * gg(0, 3) * pair(1, 2)
                + 3.0 * gg(1, 2) * pair(0, 3)
                - gg(0, 2) * pair(1, 3)
                - gg(1, 3) * pair(0, 2));
    }
    let (mut var, mut sp, mut sq) = (0.0, 0.0, 0.0);
    for i in 0..l {
        sp += p[i];
        sq += q[i];
        for j in 0..l {
            var += g[i][j];
        }
    }
    (full, -5.0 / 6.0 * var * sp * sq, -0.5 * var * sp * sq)
}

// ---------------------------------------------------------------- one-loop engine

struct Canon {
    rho: Vec<f64>,
    ut: Vec<Vec<f64>>, // D u_i on all unknown links, for rho_i > cut
    vt: Vec<Vec<f64>>,
    mult: usize,
    ea: Mat, // N x No matrix E with P_A = E Pi_A E^T off A
    pi_a: Mat,
    pi_b: Mat,
}

struct Flat {
    rho0: f64,
    mult: usize,
    quartic: f64,
    haar: f64,
    bubble: f64,
    level2: f64,
    art_su2: f64,
    c_u1: f64,
    c_u1_uniform: f64,
}

impl Flat {
    fn wilson(&self) -> f64 {
        self.quartic + self.haar + self.bubble + self.level2
    }
    fn manton(&self) -> f64 {
        self.wilson() - self.art_su2
    }
}

fn propagator(m: &Model, q: &Csr) -> Packed {
    let mut d = Packed::zeros(m.nu());
    for (i, r) in q.rows.iter().enumerate() {
        for &(j, v) in r {
            if j <= i {
                d.add(i, j, v);
            }
        }
    }
    d.invert();
    d
}

/// Canonical correlations of (x_A, x_B) and the propagated canonical variates.
fn canonical(m: &Model, q: &Csr, d: &Packed) -> Canon {
    let nu = m.nu();
    let (na, no) = (m.na, m.no);
    let mut coo = Mat::zeros(no, no);
    for i in 0..no {
        for j in 0..no {
            coo.set(i, j, d.get(na + i, na + j));
        }
    }
    let cinv = coo.inverse_spd();
    let mut dxo = Mat::zeros(nu, no);
    for i in 0..nu {
        for j in 0..no {
            dxo.set(i, j, d.get(i, na + j));
        }
    }
    // X_S = Q_SS^{-1} Q_SO = D_SS Q_SO - D_SO C^{-1} D_OS Q_SO, and s_S = Q_OS X_S
    let side = |lab: u8| -> Mat {
        // W = D_{.S} Q_SO restricted to rows S and O
        let mut w = Mat::zeros(nu, no);
        for o in 0..no {
            for &(s, val) in &q.rows[na + o] {
                if m.label(s) == lab {
                    for i in 0..nu {
                        if m.label(i) == lab || m.label(i) == 1 {
                            w.a[i * no + o] += d.get(i, s) * val;
                        }
                    }
                }
            }
        }
        let mut wo = Mat::zeros(no, no);
        for i in 0..no {
            for j in 0..no {
                wo.set(i, j, w.at(na + i, j));
            }
        }
        let corr = cinv.mul(&wo);
        let mut s = Mat::zeros(no, no);
        for o in 0..no {
            for &(x, val) in &q.rows[na + o] {
                if m.label(x) == lab {
                    for j in 0..no {
                        let mut e = w.at(x, j);
                        for k in 0..no {
                            e -= dxo.at(x, k) * corr.at(k, j);
                        }
                        s.a[o * no + j] += val * e;
                    }
                }
            }
        }
        s.sym()
    };
    let sa = side(0);
    let sb = side(2);
    let mut qoo = Mat::zeros(no, no);
    for o in 0..no {
        for &(x, val) in &q.rows[na + o] {
            if m.label(x) == 1 {
                qoo.set(o, x - na, val);
            }
        }
    }
    // consistency: C^{-1} = Q_OO - s_A - s_B
    let chk = qoo.sub(&sa).sub(&sb).sub(&cinv);
    let worst = chk.a.iter().fold(0.0f64, |a, x| a.max(x.abs()));
    assert!(worst < 1e-8, "Schur complement check failed: {}", worst);
    // Cov(x_O | x_A) = (Q_OO - s_B)^{-1}; P_A = C - that
    let pa = coo.sub(&qoo.sub(&sb).inverse_spd()).sym();
    let pb = coo.sub(&qoo.sub(&sa).inverse_spd()).sym();
    let l = coo.chol_lower();
    let li = l.lower_inverse();
    let ra = li.mul(&pa).mul(&li.t()).sym();
    let rb = li.mul(&pb).mul(&li.t()).sym();
    let (eb, vb) = jacobi(&rb);
    let mut half = Mat::zeros(no, no);
    let mut ihalf = Mat::zeros(no, no);
    for i in 0..no {
        for j in 0..no {
            let (mut x, mut y) = (0.0, 0.0);
            for k in 0..no {
                if eb[k] > 1e-13 {
                    x += vb.at(i, k) * vb.at(j, k) * eb[k].sqrt();
                    y += vb.at(i, k) * vb.at(j, k) / eb[k].sqrt();
                }
            }
            half.set(i, j, x);
            ihalf.set(i, j, y);
        }
    }
    let (e2, z) = jacobi(&half.mul(&ra).mul(&half));
    let rho: Vec<f64> = e2.iter().map(|x| x.max(0.0).sqrt()).collect();
    let mut mult = 1;
    while mult < no && rho[0] - rho[mult] < 1e-7 * rho[0] {
        mult += 1;
    }
    let lit = li.t();
    let col = |a: &Mat, c: usize| -> Vec<f64> { (0..a.r).map(|i| a.at(i, c)).collect() };
    let apply = |a: &Mat, x: &[f64]| -> Vec<f64> {
        (0..a.r).map(|i| dot(&a.a[i * a.c..(i + 1) * a.c], x)).collect()
    };
    let mut ut = Vec::new();
    let mut vt = Vec::new();
    for i in 0..no {
        if rho[i] < 1e-7 {
            break;
        }
        let zi = col(&z, i);
        let qh = apply(&ihalf, &zi);
        let ph: Vec<f64> = apply(&rb, &qh).iter().map(|x| x / rho[i]).collect();
        let qv = apply(&lit, &qh);
        let pv = apply(&lit, &ph);
        let pap = apply(&pa, &pv);
        let pbq = apply(&pb, &qv);
        let cpap = apply(&cinv, &pap);
        let cpbq = apply(&cinv, &pbq);
        let mut uu = vec![0.0; nu];
        let mut vv = vec![0.0; nu];
        for x in 0..nu {
            let r = &dxo.a[x * no..(x + 1) * no];
            match m.label(x) {
                0 => {
                    uu[x] = dot(r, &pv);
                    vv[x] = dot(r, &cpbq);
                }
                1 => {
                    uu[x] = pap[x - na];
                    vv[x] = pbq[x - na];
                }
                _ => {
                    uu[x] = dot(r, &cpap);
                    vv[x] = dot(r, &qv);
                }
            }
        }
        ut.push(uu);
        vt.push(vv);
    }
    let pi_a = cinv.mul(&pa).mul(&cinv).sym();
    let pi_b = cinv.mul(&pb).mul(&cinv).sym();
    Canon { rho, ut, vt, mult, ea: dxo, pi_a, pi_b }
}

/// Row provider for D (which = None) or for the covariance of E[x | x_S],
/// S = A or B.
struct Rows<'a> {
    d: &'a Packed,
    m: &'a Model,
    c: &'a Canon,
    side: Option<u8>,
    cache: HashMap<usize, Vec<f64>>,
    order: Vec<usize>,
    next: usize,
}

const CACHE_ROWS: usize = 400;

impl<'a> Rows<'a> {
    fn new(d: &'a Packed, m: &'a Model, c: &'a Canon, side: Option<u8>) -> Self {
        Rows { d, m, c, side, cache: HashMap::new(), order: Vec::new(), next: 0 }
    }
    fn fetch(&mut self, k: usize) {
        if self.cache.contains_key(&k) {
            return;
        }
        let nu = self.m.nu();
        let mut buf = if self.order.len() < CACHE_ROWS {
            self.order.push(k);
            vec![0.0; nu]
        } else {
            let old = self.order[self.next];
            self.order[self.next] = k;
            self.next = (self.next + 1) % CACHE_ROWS;
            self.cache.remove(&old).unwrap()
        };
        self.d.row(k, &mut buf);
        if let Some(s) = self.side {
            if self.m.label(k) != s {
                let no = self.m.no;
                let e = &self.c.ea;
                let pi = if s == 0 { &self.c.pi_a } else { &self.c.pi_b };
                let ek = &e.a[k * no..(k + 1) * no];
                let g: Vec<f64> = (0..no).map(|i| dot(&pi.a[i * no..(i + 1) * no], ek)).collect();
                for x in 0..nu {
                    if self.m.label(x) != s {
                        buf[x] = dot(&e.a[x * no..(x + 1) * no], &g);
                    }
                }
            }
        }
        self.cache.insert(k, buf);
    }
}

/// -tr(M_p R M_q R) for each listed pair, R the row provider's matrix.
fn trace_pairs(rows: &mut Rows, ms: &[&Csr], pairs: &[(usize, usize)]) -> Vec<f64> {
    let nu = rows.m.nu();
    let mut out = vec![0.0; pairs.len()];
    let mut z = vec![0.0; nu];
    for i in 0..nu {
        for p in 0..ms.len() {
            if ms[p].rows[i].is_empty() || !pairs.iter().any(|x| x.0 == p) {
                continue;
            }
            for v in z.iter_mut() {
                *v = 0.0;
            }
            for &(k, val) in &ms[p].rows[i] {
                rows.fetch(k);
                axpy(val, &rows.cache[&k], &mut z);
            }
            rows.fetch(i);
            let ri = &rows.cache[&i];
            for (n, pr) in pairs.iter().enumerate() {
                if pr.0 != p {
                    continue;
                }
                // sum_l sum_k z_l M_q[l][k] R[k][i]
                let mut s = 0.0;
                for (l, r) in ms[pr.1].rows.iter().enumerate() {
                    if r.is_empty() {
                        continue;
                    }
                    let mut t = 0.0;
                    for &(k, v) in r {
                        t += v * ri[k];
                    }
                    s += z[l] * t;
                }
                out[n] -= s;
            }
        }
    }
    out
}

fn leg_vec(p: &Plaquette, x: &[f64]) -> [f64; 4] {
    let mut r = [0.0; 4];
    for (k, &(i, s)) in p.legs.iter().enumerate() {
        r[k] = if i < x.len() { s * x[i] } else { 0.0 };
    }
    r
}

fn combine(rho0: f64, uv: f64, uu: f64, vv: f64) -> f64 {
    uv - 0.5 * rho0 * (uu + vv)
}

fn lin(a: &[f64], f: f64, b: &[f64]) -> Vec<f64> {
    a.iter().zip(b).map(|(x, y)| x + f * y).collect()
}

fn flat_coefficients(m: &Model, q: &Csr, d: &Packed, c: &Canon, top: usize) -> Flat {
    let nu = m.nu();
    let rho0 = c.rho[top];
    let (u, v) = (&c.ut[top], &c.vt[top]);
    // normalization checks
    let qu = q.mul(u);
    let qv = q.mul(v);
    assert!((dot(&qu, u) - 1.0).abs() < 1e-8, "norm u {}", dot(&qu, u));
    assert!((dot(&qv, v) - 1.0).abs() < 1e-8, "norm v {}", dot(&qv, v));
    assert!((dot(&qu, v) - rho0).abs() < 1e-8, "corr {}", dot(&qu, v));
    // quartic
    let mut full = [0.0; 3];
    let mut art = [0.0; 3];
    let mut u1 = [0.0; 3];
    let mut uni = [0.0; 3];
    for p in &m.plaq {
        let l = p.legs.len();
        let mut g = [[0.0; 4]; 4];
        for (a, &(i, si)) in p.legs.iter().enumerate() {
            for (b, &(j, sj)) in p.legs.iter().enumerate() {
                if i < nu && j < nu {
                    g[a][b] = si * sj * d.get(i, j);
                }
            }
        }
        let pu = leg_vec(p, u);
        let pv = leg_vec(p, v);
        for (n, (x, y)) in [(&pu, &pv), (&pu, &pu), (&pv, &pv)].iter().enumerate() {
            let r = quartic_bilinear(l, &g, x, y);
            full[n] -= r.0;
            art[n] -= r.1;
            u1[n] -= r.2;
            let sx: f64 = x.iter().sum();
            let sy: f64 = y.iter().sum();
            uni[n] += 0.5 * sx * sy;
        }
    }
    let h = |x: &[f64], y: &[f64]| -2.0 / 3.0 * dot(x, y);
    // cubic
    let mu = cubic_matrix(m, u);
    let mv = cubic_matrix(m, v);
    let wa = lin(v, -rho0, u);
    let wb = lin(u, -rho0, v);
    let ma = cubic_matrix(m, &wa);
    let mb = cubic_matrix(m, &wb);
    let b = {
        let mut rows = Rows::new(d, m, c, None);
        trace_pairs(&mut rows, &[&mu, &mv], &[(0, 1), (0, 0), (1, 1)])
    };
    let saa = {
        let mut rows = Rows::new(d, m, c, Some(0));
        trace_pairs(&mut rows, &[&ma], &[(0, 0)])[0]
    };
    let sbb = {
        let mut rows = Rows::new(d, m, c, Some(2));
        trace_pairs(&mut rows, &[&mb], &[(0, 0)])[0]
    };
    let mut l2 = (saa + sbb) / rho0;
    let k = c.ut.len();
    let mau: Vec<Vec<f64>> = c.ut.iter().map(|x| ma.mul(x)).collect();
    let mbv: Vec<Vec<f64>> = c.vt.iter().map(|x| mb.mul(x)).collect();
    for i in 0..k {
        for j in 0..k {
            let a = dot(&c.ut[i], &mau[j]);
            let bb = dot(&c.vt[i], &mbv[j]);
            let r = c.rho[i] * c.rho[j];
            l2 += (rho0 * (a * a + bb * bb) + 2.0 * r * a * bb) / (rho0 * rho0 - r * r)
                - (a * a + bb * bb) / rho0;
        }
    }
    Flat {
        rho0,
        mult: c.mult,
        quartic: combine(rho0, full[0], full[1], full[2]),
        haar: combine(rho0, h(u, v), h(u, u), h(v, v)),
        bubble: combine(rho0, b[0], b[1], b[2]),
        level2: 0.5 * l2,
        art_su2: combine(rho0, art[0], art[1], art[2]),
        c_u1: combine(rho0, u1[0], u1[1], u1[2]),
        c_u1_uniform: combine(rho0, uni[0], uni[1], uni[2]),
    }
}

// ---------------------------------------------------------------- pins from the exterior

struct PinSum {
    quartic: f64,
    second: f64,
    mixing: f64,
    norm: f64, // - lambda_1 B_1 of degenerate perturbation theory
    art: f64,  // part of `quartic` from the lattice term -|s|^4/24
    u1: f64,   // the same for U(1), which has no other term
    tau: Vec<Vec<f64>>, // one row per background: tau_12, tau_13, tau_23 on the top space
}

impl PinSum {
    fn total(&self) -> f64 {
        self.quartic + self.second + self.mixing + self.norm
    }
}

/// Color- and pin-averaged second-order coefficient for the covariance
/// G^{ab} = delta^{ab} sum_k B_k B_k^T, B_k the total classical background with
/// collar values y_k. `ys` gives the collar columns as sparse vectors.
fn pin_average(
    m: &Model,
    qc: &Csr,
    d: &Packed,
    c: &Canon,
    top: usize,
    group: usize, // levels of the first-order matrix
    ys: &mut dyn Iterator<Item = Vec<f64>>,
) -> PinSum {
    let nu = m.nu();
    let rho0 = c.rho[top];
    // the exactly degenerate levels of the target
    let same = |i: usize| (c.rho[i] - rho0).abs() < 1e-7 * rho0;
    let (u, v) = (&c.ut[top], &c.vt[top]);
    let wa = lin(v, -rho0, u);
    let wb = lin(u, -rho0, v);
    let np = m.plaq.len();
    let mut gp = vec![[[0.0; 4]; 4]; np];
    let mut second = [0.0; 3];
    let mut mix = 0.0;
    let mut norm = 0.0;
    let mut tau = Vec::new();
    let quad_side = |z: &[f64], lab: u8| -> f64 {
        // z^T P_S z
        let z2: Vec<f64> = (0..nu).map(|i| if m.label(i) == lab { 0.0 } else { z[i] }).collect();
        let dz = d.mul(z);
        let dz2 = d.mul(&z2);
        let no = m.no;
        let mut e = vec![0.0; no];
        for x in 0..nu {
            if z2[x] != 0.0 {
                axpy(z2[x], &c.ea.a[x * no..(x + 1) * no], &mut e);
            }
        }
        let pi = if lab == 0 { &c.pi_a } else { &c.pi_b };
        let g: Vec<f64> = (0..no).map(|i| dot(&pi.a[i * no..(i + 1) * no], &e)).collect();
        dot(z, &dz) - dot(&z2, &dz2) + dot(&e, &g)
    };
    for y in ys {
        let mut b = d.mul(&qc.mul(&y));
        for x in b.iter_mut() {
            *x = -*x;
        }
        b.extend_from_slice(&y);
        for (p, g) in m.plaq.iter().zip(gp.iter_mut()) {
            let l = leg_vec(p, &b);
            for i in 0..4 {
                for j in 0..4 {
                    g[i][j] += l[i] * l[j];
                }
            }
        }
        let t = cubic_matrix(m, &b);
        if t.nnz() == 0 {
            continue;
        }
        let tu = t.mul(u);
        let tv = t.mul(v);
        let dtu = d.mul(&tu);
        let dtv = d.mul(&tv);
        // two colors run in the intermediate state
        second[0] += 2.0 * dot(&tu, &dtv);
        second[1] += 2.0 * dot(&tu, &dtu);
        second[2] += 2.0 * dot(&tv, &dtv);
        let za = lin(&tv, -rho0, &tu);
        let zb = lin(&tu, -rho0, &tv);
        debug_assert_eq!(wa.len(), wb.len());
        let mut s = (quad_side(&za, 0) + quad_side(&zb, 2)) / rho0;
        for i in 0..c.ut.len() {
            let a = dot(&za, &c.ut[i]);
            let bb = dot(&zb, &c.vt[i]);
            s -= (a * a + bb * bb) / rho0;
            if !same(i) {
                let r = c.rho[i];
                s += (rho0 * (a * a + bb * bb) + 2.0 * r * a * bb) / (rho0 * rho0 - r * r);
            } else {
                // only the pair (u_i, -v_i) lies outside the top eigenspace
                s += (a - bb) * (a - bb) / (4.0 * rho0);
            }
        }
        mix += 2.0 * s;
        for j in (0..c.ut.len()).filter(|&j| j != top && same(j)) {
            let tuj = t.mul(&c.ut[j]);
            let tvj = t.mul(&c.vt[j]);
            let nu1 = -(dot(u, &tuj) + dot(v, &tvj));
            let first = -0.5 * (dot(u, &tvj) + dot(v, &tuj)) - 0.5 * rho0 * nu1;
            norm -= first * nu1;
        }
        if group > 1 {
            let mut row = Vec::new();
            for i in 0..group {
                for j in i + 1..group {
                    let tuj = t.mul(&c.ut[j]);
                    let tvj = t.mul(&c.vt[j]);
                    row.push(
                        -0.5 * (dot(&c.ut[i], &tvj) + dot(&c.vt[i], &tuj)
                            - rho0 * (dot(&c.ut[i], &tuj) + dot(&c.vt[i], &tvj))),
                    );
                }
            }
            tau.push(row);
        }
    }
    let mut full = [0.0; 3];
    let mut art = [0.0; 3];
    let mut u1 = [0.0; 3];
    for (p, g) in m.plaq.iter().zip(&gp) {
        let pu = leg_vec(p, u);
        let pv = leg_vec(p, v);
        for (n, (x, y)) in [(&pu, &pv), (&pu, &pu), (&pv, &pv)].iter().enumerate() {
            let r = quartic_bilinear(p.legs.len(), g, x, y);
            full[n] -= r.0;
            art[n] -= r.1;
            u1[n] -= r.2;
        }
    }
    PinSum {
        quartic: combine(rho0, full[0], full[1], full[2]),
        second: combine(rho0, second[0], second[1], second[2]),
        mixing: 0.5 * mix,
        norm,
        art: combine(rho0, art[0], art[1], art[2]),
        u1: combine(rho0, u1[0], u1[1], u1[2]),
        tau,
    }
}

/// The full 3 x 3 color matrix of the second-order coefficient for one explicit
/// background with colors, for a nondegenerate top space. Used by test T3 only.
fn pin_matrix(m: &Model, qc: &Csr, d: &Packed, c: &Canon, y: &[Vec<f64>; 3]) -> Mat {
    assert_eq!(c.mult, 1);
    let rho0 = c.rho[0];
    let mut bg: Vec<Vec<f64>> = Vec::new();
    for ya in y.iter() {
        let mut b: Vec<f64> = d.mul(&qc.mul(ya)).iter().map(|x| -x).collect();
        b.extend_from_slice(ya);
        bg.push(b);
    }
    let ts: Vec<Csr> = bg.iter().map(|b| cubic_matrix(m, b)).collect();
    let eps = |a: usize, b: usize, k: usize| -> f64 {
        ((a as i32 - b as i32) * (b as i32 - k as i32) * (k as i32 - a as i32)) as f64 / 2.0
    };
    let (u, v) = (&c.ut[0], &c.vt[0]);
    let wa = lin(v, -rho0, u);
    let wb = lin(u, -rho0, v);
    // (T w^e)^k = sum_a eps_{a k e} t(B^a, ., .) w
    let app = |w: &[f64], e: usize, k: usize| -> Vec<f64> {
        let mut r = vec![0.0; m.nu()];
        for a in 0..3 {
            let s = eps(a, k, e);
            if s != 0.0 {
                axpy(s, &ts[a].mul(w), &mut r);
            }
        }
        r
    };
    let four = |x: [&[f64; 3]; 4]| -> f64 {
        let dd = |p: &[f64; 3], q: &[f64; 3]| p[0] * q[0] + p[1] * q[1] + p[2] * q[2];
        dd(x[0], x[1]) * dd(x[2], x[3]) - dd(x[0], x[2]) * dd(x[1], x[3]) + dd(x[0], x[3]) * dd(x[1], x[2])
    };
    let quart = |p: &[f64], a: usize, q: &[f64], b: usize| -> f64 {
        let mut s = 0.0;
        for pl in &m.plaq {
            let l = pl.legs.len();
            let mut bb = [[0.0; 3]; 4];
            let mut pp = [[0.0; 3]; 4];
            let mut qq = [[0.0; 3]; 4];
            for k in 0..l {
                let (i, sg) = pl.legs[k];
                for e in 0..3 {
                    bb[k][e] = sg * bg[e][i];
                }
                if i < m.nu() {
                    pp[k][a] = sg * p[i];
                    qq[k][b] = sg * q[i];
                }
            }
            for (mo, k) in quartic_monomials(l) {
                for i in 0..4 {
                    for j in 0..4 {
                        if i != j {
                            let mut x = [&bb[mo[0]], &bb[mo[1]], &bb[mo[2]], &bb[mo[3]]];
                            x[i] = &pp[mo[i]];
                            x[j] = &qq[mo[j]];
                            s += k * four(x);
                        }
                    }
                }
            }
        }
        s
    };
    let mut r = Mat::zeros(3, 3);
    for a in 0..3 {
        for b in 0..3 {
            let f = |p: &[f64], q: &[f64]| -> f64 {
                let mut s = -0.5 * (quart(p, a, q, b) + quart(q, a, p, b));
                for k in 0..3 {
                    s += 0.5 * dot(&app(p, a, k), &d.mul(&app(q, b, k)));
                    s += 0.5 * dot(&app(q, a, k), &d.mul(&app(p, b, k)));
                }
                s
            };
            let mut x = combine(rho0, f(u, v), f(u, u), f(v, v));
            // mixing with the other level-one functions
            for k in 0..3 {
                let (za, zap) = (app(&wa, a, k), app(&wa, b, k));
                let (zb, zbp) = (app(&wb, a, k), app(&wb, b, k));
                let pa = |p: &[f64], q: &[f64], lab: u8| -> f64 {
                    let mut s = 0.0;
                    let no = m.no;
                    let pi = if lab == 0 { &c.pi_a } else { &c.pi_b };
                    for i in 0..m.nu() {
                        for j in 0..m.nu() {
                            let e = if m.label(i) == lab || m.label(j) == lab {
                                d.get(i, j)
                            } else {
                                let mut t = 0.0;
                                for g in 0..no {
                                    for h in 0..no {
                                        t += c.ea.at(i, g) * pi.at(g, h) * c.ea.at(j, h);
                                    }
                                }
                                t
                            };
                            s += p[i] * e * q[j];
                        }
                    }
                    s
                };
                let mut s = (pa(&za, &zap, 0) + pa(&zb, &zbp, 2)) / rho0;
                for i in 0..c.ut.len() {
                    let (a1, a2) = (dot(&za, &c.ut[i]), dot(&zap, &c.ut[i]));
                    let (b1, b2) = (dot(&zb, &c.vt[i]), dot(&zbp, &c.vt[i]));
                    s -= (a1 * a2 + b1 * b2) / rho0;
                    if i >= 1 {
                        let rr = c.rho[i];
                        s += (rho0 * (a1 * a2 + b1 * b2) + rr * (a1 * b2 + a2 * b1)) / (rho0 * rho0 - rr * rr);
                    } else {
                        s += (a1 - b1) * (a2 - b2) / (4.0 * rho0);
                    }
                }
                x += 0.5 * s;
            }
            r.set(a, b, x);
        }
    }
    r
}

// ---------------------------------------------------------------- the block pair

struct Geometry {
    model: Model,
    collar: Vec<([i32; 4], usize)>,
    free_vertices: usize,
}

/// Block pair with the spanning forest `variant` (0 or 1).
fn block_pair(n: i32, h: i32, e: [i32; 4], variant: usize) -> Geometry {
    let l = n + h;
    let lower = [n * e[0], n * e[1], n * e[2], n * e[3]];
    box_pair([l; 4], lower, [lower[0] + l, lower[1] + l, lower[2] + l, lower[3] + l], variant)
}

/// Two overlapping boxes [0, top0) and [lower, top1). If they differ in one
/// coordinate only, variant 1 is a forest along the cross-section.
fn box_pair(top0: [i32; 4], lower: [i32; 4], top1: [i32; 4], variant: usize) -> Geometry {
    let in0 = |x: &[i32; 4]| (0..4).all(|k| x[k] >= 0 && x[k] < top0[k]);
    let ine = |x: &[i32; 4]| (0..4).all(|k| x[k] >= lower[k] && x[k] < top1[k]);
    let ind = |x: &[i32; 4]| in0(x) || ine(x);
    let step = |x: &[i32; 4], mu: usize, s: i32| {
        let mut y = *x;
        y[mu] += s;
        y
    };
    let supp: Vec<usize> = (0..4).filter(|&k| lower[k] > 0).collect();
    let split = supp.len() == 1;
    let pick: Vec<usize> = if variant == 0 { supp.clone() } else { supp.iter().rev().cloned().collect() };
    let up = if variant == 0 { supp[0] } else { supp[supp.len() - 1] };
    let lo = -1;
    let hi = *top1.iter().max().unwrap() + 1;
    let mut sites = Vec::new();
    for a in lo..hi {
        for b in lo..hi {
            for c in lo..hi {
                for d in lo..hi {
                    sites.push([a, b, c, d]);
                }
            }
        }
    }
    // spanning forest
    let mut tree: HashMap<([i32; 4], usize), ()> = HashMap::new();
    let mut free = 0;
    for x in &sites {
        if !ind(x) || !(0..4).all(|k| ind(&step(x, k, -1))) {
            continue;
        }
        free += 1;
        let link = if split && variant == 1 && in0(x) {
            // A and O are boxes: go down along a cross-section coordinate, except
            // for the vertices of O on the interface, which hang on A
            let s = supp[0];
            let j = if ine(x) && x[s] == lower[s] { s } else { (s + 1) % 4 };
            (step(x, j, -1), j)
        } else if split && variant == 1 {
            (*x, (supp[0] + 2) % 4)
        } else if in0(x) {
            let j = pick.iter().cloned().find(|&j| if ine(x) { x[j] == lower[j] } else { x[j] < lower[j] });
            let j = j.unwrap_or(pick[0]);
            (step(x, j, -1), j)
        } else {
            (*x, up)
        };
        // the parent link lies in the right part
        let base = link.0;
        assert!(ind(&base));
        if in0(x) && !ine(x) {
            assert!(in0(&base) && !ine(&base));
        }
        if !in0(x) {
            assert!(!in0(&base) && ine(&base));
        }
        assert!(tree.insert(link, ()).is_none(), "tree link used twice");
    }
    // unknown links in the order A, O, B
    let mut index: HashMap<([i32; 4], usize), usize> = HashMap::new();
    let mut count = [0usize; 3];
    for part in 0..3 {
        for x in &sites {
            let ok = match part {
                0 => in0(x) && !ine(x),
                1 => in0(x) && ine(x),
                _ => ine(x) && !in0(x),
            };
            if !ok {
                continue;
            }
            for mu in 0..4 {
                if !tree.contains_key(&(*x, mu)) {
                    let k = index.len();
                    index.insert((*x, mu), k);
                    count[part] += 1;
                }
            }
        }
    }
    let nu = index.len();
    let mut collar_index: HashMap<([i32; 4], usize), usize> = HashMap::new();
    let mut collar = Vec::new();
    let mut plaq = Vec::new();
    for x in &sites {
        for mu in 0..4 {
            for nu2 in mu + 1..4 {
                let ls = [
                    ((*x, mu), 1.0),
                    ((step(x, mu, 1), nu2), 1.0),
                    ((step(x, nu2, 1), mu), -1.0),
                    ((*x, nu2), -1.0),
                ];
                if !ls.iter().any(|l| index.contains_key(&l.0)) {
                    continue;
                }
                let mut legs = Vec::new();
                for (link, s) in ls {
                    if let Some(&i) = index.get(&link) {
                        legs.push((i, s));
                    } else if !tree.contains_key(&link) {
                        assert!(!ind(&link.0));
                        let k = collar_index.len();
                        let j = *collar_index.entry(link).or_insert_with(|| {
                            collar.push(link);
                            k
                        });
                        legs.push((nu + j, s));
                    }
                }
                plaq.push(Plaquette { legs });
            }
        }
    }
    let model = Model { na: count[0], no: count[1], nb: count[2], nc: collar.len(), plaq };
    // no plaquette couples A to B
    for p in &model.plaq {
        let a = p.legs.iter().any(|l| l.0 < nu && model.label(l.0) == 0);
        let b = p.legs.iter().any(|l| l.0 < nu && model.label(l.0) == 2);
        assert!(!(a && b));
    }
    Geometry { model, collar, free_vertices: free }
}

// ---------------------------------------------------------------- special functions

/// exp(-x) I_k(x) for k = 0..=kmax, by downward recurrence.
fn bessel_scaled(x: f64, kmax: usize) -> Vec<f64> {
    if x == 0.0 {
        let mut v = vec![0.0; kmax + 1];
        v[0] = 1.0;
        return v;
    }
    if x > 200.0 * ((kmax * kmax) as f64 + 4.0) {
        return (0..=kmax)
            .map(|k| {
                let m = 4.0 * (k * k) as f64;
                let mut t = 1.0;
                let mut s = 1.0;
                for j in 1..12 {
                    let o = (2 * j - 1) as f64;
                    t *= -(m - o * o) / (8.0 * x * j as f64);
                    s += t;
                }
                s / (2.0 * PI * x).sqrt()
            })
            .collect();
    }
    let start = kmax + 30 + (90.0 * x).sqrt() as usize + (x.min(40.0)) as usize;
    let mut v = vec![0.0; kmax + 1];
    let (mut a, mut b) = (0.0f64, 1e-280f64);
    let mut sum = 0.0;
    for k in (0..=start).rev() {
        // b = I_k, a = I_{k+1}
        if k <= kmax {
            v[k] = b;
        }
        sum += if k == 0 { b } else { 2.0 * b };
        if k > 0 {
            let c = a + 2.0 * k as f64 / x * b;
            a = b;
            b = c;
            if b > 1e250 {
                a *= 1e-250;
                b *= 1e-250;
                sum *= 1e-250;
                for w in v.iter_mut() {
                    *w *= 1e-250;
                }
            }
        }
    }
    v.iter().map(|w| w / sum).collect()
}

/// Massless lattice propagator on Z^4 for coordinates 0..=kmax, by the heat
/// kernel integral with the trapezoidal rule in log t.
struct LatticeGreen {
    kmax: usize,
    nodes: Vec<(f64, Vec<f64>)>,
}

impl LatticeGreen {
    fn new(kmax: usize) -> Self {
        let step = 0.05;
        let mut nodes = Vec::new();
        let mut s: f64 = -45.0;
        while s < 40.0 {
            let t = s.exp();
            nodes.push((step * t, bessel_scaled(2.0 * t, kmax)));
            s += step;
        }
        LatticeGreen { kmax, nodes }
    }
    fn at(&self, x: [i32; 4]) -> f64 {
        let k: Vec<usize> = x.iter().map(|c| c.unsigned_abs() as usize).collect();
        assert!(k.iter().all(|&c| c <= self.kmax));
        self.nodes.iter().map(|(w, b)| w * b[k[0]] * b[k[1]] * b[k[2]] * b[k[3]]).sum()
    }
}

fn gauss_legendre(n: usize, a: f64, b: f64) -> Vec<(f64, f64)> {
    let mut v = Vec::new();
    for i in 0..n {
        let mut x = (PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos();
        let mut dp = 0.0;
        for _ in 0..100 {
            let (mut p0, mut p1) = (1.0, x);
            for k in 2..=n {
                let p2 = ((2 * k - 1) as f64 * x * p1 - (k - 1) as f64 * p0) / k as f64;
                p0 = p1;
                p1 = p2;
            }
            dp = n as f64 * (x * p1 - p0) / (x * x - 1.0);
            let dx = p1 / dp;
            x -= dx;
            if dx.abs() < 1e-15 {
                break;
            }
        }
        let w = 2.0 / ((1.0 - x * x) * dp * dp);
        v.push((0.5 * (a + b) + 0.5 * (b - a) * x, 0.5 * (b - a) * w));
    }
    v
}

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9E3779B97F4A7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
        ((z ^ (z >> 31)) >> 11) as f64 / (1u64 << 53) as f64
    }
    fn gauss(&mut self) -> f64 {
        let r = (-2.0 * (1.0 - self.next()).ln()).sqrt();
        r * (2.0 * PI * self.next()).cos()
    }
}

// ---------------------------------------------------------------- exactly solvable test model

/// Links a (A), o (O), b1, b2 (B); plaquettes a Y1^-1, a o^-1, o b1 b2 Y4^-1,
/// b1 Y2^-1, b2 Y3^-1 with integer multiplicities w. Collar links Y1..Y4.
fn toy_model(w: &[f64; 5]) -> Model {
    let c = 4; // number of unknown links
    let base = [
        Plaquette { legs: vec![(0, 1.0), (c, -1.0)] },
        Plaquette { legs: vec![(0, 1.0), (1, -1.0)] },
        Plaquette { legs: vec![(1, 1.0), (2, 1.0), (3, 1.0), (c + 3, -1.0)] },
        Plaquette { legs: vec![(2, 1.0), (c + 1, -1.0)] },
        Plaquette { legs: vec![(3, 1.0), (c + 2, -1.0)] },
    ];
    let mut plaq = Vec::new();
    for (p, k) in base.iter().zip(w) {
        for _ in 0..*k as usize {
            plaq.push(p.clone());
        }
    }
    Model { na: 1, no: 1, nb: 2, nc: 4, plaq }
}

/// |p + q e^{i gamma}| for real p, q and cos gamma.
fn modulus(p: f64, q: f64, cos: f64) -> f64 {
    (p * p + q * q + 2.0 * p * q * cos).max(0.0).sqrt()
}

fn top_singular(k: &Mat, count: usize) -> Vec<f64> {
    // subspace iteration on K^T K
    let mut rng = Rng(12345);
    let dim = count + 6;
    let mut v = Mat::zeros(k.c, dim);
    for x in v.a.iter_mut() {
        *x = rng.gauss();
    }
    let kt = k.t();
    let mut last = vec![0.0; count];
    for _ in 0..200 {
        // orthonormalize columns
        for c in 0..dim {
            for _ in 0..2 {
                for p in 0..c {
                    let mut s = 0.0;
                    for i in 0..v.r {
                        s += v.at(i, c) * v.at(i, p);
                    }
                    for i in 0..v.r {
                        v.a[i * dim + c] -= s * v.at(i, p);
                    }
                }
            }
            let mut s = 0.0;
            for i in 0..v.r {
                s += v.at(i, c) * v.at(i, c);
            }
            let s = 1.0 / s.sqrt();
            for i in 0..v.r {
                v.a[i * dim + c] *= s;
            }
        }
        let kv = k.mul(&v);
        let g = kv.t().mul(&kv);
        let (e, w) = jacobi(&g);
        let now: Vec<f64> = e[..count].iter().map(|x| x.sqrt()).collect();
        let change = now.iter().zip(&last).fold(0.0f64, |a, (x, y)| a.max((x - y).abs()));
        last = now;
        v = kt.mul(&kv.mul(&w));
        if change < 1e-15 {
            break;
        }
    }
    last
}

fn scaled_i1_ratio(z: f64) -> f64 {
    // exp(-z) 2 I_1(z) / z
    if z < 1e-8 {
        1.0
    } else {
        2.0 * bessel_scaled(z, 1)[1] / z
    }
}

/// Exact vector-channel correlation of the SU(2) test model with flat pins.
fn toy_su2_exact(beta: f64, w5: &[f64; 5]) -> f64 {
    let cut = (11.0 / beta.sqrt()).min(PI);
    let g = gauss_legendre(64, 0.0, cut);
    let t = gauss_legendre(48, -1.0, 1.0);
    let n = g.len();
    let mut p0 = Mat::zeros(n, n);
    let mut p1 = Mat::zeros(n, n);
    for (i, &(ta, wa)) in g.iter().enumerate() {
        for (j, &(tc, wc)) in g.iter().enumerate() {
            let jc = modulus(w5[3], w5[4], tc.cos());
            let pref = wa * wc * (ta.sin() * tc.sin()).powi(2) * scaled_i1_ratio(beta * jc)
                * (beta * w5[0] * (ta.cos() - 1.0) + beta * (jc - w5[3] - w5[4])).exp();
            for &(x, w) in &t {
                // <a, c^dagger> = cos cos - sin sin x
                let s = modulus(w5[1], w5[2], ta.cos() * tc.cos() - ta.sin() * tc.sin() * x);
                let f = pref * w * (beta * (s - w5[1] - w5[2])).exp() * scaled_i1_ratio(beta * s);
                p0.a[i * n + j] += f;
                p1.a[i * n + j] += f * x;
            }
        }
    }
    let ra: Vec<f64> = (0..n).map(|i| (0..n).map(|j| p0.at(i, j)).sum::<f64>()).collect();
    let rc: Vec<f64> = (0..n).map(|j| (0..n).map(|i| p0.at(i, j)).sum::<f64>()).collect();
    let mut k = Mat::zeros(n, n);
    for i in 0..n {
        for j in 0..n {
            if ra[i] > 1e-290 && rc[j] > 1e-290 {
                k.set(i, j, p1.at(i, j) / (ra[i] * rc[j]).sqrt());
            }
        }
    }
    top_singular(&k, 1)[0]
}

/// Exact odd-channel correlation of the U(1) test model with flat pins.
fn toy_u1_exact(beta: f64, w5: &[f64; 5]) -> f64 {
    let cut = (11.0 / beta.sqrt()).min(PI);
    let g = gauss_legendre(160, -cut, cut);
    let n = g.len();
    let mut p = Mat::zeros(n, n);
    for (i, &(a, wa)) in g.iter().enumerate() {
        for (j, &(c, wc)) in g.iter().enumerate() {
            let jc = modulus(w5[3], w5[4], c.cos());
            let s = modulus(w5[1], w5[2], (a + c).cos());
            p.set(
                i,
                j,
                wa * wc
                    * (beta * (w5[0] * (a.cos() - 1.0) + jc - w5[3] - w5[4] + s - w5[1] - w5[2])).exp()
                    * bessel_scaled(beta * jc, 0)[0]
                    * bessel_scaled(beta * s, 0)[0],
            );
        }
    }
    normalized_top(&p, 1)[0]
}

/// Top `count` nontrivial singular values of a joint probability matrix.
fn normalized_top(p: &Mat, count: usize) -> Vec<f64> {
    let (r, c) = (p.r, p.c);
    let tot: f64 = p.a.iter().sum();
    let ra: Vec<f64> = (0..r).map(|i| (0..c).map(|j| p.at(i, j)).sum::<f64>() / tot).collect();
    let rc: Vec<f64> = (0..c).map(|j| (0..r).map(|i| p.at(i, j)).sum::<f64>() / tot).collect();
    let mut k = Mat::zeros(r, c);
    for i in 0..r {
        for j in 0..c {
            if ra[i] > 1e-290 && rc[j] > 1e-290 {
                let s = (ra[i] * rc[j]).sqrt();
                k.set(i, j, p.at(i, j) / tot / s - s);
            }
        }
    }
    top_singular(&k, count)
}

type Quat = [f64; 4];
fn qmul(a: &Quat, b: &Quat) -> Quat {
    [
        a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3],
        a[0] * b[1] + a[1] * b[0] + a[2] * b[3] - a[3] * b[2],
        a[0] * b[2] - a[1] * b[3] + a[2] * b[0] + a[3] * b[1],
        a[0] * b[3] + a[1] * b[2] - a[2] * b[1] + a[3] * b[0],
    ]
}
fn qconj(a: &Quat) -> Quat {
    [a[0], -a[1], -a[2], -a[3]]
}
fn qexp(v: [f64; 3]) -> Quat {
    let t = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    let s = if t < 1e-12 { 1.0 } else { t.sin() / t };
    [t.cos(), s * v[0], s * v[1], s * v[2]]
}

fn gauss_hermite(n: usize) -> Vec<(f64, f64)> {
    // nodes and weights for exp(-x^2/2)/sqrt(2 pi), by the Jacobi matrix
    let mut j = Mat::zeros(n, n);
    for i in 1..n {
        let b = (i as f64).sqrt();
        j.set(i, i - 1, b);
        j.set(i - 1, i, b);
    }
    let (e, v) = jacobi(&j);
    (0..n).map(|i| (e[i], v.at(0, i) * v.at(0, i))).collect()
}

/// Direct quadrature for the SU(2) test model with pins exp(b_i / sqrt(beta)).
/// `mean` and `sd` place the Gauss-Hermite nodes for a and c = b1 b2.
fn toy_su2_pins_exact(
    beta: f64,
    w5: &[f64; 5],
    b: &[[f64; 3]; 4],
    ma: [f64; 3],
    sa: f64,
    mc: [f64; 3],
    sc: f64,
) -> Vec<f64> {
    let eps = 1.0 / beta.sqrt();
    let y: Vec<Quat> = b.iter().map(|v| qexp([eps * v[0], eps * v[1], eps * v[2]])).collect();
    let gh = gauss_hermite(11);
    let grid = |m: [f64; 3], s: f64| -> Vec<(Quat, f64)> {
        let mut out = Vec::new();
        for &(x0, w0) in &gh {
            for &(x1, w1) in &gh {
                for &(x2, w2) in &gh {
                    let d = [m[0] + s * x0, m[1] + s * x1, m[2] + s * x2];
                    let v = [eps * d[0], eps * d[1], eps * d[2]];
                    let t = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
                    let haar = if t < 1e-9 { 1.0 } else { (t.sin() / t).powi(2) };
                    let w = w0 * w1 * w2 * (0.5 * (x0 * x0 + x1 * x1 + x2 * x2)).exp() * haar;
                    out.push((qexp(v), w));
                }
            }
        }
        out
    };
    let ga = grid(ma, sa);
    let gc = grid(mc, sc);
    let norm = |u: f64, p: &Quat, v: f64, q: &Quat| -> f64 {
        (0..4).map(|k| (u * p[k] + v * q[k]).powi(2)).sum::<f64>().sqrt()
    };
    let mut p = Mat::zeros(ga.len(), gc.len());
    let fc: Vec<(Quat, f64)> = gc
        .iter()
        .map(|(c, w)| {
            let z = norm(w5[3], &y[1], w5[4], &qmul(c, &qconj(&y[2])));
            let f = scaled_i1_ratio(beta * z) * (beta * (z - w5[3] - w5[4])).exp();
            (qmul(&y[3], &qconj(c)), w * f)
        })
        .collect();
    for (i, (a, w)) in ga.iter().enumerate() {
        let d: f64 = (0..4).map(|k| a[k] * y[0][k]).sum();
        let fa = w * (beta * w5[0] * (d - 1.0)).exp();
        for (j, (g, wc)) in fc.iter().enumerate() {
            let z = norm(w5[1], a, w5[2], g);
            let f = scaled_i1_ratio(beta * z) * (beta * (z - w5[1] - w5[2])).exp();
            p.a[i * gc.len() + j] = fa * wc * f;
        }
    }
    normalized_top(&p, 3)
}

/// Value at zero of the polynomial through (x_i, f_i).
fn extrapolate(x: &[f64], f: &[f64]) -> f64 {
    let n = x.len();
    let mut t = f.to_vec();
    for k in 1..n {
        for i in 0..n - k {
            t[i] = (x[i + k] * t[i] - x[i] * t[i + 1]) / (x[i + k] - x[i]);
        }
    }
    t[0]
}

fn close(a: f64, b: f64) -> bool {
    (a.abs() < 1e-8 && b.abs() < 1e-8) || (a / b - 1.0).abs() < 1e-4
}

fn tests() -> bool {
    let mut ok = true;
    for w in [[1.0; 5], [2.0, 1.0, 3.0, 1.0, 2.0]] {
        println!("multiplicities {:?}", w);
        ok &= tests_for(&w);
    }
    ok
}

fn tests_for(w5: &[f64; 5]) -> bool {
    let mut ok = true;
    let m = toy_model(w5);
    let (q, qc) = quadratic_form(&m);
    let d = propagator(&m, &q);
    let c = canonical(&m, &q, &d);
    let f = flat_coefficients(&m, &q, &d, &c, 0);
    println!("TOY rho_0 = {:.12}", f.rho0);
    println!(
        "TOY parts: quartic {:+.8} haar {:+.8} bubble {:+.8} level2 {:+.8}",
        f.quartic, f.haar, f.bubble, f.level2
    );
    let betas = [100.0, 200.0, 400.0, 800.0, 1600.0];
    let xs: Vec<f64> = betas.iter().map(|b| 1.0 / b).collect();
    let mut ys = Vec::new();
    for &b in &betas {
        let r = toy_su2_exact(b, w5);
        println!("T1 beta {:6} exact rho {:.12} scaled shift {:+.8}", b, r, b * (r - f.rho0));
        ys.push(b * (r - f.rho0));
    }
    let e = extrapolate(&xs, &ys);
    let p = close(e, f.wilson());
    println!("T1 SU(2) extrapolated {:+.8}, one-loop {:+.8}: {}", e, f.wilson(), verdict(p));
    ok &= p;
    let mut ys = Vec::new();
    for &b in &betas {
        let r = toy_u1_exact(b, w5);
        println!("T2 beta {:6} exact rho {:.12} scaled shift {:+.8}", b, r, b * (r - f.rho0));
        ys.push(b * (r - f.rho0));
    }
    let e = extrapolate(&xs, &ys);
    let p = close(e, f.c_u1);
    println!("T2 U(1) extrapolated {:+.8}, one-loop {:+.8}: {}", e, f.c_u1, verdict(p));
    ok &= p;
    let p = f.c_u1_uniform.abs() < 1e-12;
    println!("T4 uniform coupling shift {:+.3e}: {}", f.c_u1_uniform, verdict(p));
    ok &= p;

    // T3: explicit pins
    let mut rng = Rng(2026);
    let mut b = [[0.0; 3]; 4];
    for r in b.iter_mut() {
        for x in r.iter_mut() {
            *x = 0.8 * rng.gauss();
        }
    }
    let ycol: [Vec<f64>; 3] = [0, 1, 2].map(|a| (0..4).map(|i| b[i][a]).collect::<Vec<f64>>());
    let lam = pin_matrix(&m, &qc, &d, &c, &ycol);
    let (ev, _) = jacobi(&lam);
    let pred: Vec<f64> = ev.iter().map(|x| x + f.wilson()).collect();
    // classical means and widths of a and c = b1 + b2 in scaled units
    let mut ma = [0.0; 3];
    let mut mc = [0.0; 3];
    for a in 0..3 {
        let bg: Vec<f64> = d.mul(&qc.mul(&ycol[a])).iter().map(|x| -x).collect();
        ma[a] = bg[0];
        mc[a] = bg[2] + bg[3];
    }
    let sa = d.get(0, 0).sqrt();
    let sc = (d.get(2, 2) + d.get(3, 3) + 2.0 * d.get(2, 3)).sqrt();
    let flip = |v: [f64; 3]| [-v[0], -v[1], -v[2]];
    let bm = [flip(b[0]), flip(b[1]), flip(b[2]), flip(b[3])];
    let bs = [200.0, 400.0, 800.0, 1600.0];
    let xs: Vec<f64> = bs.iter().map(|b| 1.0 / b).collect();
    let mut rows = vec![Vec::new(); 3];
    for &be in &bs {
        let p = toy_su2_pins_exact(be, w5, &b, ma, sa, mc, sc);
        let q = toy_su2_pins_exact(be, w5, &bm, flip(ma), sa, flip(mc), sc);
        let s: Vec<f64> = (0..3).map(|k| be * (0.5 * (p[k] + q[k]) - f.rho0)).collect();
        println!("T3 beta {:6} scaled shifts {:+.6} {:+.6} {:+.6}", be, s[0], s[1], s[2]);
        for k in 0..3 {
            rows[k].push(s[k]);
        }
    }
    let got: Vec<f64> = rows.iter().map(|r| extrapolate(&xs, r)).collect();
    let p = (0..3).all(|k| (got[k] - pred[k]).abs() < 1e-3 * (1e-2 + pred[k].abs()));
    println!(
        "T3 extrapolated {:+.6} {:+.6} {:+.6}; predicted {:+.6} {:+.6} {:+.6}: {}",
        got[0], got[1], got[2], pred[0], pred[1], pred[2], verdict(p)
    );
    ok &= p;
    // T3b: averaged code against the explicit color matrices
    let mut tr = 0.0;
    for a in 0..3 {
        let mut y: [Vec<f64>; 3] = [vec![0.0; 4], vec![0.0; 4], vec![0.0; 4]];
        y[a] = ycol[0].clone();
        let l = pin_matrix(&m, &qc, &d, &c, &y);
        tr += (l.at(0, 0) + l.at(1, 1) + l.at(2, 2)) / 3.0;
    }
    let av = pin_average(&m, &qc, &d, &c, 0, 1, &mut vec![ycol[0].clone()].into_iter()).total();
    let p = (tr - av).abs() < 1e-10 * (1.0 + tr.abs());
    println!("T3b averaged code {:+.10}, explicit trace {:+.10}: {}", av, tr, verdict(p));
    ok &= p;
    ok
}

fn verdict(p: bool) -> &'static str {
    if p {
        "PASS"
    } else {
        "FAIL"
    }
}

// ---------------------------------------------------------------- production

fn run_geometry(n: i32, h: i32, e: [i32; 4], both: bool, pins: bool) {
    println!("\n=== n = {}, h = {}, e = {:?} ===", n, h, e);
    let mut first: Option<(f64, f64, f64)> = None;
    for variant in 0..(if both { 2 } else { 1 }) {
        let g = block_pair(n, h, e, variant);
        let m = &g.model;
        let (q, qc) = quadratic_form(m);
        println!(
            "forest {}: links A {} O {} B {}, free vertices {}, collar links {}, plaquettes {}",
            variant, m.na, m.no, m.nb, g.free_vertices, m.nc, m.plaq.len()
        );
        let d = propagator(m, &q);
        let c = canonical(m, &q, &d);
        let show: Vec<String> = c.rho.iter().take(8).map(|x| format!("{:.8}", x)).collect();
        println!("canonical correlations: {}", show.join(" "));
        let f = flat_coefficients(m, &q, &d, &c, 0);
        println!(
            "rho_0 = {:.10}  multiplicity {}\n  parts: quartic {:+.8} haar {:+.8} bubble {:+.8} level2 {:+.8}",
            f.rho0, f.mult, f.quartic, f.haar, f.bubble, f.level2
        );
        println!(
            "  c_flat Wilson {:+.8}  Manton {:+.8}  U(1) Wilson {:+.8}  (5/3)U(1) {:+.8} artifact {:+.8} uniform {:+.1e}",
            f.wilson(),
            f.manton(),
            f.c_u1,
            5.0 / 3.0 * f.c_u1,
            f.art_su2,
            f.c_u1_uniform
        );
        println!("  relative: c_flat/rho_0 Wilson {:+.6} Manton {:+.6} U(1) {:+.6}", f.wilson() / f.rho0, f.manton() / f.rho0, f.c_u1 / f.rho0);
        match first {
            None => first = Some((f.rho0, f.wilson(), f.c_u1)),
            Some(x) => {
                let rel = |a: f64, b: f64| ((a - b) / b).abs();
                let w = rel(f.rho0, x.0).max(rel(f.wilson(), x.1)).max(rel(f.c_u1, x.2));
                println!("T5 forests agree to {:.2e} relative: {}", w, verdict(w < 1e-8));
            }
        }
        if pins {
            let mut rng = Rng(77);
            // T6: pure gauge pins
            let mut lam: HashMap<[i32; 4], f64> = HashMap::new();
            let mut y = vec![0.0; m.nc];
            for (k, (x, mu)) in g.collar.iter().enumerate() {
                let mut z = *x;
                z[*mu] += 1;
                let a = *lam.entry(*x).or_insert_with(|| rng.gauss());
                let b = *lam.entry(z).or_insert_with(|| rng.gauss());
                y[k] = b - a;
            }
            let w = pin_average(m, &qc, &d, &c, 0, c.mult, &mut vec![y].into_iter());
            let scale = w.quartic.abs() + w.second.abs() + w.mixing.abs();
            println!(
                "T6 pure gauge: quartic {:+.6} second {:+.6} mixing {:+.6} total {:+.2e}: {}",
                w.quartic,
                w.second,
                w.mixing,
                w.total(),
                verdict(w.total().abs() < 1e-8 * scale)
            );
            // pins from the massless exterior, Feynman gauge, one direction at a time
            let green = LatticeGreen::new((2 * n + h + 3) as usize);
            println!(
                "lattice propagator at 0: {:.10}, (-Laplace G)(0) - 1 = {:+.1e}",
                green.at([0; 4]),
                8.0 * green.at([0; 4]) - 8.0 * green.at([1, 0, 0, 0]) - 1.0
            );
            let mut table: HashMap<[i32; 4], f64> = HashMap::new();
            let mut tot = PinSum { quartic: 0.0, second: 0.0, mixing: 0.0, norm: 0.0, art: 0.0, u1: 0.0, tau: Vec::new() };
            for mu in 0..4 {
                let ids: Vec<usize> = (0..m.nc).filter(|&k| g.collar[k].1 == mu).collect();
                let mut p = Packed::zeros(ids.len());
                for (a, &i) in ids.iter().enumerate() {
                    for (b, &j) in ids[..=a].iter().enumerate() {
                        let mut x = [0; 4];
                        for k in 0..4 {
                            x[k] = (g.collar[i].0[k] - g.collar[j].0[k]).abs();
                        }
                        x.sort();
                        let v = *table.entry(x).or_insert_with(|| green.at(x));
                        p.add(a, b, v);
                    }
                }
                p.cholesky();
                let nc = m.nc;
                let mut cols = (0..ids.len()).map(|k| {
                    let mut y = vec![0.0; nc];
                    for a in k..ids.len() {
                        y[ids[a]] = p.get(a, k);
                    }
                    y
                });
                let s = pin_average(m, &qc, &d, &c, 0, c.mult, &mut cols);
                tot.quartic += s.quartic;
                tot.second += s.second;
                tot.mixing += s.mixing;
                tot.norm += s.norm;
                tot.art += s.art;
                tot.u1 += s.u1;
                tot.tau.extend(s.tau);
            }
            println!(
                "pins from the exterior: quartic {:+.8} second {:+.8} mixing {:+.8} norm {:+.8} sum {:+.8}",
                tot.quartic,
                tot.second,
                tot.mixing,
                tot.norm,
                tot.total()
            );
            println!(
                "  c_pins = c_flat + sum = {:+.8}   check C4, typical pins: SU(2) artifact {:+.1e}, U(1) Wilson {:+.1e}",
                f.wilson() + tot.total(),
                f.art_su2 + tot.art,
                f.c_u1 + tot.u1
            );
            if c.mult > 1 {
                let dim = c.mult * (c.mult - 1) / 2;
                let mut cov = Mat::zeros(dim, dim);
                for r in &tot.tau {
                    for i in 0..dim {
                        for j in 0..dim {
                            cov.a[i * dim + j] += r[i] * r[j];
                        }
                    }
                }
                let (ev, vv) = jacobi(&cov);
                println!("  first-order term: covariance eigenvalues of tau {:?}", ev);
                // mean of the largest eigenvalue of eps^{abc} tau^a_{ij}
                let samples = 20000;
                let (mut s1, mut s2) = (0.0, 0.0);
                for _ in 0..samples {
                    let k = c.mult;
                    let mut big = Mat::zeros(3 * k, 3 * k);
                    for a in 0..3 {
                        let z: Vec<f64> = (0..dim).map(|t| ev[t].max(0.0).sqrt() * rng.gauss()).collect();
                        let t: Vec<f64> = (0..dim).map(|i| (0..dim).map(|t| vv.at(i, t) * z[t]).sum()).collect();
                        let mut p = 0;
                        for i in 0..k {
                            for j in i + 1..k {
                                let (b, cc) = ((a + 1) % 3, (a + 2) % 3);
                                for (x, y, s) in [
                                    (3 * i + b, 3 * j + cc, 1.0),
                                    (3 * i + cc, 3 * j + b, -1.0),
                                    (3 * j + b, 3 * i + cc, -1.0),
                                    (3 * j + cc, 3 * i + b, 1.0),
                                ] {
                                    big.a[x * 3 * k + y] += s * t[p];
                                }
                                p += 1;
                            }
                        }
                    }
                    let top = jacobi(&big).0[0];
                    s1 += top;
                    s2 += top * top;
                }
                let mean = s1 / samples as f64;
                let sd = (s2 / samples as f64 - mean * mean).sqrt();
                println!(
                    "  mean top eigenvalue of lambda_1 over pins {:+.6} (sampling error {:.1e}, spread {:.4})",
                    mean,
                    sd / (samples as f64).sqrt(),
                    sd
                );
            }
        }
    }
}

/// The covariance columns of the pins from the massless exterior, one direction
/// at a time.
fn exterior_columns(collar: &[([i32; 4], usize)], mut f: impl FnMut(&mut dyn Iterator<Item = Vec<f64>>)) {
    let far = collar.iter().flat_map(|l| l.0.iter()).fold(0, |a, &x| a.max(x)) + 2;
    let green = LatticeGreen::new(far as usize);
    let mut table: HashMap<[i32; 4], f64> = HashMap::new();
    let nc = collar.len();
    for mu in 0..4 {
        let ids: Vec<usize> = (0..nc).filter(|&k| collar[k].1 == mu).collect();
        let mut p = Packed::zeros(ids.len());
        for (a, &i) in ids.iter().enumerate() {
            for (b, &j) in ids[..=a].iter().enumerate() {
                let mut x = [0; 4];
                for k in 0..4 {
                    x[k] = (collar[i].0[k] - collar[j].0[k]).abs();
                }
                x.sort();
                p.add(a, b, *table.entry(x).or_insert_with(|| green.at(x)));
            }
        }
        p.cholesky();
        let mut cols = (0..ids.len()).map(|k| {
            let mut y = vec![0.0; nc];
            for a in k..ids.len() {
                y[ids[a]] = p.get(a, k);
            }
            y
        });
        f(&mut cols);
    }
}

/// Split of an index box with sides r across coordinate 1 after `cut` cells.
fn run_split(n: i32, h: i32, r: [i32; 4], cut: i32, both: bool, pins: bool) {
    println!("\n=== split of the box {:?} after {} cells, n = {}, h = {} ===", r, cut, n, h);
    let top1 = [r[0] * n + h, r[1] * n + h, r[2] * n + h, r[3] * n + h];
    let top0 = [cut * n + h, top1[1], top1[2], top1[3]];
    let mut first: Option<Vec<f64>> = None;
    for variant in 0..(if both { 2 } else { 1 }) {
        let g = box_pair(top0, [cut * n, 0, 0, 0], top1, variant);
        let m = &g.model;
        let (q, qc) = quadratic_form(m);
        println!(
            "forest {}: links X {} slab {} Y {}, free vertices {}, collar links {}, plaquettes {}",
            variant, m.na, m.no, m.nb, g.free_vertices, m.nc, m.plaq.len()
        );
        let d = propagator(m, &q);
        let c = canonical(m, &q, &d);
        let show: Vec<String> = c.rho.iter().take(8).map(|x| format!("{:.8}", x)).collect();
        println!("canonical correlations: {}", show.join(" "));
        let fl: Vec<Flat> = (0..3).map(|t| flat_coefficients(m, &q, &d, &c, t)).collect();
        for (t, f) in fl.iter().enumerate() {
            println!(
                "  level {}: rho_0 {:.10} c_flat Wilson {:+.8} Manton {:+.8} U(1) {:+.8}",
                t, f.rho0, f.wilson(), f.manton(), f.c_u1
            );
        }
        let mean = |g: &dyn Fn(&Flat) -> f64| fl.iter().map(|f| g(f)).sum::<f64>() / 3.0;
        let (r0, cw) = (mean(&|f| f.rho0), mean(&|f| f.wilson()));
        println!(
            "TRIPLET rho_0 {:.10}; flat pins: Wilson {:+.8} (relative {:+.5}) Manton {:+.8} U(1) {:+.8}",
            r0, cw, cw / r0, mean(&|f| f.manton()), mean(&|f| f.c_u1)
        );
        let mut now = vec![r0, cw, mean(&|f| f.c_u1)];
        if pins {
            let mut rng = Rng(77);
            let mut lam: HashMap<[i32; 4], f64> = HashMap::new();
            let mut y = vec![0.0; m.nc];
            for (k, (x, mu)) in g.collar.iter().enumerate() {
                let mut z = *x;
                z[*mu] += 1;
                let a = *lam.entry(*x).or_insert_with(|| rng.gauss());
                let b = *lam.entry(z).or_insert_with(|| rng.gauss());
                y[k] = b - a;
            }
            let (mut sum, mut art, mut u1) = (0.0, 0.0, 0.0);
            let mut cov = Mat::zeros(3, 3);
            for t in 0..3 {
                let w = pin_average(m, &qc, &d, &c, t, 1, &mut vec![y.clone()].into_iter());
                let scale = w.quartic.abs() + w.second.abs() + w.mixing.abs();
                let (mut s, mut a, mut u) = (0.0, 0.0, 0.0);
                exterior_columns(&g.collar, |cols| {
                    let p = pin_average(m, &qc, &d, &c, t, if t == 0 { 3 } else { 1 }, cols);
                    s += p.total();
                    a += p.art;
                    u += p.u1;
                    for r in &p.tau {
                        for i in 0..3 {
                            for j in 0..3 {
                                cov.a[3 * i + j] += r[i] * r[j];
                            }
                        }
                    }
                });
                println!(
                    "  level {}: pin sum {:+.8}, typical pins {:+.8}; T6 pure gauge {:+.1e} {}",
                    t,
                    s,
                    fl[t].wilson() + s,
                    w.total(),
                    verdict(w.total().abs() < 1e-8 * scale)
                );
                sum += s / 3.0;
                art += (fl[t].art_su2 + a) / 3.0;
                u1 += (fl[t].c_u1 + u) / 3.0;
            }
            println!(
                "TRIPLET typical pins: SU(2) {:+.8} (relative {:+.5}); check C4: SU(2) artifact {:+.1e}, U(1) Wilson {:+.1e} {}",
                cw + sum,
                (cw + sum) / r0,
                art,
                u1,
                verdict(art.abs() < 1e-10 && u1.abs() < 1e-10)
            );
            now.push(cw + sum);
            // first-order matrix eps^{abc} tau^a_{ij} on the triplet
            let (ev, vv) = jacobi(&cov);
            let samples = 20000;
            let (mut s1, mut s2) = (0.0, 0.0);
            for _ in 0..samples {
                let mut big = Mat::zeros(9, 9);
                for a in 0..3 {
                    let z: Vec<f64> = (0..3).map(|t| ev[t].max(0.0).sqrt() * rng.gauss()).collect();
                    let t: Vec<f64> = (0..3).map(|i| (0..3).map(|k| vv.at(i, k) * z[k]).sum()).collect();
                    let (b, cc) = ((a + 1) % 3, (a + 2) % 3);
                    for (p, (i, j)) in [(0, 1), (0, 2), (1, 2)].iter().enumerate() {
                        for (x, y, s) in [
                            (3 * i + b, 3 * j + cc, 1.0),
                            (3 * i + cc, 3 * j + b, -1.0),
                            (3 * j + b, 3 * i + cc, -1.0),
                            (3 * j + cc, 3 * i + b, 1.0),
                        ] {
                            big.a[x * 9 + y] += s * t[p];
                        }
                    }
                }
                let top = jacobi(&big).0[0];
                s1 += top;
                s2 += top * top;
            }
            let mean = s1 / samples as f64;
            println!(
                "TRIPLET first order: mean top eigenvalue of lambda_1 over pins {:+.6} (sampling error {:.1e})",
                mean,
                ((s2 / samples as f64 - mean * mean) / samples as f64).sqrt()
            );
        }
        match &first {
            None => first = Some(now),
            Some(x) => {
                let w = x.iter().zip(&now).map(|(a, b)| (a - b).abs() / a.abs()).fold(0.0, f64::max);
                println!("T5 forests agree to {:.1e} relative: {}", w, verdict(w < 1e-8));
            }
        }
    }
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let mode = args.first().map(|s| s.as_str()).unwrap_or("tests");
    match mode {
        "tests" => {
            let ok = tests();
            println!("tests: {}", verdict(ok));
        }
        "geometry" => {
            let v: Vec<i32> = args[1..].iter().map(|s| s.parse().unwrap()).collect();
            // n h s both pins
            let e = if v[2] == 4 { [1, 1, 1, 1] } else { [1, 1, 1, 0] };
            run_geometry(v[0], v[1], e, v[3] != 0, v[4] != 0);
        }
        "cluster" => {
            // n h r1 r2 r3 r4 seed pins(0 none, 1 exterior, 2 pure gauge) vector [noflat]
            // "noflat" skips the quadratic sector; the flat value is then only the diagonal part.
            let v: Vec<i32> = args[1..10].iter().map(|s| s.parse().unwrap()).collect();
            let tol = if args.len() > 10 { 1.0 } else { 1e-5 };
            let r = [v[2], v[3], v[4], v[5]];
            println!("\n=== cluster {:?}, n = {}, h = {}, forest seed {}, pins {}, vector {} ===", r, v[0], v[1], v[6], v[7], v[8]);
            cluster::run(v[0], v[1], &cluster::box_offsets(r), v[6] as u64, v[7] as u8, v[8] as usize, tol);
        }
        "split" => {
            // n h r1 r2 r3 r4 cut both pins
            let v: Vec<i32> = args[1..].iter().map(|s| s.parse().unwrap()).collect();
            run_split(v[0], v[1], [v[2], v[3], v[4], v[5]], v[6], v[7] != 0, v[8] != 0);
        }
        "typical" => {
            // typical pins, lean engine: n h r1 r2 r3 r4 seed vector quadratic(0/1)
            let v: Vec<i32> = args[1..].iter().map(|s| s.parse().unwrap()).collect();
            let r = [v[2], v[3], v[4], v[5]];
            println!("\n=== typical pins, lean engine, cluster {:?}, n = {}, h = {}, seed {}, vector {}, part {} ===", r, v[0], v[1], v[6], v[7], if v[8] == 0 { "diagonal" } else { "quadratic" });
            cluster::lean::run(v[0], v[1], &cluster::box_offsets(r), v[6] as u64, v[7] as usize, v[8] != 0, 1e-4);
        }
        "gauss" => {
            // Gaussian gate only: n h r1 r2 r3 r4
            let v: Vec<i32> = args[1..].iter().map(|s| s.parse().unwrap()).collect();
            let r = [v[2], v[3], v[4], v[5]];
            println!("\n=== Maxwell gate of {:?}, n = {}, h = {} ===", r, v[0], v[1]);
            cluster::gaussian_gate(v[0], v[1], &cluster::box_offsets(r), 300);
        }
        "cpair" => {
            // check C1: the pair through the cluster engine. n h s seed pins vector
            let v: Vec<i32> = args[1..].iter().map(|s| s.parse().unwrap()).collect();
            let e = if v[2] == 4 { [1, 1, 1, 1] } else { [1, 1, 1, 0] };
            println!("\n=== pair {:?} through the cluster engine, n = {}, h = {}, seed {}, pins {}, vector {} ===", e, v[0], v[1], v[3], v[4], v[5]);
            cluster::run(v[0], v[1], &[[0; 4], e], v[3] as u64, v[4] as u8, v[5] as usize, 1e-7);
        }
        _ => panic!("usage: tests | split n h r1 r2 r3 r4 cut both pins | geometry n h s both pins | cluster n h r1 r2 r3 r4 seed pins vector [noflat] | typical n h r1 r2 r3 r4 seed vector quadratic | gauss n h r1 r2 r3 r4 | cpair n h s seed pins vector"),
    }
}
