//! YM-R552ir D1: exact separation window for the R552bi block gate on a lattice Gaussian.
//!
//! Registered in `docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R552ir-d1/registration.md`
//! (committed before this program was compiled or run). Standard library only.
//!
//! Quantity: g = lambda_min(B Q) on a pinned cubic patch (Dirichlet zero outside), where
//! Q = L + mu2 I (graph Laplacian with diagonal 2d, mu2 = (m l / n)^2), the blocks are
//! V_i = n i + [0, n + h)^d with h = n/2, and B = sum_i R_i^T Q_ii^{-1} R_i.
//!
//! Upper bounds: Rayleigh quotient of the lowest Lanczos Ritz vector (Q inner product).
//! Lower bounds: lambda_min(BQ) > t iff Q B Q - t Q is positive definite; tested by banded
//! Cholesky with the a priori rounding margins of the registration (section 2).
//!
//! The dense routines `jacobi_min_eig`, `cholesky` and `spd_inverse` are copied from
//! `ym_r552ir_controls.rs`, which is a binary example without a library interface.
//!
//! Build: rustc -O --edition 2021 -C codegen-units=1 -C target-cpu=native ym_r552ir_d1.rs
//! Run:   ./ym_r552ir_d1 --checks | --grid [rmax] | --case d n r ml

use std::time::Instant;

const U: f64 = 1.1102230246251565e-16; // 2^-53

fn gamma(k: f64) -> f64 {
    k * U / (1.0 - k * U)
}

// ------------------------------------------------------------ dense routines (copied)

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

// ------------------------------------------------------------ small vector helpers

#[inline]
fn dot(a: &[f64], b: &[f64]) -> f64 {
    let n = a.len().min(b.len());
    let (a, b) = (&a[..n], &b[..n]);
    let mut acc = [0.0f64; 8];
    let ca = a.chunks_exact(8);
    let cb = b.chunks_exact(8);
    let ra = ca.remainder();
    let rb = cb.remainder();
    for (x, y) in ca.zip(cb) {
        for k in 0..8 {
            acc[k] += x[k] * y[k];
        }
    }
    let mut s = ((acc[0] + acc[1]) + (acc[2] + acc[3])) + ((acc[4] + acc[5]) + (acc[6] + acc[7]));
    for (x, y) in ra.iter().zip(rb) {
        s += x * y;
    }
    s
}

fn axpy(y: &mut [f64], a: f64, x: &[f64]) {
    for (yi, xi) in y.iter_mut().zip(x) {
        *yi += a * xi;
    }
}

// ------------------------------------------------------------ geometry and operators

struct Geo {
    d: usize,
    n: usize,
    r: usize,
    s: usize, // patch side r n + h
    nsite: usize,
    b: usize, // block side n + h
    nb: usize,
    mu2: f64,
    stride: Vec<usize>,
    nbrs: Vec<u32>,         // 2d per site; u32::MAX outside the patch
    block_base: Vec<usize>, // origin site index of each block
    block_off: Vec<usize>,  // local block site -> offset from origin
    w: Vec<f64>,            // nb x nb, symmetrized inverse of the block precision
    eps_w: f64,             // rigorous bound on ||W-hat - W||_2
    rho: f64,
}

impl Geo {
    fn new(d: usize, n: usize, r: usize, mass: f64) -> Geo {
        let h = n / 2;
        let s = r * n + h;
        let b = n + h;
        let mut stride = vec![1usize; d];
        for k in (0..d.saturating_sub(1)).rev() {
            stride[k] = stride[k + 1] * s;
        }
        let nsite = s.pow(d as u32);
        let nb = b.pow(d as u32);
        let mu2 = (mass / n as f64) * (mass / n as f64);
        let mut nbrs = vec![u32::MAX; nsite * 2 * d];
        for idx in 0..nsite {
            for k in 0..d {
                let c = (idx / stride[k]) % s;
                if c > 0 {
                    nbrs[idx * 2 * d + 2 * k] = (idx - stride[k]) as u32;
                }
                if c + 1 < s {
                    nbrs[idx * 2 * d + 2 * k + 1] = (idx + stride[k]) as u32;
                }
            }
        }
        // block origins
        let mut block_base = Vec::new();
        let nblocks = r.pow(d as u32);
        for bi in 0..nblocks {
            let mut base = 0usize;
            let mut rem = bi;
            for k in (0..d).rev() {
                let ik = rem % r;
                rem /= r;
                base += n * ik * stride[k];
            }
            block_base.push(base);
        }
        // local offsets
        let mut bpow = vec![1usize; d];
        for k in (0..d.saturating_sub(1)).rev() {
            bpow[k] = bpow[k + 1] * b;
        }
        let mut block_off = Vec::with_capacity(nb);
        for l in 0..nb {
            let mut off = 0usize;
            for k in 0..d {
                let yk = (l / bpow[k]) % b;
                off += yk * stride[k];
            }
            block_off.push(off);
        }
        // block precision Q_b (dense), exact in binary for n a power of two and integer mass
        let diag = 2.0 * d as f64 + mu2;
        let mut qb = vec![vec![0.0; nb]; nb];
        for l in 0..nb {
            qb[l][l] = diag;
            for k in 0..d {
                let yk = (l / bpow[k]) % b;
                if yk + 1 < b {
                    qb[l][l + bpow[k]] = -1.0;
                    qb[l + bpow[k]][l] = -1.0;
                }
            }
        }
        let inv = spd_inverse(&qb);
        let mut w = vec![0.0; nb * nb];
        for i in 0..nb {
            for j in 0..nb {
                w[i * nb + j] = 0.5 * (inv[i][j] + inv[j][i]);
            }
        }
        // residual R' = Q_b W - I and its forward-error bound
        let mut rf = 0.0;
        let mut af = 0.0;
        for i in 0..nb {
            for j in 0..nb {
                let mut s1 = 0.0;
                let mut s2 = 0.0;
                for k in 0..nb {
                    let q = qb[i][k];
                    if q != 0.0 {
                        s1 += q * w[k * nb + j];
                        s2 += q.abs() * w[k * nb + j].abs();
                    }
                }
                let res = s1 - if i == j { 1.0 } else { 0.0 };
                rf += res * res;
                af += s2 * s2;
            }
        }
        let rho = (rf.sqrt() + gamma(nb as f64 + 2.0) * af.sqrt()) * 1.01;
        let pi = std::f64::consts::PI;
        let lam_b = (mu2 + d as f64 * (2.0 - 2.0 * (pi / (b as f64 + 1.0)).cos())) * 0.999999;
        let eps_w = rho / lam_b;
        Geo {
            d,
            n,
            r,
            s,
            nsite,
            b,
            nb,
            mu2,
            stride,
            nbrs,
            block_base,
            block_off,
            w,
            eps_w,
            rho,
        }
    }

    fn diag(&self) -> f64 {
        2.0 * self.d as f64 + self.mu2
    }

    fn norm_q_bound(&self) -> f64 {
        4.0 * self.d as f64 + self.mu2
    }

    fn mult(&self) -> f64 {
        (1usize << self.d) as f64
    }

    fn apply_q(&self, x: &[f64], y: &mut [f64]) {
        let dg = self.diag();
        let m = 2 * self.d;
        for i in 0..self.nsite {
            let mut s = dg * x[i];
            for &j in &self.nbrs[i * m..(i + 1) * m] {
                if j != u32::MAX {
                    s -= x[j as usize];
                }
            }
            y[i] = s;
        }
    }

    fn apply_b(&self, x: &[f64], y: &mut [f64]) {
        for v in y.iter_mut() {
            *v = 0.0;
        }
        let nb = self.nb;
        let mut xb = vec![0.0; nb];
        let mut yb = vec![0.0; nb];
        for &base in &self.block_base {
            for l in 0..nb {
                xb[l] = x[base + self.block_off[l]];
            }
            for i in 0..nb {
                yb[i] = dot(&self.w[i * nb..(i + 1) * nb], &xb);
            }
            for l in 0..nb {
                y[base + self.block_off[l]] += yb[l];
            }
        }
    }

    /// Rigorous upper bound on lambda_min(BQ) from the Rayleigh quotient at w.
    /// Returns (plain quotient, certified upper bound).
    fn rayleigh_ub(&self, w: &[f64]) -> (f64, f64) {
        let nb = self.nb;
        let mut z = vec![0.0; self.nsite];
        self.apply_q(w, &mut z);
        let mut num = 0.0;
        let mut xb = vec![0.0; nb];
        for &base in &self.block_base {
            for l in 0..nb {
                xb[l] = z[base + self.block_off[l]];
            }
            for i in 0..nb {
                num += xb[i] * dot(&self.w[i * nb..(i + 1) * nb], &xb);
            }
        }
        let m = 2 * self.d;
        let mut den = 0.0;
        for i in 0..self.nsite {
            let mut out = 0.0;
            for &j in &self.nbrs[i * m..(i + 1) * m] {
                if j == u32::MAX {
                    out += 1.0;
                } else if (j as usize) > i {
                    let df = w[i] - w[j as usize];
                    den += df * df;
                }
            }
            den += (self.mu2 + out) * w[i] * w[i];
        }
        let q = num / den;
        let ub = q * (1.0 + 1e-9) + self.mult() * self.eps_w * self.norm_q_bound();
        (q, ub)
    }

    // ---------------------------------------------------------------- Lanczos

    fn lanczos(&self, maxit: usize) -> (f64, Vec<f64>, usize) {
        let n = self.nsite;
        let maxit = maxit.min(n);
        let mut rng = 0x9E3779B97F4A7C15u64;
        let mut v0: Vec<f64> = (0..n)
            .map(|_| {
                rng ^= rng << 13;
                rng ^= rng >> 7;
                rng ^= rng << 17;
                (rng >> 11) as f64 / (1u64 << 53) as f64 - 0.5
            })
            .collect();
        let mut z0 = vec![0.0; n];
        self.apply_q(&v0, &mut z0);
        let nrm = dot(&v0, &z0).sqrt();
        for i in 0..n {
            v0[i] /= nrm;
            z0[i] /= nrm;
        }
        let mut vs = vec![v0];
        let mut zs = vec![z0];
        let mut alphas: Vec<f64> = Vec::new();
        let mut betas: Vec<f64> = Vec::new();
        let mut hist: Vec<f64> = Vec::new();
        let mut w = vec![0.0; n];
        let mut qw = vec![0.0; n];
        for j in 0..maxit {
            self.apply_b(&zs[j], &mut w);
            let alpha = dot(&w, &zs[j]);
            axpy(&mut w, -alpha, &vs[j]);
            if j > 0 {
                axpy(&mut w, -betas[j - 1], &vs[j - 1]);
            }
            for _pass in 0..2 {
                for k in 0..=j {
                    let c = dot(&w, &zs[k]);
                    axpy(&mut w, -c, &vs[k]);
                }
            }
            self.apply_q(&w, &mut qw);
            let beta = dot(&w, &qw).max(0.0).sqrt();
            alphas.push(alpha);
            let theta = tridiag_min_eig(&alphas, &betas);
            hist.push(theta);
            let k = alphas.len();
            let mut stop = beta < 1e-13 * (alpha.abs() + 1.0);
            if k > 10 && (hist[k - 1] - hist[k - 11]).abs() <= 1e-12 * hist[k - 1].abs() {
                stop = true;
            }
            if stop || j + 1 == maxit {
                break;
            }
            betas.push(beta);
            let v: Vec<f64> = w.iter().map(|x| x / beta).collect();
            let z: Vec<f64> = qw.iter().map(|x| x / beta).collect();
            vs.push(v);
            zs.push(z);
        }
        let k = alphas.len();
        let theta = tridiag_min_eig(&alphas, &betas[..(k - 1).min(betas.len())]);
        let y = tridiag_eigvec(&alphas, &betas[..(k - 1).min(betas.len())], theta);
        let mut x = vec![0.0; n];
        for i in 0..k {
            axpy(&mut x, y[i], &vs[i]);
        }
        (theta, x, k)
    }

    // ---------------------------------------------------------------- certification

    /// Bandwidth of Q B Q in the lexicographic order.
    fn band_width(&self) -> usize {
        let m = 2 * self.d;
        let mut bw = 0usize;
        for &base in &self.block_base {
            let mut mn = vec![usize::MAX; self.nb];
            let mut mx = vec![0usize; self.nb];
            for a in 0..self.nb {
                let pa = base + self.block_off[a];
                mn[a] = pa;
                mx[a] = pa;
                for &j in &self.nbrs[pa * m..(pa + 1) * m] {
                    if j != u32::MAX {
                        mn[a] = mn[a].min(j as usize);
                        mx[a] = mx[a].max(j as usize);
                    }
                }
            }
            let gmax = *mx.iter().max().unwrap();
            let gmin = *mn.iter().min().unwrap();
            bw = bw.max(gmax - gmin);
        }
        bw
    }

    /// Assemble the lower band of Q B Q - t' Q (no Cholesky shift yet).
    /// Returns (max absolute row sum of the term matrix, trace).
    fn assemble(&self, tprime: f64, band: &mut [f64], bw: usize) -> (f64, f64) {
        let wd = bw + 1;
        for v in band.iter_mut() {
            *v = 0.0;
        }
        let m = 2 * self.d;
        let maxe = m + 1;
        let nb = self.nb;
        let dg = self.diag();
        let mut rs = vec![0.0f64; self.nsite];
        let mut ex = vec![0usize; nb * maxe];
        let mut eq = vec![0.0f64; nb * maxe];
        let mut ec = vec![0usize; nb];
        for &base in &self.block_base {
            for a in 0..nb {
                let pa = base + self.block_off[a];
                let mut c = 0;
                ex[a * maxe] = pa;
                eq[a * maxe] = dg;
                c += 1;
                for &j in &self.nbrs[pa * m..(pa + 1) * m] {
                    if j != u32::MAX {
                        ex[a * maxe + c] = j as usize;
                        eq[a * maxe + c] = -1.0;
                        c += 1;
                    }
                }
                ec[a] = c;
            }
            for a in 0..nb {
                for bb in 0..nb {
                    let wab = self.w[a * nb + bb];
                    for ea in 0..ec[a] {
                        let x = ex[a * maxe + ea];
                        let c1 = eq[a * maxe + ea] * wab;
                        for eb in 0..ec[bb] {
                            let y = ex[bb * maxe + eb];
                            if y <= x {
                                let val = c1 * eq[bb * maxe + eb];
                                band[x * wd + (y + bw - x)] += val;
                                let av = val.abs();
                                rs[x] += av;
                                if y != x {
                                    rs[y] += av;
                                }
                            }
                        }
                    }
                }
            }
        }
        // minus t' Q
        let mut tr = 0.0;
        for x in 0..self.nsite {
            band[x * wd + bw] -= tprime * dg;
            for &j in &self.nbrs[x * m..(x + 1) * m] {
                if j != u32::MAX && (j as usize) < x {
                    band[x * wd + (j as usize + bw - x)] += tprime;
                }
            }
            tr += band[x * wd + bw];
        }
        let rsmax = rs.iter().cloned().fold(0.0, f64::max) + tprime * self.norm_q_bound();
        (rsmax, tr)
    }

    /// Certificate that lambda_min(BQ) > t.  Returns (pass, shift c', t').
    fn certify(&self, t: f64, band: &mut [f64], bw: usize) -> (bool, f64, f64) {
        let eps_b = self.mult() * self.eps_w;
        let tprime = t + eps_b * self.norm_q_bound() * (1.0 + 1e-9);
        let (rsmax, tr) = self.assemble(tprime, band, bw);
        let k = 3.0 * ((2 * self.d + 1) * (2 * self.d + 1)) as f64 * 3f64.powi(self.d as i32);
        let eps_f = gamma(k) * rsmax;
        if !(tr > 0.0) {
            return (false, 0.0, tprime);
        }
        let cshift = 2.0 * (eps_f + gamma(self.nsite as f64 + 1.0) * tr * (1.0 + 1e-9));
        let wd = bw + 1;
        for x in 0..self.nsite {
            band[x * wd + bw] -= cshift;
        }
        let ok = banded_cholesky(band, self.nsite, bw);
        (ok, cshift, tprime)
    }
}

/// Row-oriented banded Cholesky, processed in blocks of rows for cache reuse.
/// Lower band stored by rows: entry (i, j), i - bw <= j <= i, at i (bw + 1) + (j + bw - i).
/// Each entry is computed as in the textbook algorithm (same dot-product ranges).
fn banded_cholesky(a: &mut [f64], n: usize, bw: usize) -> bool {
    let w = bw + 1;
    const BK: usize = 16;
    let mut i0 = 0;
    while i0 < n {
        let i1 = (i0 + BK).min(n);
        let jstart = i0.saturating_sub(bw);
        for j in jstart..i1 {
            for i in j.max(i0)..i1 {
                if i - j > bw {
                    continue;
                }
                let klo = i.saturating_sub(bw);
                let len = j - klo;
                let ioff = i * w + (klo + bw - i);
                let joff = j * w + (klo + bw - j);
                let s = a[i * w + (j + bw - i)] - dot(&a[ioff..ioff + len], &a[joff..joff + len]);
                if j < i {
                    let piv = a[j * w + bw];
                    a[i * w + (j + bw - i)] = s / piv;
                } else {
                    if !(s > 0.0) || !s.is_finite() {
                        return false;
                    }
                    a[i * w + bw] = s.sqrt();
                }
            }
        }
        i0 = i1;
    }
    true
}

// ------------------------------------------------------------ tridiagonal helpers

/// Smallest eigenvalue of the symmetric tridiagonal matrix with diagonal `al` and off-diagonal `be`
/// by Sturm bisection.
fn tridiag_min_eig(al: &[f64], be: &[f64]) -> f64 {
    let k = al.len();
    let mut lo = f64::INFINITY;
    let mut hi = f64::NEG_INFINITY;
    for i in 0..k {
        let l = if i > 0 { be[i - 1].abs() } else { 0.0 };
        let r = if i + 1 < k && i < be.len() { be[i].abs() } else { 0.0 };
        lo = lo.min(al[i] - l - r);
        hi = hi.max(al[i] + l + r);
    }
    let count_below = |mu: f64| -> usize {
        let mut c = 0;
        let mut q = al[0] - mu;
        if q < 0.0 {
            c += 1;
        }
        for i in 1..k {
            let q_safe = if q == 0.0 { 1e-300 } else { q };
            q = al[i] - mu - be[i - 1] * be[i - 1] / q_safe;
            if q < 0.0 {
                c += 1;
            }
        }
        c
    };
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if count_below(mid) >= 1 {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    0.5 * (lo + hi)
}

/// Eigenvector of the tridiagonal matrix for the eigenvalue near `theta`, by inverse iteration
/// with a dense LU with partial pivoting.
fn tridiag_eigvec(al: &[f64], be: &[f64], theta: f64) -> Vec<f64> {
    let k = al.len();
    let shift = theta - 1e-9 * theta.abs().max(1e-30);
    let mut a = vec![0.0; k * k];
    for i in 0..k {
        a[i * k + i] = al[i] - shift;
        if i + 1 < k {
            a[i * k + i + 1] = be[i];
            a[(i + 1) * k + i] = be[i];
        }
    }
    let mut piv = vec![0usize; k];
    for c in 0..k {
        let mut p = c;
        for r in (c + 1)..k {
            if a[r * k + c].abs() > a[p * k + c].abs() {
                p = r;
            }
        }
        piv[c] = p;
        if p != c {
            for j in 0..k {
                a.swap(c * k + j, p * k + j);
            }
        }
        if a[c * k + c] == 0.0 {
            a[c * k + c] = 1e-300;
        }
        for r in (c + 1)..k {
            let f = a[r * k + c] / a[c * k + c];
            a[r * k + c] = f;
            if f != 0.0 {
                for j in (c + 1)..k {
                    a[r * k + j] -= f * a[c * k + j];
                }
            }
        }
    }
    let mut y = vec![1.0; k];
    for _ in 0..4 {
        for c in 0..k {
            y.swap(c, piv[c]);
            let yc = y[c];
            for r in (c + 1)..k {
                y[r] -= a[r * k + c] * yc;
            }
        }
        for c in (0..k).rev() {
            let mut s = y[c];
            for j in (c + 1)..k {
                s -= a[c * k + j] * y[j];
            }
            y[c] = s / a[c * k + c];
        }
        let nrm = dot(&y, &y).sqrt();
        for v in y.iter_mut() {
            *v /= nrm;
        }
    }
    y
}

// ------------------------------------------------------------ dense reference value

/// Dense lambda_min(BQ): independent construction of Q and of every block inverse.
fn dense_g(geo: &Geo) -> f64 {
    let n = geo.nsite;
    let m = 2 * geo.d;
    let mut q = vec![vec![0.0; n]; n];
    for i in 0..n {
        q[i][i] = geo.diag();
        for &j in &geo.nbrs[i * m..(i + 1) * m] {
            if j != u32::MAX {
                q[i][j as usize] = -1.0;
            }
        }
    }
    let mut bmat = vec![vec![0.0; n]; n];
    for &base in &geo.block_base {
        let sites: Vec<usize> = geo.block_off.iter().map(|o| base + o).collect();
        let sub: Vec<Vec<f64>> = sites
            .iter()
            .map(|&s| sites.iter().map(|&t| q[s][t]).collect())
            .collect();
        let inv = spd_inverse(&sub);
        for (ii, &s) in sites.iter().enumerate() {
            for (jj, &t) in sites.iter().enumerate() {
                bmat[s][t] += inv[ii][jj];
            }
        }
    }
    let c = cholesky(&q);
    let mut bc = vec![vec![0.0; n]; n];
    for i in 0..n {
        for j in 0..n {
            let mut s = 0.0;
            for k in j..n {
                s += bmat[i][k] * c[k][j];
            }
            bc[i][j] = s;
        }
    }
    let mut mm = vec![vec![0.0; n]; n];
    for i in 0..n {
        for j in 0..n {
            let mut s = 0.0;
            for k in i..n {
                s += c[k][i] * bc[k][j];
            }
            mm[i][j] = s;
        }
    }
    for i in 0..n {
        for j in (i + 1)..n {
            let avg = 0.5 * (mm[i][j] + mm[j][i]);
            mm[i][j] = avg;
            mm[j][i] = avg;
        }
    }
    jacobi_min_eig(mm)
}

// ------------------------------------------------------------ case driver

struct CaseOut {
    theta: f64,
    ub: f64,
    lb: f64,
    iters: usize,
    ntests: usize,
    bw: usize,
    skipped: Option<String>,
    cprime_last: f64,
}

const MEM_CAP_BYTES: usize = 400_000_000;

fn run_case(geo: &Geo, want_lb: bool, verbose: bool) -> CaseOut {
    let t0 = Instant::now();
    let (theta, x, iters) = geo.lanczos(600);
    let (rq, ub) = geo.rayleigh_ub(&x);
    eprintln!(
        "  lanczos d={} n={} r={} N={} iters={} theta={:.12e} rq={:.12e} ub={:.12e} ({:.1}s)",
        geo.d,
        geo.n,
        geo.r,
        geo.nsite,
        iters,
        theta,
        rq,
        ub,
        t0.elapsed().as_secs_f64()
    );
    let bw = geo.band_width();
    let mut out = CaseOut {
        theta,
        ub,
        lb: 0.0,
        iters,
        ntests: 0,
        bw,
        skipped: None,
        cprime_last: 0.0,
    };
    if !want_lb {
        return out;
    }
    let need = geo.nsite * (bw + 1) * 8;
    if need > MEM_CAP_BYTES {
        out.skipped = Some(format!(
            "band storage {} bytes exceeds the {} byte cap",
            need, MEM_CAP_BYTES
        ));
        return out;
    }
    let mut band = vec![0.0f64; geo.nsite * (bw + 1)];
    let mut pass_t = 0.0f64; // largest certified t
    let mut fail_t = f64::INFINITY; // smallest failed t
    let mut ntests = 0usize;
    let mut tests = |t: f64, band: &mut Vec<f64>, out: &mut CaseOut| -> bool {
        let t1 = Instant::now();
        let (ok, c, tp) = geo.certify(t, band, bw);
        out.cprime_last = c;
        eprintln!(
            "  cert t={:.9e} t'={:.9e} c'={:.3e} -> {} ({:.1}s)",
            t,
            tp,
            c,
            if ok { "PASS" } else { "fail" },
            t1.elapsed().as_secs_f64()
        );
        ok
    };
    // descent
    let factors = [0.999, 0.995, 0.98, 0.9, 0.7, 0.4, 0.2, 0.1, 0.05];
    for &f in factors.iter() {
        let t = ub * f;
        ntests += 1;
        if tests(t, &mut band, &mut out) {
            pass_t = t;
            break;
        } else {
            fail_t = t;
        }
    }
    // bisection between pass_t and fail_t
    if pass_t > 0.0 && fail_t.is_finite() {
        while ntests < 14 && (fail_t - pass_t) > 5e-3 * fail_t {
            let t = 0.5 * (pass_t + fail_t);
            ntests += 1;
            if tests(t, &mut band, &mut out) {
                pass_t = t;
            } else {
                fail_t = t;
            }
        }
    }
    out.lb = pass_t;
    out.ntests = ntests;
    if verbose {
        eprintln!("  lb={:.9e}", out.lb);
    }
    out
}

fn mass_label(m: f64) -> String {
    format!("{}", m)
}

// ------------------------------------------------------------ checks

struct Tally {
    pass: usize,
    fail: usize,
}

impl Tally {
    fn rec(&mut self, name: &str, ok: bool, detail: String) {
        if ok {
            self.pass += 1;
        } else {
            self.fail += 1;
        }
        println!("{} {} {}", name, if ok { "PASS" } else { "FAIL" }, detail);
    }
}

fn run_checks() -> i32 {
    let mut t = Tally { pass: 0, fail: 0 };
    println!("# D1 checks C1-C7 (registration section 4)");
    // C1
    for &m in [0.0f64, 3.0].iter() {
        let geo = Geo::new(4, 2, 1, m);
        let dn = dense_g(&geo);
        let out = run_case(&geo, true, false);
        let bw = out.bw;
        let mut band = vec![0.0f64; geo.nsite * (bw + 1)];
        let (p1, _, _) = geo.certify(0.999, &mut band, bw);
        let (p2, _, _) = geo.certify(1.001, &mut band, bw);
        let ok = (dn - 1.0).abs() < 1e-9
            && out.ub >= 1.0 - 1e-9
            && out.ub <= 1.0 + 1e-8
            && p1
            && !p2;
        t.rec(
            "C1",
            ok,
            format!(
                "d=4 n=2 r=1 ml={} dense={:.12} ub={:.12} cert(0.999)={} cert(1.001)={}",
                mass_label(m),
                dn,
                out.ub,
                p1,
                p2
            ),
        );
    }
    // C2
    let t3: [(f64, usize, usize, f64); 12] = [
        (0.0, 4, 4, 1.562404e-1),
        (0.0, 4, 8, 1.365110e-1),
        (0.0, 4, 16, 1.259431e-1),
        (0.0, 4, 32, 1.204660e-1),
        (5.0, 4, 4, 9.650243e-1),
        (5.0, 4, 8, 9.488646e-1),
        (5.0, 4, 16, 9.345132e-1),
        (5.0, 4, 32, 9.249152e-1),
        (0.0, 8, 4, 4.760490e-2),
        (0.0, 8, 8, 4.075990e-2),
        (0.0, 8, 16, 3.719947e-2),
        (0.0, 8, 32, 3.538271e-2),
    ];
    for &(m, r, n, g3) in t3.iter() {
        let geo = Geo::new(1, n, r, m);
        let dn = dense_g(&geo);
        let out = run_case(&geo, true, false);
        let ok = ((dn - g3) / g3).abs() < 2e-6
            && out.lb <= g3 * (1.0 + 1e-6)
            && g3 <= out.ub * (1.0 + 1e-6)
            && out.lb > 0.0
            && out.ub / out.lb - 1.0 <= 5e-3;
        t.rec(
            "C2",
            ok,
            format!(
                "d=1 n={} r={} ml={} T3={:.6e} dense={:.9e} lb={:.9e} ub={:.9e}",
                n,
                r,
                mass_label(m),
                g3,
                dn,
                out.lb,
                out.ub
            ),
        );
    }
    // C3 / C7
    let c3: [(usize, usize, usize, f64); 9] = [
        (2, 2, 3, 0.0),
        (2, 4, 3, 0.0),
        (2, 8, 3, 0.0),
        (2, 2, 3, 4.0),
        (2, 4, 3, 4.0),
        (2, 8, 3, 4.0),
        (2, 2, 1, 1.0),
        (2, 2, 2, 1.0),
        (2, 2, 4, 1.0),
    ];
    for &(d, n, r, m) in c3.iter() {
        let geo = Geo::new(d, n, r, m);
        let dn = dense_g(&geo);
        let out = run_case(&geo, true, false);
        let ok = out.lb <= dn * (1.0 + 1e-9)
            && dn <= out.ub * (1.0 + 1e-9)
            && out.lb > 0.0
            && out.ub / out.lb - 1.0 <= 5e-3;
        t.rec(
            "C3",
            ok,
            format!(
                "d={} n={} r={} ml={} dense={:.9e} lb={:.9e} ub={:.9e}",
                d,
                n,
                r,
                mass_label(m),
                dn,
                out.lb,
                out.ub
            ),
        );
    }
    // C4
    for &m in [0.0f64, 1.0, 2.0, 4.0, 8.0].iter() {
        let geo = Geo::new(4, 2, 2, m);
        let dn = dense_g(&geo);
        let out = run_case(&geo, true, false);
        let ok = out.lb <= dn * (1.0 + 1e-9)
            && dn <= out.ub * (1.0 + 1e-9)
            && out.lb > 0.0
            && out.ub / out.lb - 1.0 <= 5e-3;
        t.rec(
            "C4",
            ok,
            format!(
                "d=4 n=2 r=2 ml={} dense={:.9e} lb={:.9e} ub={:.9e}",
                mass_label(m),
                dn,
                out.lb,
                out.ub
            ),
        );
    }
    // C5
    {
        let geo = Geo::new(4, 2, 2, 1000.0);
        let out = run_case(&geo, true, false);
        let ok = out.lb >= 1.0 - 1e-3 && out.ub <= 1.0 + 1e-8 && out.lb < 1.0 + 1e-8;
        t.rec(
            "C5",
            ok,
            format!(
                "d=4 n=2 r=2 ml=1000 lb={:.9e} ub={:.9e} (1-theta={:.3e})",
                out.lb,
                out.ub,
                1.0 - out.theta
            ),
        );
    }
    // C6
    {
        let geo = Geo::new(4, 2, 2, 2.0);
        let dn = dense_g(&geo);
        let out = run_case(&geo, false, false);
        let bw = out.bw;
        let mut band = vec![0.0f64; geo.nsite * (bw + 1)];
        let (pa, _, _) = geo.certify(0.998 * dn, &mut band, bw);
        let (pb, _, _) = geo.certify(1.002 * dn, &mut band, bw);
        t.rec(
            "C6",
            pa && !pb,
            format!(
                "d=4 n=2 r=2 ml=2 dense={:.9e} cert(0.998 g)={} cert(1.002 g)={}",
                dn, pa, pb
            ),
        );
    }
    println!("# checks passed {} failed {}", t.pass, t.fail);
    if t.fail == 0 {
        0
    } else {
        1
    }
}

// ------------------------------------------------------------ grid

fn run_grid(rmax: usize) {
    let masses = [0.0f64, 1.0, 2.0, 4.0, 8.0];
    println!("# D1 grid: d=4, n=2, h=1; r = 2..{}; ml in {{0,1,2,4,8}}", rmax);
    println!("# columns: r ml N bw lanczos_iters theta ub lb ub/lb-1 tests");
    let mut res: Vec<(usize, f64, CaseOut)> = Vec::new();
    for r in 2..=rmax {
        for &m in masses.iter() {
            let geo = Geo::new(4, 2, r, m);
            eprintln!("case r={} ml={} N={}", r, m, geo.nsite);
            let t0 = Instant::now();
            let out = run_case(&geo, true, true);
            let gap = if out.lb > 0.0 { out.ub / out.lb - 1.0 } else { f64::NAN };
            println!(
                "GRID r={} ml={} N={} bw={} iters={} theta={:.12e} ub={:.12e} lb={:.12e} ub/lb-1={:.3e} tests={} eps_w={:.3e} c'={:.3e}{}",
                r,
                mass_label(m),
                geo.nsite,
                out.bw,
                out.iters,
                out.theta,
                out.ub,
                out.lb,
                gap,
                out.ntests,
                geo.eps_w,
                out.cprime_last,
                match &out.skipped {
                    Some(s) => format!(" SKIP({})", s),
                    None => String::new(),
                }
            );
            eprintln!("  case time {:.1}s (rho={:.3e})", t0.elapsed().as_secs_f64(), geo.rho);
            res.push((r, m, out));
        }
    }
    println!("# separation window W(r, ml) = lb(r, ml) / ub(r, 0), and g(r,0) r^2 (ub)");
    let mut best_le4 = 0.0f64;
    let mut best_le4_at = (0usize, 0.0f64);
    let mut best_all = 0.0f64;
    let mut best_all_at = (0usize, 0.0f64);
    for r in 2..=rmax {
        let base = res.iter().find(|(rr, m, _)| *rr == r && *m == 0.0).unwrap();
        println!(
            "G0 r={} ub(g(r,0))={:.9e} g r^2 <= {:.4}",
            r,
            base.2.ub,
            base.2.ub * (r * r) as f64
        );
        for (rr, m, o) in res.iter() {
            if *rr != r || *m == 0.0 {
                continue;
            }
            let wv = o.lb / base.2.ub;
            println!(
                "W r={} ml={} lb={:.9e} ub0={:.9e} W={:.6}",
                r,
                mass_label(*m),
                o.lb,
                base.2.ub,
                wv
            );
            if *m <= 4.0 && wv > best_le4 {
                best_le4 = wv;
                best_le4_at = (r, *m);
            }
            if wv > best_all {
                best_all = wv;
                best_all_at = (r, *m);
            }
        }
    }
    println!(
        "# max W over ml <= 4: {:.6} at r={} ml={}",
        best_le4,
        best_le4_at.0,
        mass_label(best_le4_at.1)
    );
    println!(
        "# max W over ml <= 8: {:.6} at r={} ml={}",
        best_all,
        best_all_at.0,
        mass_label(best_all_at.1)
    );
    if best_le4 >= 1.5 {
        println!("DECISION registered rule (ml <= 4): W >= 1.5 reached; an optimized finite-size criterion at that r is not excluded by calibration; proceed to the paper task.");
    } else {
        println!("DECISION registered rule (ml <= 4): W < 1.5 for all r <= {} and ml <= 4; small-patch gates cannot separate the controls robustly; redirect (Q) to a multiscale argument.", rmax);
    }
    if (best_le4 >= 1.5) != (best_all >= 1.5) {
        println!("NOTE the verdict including ml = 8 differs from the registered verdict at ml <= 4.");
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 2 {
        eprintln!("usage: --checks | --grid [rmax] | --case d n r ml");
        std::process::exit(2);
    }
    match args[1].as_str() {
        "--checks" => {
            let code = run_checks();
            std::process::exit(code);
        }
        "--grid" => {
            let rmax = if args.len() > 2 { args[2].parse().unwrap() } else { 4 };
            run_grid(rmax);
        }
        "--dense" => {
            // Addendum 1 of the registration (check C8): dense reference against lb and ub.
            let d: usize = args[2].parse().unwrap();
            let n: usize = args[3].parse().unwrap();
            let r: usize = args[4].parse().unwrap();
            let m: f64 = args[5].parse().unwrap();
            let geo = Geo::new(d, n, r, m);
            let out = run_case(&geo, true, false);
            let t0 = Instant::now();
            let dn = dense_g(&geo);
            eprintln!("  dense reference time {:.1}s", t0.elapsed().as_secs_f64());
            let ok = out.lb <= dn * (1.0 + 1e-9)
                && dn <= out.ub * (1.0 + 1e-9)
                && out.lb > 0.0
                && out.ub / out.lb - 1.0 <= 5e-3;
            println!(
                "C8 {} d={} n={} r={} ml={} dense={:.9e} lb={:.9e} ub={:.9e}",
                if ok { "PASS" } else { "FAIL" },
                d,
                n,
                r,
                mass_label(m),
                dn,
                out.lb,
                out.ub
            );
        }
        "--case" => {
            let d: usize = args[2].parse().unwrap();
            let n: usize = args[3].parse().unwrap();
            let r: usize = args[4].parse().unwrap();
            let m: f64 = args[5].parse().unwrap();
            let geo = Geo::new(d, n, r, m);
            let out = run_case(&geo, true, true);
            println!(
                "CASE d={} n={} r={} ml={} N={} bw={} theta={:.12e} ub={:.12e} lb={:.12e}",
                d, n, r, m, geo.nsite, out.bw, out.theta, out.ub, out.lb
            );
        }
        _ => {
            eprintln!("unknown option");
            std::process::exit(2);
        }
    }
}
