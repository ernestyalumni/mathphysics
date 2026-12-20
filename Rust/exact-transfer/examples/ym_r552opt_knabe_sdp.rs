// YM-R552opt: the optimal squared-generator (Knabe-type) criterion on full cubes.
//
// Registration: docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R552opt/registration.md
// (committed before this file was written).
//
// For an interior test u put G_delta = sum_i <Q_i u, Q_{i+delta} u>, G_0 = D. Then
// ||A u||^2 = sum_delta G_delta. Valid constraints for every single test:
//   (K1) G-hat(k) = sum_delta G_delta cos(k.delta) >= 0 for every k,
//   (K2) G_delta >= 0 for ||delta||_inf >= 2,
//   (K3) T_r(G) - (g_r / r^d) 1 1^T is positive semidefinite on [r]^d (patch gate, Knabe form).
// lambda*(R, g) = inf G-hat(0) subject to G_0 = 1 and these constraints. This program computes
// lower bounds on lambda* by a cutting-plane LP over hyperoctahedrally symmetrized G, with far
// offsets outside the cube range lumped into Y >= 0 (a relaxation). Pass verdicts come from
// a posteriori verified dual certificates. Standard library only.
//
// Build:  rustc -O --edition 2021 -C codegen-units=1 ym_r552opt_knabe_sdp.rs
// Run:    nice -n 19 ./ym_r552opt_knabe_sdp [--checks | --main | --d2 | --all]

use std::collections::HashMap;
use std::f64::consts::PI;

// ---------------------------------------------------------------- classes and patches

struct Patch {
    r: usize,
    n: usize,
    pc: Vec<usize>,           // n*n class index of z'-z, usize::MAX on the diagonal
    basis: Vec<f64>,          // n*n orthogonal matrix, basis[z*n + col]
    sectors: Vec<Vec<usize>>, // columns of each reflection-parity sector
}

struct Setup {
    d: usize,
    rmax: usize,
    nc: usize,
    keys: Vec<Vec<usize>>,
    size: Vec<f64>,
    far: Vec<bool>,
    abs_terms: Vec<(Vec<usize>, usize, f64)>,
    patches: Vec<Option<Patch>>, // index r
}

fn tuples(d: usize, base: usize) -> Vec<Vec<usize>> {
    let mut out = Vec::new();
    let total = base.pow(d as u32);
    for mut t in 0..total {
        let mut v = vec![0usize; d];
        for k in 0..d {
            v[k] = t % base;
            t /= base;
        }
        out.push(v);
    }
    out
}

impl Setup {
    fn new(d: usize, rmax: usize, rs: &[usize]) -> Setup {
        let mut map: HashMap<Vec<usize>, usize> = HashMap::new();
        let mut keys = Vec::new();
        let mut size = Vec::new();
        let mut far = Vec::new();
        let mut abs_terms = Vec::new();
        for a in tuples(d, rmax) {
            if a.iter().all(|&x| x == 0) {
                continue;
            }
            let mut key = a.clone();
            key.sort();
            let idx = *map.entry(key.clone()).or_insert_with(|| {
                keys.push(key.clone());
                size.push(0.0);
                far.push(*key.iter().max().unwrap() >= 2);
                keys.len() - 1
            });
            let nnz = a.iter().filter(|&&x| x != 0).count();
            let mult = (1u64 << nnz) as f64;
            size[idx] += mult;
            abs_terms.push((a, idx, mult));
        }
        let nc = keys.len();
        let mut patches: Vec<Option<Patch>> = (0..=rmax).map(|_| None).collect();
        for &r in rs {
            assert!(r <= rmax);
            let sites = tuples(d, r);
            let n = sites.len();
            let mut pc = vec![usize::MAX; n * n];
            for (zi, z) in sites.iter().enumerate() {
                for (wi, w) in sites.iter().enumerate() {
                    if zi == wi {
                        continue;
                    }
                    let mut key: Vec<usize> =
                        (0..d).map(|k| if z[k] > w[k] { z[k] - w[k] } else { w[k] - z[k] }).collect();
                    key.sort();
                    pc[zi * n + wi] = map[&key];
                }
            }
            // one-dimensional reflection basis
            let mut b1: Vec<(Vec<f64>, usize)> = Vec::new(); // (vector, parity 0 even 1 odd)
            let s = 1.0 / 2f64.sqrt();
            for z in 0..r {
                let zr = r - 1 - z;
                if z < zr {
                    let mut e = vec![0.0; r];
                    e[z] = s;
                    e[zr] = s;
                    b1.push((e, 0));
                    let mut o = vec![0.0; r];
                    o[z] = s;
                    o[zr] = -s;
                    b1.push((o, 1));
                } else if z == zr {
                    let mut e = vec![0.0; r];
                    e[z] = 1.0;
                    b1.push((e, 0));
                }
            }
            let mut basis = vec![0.0; n * n];
            let mut sector_map: HashMap<Vec<usize>, Vec<usize>> = HashMap::new();
            let cols = tuples(d, r); // multi-index into b1
            for (ci, c) in cols.iter().enumerate() {
                let par: Vec<usize> = c.iter().map(|&j| b1[j].1).collect();
                sector_map.entry(par).or_default().push(ci);
                for (zi, z) in sites.iter().enumerate() {
                    let mut v = 1.0;
                    for k in 0..d {
                        v *= b1[c[k]].0[z[k]];
                    }
                    basis[zi * n + ci] = v;
                }
            }
            let mut sk: Vec<_> = sector_map.into_iter().collect();
            sk.sort();
            let sectors = sk.into_iter().map(|(_, v)| v).collect();
            patches[r] = Some(Patch { r, n, pc, basis, sectors });
        }
        Setup { d, rmax, nc, keys, size, far, abs_terms, patches }
    }

    fn class_of(&self, key: &[usize]) -> usize {
        let mut k = key.to_vec();
        k.sort();
        self.keys.iter().position(|x| *x == k).unwrap()
    }

    // G-hat restricted to in-range offsets (without Y)
    fn ghat(&self, x: &[f64], k: &[f64]) -> f64 {
        let mut ct = vec![vec![1.0; self.rmax]; self.d];
        for m in 0..self.d {
            for a in 0..self.rmax {
                ct[m][a] = (k[m] * a as f64).cos();
            }
        }
        let mut s = 1.0;
        for (a, c, mult) in &self.abs_terms {
            let mut p = *mult;
            for m in 0..self.d {
                p *= ct[m][a[m]];
            }
            s += x[*c] * p;
        }
        s
    }

    fn phi(&self, k: &[f64]) -> Vec<f64> {
        let mut out = vec![0.0; self.nc];
        for (a, c, mult) in &self.abs_terms {
            let mut p = *mult;
            for m in 0..self.d {
                p *= (k[m] * a[m] as f64).cos();
            }
            out[*c] += p;
        }
        out
    }
}

// ---------------------------------------------------------------- dense linear algebra

fn jacobi(a: &mut [f64], m: usize) -> (Vec<f64>, Vec<f64>) {
    let mut v = vec![0.0; m * m];
    for i in 0..m {
        v[i * m + i] = 1.0;
    }
    for _sweep in 0..100 {
        let mut off = 0.0;
        let mut dg = 0.0;
        for i in 0..m {
            for j in 0..m {
                if i != j {
                    off += a[i * m + j] * a[i * m + j];
                } else {
                    dg += a[i * m + j] * a[i * m + j];
                }
            }
        }
        if off < 1e-30 || off < 1e-28 * dg {
            break;
        }
        for p in 0..m {
            for q in (p + 1)..m {
                let apq = a[p * m + q];
                if apq.abs() < 1e-300 {
                    continue;
                }
                let theta = (a[q * m + q] - a[p * m + p]) / (2.0 * apq);
                let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
                let t = if theta == 0.0 { 1.0 } else { t };
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for k in 0..m {
                    let akp = a[k * m + p];
                    let akq = a[k * m + q];
                    a[k * m + p] = c * akp - s * akq;
                    a[k * m + q] = s * akp + c * akq;
                }
                for k in 0..m {
                    let apk = a[p * m + k];
                    let aqk = a[q * m + k];
                    a[p * m + k] = c * apk - s * aqk;
                    a[q * m + k] = s * apk + c * aqk;
                }
                for k in 0..m {
                    let vkp = v[k * m + p];
                    let vkq = v[k * m + q];
                    v[k * m + p] = c * vkp - s * vkq;
                    v[k * m + q] = s * vkp + c * vkq;
                }
            }
        }
    }
    let ev = (0..m).map(|i| a[i * m + i]).collect();
    (ev, v)
}

fn cholesky_solve(a: &[f64], n: usize, b: &[f64]) -> Option<Vec<f64>> {
    let mut l = vec![0.0; n * n];
    for i in 0..n {
        for j in 0..=i {
            let mut s = a[i * n + j];
            for k in 0..j {
                s -= l[i * n + k] * l[j * n + k];
            }
            if i == j {
                if s <= 0.0 {
                    return None;
                }
                l[i * n + i] = s.sqrt();
            } else {
                l[i * n + j] = s / l[j * n + j];
            }
        }
    }
    let mut y = b.to_vec();
    for i in 0..n {
        let mut s = y[i];
        for k in 0..i {
            s -= l[i * n + k] * y[k];
        }
        y[i] = s / l[i * n + i];
    }
    for i in (0..n).rev() {
        let mut s = y[i];
        for k in (i + 1)..n {
            s -= l[k * n + i] * y[k];
        }
        y[i] = s / l[i * n + i];
    }
    Some(y)
}

fn t_matrix(p: &Patch, x: &[f64]) -> Vec<f64> {
    let n = p.n;
    let mut t = vec![0.0; n * n];
    for i in 0..n {
        for j in 0..n {
            t[i * n + j] = if i == j { 1.0 } else { x[p.pc[i * n + j]] };
        }
    }
    t
}

// eigenpairs of T_r(x) - (g/n) 1 1^T, sector by sector; returns (eigenvalue, vector in site basis)
fn gate_eigs(p: &Patch, x: &[f64], g: f64) -> Vec<(f64, Vec<f64>)> {
    let n = p.n;
    let mut m = t_matrix(p, x);
    for v in m.iter_mut() {
        *v -= g / n as f64;
    }
    // S = B^T M B restricted to sectors, using the sparsity of the tensor reflection basis
    let nz: Vec<Vec<(usize, f64)>> = (0..n)
        .map(|c| (0..n).filter(|&z| p.basis[z * n + c] != 0.0).map(|z| (z, p.basis[z * n + c])).collect())
        .collect();
    let mut out = Vec::new();
    for sec in &p.sectors {
        let s = sec.len();
        let mut a = vec![0.0; s * s];
        for (ai, &ca) in sec.iter().enumerate() {
            for (bi, &cb) in sec.iter().enumerate() {
                let mut v = 0.0;
                for &(z, va) in &nz[ca] {
                    for &(z2, vb) in &nz[cb] {
                        v += va * m[z * n + z2] * vb;
                    }
                }
                a[ai * s + bi] = v;
            }
        }
        for i in 0..s {
            for j in 0..i {
                let avg = 0.5 * (a[i * s + j] + a[j * s + i]);
                a[i * s + j] = avg;
                a[j * s + i] = avg;
            }
        }
        let (ev, vec) = jacobi(&mut a, s);
        for e in 0..s {
            let mut w = vec![0.0; n];
            for (ai, &ca) in sec.iter().enumerate() {
                let coef = vec[ai * s + e];
                for &(z, va) in &nz[ca] {
                    w[z] += coef * va;
                }
            }
            out.push((ev[e], w));
        }
    }
    out
}

// ---------------------------------------------------------------- cuts

#[derive(Clone)]
struct Cut {
    gate: Option<usize>, // Some(r) for a gate cut, None for a positivity cut
    coef: Vec<f64>,      // over classes
    ycoef: f64,
    s1sq: f64, // gate: (sum w)^2 with |w| = 1
    rhs0: f64, // positivity: -1 ; gate: -sum w^2 = -1
    label: String,
    fixed_g: Option<f64>, // Some(0) for a positive-semidefinite Toeplitz cut, always active
}

fn gate_cut(s: &Setup, r: usize, w: &[f64]) -> Cut {
    let p = s.patches[r].as_ref().unwrap();
    let n = p.n;
    let nrm = w.iter().map(|v| v * v).sum::<f64>().sqrt();
    let w: Vec<f64> = w.iter().map(|v| v / nrm).collect();
    let mut coef = vec![0.0; s.nc];
    for i in 0..n {
        for j in 0..n {
            if i != j {
                coef[p.pc[i * n + j]] += w[i] * w[j];
            }
        }
    }
    let s1: f64 = w.iter().sum();
    Cut { gate: Some(r), coef, ycoef: 0.0, s1sq: s1 * s1, rhs0: -1.0, label: format!("gate r={}", r), fixed_g: None }
}

fn psd_cut(s: &Setup, r: usize, w: &[f64]) -> Cut {
    let mut c = gate_cut(s, r, w);
    c.fixed_g = Some(0.0);
    c.label = format!("psd T_{}", r);
    c
}

fn pos_cut(s: &Setup, k: &[f64]) -> Cut {
    Cut {
        gate: None,
        coef: s.phi(k),
        ycoef: 1.0,
        s1sq: 0.0,
        rhs0: -1.0,
        label: format!("pos k/pi={:?}", k.iter().map(|v| (v / PI * 1e4).round() / 1e4).collect::<Vec<_>>()),
        fixed_g: None,
    }
}

// row in x-space: coef . x + ycoef * Y >= rhs; None if the cut's gate is not in use
fn gate_rhs(s: &Setup, c: &Cut, gates: &[(usize, f64)]) -> Option<f64> {
    if let (Some(g0), Some(r)) = (c.fixed_g, c.gate) {
        let n = s.patches[r].as_ref().unwrap().n as f64;
        return Some(g0 / n * c.s1sq + c.rhs0);
    }
    match c.gate {
        Some(r) => {
            let g = gates.iter().find(|(rr, _)| *rr == r)?.1;
            let n = s.patches[r].as_ref().unwrap().n as f64;
            // weakened by 1e-12 (valid, conservative) so that rounding never makes x = 0 infeasible
            Some(g / n * c.s1sq + c.rhs0 - 1e-12)
        }
        None => Some(c.rhs0),
    }
}

// ---------------------------------------------------------------- LP (dual standard form)
// Primal: min c.y s.t. a_i . y >= beta_i, y >= 0, with c > 0.
// Dual:   max beta.mu s.t. sum mu_i a_i <= c, mu >= 0. Revised simplex from the slack basis.
// Returns (y, mu, value).
fn lp_solve(rows: &[(Vec<f64>, f64)], c: &[f64]) -> (Vec<f64>, Vec<f64>, f64) {
    let n = c.len();
    let m = rows.len();
    let col = |q: usize, j: usize| -> f64 {
        if q < m {
            rows[q].0[j]
        } else if q - m == j {
            1.0
        } else {
            0.0
        }
    };
    let cost = |q: usize| -> f64 { if q < m { rows[q].1 } else { 0.0 } };
    let mut basis: Vec<usize> = (m..m + n).collect();
    let mut binv = vec![0.0; n * n];
    for i in 0..n {
        binv[i * n + i] = 1.0;
    }
    let mut xb = c.to_vec();
    let mut last_obj = f64::NEG_INFINITY;
    let mut stall = 0usize;
    let mut since_refactor = 0usize;
    // columns with a tiny reduced cost and no positive pivot are skipped (numerical edge, not unboundedness)
    let mut skip: Vec<usize> = Vec::new();
    for _it in 0..200000 {
        // pi = c_B^T B^{-1}
        let mut pi = vec![0.0; n];
        for i in 0..n {
            let cb = cost(basis[i]);
            if cb != 0.0 {
                for j in 0..n {
                    pi[j] += cb * binv[i * n + j];
                }
            }
        }
        let bland = stall > 40;
        let mut enter = usize::MAX;
        let mut best = 1e-11;
        for q in 0..(m + n) {
            if basis.contains(&q) || skip.contains(&q) {
                continue;
            }
            let mut rc = cost(q);
            if q < m {
                for j in 0..n {
                    rc -= pi[j] * rows[q].0[j];
                }
            } else {
                rc -= pi[q - m];
            }
            if rc > best {
                enter = q;
                if bland {
                    break;
                }
                best = rc;
            }
        }
        if enter == usize::MAX {
            let mu: Vec<f64> = (0..m)
                .map(|q| match basis.iter().position(|&b| b == q) {
                    Some(i) => xb[i].max(0.0),
                    None => 0.0,
                })
                .collect();
            let val: f64 = (0..n).map(|i| cost(basis[i]) * xb[i]).sum();
            return (pi, mu, val);
        }
        let mut dvec = vec![0.0; n];
        for i in 0..n {
            let mut s = 0.0;
            for j in 0..n {
                s += binv[i * n + j] * col(enter, j);
            }
            dvec[i] = s;
        }
        let mut leave = usize::MAX;
        let mut ratio = f64::INFINITY;
        for i in 0..n {
            if dvec[i] > 1e-10 {
                let rt = xb[i].max(0.0) / dvec[i];
                if rt < ratio - 1e-14 || (rt <= ratio + 1e-14 && leave != usize::MAX && basis[i] < basis[leave]) {
                    ratio = rt;
                    leave = i;
                }
            }
        }
        if leave == usize::MAX {
            let mut rc = cost(enter);
            for j in 0..n {
                rc -= pi[j] * col(enter, j);
            }
            assert!(rc < 1e-7, "dual LP unbounded: primal infeasible (rc={:e})", rc);
            skip.push(enter);
            continue;
        }
        skip.clear();
        let piv = dvec[leave];
        for j in 0..n {
            binv[leave * n + j] /= piv;
        }
        let xl = xb[leave] / piv;
        for i in 0..n {
            if i != leave && dvec[i] != 0.0 {
                let f = dvec[i];
                for j in 0..n {
                    binv[i * n + j] -= f * binv[leave * n + j];
                }
                xb[i] -= f * xl;
            }
        }
        xb[leave] = xl;
        basis[leave] = enter;
        since_refactor += 1;
        if xb.iter().any(|v| !v.is_finite()) {
            panic!("LP: non-finite basic value");
        }
        if since_refactor >= 40 {
            since_refactor = 0;
            // refactor B^{-1} by Gauss-Jordan; keep the old inverse if a pivot is tiny
            let mut a = vec![0.0; n * 2 * n];
            let mut ok = true;
            for j in 0..n {
                for i in 0..n {
                    a[j * 2 * n + i] = col(basis[i], j);
                }
                a[j * 2 * n + n + j] = 1.0;
            }
            for k in 0..n {
                let mut pr = k;
                for i in k..n {
                    if a[i * 2 * n + k].abs() > a[pr * 2 * n + k].abs() {
                        pr = i;
                    }
                }
                for t in 0..2 * n {
                    a.swap(k * 2 * n + t, pr * 2 * n + t);
                }
                let pv = a[k * 2 * n + k];
                if pv.abs() < 1e-14 {
                    ok = false;
                    break;
                }
                for t in 0..2 * n {
                    a[k * 2 * n + t] /= pv;
                }
                for i in 0..n {
                    if i != k {
                        let f = a[i * 2 * n + k];
                        if f != 0.0 {
                            for t in 0..2 * n {
                                a[i * 2 * n + t] -= f * a[k * 2 * n + t];
                            }
                        }
                    }
                }
            }
            if ok {
                for i in 0..n {
                    for j in 0..n {
                        binv[i * n + j] = a[i * 2 * n + n + j];
                    }
                }
            }
            for i in 0..n {
                let mut s = 0.0;
                for j in 0..n {
                    s += binv[i * n + j] * c[j];
                }
                xb[i] = s;
            }
        }
        let obj: f64 = (0..n).map(|i| cost(basis[i]) * xb[i]).sum();
        if obj > last_obj + 1e-13 {
            stall = 0;
            last_obj = obj;
        } else {
            stall += 1;
        }
    }
    panic!("LP iteration limit");
}

// ---------------------------------------------------------------- the program K

struct Outcome {
    lam_lp: f64,
    lam_cert: f64,
    x: Vec<f64>,
    y: f64,
    maxviol: f64,
    rounds: usize,
    mu: Vec<f64>,
}

struct Opts {
    force_y0: bool,
    pair: Option<[f64; 4]>, // delta_s: G_e >= -delta_s for adjacent offsets with s nonzero coordinates
    psd_r: Option<usize>,   // add T_R(G) >= 0 cuts for this R (offsets within range)
    max_rounds: usize,
}

fn bounds(s: &Setup, force_y0: bool) -> (Vec<f64>, Vec<f64>) {
    bounds2(s, force_y0, None)
}

fn bounds2(s: &Setup, force_y0: bool, pair: Option<[f64; 4]>) -> (Vec<f64>, Vec<f64>) {
    let mut lo = Vec::new();
    let mut hi = Vec::new();
    for c in 0..s.nc {
        let mut l: f64 = if s.far[c] { 0.0 } else { -1.0 };
        if let Some(p) = pair {
            if !s.far[c] {
                let ones = s.keys[c].iter().filter(|&&v| v == 1).count();
                l = l.max(-p[ones - 1]);
            }
        }
        lo.push(l);
        hi.push(1.0);
    }
    lo.push(0.0);
    hi.push(if force_y0 { 0.0 } else { f64::INFINITY });
    (lo, hi)
}

fn build_rows(s: &Setup, pool: &[Cut], gates: &[(usize, f64)], lo: &[f64], hi: &[f64]) -> (Vec<(Vec<f64>, f64)>, Vec<usize>) {
    let nv = s.nc + 1;
    let mut rows = Vec::new();
    let mut src = Vec::new();
    for (ci, c) in pool.iter().enumerate() {
        let rhs = match gate_rhs(s, c, gates) {
            Some(v) => v,
            None => continue,
        };
        let mut a = c.coef.clone();
        a.push(c.ycoef);
        let mut beta = rhs;
        for j in 0..nv {
            beta -= a[j] * lo[j];
        }
        let sc = a.iter().fold(0.0f64, |m, v| m.max(v.abs())).max(1e-300);
        rows.push((a.iter().map(|v| v / sc).collect(), beta / sc));
        src.push(ci);
    }
    for j in 0..nv {
        if hi[j].is_finite() {
            let mut a = vec![0.0; nv];
            a[j] = -1.0;
            rows.push((a, -(hi[j] - lo[j])));
            src.push(usize::MAX - j);
        }
    }
    (rows, src)
}

fn costs(s: &Setup) -> Vec<f64> {
    let mut c = s.size.clone();
    c.push(1.0);
    c
}

// minimize G-hat_in over the fundamental domain; returns sorted list of (value, k)
fn ghat_minima(s: &Setup, x: &[f64], grid: usize, take: usize) -> Vec<(f64, Vec<f64>)> {
    let d = s.d;
    fn rec(d: usize, grid: usize, start: usize, cur: &mut Vec<usize>, out: &mut Vec<Vec<usize>>) {
        if cur.len() == d {
            out.push(cur.clone());
            return;
        }
        for j in start..=grid {
            cur.push(j);
            rec(d, grid, j, cur, out);
            cur.pop();
        }
    }
    let mut ids = Vec::new();
    rec(d, grid, 0, &mut Vec::new(), &mut ids);
    let mut pts: Vec<(f64, Vec<usize>)> = ids
        .into_iter()
        .map(|id| {
            let k: Vec<f64> = id.iter().map(|&j| PI * j as f64 / grid as f64).collect();
            (s.ghat(x, &k), id)
        })
        .collect();
    pts.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
    let mut out: Vec<(f64, Vec<f64>)> = Vec::new();
    for (_, id) in pts.iter().take(4 * take) {
        let mut k: Vec<f64> = id.iter().map(|&j| PI * j as f64 / grid as f64).collect();
        let mut f = s.ghat(x, &k);
        let mut h = PI / grid as f64;
        while h > 1e-10 {
            let mut improved = false;
            for m in 0..d {
                for sg in [-1.0, 1.0] {
                    let mut k2 = k.clone();
                    k2[m] = (k2[m] + sg * h).clamp(0.0, PI);
                    let f2 = s.ghat(x, &k2);
                    if f2 < f - 1e-16 {
                        k = k2;
                        f = f2;
                        improved = true;
                    }
                }
            }
            if !improved {
                h *= 0.5;
            }
        }
        let mut ks = k.clone();
        ks.sort_by(|a, b| a.partial_cmp(b).unwrap());
        if !out.iter().any(|(_, k0)| k0.iter().zip(&ks).all(|(a, b)| (a - b).abs() < 1e-6)) {
            out.push((f, ks));
        }
        if out.len() >= take {
            break;
        }
    }
    out
}

fn initial_pool(s: &Setup, rs: &[usize]) -> Vec<Cut> {
    let mut pool = Vec::new();
    // positivity at the corners {0, pi}^d (one representative per number of pi's)
    for j in 0..=s.d {
        let k: Vec<f64> = (0..s.d).map(|m| if m < j { PI } else { 0.0 }).collect();
        pool.push(pos_cut(s, &k));
    }
    for &r in rs {
        let p = s.patches[r].as_ref().unwrap();
        pool.push(gate_cut(s, r, &vec![1.0; p.n]));
        let th = PI / (r as f64 + 1.0);
        let sites = tuples(s.d, r);
        let w: Vec<f64> = sites.iter().map(|z| z.iter().map(|&a| ((a + 1) as f64 * th).sin()).product()).collect();
        pool.push(gate_cut(s, r, &w));
    }
    pool
}

fn solve_k(s: &Setup, gates: &[(usize, f64)], pool: &mut Vec<Cut>, force_y0: bool, max_rounds: usize) -> Outcome {
    solve_k2(s, gates, pool, &Opts { force_y0, pair: None, psd_r: None, max_rounds })
}

fn solve_k2(s: &Setup, gates: &[(usize, f64)], pool: &mut Vec<Cut>, opts: &Opts) -> Outcome {
    let force_y0 = opts.force_y0;
    let max_rounds = opts.max_rounds;
    let (lo, hi) = bounds2(s, force_y0, opts.pair);
    let c = costs(s);
    let nv = s.nc + 1;
    let mut rounds = 0;
    loop {
        rounds += 1;
        let (rows, src) = build_rows(s, pool, gates, &lo, &hi);
        let (yv, mu, _val) = lp_solve(&rows, &c);
        let x: Vec<f64> = (0..s.nc).map(|j| lo[j] + yv[j]).collect();
        let yy = lo[s.nc] + yv[s.nc];
        let lam_lp = 1.0 + (0..s.nc).map(|j| s.size[j] * x[j]).sum::<f64>() + yy;
        if x.iter().any(|v| !v.is_finite()) || !yy.is_finite() {
            panic!("non-finite LP solution");
        }
        // separation
        let mut maxviol: f64 = 0.0;
        let mut newcuts = Vec::new();
        if let Some(rp) = opts.psd_r {
            let p = s.patches[rp].as_ref().unwrap();
            let mut eigs = gate_eigs(p, &x, 0.0);
            eigs.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
            for (e, w) in eigs.iter().take(6) {
                if *e < -1e-10 {
                    newcuts.push(psd_cut(s, rp, w));
                }
                maxviol = maxviol.max(-*e);
            }
        }
        for &(r, g) in gates {
            let p = s.patches[r].as_ref().unwrap();
            let mut eigs = gate_eigs(p, &x, g);
            eigs.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
            for (e, w) in eigs.iter().take(6) {
                if *e < -1e-10 {
                    newcuts.push(gate_cut(s, r, w));
                }
                maxviol = maxviol.max(-*e);
            }
        }
        let grid = match s.d { 1 => 400, 2 => 120, _ => 28 };
        let mins = ghat_minima(s, &x, grid, 4);
        for (f, k) in &mins {
            let v = f + yy;
            maxviol = maxviol.max(-v);
            if v < -1e-10 {
                newcuts.push(pos_cut(s, k));
            }
        }
        if maxviol <= 1e-9 || rounds >= max_rounds || newcuts.is_empty() {
            // certificate: mu over rows; verify a posteriori
            let mut mu_pool = vec![0.0; pool.len()];
            let mut srow = vec![0.0; nv];
            let mut beta_mu = 0.0;
            let mut ksum = 0.0;
            for (ri, (a, b)) in rows.iter().enumerate() {
                let _ = a;
                if src[ri] < pool.len() && pool[src[ri]].gate.is_none() {
                    // scale factor of this row: ycoef was 1 before scaling
                    let sc = rows[ri].0[nv - 1];
                    ksum += mu[ri] * sc;
                }
                let _ = b;
            }
            let kscale = if !force_y0 && ksum > 1.0 { 1.0 / ksum } else { 1.0 };
            for (ri, (a, b)) in rows.iter().enumerate() {
                let mut m = mu[ri];
                if src[ri] < pool.len() && pool[src[ri]].gate.is_none() {
                    m *= kscale;
                }
                if src[ri] < pool.len() {
                    mu_pool[src[ri]] = m;
                }
                beta_mu += m * b;
                for j in 0..nv {
                    srow[j] += m * a[j];
                }
            }
            let mut lam_cert = (0..nv).map(|j| c[j] * lo[j]).sum::<f64>() + 1.0 + beta_mu;
            for j in 0..nv {
                let rho = c[j] - srow[j];
                if rho < 0.0 {
                    if hi[j].is_finite() {
                        lam_cert += rho * (hi[j] - lo[j]);
                    } else {
                        lam_cert = f64::NEG_INFINITY;
                    }
                }
            }
            return Outcome { lam_lp, lam_cert, x, y: yy, maxviol, rounds, mu: mu_pool };
        }
        pool.extend(newcuts);
    }
}

fn g_adv(s: &Setup, r: usize, x: &[f64]) -> f64 {
    let p = s.patches[r].as_ref().unwrap();
    let t = t_matrix(p, x);
    let ones = vec![1.0; p.n];
    match cholesky_solve(&t, p.n, &ones) {
        Some(v) => p.n as f64 / v.iter().sum::<f64>(),
        None => f64::NAN,
    }
}

fn threshold(s: &Setup, r: usize, pool: &mut Vec<Cut>, lo0: f64, hi0: f64) -> (f64, f64, Outcome) {
    let (mut lo, mut hi) = (lo0, hi0);
    let top = solve_k(s, &[(r, hi0)], pool, false, 400);
    if top.lam_lp <= 1e-8 {
        println!("    no pass at g={:.4}: threshold not below it (lambda_lp={:.2e})", hi0, top.lam_lp);
        return (hi0, hi0, top);
    }
    let mut last = None;
    while hi - lo > 1e-4 {
        let g = 0.5 * (lo + hi);
        let o = solve_k(s, &[(r, g)], pool, false, 400);
        if o.lam_lp > 1e-8 {
            hi = g;
        } else {
            lo = g;
            last = Some(o);
        }
    }
    let o = match last {
        Some(o) => o,
        None => solve_k(s, &[(r, lo)], pool, false, 400),
    };
    (lo, hi, o)
}

// ---------------------------------------------------------------- checks

fn ck1() -> bool {
    // min y1 + y2 s.t. y1 + 2 y2 >= 2, 3 y1 + y2 >= 3, y >= 0 ; optimum at (0.8, 0.6), value 1.4
    let rows = vec![(vec![1.0, 2.0], 2.0), (vec![3.0, 1.0], 3.0)];
    let (y, _mu, val) = lp_solve(&rows, &[1.0, 1.0]);
    let ok = (val - 1.4).abs() < 1e-12 && (y[0] - 0.8).abs() < 1e-12 && (y[1] - 0.6).abs() < 1e-12;
    println!("CK1 LP known optimum: value={:.15} y=({:.15},{:.15}) {}", val, y[0], y[1], if ok { "PASS" } else { "FAIL" });
    ok
}

fn kappa1(r: usize) -> (f64, f64) {
    let th = PI / (r as f64 + 1.0);
    let c = th.cos();
    let ct = 1.0 / (th / 2.0).tan();
    (2.0 * ct * ct / (r as f64 * (r as f64 + 1.0)), c)
}

fn run_checks() -> bool {
    let mut all = ck1();
    // CK2, CK3 in d = 1
    for r in 2..=6 {
        let s = Setup::new(1, r, &[r]);
        let mut pool = initial_pool(&s, &[r]);
        let (lo, hi, o) = threshold(&s, r, &mut pool, 0.0, 1.0);
        let lower = 6.0 / ((r as f64 + 1.0) * (r as f64 + 2.0));
        let (k1, c) = kappa1(r);
        let upper = (1.0 - c) / k1;
        let ok = lo >= lower - 2e-4 && hi <= upper + 2e-4;
        println!(
            "CK2 d=1 r={} threshold in [{:.5},{:.5}] bracket [{:.5},{:.5}] maxviol={:.1e} {}",
            r, lo, hi, lower, upper, o.maxviol, if ok { "PASS" } else { "FAIL" }
        );
        all &= ok;
    }
    {
        let r = 4;
        let s = Setup::new(1, r, &[r]);
        let mut pool = initial_pool(&s, &[r]);
        let (k1, c) = kappa1(r);
        for g in [0.3, 0.5, 0.8, 1.0] {
            let o = solve_k(&s, &[(r, g)], &mut pool, false, 400);
            let sine = (g * k1 - (1.0 - c)) / c;
            let ok = o.lam_lp >= sine - 1e-9 && o.lam_cert >= sine - 1e-9;
            println!(
                "CK3 d=1 r=4 g={:.2} lambda_lp={:.9} lambda_cert={:.9} sine={:.9} {}",
                g, o.lam_lp, o.lam_cert, sine, if ok { "PASS" } else { "FAIL" }
            );
            all &= ok;
        }
    }
    // CK4 diagonal adversary in d = 4
    {
        let s = Setup::new(4, 4, &[2, 3, 4]);
        let mut x = vec![0.0; s.nc];
        x[s.class_of(&[1, 1, 1, 1])] = -1.0 / 16.0;
        let a2 = g_adv(&s, 2, &x);
        let a3 = g_adv(&s, 3, &x);
        let a4 = g_adv(&s, 4, &x);
        let ghat0 = s.ghat(&x, &[0.0; 4]);
        let mins = ghat_minima(&s, &x, 28, 1);
        let ok = (a2 - 15.0 / 16.0).abs() < 1e-12 && ghat0.abs() < 1e-15 && mins[0].0 > -1e-12 && (0.62..=0.65).contains(&a4);
        println!(
            "CK4 d=4 diagonal adversary: Ghat(0)={:.1e} min Ghat={:.3e} g_adv(2)={:.15} g_adv(3)={:.6} g_adv(4)={:.6} {}",
            ghat0, mins[0].0, a2, a3, a4, if ok { "PASS" } else { "FAIL" }
        );
        all &= ok;
    }
    println!("CHECKS {}", if all { "ALL PASS" } else { "SOME FAIL" });
    all
}

// ---------------------------------------------------------------- main computation

fn describe(s: &Setup, o: &Outcome, pool: &[Cut]) {
    let mut parts = Vec::new();
    for c in 0..s.nc {
        if o.x[c].abs() > 1e-9 {
            parts.push(format!("{:?}:{:.6}", s.keys[c], o.x[c]));
        }
    }
    println!("    adversary G (class: value) {} Y={:.3e}", parts.join(" "), o.y);
    let mut act: Vec<(f64, &Cut)> = o.mu.iter().zip(pool.iter()).filter(|(m, _)| **m > 1e-10).map(|(m, c)| (*m, c)).collect();
    act.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap());
    println!("    certificate: {} active cuts", act.len());
    for (m, c) in act.iter().take(12) {
        println!("      mu={:.6e} {}", m, c.label);
    }
}

fn run_main() {
    // M1: single-cube thresholds, d = 4
    let s = Setup::new(4, 4, &[2, 3, 4]);
    println!("# classes d=4 rmax=4: {}", s.nc);
    let mut pool_all = initial_pool(&s, &[2, 3, 4]);
    for r in [2usize, 3, 4] {
        let mut pool = initial_pool(&s, &[r]);
        let (lo, hi, o) = threshold(&s, r, &mut pool, 0.0, 1.0);
        println!("M1 d=4 single r={} threshold t* in [{:.5},{:.5}] (adversary at lo: lambda_lp={:.2e} maxviol={:.1e} rounds={})", r, lo, hi, o.lam_lp, o.maxviol, o.rounds);
        describe(&s, &o, &pool);
        let oy = solve_k(&s, &[(r, lo)], &mut pool, true, 400);
        println!("    with Y forced to 0 at g={:.5}: lambda_lp={:.3e} maxviol={:.1e}", lo, oy.lam_lp, oy.maxviol);
        let g_hi = (hi + 2e-3).min(1.0);
        let oc = solve_k(&s, &[(r, g_hi)], &mut pool, false, 400);
        println!("    at g={:.5}: lambda_lp={:.6e} lambda_cert={:.6e}", g_hi, oc.lam_lp, oc.lam_cert);
        describe(&s, &oc, &pool);
        let o1 = solve_k(&s, &[(r, 1.0)], &mut pool, false, 400);
        println!("    at g=1: lambda_lp={:.6e} lambda_cert={:.6e}", o1.lam_lp, o1.lam_cert);
        pool_all.extend(pool.into_iter());
    }
    // M2: D1 table
    let mls = [0, 1, 2, 4, 8];
    let lb: [[f64; 5]; 3] = [
        [7.097944978080e-1, 7.627246870378e-1, 8.534426981358e-1, 9.515051177124e-1, 9.911154570126e-1],
        [5.168891910583e-1, 6.227107380846e-1, 7.879615439452e-1, 9.350076560559e-1, 9.880983725754e-1],
        [3.770889446308e-1, 5.247377601329e-1, 7.493555274613e-1, 9.274343098539e-1, 9.866577764930e-1],
    ];
    let ub: [[f64; 5]; 3] = [
        [7.105050028108e-1, 7.634881752130e-1, 8.542969951309e-1, 9.524575752877e-1, 9.921075645772e-1],
        [5.174065976559e-1, 6.233340721568e-1, 7.887502942394e-1, 9.359435996555e-1, 9.890874600354e-1],
        [3.774664110418e-1, 5.252630231561e-1, 7.501056330944e-1, 9.283626725264e-1, 9.876454219149e-1],
    ];
    let sets: Vec<Vec<usize>> = vec![vec![2], vec![3], vec![4], vec![2, 3, 4]];
    for (mi, ml) in mls.iter().enumerate() {
        for set in &sets {
            let gl: Vec<(usize, f64)> = set.iter().map(|&r| (r, lb[r - 2][mi])).collect();
            let gu: Vec<(usize, f64)> = set.iter().map(|&r| (r, ub[r - 2][mi])).collect();
            let ol = solve_k(&s, &gl, &mut pool_all, false, 400);
            let ou = solve_k(&s, &gu, &mut pool_all, false, 400);
            let verdict = if ol.lam_cert > 1e-6 {
                "PASS"
            } else if ou.lam_lp <= 1e-9 {
                "FAIL"
            } else {
                "UNDECIDED"
            };
            println!(
                "M2 ml={} set={:?} lb: lambda_lp={:.6e} lambda_cert={:.6e} | ub: lambda_lp={:.3e} maxviol={:.1e} Y={:.2e} | {}",
                ml, set, ol.lam_lp, ol.lam_cert, ou.lam_lp, ou.maxviol, ou.y, verdict
            );
        }
    }
}

fn run_d2() {
    let s = Setup::new(2, 4, &[2, 3, 4]);
    for r in [2usize, 3, 4] {
        let mut pool = initial_pool(&s, &[r]);
        let (lo, hi, o) = threshold(&s, r, &mut pool, 0.0, 1.0);
        println!("M3 d=2 single r={} threshold t* in [{:.5},{:.5}] maxviol={:.1e}", r, lo, hi, o.maxviol);
    }
}

// ---------------------------------------------------------------- addendum 1

// sine-basis gate value for a multilinear G-hat (adjacent offsets only), d = 4:
// T_r is diagonal in the tensor sine basis with eigenvalues G-hat(pi j/(r+1)).
fn sine_modes(r: usize) -> Vec<([f64; 4], f64)> {
    let rp = r as f64 + 1.0;
    let a: Vec<f64> = (1..=r)
        .map(|j| (2.0 / rp).sqrt() * (1..=r).map(|z| (PI * (j * z) as f64 / rp).sin()).sum::<f64>())
        .collect();
    let odd: Vec<usize> = (1..=r).filter(|j| j % 2 == 1).collect();
    let mut out = Vec::new();
    // multisets of odd j's with multiplicity
    let m = odd.len();
    for i0 in 0..m {
        for i1 in i0..m {
            for i2 in i1..m {
                for i3 in i2..m {
                    let idx = [i0, i1, i2, i3];
                    let mut perm = 24.0;
                    let mut cnt = HashMap::new();
                    for &i in &idx {
                        *cnt.entry(i).or_insert(0usize) += 1;
                    }
                    for (_, &c) in &cnt {
                        perm /= (1..=c).product::<usize>() as f64;
                    }
                    let mut w = perm;
                    let mut cs = [0.0; 4];
                    for (t, &i) in idx.iter().enumerate() {
                        let j = odd[i];
                        w *= a[j - 1] * a[j - 1];
                        cs[t] = (PI * j as f64 / rp).cos();
                    }
                    out.push((cs, w));
                }
            }
        }
    }
    out
}

fn corner_orbits(c: &[f64; 4]) -> [f64; 4] {
    // E_j / C(4, j), j = 1..4, with E_j = sum_{|S| = j} prod_S (1 - c) prod_{S^c} (1 + c)
    let mut poly = [1.0, 0.0, 0.0, 0.0, 0.0];
    for &cm in c.iter() {
        let mut nw = [0.0; 5];
        for t in 0..5 {
            nw[t] += poly[t] * (1.0 + cm);
            if t + 1 < 5 {
                nw[t + 1] += poly[t] * (1.0 - cm);
            }
        }
        poly = nw;
    }
    let binom = [4.0, 6.0, 4.0, 1.0];
    [poly[1] / binom[0], poly[2] / binom[1], poly[3] / binom[2], poly[4] / binom[3]]
}

fn sine_gate(r: usize, modes: &[([f64; 4], f64)], f: &dyn Fn(&[f64; 4]) -> f64) -> f64 {
    let mut s = 0.0;
    for (c, w) in modes {
        s += w / f(c);
    }
    (r as f64).powi(4) / s
}

fn ghat_axis(c: &[f64; 4]) -> f64 {
    corner_orbits(c)[0]
}

fn ghat_diag(c: &[f64; 4]) -> f64 {
    1.0 - c[0] * c[1] * c[2] * c[3]
}

fn multilinear_floor(r: usize) -> (f64, [f64; 4]) {
    let modes = sine_modes(r);
    let pre: Vec<([f64; 4], f64)> = modes.iter().map(|(c, w)| (corner_orbits(c), *w)).collect();
    let rr = (r as f64).powi(4);
    let val = |p: &[f64; 4]| -> f64 {
        let mut s = 0.0;
        for (e, w) in &pre {
            let gh = p[0] * e[0] + p[1] * e[1] + p[2] * e[2] + p[3] * e[3];
            s += w / gh;
        }
        rr / s
    };
    let steps = 40;
    let mut best = (f64::NEG_INFINITY, [0.25; 4]);
    for a in 0..=steps {
        for b in 0..=(steps - a) {
            for c in 0..=(steps - a - b) {
                let dd = steps - a - b - c;
                let p = [a as f64 / steps as f64, b as f64 / steps as f64, c as f64 / steps as f64, dd as f64 / steps as f64];
                if p[0] + p[1] + p[2] == 0.0 && p[3] == 0.0 {
                    continue;
                }
                let v = val(&p);
                if v > best.0 {
                    best = (v, p);
                }
            }
        }
    }
    let mut h = 1.0 / steps as f64;
    while h > 1e-12 {
        let mut improved = false;
        for i in 0..4 {
            for j in 0..4 {
                if i == j {
                    continue;
                }
                let mut p = best.1;
                let t = h.min(p[j]);
                if t <= 0.0 {
                    continue;
                }
                p[i] += t;
                p[j] -= t;
                let v = val(&p);
                if v > best.0 + 1e-15 {
                    best = (v, p);
                    improved = true;
                }
            }
        }
        if !improved {
            h *= 0.5;
        }
    }
    best
}

fn run_a1_a2() {
    let s = Setup::new(4, 4, &[2, 3, 4]);
    let mut xa = vec![0.0; s.nc];
    xa[s.class_of(&[0, 0, 0, 1])] = 0.25;
    xa[s.class_of(&[0, 1, 1, 1])] = -1.0 / 16.0;
    xa[s.class_of(&[1, 1, 1, 1])] = -1.0 / 16.0;
    // positivity: multilinear in cos k, so the 16 corners decide; also a grid
    let mut cmin = f64::INFINITY;
    for v in 0..16u32 {
        let k: Vec<f64> = (0..4).map(|m| if v >> m & 1 == 1 { PI } else { 0.0 }).collect();
        cmin = cmin.min(s.ghat(&xa, &k));
    }
    let gm = ghat_minima(&s, &xa, 28, 1);
    println!(
        "A1 axis adversary: Ghat(0)={:.1e} corner min={:.3e} grid+refine min={:.3e} total offset sum={:.1e}",
        s.ghat(&xa, &[0.0; 4]),
        cmin,
        gm[0].0,
        1.0 + (0..s.nc).map(|j| s.size[j] * xa[j]).sum::<f64>()
    );
    for r in [2usize, 3, 4] {
        let dense = g_adv(&s, r, &xa);
        let sine = sine_gate(r, &sine_modes(r), &ghat_axis);
        println!("A1 axis r={} gate value dense={:.12} sine={:.12} diff={:.1e}", r, dense, sine, (dense - sine).abs());
    }
    let mut first_axis = 0;
    let mut first_diag = 0;
    let mut first_floor = 0;
    for r in 2..=40usize {
        let modes = sine_modes(r);
        let ga = sine_gate(r, &modes, &ghat_axis);
        let gd = sine_gate(r, &modes, &ghat_diag);
        let (fl, p) = multilinear_floor(r);
        if ga < 1.0 && first_axis == 0 {
            first_axis = r;
        }
        if gd < 1.0 && first_diag == 0 {
            first_diag = r;
        }
        if fl < 1.0 && first_floor == 0 {
            first_floor = r;
        }
        let th = PI / (r as f64 + 1.0);
        let c = th.cos();
        let ct = 1.0 / (th / 2.0).tan();
        let kap = (2.0 * ct * ct / (r as f64 * (r as f64 + 1.0))).powi(4);
        let b = 1.0 - c.powi(3) + 8.0 * (c - c.powi(3)) + 24.0 * (c * c - c.powi(3)) + 16.0 * (c.powi(3) - c.powi(4));
        println!(
            "A2 r={:2} axis={:.6} diag={:.6} floor f_r={:.6} at p=({:.4},{:.4},{:.4},{:.4}) R552bg B/kappa={:.6} r^2 f_r={:.4}",
            r, ga, gd, fl, p[0], p[1], p[2], p[3], b / kap, (r * r) as f64 * fl
        );
    }
    println!("A2 first r with value < 1: axis {} diag {} floor {}", first_axis, first_diag, first_floor);
}

// independent dense Gaussian gate (A3): blocks V_i = 2 i + [0,3)^4, Q = L + (ml/2)^2, Dirichlet
fn jacobi_min(a: &mut [f64], m: usize) -> f64 {
    for _sweep in 0..80 {
        let mut off = 0.0;
        let mut dg = 0.0;
        for i in 0..m {
            for j in 0..m {
                if i != j {
                    off += a[i * m + j] * a[i * m + j];
                } else {
                    dg += a[i * m + j] * a[i * m + j];
                }
            }
        }
        if off < 1e-26 * dg {
            break;
        }
        for p in 0..m {
            for q in (p + 1)..m {
                let apq = a[p * m + q];
                if apq.abs() < 1e-300 {
                    continue;
                }
                let theta = (a[q * m + q] - a[p * m + p]) / (2.0 * apq);
                let t = if theta == 0.0 { 1.0 } else { theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt()) };
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for k in 0..m {
                    let akp = a[k * m + p];
                    let akq = a[k * m + q];
                    a[k * m + p] = c * akp - s * akq;
                    a[k * m + q] = s * akp + c * akq;
                }
                for k in 0..m {
                    let apk = a[p * m + k];
                    let aqk = a[q * m + k];
                    a[p * m + k] = c * apk - s * aqk;
                    a[q * m + k] = s * apk + c * aqk;
                }
            }
        }
    }
    (0..m).map(|i| a[i * m + i]).fold(f64::INFINITY, f64::min)
}

fn chol_lower(a: &[f64], n: usize) -> Vec<f64> {
    let mut l = vec![0.0; n * n];
    for i in 0..n {
        for j in 0..=i {
            let mut s = a[i * n + j];
            for k in 0..j {
                s -= l[i * n + k] * l[j * n + k];
            }
            if i == j {
                assert!(s > 0.0, "Cholesky failed");
                l[i * n + i] = s.sqrt();
            } else {
                l[i * n + j] = s / l[j * n + j];
            }
        }
    }
    l
}

fn gauss_gate(blocks: &[[i64; 4]], ml: f64) -> f64 {
    let mut idx: HashMap<[i64; 4], usize> = HashMap::new();
    let mut sites: Vec<[i64; 4]> = Vec::new();
    let mut members: Vec<Vec<usize>> = Vec::new();
    for b in blocks {
        let mut mem = Vec::new();
        for t in 0..81usize {
            let off = [(t % 3) as i64, (t / 3 % 3) as i64, (t / 9 % 3) as i64, (t / 27) as i64];
            let x = [2 * b[0] + off[0], 2 * b[1] + off[1], 2 * b[2] + off[2], 2 * b[3] + off[3]];
            let id = *idx.entry(x).or_insert_with(|| {
                sites.push(x);
                sites.len() - 1
            });
            mem.push(id);
        }
        members.push(mem);
    }
    let n = sites.len();
    let mut q = vec![0.0; n * n];
    let m2 = (ml / 2.0) * (ml / 2.0);
    for (i, x) in sites.iter().enumerate() {
        q[i * n + i] = 8.0 + m2;
        for mu in 0..4 {
            for sg in [-1i64, 1] {
                let mut y = *x;
                y[mu] += sg;
                if let Some(&j) = idx.get(&y) {
                    q[i * n + j] = -1.0;
                }
            }
        }
    }
    let mut b = vec![0.0; n * n];
    for mem in &members {
        let k = mem.len();
        let mut qb = vec![0.0; k * k];
        for (a, &ia) in mem.iter().enumerate() {
            for (c, &ic) in mem.iter().enumerate() {
                qb[a * k + c] = q[ia * n + ic];
            }
        }
        // inverse by solving for unit vectors
        for c in 0..k {
            let mut e = vec![0.0; k];
            e[c] = 1.0;
            let col = cholesky_solve(&qb, k, &e).expect("block Cholesky");
            for a in 0..k {
                b[mem[a] * n + mem[c]] += col[a];
            }
        }
    }
    let l = chol_lower(&q, n);
    // M = L^T B L
    let mut bl = vec![0.0; n * n];
    for i in 0..n {
        for k in 0..n {
            let bik = b[i * n + k];
            if bik == 0.0 {
                continue;
            }
            for j in 0..=k {
                bl[i * n + j] += bik * l[k * n + j];
            }
        }
    }
    let mut mm = vec![0.0; n * n];
    for i in 0..n {
        for k in i..n {
            let lki = l[k * n + i];
            if lki == 0.0 {
                continue;
            }
            for j in 0..n {
                mm[i * n + j] += lki * bl[k * n + j];
            }
        }
    }
    for i in 0..n {
        for j in 0..i {
            let v = 0.5 * (mm[i * n + j] + mm[j * n + i]);
            mm[i * n + j] = v;
            mm[j * n + i] = v;
        }
    }
    jacobi_min(&mut mm, n)
}

fn run_a3_a4() {
    let mls = [0.0, 1.0, 2.0, 4.0, 8.0];
    let lb: [[f64; 5]; 3] = [
        [7.097944978080e-1, 7.627246870378e-1, 8.534426981358e-1, 9.515051177124e-1, 9.911154570126e-1],
        [5.168891910583e-1, 6.227107380846e-1, 7.879615439452e-1, 9.350076560559e-1, 9.880983725754e-1],
        [3.770889446308e-1, 5.247377601329e-1, 7.493555274613e-1, 9.274343098539e-1, 9.866577764930e-1],
    ];
    let ub: [[f64; 5]; 3] = [
        [7.105050028108e-1, 7.634881752130e-1, 8.542969951309e-1, 9.524575752877e-1, 9.921075645772e-1],
        [5.174065976559e-1, 6.233340721568e-1, 7.887502942394e-1, 9.359435996555e-1, 9.890874600354e-1],
        [3.774664110418e-1, 5.252630231561e-1, 7.501056330944e-1, 9.283626725264e-1, 9.876454219149e-1],
    ];
    let cube2: Vec<[i64; 4]> = (0..16).map(|v| [v & 1, v >> 1 & 1, v >> 2 & 1, v >> 3 & 1]).collect();
    let es: [[i64; 4]; 4] = [[1, 0, 0, 0], [1, 1, 0, 0], [1, 1, 1, 0], [1, 1, 1, 1]];
    let s = Setup::new(4, 4, &[2, 3, 4]);
    let mut pool = initial_pool(&s, &[2, 3, 4]);
    for (mi, &ml) in mls.iter().enumerate() {
        let g2 = gauss_gate(&cube2, ml);
        let inb = g2 >= lb[0][mi] && g2 <= ub[0][mi];
        println!("A3 ml={} r=2 cube dense={:.10} D1 [lb,ub]=[{:.10},{:.10}] {}", ml, g2, lb[0][mi], ub[0][mi], if inb { "IN" } else { "OUT" });
        let mut delta = [0.0; 4];
        for (si, e) in es.iter().enumerate() {
            let gp = gauss_gate(&[[0, 0, 0, 0], *e], ml);
            delta[si] = 1.0 - gp;
        }
        let closed = 1.0 - (8.0 * delta[0] + 24.0 * delta[1] + 32.0 * delta[2] + 16.0 * delta[3]);
        println!(
            "A3 ml={} two-block delta_s (s=1..4) = {:.6e} {:.6e} {:.6e} {:.6e}; closed form 1 - sum N_s delta_s = {:.6}",
            ml, delta[0], delta[1], delta[2], delta[3], closed
        );
        let pl = [delta[0] + 1e-9, delta[1] + 1e-9, delta[2] + 1e-9, delta[3] + 1e-9];
        let pu = [delta[0] - 1e-9, delta[1] - 1e-9, delta[2] - 1e-9, delta[3] - 1e-9];
        let gl: Vec<(usize, f64)> = (2..=4).map(|r| (r, lb[r - 2][mi])).collect();
        let gu: Vec<(usize, f64)> = (2..=4).map(|r| (r, ub[r - 2][mi])).collect();
        let ol = solve_k2(&s, &gl, &mut pool, &Opts { force_y0: false, pair: Some(pl), psd_r: Some(4), max_rounds: 400 });
        let ou = solve_k2(&s, &gu, &mut pool, &Opts { force_y0: false, pair: Some(pu), psd_r: Some(4), max_rounds: 400 });
        let op = solve_k2(&s, &[], &mut pool, &Opts { force_y0: false, pair: Some(pl), psd_r: Some(4), max_rounds: 400 });
        let verdict = if ol.lam_cert > 1e-6 { "PASS" } else if ou.lam_lp <= 1e-9 { "FAIL" } else { "UNDECIDED" };
        println!(
            "A4 ml={} cubes{{2,3,4}}+pairs: lb lambda_lp={:.6e} lambda_cert={:.6e} | ub lambda_lp={:.3e} maxviol={:.1e} | pairs only lambda_lp={:.6e} cert={:.6e} | {}",
            ml, ol.lam_lp, ol.lam_cert, ou.lam_lp, ou.maxviol, op.lam_lp, op.lam_cert, verdict
        );
        if ol.lam_cert > 1e-6 {
            describe(&s, &ol, &pool);
        } else {
            describe(&s, &ou, &pool);
        }
    }
}

fn threshold2(s: &Setup, r: usize, pool: &mut Vec<Cut>, psd: usize) -> (f64, f64, f64) {
    let opts = Opts { force_y0: false, pair: None, psd_r: Some(psd), max_rounds: 300 };
    let top = solve_k2(s, &[(r, 1.0)], pool, &opts);
    if top.lam_lp <= 1e-8 {
        return (1.0, 1.0, top.lam_lp);
    }
    let (mut lo, mut hi) = (0.0, 1.0);
    while hi - lo > 1e-4 {
        let g = 0.5 * (lo + hi);
        let o = solve_k2(s, &[(r, g)], pool, &opts);
        if o.lam_lp > 1e-8 {
            hi = g;
        } else {
            lo = g;
        }
    }
    (lo, hi, top.lam_lp)
}

fn run_a5() {
    let s = Setup::new(4, 6, &[4, 5, 6]);
    println!("# classes d=4 rmax=6: {}", s.nc);
    for r in [4usize, 5, 6] {
        let mut pool = initial_pool(&s, &[r]);
        let (lo, hi, l1) = threshold2(&s, r, &mut pool, 6);
        let (fl, _) = multilinear_floor(r);
        println!("A5 d=4 rmax=6 single r={} threshold in [{:.5},{:.5}] lambda_lp(g=1)={:.6e} floor f_r={:.6}", r, lo, hi, l1, fl);
    }
}

// A6 (post-registration diagnostic, written after the A4 output): the closed-form certificate
// ||Au||^2 = (32/21) S_unif + (1/7) S_stag - (2/3) D + sum_{delta != 0} rho_delta G_delta with
// S_unif = sum_delta C_delta G_delta (uniform weights on [4]^4), S_stag = sum_delta (-1)^{|delta|_1} G_delta,
// rho_delta = 1 - (32/21) C_delta - (1/7) (-1)^{|delta|_1}. Checks rho >= 0 on every offset class with
// entries up to 7 in rational arithmetic (C_delta = prod (4 - |delta_mu|)_+ / 4), lists the adjacent
// coefficients, and evaluates Lambda = (32/21) g_4 - 2/3 - 16 delta_3 - 6 delta_4.
fn run_a6() {
    // rational arithmetic with denominator 21 * 7 * 256 = 37632
    let den: i64 = 21 * 256 * 7;
    let mut minrho = (i64::MAX, vec![]);
    for a in tuples(4, 8) {
        if a.iter().all(|&v| v == 0) {
            continue;
        }
        let mut key = a.clone();
        key.sort();
        if key != a {
            continue;
        }
        let cnum: i64 = a.iter().map(|&v| (4i64 - v as i64).max(0)).product(); // C = cnum / 256
        let sign: i64 = if a.iter().sum::<usize>() % 2 == 0 { 1 } else { -1 };
        // rho * den = den - 32 * cnum * 7 - sign * 21 * 256
        let rho = den - 32 * 7 * cnum - sign * 21 * 256;
        if rho < minrho.0 {
            minrho = (rho, a.clone());
        }
        if *a.iter().max().unwrap() == 1 {
            println!("A6 adjacent class {:?}: rho = {}/{}", a, rho, den);
        }
    }
    println!("A6 min rho over all offset classes (entries <= 7) = {}/{} at {:?} (nonnegative: {})", minrho.0, den, minrho.1, minrho.0 >= 0);
    let mls = [0.0, 1.0, 2.0, 4.0, 8.0];
    let g4lb = [3.770889446308e-1, 5.247377601329e-1, 7.493555274613e-1, 9.274343098539e-1, 9.866577764930e-1];
    let g4ub = [3.774664110418e-1, 5.252630231561e-1, 7.501056330944e-1, 9.283626725264e-1, 9.876454219149e-1];
    // delta_3, delta_4 from the A3 output (a34-output.txt)
    let d3 = [8.723526e-2, 7.927194e-2, 6.137909e-2, 2.891338e-2, 5.975411e-3];
    let d4 = [7.763192e-2, 7.178567e-2, 5.800774e-2, 3.019033e-2, 7.081064e-3];
    for i in 0..5 {
        let lam_lb = 32.0 / 21.0 * g4lb[i] - 2.0 / 3.0 - 16.0 * d3[i] - 6.0 * d4[i];
        let lam_ub = 32.0 / 21.0 * g4ub[i] - 2.0 / 3.0 - 16.0 * d3[i] - 6.0 * d4[i];
        let thr = 7.0 / 16.0 + 10.5 * d3[i] + 63.0 / 16.0 * d4[i];
        println!(
            "A6 ml={} Lambda(lb g4)={:.6} Lambda(ub g4)={:.6} threshold on g4 = {:.6} (g4 lb {:.6}) {}",
            mls[i], lam_lb, lam_ub, thr, g4lb[i], if lam_lb > 0.0 { "PASS" } else if lam_ub <= 0.0 { "FAIL" } else { "UNDECIDED" }
        );
    }
}

// A7 (addendum 2): corner-pair gates under mesh refinement, general n, Lanczos and Jacobi.
fn tri_solve_lower(l: &[f64], n: usize, b: &mut [f64]) {
    for i in 0..n {
        let mut s = b[i];
        for k in 0..i {
            s -= l[i * n + k] * b[k];
        }
        b[i] = s / l[i * n + i];
    }
}

fn tri_solve_upper_t(l: &[f64], n: usize, b: &mut [f64]) {
    for i in (0..n).rev() {
        let mut s = b[i];
        for k in (i + 1)..n {
            s -= l[k * n + i] * b[k];
        }
        b[i] = s / l[i * n + i];
    }
}

// smallest eigenvalue of the symmetric tridiagonal (alpha, beta) by Sturm bisection
fn tridiag_min(alpha: &[f64], beta: &[f64]) -> f64 {
    let k = alpha.len();
    let mut lo = f64::INFINITY;
    let mut hi = f64::NEG_INFINITY;
    for i in 0..k {
        let r = (if i > 0 { beta[i - 1].abs() } else { 0.0 }) + (if i + 1 < k { beta[i].abs() } else { 0.0 });
        lo = lo.min(alpha[i] - r);
        hi = hi.max(alpha[i] + r);
    }
    let count = |x: f64| -> usize {
        let mut c = 0;
        let mut d = 1.0;
        for i in 0..k {
            let b2 = if i > 0 { beta[i - 1] * beta[i - 1] } else { 0.0 };
            d = alpha[i] - x - if i > 0 { b2 / d } else { 0.0 };
            if d == 0.0 {
                d = -1e-300;
            }
            if d < 0.0 {
                c += 1;
            }
        }
        c
    };
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if count(mid) >= 1 {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    0.5 * (lo + hi)
}

fn pair_gate_general(n: usize, e: [i64; 4], ml: f64, dense: bool) -> (usize, f64, Option<f64>, f64) {
    let h = n / 2;
    let side = (n + h) as i64;
    let blocks = [[0i64; 4], e];
    let mut idx: HashMap<[i64; 4], usize> = HashMap::new();
    let mut sites: Vec<[i64; 4]> = Vec::new();
    let mut members: Vec<Vec<usize>> = Vec::new();
    for b in &blocks {
        let mut mem = Vec::new();
        let tot = (side * side * side * side) as usize;
        for t in 0..tot {
            let tt = t as i64;
            let off = [tt % side, tt / side % side, tt / (side * side) % side, tt / (side * side * side)];
            let x = [n as i64 * b[0] + off[0], n as i64 * b[1] + off[1], n as i64 * b[2] + off[2], n as i64 * b[3] + off[3]];
            let id = *idx.entry(x).or_insert_with(|| {
                sites.push(x);
                sites.len() - 1
            });
            mem.push(id);
        }
        members.push(mem);
    }
    let nn = sites.len();
    let m2 = (ml / n as f64) * (ml / n as f64);
    let mut q = vec![0.0; nn * nn];
    for (i, x) in sites.iter().enumerate() {
        q[i * nn + i] = 8.0 + m2;
        for mu in 0..4 {
            for sg in [-1i64, 1] {
                let mut y = *x;
                y[mu] += sg;
                if let Some(&j) = idx.get(&y) {
                    q[i * nn + j] = -1.0;
                }
            }
        }
    }
    let mut b = vec![0.0; nn * nn];
    for mem in &members {
        let k = mem.len();
        let mut qb = vec![0.0; k * k];
        for (a, &ia) in mem.iter().enumerate() {
            for (c, &ic) in mem.iter().enumerate() {
                qb[a * k + c] = q[ia * nn + ic];
            }
        }
        let lb = chol_lower(&qb, k);
        for c in 0..k {
            let mut col = vec![0.0; k];
            col[c] = 1.0;
            tri_solve_lower(&lb, k, &mut col);
            tri_solve_upper_t(&lb, k, &mut col);
            for a in 0..k {
                b[mem[a] * nn + mem[c]] += col[a];
            }
        }
    }
    let l = chol_lower(&q, nn);
    drop(q);
    // matvec y = L^T B L x
    let matvec = |x: &[f64]| -> Vec<f64> {
        let mut lx = vec![0.0; nn];
        for i in 0..nn {
            let mut s = 0.0;
            for k in 0..=i {
                s += l[i * nn + k] * x[k];
            }
            lx[i] = s;
        }
        let mut blx = vec![0.0; nn];
        for i in 0..nn {
            let mut s = 0.0;
            let row = &b[i * nn..(i + 1) * nn];
            for k in 0..nn {
                s += row[k] * lx[k];
            }
            blx[i] = s;
        }
        let mut y = vec![0.0; nn];
        for k in 0..nn {
            let v = blx[k];
            if v != 0.0 {
                for i in 0..=k {
                    y[i] += l[k * nn + i] * v;
                }
            }
        }
        y
    };
    // Lanczos with full reorthogonalization
    let steps = 600.min(nn);
    let mut seed: u64 = 0x9E3779B97F4A7C15;
    let mut v: Vec<f64> = (0..nn)
        .map(|_| {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            ((seed >> 11) as f64 / (1u64 << 53) as f64) - 0.5
        })
        .collect();
    let nv = v.iter().map(|x| x * x).sum::<f64>().sqrt();
    v.iter_mut().for_each(|x| *x /= nv);
    let mut basis: Vec<Vec<f64>> = vec![v];
    let mut alpha = Vec::new();
    let mut beta = Vec::new();
    let mut checkpoint = f64::NAN;
    let mut last = f64::NAN;
    for j in 0..steps {
        let mut w = matvec(&basis[j]);
        let a: f64 = w.iter().zip(&basis[j]).map(|(p, q)| p * q).sum();
        alpha.push(a);
        for _pass in 0..2 {
            for vb in &basis {
                let c: f64 = w.iter().zip(vb).map(|(p, q)| p * q).sum();
                for i in 0..nn {
                    w[i] -= c * vb[i];
                }
            }
        }
        let bt = w.iter().map(|x| x * x).sum::<f64>().sqrt();
        if j == steps * 2 / 3 {
            checkpoint = tridiag_min(&alpha, &beta);
        }
        if bt < 1e-12 || j + 1 == steps {
            last = tridiag_min(&alpha, &beta);
            break;
        }
        beta.push(bt);
        basis.push(w.iter().map(|x| x / bt).collect());
    }
    let dense_val = if dense {
        let mut bl = vec![0.0; nn * nn];
        for i in 0..nn {
            for k in 0..nn {
                let bik = b[i * nn + k];
                if bik == 0.0 {
                    continue;
                }
                for j in 0..=k {
                    bl[i * nn + j] += bik * l[k * nn + j];
                }
            }
        }
        let mut mm = vec![0.0; nn * nn];
        for i in 0..nn {
            for k in i..nn {
                let lki = l[k * nn + i];
                if lki == 0.0 {
                    continue;
                }
                for j in 0..nn {
                    mm[i * nn + j] += lki * bl[k * nn + j];
                }
            }
        }
        for i in 0..nn {
            for j in 0..i {
                let v = 0.5 * (mm[i * nn + j] + mm[j * nn + i]);
                mm[i * nn + j] = v;
                mm[j * nn + i] = v;
            }
        }
        Some(jacobi_min(&mut mm, nn))
    } else {
        None
    };
    (nn, last, dense_val, checkpoint)
}

fn run_a7() {
    let es: [[i64; 4]; 4] = [[1, 0, 0, 0], [1, 1, 0, 0], [1, 1, 1, 0], [1, 1, 1, 1]];
    for &ml in &[0.0, 4.0, 8.0] {
        for n in [2usize, 3, 4] {
            let mut deltas = [0.0; 4];
            for (si, e) in es.iter().enumerate() {
                let (nn, lan, den, chk) = pair_gate_general(n, *e, ml, n <= 3);
                deltas[si] = 1.0 - lan;
                println!(
                    "A7 ml={} n={} s={} N={} g_lanczos={:.10} (checkpoint {:.10}) g_dense={} diff={}",
                    ml,
                    n,
                    si + 1,
                    nn,
                    lan,
                    chk,
                    den.map(|v| format!("{:.10}", v)).unwrap_or("-".into()),
                    den.map(|v| format!("{:.1e}", (v - lan).abs())).unwrap_or("-".into())
                );
            }
            println!(
                "A7 ml={} n={} delta_s = {:.6e} {:.6e} {:.6e} {:.6e}",
                ml, n, deltas[0], deltas[1], deltas[2], deltas[3]
            );
        }
    }
}

fn main() {
    let arg = std::env::args().nth(1).unwrap_or_else(|| "--all".to_string());
    match arg.as_str() {
        "--checks" => {
            run_checks();
        }
        "--main" => run_main(),
        "--d2" => run_d2(),
        "--a12" => run_a1_a2(),
        "--a34" => run_a3_a4(),
        "--a5" => run_a5(),
        "--a6" => run_a6(),
        "--a7" => run_a7(),
        _ => {
            if run_checks() {
                run_main();
                run_d2();
            }
        }
    }
}
