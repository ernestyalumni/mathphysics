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
        for i in 0..m {
            for j in 0..m {
                if i != j {
                    off += a[i * m + j] * a[i * m + j];
                }
            }
        }
        if off < 1e-30 {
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
    // S = B^T M B restricted to sectors
    let mut mb = vec![0.0; n * n];
    for i in 0..n {
        for k in 0..n {
            let mik = m[i * n + k];
            if mik == 0.0 {
                continue;
            }
            for c in 0..n {
                mb[i * n + c] += mik * p.basis[k * n + c];
            }
        }
    }
    let mut out = Vec::new();
    for sec in &p.sectors {
        let s = sec.len();
        let mut a = vec![0.0; s * s];
        for (ai, &ca) in sec.iter().enumerate() {
            for (bi, &cb) in sec.iter().enumerate() {
                let mut v = 0.0;
                for i in 0..n {
                    v += p.basis[i * n + ca] * mb[i * n + cb];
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
                for i in 0..n {
                    w[i] += coef * p.basis[i * n + ca];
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
    Cut { gate: Some(r), coef, ycoef: 0.0, s1sq: s1 * s1, rhs0: -1.0, label: format!("gate r={}", r) }
}

fn pos_cut(s: &Setup, k: &[f64]) -> Cut {
    Cut {
        gate: None,
        coef: s.phi(k),
        ycoef: 1.0,
        s1sq: 0.0,
        rhs0: -1.0,
        label: format!("pos k/pi={:?}", k.iter().map(|v| (v / PI * 1e4).round() / 1e4).collect::<Vec<_>>()),
    }
}

// row in x-space: coef . x + ycoef * Y >= rhs; None if the cut's gate is not in use
fn gate_rhs(s: &Setup, c: &Cut, gates: &[(usize, f64)]) -> Option<f64> {
    match c.gate {
        Some(r) => {
            let g = gates.iter().find(|(rr, _)| *rr == r)?.1;
            let n = s.patches[r].as_ref().unwrap().n as f64;
            Some(g / n * c.s1sq + c.rhs0)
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
            if basis.contains(&q) {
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
        assert!(leave != usize::MAX, "dual LP unbounded: primal infeasible");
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
        if since_refactor >= 40 {
            since_refactor = 0;
            // refactor B^{-1} by Gauss-Jordan
            let mut a = vec![0.0; n * 2 * n];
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
            for i in 0..n {
                for j in 0..n {
                    binv[i * n + j] = a[i * 2 * n + n + j];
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

fn bounds(s: &Setup, force_y0: bool) -> (Vec<f64>, Vec<f64>) {
    let mut lo = Vec::new();
    let mut hi = Vec::new();
    for c in 0..s.nc {
        lo.push(if s.far[c] { 0.0 } else { -1.0 });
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
    let (lo, hi) = bounds(s, force_y0);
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
        // separation
        let mut maxviol: f64 = 0.0;
        let mut newcuts = Vec::new();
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

fn main() {
    let arg = std::env::args().nth(1).unwrap_or_else(|| "--all".to_string());
    match arg.as_str() {
        "--checks" => {
            run_checks();
        }
        "--main" => run_main(),
        "--d2" => run_d2(),
        _ => {
            if run_checks() {
                run_main();
                run_d2();
            }
        }
    }
}
