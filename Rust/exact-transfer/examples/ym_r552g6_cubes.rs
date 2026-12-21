// YM-R552g6: gates g_r of full cubes of overlapping blocks for the four-dimensional lattice Gaussian,
// and the split angles rho_j of the hierarchy of YM-R552bi. Standard library only.
//
// Object. Sites x in {0..N-1}^4, N = r n + h, Dirichlet zero outside, precision Q = d0 Id - Adj with
// d0 = fl(8 + (m l / n)^2). Blocks V_i = n i + [0, n+h)^4, i in {0..r-1}^4, s = n + h. B = sum_i R_i^T Q_ii^{-1} R_i,
// g_r = lambda_min(B Q) = lambda_min(M), M = Q B (a Z-matrix with diagonal m_j, the number of blocks that contain j).
// Brackets: Collatz-Wielandt for M with a positive vector c (lower bound: min_j rho_j over all sites; upper bound: max over
// the support), rho_j = (M c)_j / c_j = m_j - S_j(c) / c_j, and the Rayleigh quotient of B Q.
// Symmetry: the lowest eigenvector is searched in the sector invariant under the hyperoctahedral group of the cube
// (orbit-reduced Lanczos); the Collatz-Wielandt bracket is evaluated for the FULL operator on the full cube, so it is
// a statement about the whole spectrum. `full` mode uses the trivial group (all sites, all blocks) and a random start.
//
// Build: rustc -O --edition 2021 -C codegen-units=1 ym_r552g6_cubes.rs -o ym_g6
use std::collections::HashMap;
use std::time::Instant;

const U: f64 = 1.1102230246251565e-16; // 2^-53

#[derive(Clone)]
struct Cfg {
    n: usize,
    h: usize,
    r: usize,
    s: usize,
    nn: usize,
    mu2: f64, // effective mass term d0 - 8
    d0: f64,
    st: [usize; 4],
    nsite: usize,
}

fn make_cfg(n: usize, h: usize, r: usize, ml: f64) -> Cfg {
    let s = n + h;
    assert!(s <= 16);
    let nn = r * n + h;
    let d0 = 8.0 + (ml / n as f64) * (ml / n as f64);
    let mu2 = d0 - 8.0;
    let st = [nn * nn * nn, nn * nn, nn, 1];
    Cfg { n, h, r, s, nn, mu2, d0, st, nsite: nn * nn * nn * nn }
}

struct BlockT {
    rep: usize,
    base: usize,
    idx: [usize; 4],
    tab: [[u32; 16]; 4],
}

struct Group {
    orb: Vec<u32>,
    rep_site: Vec<u32>,
    size: Vec<f64>,
    blocks: Vec<BlockT>,
    rep_base: Vec<usize>,
    mult: Vec<usize>,
}

fn build_group(cfg: &Cfg, sym: bool) -> Group {
    let (r, n, s, nn) = (cfg.r, cfg.n, cfg.s, cfg.nn);
    let nsite = cfg.nsite;
    let mut orb = vec![0u32; nsite];
    let mut rep_site: Vec<u32> = Vec::new();
    let mut size: Vec<f64> = Vec::new();
    if sym {
        let f = (nn + 1) / 2;
        let mut tab = vec![u32::MAX; f * f * f * f];
        let mut site = 0usize;
        for x0 in 0..nn {
            for x1 in 0..nn {
                for x2 in 0..nn {
                    for x3 in 0..nn {
                        let mut k = [
                            x0.min(nn - 1 - x0),
                            x1.min(nn - 1 - x1),
                            x2.min(nn - 1 - x2),
                            x3.min(nn - 1 - x3),
                        ];
                        k.sort();
                        let key = ((k[0] * f + k[1]) * f + k[2]) * f + k[3];
                        if tab[key] == u32::MAX {
                            tab[key] = rep_site.len() as u32;
                            rep_site.push((k[0] * cfg.st[0] + k[1] * cfg.st[1] + k[2] * cfg.st[2] + k[3]) as u32);
                            size.push(0.0);
                        }
                        let o = tab[key];
                        orb[site] = o;
                        size[o as usize] += 1.0;
                        site += 1;
                    }
                }
            }
        }
    } else {
        for i in 0..nsite {
            orb[i] = i as u32;
        }
        rep_site = (0..nsite as u32).collect();
        size = vec![1.0; nsite];
    }
    // blocks
    let mut blocks = Vec::new();
    let mut rep_base: Vec<usize> = Vec::new();
    let mut mult: Vec<usize> = Vec::new();
    let mut rep_map: HashMap<[usize; 4], usize> = HashMap::new();
    for i0 in 0..r {
        for i1 in 0..r {
            for i2 in 0..r {
                for i3 in 0..r {
                    let idx = [i0, i1, i2, i3];
                    let base = n * (i0 * cfg.st[0] + i1 * cfg.st[1] + i2 * cfg.st[2] + i3);
                    let mut flip = [false; 4];
                    let mut fold = [0usize; 4];
                    for k in 0..4 {
                        if sym {
                            fold[k] = idx[k].min(r - 1 - idx[k]);
                            flip[k] = idx[k] > r - 1 - idx[k];
                        } else {
                            fold[k] = idx[k];
                        }
                    }
                    // permutation: sort axes by fold ascending (stable)
                    let mut order = [0usize, 1, 2, 3];
                    if sym {
                        order.sort_by_key(|&k| fold[k]);
                    }
                    let mut pi = [0usize; 4]; // pi[k] = position of axis k
                    for (p, &k) in order.iter().enumerate() {
                        pi[k] = p;
                    }
                    let mut key = [0usize; 4];
                    for k in 0..4 {
                        key[pi[k]] = fold[k];
                    }
                    let nrep = rep_map.len();
                    let rep = *rep_map.entry(key).or_insert(nrep);
                    if rep == rep_base.len() {
                        let b = n * (key[0] * cfg.st[0] + key[1] * cfg.st[1] + key[2] * cfg.st[2] + key[3]);
                        rep_base.push(b);
                        mult.push(0);
                    }
                    mult[rep] += 1;
                    let mut tab = [[0u32; 16]; 4];
                    for k in 0..4 {
                        let stride = s.pow((3 - pi[k]) as u32);
                        for a in 0..s {
                            let c = if flip[k] { s - 1 - a } else { a };
                            tab[k][a] = (c * stride) as u32;
                        }
                    }
                    blocks.push(BlockT { rep, base, idx, tab });
                }
            }
        }
    }
    Group { orb, rep_site, size, blocks, rep_base, mult }
}

// ---------------------------------------------------------------------------------------------
// Block solver: Q_VV = (sum over axes of the Dirichlet path operator on s sites) + mu2, by sine transform.
// ---------------------------------------------------------------------------------------------
struct Solver {
    s: usize,
    n: usize,
    sine: Vec<f64>,
    lam_inv: Vec<f64>,
    lam_min: f64,
    a: Vec<f64>,
    b: Vec<f64>,
    d0: f64,
}

fn transform(s: usize, sine: &[f64], ax: usize, src: &[f64], dst: &mut [f64]) {
    let pre = s.pow(ax as u32);
    let post = s.pow((3 - ax) as u32);
    for p in 0..pre {
        for k in 0..s {
            let o = (p * s + k) * post;
            for q in 0..post {
                dst[o + q] = 0.0;
            }
            for j in 0..s {
                let c = sine[k * s + j];
                let so = (p * s + j) * post;
                for q in 0..post {
                    dst[o + q] += c * src[so + q];
                }
            }
        }
    }
}

impl Solver {
    fn new(s: usize, d0: f64, mu2: f64) -> Solver {
        let n = s.pow(4);
        let mut sine = vec![0.0; s * s];
        let nrm = (2.0 / (s as f64 + 1.0)).sqrt();
        for k in 0..s {
            for j in 0..s {
                sine[k * s + j] = nrm * (std::f64::consts::PI * ((k + 1) * (j + 1)) as f64 / (s as f64 + 1.0)).sin();
            }
        }
        let mut lam_inv = vec![0.0; n];
        let mut lam_min = f64::INFINITY;
        for l in 0..n {
            let mut rem = l;
            let mut lam = mu2;
            for _ in 0..4 {
                let k = rem % s;
                rem /= s;
                let th = std::f64::consts::PI * (k + 1) as f64 / (2.0 * (s as f64 + 1.0));
                lam += 4.0 * th.sin() * th.sin();
            }
            lam_inv[l] = 1.0 / lam;
            lam_min = lam_min.min(lam);
        }
        Solver { s, n, sine, lam_inv, lam_min, a: vec![0.0; n], b: vec![0.0; n], d0 }
    }

    fn solve(&mut self, z: &[f64], y: &mut [f64]) {
        let s = self.s;
        self.a.copy_from_slice(z);
        for ax in 0..4 {
            transform(s, &self.sine, ax, &self.a, &mut self.b);
            std::mem::swap(&mut self.a, &mut self.b);
        }
        for i in 0..self.n {
            self.a[i] *= self.lam_inv[i];
        }
        for ax in 0..4 {
            transform(s, &self.sine, ax, &self.a, &mut self.b);
            std::mem::swap(&mut self.a, &mut self.b);
        }
        y.copy_from_slice(&self.a);
    }

    // out = Q_VV y (block-local), returns max of (|Q||y|).
    fn apply_q_local(&self, y: &[f64], out: &mut [f64]) -> f64 {
        let s = self.s;
        let sl = [s * s * s, s * s, s, 1];
        let mut qy_max = 0.0f64;
        let mut l = 0usize;
        for a0 in 0..s {
            for a1 in 0..s {
                for a2 in 0..s {
                    for a3 in 0..s {
                        let c = [a0, a1, a2, a3];
                        let mut acc = self.d0 * y[l];
                        let mut absacc = self.d0 * y[l].abs();
                        for a in 0..4 {
                            if c[a] > 0 {
                                acc -= y[l - sl[a]];
                                absacc += y[l - sl[a]].abs();
                            }
                            if c[a] < s - 1 {
                                acc -= y[l + sl[a]];
                                absacc += y[l + sl[a]].abs();
                            }
                        }
                        out[l] = acc;
                        qy_max = qy_max.max(absacc);
                        l += 1;
                    }
                }
            }
        }
        qy_max
    }
}

// ---------------------------------------------------------------------------------------------
// Full-grid operators
// ---------------------------------------------------------------------------------------------
fn apply_q(cfg: &Cfg, x: &[f64], out: &mut [f64]) {
    let nn = cfg.nn;
    let st = cfg.st;
    let d0 = cfg.d0;
    let mut j = 0usize;
    for x0 in 0..nn {
        for x1 in 0..nn {
            for x2 in 0..nn {
                for x3 in 0..nn {
                    let mut acc = d0 * x[j];
                    if x0 > 0 {
                        acc -= x[j - st[0]];
                    }
                    if x0 + 1 < nn {
                        acc -= x[j + st[0]];
                    }
                    if x1 > 0 {
                        acc -= x[j - st[1]];
                    }
                    if x1 + 1 < nn {
                        acc -= x[j + st[1]];
                    }
                    if x2 > 0 {
                        acc -= x[j - st[2]];
                    }
                    if x2 + 1 < nn {
                        acc -= x[j + st[2]];
                    }
                    if x3 > 0 {
                        acc -= x[j - 1];
                    }
                    if x3 + 1 < nn {
                        acc -= x[j + 1];
                    }
                    out[j] = acc;
                    j += 1;
                }
            }
        }
    }
}

fn gather(cfg: &Cfg, full: &[f64], base: usize, z: &mut [f64]) {
    let s = cfg.s;
    let mut l = 0usize;
    for a0 in 0..s {
        for a1 in 0..s {
            let o = base + a0 * cfg.st[0] + a1 * cfg.st[1];
            for a2 in 0..s {
                let o2 = o + a2 * cfg.st[2];
                for a3 in 0..s {
                    z[l] = full[o2 + a3];
                    l += 1;
                }
            }
        }
    }
}

// out_full = B q_full for a symmetric q_full (block solves on representatives, images by symmetry)
fn apply_b(cfg: &Cfg, grp: &Group, sol: &mut Solver, qfull: &[f64], out: &mut [f64], ys: &mut Vec<Vec<f64>>, z: &mut Vec<f64>) {
    for (b, &base) in grp.rep_base.iter().enumerate() {
        gather(cfg, qfull, base, z);
        sol.solve(z, &mut ys[b]);
    }
    for v in out.iter_mut() {
        *v = 0.0;
    }
    let s = cfg.s;
    for blk in &grp.blocks {
        let y = &ys[blk.rep];
        let t = &blk.tab;
        for a0 in 0..s {
            for a1 in 0..s {
                let o = blk.base + a0 * cfg.st[0] + a1 * cfg.st[1];
                let ty = (t[0][a0] + t[1][a1]) as usize;
                for a2 in 0..s {
                    let o2 = o + a2 * cfg.st[2];
                    let ty2 = ty + t[2][a2] as usize;
                    for a3 in 0..s {
                        out[o2 + a3] += y[ty2 + t[3][a3] as usize];
                    }
                }
            }
        }
    }
}

fn expand(grp: &Group, v: &[f64], full: &mut [f64]) {
    for (j, o) in grp.orb.iter().enumerate() {
        full[j] = v[*o as usize];
    }
}

fn restrict(grp: &Group, full: &[f64], v: &mut [f64]) {
    for (o, &j) in grp.rep_site.iter().enumerate() {
        v[o] = full[j as usize];
    }
}

fn wsum(grp: &Group, a: &[f64], b: &[f64]) -> f64 {
    let mut sacc = 0.0;
    for o in 0..a.len() {
        sacc += grp.size[o] * a[o] * b[o];
    }
    sacc
}

// Neumaier compensated weighted dot on the full grid
fn dot_c(a: &[f64], b: &[f64]) -> f64 {
    let mut s = 0.0f64;
    let mut c = 0.0f64;
    for i in 0..a.len() {
        let p = a[i] * b[i];
        let t = s + p;
        if s.abs() >= p.abs() {
            c += (s - t) + p;
        } else {
            c += (p - t) + s;
        }
        s = t;
    }
    s + c
}

// ---------------------------------------------------------------------------------------------
// Tridiagonal smallest eigenpair (Sturm bisection + inverse iteration)
// ---------------------------------------------------------------------------------------------
fn sturm_count(d: &[f64], e: &[f64], x: f64) -> usize {
    // number of eigenvalues less than x
    let mut cnt = 0;
    let mut q = d[0] - x;
    if q < 0.0 {
        cnt += 1;
    }
    for i in 1..d.len() {
        let qq = if q == 0.0 { 1e-300 } else { q };
        q = d[i] - x - e[i - 1] * e[i - 1] / qq;
        if q < 0.0 {
            cnt += 1;
        }
    }
    cnt
}

fn tridiag_smallest(d: &[f64], e: &[f64]) -> (f64, Vec<f64>) {
    let m = d.len();
    let mut lo = f64::INFINITY;
    let mut hi = f64::NEG_INFINITY;
    for i in 0..m {
        let r = if i > 0 { e[i - 1].abs() } else { 0.0 } + if i + 1 < m { e[i].abs() } else { 0.0 };
        lo = lo.min(d[i] - r);
        hi = hi.max(d[i] + r);
    }
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if sturm_count(d, e, mid) >= 1 {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    let theta = 0.5 * (lo + hi);
    // inverse iteration with a tiny shift
    let shift = theta - 1e-12 * theta.abs().max(1.0);
    let mut x = vec![1.0; m];
    for _ in 0..4 {
        // solve (T - shift) y = x by Thomas (no pivoting; the shift keeps it nonsingular)
        let mut cp = vec![0.0; m];
        let mut dp = vec![0.0; m];
        let mut dd = d[0] - shift;
        if dd == 0.0 {
            dd = 1e-300;
        }
        if m > 1 {
            cp[0] = e[0] / dd;
        }
        dp[0] = x[0] / dd;
        for i in 1..m {
            let mut den = d[i] - shift - e[i - 1] * cp[i - 1];
            if den == 0.0 {
                den = 1e-300;
            }
            if i + 1 < m {
                cp[i] = e[i] / den;
            }
            dp[i] = (x[i] - e[i - 1] * dp[i - 1]) / den;
        }
        let mut y = vec![0.0; m];
        y[m - 1] = dp[m - 1];
        for i in (0..m - 1).rev() {
            y[i] = dp[i] - cp[i] * y[i + 1];
        }
        let nrm = y.iter().map(|v| v * v).sum::<f64>().sqrt();
        for i in 0..m {
            x[i] = y[i] / nrm;
        }
    }
    (theta, x)
}

// ---------------------------------------------------------------------------------------------
// Lanczos for B Q in the Q inner product (orbit-reduced), full reorthogonalization, restarts
// ---------------------------------------------------------------------------------------------
struct Ctx {
    cfg: Cfg,
    grp: Group,
    sol: Solver,
    buf: Vec<f64>,
    out: Vec<f64>,
    ys: Vec<Vec<f64>>,
    z: Vec<f64>,
}

fn new_ctx(cfg: &Cfg, sym: bool) -> Ctx {
    let grp = build_group(cfg, sym);
    let sol = Solver::new(cfg.s, cfg.d0, cfg.mu2);
    let ys = vec![vec![0.0; sol.n]; grp.rep_base.len()];
    Ctx { cfg: cfg.clone(), buf: vec![0.0; cfg.nsite], out: vec![0.0; cfg.nsite], ys, z: vec![0.0; sol.n], grp, sol }
}

fn op_q(c: &mut Ctx, v: &[f64], q: &mut [f64]) {
    expand(&c.grp, v, &mut c.buf);
    apply_q(&c.cfg, &c.buf, &mut c.out);
    restrict(&c.grp, &c.out, q);
}

fn op_b(c: &mut Ctx, q: &[f64], t: &mut [f64]) {
    expand(&c.grp, q, &mut c.buf);
    apply_b(&c.cfg, &c.grp, &mut c.sol, &c.buf, &mut c.out, &mut c.ys, &mut c.z);
    restrict(&c.grp, &c.out, t);
}

struct LanczosOut {
    theta: f64,
    w: Vec<f64>,
    res: f64,
    steps: usize,
}

fn lanczos(c: &mut Ctx, start: Vec<f64>, m: usize, tol: f64, max_cycles: usize, verbose: bool) -> LanczosOut {
    let no = c.grp.size.len();
    let mut cur = start;
    let mut total = 0usize;
    let mut last: Option<LanczosOut> = None;
    for cycle in 0..max_cycles {
        let mut ws: Vec<Vec<f64>> = Vec::new();
        let mut qs: Vec<Vec<f64>> = Vec::new();
        let mut q0 = vec![0.0; no];
        op_q(c, &cur, &mut q0);
        let nrm = wsum(&c.grp, &cur, &q0).sqrt();
        for o in 0..no {
            cur[o] /= nrm;
            q0[o] /= nrm;
        }
        ws.push(cur.clone());
        qs.push(q0);
        let mut diag: Vec<f64> = Vec::new();
        let mut off: Vec<f64> = Vec::new();
        let mut res = f64::INFINITY;
        let mut theta = f64::INFINITY;
        let mut x_best: Vec<f64> = Vec::new();
        let mut done = false;
        for k in 0..m {
            let mut t = vec![0.0; no];
            op_b(c, &qs[k], &mut t);
            let mut alpha = 0.0;
            for pass in 0..2 {
                for j in 0..=k {
                    let cf = wsum(&c.grp, &t, &qs[j]);
                    if j == k {
                        alpha += cf;
                    }
                    for o in 0..no {
                        t[o] -= cf * ws[j][o];
                    }
                }
                let _ = pass;
            }
            diag.push(alpha);
            let mut qt = vec![0.0; no];
            op_q(c, &t, &mut qt);
            let beta = wsum(&c.grp, &t, &qt).max(0.0).sqrt();
            // Ritz data of the current (k+1)-dimensional tridiagonal matrix
            let (th, x) = tridiag_smallest(&diag, &off);
            theta = th;
            res = beta * x[k].abs();
            x_best = x;
            total += 1;
            if verbose && (k % 20 == 19) {
                eprintln!("   cycle {} step {} theta {:.15} res {:.3e}", cycle, k + 1, th, res);
            }
            if res < tol || beta < 1e-14 || k + 1 == m {
                done = true;
            }
            if done {
                break;
            }
            off.push(beta);
            let mut wn = t;
            for o in 0..no {
                wn[o] /= beta;
                qt[o] /= beta;
            }
            ws.push(wn);
            qs.push(qt);
        }
        // Ritz vector
        let mut rv = vec![0.0; no];
        for (j, xj) in x_best.iter().enumerate() {
            for o in 0..no {
                rv[o] += xj * ws[j][o];
            }
        }
        if verbose {
            eprintln!(" cycle {} done: theta {:.15} res {:.3e} total steps {}", cycle, theta, res, total);
        }
        cur = rv.clone();
        last = Some(LanczosOut { theta, w: rv, res, steps: total });
        if res < tol {
            break;
        }
    }
    last.unwrap()
}

// ---------------------------------------------------------------------------------------------
// Certification on the full cube
// ---------------------------------------------------------------------------------------------
struct Cert {
    lb: f64,
    ub_cw: f64,
    ub_ray: f64,
    yerr: f64,
    nonpos: usize,
    argmin: usize,
    minc_rel: f64,
}

fn mcount_axis(cfg: &Cfg) -> Vec<f64> {
    let mut cnt = vec![0.0; cfg.nn];
    for x in 0..cfg.nn {
        let mut m = 0;
        for i in 0..cfg.r {
            if cfg.n * i <= x && x <= cfg.n * i + cfg.s - 1 {
                m += 1;
            }
        }
        cnt[x] = m as f64;
    }
    cnt
}

// Collatz-Wielandt bracket for the symmetric vector c (given on orbits as cred) and the Rayleigh quotient of w (reduced).
fn certify(c: &mut Ctx, wred: &[f64], floor_rel: f64) -> (Cert, Vec<f64>) {
    let cfg = c.cfg.clone();
    let nsite = cfg.nsite;
    let no = c.grp.size.len();
    // q = Q w on the full grid
    let mut wfull = vec![0.0; nsite];
    expand(&c.grp, wred, &mut wfull);
    let mut qfull = vec![0.0; nsite];
    apply_q(&cfg, &wfull, &mut qfull);
    // orient and normalize
    let mut sgn = 0.0;
    for j in 0..nsite {
        sgn += qfull[j];
    }
    let sg = if sgn < 0.0 { -1.0 } else { 1.0 };
    let mut cmax = 0.0f64;
    for j in 0..nsite {
        qfull[j] *= sg;
        wfull[j] *= sg;
        cmax = cmax.max(qfull[j]);
    }
    // Rayleigh quotient with exact residual correction (per representative block, times multiplicity)
    let s = cfg.s;
    let mut num = 0.0;
    let mut z = vec![0.0; c.sol.n];
    let mut y = vec![0.0; c.sol.n];
    let mut qy = vec![0.0; c.sol.n];
    {
        for (b, &base) in c.grp.rep_base.iter().enumerate() {
            gather(&cfg, &qfull, base, &mut z);
            c.sol.solve(&z, &mut y);
            let qy_max = c.sol.apply_q_local(&y, &mut qy);
            let zy = dot_c(&z, &y);
            let yqy = dot_c(&y, &qy);
            let mut r2 = 0.0;
            for l in 0..c.sol.n {
                let r = z[l] - qy[l];
                r2 += r * r;
            }
            let rt = r2.sqrt() + (c.sol.n as f64).sqrt() * 12.0 * U * qy_max;
            num += c.grp.mult[b] as f64 * (2.0 * zy - yqy + 2.0 * rt * rt / c.sol.lam_min);
        }
    }
    let den = dot_c(&wfull, &qfull);
    let ub_ray = (num * (1.0 + 1e-12)) / (den * (1.0 - 1e-12));
    drop(wfull);
    // positive floor
    let floor = floor_rel * cmax;
    let mut nonpos = 0usize;
    for j in 0..nsite {
        if qfull[j] <= 0.0 {
            nonpos += 1;
            qfull[j] = floor;
        }
    }
    let cvec = qfull; // c, positive
    let (cert, _s) = cw_bracket(&cfg, &c.grp, &mut c.sol, &cvec, ub_ray, nonpos);
    let _ = no;
    let _ = s;
    (cert, cvec)
}

fn cw_bracket(cfg: &Cfg, grp: &Group, sol: &mut Solver, cvec: &[f64], ub_ray: f64, nonpos: usize) -> (Cert, ()) {
    let nsite = cfg.nsite;
    let s = cfg.s;
    let nn = cfg.nn;
    let invn = ((s + 1) * (s + 1)) as f64 / 8.0;
    let mut z = vec![0.0; sol.n];
    let mut y = vec![0.0; sol.n];
    let mut qy = vec![0.0; sol.n];
    let mut ylo: Vec<Vec<f64>> = Vec::new();
    let mut yhi: Vec<Vec<f64>> = Vec::new();
    let mut yerr_max = 0.0f64;
    for &base in grp.rep_base.iter() {
        gather(cfg, cvec, base, &mut z);
        sol.solve(&z, &mut y);
        let qy_max = sol.apply_q_local(&y, &mut qy);
        let mut rmax = 0.0f64;
        for l in 0..sol.n {
            rmax = rmax.max((z[l] - qy[l]).abs());
        }
        let yerr = invn * (rmax + 12.0 * U * qy_max);
        yerr_max = yerr_max.max(yerr);
        ylo.push(y.iter().map(|v| (v - yerr).max(0.0)).collect());
        yhi.push(y.iter().map(|v| v + yerr).collect());
    }
    let mut s_lo = vec![0.0f64; nsite];
    let mut s_hi = vec![0.0f64; nsite];
    for blk in &grp.blocks {
        let yl = &ylo[blk.rep];
        let yh = &yhi[blk.rep];
        let t = &blk.tab;
        for a0 in 0..s {
            for a1 in 0..s {
                for a2 in 0..s {
                    for a3 in 0..s {
                        let a = [a0, a1, a2, a3];
                        let mut onb = false;
                        for k in 0..4 {
                            if a[k] == 0 || a[k] == s - 1 {
                                onb = true;
                            }
                        }
                        if !onb {
                            continue;
                        }
                        let li = (t[0][a0] + t[1][a1] + t[2][a2] + t[3][a3]) as usize;
                        let site = blk.base + a0 * cfg.st[0] + a1 * cfg.st[1] + a2 * cfg.st[2] + a3;
                        for k in 0..4 {
                            if a[k] == 0 && blk.idx[k] > 0 {
                                let j = site - cfg.st[k];
                                s_lo[j] += yl[li];
                                s_hi[j] += yh[li];
                            }
                            if a[k] == s - 1 && blk.idx[k] + 1 < cfg.r {
                                let j = site + cfg.st[k];
                                s_lo[j] += yl[li];
                                s_hi[j] += yh[li];
                            }
                        }
                    }
                }
            }
        }
    }
    let cnt = mcount_axis(cfg);
    let mut lb = f64::INFINITY;
    let mut ub = f64::NEG_INFINITY;
    let mut argmin = 0usize;
    let mut minc_rel = f64::INFINITY;
    let mut cmax = 0.0f64;
    for j in 0..nsite {
        cmax = cmax.max(cvec[j]);
    }
    let mut j = 0usize;
    for x0 in 0..nn {
        for x1 in 0..nn {
            for x2 in 0..nn {
                for x3 in 0..nn {
                    let m = cnt[x0] * cnt[x1] * cnt[x2] * cnt[x3];
                    let cj = cvec[j];
                    let rho_lo = m - (s_hi[j] * (1.0 + 24.0 * U)) / cj * (1.0 + 4.0 * U);
                    let rho_hi = m - (s_lo[j] * (1.0 - 24.0 * U)) / cj * (1.0 - 4.0 * U);
                    if rho_lo < lb {
                        lb = rho_lo;
                        argmin = j;
                    }
                    if s_lo[j] > 0.0 || s_hi[j] > 0.0 {
                        minc_rel = minc_rel.min(cj / cmax);
                        if rho_hi > ub {
                            ub = rho_hi;
                        }
                    }
                    j += 1;
                }
            }
        }
    }
    if nonpos > 0 {
        // nonpositive entries were replaced by the floor; they are structural zeros of S (checked below by their S)
    }
    lb -= 1e-13;
    ub += 1e-13;
    (Cert { lb, ub_cw: ub, ub_ray, yerr: yerr_max, nonpos, argmin, minc_rel }, ())
}

// ---------------------------------------------------------------------------------------------
// One case
// ---------------------------------------------------------------------------------------------
struct CaseRes {
    ritz: f64,
    res: f64,
    steps: usize,
    cert: Cert,
    secs: f64,
    norb: usize,
}

fn run_case(n: usize, h: usize, r: usize, ml: f64, sym: bool, m: usize, tol: f64, cycles: usize, verbose: bool) -> CaseRes {
    let t0 = Instant::now();
    let cfg = make_cfg(n, h, r, ml);
    let mut c = new_ctx(&cfg, sym);
    let no = c.grp.size.len();
    let mut start = vec![1.0; no];
    if !sym {
        // deterministic pseudo-random start with both signs: tests every symmetry sector
        let mut st = 0x9E3779B97F4A7C15u64;
        for o in 0..no {
            st ^= st << 13;
            st ^= st >> 7;
            st ^= st << 17;
            start[o] = (st >> 11) as f64 / (1u64 << 53) as f64 - 0.5;
        }
    }
    let lo = lanczos(&mut c, start, m, tol, cycles, verbose);
    let (cert, _c) = certify(&mut c, &lo.w, 1e-14);
    CaseRes { ritz: lo.theta, res: lo.res, steps: lo.steps, cert, secs: t0.elapsed().as_secs_f64(), norb: no }
}

fn print_case(tag: &str, n: usize, h: usize, r: usize, ml: f64, sym: bool, cr: &CaseRes) {
    let w = cr.cert.ub_cw.min(cr.cert.ub_ray) - cr.cert.lb;
    println!(
        "{}\tr={}\tn={}\th={}\tml={}\tmode={}\tN={}\torbits={}\tritz={:.12}\tres={:.2e}\tsteps={}\tg_lb={:.12}\tg_ub_cw={:.12}\tg_ub_ray={:.12}\twidth={:.2e}\tyerr={:.1e}\tminc={:.1e}\tnonpos={}\ttime={:.1}s",
        tag,
        r,
        n,
        h,
        ml,
        if sym { "sym" } else { "full" },
        r * n + h,
        cr.norb,
        cr.ritz,
        cr.res,
        cr.steps,
        cr.cert.lb,
        cr.cert.ub_cw,
        cr.cert.ub_ray,
        w,
        cr.cert.yerr,
        cr.cert.minc_rel,
        cr.cert.nonpos,
        cr.secs
    );
}

// ---------------------------------------------------------------------------------------------
// Split angles: closed form and its dense check
// ---------------------------------------------------------------------------------------------
// Maximal correlation of X = D\U and Y = D\V for the split of the index box (sides a[0..4]) in coordinate c
// into a1 and a - a1 indices. Dirichlet Gaussian on D with precision L + mu2. Closed form of YM-R552star (b1).
fn rho_closed(n: usize, h: usize, mu2: f64, a: &[usize; 4], c: usize, a1: usize) -> f64 {
    let t_c = n * a[c] + h;
    let s1 = n * a1; // last site of Y (1-indexed)
    let t1 = n * a1 + h + 1; // first site of X
    // lowest transverse eigenvalue
    let mut lam = 0.0;
    for k in 0..4 {
        if k != c {
            let tk = n * a[k] + h;
            lam += 2.0 - 2.0 * (std::f64::consts::PI / (tk as f64 + 1.0)).cos();
        }
    }
    let ch = 1.0 + 0.5 * (mu2 + lam);
    let kappa = (ch + (ch * ch - 1.0).sqrt()).ln();
    // rho^2 = sinh(k s) sinh(k (T+1-t)) / ( sinh(k t) sinh(k (T+1-s)) ), evaluated stably through exponentials
    let ls = |x: f64| -> f64 {
        // log sinh(kappa x)
        let v = kappa * x;
        v - std::f64::consts::LN_2 + (1.0 - (-2.0 * v).exp()).ln()
    };
    let tp = (t_c + 1) as f64;
    let lr2 = ls(s1 as f64) + ls(tp - t1 as f64) - ls(t1 as f64) - ls(tp - s1 as f64);
    (0.5 * lr2).exp()
}

// g_I >= (1 - rho_I) min(g_I1, g_I2), cutting the first coordinate with a > 1 into ceil/floor halves.
fn split_value(n: usize, h: usize, mu2: f64, a: [usize; 4], memo: &mut HashMap<[usize; 4], f64>) -> f64 {
    if let Some(v) = memo.get(&a) {
        return *v;
    }
    let mut c = 4;
    for k in 0..4 {
        if a[k] > 1 {
            c = k;
            break;
        }
    }
    if c == 4 {
        memo.insert(a, 1.0);
        return 1.0;
    }
    let a1 = (a[c] + 1) / 2;
    let a2 = a[c] - a1;
    let rho = rho_closed(n, h, mu2, &a, c, a1);
    let mut b1 = a;
    b1[c] = a1;
    let mut b2 = a;
    b2[c] = a2;
    let v = (1.0 - rho) * split_value(n, h, mu2, b1, memo).min(split_value(n, h, mu2, b2, memo));
    memo.insert(a, v);
    v
}

// The sequence of angles along the longest path (always continuing into the larger piece)
fn split_path(n: usize, h: usize, mu2: f64, side: usize) -> Vec<(usize, [usize; 4], usize, f64)> {
    let mut a = [side; 4];
    let mut out = Vec::new();
    loop {
        let mut c = 4;
        for k in 0..4 {
            if a[k] > 1 {
                c = k;
                break;
            }
        }
        if c == 4 {
            break;
        }
        let a1 = (a[c] + 1) / 2;
        let rho = rho_closed(n, h, mu2, &a, c, a1);
        out.push((c, a, a1, rho));
        a[c] = a1;
    }
    out
}

fn print_splits(n: usize, h: usize, ml: f64, side: usize, thr: f64) {
    let mu2 = (ml / n as f64) * (ml / n as f64);
    let path = split_path(n, h, mu2, side);
    let mut s = String::new();
    for (c, a, a1, rho) in &path {
        s.push_str(&format!(" {:.6}[c{} {:?}->{}]", rho, c, a, a1));
    }
    let mut memo = HashMap::new();
    let prod_all = split_value(n, h, mu2, [side; 4], &mut memo);
    let prod_path: f64 = path.iter().map(|p| 1.0 - p.3).product();
    println!(
        "SPLIT\tside={}\tn={}\th={}\tml={}\tprod_longest_path={:.9}\tg_split_lb={:.9}\tthreshold={:.6}\tpass={}\tangles:{}",
        side,
        n,
        h,
        ml,
        prod_path,
        prod_all,
        thr,
        prod_all > thr,
        s
    );
}

// ---------------------------------------------------------------------------------------------
// Dense validation tools
// ---------------------------------------------------------------------------------------------
fn jacobi_eigen(a: &mut Vec<f64>, n: usize) -> Vec<f64> {
    for _sweep in 0..60 {
        let mut off = 0.0;
        let mut diag = 0.0;
        for i in 0..n {
            diag += a[i * n + i] * a[i * n + i];
            for j in (i + 1)..n {
                off += a[i * n + j] * a[i * n + j];
            }
        }
        if off <= 1e-30 * (diag + 1e-300) {
            break;
        }
        for p in 0..n {
            for q in (p + 1)..n {
                let apq = a[p * n + q];
                if apq.abs() < 1e-300 {
                    continue;
                }
                let theta = (a[q * n + q] - a[p * n + p]) / (2.0 * apq);
                let t = if theta == 0.0 { 1.0 } else { theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt()) };
                let c = 1.0 / (t * t + 1.0).sqrt();
                let sn = t * c;
                for k in 0..n {
                    let akp = a[k * n + p];
                    let akq = a[k * n + q];
                    a[k * n + p] = c * akp - sn * akq;
                    a[k * n + q] = sn * akp + c * akq;
                }
                for k in 0..n {
                    let apk = a[p * n + k];
                    let aqk = a[q * n + k];
                    a[p * n + k] = c * apk - sn * aqk;
                    a[q * n + k] = sn * apk + c * aqk;
                }
            }
        }
    }
    (0..n).map(|i| a[i * n + i]).collect()
}

fn cholesky(a: &mut Vec<f64>, n: usize) -> bool {
    for j in 0..n {
        let mut sd = a[j * n + j];
        for k in 0..j {
            sd -= a[j * n + k] * a[j * n + k];
        }
        if sd <= 0.0 {
            return false;
        }
        let dj = sd.sqrt();
        a[j * n + j] = dj;
        for i in (j + 1)..n {
            let mut sv = a[i * n + j];
            for k in 0..j {
                sv -= a[i * n + k] * a[j * n + k];
            }
            a[i * n + j] = sv / dj;
        }
        for i in 0..j {
            a[i * n + j] = 0.0;
        }
    }
    true
}

fn spd_inverse(a: &Vec<f64>, n: usize) -> Vec<f64> {
    let mut l = a.clone();
    assert!(cholesky(&mut l, n));
    let mut inv = vec![0.0; n * n];
    for col in 0..n {
        let mut x = vec![0.0; n];
        x[col] = 1.0;
        for i in 0..n {
            let mut sv = x[i];
            for k in 0..i {
                sv -= l[i * n + k] * x[k];
            }
            x[i] = sv / l[i * n + i];
        }
        for i in (0..n).rev() {
            let mut sv = x[i];
            for k in (i + 1)..n {
                sv -= l[k * n + i] * x[k];
            }
            x[i] = sv / l[i * n + i];
        }
        for i in 0..n {
            inv[i * n + col] = x[i];
        }
    }
    inv
}

// dense precision on a box with sides t[0..4], zero outside
fn dense_box_q(t: [usize; 4], d0: f64) -> Vec<f64> {
    let nn = t[0] * t[1] * t[2] * t[3];
    let st = [t[1] * t[2] * t[3], t[2] * t[3], t[3], 1];
    let mut q = vec![0.0; nn * nn];
    let mut j = 0;
    for x0 in 0..t[0] {
        for x1 in 0..t[1] {
            for x2 in 0..t[2] {
                for x3 in 0..t[3] {
                    let x = [x0, x1, x2, x3];
                    q[j * nn + j] = d0;
                    for k in 0..4 {
                        if x[k] + 1 < t[k] {
                            q[j * nn + j + st[k]] = -1.0;
                            q[(j + st[k]) * nn + j] = -1.0;
                        }
                    }
                    j += 1;
                }
            }
        }
    }
    q
}

// canonical correlation (largest) between the sites with coordinate 0 in [0,s1) and those with coordinate 0 in [t1, T) , dense
fn rho_dense(n: usize, h: usize, mu2: f64, a: &[usize; 4], c: usize, a1: usize) -> f64 {
    let t = [n * a[0] + h, n * a[1] + h, n * a[2] + h, n * a[3] + h];
    let nn = t[0] * t[1] * t[2] * t[3];
    let q = dense_box_q(t, 8.0 + mu2);
    let cov = spd_inverse(&q, nn);
    let st = [t[1] * t[2] * t[3], t[2] * t[3], t[3], 1];
    let mut xs = Vec::new();
    let mut ys = Vec::new();
    for j in 0..nn {
        let coord = (j / st[c]) % t[c];
        if coord < n * a1 {
            ys.push(j);
        }
        if coord >= n * a1 + h {
            xs.push(j);
        }
    }
    let (nx, ny) = (xs.len(), ys.len());
    let sub = |ia: &Vec<usize>, ib: &Vec<usize>| -> Vec<f64> {
        let mut m = vec![0.0; ia.len() * ib.len()];
        for (p, &i) in ia.iter().enumerate() {
            for (qq, &jj) in ib.iter().enumerate() {
                m[p * ib.len() + qq] = cov[i * nn + jj];
            }
        }
        m
    };
    let sxx = sub(&xs, &xs);
    let syy = sub(&ys, &ys);
    let sxy = sub(&xs, &ys);
    let mut lx = sxx.clone();
    let mut ly = syy.clone();
    assert!(cholesky(&mut lx, nx) && cholesky(&mut ly, ny));
    // K = Lx^{-1} Sxy Ly^{-T}
    let mut w = vec![0.0; nx * ny]; // Lx^{-1} Sxy
    for col in 0..ny {
        for i in 0..nx {
            let mut sv = sxy[i * ny + col];
            for k in 0..i {
                sv -= lx[i * nx + k] * w[k * ny + col];
            }
            w[i * ny + col] = sv / lx[i * nx + i];
        }
    }
    let mut kmat = vec![0.0; nx * ny]; // W Ly^{-T}: solve row-wise Ly z = w_row^T
    for row in 0..nx {
        let mut zv = vec![0.0; ny];
        for i in 0..ny {
            let mut sv = w[row * ny + i];
            for k in 0..i {
                sv -= ly[i * ny + k] * zv[k];
            }
            zv[i] = sv / ly[i * ny + i];
        }
        for i in 0..ny {
            kmat[row * ny + i] = zv[i];
        }
    }
    let mut kk = vec![0.0; nx * nx];
    for i in 0..nx {
        for j in 0..nx {
            let mut sv = 0.0;
            for k in 0..ny {
                sv += kmat[i * ny + k] * kmat[j * ny + k];
            }
            kk[i * nx + j] = sv;
        }
    }
    let ev = jacobi_eigen(&mut kk, nx);
    ev.iter().cloned().fold(0.0, f64::max).sqrt()
}

// dense g for a small cube
fn dense_g(cfg: &Cfg) -> f64 {
    let nn = cfg.nn;
    let ns = cfg.nsite;
    let t = [nn; 4];
    let q = dense_box_q(t, cfg.d0);
    let mut b = vec![0.0; ns * ns];
    let s = cfg.s;
    let tb = [s; 4];
    let qb = dense_box_q(tb, cfg.d0);
    let nb = s.pow(4);
    let qbi = spd_inverse(&qb, nb);
    let sl = cfg.st;
    for i0 in 0..cfg.r {
        for i1 in 0..cfg.r {
            for i2 in 0..cfg.r {
                for i3 in 0..cfg.r {
                    let base = cfg.n * (i0 * sl[0] + i1 * sl[1] + i2 * sl[2] + i3);
                    let loc = |l: usize| -> usize {
                        let a3 = l % s;
                        let a2 = (l / s) % s;
                        let a1 = (l / (s * s)) % s;
                        let a0 = l / (s * s * s);
                        base + a0 * sl[0] + a1 * sl[1] + a2 * sl[2] + a3
                    };
                    for p in 0..nb {
                        let jp = loc(p);
                        for qq in 0..nb {
                            b[jp * ns + loc(qq)] += qbi[p * nb + qq];
                        }
                    }
                }
            }
        }
    }
    // K = L^T B L with Q = L L^T
    let mut l = q.clone();
    assert!(cholesky(&mut l, ns));
    // BL
    let mut bl = vec![0.0; ns * ns];
    for i in 0..ns {
        for k in 0..ns {
            let bik = b[i * ns + k];
            if bik == 0.0 {
                continue;
            }
            for j in 0..ns {
                bl[i * ns + j] += bik * l[k * ns + j];
            }
        }
    }
    let mut kmat = vec![0.0; ns * ns];
    for i in 0..ns {
        for k in 0..ns {
            let lki = l[k * ns + i];
            if lki == 0.0 {
                continue;
            }
            for j in 0..ns {
                kmat[i * ns + j] += lki * bl[k * ns + j];
            }
        }
    }
    for i in 0..ns {
        for j in (i + 1)..ns {
            let m = 0.5 * (kmat[i * ns + j] + kmat[j * ns + i]);
            kmat[i * ns + j] = m;
            kmat[j * ns + i] = m;
        }
    }
    let ev = jacobi_eigen(&mut kmat, ns);
    ev.iter().cloned().fold(f64::INFINITY, f64::min)
}

fn check(name: &str, ok: bool, detail: &str, all: &mut bool) {
    println!("{}\t{}\t{}", if ok { "PASS" } else { "FAIL" }, name, detail);
    if !ok {
        *all = false;
    }
}

fn selftest() -> bool {
    let mut all = true;
    // V1: split formula against the dense canonical correlation
    let cases: Vec<(usize, usize, f64, [usize; 4], usize, usize)> = vec![
        (2, 1, 0.0, [2, 1, 1, 1], 0, 1),
        (2, 1, 1.0, [2, 1, 1, 1], 0, 1),
        (2, 1, 4.0, [3, 1, 1, 1], 0, 1),
        (2, 1, 4.0, [3, 1, 1, 1], 0, 2),
        (2, 1, 0.25, [1, 2, 1, 1], 1, 1),
        (4, 2, 0.25, [2, 1, 1, 1], 0, 1),
        (3, 1, 0.5, [2, 1, 1, 1], 0, 1),
        (2, 1, 2.25, [1, 1, 3, 1], 2, 2),
    ];
    for (n, h, mu2, a, c, a1) in cases {
        let rc = rho_closed(n, h, mu2, &a, c, a1);
        let rd = rho_dense(n, h, mu2, &a, c, a1);
        check(
            &format!("rho n={} h={} mu2={} a={:?} c={} a1={}", n, h, mu2, a, c, a1),
            (rc - rd).abs() < 1e-9,
            &format!("closed {:.12} dense {:.12} diff {:.2e}", rc, rd, rc - rd),
            &mut all,
        );
    }
    // V2: block solve against dense (s = 3)
    {
        let mut sol = Solver::new(3, 8.0 + 0.5, 0.5);
        let q = dense_box_q([3, 3, 3, 3], 8.5);
        let mut z = vec![0.0; 81];
        for i in 0..81 {
            z[i] = ((i * 37 % 11) as f64) - 5.0;
        }
        let mut y = vec![0.0; 81];
        sol.solve(&z, &mut y);
        let mut err = 0.0f64;
        for i in 0..81 {
            let mut acc = 0.0;
            for j in 0..81 {
                acc += q[i * 81 + j] * y[j];
            }
            err = err.max((acc - z[i]).abs());
        }
        check("block solve residual (s=3)", err < 1e-13, &format!("max residual {:.2e}", err), &mut all);
    }
    // V3: dense g against the program (sym and full), r = 2, n = 2, h = 1
    for &ml in &[0.0, 4.0] {
        let cfg = make_cfg(2, 1, 2, ml);
        let gd = dense_g(&cfg);
        for &sym in &[true, false] {
            let cr = run_case(2, 1, 2, ml, sym, 120, 1e-13, 6, false);
            let ub = cr.cert.ub_cw.min(cr.cert.ub_ray);
            check(
                &format!("dense g r=2 n=2 ml={} mode={}", ml, if sym { "sym" } else { "full" }),
                gd >= cr.cert.lb - 1e-12 && gd <= ub + 1e-12,
                &format!("dense {:.12} bracket [{:.12}, {:.12}] ritz {:.12}", gd, cr.cert.lb, ub, cr.ritz),
                &mut all,
            );
        }
    }
    all
}


// ---------------------------------------------------------------------------------------------
// Engine 2 (addendum 1): orbit-only storage. No array of the size of the cube is ever allocated: vectors live on the
// orbits of sites under the hyperoctahedral group (about N^4 / 384 entries); the value at any site is read through the orbit
// of its sorted fold coordinates. Block solves are done on one representative per orbit of blocks.
// ---------------------------------------------------------------------------------------------
struct Orb {
    n: usize,
    r: usize,
    s: usize,
    nn: usize,
    d0: f64,
    c2: Vec<usize>,
    c3: Vec<usize>,
    c4: Vec<usize>,
    reps: Vec<[usize; 4]>,
    size: Vec<f64>,
    cnt: Vec<f64>,
    blocks: Vec<BlockO>,
    brep_keys: Vec<[usize; 4]>,
    mult: Vec<usize>,
}

struct BlockO {
    rep: usize,
    idx: [usize; 4],
    tab: [[u32; 40]; 4],
}

fn sort4(mut a: [usize; 4]) -> [usize; 4] {
    for i in 1..4 {
        let mut j = i;
        while j > 0 && a[j - 1] > a[j] {
            a.swap(j - 1, j);
            j -= 1;
        }
    }
    a
}

impl Orb {
    fn new(n: usize, h: usize, r: usize, d0: f64) -> Orb {
        let s = n + h;
        assert!(s <= 40);
        let nn = r * n + h;
        let f = (nn + 1) / 2;
        let mut c2 = vec![0usize; f + 4];
        let mut c3 = vec![0usize; f + 4];
        let mut c4 = vec![0usize; f + 4];
        for x in 0..f + 4 {
            c2[x] = x * (x + 1) / 2;
            c3[x] = x * (x + 1) * (x + 2) / 6;
            c4[x] = x * (x + 1) * (x + 2) * (x + 3) / 24;
        }
        let mut reps = Vec::new();
        let mut size = Vec::new();
        for d in 0..f {
            for c in 0..=d {
                for b in 0..=c {
                    for a in 0..=b {
                        reps.push([a, b, c, d]);
                        // size: orderings of the multiset times the sign choices
                        let v = [a, b, c, d];
                        let mut perms = 24.0;
                        let mut run = 1.0;
                        for k in 1..4 {
                            if v[k] == v[k - 1] {
                                run += 1.0;
                            } else {
                                perms /= (1..=(run as usize)).product::<usize>() as f64;
                                run = 1.0;
                            }
                        }
                        perms /= (1..=(run as usize)).product::<usize>() as f64;
                        let mut sg = 1.0;
                        for k in 0..4 {
                            if v[k] != nn - 1 - v[k] {
                                sg *= 2.0;
                            }
                        }
                        size.push(perms * sg);
                    }
                }
            }
        }
        let mut cnt = vec![0.0; nn];
        for x in 0..nn {
            for i in 0..r {
                if n * i <= x && x <= n * i + s - 1 {
                    cnt[x] += 1.0;
                }
            }
        }
        // blocks
        let fb = (r + 1) / 2;
        let mut brep_keys = Vec::new();
        for d in 0..fb {
            for c in 0..=d {
                for b in 0..=c {
                    for a in 0..=b {
                        brep_keys.push([a, b, c, d]);
                    }
                }
            }
        }
        let mut mult = vec![0usize; brep_keys.len()];
        let mut blocks = Vec::new();
        for i0 in 0..r {
            for i1 in 0..r {
                for i2 in 0..r {
                    for i3 in 0..r {
                        let idx = [i0, i1, i2, i3];
                        let mut fold = [0usize; 4];
                        let mut flip = [false; 4];
                        for k in 0..4 {
                            fold[k] = idx[k].min(r - 1 - idx[k]);
                            flip[k] = idx[k] > r - 1 - idx[k];
                        }
                        let mut order = [0usize, 1, 2, 3];
                        order.sort_by_key(|&k| fold[k]);
                        let mut pi = [0usize; 4];
                        for (p, &k) in order.iter().enumerate() {
                            pi[k] = p;
                        }
                        let key = sort4(fold);
                        let rk = key[0] + c2[key[1]] + c3[key[2]] + c4[key[3]];
                        // rank equals position in brep_keys (same enumeration order)
                        let rep = rk;
                        mult[rep] += 1;
                        let mut tab = [[0u32; 40]; 4];
                        for k in 0..4 {
                            let stride = s.pow((3 - pi[k]) as u32);
                            for a in 0..s {
                                let c = if flip[k] { s - 1 - a } else { a };
                                tab[k][a] = (c * stride) as u32;
                            }
                        }
                        blocks.push(BlockO { rep, idx, tab });
                    }
                }
            }
        }
        Orb { n, r, s, nn, d0, c2, c3, c4, reps, size, cnt, blocks, brep_keys, mult }
    }

    #[inline]
    fn oid(&self, x: [usize; 4]) -> usize {
        let nn1 = self.nn - 1;
        let k = sort4([x[0].min(nn1 - x[0]), x[1].min(nn1 - x[1]), x[2].min(nn1 - x[2]), x[3].min(nn1 - x[3])]);
        k[0] + self.c2[k[1]] + self.c3[k[2]] + self.c4[k[3]]
    }

    // blocks that contain the site x, as linear indices into self.blocks
    fn blocks_containing(&self, x: [usize; 4], out: &mut Vec<usize>) {
        out.clear();
        let (n, s, r) = (self.n, self.s, self.r);
        let mut lo = [0usize; 4];
        let mut hi = [0usize; 4];
        for k in 0..4 {
            // n i <= x <= n i + s - 1  <=>  ceil((x - s + 1)/n) <= i <= floor(x/n)
            let l = if x[k] + 1 > s { (x[k] + 1 - s + n - 1) / n } else { 0 };
            lo[k] = l;
            hi[k] = (x[k] / n).min(r - 1);
        }
        for i0 in lo[0]..=hi[0] {
            for i1 in lo[1]..=hi[1] {
                for i2 in lo[2]..=hi[2] {
                    for i3 in lo[3]..=hi[3] {
                        out.push(((i0 * r + i1) * r + i2) * r + i3);
                    }
                }
            }
        }
    }

    fn local_index(&self, bi: usize, x: [usize; 4]) -> usize {
        let b = &self.blocks[bi];
        let n = self.n;
        (b.tab[0][x[0] - n * b.idx[0]] + b.tab[1][x[1] - n * b.idx[1]] + b.tab[2][x[2] - n * b.idx[2]] + b.tab[3][x[3] - n * b.idx[3]]) as usize
    }

    fn block_contains(&self, bi: usize, x: [usize; 4]) -> bool {
        let b = &self.blocks[bi];
        for k in 0..4 {
            let lo = self.n * b.idx[k];
            if x[k] < lo || x[k] > lo + self.s - 1 {
                return false;
            }
        }
        true
    }
}

struct Ctx2 {
    o: Orb,
    sol: Solver,
    ys: Vec<Vec<f64>>,
    z: Vec<f64>,
}

fn new_ctx2(n: usize, h: usize, r: usize, ml: f64) -> Ctx2 {
    let cfg = make_cfg_nofull(n, h, r, ml);
    let o = Orb::new(n, h, r, cfg.0);
    let sol = Solver::new(n + h, cfg.0, cfg.1);
    let ys = vec![vec![0.0; sol.n]; o.brep_keys.len()];
    Ctx2 { o, z: vec![0.0; sol.n], sol, ys }
}

fn make_cfg_nofull(n: usize, _h: usize, _r: usize, ml: f64) -> (f64, f64) {
    let d0 = 8.0 + (ml / n as f64) * (ml / n as f64);
    (d0, d0 - 8.0)
}

fn op_q2(c: &Ctx2, v: &[f64], out: &mut [f64]) {
    let o = &c.o;
    for (id, x) in o.reps.iter().enumerate() {
        let mut acc = o.d0 * v[id];
        for k in 0..4 {
            if x[k] > 0 {
                let mut y = *x;
                y[k] -= 1;
                acc -= v[o.oid(y)];
            }
            if x[k] + 1 < o.nn {
                let mut y = *x;
                y[k] += 1;
                acc -= v[o.oid(y)];
            }
        }
        out[id] = acc;
    }
}

fn gather2(o: &Orb, v: &[f64], key: [usize; 4], z: &mut [f64]) {
    let s = o.s;
    let base = [o.n * key[0], o.n * key[1], o.n * key[2], o.n * key[3]];
    let mut l = 0usize;
    for a0 in 0..s {
        for a1 in 0..s {
            for a2 in 0..s {
                for a3 in 0..s {
                    z[l] = v[o.oid([base[0] + a0, base[1] + a1, base[2] + a2, base[3] + a3])];
                    l += 1;
                }
            }
        }
    }
}

fn op_b2(c: &mut Ctx2, q: &[f64], out: &mut [f64]) {
    for b in 0..c.o.brep_keys.len() {
        gather2(&c.o, q, c.o.brep_keys[b], &mut c.z);
        c.sol.solve(&c.z, &mut c.ys[b]);
    }
    let mut bl = Vec::new();
    for (id, x) in c.o.reps.iter().enumerate() {
        c.o.blocks_containing(*x, &mut bl);
        let mut acc = 0.0;
        for &bi in &bl {
            acc += c.ys[c.o.blocks[bi].rep][c.o.local_index(bi, *x)];
        }
        out[id] = acc;
    }
}

fn wsum2(o: &Orb, a: &[f64], b: &[f64]) -> f64 {
    let mut s = 0.0;
    for i in 0..a.len() {
        s += o.size[i] * a[i] * b[i];
    }
    s
}

fn lanczos2(c: &mut Ctx2, start: Vec<f64>, m: usize, tol: f64, max_cycles: usize, verbose: bool) -> LanczosOut {
    let no = c.o.size.len();
    let mut cur = start;
    let mut total = 0usize;
    let mut last: Option<LanczosOut> = None;
    let mut qt = vec![0.0; no];
    let mut qk = vec![0.0; no];
    for cycle in 0..max_cycles {
        op_q2(c, &cur, &mut qt);
        let nrm = wsum2(&c.o, &cur, &qt).sqrt();
        for v in cur.iter_mut() {
            *v /= nrm;
        }
        let mut ws: Vec<Vec<f64>> = vec![cur.clone()];
        let mut diag: Vec<f64> = Vec::new();
        let mut off: Vec<f64> = Vec::new();
        let mut res = f64::INFINITY;
        let mut theta = f64::INFINITY;
        let mut x_best: Vec<f64> = Vec::new();
        for k in 0..m {
            op_q2(c, &ws[k], &mut qk);
            let mut t = vec![0.0; no];
            op_b2(c, &qk, &mut t);
            let mut alpha = 0.0;
            for _pass in 0..2 {
                op_q2(c, &t, &mut qt);
                let mut cfs = vec![0.0; k + 1];
                for j in 0..=k {
                    cfs[j] = wsum2(&c.o, &ws[j], &qt);
                }
                alpha += cfs[k];
                for j in 0..=k {
                    for o in 0..no {
                        t[o] -= cfs[j] * ws[j][o];
                    }
                }
            }
            diag.push(alpha);
            op_q2(c, &t, &mut qt);
            let beta = wsum2(&c.o, &t, &qt).max(0.0).sqrt();
            let (th, x) = tridiag_smallest(&diag, &off);
            theta = th;
            res = beta * x[k].abs();
            x_best = x;
            total += 1;
            if verbose && (k % 20 == 19) {
                eprintln!("   cycle {} step {} theta {:.15} res {:.3e}", cycle, k + 1, th, res);
            }
            if res < tol || beta < 1e-14 || k + 1 == m {
                break;
            }
            off.push(beta);
            for o in 0..no {
                t[o] /= beta;
            }
            ws.push(t);
        }
        let mut rv = vec![0.0; no];
        for (j, xj) in x_best.iter().enumerate() {
            for o in 0..no {
                rv[o] += xj * ws[j][o];
            }
        }
        if verbose {
            eprintln!(" cycle {} done: theta {:.15} res {:.3e} total steps {}", cycle, theta, res, total);
        }
        cur = rv.clone();
        last = Some(LanczosOut { theta, w: rv, res, steps: total });
        if res < tol {
            break;
        }
    }
    last.unwrap()
}

fn certify2(c: &mut Ctx2, wred: &[f64], floor_rel: f64) -> Cert {
    let no = c.o.size.len();
    let s = c.o.s;
    let n = c.o.n;
    let mut q = vec![0.0; no];
    op_q2(c, wred, &mut q);
    let mut sgn = 0.0;
    for o in 0..no {
        sgn += c.o.size[o] * q[o];
    }
    let sg = if sgn < 0.0 { -1.0 } else { 1.0 };
    let mut w = wred.to_vec();
    let mut cmax = 0.0f64;
    for o in 0..no {
        q[o] *= sg;
        w[o] *= sg;
        cmax = cmax.max(q[o]);
    }
    // Rayleigh quotient with exact residual correction
    let mut num = 0.0;
    let mut y = vec![0.0; c.sol.n];
    let mut qy = vec![0.0; c.sol.n];
    for b in 0..c.o.brep_keys.len() {
        gather2(&c.o, &q, c.o.brep_keys[b], &mut c.z);
        c.sol.solve(&c.z, &mut y);
        let qy_max = c.sol.apply_q_local(&y, &mut qy);
        let zy = dot_c(&c.z, &y);
        let yqy = dot_c(&y, &qy);
        let mut r2 = 0.0;
        for l in 0..c.sol.n {
            let r = c.z[l] - qy[l];
            r2 += r * r;
        }
        let rt = r2.sqrt() + (c.sol.n as f64).sqrt() * 12.0 * U * qy_max;
        num += c.o.mult[b] as f64 * (2.0 * zy - yqy + 2.0 * rt * rt / c.sol.lam_min);
    }
    let mut den = 0.0;
    for o in 0..no {
        den += c.o.size[o] * w[o] * q[o];
    }
    let ub_ray = (num * (1.0 + 1e-12)) / (den * (1.0 - 1e-12));
    // positive vector
    let floor = floor_rel * cmax;
    let mut nonpos = 0usize;
    for o in 0..no {
        if q[o] <= 0.0 {
            nonpos += 1;
            q[o] = floor;
        }
    }
    // block solves of c with margins
    let invn = ((s + 1) * (s + 1)) as f64 / 8.0;
    let nb = c.o.brep_keys.len();
    let mut ylo: Vec<Vec<f64>> = Vec::with_capacity(nb);
    let mut yhi: Vec<Vec<f64>> = Vec::with_capacity(nb);
    let mut yerr_max = 0.0f64;
    for b in 0..nb {
        gather2(&c.o, &q, c.o.brep_keys[b], &mut c.z);
        c.sol.solve(&c.z, &mut y);
        let qy_max = c.sol.apply_q_local(&y, &mut qy);
        let mut rmax = 0.0f64;
        for l in 0..c.sol.n {
            rmax = rmax.max((c.z[l] - qy[l]).abs());
        }
        let yerr = invn * (rmax + 12.0 * U * qy_max);
        yerr_max = yerr_max.max(yerr);
        ylo.push(y.iter().map(|v| (v - yerr).max(0.0)).collect());
        yhi.push(y.iter().map(|v| v + yerr).collect());
    }
    let nn = c.o.nn;
    let mut lb = f64::INFINITY;
    let mut ub = f64::NEG_INFINITY;
    let mut minc_rel = f64::INFINITY;
    let mut argmin = 0usize;
    let mut bl = Vec::new();
    for (id, x) in c.o.reps.iter().enumerate() {
        let mut slo = 0.0;
        let mut shi = 0.0;
        let mut touched = false;
        for k in 0..4 {
            for &dir in &[-1i64, 1i64] {
                let xa = x[k] as i64 + dir;
                if xa < 0 || xa >= nn as i64 {
                    continue;
                }
                let mut a = *x;
                a[k] = xa as usize;
                c.o.blocks_containing(a, &mut bl);
                for &bi in &bl {
                    if !c.o.block_contains(bi, *x) {
                        let li = c.o.local_index(bi, a);
                        let rp = c.o.blocks[bi].rep;
                        slo += ylo[rp][li];
                        shi += yhi[rp][li];
                        touched = true;
                    }
                }
            }
        }
        let m = c.o.cnt[x[0]] * c.o.cnt[x[1]] * c.o.cnt[x[2]] * c.o.cnt[x[3]];
        let cj = q[id];
        let rho_lo = m - (shi * (1.0 + 24.0 * U)) / cj * (1.0 + 4.0 * U);
        let rho_hi = m - (slo * (1.0 - 24.0 * U)) / cj * (1.0 - 4.0 * U);
        if rho_lo < lb {
            lb = rho_lo;
            argmin = id;
        }
        if touched {
            minc_rel = minc_rel.min(cj / cmax);
            if rho_hi > ub {
                ub = rho_hi;
            }
        }
    }
    let _ = n;
    lb -= 1e-13;
    ub += 1e-13;
    Cert { lb, ub_cw: ub, ub_ray, yerr: yerr_max, nonpos, argmin, minc_rel }
}

fn run_case2(n: usize, h: usize, r: usize, ml: f64, m: usize, tol: f64, cycles: usize, verbose: bool) -> CaseRes {
    let t0 = Instant::now();
    let mut c = new_ctx2(n, h, r, ml);
    let no = c.o.size.len();
    let start = vec![1.0; no];
    let lo = lanczos2(&mut c, start, m, tol, cycles, verbose);
    let cert = certify2(&mut c, &lo.w, 1e-14);
    CaseRes { ritz: lo.theta, res: lo.res, steps: lo.steps, cert, secs: t0.elapsed().as_secs_f64(), norb: no }
}

fn plan_bytes2(n: usize, h: usize, r: usize, m: usize) -> f64 {
    let nn = r * n + h;
    let f = ((nn + 1) / 2) as f64;
    let norb = f * (f + 1.0) * (f + 2.0) * (f + 3.0) / 24.0;
    let s = (n + h) as f64;
    let fb = ((r + 1) / 2) as f64;
    let nbrep = fb * (fb + 1.0) * (fb + 2.0) * (fb + 3.0) / 24.0;
    // basis (m vectors) + ~12 orbit-sized work vectors + block arrays (reps x 3 s^4 x 8) + solver
    (m as f64 + 12.0) * norb * 8.0 + nbrep * 3.0 * s.powi(4) * 8.0 + 4.0 * s.powi(4) * 8.0 + (r as f64).powi(4) * 400.0 + 2.0e7
}

fn run_tagged2(tag: &str, r: usize, n: usize, ml: f64, m: usize) {
    let h = n / 2;
    let mut m = m;
    let mut plan = plan_bytes2(n, h, r, m);
    if plan > 420e6 {
        m = 40;
        plan = plan_bytes2(n, h, r, m);
    }
    if plan > 420e6 {
        println!("{}\tr={}\tn={}\th={}\tml={}\tMEMORY-LIMIT\tplanned {:.0} MB", tag, r, n, h, ml, plan / 1e6);
        return;
    }
    let cr = run_case2(n, h, r, ml, m, 1e-12, 14, false);
    print_case(tag, n, h, r, ml, true, &cr);
    let thr = threshold(r);
    if !thr.is_nan() {
        let ub = cr.cert.ub_cw.min(cr.cert.ub_ray);
        let v = if cr.cert.lb > thr { "PASS" } else if ub < thr { "FAIL" } else { "INDETERMINATE" };
        println!("VERDICT\t{}\tr={}\tn={}\tml={}\tthreshold={:.9}\tg_lb={:.9}\tg_ub={:.9}", v, r, n, ml, thr, cr.cert.lb, ub);
    }
}

// ---------------------------------------------------------------------------------------------
// Registered modes
// ---------------------------------------------------------------------------------------------
// Thresholds of Theorem 4.1 of YM-R552star (exact rationals).
fn threshold(r: usize) -> f64 {
    match r {
        6 => 37388479795.0 / 43172762984.0,
        7 => 39917366858579.0 / 55481353566432.0,
        8 => 255567258048.0 / 422323349053.0,
        _ => f64::NAN,
    }
}

fn plan_bytes(n: usize, h: usize, r: usize, m: usize) -> f64 {
    let nn = (r * n + h) as f64;
    let nsite = nn * nn * nn * nn;
    let f = ((r * n + h + 1) / 2) as f64;
    let norb = f * (f + 1.0) * (f + 2.0) * (f + 3.0) / 24.0;
    nsite * 44.0 + 2.0 * m as f64 * norb * 8.0 + 2.0e7
}

fn run_tagged(tag: &str, r: usize, n: usize, ml: f64, sym: bool) {
    let h = n / 2;
    let m = 150;
    let plan = plan_bytes(n, h, r, m);
    if plan > 420e6 {
        println!("{}\tr={}\tn={}\th={}\tml={}\tMEMORY-LIMIT\tplanned {:.0} MB", tag, r, n, h, ml, plan / 1e6);
        return;
    }
    let cr = run_case(n, h, r, ml, sym, m, 1e-12, 8, false);
    print_case(tag, n, h, r, ml, sym, &cr);
    let thr = threshold(r);
    if !thr.is_nan() {
        let ub = cr.cert.ub_cw.min(cr.cert.ub_ray);
        let v = if cr.cert.lb > thr { "PASS" } else if ub < thr { "FAIL" } else { "INDETERMINATE" };
        println!("VERDICT\t{}\tr={}\tn={}\tml={}\tthreshold={:.9}\tg_lb={:.9}\tg_ub={:.9}", v, r, n, ml, thr, cr.cert.lb, ub);
    }
}

fn controls() {
    // D1 certified brackets (n = 2): r, ml, lb, ub
    let d1: [(usize, f64, f64, f64); 15] = [
        (2, 0.0, 0.7097945, 0.7105050),
        (2, 1.0, 0.7627247, 0.7634882),
        (2, 2.0, 0.8534427, 0.8542970),
        (2, 4.0, 0.9515051, 0.9524576),
        (2, 8.0, 0.9911155, 0.9921076),
        (3, 0.0, 0.5168892, 0.5174066),
        (3, 1.0, 0.6227107, 0.6233341),
        (3, 2.0, 0.7879615, 0.7887503),
        (3, 4.0, 0.9350077, 0.9359436),
        (3, 8.0, 0.9880984, 0.9890875),
        (4, 0.0, 0.3770889, 0.3774664),
        (4, 1.0, 0.5247378, 0.5252630),
        (4, 2.0, 0.7493555, 0.7501056),
        (4, 4.0, 0.9274343, 0.9283627),
        (4, 8.0, 0.9866578, 0.9876454),
    ];
    for (r, ml, lb, ub) in d1.iter() {
        let cr = run_case(2, 1, *r, *ml, true, 150, 1e-12, 8, false);
        print_case("CTRL-D1", 2, 1, *r, *ml, true, &cr);
        let inside = cr.ritz >= *lb && cr.ritz <= *ub && cr.cert.lb >= *lb - 1e-9 && cr.cert.ub_cw.min(cr.cert.ub_ray) <= *ub + 1e-9;
        println!("CHECK\t{}\tD1 r={} ml={} bracket [{},{}] contains [{:.9},{:.9}]", if inside { "PASS" } else { "FAIL" }, r, ml, lb, ub, cr.cert.lb, cr.cert.ub_cw.min(cr.cert.ub_ray));
    }
    // D2 g_4 (midpoint values and printed widths)
    let d2: [(usize, f64, f64, f64); 11] = [
        (2, 0.0, 0.377466411, 1e-8),
        (2, 4.0, 0.928362672, 1e-8),
        (2, 8.0, 0.98764542, 1e-7),
        (2, 16.0, 0.9987, 1e-4),
        (4, 0.0, 0.304109018, 1e-8),
        (4, 4.0, 0.9208888, 1e-7),
        (4, 8.0, 0.99134669, 1e-7),
        (4, 16.0, 0.9995, 1e-4),
        (6, 4.0, 0.9069545, 1e-7),
        (6, 8.0, 0.99171561, 1e-7),
        (6, 16.0, 0.99974, 1e-4),
    ];
    for (n, ml, val, tol) in d2.iter() {
        let h = n / 2;
        let cr = run_case(*n, h, 4, *ml, true, 150, 1e-12, 8, false);
        print_case("CTRL-D2", *n, h, 4, *ml, true, &cr);
        let ok = (cr.ritz - val).abs() <= *tol;
        println!("CHECK\t{}\tD2 g_4 n={} ml={} published {} computed {:.9} tol {}", if ok { "PASS" } else { "FAIL" }, n, ml, val, cr.ritz, tol);
    }
}

fn sector() {
    // symmetric-sector Lanczos against the full-space Lanczos from a random start, and the certificate
    let list: [(usize, usize, f64); 7] = [(2, 2, 0.0), (2, 2, 4.0), (3, 2, 0.0), (3, 2, 4.0), (4, 2, 4.0), (3, 4, 4.0), (3, 4, 0.0)];
    for (r, n, ml) in list.iter() {
        let h = n / 2;
        let a = run_case(*n, h, *r, *ml, true, 150, 1e-12, 8, false);
        let b = run_case(*n, h, *r, *ml, false, 150, 1e-12, 12, false);
        print_case("SECTOR", *n, h, *r, *ml, true, &a);
        print_case("SECTOR", *n, h, *r, *ml, false, &b);
        let ok = (a.ritz - b.ritz).abs() < 1e-9 && b.ritz >= a.cert.lb - 1e-12 && a.ritz <= b.cert.ub_cw.min(b.cert.ub_ray) + 1e-12;
        println!("CHECK\t{}\tsector r={} n={} ml={}: sym ritz {:.12} full ritz {:.12} diff {:.2e}; full ritz >= sym CW lower bound {:.12}", if ok { "PASS" } else { "FAIL" }, r, n, ml, a.ritz, b.ritz, a.ritz - b.ritz, a.cert.lb);
    }
}

fn grid() {
    println!("# main grid: r = 6 at ml 3,4,5,6,8,9; r = 7, 8 at ml 2..6; n = 2, 4 (all), n = 8 (r = 6)");
    for &n in &[2usize, 4, 8] {
        for &ml in &[3.0, 4.0, 5.0, 6.0, 8.0, 9.0] {
            if n <= 8 {
                run_tagged("MAIN", 6, n, ml, true);
            }
        }
    }
    for &r in &[7usize, 8] {
        for &n in &[2usize, 4] {
            for &ml in &[2.0, 3.0, 4.0, 5.0, 6.0] {
                run_tagged("MAIN", r, n, ml, true);
            }
        }
    }
    println!("# massless controls");
    for &r in &[6usize, 7, 8] {
        for &n in &[2usize, 4] {
            run_tagged("ZERO", r, n, 0.0, true);
        }
    }
    run_tagged("ZERO", 6, 8, 0.0, true);
    println!("# split angles");
    for &n in &[2usize, 4, 8] {
        for &ml in &[0.0, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 9.0] {
            let h = n / 2;
            print_splits(n, h, ml, 6, threshold(6));
            print_splits(n, h, ml, 7, threshold(7));
            print_splits(n, h, ml, 8, threshold(8));
        }
    }
}

fn ext() {
    println!("# E1: n = 6 for the main grid");
    for &ml in &[3.0, 4.0, 5.0, 6.0, 8.0, 9.0] {
        run_tagged("EXT1", 6, 6, ml, true);
    }
    for &r in &[7usize, 8] {
        for &ml in &[2.0, 3.0, 4.0, 5.0, 6.0] {
            run_tagged("EXT1", r, 6, ml, true);
        }
    }
    for &r in &[6usize, 7, 8] {
        run_tagged("EXT1", r, 6, 0.0, true);
    }
    println!("# E2: mesh study of the cube gate at ml = 4 and ml = 0, small r");
    for &r in &[2usize, 3, 4] {
        for &n in &[2usize, 4, 6, 8, 12, 16] {
            for &ml in &[0.0, 4.0] {
                run_tagged("EXT2", r, n, ml, true);
            }
        }
    }
}

// E3: smallest ml (to 0.01) with certified g_lb > threshold, by bisection on [0, 16]; assumes monotonicity (checked at ends)
fn crit(r: usize, n: usize) {
    let h = n / 2;
    let thr = threshold(r);
    let f = |ml: f64| -> (f64, f64) {
        let cr = run_case(n, h, r, ml, true, 150, 1e-12, 8, false);
        (cr.cert.lb, cr.cert.ub_cw.min(cr.cert.ub_ray))
    };
    let (mut lo, mut hi) = (0.0f64, 16.0f64);
    let (lb_lo, _) = f(lo);
    let (lb_hi, _) = f(hi);
    if !(lb_lo <= thr && lb_hi > thr) {
        println!("CRIT\tr={}\tn={}\tendpoints do not bracket: g_lb(0)={:.6} g_lb(16)={:.6}", r, n, lb_lo, lb_hi);
        return;
    }
    while hi - lo > 0.005 {
        let mid = 0.5 * (lo + hi);
        let (lb, _) = f(mid);
        if lb > thr {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    let (lbh, ubh) = f(hi);
    let (lbl, ubl) = f(lo);
    println!(
        "CRIT\tr={}\tn={}\tthreshold={:.9}\tml_pass_lb={:.4} (g_lb {:.9}, g_ub {:.9})\tml_below={:.4} (g_lb {:.9}, g_ub {:.9})",
        r, n, thr, hi, lbh, ubh, lo, lbl, ubl
    );
}


fn grid2() {
    println!("# engine 2 repeat of the main grid (cross-check of engine 1)");
    for &n in &[2usize, 4, 8] {
        for &ml in &[3.0, 4.0, 5.0, 6.0, 8.0, 9.0] {
            run_tagged2("MAIN2", 6, n, ml, 150);
        }
    }
    for &r in &[7usize, 8] {
        for &n in &[2usize, 4] {
            for &ml in &[2.0, 3.0, 4.0, 5.0, 6.0] {
                run_tagged2("MAIN2", r, n, ml, 150);
            }
        }
    }
    for &r in &[6usize, 7, 8] {
        for &n in &[2usize, 4] {
            run_tagged2("ZERO2", r, n, 0.0, 150);
        }
    }
    run_tagged2("ZERO2", 6, 8, 0.0, 150);
}

fn ext2() {
    println!("# E4: r = 6, n = 12 and 16; r = 7, 8, n = 8 and 12 (engine 2)");
    for &ml in &[4.0, 5.0, 3.0, 6.0, 8.0, 9.0] {
        run_tagged2("EXT3", 6, 12, ml, 100);
    }
    for &r in &[7usize, 8] {
        for &ml in &[3.0, 2.0, 4.0, 5.0, 6.0] {
            run_tagged2("EXT3", r, 8, ml, 100);
        }
    }
    for &r in &[7usize, 8] {
        for &ml in &[3.0, 2.0, 4.0, 5.0, 6.0] {
            run_tagged2("EXT3", r, 12, ml, 100);
        }
    }
    for &ml in &[4.0, 5.0, 3.0, 6.0, 8.0, 9.0] {
        run_tagged2("EXT3", 6, 16, ml, 100);
    }
    for &r in &[6usize, 7, 8] {
        for &n in &[6usize, 8, 12] {
            if !(r == 6 && n == 8) && !(r == 6 && n == 6) {
                run_tagged2("ZERO3", r, n, 0.0, 100);
            }
        }
    }
    run_tagged2("ZERO3", 6, 12, 0.0, 100);
    run_tagged2("ZERO3", 6, 16, 0.0, 100);
    println!("# E5: mesh study at small r (m l = 0 and 4), n up to 24");
    for &r in &[2usize, 3, 4] {
        for &n in &[12usize, 16, 24] {
            for &ml in &[4.0, 0.0] {
                run_tagged2("EXT4", r, n, ml, 100);
            }
        }
    }
}

// smallest ml (to 0.005) with certified g_lb > threshold, engine 2
fn crit2(r: usize, n: usize) {
    let h = n / 2;
    let thr = threshold(r);
    let f = |ml: f64| -> (f64, f64) {
        let cr = run_case2(n, h, r, ml, 100, 1e-12, 14, false);
        (cr.cert.lb, cr.cert.ub_cw.min(cr.cert.ub_ray))
    };
    let (mut lo, mut hi) = (0.0f64, 16.0f64);
    let (lb_lo, _) = f(lo);
    let (lb_hi, _) = f(hi);
    if !(lb_lo <= thr && lb_hi > thr) {
        println!("CRIT\tr={}\tn={}\tendpoints do not bracket: g_lb(0)={:.6} g_lb(16)={:.6}", r, n, lb_lo, lb_hi);
        return;
    }
    while hi - lo > 0.005 {
        let mid = 0.5 * (lo + hi);
        let (lb, _) = f(mid);
        if lb > thr {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    let (lbh, ubh) = f(hi);
    let (lbl, ubl) = f(lo);
    println!(
        "CRIT\tr={}\tn={}\tthreshold={:.9}\tml_pass_lb={:.4} (g_lb {:.9}, g_ub {:.9})\tml_below={:.4} (g_lb {:.9}, g_ub {:.9})",
        r, n, thr, hi, lbh, ubh, lo, lbl, ubl
    );
}


fn splits_limit() {
    // closed-form split products for fine meshes (no lattice computation): the mesh limit of the split form
    for &n in &[16usize, 32, 64, 128, 256, 1024] {
        for &ml in &[3.0, 4.0, 5.0, 6.0, 8.0, 9.0] {
            let h = n / 2;
            print_splits(n, h, ml, 6, threshold(6));
            print_splits(n, h, ml, 7, threshold(7));
            print_splits(n, h, ml, 8, threshold(8));
        }
    }
}


// consistency check (ii): rho <= exp(-kappa_0 (h + 1)), kappa_0 = 2 arcsinh(mu / 2), for every angle on the paths of sides 6, 7, 8
fn check_ii() {
    let mut total = 0usize;
    let mut viol = 0usize;
    let mut maxratio = 0.0f64;
    let mut worst = String::new();
    for &n in &[2usize, 4, 8, 16, 32, 64, 128, 256, 1024] {
        for &ml in &[2.0f64, 3.0, 4.0, 5.0, 6.0, 8.0, 9.0] {
            let h = n / 2;
            let mu = ml / n as f64;
            let mu2 = mu * mu;
            let kappa0 = 2.0 * (mu / 2.0).asinh();
            let bound = (-kappa0 * (h as f64 + 1.0)).exp();
            for &side in &[6usize, 7, 8] {
                let mut memo = HashMap::new();
                let _ = split_value(n, h, mu2, [side; 4], &mut memo);
                // every angle in the tree: all boxes in the memo that are not leaves
                for (a, _) in memo.iter() {
                    let mut c = 4;
                    for k in 0..4 {
                        if a[k] > 1 {
                            c = k;
                            break;
                        }
                    }
                    if c == 4 {
                        continue;
                    }
                    let a1 = (a[c] + 1) / 2;
                    let rho = rho_closed(n, h, mu2, a, c, a1);
                    total += 1;
                    let ratio = rho / bound;
                    if ratio > maxratio {
                        maxratio = ratio;
                        worst = format!("side={} n={} ml={} box={:?} cut coordinate {} rho={:.6e} bound={:.6e}", side, n, ml, a, c, rho, bound);
                    }
                    if rho > bound * (1.0 + 1e-12) {
                        viol += 1;
                    }
                }
            }
        }
    }
    println!("CHECK-II\t{}\t{} angles checked, {} violations of rho <= exp(-kappa_0 (h+1)); largest ratio rho/bound = {:.4} at {}", if viol == 0 { "PASS" } else { "FAIL" }, total, viol, maxratio, worst);
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let cmd = if args.len() > 1 { args[1].as_str() } else { "" };
    match cmd {
        "--selftest" => {
            let ok = selftest();
            println!("{}", if ok { "SELFTEST PASS" } else { "SELFTEST FAIL" });
        }
        "--controls" => controls(),
        "--case2" => {
            let r: usize = args[2].parse().unwrap();
            let n: usize = args[3].parse().unwrap();
            let ml: f64 = args[4].parse().unwrap();
            let m: usize = if args.len() > 5 { args[5].parse().unwrap() } else { 150 };
            let cr = run_case2(n, n / 2, r, ml, m, 1e-12, 10, std::env::var("G6_VERBOSE").is_ok());
            print_case("CASE2", n, n / 2, r, ml, true, &cr);
        }
        "--tag2" => {
            // --tag2 TAG r n ml [m]
            let r: usize = args[3].parse().unwrap();
            let n: usize = args[4].parse().unwrap();
            let ml: f64 = args[5].parse().unwrap();
            let m: usize = if args.len() > 6 { args[6].parse().unwrap() } else { 150 };
            run_tagged2(&args[2], r, n, ml, m);
        }
        "--sector" => sector(),
        "--grid" => grid(),
        "--grid2" => grid2(),
        "--check-ii" => check_ii(),
        "--splits-limit" => splits_limit(),
        "--ext2" => ext2(),
        "--crit2" => {
            let r: usize = args[2].parse().unwrap();
            let n: usize = args[3].parse().unwrap();
            crit2(r, n);
        }
        "--ext" => ext(),
        "--crit" => {
            let r: usize = args[2].parse().unwrap();
            let n: usize = args[3].parse().unwrap();
            crit(r, n);
        }
        "--case" => {
            // --case r n ml [full] [m] [tol] [cycles]
            let r: usize = args[2].parse().unwrap();
            let n: usize = args[3].parse().unwrap();
            let ml: f64 = args[4].parse().unwrap();
            let sym = !(args.len() > 5 && args[5] == "full");
            let m: usize = if args.len() > 6 { args[6].parse().unwrap() } else { 120 };
            let tol: f64 = if args.len() > 7 { args[7].parse().unwrap() } else { 1e-12 };
            let cycles: usize = if args.len() > 8 { args[8].parse().unwrap() } else { 6 };
            let h = n / 2;
            let cr = run_case(n, h, r, ml, sym, m, tol, cycles, std::env::var("G6_VERBOSE").is_ok());
            print_case("CASE", n, h, r, ml, sym, &cr);
        }
        "--splits" => {
            // --splits n ml
            let n: usize = args[2].parse().unwrap();
            let ml: f64 = args[3].parse().unwrap();
            let h = n / 2;
            print_splits(n, h, ml, 6, threshold(6));
            print_splits(n, h, ml, 7, threshold(7));
            print_splits(n, h, ml, 8, threshold(8));
        }
        _ => {
            eprintln!("usage: --selftest | --controls | --sector | --grid | --ext | --crit r n | --case r n ml [full] [m] [tol] [cycles] | --splits n ml");
        }
    }
}
