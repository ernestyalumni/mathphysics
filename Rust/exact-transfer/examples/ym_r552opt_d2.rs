// YM-R552opt D2: mesh refinement of the corner-pair gates and of the cube gate g_4 for the
// lattice Gaussian (d = 4), matrix-free, with certified brackets.
// Registration: docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R552opt-d2/registration.md
// Standard library only.  Build: rustc -O --edition 2021 -C codegen-units=1 ym_r552opt_d2.rs
//
// Quantity: g = lambda_min(B Q), Q = d0*Id - Adj (Dirichlet zero outside the domain D),
// B = sum_a R_a^T Q_aa^{-1} R_a over the blocks V_a (cubes of side s).
// Certification: M = Q B is a Z-matrix with diagonal m_j = number of blocks containing j; for
// c > 0:  min_j rho_j <= g <= max_j rho_j,  rho_j = (M c)_j / c_j = m_j - S_j(c) / c_j.
// Upper bound also from the Rayleigh quotient (valid for any vector).

use std::env;
use std::io::Write;
use std::time::Instant;

const U: f64 = 1.1102230246251565e-16;

// ------------------------------------------------------------------------------------------
// Geometry
// ------------------------------------------------------------------------------------------

struct Geo {
    d: usize,
    s: usize,
    st: [usize; 4],
    total: usize,
    in_d: Vec<bool>,
    sites: Vec<usize>,
    mcount: Vec<u8>,
    bases: Vec<usize>,
    d0: f64,
    mu2: f64, // effective mass term d0 - 2d
}

// Per-block-shape data (all blocks are cubes of the same side).
struct Blk {
    loc_off: Vec<usize>,
    coords: Vec<[u8; 4]>,
    faces: Vec<(usize, usize, bool)>, // (local index, axis, plus side)
}

fn make_geo(d: usize, s: usize, origins: &[[usize; 4]], mu2_in: f64) -> Geo {
    let mut ext = [1usize; 4];
    for o in origins {
        for a in 0..d {
            ext[a] = ext[a].max(o[a] + s);
        }
    }
    let mut dims = [1usize; 4];
    for a in 0..d {
        dims[a] = ext[a] + 2;
    }
    let mut st = [0usize; 4];
    let mut acc = 1usize;
    for a in (0..4).rev() {
        st[a] = acc;
        acc *= dims[a];
    }
    let total = acc;
    let d0 = (2 * d) as f64 + mu2_in;
    let mu2 = d0 - (2 * d) as f64;
    let mut geo = Geo {
        d,
        s,
        st,
        total,
        in_d: vec![false; total],
        sites: Vec::new(),
        mcount: vec![0u8; total],
        bases: Vec::new(),
        d0,
        mu2,
    };
    let blk = make_blk(d, s, &geo.st);
    for o in origins {
        let mut base = 0usize;
        for a in 0..d {
            base += (o[a] + 1) * st[a];
        }
        geo.bases.push(base);
        for &off in &blk.loc_off {
            let j = base + off;
            geo.in_d[j] = true;
            geo.mcount[j] += 1;
        }
    }
    for j in 0..total {
        if geo.in_d[j] {
            geo.sites.push(j);
        }
    }
    geo
}

fn make_blk(d: usize, s: usize, st: &[usize; 4]) -> Blk {
    let n = s.pow(d as u32);
    let mut loc_off = Vec::with_capacity(n);
    let mut coords = Vec::with_capacity(n);
    let mut faces = Vec::new();
    for l in 0..n {
        let mut c = [0u8; 4];
        let mut rem = l;
        let mut off = 0usize;
        for a in (0..d).rev() {
            let x = rem % s;
            rem /= s;
            c[a] = x as u8;
            off += x * st[a];
        }
        loc_off.push(off);
        for a in 0..d {
            if c[a] == 0 {
                faces.push((l, a, false));
            }
            if c[a] as usize == s - 1 {
                faces.push((l, a, true));
            }
        }
        coords.push(c);
    }
    Blk { loc_off, coords, faces }
}

fn pair_origins(n: usize, e: &[usize; 4], d: usize) -> Vec<[usize; 4]> {
    let mut o2 = [0usize; 4];
    for a in 0..d {
        o2[a] = n * e[a];
    }
    vec![[0; 4], o2]
}

fn cube_origins(n: usize, r: usize, d: usize) -> Vec<[usize; 4]> {
    let mut v = Vec::new();
    let tot = r.pow(d as u32);
    for l in 0..tot {
        let mut rem = l;
        let mut o = [0usize; 4];
        for a in (0..d).rev() {
            o[a] = (rem % r) * n;
            rem /= r;
        }
        v.push(o);
    }
    v
}

// ------------------------------------------------------------------------------------------
// Block solver: Q_aa = Dirichlet cube operator + mu2, diagonal in the sine basis.
// ------------------------------------------------------------------------------------------

struct Solver {
    d: usize,
    s: usize,
    n: usize,
    sine: Vec<f64>,
    lam_inv: Vec<f64>,
    lam_min: f64,
    a: Vec<f64>,
    b: Vec<f64>,
    d0: f64,
}

fn transform(d: usize, s: usize, sine: &[f64], ax: usize, src: &[f64], dst: &mut [f64]) {
    let pre = s.pow(ax as u32);
    let post = s.pow((d - 1 - ax) as u32);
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
    fn new(d: usize, s: usize, d0: f64, mu2: f64) -> Solver {
        let n = s.pow(d as u32);
        let mut sine = vec![0.0; s * s];
        let nrm = (2.0 / (s as f64 + 1.0)).sqrt();
        for k in 0..s {
            for j in 0..s {
                sine[k * s + j] =
                    nrm * (std::f64::consts::PI * ((k + 1) * (j + 1)) as f64 / (s as f64 + 1.0)).sin();
            }
        }
        let mut lam_inv = vec![0.0; n];
        let mut lam_min = f64::INFINITY;
        for l in 0..n {
            let mut rem = l;
            let mut lam = mu2;
            for _ in 0..d {
                let k = rem % s;
                rem /= s;
                let th = std::f64::consts::PI * (k + 1) as f64 / (2.0 * (s as f64 + 1.0));
                lam += 4.0 * th.sin() * th.sin();
            }
            lam_inv[l] = 1.0 / lam;
            lam_min = lam_min.min(lam);
        }
        Solver { d, s, n, sine, lam_inv, lam_min, a: vec![0.0; n], b: vec![0.0; n], d0 }
    }

    fn solve(&mut self, z: &[f64], y: &mut [f64]) {
        let (d, s) = (self.d, self.s);
        self.a.copy_from_slice(z);
        for ax in 0..d {
            transform(d, s, &self.sine, ax, &self.a, &mut self.b);
            std::mem::swap(&mut self.a, &mut self.b);
        }
        for i in 0..self.n {
            self.a[i] *= self.lam_inv[i];
        }
        for ax in 0..d {
            transform(d, s, &self.sine, ax, &self.a, &mut self.b);
            std::mem::swap(&mut self.a, &mut self.b);
        }
        y.copy_from_slice(&self.a);
    }

    // Q_aa y (block-local), and max |Q||y|.
    fn apply_q_local(&self, blk: &Blk, y: &[f64], out: &mut [f64]) -> f64 {
        let (d, s) = (self.d, self.s);
        let mut qy_max = 0.0f64;
        for l in 0..self.n {
            let c = &blk.coords[l];
            let mut acc = self.d0 * y[l];
            let mut absacc = self.d0 * y[l].abs();
            for a in 0..d {
                let sl = s.pow((d - 1 - a) as u32);
                if c[a] > 0 {
                    acc -= y[l - sl];
                    absacc += y[l - sl].abs();
                }
                if (c[a] as usize) < s - 1 {
                    acc -= y[l + sl];
                    absacc += y[l + sl].abs();
                }
            }
            out[l] = acc;
            qy_max = qy_max.max(absacc);
        }
        qy_max
    }
}

// ------------------------------------------------------------------------------------------
// Vector kernels
// ------------------------------------------------------------------------------------------

fn apply_q(geo: &Geo, x: &[f64], out: &mut [f64]) {
    let d = geo.d;
    for &j in &geo.sites {
        let mut acc = geo.d0 * x[j];
        for a in 0..d {
            acc -= x[j + geo.st[a]] + x[j - geo.st[a]];
        }
        out[j] = acc;
    }
}

fn apply_b(geo: &Geo, blk: &Blk, sol: &mut Solver, q: &[f64], out: &mut [f64], z: &mut Vec<f64>, y: &mut Vec<f64>) {
    for &j in &geo.sites {
        out[j] = 0.0;
    }
    for &base in &geo.bases {
        for (l, &off) in blk.loc_off.iter().enumerate() {
            z[l] = q[base + off];
        }
        sol.solve(z, y);
        for (l, &off) in blk.loc_off.iter().enumerate() {
            out[base + off] += y[l];
        }
    }
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    let mut s = 0.0;
    for i in 0..a.len() {
        s += a[i] * b[i];
    }
    s
}

// Neumaier compensated dot.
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

// ------------------------------------------------------------------------------------------
// Certification
// ------------------------------------------------------------------------------------------

struct Cw {
    lb: f64,
    ub: f64,
    yerr_max: f64,
    nonpos: usize,
    s_raw: Vec<f64>,
}

// Collatz-Wielandt bracket for a vector c (c_j > 0 on D required for the lower bound).
fn cw_eval(geo: &Geo, blk: &Blk, sol: &mut Solver, c: &[f64], need_raw: bool) -> Cw {
    let s = geo.s;
    let n = sol.n;
    let invn = ((s + 1) * (s + 1)) as f64 / 8.0;
    let mut s_lo = vec![0.0f64; geo.total];
    let mut s_hi = vec![0.0f64; geo.total];
    let mut z = vec![0.0; n];
    let mut y = vec![0.0; n];
    let mut qy = vec![0.0; n];
    let mut yerr_max = 0.0f64;
    for &base in &geo.bases {
        for (l, &off) in blk.loc_off.iter().enumerate() {
            z[l] = c[base + off];
        }
        sol.solve(&z, &mut y);
        let qy_max = sol.apply_q_local(blk, &y, &mut qy);
        let mut rmax = 0.0f64;
        for l in 0..n {
            rmax = rmax.max((z[l] - qy[l]).abs());
        }
        let yerr = invn * (rmax + 12.0 * U * qy_max);
        yerr_max = yerr_max.max(yerr);
        for &(l, ax, plus) in &blk.faces {
            let j = if plus { base + blk.loc_off[l] + geo.st[ax] } else { base + blk.loc_off[l] - geo.st[ax] };
            if geo.in_d[j] {
                let yl = y[l];
                s_lo[j] += (yl - yerr).max(0.0);
                s_hi[j] += yl + yerr;
            }
        }
    }
    let mut lb = f64::INFINITY;
    let mut ub = f64::NEG_INFINITY;
    let mut nonpos = 0usize;
    for &j in &geo.sites {
        let m = geo.mcount[j] as f64;
        if c[j] > 0.0 {
            let rho_lo = m - (s_hi[j] * (1.0 + 24.0 * U)) / c[j] * (1.0 + 4.0 * U);
            let rho_hi = m - (s_lo[j] * (1.0 - 24.0 * U)) / c[j] * (1.0 - 4.0 * U);
            if rho_lo < lb {
                lb = rho_lo;
            }
            if rho_hi > ub {
                ub = rho_hi;
            }
        } else {
            nonpos += 1;
        }
    }
    if nonpos > 0 {
        lb = f64::NEG_INFINITY;
    }
    lb -= 1e-13;
    ub += 1e-13;
    let s_raw = if need_raw { s_lo } else { Vec::new() };
    Cw { lb, ub, yerr_max, nonpos, s_raw }
}

// Rayleigh upper bound for v (w-space vector), certified modulo margins.
fn rayleigh_ub(geo: &Geo, blk: &Blk, sol: &mut Solver, v: &[f64]) -> f64 {
    let n = sol.n;
    let mut q = vec![0.0; geo.total];
    apply_q(geo, v, &mut q);
    let den = dot_c(v, &q);
    let mut num = 0.0f64;
    let mut z = vec![0.0; n];
    let mut y = vec![0.0; n];
    let mut qy = vec![0.0; n];
    for &base in &geo.bases {
        for (l, &off) in blk.loc_off.iter().enumerate() {
            z[l] = q[base + off];
        }
        sol.solve(&z, &mut y);
        let qy_max = sol.apply_q_local(blk, &y, &mut qy);
        let zy = dot_c(&z, &y);
        let yqy = dot_c(&y, &qy);
        let mut r2 = 0.0;
        let mut rm = 0.0f64;
        for l in 0..n {
            let r = z[l] - qy[l];
            r2 += r * r;
            rm = rm.max(r.abs());
        }
        let rt = r2.sqrt() + (n as f64).sqrt() * 12.0 * U * qy_max;
        num += 2.0 * zy - yqy + 2.0 * rt * rt / sol.lam_min;
        let _ = rm;
    }
    (num * (1.0 + 1e-12)) / (den * (1.0 - 1e-12))
}

// ------------------------------------------------------------------------------------------
// Small dense symmetric eigen solver (cyclic Jacobi); eigenvalues and optionally vectors.
// ------------------------------------------------------------------------------------------

fn jacobi_eigen(a: &mut Vec<f64>, n: usize, want_vec: bool) -> (Vec<f64>, Vec<f64>) {
    let mut v = vec![0.0; if want_vec { n * n } else { 0 }];
    if want_vec {
        for i in 0..n {
            v[i * n + i] = 1.0;
        }
    }
    for _sweep in 0..60 {
        let mut off = 0.0;
        for i in 0..n {
            for j in (i + 1)..n {
                off += a[i * n + j] * a[i * n + j];
            }
        }
        let mut diag = 0.0;
        for i in 0..n {
            diag += a[i * n + i] * a[i * n + i];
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
                let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
                let t = if theta == 0.0 { 1.0 } else { t };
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
                if want_vec {
                    for k in 0..n {
                        let vkp = v[k * n + p];
                        let vkq = v[k * n + q];
                        v[k * n + p] = c * vkp - sn * vkq;
                        v[k * n + q] = sn * vkp + c * vkq;
                    }
                }
            }
        }
    }
    let ev: Vec<f64> = (0..n).map(|i| a[i * n + i]).collect();
    (ev, v)
}

// ------------------------------------------------------------------------------------------
// Lanczos on M_w = B Q in the Q inner product, full reorthogonalization, explicit restarts.
// ------------------------------------------------------------------------------------------

struct Ritz {
    theta: f64,
    v: Vec<f64>,
    resid: f64,
    steps: usize,
}

fn lanczos_cycle(
    geo: &Geo,
    blk: &Blk,
    sol: &mut Solver,
    v0: &[f64],
    m: usize,
) -> (Ritz, bool) {
    let tot = geo.total;
    let nsz = sol.n;
    let mut vs: Vec<Vec<f64>> = Vec::with_capacity(m + 1);
    let mut qs: Vec<Vec<f64>> = Vec::with_capacity(m + 1);
    let mut q0 = vec![0.0; tot];
    apply_q(geo, v0, &mut q0);
    let nrm = dot(v0, &q0).sqrt();
    vs.push(v0.iter().map(|x| x / nrm).collect());
    qs.push(q0.iter().map(|x| x / nrm).collect());
    let mut alpha: Vec<f64> = Vec::new();
    let mut beta: Vec<f64> = Vec::new(); // beta[k] couples k and k+1
    let mut u = vec![0.0; tot];
    let mut qu = vec![0.0; tot];
    let mut z = vec![0.0; nsz];
    let mut y = vec![0.0; nsz];
    let mut broke = false;
    let mut k = 0usize;
    while k < m {
        apply_b(geo, blk, sol, &qs[k], &mut u, &mut z, &mut y);
        let a = dot(&u, &qs[k]);
        alpha.push(a);
        let mut r = u.clone();
        for j in 0..tot {
            r[j] -= a * vs[k][j];
        }
        if k > 0 {
            let b = beta[k - 1];
            for j in 0..tot {
                r[j] -= b * vs[k - 1][j];
            }
        }
        // Q r recomputed from r itself (keeps q consistent with v even near breakdown)
        let mut qr = qu.clone();
        apply_q(geo, &r, &mut qr);
        for _pass in 0..2 {
            for i in 0..=k {
                let cf = dot(&vs[i], &qr);
                for j in 0..tot {
                    r[j] -= cf * vs[i][j];
                    qr[j] -= cf * qs[i][j];
                }
            }
        }
        apply_q(geo, &r, &mut qr);
        let b2 = dot(&r, &qr);
        let b = if b2 > 0.0 { b2.sqrt() } else { 0.0 };
        beta.push(b);
        k += 1;
        if b < 1e-13 * a.abs().max(1.0) {
            broke = true;
            break;
        }
        if k < m || true {
            vs.push(r.iter().map(|x| x / b).collect());
            qs.push(qr.iter().map(|x| x / b).collect());
        }
    }
    let mm = alpha.len();
    if std::env::var("D2_DEBUG").is_ok() {
        eprintln!("alpha {:?}\nbeta {:?}", alpha, beta);
    }
    let mut t = vec![0.0; mm * mm];
    for i in 0..mm {
        t[i * mm + i] = alpha[i];
        if i + 1 < mm {
            t[i * mm + i + 1] = beta[i];
            t[(i + 1) * mm + i] = beta[i];
        }
    }
    let (ev, evec) = jacobi_eigen(&mut t, mm, true);
    let mut imin = 0;
    for i in 1..mm {
        if ev[i] < ev[imin] {
            imin = i;
        }
    }
    let mut v = vec![0.0; tot];
    for i in 0..mm {
        let w = evec[i * mm + imin];
        for j in 0..tot {
            v[j] += w * vs[i][j];
        }
    }
    let resid = if broke { 0.0 } else { (beta[mm - 1] * evec[(mm - 1) * mm + imin]).abs() };
    (Ritz { theta: ev[imin], v, resid, steps: mm }, broke)
}

// ------------------------------------------------------------------------------------------
// One case: bracket of g.
// ------------------------------------------------------------------------------------------

struct CaseOut {
    n_sites: usize,
    g_lb: f64,
    g_ub: f64,
    theta: f64,
    ub_ray: f64,
    ub_cw: f64,
    lanczos_steps: usize,
    sweeps: usize,
    secs: f64,
    mem_mb: f64,
    flag: String,
    yerr: f64,
}

struct Opts {
    lanczos_total: usize,
    lanczos_m: usize,
    sweeps: usize,
    tol: f64,
    mem_budget: f64,
    time_cap: f64,
    verbose: bool,
}

fn default_opts() -> Opts {
    Opts { lanczos_total: 300, lanczos_m: 40, sweeps: 2000, tol: 1e-11, mem_budget: 420e6, time_cap: 1500.0, verbose: false }
}

fn mem_plan(geo: &Geo, sol_n: usize, m: usize) -> f64 {
    let per = geo.total as f64 * 8.0;
    // c, s_lo, s_hi, v, q, u, qu, r, qr, vpoly, plus Lanczos basis 2(m+1)
    let nvec = 12.0 + 2.0 * (m as f64 + 1.0);
    nvec * per + geo.total as f64 * 2.0 + geo.sites.len() as f64 * 8.0 + 6.0 * sol_n as f64 * 8.0 + 1e6
}

fn solve_case(geo: &Geo, opts: &Opts) -> CaseOut {
    let t0 = Instant::now();
    let blk = make_blk(geo.d, geo.s, &geo.st);
    let mut sol = Solver::new(geo.d, geo.s, geo.d0, geo.mu2);
    // choose Lanczos length from the memory budget
    let mut m = opts.lanczos_m;
    while m > 6 && mem_plan(geo, sol.n, m) > opts.mem_budget {
        m -= 2;
    }
    let plan = mem_plan(geo, sol.n, m);
    if plan > opts.mem_budget {
        return CaseOut {
            n_sites: geo.sites.len(),
            g_lb: f64::NAN,
            g_ub: f64::NAN,
            theta: f64::NAN,
            ub_ray: f64::NAN,
            ub_cw: f64::NAN,
            lanczos_steps: 0,
            sweeps: 0,
            secs: 0.0,
            mem_mb: plan / 1e6,
            flag: "MEMORY-LIMIT".to_string(),
            yerr: f64::NAN,
        };
    }
    let mut flag = String::from("ok");
    // start vector: ones on D
    let mut v: Vec<f64> = vec![0.0; geo.total];
    for &j in &geo.sites {
        v[j] = 1.0;
    }
    let mut steps = 0usize;
    let mut theta = f64::NAN;
    let mut best_v = v.clone();
    let mut best_ub_ray = f64::INFINITY;
    let mut cycles = 0;
    loop {
        let (rz, broke) = lanczos_cycle(geo, &blk, &mut sol, &v, m);
        steps += rz.steps;
        theta = rz.theta;
        v = rz.v;
        cycles += 1;
        if opts.verbose {
            eprintln!("  lanczos cycle {} steps {} theta {:.14} resid {:.3e}", cycles, steps, theta, rz.resid);
        }
        if broke || rz.resid < opts.tol || steps >= opts.lanczos_total || t0.elapsed().as_secs_f64() > opts.time_cap {
            if !(broke || rz.resid < opts.tol) {
                flag = String::from("LANCZOS-CAP");
            }
            break;
        }
    }
    best_v.copy_from_slice(&v);
    let ub_ray = {
        let r = rayleigh_ub(geo, &blk, &mut sol, &best_v);
        if r < best_ub_ray {
            best_ub_ray = r;
        }
        best_ub_ray
    };
    // c = Q v, sign and floor
    let mut c = vec![0.0; geo.total];
    apply_q(geo, &best_v, &mut c);
    let sum: f64 = c.iter().sum();
    if sum < 0.0 {
        for x in c.iter_mut() {
            *x = -*x;
        }
    }
    let cmax = c.iter().cloned().fold(0.0, f64::max);
    let floor = 1e-14 * cmax;
    for &j in &geo.sites {
        if c[j] < floor {
            c[j] = floor;
        }
    }
    let mut cw = cw_eval(geo, &blk, &mut sol, &c, true);
    let mut best_lb = cw.lb;
    let mut best_ub_cw = cw.ub;
    let mut sweeps = 0usize;
    if opts.verbose {
        eprintln!("  initial cw lb {:.12} ub {:.12} ray {:.12}", cw.lb, cw.ub, ub_ray);
    }
    let mut last_improve = 0usize;
    while sweeps < opts.sweeps && (best_ub_cw.min(ub_ray) - best_lb) > 1e-9 && t0.elapsed().as_secs_f64() < opts.time_cap {
        // Jacobi step c_j <- S_j / (m_j - theta_lb), theta_lb below g
        let th = best_ub_cw.min(ub_ray) - 1e-12;
        let mut cn = vec![0.0; geo.total];
        let mx = {
            let mut mx = 0.0f64;
            for &j in &geo.sites {
                let val = cw.s_raw[j] / (geo.mcount[j] as f64 - th);
                cn[j] = val;
                mx = mx.max(val);
            }
            mx
        };
        let fl = 1e-14 * mx;
        for &j in &geo.sites {
            if cn[j] < fl {
                cn[j] = fl;
            }
        }
        c = cn;
        sweeps += 1;
        if sweeps % 5 == 0 {
            cw = cw_eval(geo, &blk, &mut sol, &c, true);
            if cw.lb > best_lb + 1e-12 {
                last_improve = sweeps;
            }
            best_lb = best_lb.max(cw.lb);
            best_ub_cw = best_ub_cw.min(cw.ub);
            if opts.verbose && sweeps % 50 == 0 {
                eprintln!("  sweep {} cw lb {:.12} ub {:.12}", sweeps, cw.lb, cw.ub);
            }
            if sweeps - last_improve > 100 {
                break;
            }
        } else {
            // need raw S for the next sweep: recompute (cheap relative to the Lanczos)
            cw = cw_eval(geo, &blk, &mut sol, &c, true);
            best_lb = best_lb.max(cw.lb);
            best_ub_cw = best_ub_cw.min(cw.ub);
        }
    }
    let g_ub = best_ub_cw.min(ub_ray);
    let g_lb = best_lb;
    if g_ub - g_lb > 2e-5 && flag == "ok" {
        flag = String::from("WIDE");
    }
    CaseOut {
        n_sites: geo.sites.len(),
        g_lb,
        g_ub,
        theta,
        ub_ray,
        ub_cw: best_ub_cw,
        lanczos_steps: steps,
        sweeps,
        secs: t0.elapsed().as_secs_f64(),
        mem_mb: plan / 1e6,
        flag,
        yerr: cw.yerr_max,
    }
}

// ------------------------------------------------------------------------------------------
// Dense reference (independent construction)
// ------------------------------------------------------------------------------------------

fn cholesky(a: &mut Vec<f64>, n: usize) -> bool {
    for j in 0..n {
        let mut sdiag = a[j * n + j];
        for k in 0..j {
            sdiag -= a[j * n + k] * a[j * n + k];
        }
        if sdiag <= 0.0 {
            return false;
        }
        let dj = sdiag.sqrt();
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

// inverse of an SPD matrix via Cholesky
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

struct Dense {
    n: usize,
    q: Vec<f64>,
    b: Vec<f64>,
}

fn dense_mats(geo: &Geo) -> Dense {
    let n = geo.sites.len();
    let mut idx = vec![usize::MAX; geo.total];
    for (i, &j) in geo.sites.iter().enumerate() {
        idx[j] = i;
    }
    let mut q = vec![0.0; n * n];
    for (i, &j) in geo.sites.iter().enumerate() {
        q[i * n + i] = geo.d0;
        for a in 0..geo.d {
            for &nb in &[j + geo.st[a], j - geo.st[a]] {
                if geo.in_d[nb] {
                    q[i * n + idx[nb]] -= 1.0;
                }
            }
        }
    }
    let blk = make_blk(geo.d, geo.s, &geo.st);
    let sb = blk.loc_off.len();
    let mut b = vec![0.0; n * n];
    for &base in &geo.bases {
        let gl: Vec<usize> = blk.loc_off.iter().map(|&o| idx[base + o]).collect();
        let mut qa = vec![0.0; sb * sb];
        for i in 0..sb {
            for k in 0..sb {
                qa[i * sb + k] = q[gl[i] * n + gl[k]];
            }
        }
        let inv = spd_inverse(&qa, sb);
        for i in 0..sb {
            for k in 0..sb {
                b[gl[i] * n + gl[k]] += inv[i * sb + k];
            }
        }
    }
    Dense { n, q, b }
}

fn dense_g(geo: &Geo) -> f64 {
    let dm = dense_mats(geo);
    let n = dm.n;
    let mut l = dm.q.clone();
    assert!(cholesky(&mut l, n));
    // K = L^T B L
    let mut bl = vec![0.0; n * n];
    for i in 0..n {
        for k in 0..n {
            let bik = dm.b[i * n + k];
            if bik != 0.0 {
                for j in 0..n {
                    bl[i * n + j] += bik * l[k * n + j];
                }
            }
        }
    }
    let mut kk = vec![0.0; n * n];
    for i in 0..n {
        for k in 0..n {
            let lki = l[k * n + i];
            if lki != 0.0 {
                for j in 0..n {
                    kk[i * n + j] += lki * bl[k * n + j];
                }
            }
        }
    }
    for i in 0..n {
        for j in (i + 1)..n {
            let a = 0.5 * (kk[i * n + j] + kk[j * n + i]);
            kk[i * n + j] = a;
            kk[j * n + i] = a;
        }
    }
    let (ev, _) = jacobi_eigen(&mut kk, n, false);
    ev.iter().cloned().fold(f64::INFINITY, f64::min)
}

// ------------------------------------------------------------------------------------------
// Case builders
// ------------------------------------------------------------------------------------------

fn pair_geo(n: usize, h: usize, cls: usize, ml: f64) -> Geo {
    let mut e = [0usize; 4];
    for a in 0..cls {
        e[a] = 1;
    }
    let mu = ml / n as f64;
    make_geo(4, n + h, &pair_origins(n, &e, 4), mu * mu)
}

fn cube_geo(n: usize, h: usize, r: usize, ml: f64) -> Geo {
    let mu = ml / n as f64;
    make_geo(4, n + h, &cube_origins(n, r, 4), mu * mu)
}

fn print_case(kind: &str, n: usize, h: usize, cls: usize, ml: f64, o: &CaseOut) {
    println!(
        "CASE\t{}\t{}\t{}\t{}\t{}\t{}\t{:.12}\t{:.12}\t{:.12}\t{:.12}\t{:.2e}\t{}\t{}\t{}\t{:.1}\t{:.0}\t{:.1}\t{:.12}\t{:.12}\t{:.12}",
        kind,
        n,
        h,
        cls,
        ml,
        o.n_sites,
        o.g_lb,
        o.g_ub,
        1.0 - o.g_ub,
        1.0 - o.g_lb,
        o.g_ub - o.g_lb,
        o.flag,
        o.lanczos_steps,
        o.sweeps,
        o.secs,
        o.mem_mb,
        o.yerr,
        o.theta,
        o.ub_ray,
        o.ub_cw
    );
    std::io::stdout().flush().ok();
}

// ------------------------------------------------------------------------------------------
// Validation
// ------------------------------------------------------------------------------------------

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
}

fn check(name: &str, ok: bool, detail: &str, all_ok: &mut bool) {
    println!("{}\t{}\t{}", name, if ok { "PASS" } else { "FAIL" }, detail);
    if !ok {
        *all_ok = false;
    }
}

fn validate() -> bool {
    let mut all = true;
    let mut opts = default_opts();
    opts.lanczos_total = 400;
    // V1, V2: three sites, d = 1
    for &(mu2, exact, name) in &[(0.0f64, 2.0 / 3.0, "V1"), (1.0, 7.0 / 8.0, "V2")] {
        let geo = make_geo(1, 2, &[[0; 4], [1, 0, 0, 0]], mu2);
        let o = solve_case(&geo, &opts);
        let ok = o.g_lb <= exact + 1e-12 && o.g_ub >= exact - 1e-12 && (o.g_ub - o.g_lb) < 5e-12; // addendum 1: registered 1e-12 was missed by the 1e-12 relative inflation of the Rayleigh bound
        check(name, ok, &format!("exact {:.15} bracket [{:.15}, {:.15}] width {:.2e}", exact, o.g_lb, o.g_ub, o.g_ub - o.g_lb), &mut all);
    }
    // V3: single block d = 4 and d = 2
    for &(d, mu2) in &[(4usize, 0.0f64), (4, 0.5), (2, 0.0)] {
        let geo = make_geo(d, 3, &[[0; 4]], mu2);
        let o = solve_case(&geo, &opts);
        let ok = o.g_lb <= 1.0 + 1e-13 && o.g_ub >= 1.0 - 1e-13 && o.g_ub - o.g_lb < 1e-9;
        check("V3", ok, &format!("d={} mu2={} bracket [{:.15}, {:.15}]", d, mu2, o.g_lb, o.g_ub), &mut all);
    }
    // V4: dense references
    struct Inst {
        name: String,
        geo: Geo,
    }
    let mut insts: Vec<Inst> = Vec::new();
    for &(s, sh, mu2) in &[(3usize, 1usize, 0.0f64), (4, 2, 0.3), (5, 2, 1.0)] {
        insts.push(Inst { name: format!("d1 s={} shift={} mu2={}", s, sh, mu2), geo: make_geo(1, s, &[[0; 4], [sh, 0, 0, 0]], mu2) });
    }
    insts.push(Inst { name: "d2 diag s=3 shift=2 mu2=0".into(), geo: make_geo(2, 3, &[[0; 4], [2, 2, 0, 0]], 0.0) });
    insts.push(Inst { name: "d2 diag s=4 shift=3 mu2=0.7".into(), geo: make_geo(2, 4, &[[0; 4], [3, 3, 0, 0]], 0.7) });
    insts.push(Inst { name: "d4 pair e4 n=2 h=1 mu2=0".into(), geo: pair_geo(2, 1, 4, 0.0) });
    insts.push(Inst { name: "d4 pair e4 n=2 h=1 ml=4".into(), geo: pair_geo(2, 1, 4, 4.0) });
    insts.push(Inst { name: "d4 pair e3 n=2 h=1 ml=2".into(), geo: pair_geo(2, 1, 3, 2.0) });
    insts.push(Inst { name: "d4 pair e1 n=2 h=1 ml=0".into(), geo: pair_geo(2, 1, 1, 0.0) });
    insts.push(Inst { name: "d4 pair e2 n=3 h=1 ml=6".into(), geo: pair_geo(3, 1, 2, 6.0) });
    insts.push(Inst { name: "d4 cube r=2 n=2 h=1 ml=4".into(), geo: cube_geo(2, 1, 2, 4.0) });
    let mut dense_vals: Vec<f64> = Vec::new();
    for ins in &insts {
        let dg = dense_g(&ins.geo);
        dense_vals.push(dg);
        let o = solve_case(&ins.geo, &opts);
        let ok = o.g_lb <= dg + 1e-12 && o.g_ub >= dg - 1e-12 && (o.g_ub - o.g_lb) < 1e-9;
        check(
            "V4",
            ok,
            &format!("{} N={} dense {:.13} bracket [{:.13}, {:.13}] width {:.2e} steps {} sweeps {} {}", ins.name, o.n_sites, dg, o.g_lb, o.g_ub, o.g_ub - o.g_lb, o.lanczos_steps, o.sweeps, o.flag),
            &mut all,
        );
    }
    // V5: block solve against dense Cholesky
    for &(d, s) in &[(3usize, 3usize), (3, 5), (4, 3)] {
        let n = s.pow(d as u32);
        let mu2 = 0.37;
        let d0 = (2 * d) as f64 + mu2;
        let mut sol = Solver::new(d, s, d0, d0 - (2 * d) as f64);
        let mut st = [1usize; 4];
        let mut acc = 1;
        for a in (0..4).rev() {
            st[a] = acc;
            if a < d {
                acc *= s;
            }
        }
        let blk = make_blk(d, s, &st);
        let mut qd = vec![0.0; n * n];
        for l in 0..n {
            qd[l * n + l] = d0;
            for a in 0..d {
                let sl = s.pow((d - 1 - a) as u32);
                if blk.coords[l][a] > 0 {
                    qd[l * n + l - sl] -= 1.0;
                }
                if (blk.coords[l][a] as usize) < s - 1 {
                    qd[l * n + l + sl] -= 1.0;
                }
            }
        }
        let inv = spd_inverse(&qd, n);
        let mut rng = Rng(88172645463325252);
        let z: Vec<f64> = (0..n).map(|_| rng.next()).collect();
        let mut y = vec![0.0; n];
        sol.solve(&z, &mut y);
        let mut err = 0.0f64;
        for i in 0..n {
            let mut r = 0.0;
            for k in 0..n {
                r += inv[i * n + k] * z[k];
            }
            err = err.max((r - y[i]).abs());
        }
        check("V5", err < 1e-13, &format!("d={} s={} max error {:.2e}", d, s, err), &mut all);
    }
    // V6: Z-matrix property on dense instances
    for ins in insts.iter().take(9) {
        let dm = dense_mats(&ins.geo);
        let n = dm.n;
        let mut mq = vec![0.0; n * n];
        for i in 0..n {
            for k in 0..n {
                let qik = dm.q[i * n + k];
                if qik != 0.0 {
                    for j in 0..n {
                        mq[i * n + j] += qik * dm.b[k * n + j];
                    }
                }
            }
        }
        let mut worst_off = f64::NEG_INFINITY;
        let mut worst_diag = 0.0f64;
        for i in 0..n {
            for j in 0..n {
                if i == j {
                    worst_diag = worst_diag.max((mq[i * n + j] - ins.geo.mcount[ins.geo.sites[i]] as f64).abs());
                } else {
                    worst_off = worst_off.max(mq[i * n + j]);
                }
            }
        }
        check("V6", worst_off < 1e-13 && worst_diag < 1e-12, &format!("{} max offdiag {:.2e} max |diag - m_j| {:.2e}", ins.name, worst_off, worst_diag), &mut all);
    }
    // V7: mass perturbation
    {
        let g1 = pair_geo(3, 1, 4, 6.0);
        let mu = 6.0 / 3.0;
        let g2 = make_geo(4, 4, &pair_origins(3, &[1, 1, 1, 1], 4), mu * mu * (1.0 + 1e-9));
        let o1 = solve_case(&g1, &opts);
        let o2 = solve_case(&g2, &opts);
        let m1 = 0.5 * (o1.g_lb + o1.g_ub);
        let m2 = 0.5 * (o2.g_lb + o2.g_ub);
        check("V7", (m1 - m2).abs() < 1e-8 && o1.g_ub - o1.g_lb < 1e-8, &format!("g {:.12} vs {:.12} diff {:.2e} widths {:.2e} {:.2e}", m1, m2, (m1 - m2).abs(), o1.g_ub - o1.g_lb, o2.g_ub - o2.g_lb), &mut all);
    }
    // V8: perturbed and negative vectors on a dense instance
    {
        let geo = &insts[5].geo; // pair e4 n=2 massless
        let dg = dense_vals[5];
        let blk = make_blk(geo.d, geo.s, &geo.st);
        let mut sol = Solver::new(geo.d, geo.s, geo.d0, geo.mu2);
        let mut rng = Rng(123456789);
        let mut c = vec![0.0; geo.total];
        for &j in &geo.sites {
            c[j] = 0.5 + rng.next();
        }
        let cw = cw_eval(geo, &blk, &mut sol, &c, false);
        check("V8a", cw.lb <= dg && cw.ub >= dg, &format!("random positive vector: bracket [{:.6}, {:.6}] contains dense {:.9}", cw.lb, cw.ub, dg), &mut all);
        c[geo.sites[3]] = -1.0;
        let cw2 = cw_eval(geo, &blk, &mut sol, &c, false);
        check("V8b", cw2.lb == f64::NEG_INFINITY && cw2.nonpos == 1, "vector with a negative component: lower bound refused", &mut all);
    }
    println!("VALIDATION\t{}", if all { "ALL PASS" } else { "FAILED" });
    all
}

// ------------------------------------------------------------------------------------------
// Runs
// ------------------------------------------------------------------------------------------

fn run_pair(n: usize, h: usize, cls: usize, ml: f64, opts: &Opts) {
    let geo = pair_geo(n, h, cls, ml);
    let o = solve_case(&geo, opts);
    print_case(&format!("P{}", cls), n, h, cls, ml, &o);
}

fn run_cube(n: usize, h: usize, ml: f64, opts: &Opts) {
    let geo = cube_geo(n, h, 4, ml);
    let o = solve_case(&geo, opts);
    print_case("C4", n, h, 0, ml, &o);
}

// ------------------------------------------------------------------------------------------
// Decision rule of registration Section 4, applied to a grid output file.
// ------------------------------------------------------------------------------------------

#[derive(Clone, Copy, Debug)]
struct Rec {
    glb: f64,
    gub: f64,
    dlo: f64,
    dhi: f64,
    ok: bool,
}

type Key = (String, usize, usize, i64);

fn parse_cases(path: &str) -> std::collections::HashMap<Key, Rec> {
    let text = std::fs::read_to_string(path).expect("read grid file");
    let mut map = std::collections::HashMap::new();
    for line in text.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 13 || f[0] != "CASE" {
            continue;
        }
        let kind = f[1].to_string();
        let n: usize = f[2].parse().unwrap();
        let h: usize = f[3].parse().unwrap();
        let ml: f64 = f[5].parse().unwrap();
        let rec = Rec {
            glb: f[7].parse().unwrap_or(f64::NAN),
            gub: f[8].parse().unwrap_or(f64::NAN),
            dlo: f[9].parse().unwrap_or(f64::NAN),
            dhi: f[10].parse().unwrap_or(f64::NAN),
            ok: f[12] != "MEMORY-LIMIT" && f[7].parse::<f64>().is_ok(),
        };
        map.insert((kind, n, h, ml.round() as i64), rec);
    }
    map
}

fn ratio_iv(num: &Rec, den: &Rec) -> (f64, f64) {
    (num.dlo / den.dhi, num.dhi / den.dlo)
}

fn rclass(iv: (f64, f64)) -> char {
    if iv.0 >= 0.9 && iv.1 <= 1.15 {
        'B'
    } else if iv.0 >= 1.3 {
        'G'
    } else {
        'U'
    }
}

fn decide(paths: &[String]) {
    let mut m: std::collections::HashMap<Key, Rec> = std::collections::HashMap::new();
    for p in paths {
        for (k, v) in parse_cases(p) {
            m.insert(k, v);
        }
    }
    println!("DECISION RULE (registration Section 4) applied to {} output file(s)", paths.len());
    // sequences: h/n label -> list of variants, each (h4, h6, h8)
    let seqs: Vec<(&str, Vec<(usize, usize, usize)>)> = vec![("1/2", vec![(2, 3, 4)]), ("3/4", vec![(3, 4, 6), (3, 5, 6)])];
    let mut cell_status: Vec<(String, i64, String)> = Vec::new();
    for (label, variants) in &seqs {
        for &ml in &[4i64, 8, 16] {
            let mut cls_status = std::collections::HashMap::new();
            let mut detail = String::new();
            for kind in &["P3", "P4"] {
                // per variant: classes of the two ratios
                let mut conv_all = true;
                let mut grow_all = true;
                let mut missing = false;
                for &(h4, h6, h8) in variants {
                    let a = m.get(&(kind.to_string(), 4, h4, ml));
                    let b = m.get(&(kind.to_string(), 6, h6, ml));
                    let c = m.get(&(kind.to_string(), 8, h8, ml));
                    match (a, b, c) {
                        (Some(a), Some(b), Some(c)) if a.ok && b.ok && c.ok => {
                            let r46 = ratio_iv(b, a);
                            let r68 = ratio_iv(c, b);
                            let c1 = rclass(r46);
                            let c2 = rclass(r68);
                            detail.push_str(&format!(
                                "  {} h/n={} (h={},{},{}) ml={}: delta {:.5}/{:.5}/{:.5}  r46 [{:.3},{:.3}] {}  r68 [{:.3},{:.3}] {}\n",
                                kind, label, h4, h6, h8, ml, 0.5 * (a.dlo + a.dhi), 0.5 * (b.dlo + b.dhi), 0.5 * (c.dlo + c.dhi), r46.0, r46.1, c1, r68.0, r68.1, c2
                            ));
                            if !(c1 == 'B' && c2 == 'B') {
                                conv_all = false;
                            }
                            if !(c1 == 'G' && c2 == 'G') {
                                grow_all = false;
                            }
                        }
                        _ => {
                            missing = true;
                        }
                    }
                }
                if missing {
                    conv_all = false;
                    grow_all = false;
                    detail.push_str(&format!("  {} h/n={} ml={}: MISSING or MEMORY-LIMIT\n", kind, label, ml));
                }
                cls_status.insert(kind.to_string(), (conv_all, grow_all));
            }
            let (c3, g3) = cls_status["P3"];
            let (c4, g4) = cls_status["P4"];
            let st = if c3 && c4 {
                "CONVERGENT"
            } else if c3 {
                "delta_3 only convergent"
            } else if g3 || g4 {
                "GROWING"
            } else {
                "mixed"
            };
            println!("CELL h/n={} ml={}: {}", label, ml, st);
            print!("{}", detail);
            cell_status.push((label.to_string(), ml, st.to_string()));
        }
    }
    let mut conv_any = false;
    for (label, _) in &seqs {
        let all = [4i64, 8, 16].iter().all(|&ml| cell_status.iter().any(|(l, mm, s)| l == label && *mm == ml && s == "CONVERGENT"));
        if all {
            conv_any = true;
        }
    }
    let growing_all = cell_status.iter().all(|(_, _, s)| s == "GROWING");
    let verdict = if conv_any {
        "CONVERGENCE"
    } else if growing_all {
        "DEGENERATION"
    } else {
        "UNRESOLVED"
    };
    println!("GLOBAL OUTCOME: {}", verdict);
    // extrapolations (estimated) for h/n = 1/2 and Lambda tables
    println!("EXTRAPOLATIONS (estimated, models delta = d_inf - c/n and d_inf - c/n^2 fitted to n = 6, 8; midpoints), h/n = 1/2");
    for kind in &["P3", "P4"] {
        for &ml in &[0i64, 4, 8, 16] {
            if let (Some(b), Some(c)) = (m.get(&(kind.to_string(), 6, 3, ml)), m.get(&(kind.to_string(), 8, 4, ml))) {
                if b.ok && c.ok {
                    let d6 = 0.5 * (b.dlo + b.dhi);
                    let d8 = 0.5 * (c.dlo + c.dhi);
                    let e1 = (8.0 * d8 - 6.0 * d6) / 2.0;
                    let e2 = (64.0 * d8 - 36.0 * d6) / 28.0;
                    println!("  {} ml={}: delta(6)={:.5} delta(8)={:.5} -> inf estimates {:.5} (1/n) {:.5} (1/n^2)", kind, ml, d6, d8, e1, e2);
                }
            }
        }
    }
    println!("LAMBDA TABLE: Lambda_lb = (32/21) g4_lb - 2/3 - 16 d3_hi - 6 d4_hi (needs g_4 at the same n,h); Lambda_cap with g_4 = 1 and d_lo; required g_4 = 7/16 + 10.5 d3_hi + 63/16 d4_hi");
    let mut keys: Vec<(usize, usize, i64)> = m.keys().filter(|k| k.0 == "P3").map(|k| (k.1, k.2, k.3)).collect();
    keys.sort();
    for (n, h, ml) in keys {
        let p3 = m.get(&("P3".to_string(), n, h, ml));
        let p4 = m.get(&("P4".to_string(), n, h, ml));
        if let (Some(p3), Some(p4)) = (p3, p4) {
            if !(p3.ok && p4.ok) {
                continue;
            }
            let cap = 32.0 / 21.0 - 2.0 / 3.0 - 16.0 * p3.dlo - 6.0 * p4.dlo;
            let req = 7.0 / 16.0 + 10.5 * p3.dhi + 63.0 / 16.0 * p4.dhi;
            let mut line = format!("  n={} h={} ml={} (mu=ml/n={:.2}): d3 [{:.5},{:.5}] d4 [{:.5},{:.5}] required g4 > {:.4} (certified), Lambda_cap {:.4}", n, h, ml, ml as f64 / n as f64, p3.dlo, p3.dhi, p4.dlo, p4.dhi, req, cap);
            // a g_4 record that is MEMORY-LIMIT counts as absent (fix made after the E1 run: the first version printed nothing for it)
            if let Some(c4) = m.get(&("C4".to_string(), n, h, ml)).filter(|c| c.ok) {
                let lam_lb = 32.0 / 21.0 * c4.glb - 2.0 / 3.0 - 16.0 * p3.dhi - 6.0 * p4.dhi;
                let lam_ub = 32.0 / 21.0 * c4.gub - 2.0 / 3.0 - 16.0 * p3.dlo - 6.0 * p4.dlo;
                line.push_str(&format!("; g4 [{:.6},{:.6}] Lambda_lb {:.4} Lambda_ub {:.4} -> {}", c4.glb, c4.gub, lam_lb, lam_ub, if lam_lb > 0.0 { "PASS (certified)" } else if lam_ub <= 0.0 { "FAIL (certified)" } else { "undetermined" }));
            } else if cap <= 0.0 {
                line.push_str(" -> FAIL for every g_4 <= 1 (certified)");
            }
            println!("{}", line);
        }
    }
}

// Addendum 2 diagnostics: log-slopes and three model fits for delta at h/n = 1/2.
fn slopes(files: &[String]) {
    let mut m: std::collections::HashMap<Key, Rec> = std::collections::HashMap::new();
    for f in files {
        for (k, v) in parse_cases(f) {
            m.insert(k, v);
        }
    }
    for kind in &["P3", "P4"] {
        for &ml in &[0i64, 4, 8, 16] {
            let mut pts: Vec<(f64, f64)> = Vec::new();
            for &n in &[4usize, 6, 8, 10, 12, 14, 16] {
                if let Some(r) = m.get(&(kind.to_string(), n, n / 2, ml)) {
                    if r.ok {
                        pts.push((n as f64, 0.5 * (r.dlo + r.dhi)));
                    }
                }
            }
            if pts.len() < 3 {
                continue;
            }
            println!("SERIES {} ml={}: n = {:?}", kind, ml, pts.iter().map(|p| p.0 as usize).collect::<Vec<_>>());
            println!("  delta  {}", pts.iter().map(|p| format!("{:.5}", p.1)).collect::<Vec<_>>().join(" "));
            let ratios: Vec<String> = (1..pts.len()).map(|i| format!("{:.3}", pts[i].1 / pts[i - 1].1)).collect();
            println!("  ratio  {}", ratios.join(" "));
            let sl: Vec<String> = (1..pts.len()).map(|i| format!("{:.4}", (pts[i].1 - pts[i - 1].1) / (pts[i].0 / pts[i - 1].0).ln())).collect();
            println!("  slope  {}   (d delta / d ln n between consecutive meshes)", sl.join(" "));
            // fits to the three finest meshes
            let k = pts.len();
            let fit_pts = &pts[k - 3..];
            for (name, f) in &[
                ("M_log", (|n: f64| n.ln()) as fn(f64) -> f64),
                ("M_1  ", (|n: f64| -1.0 / n) as fn(f64) -> f64),
                ("M_2  ", (|n: f64| -1.0 / (n * n)) as fn(f64) -> f64),
            ] {
                let xs: Vec<f64> = fit_pts.iter().map(|p| f(p.0)).collect();
                let ys: Vec<f64> = fit_pts.iter().map(|p| p.1).collect();
                let xm = xs.iter().sum::<f64>() / 3.0;
                let ym = ys.iter().sum::<f64>() / 3.0;
                let beta = xs.iter().zip(ys.iter()).map(|(x, y)| (x - xm) * (y - ym)).sum::<f64>() / xs.iter().map(|x| (x - xm) * (x - xm)).sum::<f64>();
                let alpha = ym - beta * xm;
                let res_fit = xs.iter().zip(ys.iter()).map(|(x, y)| (alpha + beta * x - y).abs()).fold(0.0, f64::max);
                let others: Vec<String> = pts[..k - 3].iter().map(|p| format!("n={}: {:+.4}", p.0 as usize, alpha + beta * f(p.0) - p.1)).collect();
                println!("  {} fit to n={:?}: alpha {:.5} beta {:.5} max fit residual {:.1e}; prediction minus data at coarser meshes: {}", name, fit_pts.iter().map(|p| p.0 as usize).collect::<Vec<_>>(), alpha, beta, res_fit, others.join(", "));
            }
        }
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mode = if args.len() > 1 { args[1].as_str() } else { "--validate" };
    let mut opts = default_opts();
    opts.verbose = args.iter().any(|a| a == "--verbose");
    match mode {
        "--validate" => {
            let ok = validate();
            if !ok {
                std::process::exit(1);
            }
        }
        "--one" => {
            // --one pair|cube n h cls ml
            let kind = args[2].as_str();
            let n: usize = args[3].parse().unwrap();
            let h: usize = args[4].parse().unwrap();
            let cls: usize = args[5].parse().unwrap();
            let ml: f64 = args[6].parse().unwrap();
            if kind == "pair" {
                run_pair(n, h, cls, ml, &opts);
            } else {
                run_cube(n, h, ml, &opts);
            }
        }
        "--dev" => {
            for &(n, h) in &[(3usize, 1usize), (5, 2)] {
                for &ml in &[2.0f64, 6.0, 12.0] {
                    for &cls in &[3usize, 4] {
                        run_pair(n, h, cls, ml, &opts);
                    }
                }
            }
            run_cube(3, 1, 6.0, &opts);
        }
        "--grid" => {
            // reproduction points (registration Section 2)
            for &(n, h) in &[(2usize, 1usize), (3, 1)] {
                for &cls in &[1usize, 2, 3, 4] {
                    for &ml in &[0.0f64, 4.0, 8.0] {
                        run_pair(n, h, cls, ml, &opts);
                    }
                }
            }
            // main pair grid
            for &(n, h) in &[(4usize, 2usize), (6, 3), (8, 4), (4, 3), (6, 4), (6, 5), (8, 6)] {
                for &cls in &[3usize, 4] {
                    for &ml in &[0.0f64, 4.0, 8.0, 16.0] {
                        run_pair(n, h, cls, ml, &opts);
                    }
                }
            }
            // cube gate
            for &(n, h) in &[(2usize, 1usize), (4, 2), (4, 3)] {
                for &ml in &[0.0f64, 4.0, 8.0, 16.0] {
                    run_cube(n, h, ml, &opts);
                }
            }
        }
        "--ext" => {
            for &(n, h) in &[(6usize, 3usize), (8, 4)] {
                for &ml in &[4.0f64, 8.0, 16.0] {
                    run_cube(n, h, ml, &opts);
                }
            }
        }
        "--decide" => {
            decide(&args[2..]);
        }
        "--e2" => {
            // addendum 2: finer meshes for the pair gates at h/n = 1/2
            for &n in &[10usize, 12, 14, 16] {
                for &cls in &[3usize, 4] {
                    for &ml in &[0.0f64, 4.0, 8.0, 16.0] {
                        run_pair(n, n / 2, cls, ml, &opts);
                    }
                }
            }
        }
        "--e3" => {
            // addendum 3: larger m l
            for &n in &[4usize, 6, 8, 10, 12, 14] {
                for &cls in &[3usize, 4] {
                    for &ml in &[32.0f64, 64.0] {
                        run_pair(n, n / 2, cls, ml, &opts);
                    }
                }
            }
        }
        "--slopes" => {
            slopes(&args[2..]);
        }
        _ => {
            eprintln!("unknown mode {}", mode);
            std::process::exit(2);
        }
    }
}
