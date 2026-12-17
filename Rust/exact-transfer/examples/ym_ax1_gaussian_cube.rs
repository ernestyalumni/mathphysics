//! YM-AX1: Gaussian cube test for coarse plaquette fluxes.
//!
//! Model. Free (Gaussian) lattice gauge field in d dimensions (d = 2 and
//! d = 4) on a periodic lattice of even side N, with one real variable
//! A[x][mu] on every link. The flux of the plaquette (x; mu < nu) is
//!
//!     f = A[x][mu] + A[x+e_mu][nu] - A[x+e_nu][mu] - A[x][nu],
//!
//! the quadratic form is Q(A) = sum of f^2 over all plaquettes, and the
//! (improper) Gaussian density is exp(-Q(A)/2). As a matrix on link vectors
//! Q = B^T B, where B maps link vectors to plaquette fluxes; it is applied
//! matrix-free.
//!
//! Blocking. Block side 2. The coarse link (y, nu) is
//! C[y][nu] = A[2y][nu] + A[2y+e_nu][nu]; its path is those two fine links.
//! The coarse plaquette flux F_P is the oriented sum of its four coarse links
//! and equals the sum of the fluxes of the four fine plaquettes of its tiling.
//!
//! Cube. V'(x', n') is the set of fine links whose base point x satisfies
//! (x_i - x'_i mod N) < n' for every i. T is the set of coarse links whose
//! path contains a link of V'; R is the set of coarse plaquettes that contain
//! a coarse link of T. A fine plaquette is touched if one of its links is in
//! V'; t_P counts the touched fine plaquettes in the tiling of P, u_P = 4 - t_P.
//!
//! Variances. For a linear functional g = a . A:
//!   V_F(g) = variance of g given all links outside V',
//!   V_G(g) = variance of g given all coarse links not in T,
//!   lambda(g) = 1 - V_F(g) / V_G(g).
//! Both are computed as b^T (W^T Q W)^+ b with b = W^T a, where the columns of
//! W are orthonormal and every fine link belongs to at most one column:
//!   V_F: the unit vectors of the links of V';
//!   V_G: the unit vector of every fine link that is not on the path of a
//!        coarse link outside T, and (e_l1 - e_l2)/sqrt(2) for every coarse
//!        link outside T with path links l1, l2.
//! Each system is solved by conjugate gradients from zero (the operators are
//! positive semidefinite and singular, the systems are consistent for
//! gauge-invariant g). The same code path serves d = 2 and d = 4.
//!
//! Standard library only. Single thread.

use std::time::Instant;

const MAXD: usize = 4;
const CG_TOL: f64 = 1.0e-11;
const CG_MAXIT: usize = 20000;
const CG_FLAG: f64 = 1.0e-8;
const V1_TOL: f64 = 1.0e-7;
const V2_TOL: f64 = 1.0e-10;
const V3_SLACK: f64 = 1.0e-9;
const LAMBDA_THRESHOLD: f64 = 0.05;
const FULL_PASS_BUDGET_SECONDS: f64 = 900.0;
const SAMPLE_SIZE: usize = 200;
const SAMPLE_SEED: u64 = 0x0A51_2026_1217_0001;
const GAUGE_SEED: u64 = 20_261_217;
const NONE: u32 = u32::MAX;
const PLAQ_SIGN: [f64; 4] = [1.0, 1.0, -1.0, -1.0];

/// Deterministic generator (splitmix64).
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
        (self.next_u64() >> 11) as f64 / (1u64 << 53) as f64
    }

    fn below(&mut self, n: usize) -> usize {
        (self.next_u64() % (n as u64)) as usize
    }
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b.iter()).map(|(x, y)| x * y).sum()
}

fn tag(ok: bool) -> &'static str {
    if ok {
        "[pass]"
    } else {
        "[FAIL]"
    }
}

fn fmt_point(c: &[i64; MAXD], d: usize) -> String {
    let parts: Vec<String> = (0..d).map(|i| c[i].to_string()).collect();
    format!("({})", parts.join(","))
}

fn fmt_hist(h: &[usize; 5]) -> String {
    format!(
        "u=0:{} u=1:{} u=2:{} u=3:{} u=4:{}",
        h[0], h[1], h[2], h[3], h[4]
    )
}

/// Periodic hypercubic lattice with a table of the four links of every
/// plaquette. Link index = site * d + mu; plaquette index = site * planes + p.
struct Lattice {
    d: usize,
    n: usize,
    nsites: usize,
    planes: Vec<(usize, usize)>,
    plaq: Vec<[usize; 4]>,
}

/// A coarse plaquette: its fine base site (all coordinates even), its plane,
/// its four coarse links (each named by the first fine link of its path), the
/// coefficient vector of F_P on fine links, and its tiling by fine plaquettes.
struct CoarsePlaq {
    base: usize,
    plane: usize,
    clinks: [usize; 4],
    coef: Vec<(usize, f64)>,
    tiling: [usize; 4],
}

impl Lattice {
    fn new(d: usize, n: usize) -> Lattice {
        assert!((2..=MAXD).contains(&d) && n % 2 == 0);
        let mut nsites = 1usize;
        for _ in 0..d {
            nsites *= n;
        }
        let mut planes = Vec::new();
        for mu in 0..d {
            for nu in (mu + 1)..d {
                planes.push((mu, nu));
            }
        }
        let mut lat = Lattice {
            d,
            n,
            nsites,
            planes,
            plaq: Vec::new(),
        };
        let mut plaq = Vec::with_capacity(nsites * lat.planes.len());
        for s in 0..nsites {
            for p in 0..lat.planes.len() {
                let (mu, nu) = lat.planes[p];
                plaq.push([
                    lat.link(s, mu),
                    lat.link(lat.shift(s, mu, 1), nu),
                    lat.link(lat.shift(s, nu, 1), mu),
                    lat.link(s, nu),
                ]);
            }
        }
        lat.plaq = plaq;
        lat
    }

    fn nlinks(&self) -> usize {
        self.nsites * self.d
    }

    fn nplaq(&self) -> usize {
        self.plaq.len()
    }

    fn coords(&self, s: usize) -> [i64; MAXD] {
        let mut c = [0i64; MAXD];
        let mut r = s;
        for item in c.iter_mut().take(self.d) {
            *item = (r % self.n) as i64;
            r /= self.n;
        }
        c
    }

    fn site(&self, c: &[i64; MAXD]) -> usize {
        let n = self.n as i64;
        let mut s = 0usize;
        for i in (0..self.d).rev() {
            s = s * self.n + c[i].rem_euclid(n) as usize;
        }
        s
    }

    fn shift(&self, s: usize, mu: usize, k: i64) -> usize {
        let mut c = self.coords(s);
        c[mu] += k;
        self.site(&c)
    }

    fn link(&self, s: usize, mu: usize) -> usize {
        s * self.d + mu
    }

    /// (Q a)_l = (B^T B a)_l on the full lattice.
    fn apply_q(&self, a: &[f64]) -> Vec<f64> {
        let mut out = vec![0.0; self.nlinks()];
        for pl in &self.plaq {
            let f = a[pl[0]] + a[pl[1]] - a[pl[2]] - a[pl[3]];
            out[pl[0]] += f;
            out[pl[1]] += f;
            out[pl[2]] -= f;
            out[pl[3]] -= f;
        }
        out
    }

    /// Fine sites with all coordinates even (the coarse sites).
    fn coarse_sites(&self) -> Vec<usize> {
        (0..self.nsites)
            .filter(|&s| {
                let c = self.coords(s);
                (0..self.d).all(|i| c[i] % 2 == 0)
            })
            .collect()
    }

    fn coarse_path(&self, cs: usize, nu: usize) -> [usize; 2] {
        [self.link(cs, nu), self.link(self.shift(cs, nu, 1), nu)]
    }

    fn coarse_plaq(&self, cs: usize, p: usize) -> CoarsePlaq {
        let (mu, nu) = self.planes[p];
        let ends = [
            (cs, mu),
            (self.shift(cs, mu, 2), nu),
            (self.shift(cs, nu, 2), mu),
            (cs, nu),
        ];
        let mut clinks = [0usize; 4];
        let mut coef = Vec::with_capacity(8);
        for k in 0..4 {
            let path = self.coarse_path(ends[k].0, ends[k].1);
            clinks[k] = path[0];
            coef.push((path[0], PLAQ_SIGN[k]));
            coef.push((path[1], PLAQ_SIGN[k]));
        }
        let mut tiling = [0usize; 4];
        let np = self.planes.len();
        for i in 0..2usize {
            for j in 0..2usize {
                let x = self.shift(self.shift(cs, mu, i as i64), nu, j as i64);
                tiling[2 * i + j] = x * np + p;
            }
        }
        CoarsePlaq {
            base: cs,
            plane: p,
            clinks,
            coef,
            tiling,
        }
    }
}

/// The operator W^T Q W = (B W)^T (B W) for a W with orthonormal columns in
/// which every fine link belongs to at most one column. Row r of B W has at
/// most four entries (rcol, rcoef); links without a column carry coefficient 0.
struct Reduced {
    ncol: usize,
    col_of: Vec<u32>,
    w_of: Vec<f64>,
    rcol: Vec<u32>,
    rcoef: Vec<f64>,
}

impl Reduced {
    fn build(lat: &Lattice, col_of: Vec<u32>, w_of: Vec<f64>, ncol: usize) -> Reduced {
        let mut rcol = Vec::new();
        let mut rcoef = Vec::new();
        for pl in &lat.plaq {
            let mut cols = [0u32; 4];
            let mut cf = [0.0f64; 4];
            let mut any = false;
            for k in 0..4 {
                let c = col_of[pl[k]];
                if c != NONE {
                    any = true;
                    cols[k] = c;
                    cf[k] = PLAQ_SIGN[k] * w_of[pl[k]];
                }
            }
            if any {
                rcol.extend_from_slice(&cols);
                rcoef.extend_from_slice(&cf);
            }
        }
        Reduced {
            ncol,
            col_of,
            w_of,
            rcol,
            rcoef,
        }
    }

    fn nrows(&self) -> usize {
        self.rcol.len() / 4
    }

    /// b = W^T a for a sparse coefficient list a.
    fn reduce(&self, func: &[(usize, f64)]) -> Vec<f64> {
        let mut b = vec![0.0; self.ncol];
        for &(l, a) in func {
            let c = self.col_of[l];
            if c != NONE {
                b[c as usize] += self.w_of[l] * a;
            }
        }
        b
    }

    fn apply(&self, v: &[f64], out: &mut [f64]) {
        for o in out.iter_mut() {
            *o = 0.0;
        }
        for (c, w) in self.rcol.chunks_exact(4).zip(self.rcoef.chunks_exact(4)) {
            let i0 = c[0] as usize;
            let i1 = c[1] as usize;
            let i2 = c[2] as usize;
            let i3 = c[3] as usize;
            let f = w[0] * v[i0] + w[1] * v[i1] + w[2] * v[i2] + w[3] * v[i3];
            out[i0] += w[0] * f;
            out[i1] += w[1] * f;
            out[i2] += w[2] * f;
            out[i3] += w[3] * f;
        }
    }
}

/// Conjugate gradients from zero for a consistent positive semidefinite
/// system. Returns (b . x, iterations, true relative residual |b - M x|/|b|).
fn cg_solve(op: &Reduced, b: &[f64]) -> (f64, usize, f64) {
    let n = op.ncol;
    let bb = dot(b, b);
    if bb == 0.0 {
        return (0.0, 0, 0.0);
    }
    let mut x = vec![0.0; n];
    let mut r = b.to_vec();
    let mut p = b.to_vec();
    let mut ap = vec![0.0; n];
    let mut rr = bb;
    let mut it = 0usize;
    while it < CG_MAXIT {
        op.apply(&p, &mut ap);
        let pap = dot(&p, &ap);
        if !(pap > 0.0) {
            break;
        }
        let alpha = rr / pap;
        for i in 0..n {
            x[i] += alpha * p[i];
            r[i] -= alpha * ap[i];
        }
        it += 1;
        let rr_new = dot(&r, &r);
        if rr_new <= CG_TOL * CG_TOL * bb {
            break;
        }
        let beta = rr_new / rr;
        rr = rr_new;
        for i in 0..n {
            p[i] = r[i] + beta * p[i];
        }
    }
    op.apply(&x, &mut ap);
    let mut res2 = 0.0;
    for i in 0..n {
        let e = b[i] - ap[i];
        res2 += e * e;
    }
    (dot(b, &x), it, (res2 / bb).sqrt())
}

/// Counters for the conjugate-gradient solves and for validation V3.
struct Tally {
    pairs: usize,
    it_f_total: usize,
    it_f_max: usize,
    it_g_total: usize,
    it_g_max: usize,
    res_max: f64,
    unconverged: usize,
    v3_fail: usize,
    v3_max_ratio: f64,
    v3_min_vf: f64,
}

impl Tally {
    fn new() -> Tally {
        Tally {
            pairs: 0,
            it_f_total: 0,
            it_f_max: 0,
            it_g_total: 0,
            it_g_max: 0,
            res_max: 0.0,
            unconverged: 0,
            v3_fail: 0,
            v3_max_ratio: f64::NEG_INFINITY,
            v3_min_vf: f64::INFINITY,
        }
    }

    fn merge(&mut self, o: &Tally) {
        self.pairs += o.pairs;
        self.it_f_total += o.it_f_total;
        self.it_f_max = self.it_f_max.max(o.it_f_max);
        self.it_g_total += o.it_g_total;
        self.it_g_max = self.it_g_max.max(o.it_g_max);
        self.res_max = self.res_max.max(o.res_max);
        self.unconverged += o.unconverged;
        self.v3_fail += o.v3_fail;
        self.v3_max_ratio = self.v3_max_ratio.max(o.v3_max_ratio);
        self.v3_min_vf = self.v3_min_vf.min(o.v3_min_vf);
    }

    fn cg_line(&self) -> String {
        let p = self.pairs.max(1) as f64;
        format!(
            "CG: {} solve pairs; V_F iterations mean {:.1} max {}; V_G iterations mean {:.1} max {}; largest true relative residual {:.3e}; solves above 1e-8: {}",
            self.pairs,
            self.it_f_total as f64 / p,
            self.it_f_max,
            self.it_g_total as f64 / p,
            self.it_g_max,
            self.res_max,
            self.unconverged
        )
    }

    fn v3_line(&self) -> String {
        format!(
            "V3 {} 0 <= V_F <= V_G (1 + 1e-9) in {} of {} solve pairs; largest V_F/V_G = {:.12}; smallest V_F = {:.6e}",
            tag(self.v3_fail == 0),
            self.pairs - self.v3_fail,
            self.pairs,
            self.v3_max_ratio,
            self.v3_min_vf
        )
    }
}

/// Geometry and operators of one cube class V'(x', n').
struct CubeClass {
    n_v: usize,
    n_t: usize,
    touched: Vec<bool>,
    n_touched: usize,
    n_touched_tileable: usize,
    covered_ok: bool,
    r: Vec<CoarsePlaq>,
    t_of: Vec<usize>,
    m_t: usize,
    op_f: Reduced,
    op_g: Reduced,
}

fn build_class(lat: &Lattice, xp: &[i64; MAXD], np: usize) -> CubeClass {
    assert!(lat.n >= 2 * np + 4, "N >= 2 n' + 4 is required");
    let d = lat.d;
    let n = lat.n as i64;
    let nl = lat.nlinks();

    // Links of V'.
    let mut in_v = vec![false; nl];
    let mut n_v = 0usize;
    for s in 0..lat.nsites {
        let c = lat.coords(s);
        if (0..d).all(|i| (c[i] - xp[i]).rem_euclid(n) < np as i64) {
            for mu in 0..d {
                in_v[lat.link(s, mu)] = true;
                n_v += 1;
            }
        }
    }

    // Coarse links of T, named by the first fine link of their path.
    let csites = lat.coarse_sites();
    let mut in_t = vec![false; nl];
    let mut n_t = 0usize;
    for &cs in &csites {
        for nu in 0..d {
            let path = lat.coarse_path(cs, nu);
            if in_v[path[0]] || in_v[path[1]] {
                in_t[path[0]] = true;
                n_t += 1;
            }
        }
    }

    // Touched fine plaquettes.
    let touched: Vec<bool> = lat
        .plaq
        .iter()
        .map(|pl| pl.iter().any(|&l| in_v[l]))
        .collect();
    let n_touched = touched.iter().filter(|&&b| b).count();

    // Coarse plaquettes of R with their t_P.
    let mut r = Vec::new();
    let mut t_of = Vec::new();
    let mut covered = vec![false; lat.nplaq()];
    for &cs in &csites {
        for p in 0..lat.planes.len() {
            let cp = lat.coarse_plaq(cs, p);
            if cp.clinks.iter().any(|&c| in_t[c]) {
                let t = cp.tiling.iter().filter(|&&q| touched[q]).count();
                for &q in &cp.tiling {
                    covered[q] = true;
                }
                t_of.push(t);
                r.push(cp);
            }
        }
    }
    // A fine plaquette can lie in the tiling of a coarse plaquette only if its
    // base point has even coordinates in the directions transverse to its
    // plane (always the case in d = 2). Every touched fine plaquette of that
    // kind must lie in the tiling of some P in R.
    let nplanes = lat.planes.len();
    let mut n_touched_tileable = 0usize;
    let mut covered_ok = true;
    for q in 0..lat.nplaq() {
        if !touched[q] {
            continue;
        }
        let (mu, nu) = lat.planes[q % nplanes];
        let c = lat.coords(q / nplanes);
        if (0..d).all(|i| i == mu || i == nu || c[i] % 2 == 0) {
            n_touched_tileable += 1;
            if !covered[q] {
                covered_ok = false;
            }
        }
    }
    let m_t: usize = t_of.iter().sum();

    // W for V_F: unit vectors of the links of V'.
    let mut col_of = vec![NONE; nl];
    let mut w_of = vec![0.0; nl];
    let mut ncol = 0usize;
    for l in 0..nl {
        if in_v[l] {
            col_of[l] = ncol as u32;
            w_of[l] = 1.0;
            ncol += 1;
        }
    }
    let op_f = Reduced::build(lat, col_of, w_of, ncol);

    // W for V_G: antisymmetric pair for every coarse link outside T, unit
    // vector for every other fine link.
    let mut col_of = vec![NONE; nl];
    let mut w_of = vec![0.0; nl];
    let mut ncol = 0usize;
    let h = 0.5f64.sqrt();
    for &cs in &csites {
        for nu in 0..d {
            let path = lat.coarse_path(cs, nu);
            if !in_t[path[0]] {
                col_of[path[0]] = ncol as u32;
                w_of[path[0]] = h;
                col_of[path[1]] = ncol as u32;
                w_of[path[1]] = -h;
                ncol += 1;
            }
        }
    }
    for l in 0..nl {
        if col_of[l] == NONE {
            col_of[l] = ncol as u32;
            w_of[l] = 1.0;
            ncol += 1;
        }
    }
    let op_g = Reduced::build(lat, col_of, w_of, ncol);

    CubeClass {
        n_v,
        n_t,
        touched,
        n_touched,
        n_touched_tileable,
        covered_ok,
        r,
        t_of,
        m_t,
        op_f,
        op_g,
    }
}

fn class_line(lat: &Lattice, xp: &[i64; MAXD], np: usize, cls: &CubeClass) -> String {
    let mut hist = [0usize; 5];
    for &t in &cls.t_of {
        hist[4 - t] += 1;
    }
    format!(
        "d={} N={} n'={} x'={}: |V'|={} links, |T|={}, |R|={}, touched fine plaquettes={}, of which {} have even transverse coordinates (all of those in tilings of R: {}), m_t={}, hist u_P [{}], columns V_F={} V_G={}, rows V_F={} V_G={}",
        lat.d,
        lat.n,
        np,
        fmt_point(xp, lat.d),
        cls.n_v,
        cls.n_t,
        cls.r.len(),
        cls.n_touched,
        cls.n_touched_tileable,
        if cls.covered_ok && cls.m_t == cls.n_touched_tileable { "yes" } else { "NO" },
        cls.m_t,
        fmt_hist(&hist),
        cls.op_f.ncol,
        cls.op_g.ncol,
        cls.op_f.nrows(),
        cls.op_g.nrows()
    )
}

struct Var {
    vf: f64,
    vg: f64,
    lam: f64,
    it_f: usize,
    it_g: usize,
    res_f: f64,
    res_g: f64,
}

fn variances(cls: &CubeClass, func: &[(usize, f64)], tally: &mut Tally) -> Var {
    let bf = cls.op_f.reduce(func);
    let (vf, it_f, res_f) = cg_solve(&cls.op_f, &bf);
    let bg = cls.op_g.reduce(func);
    let (vg, it_g, res_g) = cg_solve(&cls.op_g, &bg);
    tally.pairs += 1;
    tally.it_f_total += it_f;
    tally.it_f_max = tally.it_f_max.max(it_f);
    tally.it_g_total += it_g;
    tally.it_g_max = tally.it_g_max.max(it_g);
    tally.res_max = tally.res_max.max(res_f).max(res_g);
    if !(res_f <= CG_FLAG) {
        tally.unconverged += 1;
        println!(
            "[WARN] V_F solve stopped at true relative residual {:.3e} after {} iterations",
            res_f, it_f
        );
    }
    if !(res_g <= CG_FLAG) {
        tally.unconverged += 1;
        println!(
            "[WARN] V_G solve stopped at true relative residual {:.3e} after {} iterations",
            res_g, it_g
        );
    }
    let ok = vf >= 0.0 && vf <= vg * (1.0 + V3_SLACK);
    if !ok {
        tally.v3_fail += 1;
        println!("[FAIL] V3 violated: V_F = {:.15e}, V_G = {:.15e}", vf, vg);
    }
    if vg > 0.0 {
        tally.v3_max_ratio = tally.v3_max_ratio.max(vf / vg);
    }
    tally.v3_min_vf = tally.v3_min_vf.min(vf);
    Var {
        vf,
        vg,
        lam: 1.0 - vf / vg,
        it_f,
        it_g,
        res_f,
        res_g,
    }
}

/// V2 on one lattice. Returns (pass, relative norm of Q on a pure gauge,
/// largest |a_P . gauge|).
fn validate_gauge(lat: &Lattice, rng: &mut Rng) -> (bool, f64, f64) {
    let nl = lat.nlinks();
    let theta: Vec<f64> = (0..lat.nsites).map(|_| 2.0 * rng.uniform() - 1.0).collect();
    let mut a = vec![0.0; nl];
    for s in 0..lat.nsites {
        for mu in 0..lat.d {
            a[lat.link(s, mu)] = theta[lat.shift(s, mu, 1)] - theta[s];
        }
    }
    let qa = lat.apply_q(&a);
    let rel = (dot(&qa, &qa) / dot(&a, &a)).sqrt();

    // A generic vector, to show that Q does not vanish identically.
    let g: Vec<f64> = (0..nl).map(|_| 2.0 * rng.uniform() - 1.0).collect();
    let qg = lat.apply_q(&g);
    let rel_generic = (dot(&qg, &qg) / dot(&g, &g)).sqrt();

    let mut max_dot = 0.0f64;
    let mut max_tile = 0.0f64;
    let mut count = 0usize;
    let mut scratch = vec![0.0; nl];
    for &cs in &lat.coarse_sites() {
        for p in 0..lat.planes.len() {
            let cp = lat.coarse_plaq(cs, p);
            let dp: f64 = cp.coef.iter().map(|&(l, c)| c * a[l]).sum();
            max_dot = max_dot.max(dp.abs());
            // Tiling identity: a_P = B^T (indicator of the tiling of P).
            for &(l, c) in &cp.coef {
                scratch[l] += c;
            }
            for &q in &cp.tiling {
                for k in 0..4 {
                    scratch[lat.plaq[q][k]] -= PLAQ_SIGN[k];
                }
            }
            for &(l, _) in &cp.coef {
                max_tile = max_tile.max(scratch[l].abs());
                scratch[l] = 0.0;
            }
            for &q in &cp.tiling {
                for k in 0..4 {
                    let l = lat.plaq[q][k];
                    max_tile = max_tile.max(scratch[l].abs());
                    scratch[l] = 0.0;
                }
            }
            count += 1;
        }
    }
    let ok = rel < V2_TOL && max_dot <= V2_TOL && max_tile == 0.0;
    println!(
        "V2 {} d={} N={}: |Q gauge|/|gauge| = {:.3e} (generic vector: {:.3e}); max |a_P . gauge| over {} coarse plaquettes = {:.3e}; max |a_P - B^T tiling| = {:.1e}",
        tag(ok),
        lat.d,
        lat.n,
        rel,
        rel_generic,
        count,
        max_dot,
        max_tile
    );
    (ok, rel, max_dot)
}

/// V1: exact two-dimensional formula for lambda(F_P), all four classes.
fn validation_v1(tally: &mut Tally) -> (bool, f64) {
    let mut all_ok = true;
    let mut worst = 0.0f64;
    for np in [2usize, 3, 4] {
        let lat = Lattice::new(2, 2 * np + 4);
        for bits in 0..4usize {
            let xp = [(bits & 1) as i64, ((bits >> 1) & 1) as i64, 0, 0];
            let cls = build_class(&lat, &xp, np);
            let m = 4.0 * cls.r.len() as f64;
            let mt = cls.m_t as f64;
            let mut local = Tally::new();
            let mut dev = 0.0f64;
            let mut dev_f = 0.0f64;
            let mut dev_g = 0.0f64;
            let example_base = lat.site(&[-2, 0, 0, 0]);
            for (i, cp) in cls.r.iter().enumerate() {
                let t = cls.t_of[i] as f64;
                let v = variances(&cls, &cp.coef, &mut local);
                let vf_exact = t * (1.0 - t / mt);
                let vg_exact = 4.0 * (1.0 - 4.0 / m);
                let lam_exact = 1.0 - vf_exact / vg_exact;
                dev = dev.max((v.lam - lam_exact).abs());
                dev_f = dev_f.max((v.vf - vf_exact).abs());
                dev_g = dev_g.max((v.vg - vg_exact).abs());
                if np == 2 && bits == 0 && cp.base == example_base && cp.plane == 0 {
                    println!(
                        "   example n'=2 x'=(0,0), coarse plaquette with fine base point (-2,0): t={} m_t={} M={} lambda={:.12} (7/16 = {:.12}) V_F={:.12} V_G={:.12}",
                        cls.t_of[i],
                        cls.m_t,
                        4 * cls.r.len(),
                        v.lam,
                        7.0 / 16.0,
                        v.vf,
                        v.vg
                    );
                }
            }
            let covered = cls.covered_ok
                && cls.n_touched_tileable == cls.n_touched
                && cls.m_t == cls.n_touched;
            let ok = dev <= V1_TOL && covered;
            all_ok = all_ok && ok;
            worst = worst.max(dev);
            println!("V1 {} {}", tag(ok), class_line(&lat, &xp, np, &cls));
            println!(
                "   M={} max |lambda - formula| = {:.3e}; max |V_F - t(1-t/m_t)| = {:.3e}; max |V_G - 4(1-4/M)| = {:.3e}; CG iterations max V_F {} V_G {}",
                4 * cls.r.len(),
                dev,
                dev_f,
                dev_g,
                local.it_f_max,
                local.it_g_max
            );
            tally.merge(&local);
        }
    }
    (all_ok, worst)
}

struct RatioOut {
    ratio: f64,
    se: f64,
    sampled: bool,
    exact: Option<f64>,
    seconds: f64,
}

/// Averaged one-plaquette ratio
///   [sum over classes and P in R of (V_G - V_F)] / [sum of V_G],
/// with the given class representatives and multiplicities. With a cap smaller
/// than |R| a uniform sample without replacement of that size is used for the
/// class, and sample means with standard errors are printed.
fn averaged_ratio(
    lat: &Lattice,
    np: usize,
    reps: &[([i64; MAXD], f64)],
    cap: Option<usize>,
    tally: &mut Tally,
) -> RatioOut {
    let d = lat.d;
    let t_all = Instant::now();
    let mut sampled = false;
    let mut data: Vec<(f64, usize, Vec<f64>, Vec<f64>)> = Vec::new();
    let mut ex_num = 0.0f64;
    let mut ex_den = 0.0f64;
    let mut first_coef: Option<Vec<(usize, f64)>> = None;
    for (ci, (xp, mult)) in reps.iter().enumerate() {
        let t0 = Instant::now();
        let cls = build_class(lat, xp, np);
        let n_r = cls.r.len();
        if first_coef.is_none() && n_r > 0 {
            first_coef = Some(cls.r[0].coef.clone());
        }
        let mut order: Vec<usize> = (0..n_r).collect();
        let mut s = n_r;
        if let Some(c) = cap {
            if c < n_r {
                let mut rng = Rng(SAMPLE_SEED ^ ((np as u64) << 16) ^ (ci as u64));
                for i in 0..c {
                    let j = i + rng.below(n_r - i);
                    order.swap(i, j);
                }
                order.truncate(c);
                s = c;
                sampled = true;
            }
        }
        let mut local = Tally::new();
        let mut gs = Vec::with_capacity(s);
        let mut ds = Vec::with_capacity(s);
        let mut n_big = 0usize;
        let mut lam_min = f64::INFINITY;
        let mut lam_max = f64::NEG_INFINITY;
        let mut u_count = [0usize; 5];
        let mut u_lam = [0.0f64; 5];
        let mut u_vf = [0.0f64; 5];
        let mut u_vg = [0.0f64; 5];
        for &i in &order {
            let v = variances(&cls, &cls.r[i].coef, &mut local);
            gs.push(v.vg);
            ds.push(v.vg - v.vf);
            if v.lam > LAMBDA_THRESHOLD {
                n_big += 1;
            }
            lam_min = lam_min.min(v.lam);
            lam_max = lam_max.max(v.lam);
            let u = 4 - cls.t_of[i];
            u_count[u] += 1;
            u_lam[u] += v.lam;
            u_vf[u] += v.vf;
            u_vg[u] += v.vg;
        }
        if d == 2 {
            let m = 4.0 * n_r as f64;
            let mt = cls.m_t as f64;
            for &t in &cls.t_of {
                let t = t as f64;
                let vg = 4.0 * (1.0 - 4.0 / m);
                let vf = t * (1.0 - t / mt);
                ex_den += mult * vg;
                ex_num += mult * (vg - vf);
            }
        }
        let sum_g: f64 = gs.iter().sum();
        let sum_d: f64 = ds.iter().sum();
        println!(
            " class {} multiplicity {}: {}",
            ci,
            mult,
            class_line(lat, xp, np, &cls)
        );
        if s == n_r {
            println!(
                "   full pass over R: sum V_G = {:.12e}, sum (V_G - V_F) = {:.12e}, class ratio = {:.12}, P with lambda > 0.05: {} of {}, lambda min {:.6e} max {:.6e}",
                sum_g,
                sum_d,
                sum_d / sum_g,
                n_big,
                n_r,
                lam_min,
                lam_max
            );
        } else {
            let sf = s as f64;
            let mean_g = sum_g / sf;
            let mean_d = sum_d / sf;
            let fpc = 1.0 - sf / n_r as f64;
            let var_g = gs.iter().map(|x| (x - mean_g) * (x - mean_g)).sum::<f64>() / (sf - 1.0);
            let var_d = ds.iter().map(|x| (x - mean_d) * (x - mean_d)).sum::<f64>() / (sf - 1.0);
            println!(
                "   SAMPLE of {} of {} plaquettes of R (uniform, without replacement, fixed seed): mean V_G = {:.9e} +- {:.2e}, mean (V_G - V_F) = {:.9e} +- {:.2e}, class ratio estimate = {:.9}, P with lambda > 0.05: {} of {} sampled, lambda min {:.6e} max {:.6e}",
                s,
                n_r,
                mean_g,
                (var_g / sf * fpc).sqrt(),
                mean_d,
                (var_d / sf * fpc).sqrt(),
                sum_d / sum_g,
                n_big,
                s,
                lam_min,
                lam_max
            );
            println!(
                "   estimated sums: sum V_G ~ {:.9e}, sum (V_G - V_F) ~ {:.9e}",
                mean_g * n_r as f64,
                mean_d * n_r as f64
            );
        }
        let mut parts = Vec::new();
        for u in 0..5 {
            if u_count[u] > 0 {
                let c = u_count[u] as f64;
                parts.push(format!(
                    "u={}: n={} mean V_F={:.9e} mean V_G={:.9e} mean lambda={:.9}",
                    u,
                    u_count[u],
                    u_vf[u] / c,
                    u_vg[u] / c,
                    u_lam[u] / c
                ));
            }
        }
        println!("   by u_P: {}", parts.join("; "));
        println!(
            "   {}; time {:.2} s",
            local.cg_line(),
            t0.elapsed().as_secs_f64()
        );
        tally.merge(&local);
        data.push((*mult, n_r, gs, ds));
    }
    let mut num = 0.0f64;
    let mut den = 0.0f64;
    for (mult, n_r, gs, ds) in &data {
        let scale = mult * (*n_r as f64) / gs.len() as f64;
        num += scale * ds.iter().sum::<f64>();
        den += scale * gs.iter().sum::<f64>();
    }
    let ratio = num / den;
    let mut var = 0.0f64;
    for (mult, n_r, gs, ds) in &data {
        let s = gs.len();
        if s < *n_r && s > 1 {
            let sf = s as f64;
            let e: Vec<f64> = (0..s).map(|i| ds[i] - ratio * gs[i]).collect();
            let mean = e.iter().sum::<f64>() / sf;
            let v = e.iter().map(|x| (x - mean) * (x - mean)).sum::<f64>() / (sf - 1.0);
            let fpc = 1.0 - sf / *n_r as f64;
            let se_c = *n_r as f64 * (v / sf * fpc).sqrt();
            var += mult * mult * se_c * se_c;
        }
    }
    let se = var.sqrt() / den;
    println!(
        " weighted totals: sum V_G = {:.12e}, sum (V_G - V_F) = {:.12e}",
        den, num
    );
    // Second-order functions (added by the lead researcher after the first run).
    // For a Gaussian flux F with variance V_G given the coarse exterior and V_F given the fine
    // exterior, the centered square (F - E[F|G])^2 - V_G has ratio ((V_G - V_F)/V_G)^2, and the
    // square F^2 (the leading part of a plaquette trace) has leak 2 (V_G - V_F)^2 + 4 m2 (V_G - V_F)
    // and norm 2 V_G^2 + 4 m2 V_G, with m2 = Var(F) - V_G the variance of E[F|G]. Var(F) is the
    // unconditional variance of one coarse plaquette flux on this torus, the same for every P.
    if let Some(coef) = &first_coef {
        let nlink = lat.nlinks();
        let full = Reduced::build(lat, (0..nlink as u32).collect(), vec![1.0; nlink], nlink);
        let (sigma2, its, res) = cg_solve(&full, &full.reduce(coef));
        let mut num_sq = 0.0f64;
        let mut den_sq = 0.0f64;
        let mut num_tr = 0.0f64;
        let mut den_tr = 0.0f64;
        for (mult, n_r, gs, ds) in &data {
            let scale = mult * (*n_r as f64) / gs.len() as f64;
            for (vg, leak) in gs.iter().zip(ds.iter()) {
                let m2 = (sigma2 - vg).max(0.0);
                num_sq += scale * leak * leak;
                den_sq += scale * vg * vg;
                num_tr += scale * (2.0 * leak * leak + 4.0 * m2 * leak);
                den_tr += scale * (2.0 * vg * vg + 4.0 * m2 * vg);
            }
        }
        // Standard errors of the two second-order ratios when a class was sampled.
        let mut var_sq = 0.0f64;
        let mut var_tr = 0.0f64;
        for (mult, n_r, gs, ds) in &data {
            let s = gs.len();
            if s < *n_r && s > 1 {
                let sf = s as f64;
                let fpc = 1.0 - sf / *n_r as f64;
                let spread = |e: Vec<f64>| {
                    let mean = e.iter().sum::<f64>() / sf;
                    e.iter().map(|x| (x - mean) * (x - mean)).sum::<f64>() / (sf - 1.0)
                };
                let e_sq: Vec<f64> = (0..s).map(|i| ds[i] * ds[i] - (num_sq / den_sq) * gs[i] * gs[i]).collect();
                let e_tr: Vec<f64> = (0..s)
                    .map(|i| {
                        let m2 = (sigma2 - gs[i]).max(0.0);
                        2.0 * ds[i] * ds[i] + 4.0 * m2 * ds[i] - (num_tr / den_tr) * (2.0 * gs[i] * gs[i] + 4.0 * m2 * gs[i])
                    })
                    .collect();
                let weight = mult * *n_r as f64;
                var_sq += weight * weight * spread(e_sq) / sf * fpc;
                var_tr += weight * weight * spread(e_tr) / sf * fpc;
            }
        }
        if var_sq > 0.0 || var_tr > 0.0 {
            println!(
                " second order, sampled: standard errors {:.1e} (centered squares) and {:.1e} (squares F_P^2)",
                var_sq.sqrt() / den_sq,
                var_tr.sqrt() / den_tr
            );
        }
        println!(
            " second order: unconditional Var(F_P) = {:.12e} (CG {} iterations, residual {:.2e}); centered squares: sum (V_G - V_F)^2 / sum V_G^2 = {:.12}; squares F_P^2: ratio = {:.12}",
            sigma2,
            its,
            res,
            num_sq / den_sq,
            num_tr / den_tr
        );
    }
    RatioOut {
        ratio,
        se,
        sampled,
        exact: if d == 2 { Some(ex_num / ex_den) } else { None },
        seconds: t_all.elapsed().as_secs_f64(),
    }
}

/// One representative per number k of odd coordinates, x' = (1,..,1,0,..,0),
/// with multiplicity binomial(d, k).
fn class_reps(d: usize) -> Vec<([i64; MAXD], f64)> {
    let mut out = Vec::new();
    for k in 0..=d {
        let mut xp = [0i64; MAXD];
        for item in xp.iter_mut().take(k) {
            *item = 1;
        }
        let mut mult = 1.0f64;
        for i in 0..k {
            mult = mult * (d - i) as f64 / (i + 1) as f64;
        }
        out.push((xp, mult.round()));
    }
    out
}

fn all_classes(d: usize) -> Vec<([i64; MAXD], f64)> {
    let mut out = Vec::new();
    for bits in 0..(1usize << d) {
        let mut xp = [0i64; MAXD];
        for (i, item) in xp.iter_mut().enumerate().take(d) {
            *item = ((bits >> i) & 1) as i64;
        }
        out.push((xp, 1.0));
    }
    out
}

/// A named run: single coarse plaquettes (name, fine base point, plane index,
/// expected t_P) and g3 = sum of F_P over R. Returns the mean wall time of one
/// single-plaquette solve pair.
fn run_case(
    label: &str,
    lat: &Lattice,
    xp: &[i64; MAXD],
    np: usize,
    singles: &[(&str, [i64; MAXD], usize, usize)],
    tally: &mut Tally,
) -> f64 {
    let d = lat.d;
    let cls = build_class(lat, xp, np);
    println!("{}: {}", label, class_line(lat, xp, np, &cls));
    let mut secs = 0.0f64;
    for (name, base, plane, t_expected) in singles {
        let cs = lat.site(base);
        let cp = lat.coarse_plaq(cs, *plane);
        let in_r = cls.r.iter().any(|q| q.base == cs && q.plane == *plane);
        let t = cp.tiling.iter().filter(|&&q| cls.touched[q]).count();
        let t0 = Instant::now();
        let v = variances(&cls, &cp.coef, tally);
        secs += t0.elapsed().as_secs_f64();
        let (mu, nu) = lat.planes[*plane];
        println!(
            "   {} = F_P, plane ({},{}), fine base point {} (in R: {}): t_P={} u_P={} (expected t={} {}), V_F = {:.12e}, V_G = {:.12e}, lambda = {:.12}; CG iterations V_F {} V_G {}, true residuals {:.2e} {:.2e}",
            name,
            mu,
            nu,
            fmt_point(base, d),
            if in_r { "yes" } else { "NO" },
            t,
            4 - t,
            t_expected,
            tag(t == *t_expected),
            v.vf,
            v.vg,
            v.lam,
            v.it_f,
            v.it_g,
            v.res_f,
            v.res_g
        );
    }
    let mut func: Vec<(usize, f64)> = Vec::new();
    for cp in &cls.r {
        func.extend_from_slice(&cp.coef);
    }
    // Coefficient vector of g3 on fine links and its two reduced right-hand
    // sides. If both vanish, g3 is a function of the conditioning variables
    // alone: V_F = V_G = 0 and lambda is the undefined quotient 0/0.
    let mut dense = vec![0.0f64; lat.nlinks()];
    for &(l, c) in &func {
        dense[l] += c;
    }
    let nonzero = dense.iter().filter(|&&c| c != 0.0).count();
    let bf = cls.op_f.reduce(&func);
    let bg = cls.op_g.reduce(&func);
    let norm_f = dot(&bf, &bf).sqrt();
    let norm_g = dot(&bg, &bg).sqrt();
    if norm_f == 0.0 && norm_g == 0.0 {
        println!(
            "   g3 = sum of F_P over the {} plaquettes of R: {} nonzero fine-link coefficients; |W_F^T a| = {:.3e}, |W_G^T a| = {:.3e}: both right-hand sides vanish exactly, so g3 is a function of the coarse links outside T alone; V_F = 0, V_G = 0, lambda = 0/0 (undefined); no solve performed",
            cls.r.len(),
            nonzero,
            norm_f,
            norm_g
        );
    } else {
        let v = variances(&cls, &func, tally);
        println!(
            "   g3 = sum of F_P over the {} plaquettes of R: {} nonzero fine-link coefficients; |W_F^T a| = {:.3e}, |W_G^T a| = {:.3e}; V_F = {:.12e}, V_G = {:.12e}, lambda = {:.12}; CG iterations V_F {} V_G {}, true residuals {:.2e} {:.2e}",
            cls.r.len(),
            nonzero,
            norm_f,
            norm_g,
            v.vf,
            v.vg,
            v.lam,
            v.it_f,
            v.it_g,
            v.res_f,
            v.res_g
        );
    }
    secs / singles.len().max(1) as f64
}

/// Sample size per representative class for the n' = 8 mode.
const SAMPLE_SIZE_N8: usize = 120;

fn main() {
    let t_start = Instant::now();
    if std::env::args().any(|a| a == "n8") {
        // Added by the lead researcher: class-averaged ratios at n' = 8 on 20^4, from a sample.
        println!(
            "YM-AX1 free field, d = 4, n' = 8, N = 20: class-averaged one-plaquette ratios from a sample of {} plaquettes of R per representative class (uniform, without replacement, fixed seed)",
            SAMPLE_SIZE_N8
        );
        let lat20 = Lattice::new(4, 20);
        let mut tally = Tally::new();
        let out = averaged_ratio(&lat20, 8, &class_reps(4), Some(SAMPLE_SIZE_N8), &mut tally);
        println!(
            " d=4 n'=8: ratio(8) = {:.6} +- {:.1e} (sample estimate, delta method with finite-population correction); n' * ratio = {:.4}; time {:.0} s",
            out.ratio,
            out.se,
            8.0 * out.ratio,
            out.seconds
        );
        println!(" {}", tally.cg_line());
        return;
    }
    println!("YM-AX1 Gaussian cube test: free lattice gauge field, cube-conditional variances of coarse plaquette fluxes");
    println!("Density exp(-Q/2), Q = sum of f^2 over plaquettes; block side 2; V_F = variance given all links outside V'; V_G = variance given all coarse links not in T; lambda = 1 - V_F/V_G.");
    println!("Solver: conjugate gradients from zero, matrix-free, stop at relative residual 1e-11 or 20000 iterations; the residual printed is the true one, |b - M x|/|b|.");
    println!();

    let mut global = Tally::new();

    // ---------------------------------------------------------------- V2
    println!("== V2: pure-gauge null vectors and gauge invariance of every F_P ==");
    let mut rng = Rng(GAUGE_SEED);
    let mut v2_ok = true;
    let mut v2_rel = 0.0f64;
    let mut v2_dot = 0.0f64;
    for &(d, n) in &[
        (2usize, 8usize),
        (2, 10),
        (2, 12),
        (2, 20),
        (4, 8),
        (4, 12),
    ] {
        let lat = Lattice::new(d, n);
        let (ok, rel, md) = validate_gauge(&lat, &mut rng);
        v2_ok = v2_ok && ok;
        v2_rel = v2_rel.max(rel);
        v2_dot = v2_dot.max(md);
    }
    println!(
        "V2 overall {}: largest |Q gauge|/|gauge| = {:.3e}, largest |a_P . gauge| = {:.3e}",
        tag(v2_ok),
        v2_rel,
        v2_dot
    );
    println!();

    // ---------------------------------------------------------------- V1
    println!("== V1: d = 2, lambda(F_P) = 1 - t_P (1 - t_P/m_t) / (4 (1 - 4/M)), M = 4|R|, all four classes, n' = 2, 3, 4, N = 2n'+4 ==");
    let mut t2 = Tally::new();
    let (v1_ok, v1_worst) = validation_v1(&mut t2);
    println!(
        "V1 overall {}: largest |lambda - formula| = {:.3e} (tolerance 1e-7)",
        tag(v1_ok),
        v1_worst
    );
    println!();

    // ------------------------------------------- d = 2 averaged ratio
    println!("== d = 2 averaged one-plaquette ratio (same code path as d = 4), representatives k = 0, 1, 2 with multiplicities 1, 2, 1 ==");
    let mut d2_rows = Vec::new();
    let mut d2_ok = true;
    for np in [2usize, 4, 8] {
        let lat = Lattice::new(2, 2 * np + 4);
        println!("d=2 n'={} N={}:", np, lat.n);
        let out = averaged_ratio(&lat, np, &class_reps(2), None, &mut t2);
        let exact = out.exact.unwrap_or(f64::NAN);
        let ok = (out.ratio - exact).abs() <= V1_TOL;
        d2_ok = d2_ok && ok;
        println!(
            " d=2 n'={}: ratio = {:.12}, exact formula = {:.12}, difference = {:.3e} {}; n' * ratio = {:.12}",
            np,
            out.ratio,
            exact,
            out.ratio - exact,
            tag(ok),
            np as f64 * out.ratio
        );
        d2_rows.push((np, out.ratio, exact));
    }
    println!("d = 2 solves: {}", t2.cg_line());
    println!("d = 2 solves: {}", t2.v3_line());
    global.merge(&t2);
    println!(
        "Validation status before the four-dimensional results: V1 {} V2 {} V3 (d = 2 solves) {}",
        tag(v1_ok),
        tag(v2_ok),
        tag(t2.v3_fail == 0)
    );
    println!(
        "elapsed {:.1} s",
        t_start.elapsed().as_secs_f64()
    );
    println!();

    // ---------------------------------------------------------- d = 4
    println!("== d = 4 results ==");
    let mut t4 = Tally::new();
    let lat8 = Lattice::new(4, 8);
    let zero = [0i64; MAXD];
    let ones = [1i64; MAXD];

    run_case(
        "Run A",
        &lat8,
        &zero,
        2,
        &[
            ("g1", [-2, 0, 0, 0], 0, 2),
            ("g2", [0, 0, 0, 0], 0, 4),
        ],
        &mut t4,
    );
    run_case(
        "Run B",
        &lat8,
        &ones,
        2,
        &[("g1", [2, 2, 2, 2], 0, 1)],
        &mut t4,
    );
    println!("elapsed {:.1} s", t_start.elapsed().as_secs_f64());
    println!();

    println!("-- averaged one-plaquette ratio, d = 4, n' = 2, N = 8, representatives k = 0..4 with multiplicities 1, 4, 6, 4, 1 --");
    let r2 = averaged_ratio(&lat8, 2, &class_reps(4), None, &mut t4);
    println!(
        " d=4 n'=2: ratio(2) = {:.12} (full pass, no sampling); n' * ratio = {:.12}; time {:.1} s",
        r2.ratio,
        2.0 * r2.ratio,
        r2.seconds
    );
    println!();

    println!("-- cross-check of the multiplicity weighting: d = 4, n' = 2, N = 8, all 16 classes x' in {{0,1}}^4, each with weight 1 --");
    let r2_all = averaged_ratio(&lat8, 2, &all_classes(4), None, &mut t4);
    println!(
        " d=4 n'=2 from all 16 classes: ratio(2) = {:.12}; difference from the representative computation = {:.3e} {}; time {:.1} s",
        r2_all.ratio,
        r2_all.ratio - r2.ratio,
        tag((r2_all.ratio - r2.ratio).abs() <= V1_TOL),
        r2_all.seconds
    );
    println!("elapsed {:.1} s", t_start.elapsed().as_secs_f64());
    println!();
    drop(lat8);

    let lat12 = Lattice::new(4, 12);
    let pair_seconds = run_case(
        "Run C",
        &lat12,
        &zero,
        4,
        &[
            ("g1", [-2, 0, 0, 0], 0, 2),
            ("g2", [0, 0, 0, 0], 0, 4),
        ],
        &mut t4,
    );
    println!("elapsed {:.1} s", t_start.elapsed().as_secs_f64());
    println!();

    println!("-- averaged one-plaquette ratio, d = 4, n' = 4, N = 12, representatives k = 0..4 with multiplicities 1, 4, 6, 4, 1 --");
    let reps4 = class_reps(4);
    let total_r: usize = reps4
        .iter()
        .map(|(xp, _)| build_class(&lat12, xp, 4).r.len())
        .sum();
    let projected = pair_seconds * total_r as f64;
    let cap = if projected <= FULL_PASS_BUDGET_SECONDS {
        None
    } else {
        let fit = (FULL_PASS_BUDGET_SECONDS / (reps4.len() as f64 * pair_seconds)).floor() as usize;
        Some(SAMPLE_SIZE.min(fit.max(20)))
    };
    println!(
        " calibration: {:.3} s per single-plaquette solve pair in run C, {} plaquettes in R over the five representatives, projected full pass {:.0} s (budget {:.0} s): {}",
        pair_seconds,
        total_r,
        projected,
        FULL_PASS_BUDGET_SECONDS,
        match cap {
            None => "FULL PASS".to_string(),
            Some(c) => format!("SAMPLING, at most {} plaquettes per representative class", c),
        }
    );
    let r4 = averaged_ratio(&lat12, 4, &reps4, cap, &mut t4);
    if r4.sampled {
        println!(
            " d=4 n'=4: ratio(4) = {:.9} +- {:.2e} (ESTIMATE FROM A SAMPLE; standard error by the delta method with finite-population correction); n' * ratio = {:.9} +- {:.2e}; time {:.1} s",
            r4.ratio,
            r4.se,
            4.0 * r4.ratio,
            4.0 * r4.se,
            r4.seconds
        );
    } else {
        println!(
            " d=4 n'=4: ratio(4) = {:.12} (full pass, no sampling); n' * ratio = {:.12}; time {:.1} s",
            r4.ratio,
            4.0 * r4.ratio,
            r4.seconds
        );
    }
    println!();
    global.merge(&t4);

    // -------------------------------------------------------- summary
    println!("== Summary ==");
    println!(
        "V1 {}: largest |lambda - formula| = {:.3e}",
        tag(v1_ok),
        v1_worst
    );
    println!(
        "V2 {}: largest |Q gauge|/|gauge| = {:.3e}, largest |a_P . gauge| = {:.3e}",
        tag(v2_ok),
        v2_rel,
        v2_dot
    );
    println!("{}", global.v3_line());
    println!("{}", global.cg_line());
    println!("d = 4 only: {}", t4.cg_line());
    for (np, ratio, exact) in &d2_rows {
        println!(
            "d=2 n'={}: ratio = {:.12}, exact = {:.12}, n' * ratio = {:.12}",
            np,
            ratio,
            exact,
            *np as f64 * ratio
        );
    }
    println!("d = 2 averaged-ratio cross-check against the exact formula: {}", tag(d2_ok));
    println!(
        "d=4 n'=2: ratio(2) = {:.12}, n' * ratio = {:.12} (full pass); all-16-classes value {:.12}",
        r2.ratio,
        2.0 * r2.ratio,
        r2_all.ratio
    );
    if r4.sampled {
        println!(
            "d=4 n'=4: ratio(4) = {:.9} +- {:.2e}, n' * ratio = {:.9} +- {:.2e} (SAMPLE ESTIMATE)",
            r4.ratio,
            r4.se,
            4.0 * r4.ratio,
            4.0 * r4.se
        );
    } else {
        println!(
            "d=4 n'=4: ratio(4) = {:.12}, n' * ratio = {:.12} (full pass)",
            r4.ratio,
            4.0 * r4.ratio
        );
    }
    println!("total run time {:.1} s", t_start.elapsed().as_secs_f64());
}
