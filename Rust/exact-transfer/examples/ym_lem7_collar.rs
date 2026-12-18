//! YM-LEM7: collar test of the two hypotheses of Lemma 7 in the free field.
//!
//! Model. Free (Gaussian) lattice gauge field in d dimensions (d = 2 and
//! d = 4) on a periodic lattice of even side N = 2 n' + 4, with one real
//! variable on every fine link and energy (1/2) a . Q a. Here Q = B^T B and B
//! maps link vectors to plaquette fluxes; Q is applied matrix-free. The law is
//! improper along the gauge directions; every functional used is gauge
//! invariant.
//!
//! Blocking. Block side 2. The coarse sites are the fine sites with all
//! coordinates even, the coarse link (y, nu) is the sum of the two fine links
//! of its straight path, and F_P is the flux of a coarse plaquette P.
//!
//! Cubes. The outer cube V' has side n' and base point x'. T is the set of
//! coarse links with a fine link in V', and R the set of coarse plaquettes
//! with a coarse link in T. For a collar of j fine layers the inner cube V''
//! has side n'' = n' - 2 j and base point x' + j (1,...,1); T'' = T(V'') and
//! R'' = R(V''). For j = 0 the inner cube is the outer cube.
//!
//! Free directions. A conditional variance of a linear functional a is
//! b^T (W^T Q W)^+ b with b = W^T a, where the orthonormal columns of W span
//! the link vectors that leave the conditioning variables unchanged:
//!   op_f   fine links outside V' fixed (sigma-algebra F);
//!   op_g   coarse links outside T fixed (G);
//!   op_g2  coarse links outside T'' fixed (G'');
//!   op_m   fine links outside V' and coarse links outside T'' fixed (F v G'');
//!   op_s   all coarse links fixed (W_S, the fluctuations no coarse function sees).
//! Every system is solved by conjugate gradients from zero.
//!
//! Single plaquettes. For P in R'' and g = F_P:
//!   V2 = Var(g | G''), V3 = Var(g | F v G''), lambda_tilde = 1 - V3 / V2;
//!   u = g - E[g | G''] as a link vector, u = Q z2 with z2 the solution of the
//!   op_g2 system expanded to links; VU = Var(u | F), eps1sq = 1 - VU / V2;
//!   VF = Var(g | F) and VG = Var(g | G) for the checks.
//!
//! Screening constant. eps_c^2 is the largest eigenvalue of
//! (1 - Pi_S)(1 - Pi_m)(1 - Pi_S) on the energy space of the fluctuations
//! given G'', where Pi_m and Pi_S are the Q-orthogonal projections onto the
//! spans of op_m and op_s. It is computed by power iteration; the Rayleigh
//! quotient is a lower bound that increases to it.
//!
//! Layer loss. delta_lin = 1 - [sum_k m_k sum_{P in R''} V2] /
//! [sum_k m_k sum_{P in R} VG] over the class representatives k (number of
//! odd coordinates of x') with multiplicities m_k.
//!
//! Modes. No argument: startup validations, d = 2 (n' = 4 and 8) and d = 4
//! with n' = 4. Argument `n8`: d = 4, n' = 8 on N = 20. The additional
//! argument `reduced` halves the two sample sizes. Two modes run the power
//! iteration only: `n12` (d = 4, n' = 12 on N = 28, j = 1 and 2) and `j0long`
//! (d = 4, n' = 4, j = 0, up to 1500 steps with a sharper stopping test).
//!
//! Standard library only. Single thread.

use std::time::Instant;

const MAXD: usize = 4;
const CG_TOL: f64 = 1.0e-11;
const CG_MAXIT: usize = 20000;
const CG_FLAG: f64 = 1.0e-8;
const NONE: u32 = u32::MAX;
const PLAQ_SIGN: [f64; 4] = [1.0, 1.0, -1.0, -1.0];

/// Relative slack of the per-plaquette inequalities.
const CHECK_TOL: f64 = 1.0e-8;
/// Relative tolerance of the reproductions (VA values, VB, u . z2 = V2).
const MATCH_TOL: f64 = 1.0e-9;
/// Absolute tolerance of the class-averaged ratio in VA.
const RATIO_TOL: f64 = 1.0e-8;
/// Absolute bound for exact screening in two dimensions (VC).
const SCREEN_TOL: f64 = 1.0e-9;
/// VD: |Q d chi| / |d chi| and |functional . d chi|.
const GAUGE_Q_TOL: f64 = 1.0e-12;
const GAUGE_F_TOL: f64 = 1.0e-10;
/// Bound for the energy fraction of the final vector in W_S.
const WS_TOL: f64 = 1.0e-8;
const RQ_UPPER_SLACK: f64 = 1.0e-9;
const RQ_LOWER_SLACK: f64 = 1.0e-6;

const POWER_MIN_STEPS: usize = 10;
const POWER_MAX_STEPS: usize = 150;
const POWER_LAG: usize = 5;
const POWER_REL: f64 = 1.0e-5;
const POWER_ZERO: f64 = 1.0e-12;
const POWER_PRINT: [usize; 7] = [1, 2, 5, 10, 20, 50, 100];

/// Stopping rule of the power iteration and the steps whose quotient is
/// printed: stop when steps >= min_steps and |rq - rq `lag` steps earlier|
/// <= rel * rq, or after max_steps. With `print_every` the quotient is
/// printed at the multiples of that number, otherwise at POWER_PRINT.
struct PowerRule {
    min_steps: usize,
    max_steps: usize,
    lag: usize,
    rel: f64,
    print_every: Option<usize>,
}

/// The rule of the default mode and of the modes `n8` and `n12`.
const STANDARD_RULE: PowerRule = PowerRule {
    min_steps: POWER_MIN_STEPS,
    max_steps: POWER_MAX_STEPS,
    lag: POWER_LAG,
    rel: POWER_REL,
    print_every: None,
};

/// The rule of the mode `j0long`.
const LONG_RULE: PowerRule = PowerRule {
    min_steps: 40,
    max_steps: 1500,
    lag: 20,
    rel: 1.0e-7,
    print_every: Some(100),
};

/// Mode `n12`: seconds of wall time after which no further case is started
/// and a running power iteration is stopped (the run has a hard time limit).
const N12_TIME_LIMIT: f64 = 3000.0;

const SINGLE_FULL_MAX: usize = 150;
const SINGLE_SAMPLE: usize = 60;
const SINGLE_SAMPLE_REDUCED: usize = 30;
const OUTER_FULL_MAX: usize = 400;
const OUTER_SAMPLE: usize = 100;
const OUTER_SAMPLE_REDUCED: usize = 50;

const SEED_GAUGE: u64 = 20_261_218;
const SEED_SINGLE: u64 = 0x1E77_2026_1218_0001;
const SEED_OUTER: u64 = 0x1E77_2026_1218_0002;
const SEED_POWER: u64 = 0x1E77_2026_1218_0003;
const SEED_SHIFT: u64 = 0x1E77_2026_1218_0004;

/// Reference values of YM-AX1 at d = 4, n' = 4, N = 12 (run C and the
/// class-averaged one-plaquette ratio).
const REF_G1_VF: f64 = 4.168175916097e-1;
const REF_G1_VG: f64 = 6.053522487038e-1;
const REF_G2_VF: f64 = 1.230188272029e0;
const REF_G2_VG: f64 = 1.345772848330e0;
const REF_RATIO4: f64 = 0.277109628076;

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

fn fmt_point(c: &[i64; MAXD], d: usize) -> String {
    let parts: Vec<String> = (0..d).map(|i| c[i].to_string()).collect();
    format!("({})", parts.join(","))
}

fn fmt_values(v: &[f64]) -> String {
    let parts: Vec<String> = v.iter().map(|x| format!("{:.9e}", x)).collect();
    format!("[{}]", parts.join(", "))
}

/// Counter of the tagged checks. Every tag printed by the program is issued
/// here, so the counts at the end equal the number of tags in the output.
struct Checks {
    pass: usize,
    fail: usize,
}

impl Checks {
    fn tag(&mut self, ok: bool) -> &'static str {
        if ok {
            self.pass += 1;
            "[pass]"
        } else {
            self.fail += 1;
            "[FAIL]"
        }
    }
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

/// b = W^T a for a dense link vector a.
fn reduce_dense(op: &Reduced, a: &[f64]) -> Vec<f64> {
    let mut b = vec![0.0; op.ncol];
    for (l, &c) in op.col_of.iter().enumerate() {
        if c != NONE {
            b[c as usize] += op.w_of[l] * a[l];
        }
    }
    b
}

/// z = W y as a link vector (0 on links without a column).
fn expand(op: &Reduced, y: &[f64]) -> Vec<f64> {
    op.col_of
        .iter()
        .zip(op.w_of.iter())
        .map(|(&c, &w)| if c != NONE { w * y[c as usize] } else { 0.0 })
        .collect()
}

/// phi . Q phi.
fn energy(lat: &Lattice, phi: &[f64]) -> f64 {
    dot(phi, &lat.apply_q(phi))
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

/// The same iteration and stopping rule as `cg_solve`, returning the solution
/// as well: (x, b . x, iterations, true relative residual).
fn cg_solve_vec(op: &Reduced, b: &[f64]) -> (Vec<f64>, f64, usize, f64) {
    let n = op.ncol;
    let bb = dot(b, b);
    if bb == 0.0 {
        return (vec![0.0; n], 0.0, 0, 0.0);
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
    let value = dot(b, &x);
    (x, value, it, (res2 / bb).sqrt())
}

/// Totals over all conjugate-gradient solves of the run.
struct Stats {
    solves: usize,
    iterations: usize,
    row_applications: u64,
    res_max: f64,
    flagged: usize,
    seconds: f64,
}

impl Stats {
    fn new() -> Stats {
        Stats {
            solves: 0,
            iterations: 0,
            row_applications: 0,
            res_max: 0.0,
            flagged: 0,
            seconds: 0.0,
        }
    }

    fn record(&mut self, op: &Reduced, what: &str, it: usize, res: f64, seconds: f64) {
        self.solves += 1;
        self.iterations += it;
        self.row_applications += (it as u64 + 1) * op.nrows() as u64;
        self.res_max = self.res_max.max(res);
        self.seconds += seconds;
        if !(res <= CG_FLAG) {
            self.flagged += 1;
            println!(
                "[WARN] {} solve stopped at true relative residual {:.3e} after {} iterations",
                what, res, it
            );
        }
    }
}

/// b^T M^+ b by conjugate gradients, with the solve recorded.
fn solve_value(op: &Reduced, b: &[f64], what: &str, st: &mut Stats) -> f64 {
    let t0 = Instant::now();
    let (value, it, res) = cg_solve(op, b);
    st.record(op, what, it, res, t0.elapsed().as_secs_f64());
    value
}

/// (M^+ b, b^T M^+ b) by conjugate gradients, with the solve recorded.
fn solve_vector(op: &Reduced, b: &[f64], what: &str, st: &mut Stats) -> (Vec<f64>, f64) {
    let t0 = Instant::now();
    let (x, value, it, res) = cg_solve_vec(op, b);
    st.record(op, what, it, res, t0.elapsed().as_secs_f64());
    (x, value)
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

/// Fine links whose base point lies in the cube of the given side at the
/// given base point, with their number.
fn cube_links(lat: &Lattice, base: &[i64; MAXD], side: usize) -> (Vec<bool>, usize) {
    let d = lat.d;
    let n = lat.n as i64;
    let mut in_v = vec![false; lat.nlinks()];
    let mut count = 0usize;
    for s in 0..lat.nsites {
        let c = lat.coords(s);
        if (0..d).all(|i| (c[i] - base[i]).rem_euclid(n) < side as i64) {
            for mu in 0..d {
                in_v[lat.link(s, mu)] = true;
                count += 1;
            }
        }
    }
    (in_v, count)
}

/// Coarse links whose path contains a marked fine link, named by the first
/// fine link of their path, with their number.
fn coarse_links_touching(lat: &Lattice, csites: &[usize], in_v: &[bool]) -> (Vec<bool>, usize) {
    let mut in_t = vec![false; lat.nlinks()];
    let mut count = 0usize;
    for &cs in csites {
        for nu in 0..lat.d {
            let path = lat.coarse_path(cs, nu);
            if in_v[path[0]] || in_v[path[1]] {
                in_t[path[0]] = true;
                count += 1;
            }
        }
    }
    (in_t, count)
}

/// Coarse plaquettes that contain a marked coarse link.
fn coarse_plaquettes_touching(lat: &Lattice, csites: &[usize], in_t: &[bool]) -> Vec<CoarsePlaq> {
    let mut r = Vec::new();
    for &cs in csites {
        for p in 0..lat.planes.len() {
            let cp = lat.coarse_plaq(cs, p);
            if cp.clinks.iter().any(|&c| in_t[c]) {
                r.push(cp);
            }
        }
    }
    r
}

/// Fine exterior fixed: a unit column for every marked fine link.
fn op_fine_exterior_fixed(lat: &Lattice, in_v: &[bool]) -> Reduced {
    let nl = lat.nlinks();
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
    Reduced::build(lat, col_of, w_of, ncol)
}

/// Coarse links outside the marked set fixed: an antisymmetric pair for every
/// coarse link outside the set, a unit column for every other fine link. With
/// an empty set this is op_s (all coarse links fixed).
fn op_coarse_exterior_fixed(lat: &Lattice, csites: &[usize], in_t: &[bool]) -> Reduced {
    let nl = lat.nlinks();
    let mut col_of = vec![NONE; nl];
    let mut w_of = vec![0.0; nl];
    let mut ncol = 0usize;
    let h = 0.5f64.sqrt();
    for &cs in csites {
        for nu in 0..lat.d {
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
    Reduced::build(lat, col_of, w_of, ncol)
}

/// Fine links outside V' fixed and coarse links outside T'' fixed. A coarse
/// link of T'' gives a unit column for each of its path links in V'. A coarse
/// link outside T'' gives an antisymmetric pair if both path links are in V'
/// and no column otherwise (one path link is fixed, so the other is too). A
/// fine link on no coarse path gives a unit column if it is in V'.
fn op_fine_and_coarse_fixed(
    lat: &Lattice,
    csites: &[usize],
    in_v: &[bool],
    in_t2: &[bool],
) -> Reduced {
    let nl = lat.nlinks();
    let mut col_of = vec![NONE; nl];
    let mut w_of = vec![0.0; nl];
    let mut on_path = vec![false; nl];
    let mut ncol = 0usize;
    let h = 0.5f64.sqrt();
    for &cs in csites {
        for nu in 0..lat.d {
            let path = lat.coarse_path(cs, nu);
            on_path[path[0]] = true;
            on_path[path[1]] = true;
            if in_t2[path[0]] {
                for &p in &path {
                    if in_v[p] {
                        col_of[p] = ncol as u32;
                        w_of[p] = 1.0;
                        ncol += 1;
                    }
                }
            } else if in_v[path[0]] && in_v[path[1]] {
                col_of[path[0]] = ncol as u32;
                w_of[path[0]] = h;
                col_of[path[1]] = ncol as u32;
                w_of[path[1]] = -h;
                ncol += 1;
            }
        }
    }
    for l in 0..nl {
        if !on_path[l] && in_v[l] {
            col_of[l] = ncol as u32;
            w_of[l] = 1.0;
            ncol += 1;
        }
    }
    Reduced::build(lat, col_of, w_of, ncol)
}

/// Gauge fixing inside the span of op_g2.
///
/// The link vectors of that span which Q annihilates are the gradients d chi
/// of the gauge functions chi that vanish on every pinned site: a coarse site
/// is pinned if one of its coarse links is outside T''. (Such a gradient must
/// leave the coarse links outside T'' unchanged, so chi is constant along
/// them; every coarse site outside the inner cube is joined to every other one
/// by such links, and a coarse site with a coarse link outside T'' is joined
/// to one of those.) All other sites are free and form a forest rooted at the
/// pinned sites: the parent of a site that is not coarse is x - e_i for its
/// first odd coordinate i, and the parent of a free coarse site x is x - e_0.
/// `fix` subtracts the gradient that makes a link vector vanish on every
/// forest link. The result is the same element of the energy space, it stays
/// in the span of op_g2, and it depends only on the class of the vector
/// modulo these gradients.
struct ForestGauge {
    /// (site, parent site, link from the parent to the site), parents first.
    order: Vec<(u32, u32, u32)>,
    /// End site of every link.
    head: Vec<u32>,
}

impl ForestGauge {
    fn build(lat: &Lattice, csites: &[usize], in_t2: &[bool]) -> ForestGauge {
        let d = lat.d;
        let mut done = vec![false; lat.nsites];
        for &cs in csites {
            for nu in 0..d {
                let back = lat.shift(cs, nu, -2);
                if !in_t2[lat.link(cs, nu)] || !in_t2[lat.link(back, nu)] {
                    done[cs] = true;
                }
            }
        }
        let mut pending: Vec<(u32, u32, u32)> = Vec::new();
        for x in 0..lat.nsites {
            if done[x] {
                continue;
            }
            let c = lat.coords(x);
            let i = (0..d).find(|&i| c[i] % 2 != 0).unwrap_or(0);
            let parent = lat.shift(x, i, -1);
            pending.push((x as u32, parent as u32, lat.link(parent, i) as u32));
        }
        let mut order = Vec::with_capacity(pending.len());
        while !pending.is_empty() {
            let before = pending.len();
            let mut rest = Vec::new();
            for &(x, parent, l) in &pending {
                if done[parent as usize] {
                    done[x as usize] = true;
                    order.push((x, parent, l));
                } else {
                    rest.push((x, parent, l));
                }
            }
            assert!(rest.len() < before, "the gauge forest does not reach a pinned site");
            pending = rest;
        }
        let head = (0..lat.nlinks())
            .map(|l| lat.shift(l / d, l % d, 1) as u32)
            .collect();
        ForestGauge { order, head }
    }

    fn fix(&self, lat: &Lattice, phi: &mut [f64]) {
        let mut chi = vec![0.0; lat.nsites];
        for &(x, parent, l) in &self.order {
            chi[x as usize] = chi[parent as usize] + phi[l as usize];
        }
        for (l, value) in phi.iter_mut().enumerate() {
            *value -= chi[self.head[l] as usize] - chi[l / lat.d];
        }
    }
}

/// Geometry and operators of one outer cube V'(x', n') with a collar of j
/// fine layers. op_s does not depend on the cube and is built once per lattice.
struct Collar {
    xpp: [i64; MAXD],
    npp: usize,
    n_v: usize,
    n_v2: usize,
    n_t: usize,
    n_t2: usize,
    r: Vec<CoarsePlaq>,
    r2: Vec<CoarsePlaq>,
    op_f: Reduced,
    op_g: Reduced,
    op_g2: Reduced,
    op_m: Reduced,
    gauge: ForestGauge,
}

fn build_collar(
    lat: &Lattice,
    csites: &[usize],
    xp: &[i64; MAXD],
    np: usize,
    j: usize,
) -> Collar {
    assert!(lat.n >= 2 * np + 4, "N >= 2 n' + 4 is required");
    assert!(np > 2 * j, "the inner cube must have positive side");
    let npp = np - 2 * j;
    let mut xpp = *xp;
    for item in xpp.iter_mut().take(lat.d) {
        *item += j as i64;
    }
    let (in_v, n_v) = cube_links(lat, xp, np);
    let (in_v2, n_v2) = cube_links(lat, &xpp, npp);
    let (in_t, n_t) = coarse_links_touching(lat, csites, &in_v);
    let (in_t2, n_t2) = coarse_links_touching(lat, csites, &in_v2);
    let r = coarse_plaquettes_touching(lat, csites, &in_t);
    let r2 = coarse_plaquettes_touching(lat, csites, &in_t2);
    let op_f = op_fine_exterior_fixed(lat, &in_v);
    let op_g = op_coarse_exterior_fixed(lat, csites, &in_t);
    let op_g2 = op_coarse_exterior_fixed(lat, csites, &in_t2);
    let op_m = op_fine_and_coarse_fixed(lat, csites, &in_v, &in_t2);
    let gauge = ForestGauge::build(lat, csites, &in_t2);
    Collar {
        xpp,
        npp,
        n_v,
        n_v2,
        n_t,
        n_t2,
        r,
        r2,
        op_f,
        op_g,
        op_g2,
        op_m,
        gauge,
    }
}

/// Uniform sample of `count` of the indices 0..n without replacement (partial
/// Fisher-Yates shuffle with the given seed).
fn sample_indices(n: usize, count: usize, seed: u64) -> Vec<usize> {
    let mut rng = Rng(seed);
    let mut order: Vec<usize> = (0..n).collect();
    let c = count.min(n);
    for i in 0..c {
        let j = i + rng.below(n - i);
        order.swap(i, j);
    }
    order.truncate(c);
    order
}

fn case_seed(base: u64, d: usize, np: usize, j: usize, k: usize) -> u64 {
    base ^ ((d as u64) << 56) ^ ((np as u64) << 48) ^ ((j as u64) << 40) ^ ((k as u64) << 32)
}

/// A sum over a finite set, exact (se = 0) or estimated as the size of the
/// set times the mean of a sample, with standard error size * sd / sqrt(used).
#[derive(Clone, Copy)]
struct SumEst {
    sum: f64,
    se: f64,
    used: usize,
    total: usize,
}

fn estimate_sum(values: &[f64], total: usize) -> SumEst {
    let used = values.len();
    let s = used as f64;
    let sum: f64 = values.iter().sum();
    if used == total {
        return SumEst {
            sum,
            se: 0.0,
            used,
            total,
        };
    }
    let mean = sum / s;
    let var = values.iter().map(|x| (x - mean) * (x - mean)).sum::<f64>() / (s - 1.0);
    SumEst {
        sum: total as f64 * mean,
        se: total as f64 * (var / s).sqrt(),
        used,
        total,
    }
}

struct Config {
    single_sample: usize,
    outer_sample: usize,
}

/// VD on one lattice: the gradient of a seeded random gauge function is
/// annihilated by Q, and every coarse plaquette flux of the lattice vanishes
/// on it (these include every functional used in VA and in the runs). Also
/// checks that F_P is the sum of the fluxes of its tiling. Returns the gradient.
fn validate_gauge(lat: &Lattice, rng: &mut Rng, ck: &mut Checks) -> Vec<f64> {
    let nl = lat.nlinks();
    let chi: Vec<f64> = (0..lat.nsites).map(|_| 2.0 * rng.uniform() - 1.0).collect();
    let mut grad = vec![0.0; nl];
    for s in 0..lat.nsites {
        for mu in 0..lat.d {
            grad[lat.link(s, mu)] = chi[lat.shift(s, mu, 1)] - chi[s];
        }
    }
    let qa = lat.apply_q(&grad);
    let rel = (dot(&qa, &qa) / dot(&grad, &grad)).sqrt();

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
            let dp: f64 = cp.coef.iter().map(|&(l, c)| c * grad[l]).sum();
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
    let ok = rel <= GAUGE_Q_TOL && max_dot <= GAUGE_F_TOL && max_tile == 0.0;
    println!(
        "VD {} d={} N={} ({} links, {} plaquettes): |Q d chi|/|d chi| = {:.3e} (generic vector: {:.6e}); max |F_P . d chi| over all {} coarse plaquettes = {:.3e}; max |a_P - B^T tiling| = {:.1e}",
        ck.tag(ok),
        lat.d,
        lat.n,
        nl,
        lat.nplaq(),
        rel,
        rel_generic,
        count,
        max_dot,
        max_tile
    );
    grad
}

/// VA at d = 4, n' = 4, N = 12: the two plaquettes of run C of YM-AX1 and the
/// class-averaged one-plaquette ratio by a full pass over R with V_F and V_G.
/// Returns the exact outer sums of V_G per class for the layer loss.
fn validation_va(
    lat: &Lattice,
    csites: &[usize],
    ck: &mut Checks,
    st: &mut Stats,
) -> Vec<Option<SumEst>> {
    let np = 4usize;
    let reps = class_reps(lat.d);
    let mut outer = Vec::new();
    let mut num = 0.0f64;
    let mut den = 0.0f64;
    for (k, (xp, mult)) in reps.iter().enumerate() {
        let t0 = Instant::now();
        let col = build_collar(lat, csites, xp, np, 0);
        if k == 0 {
            let singles: [(&str, [i64; MAXD], f64, f64); 2] = [
                ("g1", [-2, 0, 0, 0], REF_G1_VF, REF_G1_VG),
                ("g2", [0, 0, 0, 0], REF_G2_VF, REF_G2_VG),
            ];
            for (name, base, ref_vf, ref_vg) in singles.iter() {
                let cp = lat.coarse_plaq(lat.site(base), 0);
                let vf = solve_value(&col.op_f, &col.op_f.reduce(&cp.coef), "V_F", st);
                let vg = solve_value(&col.op_g, &col.op_g.reduce(&cp.coef), "V_G", st);
                let dev_f = (vf / ref_vf - 1.0).abs();
                let dev_g = (vg / ref_vg - 1.0).abs();
                let ok = dev_f <= MATCH_TOL && dev_g <= MATCH_TOL;
                println!(
                    "VA {} run C, {} = F_P, plane (0,1), fine base point {}: V_F = {:.12e} (reference {:.12e}, relative difference {:.3e}), V_G = {:.12e} (reference {:.12e}, relative difference {:.3e}), lambda = {:.12}",
                    ck.tag(ok),
                    name,
                    fmt_point(base, lat.d),
                    vf,
                    ref_vf,
                    dev_f,
                    vg,
                    ref_vg,
                    dev_g,
                    1.0 - vf / vg
                );
            }
        }
        let mut sum_f = 0.0f64;
        let mut sum_g = 0.0f64;
        for cp in &col.r {
            sum_f += solve_value(&col.op_f, &col.op_f.reduce(&cp.coef), "V_F", st);
            sum_g += solve_value(&col.op_g, &col.op_g.reduce(&cp.coef), "V_G", st);
        }
        println!(
            "   class {} multiplicity {} x'={}: |V'|={} links, |T|={}, |R|={}; full pass over R: sum V_G = {:.12e}, sum (V_G - V_F) = {:.12e}, class ratio = {:.12}; time {:.2} s",
            k,
            mult,
            fmt_point(xp, lat.d),
            col.n_v,
            col.n_t,
            col.r.len(),
            sum_g,
            sum_g - sum_f,
            (sum_g - sum_f) / sum_g,
            t0.elapsed().as_secs_f64()
        );
        num += mult * (sum_g - sum_f);
        den += mult * sum_g;
        outer.push(Some(SumEst {
            sum: sum_g,
            se: 0.0,
            used: col.r.len(),
            total: col.r.len(),
        }));
    }
    let ratio = num / den;
    let ok = (ratio - REF_RATIO4).abs() <= RATIO_TOL;
    println!(
        "VA {} class-averaged one-plaquette ratio, d=4 n'=4: {:.12} (reference {:.12}, difference {:.3e}); weighted totals: sum V_G = {:.12e}, sum (V_G - V_F) = {:.12e}",
        ck.tag(ok),
        ratio,
        REF_RATIO4,
        ratio - REF_RATIO4,
        den,
        num
    );
    outer
}

/// The outer sum of V_G over R: all plaquettes if |R| <= OUTER_FULL_MAX,
/// otherwise a seeded uniform sample.
fn outer_sum(col: &Collar, cfg: &Config, seed: u64, st: &mut Stats) -> SumEst {
    let n = col.r.len();
    let order: Vec<usize> = if n <= OUTER_FULL_MAX {
        (0..n).collect()
    } else {
        sample_indices(n, cfg.outer_sample, seed)
    };
    let values: Vec<f64> = order
        .iter()
        .map(|&i| {
            solve_value(
                &col.op_g,
                &col.op_g.reduce(&col.r[i].coef),
                "V_G (outer sum)",
                st,
            )
        })
        .collect();
    estimate_sum(&values, n)
}

struct Single {
    v2: f64,
    v3: f64,
    vu: f64,
    vf: f64,
    vg: f64,
    /// u . z2, which must equal V2.
    uz: f64,
    /// u . d chi, which must vanish.
    ug: f64,
}

fn single_plaquette(
    lat: &Lattice,
    col: &Collar,
    func: &[(usize, f64)],
    grad: &[f64],
    st: &mut Stats,
) -> Single {
    let b2 = col.op_g2.reduce(func);
    let (y2, v2) = solve_vector(&col.op_g2, &b2, "Var(g | G'')", st);
    let z2 = expand(&col.op_g2, &y2);
    let u = lat.apply_q(&z2);
    let uz = dot(&u, &z2);
    let ug = dot(&u, grad);
    let v3 = solve_value(&col.op_m, &col.op_m.reduce(func), "Var(g | F v G'')", st);
    let vu = solve_value(&col.op_f, &reduce_dense(&col.op_f, &u), "Var(u | F)", st);
    let vf = solve_value(&col.op_f, &col.op_f.reduce(func), "V_F", st);
    let vg = solve_value(&col.op_g, &col.op_g.reduce(func), "V_G", st);
    Single {
        v2,
        v3,
        vu,
        vf,
        vg,
        uz,
        ug,
    }
}

/// Energy of the Q-orthogonal projection of phi onto the span of `op`,
/// divided by the energy of phi, for a phi that is expected to be orthogonal
/// to that span, together with the solve-free defect |W^T Q phi| / |Q phi|.
///
/// For such a phi the right-hand side W^T Q phi is the residual of an earlier
/// solve. Its component along the null space of W^T Q W (rounding noise) is
/// then not small relative to it, and the singular system cannot be solved to
/// the relative tolerance. The projection is therefore computed for phi + t,
/// where t is a seeded random element of the span with the energy of phi, and
/// t is subtracted afterwards; that system has a right-hand side of ordinary
/// size and is solved with the usual stopping rule.
fn span_fraction(
    lat: &Lattice,
    op: &Reduced,
    phi: &[f64],
    seed: u64,
    st: &mut Stats,
) -> (f64, f64) {
    let q_phi = lat.apply_q(phi);
    let e0 = dot(phi, &q_phi);
    let b0 = reduce_dense(op, &q_phi);
    let defect = (dot(&b0, &b0) / dot(&q_phi, &q_phi)).sqrt();
    let mut rng = Rng(seed);
    let yt: Vec<f64> = (0..op.ncol).map(|_| 2.0 * rng.uniform() - 1.0).collect();
    let t = expand(op, &yt);
    let s = (e0 / energy(lat, &t)).sqrt();
    let shifted: Vec<f64> = phi.iter().zip(t.iter()).map(|(a, b)| a + s * b).collect();
    let b = reduce_dense(op, &lat.apply_q(&shifted));
    let (y, _) = solve_vector(op, &b, "shifted projection onto W_S", st);
    let proj = expand(op, &y);
    let diff: Vec<f64> = proj.iter().zip(t.iter()).map(|(a, b)| a - s * b).collect();
    (energy(lat, &diff) / e0, defect)
}

struct PowerOut {
    rq: f64,
    steps: usize,
    status: &'static str,
    trace: String,
    ws_fraction: f64,
    ws_defect: f64,
    seconds: f64,
}

/// Power iteration for the largest eigenvalue of (1 - Pi_S)(1 - Pi_m)(1 - Pi_S)
/// on the fluctuations given G''. The start is the fluctuation direction of a
/// seeded random combination of the fluxes of R''.
///
/// The iterate is a link vector in the span of op_g2, defined up to the null
/// space of Q. Both projections act through Q phi and leave a null component
/// of phi unchanged, and each step adds a null component of the size of the
/// step. Relative to the part that carries the energy, which shrinks by the
/// factor rq per step, an uncorrected null component grows like rq^(-steps),
/// and the rounding error of Q phi grows with it until the energies are lost.
/// The iterate is therefore gauge fixed after every step (`ForestGauge`),
/// which changes neither its energy nor any projection.
fn power_iteration(
    lat: &Lattice,
    col: &Collar,
    op_s: &Reduced,
    seed: u64,
    shift_seed: u64,
    st: &mut Stats,
) -> PowerOut {
    power_iteration_core(
        lat,
        &col.r2,
        &col.op_g2,
        &col.op_m,
        &col.gauge,
        op_s,
        seed,
        shift_seed,
        &STANDARD_RULE,
        None,
        st,
    )
}

/// The power iteration on the parts of a collar that it uses: the plaquettes
/// of R'' (start vector), op_g2, op_m and the gauge forest. With a deadline
/// the iteration stops at the first step that would begin after it.
#[allow(clippy::too_many_arguments)]
fn power_iteration_core(
    lat: &Lattice,
    r2: &[CoarsePlaq],
    op_g2: &Reduced,
    op_m: &Reduced,
    gauge: &ForestGauge,
    op_s: &Reduced,
    seed: u64,
    shift_seed: u64,
    rule: &PowerRule,
    deadline: Option<Instant>,
    st: &mut Stats,
) -> PowerOut {
    let t0 = Instant::now();
    let mut rng = Rng(seed);
    let mut func: Vec<(usize, f64)> = Vec::with_capacity(8 * r2.len());
    for cp in r2 {
        let r = 2.0 * rng.uniform() - 1.0;
        for &(l, c) in &cp.coef {
            func.push((l, r * c));
        }
    }
    let b = op_g2.reduce(&func);
    let (y, _) = solve_vector(op_g2, &b, "start of the power iteration", st);
    let mut phi = expand(op_g2, &y);
    let e_start = energy(lat, &phi);
    assert!(e_start > 0.0, "the start of the power iteration has no energy");
    let scale = 1.0 / e_start.sqrt();
    for x in phi.iter_mut() {
        *x *= scale;
    }
    gauge.fix(lat, &mut phi);
    let mut hist: Vec<f64> = Vec::new();
    let mut status = "not converged";
    loop {
        if let Some(limit) = deadline {
            if !hist.is_empty() && Instant::now() > limit {
                status = "stopped at the time limit";
                break;
            }
        }
        let q_phi = lat.apply_q(&phi);
        let e0 = dot(&phi, &q_phi);
        assert!(e0 > 0.0, "the power iteration needs a vector of positive energy");
        let bm = reduce_dense(op_m, &q_phi);
        let (ym, _) = solve_vector(op_m, &bm, "projection onto W'''", st);
        let pm = expand(op_m, &ym);
        let psi: Vec<f64> = phi.iter().zip(pm.iter()).map(|(a, b)| a - b).collect();
        let q_psi = lat.apply_q(&psi);
        let rq = dot(&psi, &q_psi) / e0;
        hist.push(rq);
        let k = hist.len();
        if rq < POWER_ZERO {
            status = "stopped, rq below 1e-12";
            break;
        }
        if k >= rule.min_steps && (rq - hist[k - 1 - rule.lag]).abs() <= rule.rel * rq {
            status = "converged";
            break;
        }
        if k >= rule.max_steps {
            break;
        }
        let bs = reduce_dense(op_s, &q_psi);
        let (ys, _) = solve_vector(op_s, &bs, "projection onto W_S", st);
        let ps = expand(op_s, &ys);
        let mut next: Vec<f64> = psi.iter().zip(ps.iter()).map(|(a, b)| a - b).collect();
        let scale = 1.0 / energy(lat, &next).sqrt();
        for x in next.iter_mut() {
            *x *= scale;
        }
        phi = next;
        gauge.fix(lat, &mut phi);
    }
    let steps = hist.len();
    let rq = hist[steps - 1];
    let mut parts: Vec<String> = Vec::new();
    match rule.print_every {
        None => {
            for &k in POWER_PRINT.iter() {
                if k < steps {
                    parts.push(format!("rq[{}]={:.9e}", k, hist[k - 1]));
                }
            }
        }
        Some(every) => {
            let mut k = every;
            while k < steps {
                parts.push(format!("rq[{}]={:.9e}", k, hist[k - 1]));
                k += every;
            }
        }
    }
    parts.push(format!("final rq[{}]={:.9e}", steps, rq));
    let (ws_fraction, ws_defect) = span_fraction(lat, op_s, &phi, shift_seed, st);
    PowerOut {
        rq,
        steps,
        status,
        trace: parts.join(" "),
        ws_fraction,
        ws_defect,
        seconds: t0.elapsed().as_secs_f64(),
    }
}

/// Results of one (class, j) that enter the summary of the layer j.
struct ClassOut {
    mult: f64,
    n_r: usize,
    n_r2: usize,
    used: usize,
    sum_v2: f64,
    sum_gap_m: f64,
    sum_gap_u: f64,
    s_outer: SumEst,
    s_inner: SumEst,
    rq: f64,
    steps: usize,
    status: &'static str,
}

/// All collars `js` of the cube side n' on one lattice, for every class
/// representative. `outer` holds the outer sums already known (from VA).
/// Returns false if exact screening in two dimensions (VC) failed.
#[allow(clippy::too_many_arguments)]
fn run_size(
    lat: &Lattice,
    np: usize,
    js: &[usize],
    grad: &[f64],
    mut outer: Vec<Option<SumEst>>,
    cfg: &Config,
    ck: &mut Checks,
    st: &mut Stats,
    rows: &mut Vec<String>,
) -> bool {
    let d = lat.d;
    let reps = class_reps(d);
    let csites = lat.coarse_sites();
    let nl = lat.nlinks();
    let op_s = op_coarse_exterior_fixed(lat, &csites, &vec![false; nl]);
    let mut screening_ok = true;
    println!();
    println!(
        "== d = {}, n' = {}, N = {}: {} links, {} plaquettes, {} coarse sites; op_s has {} columns and {} rows ==",
        d,
        np,
        lat.n,
        nl,
        lat.nplaq(),
        csites.len(),
        op_s.ncol,
        op_s.nrows()
    );
    for &j in js {
        let mut outs: Vec<ClassOut> = Vec::new();
        for (k, (xp, mult)) in reps.iter().enumerate() {
            let t_case = Instant::now();
            let col = build_collar(lat, &csites, xp, np, j);
            assert!(!col.r2.is_empty(), "R'' is empty");
            println!(
                "d={} N={} n'={} j={} class {} (multiplicity {}): x'={} x''={} n''={}: |V'|={} links, |V''|={} links, |T|={}, |T''|={}, |R|={}, |R''|={}; columns op_f={} op_g={} op_g2={} op_m={} op_s={}",
                d,
                lat.n,
                np,
                j,
                k,
                mult,
                fmt_point(xp, d),
                fmt_point(&col.xpp, d),
                col.npp,
                col.n_v,
                col.n_v2,
                col.n_t,
                col.n_t2,
                col.r.len(),
                col.r2.len(),
                col.op_f.ncol,
                col.op_g.ncol,
                col.op_g2.ncol,
                col.op_m.ncol,
                op_s.ncol
            );

            // Outer sum of V_G over R (depends on the class only).
            if outer[k].is_none() {
                let t0 = Instant::now();
                let est = outer_sum(&col, cfg, case_seed(SEED_OUTER, d, np, 0, k), st);
                println!(
                    "   outer sum over R: used {} of {} ({}): S = {:.9e} +- {:.3e}; time {:.2} s",
                    est.used,
                    est.total,
                    if est.used == est.total { "all" } else { "seeded uniform sample" },
                    est.sum,
                    est.se,
                    t0.elapsed().as_secs_f64()
                );
                outer[k] = Some(est);
            }
            let s_outer = outer[k].expect("outer sum");

            // Power iteration for eps_c^2.
            let pw = power_iteration(
                lat,
                &col,
                &op_s,
                case_seed(SEED_POWER, d, np, j, k),
                case_seed(SEED_SHIFT, d, np, j, k),
                st,
            );
            println!(
                "   power iteration: {}; steps {}; {}; eps_c = {:.9e}; final vector: energy fraction in W_S = {:.3e}, |W_S^T Q phi|/|Q phi| = {:.3e}; time {:.2} s",
                pw.trace,
                pw.steps,
                pw.status,
                pw.rq.max(0.0).sqrt(),
                pw.ws_fraction,
                pw.ws_defect,
                pw.seconds
            );

            // Single plaquettes of R''.
            let t0 = Instant::now();
            let n_r2 = col.r2.len();
            let order: Vec<usize> = if n_r2 <= SINGLE_FULL_MAX {
                (0..n_r2).collect()
            } else {
                sample_indices(n_r2, cfg.single_sample, case_seed(SEED_SINGLE, d, np, j, k))
            };
            let used = order.len();
            let mut v2s: Vec<f64> = Vec::with_capacity(used);
            let mut sum_v3 = 0.0f64;
            let mut sum_vu = 0.0f64;
            let mut sum_vf = 0.0f64;
            let mut sum_vg = 0.0f64;
            let mut lam_min = f64::INFINITY;
            let mut lam_max = f64::NEG_INFINITY;
            let mut lam_sum = 0.0f64;
            let mut lam_abs_max = 0.0f64;
            let mut lam_arg = order[0];
            let mut e1_min = f64::INFINITY;
            let mut e1_max = f64::NEG_INFINITY;
            let mut e1_sum = 0.0f64;
            let mut violations = 0usize;
            let mut uz_dev = 0.0f64;
            let mut ug_max = 0.0f64;
            let mut vb_dev = 0.0f64;
            for &i in &order {
                let cp = &col.r2[i];
                let s = single_plaquette(lat, &col, &cp.coef, grad, st);
                let lam = 1.0 - s.v3 / s.v2;
                let e1 = 1.0 - s.vu / s.v2;
                v2s.push(s.v2);
                sum_v3 += s.v3;
                sum_vu += s.vu;
                sum_vf += s.vf;
                sum_vg += s.vg;
                lam_min = lam_min.min(lam);
                if lam > lam_max {
                    lam_max = lam;
                    lam_arg = i;
                }
                lam_sum += lam;
                lam_abs_max = lam_abs_max.max(lam.abs());
                e1_min = e1_min.min(e1);
                e1_max = e1_max.max(e1);
                e1_sum += e1;
                uz_dev = uz_dev.max((s.uz / s.v2 - 1.0).abs());
                ug_max = ug_max.max(s.ug.abs());
                vb_dev = vb_dev
                    .max((s.v2 / s.vg - 1.0).abs())
                    .max((s.v3 / s.vf - 1.0).abs());
                let slack = CHECK_TOL * s.vg.abs().max(s.v2.abs());
                let ok = s.v2 > 0.0
                    && s.v3 >= -slack
                    && s.v3 <= s.v2 + slack
                    && s.v2 <= s.vg + slack
                    && s.v3 <= s.vf + slack
                    && e1 >= -CHECK_TOL
                    && e1 <= lam + CHECK_TOL
                    && (s.uz - s.v2).abs() <= MATCH_TOL * s.v2
                    && s.ug.abs() <= GAUGE_F_TOL;
                if !ok {
                    violations += 1;
                    let (mu, nu) = lat.planes[cp.plane];
                    println!(
                        "   violation at plane ({},{}), fine base point {}: V2 = {:.12e}, V3 = {:.12e}, VU = {:.12e}, VF = {:.12e}, VG = {:.12e}, u.z2 = {:.12e}, u.dchi = {:.3e}",
                        mu,
                        nu,
                        fmt_point(&lat.coords(cp.base), d),
                        s.v2,
                        s.v3,
                        s.vu,
                        s.vf,
                        s.vg,
                        s.uz,
                        s.ug
                    );
                }
            }
            let s_inner = estimate_sum(&v2s, n_r2);
            let sum_v2: f64 = v2s.iter().sum();
            let uf = used as f64;
            let arg = &col.r2[lam_arg];
            let (amu, anu) = lat.planes[arg.plane];
            println!(
                "   single plaquettes of R'': used {} of {} ({}); lambda_tilde min {:.9e} mean {:.9e} max {:.9e} (max at plane ({},{}), fine base point {}); eps1sq min {:.9e} mean {:.9e} max {:.9e}; sums over the used plaquettes: V2 = {:.9e}, V3 = {:.9e}, VU = {:.9e}, VF = {:.9e}, VG = {:.9e}; S2 = {:.9e} +- {:.3e}; S (outer) = {:.9e} +- {:.3e}; max |u.z2/V2 - 1| = {:.3e}; max |u . d chi| = {:.3e}; time {:.2} s",
                used,
                n_r2,
                if used == n_r2 { "all" } else { "seeded uniform sample" },
                lam_min,
                lam_sum / uf,
                lam_max,
                amu,
                anu,
                fmt_point(&lat.coords(arg.base), d),
                e1_min,
                e1_sum / uf,
                e1_max,
                sum_v2,
                sum_v3,
                sum_vu,
                sum_vf,
                sum_vg,
                s_inner.sum,
                s_inner.se,
                s_outer.sum,
                s_outer.se,
                uz_dev,
                ug_max,
                t0.elapsed().as_secs_f64()
            );

            // Checks of this (class, j).
            let mut line = format!(
                "   checks: VE per-plaquette inequalities, u.z2 = V2 and gauge invariance of u {} ({} violations in {})",
                ck.tag(violations == 0),
                violations,
                used
            );
            let upper_ok = pw.rq <= 1.0 + RQ_UPPER_SLACK;
            let lower_ok = pw.rq >= lam_max - RQ_LOWER_SLACK;
            let ws_ok = pw.ws_fraction.abs() < WS_TOL;
            line.push_str(&format!(
                "; VE power iteration: rq <= 1, rq >= max lambda_tilde - 1e-6 (rq - max lambda_tilde = {:.6e}), W_S fraction below 1e-8 {}",
                pw.rq - lam_max,
                ck.tag(upper_ok && lower_ok && ws_ok)
            ));
            if j == 0 {
                let ok = vb_dev <= MATCH_TOL && col.op_m.ncol == col.op_f.ncol;
                line.push_str(&format!(
                    "; VB V2 = VG, V3 = VF (largest relative difference {:.3e}) and columns op_m = op_f ({} = {}) {}",
                    vb_dev,
                    col.op_m.ncol,
                    col.op_f.ncol,
                    ck.tag(ok)
                ));
            }
            if d == 2 && j >= 1 {
                let ok = lam_abs_max < SCREEN_TOL && pw.rq.abs() < SCREEN_TOL;
                screening_ok = screening_ok && ok;
                line.push_str(&format!(
                    "; VC exact screening: max |lambda_tilde| = {:.3e}, rq = {:.3e} {}",
                    lam_abs_max,
                    pw.rq,
                    ck.tag(ok)
                ));
            }
            println!("{}; case time {:.2} s", line, t_case.elapsed().as_secs_f64());

            outs.push(ClassOut {
                mult: *mult,
                n_r: col.r.len(),
                n_r2,
                used,
                sum_v2,
                sum_gap_m: sum_v2 - sum_v3,
                sum_gap_u: sum_v2 - sum_vu,
                s_outer,
                s_inner,
                rq: pw.rq,
                steps: pw.steps,
                status: pw.status,
            });
        }

        // Summary of the layer j.
        let mut a = 0.0f64;
        let mut var_a = 0.0f64;
        let mut b = 0.0f64;
        let mut var_b = 0.0f64;
        let mut count_inner = 0.0f64;
        let mut count_outer = 0.0f64;
        let mut lam_num = 0.0f64;
        let mut eps1_num = 0.0f64;
        let mut den = 0.0f64;
        let mut rq_max = f64::NEG_INFINITY;
        for o in &outs {
            let scale = o.mult * o.n_r2 as f64 / o.used as f64;
            lam_num += scale * o.sum_gap_m;
            eps1_num += scale * o.sum_gap_u;
            den += scale * o.sum_v2;
            a += o.mult * o.s_inner.sum;
            var_a += (o.mult * o.s_inner.se) * (o.mult * o.s_inner.se);
            b += o.mult * o.s_outer.sum;
            var_b += (o.mult * o.s_outer.se) * (o.mult * o.s_outer.se);
            count_inner += o.mult * o.n_r2 as f64;
            count_outer += o.mult * o.n_r as f64;
            rq_max = rq_max.max(o.rq);
        }
        let lam_avg = lam_num / den;
        let eps1_avg = eps1_num / den;
        let delta = 1.0 - a / b;
        let delta_se = (a / b) * (var_a / (a * a) + var_b / (b * b)).sqrt();
        let count_fraction = 1.0 - count_inner / count_outer;
        let eps_c_max = rq_max.max(0.0).sqrt();
        let total = eps_c_max + delta.max(0.0).sqrt();
        let rqs: Vec<f64> = outs.iter().map(|o| o.rq).collect();
        let steps: Vec<String> = outs
            .iter()
            .map(|o| {
                if o.status == "not converged" {
                    format!("{}*", o.steps)
                } else {
                    o.steps.to_string()
                }
            })
            .collect();
        let row = format!(
            "d={} n'={} j={} n''={}: lambda_tilde_avg = {:.9e}, eps1sq_avg = {:.9e}, eps_c^2 by class = {}, eps_c_max = {:.9e}, delta_lin = {:.9e} +- {:.3e}, count fraction = {:.9e}, eps_c_max + sqrt(delta_lin) = {:.9e}, power steps by class = [{}]",
            d,
            np,
            j,
            np - 2 * j,
            lam_avg,
            eps1_avg,
            fmt_values(&rqs),
            eps_c_max,
            delta,
            delta_se,
            count_fraction,
            total,
            steps.join(", ")
        );
        println!("SUMMARY {}", row);
        rows.push(row);
    }
    screening_ok
}

/// The sets of one outer cube with a collar, without operators (modes `n12`
/// and `j0long`, which run the power iteration only).
struct CollarSets {
    xpp: [i64; MAXD],
    npp: usize,
    n_v: usize,
    n_v2: usize,
    n_t: usize,
    n_t2: usize,
    n_r: usize,
    r2: Vec<CoarsePlaq>,
    in_v: Vec<bool>,
    in_t2: Vec<bool>,
}

fn collar_sets(
    lat: &Lattice,
    csites: &[usize],
    xp: &[i64; MAXD],
    np: usize,
    j: usize,
) -> CollarSets {
    assert!(lat.n >= 2 * np + 4, "N >= 2 n' + 4 is required");
    assert!(np > 2 * j, "the inner cube must have positive side");
    let npp = np - 2 * j;
    let mut xpp = *xp;
    for item in xpp.iter_mut().take(lat.d) {
        *item += j as i64;
    }
    let (in_v, n_v) = cube_links(lat, xp, np);
    let (in_v2, n_v2) = cube_links(lat, &xpp, npp);
    let (in_t, n_t) = coarse_links_touching(lat, csites, &in_v);
    let (in_t2, n_t2) = coarse_links_touching(lat, csites, &in_v2);
    let n_r = coarse_plaquettes_touching(lat, csites, &in_t).len();
    let r2 = coarse_plaquettes_touching(lat, csites, &in_t2);
    CollarSets {
        xpp,
        npp,
        n_v,
        n_v2,
        n_t,
        n_t2,
        n_r,
        r2,
        in_v,
        in_t2,
    }
}

/// The operators of the power iteration for one collar. op_f and op_g are
/// not needed for it and are not built.
struct PowerOps {
    op_g2: Reduced,
    op_m: Reduced,
    gauge: ForestGauge,
}

fn power_ops(lat: &Lattice, csites: &[usize], sets: &CollarSets) -> PowerOps {
    PowerOps {
        op_g2: op_coarse_exterior_fixed(lat, csites, &sets.in_t2),
        op_m: op_fine_and_coarse_fixed(lat, csites, &sets.in_v, &sets.in_t2),
        gauge: ForestGauge::build(lat, csites, &sets.in_t2),
    }
}

/// Peak resident memory of the process in MB, read from the process status
/// of the operating system; None where that is not available.
fn peak_resident_mb() -> Option<f64> {
    let status = std::fs::read_to_string("/proc/self/status").ok()?;
    let line = status.lines().find(|l| l.starts_with("VmHWM:"))?;
    let kb: f64 = line.split_whitespace().nth(1)?.parse().ok()?;
    Some(kb / 1024.0)
}

/// Power iteration only, for the collars `js` of the cube side n' and every
/// class representative. The operators of a class are dropped before those
/// of the next class are built; op_s is built once.
#[allow(clippy::too_many_arguments)]
fn run_power_only(
    lat: &Lattice,
    np: usize,
    js: &[usize],
    rule: &PowerRule,
    deadline: Option<Instant>,
    ck: &mut Checks,
    st: &mut Stats,
    rows: &mut Vec<String>,
) {
    let d = lat.d;
    let reps = class_reps(d);
    let csites = lat.coarse_sites();
    let nl = lat.nlinks();
    let op_s = op_coarse_exterior_fixed(lat, &csites, &vec![false; nl]);
    println!();
    println!(
        "== d = {}, n' = {}, N = {}: {} links, {} plaquettes, {} coarse sites; op_s has {} columns and {} rows ==",
        d,
        np,
        lat.n,
        nl,
        lat.nplaq(),
        csites.len(),
        op_s.ncol,
        op_s.nrows()
    );
    for &j in js {
        let mut rqs: Vec<f64> = Vec::new();
        let mut steps: Vec<String> = Vec::new();
        let mut not_run: Vec<String> = Vec::new();
        let mut count_inner = 0.0f64;
        let mut count_outer = 0.0f64;
        for (k, (xp, mult)) in reps.iter().enumerate() {
            let t_case = Instant::now();
            let sets = collar_sets(lat, &csites, xp, np, j);
            assert!(!sets.r2.is_empty(), "R'' is empty");
            count_inner += mult * sets.r2.len() as f64;
            count_outer += mult * sets.n_r as f64;
            let sizes = format!(
                "d={} N={} n'={} j={} class {} (multiplicity {}): x'={} x''={} n''={}: |V'|={} links, |V''|={} links, |T|={}, |T''|={}, |R|={}, |R''|={}",
                d,
                lat.n,
                np,
                j,
                k,
                mult,
                fmt_point(xp, d),
                fmt_point(&sets.xpp, d),
                sets.npp,
                sets.n_v,
                sets.n_v2,
                sets.n_t,
                sets.n_t2,
                sets.n_r,
                sets.r2.len()
            );
            if deadline.is_some_and(|limit| Instant::now() > limit) {
                println!("{}; not run: the time limit of the mode was reached", sizes);
                not_run.push(k.to_string());
                continue;
            }
            let ops = power_ops(lat, &csites, &sets);
            println!(
                "{}; columns op_g2={} op_m={} op_s={}",
                sizes, ops.op_g2.ncol, ops.op_m.ncol, op_s.ncol
            );
            let pw = power_iteration_core(
                lat,
                &sets.r2,
                &ops.op_g2,
                &ops.op_m,
                &ops.gauge,
                &op_s,
                case_seed(SEED_POWER, d, np, j, k),
                case_seed(SEED_SHIFT, d, np, j, k),
                rule,
                deadline,
                st,
            );
            println!(
                "   power iteration: {}; steps {}; {}; eps_c = {:.9e}; final vector: energy fraction in W_S = {:.3e}, |W_S^T Q phi|/|Q phi| = {:.3e}; time {:.2} s",
                pw.trace,
                pw.steps,
                pw.status,
                pw.rq.max(0.0).sqrt(),
                pw.ws_fraction,
                pw.ws_defect,
                pw.seconds
            );
            let ok = pw.rq <= 1.0 + RQ_UPPER_SLACK && pw.ws_fraction.abs() < WS_TOL;
            println!(
                "   checks: VE power iteration: rq <= 1, W_S fraction below 1e-8 {}; case time {:.2} s",
                ck.tag(ok),
                t_case.elapsed().as_secs_f64()
            );
            rqs.push(pw.rq);
            steps.push(if pw.status == "converged" || pw.status == "stopped, rq below 1e-12" {
                pw.steps.to_string()
            } else {
                format!("{}*", pw.steps)
            });
        }
        let rq_max = rqs.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        let mut row = format!(
            "d={} n'={} j={} n''={}: eps_c^2 by class = {}, largest eps_c^2 = {:.9e}, eps_c_max = {:.9e}, count fraction = {:.9e}, power steps by class = [{}]",
            d,
            np,
            j,
            np - 2 * j,
            fmt_values(&rqs),
            rq_max,
            rq_max.max(0.0).sqrt(),
            1.0 - count_inner / count_outer,
            steps.join(", ")
        );
        if !not_run.is_empty() {
            row.push_str(&format!(
                "; classes not run because of the time limit = [{}] (the values above are for the other classes, in order)",
                not_run.join(", ")
            ));
        }
        println!("SUMMARY {}", row);
        rows.push(row);
    }
}

/// The modes `n12` (d = 4, n' = 12, N = 28, j = 1, 2) and `j0long` (d = 4,
/// n' = 4, N = 12, j = 0, long power iteration): power iteration only.
fn run_power_modes(n12: bool, t_start: Instant) {
    let (np, js, rule): (usize, &[usize], &PowerRule) = if n12 {
        (12, &[1, 2], &STANDARD_RULE)
    } else {
        (4, &[0], &LONG_RULE)
    };
    let n = 2 * np + 4;
    println!("YM-LEM7 free-field collar test: screening constant eps_c by power iteration only");
    if n12 {
        println!(
            "mode: n12 (d = 4, n' = 12, N = 28, j = 1, 2, five classes; no single plaquettes, no outer sums, no layer loss; operators built: op_g2, op_m, op_s and the gauge forest; gauge validation VD only; after {:.0} s of wall time no further case is started and a running iteration is stopped)",
            N12_TIME_LIMIT
        );
    } else {
        println!("mode: j0long (d = 4, n' = 4, N = 12, j = 0, five classes; power iteration only, with more steps and a sharper stopping test than the default mode; operators built: op_g2, op_m, op_s and the gauge forest; gauge validation VD only)");
    }
    println!("model: free field, energy (1/2) a.Q a, Q = B^T B; block side 2; N = 2 n' + 4; inner cube of side n'' = n' - 2 j at x' + j (1,...,1); classes: x' = (1,..,1,0,..,0) with k odd coordinates, multiplicity binomial(d, k)");
    println!(
        "solver: conjugate gradients from zero, matrix-free, stop at relative residual {:.0e} or {} iterations; the residual recorded is the true one, |b - M x|/|b|; a solve above {:.0e} is flagged",
        CG_TOL, CG_MAXIT, CG_FLAG
    );
    println!(
        "power iteration: start as in the other modes (fluctuation direction of a seeded random combination of the fluxes of R''); stop when steps >= {} and |rq - rq {} steps earlier| <= {:.0e} rq, or rq < {:.0e}, or after {} steps; a star on a step count in a summary line means not converged (the value is then a lower bound that was still increasing); the iterate is gauge fixed after every step, which removes the null component of Q that the steps accumulate and changes no energy",
        rule.min_steps, rule.lag, rule.rel, POWER_ZERO, rule.max_steps
    );
    println!(
        "tolerances: VD {:.0e} (Q on a gradient) and {:.0e} (functionals on a gradient); W_S fraction {:.0e}; rq <= 1 + {:.0e}",
        GAUGE_Q_TOL, GAUGE_F_TOL, WS_TOL, RQ_UPPER_SLACK
    );
    println!(
        "seeds: gauge function {}; power-iteration starts {:#018x}; shifts of the final orthogonality check {:#018x}; each combined with (d, n', j, class)",
        SEED_GAUGE, SEED_POWER, SEED_SHIFT
    );
    println!();

    let mut ck = Checks { pass: 0, fail: 0 };
    let mut st = Stats::new();
    let mut rows: Vec<String> = Vec::new();
    let mut rng = Rng(SEED_GAUGE);
    let lat = Lattice::new(4, n);
    println!("== VD: gauge invariance ==");
    // The gradient is used by the single-plaquette checks only.
    drop(validate_gauge(&lat, &mut rng, &mut ck));
    let deadline = if n12 {
        Some(t_start + std::time::Duration::from_secs_f64(N12_TIME_LIMIT))
    } else {
        None
    };
    run_power_only(&lat, np, js, rule, deadline, &mut ck, &mut st, &mut rows);

    println!();
    println!("== Summary ==");
    for row in &rows {
        println!("{}", row);
    }
    println!(
        "VE {} no solve above {:.0e}: {} solves, {} flagged, largest true relative residual {:.3e}",
        ck.tag(st.flagged == 0),
        CG_FLAG,
        st.solves,
        st.flagged,
        st.res_max
    );
    println!(
        "solver totals: {} iterations, {} row applications, {:.1} s in the solver ({:.2} ns per row application)",
        st.iterations,
        st.row_applications,
        st.seconds,
        1.0e9 * st.seconds / st.row_applications.max(1) as f64
    );
    if let Some(mb) = peak_resident_mb() {
        println!("peak resident memory {:.0} MB", mb);
    }
    println!("tagged checks: {} pass, {} FAIL", ck.pass, ck.fail);
    println!("wall time {:.1} s", t_start.elapsed().as_secs_f64());
    if ck.fail > 0 {
        std::process::exit(1);
    }
}

// ---------------------------------------------------------------------------
// YM-D1, mode `layers`: the canonical correlation of the two end layers of an
// aligned box of coarse links, given the coarse exterior of the box. Added by
// the lead for the note YM-D1; the other modes do not call anything below.
// ---------------------------------------------------------------------------

const LAYER_MIN_STEPS: usize = 12;
const LAYER_LAG: usize = 5;
const LAYER_REL: f64 = 1.0e-8;
const LAYER_MAX_STEPS: usize = 150;
const SEED_LAYER: u64 = 0x1E77_2026_1218_00D1;

/// The coarse links based at the coarse sites of the box `base + [0, sides)`
/// (coarse coordinates), marked on the first fine link of their path.
fn box_coarse_links(
    lat: &Lattice,
    csites: &[usize],
    base: &[i64; MAXD],
    sides: &[i64; MAXD],
) -> (Vec<bool>, usize) {
    let half = (lat.n / 2) as i64;
    let mut in_t = vec![false; lat.nlinks()];
    let mut count = 0usize;
    for &cs in csites {
        let c = lat.coords(cs);
        if (0..lat.d).all(|i| (c[i] / 2 - base[i]).rem_euclid(half) < sides[i]) {
            for nu in 0..lat.d {
                in_t[lat.coarse_path(cs, nu)[0]] = true;
                count += 1;
            }
        }
    }
    (in_t, count)
}

/// phi minus its Q-orthogonal projection onto the span of the columns of `op`.
fn remove_span(
    op: &Reduced,
    phi: &[f64],
    q_phi: &[f64],
    what: &str,
    st: &mut Stats,
) -> Vec<f64> {
    let b = reduce_dense(op, q_phi);
    let (y, _) = solve_vector(op, &b, what, st);
    let p = expand(op, &y);
    phi.iter().zip(p.iter()).map(|(a, b)| a - b).collect()
}

/// The largest eigenvalue of the symmetric tridiagonal matrix with diagonal
/// `alphas` and off-diagonal `betas` (one entry fewer), by bisection on the
/// number of eigenvalues below a value (Sturm sequence).
fn largest_ritz_value(alphas: &[f64], betas: &[f64]) -> f64 {
    let k = alphas.len();
    if k == 1 {
        return alphas[0];
    }
    let mut lo = f64::INFINITY;
    let mut hi = f64::NEG_INFINITY;
    for i in 0..k {
        let left = if i > 0 { betas[i - 1].abs() } else { 0.0 };
        let right = if i + 1 < k { betas[i].abs() } else { 0.0 };
        lo = lo.min(alphas[i] - left - right);
        hi = hi.max(alphas[i] + left + right);
    }
    let below = |x: f64| -> usize {
        let mut count = 0usize;
        let mut d = 1.0f64;
        for i in 0..k {
            let coupling = if i > 0 { betas[i - 1] * betas[i - 1] / d } else { 0.0 };
            d = alphas[i] - x - coupling;
            if d == 0.0 {
                d = -1.0e-300;
            }
            if d < 0.0 {
                count += 1;
            }
        }
        count
    };
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if below(mid) == k {
            hi = mid;
        } else {
            lo = mid;
        }
        if hi - lo <= 1.0e-15 * hi.abs().max(1.0e-300) {
            break;
        }
    }
    0.5 * (lo + hi)
}

struct LayerOut {
    rq: f64,
    steps: usize,
    converged: bool,
    trace: String,
    span_fraction: f64,
    n_r: usize,
    n_layer: usize,
    seconds: f64,
}

/// Power iteration for the largest eigenvalue rho^2 of Pi_U Pi_U' Pi_U on the
/// fluctuations given the coarse exterior of the box R. With I = R without
/// its first layer and I' = R without its last layer (layers along the first
/// coordinate), U is the Q-orthogonal complement of the fluctuations that
/// leave the coarse links outside T(I) unchanged, and U' the same for I'. A
/// vector of U represents a functional of the coarse links outside T(I),
/// centered given the coarse exterior of R; so rho is the largest canonical
/// correlation between the first and the last layer given that exterior. The
/// Rayleigh quotient is a lower bound that increases to rho^2.
fn layer_correlation(
    lat: &Lattice,
    csites: &[usize],
    base: &[i64; MAXD],
    sides: &[i64; MAXD],
    seed: u64,
    st: &mut Stats,
) -> LayerOut {
    let t0 = Instant::now();
    let (in_r, n_r) = box_coarse_links(lat, csites, base, sides);
    let mut shorter = *sides;
    shorter[0] -= 1;
    let mut shifted = *base;
    shifted[0] += 1;
    let (in_i, _) = box_coarse_links(lat, csites, &shifted, &shorter);
    let (in_ip, _) = box_coarse_links(lat, csites, base, &shorter);
    let op_r = op_coarse_exterior_fixed(lat, csites, &in_r);
    let op_i = op_coarse_exterior_fixed(lat, csites, &in_i);
    let op_ip = op_coarse_exterior_fixed(lat, csites, &in_ip);
    let gauge = ForestGauge::build(lat, csites, &in_r);
    let in_layer: Vec<bool> = in_r
        .iter()
        .zip(in_i.iter())
        .map(|(&a, &b)| a && !b)
        .collect();
    let n_layer = in_layer.iter().filter(|&&b| b).count();

    // Start: the fluctuation direction of a seeded random combination of the
    // fluxes of the coarse plaquettes that touch the first layer, projected
    // onto U.
    let plaquettes = coarse_plaquettes_touching(lat, csites, &in_layer);
    let mut rng = Rng(seed);
    let mut func: Vec<(usize, f64)> = Vec::with_capacity(8 * plaquettes.len());
    for cp in &plaquettes {
        let r = 2.0 * rng.uniform() - 1.0;
        for &(l, c) in &cp.coef {
            func.push((l, r * c));
        }
    }
    let b = op_r.reduce(&func);
    let (y, _) = solve_vector(&op_r, &b, "start of the layer iteration", st);
    let start = expand(&op_r, &y);
    let q_start = lat.apply_q(&start);
    let mut phi = remove_span(&op_i, &start, &q_start, "projection onto W_I", st);
    let e_start = energy(lat, &phi);
    assert!(e_start > 0.0, "the start of the layer iteration has no energy");
    let scale = 1.0 / e_start.sqrt();
    for x in phi.iter_mut() {
        *x *= scale;
    }
    gauge.fix(lat, &mut phi);

    // Lanczos for T = Pi_U Pi_U' Pi_U in the energy inner product, started at
    // phi. The largest eigenvalue of the tridiagonal matrix (the largest Ritz
    // value) is a lower bound for rho^2 that increases with the steps; its
    // first value is the Rayleigh quotient of the start. A plain power
    // iteration, tried first, needed more than 300 steps for one box.
    let mut alphas: Vec<f64> = Vec::new();
    let mut betas: Vec<f64> = Vec::new();
    let mut hist: Vec<f64> = Vec::new();
    let mut converged = false;
    let mut q_phi = lat.apply_q(&phi);
    let mut previous: Option<(Vec<f64>, Vec<f64>)> = None;
    loop {
        let psi = remove_span(&op_ip, &phi, &q_phi, "projection onto W_I'", st);
        let q_psi = lat.apply_q(&psi);
        let mut w = remove_span(&op_i, &psi, &q_psi, "projection onto W_I", st);
        let mut q_w = lat.apply_q(&w);
        let alpha = dot(&phi, &q_w);
        alphas.push(alpha);
        let top = largest_ritz_value(&alphas, &betas);
        hist.push(top);
        let k = hist.len();
        if top < POWER_ZERO {
            converged = true;
            break;
        }
        if k >= LAYER_MIN_STEPS && (top - hist[k - 1 - LAYER_LAG]).abs() <= LAYER_REL * top {
            converged = true;
            break;
        }
        if k >= LAYER_MAX_STEPS {
            break;
        }
        for i in 0..w.len() {
            w[i] -= alpha * phi[i];
            q_w[i] -= alpha * q_phi[i];
        }
        if let Some((ref before, ref q_before)) = previous {
            let beta = betas[betas.len() - 1];
            for i in 0..w.len() {
                w[i] -= beta * before[i];
                q_w[i] -= beta * q_before[i];
            }
        }
        let beta_squared = dot(&w, &q_w);
        if !(beta_squared > 1.0e-18) {
            // The Krylov space is invariant to the accuracy of the solves
            // (relative residual 1e-11): the Ritz values are eigenvalues.
            converged = true;
            break;
        }
        let beta = beta_squared.sqrt();
        betas.push(beta);
        for i in 0..w.len() {
            w[i] /= beta;
            q_w[i] /= beta;
        }
        // Q annihilates the gradient that the gauge fixing subtracts, so q_w
        // stays Q w.
        gauge.fix(lat, &mut w);
        previous = Some((phi, q_phi));
        phi = w;
        q_phi = q_w;
    }
    let steps = hist.len();
    let rq = hist[steps - 1];
    let mut parts: Vec<String> = Vec::new();
    for &k in [1usize, 2, 5, 10, 20, 50, 100, 200].iter() {
        if k < steps {
            parts.push(format!("rq[{}]={:.9e}", k, hist[k - 1]));
        }
    }
    parts.push(format!("final rq[{}]={:.9e}", steps, rq));
    let (span_fraction, _) = span_fraction(lat, &op_i, &phi, seed ^ SEED_SHIFT, st);
    LayerOut {
        rq,
        steps,
        converged,
        trace: parts.join(" "),
        span_fraction,
        n_r,
        n_layer,
        seconds: t0.elapsed().as_secs_f64(),
    }
}

/// The mode `layers`: d = 4, N = 20, aligned boxes of coarse sites with sides
/// (s; t1, t2, t3).
fn run_layer_mode(t_start: Instant, wide: bool) {
    println!("YM-D1 free-field layer test: canonical correlation rho_s of the two end layers of an aligned box of coarse links, given the coarse exterior of the box");
    println!("mode: layers (d = 4, N = 20; boxes of coarse sites with sides (s; t1, t2, t3), T = all coarse links based in the box, layers along the first coordinate; gauge validation VD only)");
    println!("model: free field, energy (1/2) a.Q a, Q = B^T B; block side 2");
    println!(
        "shapes: {}",
        if wide {
            "transverse (6,6,6) with s = 2, ..., 6 (argument layers6; the cube of six coarse layers)"
        } else {
            "transverse (4,4,4) with s = 2, ..., 6, and (3,4,4), (3,3,4), (3,3,3) with s = 2, 3, 4"
        }
    );
    println!(
        "solver: conjugate gradients from zero, matrix-free, stop at relative residual {:.0e} or {} iterations; a solve above {:.0e} is flagged",
        CG_TOL, CG_MAXIT, CG_FLAG
    );
    println!(
        "Lanczos iteration: rho^2 is the largest eigenvalue of Pi_U Pi_U' Pi_U; start: fluctuation direction of a seeded random combination of the fluxes of the coarse plaquettes that touch the first layer, projected onto U; rq[k] is the largest Ritz value after k steps, a lower bound that increases with k; stop when steps >= {} and |rq - rq {} steps earlier| <= {:.0e} rq, or rq < {:.0e}, or after {} steps; every Lanczos vector is gauge fixed",
        LAYER_MIN_STEPS, LAYER_LAG, LAYER_REL, POWER_ZERO, LAYER_MAX_STEPS
    );
    println!(
        "recursion: Gamma_1 = 1, Gamma_s = 1 + (1 - rho_s)^2 Gamma_(s-1); kept_s = 1 - 1/Gamma_s is the fraction of the averaged conditional variance kept when one end layer is removed from s layers"
    );
    println!("seed {:#018x}, combined with the box", SEED_LAYER);
    println!();

    let mut ck = Checks { pass: 0, fail: 0 };
    let mut st = Stats::new();
    let mut rng = Rng(SEED_GAUGE);
    let lat = Lattice::new(4, 20);
    let csites = lat.coarse_sites();
    println!("== VD: gauge invariance ==");
    drop(validate_gauge(&lat, &mut rng, &mut ck));
    println!();

    let shapes: Vec<[i64; 3]> = if wide {
        vec![[6, 6, 6]]
    } else {
        vec![[4, 4, 4], [3, 4, 4], [3, 3, 4], [3, 3, 3]]
    };
    let base: [i64; MAXD] = [1, 1, 1, 1];
    let mut kept_four: Vec<f64> = Vec::new();
    let mut worst_cubic = 0.0f64;
    let mut trend = (f64::NAN, f64::NAN);
    let mut summary: Vec<String> = Vec::new();
    for (index, t) in shapes.iter().enumerate() {
        let longs: &[i64] = if wide || index == 0 { &[2, 3, 4, 5, 6] } else { &[2, 3, 4] };
        let mut gamma = 1.0f64;
        let mut row = format!("transverse ({},{},{}):", t[0], t[1], t[2]);
        println!("== boxes with transverse sides ({}, {}, {}) ==", t[0], t[1], t[2]);
        for &s in longs {
            let sides: [i64; MAXD] = [s, t[0], t[1], t[2]];
            let seed = SEED_LAYER ^ ((s as u64) << 8) ^ (index as u64) ^ ((wide as u64) << 20);
            let out = layer_correlation(&lat, &csites, &base, &sides, seed, &mut st);
            let rho = out.rq.max(0.0).sqrt();
            gamma = 1.0 + (1.0 - rho) * (1.0 - rho) * gamma;
            let kept = 1.0 - 1.0 / gamma;
            let ok = out.rq <= 1.0 + RQ_UPPER_SLACK && out.span_fraction <= WS_TOL;
            println!(
                "box ({}; {},{},{}): |T(R)| = {}, layer = {} coarse links; {}; steps {}; {}; rho^2 = {:.9e}, rho = {:.9e}, s rho = {:.6}, (s-1) rho = {:.6}; Gamma_s = {:.6}, kept_s = {:.6}; final vector: energy fraction in W_I = {:.3e} {}; time {:.1} s",
                s,
                t[0],
                t[1],
                t[2],
                out.n_r,
                out.n_layer,
                out.trace,
                out.steps,
                if out.converged { "converged" } else { "not converged" },
                out.rq,
                rho,
                s as f64 * rho,
                (s - 1) as f64 * rho,
                gamma,
                kept,
                out.span_fraction,
                ck.tag(ok),
                out.seconds
            );
            row.push_str(&format!(
                " rho_{} = {:.6}{}",
                s,
                rho,
                if out.converged { "" } else { "*" }
            ));
            if s >= 3 {
                worst_cubic = worst_cubic.max((s - 1) as f64 * rho);
            }
            if index == 0 && s == 3 {
                trend.0 = s as f64 * rho;
            }
            if index == 0 && s == 6 {
                trend.1 = s as f64 * rho;
            }
            if (!wide && s == 4) || (wide && s == 6) {
                kept_four.push(kept);
                row.push_str(&format!("; kept_{} = {:.6}", s, kept));
            }
        }
        summary.push(row);
        println!();
    }

    println!("== Summary ==");
    for row in &summary {
        println!("{}", row);
    }
    let product: f64 = kept_four.iter().product();
    if wide {
        println!(
            "one end layer removed from the cube of six coarse layers: kept fraction kept_6 = {:.6}, loss {:.6}; six times the loss = {:.6}",
            product,
            1.0 - product,
            6.0 * (1.0 - product)
        );
    } else {
        println!(
            "one coarse layer removed in each direction from the box (4,4,4,4): kept fraction = product of kept_4 over the four shapes = {:.6}; bound on the loss for all functions = {:.6}",
            product,
            1.0 - product
        );
    }
    println!(
        "rule: largest (s-1) rho_s over s >= 3 = {:.6}; s rho_s at s = 6 over s = 3, first shape: {:.6} / {:.6} = {:.6}",
        worst_cubic,
        trend.1,
        trend.0,
        trend.1 / trend.0
    );
    println!(
        "VE {} no solve above {:.0e}: {} solves, {} flagged, largest true relative residual {:.3e}",
        ck.tag(st.flagged == 0),
        CG_FLAG,
        st.solves,
        st.flagged,
        st.res_max
    );
    if let Some(mb) = peak_resident_mb() {
        println!("peak resident memory {:.0} MB", mb);
    }
    println!("tagged checks: {} pass, {} FAIL", ck.pass, ck.fail);
    println!("wall time {:.1} s", t_start.elapsed().as_secs_f64());
    if ck.fail > 0 {
        std::process::exit(1);
    }
}

/// The mode `layers2d`: validation of the layer routine in two dimensions,
/// where the coarse plaquette fluxes of a box are independent and identically
/// distributed given the exterior, up to their fixed sum. For a box of coarse
/// sites with sides (s; t) the plaquettes that touch the box number
/// n = (s+1)(t+1) - 1, those that touch only the first (or only the last)
/// layer number t + 1, and the canonical correlation of two disjoint groups of
/// a out of n such variables is a/(n - a): rho_s = (t+1)/(s(t+1) - 1).
fn run_layer_validation(t_start: Instant) {
    println!("YM-D1 layer routine, validation in two dimensions (N = 20): rho_s against (t+1)/(s(t+1) - 1)");
    let mut ck = Checks { pass: 0, fail: 0 };
    let mut st = Stats::new();
    let lat = Lattice::new(2, 20);
    let csites = lat.coarse_sites();
    let base: [i64; MAXD] = [1, 1, 0, 0];
    for &(s, t) in &[(2i64, 4i64), (3, 4), (4, 4), (5, 4), (3, 2), (4, 6)] {
        let sides: [i64; MAXD] = [s, t, 0, 0];
        let seed = SEED_LAYER ^ ((s as u64) << 8) ^ ((t as u64) << 16);
        let out = layer_correlation(&lat, &csites, &base, &sides, seed, &mut st);
        let rho = out.rq.max(0.0).sqrt();
        let expected = (t + 1) as f64 / (s * (t + 1) - 1) as f64;
        println!(
            "box ({}; {}): |T(R)| = {}, layer = {} coarse links; steps {}; {}; rho = {:.12}, formula = {:.12}, difference {:.2e} {}",
            s,
            t,
            out.n_r,
            out.n_layer,
            out.steps,
            if out.converged { "converged" } else { "not converged" },
            rho,
            expected,
            (rho - expected).abs(),
            ck.tag((rho - expected).abs() <= 1.0e-7 && out.span_fraction <= WS_TOL)
        );
    }
    println!(
        "VE {} no solve above {:.0e}: {} solves, {} flagged",
        ck.tag(st.flagged == 0),
        CG_FLAG,
        st.solves,
        st.flagged
    );
    println!("tagged checks: {} pass, {} FAIL", ck.pass, ck.fail);
    println!("wall time {:.1} s", t_start.elapsed().as_secs_f64());
    if ck.fail > 0 {
        std::process::exit(1);
    }
}

fn main() {
    let t_start = Instant::now();
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.iter().any(|a| a == "layers2d") {
        run_layer_validation(t_start);
        return;
    }
    if args.iter().any(|a| a == "layers6") {
        run_layer_mode(t_start, true);
        return;
    }
    if args.iter().any(|a| a == "layers") {
        run_layer_mode(t_start, false);
        return;
    }
    if args
        .iter()
        .any(|a| a != "n8" && a != "reduced" && a != "n12" && a != "j0long")
    {
        eprintln!("usage: ym_lem7_collar [n8 [reduced] | n12 | j0long | layers | layers6 | layers2d]");
        std::process::exit(2);
    }
    if args.iter().any(|a| a == "n12" || a == "j0long") {
        run_power_modes(args.iter().any(|a| a == "n12"), t_start);
        return;
    }
    let n8 = args.iter().any(|a| a == "n8");
    let reduced = args.iter().any(|a| a == "reduced");
    let cfg = Config {
        single_sample: if reduced { SINGLE_SAMPLE_REDUCED } else { SINGLE_SAMPLE },
        outer_sample: if reduced { OUTER_SAMPLE_REDUCED } else { OUTER_SAMPLE },
    };

    println!("YM-LEM7 free-field collar test: screening constant eps_c, single-plaquette screening and layer loss delta_lin for a collar of j fine layers");
    if n8 {
        println!("mode: n8 (d = 4, n' = 8, N = 20, j = 0, 1, 2, 3; gauge validation VD only)");
    } else {
        println!("mode: default (startup validations VD and VA; d = 2: n' = 4, N = 12 with j = 0, 1 and n' = 8, N = 20 with j = 0, 1, 2, 3; d = 4: n' = 4, N = 12 with j = 0, 1)");
    }
    println!("model: free field, energy (1/2) a.Q a, Q = B^T B; block side 2; N = 2 n' + 4; inner cube of side n'' = n' - 2 j at x' + j (1,...,1); classes: x' = (1,..,1,0,..,0) with k odd coordinates, multiplicity binomial(d, k)");
    println!(
        "samples{}: single plaquettes: all of R'' if |R''| <= {}, otherwise a seeded uniform sample of {} without replacement; outer sum: all of R if |R| <= {}, otherwise a seeded uniform sample of {} without replacement; standard errors |set| * sd / sqrt(sample size), no finite-population correction",
        if reduced {
            " (REDUCED sample sizes, 30 and 50 in place of 60 and 100: argument `reduced`, used because the run-time estimate with the full sizes was above 45 minutes)"
        } else {
            ""
        },
        SINGLE_FULL_MAX,
        cfg.single_sample,
        OUTER_FULL_MAX,
        cfg.outer_sample
    );
    println!(
        "solver: conjugate gradients from zero, matrix-free, stop at relative residual {:.0e} or {} iterations; the residual recorded is the true one, |b - M x|/|b|; a solve above {:.0e} is flagged",
        CG_TOL, CG_MAXIT, CG_FLAG
    );
    println!(
        "power iteration: stop when steps >= {} and |rq - rq {} steps earlier| <= {:.0e} rq, or rq < {:.0e}, or after {} steps; a star on a step count in a summary line means not converged (the value is then a lower bound that was still increasing); the iterate is gauge fixed after every step, which removes the null component of Q that the steps accumulate and changes no energy",
        POWER_MIN_STEPS, POWER_LAG, POWER_REL, POWER_ZERO, POWER_MAX_STEPS
    );
    println!(
        "tolerances: per-plaquette inequalities {:.0e} relative; VA values, VB and u.z2 = V2 {:.0e} relative; VA ratio {:.0e}; VC {:.0e} absolute; VD {:.0e} (Q on a gradient) and {:.0e} (functionals on a gradient); W_S fraction {:.0e}; rq <= 1 + {:.0e}; rq >= max lambda_tilde - {:.0e}",
        CHECK_TOL, MATCH_TOL, RATIO_TOL, SCREEN_TOL, GAUGE_Q_TOL, GAUGE_F_TOL, WS_TOL, RQ_UPPER_SLACK, RQ_LOWER_SLACK
    );
    println!(
        "seeds: gauge function {}; single-plaquette samples {:#018x}; outer samples {:#018x}; power-iteration starts {:#018x}; shifts of the final orthogonality check {:#018x}; each combined with (d, n', j, class)",
        SEED_GAUGE, SEED_SINGLE, SEED_OUTER, SEED_POWER, SEED_SHIFT
    );
    println!();

    let mut ck = Checks { pass: 0, fail: 0 };
    let mut st = Stats::new();
    let mut rows: Vec<String> = Vec::new();
    let mut rng = Rng(SEED_GAUGE);

    if n8 {
        let lat = Lattice::new(4, 20);
        println!("== VD: gauge invariance ==");
        let grad = validate_gauge(&lat, &mut rng, &mut ck);
        run_size(&lat, 8, &[0, 1, 2, 3], &grad, vec![None; 5], &cfg, &mut ck, &mut st, &mut rows);
    } else {
        let lat2a = Lattice::new(2, 12);
        let lat2b = Lattice::new(2, 20);
        let lat4 = Lattice::new(4, 12);
        println!("== VD: gauge invariance ==");
        let grad2a = validate_gauge(&lat2a, &mut rng, &mut ck);
        let grad2b = validate_gauge(&lat2b, &mut rng, &mut ck);
        let grad4 = validate_gauge(&lat4, &mut rng, &mut ck);
        println!();
        println!("== VA: reproduction of YM-AX1 at d = 4, n' = 4, N = 12 ==");
        let outer4 = validation_va(&lat4, &lat4.coarse_sites(), &mut ck, &mut st);
        println!("elapsed {:.1} s", t_start.elapsed().as_secs_f64());

        let ok_a = run_size(&lat2a, 4, &[0, 1], &grad2a, vec![None; 3], &cfg, &mut ck, &mut st, &mut rows);
        let ok_b = run_size(&lat2b, 8, &[0, 1, 2, 3], &grad2b, vec![None; 3], &cfg, &mut ck, &mut st, &mut rows);
        println!("elapsed {:.1} s", t_start.elapsed().as_secs_f64());
        if ok_a && ok_b {
            run_size(&lat4, 4, &[0, 1], &grad4, outer4, &cfg, &mut ck, &mut st, &mut rows);
        } else {
            println!();
            println!("VC failed in two dimensions: the four-dimensional run is not started.");
        }
    }

    println!();
    println!("== Summary ==");
    for row in &rows {
        println!("{}", row);
    }
    println!(
        "VE {} no solve above {:.0e}: {} solves, {} flagged, largest true relative residual {:.3e}",
        ck.tag(st.flagged == 0),
        CG_FLAG,
        st.solves,
        st.flagged,
        st.res_max
    );
    println!(
        "solver totals: {} iterations, {} row applications, {:.1} s in the solver ({:.2} ns per row application)",
        st.iterations,
        st.row_applications,
        st.seconds,
        1.0e9 * st.seconds / st.row_applications.max(1) as f64
    );
    println!("tagged checks: {} pass, {} FAIL", ck.pass, ck.fail);
    println!("wall time {:.1} s", t_start.elapsed().as_secs_f64());
    if ck.fail > 0 {
        std::process::exit(1);
    }
}
