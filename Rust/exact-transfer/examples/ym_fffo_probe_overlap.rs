//! YM-FFFO probe overlap: free (Gaussian) lattice gauge field, overlap of
//! plaquette probes with block-averaged collar records.
//!
//! Model. Four-dimensional periodic lattice with sizes (96, 12, 12, 12);
//! direction 0 is time. A real variable A[x][mu] sits on every link. The
//! plaquette flux for mu < nu is
//!     f[x][mu,nu] = A[x][mu] + A[x+e_mu][nu] - A[x+e_nu][mu] - A[x][nu],
//! and Q(A) = sum of f^2 over all plaquettes = A^T Q A. The field is Gaussian
//! with improper density exp(-Q/2); coefficient vectors orthogonal to the null
//! space of Q have covariances Cov(a.A, b.A) = a^T Q^+ b.
//!
//! Solvers (conjugate gradients from zero, matrix-free):
//!   full(b):   x = Q^+ b;
//!   record(b): x = W y with (W^T Q W) y = W^T b, where W spans the free
//!              directions of a record (frozen single links, and frozen pairs
//!              whose sum is observed).
//! With x_b the record solve for b, the conditional covariance of a.A and b.A
//! given the record is a . x_b, and the regression functional of b.A on the
//! record is m_b = b - Q x_b.
//!
//! The program prints validations V1 to V5, the raw covariance tables, and
//! derived tables for four "words" (W1 to W4) built from the probes.
//!
//! Standard library only. Single thread.
//!
//! Usage: run without arguments for the registered setting (relative residual
//! 1e-11). An optional first argument overrides the conjugate-gradient
//! tolerance; it exists only to measure how the printed numbers depend on it.

use std::time::Instant;

const NT: usize = 96;
const NS: usize = 12;
const HALF_T: usize = 48;
const SPATIAL_SITES: usize = NS * NS * NS;
const NSITES: usize = NT * SPATIAL_SITES;
const NLINKS: usize = 4 * NSITES;
const SLICE_LINKS: usize = 4 * SPATIAL_SITES;
const NPLANES: usize = 6;
const PLANES: [(usize, usize); NPLANES] = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)];
const BLOCK: usize = 2;
const NCOARSE: usize = NS / BLOCK;
const CG_TOL: f64 = 1e-11;
const CG_MAX_ITERS: usize = 20000;
const CG_REPORT_LEVEL: f64 = 1e-10;
const IDEAL_N_MAX: usize = 400;
const S0: i64 = 1;

// ---------------------------------------------------------------------------
// Lattice indexing
// ---------------------------------------------------------------------------

/// Site index of (t, x1, x2, x3); every coordinate is reduced modulo its size.
fn site(t: i64, x1: i64, x2: i64, x3: i64) -> usize {
    let t = t.rem_euclid(NT as i64) as usize;
    let x1 = x1.rem_euclid(NS as i64) as usize;
    let x2 = x2.rem_euclid(NS as i64) as usize;
    let x3 = x3.rem_euclid(NS as i64) as usize;
    ((t * NS + x1) * NS + x2) * NS + x3
}

fn coords(s: usize) -> [i64; 4] {
    let x3 = s % NS;
    let x2 = (s / NS) % NS;
    let x1 = (s / (NS * NS)) % NS;
    let t = s / SPATIAL_SITES;
    [t as i64, x1 as i64, x2 as i64, x3 as i64]
}

fn link(s: usize, mu: usize) -> usize {
    4 * s + mu
}

struct Lattice {
    /// forward[4 * s + mu] = index of the site s + e_mu.
    forward: Vec<u32>,
}

impl Lattice {
    fn new() -> Lattice {
        let mut forward = vec![0u32; 4 * NSITES];
        for s in 0..NSITES {
            let c = coords(s);
            for mu in 0..4 {
                let mut d = c;
                d[mu] += 1;
                forward[4 * s + mu] = site(d[0], d[1], d[2], d[3]) as u32;
            }
        }
        Lattice { forward }
    }

    fn fwd(&self, s: usize, mu: usize) -> usize {
        self.forward[4 * s + mu] as usize
    }

    /// out = Q a: all plaquette fluxes first, then the adjoint of the flux map.
    fn apply_q(&self, a: &[f64], out: &mut [f64], flux: &mut [f64]) {
        for s in 0..NSITES {
            let base = 4 * s;
            let n = [
                4 * self.forward[base] as usize,
                4 * self.forward[base + 1] as usize,
                4 * self.forward[base + 2] as usize,
                4 * self.forward[base + 3] as usize,
            ];
            for (p, &(mu, nu)) in PLANES.iter().enumerate() {
                flux[NPLANES * s + p] = a[base + mu] + a[n[mu] + nu] - a[n[nu] + mu] - a[base + nu];
            }
        }
        for v in out.iter_mut() {
            *v = 0.0;
        }
        for s in 0..NSITES {
            let base = 4 * s;
            let n = [
                4 * self.forward[base] as usize,
                4 * self.forward[base + 1] as usize,
                4 * self.forward[base + 2] as usize,
                4 * self.forward[base + 3] as usize,
            ];
            for (p, &(mu, nu)) in PLANES.iter().enumerate() {
                let f = flux[NPLANES * s + p];
                out[base + mu] += f;
                out[n[mu] + nu] += f;
                out[n[nu] + mu] -= f;
                out[base + nu] -= f;
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Vector helpers
// ---------------------------------------------------------------------------

fn dot(a: &[f64], b: &[f64]) -> f64 {
    let mut s = 0.0;
    for (x, y) in a.iter().zip(b.iter()) {
        s += x * y;
    }
    s
}

fn max_abs(a: &[f64]) -> f64 {
    let mut m: f64 = 0.0;
    for x in a {
        if x.abs() > m {
            m = x.abs();
        }
    }
    m
}

fn max_abs_diff(a: &[f64], b: &[f64], sign: f64) -> f64 {
    let mut m: f64 = 0.0;
    for (x, y) in a.iter().zip(b.iter()) {
        let d = (x - sign * y).abs();
        if d > m {
            m = d;
        }
    }
    m
}

/// Time translation: every coefficient moves from time t to time t + r.
fn tau(v: &[f64], r: i64) -> Vec<f64> {
    let mut out = vec![0.0; NLINKS];
    for t in 0..NT {
        let t2 = (t as i64 + r).rem_euclid(NT as i64) as usize;
        out[t2 * SLICE_LINKS..(t2 + 1) * SLICE_LINKS]
            .copy_from_slice(&v[t * SLICE_LINKS..(t + 1) * SLICE_LINKS]);
    }
    out
}

/// Reflection through the slice t = 0: a spatial link (t, x; i) moves to
/// (-t, x; i) unchanged; a temporal link (t, x; 0) moves to (-t-1, x; 0) with
/// its sign reversed.
fn theta(v: &[f64]) -> Vec<f64> {
    let mut out = vec![0.0; NLINKS];
    for t in 0..NT {
        let t_spatial = (NT - t) % NT;
        let t_temporal = (2 * NT - t - 1) % NT;
        for sp in 0..SPATIAL_SITES {
            let src = 4 * (t * SPATIAL_SITES + sp);
            out[4 * (t_temporal * SPATIAL_SITES + sp)] = -v[src];
            let dst = 4 * (t_spatial * SPATIAL_SITES + sp);
            for i in 1..4 {
                out[dst + i] = v[src + i];
            }
        }
    }
    out
}

/// Coefficient vector of the plaquette flux f[s][mu,nu].
fn plaquette(lat: &Lattice, s: usize, mu: usize, nu: usize) -> Vec<f64> {
    let mut v = vec![0.0; NLINKS];
    let s_mu = lat.fwd(s, mu);
    let s_nu = lat.fwd(s, nu);
    v[link(s, mu)] += 1.0;
    v[link(s_mu, nu)] += 1.0;
    v[link(s_nu, mu)] -= 1.0;
    v[link(s, nu)] -= 1.0;
    v
}

#[derive(Clone, Copy, PartialEq)]
enum Flux {
    B,
    E,
}

impl Flux {
    fn name(self) -> &'static str {
        match self {
            Flux::B => "phiB",
            Flux::E => "phiE",
        }
    }
}

/// phiB(s): plane (1,2) at (s,0,0,0). phiE(s): plane (0,1) at (s,0,0,0).
fn phi(lat: &Lattice, flux: Flux, s: i64) -> Vec<f64> {
    let x = site(s, 0, 0, 0);
    match flux {
        Flux::B => plaquette(lat, x, 1, 2),
        Flux::E => plaquette(lat, x, 0, 1),
    }
}

// ---------------------------------------------------------------------------
// Records
// ---------------------------------------------------------------------------

struct Record {
    singles: Vec<usize>,
    pairs: Vec<(usize, usize)>,
}

impl Record {
    /// Orthogonal projection on the span of the free directions W:
    /// frozen single links are set to zero, and on every frozen pair only the
    /// antisymmetric combination (e_l1 - e_l2)/sqrt(2) survives.
    fn project(&self, v: &mut [f64]) {
        for &l in &self.singles {
            v[l] = 0.0;
        }
        for &(l1, l2) in &self.pairs {
            let d = 0.5 * (v[l1] - v[l2]);
            v[l1] = d;
            v[l2] = -d;
        }
    }

    /// True when no link occurs twice in the record.
    fn is_disjoint(&self) -> bool {
        let mut seen = vec![false; NLINKS];
        let mut ok = true;
        let mut mark = |l: usize| {
            if seen[l] {
                ok = false;
            }
            seen[l] = true;
        };
        for &l in &self.singles {
            mark(l);
        }
        for &(l1, l2) in &self.pairs {
            mark(l1);
            mark(l2);
        }
        ok
    }
}

/// Collar C_rho: pairs of coarse links (block side 2) in the time band
/// t in {-2, 0} whose coarse spatial coordinates lie in the box
/// {-rho, ..., rho+1}^3 (mod 6).
fn build_collar(lat: &Lattice, rho: usize) -> Record {
    let in_box = |c: usize| (c + rho) % NCOARSE <= 2 * rho + 1;
    let mut pairs = Vec::new();
    let times: [i64; 2] = [-(BLOCK as i64), 0];
    for &t in &times {
        for c1 in 0..NCOARSE {
            for c2 in 0..NCOARSE {
                for c3 in 0..NCOARSE {
                    if !(in_box(c1) && in_box(c2) && in_box(c3)) {
                        continue;
                    }
                    let c = [c1, c2, c3];
                    let y = site(
                        t,
                        (BLOCK * c1) as i64,
                        (BLOCK * c2) as i64,
                        (BLOCK * c3) as i64,
                    );
                    // Coarse spatial links with both end sites in the box.
                    for i in 1..4 {
                        let far = (c[i - 1] + 1) % NCOARSE;
                        if in_box(far) {
                            let y1 = lat.fwd(y, i);
                            pairs.push((link(y, i), link(y1, i)));
                        }
                    }
                    // Coarse temporal link from t = -2 to t = 0.
                    if t != 0 {
                        let y1 = lat.fwd(y, 0);
                        pairs.push((link(y, 0), link(y1, 0)));
                    }
                }
            }
        }
    }
    Record {
        singles: Vec::new(),
        pairs,
    }
}

/// Slice record S: all spatial links on the slices t = 0 and t = 48.
fn build_slice_record() -> Record {
    let mut singles = Vec::new();
    for &t in &[0usize, HALF_T] {
        for sp in 0..SPATIAL_SITES {
            let s = t * SPATIAL_SITES + sp;
            for i in 1..4 {
                singles.push(link(s, i));
            }
        }
    }
    Record {
        singles,
        pairs: Vec::new(),
    }
}

// ---------------------------------------------------------------------------
// Conjugate gradients
// ---------------------------------------------------------------------------

struct SolveStat {
    kind: &'static str,
    label: String,
    iters: usize,
    recurrence_res: f64,
    true_res: f64,
    seconds: f64,
}

struct Solver {
    lat: Lattice,
    flux: Vec<f64>,
    r: Vec<f64>,
    p: Vec<f64>,
    ap: Vec<f64>,
    stats: Vec<SolveStat>,
    start: Instant,
    tol: f64,
}

impl Solver {
    fn new(lat: Lattice, tol: f64) -> Solver {
        Solver {
            tol,
            lat,
            flux: vec![0.0; NPLANES * NSITES],
            r: vec![0.0; NLINKS],
            p: vec![0.0; NLINKS],
            ap: vec![0.0; NLINKS],
            stats: Vec::new(),
            start: Instant::now(),
        }
    }

    fn q_times(&mut self, v: &[f64]) -> Vec<f64> {
        let mut out = vec![0.0; NLINKS];
        self.lat.apply_q(v, &mut out, &mut self.flux);
        out
    }

    /// Conjugate gradients from zero. With `rec = None` this is the full solve
    /// x = Q^+ b. With a record it solves (W^T Q W) y = W^T b and returns
    /// x = W y as a link vector; the iteration runs in link space with the
    /// orthogonal projector P = W W^T, which is the same iteration because W
    /// has orthonormal columns.
    fn solve(&mut self, rec: Option<&Record>, b: &[f64], label: &str) -> Vec<f64> {
        let t0 = Instant::now();
        let mut rhs = b.to_vec();
        if let Some(rc) = rec {
            rc.project(&mut rhs);
        }
        let bnorm2 = dot(&rhs, &rhs);
        let mut x = vec![0.0; NLINKS];
        let mut iters = 0usize;
        let mut rr = bnorm2;
        if bnorm2 > 0.0 {
            self.r.copy_from_slice(&rhs);
            self.p.copy_from_slice(&rhs);
            let tol2 = self.tol * self.tol * bnorm2;
            while rr > tol2 && iters < CG_MAX_ITERS {
                self.lat.apply_q(&self.p, &mut self.ap, &mut self.flux);
                if let Some(rc) = rec {
                    rc.project(&mut self.ap);
                }
                let pap = dot(&self.p, &self.ap);
                if !(pap > 0.0) {
                    break;
                }
                let alpha = rr / pap;
                for ((xi, ri), (pi, api)) in x
                    .iter_mut()
                    .zip(self.r.iter_mut())
                    .zip(self.p.iter().zip(self.ap.iter()))
                {
                    *xi += alpha * pi;
                    *ri -= alpha * api;
                }
                let rr_new = dot(&self.r, &self.r);
                let beta = rr_new / rr;
                for (pi, ri) in self.p.iter_mut().zip(self.r.iter()) {
                    *pi = ri + beta * *pi;
                }
                rr = rr_new;
                iters += 1;
            }
        }
        // True residual, recomputed from x.
        self.lat.apply_q(&x, &mut self.ap, &mut self.flux);
        if let Some(rc) = rec {
            rc.project(&mut self.ap);
        }
        let mut res2 = 0.0;
        for (bi, qi) in rhs.iter().zip(self.ap.iter()) {
            let d = bi - qi;
            res2 += d * d;
        }
        let (recurrence_res, true_res) = if bnorm2 > 0.0 {
            ((rr / bnorm2).sqrt(), (res2 / bnorm2).sqrt())
        } else {
            (0.0, 0.0)
        };
        let seconds = t0.elapsed().as_secs_f64();
        let kind = if rec.is_some() { "record" } else { "full" };
        eprintln!(
            "[{:8.1} s] solve {:3} {:6} {:<40} iters {:5} true_res {:.3e} ({:.1} s)",
            self.start.elapsed().as_secs_f64(),
            self.stats.len() + 1,
            kind,
            label,
            iters,
            true_res,
            seconds
        );
        self.stats.push(SolveStat {
            kind,
            label: label.to_string(),
            iters,
            recurrence_res,
            true_res,
            seconds,
        });
        x
    }
}

// ---------------------------------------------------------------------------
// Validation bookkeeping
// ---------------------------------------------------------------------------

struct Checks {
    pass: [usize; 5],
    fail: [usize; 5],
    /// Largest deviation seen (for V3: the smallest inequality margin).
    worst: [f64; 5],
}

impl Checks {
    fn new() -> Checks {
        Checks {
            pass: [0; 5],
            fail: [0; 5],
            worst: [0.0, 0.0, f64::INFINITY, 0.0, 0.0],
        }
    }

    /// Equality-type check: `dev` is the deviation compared with `tol`.
    fn equal(&mut self, v: usize, text: &str, dev: f64, tol: f64) {
        let ok = dev <= tol;
        if ok {
            self.pass[v - 1] += 1;
        } else {
            self.fail[v - 1] += 1;
        }
        if !(dev <= self.worst[v - 1]) {
            self.worst[v - 1] = dev;
        }
        println!(
            "{} V{}: {} (deviation {:.3e}, tolerance {:.1e})",
            if ok { "[pass]" } else { "[FAIL]" },
            v,
            text,
            dev,
            tol
        );
    }

    /// Inequality-type check (V3): `margin` must be at least `-slack`.
    fn at_least(&mut self, v: usize, text: &str, margin: f64, slack: f64) {
        let ok = margin >= -slack;
        if ok {
            self.pass[v - 1] += 1;
        } else {
            self.fail[v - 1] += 1;
        }
        if !(margin >= self.worst[v - 1]) {
            self.worst[v - 1] = margin;
        }
        println!(
            "{} V{}: {} (margin {:.3e}, allowed slack {:.1e})",
            if ok { "[pass]" } else { "[FAIL]" },
            v,
            text,
            margin,
            slack
        );
    }
}

// ---------------------------------------------------------------------------
// Derived tables
// ---------------------------------------------------------------------------

struct WordSummary {
    flux: &'static str,
    t: i64,
    rho: usize,
    word: &'static str,
    c: f64,
    rho_1: f64,
    max_abs_rho: f64,
    r_true: f64,
    b_star: Option<(f64, usize)>,
    b_star_ideal: Option<(f64, usize)>,
}

fn sci(x: f64) -> String {
    format!("{:>15.7e}", x)
}

fn opt_sci(x: Option<f64>) -> String {
    match x {
        Some(v) => sci(v),
        None => format!("{:>15}", "none"),
    }
}

/// A_n = sqrt((1/n) (1 + 2 sum_{j=1}^{n-1} (1 - j/n) rho_j)); `rho[j-1]` holds
/// rho_j, and rho_j = 0 beyond the end of the slice.
fn a_of_n(n: usize, rho: &[f64]) -> f64 {
    let nf = n as f64;
    let mut s = 0.0;
    for j in 1..n {
        if j - 1 < rho.len() {
            s += (1.0 - j as f64 / nf) * rho[j - 1];
        }
    }
    ((1.0 + 2.0 * s) / nf).sqrt()
}

/// b_n = 1 - 2 Delta_n^2 / (n - 1) when Delta_n = c - A_n > 0.
fn b_of_n(n: usize, c: f64, a_n: f64) -> Option<f64> {
    let delta = c - a_n;
    if delta > 0.0 {
        Some(1.0 - 2.0 * delta * delta / ((n - 1) as f64))
    } else {
        None
    }
}

/// Smallest b_n over n = 2..=n_top (first n on ties).
fn best_b(n_top: usize, c: f64, rho: &[f64]) -> Option<(f64, usize)> {
    let mut best: Option<(f64, usize)> = None;
    for n in 2..=n_top {
        if let Some(b) = b_of_n(n, c, a_of_n(n, rho)) {
            let better = match best {
                Some((bb, _)) => b < bb,
                None => true,
            };
            if better {
                best = Some((b, n));
            }
        }
    }
    best
}

#[allow(clippy::too_many_arguments)]
fn analyze_word(
    flux: &'static str,
    t: i64,
    rho_collar: usize,
    word: &'static str,
    title: &str,
    n0: f64,
    e0: f64,
    g: &[f64],
    cr_t: f64,
    n_max: usize,
) -> WordSummary {
    let c = (e0 / n0).sqrt();
    let rho: Vec<f64> = (1..n_max).map(|j| g[j] / g[0]).collect();
    let r_true = cr_t / n0;
    println!("  word {} ({})", word, title);
    println!(
        "    N0 = {}  E0 = {}  g(0) = {}  Cr(t) = {}",
        sci(n0),
        sci(e0),
        sci(g[0]),
        sci(cr_t)
    );
    println!("    c = sqrt(E0/N0) = {}   r_true = Cr(t)/Cr(0) = {}", sci(c), sci(r_true));
    println!("      j            g(j)           rho_j");
    for j in 1..n_max {
        println!("    {:3} {} {}", j, sci(g[j]), sci(rho[j - 1]));
    }
    println!("      n             A_n         Delta_n             b_n");
    for n in 2..=n_max {
        let a_n = a_of_n(n, &rho);
        let b_n = b_of_n(n, c, a_n);
        println!("    {:3} {} {} {}", n, sci(a_n), sci(c - a_n), opt_sci(b_n));
    }
    let b_star = best_b(n_max, c, &rho);
    let b_star_ideal = best_b(IDEAL_N_MAX, c, &rho);
    match b_star {
        Some((b, n)) => println!("    b_star = {} at n = {} (n = 2..{})", sci(b), n, n_max),
        None => println!("    b_star = none (n = 2..{})", n_max),
    }
    match b_star_ideal {
        Some((b, n)) => println!(
            "    b_star_ideal = {} at n = {} (rho_j = 0 for j >= {}, n = 2..{})",
            sci(b),
            n,
            n_max,
            IDEAL_N_MAX
        ),
        None => println!(
            "    b_star_ideal = none (rho_j = 0 for j >= {}, n = 2..{})",
            n_max, IDEAL_N_MAX
        ),
    }
    let mut max_abs_rho: f64 = 0.0;
    for r in &rho {
        if r.abs() > max_abs_rho {
            max_abs_rho = r.abs();
        }
    }
    WordSummary {
        flux,
        t,
        rho: rho_collar,
        word,
        c,
        rho_1: rho[0],
        max_abs_rho,
        r_true,
        b_star,
        b_star_ideal,
    }
}

// ---------------------------------------------------------------------------
// Random numbers (for the pure-gauge test only)
// ---------------------------------------------------------------------------

struct SplitMix64(u64);

impl SplitMix64 {
    fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    /// Uniform in [-1, 1).
    fn symmetric(&mut self) -> f64 {
        let u = (self.next_u64() >> 11) as f64 / (1u64 << 53) as f64;
        2.0 * u - 1.0
    }
}

// ---------------------------------------------------------------------------
// Main
// ---------------------------------------------------------------------------

/// Cached quantities of the probe a for one collar (they do not depend on t).
struct ProbeA {
    x_a: Vec<f64>,
    m_a: Vec<f64>,
    zm_a: Vec<f64>,
}

fn main() {
    let start = Instant::now();
    let tol = match std::env::args().nth(1) {
        Some(text) => text
            .parse::<f64>()
            .expect("the optional argument is the conjugate-gradient tolerance"),
        None => CG_TOL,
    };
    assert!(tol > 0.0 && tol < 1.0, "the tolerance must lie in (0, 1)");
    let mut solver = Solver::new(Lattice::new(), tol);
    let mut checks = Checks::new();
    let mut summaries: Vec<WordSummary> = Vec::new();
    let mut x1_count = 0usize;
    let mut x1_fail = 0usize;
    let mut x1_worst_abs: f64 = 0.0;
    let mut x1_worst_rel: f64 = 0.0;

    println!("YM-FFFO probe overlap (free field)");
    println!(
        "lattice ({}, {}, {}, {}), periodic; direction 0 is time; H = {}",
        NT, NS, NS, NS, HALF_T
    );
    println!(
        "sites {}  links {}  plaquettes {}",
        NSITES,
        NLINKS,
        NPLANES * NSITES
    );
    println!(
        "CG: from zero, relative residual {:.1e}, at most {} iterations",
        tol, CG_MAX_ITERS
    );
    if tol != CG_TOL {
        println!(
            "NOTE: tolerance overridden on the command line; the registered value is {:.1e}",
            CG_TOL
        );
    }
    println!("probe position s0 = {}; block side {}", S0, BLOCK);
    println!();

    // --- Reflection identities -------------------------------------------
    println!("REFLECTION IDENTITIES");
    {
        let lhs = theta(&phi(&solver.lat, Flux::B, 1));
        let rhs = phi(&solver.lat, Flux::B, -1);
        let d = max_abs_diff(&lhs, &rhs, 1.0);
        println!(
            "{} Theta phiB(1) = phiB(-1) as vectors (max abs difference {:.3e})",
            if d == 0.0 { "[pass]" } else { "[FAIL]" },
            d
        );
        let lhs = theta(&phi(&solver.lat, Flux::E, 1));
        let rhs = phi(&solver.lat, Flux::E, -2);
        let d = max_abs_diff(&lhs, &rhs, -1.0);
        println!(
            "{} Theta phiE(1) = -phiE(-2) as vectors (max abs difference {:.3e})",
            if d == 0.0 { "[pass]" } else { "[FAIL]" },
            d
        );
    }
    println!();

    // --- Records -----------------------------------------------------------
    println!("RECORDS");
    let collars: Vec<Record> = (0..3).map(|rho| build_collar(&solver.lat, rho)).collect();
    for (rho, collar) in collars.iter().enumerate() {
        println!(
            "collar C_{}: {} pairs ({} fine links); links distinct: {}",
            rho,
            collar.pairs.len(),
            2 * collar.pairs.len(),
            if collar.is_disjoint() { "yes" } else { "NO" }
        );
    }
    let slice_record = build_slice_record();
    println!(
        "slice record S: {} frozen single links (spatial links on t = 0 and t = {})",
        slice_record.singles.len(),
        HALF_T
    );
    println!();

    // --- V4, first part: Q annihilates pure-gauge vectors -------------------
    println!("PURE-GAUGE TEST");
    let mut rng = SplitMix64(0x5EED_F00D_2026_1217);
    let theta_field: Vec<f64> = (0..NSITES).map(|_| rng.symmetric()).collect();
    let theta_max = max_abs(&theta_field);
    let mut gauge = vec![0.0; NLINKS];
    for s in 0..NSITES {
        for mu in 0..4 {
            gauge[link(s, mu)] = theta_field[solver.lat.fwd(s, mu)] - theta_field[s];
        }
    }
    {
        let qg = solver.q_times(&gauge);
        let dev = max_abs(&qg) / theta_max;
        println!(
            "max |theta| = {:.6e}; max |gauge vector| = {:.6e}; max |Q gauge| = {:.3e}",
            theta_max,
            max_abs(&gauge),
            max_abs(&qg)
        );
        checks.equal(4, "max |Q gauge| / max |theta|", dev, 1e-9);
    }
    println!();

    let fluxes = [Flux::B, Flux::E];
    let times: [(i64, usize); 3] = [(4, 10), (8, 6), (10, 5)];

    for &flux in &fluxes {
        let fname = flux.name();
        println!("================================================================");
        println!("BASE FLUX {}", fname);
        println!("================================================================");
        let a = phi(&solver.lat, flux, S0);
        let z_a = solver.solve(None, &a, &format!("{} z_a", fname));
        let var_a = dot(&a, &z_a);
        let theta_a = theta(&a);
        println!("Var(a) = a . z_a = {}", sci(var_a));

        // V1: the slice record explains exactly C_aa(0).
        {
            let x_s = solver.solve(Some(&slice_record), &a, &format!("{} slice record a", fname));
            let explained = var_a - dot(&a, &x_s);
            let c_aa0 = dot(&theta_a, &z_a);
            println!(
                "slice record: a . x_S = {}  Var(a) - a . x_S = {}  C_aa(0) = {}",
                sci(dot(&a, &x_s)),
                sci(explained),
                sci(c_aa0)
            );
            checks.equal(
                1,
                &format!("{}: Var(a) - a . x_S = C_aa(0)", fname),
                (explained - c_aa0).abs() / var_a,
                1e-8,
            );
        }
        println!();

        let mut cache: Vec<Option<ProbeA>> = vec![None, None, None];

        for &(t, n_max) in &times {
            println!("----------------------------------------------------------------");
            println!(
                "CASE flux = {}  t = {}  n_max = {}  (a = {}({}), b = {}({}))",
                fname,
                t,
                n_max,
                fname,
                S0,
                fname,
                S0 + t
            );
            println!("----------------------------------------------------------------");
            let b = tau(&a, t);
            {
                let direct = phi(&solver.lat, flux, S0 + t);
                let d = max_abs_diff(&b, &direct, 1.0);
                println!(
                    "tau_t a = {}({}) as vectors: max abs difference {:.3e}",
                    fname,
                    S0 + t,
                    d
                );
            }
            let z_b = tau(&z_a, t);
            let theta_b = theta(&b);
            let var_b = dot(&b, &z_b);
            println!("Var(b) = b . z_b = {}", sci(var_b));

            // C_xy(r) = (Theta x) . tau_r z_y.
            let shifts = [0i64, t, 2 * t];
            let mut c_aa = [0.0; 3];
            let mut c_ab = [0.0; 3];
            let mut c_ba = [0.0; 3];
            let mut c_bb = [0.0; 3];
            println!("      r         C_aa(r)         C_ab(r)         C_ba(r)         C_bb(r)");
            for (k, &r) in shifts.iter().enumerate() {
                let tz_a = tau(&z_a, r);
                let tz_b = tau(&z_b, r);
                c_aa[k] = dot(&theta_a, &tz_a);
                c_ab[k] = dot(&theta_a, &tz_b);
                c_ba[k] = dot(&theta_b, &tz_a);
                c_bb[k] = dot(&theta_b, &tz_b);
                println!(
                    "    {:3} {} {} {} {}",
                    r,
                    sci(c_aa[k]),
                    sci(c_ab[k]),
                    sci(c_ba[k]),
                    sci(c_bb[k])
                );
            }
            checks.at_least(
                3,
                &format!("{} t={}: C_aa(0) >= C_aa(t)", fname, t),
                (c_aa[0] - c_aa[1]) / var_a,
                0.0,
            );
            checks.at_least(
                3,
                &format!("{} t={}: C_aa(t) >= C_aa(2t)", fname, t),
                (c_aa[1] - c_aa[2]) / var_a,
                0.0,
            );
            checks.at_least(
                3,
                &format!("{} t={}: C_aa(2t) >= -1e-12", fname, t),
                c_aa[2] / var_a,
                1e-12,
            );
            checks.equal(
                5,
                &format!("{} t={}: C_ab(0) = C_ba(0)", fname, t),
                (c_ab[0] - c_ba[0]).abs() / var_a,
                1e-8,
            );
            // With z_b = tau_t z_a the two sides above are the same sum of the
            // same numbers. Repeat the comparison with z_b from its own solve.
            {
                let z_b_own = solver.solve(None, &b, &format!("{} t={} z_b (own solve)", fname, t));
                let c_ab0_own = dot(&theta_a, &z_b_own);
                println!(
                    "own solve for b: (Theta a) . z_b = {}  b . z_b = {}  max |z_b - tau_t z_a| = {:.3e}",
                    sci(c_ab0_own),
                    sci(dot(&b, &z_b_own)),
                    max_abs_diff(&z_b_own, &z_b, 1.0)
                );
                checks.equal(
                    5,
                    &format!("{} t={}: C_ab(0) from the own solve for b = C_ba(0)", fname, t),
                    (c_ab0_own - c_ba[0]).abs() / var_a,
                    1e-8,
                );
            }
            println!();

            for rho in 0..3 {
                let collar = &collars[rho];
                println!(
                    "---- flux = {}  t = {}  rho = {}  ({} pairs) ----",
                    fname,
                    t,
                    rho,
                    collar.pairs.len()
                );
                if cache[rho].is_none() {
                    let x_a = solver.solve(Some(collar), &a, &format!("{} rho={} x_a", fname, rho));
                    let qx = solver.q_times(&x_a);
                    let m_a: Vec<f64> = a.iter().zip(qx.iter()).map(|(u, v)| u - v).collect();
                    let zm_a = solver.solve(None, &m_a, &format!("{} rho={} zm_a", fname, rho));
                    cache[rho] = Some(ProbeA { x_a, m_a, zm_a });
                } else {
                    println!("(x_a, m_a, zm_a do not depend on t; reused from the first t)");
                }
                let probe_a = cache[rho].as_ref().unwrap();
                let x_a = &probe_a.x_a;
                let m_a = &probe_a.m_a;
                let zm_a = &probe_a.zm_a;

                let x_b = solver.solve(
                    Some(collar),
                    &b,
                    &format!("{} t={} rho={} x_b", fname, t, rho),
                );
                let qx = solver.q_times(&x_b);
                let m_b: Vec<f64> = b.iter().zip(qx.iter()).map(|(u, v)| u - v).collect();
                let zm_b = solver.solve(None, &m_b, &format!("{} t={} rho={} zm_b", fname, t, rho));

                // Regression functionals live on the frozen directions only.
                {
                    let mut pm_a = m_a.clone();
                    collar.project(&mut pm_a);
                    let mut pm_b = m_b.clone();
                    collar.project(&mut pm_b);
                    println!(
                        "|m_a|_2 = {}  max |W W^T m_a| = {:.3e}   |m_b|_2 = {}  max |W W^T m_b| = {:.3e}",
                        sci(dot(m_a, m_a).sqrt()),
                        max_abs(&pm_a),
                        sci(dot(&m_b, &m_b).sqrt()),
                        max_abs(&pm_b)
                    );
                }

                // Explained (co)variances.
                let a_xa = dot(&a, x_a);
                let b_xb = dot(&b, &x_b);
                let a_xb = dot(&a, &x_b);
                let b_xa = dot(&b, x_a);
                let v_a = var_a - a_xa;
                let v_b = var_b - b_xb;
                let cov_ab = dot(&a, &z_b) - a_xb;
                let cov_ab_alt = dot(&b, &z_a) - b_xa;
                println!(
                    "a . x_a = {}  b . x_b = {}  a . x_b = {}  b . x_a = {}",
                    sci(a_xa),
                    sci(b_xb),
                    sci(a_xb),
                    sci(b_xa)
                );
                println!(
                    "v_a = {}  v_b = {}  c_ab = {}  c_ab (from b.z_a - b.x_a) = {}",
                    sci(v_a),
                    sci(v_b),
                    sci(cov_ab),
                    sci(cov_ab_alt)
                );

                // gamma_xy(j) = m_x . tau_{-j t} zm_y.
                let mut g_aa = vec![0.0; n_max];
                let mut g_ab = vec![0.0; n_max];
                let mut g_ba = vec![0.0; n_max];
                let mut g_bb = vec![0.0; n_max];
                // Extra cross-check X1 (not part of V1 to V5): since
                // m_y = Q (z_y - x_y), the same numbers follow without the zm
                // solves as gamma_xy(j) = m_x . tau_{-j t} (z_y - x_y).
                let d_a: Vec<f64> = z_a.iter().zip(x_a.iter()).map(|(u, v)| u - v).collect();
                let d_b: Vec<f64> = z_b.iter().zip(x_b.iter()).map(|(u, v)| u - v).collect();
                let mut x1_abs = [0.0f64; 4];
                let mut x1_rel = [0.0f64; 4];
                println!("      j     gamma_aa(j)     gamma_ab(j)     gamma_ba(j)     gamma_bb(j)");
                for j in 0..n_max {
                    let shift = -(j as i64) * t;
                    let tzm_a = tau(zm_a, shift);
                    let tzm_b = tau(&zm_b, shift);
                    g_aa[j] = dot(m_a, &tzm_a);
                    g_ab[j] = dot(m_a, &tzm_b);
                    g_ba[j] = dot(&m_b, &tzm_a);
                    g_bb[j] = dot(&m_b, &tzm_b);
                    println!(
                        "    {:3} {} {} {} {}",
                        j,
                        sci(g_aa[j]),
                        sci(g_ab[j]),
                        sci(g_ba[j]),
                        sci(g_bb[j])
                    );
                    let td_a = tau(&d_a, shift);
                    let td_b = tau(&d_b, shift);
                    let alt = [
                        dot(m_a, &td_a),
                        dot(m_a, &td_b),
                        dot(&m_b, &td_a),
                        dot(&m_b, &td_b),
                    ];
                    let main = [g_aa[j], g_ab[j], g_ba[j], g_bb[j]];
                    for k in 0..4 {
                        let diff = (alt[k] - main[k]).abs();
                        x1_abs[k] = x1_abs[k].max(diff / var_a);
                        if main[k] != 0.0 {
                            x1_rel[k] = x1_rel[k].max(diff / main[k].abs());
                        }
                    }
                }
                {
                    let worst_abs = x1_abs.iter().cloned().fold(0.0, f64::max);
                    let worst_rel = x1_rel.iter().cloned().fold(0.0, f64::max);
                    println!(
                        "{} X1: {} t={} rho={}: gamma_xy(j) = m_x . tau_(-jt) (z_y - x_y), all j; max |difference| / Var(a): aa {:.3e} ab {:.3e} ba {:.3e} bb {:.3e}; max |difference / gamma|: aa {:.3e} ab {:.3e} ba {:.3e} bb {:.3e} (tolerance 1.0e-8 on the first four)",
                        if worst_abs <= 1e-8 { "[pass]" } else { "[FAIL]" },
                        fname,
                        t,
                        rho,
                        x1_abs[0],
                        x1_abs[1],
                        x1_abs[2],
                        x1_abs[3],
                        x1_rel[0],
                        x1_rel[1],
                        x1_rel[2],
                        x1_rel[3]
                    );
                    x1_count += 1;
                    if !(worst_abs <= 1e-8) {
                        x1_fail += 1;
                    }
                    x1_worst_abs = x1_worst_abs.max(worst_abs);
                    x1_worst_rel = x1_worst_rel.max(worst_rel);
                }

                let tag = format!("{} t={} rho={}", fname, t, rho);
                checks.equal(
                    2,
                    &format!("{}: gamma_aa(0) = v_a", tag),
                    (g_aa[0] - v_a).abs() / var_a,
                    1e-8,
                );
                checks.equal(
                    2,
                    &format!("{}: gamma_bb(0) = v_b", tag),
                    (g_bb[0] - v_b).abs() / var_a,
                    1e-8,
                );
                checks.equal(
                    2,
                    &format!("{}: gamma_ab(0) = c_ab", tag),
                    (g_ab[0] - cov_ab).abs() / var_a,
                    1e-8,
                );
                checks.equal(
                    2,
                    &format!("{}: c_ab = b.z_a - b.x_a", tag),
                    (cov_ab - cov_ab_alt).abs() / var_a,
                    1e-8,
                );
                checks.at_least(3, &format!("{}: v_a >= 0", tag), v_a / var_a, 0.0);
                checks.at_least(
                    3,
                    &format!("{}: v_a <= C_aa(0) (1 + 1e-8)", tag),
                    (c_aa[0] * (1.0 + 1e-8) - v_a) / var_a,
                    0.0,
                );

                // V4, second part: orthogonality to the pure-gauge vector.
                if t == times[0].0 && rho == 2 {
                    let scale = 1e-9 * theta_max;
                    let items: [(&str, &[f64]); 4] =
                        [("a", &a), ("b", &b), ("m_a", m_a), ("m_b", &m_b)];
                    for (name, vec) in items.iter() {
                        let d = dot(&gauge, vec).abs();
                        checks.equal(
                            4,
                            &format!("{}: |gauge . {}| / max |theta|", tag, name),
                            d / theta_max,
                            scale / theta_max,
                        );
                    }
                }

                // Derived tables.
                let sq = |x: f64| x * x;
                let mut rows: Vec<WordSummary> = Vec::new();
                rows.push(analyze_word(
                    fname,
                    t,
                    rho,
                    "W1",
                    "first order, a",
                    c_aa[0],
                    v_a,
                    &g_aa,
                    c_aa[1],
                    n_max,
                ));
                let g2: Vec<f64> = (0..n_max)
                    .map(|j| g_aa[j] - g_ab[j] - g_ba[j] + g_bb[j])
                    .collect();
                rows.push(analyze_word(
                    fname,
                    t,
                    rho,
                    "W2",
                    "first order, a - b",
                    c_aa[0] - c_ab[0] - c_ba[0] + c_bb[0],
                    v_a - 2.0 * cov_ab + v_b,
                    &g2,
                    c_aa[1] - c_ab[1] - c_ba[1] + c_bb[1],
                    n_max,
                ));
                let g3: Vec<f64> = (0..n_max).map(|j| 2.0 * sq(g_aa[j])).collect();
                rows.push(analyze_word(
                    fname,
                    t,
                    rho,
                    "W3",
                    "second order, a^2",
                    2.0 * sq(c_aa[0]),
                    2.0 * sq(v_a),
                    &g3,
                    2.0 * sq(c_aa[1]),
                    n_max,
                ));
                let g4: Vec<f64> = (0..n_max)
                    .map(|j| 2.0 * (sq(g_aa[j]) + sq(g_bb[j]) - sq(g_ab[j]) - sq(g_ba[j])))
                    .collect();
                rows.push(analyze_word(
                    fname,
                    t,
                    rho,
                    "W4",
                    "second order, a^2 - b^2",
                    2.0 * (sq(c_aa[0]) - sq(c_ab[0]) - sq(c_ba[0]) + sq(c_bb[0])),
                    2.0 * (sq(v_a) + sq(v_b) - 2.0 * sq(cov_ab)),
                    &g4,
                    2.0 * (sq(c_aa[1]) - sq(c_ab[1]) - sq(c_ba[1]) + sq(c_bb[1])),
                    n_max,
                ));
                summaries.extend(rows);
                println!();
            }
        }
    }

    // --- Summary table -----------------------------------------------------
    println!("================================================================");
    println!("SUMMARY TABLE");
    println!("================================================================");
    println!(
        "flux    t rho word               c           rho_1     max|rho_j|          r_true          b_star  n     b_star_ideal   n"
    );
    for row in &summaries {
        let (bs, bn) = match row.b_star {
            Some((b, n)) => (sci(b), format!("{:3}", n)),
            None => (format!("{:>15}", "none"), format!("{:>3}", "-")),
        };
        let (is, inn) = match row.b_star_ideal {
            Some((b, n)) => (sci(b), format!("{:3}", n)),
            None => (format!("{:>15}", "none"), format!("{:>3}", "-")),
        };
        println!(
            "{:4} {:4} {:3} {:4} {} {} {} {} {} {} {} {}",
            row.flux,
            row.t,
            row.rho,
            row.word,
            sci(row.c),
            sci(row.rho_1),
            sci(row.max_abs_rho),
            sci(row.r_true),
            bs,
            bn,
            is,
            inn
        );
    }
    println!();

    // --- Validation summary --------------------------------------------------
    println!("VALIDATION SUMMARY");
    let descriptions = [
        "largest deviation relative to Var(a)",
        "largest deviation relative to Var(a)",
        "smallest inequality margin relative to Var(a)",
        "largest value relative to max |theta|",
        "largest deviation relative to Var(a)",
    ];
    for v in 0..5 {
        println!(
            "V{}: {} passed, {} failed; {} = {:.3e}  => {}",
            v + 1,
            checks.pass[v],
            checks.fail[v],
            descriptions[v],
            checks.worst[v],
            if checks.fail[v] == 0 { "[pass]" } else { "[FAIL]" }
        );
    }
    println!(
        "X1 (extra, gamma without the zm solves): {} passed, {} failed; largest |difference| / Var(a) = {:.3e}; largest |difference / gamma| = {:.3e}  => {}",
        x1_count - x1_fail,
        x1_fail,
        x1_worst_abs,
        x1_worst_rel,
        if x1_fail == 0 { "[pass]" } else { "[FAIL]" }
    );
    println!();

    // --- Solver statistics -------------------------------------------------
    println!("CG SOLVES");
    println!("  #   kind   iters  recurrence_res       true_res  seconds  label");
    let mut worst_res: f64 = 0.0;
    let mut min_iters = usize::MAX;
    let mut max_iters = 0usize;
    let mut total_iters = 0usize;
    let mut above: Vec<usize> = Vec::new();
    for (k, st) in solver.stats.iter().enumerate() {
        println!(
            "{:3} {:>6} {:7} {:15.3e} {:14.3e} {:8.1}  {}",
            k + 1,
            st.kind,
            st.iters,
            st.recurrence_res,
            st.true_res,
            st.seconds,
            st.label
        );
        if !(st.true_res <= worst_res) {
            worst_res = st.true_res;
        }
        if !(st.true_res <= CG_REPORT_LEVEL) {
            above.push(k + 1);
        }
        min_iters = min_iters.min(st.iters);
        max_iters = max_iters.max(st.iters);
        total_iters += st.iters;
    }
    println!(
        "solves: {}; iterations: min {}, max {}, total {}",
        solver.stats.len(),
        min_iters,
        max_iters,
        total_iters
    );
    println!("largest true relative residual: {:.3e}", worst_res);
    if above.is_empty() {
        println!("solves with true relative residual above {:.1e}: none", CG_REPORT_LEVEL);
    } else {
        println!(
            "solves with true relative residual above {:.1e}: {:?}",
            CG_REPORT_LEVEL, above
        );
    }
    let hit_cap = solver
        .stats
        .iter()
        .filter(|st| st.iters >= CG_MAX_ITERS)
        .count();
    println!("solves that reached the iteration cap: {}", hit_cap);
    println!();
    println!("run time: {:.1} s", start.elapsed().as_secs_f64());
}
