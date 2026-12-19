//! Independent second reducer for YM-N26.
//!
//! Spectral estimate of the seed cost kappa on the L^3 x T torus, L = 2n, T = 2L,
//! plus the crossover and the regulator check. The procedure is YM-N25 registration
//! section 5 with L = 2n, as operationalized in BRIEF-second-reducer.md.
//! This file does not share code with the producer reducer.
//!
//!   reduce_independent <n> <groups per stream> <file>[:<file>...] [<t* list> [<G3 lower bound>]]
//!   reduce_independent crossover <line> <x:kappa:sigma> ...
//!   reduce_independent regulator <kappa:sigma> <kappa:sigma> ...
//!
//! With three arguments the t* list is 2,3 and the G3 bound is 0.0019, which is the
//! YM-N25 behavior. `selfcheck` and `synth` are local checks. They are not part of
//! the production CLI.

use std::collections::{BTreeMap, HashMap};
use std::f64::consts::PI;
use std::fs::File;
use std::io::{BufRead, BufReader, Write};

const LEVELS: usize = 4;
const N_PAIRS: usize = LEVELS * (LEVELS + 1) / 2; // 10
const STRING_CUTOFF: usize = 60;
const G2_MIN_T: usize = 1;
const N22_FLOOR: f64 = 0.0019;
const DEFAULT_T_STARS: [usize; 2] = [2, 3];
const ONE_LEVEL: [f64; 4] = [0.0, 0.0, 0.0, 1.0];

#[derive(Clone, Copy, PartialEq, Eq)]
enum Model {
    M0,
    Ma,
    Mb,
}

impl Model {
    fn name(self) -> &'static str {
        match self {
            Model::M0 => "M0",
            Model::Ma => "MA",
            Model::Mb => "MB",
        }
    }
}

#[derive(Clone, Copy)]
struct Acc {
    g1: f64,
    g2: f64,
    ell1: f64,
    ell2: f64,
}

impl Acc {
    fn zero() -> Self {
        Acc { g1: 0.0, g2: 0.0, ell1: 0.0, ell2: 0.0 }
    }
}

struct Parts {
    measured_g: Acc,
    measured_p: Acc,
    measured_e: Acc,
    t2: Acc,
    moving: Acc,
    star: Acc,
    pseudo: Acc,
    heavier: Acc,
    strings: Acc,
    two_flux: Acc,
    three_flux: Acc,
    total: Acc,
}

impl Parts {
    fn new() -> Self {
        Parts {
            measured_g: Acc::zero(),
            measured_p: Acc::zero(),
            measured_e: Acc::zero(),
            t2: Acc::zero(),
            moving: Acc::zero(),
            star: Acc::zero(),
            pseudo: Acc::zero(),
            heavier: Acc::zero(),
            strings: Acc::zero(),
            two_flux: Acc::zero(),
            three_flux: Acc::zero(),
            total: Acc::zero(),
        }
    }

    fn slot_mut(&mut self, which: usize) -> &mut Acc {
        match which {
            0 => &mut self.measured_g,
            1 => &mut self.measured_p,
            2 => &mut self.measured_e,
            3 => &mut self.t2,
            4 => &mut self.moving,
            5 => &mut self.star,
            6 => &mut self.pseudo,
            7 => &mut self.heavier,
            8 => &mut self.strings,
            9 => &mut self.two_flux,
            _ => &mut self.three_flux,
        }
    }
}

fn add_level(parts: &mut Parts, which: usize, energy: f64, mult: f64, tau: f64) {
    let x1 = (-tau * energy).exp();
    let x2 = (-2.0 * tau * energy).exp();
    fn bump(a: &mut Acc, mult: f64, x1: f64, x2: f64) {
        a.g1 += mult * x1;
        a.g2 += mult * x2;
        if !(x1 < 1.0) || !(x2 < 1.0) || !a.ell1.is_finite() || !a.ell2.is_finite() {
            a.ell1 = f64::NAN;
            a.ell2 = f64::NAN;
            return;
        }
        // -m ln(1 - e^{-tau E}) = -m ln_1p(-x)
        a.ell1 += -mult * (-x1).ln_1p();
        a.ell2 += -mult * (-x2).ln_1p();
    }
    bump(&mut parts.total, mult, x1, x2);
    bump(parts.slot_mut(which), mult, x1, x2);
}

fn kappa_of(model: Model, total: &Acc) -> f64 {
    if model == Model::M0 {
        2.0 * (1.0 + total.g1).ln() - (1.0 + total.g2).ln()
    } else {
        2.0 * total.ell1 - total.ell2
    }
}

fn fmt_num(x: f64) -> String {
    if x.is_nan() {
        "nan".to_string()
    } else if x.is_infinite() {
        if x.is_sign_positive() { "inf".to_string() } else { "-inf".to_string() }
    } else {
        format!("{:.16e}", x)
    }
}

fn jackknife_sigma(xs: &[f64]) -> f64 {
    let n = xs.len();
    if n == 0 || xs.iter().any(|x| !x.is_finite()) {
        return f64::NAN;
    }
    let nf = n as f64;
    let mean = xs.iter().sum::<f64>() / nf;
    let mut s = 0.0;
    for &x in xs {
        let d = x - mean;
        s += d * d;
    }
    ((nf - 1.0) / nf * s).sqrt()
}

fn smaller(a: f64, b: f64) -> f64 {
    if a.is_nan() || b.is_nan() { f64::NAN } else { a.min(b) }
}

/// p2(N), the number of two-color partitions of N, through `max_n` inclusive.
/// Coefficient of x^N in product_k (1 - x^k)^{-2}.
fn two_color_partitions(max_n: usize) -> Vec<f64> {
    let mut p = vec![0u64; max_n + 1];
    p[0] = 1;
    for part in 1..=max_n {
        for n in part..=max_n {
            p[n] += p[n - part];
        }
    }
    let mut p2 = vec![0.0; max_n + 1];
    for n in 0..=max_n {
        let mut s: u128 = 0;
        for i in 0..=n {
            s += p[i] as u128 * p[n - i] as u128;
        }
        p2[n] = s as f64;
    }
    p2
}

/// Classes of the writer: sorted folded momentum, in the order k = 0..L^dims - 1 is first seen.
fn enumerate_classes(l: usize, dims: usize) -> (Vec<Vec<usize>>, Vec<usize>) {
    let n = l.pow(dims as u32);
    let mut keys: Vec<Vec<usize>> = Vec::new();
    let mut mult: Vec<usize> = Vec::new();
    for k in 0..n {
        let mut key: Vec<usize> = (0..dims)
            .map(|a| {
                let c = (k / l.pow(a as u32)) % l;
                c.min(l - c)
            })
            .collect();
        key.sort_unstable();
        match keys.iter().position(|x| *x == key) {
            Some(c) => mult[c] += 1,
            None => {
                keys.push(key);
                mult.push(1);
            }
        }
    }
    (keys, mult)
}

fn p_hat_sq(key: &[usize], l: usize) -> f64 {
    let lf = l as f64;
    let mut s = 0.0;
    for &k in key {
        let folded = k.min(l - k) as f64;
        let p = 2.0 * PI * folded / lf;
        s += p * p;
    }
    s
}

fn e_cont(rest: f64, key: &[usize], l: usize) -> f64 {
    (rest * rest + p_hat_sq(key, l)).sqrt()
}

/// 4 sinh^2(E/2) = 4 sinh^2(rest/2) + sum_a 4 sin^2(pi k_a / L).
fn e_lat(rest: f64, key: &[usize], l: usize) -> f64 {
    let mut acc = 4.0 * (rest / 2.0).sinh().powi(2);
    let lf = l as f64;
    for &k in key {
        let s = (PI * k as f64 / lf).sin();
        acc += 4.0 * s * s;
    }
    if !(acc >= 0.0) {
        return f64::NAN;
    }
    2.0 * (acc.sqrt() / 2.0).asinh()
}

/// (L sigma)^2 - (2 pi / 3) sigma = E_T^2, positive root.
fn tension(e_t: f64, l: usize) -> f64 {
    let c = 2.0 * PI / 3.0;
    let l2 = (l as f64) * (l as f64);
    let disc = c * c + 4.0 * l2 * e_t * e_t;
    (c + disc.sqrt()) / (2.0 * l2)
}

fn tower(model: Model, rest: f64, key: &[usize], e_c: Option<f64>, anchor: f64, l: usize) -> f64 {
    if model == Model::Mb {
        e_lat(rest, key, l)
    } else if let Some(ec) = e_c {
        let delta = (ec * ec - anchor * anchor).max(0.0);
        (rest * rest + delta).sqrt()
    } else {
        e_cont(rest, key, l)
    }
}

struct ChannelOut {
    kind: &'static str,
    class_index: usize,
    /// Full-sample effective mass at t = 0 .. tmax-1.
    et_full: Vec<Option<f64>>,
    /// Parallel to the invocation's t* list. Index 0 is the primary t*.
    tprime: Vec<Option<usize>>,
    energy_full: Vec<f64>,
    sigma: Vec<f64>,
    energy_jack: Vec<Vec<f64>>,
}

fn sample_energy(ch: &ChannelOut, t_idx: usize, sample: usize) -> Option<f64> {
    if ch.tprime[t_idx].is_none() {
        return None;
    }
    if sample == 0 {
        Some(ch.energy_full[t_idx])
    } else {
        Some(ch.energy_jack[t_idx][sample - 1])
    }
}

fn fell_back(ch: &ChannelOut, t_idx: usize, tstar: usize) -> bool {
    match ch.tprime[t_idx] {
        Some(tp) => tp < tstar,
        None => false,
    }
}

struct FitView<'a> {
    g_keys: &'a [Vec<usize>],
    g_mult: &'a [usize],
    g_fit: &'a [ChannelOut],
    p_keys: &'a [Vec<usize>],
    p_mult: &'a [usize],
    p_fit: &'a [ChannelOut],
    t_idx: usize,
    tstar: usize,
    sample: usize,
    m0: f64,
    e_t: f64,
    /// Some only when the E++ channel has t' >= 1.
    m_e: Option<f64>,
}

fn contribute(view: &FitView, model: Model, l: usize, tau: f64, p2: &[f64]) -> (f64, Parts) {
    let mut parts = Parts::new();
    let m0 = view.m0;
    let e_anchor = view.e_t;

    for c in 0..view.g_fit.len() {
        let mult = view.g_mult[c] as f64;
        let key = &view.g_keys[c];
        match sample_energy(&view.g_fit[c], view.t_idx, view.sample) {
            Some(e) => {
                let e_use = if model == Model::Mb && fell_back(&view.g_fit[c], view.t_idx, view.tstar) {
                    smaller(e, e_lat(m0, key, l))
                } else {
                    e
                };
                add_level(&mut parts, 0, e_use, mult, tau);
            }
            None => {
                if model == Model::Mb {
                    add_level(&mut parts, 0, e_lat(m0, key, l), mult, tau);
                }
            }
        }
    }
    for c in 0..view.p_fit.len() {
        let mult = 3.0 * view.p_mult[c] as f64;
        let key = &view.p_keys[c];
        match sample_energy(&view.p_fit[c], view.t_idx, view.sample) {
            Some(e) => {
                let e_use = if model == Model::Mb && fell_back(&view.p_fit[c], view.t_idx, view.tstar) {
                    smaller(e, e_lat(e_anchor, key, l))
                } else {
                    e
                };
                add_level(&mut parts, 1, e_use, mult, tau);
            }
            None => {
                if model == Model::Mb {
                    add_level(&mut parts, 1, e_lat(e_anchor, key, l), mult, tau);
                }
            }
        }
    }
    if let Some(me) = view.m_e {
        add_level(&mut parts, 2, me, 2.0, tau);
    }
    if model == Model::M0 {
        return (kappa_of(model, &parts.total), parts);
    }

    let m_e = match view.m_e {
        Some(me) => me,
        None => {
            if model == Model::Mb { 1.35 * m0 } else { 1.45 * m0 }
        }
    };
    if view.m_e.is_some() {
        add_level(&mut parts, 3, m_e, 3.0, tau);
    } else {
        add_level(&mut parts, 3, m_e, 5.0, tau);
    }

    let (r_star, r_ps) = if model == Model::Mb { (0.95, 0.95) } else { (1.05, 1.10) };
    for c in 0..view.g_fit.len() {
        let key = &view.g_keys[c];
        let mult = view.g_mult[c] as f64;
        let e_c = sample_energy(&view.g_fit[c], view.t_idx, view.sample);
        if c != 0 {
            let e = tower(model, m_e, key, e_c, m0, l);
            add_level(&mut parts, 4, e, 5.0 * mult, tau);
        }
        add_level(&mut parts, 5, tower(model, r_star * m_e, key, e_c, m0, l), mult, tau);
        add_level(&mut parts, 6, tower(model, r_ps * m_e, key, e_c, m0, l), mult, tau);
        if model == Model::Mb {
            add_level(&mut parts, 7, tower(model, 1.25 * m_e, key, e_c, m0, l), 8.0 * mult, tau);
        }
    }

    let sigma = tension(e_anchor, l);
    let c_luescher = 2.0 * PI / 3.0;
    for c in 0..view.p_fit.len() {
        let key = &view.p_keys[c];
        let mult = view.p_mult[c] as f64;
        let e_c = sample_energy(&view.p_fit[c], view.t_idx, view.sample);
        for n in 0..=STRING_CUTOFF {
            for np in 0..=(STRING_CUTOFF - n) {
                if n == 0 && np == 0 {
                    continue;
                }
                let nn = (n + np) as f64;
                let dn = n as f64 - np as f64;
                let rest2 = e_anchor * e_anchor
                    + 4.0 * PI * sigma * nn
                    + (2.0 * PI * dn / (l as f64)).powi(2);
                let mut rest = rest2.sqrt();
                if model == Model::Mb {
                    rest = smaller(rest, e_anchor + 2.0 * PI * nn / (l as f64));
                }
                let e = tower(model, rest, key, e_c, e_anchor, l);
                let m = 3.0 * mult * p2[n] * p2[np];
                add_level(&mut parts, 8, e, m, tau);
            }
        }
    }

    let lsig2 = (l as f64 * sigma).powi(2);
    let d2 = (2.0 * lsig2 - c_luescher * sigma).sqrt();
    let d3 = (3.0 * lsig2 - c_luescher * sigma).sqrt();
    for k1 in 0..l {
        for k3 in 0..l {
            let k2 = (l - k1) % l;
            let key = [k1, k2, k3];
            let e = if model == Model::Mb { e_lat(d2, &key, l) } else { e_cont(d2, &key, l) };
            add_level(&mut parts, 9, e, 3.0, tau);
        }
    }
    for k1 in 0..l {
        for k2 in 0..l {
            let k3 = (2 * l - k1 - k2) % l;
            let key = [k1, k2, k3];
            let e = if model == Model::Mb { e_lat(d3, &key, l) } else { e_cont(d3, &key, l) };
            add_level(&mut parts, 10, e, 1.0, tau);
        }
    }
    (kappa_of(model, &parts.total), parts)
}

// --- linear algebra -------------------------------------------------------

/// Cholesky C = L L^T. Fails when a Schur complement is not strictly positive
/// or is non-finite. The brief's pivot test is "<= 0"; a NaN pivot is a failure too.
fn cholesky(a: &[[f64; 4]; 4]) -> Option<[[f64; 4]; 4]> {
    let mut l = [[0.0; 4]; 4];
    for i in 0..4 {
        for j in 0..=i {
            let mut sum = a[i][j];
            for k in 0..j {
                sum -= l[i][k] * l[j][k];
            }
            if i == j {
                if !(sum > 0.0) {
                    return None;
                }
                l[i][j] = sum.sqrt();
            } else {
                l[i][j] = sum / l[j][j];
            }
        }
    }
    Some(l)
}

fn solve_lower(l: &[[f64; 4]; 4], b: &[f64; 4]) -> [f64; 4] {
    let mut x = [0.0; 4];
    for i in 0..4 {
        let mut s = b[i];
        for j in 0..i {
            s -= l[i][j] * x[j];
        }
        x[i] = s / l[i][i];
    }
    x
}

fn solve_lt(l: &[[f64; 4]; 4], b: &[f64; 4]) -> [f64; 4] {
    // Solve L^T x = b.
    let mut x = [0.0; 4];
    for i in (0..4).rev() {
        let mut s = b[i];
        for j in (i + 1)..4 {
            s -= l[j][i] * x[j];
        }
        x[i] = s / l[i][i];
    }
    x
}

/// Columns of V are eigenvectors. Returns (V, eigenvalues).
fn jacobi(mut a: [[f64; 4]; 4]) -> ([[f64; 4]; 4], [f64; 4]) {
    let mut v = [[0.0; 4]; 4];
    for i in 0..4 {
        v[i][i] = 1.0;
    }
    for _ in 0..48 {
        let mut max = 0.0;
        let mut p = 0;
        let mut q = 1;
        for i in 0..4 {
            for j in (i + 1)..4 {
                let aij = a[i][j].abs();
                if aij > max {
                    max = aij;
                    p = i;
                    q = j;
                }
            }
        }
        if max < 1e-15 {
            break;
        }
        let app = a[p][p];
        let aqq = a[q][q];
        let apq = a[p][q];
        let tau = (aqq - app) / (2.0 * apq);
        let t = if tau >= 0.0 {
            1.0 / (tau + (1.0 + tau * tau).sqrt())
        } else {
            -1.0 / (-tau + (1.0 + tau * tau).sqrt())
        };
        let c = 1.0 / (1.0 + t * t).sqrt();
        let s = t * c;
        a[p][p] = app - t * apq;
        a[q][q] = aqq + t * apq;
        a[p][q] = 0.0;
        a[q][p] = 0.0;
        for i in 0..4 {
            if i == p || i == q {
                continue;
            }
            let aip = a[i][p];
            let aiq = a[i][q];
            a[i][p] = c * aip - s * aiq;
            a[p][i] = a[i][p];
            a[i][q] = s * aip + c * aiq;
            a[q][i] = a[i][q];
        }
        for i in 0..4 {
            let vip = v[i][p];
            let viq = v[i][q];
            v[i][p] = c * vip - s * viq;
            v[i][q] = s * vip + c * viq;
        }
    }
    (v, [a[0][0], a[1][1], a[2][2], a[3][3]])
}

fn largest_eigenvector(mut m: [[f64; 4]; 4]) -> [f64; 4] {
    for i in 0..4 {
        for j in (i + 1)..4 {
            let s = 0.5 * (m[i][j] + m[j][i]);
            m[i][j] = s;
            m[j][i] = s;
        }
    }
    let (v, evals) = jacobi(m);
    let mut best = 0;
    for i in 1..4 {
        if evals[i] > evals[best] {
            best = i;
        }
    }
    [v[0][best], v[1][best], v[2][best], v[3][best]]
}

/// Largest-eigenvalue generalized eigenvector of C(1) v = lambda C(0) v.
fn gevp(c0: &[[f64; 4]; 4], c1: &[[f64; 4]; 4]) -> Option<[f64; 4]> {
    let l = cholesky(c0)?;
    // Y = L^{-1} C(1), then M^T = L^{-1} Y^T so M = Y L^{-T}.
    let mut y = [[0.0; 4]; 4];
    for col in 0..4 {
        let b = [c1[0][col], c1[1][col], c1[2][col], c1[3][col]];
        let x = solve_lower(&l, &b);
        for row in 0..4 {
            y[row][col] = x[row];
        }
    }
    let mut m = [[0.0; 4]; 4];
    for col in 0..4 {
        let b = [y[col][0], y[col][1], y[col][2], y[col][3]];
        let w = solve_lower(&l, &b);
        for row in 0..4 {
            m[col][row] = w[row];
        }
    }
    let w = largest_eigenvector(m);
    Some(solve_lt(&l, &w))
}

fn project(c: &[[f64; 4]; 4], v: &[f64; 4]) -> f64 {
    let mut s = 0.0;
    for i in 0..4 {
        for j in 0..4 {
            s += v[i] * c[i][j] * v[j];
        }
    }
    s
}

fn eff_mass(c_t: f64, c_next: f64) -> Option<f64> {
    if c_t.is_finite() && c_next.is_finite() && c_t > 0.0 {
        let r = c_next / c_t;
        if r > 0.0 {
            let e = -r.ln();
            if e.is_finite() {
                return Some(e);
            }
        }
    }
    None
}

// --- stream ----------------------------------------------------------------

struct Schema {
    l: usize,
    t_extent: usize,
    tmax: usize,
    g_keys: Vec<Vec<usize>>,
    g_mult: Vec<usize>,
    p_keys: Vec<Vec<usize>>,
    p_mult: Vec<usize>,
}

struct Block {
    count: f64,
    g: Vec<Vec<f64>>,
    p: Vec<Vec<f64>>,
    e: Vec<f64>,
    gb: [f64; 4],
}

struct PartialBin {
    g: Vec<Option<(f64, Vec<f64>)>>,
    p: Vec<Option<(f64, Vec<f64>)>>,
    e: Option<(f64, Vec<f64>)>,
    gb: Option<(f64, [f64; 4])>,
    done: bool,
    dead: bool,
}

fn parse_schema_and_bins(path: &str, groups: usize, n: usize) -> Result<(Schema, Vec<Block>, String), String> {
    let file = File::open(path).map_err(|e| format!("{path}: {e}"))?;
    let reader = BufReader::new(file);
    let mut l_opt: Option<usize> = None;
    let mut t_opt: Option<usize> = None;
    let mut tmax_opt: Option<usize> = None;
    let mut g_map: BTreeMap<usize, (Vec<usize>, usize)> = BTreeMap::new();
    let mut p_map: BTreeMap<usize, (Vec<usize>, usize)> = BTreeMap::new();
    let mut e_header = false;
    let mut data_started = false;
    let mut partials: HashMap<usize, PartialBin> = HashMap::new();
    let mut complete: Vec<Block> = Vec::new();
    let mut schema: Option<Schema> = None;

    for (line_no, line_res) in reader.lines().enumerate() {
        let line = line_res.map_err(|e| format!("{path}: {e}"))?;
        let line = line.trim_end_matches('\r');
        if line.is_empty() {
            continue;
        }
        if let Some(rest) = line.strip_prefix("# ") {
            if data_started {
                return Err(format!("{path}:{line_no}: header after data"));
            }
            parse_header_line(rest, &mut l_opt, &mut t_opt, &mut tmax_opt, &mut g_map, &mut p_map, &mut e_header)
                .map_err(|e| format!("{path}:{line_no}: {e}"))?;
            continue;
        }
        if line.starts_with('#') {
            // A header without the required "# " prefix is not a data line. Ignore it.
            continue;
        }
        if !data_started {
            if !e_header {
                return Err(format!("{path}: missing header `# E 0 2`"));
            }
            let l = l_opt.ok_or_else(|| format!("{path}: missing L"))?;
            let t_extent = t_opt.ok_or_else(|| format!("{path}: missing T"))?;
            let tmax = tmax_opt.ok_or_else(|| format!("{path}: missing tmax"))?;
            let expect_l = n.saturating_mul(2);
            if l != expect_l || t_extent != l.saturating_mul(2) {
                return Err(format!(
                    "{path}: G1 requires L=2n={expect_l} and T=2L={}, found L={l} T={t_extent}",
                    l.saturating_mul(2)
                ));
            }
            if tmax != t_extent / 2 {
                return Err(format!("{path}: tmax={tmax} is inconsistent with T={t_extent}"));
            }
            let g_keys = lock_classes(&g_map, 3, "G")?;
            let p_keys = lock_classes(&p_map, 2, "P")?;
            if g_keys.0.is_empty() || p_keys.0.is_empty() {
                return Err(format!("{path}: missing G or P classes"));
            }
            if g_keys.0[0] != vec![0, 0, 0] || p_keys.0[0] != vec![0, 0] {
                return Err(format!("{path}: class 0 is not zero momentum"));
            }
            let gsum: usize = g_keys.1.iter().sum();
            let psum: usize = p_keys.1.iter().sum();
            if gsum != l * l * l || psum != l * l {
                return Err(format!("{path}: multiplicities sum to G={gsum} P={psum}, expected {} and {}", l * l * l, l * l));
            }
            schema = Some(Schema {
                l,
                t_extent,
                tmax,
                g_keys: g_keys.0,
                g_mult: g_keys.1,
                p_keys: p_keys.0,
                p_mult: p_keys.1,
            });
            data_started = true;
        }
        let schema = schema.as_ref().unwrap();
        let width = N_PAIRS * (schema.tmax + 1);
        if let Some((kind, bin, class, count, vals)) = parse_data_line(line) {
            ingest_data(&mut partials, &mut complete, schema, width, kind, bin, class, count, vals);
        }
        // A line that does not parse is ignored (truncated tail of a timed-out stream).
    }

    let schema = schema.ok_or_else(|| format!("{path}: no data"))?;
    let n_bins = complete.len();
    if n_bins < groups {
        return Err(format!("{path}: {n_bins} complete bins, need at least {groups}"));
    }
    let s = n_bins / groups;
    let mut grouped = Vec::with_capacity(groups);
    for b in 0..groups {
        let mut acc = zero_block(&schema);
        for bin in &complete[b * s..(b + 1) * s] {
            add_block(&mut acc, bin);
        }
        grouped.push(acc);
    }
    let log = format!("{path} complete_bins={n_bins} group_size={s}");
    Ok((schema, grouped, log))
}

fn parse_header_line(
    rest: &str,
    l_opt: &mut Option<usize>,
    t_opt: &mut Option<usize>,
    tmax_opt: &mut Option<usize>,
    g_map: &mut BTreeMap<usize, (Vec<usize>, usize)>,
    p_map: &mut BTreeMap<usize, (Vec<usize>, usize)>,
    e_header: &mut bool,
) -> Result<(), String> {
    let mut it = rest.split_whitespace();
    let tag = it.next().unwrap_or("");
    match tag {
        "G" => {
            let c = parse_usize(it.next(), "G class")?;
            let k0 = parse_usize(it.next(), "G k0")?;
            let k1 = parse_usize(it.next(), "G k1")?;
            let k2 = parse_usize(it.next(), "G k2")?;
            let mult = parse_usize(it.next(), "G mult")?;
            if g_map.insert(c, (vec![k0, k1, k2], mult)).is_some() {
                return Err(format!("duplicate G class {c}"));
            }
        }
        "P" => {
            let c = parse_usize(it.next(), "P class")?;
            let k0 = parse_usize(it.next(), "P k0")?;
            let k1 = parse_usize(it.next(), "P k1")?;
            let mult = parse_usize(it.next(), "P mult")?;
            if p_map.insert(c, (vec![k0, k1], mult)).is_some() {
                return Err(format!("duplicate P class {c}"));
            }
        }
        "E" => {
            let c = parse_usize(it.next(), "E class")?;
            let states = parse_usize(it.next(), "E states")?;
            if c != 0 || states != 2 {
                return Err(format!("expected `# E 0 2`, found `# E {c} {states}`"));
            }
            if *e_header {
                return Err("duplicate E header".to_string());
            }
            *e_header = true;
        }
        _ => {
            for tok in rest.split_whitespace() {
                if let Some(v) = tok.strip_prefix("L=") {
                    *l_opt = Some(v.parse::<usize>().map_err(|_| format!("bad L={v}"))?);
                } else if let Some(v) = tok.strip_prefix("T=") {
                    *t_opt = Some(v.parse::<usize>().map_err(|_| format!("bad T={v}"))?);
                } else if let Some(v) = tok.strip_prefix("tmax=") {
                    *tmax_opt = Some(v.parse::<usize>().map_err(|_| format!("bad tmax={v}"))?);
                }
            }
        }
    }
    Ok(())
}

fn parse_usize(tok: Option<&str>, what: &str) -> Result<usize, String> {
    let tok = tok.ok_or_else(|| format!("truncated {what} header"))?;
    tok.parse::<usize>().map_err(|_| format!("bad {what} `{tok}`"))
}

fn lock_classes(
    map: &BTreeMap<usize, (Vec<usize>, usize)>,
    dim: usize,
    kind: &str,
) -> Result<(Vec<Vec<usize>>, Vec<usize>), String> {
    let n = map.len();
    let mut keys = Vec::with_capacity(n);
    let mut mult = Vec::with_capacity(n);
    for i in 0..n {
        match map.get(&i) {
            Some((k, m)) => {
                if k.len() != dim {
                    return Err(format!("{kind} class {i} has dimension {}", k.len()));
                }
                if *m == 0 {
                    return Err(format!("{kind} class {i} has multiplicity 0"));
                }
                keys.push(k.clone());
                mult.push(*m);
            }
            None => return Err(format!("missing {kind} class {i}")),
        }
    }
    Ok((keys, mult))
}

fn parse_data_line(line: &str) -> Option<(&'static str, usize, usize, f64, Vec<f64>)> {
    let mut parts = line.split_whitespace();
    let kind = match parts.next()? {
        "G" => "G",
        "P" => "P",
        "E" => "E",
        "GB" => "GB",
        _ => return None,
    };
    let bin: usize = parts.next()?.parse().ok()?;
    let class: usize = parts.next()?.parse().ok()?;
    let count: f64 = parts.next()?.parse().ok()?;
    if !(count > 0.0) || !count.is_finite() {
        return None;
    }
    let mut vals = Vec::new();
    for tok in parts {
        let v: f64 = tok.parse().ok()?;
        if !v.is_finite() {
            return None;
        }
        vals.push(v);
    }
    Some((kind, bin, class, count, vals))
}

fn ingest_data(
    partials: &mut HashMap<usize, PartialBin>,
    complete: &mut Vec<Block>,
    schema: &Schema,
    width: usize,
    kind: &str,
    bin: usize,
    class: usize,
    count: f64,
    vals: Vec<f64>,
) {
    let n_g = schema.g_mult.len();
    let n_p = schema.p_mult.len();
    let entry = partials.entry(bin).or_insert_with(|| PartialBin {
        g: vec![None; n_g],
        p: vec![None; n_p],
        e: None,
        gb: None,
        done: false,
        dead: false,
    });
    if entry.done || entry.dead {
        return;
    }
    match kind {
        "G" => {
            if class < n_g && vals.len() == width && entry.g[class].is_none() {
                entry.g[class] = Some((count, vals));
            }
        }
        "P" => {
            if class < n_p && vals.len() == width && entry.p[class].is_none() {
                entry.p[class] = Some((count, vals));
            }
        }
        "E" => {
            if class == 0 && vals.len() == width && entry.e.is_none() {
                entry.e = Some((count, vals));
            }
        }
        "GB" => {
            if class == 0 && vals.len() == 4 && entry.gb.is_none() {
                let mut gb = [0.0; 4];
                for i in 0..4 {
                    gb[i] = vals[i];
                }
                entry.gb = Some((count, gb));
            } else {
                entry.dead = true;
                return;
            }
            // Completeness is decided when the GB line arrives.
            if let Some(block) = finish_bin(entry, schema) {
                complete.push(block);
                entry.done = true;
                entry.g.clear();
                entry.p.clear();
                entry.e = None;
                entry.gb = None;
            } else {
                entry.dead = true;
            }
        }
        _ => {}
    }
}

fn finish_bin(entry: &PartialBin, schema: &Schema) -> Option<Block> {
    let (gb_count, gb) = entry.gb?;
    let (e_count, e_vals) = entry.e.as_ref()?;
    if *e_count != gb_count {
        return None;
    }
    let mut g = Vec::with_capacity(schema.g_mult.len());
    for slot in &entry.g {
        let (c, v) = slot.as_ref()?;
        if *c != gb_count {
            return None;
        }
        g.push(v.clone());
    }
    let mut p = Vec::with_capacity(schema.p_mult.len());
    for slot in &entry.p {
        let (c, v) = slot.as_ref()?;
        if *c != gb_count {
            return None;
        }
        p.push(v.clone());
    }
    Some(Block { count: gb_count, g, p, e: e_vals.clone(), gb })
}

fn zero_block(schema: &Schema) -> Block {
    let width = N_PAIRS * (schema.tmax + 1);
    Block {
        count: 0.0,
        g: vec![vec![0.0; width]; schema.g_mult.len()],
        p: vec![vec![0.0; width]; schema.p_mult.len()],
        e: vec![0.0; width],
        gb: [0.0; 4],
    }
}

fn add_block(acc: &mut Block, bin: &Block) {
    acc.count += bin.count;
    for (a, b) in acc.g.iter_mut().zip(bin.g.iter()) {
        for (x, y) in a.iter_mut().zip(b.iter()) {
            *x += *y;
        }
    }
    for (a, b) in acc.p.iter_mut().zip(bin.p.iter()) {
        for (x, y) in a.iter_mut().zip(b.iter()) {
            *x += *y;
        }
    }
    for (x, y) in acc.e.iter_mut().zip(bin.e.iter()) {
        *x += *y;
    }
    for i in 0..4 {
        acc.gb[i] += bin.gb[i];
    }
}

fn schemas_match(a: &Schema, b: &Schema) -> bool {
    a.l == b.l
        && a.t_extent == b.t_extent
        && a.tmax == b.tmax
        && a.g_mult == b.g_mult
        && a.p_mult == b.p_mult
        && a.g_keys == b.g_keys
        && a.p_keys == b.p_keys
}

// --- fit -------------------------------------------------------------------

/// Sample 0 is the full sample. Sample b+1 leaves out group b.
/// `None` means the sample has no counts (only possible for a single group).
fn sample_correlators(groups: &[Block], pick: impl Fn(&Block) -> &[f64], vac: bool, tmax: usize) -> Vec<Option<Vec<[[f64; 4]; 4]>>> {
    let width = N_PAIRS * (tmax + 1);
    let mut total_v = vec![0.0; width];
    let mut total_c = 0.0;
    let mut total_b = [0.0; 4];
    for g in groups {
        let v = pick(g);
        for i in 0..width {
            total_v[i] += v[i];
        }
        total_c += g.count;
        if vac {
            for i in 0..4 {
                total_b[i] += g.gb[i];
            }
        }
    }
    let mut out = Vec::with_capacity(groups.len() + 1);
    for s in 0..=groups.len() {
        let (sum_v, sum_c, sum_b) = if s == 0 {
            (total_v.clone(), total_c, total_b)
        } else {
            let b = s - 1;
            let gv = pick(&groups[b]);
            let mut sv = vec![0.0; width];
            for i in 0..width {
                sv[i] = total_v[i] - gv[i];
            }
            let sb = if vac {
                let mut bb = [0.0; 4];
                for i in 0..4 {
                    bb[i] = total_b[i] - groups[b].gb[i];
                }
                bb
            } else {
                [0.0; 4]
            };
            (sv, total_c - groups[b].count, sb)
        };
        if !(sum_c > 0.0) {
            out.push(None);
            continue;
        }
        let inv = 1.0 / sum_c;
        let bmean = [sum_b[0] * inv, sum_b[1] * inv, sum_b[2] * inv, sum_b[3] * inv];
        let nt = tmax + 1;
        let mut cs = Vec::with_capacity(nt);
        for t in 0..nt {
            let mut c = [[0.0; 4]; 4];
            let mut p = 0;
            for i in 0..4 {
                for j in i..4 {
                    let mut val = sum_v[p * nt + t] * inv;
                    if vac {
                        val -= bmean[i] * bmean[j];
                    }
                    c[i][j] = val;
                    c[j][i] = val;
                    p += 1;
                }
            }
            cs.push(c);
        }
        out.push(Some(cs));
    }
    out
}

fn fit_channel(
    groups: &[Block],
    pick: impl Fn(&Block) -> &[f64],
    vac: bool,
    tmax: usize,
    kind: &'static str,
    class_index: usize,
    t_stars: &[usize],
) -> ChannelOut {
    let samples = sample_correlators(groups, pick, vac, tmax);
    let n_s = samples.len();
    let mut vectors: Vec<Option<[f64; 4]>> = Vec::with_capacity(n_s);
    let mut any_fail = false;
    for sample in &samples {
        match sample {
            Some(cs) => match gevp(&cs[0], &cs[1]) {
                Some(v) => vectors.push(Some(v)),
                None => {
                    any_fail = true;
                    vectors.push(None);
                }
            },
            None => vectors.push(None),
        }
    }
    if any_fail {
        for (i, sample) in samples.iter().enumerate() {
            if sample.is_some() {
                vectors[i] = Some(ONE_LEVEL);
            }
        }
    }

    let n_t = tmax; // E_t for t = 0..tmax-1
    let mut et: Vec<Vec<Option<f64>>> = vec![vec![None; n_s]; n_t];
    for (s, sample) in samples.iter().enumerate() {
        let (Some(cs), Some(v)) = (sample, vectors[s]) else { continue };
        for t in 0..n_t {
            let ct = project(&cs[t], &v);
            let cn = project(&cs[t + 1], &v);
            et[t][s] = eff_mass(ct, cn);
        }
    }

    let mut usable = vec![false; n_t];
    for t in 0..n_t {
        if et[t].iter().all(|e| e.is_some()) {
            let jack: Vec<f64> = et[t][1..].iter().map(|e| e.unwrap()).collect();
            let err = jackknife_sigma(&jack);
            if t == 0 || (err.is_finite() && err <= 0.1) {
                usable[t] = true;
            }
        }
    }

    let n_star = t_stars.len();
    let mut tprime = vec![None; n_star];
    let mut energy_full = vec![0.0; n_star];
    let mut sigma = vec![f64::NAN; n_star];
    let mut energy_jack = vec![Vec::new(); n_star];
    for (t_idx, &tstar) in t_stars.iter().enumerate() {
        let mut best: Option<usize> = None;
        for t in 0..=tstar {
            if t < usable.len() && usable[t] {
                best = Some(t);
            }
        }
        if let Some(tp) = best {
            tprime[t_idx] = Some(tp);
            energy_full[t_idx] = et[tp][0].unwrap();
            let jack: Vec<f64> = et[tp][1..].iter().map(|e| e.unwrap()).collect();
            sigma[t_idx] = jackknife_sigma(&jack);
            energy_jack[t_idx] = jack;
        }
    }
    let et_full = et.iter().map(|row| row[0]).collect();
    ChannelOut { kind, class_index, et_full, tprime, energy_full, sigma, energy_jack }
}

struct Output {
    stdout_lines: Vec<String>,
    stderr_lines: Vec<String>,
    channels: Vec<ChannelOut>,
    /// (t*, model, kappa, sigma)
    variants: Vec<(usize, Model, f64, f64)>,
    label: String,
    compare_80: String,
    g2: bool,
}

fn reduce(
    n: usize,
    groups: usize,
    files: &[String],
    t_stars: &[usize],
    g3_floor: f64,
) -> Result<Output, String> {
    if files.is_empty() {
        return Err("no stream files".to_string());
    }
    if groups == 0 {
        return Err("groups per stream must be positive".to_string());
    }
    if n == 0 {
        return Err("n must be positive".to_string());
    }
    if t_stars.is_empty() || t_stars.iter().any(|&t| t < 1) {
        return Err("each t* must be an integer >= 1".to_string());
    }
    if !g3_floor.is_finite() {
        return Err("G3 lower bound must be finite".to_string());
    }
    let mut schema: Option<Schema> = None;
    let mut pooled: Vec<Block> = Vec::new();
    let mut stderr_lines = Vec::new();
    for path in files {
        let (sch, grouped, log) = parse_schema_and_bins(path, groups, n)?;
        if let Some(ref first) = schema {
            if !schemas_match(first, &sch) {
                return Err(format!("{path}: class layout differs from {}", files[0]));
            }
        } else {
            schema = Some(sch);
        }
        stderr_lines.push(log);
        pooled.extend(grouped);
    }
    let schema = schema.unwrap();
    let tau = n as f64;
    let p2 = two_color_partitions(STRING_CUTOFF);
    let n_jack = pooled.len();

    let mut channels = Vec::new();
    for c in 0..schema.g_mult.len() {
        let vac = c == 0;
        channels.push(fit_channel(
            &pooled,
            |g| &g.g[c],
            vac,
            schema.tmax,
            "G",
            c,
            t_stars,
        ));
    }
    let n_g = channels.len();
    for c in 0..schema.p_mult.len() {
        channels.push(fit_channel(
            &pooled,
            |g| &g.p[c],
            false,
            schema.tmax,
            "P",
            c,
            t_stars,
        ));
    }
    let n_p_end = channels.len();
    channels.push(fit_channel(
        &pooled,
        |g| &g.e,
        false,
        schema.tmax,
        "E",
        0,
        t_stars,
    ));

    let mut stdout_lines = Vec::new();
    for (t_idx, &tstar) in t_stars.iter().enumerate() {
        for ch in &channels {
            match ch.tprime[t_idx] {
                Some(tp) => stdout_lines.push(format!(
                    "CLASS {tstar} {} {} {tp} {} {}",
                    ch.kind,
                    ch.class_index,
                    fmt_num(ch.energy_full[t_idx]),
                    fmt_num(ch.sigma[t_idx])
                )),
                None => stdout_lines.push(format!("CLASS {tstar} {} {} - nan nan", ch.kind, ch.class_index)),
            }
        }
    }

    let g_fit = &channels[0..n_g];
    let p_fit = &channels[n_g..n_p_end];
    let e_fit = &channels[n_p_end];

    let mut g2 = true;
    for t_idx in 0..t_stars.len() {
        let g_ok = matches!(g_fit[0].tprime[t_idx], Some(tp) if tp >= G2_MIN_T);
        let p_ok = matches!(p_fit[0].tprime[t_idx], Some(tp) if tp >= G2_MIN_T);
        if !g_ok || !p_ok {
            g2 = false;
        }
    }

    let mut variants = Vec::new();
    for (t_idx, &tstar) in t_stars.iter().enumerate() {
        for model in [Model::M0, Model::Ma, Model::Mb] {
            let (kappa, sigma) = variant_kappa(
                t_idx, tstar, model, g_fit, p_fit, e_fit, &schema, tau, &p2, n_jack,
            );
            variants.push((tstar, model, kappa, sigma));
            stdout_lines.push(format!(
                "VARIANT {tstar} {} {} {}",
                model.name(),
                fmt_num(kappa),
                fmt_num(sigma)
            ));
        }
    }

    let mut lo = f64::INFINITY;
    let mut hi = f64::NEG_INFINITY;
    for &(_, _, kappa, sigma) in &variants {
        lo = lo.min(kappa - 2.0 * sigma);
        hi = hi.max(kappa + 2.0 * sigma);
    }
    let finite = lo.is_finite() && hi.is_finite();
    let thresh = 1.0 / 45.0;
    let label = if !g2 || !finite {
        "INCONCLUSIVE_FIT".to_string()
    } else if hi < g3_floor {
        "INCONSISTENT_WITH_N22".to_string()
    } else if lo > thresh {
        "ESTIMATE_ABOVE_1/45".to_string()
    } else if hi < thresh {
        "ESTIMATE_BELOW_1/45".to_string()
    } else {
        "STRADDLES".to_string()
    };
    let compare_80 = if finite {
        let t80 = 1.0 / 80.0;
        if lo > t80 {
            "ABOVE"
        } else if hi < t80 {
            "BELOW"
        } else {
            "STRADDLES"
        }
    } else {
        "UNDEFINED"
    };
    stdout_lines.push(format!("INTERVAL {} {}", fmt_num(lo), fmt_num(hi)));
    stdout_lines.push(format!("LABEL {label}"));
    stdout_lines.push(format!("COMPARE 1/80 {compare_80}"));

    Ok(Output {
        stdout_lines,
        stderr_lines,
        channels,
        variants,
        label,
        compare_80: compare_80.to_string(),
        g2,
    })
}

fn variant_kappa(
    t_idx: usize,
    tstar: usize,
    model: Model,
    g_fit: &[ChannelOut],
    p_fit: &[ChannelOut],
    e_fit: &ChannelOut,
    schema: &Schema,
    tau: f64,
    p2: &[f64],
    n_jack: usize,
) -> (f64, f64) {
    let anchors_ok = |sample: usize| -> Option<(f64, f64)> {
        let m0 = sample_energy(&g_fit[0], t_idx, sample)?;
        let e_t = sample_energy(&p_fit[0], t_idx, sample)?;
        Some((m0, e_t))
    };
    let one = |sample: usize| -> f64 {
        let Some((m0, e_t)) = anchors_ok(sample) else { return f64::NAN };
        let m_e = match e_fit.tprime[t_idx] {
            Some(tp) if tp >= G2_MIN_T => sample_energy(e_fit, t_idx, sample),
            _ => None,
        };
        let view = FitView {
            g_keys: &schema.g_keys,
            g_mult: &schema.g_mult,
            g_fit,
            p_keys: &schema.p_keys,
            p_mult: &schema.p_mult,
            p_fit,
            t_idx,
            tstar,
            sample,
            m0,
            e_t,
            m_e,
        };
        contribute(&view, model, schema.l, tau, p2).0
    };
    let kappa = one(0);
    let mut jacks = Vec::with_capacity(n_jack);
    for b in 1..=n_jack {
        jacks.push(one(b));
    }
    (kappa, jackknife_sigma(&jacks))
}

fn parse_t_stars(text: &str) -> Result<Vec<usize>, String> {
    if text.is_empty() {
        return Err("t* list is empty".to_string());
    }
    let mut out = Vec::new();
    for tok in text.split(',') {
        let tok = tok.trim();
        if tok.is_empty() {
            return Err("t* list has an empty entry".to_string());
        }
        let t: usize = tok.parse().map_err(|_| format!("t* `{tok}` is not an integer"))?;
        if t < 1 {
            return Err(format!("t* {t} is below 1"));
        }
        out.push(t);
    }
    Ok(out)
}

fn reduce_cli(args: &[String]) -> i32 {
    if args.len() < 4 || args.len() > 6 {
        usage();
        return 2;
    }
    let n: usize = match args[1].parse() {
        Ok(v) if v >= 1 => v,
        _ => {
            eprintln!("n must be a positive integer");
            return 2;
        }
    };
    let groups: usize = match args[2].parse() {
        Ok(v) if v >= 1 => v,
        _ => {
            eprintln!("groups per stream must be a positive integer");
            return 2;
        }
    };
    let files = file_list(&args[3..4]);
    if files.is_empty() {
        usage();
        return 2;
    }
    let t_stars = if args.len() >= 5 {
        match parse_t_stars(&args[4]) {
            Ok(v) => v,
            Err(e) => {
                eprintln!("error: {e}");
                return 2;
            }
        }
    } else {
        DEFAULT_T_STARS.to_vec()
    };
    let g3_floor = if args.len() >= 6 {
        match args[5].parse::<f64>() {
            Ok(v) if v.is_finite() => v,
            _ => {
                eprintln!("error: G3 lower bound must be a finite number");
                return 2;
            }
        }
    } else {
        N22_FLOOR
    };
    match reduce(n, groups, &files, &t_stars, g3_floor) {
        Ok(out) => {
            for line in &out.stderr_lines {
                eprintln!("{line}");
            }
            for line in &out.stdout_lines {
                println!("{line}");
            }
            0
        }
        Err(e) => {
            eprintln!("error: {e}");
            1
        }
    }
}

fn file_list(args: &[String]) -> Vec<String> {
    args.iter()
        .flat_map(|s| s.split(':').filter(|p| !p.is_empty()).map(|p| p.to_string()))
        .collect()
}

fn usage() {
    eprintln!("usage: reduce_independent <n> <groups per stream> <file>[:<file>...] [<t* list> [<G3 lower bound>]]");
    eprintln!("       reduce_independent crossover <line> <x:kappa:sigma> ...");
    eprintln!("       reduce_independent regulator <kappa:sigma> <kappa:sigma> ...");
}

// --- synthetic streams and checks ------------------------------------------

fn amplitude() -> [[f64; 4]; 4] {
    [
        [1.0, 0.30, 0.10, 0.00],
        [0.20, 1.00, 0.30, 0.10],
        [0.10, 0.20, 1.00, 0.30],
        [0.00, 0.10, 0.20, 1.00],
    ]
}

fn vacuum_b() -> [f64; 4] {
    [0.5, 0.25, 0.125, 0.0625]
}

fn corr_element(amp: &[[f64; 4]; 4], e0: f64, t: f64, i: usize, j: usize) -> f64 {
    let mut s = 0.0;
    for state in 0..4 {
        let es = e0 + 0.6 * state as f64;
        s += amp[i][state] * amp[j][state] * (-es * t).exp();
    }
    s
}

#[derive(Clone, Copy)]
enum SynthKind {
    Flat,
    Cont,
}

struct SynthOpt {
    kind: SynthKind,
    bins: usize,
    count: usize,
    vacuum: bool,
    /// Connected correlator is written as 0 for t >= this, when set.
    zero_from_t: Option<usize>,
    zero_e: bool,
    /// Spatial size. The stream is L^3 x T with T = 2L and tmax = T/2 = L.
    l: usize,
    /// Continuum rest energies (m0, E_T, m_E). Ignored by the flat spectrum.
    m0: f64,
    e_t: f64,
    m_e: f64,
}

fn synth_energy(kind: SynthKind, family: &str, key: &[usize], l: usize, rests: (f64, f64, f64)) -> f64 {
    match kind {
        SynthKind::Flat => match family {
            "G" => 1.0,
            "P" => 1.2,
            _ => 1.5,
        },
        SynthKind::Cont => match family {
            "G" => e_cont(rests.0, key, l),
            "P" => e_cont(rests.1, key, l),
            _ => rests.2,
        },
    }
}

fn write_synth(path: &str, opt: &SynthOpt) -> Result<(), String> {
    let l = opt.l;
    let (g_keys, g_mult) = enumerate_classes(l, 3);
    let (p_keys, p_mult) = enumerate_classes(l, 2);
    let mut f = File::create(path).map_err(|e| format!("{path}: {e}"))?;
    let meas = opt.bins * opt.count;
    let t_extent = l * 2;
    let tmax = t_extent / 2;
    writeln!(
        f,
        "# dispersion_scan L={l} T={t_extent} beta=2.3235 therm=0 meas={meas} every=1 seed=1 bin={} tmax={tmax} levels=0,4,8,16",
        opt.count
    )
    .map_err(|e| e.to_string())?;
    for (c, key) in g_keys.iter().enumerate() {
        writeln!(f, "# G {c} {} {} {} {}", key[0], key[1], key[2], g_mult[c]).map_err(|e| e.to_string())?;
    }
    for (c, key) in p_keys.iter().enumerate() {
        writeln!(f, "# P {c} {} {} {}", key[0], key[1], p_mult[c]).map_err(|e| e.to_string())?;
    }
    writeln!(f, "# E 0 2").map_err(|e| e.to_string())?;
    let amp = amplitude();
    let b = vacuum_b();
    let rests = (opt.m0, opt.e_t, opt.m_e);
    for bin in 0..opt.bins {
        for (c, key) in g_keys.iter().enumerate() {
            let e0 = synth_energy(opt.kind, "G", key, l, rests);
            write_corr_line(&mut f, "G", bin, c, opt, &amp, e0, c == 0, &b, tmax)?;
        }
        for (c, key) in p_keys.iter().enumerate() {
            let e0 = synth_energy(opt.kind, "P", key, l, rests);
            write_corr_line(&mut f, "P", bin, c, opt, &amp, e0, false, &b, tmax)?;
        }
        let e0 = synth_energy(opt.kind, "E", &[], l, rests);
        if opt.zero_e {
            write_zero_line(&mut f, "E", bin, 0, opt.count, tmax)?;
        } else {
            write_corr_line(&mut f, "E", bin, 0, opt, &amp, e0, false, &b, tmax)?;
        }
        let mut gb_line = format!("GB\t{bin}\t0\t{}", opt.count);
        for i in 0..4 {
            let v = if opt.vacuum { b[i] * opt.count as f64 } else { 0.0 };
            gb_line.push('\t');
            gb_line.push_str(&format!("{v:.17e}"));
        }
        writeln!(f, "{gb_line}").map_err(|e| e.to_string())?;
    }
    Ok(())
}

fn write_corr_line(
    f: &mut File,
    kind: &str,
    bin: usize,
    class: usize,
    opt: &SynthOpt,
    amp: &[[f64; 4]; 4],
    e0: f64,
    vacuum: bool,
    b: &[f64; 4],
    tmax: usize,
) -> Result<(), String> {
    let mut line = format!("{kind}\t{bin}\t{class}\t{}", opt.count);
    for i in 0..4 {
        for j in i..4 {
            for t in 0..=tmax {
                let mut v = if opt.zero_from_t.is_some_and(|t0| t >= t0) {
                    0.0
                } else {
                    corr_element(amp, e0, t as f64, i, j)
                };
                if vacuum && opt.vacuum {
                    v += b[i] * b[j];
                }
                v *= opt.count as f64;
                line.push('\t');
                line.push_str(&format!("{v:.17e}"));
            }
        }
    }
    writeln!(f, "{line}").map_err(|e| e.to_string())
}

fn write_zero_line(f: &mut File, kind: &str, bin: usize, class: usize, count: usize, tmax: usize) -> Result<(), String> {
    let mut line = format!("{kind}\t{bin}\t{class}\t{count}");
    let n = N_PAIRS * (tmax + 1);
    for _ in 0..n {
        line.push_str("\t0.00000000000000000e0");
    }
    writeln!(f, "{line}").map_err(|e| e.to_string())
}

struct Checks {
    failed: usize,
}

impl Checks {
    fn new() -> Self {
        Checks { failed: 0 }
    }
    fn check(&mut self, name: &str, ok: bool, detail: impl AsRef<str>) {
        let detail = detail.as_ref();
        if ok {
            println!("CHECK {name} PASS {detail}");
        } else {
            println!("CHECK {name} FAIL {detail}");
            self.failed += 1;
        }
    }
}

fn flat_closed_form(l: f64, n: f64) -> f64 {
    let g = |tau: f64| {
        l * l * l * (-tau).exp() + 3.0 * l * l * (-1.2 * tau).exp() + 2.0 * (-1.5 * tau).exp()
    };
    2.0 * (1.0 + g(n)).ln() - (1.0 + g(2.0 * n)).ln()
}

/// Build channel outputs that carry a prescribed energy at every t*, with no fallback.
fn prescribed_channels(
    kind: &'static str,
    n: usize,
    energy_of: impl Fn(usize) -> Option<f64>,
    fell: bool,
) -> Vec<ChannelOut> {
    let mut out = Vec::with_capacity(n);
    for c in 0..n {
        let e = energy_of(c);
        // direct_kappa reads only slot 0. t' = 1 marks every class as fell back against t* = 2.
        let tp = e.map(|_| if fell { 1 } else { 2 });
        let energy = e.unwrap_or(0.0);
        out.push(ChannelOut {
            kind,
            class_index: c,
            et_full: Vec::new(),
            tprime: vec![tp],
            energy_full: vec![energy],
            sigma: vec![0.0],
            energy_jack: vec![vec![energy]],
        });
    }
    out
}

fn direct_kappa(
    l: usize,
    tau: f64,
    kind: SynthKind,
    model: Model,
    rests: (f64, f64, f64),
    m_e: Option<f64>,
    fell: bool,
    p2: &[f64],
) -> (f64, Parts) {
    let (g_keys, g_mult) = enumerate_classes(l, 3);
    let (p_keys, p_mult) = enumerate_classes(l, 2);
    let g_fit = prescribed_channels("G", g_keys.len(), |c| Some(synth_energy(kind, "G", &g_keys[c], l, rests)), fell);
    let p_fit = prescribed_channels("P", p_keys.len(), |c| Some(synth_energy(kind, "P", &p_keys[c], l, rests)), fell);
    let m0 = synth_energy(kind, "G", &g_keys[0], l, rests);
    let e_t = synth_energy(kind, "P", &p_keys[0], l, rests);
    let view = FitView {
        g_keys: &g_keys,
        g_mult: &g_mult,
        g_fit: &g_fit,
        p_keys: &p_keys,
        p_mult: &p_mult,
        p_fit: &p_fit,
        t_idx: 0,
        tstar: 2,
        sample: 0,
        m0,
        e_t,
        m_e,
    };
    // tstar is only used for the fell_back comparison against t'. prescribed_channels
    // sets t' = 1 when fell, so t* = 2 marks every class as fell back.
    contribute(&view, model, l, tau, p2)
}

/// YM-N25 direct path: L = 12, n = 6, continuum rests 1.17, 1.32, 1.80.
fn direct_n25(kind: SynthKind, model: Model, m_e: Option<f64>, fell: bool, p2: &[f64]) -> (f64, Parts) {
    direct_kappa(12, 6.0, kind, model, (1.17, 1.32, 1.80), m_e, fell, p2)
}

fn reduce6(files: &[String]) -> Result<Output, String> {
    reduce(6, 8, files, &DEFAULT_T_STARS, N22_FLOOR)
}

fn free_boson(z: f64) -> (f64, f64) {
    let mut g1 = 0.0;
    let mut g2 = 0.0;
    let mut ell1 = 0.0;
    let mut ell2 = 0.0;
    let mut direct = 0.0;
    for k in -2000i32..=2000 {
        let w = (z * z + (PI * k as f64).powi(2)).sqrt();
        let q = (-w).exp();
        direct += ((1.0 + q) / (1.0 - q)).ln();
        let x1 = (-w).exp();
        let x2 = (-2.0 * w).exp();
        g1 += x1;
        g2 += x2;
        ell1 += -(-x1).ln_1p();
        ell2 += -(-x2).ln_1p();
    }
    let _ = (g1, g2);
    (2.0 * ell1 - ell2, direct)
}

fn gevp_masses(e0: f64, vacuum: bool) -> Vec<f64> {
    let amp = amplitude();
    let b = vacuum_b();
    let tmax = 12usize;
    let mut cs = Vec::new();
    for t in 0..=tmax {
        let mut c = [[0.0; 4]; 4];
        for i in 0..4 {
            for j in 0..4 {
                let mut v = corr_element(&amp, e0, t as f64, i, j);
                if vacuum {
                    v += b[i] * b[j];
                }
                c[i][j] = v;
            }
        }
        if vacuum {
            for i in 0..4 {
                for j in 0..4 {
                    c[i][j] -= b[i] * b[j];
                }
            }
        }
        cs.push(c);
    }
    let v = gevp(&cs[0], &cs[1]).expect("gevp");
    let mut masses = Vec::new();
    for t in 0..tmax {
        let e = eff_mass(project(&cs[t], &v), project(&cs[t + 1], &v)).unwrap();
        masses.push(e);
    }
    masses
}

fn rel_err(got: f64, expect: f64) -> f64 {
    (got - expect).abs() / expect.abs()
}

struct TempFiles(Vec<String>);
impl Drop for TempFiles {
    fn drop(&mut self) {
        for p in &self.0 {
            let _ = std::fs::remove_file(p);
        }
    }
}

fn selfcheck() -> i32 {
    let mut ck = Checks::new();
    let p2 = two_color_partitions(STRING_CUTOFF);
    let expect_p2 = [1.0, 2.0, 5.0, 10.0, 20.0, 36.0, 65.0, 110.0, 185.0, 300.0];
    let p2_ok = expect_p2.iter().enumerate().all(|(i, e)| p2[i] == *e);
    ck.check(
        "partitions",
        p2_ok,
        format!("p2(0..9) = {:?}", &p2[..10]),
    );

    let (g_keys, g_mult) = enumerate_classes(12, 3);
    let (p_keys, p_mult) = enumerate_classes(12, 2);
    let gsum: usize = g_mult.iter().sum();
    let psum: usize = p_mult.iter().sum();
    ck.check(
        "classes",
        g_keys.len() == 84 && p_keys.len() == 28 && gsum == 1728 && psum == 144 && g_keys[0] == vec![0, 0, 0] && p_keys[0] == vec![0, 0],
        format!("G={} P={} sumG={gsum} sumP={psum}", g_keys.len(), p_keys.len()),
    );

    let et = 1.32;
    let sigma = tension(et, 12);
    let back = ((12.0 * sigma).powi(2) - (2.0 * PI / 3.0) * sigma).sqrt();
    ck.check("tension", (back - et).abs() < 1e-12, format!("sigma={sigma:.16e} back={back:.16e}"));

    let cont = e_cont(1.0, &[0, 0, 1], 12);
    let lat = e_lat(1.0, &[0, 0, 1], 12);
    ck.check(
        "dispersion",
        (cont - 1.128785045).abs() < 5e-10 && (lat - 1.106366058).abs() < 5e-10 && lat < cont,
        format!("cont={cont:.12} lat={lat:.12}"),
    );

    let mut n2 = 0i64;
    let mut n3 = 0i64;
    let mut flux_ok = true;
    for k1 in 0..12 {
        for _k3 in 0..12 {
            let k2 = (12 - k1) % 12;
            if (k1 + k2) % 12 != 0 {
                flux_ok = false;
            }
            n2 += 3;
        }
        for k2 in 0..12 {
            let k3 = (24 - k1 - k2) % 12;
            if (k1 + k2 + k3) % 12 != 0 {
                flux_ok = false;
            }
            n3 += 1;
        }
    }
    ck.check("flux-count", flux_ok && n2 == 3 * 144 && n3 == 144, format!("two_flux_states={n2} three_flux_states={n3}"));

    let (k5, d5) = free_boson(5.0);
    let (k6, d6) = free_boson(6.0);
    ck.check(
        "bose-identity-z5",
        (k5 - d5).abs() < 1e-12,
        format!("fock={k5:.16e} direct={d5:.16e}"),
    );
    ck.check(
        "bose-identity-z6",
        (k6 - d6).abs() < 1e-12,
        format!("fock={k6:.16e} direct={d6:.16e}"),
    );
    ck.check(
        "bose-example-z5",
        (k5 - 2.577978e-2).abs() < 5e-9,
        format!("kappa={k5:.10e} expect=2.577978e-2"),
    );
    ck.check(
        "bose-example-z6",
        (k6 - 1.027038e-2).abs() < 5e-9,
        format!("kappa={k6:.10e} expect=1.027038e-2"),
    );
    print!("INFO bose-z");
    let mut bose_digits_ok = true;
    for z in 2..=10 {
        let (k, d) = free_boson(z as f64);
        if (k - d).abs() > 1e-12 {
            bose_digits_ok = false;
        }
        print!(" {z}:{k:.6e}");
    }
    println!();
    ck.check("bose-z2-to-10", bose_digits_ok, "Fock ell matches the direct sum at z=2..10");

    let m = [
        [4.0, 1.0, 0.5, 0.0],
        [1.0, 3.0, 0.2, 0.1],
        [0.5, 0.2, 2.0, 0.3],
        [0.0, 0.1, 0.3, 1.0],
    ];
    let w = largest_eigenvector(m);
    let mut mw = [0.0; 4];
    for i in 0..4 {
        for j in 0..4 {
            mw[i] += m[i][j] * w[j];
        }
    }
    let lambda: f64 = (0..4).map(|i| w[i] * mw[i]).sum();
    let mut resid = 0.0;
    let mut wnorm = 0.0;
    for i in 0..4 {
        resid += (mw[i] - lambda * w[i]).powi(2);
        wnorm += w[i] * w[i];
    }
    ck.check(
        "jacobi",
        resid.sqrt() < 1e-10 && (wnorm - 1.0).abs() < 1e-10,
        format!("lambda={lambda:.12} residual={:.3e} norm={wnorm:.12}", resid.sqrt()),
    );

    let mut gevp_ok = true;
    let mut gevp_detail = String::new();
    for &(e0, vac) in &[(1.0, false), (1.0, true), (1.2, false), (1.5, false), (4.8, false)] {
        let masses = gevp_masses(e0, vac);
        let max_rel = masses.iter().map(|e| rel_err(*e, e0)).fold(0.0, f64::max);
        if max_rel > 1e-10 {
            gevp_ok = false;
        }
        gevp_detail.push_str(&format!(" E={e0} vac={vac} max_rel={max_rel:.3e};"));
    }
    ck.check("gevp", gevp_ok, gevp_detail);

    let closed = flat_closed_form(12.0, 6.0);
    let (flat_m0, _) = direct_n25(SynthKind::Flat, Model::M0, Some(1.5), false, &p2);
    ck.check(
        "flat-m0-direct",
        (flat_m0 - closed).abs() < 1e-12 && (closed - 3.436895262).abs() < 5e-10,
        format!("kappa={flat_m0:.16} closed={closed:.16}"),
    );

    let (c_m0, _) = direct_n25(SynthKind::Cont, Model::M0, Some(1.80), false, &p2);
    let (c_ma, parts_ma) = direct_n25(SynthKind::Cont, Model::Ma, Some(1.80), false, &p2);
    let (c_mb, _) = direct_n25(SynthKind::Cont, Model::Mb, Some(1.80), false, &p2);
    println!(
        "INFO continuum direct M0={c_m0:.16} MA={c_ma:.16} MB={c_mb:.16}"
    );
    println!(
        "INFO MA parts g(6): G={:.6e} P={:.6e} E={:.6e} T2={:.6e} moving={:.6e} star={:.6e} pseudo={:.6e} strings={:.6e} two={:.6e} three={:.6e}",
        parts_ma.measured_g.g1,
        parts_ma.measured_p.g1,
        parts_ma.measured_e.g1,
        parts_ma.t2.g1,
        parts_ma.moving.g1,
        parts_ma.star.g1,
        parts_ma.pseudo.g1,
        parts_ma.strings.g1,
        parts_ma.two_flux.g1,
        parts_ma.three_flux.g1
    );
    let string_kappa = 2.0 * parts_ma.strings.ell1 - parts_ma.strings.ell2;
    let two_kappa = 2.0 * parts_ma.two_flux.ell1 - parts_ma.two_flux.ell2;
    println!(
        "INFO MA strings g6={:.10e} ell6={:.10e} kappa={:.10e}; two-flux g6={:.10e} ell6={:.10e} kappa={:.10e}",
        parts_ma.strings.g1,
        parts_ma.strings.ell1,
        string_kappa,
        parts_ma.two_flux.g1,
        parts_ma.two_flux.ell1,
        two_kappa
    );
    // Registration addendum A5, printed to 7 significant digits. Compared as g(6),
    // as the Bose ell(6), and as the additive kappa piece; the matching one is recorded in NOTES.
    let string_ref = 2.007928e-3;
    let two_ref = 1.575255e-4;
    println!(
        "INFO A5 ratios strings g/ell/kappa over ref: {:.6} {:.6} {:.6}; two-flux: {:.6} {:.6} {:.6}",
        parts_ma.strings.g1 / string_ref,
        parts_ma.strings.ell1 / string_ref,
        string_kappa / string_ref,
        parts_ma.two_flux.g1 / two_ref,
        parts_ma.two_flux.ell1 / two_ref,
        two_kappa / two_ref
    );

    let reg_m0 = 0.0338422637;
    let reg_ma = 0.0436068944;
    let reg_mb = 0.0762043356;
    ck.check("cont-m0-direct", (c_m0 - reg_m0).abs() < 5e-11, format!("got={c_m0:.16}"));
    ck.check("cont-ma-direct", (c_ma - reg_ma).abs() < 5e-11, format!("got={c_ma:.16}"));
    ck.check("cont-mb-direct", (c_mb - reg_mb).abs() < 5e-11, format!("got={c_mb:.16}"));

    // Fallback and unmeasured-E logic, against the same contribute().
    let (mb_fell, _) = direct_n25(SynthKind::Cont, Model::Mb, Some(1.80), true, &p2);
    let (ma_fell, _) = direct_n25(SynthKind::Cont, Model::Ma, Some(1.80), true, &p2);
    ck.check(
        "fallback-ma-unchanged",
        (ma_fell - c_ma).abs() < 1e-12,
        format!("MA fell={ma_fell:.16} MA={c_ma:.16}"),
    );
    ck.check(
        "fallback-mb-moves",
        (mb_fell - c_mb).abs() > 1e-6,
        format!("MB fell={mb_fell:.16} MB={c_mb:.16}"),
    );
    let (ma_none, _) = direct_n25(SynthKind::Cont, Model::Ma, None, false, &p2);
    let (ma_145, _) = direct_n25(SynthKind::Cont, Model::Ma, Some(1.45 * 1.17), false, &p2);
    let (mb_none, _) = direct_n25(SynthKind::Cont, Model::Mb, None, false, &p2);
    let (mb_135, _) = direct_n25(SynthKind::Cont, Model::Mb, Some(1.35 * 1.17), false, &p2);
    let (mb_145, _) = direct_n25(SynthKind::Cont, Model::Mb, Some(1.45 * 1.17), false, &p2);
    ck.check("unmeasured-ma", (ma_none - ma_145).abs() < 1e-12, format!("none={ma_none:.16} at_1.45m0={ma_145:.16}"));
    ck.check("unmeasured-mb", (mb_none - mb_135).abs() < 1e-12, format!("none={mb_none:.16} at_1.35m0={mb_135:.16}"));
    ck.check(
        "unmeasured-mb-ratio",
        (mb_none - mb_145).abs() > 1e-6,
        format!("delta vs 1.45 m0 = {:.3e}", (mb_none - mb_145).abs()),
    );

    // Stream checks. Files are removed when `temps` drops.
    let mut temps = TempFiles(Vec::new());
    let flat_path = "tmp-n25-flat-disp.tsv".to_string();
    let cont_path = "tmp-n25-cont-disp.tsv".to_string();
    let zero_path = "tmp-n25-zeroe-disp.tsv".to_string();
    let fall_path = "tmp-n25-fallback-disp.tsv".to_string();
    let a_path = "tmp-n25-pool-a-disp.tsv".to_string();
    let b_path = "tmp-n25-pool-b-disp.tsv".to_string();
    let drop_path = "tmp-n25-drop-disp.tsv".to_string();
    for p in [&flat_path, &cont_path, &zero_path, &fall_path, &a_path, &b_path, &drop_path] {
        temps.0.push(p.clone());
    }
    let base = SynthOpt {
        kind: SynthKind::Flat,
        bins: 16,
        count: 100,
        vacuum: true,
        zero_from_t: None,
        zero_e: false,
        l: 12,
        m0: 1.17,
        e_t: 1.32,
        m_e: 1.80,
    };
    if let Err(e) = write_synth(&flat_path, &base) {
        ck.check("write-flat", false, e);
        return 1;
    }
    if let Err(e) = write_synth(&cont_path, &SynthOpt { kind: SynthKind::Cont, ..base }) {
        ck.check("write-cont", false, e);
        return 1;
    }
    if let Err(e) = write_synth(&zero_path, &SynthOpt { zero_e: true, ..base }) {
        ck.check("write-zeroe", false, e);
        return 1;
    }
    if let Err(e) = write_synth(
        &fall_path,
        &SynthOpt { kind: SynthKind::Cont, vacuum: false, zero_from_t: Some(3), ..base },
    ) {
        ck.check("write-fallback", false, e);
        return 1;
    }
    if let Err(e) = write_synth(&a_path, &SynthOpt { bins: 8, ..base }) {
        ck.check("write-pool", false, e);
        return 1;
    }
    if let Err(e) = write_synth(&b_path, &SynthOpt { bins: 8, ..base }) {
        ck.check("write-pool-b", false, e);
        return 1;
    }
    if let Err(e) = write_synth(&drop_path, &SynthOpt { bins: 17, ..base }) {
        ck.check("write-drop", false, e);
        return 1;
    }
    // Truncated tail and a partial block must not change the flat reduction.
    {
        let mut f = std::fs::OpenOptions::new().append(true).open(&flat_path).unwrap();
        writeln!(f, "G\t99\t0\t100\t1.0").unwrap();
        writeln!(f, "this line does not parse").unwrap();
        write!(f, "P\t100\t0\t100\t1.0\t2.0").unwrap();
    }

    match reduce6(&[flat_path.clone()]) {
        Ok(out) => check_stream(&mut ck, "stream-flat", &out, SynthKind::Flat, &[(Model::M0, closed)]),
        Err(e) => ck.check("stream-flat", false, e),
    }
    match reduce6(&[cont_path.clone()]) {
        Ok(out) => check_stream(
            &mut ck,
            "stream-cont",
            &out,
            SynthKind::Cont,
            &[(Model::M0, reg_m0), (Model::Ma, reg_ma), (Model::Mb, reg_mb)],
        ),
        Err(e) => ck.check("stream-cont", false, e),
    }
    match reduce6(&[a_path.clone(), b_path.clone()]) {
        Ok(out) => {
            let k = variant_of(&out, 2, Model::M0);
            let bins_ok = out.stderr_lines.iter().all(|s| s.contains("complete_bins=8") && s.contains("group_size=1"));
            ck.check(
                "stream-pool",
                bins_ok && (k - closed).abs() < 1e-10 && out.label == "ESTIMATE_ABOVE_1/45",
                format!("kappa={k:.16} {}", out.stderr_lines.join(" | ")),
            );
        }
        Err(e) => ck.check("stream-pool", false, e),
    }
    match reduce6(&[drop_path.clone()]) {
        Ok(out) => {
            let k = variant_of(&out, 2, Model::M0);
            let meta_ok = out.stderr_lines.iter().any(|s| s.contains("complete_bins=17") && s.contains("group_size=2"));
            ck.check(
                "stream-drop-tail",
                meta_ok && (k - closed).abs() < 1e-10,
                format!("kappa={k:.16} {}", out.stderr_lines.join(" | ")),
            );
        }
        Err(e) => ck.check("stream-drop-tail", false, e),
    }
    match reduce6(&[zero_path.clone()]) {
        Ok(out) => {
            let e_missing = out.channels.last().unwrap().tprime.as_slice() == [None, None];
            let (expect_ma, _) = direct_n25(SynthKind::Flat, Model::Ma, None, false, &p2);
            let (expect_mb, _) = direct_n25(SynthKind::Flat, Model::Mb, None, false, &p2);
            let ma = variant_of(&out, 2, Model::Ma);
            let mb = variant_of(&out, 2, Model::Mb);
            // Anchors are the flat spectrum, so G2 passes and the E channel is unmeasured.
            ck.check(
                "stream-zero-e",
                e_missing && out.g2 && (ma - expect_ma).abs() < 1e-9 && (mb - expect_mb).abs() < 1e-9,
                format!("MA={ma:.16} expect={expect_ma:.16} MB={mb:.16} expect={expect_mb:.16} label={}", out.label),
            );
        }
        Err(e) => ck.check("stream-zero-e", false, e),
    }
    match reduce6(&[fall_path.clone()]) {
        Ok(out) => {
            let energies_ok = stream_energies_ok(
                &out,
                12,
                (1.17, 1.32, 1.80),
                SynthKind::Cont,
                &DEFAULT_T_STARS,
                &[1, 1],
            )
            .is_ok();
            let (expect_ma, _) = direct_n25(SynthKind::Cont, Model::Ma, Some(1.80), true, &p2);
            let (expect_mb, _) = direct_n25(SynthKind::Cont, Model::Mb, Some(1.80), true, &p2);
            let ma = variant_of(&out, 2, Model::Ma);
            let mb = variant_of(&out, 2, Model::Mb);
            let ma3 = variant_of(&out, 3, Model::Ma);
            ck.check(
                "stream-fallback",
                energies_ok && out.g2 && (ma - expect_ma).abs() < 1e-9 && (mb - expect_mb).abs() < 1e-9 && (ma - reg_ma).abs() < 5e-10 && (ma3 - ma).abs() < 1e-12,
                format!("t' energies_ok={energies_ok} MA={ma:.16} MB={mb:.16} expect_MB={expect_mb:.16} label={}", out.label),
            );
        }
        Err(e) => ck.check("stream-fallback", false, e),
    }

    // A stream without the E header is rejected.
    let bad = "tmp-n25-bad-disp.tsv";
    temps.0.push(bad.to_string());
    {
        let mut f = File::create(bad).unwrap();
        writeln!(f, "# dispersion_scan L=12 T=24 beta=2.3235 therm=0 meas=1 every=1 seed=1 bin=1 tmax=12 levels=0,4,8,16").unwrap();
        writeln!(f, "# G 0 0 0 0 1").unwrap();
        writeln!(f, "G\t0\t0\t1\t0").unwrap();
    }
    match reduce6(&[bad.to_string()]) {
        Err(e) => ck.check("missing-e-header", e.contains("E 0 2"), e),
        Ok(_) => ck.check("missing-e-header", false, "reduction succeeded"),
    }

    if let Err(e) = n26_checks(&mut ck, &p2, &mut temps, &flat_path) {
        ck.check("n26-checks", false, e);
    }

    println!("CHECKS_FAILED {}", ck.failed);
    if ck.failed == 0 { 0 } else { 1 }
}

fn variant_of(out: &Output, tstar: usize, model: Model) -> f64 {
    out.variants.iter().find(|v| v.0 == tstar && v.1 == model).map(|v| v.2).unwrap_or(f64::NAN)
}

fn stream_energies_ok(
    out: &Output,
    l: usize,
    rests: (f64, f64, f64),
    kind: SynthKind,
    t_stars: &[usize],
    expect_tprime: &[usize],
) -> Result<(), String> {
    let (g_keys, _) = enumerate_classes(l, 3);
    let (p_keys, _) = enumerate_classes(l, 2);
    let mut worst = 0.0;
    let mut worst_where = String::new();
    for ch in &out.channels {
        let expect = if ch.kind == "G" {
            synth_energy(kind, "G", &g_keys[ch.class_index], l, rests)
        } else if ch.kind == "P" {
            synth_energy(kind, "P", &p_keys[ch.class_index], l, rests)
        } else {
            synth_energy(kind, "E", &[], l, rests)
        };
        for (t_idx, &tstar) in t_stars.iter().enumerate() {
            if ch.tprime[t_idx] != Some(expect_tprime[t_idx]) {
                return Err(format!(
                    "{} class {} t*={tstar} t'={:?} expected {}",
                    ch.kind,
                    ch.class_index,
                    ch.tprime[t_idx],
                    expect_tprime[t_idx]
                ));
            }
            let err = rel_err(ch.energy_full[t_idx], expect);
            if err > worst {
                worst = err;
                worst_where = format!("{} class {} t*={tstar}", ch.kind, ch.class_index);
            }
            if err > 1e-8 {
                return Err(format!("{worst_where} rel={err:.3e} got={} expect={expect}", ch.energy_full[t_idx]));
            }
            if !(ch.sigma[t_idx] < 1e-8) {
                return Err(format!("{} class {} sigma={}", ch.kind, ch.class_index, ch.sigma[t_idx]));
            }
        }
        for (t, e) in ch.et_full.iter().enumerate() {
            let higher_must_be_missing = expect_tprime[0] == 1 && t >= 2;
            if higher_must_be_missing {
                if e.is_some() {
                    return Err(format!("{} class {} t={t} defined, expected undefined", ch.kind, ch.class_index));
                }
                continue;
            }
            match e {
                Some(v) if rel_err(*v, expect) <= 1e-8 => {
                    let err = rel_err(*v, expect);
                    if err > worst {
                        worst = err;
                        worst_where = format!("{} class {} t={t}", ch.kind, ch.class_index);
                    }
                }
                Some(v) => {
                    return Err(format!(
                        "{} class {} t={t} rel={:.3e} got={v} expect={expect}",
                        ch.kind,
                        ch.class_index,
                        rel_err(*v, expect)
                    ));
                }
                None => return Err(format!("{} class {} t={t} undefined", ch.kind, ch.class_index)),
            }
        }
    }
    Ok(())
}

fn check_stream(ck: &mut Checks, name: &str, out: &Output, kind: SynthKind, kappas: &[(Model, f64)]) {
    check_stream_at(
        ck,
        name,
        out,
        12,
        (1.17, 1.32, 1.80),
        kind,
        &DEFAULT_T_STARS,
        kappas,
        5e-10,
        "ESTIMATE_ABOVE_1/45",
        "ABOVE",
    );
}

fn check_stream_at(
    ck: &mut Checks,
    name: &str,
    out: &Output,
    l: usize,
    rests: (f64, f64, f64),
    kind: SynthKind,
    t_stars: &[usize],
    kappas: &[(Model, f64)],
    kappa_tol: f64,
    expect_label: &str,
    expect_80: &str,
) {
    let expect_tp: Vec<usize> = t_stars.to_vec();
    let energies = stream_energies_ok(out, l, rests, kind, t_stars, &expect_tp);
    let energies_ok = energies.is_ok();
    let mut kappa_ok = true;
    let mut detail = String::new();
    for &(model, expect) in kappas {
        for &tstar in t_stars {
            let got = variant_of(out, tstar, model);
            let err = (got - expect).abs();
            if err > kappa_tol {
                kappa_ok = false;
            }
            detail.push_str(&format!(" {} t*={tstar} {got:.12} err={err:.3e};", model.name()));
        }
    }
    let label_ok = out.label == expect_label;
    let bins_ok = out.stderr_lines.iter().any(|s| s.contains("complete_bins=16") && s.contains("group_size=2"));
    for line in &out.stdout_lines {
        if line.starts_with("VARIANT") || line.starts_with("INTERVAL") || line.starts_with("LABEL") || line.starts_with("COMPARE") {
            println!("  {line}");
        }
    }
    for line in &out.stderr_lines {
        println!("  stderr {line}");
    }
    let energy_msg = match &energies {
        Ok(()) => "ok".to_string(),
        Err(e) => e.clone(),
    };
    ck.check(
        name,
        energies_ok && kappa_ok && label_ok && bins_ok && out.compare_80 == expect_80,
        format!("energies={energy_msg} label={} compare={} {detail}", out.label, out.compare_80),
    );
}

fn binom(n: usize, k: usize) -> usize {
    let mut c = 1usize;
    for i in 0..k {
        c = c * (n - i) / (i + 1);
    }
    c
}

fn flux_counts(l: usize) -> (i64, i64, bool) {
    let mut n2 = 0i64;
    let mut n3 = 0i64;
    let mut ok = true;
    for k1 in 0..l {
        for _k3 in 0..l {
            let k2 = (l - k1) % l;
            if (k1 + k2) % l != 0 {
                ok = false;
            }
            n2 += 3;
        }
        for k2 in 0..l {
            let k3 = (2 * l - k1 - k2) % l;
            if (k1 + k2 + k3) % l != 0 {
                ok = false;
            }
            n3 += 1;
        }
    }
    (n2, n3, ok)
}

fn opt_for(kind: SynthKind, l: usize, m0: f64, e_t: f64, m_e: f64) -> SynthOpt {
    SynthOpt {
        kind,
        bins: 16,
        count: 100,
        vacuum: true,
        zero_from_t: None,
        zero_e: false,
        l,
        m0,
        e_t,
        m_e,
    }
}

struct CrossOut {
    status: &'static str,
    x_star: Option<f64>,
    sigma: Option<f64>,
    mark_a: f64,
    mark_b: Option<f64>,
    downward: usize,
    upward: usize,
}

fn parse_line(text: &str) -> Result<f64, String> {
    let v = if let Some((p, q)) = text.split_once('/') {
        let p: f64 = p.trim().parse().map_err(|_| format!("bad line numerator `{p}`"))?;
        let q: f64 = q.trim().parse().map_err(|_| format!("bad line denominator `{q}`"))?;
        if q == 0.0 {
            return Err("line denominator is 0".to_string());
        }
        p / q
    } else {
        text.trim().parse::<f64>().map_err(|_| format!("bad line `{text}`"))?
    };
    if !(v.is_finite() && v > 0.0) {
        return Err("line must be positive and finite".to_string());
    }
    Ok(v)
}

fn parse_xks(text: &str) -> Result<(f64, f64, f64), String> {
    let bits: Vec<&str> = text.split(':').collect();
    if bits.len() != 3 {
        return Err(format!("point `{text}` is not x:kappa:sigma"));
    }
    let x: f64 = bits[0].parse().map_err(|_| format!("bad x in `{text}`"))?;
    let k: f64 = bits[1].parse().map_err(|_| format!("bad kappa in `{text}`"))?;
    let s: f64 = bits[2].parse().map_err(|_| format!("bad sigma in `{text}`"))?;
    Ok((x, k, s))
}

fn parse_ks(text: &str) -> Result<(f64, f64), String> {
    let bits: Vec<&str> = text.split(':').collect();
    if bits.len() != 2 {
        return Err(format!("`{text}` is not kappa:sigma"));
    }
    let k: f64 = bits[0].parse().map_err(|_| format!("bad kappa in `{text}`"))?;
    let s: f64 = bits[1].parse().map_err(|_| format!("bad sigma in `{text}`"))?;
    Ok((k, s))
}

/// Log-linear interpolation. `None` when kappa does not strictly decrease.
fn extrapolate(p0: (f64, f64, f64), p1: (f64, f64, f64), line: f64) -> Option<(f64, f64)> {
    if !(p0.1 > p1.1) {
        return None;
    }
    let a = p0.1.ln();
    let b = p1.1.ln();
    let l = line.ln();
    let den = a - b;
    if !(den > 0.0) || !den.is_finite() {
        return None;
    }
    let dx = p1.0 - p0.0;
    let x_star = p0.0 + dx * (a - l) / den;
    let term1 = (l - b) * p0.2 / p0.1;
    let term2 = (a - l) * p1.2 / p1.1;
    let sigma = dx / (den * den) * (term1 * term1 + term2 * term2).sqrt();
    if x_star.is_finite() && sigma.is_finite() {
        Some((x_star, sigma))
    } else {
        None
    }
}

fn crossover(line: f64, points_in: &[(f64, f64, f64)]) -> Result<CrossOut, String> {
    if !(line.is_finite() && line > 0.0) {
        return Err("line must be a positive finite number".to_string());
    }
    if points_in.len() < 2 {
        return Err("crossover needs at least two points".to_string());
    }
    for &(x, k, s) in points_in {
        if !x.is_finite() || !k.is_finite() || !s.is_finite() {
            return Err("point values must be finite".to_string());
        }
        if k <= 0.0 {
            return Err("kappa must be positive".to_string());
        }
        if s < 0.0 {
            return Err("sigma must be >= 0".to_string());
        }
    }
    let mut points = points_in.to_vec();
    points.sort_by(|u, v| u.0.partial_cmp(&v.0).unwrap());
    let mut downward = 0usize;
    let mut upward = 0usize;
    for w in points.windows(2) {
        if w[0].1 > line && w[1].1 <= line {
            downward += 1;
        } else if w[0].1 < line && w[1].1 >= line {
            upward += 1;
        }
    }
    if points[0].1 <= line {
        let ext = extrapolate(points[0], points[1], line);
        return Ok(CrossOut {
            status: "FIRST_AT_OR_BELOW",
            x_star: ext.map(|p| p.0),
            sigma: ext.map(|p| p.1),
            mark_a: points[0].0,
            mark_b: None,
            downward,
            upward,
        });
    }
    if let Some(i) = (0..points.len() - 1).find(|&i| points[i].1 > line && points[i + 1].1 <= line) {
        let ext = extrapolate(points[i], points[i + 1], line).ok_or_else(|| "crossover formula failed".to_string())?;
        return Ok(CrossOut {
            status: "BRACKETED",
            x_star: Some(ext.0),
            sigma: Some(ext.1),
            mark_a: points[i].0,
            mark_b: Some(points[i + 1].0),
            downward,
            upward,
        });
    }
    let n = points.len();
    let ext = extrapolate(points[n - 2], points[n - 1], line);
    Ok(CrossOut {
        status: "NO_POINT_BELOW",
        x_star: ext.map(|p| p.0),
        sigma: ext.map(|p| p.1),
        mark_a: points[n - 1].0,
        mark_b: None,
        downward,
        upward,
    })
}

fn format_crossover(c: &CrossOut) -> Vec<String> {
    let mut lines = Vec::new();
    lines.push(format!("CROSSOVER status {}", c.status));
    match c.status {
        "BRACKETED" => lines.push(format!(
            "CROSSOVER between {} {}",
            fmt_num(c.mark_a),
            fmt_num(c.mark_b.unwrap())
        )),
        "NO_POINT_BELOW" => lines.push(format!("CROSSOVER exceeds {}", fmt_num(c.mark_a))),
        _ => lines.push(format!("CROSSOVER at_or_below {}", fmt_num(c.mark_a))),
    }
    match (c.x_star, c.sigma) {
        (Some(x), Some(s)) => {
            lines.push(format!("CROSSOVER x* {}", fmt_num(x)));
            lines.push(format!("CROSSOVER sigma {}", fmt_num(s)));
        }
        _ => lines.push("CROSSOVER extrapolation none".to_string()),
    }
    lines.push(format!("CROSSOVER downward {}", c.downward));
    lines.push(format!("CROSSOVER crossings {}", c.downward + c.upward));
    lines
}

fn regulator_z(k1: f64, s1: f64, k2: f64, s2: f64) -> f64 {
    let d = (s1 * s1 + s2 * s2).sqrt();
    if d == 0.0 {
        if k1 == k2 {
            0.0
        } else if k1 > k2 {
            f64::INFINITY
        } else {
            f64::NEG_INFINITY
        }
    } else {
        (k1 - k2) / d
    }
}

fn regulator(pairs: &[(f64, f64)]) -> Result<(Vec<f64>, bool), String> {
    if pairs.len() < 2 || pairs.len() % 2 != 0 {
        return Err("regulator takes an even number of kappa:sigma values, at least one pair".to_string());
    }
    for &(k, s) in pairs {
        if !k.is_finite() || !s.is_finite() || s < 0.0 {
            return Err("kappa and sigma must be finite and sigma >= 0".to_string());
        }
    }
    let mut zs = Vec::new();
    for chunk in pairs.chunks(2) {
        zs.push(regulator_z(chunk[0].0, chunk[0].1, chunk[1].0, chunk[1].1));
    }
    let consistent = zs.iter().all(|z| z.is_finite() && z.abs() <= 3.0);
    Ok((zs, consistent))
}

fn format_regulator(zs: &[f64], consistent: bool) -> Vec<String> {
    let mut lines: Vec<String> = zs.iter().map(|z| format!("REGULATOR z {}", fmt_num(*z))).collect();
    lines.push(format!("REGULATOR {}", if consistent { "CONSISTENT" } else { "DIFFERS" }));
    lines
}

fn crossover_cli(args: &[String]) -> i32 {
    if args.len() < 4 {
        eprintln!("usage: reduce_independent crossover <line> <x:kappa:sigma> ...");
        return 2;
    }
    let line = match parse_line(&args[2]) {
        Ok(v) => v,
        Err(e) => {
            eprintln!("error: {e}");
            return 2;
        }
    };
    let mut pts = Vec::new();
    for a in &args[3..] {
        match parse_xks(a) {
            Ok(p) => pts.push(p),
            Err(e) => {
                eprintln!("error: {e}");
                return 2;
            }
        }
    }
    match crossover(line, &pts) {
        Ok(c) => {
            for line in format_crossover(&c) {
                println!("{line}");
            }
            0
        }
        Err(e) => {
            eprintln!("error: {e}");
            2
        }
    }
}

fn regulator_cli(args: &[String]) -> i32 {
    if args.len() < 4 {
        eprintln!("usage: reduce_independent regulator <kappa:sigma> <kappa:sigma> ...");
        return 2;
    }
    let mut pairs = Vec::new();
    for a in &args[2..] {
        match parse_ks(a) {
            Ok(p) => pairs.push(p),
            Err(e) => {
                eprintln!("error: {e}");
                return 2;
            }
        }
    }
    match regulator(&pairs) {
        Ok((zs, ok)) => {
            for line in format_regulator(&zs, ok) {
                println!("{line}");
            }
            0
        }
        Err(e) => {
            eprintln!("error: {e}");
            2
        }
    }
}

fn synth_cli(args: &[String]) -> i32 {
    if args.len() < 4 {
        eprintln!("usage: reduce_independent synth <flat|cont> <path> [bins [L [m0 eT mE]]]");
        return 2;
    }
    let kind = match args[2].as_str() {
        "flat" => SynthKind::Flat,
        "cont" => SynthKind::Cont,
        _ => {
            eprintln!("synth kind must be flat or cont");
            return 2;
        }
    };
    let bins: usize = if args.len() >= 5 {
        match args[4].parse() {
            Ok(v) if v >= 1 => v,
            _ => {
                eprintln!("error: bins must be a positive integer");
                return 2;
            }
        }
    } else {
        16
    };
    let l: usize = if args.len() >= 6 {
        match args[5].parse() {
            Ok(v) if v >= 2 && v % 2 == 0 => v,
            _ => {
                eprintln!("error: L must be an even integer >= 2");
                return 2;
            }
        }
    } else {
        12
    };
    let m0 = if args.len() >= 7 { args[6].parse().unwrap_or(1.17) } else { 1.17 };
    let e_t = if args.len() >= 8 { args[7].parse().unwrap_or(1.32) } else { 1.32 };
    let m_e = if args.len() >= 9 { args[8].parse().unwrap_or(1.80) } else { 1.80 };
    let opt = SynthOpt {
        kind,
        bins,
        count: 100,
        vacuum: true,
        zero_from_t: None,
        zero_e: false,
        l,
        m0,
        e_t,
        m_e,
    };
    match write_synth(&args[3], &opt) {
        Ok(()) => 0,
        Err(e) => {
            eprintln!("error: {e}");
            1
        }
    }
}

fn seven_digits(got: f64, expect: f64) -> bool {
    format!("{got:.6e}") == format!("{expect:.6e}")
}

fn touch_header(path: &str, l: usize, t_extent: usize, tmax: usize) -> Result<(), String> {
    let mut f = File::create(path).map_err(|e| format!("{path}: {e}"))?;
    writeln!(
        f,
        "# dispersion_scan L={l} T={t_extent} beta=2.3235 therm=0 meas=1 every=1 seed=1 bin=1 tmax={tmax} levels=0,4,8,16"
    )
    .map_err(|e| e.to_string())?;
    writeln!(f, "# E 0 2").map_err(|e| e.to_string())?;
    writeln!(f, "G\t0\t0\t1\t0").map_err(|e| e.to_string())?;
    Ok(())
}

fn lines_with<'a>(lines: &'a [String], prefixes: &[&str]) -> Vec<&'a str> {
    lines.iter().filter(|l| prefixes.iter().any(|p| l.starts_with(p))).map(|s| s.as_str()).collect()
}

fn n26_checks(ck: &mut Checks, p2: &[f64], temps: &mut TempFiles, flat12: &str) -> Result<(), String> {
    for &(l, eg, ep) in &[(12usize, 84usize, 28usize), (14, 120, 36), (16, 165, 45)] {
        let (g, gm) = enumerate_classes(l, 3);
        let (p, pm) = enumerate_classes(l, 2);
        let gsum: usize = gm.iter().sum();
        let psum: usize = pm.iter().sum();
        let ok = g.len() == eg
            && p.len() == ep
            && g.len() == binom(l / 2 + 3, 3)
            && p.len() == binom(l / 2 + 2, 2)
            && gsum == l * l * l
            && psum == l * l
            && g[0] == vec![0, 0, 0]
            && p[0] == vec![0, 0];
        ck.check(
            &format!("classes-L{l}"),
            ok,
            format!("G={} P={} sumG={gsum} sumP={psum} binom {} {}", g.len(), p.len(), binom(l / 2 + 3, 3), binom(l / 2 + 2, 2)),
        );
        let (n2, n3, flux_ok) = flux_counts(l);
        ck.check(
            &format!("flux-L{l}"),
            flux_ok && n2 == 3 * (l * l) as i64 && n3 == (l * l) as i64,
            format!("two_flux_states={n2} three_flux_states={n3}"),
        );
    }

    for &(l, et) in &[(14usize, 1.534720f64), (16, 1.774877), (16, 0.968203)] {
        let sigma = tension(et, l);
        let back = ((l as f64 * sigma).powi(2) - (2.0 * PI / 3.0) * sigma).sqrt();
        ck.check(
            &format!("tension-L{l}-{et}"),
            (back - et).abs() < 1e-12,
            format!("sigma={sigma:.16e} back={back:.16e}"),
        );
    }

    let closed14 = flat_closed_form(14.0, 7.0);
    let closed16 = flat_closed_form(16.0, 8.0);
    println!("INFO closed L14 {closed14:.16e} L16 {closed16:.16e}");
    ck.check(
        "closed-14",
        (closed14 - 2.578623958259).abs() < 1e-12,
        format!("got={closed14:.16e}"),
    );
    ck.check(
        "closed-16",
        (closed16 - 1.772091588663).abs() < 1e-12,
        format!("got={closed16:.16e}"),
    );

    // Continuum direct path. Table values are the registered predict/stream figures.
    let specs = [
        ("a", 14usize, 7usize, 1.131500, 1.534720, 1.895900, 0.0112192426, 0.0120916793, 0.0153622956, "ESTIMATE_BELOW_1/45", "STRADDLES"),
        ("b", 16, 8, 1.131500, 1.774877, 1.895900, 0.0039806551, 0.0040945613, 0.0045717894, "ESTIMATE_BELOW_1/45", "BELOW"),
        ("c", 16, 8, 0.848625, 0.968203, 1.421925, 0.0402571902, 0.0489057313, 0.0613206310, "ESTIMATE_ABOVE_1/45", "ABOVE"),
    ];
    for &(tag, l, n, m0, et, me, t0, ta, tb, _label, _c80) in &specs {
        let rests = (m0, et, me);
        let (k0, _) = direct_kappa(l, n as f64, SynthKind::Cont, Model::M0, rests, Some(me), false, p2);
        let (ka, pa) = direct_kappa(l, n as f64, SynthKind::Cont, Model::Ma, rests, Some(me), false, p2);
        let (kb, pb) = direct_kappa(l, n as f64, SynthKind::Cont, Model::Mb, rests, Some(me), false, p2);
        println!("INFO direct-{tag} M0={k0:.16e} MA={ka:.16e} MB={kb:.16e}");
        let tol = 5e-10;
        ck.check(&format!("direct-{tag}-M0"), (k0 - t0).abs() < tol, format!("got={k0:.16e} table={t0:.10e} abs={}", (k0 - t0).abs()));
        ck.check(&format!("direct-{tag}-MA"), (ka - ta).abs() < tol, format!("got={ka:.16e} table={ta:.10e} abs={}", (ka - ta).abs()));
        ck.check(&format!("direct-{tag}-MB"), (kb - tb).abs() < tol, format!("got={kb:.16e} table={tb:.10e} abs={}", (kb - tb).abs()));
        let _ = (pa, pb);
    }

    // Parts of g(n) at (a) and (c), seven significant digits. g1 is the Boltzmann weight at tau = n.
    check_parts_ac(ck, p2);

    // Crossover and regulator, including the registered examples.
    let line = parse_line("1/45").unwrap();
    ck.check("parse-1/45", line == 1.0 / 45.0, format!("{line:.16e}"));
    let bracket_pts = [
        (2.05, 0.04, 0.001),
        (2.391667, 0.012, 0.0005),
        (2.733333, 0.004, 0.0003),
    ];
    let bracket = crossover(line, &bracket_pts).unwrap();
    let bx = bracket.x_star.unwrap();
    let bs = bracket.sigma.unwrap();
    println!("INFO crossover bracket x*={bx:.16e} sigma={bs:.16e} status={}", bracket.status);
    ck.check(
        "crossover-bracket",
        bracket.status == "BRACKETED"
            && bracket.downward == 1
            && bracket.upward == 0
            && bracket.mark_a == 2.05
            && bracket.mark_b == Some(2.391667)
            && (bx - 2.2168038561299137).abs() < 1e-12
            && (bs - 6.819664135193639e-3).abs() < 1e-12
            && (bx - 2.216804).abs() < 5e-7
            && (bs - 0.006820).abs() < 5e-7,
        format!("x*={bx:.16e} sigma={bs:.16e} down={} up={}", bracket.downward, bracket.upward),
    );
    let text = format_crossover(&bracket);
    ck.check(
        "crossover-bracket-text",
        text.iter().any(|l| l.contains("BRACKETED")) && text.iter().any(|l| l.starts_with("CROSSOVER x*")),
        text.join(" | "),
    );
    let reversed = [bracket_pts[2], bracket_pts[0], bracket_pts[1]];
    let bracket2 = crossover(line, &reversed).unwrap();
    ck.check(
        "crossover-sorted",
        bracket2.x_star == bracket.x_star && bracket2.status == "BRACKETED",
        format!("{:?}", bracket2.x_star),
    );

    let extrap_pts = [(2.05, 0.04, 0.001), (2.39, 0.03, 0.001)];
    let extrap = crossover(line, &extrap_pts).unwrap();
    let ex = extrap.x_star.unwrap();
    let es = extrap.sigma.unwrap();
    println!("INFO crossover extrap x*={ex:.16e} sigma={es:.16e}");
    ck.check(
        "crossover-extrap",
        extrap.status == "NO_POINT_BELOW"
            && extrap.mark_a == 2.39
            && extrap.downward == 0
            && (ex - 2.7446816823290834).abs() < 1e-12
            && (es - 8.619137258452739e-2).abs() < 1e-12
            && (ex - 2.744682).abs() < 5e-7
            && (es - 0.086191).abs() < 5e-7,
        format!("x*={ex:.16e} sigma={es:.16e}"),
    );
    ck.check(
        "crossover-extrap-text",
        format_crossover(&extrap).iter().any(|l| l.contains("exceeds")),
        "exceeds line present",
    );

    let flat_pts = [(2.0, 0.03, 0.001), (2.5, 0.04, 0.001)];
    let none = crossover(line, &flat_pts).unwrap();
    ck.check(
        "crossover-none",
        none.status == "NO_POINT_BELOW" && none.x_star.is_none() && format_crossover(&none).iter().any(|l| l.contains("none")),
        format!("status={} x*={:?}", none.status, none.x_star),
    );

    let below_pts = [(2.0, 0.01, 0.001), (2.5, 0.005, 0.001)];
    let below = crossover(line, &below_pts).unwrap();
    ck.check(
        "crossover-first-below",
        below.status == "FIRST_AT_OR_BELOW" && below.mark_a == 2.0 && below.x_star.unwrap() < 2.0,
        format!("status={} x*={:?}", below.status, below.x_star),
    );
    let rising = [(2.0, 0.01, 0.001), (3.0, 0.05, 0.001)];
    let rising_c = crossover(line, &rising).unwrap();
    ck.check(
        "crossover-first-below-rising",
        rising_c.status == "FIRST_AT_OR_BELOW" && rising_c.x_star.is_none() && rising_c.downward == 0 && rising_c.upward == 1,
        format!("status={} down={} up={}", rising_c.status, rising_c.downward, rising_c.upward),
    );
    let multi = [
        (1.0, 0.05, 0.001),
        (2.0, 0.01, 0.001),
        (3.0, 0.04, 0.001),
        (4.0, 0.005, 0.001),
    ];
    let multi_c = crossover(line, &multi).unwrap();
    ck.check(
        "crossover-multi",
        multi_c.status == "BRACKETED"
            && multi_c.downward == 2
            && multi_c.upward == 1
            && multi_c.mark_a == 1.0
            && multi_c.mark_b == Some(2.0)
            && multi_c.x_star.unwrap() > 1.0
            && multi_c.x_star.unwrap() < 2.0,
        format!(
            "status={} down={} up={} x*={:?}",
            multi_c.status, multi_c.downward, multi_c.upward, multi_c.x_star
        ),
    );
    ck.check("crossover-one-point", crossover(line, &[(2.0, 0.04, 0.001)]).is_err(), "rejected");

    let (zs, ok) = regulator(&[
        (0.041, 0.0023),
        (0.0391, 0.0011),
        (0.050, 0.0025),
        (0.0477, 0.0013),
    ])
    .unwrap();
    println!("INFO regulator z={:.16e} {:.16e} consistent={ok}", zs[0], zs[1]);
    ck.check(
        "regulator-consistent",
        ok && (zs[0] - 7.4524131352509881e-1).abs() < 1e-12
            && (zs[1] - 8.1623945713582868e-1).abs() < 1e-12
            && (zs[0] - 0.7452).abs() < 5.1e-5
            && (zs[1] - 0.8162).abs() < 5.1e-5
            && format_regulator(&zs, ok).last().unwrap().ends_with("CONSISTENT"),
        format!("z0={:.16e} z1={:.16e}", zs[0], zs[1]),
    );
    let (zd, differs) = regulator(&[(0.030, 0.002), (0.0391, 0.0011)]).unwrap();
    println!("INFO regulator differs z={:.16e}", zd[0]);
    ck.check(
        "regulator-differs",
        !differs
            && (zd[0] - (-3.9867823844787456)).abs() < 1e-12
            && (zd[0] - (-3.9868)).abs() < 5.1e-5
            && zd[0] < 0.0
            && format_regulator(&zd, differs).last().unwrap().ends_with("DIFFERS"),
        format!("z={:.16e}", zd[0]),
    );
    let (zb, boundary) = regulator(&[(0.03, 0.0), (0.0, 0.01)]).unwrap();
    ck.check("regulator-boundary", boundary && (zb[0] - 3.0).abs() < 1e-12, format!("z={:.16e}", zb[0]));
    let (zo, over) = regulator(&[(0.0300001, 0.0), (0.0, 0.01)]).unwrap();
    ck.check("regulator-over-3", !over && zo[0] > 3.0, format!("z={:.16e}", zo[0]));
    let (zi, ident) = regulator(&[(0.04, 0.0), (0.04, 0.0)]).unwrap();
    ck.check("regulator-identical", ident && zi[0] == 0.0, format!("z={}", zi[0]));
    ck.check("regulator-odd", regulator(&[(0.1, 0.01)]).is_err(), "odd count rejected");

    ck.check("parse-t-default", parse_t_stars("2,3").unwrap() == DEFAULT_T_STARS.to_vec(), "2,3");
    ck.check("parse-t-234", parse_t_stars("2,3,4").unwrap() == vec![2, 3, 4], "2,3,4");
    ck.check("parse-t-space", parse_t_stars("2, 3").unwrap() == vec![2, 3], "spaces");
    ck.check(
        "parse-t-reject",
        parse_t_stars("0").is_err() && parse_t_stars("").is_err() && parse_t_stars("2,").is_err() && parse_t_stars("2,x").is_err(),
        "rejected",
    );

    // Explicit defaults reproduce the three-argument reduction on the L = 12 flat stream.
    let bare = reduce6(&[flat12.to_string()])?;
    let explicit = reduce(6, 8, &[flat12.to_string()], &parse_t_stars("2,3").unwrap(), 0.0019)?;
    ck.check(
        "explicit-defaults",
        bare.stdout_lines == explicit.stdout_lines && bare.label == explicit.label,
        format!("lines {} vs {}", bare.stdout_lines.len(), explicit.stdout_lines.len()),
    );
    let high = reduce(6, 8, &[flat12.to_string()], &DEFAULT_T_STARS, 100.0)?;
    let bare_var: Vec<String> = bare.stdout_lines.iter().filter(|l| l.starts_with("VARIANT")).cloned().collect();
    let high_var: Vec<String> = high.stdout_lines.iter().filter(|l| l.starts_with("VARIANT")).cloned().collect();
    ck.check(
        "g3-bound-100",
        high.label == "INCONSISTENT_WITH_N22" && high_var == bare_var && high.compare_80 == "ABOVE",
        format!("label={}", high.label),
    );

    // Gate G1.
    let cases = [
        ("tmp-n26-g1-l.tsv", 16usize, 32usize, 16usize, 7usize, "L=2n=14"),
        ("tmp-n26-g1-t.tsv", 14, 24, 12, 7, "T=2L=28"),
        ("tmp-n26-g1-tmax.tsv", 14, 28, 10, 7, "tmax=10"),
    ];
    for (path, l, t, tmax, n, needle) in cases {
        temps.0.push(path.to_string());
        touch_header(path, l, t, tmax)?;
        match reduce(n, 8, &[path.to_string()], &DEFAULT_T_STARS, N22_FLOOR) {
            Err(e) => ck.check(&format!("g1-{needle}"), e.contains(needle), e),
            Ok(_) => ck.check(&format!("g1-{needle}"), false, "reduction succeeded"),
        }
    }
    let pass_geom = "tmp-n26-g1-classes.tsv";
    temps.0.push(pass_geom.to_string());
    touch_header(pass_geom, 14, 28, 14)?;
    match reduce(7, 8, &[pass_geom.to_string()], &DEFAULT_T_STARS, N22_FLOOR) {
        Err(e) => ck.check("g1-l14-accepted", e.contains("missing G or P"), e),
        Ok(_) => ck.check("g1-l14-accepted", false, "reduction succeeded"),
    }

    // Synthetic streams at L = 14 and 16.
    let flat_table = [
        ("flat14", 14usize, 7usize, 2.5786239568, 6.2233829294, 5.3015387409, closed14),
        ("flat16", 16, 8, 1.7720915873, 3.1683974882, 2.8604159288, closed16),
    ];
    for (tag, l, n, t0, ta, tb, closed) in flat_table {
        let path = format!("tmp-n26-{tag}-disp.tsv");
        temps.0.push(path.clone());
        write_synth(&path, &opt_for(SynthKind::Flat, l, 1.0, 1.2, 1.5))?;
        let out = reduce(n, 8, &[path], &DEFAULT_T_STARS, 0.0)?;
        check_stream_at(
            ck,
            &format!("stream-{tag}"),
            &out,
            l,
            (1.0, 1.2, 1.5),
            SynthKind::Flat,
            &DEFAULT_T_STARS,
            &[(Model::M0, t0), (Model::Ma, ta), (Model::Mb, tb)],
            1e-7,
            "ESTIMATE_ABOVE_1/45",
            "ABOVE",
        );
        for tstar in [2usize, 3] {
            let got = variant_of(&out, tstar, Model::M0);
            let rel = (got - closed).abs() / closed;
            ck.check(
                &format!("stream-{tag}-m0-closed-t{tstar}"),
                rel < 1e-8,
                format!("got={got:.16e} closed={closed:.16e} rel={rel:.3e}"),
            );
        }
    }

    for &(tag, l, n, m0, et, me, t0, ta, tb, label, c80) in &specs {
        let path = format!("tmp-n26-{tag}-disp.tsv");
        temps.0.push(path.clone());
        write_synth(&path, &opt_for(SynthKind::Cont, l, m0, et, me))?;
        let stars = DEFAULT_T_STARS;
        let out = reduce(n, 8, &[path.clone()], &stars, if tag == "c" { 0.0015 } else { 0.0 })?;
        check_stream_at(
            ck,
            &format!("stream-{tag}"),
            &out,
            l,
            (m0, et, me),
            SynthKind::Cont,
            &stars,
            &[(Model::M0, t0), (Model::Ma, ta), (Model::Mb, tb)],
            1e-7,
            label,
            c80,
        );
        let plain = reduce(n, 8, &[path.clone()], &stars, N22_FLOOR)?;
        ck.check(
            &format!("g3-same-{tag}"),
            plain.stdout_lines == out.stdout_lines,
            format!("bound label {} vs default {}", out.label, plain.label),
        );
        if tag == "c" {
            let stars4 = [2usize, 3, 4];
            let out4 = reduce(n, 8, &[path.clone()], &stars4, 0.0015)?;
            check_stream_at(
                ck,
                "stream-c-t4",
                &out4,
                l,
                (m0, et, me),
                SynthKind::Cont,
                &stars4,
                &[(Model::M0, t0), (Model::Ma, ta), (Model::Mb, tb)],
                1e-7,
                label,
                c80,
            );
            let prefs = ["CLASS 2 ", "CLASS 3 ", "VARIANT 2 ", "VARIANT 3 "];
            ck.check(
                "t4-preserves-t23",
                lines_with(&out.stdout_lines, &prefs) == lines_with(&out4.stdout_lines, &prefs),
                "CLASS/VARIANT 2 and 3",
            );
            let forced = reduce(n, 8, &[path.clone()], &stars, 0.10)?;
            let var_ok = lines_with(&forced.stdout_lines, &["VARIANT "]) == lines_with(&out.stdout_lines, &["VARIANT "]);
            ck.check(
                "g3-c-forced",
                forced.label == "INCONSISTENT_WITH_N22" && var_ok,
                format!("label={}", forced.label),
            );
        }
    }
    Ok(())
}

fn check_parts_ac(ck: &mut Checks, p2: &[f64]) {
    let points = [
        (
            "a",
            14usize,
            7.0,
            (1.131500, 1.534720, 1.895900),
            // MA then MB, in the brief's row order. "same" is stored twice.
            [
                ("g", 5.137912e-3, 5.137912e-3),
                ("p", 4.843273e-4, 4.843273e-4),
                ("e", 3.446495e-6, 3.446495e-6),
                ("t2", 5.169742e-6, 5.169742e-6),
                ("moving", 2.338324e-4, 9.026154e-4),
                ("star", 2.670137e-5, 2.988531e-4),
                ("pseudo", 1.466145e-5, 2.988531e-4),
                ("heavier", 0.0, 1.174867e-4),
                ("strings", 1.359091e-4, 4.216474e-4),
                ("two", 3.846434e-6, 1.069251e-5),
                ("three", 3.304392e-8, 1.436289e-7),
            ],
        ),
        (
            "c",
            16usize,
            8.0,
            (0.848625, 0.968203, 1.421925),
            [
                ("g", 1.308613e-2, 1.308613e-2),
                ("p", 7.226584e-3, 7.226584e-3),
                ("e", 2.294862e-5, 2.294862e-5),
                ("t2", 3.442293e-5, 3.442293e-5),
                ("moving", 1.251856e-3, 2.810423e-3),
                ("star", 1.583739e-4, 8.878601e-4),
                ("pseudo", 9.552503e-5, 8.878601e-4),
                ("heavier", 0.0, 5.126623e-4),
                ("strings", 2.375074e-3, 4.871285e-3),
                ("two", 1.975641e-4, 3.117850e-4),
                ("three", 4.384504e-6, 8.351671e-6),
            ],
        ),
    ];
    for (tag, l, tau, rests, rows) in points {
        let me = rests.2;
        let (_, ma) = direct_kappa(l, tau, SynthKind::Cont, Model::Ma, rests, Some(me), false, p2);
        let (_, mb) = direct_kappa(l, tau, SynthKind::Cont, Model::Mb, rests, Some(me), false, p2);
        let got_ma = [
            ma.measured_g.g1,
            ma.measured_p.g1,
            ma.measured_e.g1,
            ma.t2.g1,
            ma.moving.g1,
            ma.star.g1,
            ma.pseudo.g1,
            ma.heavier.g1,
            ma.strings.g1,
            ma.two_flux.g1,
            ma.three_flux.g1,
        ];
        let got_mb = [
            mb.measured_g.g1,
            mb.measured_p.g1,
            mb.measured_e.g1,
            mb.t2.g1,
            mb.moving.g1,
            mb.star.g1,
            mb.pseudo.g1,
            mb.heavier.g1,
            mb.strings.g1,
            mb.two_flux.g1,
            mb.three_flux.g1,
        ];
        println!(
            "INFO parts-{tag} MA {}",
            got_ma.iter().map(|x| format!("{x:.8e}")).collect::<Vec<_>>().join(" ")
        );
        println!(
            "INFO parts-{tag} MB {}",
            got_mb.iter().map(|x| format!("{x:.8e}")).collect::<Vec<_>>().join(" ")
        );
        for (i, (name, exp_ma, exp_mb)) in rows.iter().enumerate() {
            if *exp_ma == 0.0 {
                ck.check(
                    &format!("part-{tag}-MA-{name}"),
                    got_ma[i].abs() < 1e-30,
                    format!("got={:.8e}", got_ma[i]),
                );
            } else {
                ck.check(
                    &format!("part-{tag}-MA-{name}"),
                    seven_digits(got_ma[i], *exp_ma),
                    format!("got={:.8e} expect={exp_ma:.6e} printed={:.6e}", got_ma[i], got_ma[i]),
                );
            }
            ck.check(
                &format!("part-{tag}-MB-{name}"),
                seven_digits(got_mb[i], *exp_mb),
                format!("got={:.8e} expect={exp_mb:.6e} printed={:.6e}", got_mb[i], got_mb[i]),
            );
        }
        let same = (ma.measured_g.g1 - mb.measured_g.g1).abs() < 1e-18
            && (ma.measured_p.g1 - mb.measured_p.g1).abs() < 1e-18
            && (ma.measured_e.g1 - mb.measured_e.g1).abs() < 1e-18
            && (ma.t2.g1 - mb.t2.g1).abs() < 1e-18;
        ck.check(&format!("part-{tag}-measured-same"), same, "G, P, E, T2");
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 2 {
        usage();
        std::process::exit(2);
    }
    let code = match args[1].as_str() {
        "selfcheck" => selfcheck(),
        "synth" => synth_cli(&args),
        "crossover" => crossover_cli(&args),
        "regulator" => regulator_cli(&args),
        _ => reduce_cli(&args),
    };
    std::process::exit(code);
}
