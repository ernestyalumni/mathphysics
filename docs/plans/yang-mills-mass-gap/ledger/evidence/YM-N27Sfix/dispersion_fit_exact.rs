//! Energies at every lattice momentum from `dispersion_scan` output, and the part of the excited trace they give.
//! Usage: dispersion_fit <n> <bins per replica> <replica-disp.tsv>[:<replica-disp.tsv>...]
//!
//! <n> is the short side of the box (n, L, L, L) whose cost kappa(n) = 2 log(1 + s_n) - log(1 + s_2n) is bounded;
//! for the short-side cost of the program L = 2n.
//!
//! For each momentum class of each channel (G: 0++ plaquette operator, P: torelon) the correlator matrix C_ij(t) is the
//! mean of A_ij(t), minus <B_i><B_j> for G at zero momentum only. As in `glueball_fit`: jackknife over contiguous bins
//! within each replica, all replicas pooled; C(1) v = lambda C(0) v solved on the full sample and again in every
//! jackknife sample; projected correlator c(t) = v^T C(t) v; effective masses E_t = -ln c(t+1)/c(t). If C(0) is not
//! positive definite in the full sample or in a jackknife sample, the most smeared level alone is used throughout
//! and the class is marked `1lvl`.
//!
//! For a correlator of the form sum_k A_k exp(-E_k t) with A_k >= 0, every E_t is at least the lowest energy of the
//! class, so sum over classes of (multiplicity) exp(-n E_t) is at most the contribution of those states to s_n.
//! Printed: the table of classes with E_0, E_1, E_2 and the free lattice dispersion cosh E = cosh E(0) + sum (1 - cos p_a)
//! built on E_1 of the zero-momentum class; then the sums and F(s) = log[(1+s)^2 / (1+s^2)] for
//!   four states:   3 exp(-n E_T) + exp(-n m_0)                                   (zero momentum only, E_1)
//!   free:          3 exp(-n E_T) + sum_k exp(-n E_free(k))                       (the estimate of YM-N06)
//!   G band:        3 exp(-n E_T) + sum over G classes                            (measured, E_1 and E_0)
//!   G and P bands: 3 sum over P classes + sum over G classes                     (measured, E_1 and E_0)
//! with jackknife errors. E_0 >= E_1 for such a correlator, so the E_0 sums are the weaker and the less noisy ones.
//! In the E_1 sums a class uses E_1 only if it exists in the full sample and in every jackknife sample
//! (c(2)/c(1) > 0) with a jackknife error of at most 0.1; otherwise it uses E_0, and the number of such classes is
//! printed. Monte Carlo certifies nothing.
//!
//! Further modes (YM-N25, registration `docs/plans/yang-mills-mass-gap/ledger/evidence/YM-N25/registration.md`, which
//! states every rule below in full):
//!   dispersion_fit kappa <n> <bins per replica> <replica-disp.tsv>[:...]
//!       the spectral estimate kappa-hat = 2 log(1 + g(n)) - log(1 + g(2n)) from streams written with `epp`: energies
//!       of every class at effective-mass times t* = 2 and 3 with fallback to smaller t, three models for the states
//!       the operators do not reach (M0 measured states only; MA central; MB upper), jackknife errors, the interval,
//!       the gates and the label.
//!   dispersion_fit predict <template-disp.tsv> <n> <m0> <ET> <mE>
//!       the same models with every class on the continuum dispersion from assumed energies at rest (predictions).
//!   dispersion_fit synth <template-disp.tsv> <out-disp.tsv> <flat|cont> <m0> <ET> <mE> <bins>
//!       a synthetic stream with the template's classes whose correlators are exact sums of four states, the lowest
//!       at the given energy (validation).
//!   dispersion_fit selftest
//!       exact checks of the model arithmetic (validation).
//! A template is any `dispersion_scan ... epp` file; one with no bins (meas = 0) carries just the classes.
//!
//! YM-N26 (registration `docs/plans/yang-mills-mass-gap/ledger/evidence/YM-N26/registration.md`): every mode takes n
//! from its arguments and L, T, tmax and the classes from the stream header, so it applies to any L = 2n. Added:
//!   dispersion_fit kappa <n> <bins per replica> <files> [<t* list> [<G3 lower bound>]]
//!       optional effective-mass times (comma-separated, the first primary; default 2,3) and lower bound of gate G3
//!       (default 0.0019); without them the output is unchanged.
//!   dispersion_fit crossover <line> <x:kappa:error> ...      log-linear crossing of a line in x (formula at the mode)
//!   dispersion_fit regulator <kappa:error> <kappa:error> ... the regulator comparisons, |z| <= 3 for each pair
//!
//! YM-N27 (registration `docs/plans/yang-mills-mass-gap/ledger/evidence/YM-N27/registration.md`). Added:
//!   dispersion_fit kappa <n> <bins per replica> <files> <t* list> <G3 lower bound> <t0>
//!       an optional sixth argument t0 (decimal or p/q): kappa at the effective-mass time t0 by interpolating ln kappa
//!       linearly in t between the listed t* = floor(t0) and floor(t0) + 1, in the full sample and in every jackknife
//!       sample; printed after all other lines, which are unchanged.
//!   dispersion_fit trend <value:error> <value:error> ...      z for each pair (new, reference); DOWN if every z <= -3,
//!       UP if every z >= 3, NOT_RESOLVED if every |z| < 3, MIXED otherwise
use std::io::BufRead;

// YM-N27Sfix replay copy of `dispersion_fit.rs` (blob 1c91c12b8724e5dc658b804eef614ffbcb8bc2ba). The only changes: the
// sums of the stream are exact integers (units 10^-28, `exact_centering.rs`) instead of binary64, and `matrices` and
// `class_matrices` form each correlator element once, exactly, from those sums (the G0 centered numerator
// n D a - b_i b_j before any division). Every other line is the original. See `producer.diff`.
mod exact_centering;

const LEVELS: usize = 4;
/// Largest jackknife error of E_1 for which a class enters the E_1 sums with E_1.
const E1_MAX_ERROR: f64 = 0.1;
type M4 = [[f64; LEVELS]; LEVELS];

struct Header {
    l: usize,
    nt: usize,
    tmax: usize,
    g: Vec<(Vec<usize>, usize)>,
    p: Vec<(Vec<usize>, usize)>,
    /// number of states of the E++ channel at rest (`# E 0 2`), if the stream has it
    e: Option<usize>,
}

/// Sums over the measurements of one bin.
#[derive(Clone)]
struct Bin {
    n: usize,
    g: Vec<Vec<i128>>,
    p: Vec<Vec<i128>>,
    b: Vec<i128>,
    e: Vec<i128>,
}

fn read_file(path: &str) -> (Header, Vec<Bin>) {
    let f = std::io::BufReader::new(std::fs::File::open(path).unwrap_or_else(|e| panic!("{path}: {e}")));
    let mut h = Header { l: 0, nt: 0, tmax: 0, g: Vec::new(), p: Vec::new(), e: None };
    let mut bins: Vec<Bin> = Vec::new();
    let mut cur: Option<(usize, Bin)> = None;
    for line in f.lines() {
        let line = line.unwrap();
        if let Some(rest) = line.strip_prefix("# ") {
            let w: Vec<&str> = rest.split_whitespace().collect();
            match w[0] {
                "dispersion_scan" => {
                    for kv in &w[1..] {
                        if let Some((k, v)) = kv.split_once('=') {
                            match k {
                                "L" => h.l = v.parse().unwrap(),
                                "T" => h.nt = v.parse().unwrap(),
                                "tmax" => h.tmax = v.parse().unwrap(),
                                _ => {}
                            }
                        }
                    }
                }
                "G" => h.g.push((w[2..5].iter().map(|x| x.parse().unwrap()).collect(), w[5].parse().unwrap())),
                "P" => h.p.push((w[2..4].iter().map(|x| x.parse().unwrap()).collect(), w[4].parse().unwrap())),
                "E" => {
                    assert!(w.len() == 3 && w[1] == "0", "{path}: malformed E header {line:?}");
                    h.e = Some(w[2].parse().unwrap());
                }
                _ => {}
            }
            continue;
        }
        let width = LEVELS * (LEVELS + 1) / 2 * (h.tmax + 1);
        let w: Vec<&str> = line.split('\t').collect();
        if w.len() < 5 {
            continue;
        }
        let (Ok(bin), Ok(class), Ok(n)) = (w[1].parse::<usize>(), w[2].parse::<usize>(), w[3].parse::<usize>()) else { continue };
        let vals: Vec<i128> = match w[4..].iter().map(|x| exact_centering::parse_checked(x)).collect() {
            Ok(v) => v,
            Err(_) => continue,
        };
        if cur.as_ref().map(|c| c.0 != bin).unwrap_or(true) {
            cur = Some((bin, Bin { n, g: vec![Vec::new(); h.g.len()], p: vec![Vec::new(); h.p.len()], b: Vec::new(), e: Vec::new() }));
        }
        let c = &mut cur.as_mut().unwrap().1;
        match w[0] {
            "G" if class < h.g.len() && vals.len() == width => c.g[class] = vals,
            "P" if class < h.p.len() && vals.len() == width => c.p[class] = vals,
            "E" if h.e.is_some() && class == 0 && vals.len() == width => c.e = vals,
            "GB" if vals.len() == LEVELS => {
                c.b = vals;
                // GB is the last line of a block: keep the bin only if every class arrived
                if c.g.iter().all(|v| v.len() == width) && c.p.iter().all(|v| v.len() == width)
                    && (h.e.is_none() || c.e.len() == width)
                {
                    bins.push(c.clone());
                }
                cur = None;
            }
            _ => {}
        }
    }
    (h, bins)
}

fn add(into: &mut Bin, x: &Bin) {
    into.n += x.n;
    for (a, b) in into.g.iter_mut().zip(&x.g) {
        for (u, v) in a.iter_mut().zip(b) {
            *u += v;
        }
    }
    for (a, b) in into.p.iter_mut().zip(&x.p) {
        for (u, v) in a.iter_mut().zip(b) {
            *u += v;
        }
    }
    for (u, v) in into.b.iter_mut().zip(&x.b) {
        *u += v;
    }
    for (u, v) in into.e.iter_mut().zip(&x.e) {
        *u += v;
    }
}

/// Correlator matrices C[t][i][j] from the exact sums A of n measurements (and the exact sums B when the vacuum is
/// subtracted): each element is formed once, exactly, and rounded once to binary64 (YM-N27Sfix).
fn matrices(a: &[i128], b: Option<&[i128]>, n: usize, tmax: usize) -> Vec<M4> {
    let mut c = vec![[[0.0; LEVELS]; LEVELS]; tmax + 1];
    let mut k = 0;
    for i in 0..LEVELS {
        for j in i..LEVELS {
            for t in 0..=tmax {
                let x = match b {
                    Some(b) => exact_centering::centered_f64(a[k], n as u64, b[i], b[j]),
                    None => exact_centering::mean_f64(a[k], n as u64),
                };
                c[t][i][j] = x;
                c[t][j][i] = x;
                k += 1;
            }
        }
    }
    c
}

fn cholesky(a: &M4) -> Option<M4> {
    let mut l = [[0.0; LEVELS]; LEVELS];
    for i in 0..LEVELS {
        for j in 0..=i {
            let s: f64 = a[i][j] - (0..j).map(|k| l[i][k] * l[j][k]).sum::<f64>();
            if i == j {
                if s <= 0.0 {
                    return None;
                }
                l[i][i] = s.sqrt();
            } else {
                l[i][j] = s / l[j][j];
            }
        }
    }
    Some(l)
}

/// Eigen-decomposition of a symmetric matrix by cyclic Jacobi rotations: (eigenvalues, eigenvectors as columns).
fn jacobi(mut a: M4) -> ([f64; LEVELS], M4) {
    let mut v = [[0.0; LEVELS]; LEVELS];
    for i in 0..LEVELS {
        v[i][i] = 1.0;
    }
    for _ in 0..100 {
        let mut off = 0.0;
        for i in 0..LEVELS {
            for j in 0..LEVELS {
                if i != j {
                    off += a[i][j] * a[i][j];
                }
            }
        }
        if off < 1e-30 {
            break;
        }
        for p in 0..LEVELS {
            for q in p + 1..LEVELS {
                if a[p][q].abs() < 1e-300 {
                    continue;
                }
                let theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
                let t = if theta == 0.0 { 1.0 } else { theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt()) };
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for k in 0..LEVELS {
                    let (akp, akq) = (a[k][p], a[k][q]);
                    a[k][p] = c * akp - s * akq;
                    a[k][q] = s * akp + c * akq;
                }
                for k in 0..LEVELS {
                    let (apk, aqk) = (a[p][k], a[q][k]);
                    a[p][k] = c * apk - s * aqk;
                    a[q][k] = s * apk + c * aqk;
                }
                for k in 0..LEVELS {
                    let (vkp, vkq) = (v[k][p], v[k][q]);
                    v[k][p] = c * vkp - s * vkq;
                    v[k][q] = s * vkp + c * vkq;
                }
            }
        }
    }
    let mut e = [0.0; LEVELS];
    for i in 0..LEVELS {
        e[i] = a[i][i];
    }
    (e, v)
}

/// Generalized eigenvector of C(1) v = lambda C(0) v for the largest lambda; None if C(0) is not positive definite.
fn variational_vector(c0: &M4, c1: &M4) -> Option<[f64; LEVELS]> {
    let l = cholesky(c0)?;
    let solve_lower = |b: [f64; LEVELS]| -> [f64; LEVELS] {
        let mut x = [0.0; LEVELS];
        for i in 0..LEVELS {
            x[i] = (b[i] - (0..i).map(|k| l[i][k] * x[k]).sum::<f64>()) / l[i][i];
        }
        x
    };
    let mut y = [[0.0; LEVELS]; LEVELS];
    for j in 0..LEVELS {
        let col = solve_lower([c1[0][j], c1[1][j], c1[2][j], c1[3][j]]);
        for i in 0..LEVELS {
            y[i][j] = col[i];
        }
    }
    let mut m = [[0.0; LEVELS]; LEVELS];
    for i in 0..LEVELS {
        let row = solve_lower(y[i]);
        for j in 0..LEVELS {
            m[i][j] = row[j];
        }
    }
    for i in 0..LEVELS {
        for j in i + 1..LEVELS {
            let s = 0.5 * (m[i][j] + m[j][i]);
            m[i][j] = s;
            m[j][i] = s;
        }
    }
    let (e, w) = jacobi(m);
    let k = (0..LEVELS).max_by(|&a, &b| e[a].partial_cmp(&e[b]).unwrap()).unwrap();
    let mut v = [0.0; LEVELS];
    for i in (0..LEVELS).rev() {
        v[i] = (w[i][k] - (i + 1..LEVELS).map(|r| l[r][i] * v[r]).sum::<f64>()) / l[i][i];
    }
    Some(v)
}

fn project(c: &M4, v: &[f64; LEVELS]) -> f64 {
    (0..LEVELS).map(|i| (0..LEVELS).map(|j| v[i] * c[i][j] * v[j]).sum::<f64>()).sum()
}

/// Effective masses E_t, t = 0..tmax-1, of one class: full sample and each jackknife sample; NaN where
/// c(t+1)/c(t) <= 0. The original mode prints E_0, E_1, E_2.
struct Class {
    full: Vec<f64>,
    jk: Vec<Vec<f64>>,
    one_level: bool,
}

fn eff(c: &[f64]) -> Vec<f64> {
    let mut e = vec![f64::NAN; c.len() - 1];
    for (t, x) in e.iter_mut().enumerate() {
        let r = c[t + 1] / c[t];
        if c[t] > 0.0 && r > 0.0 {
            *x = -r.ln();
        }
    }
    e
}

fn jk_err(vals: &[f64]) -> f64 {
    let nb = vals.len() as f64;
    let m = vals.iter().sum::<f64>() / nb;
    (vals.iter().map(|x| (x - m) * (x - m)).sum::<f64>() * (nb - 1.0) / nb).sqrt()
}

fn big_f(s: f64) -> f64 {
    let s = s.min(1.0);
    ((1.0 + s) * (1.0 + s) / (1.0 + s * s)).ln()
}

/// The pooled jackknife bins of all replicas: `bins_per` contiguous groups of whole bins per replica.
struct Pool {
    h: Header,
    bins: Vec<Bin>,
    all: Bin,
    total: usize,
}

fn load(bins_per: usize, list: &str) -> Pool {
    let mut header: Option<Header> = None;
    let mut bins: Vec<Bin> = Vec::new();
    for path in list.split(':') {
        let (h, raw) = read_file(path);
        let size = raw.len() / bins_per;
        assert!(size >= 1, "{path}: {} complete bins, fewer than {bins_per}", raw.len());
        for b in 0..bins_per {
            let mut s = raw[b * size].clone();
            for x in &raw[b * size + 1..(b + 1) * size] {
                add(&mut s, x);
            }
            bins.push(s);
        }
        eprintln!("{path}: {} complete bins of {} measurements, {bins_per} jackknife bins of {size}", raw.len(), raw[0].n);
        if let Some(h0) = &header {
            assert!(h0.l == h.l && h0.nt == h.nt && h0.g.len() == h.g.len() && h0.p.len() == h.p.len() && h0.e == h.e, "{path}: different lattice");
        } else {
            header = Some(h);
        }
    }
    let h = header.unwrap();
    let total: usize = bins.iter().map(|b| b.n).sum();
    let mut all = bins[0].clone();
    for x in &bins[1..] {
        add(&mut all, x);
    }
    Pool { h, bins, all, total }
}

/// Correlator matrices of one class in the full sample (None) or with jackknife bin b left out. The sums are exact
/// integers; the jackknife sample subtracts the bin's sums exactly (YM-N27Sfix).
fn class_matrices(pool: &Pool, sum: &dyn Fn(&Bin) -> &Vec<i128>, vacuum: bool, skip: Option<usize>) -> Vec<M4> {
    let (all, total) = (&pool.all, pool.total);
    match skip {
        None => matrices(sum(all), if vacuum { Some(&all.b) } else { None }, total, pool.h.tmax),
        Some(k) => {
            let b = &pool.bins[k];
            let a: Vec<i128> = sum(all).iter().zip(sum(b)).map(|(x, y)| x - y).collect();
            let bj: Vec<i128> = all.b.iter().zip(&b.b).map(|(x, y)| x - y).collect();
            matrices(&a, if vacuum { Some(&bj) } else { None }, total - b.n, pool.h.tmax)
        }
    }
}

/// Variational analysis of one class (the rule stated at the top of the file).
fn analyse(pool: &Pool, sum: &dyn Fn(&Bin) -> &Vec<i128>, vacuum: bool) -> Class {
    let full = class_matrices(pool, sum, vacuum, None);
    let (v, one_level) = match variational_vector(&full[0], &full[1]) {
        Some(v) => (v, false),
        None => ([0.0, 0.0, 0.0, 1.0], true),
    };
    let corr = |c: &Vec<M4>, v: &[f64; LEVELS]| -> Vec<f64> { c.iter().map(|m| project(m, v)).collect() };
    // the variational vector is solved again in every jackknife sample (as in `glueball_fit` since YM-O07)
    let mut one_level = one_level;
    let jk = (0..pool.bins.len()).map(|k| {
        let c = class_matrices(pool, sum, vacuum, Some(k));
        let vb = if one_level { None } else { variational_vector(&c[0], &c[1]) };
        match vb {
            Some(vb) => eff(&corr(&c, &vb)),
            None => {
                one_level = true;
                vec![f64::NAN; pool.h.tmax]
            }
        }
    }).collect::<Vec<_>>();
    if one_level {
        // C(0) failed to be positive definite in the full sample or in a jackknife sample: one level throughout
        let v1 = [0.0, 0.0, 0.0, 1.0];
        let jk = (0..pool.bins.len()).map(|k| eff(&corr(&class_matrices(pool, sum, vacuum, Some(k)), &v1))).collect();
        return Class { full: eff(&corr(&full, &v1)), jk, one_level };
    }
    Class { full: eff(&corr(&full, &v)), jk, one_level }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    match args.get(1).map(|s| s.as_str()) {
        Some("kappa") => return n25::kappa_mode(&args),
        Some("predict") => return n25::predict_mode(&args),
        Some("synth") => return n25::synth_mode(&args),
        Some("selftest") => return n25::selftest_mode(),
        Some("crossover") => return n25::crossover_mode(&args),
        Some("regulator") => return n25::regulator_mode(&args),
        Some("trend") => return n25::trend_mode(&args),
        _ => {}
    }
    if args.len() != 4 {
        eprintln!("usage: dispersion_fit <n> <bins per replica> <replica-disp.tsv>[:<replica-disp.tsv>...]");
        std::process::exit(2);
    }
    let n: f64 = args[1].parse().unwrap();
    let bins_per: usize = args[2].parse().unwrap();
    let pool = load(bins_per, &args[3]);
    let (h, nb, total) = (&pool.h, pool.bins.len(), pool.total);
    let g: Vec<Class> = (0..h.g.len()).map(|c| analyse(&pool, &|b: &Bin| &b.g[c], c == 0)).collect();
    let p: Vec<Class> = (0..h.p.len()).map(|c| analyse(&pool, &|b: &Bin| &b.p[c], false)).collect();
    assert!(h.g[0].0.iter().all(|&k| k == 0) && h.p[0].0.iter().all(|&k| k == 0), "class 0 is not zero momentum");
    println!("L={} T={} n={n} replicas={} jackknife bins={nb} measurements={total}", h.l, h.nt, args[3].split(':').count());
    let free = |e0: f64, key: &[usize]| -> f64 {
        (e0.cosh() + key.iter().map(|&k| 1.0 - (2.0 * std::f64::consts::PI * k as f64 / h.l as f64).cos()).sum::<f64>()).acosh()
    };
    let show = |x: f64, e: f64| if x.is_nan() || e.is_nan() { "      -      ".to_string() } else { format!("{x:7.4}({:4.0})", e * 1e4) };
    for (name, classes, keys) in [("G", &g, &h.g), ("P", &p, &h.p)] {
        println!("{name}: class  mult  free(E_1 of class 0)  E_0  E_1  E_2   (errors in units of 1e-4)");
        for (c, (cl, (key, mult))) in classes.iter().zip(keys.iter()).enumerate() {
            let cols: Vec<String> = (0..3).map(|t| show(cl.full[t], jk_err(&cl.jk.iter().map(|e| e[t]).collect::<Vec<_>>()))).collect();
            println!("{name} {c:3} ({}) {mult:4}  {:7.4}  {}  {}  {}{}", key.iter().map(|k| k.to_string()).collect::<Vec<_>>().join(","),
                free(classes[0].full[1], key), cols[0], cols[1], cols[2], if cl.one_level { "  1lvl" } else { "" });
        }
    }
    // energy of a class in sample s (None = full sample) at effective-mass time t, with fallback to E_0
    let usable = |cl: &Class, t: usize| {
        !cl.full[t].is_nan() && cl.jk.iter().all(|e| !e[t].is_nan())
            && (t == 0 || jk_err(&cl.jk.iter().map(|e| e[t]).collect::<Vec<_>>()) <= E1_MAX_ERROR)
    };
    let energy = |cl: &Class, t: usize, s: Option<usize>| -> Option<f64> {
        let t = if usable(cl, t) { t } else { 0 };
        if !usable(cl, t) {
            return None;
        }
        Some(match s { None => cl.full[t], Some(b) => cl.jk[b][t] })
    };
    let band = |classes: &Vec<Class>, keys: &Vec<(Vec<usize>, usize)>, t: usize, s: Option<usize>| -> f64 {
        classes.iter().zip(keys).filter_map(|(cl, (_, mult))| energy(cl, t, s).map(|e| *mult as f64 * (-n * e).exp())).sum()
    };
    let fallbacks = |classes: &Vec<Class>, t: usize| classes.iter().filter(|cl| !usable(cl, t)).count();
    let single = |cl: &Class, s: Option<usize>| -> f64 { energy(cl, 1, s).map(|e| (-n * e).exp()).unwrap_or(0.0) };
    let free_band = |s: Option<usize>| -> f64 {
        let Some(e0) = energy(&g[0], 1, s) else { return 0.0 };
        h.g.iter().map(|(key, mult)| *mult as f64 * (-n * free(e0, key)).exp()).sum()
    };
    let report = |label: &str, f: &dyn Fn(Option<usize>) -> f64| {
        let s = f(None);
        let sj: Vec<f64> = (0..nb).map(|b| f(Some(b))).collect();
        let (es, ef) = (jk_err(&sj), jk_err(&sj.iter().map(|&x| big_f(x)).collect::<Vec<_>>()));
        println!("{label:44} s = {s:.6}({es:.6})  F(s) = {:.5}({ef:.5})  F at s - 2 err = {:.5}", big_f(s), big_f((s - 2.0 * es).max(0.0)));
    };
    println!("sums for n = {n}; seed threshold: s <= 0.00629, F(s) <= 0.0125");
    report("four states, E_1", &|s| 3.0 * single(&p[0], s) + single(&g[0], s));
    report("free dispersion on E_1 of class 0", &|s| 3.0 * single(&p[0], s) + free_band(s));
    for t in [1usize, 0] {
        report(&format!("G band measured, E_{t} ({} classes on E_0)", if t == 1 { fallbacks(&g, 1) } else { 0 }),
            &|s| 3.0 * single(&p[0], s) + band(&g, &h.g, t, s));
        report(&format!("G and P bands measured, E_{t} ({} classes on E_0)", if t == 1 { fallbacks(&g, 1) + fallbacks(&p, 1) } else { 0 }),
            &|s| 3.0 * band(&p, &h.p, t, s) + band(&g, &h.g, t, s));
    }
    println!("ratio of the G band to its zero-momentum term: measured E_1 {:.2}, measured E_0 {:.2}, free {:.2}",
        band(&g, &h.g, 1, None) / single(&g[0], None), band(&g, &h.g, 0, None) / (-n * g[0].full[0]).exp(), free_band(None) / single(&g[0], None));
}

/// YM-N25: the spectral estimate of the seed cost kappa = 2 log(1 + g(n)) - log(1 + g(2n)), g(t) the sum of
/// exp(-t E) over the excited states of the transfer matrix on the L^3 torus, every flux sector. The rules are those
/// of `ledger/evidence/YM-N25/registration.md`; this module only implements them. An estimate, not a bound.
mod n25 {
    use super::*;
    use std::f64::consts::PI;
    use std::io::Write;

    /// The two effective-mass times of the registration; the first is primary.
    pub const T_STARS: [usize; 2] = [2, 3];
    /// The lower bound kappa >= 0.0019 of YM-N22 (consistency gate).
    pub const N22_LOWER: f64 = 0.0019;
    /// Highest phonon level N + N' of the excited closed strings.
    pub const STRING_LEVELS: usize = 60;
    /// Names of the contributions, in the order of the group index of a level.
    pub const GROUPS: [&str; 11] = [
        "0++ band, measured",
        "torelon band, measured (x3 directions)",
        "E++ at rest, measured (2 states)",
        "2++ at rest, model (T2: 3 states; 5 if E++ unmeasured)",
        "2++ moving, model (5 states per momentum)",
        "0++* tower, model",
        "0-+ tower, model",
        "8 heavier C=+ states per momentum, model (MB only)",
        "excited strings, model (x3 directions)",
        "two-flux strings, model (3 sectors)",
        "three-flux string, model",
    ];

    #[derive(Clone, Copy, PartialEq, Debug)]
    pub enum Model {
        M0,
        MA,
        MB,
    }

    impl Model {
        pub fn name(self) -> &'static str {
            match self {
                Model::M0 => "M0",
                Model::MA => "MA",
                Model::MB => "MB",
            }
        }
    }

    /// E_t usable: finite in the full sample and every jackknife sample, and jackknife error <= 0.1 unless t = 0.
    pub fn usable(cl: &Class, t: usize) -> bool {
        t < cl.full.len()
            && cl.full[t].is_finite()
            && cl.jk.iter().all(|e| e[t].is_finite())
            && (t == 0 || jk_err(&cl.jk.iter().map(|e| e[t]).collect::<Vec<_>>()) <= E1_MAX_ERROR)
    }

    /// The time used at t*: the largest usable t <= t*, or None.
    pub fn chosen_t(cl: &Class, t_star: usize) -> Option<usize> {
        (0..=t_star.min(cl.full.len() - 1)).rev().find(|&t| usable(cl, t))
    }

    fn value(cl: &Class, t: usize, s: Option<usize>) -> f64 {
        match s {
            None => cl.full[t],
            Some(b) => cl.jk[b][t],
        }
    }

    /// Energy of a state of energy `rest` at rest with momentum 2 pi k / L: continuum E^2 = rest^2 + sum p_a^2 with
    /// p_a = 2 pi min(k_a, L - k_a) / L, or the free lattice relation 4 sinh^2(E/2) = 4 sinh^2(rest/2) + sum 4 sin^2(p_a/2).
    pub fn disp(rest: f64, key: &[usize], l: usize, lattice: bool) -> f64 {
        if lattice {
            let s = 4.0 * (rest / 2.0).sinh().powi(2) + key.iter().map(|&k| 4.0 * (PI * k as f64 / l as f64).sin().powi(2)).sum::<f64>();
            2.0 * (s.sqrt() / 2.0).asinh()
        } else {
            let p2: f64 = key.iter().map(|&k| (2.0 * PI * k.min(l - k) as f64 / l as f64).powi(2)).sum();
            (rest * rest + p2).sqrt()
        }
    }

    /// String tension of the Nambu-Goto ground state of a string of length L with energy e: (sigma L)^2 - (2 pi/3) sigma = e^2.
    pub fn sigma_from_torelon(e: f64, l: usize) -> f64 {
        let (l2, c) = ((l * l) as f64, 2.0 * PI / 3.0);
        (c + (c * c + 4.0 * l2 * e * e).sqrt()) / (2.0 * l2)
    }

    /// Number of states of two transverse polarizations at phonon level N (partitions into two colors), N = 0..=max.
    pub fn two_color_partitions(max: usize) -> Vec<f64> {
        let mut p = vec![0.0; max + 1];
        p[0] = 1.0;
        for _color in 0..2 {
            for k in 1..=max {
                for n in k..=max {
                    p[n] += p[n - k];
                }
            }
        }
        p
    }

    /// Energies of one sample: per class, Some((E, fell back to t < t*)) or None; E++ at rest if usable at t >= 1.
    pub struct Inputs<'a> {
        pub l: usize,
        pub g_keys: &'a [(Vec<usize>, usize)],
        pub p_keys: &'a [(Vec<usize>, usize)],
        pub eg: Vec<Option<(f64, bool)>>,
        pub ep: Vec<Option<(f64, bool)>>,
        pub ee: Option<f64>,
    }

    /// Single-particle levels (group, energy, number of states) of a model.
    pub fn levels(inp: &Inputs, model: Model) -> Vec<(usize, f64, f64)> {
        let l = inp.l;
        let lattice = model == Model::MB;
        let m0 = inp.eg[0].expect("anchor m0").0;
        let et = inp.ep[0].expect("anchor E_T").0;
        let mut out = Vec::new();
        for (c, (key, mult)) in inp.g_keys.iter().enumerate() {
            let e = match inp.eg[c] {
                Some((e, fell)) if model == Model::MB && fell => Some(e.min(disp(m0, key, l, true))),
                Some((e, _)) => Some(e),
                None if model == Model::MB => Some(disp(m0, key, l, true)),
                None => None,
            };
            if let Some(e) = e {
                out.push((0, e, *mult as f64));
            }
        }
        for (c, (key, mult)) in inp.p_keys.iter().enumerate() {
            let e = match inp.ep[c] {
                Some((e, fell)) if model == Model::MB && fell => Some(e.min(disp(et, key, l, true))),
                Some((e, _)) => Some(e),
                None if model == Model::MB => Some(disp(et, key, l, true)),
                None => None,
            };
            if let Some(e) = e {
                out.push((1, e, 3.0 * *mult as f64));
            }
        }
        if let Some(ee) = inp.ee {
            out.push((2, ee, 2.0));
        }
        if model == Model::M0 {
            return out;
        }
        let me = inp.ee.unwrap_or(if model == Model::MA { 1.45 } else { 1.35 } * m0);
        let (r_star, r_ps) = if model == Model::MA { (1.05, 1.10) } else { (0.95, 0.95) };
        out.push((3, me, if inp.ee.is_some() { 3.0 } else { 5.0 }));
        // MA: a modeled state of energy `rest` at rest moves with the measured momentum term of the same class of its
        // band, E^2 = rest^2 + (E_band^2 - E_band(rest)^2), or the continuum term if the class has no energy;
        // MB: the free lattice relation.
        let tower = |rest: f64, key: &[usize], band: Option<(f64, bool)>, anchor: f64| -> f64 {
            if lattice {
                return disp(rest, key, l, true);
            }
            match band {
                Some((e, _)) => (rest * rest + (e * e - anchor * anchor).max(0.0)).sqrt(),
                None => disp(rest, key, l, false),
            }
        };
        for (c, (key, mult)) in inp.g_keys.iter().enumerate() {
            let m = *mult as f64;
            if c != 0 {
                out.push((4, tower(me, key, inp.eg[c], m0), 5.0 * m));
            }
            out.push((5, tower(r_star * me, key, inp.eg[c], m0), m));
            out.push((6, tower(r_ps * me, key, inp.eg[c], m0), m));
            if model == Model::MB {
                out.push((7, tower(1.25 * me, key, inp.eg[c], m0), 8.0 * m));
            }
        }
        let sigma = sigma_from_torelon(et, l);
        let p2 = two_color_partitions(STRING_LEVELS);
        let lf = l as f64;
        for (c, (key, mult)) in inp.p_keys.iter().enumerate() {
            for nl in 0..=STRING_LEVELS {
                for nr in 0..=STRING_LEVELS - nl {
                    if nl + nr == 0 {
                        continue;
                    }
                    let level = (nl + nr) as f64;
                    let q = 2.0 * PI * (nl as f64 - nr as f64) / lf;
                    let ng = (et * et + 4.0 * PI * sigma * level + q * q).sqrt();
                    let rest = if lattice { ng.min(et + 2.0 * PI * level / lf) } else { ng };
                    out.push((8, tower(rest, key, inp.ep[c], et), 3.0 * *mult as f64 * p2[nl] * p2[nr]));
                }
            }
        }
        let c = 2.0 * PI / 3.0 * sigma;
        let (d2, d3) = ((2.0 * (sigma * lf).powi(2) - c).sqrt(), (3.0 * (sigma * lf).powi(2) - c).sqrt());
        for k1 in 0..l {
            for k3 in 0..l {
                out.push((9, disp(d2, &[k1, (l - k1) % l, k3], l, lattice), 3.0));
                let k2 = k3;
                out.push((10, disp(d3, &[k1, k2, (2 * l - k1 - k2) % l], l, lattice), 1.0));
            }
        }
        out
    }

    /// log(1 + g(tau)): single particles only (M0), or the free Bose gas over the levels (MA, MB).
    pub fn log_one_plus_g(levels: &[(usize, f64, f64)], tau: f64, fock: bool) -> f64 {
        if fock {
            -levels.iter().map(|&(_, e, m)| m * (-(-tau * e).exp()).ln_1p()).sum::<f64>()
        } else {
            levels.iter().map(|&(_, e, m)| m * (-tau * e).exp()).sum::<f64>().ln_1p()
        }
    }

    pub fn kappa(levels: &[(usize, f64, f64)], n: f64, model: Model) -> f64 {
        let fock = model != Model::M0;
        2.0 * log_one_plus_g(levels, n, fock) - log_one_plus_g(levels, 2.0 * n, fock)
    }

    /// Contributions sum m exp(-tau E) per group.
    pub fn components(levels: &[(usize, f64, f64)], tau: f64) -> [f64; 11] {
        let mut c = [0.0; 11];
        for &(g, e, m) in levels {
            c[g] += m * (-tau * e).exp();
        }
        c
    }

    pub fn label(lo: f64, hi: f64, line: f64) -> &'static str {
        if lo > line {
            "ABOVE"
        } else if hi < line {
            "BELOW"
        } else {
            "STRADDLES"
        }
    }

    /// The sums of class c of channel G, P or E in a bin.
    fn channel<'a>(b: &'a Bin, name: &str, c: usize) -> &'a Vec<i128> {
        match name {
            "G" => &b.g[c],
            "P" => &b.p[c],
            _ => &b.e,
        }
    }

    fn usage(text: &str) -> ! {
        eprintln!("usage: {text}");
        std::process::exit(2);
    }

    pub fn kappa_mode(args: &[String]) {
        if !(5..=8).contains(&args.len()) {
            usage("dispersion_fit kappa <n> <bins per replica> <replica-disp.tsv>[:<replica-disp.tsv>...] [<t* list> [<G3 lower bound> [<t0>]]]");
        }
        let n: f64 = args[2].parse().unwrap();
        let bins_per: usize = args[3].parse().unwrap();
        // YM-N26: the effective-mass times (comma-separated, the first primary; default 2,3) and the lower bound of
        // gate G3 (default 0.0019, YM-N22 at G6) may be given; without them the output is that of YM-N25.
        let t_stars: Vec<usize> = match args.get(5) {
            Some(s) => s.split(',').map(|x| x.parse().unwrap()).collect(),
            None => T_STARS.to_vec(),
        };
        assert!(t_stars.iter().all(|&t| t >= 1), "every t* must be at least 1");
        let g3_lower: f64 = args.get(6).map(|s| s.parse().unwrap()).unwrap_or(N22_LOWER);
        // YM-N27: an optional time t0 at which ln kappa is interpolated linearly in t between floor(t0) and floor(t0) + 1,
        // both in the t* list; its lines are printed after all others, so that every other line is unchanged.
        let t0: Option<f64> = args.get(7).map(|s| number(s));
        if let Some(t0) = t0 {
            let lo = t0.floor() as usize;
            assert!(t0 >= 1.0 && t_stars.contains(&lo) && (t0 == lo as f64 || t_stars.contains(&(lo + 1))),
                "t0 needs floor(t0) and floor(t0) + 1 in the t* list");
        }
        let mut kept: Vec<(usize, Model, f64, Vec<f64>, f64)> = Vec::new();
        let finish = |kept: &Vec<(usize, Model, f64, Vec<f64>, f64)>| {
            if let Some(t0) = t0 {
                for line in interpolated(kept, t0) {
                    println!("{line}");
                }
            }
        };
        let t_text = t_stars.iter().map(|t| t.to_string()).collect::<Vec<_>>().join(", ");
        let pool = load(bins_per, &args[4]);
        let h = &pool.h;
        assert!(h.e == Some(2), "kappa needs streams written with `epp` (header line `# E 0 2`)");
        assert!(h.g[0].0.iter().all(|&k| k == 0) && h.p[0].0.iter().all(|&k| k == 0), "class 0 is not zero momentum");
        assert!(h.g.iter().map(|x| x.1).sum::<usize>() == h.l.pow(3) && h.p.iter().map(|x| x.1).sum::<usize>() == h.l.pow(2), "multiplicities");
        let nb = pool.bins.len();
        let g: Vec<Class> = (0..h.g.len()).map(|c| analyse(&pool, &|b: &Bin| &b.g[c], c == 0)).collect();
        let p: Vec<Class> = (0..h.p.len()).map(|c| analyse(&pool, &|b: &Bin| &b.p[c], false)).collect();
        let e = analyse(&pool, &|b: &Bin| &b.e, false);
        println!("YM-N25 kappa reducer: L={} T={} n={n} replicas={} jackknife bins={nb} measurements={}", h.l, h.nt, args[4].split(':').count(), pool.total);
        let shown = 5.min(h.tmax);
        let fmt = |cl: &Class, t: usize| -> String {
            let x = cl.full[t];
            let err = jk_err(&cl.jk.iter().map(|v| v[t]).collect::<Vec<_>>());
            if x.is_finite() && err.is_finite() { format!("{x:.10}({err:.10})") } else { "-".to_string() }
        };
        println!("channel class key mult | E_t (jackknife error), t = 0..{} | t used at t* = {t_text}", shown - 1);
        let row = |name: &str, c: usize, key: &[usize], mult: usize, cl: &Class| {
            let cols: Vec<String> = (0..shown).map(|t| fmt(cl, t)).collect();
            let used: Vec<String> = t_stars.iter().map(|&ts| chosen_t(cl, ts).map(|t| t.to_string()).unwrap_or("-".into())).collect();
            println!("{name} {c:3} ({}) {mult:5} | {} | {}{}", key.iter().map(|k| k.to_string()).collect::<Vec<_>>().join(","),
                cols.join(" "), used.join(" "), if cl.one_level { "  1lvl" } else { "" });
        };
        for (c, (key, mult)) in h.g.iter().enumerate() {
            row("G", c, key, *mult, &g[c]);
        }
        for (c, (key, mult)) in h.p.iter().enumerate() {
            row("P", c, key, *mult, &p[c]);
        }
        row("E", 0, &[0, 0, 0], 2, &e);
        // diagnostic: entries C_ij(t), t = 1..4, against their jackknife errors
        let tz = 4.min(h.tmax);
        for (name, count) in [("G", h.g.len()), ("P", h.p.len()), ("E", 1)] {
            let (mut above, mut entries, mut zmax) = (0usize, 0usize, 0.0f64);
            for c in 0..count {
                let vacuum = name == "G" && c == 0;
                let full = class_matrices(&pool, &|b: &Bin| channel(b, name, c), vacuum, None);
                let jk: Vec<Vec<M4>> = (0..nb).map(|k| class_matrices(&pool, &|b: &Bin| channel(b, name, c), vacuum, Some(k))).collect();
                for t in 1..=tz {
                    for i in 0..LEVELS {
                        for j in i..LEVELS {
                            let err = jk_err(&jk.iter().map(|m| m[t][i][j]).collect::<Vec<_>>());
                            let z = if err > 0.0 { (full[t][i][j] / err).abs() } else { f64::INFINITY };
                            entries += 1;
                            if z > 4.0 {
                                above += 1;
                            }
                            zmax = zmax.max(z);
                        }
                    }
                }
            }
            println!("diagnostic {name}: entries C_ij(t), t = 1..{tz}: {entries}, with |C/err| > 4: {above} ({:.2}%), max |C/err| = {zmax:.2}",
                100.0 * above as f64 / entries as f64);
        }
        // gates and the six variants
        let mut lo = f64::INFINITY;
        let mut hi = f64::NEG_INFINITY;
        let mut anchors_ok = true;
        for &ts in t_stars.iter() {
            let tg = chosen_t(&g[0], ts);
            let tp = chosen_t(&p[0], ts);
            let te = chosen_t(&e, ts).filter(|&t| t >= 1);
            let fall = |cls: &Vec<Class>| cls.iter().filter(|cl| chosen_t(cl, ts) != Some(ts)).count();
            let none = |cls: &Vec<Class>| cls.iter().filter(|cl| chosen_t(cl, ts).is_none()).count();
            println!("t* = {ts}: anchors t used: 0++ {:?}, torelon {:?}, E++ {:?}; classes below t*: G {} of {}, P {} of {}; without energy: G {}, P {}",
                tg, tp, te, fall(&g), g.len(), fall(&p), p.len(), none(&g), none(&p));
            if !(tg.unwrap_or(0) >= 1 && tp.unwrap_or(0) >= 1) {
                anchors_ok = false;
                println!("t* = {ts}: GATE G2 FAILS (0++ or torelon at rest not usable at t >= 1)");
                continue;
            }
            let inputs = |s: Option<usize>| Inputs {
                l: h.l,
                g_keys: &h.g,
                p_keys: &h.p,
                eg: g.iter().map(|cl| chosen_t(cl, ts).map(|t| (value(cl, t, s), t < ts))).collect(),
                ep: p.iter().map(|cl| chosen_t(cl, ts).map(|t| (value(cl, t, s), t < ts))).collect(),
                ee: te.map(|t| value(&e, t, s)),
            };
            let full_inputs = inputs(None);
            println!("t* = {ts}: m0 = {:.10}, E_T = {:.10}, mE = {}, sigma_eff = {:.10}", full_inputs.eg[0].unwrap().0, full_inputs.ep[0].unwrap().0,
                full_inputs.ee.map(|x| format!("{x:.10}")).unwrap_or("unmeasured (ratio to m0)".into()),
                sigma_from_torelon(full_inputs.ep[0].unwrap().0, h.l));
            let jk_inputs: Vec<Inputs> = (0..nb).map(|b| inputs(Some(b))).collect();
            for model in [Model::M0, Model::MA, Model::MB] {
                let lv = levels(&full_inputs, model);
                let k_full = kappa(&lv, n, model);
                let k_jk: Vec<f64> = jk_inputs.iter().map(|x| kappa(&levels(x, model), n, model)).collect();
                let err = jk_err(&k_jk);
                let fock = model != Model::M0;
                let (l1, l2) = (log_one_plus_g(&lv, n, fock), log_one_plus_g(&lv, 2.0 * n, fock));
                println!("VARIANT t*={ts} {}: kappa = {k_full:.10} +- {err:.10}  [{:.10}, {:.10}]  log(1+g(n)) = {l1:.10}  log(1+g(2n)) = {l2:.10e}",
                    model.name(), k_full - 2.0 * err, k_full + 2.0 * err);
                let comp = components(&lv, n);
                for (gi, x) in comp.iter().enumerate() {
                    if *x > 0.0 {
                        println!("    g(n) part: {:52} {x:.6e}", GROUPS[gi]);
                    }
                }
                lo = lo.min(k_full - 2.0 * err);
                hi = hi.max(k_full + 2.0 * err);
                kept.push((ts, model, k_full, k_jk, err));
            }
        }
        if !anchors_ok {
            println!("LABEL INCONCLUSIVE_FIT (gate G2)");
            finish(&kept);
            return;
        }
        println!("INTERVAL [{lo:.10}, {hi:.10}] (union over M0, MA, MB and t* = {t_text} of kappa +- 2 jackknife errors)");
        if hi < g3_lower {
            println!("LABEL INCONSISTENT_WITH_N22 (gate G3: upper end below {g3_lower})");
            finish(&kept);
            return;
        }
        println!("GATE G3 passes (upper end >= {g3_lower})");
        let registered = match label(lo, hi, 1.0 / 45.0) {
            "ABOVE" => "ESTIMATE_ABOVE_1/45",
            "BELOW" => "ESTIMATE_BELOW_1/45",
            _ => "STRADDLES",
        };
        println!("LABEL {registered}");
        println!("descriptive: {} 1/80", label(lo, hi, 1.0 / 80.0));
        finish(&kept);
    }

    /// YM-N27: kappa at time t0 from the variants at t_lo = floor(t0) and t_hi = t_lo + 1 with weight w = t0 - t_lo:
    /// ln kappa(t0) = (1 - w) ln kappa(t_lo) + w ln kappa(t_hi), in the full sample and in every jackknife sample; the
    /// error is the jackknife error of the interpolated samples. Also printed: the bound
    /// kappa(t0) ((1 - w) err_lo / kappa_lo + w err_hi / kappa_hi), valid to first order for any correlation.
    fn interpolated(kept: &[(usize, Model, f64, Vec<f64>, f64)], t0: f64) -> Vec<String> {
        let lo = t0.floor() as usize;
        let w = t0 - lo as f64;
        let hi = if w > 0.0 { lo + 1 } else { lo };
        let mut out = vec![format!(
            "INTERPOLATED t = {t0:.10} between t* = {lo} and {hi}, weight {w:.10} on t* = {hi} (ln kappa linear in t, in every jackknife sample)")];
        for model in [Model::M0, Model::MA, Model::MB] {
            let find = |ts: usize| kept.iter().find(|k| k.0 == ts && k.1 == model);
            match (find(lo), find(hi)) {
                (Some(a), Some(b)) => {
                    let mix = |x: f64, y: f64| ((1.0 - w) * x.ln() + w * y.ln()).exp();
                    let k = mix(a.2, b.2);
                    let jk: Vec<f64> = a.3.iter().zip(&b.3).map(|(&x, &y)| mix(x, y)).collect();
                    let bound = k * ((1.0 - w) * a.4 / a.2 + w * b.4 / b.2);
                    out.push(format!("INTERPOLATED {}: kappa = {k:.10} +- {:.10}  (first-order bound for any correlation {bound:.10})",
                        model.name(), jk_err(&jk)));
                }
                _ => out.push(format!("INTERPOLATED {}: not computed (a variant is missing)", model.name())),
            }
        }
        out
    }

    pub fn predict_mode(args: &[String]) {
        if args.len() != 7 {
            usage("dispersion_fit predict <template-disp.tsv> <n> <m0> <ET> <mE>");
        }
        let (h, _) = read_file(&args[2]);
        let n: f64 = args[3].parse().unwrap();
        let (m0, et, me): (f64, f64, f64) = (args[4].parse().unwrap(), args[5].parse().unwrap(), args[6].parse().unwrap());
        let inp = Inputs {
            l: h.l,
            g_keys: &h.g,
            p_keys: &h.p,
            eg: h.g.iter().map(|(k, _)| Some((disp(m0, k, h.l, false), false))).collect(),
            ep: h.p.iter().map(|(k, _)| Some((disp(et, k, h.l, false), false))).collect(),
            ee: Some(me),
        };
        println!("YM-N25 prediction: L={} n={n}; continuum dispersion from m0 = {m0}, E_T = {et}; mE = {me}", h.l);
        for model in [Model::M0, Model::MA, Model::MB] {
            let lv = levels(&inp, model);
            println!("{}: kappa = {:.10}", model.name(), kappa(&lv, n, model));
            for (gi, x) in components(&lv, n).iter().enumerate() {
                if *x > 0.0 {
                    println!("    g(n) part: {:52} {x:.6e}", GROUPS[gi]);
                }
            }
        }
    }

    /// A number written as a decimal or as a fraction `p/q`.
    fn number(s: &str) -> f64 {
        match s.split_once('/') {
            Some((p, q)) => p.parse::<f64>().unwrap() / q.parse::<f64>().unwrap(),
            None => s.parse().unwrap(),
        }
    }

    /// YM-N26: where kappa crosses `line`, by log-linear interpolation in x between the first pair of neighboring
    /// points (x increasing) with kappa_i > line >= kappa_(i+1). With a = ln kappa_i, b = ln kappa_(i+1), l = ln line:
    ///   x* = x_i + (x_(i+1) - x_i) (a - l) / (a - b),
    ///   err(x*) = (x_(i+1) - x_i) / (a - b)^2 * sqrt( ((l - b) err_i / kappa_i)^2 + ((a - l) err_(i+1) / kappa_(i+1))^2 ),
    /// the points being independent. If no point lies at or below the line, or the first does, the same formula through
    /// the last (first) two points is printed as an extrapolation, descriptive only.
    pub fn crossover_mode(args: &[String]) {
        if args.len() < 5 {
            usage("dispersion_fit crossover <line> <x:kappa:error> <x:kappa:error> [<x:kappa:error> ...]   (x increasing)");
        }
        let line = number(&args[2]);
        let pts: Vec<(f64, f64, f64)> = args[3..].iter().map(|s| {
            let v: Vec<f64> = s.split(':').map(|x| x.parse().unwrap()).collect();
            assert!(v.len() == 3 && v[1] > 0.0 && v[2] >= 0.0, "point {s:?}: x:kappa:error with kappa > 0");
            (v[0], v[1], v[2])
        }).collect();
        assert!(pts.windows(2).all(|w| w[0].0 < w[1].0), "x must increase");
        let ln = line.ln();
        let through = |p: (f64, f64, f64), q: (f64, f64, f64)| -> (f64, f64) {
            let (a, b) = (p.1.ln(), q.1.ln());
            let x = p.0 + (q.0 - p.0) * (a - ln) / (a - b);
            let e = (q.0 - p.0) / ((a - b) * (a - b)) * (((ln - b) * p.2 / p.1).powi(2) + ((a - ln) * q.2 / q.1).powi(2)).sqrt();
            (x, e)
        };
        println!("YM-N26 crossover of kappa = {line:.10} (log-linear in x)");
        for p in &pts {
            println!("point x = {:.6}  kappa = {:.10} +- {:.10}  {}", p.0, p.1, p.2, if p.1 > line { "above" } else { "at or below" });
        }
        let downs: Vec<usize> = (0..pts.len() - 1).filter(|&i| pts[i].1 > line && pts[i + 1].1 <= line).collect();
        let ups = (0..pts.len() - 1).filter(|&i| pts[i].1 <= line && pts[i + 1].1 > line).count();
        if pts[0].1 <= line {
            let (x, e) = through(pts[0], pts[1]);
            println!("CROSSOVER FIRST_POINT_AT_OR_BELOW: x* <= {:.6}; extrapolation through the first two points (descriptive): x* = {x:.6} +- {e:.6}", pts[0].0);
        } else if let Some(&i) = downs.first() {
            let (x, e) = through(pts[i], pts[i + 1]);
            println!("CROSSOVER BRACKETED between x = {:.6} and {:.6}: x* = {x:.6} +- {e:.6}", pts[i].0, pts[i + 1].0);
        } else {
            let m = pts.len();
            let (x, e) = through(pts[m - 2], pts[m - 1]);
            let ext = if pts[m - 1].1 < pts[m - 2].1 { format!("x* = {x:.6} +- {e:.6}") } else { "none (kappa does not decrease)".to_string() };
            println!("CROSSOVER NO_POINT_BELOW: x* > {:.6}; extrapolation through the last two points (descriptive): {ext}", pts[m - 1].0);
        }
        if downs.len() + ups > 1 {
            println!("NOTE the points cross the line {} times; the first downward crossing is reported", downs.len() + ups);
        }
    }

    /// YM-N26: the regulator check. Each pair is kappa:error of the new point and of the reference; z = (k1 - k2) /
    /// sqrt(e1^2 + e2^2); CONSISTENT if every |z| <= 3.
    pub fn regulator_mode(args: &[String]) {
        if args.len() < 4 || args.len() % 2 != 0 {
            usage("dispersion_fit regulator <kappa:error new> <kappa:error reference> [<kappa:error new> <kappa:error reference> ...]");
        }
        let pair = |s: &str| -> (f64, f64) {
            let v: Vec<f64> = s.split(':').map(|x| x.parse().unwrap()).collect();
            assert!(v.len() == 2 && v[1] >= 0.0, "{s:?}: kappa:error");
            (v[0], v[1])
        };
        let mut all = true;
        for (i, w) in args[2..].chunks(2).enumerate() {
            let ((k1, e1), (k2, e2)) = (pair(&w[0]), pair(&w[1]));
            let comb = (e1 * e1 + e2 * e2).sqrt();
            let z = (k1 - k2) / comb;
            all &= z.abs() <= 3.0;
            println!("comparison {}: {k1:.10} +- {e1:.10} against {k2:.10} +- {e2:.10}: difference {:.10} +- {comb:.10}, z = {z:.4}{}",
                i + 1, k1 - k2, if z.abs() <= 3.0 { "" } else { "  BEYOND 3" });
        }
        println!("REGULATOR {}", if all { "CONSISTENT" } else { "DIFFERS" });
    }

    /// YM-N27: a shift between couplings. Each pair is value:error of the new (finer) point and of the reference;
    /// z = (v1 - v2) / sqrt(e1^2 + e2^2); DOWN if every z <= -3, UP if every z >= 3, NOT_RESOLVED if every |z| < 3,
    /// MIXED otherwise.
    pub fn trend_mode(args: &[String]) {
        if args.len() < 4 || args.len() % 2 != 0 {
            usage("dispersion_fit trend <value:error new> <value:error reference> [<value:error new> <value:error reference> ...]");
        }
        let pair = |s: &str| -> (f64, f64) {
            let v: Vec<f64> = s.split(':').map(|x| x.parse().unwrap()).collect();
            assert!(v.len() == 2 && v[1] >= 0.0, "{s:?}: value:error");
            (v[0], v[1])
        };
        let mut zs = Vec::new();
        for (i, w) in args[2..].chunks(2).enumerate() {
            let ((v1, e1), (v2, e2)) = (pair(&w[0]), pair(&w[1]));
            let comb = (e1 * e1 + e2 * e2).sqrt();
            let z = (v1 - v2) / comb;
            zs.push(z);
            println!("comparison {}: {v1:.10} +- {e1:.10} against {v2:.10} +- {e2:.10}: difference {:.10} +- {comb:.10}, z = {z:.4}",
                i + 1, v1 - v2);
        }
        let verdict = if zs.iter().all(|&z| z <= -3.0) {
            "DOWN"
        } else if zs.iter().all(|&z| z >= 3.0) {
            "UP"
        } else if zs.iter().all(|&z| z.abs() < 3.0) {
            "NOT_RESOLVED"
        } else {
            "MIXED"
        };
        println!("TREND {verdict}");
    }

    /// Amplitudes A[i][s] of state s in smearing level i for the synthetic streams; invertible.
    const AMP: [[f64; 4]; 4] = [[1.0, 0.5, 0.25, 0.125], [0.8, 1.0, 0.4, 0.2], [0.6, 0.7, 1.0, 0.3], [0.5, 0.5, 0.6, 1.0]];

    /// Sums of A_ij(t) (i <= j, t = 0..tmax) for one bin of `count` measurements: four states at E + 0.6 s, plus b_i b_j.
    fn synthetic_line(e: f64, tmax: usize, count: usize, b: Option<&[f64; 4]>) -> Vec<f64> {
        let mut v = Vec::new();
        for i in 0..LEVELS {
            for j in i..LEVELS {
                for t in 0..=tmax {
                    let c: f64 = (0..4).map(|s| AMP[i][s] * AMP[j][s] * (-(e + 0.6 * s as f64) * t as f64).exp()).sum();
                    v.push(count as f64 * (c + b.map(|b| b[i] * b[j]).unwrap_or(0.0)));
                }
            }
        }
        v
    }

    pub fn synth_mode(args: &[String]) {
        if args.len() != 9 {
            usage("dispersion_fit synth <template-disp.tsv> <out-disp.tsv> <flat|cont> <m0> <ET> <mE> <bins>");
        }
        let (h, _) = read_file(&args[2]);
        let cont = match args[4].as_str() {
            "flat" => false,
            "cont" => true,
            _ => usage("dispersion: flat or cont"),
        };
        let (m0, et, me): (f64, f64, f64) = (args[5].parse().unwrap(), args[6].parse().unwrap(), args[7].parse().unwrap());
        let bins: usize = args[8].parse().unwrap();
        let count = 100;
        let b = [0.5, 0.6, 0.7, 0.8];
        let mut f = std::io::BufWriter::new(std::fs::File::create(&args[3]).unwrap());
        writeln!(f, "# dispersion_scan L={} T={} beta=synthetic therm=0 meas={} every=1 seed=0 bin={count} tmax={} levels=0,4,8,16", h.l, h.nt, bins * count, h.tmax).unwrap();
        for (c, (k, m)) in h.g.iter().enumerate() {
            writeln!(f, "# G {c} {} {} {} {m}", k[0], k[1], k[2]).unwrap();
        }
        for (c, (k, m)) in h.p.iter().enumerate() {
            writeln!(f, "# P {c} {} {} {m}", k[0], k[1]).unwrap();
        }
        writeln!(f, "# E 0 2").unwrap();
        let line = |f: &mut std::io::BufWriter<std::fs::File>, kind: &str, bin: usize, class: usize, v: &[f64]| {
            writeln!(f, "{kind}\t{bin}\t{class}\t{count}\t{}", v.iter().map(|x| format!("{x:.10e}")).collect::<Vec<_>>().join("\t")).unwrap();
        };
        for bin in 0..bins {
            for (c, (k, _)) in h.g.iter().enumerate() {
                let e = if cont { disp(m0, k, h.l, false) } else { m0 };
                line(&mut f, "G", bin, c, &synthetic_line(e, h.tmax, count, if c == 0 { Some(&b) } else { None }));
            }
            for (c, (k, _)) in h.p.iter().enumerate() {
                let e = if cont { disp(et, k, h.l, false) } else { et };
                line(&mut f, "P", bin, c, &synthetic_line(e, h.tmax, count, None));
            }
            line(&mut f, "E", bin, 0, &synthetic_line(me, h.tmax, count, None));
            line(&mut f, "GB", bin, 0, &b.iter().map(|x| count as f64 * x).collect::<Vec<_>>());
        }
    }

    pub fn selftest_mode() {
        let mut failures = 0;
        let mut check = |name: &str, ok: bool, detail: String| {
            println!("{} {name}: {detail}", if ok { "PASS" } else { "FAIL" });
            if !ok {
                failures += 1;
            }
        };
        // S1 two-color partitions (OEIS A000712)
        let p2 = two_color_partitions(9);
        let want = [1.0, 2.0, 5.0, 10.0, 20.0, 36.0, 65.0, 110.0, 185.0, 300.0];
        check("S1 two-color partitions", p2 == want, format!("{p2:?}"));
        // S2 free boson on a ring: Fock model against sum log((1+q)/(1-q)); values for comparison with ym_n23_free_kappa
        for z in [2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0] {
            let lv: Vec<(usize, f64, f64)> = (-2000i64..=2000).map(|k| (0, (z * z + (PI * k as f64).powi(2)).sqrt(), 1.0)).collect();
            let ours = kappa(&lv, 1.0, Model::MA);
            let closed: f64 = lv.iter().map(|&(_, w, _)| {
                let q = (-w).exp();
                ((1.0 + q) / (1.0 - q)).ln()
            }).sum();
            check(&format!("S2 free boson z = {z}"), ((ours - closed) / closed).abs() < 1e-10, format!("N=1 {ours:.6e} closed form {closed:.6e}"));
        }
        // S3 purity identity on an explicit spectrum: -log Tr rho_6^2 = 2 log(1+g(6)) - log(1+g(12))
        let spectrum = [0.3, 0.7, 0.7, 1.1, 2.0];
        let lv: Vec<(usize, f64, f64)> = spectrum.iter().map(|&x| (0, x, 1.0)).collect();
        let z6: f64 = 1.0 + spectrum.iter().map(|x| (-6.0 * x).exp()).sum::<f64>();
        let z12: f64 = 1.0 + spectrum.iter().map(|x| (-12.0 * x).exp()).sum::<f64>();
        let direct = -(z12 / (z6 * z6)).ln();
        let ours = kappa(&lv, 6.0, Model::M0);
        check("S3 purity identity", (ours - direct).abs() < 1e-14, format!("{ours:.15} against {direct:.15}"));
        // S4 Nambu-Goto ground state from the inverted tension
        for et in [0.8, 1.3115, 2.0] {
            let s = sigma_from_torelon(et, 12);
            let back = ((s * 12.0).powi(2) - 2.0 * PI / 3.0 * s).sqrt();
            check(&format!("S4 sigma round trip E_T = {et}"), (back - et).abs() < 1e-12, format!("sigma = {s:.8}, E = {back:.15}"));
        }
        // S5 dispersion relations
        let (c0, l0) = (disp(1.0, &[0, 0, 0], 12, false), disp(1.0, &[0, 0, 0], 12, true));
        check("S5 rest energy", (c0 - 1.0).abs() < 1e-15 && (l0 - 1.0).abs() < 1e-15, format!("{c0} {l0}"));
        let (c1, l1) = (disp(1.0, &[1, 0, 0], 12, false), disp(1.0, &[0, 0, 11], 12, true));
        check("S5 momentum (0,0,1)", (c1 - (1.0 + (PI / 6.0).powi(2)).sqrt()).abs() < 1e-15 && l1 < c1,
            format!("continuum {c1:.12}, lattice {l1:.12}"));
        // S6 flux towers: L^2 states per sector
        let inp_keys_g = vec![(vec![0, 0, 0], 1usize)];
        let inp_keys_p = vec![(vec![0, 0], 1usize)];
        let inp = Inputs { l: 12, g_keys: &inp_keys_g, p_keys: &inp_keys_p, eg: vec![Some((1.0, false))], ep: vec![Some((1.3, false))], ee: Some(1.8) };
        let lv = levels(&inp, Model::MA);
        let count = |g: usize| lv.iter().filter(|x| x.0 == g).map(|x| x.2).sum::<f64>();
        check("S6 flux sectors", count(9) == 3.0 * 144.0 && count(10) == 144.0, format!("two-flux {} three-flux {}", count(9), count(10)));
        println!("selftest: {failures} failures");
        if failures > 0 {
            std::process::exit(1);
        }
    }
}
