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
use std::io::BufRead;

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
}

/// Sums over the measurements of one bin.
#[derive(Clone)]
struct Bin {
    n: usize,
    g: Vec<Vec<f64>>,
    p: Vec<Vec<f64>>,
    b: Vec<f64>,
}

fn read_file(path: &str) -> (Header, Vec<Bin>) {
    let f = std::io::BufReader::new(std::fs::File::open(path).unwrap_or_else(|e| panic!("{path}: {e}")));
    let mut h = Header { l: 0, nt: 0, tmax: 0, g: Vec::new(), p: Vec::new() };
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
        let vals: Vec<f64> = match w[4..].iter().map(|x| x.parse::<f64>()).collect() {
            Ok(v) => v,
            Err(_) => continue,
        };
        if cur.as_ref().map(|c| c.0 != bin).unwrap_or(true) {
            cur = Some((bin, Bin { n, g: vec![Vec::new(); h.g.len()], p: vec![Vec::new(); h.p.len()], b: Vec::new() }));
        }
        let c = &mut cur.as_mut().unwrap().1;
        match w[0] {
            "G" if class < h.g.len() && vals.len() == width => c.g[class] = vals,
            "P" if class < h.p.len() && vals.len() == width => c.p[class] = vals,
            "GB" if vals.len() == LEVELS => {
                c.b = vals;
                // GB is the last line of a block: keep the bin only if every class arrived
                if c.g.iter().all(|v| v.len() == width) && c.p.iter().all(|v| v.len() == width) {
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
}

/// Correlator matrices C[t][i][j] from mean A (and mean B when the vacuum is subtracted).
fn matrices(a: &[f64], b: Option<&[f64]>, tmax: usize) -> Vec<M4> {
    let mut c = vec![[[0.0; LEVELS]; LEVELS]; tmax + 1];
    let mut k = 0;
    for i in 0..LEVELS {
        for j in i..LEVELS {
            for t in 0..=tmax {
                let x = a[k] - b.map(|b| b[i] * b[j]).unwrap_or(0.0);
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

/// Effective masses E_0, E_1, E_2 of one class: full sample and each jackknife sample; NaN where c(t+1)/c(t) <= 0.
struct Class {
    full: [f64; 3],
    jk: Vec<[f64; 3]>,
    one_level: bool,
}

fn eff(c: &[f64]) -> [f64; 3] {
    let mut e = [f64::NAN; 3];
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

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() != 4 {
        eprintln!("usage: dispersion_fit <n> <bins per replica> <replica-disp.tsv>[:<replica-disp.tsv>...]");
        std::process::exit(2);
    }
    let n: f64 = args[1].parse().unwrap();
    let bins_per: usize = args[2].parse().unwrap();
    let mut header: Option<Header> = None;
    let mut bins: Vec<Bin> = Vec::new();
    for path in args[3].split(':') {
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
            assert!(h0.l == h.l && h0.nt == h.nt && h0.g.len() == h.g.len() && h0.p.len() == h.p.len(), "{path}: different lattice");
        } else {
            header = Some(h);
        }
    }
    let h = header.unwrap();
    let nb = bins.len();
    let total: usize = bins.iter().map(|b| b.n).sum();
    let mut all = bins[0].clone();
    for x in &bins[1..] {
        add(&mut all, x);
    }
    // mean of a sum vector with bin `skip` left out
    let mean = |sum: &[f64], part: Option<(&[f64], usize)>| -> Vec<f64> {
        match part {
            None => sum.iter().map(|x| x / total as f64).collect(),
            Some((p, np)) => sum.iter().zip(p).map(|(x, y)| (x - y) / (total - np) as f64).collect(),
        }
    };
    let analyse = |sum: &dyn Fn(&Bin) -> &Vec<f64>, vacuum: bool| -> Class {
        let b_full = mean(&all.b, None);
        let full = matrices(&mean(sum(&all), None), if vacuum { Some(&b_full) } else { None }, h.tmax);
        let (v, one_level) = match variational_vector(&full[0], &full[1]) {
            Some(v) => (v, false),
            None => ([0.0, 0.0, 0.0, 1.0], true),
        };
        let corr = |c: &Vec<M4>, v: &[f64; LEVELS]| -> Vec<f64> { c.iter().map(|m| project(m, v)).collect() };
        // the variational vector is solved again in every jackknife sample (as in `glueball_fit` since YM-O07)
        let mut one_level = one_level;
        let jk = bins.iter().map(|b| {
            let bj = mean(&all.b, Some((&b.b, b.n)));
            let c = matrices(&mean(sum(&all), Some((sum(b), b.n))), if vacuum { Some(&bj) } else { None }, h.tmax);
            let vb = if one_level { None } else { variational_vector(&c[0], &c[1]) };
            match vb {
                Some(vb) => eff(&corr(&c, &vb)),
                None => {
                    one_level = true;
                    [f64::NAN; 3]
                }
            }
        }).collect::<Vec<_>>();
        if one_level {
            // C(0) failed to be positive definite in the full sample or in a jackknife sample: one level throughout
            let v1 = [0.0, 0.0, 0.0, 1.0];
            let jk = bins.iter().map(|b| {
                let bj = mean(&all.b, Some((&b.b, b.n)));
                eff(&corr(&matrices(&mean(sum(&all), Some((sum(b), b.n))), if vacuum { Some(&bj) } else { None }, h.tmax), &v1))
            }).collect();
            return Class { full: eff(&corr(&full, &v1)), jk, one_level };
        }
        Class { full: eff(&corr(&full, &v)), jk, one_level }
    };
    let g: Vec<Class> = (0..h.g.len()).map(|c| analyse(&|b: &Bin| &b.g[c], c == 0)).collect();
    let p: Vec<Class> = (0..h.p.len()).map(|c| analyse(&|b: &Bin| &b.p[c], false)).collect();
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
