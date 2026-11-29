//! Variational analysis and correlated fits of 0++ glueball operator streams (from `glueball_gpu` or `glueball_cpu`).
//! Usage: glueball_fit <T> <bins per replica> <replica.tsv>[:<replica.tsv>...]
//!
//! For each measurement and smearing levels i, j the correlator matrix is
//!   C_ij(t) = <A_ij(t)> - <B_i><B_j>,  A_ij(t) = (1/T) sum_t0 [O_i(t0) O_j(t0+t) + O_j(t0) O_i(t0+t)] / 2,  B_i = (1/T) sum_t0 O_i(t0).
//! Errors: jackknife over contiguous bins within each replica (all replicas pooled), applied to the whole analysis.
//!
//! Variational step: solve C(t1) v = lambda C(t0) v with (t0, t1) = (0, 1) (Cholesky of C(0), then
//! Jacobi on the symmetric reduced matrix) and keep the vector of the largest lambda. The projected correlator
//! c(t) = v^T C(t) v is analysed separately on the full sample and on every jackknife deletion.
//!
//! Output, all for the projected correlator: effective masses -ln c(t+1)/c(t) and the periodic (cosh) effective mass; then
//! one-state fits c(t) = A [exp(-m t) + exp(-m (T - t))] over windows [t_min, t_max] of 2 to 5 time points within [1, T/2],
//! correlated chi^2 with the jackknife covariance, m and its jackknife error. By default every deletion refits v and
//! re-estimates its inverse covariance by a nested jackknife over the remaining bins. Every double deletion (b,k)
//! refits its own vector before projecting the correlator used for deletion b's covariance; no frozen-vector or
//! frozen-W mode is used. A trailing partial measurement group is rejected, while complete measurements beyond
//! the last full bin of a replica are dropped. All pooled bins must have the same measurement count because the
//! equal-delete jackknife factor is invalid otherwise; prepare derived replicas with a common used block size.
//! All these windows are printed: choosing one afterwards is a decision to report, not a property of the data.
//! A non-positive mass-ratio pair or an invalid fit/covariance is marked unavailable without suppressing other
//! diagnostics or windows; no error bar is formed from only the successful deletions. Zero valid fit windows is an
//! error. Invalid input and full-sample, deletion, or double-deletion GEVP failures remain fatal.
//! Pre-registered for YM-N05 (2026-11-21, before the new runs): primary window [2,5], check window [3,6].
use std::io::BufRead;

const LEVELS: usize = 4;

fn read_replica(path: &str, nt: usize) -> Result<Vec<Vec<Vec<f64>>>, String> {
    let file = std::fs::File::open(path).map_err(|e| format!("{path}: {e}"))?;
    let f = std::io::BufReader::new(file);
    let mut out: Vec<Vec<Vec<f64>>> = Vec::new();
    let mut cur: Vec<Vec<f64>> = Vec::new();
    for (line_number, line) in f.lines().enumerate() {
        let line = line.map_err(|e| format!("{path}:{}: {e}", line_number + 1))?;
        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() != nt + 1 {
            return Err(format!("{path}:{}: expected level plus {nt} finite fields, got {}", line_number + 1, fields.len().saturating_sub(1)));
        }
        let level: usize = fields[0].parse().map_err(|_| format!("{path}:{}: invalid level {:?}", line_number + 1, fields[0]))?;
        if level != cur.len() {
            return Err(format!("{path}:{}: level {level} out of order; expected {}", line_number + 1, cur.len()));
        }
        let mut row = Vec::with_capacity(nt);
        for field in &fields[1..] {
            let x: f64 = field.parse().map_err(|_| format!("{path}:{}: invalid sample {:?}", line_number + 1, field))?;
            if !x.is_finite() {
                return Err(format!("{path}:{}: non-finite sample", line_number + 1));
            }
            row.push(x);
        }
        cur.push(row);
        if cur.len() == LEVELS {
            out.push(std::mem::take(&mut cur));
        }
    }
    if !cur.is_empty() {
        return Err(format!("{path}: incomplete final measurement ({} of {LEVELS} levels)", cur.len()));
    }
    if out.is_empty() {
        return Err(format!("{path}: no complete measurements"));
    }
    Ok(out)
}

/// Primary per-measurement quantities: A_ij(t) for i <= j, t = 0..=tmax, then B_i.
fn primaries(o: &[Vec<f64>], nt: usize, tmax: usize) -> Vec<f64> {
    let mut v = Vec::with_capacity(LEVELS * (LEVELS + 1) / 2 * (tmax + 1) + LEVELS);
    for i in 0..LEVELS {
        for j in i..LEVELS {
            for t in 0..=tmax {
                let s: f64 = (0..nt).map(|t0| o[i][t0] * o[j][(t0 + t) % nt] + o[j][t0] * o[i][(t0 + t) % nt]).sum();
                v.push(s / (2.0 * nt as f64));
            }
        }
    }
    for i in 0..LEVELS {
        v.push(o[i].iter().sum::<f64>() / nt as f64);
    }
    v
}

/// Correlator matrices C[t][i][j] from primary means.
fn matrices(p: &[f64], tmax: usize) -> Vec<[[f64; LEVELS]; LEVELS]> {
    let b = &p[p.len() - LEVELS..];
    let mut c = vec![[[0.0; LEVELS]; LEVELS]; tmax + 1];
    let mut k = 0;
    for i in 0..LEVELS {
        for j in i..LEVELS {
            for t in 0..=tmax {
                let x = p[k] - b[i] * b[j];
                c[t][i][j] = x;
                c[t][j][i] = x;
                k += 1;
            }
        }
    }
    c
}

fn cholesky(a: &[[f64; LEVELS]; LEVELS]) -> Option<[[f64; LEVELS]; LEVELS]> {
    let mut l = [[0.0; LEVELS]; LEVELS];
    for i in 0..LEVELS {
        for j in 0..=i {
            let s: f64 = a[i][j] - (0..j).map(|k| l[i][k] * l[j][k]).sum::<f64>();
            if i == j {
                if !s.is_finite() || s <= 0.0 {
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
fn jacobi(mut a: [[f64; LEVELS]; LEVELS]) -> ([f64; LEVELS], [[f64; LEVELS]; LEVELS]) {
    let mut v = [[0.0; LEVELS]; LEVELS];
    for i in 0..LEVELS {
        v[i][i] = 1.0;
    }
    for _ in 0..100 {
        let off: f64 = (0..LEVELS).flat_map(|i| (0..LEVELS).map(move |j| (i, j))).filter(|(i, j)| i != j).map(|(i, j)| a[i][j] * a[i][j]).sum();
        if off < 1e-30 {
            break;
        }
        for p in 0..LEVELS {
            for q in p + 1..LEVELS {
                if a[p][q].abs() < 1e-300 {
                    continue;
                }
                let theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
                let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
                let t = if theta == 0.0 { 1.0 } else { t };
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

/// Generalized eigenvector of C(1) v = lambda C(0) v for the largest lambda (normalized v^T C(0) v = 1).
fn variational_vector(c0: &[[f64; LEVELS]; LEVELS], c1: &[[f64; LEVELS]; LEVELS]) -> Result<([f64; LEVELS], f64), String> {
    let l = cholesky(c0).ok_or_else(|| "C(0) is not finite positive definite".to_string())?;
    // M = L^{-1} C1 L^{-T}
    let solve_lower = |b: [f64; LEVELS]| -> [f64; LEVELS] {
        let mut x = [0.0; LEVELS];
        for i in 0..LEVELS {
            x[i] = (b[i] - (0..i).map(|k| l[i][k] * x[k]).sum::<f64>()) / l[i][i];
        }
        x
    };
    let mut y = [[0.0; LEVELS]; LEVELS]; // y = L^{-1} C1, column by column
    for j in 0..LEVELS {
        let col = solve_lower([c1[0][j], c1[1][j], c1[2][j], c1[3][j]]);
        for i in 0..LEVELS {
            y[i][j] = col[i];
        }
    }
    let mut m = [[0.0; LEVELS]; LEVELS]; // m = y L^{-T} = (L^{-1} y^T)^T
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
    if e.iter().any(|x| !x.is_finite()) || w.iter().flatten().any(|x| !x.is_finite()) {
        return Err("generalized eigensolve produced a non-finite value".into());
    }
    let k = (0..LEVELS).max_by(|&a, &b| e[a].total_cmp(&e[b])).unwrap();
    // v = L^{-T} w_k
    let mut v = [0.0; LEVELS];
    for i in (0..LEVELS).rev() {
        v[i] = (w[i][k] - (i + 1..LEVELS).map(|r| l[r][i] * v[r]).sum::<f64>()) / l[i][i];
    }
    if v.iter().any(|x| !x.is_finite()) {
        return Err("generalized eigenvector is non-finite".into());
    }
    Ok((v, e[k]))
}

fn project(c: &[[f64; LEVELS]; LEVELS], v: &[f64; LEVELS]) -> f64 {
    (0..LEVELS).map(|i| (0..LEVELS).map(|j| v[i] * c[i][j] * v[j]).sum::<f64>()).sum()
}

/// Mass with cosh(m (t + 1 - T/2)) / cosh(m (t - T/2)) = r, by bisection; NaN if no solution.
fn cosh_mass(r: f64, t: usize, nt: usize) -> f64 {
    let h = nt as f64 / 2.0;
    let g = |m: f64| (m * (t as f64 + 1.0 - h)).cosh() / (m * (t as f64 - h)).cosh() - r;
    let (mut lo, mut hi) = (1e-6, 10.0);
    if !(r > 0.0 && r < 1.0) || g(lo) * g(hi) > 0.0 {
        return f64::NAN;
    }
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if g(lo) * g(mid) <= 0.0 { hi = mid } else { lo = mid }
    }
    0.5 * (lo + hi)
}

/// Ratio of adjacent correlator values. Both values must be strictly positive:
/// two negative values can otherwise produce a plausible-looking logarithmic mass.
fn positive_correlator_ratio(c: &[f64], t: usize) -> Result<f64, String> {
    let earlier = *c.get(t).ok_or_else(|| format!("missing correlator at t={t}"))?;
    let later = *c.get(t + 1).ok_or_else(|| format!("missing correlator at t={}", t + 1))?;
    if !earlier.is_finite() || !later.is_finite() {
        return Err(format!("non-finite correlator pair at t={t}"));
    }
    if earlier <= 0.0 || later <= 0.0 {
        return Err(format!("non-positive correlator pair C({t})={earlier}, C({})={later}", t + 1));
    }
    let ratio = later / earlier;
    if !ratio.is_finite() || ratio <= 0.0 {
        return Err(format!("invalid correlator ratio at t={t}"));
    }
    Ok(ratio)
}

fn invert(a: &[Vec<f64>]) -> Option<Vec<Vec<f64>>> {
    let n = a.len();
    if n == 0 || a.iter().any(|row| row.len() != n || row.iter().any(|x| !x.is_finite())) {
        return None;
    }
    let mut m: Vec<Vec<f64>> = a.iter().enumerate().map(|(i, r)| { let mut r = r.clone(); r.extend((0..n).map(|j| if i == j { 1.0 } else { 0.0 })); r }).collect();
    for col in 0..n {
        let piv = (col..n).max_by(|&x, &y| m[x][col].abs().total_cmp(&m[y][col].abs()))?;
        if !m[piv][col].is_finite() || m[piv][col].abs() < 1e-300 {
            return None;
        }
        m.swap(col, piv);
        let d = m[col][col];
        for k in 0..2 * n { m[col][k] /= d; }
        for r in 0..n {
            if r != col {
                let f = m[r][col];
                for k in 0..2 * n { m[r][k] -= f * m[col][k]; }
            }
        }
    }
    let out: Vec<Vec<f64>> = m.into_iter().map(|r| r[n..].to_vec()).collect();
    if out.iter().flatten().any(|x| !x.is_finite()) { None } else { Some(out) }
}

/// Correlated one-state cosh fit over times ts with inverse covariance w: (m, A, chi^2).
fn cosh_fit(c: &[f64], ts: &[usize], nt: usize, w: &[Vec<f64>]) -> (f64, f64, f64) {
    let basis = |m: f64| -> Vec<f64> { ts.iter().map(|&t| (-m * t as f64).exp() + (-m * (nt - t) as f64).exp()).collect() };
    let chi = |m: f64| -> (f64, f64) {
        let f = basis(m);
        let n = ts.len();
        let fwf: f64 = (0..n).map(|i| (0..n).map(|j| f[i] * w[i][j] * f[j]).sum::<f64>()).sum();
        let fwc: f64 = (0..n).map(|i| (0..n).map(|j| f[i] * w[i][j] * c[j]).sum::<f64>()).sum();
        let a = fwc / fwf;
        let r: Vec<f64> = (0..n).map(|i| c[i] - a * f[i]).collect();
        ((0..n).map(|i| (0..n).map(|j| r[i] * w[i][j] * r[j]).sum::<f64>()).sum(), a)
    };
    let mut best = (f64::INFINITY, 0.05);
    let mut m = 0.02;
    while m < 4.0 {
        let (x, _) = chi(m);
        if x < best.0 { best = (x, m) }
        m += 0.01;
    }
    let (mut lo, mut hi) = (best.1 - 0.01, best.1 + 0.01);
    for _ in 0..80 {
        let (a, b) = (lo + 0.382 * (hi - lo), lo + 0.618 * (hi - lo));
        if chi(a).0 < chi(b).0 { hi = b } else { lo = a }
    }
    let m = 0.5 * (lo + hi);
    let (x, a) = chi(m);
    (m, a, x)
}

fn positive_definite(a: &[Vec<f64>]) -> bool {
    let n = a.len();
    if n == 0 || a.iter().any(|row| row.len() != n || row.iter().any(|x| !x.is_finite())) {
        return false;
    }
    for i in 0..n {
        for j in 0..i {
            let scale = 1.0_f64.max(a[i][j].abs()).max(a[j][i].abs());
            if (a[i][j] - a[j][i]).abs() > 1e-8 * scale {
                return false;
            }
        }
    }
    let mut l = vec![vec![0.0; n]; n];
    for i in 0..n {
        for j in 0..=i {
            let s = a[i][j] - (0..j).map(|k| l[i][k] * l[j][k]).sum::<f64>();
            if !s.is_finite() {
                return false;
            }
            if i == j {
                if s <= 0.0 {
                    return false;
                }
                l[i][i] = s.sqrt();
            } else {
                l[i][j] = s / l[j][j];
            }
        }
    }
    true
}

fn covariance_inverse(samples: &[Vec<f64>], ts: &[usize]) -> Result<Vec<Vec<f64>>, String> {
    let nb = samples.len();
    if nb < 2 {
        return Err("covariance needs at least two delete-one samples".into());
    }
    let n = ts.len();
    let mut means = vec![0.0; n];
    for sample in samples {
        if sample.iter().any(|x| !x.is_finite()) {
            return Err("non-finite projected correlator in covariance".into());
        }
        for (i, &t) in ts.iter().enumerate() {
            means[i] += sample[t] / nb as f64;
        }
    }
    let mut cov = vec![vec![0.0; n]; n];
    for sample in samples {
        for i in 0..n {
            for j in 0..n {
                cov[i][j] += (sample[ts[i]] - means[i]) * (sample[ts[j]] - means[j]);
            }
        }
    }
    let factor = (nb as f64 - 1.0) / nb as f64;
    for row in &mut cov {
        for x in row {
            *x *= factor;
        }
    }
    if !positive_definite(&cov) {
        return Err("singular, non-finite, or non-positive-definite jackknife covariance".into());
    }
    let inverse = invert(&cov).ok_or_else(|| "singular or non-finite jackknife covariance inversion".to_string())?;
    if !positive_definite(&inverse) {
        return Err("inverse jackknife covariance is not finite positive definite".into());
    }
    Ok(inverse)
}

fn checked_cosh_fit(c: &[f64], ts: &[usize], nt: usize, w: &[Vec<f64>]) -> Result<(f64, f64, f64), String> {
    if c.len() != ts.len() || w.len() != ts.len() || w.iter().any(|row| row.len() != ts.len()) {
        return Err("fit/covariance dimensions do not match".into());
    }
    if c.iter().any(|x| !x.is_finite()) || w.iter().flatten().any(|x| !x.is_finite()) {
        return Err("non-finite fit input".into());
    }
    if !positive_definite(w) {
        return Err("fit inverse covariance is not finite positive definite".into());
    }
    let fit = cosh_fit(c, ts, nt, w);
    if !fit.0.is_finite() || !fit.1.is_finite() || !fit.2.is_finite() {
        return Err("one-state fit failed (non-finite mass, amplitude, or chi^2)".into());
    }
    if fit.2 < 0.0 {
        return Err(format!("one-state fit produced negative chi^2 = {}; covariance is numerically invalid", fit.2));
    }
    Ok(fit)
}

/// Full-sample and delete-one one-state fits. `outer[b]` is the full analysis with bin b removed;
/// `inner[b]` contains double-deletion analyses, each projected with its own refitted variational vector.
fn fit_window(
    full: &[f64],
    outer: &[Vec<f64>],
    inner: &[Vec<Vec<f64>>],
    ts: &[usize],
    nt: usize,
) -> Result<(f64, f64, f64, Vec<f64>), String> {
    if outer.len() < 3 || inner.len() != outer.len() || inner.iter().any(|x| x.len() + 1 != outer.len()) {
        return Err("nested jackknife needs matching outer samples and at least three bins".into());
    }
    let pick = |c: &[f64]| -> Vec<f64> { ts.iter().map(|&t| c[t]).collect() };
    let w_full = covariance_inverse(outer, ts)?;
    let (mass, _, chi2) = checked_cosh_fit(&pick(full), ts, nt, &w_full)?;
    let mut deletion_masses = Vec::with_capacity(outer.len());
    for b in 0..outer.len() {
        let w_delete = covariance_inverse(&inner[b], ts).map_err(|e| format!("deletion {b}: {e}"))?;
        let m = checked_cosh_fit(&pick(&outer[b]), ts, nt, &w_delete)
            .map_err(|e| format!("deletion {b}: {e}"))?.0;
        deletion_masses.push(m);
    }
    let nb = deletion_masses.len() as f64;
    let mean = deletion_masses.iter().sum::<f64>() / nb;
    let variance = deletion_masses.iter().map(|x| (x - mean) * (x - mean)).sum::<f64>() * (nb - 1.0) / nb;
    if !variance.is_finite() {
        return Err("non-finite jackknife variance".into());
    }
    Ok((mass, variance.sqrt(), chi2, deletion_masses))
}

fn validate_pooled_bins(bins: &[(Vec<f64>, usize)]) -> Result<(usize, usize), String> {
    let (first, block_size) = bins.first().ok_or_else(|| "no pooled bins".to_string())?;
    let dim = first.len();
    if dim == 0 || *block_size == 0 {
        return Err("empty pooled bin".into());
    }
    for (index, (primary, size)) in bins.iter().enumerate() {
        if primary.len() != dim {
            return Err(format!("inconsistent primary-vector length at bin {index}"));
        }
        if *size != *block_size {
            return Err(format!("unequal pooled bin sizes: bin 0 has {block_size} measurements but bin {index} has {size}; equal-delete jackknife errors require a common used block size in every replica"));
        }
    }
    Ok((dim, *block_size))
}

fn run() -> Result<(), String> {
    let args: Vec<String> = std::env::args().collect();
    if args.len() != 4 {
        eprintln!("usage: glueball_fit <T> <bins per replica> <replica.tsv>[:<replica.tsv>...]");
        std::process::exit(2);
    }
    let nt: usize = args[1].parse().map_err(|_| "T must be an integer")?;
    let bins_per: usize = args[2].parse().map_err(|_| "bins per replica must be an integer")?;
    if nt < 4 || bins_per == 0 {
        return Err("T must be at least 4 and bins per replica must be positive".into());
    }
    let tmax = nt / 2;
    // bin sums of the primaries over every replica
    let mut bins: Vec<(Vec<f64>, usize)> = Vec::new();
    let mut total = 0usize;
    for path in args[3].split(':') {
        let cfgs = read_replica(path, nt)?;
        let size = cfgs.len() / bins_per;
        if size == 0 {
            return Err(format!("{path}: fewer measurements than bins"));
        }
        for b in 0..bins_per {
            let mut s: Vec<f64> = Vec::new();
            for o in &cfgs[b * size..(b + 1) * size] {
                let p = primaries(o, nt, tmax);
                if s.is_empty() { s = p } else { for (x, y) in s.iter_mut().zip(p) { *x += y } }
            }
            bins.push((s, size));
            total += size;
        }
        eprintln!("{path}: {} measurements, {bins_per} bins of {size}, {} complete trailing measurements dropped", cfgs.len(), cfgs.len() - bins_per * size);
    }
    let (dim, _block_size) = validate_pooled_bins(&bins)?;
    let sum_all: Vec<f64> = (0..dim).map(|k| bins.iter().map(|b| b.0[k]).sum()).collect();
    let means = |skip: &[usize]| -> Vec<f64> {
        let removed: usize = skip.iter().map(|&b| bins[b].1).sum();
        if removed >= total {
            return vec![f64::NAN; dim];
        }
        (0..dim).map(|k| {
            let removed_sum: f64 = skip.iter().map(|&b| bins[b].0[k]).sum();
            (sum_all[k] - removed_sum) / (total - removed) as f64
        }).collect()
    };
    let nb = bins.len();
    if nb < 3 {
        return Err("at least three pooled bins are required for nested covariance refits".into());
    }
    let full = matrices(&means(&[]), tmax);
    let (v, lambda) = variational_vector(&full[0], &full[1]).map_err(|e| format!("full sample: {e}"))?;
    if lambda <= 0.0 {
        return Err(format!("full sample: largest generalized eigenvalue must be positive, got {lambda}"));
    }
    let jk: Vec<Vec<[[f64; LEVELS]; LEVELS]>> = (0..nb).map(|b| matrices(&means(&[b]), tmax)).collect();
    let mut v_jk = Vec::with_capacity(nb);
    for (b, matrices) in jk.iter().enumerate() {
        let (vb, _) = variational_vector(&matrices[0], &matrices[1]).map_err(|e| format!("deletion {b}: {e}"))?;
        v_jk.push(vb);
    }
    let corr = |c: &Vec<[[f64; LEVELS]; LEVELS]>, vector: &[f64; LEVELS]| -> Vec<f64> {
        c.iter().map(|m| project(m, vector)).collect()
    };
    let c_full = corr(&full, &v);
    let c_jk: Vec<Vec<f64>> = jk.iter().zip(&v_jk).map(|(c, vb)| corr(c, vb)).collect();
    let mut c_jk_inner: Vec<Vec<Vec<f64>>> = Vec::with_capacity(nb);
    for b in 0..nb {
        let mut reduced = Vec::with_capacity(nb - 1);
        for k in 0..nb {
            if k != b {
                let matrices = matrices(&means(&[b, k]), tmax);
                let (v_bk, _) = variational_vector(&matrices[0], &matrices[1])
                    .map_err(|e| format!("double deletion ({b},{k}): {e}"))?;
                reduced.push(corr(&matrices, &v_bk));
            }
        }
        c_jk_inner.push(reduced);
    }
    let jk_err = |f: &dyn Fn(&[f64]) -> Result<f64, String>| -> Result<(f64, f64), String> {
        let est = f(&c_full)?;
        let vals: Vec<f64> = c_jk.iter().map(|c| f(c)).collect::<Result<_, _>>()?;
        if !est.is_finite() || vals.iter().any(|x| !x.is_finite()) {
            return Err("non-finite full-sample or delete-one estimate".into());
        }
        let m = vals.iter().sum::<f64>() / nb as f64;
        let var = vals.iter().map(|x| (x - m) * (x - m)).sum::<f64>() * (nb as f64 - 1.0) / nb as f64;
        if !var.is_finite() || var < 0.0 {
            return Err(format!("invalid jackknife variance {var}"));
        }
        Ok((est, var.sqrt()))
    };
    println!("T={nt} replicas={} bins={nb} measurements={total}", args[3].split(':').count());
    println!("jackknife analysis: refit variational vector and nested covariance for every deletion (default)");
    println!("variational vector (levels 0,4,8,16 APE; C(0)-normalized): [{}], lambda(0,1) = {lambda:.5} -> m = {:.4}",
        v.iter().map(|x| format!("{x:.4}")).collect::<Vec<_>>().join(", "), -lambda.ln());
    let mut line = String::from("effective mass   ");
    let mut line2 = String::from("cosh eff. mass   ");
    for t in 0..tmax.min(8) {
        match jk_err(&|c: &[f64]| positive_correlator_ratio(c, t).map(|r| -r.ln())) {
            Ok((m, e)) => line += &format!(" t={t}: {m:.3}({:.0})", e * 1000.0),
            Err(error) => {
                line += &format!(" t={t}: unavailable");
                eprintln!("log-ratio effective mass t={t} unavailable: {error}");
            }
        }
        match jk_err(&|c: &[f64]| positive_correlator_ratio(c, t).map(|r| cosh_mass(r, t, nt))) {
            Ok((m, e)) => line2 += &format!(" t={t}: {m:.3}({:.0})", e * 1000.0),
            Err(error) => {
                line2 += &format!(" t={t}: unavailable");
                eprintln!("cosh effective mass t={t} unavailable: {error}");
            }
        }
    }
    println!("{line}\n{line2}");
    println!("one-state cosh fits, correlated (jackknife covariance):");
    let mut valid_windows = 0usize;
    for tmin in 1..tmax {
        for tend in tmin + 1..=tmax.min(tmin + 4) {
            let ts: Vec<usize> = (tmin..=tend).collect();
            let n = ts.len();
            match fit_window(&c_full, &c_jk, &c_jk_inner, &ts, nt) {
                Ok((m, err, chi2, _)) => {
                    valid_windows += 1;
                    let dof = n - 2;
                    let chi_s = if dof > 0 { format!("{:.2}", chi2 / dof as f64) } else { "-".into() };
                    let flag = if m < 0.03 || m > 3.98 { "  (fit at the edge of the search range: noise)" } else { "" };
                    println!("  [{tmin},{tend}]: am = {m:.4}({:.0})  chi2/dof = {chi_s} (dof {dof}){flag}", err * 10000.0);
                }
                Err(error) => {
                    println!("  [{tmin},{tend}]: unavailable ({error})");
                }
            }
        }
    }
    if valid_windows == 0 {
        return Err("no valid fit windows".into());
    }
    Ok(())
}

fn main() {
    if let Err(error) = run() {
        eprintln!("glueball_fit: {error}");
        std::process::exit(1);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn synthetic_correlated_streams() -> (Vec<f64>, Vec<Vec<f64>>, Vec<Vec<Vec<f64>>>) {
        let nt = 16;
        let bins = 6;
        let noise = [-0.15, -0.09, -0.03, 0.03, 0.09, 0.15];
        let model = |t: usize| (-0.35 * t as f64).exp() + (-0.35 * (nt - t) as f64).exp();
        let raw: Vec<Vec<f64>> = (0..bins).map(|b| {
            (0..=nt / 2).map(|t| {
                let common_time_shape = 1.0 + 0.15 * t as f64;
                let oscillation = |k: usize| (((k + 1) * (t + 2)) as f64 * 0.73).sin();
                let mean_oscillation: f64 = (0..bins).map(oscillation).sum::<f64>() / bins as f64;
                let independent_time_shape = 0.04 * (oscillation(b) - mean_oscillation);
                model(t) * (1.0 + noise[b] * common_time_shape + independent_time_shape)
            }).collect()
        }).collect();
        let mean = |omit: &[usize]| -> Vec<f64> {
            (0..=nt / 2).map(|t| {
                raw.iter().enumerate().filter(|(b, _)| !omit.contains(b)).map(|(_, c)| c[t]).sum::<f64>()
                    / (bins - omit.len()) as f64
            }).collect()
        };
        let full = mean(&[]);
        let outer: Vec<Vec<f64>> = (0..bins).map(|b| mean(&[b])).collect();
        let inner: Vec<Vec<Vec<f64>>> = (0..bins).map(|b| {
            (0..bins).filter(|&k| k != b).map(|k| mean(&[b, k])).collect()
        }).collect();
        (full, outer, inner)
    }

    #[test]
    fn jackknife_refits_covariance_on_synthetic_correlated_stream() {
        let (full, outer, inner) = synthetic_correlated_streams();
        let ts = [1, 2, 3, 4];
        let (mass, error, _, deletions) = fit_window(&full, &outer, &inner, &ts, 16).unwrap();
        assert!((mass - 0.35).abs() < 1e-8, "full correlated synthetic fit: {mass}");
        assert!(error > 0.0 && error.is_finite());

        // Independent reference for deletion zero: inverse covariance from that deletion's inner samples.
        let w = covariance_inverse(&inner[0], &ts).unwrap();
        let reduced: Vec<f64> = ts.iter().map(|&t| outer[0][t]).collect();
        let expected = checked_cosh_fit(&reduced, &ts, 16, &w).unwrap().0;
        assert!((deletions[0] - expected).abs() < 1e-12);

        // The archived frozen-W procedure is a different estimator on this stream.
        let frozen = covariance_inverse(&outer, &ts).unwrap();
        let old = checked_cosh_fit(&reduced, &ts, 16, &frozen).unwrap().0;
        assert!((old - expected).abs() > 1e-8, "test must distinguish refit from frozen covariance");
    }

    #[test]
    fn variational_vector_is_not_frozen_between_deletions() {
        let c0 = [[1.0, 0.0, 0.0, 0.0], [0.0, 1.0, 0.0, 0.0], [0.0, 0.0, 1.0, 0.0], [0.0, 0.0, 0.0, 1.0]];
        let mut full = [[0.0; LEVELS]; LEVELS];
        let mut delete = [[0.0; LEVELS]; LEVELS];
        for i in 0..LEVELS {
            full[i][i] = [0.5, 0.4, 0.3, 0.2][i];
            delete[i][i] = [0.1, 0.9, 0.2, 0.3][i];
        }
        let (v, _) = variational_vector(&c0, &full).unwrap();
        let (v_delete, _) = variational_vector(&c0, &delete).unwrap();
        assert!((v[0].abs() - 1.0).abs() < 1e-12);
        assert!((v_delete[1].abs() - 1.0).abs() < 1e-12);
        assert!((v[0] - v_delete[0]).abs() > 0.9);
    }

    #[test]
    fn periodic_one_state_log_ratio_is_not_an_energy_upper_bound() {
        for (energy, expected) in [(0.2, 0.1721966741340217), (0.5, 0.49843578131604366)] {
            let c = |t: i32| (-energy * t as f64).exp() + (-energy * (16 - t) as f64).exp();
            let effective = -(c(2) / c(1)).ln();
            assert!(effective < energy);
            assert!((effective - expected).abs() < 1e-12);
        }
    }

    #[test]
    fn failed_covariance_and_nonfinite_samples_are_rejected() {
        let ts = [1, 2];
        let flat = vec![vec![1.0; 9]; 4];
        assert!(covariance_inverse(&flat, &ts).unwrap_err().contains("singular"));
        let (full, mut outer, inner) = synthetic_correlated_streams();
        outer[0][1] = f64::NAN;
        assert!(fit_window(&full, &outer, &inner, &[1, 2, 3], 16).is_err());

        let negative_w = vec![vec![-1.0, 0.0], vec![0.0, -1.0]];
        let (_, _, negative_chi2) = cosh_fit(&[1.0, 0.5], &ts, 16, &negative_w);
        assert!(negative_chi2 < 0.0);
        assert!(checked_cosh_fit(&[1.0, 0.5], &ts, 16, &negative_w).is_err());
        assert!(validate_pooled_bins(&[(vec![1.0], 4), (vec![1.0], 3)]).unwrap_err().contains("unequal"));
    }

    #[test]
    fn negative_correlator_pairs_have_no_mass_ratio() {
        let both_negative = [-2.0, -1.0];
        let error = positive_correlator_ratio(&both_negative, 0).unwrap_err();
        assert!(error.contains("non-positive correlator pair"), "{error}");
        assert!(positive_correlator_ratio(&[-1.0, 1.0], 0).is_err());
        assert!(positive_correlator_ratio(&[1.0, -1.0], 0).is_err());
        assert_eq!(positive_correlator_ratio(&[2.0, 1.0], 0).unwrap(), 0.5);
    }

    #[test]
    fn late_bad_window_leaves_an_earlier_fit_result_usable() {
        let (mut full, mut outer, mut inner) = synthetic_correlated_streams();
        let early = fit_window(&full, &outer, &inner, &[1, 2, 3, 4], 16).unwrap();
        assert!(early.0.is_finite() && early.1.is_finite());

        for correlator in std::iter::once(&mut full)
            .chain(outer.iter_mut())
            .chain(inner.iter_mut().flatten())
        {
            correlator[6] = correlator[5];
            correlator[7] = correlator[5];
        }
        let error = fit_window(&full, &outer, &inner, &[5, 6, 7], 16).unwrap_err();
        assert!(error.contains("covariance"), "{error}");
        assert!(early.0.is_finite() && early.1.is_finite());
    }

    #[test]
    fn connected_correlator_is_invariant_to_constant_operator_shifts() {
        let nt = 8;
        let original: Vec<Vec<f64>> = (0..LEVELS).map(|i| {
            (0..nt).map(|t| ((i + 1) * (t + 2)) as f64 * 0.31).collect()
        }).collect();
        let shifted: Vec<Vec<f64>> = original.iter().enumerate().map(|(i, row)| {
            row.iter().map(|x| x + [3.1, -2.2, 1.7, -0.4][i]).collect()
        }).collect();
        let left = matrices(&primaries(&original, nt, nt / 2), nt / 2);
        let right = matrices(&primaries(&shifted, nt, nt / 2), nt / 2);
        for (a, b) in left.iter().flatten().flatten().zip(right.iter().flatten().flatten()) {
            assert!((a - b).abs() < 1e-12, "constant shift changed connected matrix element: {a} versus {b}");
        }
    }
}
