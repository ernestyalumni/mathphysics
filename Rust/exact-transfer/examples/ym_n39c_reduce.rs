//! YM-N39c host side (standard library only): job tables for the GPU, guard columns, directed
//! Loewner enclosure and exact integer PSD floor, comparison with N39b.
//!
//!   ym_n39c_reduce jobs BETA FEATURES STATES GRAM OUT_JOBS
//!   ym_n39c_reduce moments GPU_MOMENTS
//!   ym_n39c_reduce reduce BETA FEATURES STATES GRAM JOBS GPU N39B_PENCILS OUT_ROWS
//!
//! BETA is one of 0, 1/10, 1/2.
#[path = "support/ym_n36b_common.rs"]
#[allow(dead_code)]
mod n36;
#[path = "support/ym_n39c_common.rs"]
#[allow(dead_code)]
mod common;
use common::*;
use n36::Iv;
use std::collections::HashMap;
use std::fmt::Write as FmtWrite;
use std::fs;

const ETAS: [(i128, i128, &str); 5] = [(1, 50, "1/50"), (1, 1000, "1/1000"), (1, 100000, "1/10^5"), (1, 10000000, "1/10^7"), (0, 1, "0")];
const Q0S: [(i128, i128, &str); 2] = [(1, 2, "1/2"), (1, 15, "1/15")];
const NENT: usize = NS * (NS + 1) / 2;

fn parse_beta(s: &str) -> (i128, i128) {
    parse_rat(s)
}

fn build_jobs(bs: &Basis, ch: &Chain) -> Vec<Job> {
    let mut jobs = vec![];
    for (name, pin) in pins() {
        for p in [9usize, 18] {
            let id = jobs.len();
            jobs.push(make_job(id, bs, ch, p, p / 3, &name, &pin));
        }
    }
    jobs
}

fn jobs_text(beta: (i128, i128), jobs: &[Job]) -> String {
    let mut s = String::new();
    writeln!(s, "beta {} {}", beta.0, beta.1).unwrap();
    writeln!(s, "njobs {}", jobs.len()).unwrap();
    for j in jobs {
        writeln!(s, "job {} {} {}", j.id, j.p, j.pin_name).unwrap();
        writeln!(s, "kappa {} {} {}", f2h(j.kappa[0]), f2h(j.kappa[1]), f2h(j.kappa[2])).unwrap();
        for (k, v) in j.vecs.iter().enumerate() {
            let lo: Vec<String> = v.iter().map(|x| f2h(x.lo)).collect();
            let hi: Vec<String> = v.iter().map(|x| f2h(x.hi)).collect();
            writeln!(s, "vec {} {} {}", k, lo.join(" "), hi.join(" ")).unwrap();
        }
    }
    s
}

fn haar_moment(e: [usize; 4]) -> Rat {
    if e.iter().any(|x| x % 2 == 1) {
        return (0, 1);
    }
    let kk: usize = e.iter().map(|x| x / 2).sum();
    let mut nm: i128 = 1;
    for x in e {
        for j in 0..(x / 2) {
            nm *= (2 * j + 1) as i128;
        }
    }
    let mut dn: i128 = 1i128 << kk;
    for j in 2..=(kk + 1) {
        dn *= j as i128;
    }
    (nm, dn)
}

fn check_moments(path: &str) {
    let text = fs::read_to_string(path).unwrap();
    let mut count = 0;
    let mut maxw: f64 = 0.0;
    let mut bad = 0;
    for line in text.lines() {
        let f: Vec<&str> = line.split_whitespace().collect();
        assert_eq!(f[0], "mom");
        let e = [f[1].parse().unwrap(), f[2].parse().unwrap(), f[3].parse().unwrap(), f[4].parse().unwrap()];
        let g = Iv { lo: h2f(f[5]), hi: h2f(f[6]) };
        let x = iv_rat(haar_moment(e));
        let ok = g.lo <= x.hi && x.lo <= g.hi && g.hi - g.lo <= 1e-13;
        if !ok {
            bad += 1;
            println!("MOMENT MISMATCH {:?} gpu [{:e},{:e}] exact [{:e},{:e}]", e, g.lo, g.hi, x.lo, x.hi);
        }
        maxw = maxw.max(g.hi - g.lo);
        count += 1;
    }
    println!("GPU moment table: {} exponent vectors, {} failures, max interval width {:e}", count, bad, maxw);
    if count != 1365 || bad > 0 {
        println!("MOMENT CHECK FAILED");
        std::process::exit(1);
    }
    println!("MOMENT CHECK PASSED");
}

// ------------------------------------------------------------------ interval helpers

fn up(x: f64) -> f64 {
    Iv::pt(x).hi
}

fn sqrt_up(x: f64) -> f64 {
    if x <= 0.0 {
        return 0.0;
    }
    x.sqrt().next_up().next_up()
}

fn scaled(a: &[Iv], s: Iv) -> Vec<Iv> {
    a.iter().map(|x| x.mul(s)).collect()
}

fn add_m(a: &[Iv], b: &[Iv]) -> Vec<Iv> {
    a.iter().zip(b).map(|(x, y)| x.add(*y)).collect()
}

fn point_mat(m: &[f64]) -> Vec<Iv> {
    m.iter().map(|&x| Iv::pt(x)).collect()
}

/// midpoint matrix and the upward row-sum bound e of the radii; symmetric n x n input (upper triangle used).
fn mid_rad_n(m: &[Iv], n: usize) -> (Vec<f64>, f64) {
    let mut mid = vec![0.0; n * n];
    let mut rad = vec![0.0; n * n];
    for i in 0..n {
        for j in i..n {
            let x = m[i * n + j];
            let c = x.mid();
            let r = up(Iv::pt(x.hi).sub(Iv::pt(c)).hi.max(Iv::pt(c).sub(Iv::pt(x.lo)).hi));
            for (a, b) in [(i, j), (j, i)] {
                mid[a * n + b] = c;
                rad[a * n + b] = r;
            }
        }
    }
    let mut e = 0.0f64;
    for i in 0..n {
        let mut s = Iv::zero();
        for j in 0..n {
            s = s.add(Iv::pt(rad[i * n + j]));
        }
        e = e.max(s.hi);
    }
    (mid, e)
}

fn mid_rad_sym(m: &[Iv]) -> (Vec<f64>, f64) {
    mid_rad_n(m, NS)
}

/// Loewner outer enclosures of a symmetric interval matrix: (X_c + e I) >= X and (X_c - e I) <= X.
fn shifted(m: &[Iv], sign_up: bool) -> Vec<f64> {
    let (mid, e) = mid_rad_sym(m);
    let mut out = mid;
    for i in 0..NS {
        let d = Iv::pt(out[i * NS + i]);
        out[i * NS + i] = if sign_up { d.add(Iv::pt(e)).hi } else { d.sub(Iv::pt(e)).lo };
    }
    out
}

/// Exact integer test: the symmetric n x n interval matrix (hull of ij and ji) minus shift_up*I is
/// positive definite for every exact matrix it contains.
fn pd_certify_n(q: &[Iv], n: usize, shift_up: f64) -> bool {
    check_range(q, "matrix handed to the integer floor");
    assert!(shift_up.is_finite());
    let mut sym = vec![Iv::zero(); n * n];
    for i in 0..n {
        for j in i..n {
            let h = q[i * n + j].hull(q[j * n + i]);
            sym[i * n + j] = h;
            sym[j * n + i] = h;
        }
    }
    let (mid, e) = mid_rad_n(&sym, n);
    let r = Iv::pt(e).add(Iv::pt(shift_up)).hi;
    let scale = 2f64.powi(80);
    if std::env::var("N39C_DEBUG").is_ok() {
        eprintln!("          pd_certify: radius bound {:.3e} (of which shift {:.3e}), max |entry| {:.3e}", r, shift_up, mid.iter().fold(0.0f64, |a, b| a.max(b.abs())));
    }
    let rr = (r * scale).ceil();
    assert!(rr < 1e36, "radius too large for the integer floor");
    let rbig = rr as i128 + n as i128;
    let mut a = vec![vec![0i128; n]; n];
    for i in 0..n {
        for j in 0..n {
            let v = (mid[i * n + j] * scale).floor();
            assert!(v.abs() < 1e38, "matrix entry too large for the integer floor");
            a[i][j] = v as i128;
        }
        a[i][i] -= rbig;
    }
    bareiss_positive_definite(&a)
}

fn pd_certify(q: &[Iv], shift_up: f64) -> bool {
    pd_certify_n(q, NS, shift_up)
}

/// Restriction of the symmetric interval matrix Q to the hyperplane x . nu = 0 (nu an interval vector,
/// nu_k not containing zero for k = argmax |mid|): the basis b_i = e_i - (nu_i/nu_k) e_k, i != k, with
/// interval coefficients encloses the basis of the exact hyperplane for every exact nu in the box.
/// Returns the (NS-1) x (NS-1) interval matrix  P^T Q P  (no penalty, no large intermediate numbers).
fn centered_reduce(q: &[Iv], nu: &[Iv]) -> Vec<Iv> {
    let k = (0..NS).max_by(|&a, &b| nu[a].mid().abs().partial_cmp(&nu[b].mid().abs()).unwrap()).unwrap();
    if !(nu[k].lo > 0.0 || nu[k].hi < 0.0) {
        abort_pre("centered test: the pivot component of the hyperplane normal contains zero");
    }
    let idx: Vec<usize> = (0..NS).filter(|&i| i != k).collect();
    let r: Vec<Iv> = idx.iter().map(|&i| nu[i].div(nu[k])).collect();
    let m = NS - 1;
    let mut out = vec![Iv::zero(); m * m];
    for a in 0..m {
        for b in 0..m {
            let (i, j) = (idx[a], idx[b]);
            // Q_ij - r_j Q_ik - r_i Q_kj + r_i r_j Q_kk
            let t = q[i * NS + j]
                .sub(r[b].mul(q[i * NS + k]))
                .sub(r[a].mul(q[k * NS + j]))
                .add(r[a].mul(r[b]).mul(q[k * NS + k]));
            out[a * m + b] = t;
        }
    }
    out
}

// ---- uncertified double-precision linear algebra, used only for the failing controls (A1.2)

fn fmm(a: &[f64], b: &[f64]) -> Vec<f64> {
    let mut o = vec![0.0; NS * NS];
    for i in 0..NS {
        for k in 0..NS {
            let x = a[i * NS + k];
            if x != 0.0 {
                for j in 0..NS {
                    o[i * NS + j] += x * b[k * NS + j];
                }
            }
        }
    }
    o
}

/// Smallest eigenvalue of a symmetric n x n matrix by cyclic Jacobi sweeps.
fn jacobi_min(mut a: Vec<f64>, n: usize) -> f64 {
    for _ in 0..60 {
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
        if off <= 1e-30 * diag.max(1e-300) {
            break;
        }
        for p in 0..n {
            for q in (p + 1)..n {
                let apq = a[p * n + q];
                if apq == 0.0 {
                    continue;
                }
                let theta = (a[q * n + q] - a[p * n + p]) / (2.0 * apq);
                let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
                let t = if theta == 0.0 { 1.0 } else { t };
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for k in 0..n {
                    let akp = a[k * n + p];
                    let akq = a[k * n + q];
                    a[k * n + p] = c * akp - s * akq;
                    a[k * n + q] = s * akp + c * akq;
                }
                for k in 0..n {
                    let apk = a[p * n + k];
                    let aqk = a[q * n + k];
                    a[p * n + k] = c * apk - s * aqk;
                    a[q * n + k] = s * apk + c * aqk;
                }
            }
        }
    }
    (0..n).map(|i| a[i * n + i]).fold(f64::INFINITY, f64::min)
}

/// NS-1 orthonormal vectors orthogonal to nu (Gram-Schmidt, twice).
fn null_basis(nu: &[f64]) -> Vec<Vec<f64>> {
    let nrm = nu.iter().map(|x| x * x).sum::<f64>().sqrt();
    let u: Vec<f64> = nu.iter().map(|x| x / nrm).collect();
    let k = (0..NS).max_by(|&a, &b| u[a].abs().partial_cmp(&u[b].abs()).unwrap()).unwrap();
    let mut basis: Vec<Vec<f64>> = vec![];
    for i in 0..NS {
        if i == k {
            continue;
        }
        let mut v = vec![0.0; NS];
        v[i] = 1.0;
        for _ in 0..2 {
            let d: f64 = v.iter().zip(&u).map(|(a, b)| a * b).sum();
            for t in 0..NS {
                v[t] -= d * u[t];
            }
            for b in &basis {
                let d: f64 = v.iter().zip(b).map(|(a, c)| a * c).sum();
                for t in 0..NS {
                    v[t] -= d * b[t];
                }
            }
        }
        let n2 = v.iter().map(|x| x * x).sum::<f64>().sqrt();
        for t in 0..NS {
            v[t] /= n2;
        }
        basis.push(v);
    }
    basis
}

/// Smallest eigenvalue of the centered form M(q0) = q0 (1-dG) G - G B G (eta = 0), restricted to the
/// hyperplane spanned by `basis`, scaled by G_00. Uncertified binary64 (midpoints).
#[allow(clippy::too_many_arguments)]
fn float_lambda(q0: f64, g: &[f64], j1: &[f64], j2: &[f64], cd: &[f64], a2: &[f64], z: f64, dg: f64, d1: f64, d2: f64, basis: &[Vec<f64>]) -> f64 {
    let mut cj1c = vec![0.0; NS * NS];
    for i in 0..NS {
        for j in 0..NS {
            cj1c[i * NS + j] = cd[i] * j1[i * NS + j] * cd[j];
        }
    }
    let a2j2a2 = fmm(&fmm(a2, j2), a2);
    let mut b = vec![0.0; NS * NS];
    for k in 0..NS * NS {
        b[k] = z * ((1.0 + q0) / (1.0 - d1) * cj1c[k] - a2j2a2[k] / (1.0 + d2));
    }
    let gbg = fmm(&fmm(g, &b), g);
    let mut m = vec![0.0; NS * NS];
    for k in 0..NS * NS {
        m[k] = (q0 * (1.0 - dg) * g[k] - gbg[k]) / g[0];
    }
    let nb = basis.len();
    // T = M * Bmat (NS x nb), R = Bmat^T T
    let mut t = vec![0.0; NS * nb];
    for i in 0..NS {
        for (c, bv) in basis.iter().enumerate() {
            let mut s = 0.0;
            for j in 0..NS {
                s += m[i * NS + j] * bv[j];
            }
            t[i * nb + c] = s;
        }
    }
    let mut r = vec![0.0; nb * nb];
    for (a, av) in basis.iter().enumerate() {
        for c in 0..nb {
            let mut s = 0.0;
            for i in 0..NS {
                s += av[i] * t[i * nb + c];
            }
            r[a * nb + c] = s;
        }
    }
    for a in 0..nb {
        for c in (a + 1)..nb {
            let s = 0.5 * (r[a * nb + c] + r[c * nb + a]);
            r[a * nb + c] = s;
            r[c * nb + a] = s;
        }
    }
    jacobi_min(r, nb)
}

fn ceil12(x: f64) -> String {
    // upward decimal rendering with 12 digits (x is itself an upward bound)
    let k = (x * 1e12).ceil();
    let k = k as i128;
    format!("{}.{:012}", k / 1_000_000_000_000, k % 1_000_000_000_000)
}

// ------------------------------------------------------------------ N39b table

struct N39bRow {
    dg: String,
    d1: String,
    d2: String,
    h: String,
}

fn read_n39b(path: &str) -> HashMap<String, N39bRow> {
    let text = fs::read_to_string(path).unwrap();
    let mut m = HashMap::new();
    for (k, line) in text.lines().enumerate() {
        if k == 0 {
            continue;
        }
        let f: Vec<&str> = line.split(',').collect();
        let key = format!("{}|{}|{}|{}", f[0], f[1], f[2], f[3]);
        m.insert(key, N39bRow { dg: f[4].to_string(), d1: f[5].to_string(), d2: f[6].to_string(), h: f[9].to_string() });
    }
    m
}

fn h_budget(beta: (i128, i128), p: usize) -> &'static str {
    let b = beta.0 as f64 / beta.1 as f64;
    let p2 = 1.0 + 2.0 * b + 2.0 * b * b;
    let x = p as f64 * (24.0 * b - 9.0 * p2.ln() - 6.0 * (1.0 + b).ln());
    let thr = 2.0 * 1.05f64.ln();
    if x <= thr - 1e-9 {
        "PASS"
    } else if x >= thr + 1e-9 {
        "FAIL"
    } else {
        "UNRESOLVED"
    }
}

// ------------------------------------------------------------------ the reduction

fn read_gpu(path: &str, njobs: usize) -> Vec<Vec<Vec<Iv>>> {
    // out[job][w] = NS*NS symmetric interval matrix
    let mut out = vec![vec![vec![Iv::zero(); NS * NS]; 4]; njobs];
    let mut seen = vec![vec![0usize; 4]; njobs];
    let text = fs::read_to_string(path).unwrap();
    for line in text.lines() {
        let f: Vec<&str> = line.split_whitespace().collect();
        if f.len() != 7 || f[0] != "G" {
            continue;
        }
        let j: usize = f[1].parse().unwrap();
        let w: usize = f[2].parse().unwrap();
        let a: usize = f[3].parse().unwrap();
        let b: usize = f[4].parse().unwrap();
        let v = Iv { lo: h2f(f[5]), hi: h2f(f[6]) };
        assert!(v.lo <= v.hi && v.lo.is_finite() && v.hi.is_finite(), "non-finite GPU interval");
        out[j][w][a * NS + b] = v;
        out[j][w][b * NS + a] = v;
        seen[j][w] += 1;
    }
    for j in 0..njobs {
        for w in 0..4 {
            assert_eq!(seen[j][w], NENT, "job {} weight {} entries", j, w);
        }
    }
    out
}

fn max_mag(v: &[Iv]) -> f64 {
    v.iter().map(|x| x.mag()).fold(0.0, f64::max)
}

fn reduce(args: &[String]) {
    let beta = parse_beta(&args[0]);
    let bs = read_basis(&args[1], &args[2]);
    let gram = read_gram(&args[3]);
    let ch = build_chain(&bs, &gram, beta);
    let jobs = build_jobs(&bs, &ch);
    let text = jobs_text(beta, &jobs);
    let given = fs::read_to_string(&args[4]).unwrap();
    assert!(text == given, "regenerated job table differs from the one given to the GPU");
    let gpu = read_gpu(&args[5], jobs.len());
    let n39b = read_n39b(&args[6]);
    let norm = Iv::pt(1_728_000.0);
    let blabel = beta_label(beta);
    let mut rows = String::new();
    writeln!(rows, "beta,P,pin,q0,epsG_sq,eps1_sq,eps2_sq,N39b_deltaG,N39b_delta1,N39b_delta2,full_eta,centered_eta,centered_eta_m_direction,eta_floor_formula,S_guard_width,G2_violation,G2_max_abs,G3,G4_defect,G4_tol,H_budget,N39b_H,positivity,G7_def1,G7_def2,G7_exchanged1,G7_exchanged2,control").unwrap();
    let mut all_guards_ok = true;
    let exact_s: Vec<Iv> = ch.s.clone();
    for jb in &jobs {
        let g = &gpu[jb.id];
        // normalization: sums over the 120^3 triples, divided by 120^3 (and by Z for G)
        let sm: Vec<Iv> = g[0].iter().map(|x| x.div(norm)).collect();
        let gh: Vec<Iv> = g[1].iter().map(|x| x.div(norm).div(jb.z)).collect();
        let j1: Vec<Iv> = g[2].iter().map(|x| x.div(norm)).collect();
        let j2: Vec<Iv> = g[3].iter().map(|x| x.div(norm)).collect();
        // G1: S from the nodal sum against the exact N39 S
        let mut s_bad = 0;
        let mut s_width: f64 = 0.0;
        for k in 0..NS * NS {
            let a = sm[k];
            let b = exact_s[k];
            if a.lo > b.hi || b.lo > a.hi {
                s_bad += 1;
            }
            s_width = s_width.max(a.hi - a.lo);
        }
        let g1_ok = s_bad == 0 && s_width <= 1e-11;
        let eps_sq: Vec<f64> = (0..3).map(|m| up(Iv::pt(jb.eps[m]).mul(Iv::pt(jb.eps[m])).hi)).collect();
        let pos_ok = (0..3).all(|m| jb.eps[m] < 1.0 && jb.num_ok[m]);
        if !pos_ok {
            abort_pre(&format!("job {}: eps >= 1 (delta >= 1) or numerator not certified positive", jb.id));
        }
        check_range(&gh, "Ghat");
        check_range(&j1, "Jhat1");
        check_range(&j2, "Jhat2");
        // c vectors
        let (cgn, cgd) = (&jb.vecs[0], &jb.vecs[1]);
        let ct = cgd; // c_t
        let m_vec: Vec<Iv> = mv(&ch.s, cgn, NS).iter().map(|x| x.div(jb.z)).collect();
        // G2 for G
        let mut g2_viol: f64 = 0.0;
        let mut g2_abs: f64 = 0.0;
        {
            let ghc = mv(&gh, ct, NS);
            let norm_sq = dot(&m_vec, ct); // m.c_t, should contain 1
            let nrm = sqrt_up(norm_sq.hi);
            for i in 0..NS {
                let d = ghc[i].sub(m_vec[i]);
                let dist = (d.lo).max(-d.hi).max(0.0);
                let denom = Iv::pt(1.0).sub(Iv::pt(eps_sq[0])).lo;
                let bound = if denom > 0.0 { up(eps_sq[0] * sqrt_up(up(gh[i * NS + i].hi / denom)) * nrm) } else { f64::INFINITY };
                g2_viol = g2_viol.max((dist - bound).max(0.0));
                g2_abs = g2_abs.max(d.mag());
            }
        }
        for (jj, jm) in [(1usize, &j1), (2usize, &j2)] {
            let den = &jb.vecs[2 * jj + 1]; // c_{P-t+j}
            let num = &jb.vecs[2 * jj]; // c_{t-j}
            let sn = mv(&ch.s, num, NS);
            let jc = mv(jm, den, NS);
            let quad = dot(den, &sn);
            let nrm = sqrt_up(quad.hi);
            let denom = Iv::pt(1.0).sub(Iv::pt(eps_sq[jj])).lo;
            for i in 0..NS {
                let d = jc[i].sub(sn[i]);
                let dist = (d.lo).max(-d.hi).max(0.0);
                let bound = if denom > 0.0 { up(eps_sq[jj] * sqrt_up(up(jm[i * NS + i].hi / denom)) * nrm) } else { f64::INFINITY };
                g2_viol = g2_viol.max((dist - bound).max(0.0));
                g2_abs = g2_abs.max(d.mag());
            }
        }
        // G3: constant identities in intervals
        let mut g3_ok = true;
        {
            let one = dot(&m_vec, ct);
            g3_ok &= one.lo <= 1.0 && 1.0 <= one.hi;
            for jj in 1..=2usize {
                let lhs = mv(&ch.a[jj], &m_vec, NS);
                let rhs: Vec<Iv> = jb.c[jb.p - jb.t + jj].iter().map(|x| x.div(jb.z)).collect();
                for i in 0..NS {
                    g3_ok &= lhs[i].lo <= rhs[i].hi && rhs[i].lo <= lhs[i].hi;
                }
                let sc = mv(&ch.s, &jb.c[jb.t - jj], NS);
                let lhs2 = mv(&ch.a[jj], &sc, NS);
                for i in 0..NS {
                    g3_ok &= lhs2[i].lo <= jb.c[jb.t][i].hi && jb.c[jb.t][i].lo <= lhs2[i].hi;
                }
            }
        }
        // G4: null-vector defect of N36b
        let mut g4: f64 = 0.0;
        let mut g4_tol: f64 = 0.0;
        {
            let ghc = mv(&gh, ct, NS);
            for (jj, jm) in [(1usize, &j1), (2usize, &j2)] {
                let v2 = mv(&ch.a[jj], &ghc, NS);
                let v3 = mv(jm, &v2, NS);
                let v4 = mv(&ch.a[jj], &v3, NS);
                let mut d: f64 = 0.0;
                for i in 0..NS {
                    d = d.max(v4[i].mul(jb.z).sub(ct[i]).mag());
                }
                g4 = g4.max(d / max_mag(ct));
                g4_tol = g4_tol.max(20.0 * (eps_sq[0] + eps_sq[jj]) + 1e-10);
            }
        }
        let g_ok = g1_ok && g2_viol == 0.0 && g3_ok && g4 <= g4_tol;
        if !g_ok {
            all_guards_ok = false;
        }
        eprintln!(
            "job {:2} P={:2} pin={:7} G1 {} (bad {} width {:.2e})  G2 viol {:.2e} (max {:.2e})  G3 {}  G4 {:.2e} (tol {:.2e})  eps^2 {:.3e} {:.3e} {:.3e}",
            jb.id, jb.p, jb.pin_name, if g1_ok { "ok" } else { "FAIL" }, s_bad, s_width, g2_viol, g2_abs, if g3_ok { "ok" } else { "FAIL" }, g4, g4_tol, eps_sq[0], eps_sq[1], eps_sq[2]
        );
        // ---- tests (rows are written even when a guard failed; the process then exits with status 3)
        let dg = Iv::pt(eps_sq[0]);
        let d1 = Iv::pt(eps_sq[1]);
        let d2 = Iv::pt(eps_sq[2]);
        let gu = shifted(&gh, true);
        let j1u = shifted(&j1, true);
        let j2l = shifted(&j2, false);
        let guv = point_mat(&gu);
        check_range(&guv, "G_U");
        check_range(&point_mat(&j1u), "J_1U");
        check_range(&point_mat(&j2l), "J_2L");
        // every test below is a positive-definiteness question, invariant under a positive scalar:
        // divide by the (0,0) entry of G_U (positive) to keep the integer floor well scaled.
        assert!(gu[0] > 0.0);
        let inv = Iv::pt(1.0).div(Iv::pt(gu[0]));
        // directions of the centered test (registration A1.4): primary nu = G_U c_t, secondary m = G c_t
        let nu_vec = mv(&guv, ct, NS);
        let dir_gu = nu_vec.clone();
        let dir_m = m_vec.clone();
        // matrices C J C and A2 J A2 with the exact S and C as intervals; exchanged variants for G7
        let cd = &ch.c_diag;
        let a2 = &ch.a[2];
        let cjc = |jm: &[f64]| -> Vec<Iv> {
            let mut o = zeros(NS);
            for i in 0..NS {
                for j in 0..NS {
                    o[i * NS + j] = cd[i].mul(Iv::pt(jm[i * NS + j])).mul(cd[j]);
                }
            }
            o
        };
        let ajaj = |jm: &[f64]| -> Vec<Iv> { mm(&mm(a2, &point_mat(jm), NS), a2, NS) };
        let cj1c = cjc(&j1u);
        let a2j2a2 = ajaj(&j2l);
        let cj2c = cjc(&j2l);
        let a2j1a2 = ajaj(&j1u);
        check_range(&cj1c, "C J1 C");
        check_range(&a2j2a2, "A2 J2 A2");
        // G7: null identity on the matrices actually used in the assembly, and the exchanged products
        let ghc7 = mv(&gh, ct, NS);
        let defect = |mat: &Vec<Iv>| -> f64 {
            let v = mv(mat, &ghc7, NS);
            let mut d: f64 = 0.0;
            for i in 0..NS {
                d = d.max(v[i].mul(jb.z).sub(ct[i]).mag());
            }
            d / max_mag(ct)
        };
        let def1 = defect(&cj1c);
        let def2 = defect(&a2j2a2);
        let defx1 = defect(&cj2c);
        let defx2 = defect(&a2j1a2);
        let tol7_1 = 20.0 * (eps_sq[0] + eps_sq[1]) + 1e-9;
        let tol7_2 = 20.0 * (eps_sq[0] + eps_sq[2]) + 1e-9;
        let mut g7_ok = def1 <= tol7_1 && def2 <= tol7_2;
        if beta.0 != 0 {
            g7_ok &= defx1 >= 100.0 * tol7_1 && defx2 >= 100.0 * tol7_2;
        }
        eprintln!("        G7 {} def1 {:.2e} def2 {:.2e} exchanged {:.2e} {:.2e}", if g7_ok { "ok" } else { "FAIL" }, def1, def2, defx1, defx2);
        if !g7_ok {
            all_guards_ok = false;
        }
        let build_neg_gbg = |q0: Iv| -> Vec<Iv> {
            let coef_a = Iv::pt(1.0).add(q0).div(Iv::pt(1.0).sub(d1));
            let coef_b = Iv::pt(1.0).div(Iv::pt(1.0).add(d2));
            let bu = scaled(&add_m(&scaled(&cj1c, coef_a), &scaled(&a2j2a2, coef_b.neg())), jb.z);
            let gbg = mm(&mm(&guv, &bu, NS), &guv, NS);
            check_range(&gbg, "G B G");
            gbg.iter().map(|x| x.neg()).collect()
        };
        let cert = |neg_gbg: &Vec<Iv>, q0: Iv, eta: Iv, dir: Option<&Vec<Iv>>| -> bool {
            let qcoef = q0.add(eta).mul(Iv::pt(1.0).sub(dg));
            let q = add_m(neg_gbg, &scaled(&guv, qcoef));
            match dir {
                None => pd_certify(&scaled(&q, inv), 0.0),
                Some(nu) => pd_certify_n(&scaled(&centered_reduce(&q, nu), inv), NS - 1, 0.0),
            }
        };
        let ladder = |neg_gbg: &Vec<Iv>, q0: Iv, dir: Option<&Vec<Iv>>| -> &'static str {
            let mut best = "UNRES";
            for (en, ed, elab) in ETAS {
                if cert(neg_gbg, q0, Iv::ratio(en, ed), dir) {
                    best = elab;
                } else {
                    break;
                }
            }
            best
        };
        // ---- failing controls (registration A1.2): uncertified double-precision centered threshold q_c
        let gc = mid_rad_sym(&gh).0;
        let j1c = mid_rad_sym(&j1).0;
        let j2c = mid_rad_sym(&j2).0;
        let cdf: Vec<f64> = cd.iter().map(|x| x.mid()).collect();
        let a2f: Vec<f64> = a2.iter().map(|x| x.mid()).collect();
        let basis = null_basis(&nu_vec.iter().map(|x| x.mid()).collect::<Vec<f64>>());
        let lam = |q0: f64| float_lambda(q0, &gc, &j1c, &j2c, &cdf, &a2f, jb.z.mid(), eps_sq[0], eps_sq[1], eps_sq[2], &basis);
        let mut ctl = String::new();
        let qc: f64;
        if lam(1e-12) >= 0.0 {
            qc = 0.0;
            ctl.push_str("qc=0 (centered form nonnegative down to 1e-12)");
        } else if lam(0.5) < 0.0 {
            qc = f64::NAN;
            ctl.push_str("qc>1/2");
        } else {
            let (mut lo, mut hi) = (1e-12f64, 0.5f64);
            for _ in 0..70 {
                let mid = (lo * hi).sqrt();
                if lam(mid) >= 0.0 {
                    hi = mid;
                } else {
                    lo = mid;
                }
            }
            qc = hi;
            ctl.push_str(&format!("qc={:.4e}", qc));
        }
        if qc.is_finite() && qc >= 1e-8 {
            let (qh, ql) = (2.0 * qc, 0.5 * qc);
            let hi_ok = cert(&build_neg_gbg(Iv::pt(qh)), Iv::pt(qh), Iv::zero(), Some(&dir_gu));
            let lo_ok = cert(&build_neg_gbg(Iv::pt(ql)), Iv::pt(ql), Iv::zero(), Some(&dir_gu));
            let (lh, ll) = (lam(qh), lam(ql));
            ctl.push_str(&format!(" cert@2qc={} (float lam {:.2e}) cert@qc/2={} (float lam {:.2e})", if hi_ok { "PASS" } else { "FAIL" }, lh, if lo_ok { "PASS" } else { "FAIL" }, ll));
            if lo_ok && ll < 0.0 {
                eprintln!("CONTROL FAILURE: certified pass below the float threshold, job {}", jb.id);
                std::process::exit(5);
            }
            if !hi_ok && lh > 1e-6 * qh {
                ctl.push_str(" [control above threshold unresolved]");
            }
        } else if qc == 0.0 {
            // Haar-like: the must-fail case is eta = -1 at q0 = 1/2
            let q0 = Iv::ratio(1, 2);
            let r = cert(&build_neg_gbg(q0), q0, Iv::pt(-1.0), Some(&dir_gu));
            ctl.push_str(&format!(" cert(q0=1/2,eta=-1)={}", if r { "PASS" } else { "FAIL" }));
            if r {
                eprintln!("CONTROL FAILURE: certified pass of a must-fail case, job {}", jb.id);
                std::process::exit(5);
            }
        } else {
            ctl.push_str(" control pair unavailable");
        }
        eprintln!("        control: {}", ctl);
        let mut rowtxt = vec![];
        for (qn, qd, qlab) in Q0S {
            let q0 = Iv::ratio(qn, qd);
            let neg_gbg = build_neg_gbg(q0);
            let full_eta = ladder(&neg_gbg, q0, None);
            let cen_eta = ladder(&neg_gbg, q0, Some(&dir_gu));
            let cen_m_eta = ladder(&neg_gbg, q0, Some(&dir_m));
            // must-fail control at every row
            if cert(&neg_gbg, q0, q0.mul(Iv::pt(-2.0)), Some(&dir_gu)) {
                eprintln!("CONTROL FAILURE: certified centered pass at eta = -2 q0, job {} q0 {}", jb.id, qlab);
                std::process::exit(5);
            }
            // formula floor of N35Cr C2 for information
            let floor = (Iv::pt(1.0).add(q0).div(Iv::pt(1.0).sub(d1)).sub(Iv::pt(1.0).div(Iv::pt(1.0).add(d2)))).div(Iv::pt(1.0).sub(dg)).sub(q0);
            let key = format!("{}|{}|{}|{}", blabel, jb.p, jb.pin_name, qlab);
            let nb = n39b.get(&key).unwrap_or_else(|| panic!("N39b row missing: {}", key));
            let hb = h_budget(beta, jb.p);
            let hmatch = hb == nb.h;
            rowtxt.push(format!(
                "{},{},{},{},{},{},{},{},{},{},{},{},{},{:.3e},{:.2e},{:.2e},{:.2e},{},{:.2e},{:.2e},{},{},{}{},{:.2e},{:.2e},{:.2e},{:.2e},\"{}\"",
                blabel, jb.p, jb.pin_name, qlab, ceil12(eps_sq[0]), ceil12(eps_sq[1]), ceil12(eps_sq[2]), nb.dg, nb.d1, nb.d2,
                full_eta, cen_eta, cen_m_eta, floor.hi, s_width, g2_viol, g2_abs, if g3_ok { "ok" } else { "FAIL" }, g4, g4_tol, hb, nb.h,
                "ok", if hmatch { "" } else { " H-MISMATCH" }, def1, def2, defx1, defx2, ctl
            ));
        }
        for r in rowtxt {
            writeln!(rows, "{}", r).unwrap();
        }
    }
    fs::write(&args[7], rows).unwrap();
    println!("stage beta={}: guards {}", blabel, if all_guards_ok { "ALL PASSED" } else { "VIOLATION (packet stops)" });
    if !all_guards_ok {
        std::process::exit(3);
    }
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    match a.get(1).map(|s| s.as_str()) {
        Some("jobs") => {
            let beta = parse_beta(&a[2]);
            let bs = read_basis(&a[3], &a[4]);
            let gram = read_gram(&a[5]);
            let ch = build_chain(&bs, &gram, beta);
            let jobs = build_jobs(&bs, &ch);
            for j in &jobs {
                eprintln!(
                    "job {:2} beta {} P {:2} pin {:7} Z [{:.12},{:.12}] eps_G {:.3e} eps_1 {:.3e} eps_2 {:.3e} kappa {:.6} pos {:?}",
                    j.id, beta_label(beta), j.p, j.pin_name, j.z.lo, j.z.hi, j.eps[0], j.eps[1], j.eps[2], j.kappa[0], j.num_ok
                );
            }
            fs::write(&a[6], jobs_text(beta, &jobs)).unwrap();
        }
        Some("moments") => check_moments(&a[2]),
        Some("reduce") => reduce(&a[2..]),
        _ => {
            eprintln!("usage: ym_n39c_reduce jobs|moments|reduce ...");
            std::process::exit(2);
        }
    }
}
