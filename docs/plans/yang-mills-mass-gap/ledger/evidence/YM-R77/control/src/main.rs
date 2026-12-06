//! YM-R77 finite controls. Exact arithmetic up to double rounding; no dependencies.
//!
//! [A] Two-dimensional Z2 Wilson theory on the periodic 3x3 torus. All 2^18 link configurations
//!     are enumerated and compared with the parity formula. The connected correlation of two
//!     distinct plaquette energies is the same for every pair, so every normalized shape equals
//!     the geometric ratio of the test weights in every row (countermodel 2 of the note).
//! [B] Three-dimensional Z2 Wilson theory on Lx x Ly x T, periodic, with weight exp(beta sum eta_P).
//!     Temporal-gauge transfer matrix restricted to gauge-invariant states (orthonormal orbit
//!     basis), diagonalized by cyclic Jacobi rotations. G(s) is the connected time correlation of
//!     one spatial plaquette at time separation s. Checks: positivity and logarithmic convexity
//!     (the content of YM.R77.log_convex in this model), shapes on two volumes and two tunings,
//!     the split D_q(b_p;g) Delta = D_q(b_q;g) V + D_p(b_p;g) W, the coupling sensitivity of the
//!     shape, and the homogeneity of Delta under an affine change of the observable.

const S_G: usize = 2; // reference separation (time steps)
const S_H: usize = 4; // second separation

fn main() {
    part_a();
    part_b();
}

// ---------------------------------------------------------------- [A]

fn part_a() {
    const L: usize = 3;
    const A: usize = L * L;
    let nlinks = 2 * A;
    let xl = |x: usize, y: usize| (x % L) + L * (y % L);
    let yl = |x: usize, y: usize| A + (x % L) + L * (y % L);
    let mut masks = [0u64; A];
    for (s, m) in masks.iter_mut().enumerate() {
        let (x, y) = (s % L, s / L);
        for k in [xl(x, y), yl(x + 1, y), xl(x, y + 1), yl(x, y)] {
            *m |= 1u64 << k;
        }
    }
    println!(
        "[A] two-dimensional Z2 Wilson theory, periodic {L}x{L} torus, A = {A} plaquettes, \
         all 2^{nlinks} link configurations"
    );
    for &beta in &[0.3f64, 0.7, 1.2] {
        let mut z = 0.0f64;
        let mut m1 = [0.0f64; A];
        let mut m2 = [[0.0f64; A]; A];
        for conf in 0u64..(1u64 << nlinks) {
            let mut eta = [0.0f64; A];
            let mut e = 0.0;
            for f in 0..A {
                eta[f] = if (conf & masks[f]).count_ones() % 2 == 1 { -1.0 } else { 1.0 };
                e += eta[f];
            }
            let w = (beta * e).exp();
            z += w;
            for f in 0..A {
                m1[f] += w * eta[f];
                for g in 0..A {
                    m2[f][g] += w * eta[f] * eta[g];
                }
            }
        }
        let s = beta.tanh();
        let a = A as i32;
        let u = s.powi(a);
        let mean_formula = (s + s.powi(a - 1)) / (1.0 + u);
        let conn_formula = s.powi(a - 2) * (1.0 - s * s).powi(2) / (1.0 + u).powi(2);
        let (mut dev_mean, mut dev_conn) = (0.0f64, 0.0f64);
        let (mut cmin, mut cmax) = (f64::MAX, f64::MIN);
        for f in 0..A {
            dev_mean = dev_mean.max((m1[f] / z - mean_formula).abs());
            for g in 0..A {
                if f == g {
                    continue;
                }
                let c = m2[f][g] / z - (m1[f] / z) * (m1[g] / z);
                dev_conn = dev_conn.max(((c - conn_formula) / conn_formula).abs());
                cmin = cmin.min(c);
                cmax = cmax.max(c);
            }
        }
        println!(
            "  beta {beta:.2}  <eta> {:.12e} (formula, max abs dev {:.1e})  connected, {} ordered pairs: \
             min {:.12e} max {:.12e}  c_A(s) {:.12e} (max rel dev {:.1e})  spread (max-min)/min {:.1e}",
            m1[0] / z,
            dev_mean,
            A * (A - 1),
            cmin,
            cmax,
            conn_formula,
            dev_conn,
            (cmax - cmin) / cmin
        );
    }
    println!();
}

// ---------------------------------------------------------------- [B]

struct Model {
    lx: usize,
    ly: usize,
    nlinks: usize,
    es: Vec<i32>,     // sum of spatial plaquette signs, per state
    orbit: Vec<u32>,  // orbit index, per state
    reps: Vec<u64>,   // orbit representatives
    marked: Vec<f64>, // sign of the marked plaquette (site 0), per orbit
}

fn build(lx: usize, ly: usize) -> Model {
    let nsites = lx * ly;
    let nlinks = 2 * nsites;
    let site = |x: usize, y: usize| (x % lx) + lx * (y % ly);
    let xl = |x: usize, y: usize| site(x, y);
    let yl = |x: usize, y: usize| nsites + site(x, y);
    let mut pmask = vec![0u64; nsites];
    let mut ends = vec![(0usize, 0usize); nlinks];
    for s in 0..nsites {
        let (x, y) = (s % lx, s / lx);
        for k in [xl(x, y), yl(x + 1, y), xl(x, y + 1), yl(x, y)] {
            pmask[s] |= 1u64 << k;
        }
        assert_eq!(pmask[s].count_ones(), 4);
        ends[xl(x, y)] = (s, site(x + 1, y));
        ends[yl(x, y)] = (s, site(x, y + 1));
    }
    let nstates = 1usize << nlinks;
    let es: Vec<i32> = (0..nstates as u64)
        .map(|c| pmask.iter().map(|&m| if (c & m).count_ones() % 2 == 1 { -1 } else { 1 }).sum())
        .collect();
    // Gauge transformations modulo the global one (last site fixed): link flip masks.
    let ngauge = 1usize << (nsites - 1);
    let gmask: Vec<u64> = (0..ngauge as u64)
        .map(|g| {
            let mut m = 0u64;
            for (l, &(a, b)) in ends.iter().enumerate() {
                if ((g >> a) ^ (g >> b)) & 1 == 1 {
                    m |= 1u64 << l;
                }
            }
            m
        })
        .collect();
    let mut orbit = vec![u32::MAX; nstates];
    let mut reps = Vec::new();
    let mut size = Vec::new();
    for c in 0..nstates as u64 {
        let r = gmask.iter().map(|&m| c ^ m).min().unwrap();
        if r == c {
            orbit[c as usize] = reps.len() as u32;
            reps.push(c);
            size.push(0usize);
        }
        let o = orbit[r as usize];
        orbit[c as usize] = o;
        size[o as usize] += 1;
    }
    assert!(size.iter().all(|&k| k == ngauge), "gauge action not free");
    let marked = reps
        .iter()
        .map(|&c| if (c & pmask[0]).count_ones() % 2 == 1 { -1.0 } else { 1.0 })
        .collect();
    Model { lx, ly, nlinks, es, orbit, reps, marked }
}

/// Transfer matrix on the orthonormal orbit basis (all orbits have equal size).
fn transfer(m: &Model, beta: f64) -> Vec<f64> {
    let n = m.reps.len();
    let maxe = m.es.iter().map(|e| e.abs()).max().unwrap();
    let half: Vec<f64> = (-maxe..=maxe).map(|e| (0.5 * beta * e as f64).exp()).collect();
    let kin: Vec<f64> =
        (0..=m.nlinks).map(|h| (beta * (m.nlinks as f64 - 2.0 * h as f64)).exp()).collect();
    let mut v = vec![0.0f64; n * n];
    for (a, &ra) in m.reps.iter().enumerate() {
        let ha = half[(m.es[ra as usize] + maxe) as usize];
        let row = &mut v[a * n..(a + 1) * n];
        for c in 0..m.es.len() {
            let w = ha
                * half[(m.es[c] + maxe) as usize]
                * kin[(ra ^ c as u64).count_ones() as usize];
            row[m.orbit[c] as usize] += w;
        }
    }
    v
}

/// Cyclic Jacobi diagonalization of a symmetric matrix (row-major). Returns eigenvalues and the
/// eigenvector matrix U (columns), with A = U diag(d) U^T.
fn jacobi(mut a: Vec<f64>, n: usize) -> (Vec<f64>, Vec<f64>) {
    let mut u = vec![0.0f64; n * n];
    for i in 0..n {
        u[i * n + i] = 1.0;
    }
    let scale: f64 = (0..n).map(|i| a[i * n + i] * a[i * n + i]).sum::<f64>().max(1e-300);
    for _ in 0..60 {
        let mut off = 0.0;
        for p in 0..n {
            for q in p + 1..n {
                off += a[p * n + q] * a[p * n + q];
            }
        }
        if off <= 1e-30 * scale {
            break;
        }
        for p in 0..n {
            for q in p + 1..n {
                let apq = a[p * n + q];
                if apq == 0.0 {
                    continue;
                }
                let theta = (a[q * n + q] - a[p * n + p]) / (2.0 * apq);
                let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for k in 0..n {
                    let (akp, akq) = (a[k * n + p], a[k * n + q]);
                    a[k * n + p] = c * akp - s * akq;
                    a[k * n + q] = s * akp + c * akq;
                }
                for k in 0..n {
                    let (apk, aqk) = (a[p * n + k], a[q * n + k]);
                    a[p * n + k] = c * apk - s * aqk;
                    a[q * n + k] = s * apk + c * aqk;
                }
                for k in 0..n {
                    let (ukp, ukq) = (u[k * n + p], u[k * n + q]);
                    u[k * n + p] = c * ukp - s * ukq;
                    u[k * n + q] = s * ukp + c * ukq;
                }
            }
        }
    }
    ((0..n).map(|i| a[i * n + i]).collect(), u)
}

struct Spectrum {
    n: usize,
    mu: Vec<f64>, // eigenvalues divided by the largest
    u: Vec<f64>,
    residual: f64,
}

fn spectrum(m: &Model, beta: f64) -> Spectrum {
    let n = m.reps.len();
    let v = transfer(m, beta);
    let (d, u) = jacobi(v.clone(), n);
    let mut residual = 0.0f64;
    let vmax = v.iter().cloned().fold(0.0, f64::max);
    for i in 0..n {
        for j in 0..n {
            let mut x = 0.0;
            for k in 0..n {
                x += v[i * n + k] * u[k * n + j];
            }
            residual = residual.max((x - u[i * n + j] * d[j]).abs() / vmax);
        }
    }
    let top = d.iter().cloned().fold(f64::MIN, f64::max);
    assert!(d.iter().all(|&x| x > 0.0), "transfer matrix not positive definite");
    Spectrum { n, mu: d.iter().map(|x| x / top).collect(), u, residual }
}

/// Connected time correlations G(0..=t) of the observable `a*eta_marked + c` on time extent t.
fn correlations(m: &Model, sp: &Spectrum, t: usize, a: f64, c: f64) -> Vec<f64> {
    let n = sp.n;
    let obs: Vec<f64> = m.marked.iter().map(|x| a * x + c).collect();
    // M = U^T diag(obs) U
    let mut mm = vec![0.0f64; n * n];
    for i in 0..n {
        for j in i..n {
            let mut x = 0.0;
            for k in 0..n {
                x += sp.u[k * n + i] * obs[k] * sp.u[k * n + j];
            }
            mm[i * n + j] = x;
            mm[j * n + i] = x;
        }
    }
    let pw = |i: usize, k: usize| sp.mu[i].powi(k as i32);
    let z: f64 = (0..n).map(|i| pw(i, t)).sum();
    let mean: f64 = (0..n).map(|i| pw(i, t) * mm[i * n + i]).sum::<f64>() / z;
    for i in 0..n {
        mm[i * n + i] -= mean;
    }
    (0..=t)
        .map(|s| {
            let mut g = 0.0;
            for i in 0..n {
                let left = pw(i, t - s);
                for j in 0..n {
                    g += left * pw(j, s) * mm[i * n + j] * mm[i * n + j];
                }
            }
            g / z
        })
        .collect()
}

struct Row {
    name: String,
    beta: f64,
    t: usize,
    g: Vec<f64>,
}

fn row(m: &Model, t: usize, beta: f64) -> Row {
    let sp = spectrum(m, beta);
    let g = correlations(m, &sp, t, 1.0, 0.0);
    let name = format!("{}x{}x{}", m.lx, m.ly, t);
    let mut neg = 0usize;
    let mut margin = f64::MAX;
    for s in 1..t {
        if g[s] < 0.0 {
            neg += 1;
        }
        margin = margin.min((g[s - 1] * g[s + 1] - g[s] * g[s]) / (g[s] * g[s]));
    }
    println!(
        "  row {name:>8} beta {beta:.4}: invariant states {}, Jacobi residual {:.1e}, \
         G(s)<0 for {neg} of {} separations, min_s [G(s-1)G(s+1)-G(s)^2]/G(s)^2 = {:.3e}",
        sp.n,
        sp.residual,
        t - 1,
        margin
    );
    println!(
        "      G(1..6) = {}   shape r = G({S_H})/G({S_G}) = {:.10e}",
        (1..=6).map(|s| format!("{:.6e}", g[s])).collect::<Vec<_>>().join(" "),
        g[S_H] / g[S_G]
    );
    Row { name, beta, t, g }
}

fn split(p: &Row, qp: &Row, qq: &Row) {
    // p: small torus at b_p; qp: large torus at b_p; qq: large torus at b_q.
    let (h, g) = (S_H, S_G);
    let delta = p.g[h] * qq.g[g] - qq.g[h] * p.g[g];
    let v = p.g[h] * qp.g[g] - qp.g[h] * p.g[g];
    let w = qp.g[h] * qq.g[g] - qq.g[h] * qp.g[g];
    let lhs = qp.g[g] * delta;
    let rhs = qq.g[g] * v + p.g[g] * w;
    let (rp, rqp, rqq) = (p.g[h] / p.g[g], qp.g[h] / qp.g[g], qq.g[h] / qq.g[g]);
    println!(
        "  pair: p = {} at b_p {:.4}, q = {} at b_q {:.4}",
        p.name, p.beta, qq.name, qq.beta
    );
    println!(
        "      Delta {:.6e}  V {:.6e}  W {:.6e}  identity residual |lhs-rhs|/|lhs| {:.1e}",
        delta,
        v,
        w,
        ((lhs - rhs) / lhs).abs()
    );
    println!(
        "      r_p {:.8e}  r_q(b_p) {:.8e}  r_q(b_q) {:.8e}  volume part r_p-r_q(b_p) {:.3e}  \
         tuning part r_q(b_p)-r_q(b_q) {:.3e}",
        rp,
        rqp,
        rqq,
        rp - rqp,
        rqp - rqq
    );
    println!(
        "      |Delta| {:.3e}; references D_p(g) {:.3e}, D_q(g) {:.3e}; |r_p-r_q| {:.3e}; \
         |log r_p - log r_q| {:.4}",
        delta.abs(),
        p.g[g],
        qq.g[g],
        (rp - rqq).abs(),
        (rp.ln() - rqq.ln()).abs()
    );
}

fn part_b() {
    println!(
        "[B] three-dimensional Z2 Wilson theory, temporal-gauge transfer matrix on gauge-invariant \
         states; observable: one spatial plaquette; separations s_g = {S_G}, s_h = {S_H}"
    );
    let small = build(2, 2);
    let large = build(2, 4);
    let (tp, tq) = (12usize, 24usize);

    println!("[B1] rows: positivity and logarithmic convexity");
    let mut rows = Vec::new();
    for &(bp, bq) in &[(0.70f64, 0.72f64), (0.30, 0.31)] {
        let p = row(&small, tp, bp);
        let qp = row(&large, tq, bp);
        let qq = row(&large, tq, bq);
        rows.push((p, qp, qq));
    }

    println!("[B2] cross product, volume term V and tuning term W");
    for (p, qp, qq) in &rows {
        split(p, qp, qq);
    }

    println!("[B3] coupling sensitivity of the shape on the large torus (central difference)");
    for &b in &[0.71f64, 0.305] {
        let hstep = 1e-4;
        let plus = correlations(&large, &spectrum(&large, b + hstep), tq, 1.0, 0.0);
        let minus = correlations(&large, &spectrum(&large, b - hstep), tq, 1.0, 0.0);
        let lr = |g: &Vec<f64>| (g[S_H] / g[S_G]).ln();
        let dlog = (lr(&plus) - lr(&minus)) / (2.0 * hstep);
        let dg = |s: usize| (plus[s].ln() - minus[s].ln()) / (2.0 * hstep);
        println!(
            "  beta {b:.3}: d log r_q / d beta = {dlog:.6}  (d log G(s_g)/d beta {:.6}, \
             d log G(s_h)/d beta {:.6})",
            dg(S_G),
            dg(S_H)
        );
    }

    println!("[B4] affine change of the observable, a*eta + c with a = 3, c = 5, on the first pair");
    {
        let (p, _, qq) = &rows[0];
        let gp = correlations(&small, &spectrum(&small, p.beta), p.t, 3.0, 5.0);
        let gq = correlations(&large, &spectrum(&large, qq.beta), qq.t, 3.0, 5.0);
        let d1 = p.g[S_H] * qq.g[S_G] - qq.g[S_H] * p.g[S_G];
        let d2 = gp[S_H] * gq[S_G] - gq[S_H] * gp[S_G];
        println!(
            "  Delta(a,c)/Delta(1,0) = {:.12} (a^4 = 81); shape ratio change {:.1e}",
            d2 / d1,
            (gp[S_H] / gp[S_G]) / (p.g[S_H] / p.g[S_G]) - 1.0
        );
    }
}
