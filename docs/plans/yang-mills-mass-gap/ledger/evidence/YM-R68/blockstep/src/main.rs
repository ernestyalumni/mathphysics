//! YM-R68: one Gaussian blocking step on the short torus and its double time cover.
//!
//! Fine field: real scalar phi on a periodic lattice, action (1/2) phi.(-Lap + mu^2).phi,
//! measure d phi / (2 pi)^{n_f/2}, so Z = det(A)^{-1/2} with A = -Lap + mu^2.
//! Blocking kernel (mass preserving, like the noise factor of LEAN2 YM/RG/Block.lean):
//!   K(phi, psi) = (a / 2 pi)^{n_c/2} exp(-(a/2) |psi - C phi|^2),
//! C = average over b^d fine sites of a block, b odd.
//! Coarse density rho(psi) = rho(0) exp(-(1/2) psi.H.psi), with
//!   M = A + a C^T C,  log rho(0) = (n_c/2) log(a/2pi) - (1/2) log det M,
//!   H = a - a^2 C M^{-1} C^T.
//! Boxes (coarse units): B1 = T x (2T)^{d-1}, B2 = (2T)^d, fine sides = b * coarse sides.
//! Quantities:
//!   kappa      = 2 log Z(B1) - log Z(B2)                    (fine)
//!   delta      = log rho_B2(0) - 2 log rho_B1(0)             (one-step normalization defect)
//!   kappa_str  = 2 log int e^{-psi H psi/2}|B1 - log ...|B2  (stripped coarse comparison)
//! Exact identity: kappa = kappa_str - delta.
//! Method 1: Bloch decomposition over coarse momenta + matrix determinant lemma (rank one per q).
//! Method 2: Hamiltonian (transfer matrix) formula for kappa on the fine lattice.
//! Method 3: dense Cholesky on small boxes for kappa, delta, kappa_str.
//! Continuum: kappa_cont(mL) = sum_n [-2 log(1-e^{-x}) + log(1-e^{-2x})], x = sqrt(pi^2|n|^2+(mL)^2).

use std::f64::consts::PI;

fn block_filter(b: usize, k: f64) -> f64 {
    // |(1/b) sum_{u=0}^{b-1} e^{i k u}|^2
    let s = (0.5 * k).sin();
    if s.abs() < 1e-14 {
        return 1.0;
    }
    let num = (0.5 * b as f64 * k).sin();
    (num / (b as f64 * s)).powi(2)
}

/// Contributions at one coarse momentum q: (sum over aliases of log Ahat, log(1 + a s(q))).
fn at_coarse_momentum(d: usize, b: usize, q: &[f64], mu2: f64, a: f64) -> (f64, f64) {
    // per-axis alias data
    let mut e = vec![vec![0.0f64; b]; d];
    let mut f = vec![vec![0.0f64; b]; d];
    for i in 0..d {
        for j in 0..b {
            let k = (q[i] + 2.0 * PI * j as f64) / b as f64;
            e[i][j] = 4.0 * (0.5 * k).sin().powi(2);
            f[i][j] = block_filter(b, k);
        }
    }
    let total = b.pow(d as u32);
    let mut la = 0.0f64;
    let mut s = 0.0f64;
    let mut idx = vec![0usize; d];
    for _ in 0..total {
        let mut ah = mu2;
        let mut fil = 1.0;
        for i in 0..d {
            ah += e[i][idx[i]];
            fil *= f[i][idx[i]];
        }
        la += ah.ln();
        s += fil / ah;
        // increment multi-index
        for i in 0..d {
            idx[i] += 1;
            if idx[i] < b {
                break;
            }
            idx[i] = 0;
        }
    }
    s /= total as f64;
    (la, (a * s).ln_1p())
}

/// Method 1 for the pair (B1, B2) at short side T (coarse units).
/// Returns (kappa, kappa_str, delta) with delta = kappa_str - kappa computed per spatial momentum.
fn bloch_pair(d: usize, b: usize, t: usize, mu2: f64, a: f64) -> (f64, f64, f64) {
    let ls = 2 * t; // coarse spatial side
    let nsp = ls.pow((d - 1) as u32);
    let mut kappa = 0.0;
    let mut kstr = 0.0;
    let mut delta = 0.0;
    let mut sidx = vec![0usize; d - 1];
    let mut q = vec![0.0f64; d];
    for _ in 0..nsp {
        for i in 0..d - 1 {
            q[i + 1] = 2.0 * PI * sidx[i] as f64 / ls as f64;
        }
        let (mut per_a, mut per_s, mut anti_a, mut anti_s) = (0.0, 0.0, 0.0, 0.0);
        for m in 0..(2 * t) {
            q[0] = PI * m as f64 / t as f64; // cover time momenta 2 pi m / (2T)
            let (la, lsum) = at_coarse_momentum(d, b, &q, mu2, a);
            if m % 2 == 0 {
                per_a += la;
                per_s += lsum;
            } else {
                anti_a += la;
                anti_s += lsum;
            }
        }
        kappa += 0.5 * (anti_a - per_a);
        kstr += 0.5 * (per_s - anti_s);
        delta += 0.5 * ((per_a + per_s) - (anti_a + anti_s));
        for i in 0..d - 1 {
            sidx[i] += 1;
            if sidx[i] < ls {
                break;
            }
            sidx[i] = 0;
        }
    }
    (kappa, kstr, delta)
}

/// Method 2: kappa from the fine-lattice transfer matrix, fine time side tf = b T,
/// fine spatial side 2 tf. cosh(omega) = 1 + (khat^2 + mu^2)/2.
fn hamiltonian_kappa(d: usize, tf: usize, mu2: f64) -> f64 {
    let ls = 2 * tf;
    let n = ls.pow((d - 1) as u32);
    let mut idx = vec![0usize; d - 1];
    let mut sum = 0.0;
    for _ in 0..n {
        let mut kh2 = mu2;
        for i in 0..d - 1 {
            let k = 2.0 * PI * idx[i] as f64 / ls as f64;
            kh2 += 4.0 * (0.5 * k).sin().powi(2);
        }
        let omega = (1.0 + 0.5 * kh2).acosh();
        let x = tf as f64 * omega;
        sum += -2.0 * (-(-x).exp()).ln_1p() + (-(-2.0 * x).exp()).ln_1p();
        for i in 0..d - 1 {
            idx[i] += 1;
            if idx[i] < ls {
                break;
            }
            idx[i] = 0;
        }
    }
    sum
}

/// Continuum value of kappa for a massive free scalar, spatial period 2L, time L.
fn continuum_kappa(d: usize, ml: f64, r: i64) -> f64 {
    let dim = d - 1;
    let side = (2 * r + 1) as usize;
    let n = side.pow(dim as u32);
    let mut sum = 0.0;
    for flat in 0..n {
        let mut rem = flat;
        let mut n2 = 0.0;
        for _ in 0..dim {
            let c = (rem % side) as i64 - r;
            rem /= side;
            n2 += (c * c) as f64;
        }
        let x = (PI * PI * n2 + ml * ml).sqrt();
        sum += -2.0 * (-(-x).exp()).ln_1p() + (-(-2.0 * x).exp()).ln_1p();
    }
    sum
}

// ---------- Method 3: dense linear algebra ----------

fn cholesky_logdet(m: &mut Vec<f64>, n: usize) -> f64 {
    // in-place lower Cholesky, returns log det
    let mut ld = 0.0;
    for j in 0..n {
        let mut s = m[j * n + j];
        for k in 0..j {
            s -= m[j * n + k] * m[j * n + k];
        }
        assert!(s > 0.0, "matrix not positive definite");
        let l = s.sqrt();
        m[j * n + j] = l;
        ld += 2.0 * l.ln();
        for i in (j + 1)..n {
            let mut t = m[i * n + j];
            for k in 0..j {
                t -= m[i * n + k] * m[j * n + k];
            }
            m[i * n + j] = t / l;
        }
    }
    ld
}

fn cholesky_solve(l: &Vec<f64>, n: usize, rhs: &mut Vec<f64>) {
    for i in 0..n {
        let mut s = rhs[i];
        for k in 0..i {
            s -= l[i * n + k] * rhs[k];
        }
        rhs[i] = s / l[i * n + i];
    }
    for i in (0..n).rev() {
        let mut s = rhs[i];
        for k in (i + 1)..n {
            s -= l[k * n + i] * rhs[k];
        }
        rhs[i] = s / l[i * n + i];
    }
}

fn index(x: &[usize], sides: &[usize]) -> usize {
    let mut id = 0;
    for i in (0..sides.len()).rev() {
        id = id * sides[i] + x[i];
    }
    id
}

/// Dense (log det A, log det M, log det H) for coarse sides c, block b.
fn dense_logdets(b: usize, c: &[usize], mu2: f64, a: f64) -> (f64, f64, f64) {
    let d = c.len();
    let fs: Vec<usize> = c.iter().map(|&x| x * b).collect();
    let nf: usize = fs.iter().product();
    let nc: usize = c.iter().product();
    let mut am = vec![0.0f64; nf * nf];
    let mut x = vec![0usize; d];
    for id in 0..nf {
        let mut rem = id;
        for i in 0..d {
            x[i] = rem % fs[i];
            rem /= fs[i];
        }
        am[id * nf + id] += 2.0 * d as f64 + mu2;
        for i in 0..d {
            for sgn in [1usize, fs[i] - 1] {
                let mut y = x.clone();
                y[i] = (x[i] + sgn) % fs[i];
                let jd = index(&y, &fs);
                am[id * nf + jd] -= 1.0;
            }
        }
    }
    // C: nc x nf
    let w = 1.0 / (b.pow(d as u32) as f64);
    let mut cm = vec![0.0f64; nc * nf];
    for id in 0..nf {
        let mut rem = id;
        let mut yc = vec![0usize; d];
        for i in 0..d {
            let xi = rem % fs[i];
            rem /= fs[i];
            yc[i] = xi / b;
        }
        let cid = index(&yc, c);
        cm[cid * nf + id] = w;
    }
    let mut a_copy = am.clone();
    let lda = cholesky_logdet(&mut a_copy, nf);
    // M = A + a C^T C
    let mut mm = am;
    for r in 0..nc {
        let row = &cm[r * nf..(r + 1) * nf];
        let nz: Vec<usize> = (0..nf).filter(|&i| row[i] != 0.0).collect();
        for &i in &nz {
            for &j in &nz {
                mm[i * nf + j] += a * row[i] * row[j];
            }
        }
    }
    let ldm = cholesky_logdet(&mut mm, nf);
    // H = a I - a^2 C M^{-1} C^T
    let mut h = vec![0.0f64; nc * nc];
    for col in 0..nc {
        let mut rhs: Vec<f64> = (0..nf).map(|i| cm[col * nf + i]).collect();
        cholesky_solve(&mm, nf, &mut rhs);
        for r in 0..nc {
            let mut s = 0.0;
            for i in 0..nf {
                s += cm[r * nf + i] * rhs[i];
            }
            h[r * nc + col] = -a * a * s;
        }
        h[col * nc + col] += a;
    }
    // symmetrize
    for r in 0..nc {
        for s in (r + 1)..nc {
            let v = 0.5 * (h[r * nc + s] + h[s * nc + r]);
            h[r * nc + s] = v;
            h[s * nc + r] = v;
        }
    }
    let ldh = cholesky_logdet(&mut h, nc);
    (lda, ldm, ldh)
}

fn dense_pair(d: usize, b: usize, t: usize, mu2: f64, a: f64) -> (f64, f64, f64) {
    let mut c1 = vec![2 * t; d];
    c1[0] = t;
    let c2 = vec![2 * t; d];
    let (a1, m1, h1) = dense_logdets(b, &c1, mu2, a);
    let (a2, m2, h2) = dense_logdets(b, &c2, mu2, a);
    let kappa = -a1 + 0.5 * a2;
    let kstr = -h1 + 0.5 * h2;
    let delta = -0.5 * m2 + m1;
    (kappa, kstr, delta)
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let mode = args.get(1).map(|s| s.as_str()).unwrap_or("all");
    let b = 3usize;
    let a = 1.0f64;

    if mode == "all" || mode == "dense" {
        println!("# Method 3 (dense Cholesky) against Method 1 (Bloch) and Method 2 (transfer matrix)");
        println!("# d b T mL | kappa_dense kappa_bloch kappa_hamilton | delta_dense delta_bloch | kstr_dense kstr_bloch | kstr-delta-kappa (dense)");
        for &(d, t) in &[(2usize, 1usize), (2, 2), (2, 3), (2, 4), (3, 1), (3, 2), (4, 1)] {
            for &ml in &[1.0f64, 4.0] {
                let mu = ml / (b * t) as f64;
                let mu2 = mu * mu;
                let (kd, sd, dd) = dense_pair(d, b, t, mu2, a);
                let (kb, sb, db) = bloch_pair(d, b, t, mu2, a);
                let kh = hamiltonian_kappa(d, b * t, mu2);
                println!(
                    "{} {} {} {:.1} | {:.12e} {:.12e} {:.12e} | {:.12e} {:.12e} | {:.12e} {:.12e} | {:.2e}",
                    d, b, t, ml, kd, kb, kh, dd, db, sd, sb, sd - dd - kd
                );
            }
        }
    }

    if mode == "all" || mode == "scan" {
        let d = 4usize;
        println!("# Method 1 scan, d = 4, b = 3, a = 1; coarse short side T, |Lambda_c(B1)| = T (2T)^3");
        println!("# mL T | kappa kappa_hamilton kappa_cont | delta delta/|Lambda_c| | kappa_str");
        for &ml in &[0.5f64, 1.0, 2.0, 4.0, 8.0] {
            let kc = continuum_kappa(d, ml, 14);
            for t in 1..=8usize {
                let mu = ml / (b * t) as f64;
                let mu2 = mu * mu;
                let (k, s, del) = bloch_pair(d, b, t, mu2, a);
                let kh = hamiltonian_kappa(d, b * t, mu2);
                let vol = (t * (2 * t).pow(3)) as f64;
                println!(
                    "{:.1} {} | {:.10e} {:.10e} {:.10e} | {:.6e} {:.6e} | {:.10e}",
                    ml, t, k, kh, kc, del, del / vol, s
                );
            }
        }
    }

    if mode == "all" || mode == "stiff" {
        let d = 4usize;
        let ml = 1.0f64;
        println!("# Kernel stiffness a, d = 4, b = 3, mL = 1: delta(T) and local rate log(delta(T)/delta(T+1))");
        println!("# a T | kappa | delta rate | kappa_str");
        for &aa in &[1.0f64, 9.0, 81.0, 729.0] {
            let mut prev: Option<f64> = None;
            for t in 1..=10usize {
                let mu = ml / (b * t) as f64;
                let (k, s, del) = bloch_pair(d, b, t, mu * mu, aa);
                let rate = match prev {
                    Some(p) => (p / del).ln(),
                    None => f64::NAN,
                };
                println!("{:.0} {} | {:.10e} | {:.6e} {:.4} | {:.10e}", aa, t, k, del, rate, s);
                prev = Some(del);
            }
        }
    }

    if mode == "all" || mode == "threshold" {
        println!("# Continuum free scalar: mL at which kappa_cont(mL) = 1/45 (bisection), d = 2, 3, 4");
        for d in 2..=4usize {
            let target = 1.0 / 45.0;
            let (mut lo, mut hi) = (0.5f64, 40.0f64);
            for _ in 0..200 {
                let mid = 0.5 * (lo + hi);
                if continuum_kappa(d, mid, 14) > target {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            let x = 0.5 * (lo + hi);
            println!("d = {} : mL* = {:.6}  kappa_cont(mL*) = {:.6e}  (R = 10 check {:.6e})", d, x, continuum_kappa(d, x, 14), continuum_kappa(d, x, 10));
        }
    }
}
