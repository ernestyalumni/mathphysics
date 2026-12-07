//! Independent controls for the review YM-R79r of the cubic electric-mark radius bound (YM-R79).
//!
//! Modes (standard library only, single thread):
//!   rank                      rank of the face-to-edge boundary map of (Z/LZ)^3 and an independent
//!                             fresh-edge selection of 2L^3-2 Haar faces, L = 4..8
//!   square m                  isolated SU(2) square with full magnetic reference: exact one-face Gram,
//!                             Z_m, Z_2m in y = z^4, radius, Newton bound, drift-free c_P, transported radii
//!   mc L therm meas seed b..  heat-bath Monte Carlo of the three-dimensional SU(2) Wilson law on (Z/LZ)^3:
//!                             one-face Gram eigenvalue Lambda_1 from the plaquette-angle histogram
//!
//! Build: rustc -O --edition 2021 r79r_controls.rs -o <private folder>/r79r_controls

use std::env;
use std::f64::consts::PI;

// ---------------------------------------------------------------- complex numbers
#[derive(Clone, Copy, Debug)]
struct Cx {
    re: f64,
    im: f64,
}
impl Cx {
    fn new(re: f64, im: f64) -> Cx {
        Cx { re, im }
    }
    fn add(self, o: Cx) -> Cx {
        Cx::new(self.re + o.re, self.im + o.im)
    }
    fn sub(self, o: Cx) -> Cx {
        Cx::new(self.re - o.re, self.im - o.im)
    }
    fn mul(self, o: Cx) -> Cx {
        Cx::new(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)
    }
    fn div(self, o: Cx) -> Cx {
        let d = o.re * o.re + o.im * o.im;
        Cx::new((self.re * o.re + self.im * o.im) / d, (self.im * o.re - self.re * o.im) / d)
    }
    fn abs(self) -> f64 {
        self.re.hypot(self.im)
    }
    fn arg(self) -> f64 {
        self.im.atan2(self.re)
    }
    fn polar(r: f64, t: f64) -> Cx {
        Cx::new(r * t.cos(), r * t.sin())
    }
}

fn poly_eval(c: &[f64], z: Cx) -> Cx {
    let mut acc = Cx::new(0.0, 0.0);
    for &a in c.iter().rev() {
        acc = acc.mul(z).add(Cx::new(a, 0.0));
    }
    acc
}

/// All complex roots of c[0] + c[1] y + ... + c[n] y^n (Weierstrass-Durand-Kerner iteration).
fn poly_roots(c: &[f64]) -> Vec<Cx> {
    let n = c.len() - 1;
    let lead = c[n];
    let mon: Vec<f64> = c.iter().map(|a| a / lead).collect();
    let r0 = mon[0].abs().powf(1.0 / n as f64);
    let mut z: Vec<Cx> = (0..n)
        .map(|k| Cx::polar(r0 * (1.0 + 0.1 * k as f64), 2.0 * PI * k as f64 / n as f64 + 0.4))
        .collect();
    for _ in 0..20000 {
        let mut worst = 0.0f64;
        for i in 0..n {
            let mut den = Cx::new(1.0, 0.0);
            for j in 0..n {
                if j != i {
                    den = den.mul(z[i].sub(z[j]));
                }
            }
            let delta = poly_eval(&mon, z[i]).div(den);
            z[i] = z[i].sub(delta);
            worst = worst.max(delta.abs() / z[i].abs().max(1e-300));
        }
        if worst < 1e-15 {
            break;
        }
    }
    z
}

/// Relative residual |p(z)| / sum |c_k| |z|^k.
fn poly_residual(c: &[f64], z: Cx) -> f64 {
    let mut scale = 0.0;
    let mut zk = 1.0;
    for &a in c {
        scale += a.abs() * zk;
        zk *= z.abs();
    }
    poly_eval(c, z).abs() / scale
}

// ---------------------------------------------------------------- linear algebra
/// Eigenvalues of a real symmetric n x n matrix (row major), cyclic Jacobi.
fn sym_eigenvalues(mut a: Vec<f64>, n: usize) -> Vec<f64> {
    for _ in 0..200 {
        let mut off = 0.0;
        let mut tot = 0.0;
        for p in 0..n {
            for q in 0..n {
                let v = a[p * n + q] * a[p * n + q];
                tot += v;
                if p != q {
                    off += v;
                }
            }
        }
        if off <= 1e-30 * tot {
            break;
        }
        for p in 0..n {
            for q in p + 1..n {
                let apq = a[p * n + q];
                if apq == 0.0 {
                    continue;
                }
                let theta = (a[q * n + q] - a[p * n + p]) / (2.0 * apq);
                let sgn = if theta >= 0.0 { 1.0 } else { -1.0 };
                let t = sgn / (theta.abs() + (theta * theta + 1.0).sqrt());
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
            }
        }
    }
    let mut ev: Vec<f64> = (0..n).map(|i| a[i * n + i]).collect();
    ev.sort_by(|x, y| y.partial_cmp(x).unwrap());
    ev
}

// ---------------------------------------------------------------- Bessel functions
/// e^{-beta} I_n(beta), n = 0..=nmax, by the trapezoidal rule for (1/pi) int_0^pi e^{beta(cos t - 1)} cos(n t) dt.
fn bessel_scaled(beta: f64, nmax: usize) -> Vec<f64> {
    let npts: usize = 1 << 17;
    let h = PI / npts as f64;
    let mut out = vec![0.0; nmax + 1];
    for j in 0..=npts {
        let th = j as f64 * h;
        let w = if j == 0 || j == npts { 0.5 } else { 1.0 };
        let f = (beta * (th.cos() - 1.0)).exp() * w;
        if f == 0.0 {
            continue;
        }
        let c1 = th.cos();
        let (mut cm, mut c) = (1.0, c1);
        out[0] += f;
        if nmax >= 1 {
            out[1] += f * c1;
        }
        for v in out.iter_mut().take(nmax + 1).skip(2) {
            let cn = 2.0 * c1 * c - cm;
            cm = c;
            c = cn;
            *v += f * c;
        }
    }
    for v in out.iter_mut() {
        *v /= npts as f64;
    }
    out
}

/// rho_d = I_d(beta)/I_1(beta) for d = 0..=dmax (index d).
fn rho_table(beta: f64, dmax: usize) -> Vec<f64> {
    let ib = bessel_scaled(beta, dmax + 1);
    (0..=dmax).map(|d| ib[d] / ib[1]).collect()
}

/// Smallest d with rho_d(beta) below tol (at least 4).
fn choose_dmax(beta: f64, tol: f64) -> usize {
    let guess = (6.0 * beta.sqrt() + 12.0) as usize;
    let rho = rho_table(beta, guess);
    for d in 2..=guess {
        if rho[d] < tol {
            return d.max(4);
        }
    }
    guess
}

/// Second moments E[chi_d chi_e] and means E[chi_d] under the isolated-square law nu ~ exp(b tau)
/// (b = magnetic coupling): E chi_d = d r_d and E chi_d chi_e = sum_{f=|d-e|+1, step 2}^{d+e-1} f r_f,
/// with r = I_f(b)/I_1(b) (Clebsch-Gordan rule; every term positive).
fn square_moments(b: f64, dmax: usize) -> (Vec<f64>, Vec<f64>) {
    let r = rho_table(b, 2 * dmax + 2);
    let mut mean = vec![0.0; dmax + 1];
    let mut second = vec![0.0; (dmax + 1) * (dmax + 1)];
    for d in 1..=dmax {
        mean[d] = d as f64 * r[d];
        for e in 1..=dmax {
            let mut s = 0.0;
            let mut f = (d as i64 - e as i64).unsigned_abs() as usize + 1;
            while f <= d + e - 1 {
                s += f as f64 * r[f];
                f += 2;
            }
            second[d * (dmax + 1) + e] = s;
        }
    }
    (mean, second)
}

/// Largest eigenvalue of the one-face block rho_d^2 rho_e^2 Cov(chi_d, chi_e), d, e = 2..=dmax.
fn lambda_one(rho: &[f64], mean: &[f64], second: &[f64], dmax: usize) -> f64 {
    let n = dmax - 1;
    let mut g = vec![0.0; n * n];
    for i in 0..n {
        for j in 0..n {
            let (d, e) = (i + 2, j + 2);
            let cov = second[d * (dmax + 1) + e] - mean[d] * mean[e];
            g[i * n + j] = rho[d] * rho[d] * rho[e] * rho[e] * cov;
        }
    }
    sym_eigenvalues(g, n)[0]
}

// ---------------------------------------------------------------- mode: rank
struct Torus {
    l: usize,
}
impl Torus {
    fn vid(&self, x: usize, y: usize, z: usize) -> usize {
        let l = self.l;
        (x % l) + l * ((y % l) + l * (z % l))
    }
    fn xyz(&self, v: usize) -> (usize, usize, usize) {
        let l = self.l;
        (v % l, (v / l) % l, v / (l * l))
    }
    fn shift(&self, v: usize, a: usize, sign: i64) -> usize {
        let (x, y, z) = self.xyz(v);
        let l = self.l;
        let step = if sign > 0 { 1 } else { l - 1 };
        match a {
            0 => self.vid(x + step, y, z),
            1 => self.vid(x, y + step, z),
            _ => self.vid(x, y, z + step),
        }
    }
    fn edge(&self, v: usize, a: usize) -> usize {
        3 * v + a
    }
    /// Edges of the face at v spanned by directions a < b, with boundary signs + + - -.
    fn face(&self, v: usize, a: usize, b: usize) -> [usize; 4] {
        [self.edge(v, a), self.edge(self.shift(v, a, 1), b), self.edge(self.shift(v, b, 1), a), self.edge(v, b)]
    }
}

fn rank_f2(rows: &[Vec<usize>], ncols: usize) -> usize {
    let words = ncols.div_ceil(64);
    let mut m: Vec<Vec<u64>> = rows
        .iter()
        .map(|r| {
            let mut w = vec![0u64; words];
            for &c in r {
                w[c / 64] ^= 1u64 << (c % 64);
            }
            w
        })
        .collect();
    let mut rank = 0;
    for col in 0..ncols {
        let (wi, bit) = (col / 64, 1u64 << (col % 64));
        if let Some(p) = (rank..m.len()).find(|&i| m[i][wi] & bit != 0) {
            m.swap(rank, p);
            let pivot = m[rank].clone();
            for (i, row) in m.iter_mut().enumerate() {
                if i != rank && row[wi] & bit != 0 {
                    for (x, y) in row.iter_mut().zip(pivot.iter()) {
                        *x ^= *y;
                    }
                }
            }
            rank += 1;
        }
    }
    rank
}

fn rank_mod_p(rows: &[Vec<(usize, i64)>], ncols: usize) -> usize {
    const P: i64 = 2_147_483_647;
    let modp = |x: i64| ((x % P) + P) % P;
    let mut m: Vec<Vec<i64>> = rows
        .iter()
        .map(|r| {
            let mut w = vec![0i64; ncols];
            for &(c, s) in r {
                w[c] = modp(w[c] + s);
            }
            w
        })
        .collect();
    let pow = |mut b: i64, mut e: i64| {
        let mut r = 1i64;
        while e > 0 {
            if e & 1 == 1 {
                r = r * b % P;
            }
            b = b * b % P;
            e >>= 1;
        }
        r
    };
    let mut rank = 0;
    for col in 0..ncols {
        if let Some(p) = (rank..m.len()).find(|&i| m[i][col] != 0) {
            m.swap(rank, p);
            let inv = pow(m[rank][col], P - 2);
            let pivot: Vec<i64> = m[rank].iter().map(|&x| x * inv % P).collect();
            for i in rank + 1..m.len() {
                let f = m[i][col];
                if f != 0 {
                    for c in col..ncols {
                        m[i][c] = modp(m[i][c] - f * pivot[c] % P);
                    }
                }
            }
            rank += 1;
        }
    }
    rank
}

fn bfs_tree_2d(l: usize) -> Vec<(usize, usize, usize, i64)> {
    // returns (parent, child, direction, sign) on the l x l torus, child = parent +- e_dir, in BFS order
    let id = |x: usize, y: usize| (x % l) + l * (y % l);
    let mut seen = vec![false; l * l];
    let mut queue = vec![0usize];
    seen[0] = true;
    let mut out = vec![];
    let mut head = 0;
    while head < queue.len() {
        let p = queue[head];
        head += 1;
        let (x, y) = (p % l, p / l);
        for (dir, sign, c) in [
            (0, 1i64, id(x + 1, y)),
            (0, -1i64, id(x + l - 1, y)),
            (1, 1i64, id(x, y + 1)),
            (1, -1i64, id(x, y + l - 1)),
        ] {
            if !seen[c] {
                seen[c] = true;
                queue.push(c);
                out.push((p, c, dir, sign));
            }
        }
    }
    out
}

fn mode_rank() {
    println!("# face-to-edge boundary map of the periodic cubic graph (Z/LZ)^3 and an independent fresh-edge selection");
    for l in 4..=8usize {
        let t = Torus { l };
        let nv = l * l * l;
        let ne = 3 * nv;
        let mut faces: Vec<[usize; 4]> = vec![];
        let mut face_rows: Vec<Vec<(usize, i64)>> = vec![];
        for v in 0..nv {
            for (a, b) in [(0, 1), (0, 2), (1, 2)] {
                let f = t.face(v, a, b);
                faces.push(f);
                face_rows.push(vec![(f[0], 1), (f[1], 1), (f[2], -1), (f[3], -1)]);
            }
        }
        let edge_rows: Vec<Vec<(usize, i64)>> = (0..ne).map(|e| vec![(t.shift(e / 3, e % 3, 1), 1), (e / 3, -1)]).collect();
        let r2 = rank_f2(&faces.iter().map(|f| f.to_vec()).collect::<Vec<_>>(), ne);
        let r1 = rank_f2(&edge_rows.iter().map(|r| r.iter().map(|x| x.0).collect()).collect::<Vec<_>>(), nv);
        let (p2, p1) = if l <= 6 { (rank_mod_p(&face_rows, ne) as i64, rank_mod_p(&edge_rows, nv) as i64) } else { (-1, -1) };
        // Independent selection: BFS trees instead of the trees of face_order.py.
        let mut known = vec![false; ne];
        let mut selected: Vec<[usize; 4]> = vec![];
        let mut used = std::collections::HashSet::new();
        let mut check = |f: [usize; 4], fresh: usize, known: &mut Vec<bool>, selected: &mut Vec<[usize; 4]>| {
            let unknown: Vec<usize> = f.iter().copied().filter(|&e| !known[e]).collect();
            assert!(unknown == vec![fresh], "face does not have exactly the designated fresh edge");
            let mut key = f;
            key.sort();
            assert!(used.insert(key), "face used twice");
            known[fresh] = true;
            selected.push(f);
        };
        // step 1: base layer, dual BFS tree rooted at the face at the origin
        let dual = bfs_tree_2d(l);
        let crossing = |p: usize, c: usize, dir: usize, sign: i64| -> usize {
            // primal edge shared by base faces p and c (c = p + sign e_dir)
            let (px, py) = (p % l, p / l);
            let (cx, cy) = (c % l, c / l);
            let (hx, hy) = if sign > 0 { (cx, cy) } else { (px, py) };
            // faces (x,y) and (x+1,y) share the y-directed edge at (x+1,y); (x,y),(x,y+1) share the x-edge at (x,y+1)
            t.edge(t.vid(hx, hy, 0), 1 - dir)
        };
        let fresh_base: Vec<(usize, usize)> = dual.iter().map(|&(p, c, d, s)| (c, crossing(p, c, d, s))).collect();
        for v in 0..l * l {
            for a in 0..2 {
                known[t.edge(v, a)] = true;
            }
        }
        for &(_, e) in &fresh_base {
            known[e] = false;
        }
        for &(c, e) in fresh_base.iter().rev() {
            let (x, y) = (c % l, c / l);
            check(t.face(t.vid(x, y, 0), 0, 1), e, &mut known, &mut selected);
        }
        let k1 = selected.len();
        // step 2: vertical links below the seam, then both vertical face types layer by layer
        for z in 0..l - 1 {
            for y in 0..l {
                for x in 0..l {
                    known[t.edge(t.vid(x, y, z), 2)] = true;
                }
            }
        }
        for z in 0..l - 1 {
            for y in 0..l {
                for x in 0..l {
                    for a in 0..2 {
                        let v = t.vid(x, y, z);
                        check(t.face(v, a, 2), t.edge(t.vid(x, y, z + 1), a), &mut known, &mut selected);
                    }
                }
            }
        }
        let k2 = selected.len() - k1;
        // step 3: seam from layer L-1 to layer 0 along a BFS site tree
        let sites = bfs_tree_2d(l);
        known[t.edge(t.vid(0, 0, l - 1), 2)] = true;
        for &(p, c, dir, sign) in &sites {
            let base = if sign > 0 { p } else { c };
            let v = t.vid(base % l, base / l, l - 1);
            check(t.face(v, dir, 2), t.edge(t.vid(c % l, c / l, l - 1), 2), &mut known, &mut selected);
        }
        let k3 = selected.len() - k1 - k2;
        assert!(known.iter().all(|&b| b), "some edge never revealed");
        let rs = rank_f2(&selected.iter().map(|f| f.to_vec()).collect::<Vec<_>>(), ne);
        let k = selected.len();
        let m_free = ne - (nv - 1);
        println!(
            "L={l}: E0=P={ne} V={nv} | rank d2 over F2 = {r2} (2L^3-2 = {}), over F_p = {p2} | rank d1 over F2 = {r1}, over F_p = {p1} | b1 = (E0 - rank d1) - rank d2 = {}",
            2 * nv - 2,
            (ne - r1) - r2
        );
        println!(
            "      BFS selection: {k1} + {k2} + {k3} = {k} faces, one fresh edge each, all edges revealed; F2 rank of the selected faces = {rs}; M = {m_free}, M - k = {}",
            m_free - k
        );
    }
    println!("(F_p: p = 2^31-1; -1 means not computed)");
}

// ---------------------------------------------------------------- mode: square
fn mode_square(m: usize, custom: &[f64]) {
    println!("# isolated SU(2) square, electric marks J+z(K-J) on its four edges, full magnetic reference exp(beta tau(U_C)), period m = {m}");
    println!("# basis h, rho_d^2 h chi_d (d>=2); Z_n(z) = Tr (D_y Gamma)^n with y = z^4, D_y = diag(1,y,...,y)");
    println!("# Bessel check: e^-1 I_0(1) = {:.16}, e^-1 I_1(1) = {:.16} (tables: 0.4657596075936404, 0.2079104153497085)", bessel_scaled(1.0, 1)[0], bessel_scaled(1.0, 1)[1]);
    let default = [0.5, 1.0, 2.0, 4.0, 8.0, 16.0, 32.0, 64.0, 128.0, 256.0, 512.0, 1024.0, 2048.0];
    let betas: &[f64] = if custom.is_empty() { &default } else { custom };
    for &beta in betas {
        let dmax = choose_dmax(beta, 1e-5);
        let rho = rho_table(beta, dmax);
        let (mean, second) = square_moments(beta, dmax);
        let nb = dmax; // index 0 = h, index i>=1 <-> d = i+1
        let dof = |i: usize| i + 1;
        let mut gam = vec![0.0; nb * nb];
        gam[0] = 1.0;
        for i in 1..nb {
            let d = dof(i);
            let v = rho[d] * rho[d] * mean[d];
            gam[i] = v;
            gam[i * nb] = v;
            for j in 1..nb {
                let e = dof(j);
                gam[i * nb + j] = rho[d] * rho[d] * rho[e] * rho[e] * second[d * (dmax + 1) + e];
            }
        }
        let lam1 = lambda_one(&rho, &mean, &second, dmax);
        let n = dmax - 1;
        let mut g = vec![0.0; n * n];
        for i in 0..n {
            for j in 0..n {
                g[i * n + j] = gam[(i + 1) * nb + (j + 1)] - gam[i + 1] * gam[j + 1];
            }
        }
        let gev = sym_eigenvalues(g, n);
        let tr_gm: f64 = gev.iter().map(|x| x.max(0.0).powi(m as i32)).sum();
        let lam_top = sym_eigenvalues(gam.clone(), nb)[0];
        let c_p = lam_top.powf(0.25);
        // polynomial traces Z_n(y), n = 1..=2m
        let nmax = 2 * m;
        let mut cur: Vec<Vec<f64>> = vec![{
            let mut id = vec![0.0; nb * nb];
            for i in 0..nb {
                id[i * nb + i] = 1.0;
            }
            id
        }];
        let mut z_m: Vec<f64> = vec![];
        let mut z_2m: Vec<f64> = vec![];
        for step in 1..=nmax {
            let mut next = vec![vec![0.0; nb * nb]; step + 1];
            for (k, ck) in cur.iter().enumerate() {
                for a in 0..nb {
                    let ca0 = ck[a * nb];
                    if ca0 != 0.0 {
                        for b in 0..nb {
                            next[k][a * nb + b] += ca0 * gam[b];
                        }
                    }
                }
                let dst = &mut next[k + 1];
                for a in 0..nb {
                    for c in 1..nb {
                        let x = ck[a * nb + c];
                        if x != 0.0 {
                            for b in 0..nb {
                                dst[a * nb + b] += x * gam[c * nb + b];
                            }
                        }
                    }
                }
            }
            let traces: Vec<f64> = next.iter().map(|mk| (0..nb).map(|i| mk[i * nb + i]).sum()).collect();
            if step == m {
                z_m = traces.clone();
            }
            if step == nmax {
                z_2m = traces.clone();
            }
            cur = next;
        }
        // log series H = 2 log Z_m - log Z_2m in y, coefficients 1..=m+1
        let log_series = |p: &[f64], kmax: usize| -> Vec<f64> {
            let mut lg = vec![0.0; kmax + 1];
            for k in 1..=kmax {
                let pk = if k < p.len() { p[k] } else { 0.0 };
                let mut s = 0.0;
                for j in 1..k {
                    let pkj = if k - j < p.len() { p[k - j] } else { 0.0 };
                    s += j as f64 * lg[j] * pkj;
                }
                lg[k] = pk - s / k as f64;
            }
            lg
        };
        let (lm, l2m) = (log_series(&z_m, m + 1), log_series(&z_2m, m + 1));
        let h: Vec<f64> = (0..=m + 1).map(|k| 2.0 * lm[k] - l2m[k]).collect();
        let mut low = 0.0f64;
        for (k, hk) in h.iter().enumerate().take(m).skip(1) {
            low = low.max(hk.abs() / (2.0 * tr_gm).powf(k as f64 / m as f64));
        }
        // singularities in y and in w (= z for c = 1)
        let rm = poly_roots(&z_m);
        let r2m = poly_roots(&z_2m);
        let resid = rm.iter().map(|&r| poly_residual(&z_m, r)).chain(r2m.iter().map(|&r| poly_residual(&z_2m, r))).fold(0.0f64, f64::max);
        let mut sep = f64::INFINITY;
        for a in &rm {
            for b in &r2m {
                sep = sep.min(a.sub(*b).abs() / a.abs());
            }
        }
        let mut ws: Vec<Cx> = vec![];
        for y in rm.iter().chain(r2m.iter()) {
            let r = y.abs().powf(0.25);
            for k in 0..4 {
                ws.push(Cx::polar(r, y.arg() / 4.0 + k as f64 * PI / 2.0));
            }
        }
        let radius = ws.iter().map(|w| w.abs()).fold(f64::INFINITY, f64::min);
        let newton = (4.0 / (2.0 * tr_gm)).powf(1.0 / (4.0 * m as f64));
        let newton1 = (2.0 / lam1.powi(m as i32)).powf(1.0 / (4.0 * m as f64));
        let obstructing = ws.iter().filter(|w| w.re >= w.abs() * w.abs()).count();
        let transported = |c: f64| -> f64 {
            ws.iter()
                .map(|w| {
                    let den = Cx::new(1.0, 0.0).add(w.mul(Cx::new(c - 1.0, 0.0)));
                    w.mul(Cx::new(c, 0.0)).div(den).abs()
                })
                .fold(f64::INFINITY, f64::min)
        };
        let mut best = (0.0f64, 0.0f64);
        let mut e = -3.0;
        while e <= 9.0 {
            let c = 10f64.powf(e);
            let rc = transported(c);
            if rc > best.0 {
                best = (rc, c);
            }
            e += 0.01;
        }
        println!(
            "beta={beta:7.1} dmax={dmax:3} | Lambda1={lam1:.6e} Lambda1/beta^1.5={:.5} | TrG^m={tr_gm:.6e} | Lambda_top={lam_top:.6e} c_P={c_p:.5} c_P/beta^0.375={:.5}",
            lam1 / beta.powf(1.5),
            c_p / beta.powf(0.375)
        );
        let endpoint = 2.0 * z_m.iter().sum::<f64>().ln() - z_2m.iter().sum::<f64>().ln();
        println!(
            "      series: max_(k<m)|[y^k]H|/(2TrG^m)^(k/m) = {low:.1e}, [y^m]H/(2TrG^m) = {:.12} | root residual {resid:.1e}, min rel. distance Z_m vs Z_2m roots {sep:.3e} | H_m(1) = {endpoint:.10}",
            h[m] / (2.0 * tr_gm)
        );
        println!(
            "      radius R (c=1) = {radius:.6} <= Newton (E0/(2TrG^m))^(1/4m) = {newton:.6} <= (2/Lambda1^m)^(1/4m) = {newton1:.6} | singularities in |w-1/2|<=1/2: {obstructing} of {}",
            ws.len()
        );
        println!(
            "      transported radius R_c: c=c_P {:.6}, 10c_P {:.6}, 1e3c_P {:.6}, 1e6c_P {:.6}; sup over c in [1e-3,1e9] = {:.6} at c={:.3e}",
            transported(c_p),
            transported(10.0 * c_p),
            transported(1e3 * c_p),
            transported(1e6 * c_p),
            best.0,
            best.1
        );
    }
}

// ---------------------------------------------------------------- mode: mc
struct Rng {
    s: [u64; 4],
}
impl Rng {
    fn new(seed: u64) -> Rng {
        let mut x = seed;
        let mut s = [0u64; 4];
        for v in s.iter_mut() {
            x = x.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut z = x;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            *v = z ^ (z >> 31);
        }
        Rng { s }
    }
    fn next(&mut self) -> u64 {
        let r = self.s[1].wrapping_mul(5).rotate_left(7).wrapping_mul(9);
        let t = self.s[1] << 17;
        self.s[2] ^= self.s[0];
        self.s[3] ^= self.s[1];
        self.s[1] ^= self.s[2];
        self.s[0] ^= self.s[3];
        self.s[2] ^= t;
        self.s[3] = self.s[3].rotate_left(45);
        r
    }
    /// uniform on (0, 1]
    fn uniform(&mut self) -> f64 {
        ((self.next() >> 11) as f64 + 1.0) * (1.0 / 9_007_199_254_740_992.0)
    }
}

type Quat = [f64; 4]; // a0 + i (a1 s1 + a2 s2 + a3 s3) in SU(2); half-trace = a0

fn qmul(a: Quat, b: Quat) -> Quat {
    [
        a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3],
        a[0] * b[1] + b[0] * a[1] - (a[2] * b[3] - a[3] * b[2]),
        a[0] * b[2] + b[0] * a[2] - (a[3] * b[1] - a[1] * b[3]),
        a[0] * b[3] + b[0] * a[3] - (a[1] * b[2] - a[2] * b[1]),
    ]
}
fn qconj(a: Quat) -> Quat {
    [a[0], -a[1], -a[2], -a[3]]
}

/// Sample X in SU(2) with density proportional to exp(alpha a0(X)) relative to Haar (Kennedy-Pendleton).
fn sample_su2(alpha: f64, rng: &mut Rng) -> Quat {
    if alpha < 1e-8 {
        // Haar: normalized standard Gaussian vector in R^4 (Box-Muller)
        let mut g = [0.0f64; 4];
        for k in 0..2 {
            let (r1, r2) = (rng.uniform(), rng.uniform());
            let rad = (-2.0 * r1.ln()).sqrt();
            g[2 * k] = rad * (2.0 * PI * r2).cos();
            g[2 * k + 1] = rad * (2.0 * PI * r2).sin();
        }
        let n = (g[0] * g[0] + g[1] * g[1] + g[2] * g[2] + g[3] * g[3]).sqrt();
        return [g[0] / n, g[1] / n, g[2] / n, g[3] / n];
    }
    let a0 = {
        loop {
            let (r1, r2, r3, r4) = (rng.uniform(), rng.uniform(), rng.uniform(), rng.uniform());
            let c = (2.0 * PI * r2).cos();
            let lam2 = -(r1.ln() + c * c * r3.ln()) / (2.0 * alpha);
            if r4 * r4 <= 1.0 - lam2 {
                break 1.0 - 2.0 * lam2;
            }
        }
    };
    let r = (1.0 - a0 * a0).max(0.0).sqrt();
    let zc = 2.0 * rng.uniform() - 1.0;
    let phi = 2.0 * PI * rng.uniform();
    let s = (1.0 - zc * zc).max(0.0).sqrt();
    [a0, r * s * phi.cos(), r * s * phi.sin(), r * zc]
}

fn mode_mc(args: &[String]) {
    let l: usize = args[0].parse().unwrap();
    let therm: usize = args[1].parse().unwrap();
    let meas: usize = args[2].parse().unwrap();
    let seed: u64 = args[3].parse().unwrap();
    let betas: Vec<f64> = args[4..].iter().map(|s| s.parse().unwrap()).collect();
    let t = Torus { l };
    let nv = l * l * l;
    let nbins: usize = 1 << 16;
    let batches = 8usize;
    println!("# heat-bath Monte Carlo of the 3D SU(2) Wilson law exp(beta sum_p tau(U_p)) on (Z/{l}Z)^3, cold start");
    println!("# {therm} thermalization sweeps, {meas} measurement sweeps in {batches} batches, all 3L^3 plaquettes per sweep, seed {seed}");
    println!("# Lambda1 = top eigenvalue of rho_d^2 rho_e^2 Cov(chi_d(U_p), chi_e(U_p)), rho at the same beta; histogram of theta_p with {nbins} bins");
    println!("# columns: beta | beta E(1-cos) | beta E theta^2 | Lambda1 (all) | batch mean +- s.e. | Lambda1 isolated-square law at beta | at 3beta/2 | 2^(-1/8) Lambda1^(-1/4) (m=2)");
    for &beta in &betas {
        let mut rng = Rng::new(seed ^ (beta.to_bits()));
        let mut u: Vec<Quat> = vec![[1.0, 0.0, 0.0, 0.0]; 3 * nv];
        let mut hist = vec![vec![0u64; nbins]; batches];
        let (mut s1, mut s2, mut count) = (0.0f64, 0.0f64, 0u64);
        for sweep in 0..therm + meas {
            for v in 0..nv {
                for mu in 0..3 {
                    let mut st = [0.0f64; 4];
                    for nu in 0..3 {
                        if nu == mu {
                            continue;
                        }
                        let vpm = t.shift(v, mu, 1);
                        let vpn = t.shift(v, nu, 1);
                        let vmn = t.shift(v, nu, -1);
                        let vpmmn = t.shift(vpm, nu, -1);
                        let up = qmul(qmul(u[t.edge(vpm, nu)], qconj(u[t.edge(vpn, mu)])), qconj(u[t.edge(v, nu)]));
                        let dn = qmul(qmul(qconj(u[t.edge(vpmmn, nu)]), qconj(u[t.edge(vmn, mu)])), u[t.edge(vmn, nu)]);
                        for i in 0..4 {
                            st[i] += up[i] + dn[i];
                        }
                    }
                    let k = (st[0] * st[0] + st[1] * st[1] + st[2] * st[2] + st[3] * st[3]).sqrt();
                    let x = sample_su2(beta * k, &mut rng);
                    u[t.edge(v, mu)] = if k > 1e-12 { qmul(x, qconj([st[0] / k, st[1] / k, st[2] / k, st[3] / k])) } else { x };
                }
            }
            if sweep >= therm {
                let b = (sweep - therm) * batches / meas;
                for v in 0..nv {
                    for (a, bb) in [(0, 1), (0, 2), (1, 2)] {
                        let p = qmul(
                            qmul(u[t.edge(v, a)], u[t.edge(t.shift(v, a, 1), bb)]),
                            qmul(qconj(u[t.edge(t.shift(v, bb, 1), a)]), qconj(u[t.edge(v, bb)])),
                        );
                        let c = p[0].clamp(-1.0, 1.0);
                        let th = c.acos();
                        s1 += 1.0 - c;
                        s2 += th * th;
                        count += 1;
                        let bin = ((th / PI * nbins as f64) as usize).min(nbins - 1);
                        hist[b][bin] += 1;
                    }
                }
            }
        }
        let dmax = choose_dmax(beta, 1e-4);
        let rho = rho_table(beta, dmax);
        let lam_from = |h: &[u64]| -> f64 {
            let tot: u64 = h.iter().sum();
            let mut mean = vec![0.0; dmax + 1];
            let mut second = vec![0.0; (dmax + 1) * (dmax + 1)];
            let mut chi = vec![0.0; dmax + 1];
            for (bin, &cnt) in h.iter().enumerate() {
                if cnt == 0 {
                    continue;
                }
                let w = cnt as f64 / tot as f64;
                let th = (bin as f64 + 0.5) * PI / nbins as f64;
                let c = th.cos();
                chi[1] = 1.0;
                if dmax >= 2 {
                    chi[2] = 2.0 * c;
                }
                for d in 3..=dmax {
                    chi[d] = 2.0 * c * chi[d - 1] - chi[d - 2];
                }
                for d in 1..=dmax {
                    mean[d] += w * chi[d];
                    for e in d..=dmax {
                        second[d * (dmax + 1) + e] += w * chi[d] * chi[e];
                    }
                }
            }
            for d in 1..=dmax {
                for e in 1..d {
                    second[d * (dmax + 1) + e] = second[e * (dmax + 1) + d];
                }
            }
            lambda_one(&rho, &mean, &second, dmax)
        };
        let mut all = vec![0u64; nbins];
        let mut per: Vec<f64> = vec![];
        for h in &hist {
            for (a, b) in all.iter_mut().zip(h.iter()) {
                *a += *b;
            }
            per.push(lam_from(h));
        }
        let lam_all = lam_from(&all);
        let bm = per.iter().sum::<f64>() / batches as f64;
        let se = (per.iter().map(|x| (x - bm) * (x - bm)).sum::<f64>() / ((batches - 1) * batches) as f64).sqrt();
        let (m1, q1) = square_moments(beta, dmax);
        let lam_sq = lambda_one(&rho, &m1, &q1, dmax);
        let (m2, q2) = square_moments(1.5 * beta, dmax);
        let lam_eff = lambda_one(&rho, &m2, &q2, dmax);
        println!(
            "beta={beta:7.2} dmax={dmax:3} | {:.5} | {:.5} | {lam_all:.5e} | {bm:.5e} +- {se:.1e} | {lam_sq:.5e} | {lam_eff:.5e} | {:.5}",
            beta * s1 / count as f64,
            beta * s2 / count as f64,
            2f64.powf(-1.0 / 8.0) * lam_all.powf(-0.25)
        );
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    match args.get(1).map(|s| s.as_str()) {
        Some("rank") => mode_rank(),
        Some("square") => {
            let m = args.get(2).map(|s| s.parse().unwrap()).unwrap_or(2);
            let custom: Vec<f64> = args.iter().skip(3).map(|s| s.parse().unwrap()).collect();
            mode_square(m, &custom)
        }
        Some("mc") => mode_mc(&args[2..]),
        _ => eprintln!("usage: r79r_controls rank | square m | mc L therm meas seed beta..."),
    }
}
