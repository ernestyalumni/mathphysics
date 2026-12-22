//! YM-N41F11y: numerical control of the open three-face corner row of YM-N41.
//!
//! The row H_K(g;x,.) is a vector in the Peter-Weyl basis of three SU(2)
//! factors with twice-spin at most K. All frame and chord averages use product
//! rules that are exact for the polynomials that occur, so the only error is
//! binary64 rounding. The program does not use the formulas of YM-N41C0r.
//!
//! Usage: ym_n41f11y_corner norms | direct | search | high | joint
use std::f64::consts::PI;
use std::ops::{Add, AddAssign, Mul};
use std::sync::Mutex;

const BETA: f64 = 11949.0 / 5000.0;

#[derive(Clone, Copy, Debug, PartialEq)]
struct Cx(f64, f64);
const ZERO: Cx = Cx(0.0, 0.0);
const ONE: Cx = Cx(1.0, 0.0);
impl Add for Cx {
    type Output = Cx;
    #[inline]
    fn add(self, o: Cx) -> Cx {
        Cx(self.0 + o.0, self.1 + o.1)
    }
}
impl AddAssign for Cx {
    #[inline]
    fn add_assign(&mut self, o: Cx) {
        self.0 += o.0;
        self.1 += o.1;
    }
}
impl Mul for Cx {
    type Output = Cx;
    #[inline]
    fn mul(self, o: Cx) -> Cx {
        Cx(self.0 * o.0 - self.1 * o.1, self.0 * o.1 + self.1 * o.0)
    }
}
impl Cx {
    #[inline]
    fn conj(self) -> Cx {
        Cx(self.0, -self.1)
    }
    #[inline]
    fn scale(self, s: f64) -> Cx {
        Cx(self.0 * s, self.1 * s)
    }
    fn norm2(self) -> f64 {
        self.0 * self.0 + self.1 * self.1
    }
}

type Quat = [f64; 4];
fn qmul(p: Quat, q: Quat) -> Quat {
    [
        p[0] * q[0] - p[1] * q[1] - p[2] * q[2] - p[3] * q[3],
        p[0] * q[1] + p[1] * q[0] + p[2] * q[3] - p[3] * q[2],
        p[0] * q[2] - p[1] * q[3] + p[2] * q[0] + p[3] * q[1],
        p[0] * q[3] + p[1] * q[2] - p[2] * q[1] + p[3] * q[0],
    ]
}
fn qinv(p: Quat) -> Quat {
    [p[0], -p[1], -p[2], -p[3]]
}

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9E3779B97F4A7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
        ((z ^ (z >> 31)) >> 11) as f64 / (1u64 << 53) as f64
    }
    fn normal(&mut self) -> f64 {
        (-2.0 * (1.0 - self.next()).ln()).sqrt() * (2.0 * PI * self.next()).cos()
    }
    fn quat(&mut self) -> Quat {
        normalize([self.normal(), self.normal(), self.normal(), self.normal()])
    }
}
fn normalize(q: Quat) -> Quat {
    let r = q.iter().map(|x| x * x).sum::<f64>().sqrt();
    q.map(|x| x / r)
}

fn factorial(n: i64) -> f64 {
    (1..=n).map(|k| k as f64).product()
}

/// alpha_n = I_{n+1}(beta)/I_1(beta).
fn bessel_ratios(beta: f64, count: usize) -> Vec<f64> {
    let x = beta / 2.0;
    let series = |n: usize| {
        let mut term = x.powi(n as i32) / factorial(n as i64 + 1);
        let mut sum = term;
        for k in 1..60 {
            term *= x * x / (k as f64 * (k + n + 1) as f64);
            sum += term;
        }
        sum
    };
    let s0 = series(0);
    (0..count).map(|n| series(n) / s0).collect()
}

/// D^n(q) in the orthonormal weight basis; index 0 is the highest weight.
/// The fundamental matrix is q0 - i q.sigma, a homomorphism for `qmul`.
/// (The first version used q0 + i q.sigma, which reverses products; the
/// check `direct` found it.)
fn wigner(n: usize, q: Quat) -> Vec<Cx> {
    let d = n + 1;
    let (a, b) = (Cx(q[0], -q[3]), Cx(-q[2], -q[1]));
    // Columns are images of z1^{n-k} z2^k / sqrt((n-k)! k!).
    let (u11, u12, u21, u22) = (a, b, Cx(-b.0, b.1), a.conj());
    let mut out = vec![ZERO; d * d];
    for k in 0..d {
        let mut poly = vec![ZERO; d];
        poly[0] = ONE;
        for step in 0..n {
            let (c1, c2) = if step < n - k { (u11, u21) } else { (u12, u22) };
            for j in (0..=step + 1).rev() {
                let lower = if j > 0 { poly[j - 1] * c2 } else { ZERO };
                let same = if j <= step { poly[j] * c1 } else { ZERO };
                poly[j] = same + lower;
            }
        }
        for j in 0..d {
            let w = factorial((n - j) as i64) * factorial(j as i64)
                / (factorial((n - k) as i64) * factorial(k as i64));
            out[j * d + k] = poly[j].scale(w.sqrt());
        }
    }
    out
}

fn character(n: usize, c: f64) -> f64 {
    let (mut p, mut q) = (1.0, 2.0 * c);
    for _ in 0..n {
        let r = 2.0 * c * q - p;
        p = q;
        q = r;
    }
    p
}

fn jacobi_eigen(mut a: Vec<Vec<f64>>) -> (Vec<f64>, Vec<Vec<f64>>) {
    let n = a.len();
    let mut v: Vec<Vec<f64>> = (0..n).map(|i| (0..n).map(|j| (i == j) as u8 as f64).collect()).collect();
    for _ in 0..100 {
        let off: f64 = (0..n).flat_map(|i| (0..i).map(move |j| (i, j))).map(|(i, j)| a[i][j] * a[i][j]).sum();
        if off < 1e-32 {
            break;
        }
        for p in 0..n {
            for q in p + 1..n {
                if a[p][q].abs() < 1e-300 {
                    continue;
                }
                let theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
                let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
                let t = if theta == 0.0 { 1.0 } else { t };
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for k in 0..n {
                    let (x, y) = (a[k][p], a[k][q]);
                    a[k][p] = c * x - s * y;
                    a[k][q] = s * x + c * y;
                }
                for k in 0..n {
                    let (x, y) = (a[p][k], a[q][k]);
                    a[p][k] = c * x - s * y;
                    a[q][k] = s * x + c * y;
                }
                for row in v.iter_mut() {
                    let (x, y) = (row[p], row[q]);
                    row[p] = c * x - s * y;
                    row[q] = s * x + c * y;
                }
            }
        }
    }
    ((0..n).map(|i| a[i][i]).collect(), v)
}

/// Gauss rule with m nodes for a discrete positive measure of total mass one.
fn gauss_from_discrete(points: &[(f64, f64)], m: usize) -> Vec<(f64, f64)> {
    let mut diag = vec![0.0; m];
    let mut off = vec![0.0; m];
    let mut prev = vec![0.0; points.len()];
    let mut cur = vec![1.0; points.len()];
    let mut prev_norm = 1.0;
    for k in 0..m {
        let norm: f64 = points.iter().zip(&cur).map(|(p, c)| p.1 * c * c).sum();
        diag[k] = points.iter().zip(&cur).map(|(p, c)| p.1 * p.0 * c * c).sum::<f64>() / norm;
        let ratio = if k == 0 { 0.0 } else { norm / prev_norm };
        off[k] = ratio.sqrt();
        let next: Vec<f64> = (0..points.len())
            .map(|i| (points[i].0 - diag[k]) * cur[i] - ratio * prev[i])
            .collect();
        prev = cur;
        cur = next;
        prev_norm = norm;
    }
    let mut jac = vec![vec![0.0; m]; m];
    for k in 0..m {
        jac[k][k] = diag[k];
        if k > 0 {
            jac[k][k - 1] = off[k];
            jac[k - 1][k] = off[k];
        }
    }
    let (values, vectors) = jacobi_eigen(jac);
    (0..m).map(|j| (values[j], vectors[0][j] * vectors[0][j])).collect()
}

fn legendre_rule(m: usize) -> Vec<(f64, f64)> {
    let grid = 4 * m + 40;
    // Clenshaw-Curtis type discretization through Gauss-Chebyshev of the
    // second kind is not exact for dz; use Newton iteration instead.
    let _ = grid;
    (0..m)
        .map(|i| {
            let mut x = (PI * (i as f64 + 0.75) / (m as f64 + 0.5)).cos();
            let mut dp = 1.0;
            for _ in 0..100 {
                let (mut p0, mut p1) = (1.0, x);
                for k in 2..=m {
                    let kf = k as f64;
                    let p2 = ((2.0 * kf - 1.0) * x * p1 - (kf - 1.0) * p0) / kf;
                    p0 = p1;
                    p1 = p2;
                }
                let pm = if m == 0 { 1.0 } else { p1 };
                dp = m as f64 * (x * pm - p0) / (x * x - 1.0);
                let dx = pm / dp;
                x -= dx;
                if dx.abs() < 1e-16 {
                    break;
                }
            }
            (x, 1.0 / ((1.0 - x * x) * dp * dp))
        })
        .collect()
}

/// Rule for E_{q ~ k_beta} f(q), exact when f has quaternion degree <= deg.
fn central_rule(beta: f64, deg: usize) -> Vec<(Quat, f64)> {
    let n = 80;
    let mut pts: Vec<(f64, f64)> = (1..=n)
        .map(|j| {
            let th = PI * j as f64 / (n + 1) as f64;
            (th.cos(), th.sin().powi(2) * (beta * th.cos()).exp())
        })
        .collect();
    let mass: f64 = pts.iter().map(|p| p.1).sum();
    pts.iter_mut().for_each(|p| p.1 /= mass);
    let radial = gauss_from_discrete(&pts, deg / 2 + 1);
    let polar = legendre_rule(deg / 2 + 1);
    let phases = deg + 1;
    let mut out = Vec::new();
    for &(c, wc) in &radial {
        let s = (1.0 - c * c).max(0.0).sqrt();
        for &(z, wz) in &polar {
            let rho = (1.0 - z * z).sqrt();
            for p in 0..phases {
                let phi = 2.0 * PI * (p as f64 + 0.25) / phases as f64;
                out.push(([c, s * rho * phi.cos(), s * rho * phi.sin(), s * z], wc * wz / phases as f64));
            }
        }
    }
    out
}

/// Haar rule for even functions of quaternion degree <= deg (deg even).
fn haar_even_rule(deg: usize) -> Vec<(Quat, f64)> {
    let n = deg + 2;
    let gl = legendre_rule(deg / 4 + 1);
    let mut out = Vec::new();
    for &(z, w) in &gl {
        let s = 0.5 * (1.0 + z);
        for i in 0..n / 2 {
            for j in 0..n {
                let (a, b) = (2.0 * PI * i as f64 / n as f64, 2.0 * PI * j as f64 / n as f64);
                let (r1, r2) = (s.sqrt(), (1.0 - s).sqrt());
                out.push(([r1 * a.cos(), r2 * b.sin(), r2 * b.cos(), r1 * a.sin()], w * 2.0 / (n * n) as f64));
            }
        }
    }
    out
}

fn cg(j1: i64, m1: i64, j2: i64, m2: i64, j: i64, m: i64) -> f64 {
    // All arguments are twice the physical values.
    if m1 + m2 != m || m.abs() > j || j < (j1 - j2).abs() || j > j1 + j2 || (j1 + j2 + j) % 2 != 0 {
        return 0.0;
    }
    let f = |x: i64| factorial(x / 2);
    let pre = ((j + 1) as f64 * f(j + j1 - j2) * f(j - j1 + j2) * f(j1 + j2 - j) / f(j1 + j2 + j + 2)).sqrt()
        * (f(j + m) * f(j - m) * f(j1 - m1) * f(j1 + m1) * f(j2 - m2) * f(j2 + m2)).sqrt();
    let mut sum = 0.0;
    for k in 0..=(j1 + j2 - j) / 2 {
        let kk = 2 * k;
        let args = [j1 + j2 - j - kk, j1 - m1 - kk, j2 + m2 - kk, j - j2 + m1 + kk, j - j1 - m2 + kk];
        if args.iter().any(|&a| a < 0) {
            continue;
        }
        let den: f64 = factorial(k) * args.iter().map(|&a| f(a)).product::<f64>();
        sum += if k % 2 == 0 { 1.0 } else { -1.0 } / den;
    }
    pre * sum
}

/// Sparse square matrix acting on one axis of an N^3 tensor.
#[derive(Clone)]
struct Sparse {
    rows: Vec<Vec<(usize, Cx)>>,
}
impl Sparse {
    fn apply(&self, axis: usize, input: &[Cx]) -> Vec<Cx> {
        let n = self.rows.len();
        let mut out = vec![ZERO; input.len()];
        match axis {
            0 => {
                for (i, row) in self.rows.iter().enumerate() {
                    let dst = &mut out[i * n * n..(i + 1) * n * n];
                    for &(k, c) in row {
                        for (d, s) in dst.iter_mut().zip(&input[k * n * n..(k + 1) * n * n]) {
                            *d += *s * c;
                        }
                    }
                }
            }
            1 => {
                for block in 0..n {
                    let base = block * n * n;
                    for (i, row) in self.rows.iter().enumerate() {
                        for &(k, c) in row {
                            for t in 0..n {
                                let v = input[base + k * n + t] * c;
                                out[base + i * n + t] += v;
                            }
                        }
                    }
                }
            }
            _ => {
                for base in (0..n * n * n).step_by(n) {
                    for (i, row) in self.rows.iter().enumerate() {
                        let mut acc = ZERO;
                        for &(k, c) in row {
                            acc += input[base + k] * c;
                        }
                        out[base + i] = acc;
                    }
                }
            }
        }
        out
    }
}

struct Color {
    a: usize,
    r: usize,
    m: i64,
}

struct Engine {
    k: usize,
    dim: usize,
    off: Vec<usize>,
    alpha: Vec<f64>,
    w: Vec<f64>,
    /// E_n D^a(n^-1)_{jp} D^c(n)_{sm}, and E_n D^b(n^-1)_{lq} D^c(n^-1)_{nr}.
    q2: Vec<Vec<Cx>>,
    q3: Vec<Vec<Cx>>,
    colors: Vec<Color>,
    to_color: Sparse,
    gram: Sparse,
    mean_row: Vec<f64>,
    triples: Vec<([usize; 6], Vec<(usize, f64)>)>,
    nodes: Vec<(Quat, f64)>,
    gram_defect: f64,
}

struct Moments {
    m: f64,
    z: f64,
    u: f64,
    v: f64,
    u0: f64,
    v0: f64,
}
impl Moments {
    fn array(&self) -> [f64; 6] {
        [self.m, self.z, self.u, self.v, self.u0, self.v0]
    }
}
/// (u, e0, e, w0, w, ell, S)
fn ratios(x: &[f64; 6]) -> [f64; 7] {
    let m2 = x[0] * x[0];
    let (z, u, v, u0, v0) = (x[1] / m2, x[2] / m2, x[3] / m2, x[4] / m2, x[5] / m2);
    [
        z - 1.0,
        u0 - 1.0,
        u - 1.0,
        v0 - u0 - z + 1.0,
        v - u - z + 1.0,
        0.6 * v + 0.4 * v0 - z,
        1.75 * u0 + 0.85 * v0 + 0.15 * v - z - 1.75,
    ]
}

impl Engine {
    fn new(k: usize, beta_t: f64, beta_s: f64) -> Engine {
        let alpha = bessel_ratios(beta_t, 40);
        let w: Vec<f64> = (0..=k).map(|n| (n + 1) as f64 * alpha[n] * alpha[n]).collect();
        let mut off = vec![0];
        for n in 0..=k {
            off.push(off[n] + (n + 1) * (n + 1));
        }
        let dim = off[k + 1];
        let frame = central_rule(beta_t, 2 * k);
        let tables: Vec<(Vec<Vec<Cx>>, Vec<Vec<Cx>>, f64)> = frame
            .iter()
            .map(|&(q, wt)| {
                ((0..=k).map(|n| wigner(n, q)).collect(), (0..=k).map(|n| wigner(n, qinv(q))).collect(), wt)
            })
            .collect();
        let (mut q2, mut q3) = (Vec::new(), Vec::new());
        for a in 0..=k {
            for c in 0..=k {
                let (da, dc) = (a + 1, c + 1);
                let mut t2 = vec![ZERO; da * da * dc * dc];
                let mut t3 = t2.clone();
                for (fwd, inv, wt) in &tables {
                    for jp in 0..da * da {
                        for sm in 0..dc * dc {
                            t2[jp * dc * dc + sm] += (inv[a][jp] * fwd[c][sm]).scale(*wt);
                            t3[jp * dc * dc + sm] += (inv[a][jp] * inv[c][sm]).scale(*wt);
                        }
                    }
                }
                q2.push(t2);
                q3.push(t3);
            }
        }
        // Color basis: f_{aRM} = sum_ij CG(-m_i, m_j | R M) (-1)^{a/2-m_i} e_ij.
        let mut colors = Vec::new();
        for r in 0..=k {
            for a in r..=k {
                for m in -(r as i64)..=r as i64 {
                    colors.push(Color { a, r, m });
                }
            }
        }
        assert_eq!(colors.len(), dim);
        let mut rows = Vec::new();
        for col in &colors {
            let (a, d) = (col.a as i64, col.a + 1);
            let mut row = Vec::new();
            for i in 0..d {
                for j in 0..d {
                    let (mi, mj) = (a - 2 * i as i64, a - 2 * j as i64);
                    let c = cg(a, -mi, a, mj, 2 * col.r as i64, 2 * col.m);
                    if c != 0.0 {
                        let sign = if i % 2 == 0 { 1.0 } else { -1.0 };
                        row.push((off[col.a] + i * d + j, Cx(c * sign, 0.0)));
                    }
                }
            }
            rows.push(row);
        }
        let to_color = Sparse { rows };
        // Magnetic Gram in the color basis by quadrature.
        let mut g = vec![ZERO; dim * dim];
        for (y, wt) in central_rule(beta_s, 2 * k) {
            let mut e = vec![ZERO; dim];
            for n in 0..=k {
                let s = ((n + 1) as f64).sqrt();
                for (t, v) in wigner(n, y).iter().enumerate() {
                    e[off[n] + t] = v.scale(s);
                }
            }
            let f: Vec<Cx> = to_color
                .rows
                .iter()
                .map(|row| row.iter().fold(ZERO, |acc, &(i, c)| acc + e[i] * c))
                .collect();
            for i in 0..dim {
                for j in 0..dim {
                    g[i * dim + j] += (f[i].conj() * f[j]).scale(wt);
                }
            }
        }
        let mut defect: f64 = 0.0;
        let mut rows = Vec::new();
        for (i, ci) in colors.iter().enumerate() {
            let mut row = Vec::new();
            for (j, cj) in colors.iter().enumerate() {
                if ci.r == cj.r && ci.m == cj.m {
                    row.push((j, g[i * dim + j]));
                } else {
                    defect = defect.max(g[i * dim + j].norm2().sqrt());
                }
            }
            rows.push(row);
        }
        let gram = Sparse { rows };
        let mean_row = (0..=k).map(|a| gram.rows[0].iter().find(|e| e.0 == a).unwrap().1 .0).collect();
        // Singlets of three color spins.
        let mut triples = Vec::new();
        let idx = |a: usize, r: usize, m: i64| colors.iter().position(|c| c.a == a && c.r == r && c.m == m).unwrap();
        for r1 in 0..=k {
            for r2 in 0..=k {
                for r3 in 0..=k {
                    if r3 + r1 < r2 || r3 + r2 < r1 || r1 + r2 < r3 {
                        continue;
                    }
                    for a in r1..=k {
                        for b in r2..=k {
                            for c in r3..=k {
                                let mut terms = Vec::new();
                                for m1 in -(r1 as i64)..=r1 as i64 {
                                    for m2 in -(r2 as i64)..=r2 as i64 {
                                        let m3 = -m1 - m2;
                                        if m3.unsigned_abs() as usize > r3 {
                                            continue;
                                        }
                                        let s = if (r3 as i64 - m3) % 2 == 0 { 1.0 } else { -1.0 };
                                        let v = s
                                            * cg(2 * r1 as i64, 2 * m1, 2 * r2 as i64, 2 * m2, 2 * r3 as i64, -2 * m3)
                                            / ((2 * r3 + 1) as f64).sqrt();
                                        if v != 0.0 {
                                            let i = (idx(a, r1, m1) * dim + idx(b, r2, m2)) * dim + idx(c, r3, m3);
                                            terms.push((i, v));
                                        }
                                    }
                                }
                                triples.push(([r1, r2, r3, a, b, c], terms));
                            }
                        }
                    }
                }
            }
        }
        let nodes = central_rule(beta_t, 4 * k);
        Engine { k, dim, off, alpha, w, q2, q3, colors, to_color, gram, mean_row, triples, nodes, gram_defect: defect }
    }

    /// Coefficients of H(1;x,.) on sqrt(d) D_ij of the three inverse chords.
    fn base(&self, x: &[Quat; 3]) -> Vec<Cx> {
        let (k, n) = (self.k, self.dim);
        let mut out = vec![ZERO; n * n * n];
        for a in 0..=k {
            let (da, xa) = (a + 1, wigner(a, x[0]));
            for b in 0..=k {
                let (db, xb) = (b + 1, wigner(b, x[1]));
                for c in 0..=k {
                    let (dc, xc) = (c + 1, wigner(c, x[2]));
                    let amp = self.w[a] * self.w[b] * self.w[c] / ((da * db * dc) as f64).sqrt();
                    let q2 = &self.q2[a * (k + 1) + c];
                    let q3 = &self.q3[b * (k + 1) + c];
                    // X[j,i,s,m] and Y[l,k,n,s]
                    let mut xx = vec![ZERO; da * da * dc * dc];
                    for j in 0..da {
                        for i in 0..da {
                            for p in 0..da {
                                for sm in 0..dc * dc {
                                    xx[(j * da + i) * dc * dc + sm] += q2[(j * da + p) * dc * dc + sm] * xa[p * da + i];
                                }
                            }
                        }
                    }
                    let mut yy = vec![ZERO; db * db * dc * dc];
                    for l in 0..db {
                        for kk in 0..db {
                            for q in 0..db {
                                for nn in 0..dc {
                                    for r in 0..dc {
                                        let z = q3[(l * db + q) * dc * dc + nn * dc + r] * xb[q * db + kk];
                                        for s in 0..dc {
                                            yy[(l * db + kk) * dc * dc + nn * dc + s] += z * xc[r * dc + s];
                                        }
                                    }
                                }
                            }
                        }
                    }
                    for i in 0..da {
                        for j in 0..da {
                            for kk in 0..db {
                                for l in 0..db {
                                    for m in 0..dc {
                                        for nn in 0..dc {
                                            let mut acc = ZERO;
                                            for s in 0..dc {
                                                acc += xx[(j * da + i) * dc * dc + s * dc + m]
                                                    * yy[(l * db + kk) * dc * dc + nn * dc + s];
                                            }
                                            let t = ((self.off[a] + i * da + j) * n + self.off[b] + kk * db + l) * n
                                                + self.off[c]
                                                + m * dc
                                                + nn;
                                            out[t] = acc.scale(amp);
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        out
    }

    /// Matrix of P -> P D(h) on the coefficient index i of D_ij (P_ji).
    fn right(&self, h: Quat) -> Sparse {
        let mut rows = Vec::new();
        for a in 0..=self.k {
            let d = a + 1;
            let t = wigner(a, h);
            for i in 0..d {
                for j in 0..d {
                    rows.push((0..d).map(|p| (self.off[a] + p * d + j, t[p * d + i])).collect());
                }
            }
        }
        Sparse { rows }
    }
    /// Matrix of P -> D(h) P.
    fn left(&self, h: Quat) -> Sparse {
        let mut rows = Vec::new();
        for a in 0..=self.k {
            let d = a + 1;
            let t = wigner(a, h);
            for i in 0..d {
                for j in 0..d {
                    rows.push((0..d).map(|p| (self.off[a] + i * d + p, t[j * d + p])).collect());
                }
            }
        }
        Sparse { rows }
    }
    fn color(&self, v: &[Cx]) -> Vec<Cx> {
        let t = self.to_color.apply(0, v);
        self.to_color.apply(2, &self.to_color.apply(1, &t))
    }
    fn mag(&self, v: &[Cx]) -> Vec<Cx> {
        let t = self.gram.apply(0, v);
        self.gram.apply(2, &self.gram.apply(1, &t))
    }
    fn mean(&self, h: &[Cx]) -> f64 {
        let (n, r) = (self.dim, &self.mean_row);
        let mut s = 0.0;
        for a in 0..=self.k {
            for b in 0..=self.k {
                for c in 0..=self.k {
                    s += r[a] * r[b] * r[c] * h[(a * n + b) * n + c].0;
                }
            }
        }
        s
    }
    fn singlets(&self, h: &[Cx]) -> Vec<Cx> {
        self.triples
            .iter()
            .map(|(_, t)| t.iter().fold(ZERO, |acc, &(i, c)| acc + h[i].scale(c)))
            .collect()
    }
    fn singlet_norm(&self, s: &[Cx]) -> f64 {
        let (k, mut start, mut total) = (self.k, 0, 0.0);
        let g = |r: usize, a: usize, a2: usize| {
            let i = self.colors.iter().position(|c| c.r == r && c.a == a).unwrap();
            let j = self.colors.iter().position(|c| c.r == r && c.a == a2).unwrap();
            self.gram.rows[i].iter().find(|e| e.0 == j).unwrap().1 .0
        };
        while start < s.len() {
            let [r1, r2, r3, ..] = self.triples[start].0;
            let len = (k + 1 - r1) * (k + 1 - r2) * (k + 1 - r3);
            for i in start..start + len {
                for j in start..start + len {
                    let (x, y) = (&self.triples[i].0, &self.triples[j].0);
                    total += (s[i].conj() * s[j]).0 * g(r1, x[3], y[3]) * g(r2, x[4], y[4]) * g(r3, x[5], y[5]);
                }
            }
            start += len;
        }
        total
    }
    /// Frame-reduced rows, a common conjugation of Y being removed.
    fn reduced_rows(&self, x: &[Quat; 3]) -> Vec<Vec<Cx>> {
        let base = self.to_color.apply(2, &self.base(x));
        self.nodes
            .iter()
            .map(|&(g, _)| {
                let s = self.right(qinv(g));
                let t = s.apply(1, &s.apply(0, &base));
                self.to_color.apply(1, &self.to_color.apply(0, &t))
            })
            .collect()
    }
    fn full_row(&self, base: &[Cx], g: Quat) -> Vec<Cx> {
        let (l, r) = (self.left(qinv(g)), self.right(g));
        let t = l.apply(1, &l.apply(0, base));
        r.apply(2, &l.apply(2, &t))
    }
    fn moments(&self, x: &[Quat; 3]) -> Moments {
        let base = self.base(x);
        let half = self.to_color.apply(2, &base);
        let mut out = Moments { m: 0.0, z: 0.0, u: 0.0, v: 0.0, u0: 0.0, v0: 0.0 };
        let mut average = vec![ZERO; base.len()];
        let mut singlet = vec![ZERO; self.triples.len()];
        for &(g, wt) in &self.nodes {
            let s = self.right(qinv(g));
            let t = s.apply(1, &s.apply(0, &half));
            let h = self.to_color.apply(1, &self.to_color.apply(0, &t));
            let m = self.mean(&h);
            out.m += wt * m;
            out.z += wt * m * m;
            out.v += wt * h.iter().zip(&self.mag(&h)).map(|(a, b)| (a.conj() * *b).0).sum::<f64>();
            let sing = self.singlets(&h);
            out.v0 += wt * self.singlet_norm(&sing);
            singlet.iter_mut().zip(&sing).for_each(|(a, b)| *a += b.scale(wt));
            let full = self.full_row(&base, g);
            average.iter_mut().zip(&full).for_each(|(a, b)| *a += b.scale(wt));
        }
        let avg = self.color(&average);
        out.u = avg.iter().zip(&self.mag(&avg)).map(|(a, b)| (a.conj() * *b).0).sum();
        out.u0 = self.singlet_norm(&singlet);
        out
    }
    /// Direct evaluation of the row from its definition by a sum over frames.
    fn direct_row(&self, frames: &[(Quat, f64)], x: &[Quat; 3], g: Quat, y: &[Quat; 3]) -> f64 {
        let p = |q: Quat| (0..=self.k).map(|n| self.w[n] * character(n, q[0])).sum::<f64>();
        let mut total = 0.0;
        for &(n2, w2) in frames {
            let g2 = qmul(n2, g);
            let p12 = p(qmul(qmul(x[0], qinv(y[0])), qinv(g2)));
            let left = qmul(qmul(x[2], g2), qinv(y[2]));
            let mut inner = 0.0;
            for &(n3, w3) in frames {
                let g3 = qinv(qmul(n3, g));
                inner += w3 * p(qmul(qmul(x[1], qinv(y[1])), g3)) * p(qmul(left, g3));
            }
            total += w2 * p12 * inner;
        }
        total
    }
}

fn fixed_points() -> Vec<(&'static str, [Quat; 3])> {
    let e = [1.0, 0.0, 0.0, 0.0];
    let me = [-1.0, 0.0, 0.0, 0.0];
    let (i, j, k) = ([0.0, 1.0, 0.0, 0.0], [0.0, 0.0, 1.0, 0.0], [0.0, 0.0, 0.0, 1.0]);
    vec![
        ("flat", [e, e, e]),
        ("rim12 = -1", [me, e, e]),
        ("rim23 = -1", [e, e, me]),
        ("rims 12,13 = -1", [me, me, e]),
        ("all -1", [me, me, me]),
        ("i,j,k", [i, j, k]),
        ("i,j,-k", [i, j, [0.0, 0.0, 0.0, -1.0]]),
        ("rational", [[0.2, 0.4, 0.4, 0.8], [0.4, 0.2, -0.8, 0.4], [0.4, -0.8, 0.4, 0.2]]),
    ]
}

fn run_norms() {
    // T1: C0r (1) and (2) for all labels up to 4.
    let k = 4;
    let e = Engine::new(k, BETA, BETA);
    let mut rng = Rng(11);
    let mut worst: f64 = 0.0;
    let n = e.dim;
    for _ in 0..2 {
        let x = [rng.quat(), rng.quat(), rng.quat()];
        let base = e.full_row(&e.base(&x), rng.quat());
        for a in 0..=k {
            for b in 0..=k {
                for c in 0..=k {
                    let mut norm = 0.0;
                    for i in e.off[a]..e.off[a + 1] {
                        for j in e.off[b]..e.off[b + 1] {
                            for l in e.off[c]..e.off[c + 1] {
                                norm += base[(i * n + j) * n + l].norm2();
                            }
                        }
                    }
                    let r = |p: usize, q: usize| {
                        (p.abs_diff(q)..=p + q).step_by(2).map(|j| (j + 1) as f64 * e.alpha[j].powi(2)).sum::<f64>()
                            / ((p + 1) * (q + 1)) as f64
                    };
                    let f = (e.w[a] * e.w[b] * e.w[c]).powi(2) * r(a, c) * r(b, c);
                    worst = worst.max((norm / f - 1.0).abs());
                }
            }
        }
    }
    println!("T1 (1): largest relative error over 2 x 125 label sectors {worst:.3e}");
    // Singular values of the magnetic Gram blocks; e_ij orthonormal in Haar.
    let mut worst: f64 = 0.0;
    for p in 0..=k {
        for q in 0..=k {
            let ip: Vec<usize> = (0..n).filter(|&i| e.colors[i].a == p).collect();
            let iq: Vec<usize> = (0..n).filter(|&i| e.colors[i].a == q).collect();
            let block: Vec<Vec<f64>> = ip
                .iter()
                .map(|&i| iq.iter().map(|&j| e.gram.rows[i].iter().find(|t| t.0 == j).map_or(0.0, |t| t.1 .0)).collect())
                .collect();
            let ata: Vec<Vec<f64>> = (0..iq.len())
                .map(|i| (0..iq.len()).map(|j| block.iter().map(|r| r[i] * r[j]).sum()).collect())
                .collect();
            let top = jacobi_eigen(ata).0.into_iter().fold(0.0, f64::max).sqrt();
            let g: f64 = (p.abs_diff(q)..=p + q).step_by(2).map(|r| (r + 1) as f64 * e.alpha[r]).sum();
            worst = worst.max((top / g - 1.0).abs());
        }
    }
    println!("T1 (2): largest relative error of the 25 operator norms {worst:.3e}; color blocks off-diagonal {:.3e}", e.gram_defect);
}

fn run_direct() {
    // T2: definition of the row against the coefficient engine, K = 1.
    let e = Engine::new(1, BETA, BETA);
    let frames = central_rule(BETA, 2);
    let ys = central_rule(BETA, 2);
    let gs = central_rule(BETA, 4);
    let rs = haar_even_rule(6);
    let mut rng = Rng(23);
    let x = [rng.quat(), rng.quat(), rng.quat()];
    let mut direct = [0.0; 6];
    let mut mg = vec![0.0; gs.len()];
    for &(y1, w1) in &ys {
        for &(y2, w2) in &ys {
            for &(y3, w3) in &ys {
                let wy = w1 * w2 * w3;
                let (mut avg, mut avg0) = (0.0, 0.0);
                for (gi, &(g, wg)) in gs.iter().enumerate() {
                    let h = e.direct_row(&frames, &x, g, &[y1, y2, y3]);
                    mg[gi] += wy * h;
                    avg += wg * h;
                    direct[3] += wy * wg * h * h;
                    let mut h0 = 0.0;
                    for &(r, wr) in &rs {
                        let c = |q: Quat| qmul(qmul(r, q), qinv(r));
                        h0 += wr * e.direct_row(&frames, &x, g, &[c(y1), c(y2), c(y3)]);
                    }
                    avg0 += wg * h0;
                    direct[5] += wy * wg * h0 * h0;
                }
                direct[2] += wy * avg * avg;
                direct[4] += wy * avg0 * avg0;
            }
        }
    }
    for (gi, &(_, wg)) in gs.iter().enumerate() {
        direct[0] += wg * mg[gi];
        direct[1] += wg * mg[gi] * mg[gi];
    }
    let engine = e.moments(&x).array();
    for (n, name) in ["M", "Z", "U", "V", "U0", "V0"].iter().enumerate() {
        println!("T2 {name:>2}: direct {:.14}  engine {:.14}  difference {:.2e}", direct[n], engine[n], direct[n] - engine[n]);
    }
}

fn monomials(cap: usize) -> Vec<[usize; 7]> {
    let mut out = Vec::new();
    let r = || 0..=cap;
    for a in r() {
        for b in r() {
            for c in r() {
                for p in r() {
                    for q in r() {
                        for s in r() {
                            for w in 0..2 {
                                if a + p + q + w <= cap && b + p + s + w <= cap && c + q + s + w <= cap {
                                    out.push([a, b, c, p, q, s, w]);
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    out
}
fn invariants(x: &[Quat; 3]) -> [f64; 7] {
    let d = |p: &Quat, q: &Quat| p[1] * q[1] + p[2] * q[2] + p[3] * q[3];
    let (a, b, c) = (&x[0], &x[1], &x[2]);
    let det = a[1] * (b[2] * c[3] - b[3] * c[2]) + a[2] * (b[3] * c[1] - b[1] * c[3]) + a[3] * (b[1] * c[2] - b[2] * c[1]);
    [a[0], b[0], c[0], d(a, b), d(a, c), d(b, c), det]
}
fn design_row(keys: &[[usize; 7]], x: &[Quat; 3]) -> Vec<f64> {
    let v = invariants(x);
    let mut pw = [[1.0; 5]; 7];
    for i in 0..7 {
        for e in 1..5 {
            pw[i][e] = pw[i][e - 1] * v[i];
        }
    }
    keys.iter().map(|k| (0..7).map(|i| pw[i][k[i]]).product()).collect()
}

/// Householder least squares; `a` is column-major, several right-hand sides.
fn least_squares(a: &mut [Vec<f64>], rhs: &mut [Vec<f64>]) -> Vec<Vec<f64>> {
    let n = a.len();
    let mut diag = vec![0.0; n];
    for k in 0..n {
        let (head, tail) = a.split_at_mut(k + 1);
        let v = &mut head[k];
        let norm = v[k..].iter().map(|t| t * t).sum::<f64>().sqrt();
        let s = if v[k] > 0.0 { -norm } else { norm };
        diag[k] = s;
        v[k] -= s;
        let vv: f64 = v[k..].iter().map(|t| t * t).sum();
        for col in tail.iter_mut().chain(rhs.iter_mut()) {
            let dot: f64 = v[k..].iter().zip(&col[k..]).map(|(p, q)| p * q).sum();
            let f = 2.0 * dot / vv;
            col[k..].iter_mut().zip(&v[k..]).for_each(|(c, t)| *c -= f * t);
        }
    }
    rhs.iter()
        .map(|b| {
            let mut x = vec![0.0; n];
            for i in (0..n).rev() {
                let s: f64 = (i + 1..n).map(|j| a[j][i] * x[j]).sum();
                x[i] = (b[i] - s) / diag[i];
            }
            x
        })
        .collect()
}

fn parallel<T: Send, F: Fn(usize) -> T + Sync>(count: usize, f: F) -> Vec<T> {
    let next = Mutex::new(0usize);
    let out = Mutex::new((0..count).map(|_| None).collect::<Vec<Option<T>>>());
    std::thread::scope(|s| {
        for _ in 0..2 {
            s.spawn(|| loop {
                let i = {
                    let mut g = next.lock().unwrap();
                    if *g >= count {
                        return;
                    }
                    *g += 1;
                    *g - 1
                };
                let v = f(i);
                out.lock().unwrap()[i] = Some(v);
            });
        }
    });
    out.into_inner().unwrap().into_iter().map(|v| v.unwrap()).collect()
}

fn show(q: &[Quat; 3]) -> String {
    let f = |p: &Quat| format!("({:.6},{:.6},{:.6},{:.6})", p[0], p[1], p[2], p[3]);
    format!("{} {} {}", f(&q[0]), f(&q[1]), f(&q[2]))
}
const NAMES: [&str; 7] = ["u", "e0", "e", "w0", "w", "ell", "S"];

fn run_search() {
    let e = Engine::new(2, BETA, BETA);
    let keys = monomials(4);
    let (fit, held) = (1700, 40);
    let mut rng = Rng(5);
    let xs: Vec<[Quat; 3]> = (0..fit + held).map(|_| [rng.quat(), rng.quat(), rng.quat()]).collect();
    let values = parallel(xs.len(), |i| e.moments(&xs[i]).array());
    let rows: Vec<Vec<f64>> = xs[..fit].iter().map(|x| design_row(&keys, x)).collect();
    let mut a: Vec<Vec<f64>> = (0..keys.len()).map(|j| rows.iter().map(|r| r[j]).collect()).collect();
    let mut rhs: Vec<Vec<f64>> = (0..6).map(|m| values[..fit].iter().map(|v| v[m]).collect()).collect();
    let coef = least_squares(&mut a, &mut rhs);
    let eval = |x: &[Quat; 3]| -> [f64; 6] {
        let r = design_row(&keys, x);
        std::array::from_fn(|m| r.iter().zip(&coef[m]).map(|(p, q)| p * q).sum())
    };
    let mut worst: f64 = 0.0;
    for i in fit..fit + held {
        let v = eval(&xs[i]);
        (0..6).for_each(|m| worst = worst.max((v[m] - values[i][m]).abs()));
    }
    println!("T3: {} invariant monomials, {fit} fit points, largest error at {held} held-out points {worst:.3e}", keys.len());
    // Largest value of each ratio, and smallest M (index 7).
    let score = |x: &[Quat; 3], t: usize| {
        let v = eval(x);
        if t == 7 { -v[0] } else { ratios(&v)[t] }
    };
    for t in 0..8 {
        let mut starts: Vec<(f64, [Quat; 3])> = (0..20000)
            .map(|_| {
                let x = [rng.quat(), rng.quat(), rng.quat()];
                (score(&x, t), x)
            })
            .collect();
        starts.extend(fixed_points().iter().map(|p| (score(&p.1, t), p.1)));
        starts.sort_by(|p, q| q.0.total_cmp(&p.0));
        let seeds: Vec<u64> = (0..60).map(|i| 1000 + i).collect();
        let mut best = parallel(60, |i| {
            let (mut val, mut x) = starts[i];
            let mut r = Rng(seeds[i]);
            let mut step = 0.3;
            for it in 0..6000 {
                let y = x.map(|q| normalize(q.map(|c| c + step * r.normal())));
                let v = score(&y, t);
                if v > val {
                    val = v;
                    x = y;
                    step *= 1.5;
                } else {
                    step *= 0.93;
                }
                if step < 1e-8 {
                    step = if it % 7 == 0 { 0.2 } else { 1e-3 };
                }
            }
            (val, x)
        });
        best.sort_by(|p, q| q.0.total_cmp(&p.0));
        let x = best[0].1;
        let d = e.moments(&x).array();
        let direct = if t == 7 { d[0] } else { ratios(&d)[t] };
        let name = if t == 7 { "min M" } else { NAMES[t] };
        println!(
            "T3 K=2 {name:>5}: fit {:.9} direct {:.9}; runs within 1e-6 of the best {}; ancestor {}",
            if t == 7 { -best[0].0 } else { best[0].0 },
            direct,
            best.iter().filter(|b| best[0].0 - b.0 < 1e-6).count(),
            show(&x)
        );
    }
}

fn run_high(args: &[String]) {
    // T4: moments at K = 1..4 at fixed points or at an ancestor given on the command line.
    let mut pts: Vec<(String, [Quat; 3])> = fixed_points().into_iter().map(|p| (p.0.to_string(), p.1)).collect();
    if args.len() >= 12 {
        let v: Vec<f64> = args[..12].iter().map(|s| s.parse().unwrap()).collect();
        let q = |i: usize| normalize([v[4 * i], v[4 * i + 1], v[4 * i + 2], v[4 * i + 3]]);
        pts = vec![("given".into(), [q(0), q(1), q(2)])];
    }
    let top = if args.len() >= 12 { 4 } else { 3 };
    for k in 1..=top {
        let e = Engine::new(k, BETA, BETA);
        let out = parallel(pts.len(), |i| e.moments(&pts[i].1).array());
        for (p, v) in pts.iter().zip(&out) {
            let r = ratios(v);
            print!("T4 K={k} {:>16} M {:.9}", p.0, v[0]);
            (0..7).for_each(|t| print!(" {} {:.7}", NAMES[t], r[t]));
            println!();
        }
    }
    // L2 distance of rows, K = 2 against K = 4, at random ancestors and frames.
    let (lo, hi) = (Engine::new(2, BETA, BETA), Engine::new(4, BETA, BETA));
    let mut rng = Rng(77);
    let (mut worst, mut mean): (f64, f64) = (0.0, 0.0);
    let mut cases: Vec<([Quat; 3], Quat)> = fixed_points().iter().map(|p| (p.1, [1.0, 0.0, 0.0, 0.0])).collect();
    cases.extend((0..12).map(|_| ([rng.quat(), rng.quat(), rng.quat()], rng.quat())));
    for (x, g) in cases {
        let mut h = hi.full_row(&hi.base(&x), g);
        let l = lo.full_row(&lo.base(&x), g);
        let (n, m) = (hi.dim, lo.dim);
        for i in 0..m {
            for j in 0..m {
                for t in 0..m {
                    h[(i * n + j) * n + t] += l[(i * m + j) * m + t].scale(-1.0);
                }
            }
        }
        let c = hi.color(&h);
        worst = worst.max(c.iter().zip(&hi.mag(&c)).map(|(a, b)| (a.conj() * *b).0).sum::<f64>().sqrt());
        mean = mean.max(hi.mean(&c).abs());
    }
    println!("T4: largest row distance K=2 to K=4 {worst:.6e} (C0s h .002078); largest mean difference {mean:.6e} (C0s m .000424)");
}

/// Orthonormal basis of the frame-dependent rows and their coefficients.
fn compress(rows: &[Vec<Cx>]) -> (Vec<Vec<Cx>>, Vec<Vec<Cx>>) {
    let mut basis: Vec<Vec<Cx>> = Vec::new();
    let dot = |a: &[Cx], b: &[Cx]| a.iter().zip(b).fold(ZERO, |s, (p, q)| s + p.conj() * *q);
    for row in rows {
        let mut v = row.clone();
        for _ in 0..2 {
            for b in &basis {
                let c = dot(b, &v);
                v.iter_mut().zip(b).for_each(|(p, q)| *p += (*q * c).scale(-1.0));
            }
        }
        let n = dot(&v, &v).0.sqrt();
        if n > 1e-11 {
            basis.push(v.iter().map(|p| p.scale(1.0 / n)).collect());
        }
    }
    let coef = rows.iter().map(|r| basis.iter().map(|b| dot(b, r)).collect()).collect();
    (basis, coef)
}

struct JointCorner {
    basis: Vec<Vec<Cx>>,
    weighted: Vec<Vec<Cx>>,
    coef: Vec<Vec<Cx>>,
    means: Vec<f64>,
    ratio: [f64; 7],
}
fn joint_corner(e: &Engine, x: &[Quat; 3]) -> JointCorner {
    let rows = e.reduced_rows(x);
    let means = rows.iter().map(|r| e.mean(r)).collect();
    let (basis, coef) = compress(&rows);
    let weighted = basis.iter().map(|b| e.mag(b)).collect();
    JointCorner { basis, weighted, coef, means, ratio: ratios(&e.moments(x).array()) }
}
fn rotation(e: &Engine, r: Quat) -> Sparse {
    let mats: Vec<Vec<Cx>> = (0..=e.k).map(|s| wigner(2 * s, r)).collect();
    let rows = e
        .colors
        .iter()
        .map(|c| {
            let d = 2 * c.r + 1;
            e.colors
                .iter()
                .enumerate()
                .filter(|(_, o)| o.a == c.a && o.r == c.r)
                .map(|(j, o)| (j, mats[c.r][(c.r as i64 - c.m) as usize * d + (c.r as i64 - o.m) as usize]))
                .collect()
        })
        .collect();
    Sparse { rows }
}
/// Exact joined ratio e_join and the projected and unprojected values.
fn joint_ratio(e: &Engine, a: &JointCorner, b: &JointCorner, rs: &[(Quat, f64)]) -> (f64, f64) {
    let (na, nb) = (a.basis.len(), b.basis.len());
    let mut n = vec![ZERO; na * nb];
    let mut mu = 0.0;
    for (q, &(_, w)) in e.nodes.iter().enumerate() {
        mu += w * a.means[q] * b.means[q];
        for i in 0..na {
            for j in 0..nb {
                n[i * nb + j] += (a.coef[q][i] * b.coef[q][j]).scale(w);
            }
        }
    }
    let form = |r: Quat| -> Cx {
        let rot = rotation(e, r);
        let table = |c: &JointCorner| -> Vec<Cx> {
            let turned: Vec<Vec<Cx>> =
                c.basis.iter().map(|v| rot.apply(2, &rot.apply(1, &rot.apply(0, v)))).collect();
            let mut t = Vec::with_capacity(turned.len() * turned.len());
            for g in &c.weighted {
                for v in &turned {
                    t.push(g.iter().zip(v).fold(ZERO, |s, (p, q)| s + p.conj() * *q));
                }
            }
            t
        };
        let (ta, tb) = (table(a), table(b));
        // sum conj(N_ij) TA_ii' N_i'j' TB_jj'
        let mut acc = ZERO;
        for i in 0..na {
            let mut row = vec![ZERO; nb];
            for i2 in 0..na {
                for j2 in 0..nb {
                    row[j2] += ta[i * na + i2] * n[i2 * nb + j2];
                }
            }
            for j in 0..nb {
                let mut s = ZERO;
                for j2 in 0..nb {
                    s += row[j2] * tb[j * nb + j2];
                }
                acc += n[i * nb + j].conj() * s;
            }
        }
        acc
    };
    let total: f64 = parallel(rs.len(), |i| form(rs[i].0).0 * rs[i].1).iter().sum();
    let open = form([1.0, 0.0, 0.0, 0.0]).0;
    (total / (mu * mu) - 1.0, open / (mu * mu) - 1.0)
}
fn bound16(a: &[f64; 7], b: &[f64; 7]) -> f64 {
    let p = |x: f64| x.max(0.0);
    let ax = (p(a[1]).sqrt() + p(b[0] * a[3]).sqrt()).powi(2);
    let bx = (p(b[1]).sqrt() + p(a[0] * b[3]).sqrt()).powi(2);
    let bb = p(a[1] * b[1] + (a[2] - a[1]) * (b[2] - b[1]) / 3.0).sqrt();
    let jj = p(a[3] * b[3] + (a[4] - a[3]) * (b[4] - b[3]) / 3.0).sqrt();
    (ax + bx + (bb + jj).powi(2)) / (1.0 - p(a[0] * b[0]).sqrt()).powi(2)
}
fn run_joint(args: &[String]) {
    let k: usize = args.first().map_or(1, |s| s.parse().unwrap());
    let pairs: usize = args.get(1).map_or(40, |s| s.parse().unwrap());
    let rs = haar_even_rule(12 * k);
    for (bt, bs) in [(BETA, BETA), (BETA, 0.0)] {
        let e = Engine::new(k, bt, bs);
        let mut rng = Rng(909);
        let mut xs: Vec<(String, [Quat; 3])> = fixed_points().into_iter().map(|p| (p.0.into(), p.1)).collect();
        (0..6).for_each(|i| xs.push((format!("random {i}"), [rng.quat(), rng.quat(), rng.quat()])));
        if k > 1 {
            xs.truncate(3);
        }
        let corners: Vec<JointCorner> = xs.iter().map(|x| joint_corner(&e, &x.1)).collect();
        let (mut worst, mut count, mut top) = (f64::NEG_INFINITY, 0, (0.0, String::new()));
        'all: for i in 0..xs.len() {
            for j in i..xs.len() {
                if count == pairs {
                    break 'all;
                }
                let (value, open) = joint_ratio(&e, &corners[i], &corners[j], &rs);
                let (ra, rb) = (&corners[i].ratio, &corners[j].ratio);
                let bound = bound16(ra, rb);
                let u = ra[0].max(rb[0]);
                let ell = ra[5].max(rb[5]);
                let s = |r: &[f64; 7]| 2.0 * (1.25 * r[1] + 5.0 * u * r[3]) + ell * r[5];
                let linear = (s(ra) + s(rb)) / (2.0 * (1.0 - u).powi(2));
                if count < 6 || i == j {
                    println!(
                        "T5 K={k} bs={bs:.4} [{}] x [{}]: e_join {value:.7} without projection {open:.7} bound (16) {bound:.7} linear {linear:.7}",
                        xs[i].0, xs[j].0
                    );
                }
                worst = f64::max(worst, value / bound).max(bound / linear);
                if value > top.0 {
                    top = (value, format!("{} x {}", xs[i].0, xs[j].0));
                }
                count += 1;
            }
        }
        println!("T5 K={k} bs={bs:.4}: {count} pairs, largest of e_join/(16) and (16)/linear {worst:.6}; largest e_join {:.7} at {}", top.0, top.1);
    }
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    match args.first().map(String::as_str) {
        Some("norms") => run_norms(),
        Some("direct") => run_direct(),
        Some("search") => run_search(),
        Some("high") => run_high(&args[1..]),
        Some("joint") => run_joint(&args[1..]),
        _ => eprintln!("norms | direct | search | high [12 numbers] | joint [K] [pairs]"),
    }
}
