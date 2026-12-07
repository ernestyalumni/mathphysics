//! Independent controls for the YM-R80a notes on the two-square strip and the open cube (review YM-R80ar).
//!
//! 1. Open box complexes built from scratch: d(d) = 0 and H_1 = 0 (algebraic-topology crate).
//! 2. The full Gaussian Hessian of the gauge-fixed Wilson action on (open box) x (periodic time), with chord and
//!    pinned temporal variables and a final color rotation, against the closed twisted-oscillator determinant.
//!    Exact identities, checked modulo three primes near 10^18.
//! 3. The spectrum of the curl Gram matrix B^T B by Jacobi rotations (f64), against the tensor-mode formula.
//! 4. Color-singlet counting by Weyl integration over SU(2) and the resulting Gaussian H_m (f64).
//!
//! Computed evidence is not a proof.

use algebraic_topology::complex::ChainComplex;
use std::collections::VecDeque;
use std::f64::consts::PI;

// ---------------------------------------------------------------- modular arithmetic

fn mul_mod(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % p as u128) as u64
}

fn pow_mod(mut b: u64, mut e: u64, p: u64) -> u64 {
    let mut r = 1 % p;
    b %= p;
    while e > 0 {
        if e & 1 == 1 {
            r = mul_mod(r, b, p);
        }
        b = mul_mod(b, b, p);
        e >>= 1;
    }
    r
}

fn inv_mod(a: u64, p: u64) -> u64 {
    assert!(a % p != 0, "division by zero modulo p");
    pow_mod(a, p - 2, p)
}

fn signed_mod(x: i64, p: u64) -> u64 {
    x.rem_euclid(p as i64) as u64
}

fn rational_mod(num: i64, den: i64, p: u64) -> u64 {
    mul_mod(signed_mod(num, p), inv_mod(signed_mod(den, p), p), p)
}

/// Deterministic Miller-Rabin for 64-bit integers.
fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    let bases = [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    for &b in &bases {
        if n % b == 0 {
            return n == b;
        }
    }
    let (mut d, mut s) = (n - 1, 0);
    while d % 2 == 0 {
        d /= 2;
        s += 1;
    }
    'outer: for &a in &bases {
        let mut x = pow_mod(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 1..s {
            x = mul_mod(x, x, n);
            if x == n - 1 {
                continue 'outer;
            }
        }
        return false;
    }
    true
}

fn det_mod(mut a: Vec<Vec<u64>>, p: u64) -> u64 {
    let n = a.len();
    let mut det = 1u64;
    for k in 0..n {
        let Some(piv) = (k..n).find(|&i| a[i][k] != 0) else { return 0 };
        if piv != k {
            a.swap(piv, k);
            det = (p - det) % p;
        }
        det = mul_mod(det, a[k][k], p);
        let inv = inv_mod(a[k][k], p);
        for i in k + 1..n {
            if a[i][k] == 0 {
                continue;
            }
            let f = mul_mod(a[i][k], inv, p);
            for j in k..n {
                let sub = mul_mod(f, a[k][j], p);
                a[i][j] = (a[i][j] + p - sub) % p;
            }
        }
    }
    det
}

// ---------------------------------------------------------------- open box cochain complex

/// Free-boundary cubical complex of the box [0,s_1] x ... x [0,s_d]: every vertex, edge and square face.
/// Vertex index = sum c_i stride_i; edge (tail, direction); face boundary
/// e(v,a) + e(v+e_a,b) - e(v+e_b,a) - e(v,b) for a < b.
struct OpenBox {
    strides: Vec<usize>,
    n_vertices: usize,
    edges: Vec<(usize, usize)>,
    faces: Vec<[(usize, i64); 4]>,
}

impl OpenBox {
    fn new(sides: &[usize]) -> Self {
        let d = sides.len();
        let mut strides = vec![1usize; d];
        for i in 1..d {
            strides[i] = strides[i - 1] * (sides[i - 1] + 1);
        }
        let n_vertices: usize = sides.iter().map(|s| s + 1).product();
        let coord = |v: usize, i: usize| (v / strides[i]) % (sides[i] + 1);
        let mut edge_id = vec![vec![usize::MAX; d]; n_vertices];
        let mut edges = Vec::new();
        for v in 0..n_vertices {
            for a in 0..d {
                if coord(v, a) < sides[a] {
                    edge_id[v][a] = edges.len();
                    edges.push((v, a));
                }
            }
        }
        let mut faces = Vec::new();
        for v in 0..n_vertices {
            for a in 0..d {
                for b in a + 1..d {
                    if coord(v, a) < sides[a] && coord(v, b) < sides[b] {
                        faces.push([
                            (edge_id[v][a], 1),
                            (edge_id[v + strides[a]][b], 1),
                            (edge_id[v + strides[b]][a], -1),
                            (edge_id[v][b], -1),
                        ]);
                    }
                }
            }
        }
        OpenBox { strides, n_vertices, edges, faces }
    }

    fn head(&self, e: usize) -> usize {
        let (v, a) = self.edges[e];
        v + self.strides[a]
    }

    fn chain_complex(&self) -> ChainComplex {
        let b1: Vec<Vec<(usize, i64)>> = (0..self.edges.len()).map(|e| vec![(self.edges[e].0, -1), (self.head(e), 1)]).collect();
        let b2: Vec<Vec<(usize, i64)>> = self.faces.iter().map(|f| f.to_vec()).collect();
        ChainComplex { cell_counts: vec![self.n_vertices, self.edges.len(), self.faces.len()], boundary: vec![vec![], b1, b2] }
    }

    /// Breadth-first spanning tree from vertex 0; returns tree membership of every edge.
    fn bfs_tree(&self) -> Vec<bool> {
        let mut incident = vec![Vec::new(); self.n_vertices];
        for (e, &(v, _)) in self.edges.iter().enumerate() {
            incident[v].push(e);
            incident[self.head(e)].push(e);
        }
        let mut seen = vec![false; self.n_vertices];
        let mut tree = vec![false; self.edges.len()];
        let mut queue = VecDeque::from([0usize]);
        seen[0] = true;
        while let Some(u) = queue.pop_front() {
            for &e in &incident[u] {
                let w = if self.edges[e].0 == u { self.head(e) } else { self.edges[e].0 };
                if !seen[w] {
                    seen[w] = true;
                    tree[e] = true;
                    queue.push_back(w);
                }
            }
        }
        assert!(seen.iter().all(|&s| s));
        tree
    }

    /// Dense curl Gram matrix B^T B on edges.
    fn curl_gram(&self) -> Vec<Vec<f64>> {
        let ne = self.edges.len();
        let mut g = vec![vec![0.0; ne]; ne];
        for f in &self.faces {
            for &(i, u) in f {
                for &(j, v) in f {
                    g[i][j] += (u * v) as f64;
                }
            }
        }
        g
    }
}

/// Squared singular values 4 sin^2(pi k / (2(L+1))), k = 0..L, of the difference map on L edges (k = 0: constant vertex mode).
fn interval_squares(side: usize) -> Vec<f64> {
    (0..=side).map(|k| 4.0 * (PI * k as f64 / (2.0 * (side as f64 + 1.0))).sin().powi(2)).collect()
}

/// Integer version for sides 1 and 2.
fn interval_squares_int(side: usize) -> Vec<i64> {
    match side {
        1 => vec![0, 2],
        2 => vec![0, 1, 3],
        _ => panic!("irrational interval spectrum"),
    }
}

/// Tensor-mode spectrum of the transverse curl form: multiindex k with p >= 2 nonzero entries gives p - 1 modes
/// with eigenvalue sum_i s_{k_i}^2.
fn tensor_spectrum<T: Copy + std::iter::Sum<T> + PartialEq + Default>(tables: &[Vec<T>]) -> Vec<T> {
    let d = tables.len();
    let mut out = Vec::new();
    let mut k = vec![0usize; d];
    loop {
        let p = k.iter().filter(|&&x| x > 0).count();
        if p >= 2 {
            let mu: T = (0..d).map(|i| tables[i][k[i]]).sum();
            for _ in 0..p - 1 {
                out.push(mu);
            }
        }
        let mut i = 0;
        loop {
            if i == d {
                return out;
            }
            k[i] += 1;
            if k[i] < tables[i].len() {
                break;
            }
            k[i] = 0;
            i += 1;
        }
    }
}

fn analytic_spectrum(sides: &[usize]) -> Vec<f64> {
    let tables: Vec<Vec<f64>> = sides.iter().map(|&s| interval_squares(s)).collect();
    tensor_spectrum(&tables)
}

// ---------------------------------------------------------------- full Gaussian Hessian with a final color rotation

/// Determinant mod p of the quadratic form
///   sum_t sum_faces |(B C x_t)_f|^2 + sum_t sum_edges |(C Delta_R x)_{t,e} + (D y_t)_e|^2
/// in the chord variables x_t (3 colors) and the nonroot temporal variables y_t (root pinned), where
/// Delta_R x_t = x_{t+1} - x_t for t < n-1 and R x_0 - x_{n-1} on the final bond.
fn twisted_hessian_det(bx: &OpenBox, tree: &[bool], n: usize, rot: &[[u64; 3]; 3], p: u64) -> u64 {
    let mut chord_of = vec![None; bx.edges.len()];
    let mut q = 0;
    for e in 0..bx.edges.len() {
        if !tree[e] {
            chord_of[e] = Some(q);
            q += 1;
        }
    }
    let nv = bx.n_vertices;
    let slice = 3 * (q + nv - 1);
    let dim = n * slice;
    let xv = |t: usize, j: usize, a: usize| t * slice + 3 * j + a;
    let yv = |t: usize, w: usize, a: usize| t * slice + 3 * q + 3 * (w - 1) + a;
    let mut h = vec![vec![0u64; dim]; dim];
    let mut add_row = |row: &[(usize, u64)]| {
        for &(i, ci) in row {
            for &(j, cj) in row {
                h[i][j] = (h[i][j] + mul_mod(ci, cj, p)) % p;
            }
        }
    };
    for t in 0..n {
        for f in &bx.faces {
            for a in 0..3 {
                let row: Vec<(usize, u64)> =
                    f.iter().filter_map(|&(e, s)| chord_of[e].map(|j| (xv(t, j, a), signed_mod(s, p)))).collect();
                add_row(&row);
            }
        }
        for e in 0..bx.edges.len() {
            let (tail, head) = (bx.edges[e].0, bx.head(e));
            for a in 0..3 {
                let mut row = Vec::new();
                if let Some(j) = chord_of[e] {
                    if t + 1 < n {
                        row.push((xv(t + 1, j, a), 1));
                    } else {
                        for b in 0..3 {
                            if rot[a][b] != 0 {
                                row.push((xv(0, j, b), rot[a][b]));
                            }
                        }
                    }
                    row.push((xv(t, j, a), p - 1));
                }
                if head != 0 {
                    row.push((yv(t, head, a), 1));
                }
                if tail != 0 {
                    row.push((yv(t, tail, a), p - 1));
                }
                add_row(&row);
            }
        }
    }
    det_mod(h, p)
}

/// det [D_pinned | C] mod p (E x E): gradient columns for nonroot vertices, then chord insertion columns.
fn tree_chord_det(bx: &OpenBox, tree: &[bool], p: u64) -> u64 {
    let ne = bx.edges.len();
    let nv = bx.n_vertices;
    let mut m = vec![vec![0u64; ne]; ne];
    let mut col = nv - 1;
    for e in 0..ne {
        let (tail, head) = (bx.edges[e].0, bx.head(e));
        if head != 0 {
            m[e][head - 1] = 1;
        }
        if tail != 0 {
            m[e][tail - 1] = p - 1;
        }
        if !tree[e] {
            m[e][col] = 1;
            col += 1;
        }
    }
    assert_eq!(col, ne);
    det_mod(m, p)
}

/// det[D|C]^{6n} prod_mu (p_n(mu) - 2)(p_n(mu) - 2c)^2 with p_0 = 2, p_1 = 2 + mu, p_{k+1} = (2+mu) p_k - p_{k-1}.
fn oscillator_det(mus: &[i64], n: usize, c: u64, tree_det: u64, p: u64) -> u64 {
    let mut r = pow_mod(tree_det, 6 * n as u64, p);
    for &mu in mus {
        let a = signed_mod(2 + mu, p);
        let (mut prev, mut cur) = (2u64, a);
        for _ in 1..n {
            let next = (mul_mod(a, cur, p) + p - prev) % p;
            prev = cur;
            cur = next;
        }
        let f1 = (cur + p - 2) % p;
        let f2 = (cur + p - mul_mod(2, c, p)) % p;
        r = mul_mod(r, mul_mod(f1, mul_mod(f2, f2, p), p), p);
    }
    r
}

/// Rational rotation matrices (numerators over a common denominator), with names.
fn rotations() -> Vec<(&'static str, [[i64; 3]; 3], i64)> {
    vec![
        ("identity", [[1, 0, 0], [0, 1, 0], [0, 0, 1]], 1),
        ("z-axis cos 3/5", [[3, -4, 0], [4, 3, 0], [0, 0, 5]], 5),
        ("x-axis angle pi", [[1, 0, 0], [0, -1, 0], [0, 0, -1]], 1),
        ("quaternion (1,2,2,4)/5", [[-15, 0, 20], [16, -15, 12], [12, 20, 9]], 25),
    ]
}

// ---------------------------------------------------------------- symmetric eigenvalues (cyclic Jacobi)

fn jacobi_eigenvalues(mut a: Vec<Vec<f64>>) -> Vec<f64> {
    let n = a.len();
    for _sweep in 0..100 {
        let off: f64 = (0..n).flat_map(|i| (i + 1..n).map(move |j| (i, j))).map(|(i, j)| a[i][j] * a[i][j]).sum();
        if off < 1e-26 {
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
                    let (akp, akq) = (a[k][p], a[k][q]);
                    a[k][p] = c * akp - s * akq;
                    a[k][q] = s * akp + c * akq;
                }
                for k in 0..n {
                    let (apk, aqk) = (a[p][k], a[q][k]);
                    a[p][k] = c * apk - s * aqk;
                    a[q][k] = s * apk + c * aqk;
                }
                a[p][q] = 0.0;
                a[q][p] = 0.0;
            }
        }
    }
    let mut ev: Vec<f64> = (0..n).map(|i| a[i][i]).collect();
    ev.sort_by(|x, y| x.partial_cmp(y).unwrap());
    ev
}

// ---------------------------------------------------------------- Gaussian color-singlet traces

/// Level ratio exp(-omega) with cosh omega = 1 + mu/2.
fn level_ratio(mu: f64) -> f64 {
    let h = 1.0 + mu / 2.0;
    1.0 / (h + (h * h - 1.0).sqrt())
}

fn group_modes(mus: &[f64]) -> Vec<(f64, f64)> {
    let mut sorted = mus.to_vec();
    sorted.sort_by(|x, y| x.partial_cmp(y).unwrap());
    let mut out: Vec<(f64, f64)> = Vec::new();
    for mu in sorted {
        match out.last_mut() {
            Some((m, k)) if (mu - *m).abs() < 1e-12 => *k += 1.0,
            _ => out.push((mu, 1.0)),
        }
    }
    out
}

/// ln W_n, W_n = integral over SU(2) (Weyl: (2/pi) sin^2 phi dphi, Ad angle 2 phi) of
/// prod_modes 1/[(1 - r^n)(1 - 2 cos(2 phi) r^n + r^{2n})]: the vacuum-normalized trace of the n-th power of the
/// Gaussian transfer on global color singlets. Periodic trapezoid rule with `nodes` points.
fn log_singlet_trace(modes: &[(f64, f64)], n: usize, nodes: usize) -> f64 {
    let rn: Vec<(f64, f64)> = modes.iter().map(|&(mu, k)| (level_ratio(mu).powi(n as i32), k)).collect();
    let base: f64 = rn.iter().map(|&(x, k)| -k * (-x).ln_1p()).sum();
    let mut logs = Vec::with_capacity(nodes);
    for j in 1..nodes {
        let phi = PI * j as f64 / nodes as f64;
        let w = 2.0 / nodes as f64 * phi.sin().powi(2);
        let c = (2.0 * phi).cos();
        let s: f64 = rn.iter().map(|&(x, k)| -k * (x * x - 2.0 * c * x).ln_1p()).sum();
        logs.push(w.ln() + s);
    }
    let mx = logs.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    base + mx + logs.iter().map(|l| (l - mx).exp()).sum::<f64>().ln()
}

fn gaussian_h(modes: &[(f64, f64)], m: usize, nodes: usize) -> f64 {
    2.0 * log_singlet_trace(modes, m, nodes) - log_singlet_trace(modes, 2 * m, nodes)
}

/// Number of SO(3) singlets in Sym^N(V (x) R^k), V the vector representation, N = 0..=top, by Weyl integration of
/// the truncated generating function prod over k modes of 1/[(1-t)(1-t e^{i theta})(1-t e^{-i theta})].
fn singlet_counts(k: usize, top: usize) -> Vec<f64> {
    let nodes = 64;
    let mut out = vec![0.0; top + 1];
    for j in 1..nodes {
        let phi = PI * j as f64 / nodes as f64;
        let w = 2.0 / nodes as f64 * phi.sin().powi(2);
        let theta = 2.0 * phi;
        // series of 1/(1 - x t) for x = 1, e^{i theta}, e^{-i theta}, each k times; complex coefficients (re, im)
        let mut series = vec![(0.0f64, 0.0f64); top + 1];
        series[0] = (1.0, 0.0);
        for _ in 0..k {
            for &(xr, xi) in &[(1.0, 0.0), (theta.cos(), theta.sin()), (theta.cos(), -theta.sin())] {
                // multiply by sum_l x^l t^l: s_N <- s_N + x s_{N-1} (in increasing N)
                for nn in 1..=top {
                    let (pr, pi) = series[nn - 1];
                    series[nn].0 += xr * pr - xi * pi;
                    series[nn].1 += xr * pi + xi * pr;
                }
            }
        }
        for nn in 0..=top {
            out[nn] += w * series[nn].0;
        }
    }
    out
}

// ---------------------------------------------------------------- main

fn main() {
    let primes = [2_305_843_009_213_693_951u64, 1_000_000_000_000_000_003, 999_999_999_999_999_989];
    for &p in &primes {
        assert!(is_prime(p));
    }
    println!("YM-R80ar controls (primes 2^61-1, 10^18+3, 10^18-11 verified by deterministic Miller-Rabin)");

    // 1. complexes and homology
    println!("\n[1] open box cochain complexes: d(d)=0 and Betti numbers over Z/1000000007");
    for sides in [vec![1, 2], vec![1, 6], vec![2, 2], vec![1, 1, 1], vec![2, 2, 2], vec![4, 4, 4], vec![2, 3, 4]] {
        let bx = OpenBox::new(&sides);
        let cc = bx.chain_complex();
        assert!(cc.is_complex());
        let betti = cc.betti_mod_p(1_000_000_007);
        let q = bx.edges.len() + 1 - bx.n_vertices;
        assert_eq!(betti[0], 1);
        assert_eq!(betti[1], 0);
        let cells: usize = sides.iter().product();
        assert_eq!(betti[2], if sides.len() == 3 { cells } else { 0 });
        println!(
            "  sides {:?}: V={} E={} F={} Q=E-V+1={} betti={:?} (H_1=0: ker B = im D; b_2 = number of omitted 3-cells)",
            sides,
            bx.n_vertices,
            bx.edges.len(),
            bx.faces.len(),
            q,
            betti
        );
    }

    // 2. full twisted Hessian
    println!("\n[2] full Gaussian Hessian (chords + pinned temporal links, final color rotation) vs twisted oscillators");
    let mut checks = 0;
    for (sides, periods) in [
        (vec![1, 2], vec![1, 2, 3, 4]),
        (vec![2, 2], vec![1, 2, 3]),
        (vec![1, 1, 1], vec![1, 2, 3]),
        (vec![1, 2, 2], vec![1, 2, 3]),
        (vec![2, 2, 2], vec![2, 3]),
    ] {
        let bx = OpenBox::new(&sides);
        let tree = bx.bfs_tree();
        let tables: Vec<Vec<i64>> = sides.iter().map(|&s| interval_squares_int(s)).collect();
        let mus = tensor_spectrum(&tables);
        assert_eq!(mus.len(), bx.edges.len() + 1 - bx.n_vertices);
        for &p in &primes {
            let tdet = tree_chord_det(&bx, &tree, p);
            assert!(tdet == 1 || tdet == p - 1, "det[D|C] is not a unit");
            for (name, num, den) in rotations() {
                let rot: [[u64; 3]; 3] = std::array::from_fn(|a| std::array::from_fn(|b| rational_mod(num[a][b], den, p)));
                let trace = (rot[0][0] + rot[1][1] + rot[2][2]) % p;
                let c = mul_mod((trace + p - 1) % p, inv_mod(2, p), p);
                for &n in &periods {
                    let lhs = twisted_hessian_det(&bx, &tree, n, &rot, p);
                    let rhs = oscillator_det(&mus, n, c, tdet, p);
                    assert_eq!(lhs, rhs, "sides {:?} n {} rotation {}", sides, n, name);
                    assert!(lhs != 0);
                    checks += 1;
                }
            }
        }
        let mut distinct = mus.clone();
        distinct.sort();
        println!(
            "  sides {:?}: transverse spectrum {:?}; det[D|C] = +-1; periods {:?} x 4 rotations x 3 primes agree",
            sides, distinct, periods
        );
    }
    println!("  {} modular determinant identities hold; every determinant is nonzero", checks);

    // 3. spectra
    println!("\n[3] curl Gram B^T B by Jacobi rotations vs tensor-mode formula (V-1 zeros + transverse modes)");
    for sides in [vec![1, 2], vec![1, 3], vec![1, 6], vec![2, 2], vec![4, 4], vec![1, 1, 1], vec![1, 2, 2], vec![2, 2, 2], vec![3, 3, 3], vec![4, 4, 4], vec![2, 3, 4]] {
        let bx = OpenBox::new(&sides);
        let numeric = jacobi_eigenvalues(bx.curl_gram());
        let mut analytic = vec![0.0; bx.n_vertices - 1];
        analytic.extend(analytic_spectrum(&sides));
        analytic.sort_by(|x, y| x.partial_cmp(y).unwrap());
        assert_eq!(numeric.len(), analytic.len());
        let dev = numeric.iter().zip(&analytic).map(|(x, y)| (x - y).abs()).fold(0.0, f64::max);
        assert!(dev < 1e-9);
        let positive: Vec<f64> = analytic.iter().cloned().filter(|&x| x > 1e-9).collect();
        let low = positive[0];
        let mult = positive.iter().filter(|&&x| (x - low).abs() < 1e-9).count();
        let extra = if sides.len() == 3 && sides.iter().all(|&s| s == sides[0]) {
            let formula = 8.0 * (PI / (2.0 * (sides[0] as f64 + 1.0))).sin().powi(2);
            assert!((low - formula).abs() < 1e-12 && mult == 3);
            format!("; equals 8 sin^2(pi/(2(L+1))) = {:.12}", formula)
        } else {
            String::new()
        };
        println!(
            "  sides {:?}: E={} max|deviation|={:.1e}; lowest positive mu={:.12} multiplicity {}{}",
            sides,
            numeric.len(),
            dev,
            low,
            mult,
            extra
        );
    }

    // 4. Gaussian traces
    let nodes = 512;
    println!("\n[4] color-singlet counts and Gaussian H_m by Weyl integration ({} and {} nodes)", nodes / 2, nodes);
    let counts = singlet_counts(3, 3);
    println!(
        "  singlets in Sym^N of three degenerate color-vector modes, N=0..3: {:?}",
        counts.iter().map(|x| format!("{:.10}", x)).collect::<Vec<_>>()
    );
    let counts2 = singlet_counts(2, 4);
    println!(
        "  singlets in Sym^N of two color-vector modes, N=0..4: {:?}",
        counts2.iter().map(|x| format!("{:.10}", x)).collect::<Vec<_>>()
    );

    let a = (5.0 - 21f64.sqrt()) / 2.0;
    let b = (7.0 - 3.0 * 5f64.sqrt()) / 2.0;
    let strip = group_modes(&analytic_spectrum(&[1, 2]));
    for n in 2..=4 {
        let closed = 1.0 / ((1.0 - a.powi(2 * n as i32)) * (1.0 - (a * b).powi(n as i32)) * (1.0 - b.powi(2 * n as i32)));
        let weyl = log_singlet_trace(&strip, n, nodes).exp();
        assert!((weyl - closed).abs() < 1e-13);
        println!("  strip 1x2: W_{} Weyl = {:.15}, closed form = {:.15}", n, weyl, closed);
    }
    println!("  strip 1x2: limiting H_2 = {:.10}; W_2 - 1 = {:.10}; sqrt(W_2 - 1) = {:.8}; a^2 = {:.10}",
        gaussian_h(&strip, 2, nodes), log_singlet_trace(&strip, 2, nodes).exp() - 1.0,
        (log_singlet_trace(&strip, 2, nodes).exp() - 1.0).sqrt(), a * a);

    let square = group_modes(&analytic_spectrum(&[1, 1]));
    let wedge = group_modes(&[4.0, 4.0]);
    println!(
        "  shared-link variants at m=2: two squares sharing the rung H_2 = {:.10}; sharing only a corner (mu=4,4, one color projection) H_2 = {:.10}; disjoint squares (two projections) H_2 = {:.10}",
        gaussian_h(&strip, 2, nodes),
        gaussian_h(&wedge, 2, nodes),
        2.0 * gaussian_h(&square, 2, nodes)
    );

    let bound = (1.0 + 6.0 * (-(2f64.sqrt()) * PI).exp()).ln();
    println!("  open-cube lower bound log(1+6 exp(-sqrt2 pi)) = {:.10}; 1/45 = {:.10}", bound, 1.0 / 45.0);
    println!("  limiting Gaussian H_m (columns: m, cube L=2m, cube L=2m-1, plate 2m x 2m, strip 1 x 2m, |quadrature change|):");
    for m in 2..=8 {
        let cube = group_modes(&analytic_spectrum(&[2 * m, 2 * m, 2 * m]));
        let cube_short = group_modes(&analytic_spectrum(&[2 * m - 1, 2 * m - 1, 2 * m - 1]));
        let plate = group_modes(&analytic_spectrum(&[2 * m, 2 * m]));
        let long_strip = group_modes(&analytic_spectrum(&[1, 2 * m]));
        let h = [&cube, &cube_short, &plate, &long_strip].map(|md| gaussian_h(md, m, nodes));
        let h_half = [&cube, &cube_short, &plate, &long_strip].map(|md| gaussian_h(md, m, nodes / 2));
        let change = h.iter().zip(&h_half).map(|(x, y)| (x - y).abs()).fold(0.0, f64::max);
        assert!(h[0] > bound && h[1] > bound);
        println!("    m={} {:>12.8} {:>12.8} {:>12.8} {:>14.10} {:>9.1e}", m, h[0], h[1], h[2], h[3], change);
    }
    println!("  fixed cube L=4, growing period (columns: m, H_m):");
    let cube4 = group_modes(&analytic_spectrum(&[4, 4, 4]));
    for m in [2usize, 4, 8, 16] {
        println!("    m={:>2} {:.10e}", m, gaussian_h(&cube4, m, nodes));
    }
}
