//! YM-N41F11x: independent evaluation of the open-corner moments of YM-N41.
//!
//! The row of one three-face corner with shared frame g is
//!   H(g;x,Y) = E_{n2,n3} p(h12.Y12) p(h13.Y13) p(h23.Y23),
//!   h12 = g2^-1 x12, h13 = g3^-1 x13, h23 = g3^-1 x23 g2, g_i = n_i g,
//! with unit quaternions and (1/2)Tr(A B^-1) = A.B. H is a tensor over the
//! polynomials of degree at most K on (S^3)^3. Integrals use Gauss rules of the
//! exact degree for exp(beta cos) sin^2 and product rules on S^2.
//!
//! Usage: ym_n41f11x_audit MODE [invariant.csv [moments.csv]]
//!   MODE = moments | search | tail | joined | haar | cover | cover-tight | cover-mean
//! and for the whole-table identity
//!   ym_n41f11x_audit differences invariant.csv FIRST LAST > part.txt ; ym_n41f11x_audit identity part.txt ...

use std::collections::HashMap;
use std::env;
use std::fs;
use std::thread;

const BETA: f64 = 11949.0 / 5000.0;
type Quaternion = [f64; 4];

// ---------- elementary functions ----------

/// I_{n+1}(beta)/I_1(beta) from the positive series.
fn bessel_ratios(beta: f64, count: usize) -> Vec<f64> {
    let half = beta / 2.0;
    let series = |order: usize| -> f64 {
        let mut term = 1.0;
        for i in 1..=order {
            term *= half / i as f64;
        }
        let mut sum = 0.0;
        for k in 0..80 {
            sum += term;
            term *= half * half / ((k + 1) as f64 * (k + 1 + order) as f64);
        }
        sum
    };
    let first = series(1);
    (0..count).map(|n| if beta == 0.0 { if n == 0 { 1.0 } else { 0.0 } } else { series(n + 1) / first }).collect()
}

fn multiply(a: &Quaternion, b: &Quaternion) -> Quaternion {
    [
        a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3],
        a[0] * b[1] + a[1] * b[0] + a[2] * b[3] - a[3] * b[2],
        a[0] * b[2] - a[1] * b[3] + a[2] * b[0] + a[3] * b[1],
        a[0] * b[3] + a[1] * b[2] - a[2] * b[1] + a[3] * b[0],
    ]
}

fn inverse(a: &Quaternion) -> Quaternion {
    [a[0], -a[1], -a[2], -a[3]]
}

/// Coefficients in t of sum_n weights[n] U_n(t), chi_n = U_n(cos theta).
fn character_polynomial(weights: &[f64]) -> Vec<f64> {
    let size = weights.len();
    let mut chebyshev = vec![vec![0.0; size + 1]; size.max(2)];
    chebyshev[0][0] = 1.0;
    chebyshev[1][1] = 2.0;
    for n in 2..size {
        for j in 0..size {
            let lower = if j > 0 { 2.0 * chebyshev[n - 1][j - 1] } else { 0.0 };
            chebyshev[n][j] = lower - chebyshev[n - 2][j];
        }
    }
    (0..size).map(|j| (0..size).map(|n| weights[n] * chebyshev[n][j]).sum()).collect()
}

// ---------- quadrature ----------

/// Gauss rule with `count` nodes for a discrete positive measure (nodes, weights).
fn gauss_from_discrete(nodes: &[f64], weights: &[f64], count: usize) -> Vec<(f64, f64)> {
    let mut a = vec![0.0; count];
    let mut b = vec![0.0; count + 1];
    let total: f64 = weights.iter().sum();
    let mut previous = vec![0.0; nodes.len()];
    let mut current = vec![1.0 / total.sqrt(); nodes.len()];
    for k in 0..count {
        a[k] = (0..nodes.len()).map(|i| weights[i] * nodes[i] * current[i] * current[i]).sum();
        let next: Vec<f64> = (0..nodes.len()).map(|i| (nodes[i] - a[k]) * current[i] - b[k] * previous[i]).collect();
        let norm = (0..nodes.len()).map(|i| weights[i] * next[i] * next[i]).sum::<f64>().sqrt();
        b[k + 1] = norm;
        previous = current;
        current = next.iter().map(|v| v / norm).collect();
    }
    // Sturm count of eigenvalues below x of the Jacobi matrix.
    let below = |x: f64| -> usize {
        let mut negatives = 0;
        let mut d = 1.0f64;
        for k in 0..count {
            let off = if k == 0 { 0.0 } else { b[k] * b[k] };
            d = a[k] - x - if k == 0 { 0.0 } else { off / d };
            if d == 0.0 {
                d = 1e-300;
            }
            if d < 0.0 {
                negatives += 1;
            }
        }
        negatives
    };
    (0..count)
        .map(|index| {
            let (mut low, mut high) = (-1.0f64, 1.0f64);
            for _ in 0..200 {
                let middle = 0.5 * (low + high);
                if below(middle) > index {
                    high = middle;
                } else {
                    low = middle;
                }
            }
            let x = 0.5 * (low + high);
            let (mut p0, mut p1) = (0.0, 1.0 / total.sqrt());
            let mut sum = p1 * p1;
            for k in 0..count - 1 {
                let p2 = ((x - a[k]) * p1 - b[k] * p0) / b[k + 1];
                p0 = p1;
                p1 = p2;
                sum += p1 * p1;
            }
            (x, 1.0 / sum)
        })
        .collect()
}

/// Rule on S^3, exact for polynomials of the given degree against the
/// probability measure proportional to exp(coupling cos theta) dHaar.
fn sphere_rule(coupling: f64, degree: usize) -> Vec<(Quaternion, f64)> {
    let fine = 240;
    let pi = std::f64::consts::PI;
    let (mut nodes, mut weights) = (vec![], vec![]);
    for i in 1..=fine {
        let theta = pi * i as f64 / (fine + 1) as f64;
        nodes.push(theta.cos());
        weights.push((coupling * theta.cos()).exp() * theta.sin().powi(2));
    }
    let total: f64 = weights.iter().sum();
    for w in weights.iter_mut() {
        *w /= total;
    }
    let angular = gauss_from_discrete(&nodes, &weights, degree / 2 + 1);
    // Legendre rule as a discrete measure: Fejer nodes on [-1,1].
    let (mut flat, mut flat_weights) = (vec![], vec![]);
    for i in 0..fine {
        let theta = pi * (i as f64 + 0.5) / fine as f64;
        flat.push(theta.cos());
        let mut sum = 1.0;
        for j in 1..=fine / 2 {
            sum -= 2.0 * (2.0 * j as f64 * theta).cos() / (4 * j * j - 1) as f64;
        }
        flat_weights.push(sum / fine as f64);
    }
    let polar = gauss_from_discrete(&flat, &flat_weights, degree / 2 + 1);
    let azimuths = degree + 1;
    let mut rule = vec![];
    for &(t, wt) in &angular {
        let s = (1.0 - t * t).sqrt();
        for &(z, wz) in &polar {
            let r = (1.0 - z * z).sqrt();
            for k in 0..azimuths {
                let phi = 2.0 * pi * (k as f64 + 0.37) / azimuths as f64;
                rule.push(([t, s * r * phi.cos(), s * r * phi.sin(), s * z], wt * wz / azimuths as f64));
            }
        }
    }
    rule
}

// ---------- feature space of polynomials of degree at most K on S^3 ----------

type Exponent = [usize; 4];

struct FeatureSpace {
    cap: usize,
    size: usize,
    index: HashMap<Exponent, usize>,
    /// Lower Cholesky factor of the Gram matrix; orthonormal coordinates are L^T c.
    lower: Vec<f64>,
    constant: Vec<f64>,
}

fn exponents_of_degree(degree: usize) -> Vec<Exponent> {
    let mut out = vec![];
    for a in 0..=degree {
        for b in 0..=degree - a {
            for c in 0..=degree - a - b {
                out.push([a, b, c, degree - a - b - c]);
            }
        }
    }
    out
}

fn monomial(q: &Quaternion, e: &Exponent) -> f64 {
    (0..4).map(|i| q[i].powi(e[i] as i32)).product()
}

fn cholesky(matrix: &[f64], n: usize) -> Vec<f64> {
    let mut l = vec![0.0; n * n];
    for i in 0..n {
        for j in 0..=i {
            let mut sum = matrix[i * n + j];
            for k in 0..j {
                sum -= l[i * n + k] * l[j * n + k];
            }
            if i == j {
                assert!(sum > 0.0, "matrix not positive definite at {i}: {sum}");
                l[i * n + i] = sum.sqrt();
            } else {
                l[i * n + j] = sum / l[j * n + j];
            }
        }
    }
    l
}

type Polynomial = HashMap<Exponent, f64>;

fn times_norm_squared(p: &Polynomial) -> Polynomial {
    let mut out = Polynomial::new();
    for (e, c) in p {
        for i in 0..4 {
            let mut f = *e;
            f[i] += 2;
            *out.entry(f).or_insert(0.0) += c;
        }
    }
    out
}

impl FeatureSpace {
    fn new(cap: usize, magnetic: f64) -> Self {
        let mut list = exponents_of_degree(cap);
        if cap > 0 {
            list.extend(exponents_of_degree(cap - 1));
        }
        let size = list.len();
        let index: HashMap<_, _> = list.iter().enumerate().map(|(i, e)| (*e, i)).collect();
        let rule = sphere_rule(magnetic, 2 * cap);
        let mut gram = vec![0.0; size * size];
        for (q, w) in &rule {
            let values: Vec<f64> = list.iter().map(|e| monomial(q, e)).collect();
            for i in 0..size {
                for j in 0..size {
                    gram[i * size + j] += w * values[i] * values[j];
                }
            }
        }
        let lower = cholesky(&gram, size);
        let mut space = FeatureSpace { cap, size, index, lower, constant: vec![] };
        let one: Polynomial = [([0; 4], 1.0)].into_iter().collect();
        space.constant = space.coordinates(&one);
        space
    }

    /// Orthonormal coordinates of a homogeneous polynomial restricted to the sphere.
    fn coordinates(&self, p: &Polynomial) -> Vec<f64> {
        let mut p = p.clone();
        let mut degree: usize = p.keys().next().map(|e| e.iter().sum()).unwrap_or(0);
        while degree + 1 < self.cap {
            p = times_norm_squared(&p);
            degree += 2;
        }
        let mut raw = vec![0.0; self.size];
        for (e, c) in &p {
            raw[self.index[e]] += c;
        }
        self.apply_transpose(&raw)
    }

    fn apply_transpose(&self, raw: &[f64]) -> Vec<f64> {
        let n = self.size;
        (0..n).map(|j| (j..n).map(|i| self.lower[i * n + j] * raw[i]).sum()).collect()
    }
}

/// Linear map from monomials of h (degree <= K) to the coordinates of P(h.Y), P = sum c_j t^j.
struct RowMap {
    size: usize,
    terms: Vec<Exponent>,
    matrix: Vec<f64>,
}

impl RowMap {
    fn new(space: &FeatureSpace, polynomial: &[f64]) -> Self {
        let factorial = |n: usize| (1..=n).map(|v| v as f64).product::<f64>();
        let mut terms = vec![];
        let mut columns = vec![];
        for (j, c) in polynomial.iter().enumerate() {
            for e in exponents_of_degree(j) {
                let multinomial = factorial(j) / e.iter().map(|&v| factorial(v)).product::<f64>();
                let p: Polynomial = [(e, c * multinomial)].into_iter().collect();
                columns.push(space.coordinates(&p));
                terms.push(e);
            }
        }
        let size = space.size;
        let mut matrix = vec![0.0; size * terms.len()];
        for (k, column) in columns.iter().enumerate() {
            for i in 0..size {
                matrix[i * terms.len() + k] = column[i];
            }
        }
        RowMap { size, terms, matrix }
    }

    fn apply(&self, h: &Quaternion, out: &mut [f64]) {
        let mut powers = [[1.0f64; 9]; 4];
        for i in 0..4 {
            for k in 1..9 {
                powers[i][k] = powers[i][k - 1] * h[i];
            }
        }
        let count = self.terms.len();
        let mut values = [0.0f64; 256];
        for (k, e) in self.terms.iter().enumerate() {
            values[k] = powers[0][e[0]] * powers[1][e[1]] * powers[2][e[2]] * powers[3][e[3]];
        }
        for i in 0..self.size {
            let row = &self.matrix[i * count..(i + 1) * count];
            out[i] = row.iter().zip(&values[..count]).map(|(a, b)| a * b).sum();
        }
    }
}

// ---------- invariants under the common conjugation ----------

type TriplePolynomial = HashMap<[Exponent; 3], f64>;

fn triple_product(a: &TriplePolynomial, b: &TriplePolynomial) -> TriplePolynomial {
    let mut out = TriplePolynomial::new();
    for (e, c) in a {
        for (f, d) in b {
            let mut g = *e;
            for i in 0..3 {
                for k in 0..4 {
                    g[i][k] += f[i][k];
                }
            }
            *out.entry(g).or_insert(0.0) += c * d;
        }
    }
    out.retain(|_, v| *v != 0.0);
    out
}

/// Orthonormal basis (rows) of the conjugation-invariant polynomials of degree <= K in each chord.
fn invariant_basis(space: &FeatureSpace) -> (usize, Vec<f64>) {
    let unit = |chord: usize, axis: usize| {
        let mut e = [[0usize; 4]; 3];
        e[chord][axis] = 1;
        e
    };
    let scalar = |i: usize| -> TriplePolynomial { [(unit(i, 0), 1.0)].into_iter().collect() };
    let dot = |i: usize, j: usize| -> TriplePolynomial {
        (1..4)
            .map(|a| {
                let mut e = unit(i, a);
                e[j][a] = 1;
                (e, 1.0)
            })
            .collect()
    };
    let mut volume = TriplePolynomial::new();
    for (a, b, c, sign) in [(1, 2, 3, 1.0), (2, 3, 1, 1.0), (3, 1, 2, 1.0), (1, 3, 2, -1.0), (3, 2, 1, -1.0), (2, 1, 3, -1.0)] {
        let mut e = unit(0, a);
        e[1][b] = 1;
        e[2][c] = 1;
        volume.insert(e, sign);
    }
    let atoms = [scalar(0), scalar(1), scalar(2), dot(0, 1), dot(0, 2), dot(1, 2), volume];
    let cap = space.cap;
    let n = space.size;
    let mut rows: Vec<Vec<f64>> = vec![];
    let mut e = [0usize; 7];
    loop {
        let weights = [e[0] + e[3] + e[4] + e[6], e[1] + e[3] + e[5] + e[6], e[2] + e[4] + e[5] + e[6]];
        if weights.iter().all(|&w| w <= cap) {
            let mut p: TriplePolynomial = [([[0; 4]; 3], 1.0)].into_iter().collect();
            for i in 0..7 {
                for _ in 0..e[i] {
                    p = triple_product(&p, &atoms[i]);
                }
            }
            let mut cache: HashMap<Exponent, Vec<f64>> = HashMap::new();
            let mut row = vec![0.0; n * n * n];
            for (exponents, c) in &p {
                for x in exponents {
                    if !cache.contains_key(x) {
                        let single: Polynomial = [(*x, 1.0)].into_iter().collect();
                        cache.insert(*x, space.coordinates(&single));
                    }
                }
                let (a, b, d) = (&cache[&exponents[0]], &cache[&exponents[1]], &cache[&exponents[2]]);
                for i in 0..n {
                    for j in 0..n {
                        let scale = c * a[i] * b[j];
                        if scale != 0.0 {
                            for k in 0..n {
                                row[(i * n + j) * n + k] += scale * d[k];
                            }
                        }
                    }
                }
            }
            rows.push(row);
        }
        let mut i = 0;
        loop {
            if i == 7 {
                // Orthonormalize twice by modified Gram-Schmidt.
                let mut basis: Vec<Vec<f64>> = vec![];
                for mut row in rows {
                    let start = row.iter().map(|v| v * v).sum::<f64>().sqrt();
                    for _ in 0..2 {
                        for b in &basis {
                            let overlap: f64 = b.iter().zip(&row).map(|(x, y)| x * y).sum();
                            for (x, y) in row.iter_mut().zip(b) {
                                *x -= overlap * y;
                            }
                        }
                    }
                    let norm = row.iter().map(|v| v * v).sum::<f64>().sqrt();
                    assert!(norm > 1e-7 * start, "dependent invariant");
                    basis.push(row.iter().map(|v| v / norm).collect());
                }
                let count = basis.len();
                return (count, basis.concat());
            }
            e[i] += 1;
            if e[i] <= if i == 6 { 1 } else { cap } {
                break;
            }
            e[i] = 0;
            i += 1;
        }
    }
}

// ---------- the corner ----------

struct Corner {
    space: FeatureSpace,
    maps: [RowMap; 3],
    nonshared: Vec<(Quaternion, f64)>,
    shared: Vec<(Quaternion, f64)>,
    invariants: usize,
    basis: Vec<f64>,
}

impl Corner {
    /// Rim polynomials given by character weights; `degree` bounds the degree in the shared frame.
    fn new(cap: usize, magnetic: f64, weights: [&[f64]; 3], degree: usize, with_invariants: bool) -> Self {
        let space = FeatureSpace::new(cap, magnetic);
        let maps = [0, 1, 2].map(|i| RowMap::new(&space, &character_polynomial(weights[i])));
        let (invariants, basis) = if with_invariants { invariant_basis(&space) } else { (0, vec![]) };
        Corner { maps, nonshared: sphere_rule(BETA, 2 * cap), shared: sphere_rule(BETA, degree), invariants, basis, space }
    }

    fn physical(cap: usize, degree: usize, with_invariants: bool) -> Self {
        let alpha = bessel_ratios(BETA, cap + 1);
        let weights: Vec<f64> = (0..=cap).map(|n| (n + 1) as f64 * alpha[n] * alpha[n]).collect();
        Corner::new(cap, BETA, [&weights, &weights, &weights], degree, with_invariants)
    }

    /// Orthonormal coordinates of H(g; x, .).
    fn row(&self, x: &[Quaternion; 3], g: &Quaternion) -> Vec<f64> {
        let n = self.space.size;
        let count = self.nonshared.len();
        let frames: Vec<Quaternion> = self.nonshared.iter().map(|(q, _)| multiply(q, g)).collect();
        let mut a = vec![0.0; count * n];
        let mut b = vec![0.0; count * n];
        for i in 0..count {
            let back = inverse(&frames[i]);
            self.maps[0].apply(&multiply(&back, &x[0]), &mut a[i * n..(i + 1) * n]);
            self.maps[1].apply(&multiply(&back, &x[1]), &mut b[i * n..(i + 1) * n]);
        }
        let mut out = vec![0.0; n * n * n];
        let mut middle = vec![0.0; n * n];
        let mut c = vec![0.0; n];
        for i in 0..count {
            middle.iter_mut().for_each(|v| *v = 0.0);
            let right = multiply(&x[2], &frames[i]);
            for j in 0..count {
                self.maps[2].apply(&multiply(&inverse(&frames[j]), &right), &mut c);
                let w = self.nonshared[j].1;
                for u in 0..n {
                    let scale = w * b[j * n + u];
                    for v in 0..n {
                        middle[u * n + v] += scale * c[v];
                    }
                }
            }
            let w = self.nonshared[i].1;
            for t in 0..n {
                let scale = w * a[i * n + t];
                let target = &mut out[t * n * n..(t + 1) * n * n];
                for (y, m) in target.iter_mut().zip(&middle) {
                    *y += scale * m;
                }
            }
        }
        out
    }

    fn mean(&self, row: &[f64]) -> f64 {
        let n = self.space.size;
        let c = &self.space.constant;
        let mut sum = 0.0;
        for i in 0..n {
            for j in 0..n {
                for k in 0..n {
                    sum += c[i] * c[j] * c[k] * row[(i * n + j) * n + k];
                }
            }
        }
        sum
    }

    fn projected_norm(&self, row: &[f64]) -> f64 {
        let length = row.len();
        (0..self.invariants)
            .map(|a| {
                let overlap: f64 = self.basis[a * length..(a + 1) * length].iter().zip(row).map(|(x, y)| x * y).sum();
                overlap * overlap
            })
            .sum()
    }

    /// (M, Z, U, V, U0, V0).
    fn moments(&self, x: &[Quaternion; 3]) -> [f64; 6] {
        let n = self.space.size;
        let mut average = vec![0.0; n * n * n];
        let (mut m, mut z, mut v, mut v0) = (0.0, 0.0, 0.0, 0.0);
        for (g, w) in &self.shared {
            let row = self.row(x, g);
            let mean = self.mean(&row);
            m += w * mean;
            z += w * mean * mean;
            v += w * row.iter().map(|t| t * t).sum::<f64>();
            v0 += w * self.projected_norm(&row);
            for (y, t) in average.iter_mut().zip(&row) {
                *y += w * t;
            }
        }
        let u = average.iter().map(|t| t * t).sum();
        [m, z, u, v, self.projected_norm(&average), v0]
    }
}

/// (u, ell, S) of C0u from the raw moments.
fn tests(m: &[f64; 6]) -> [f64; 3] {
    let s = m[0] * m[0];
    [m[1] / s - 1.0, (0.6 * m[3] + 0.4 * m[5] - m[1]) / s, (1.75 * m[4] + 0.85 * m[5] + 0.15 * m[3] - m[1]) / s - 1.75]
}

/// (e0, e, w0, w, u).
fn energies(m: &[f64; 6]) -> [f64; 5] {
    let s = m[0] * m[0];
    let u = m[1] / s - 1.0;
    let (e, e0) = (m[2] / s - 1.0, m[4] / s - 1.0);
    [e0, e, m[5] / s - 1.0 - e0 - u, m[3] / s - 1.0 - e - u, u]
}

// ---------- random numbers ----------

struct Generator(u64);

impl Generator {
    fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9E3779B97F4A7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
        ((z ^ (z >> 31)) >> 11) as f64 / (1u64 << 53) as f64
    }
    fn normal(&mut self) -> f64 {
        (-2.0 * (1.0 - self.next()).ln()).sqrt() * (2.0 * std::f64::consts::PI * self.next()).cos()
    }
    fn unit(&mut self) -> Quaternion {
        normalize([self.normal(), self.normal(), self.normal(), self.normal()])
    }
}

fn normalize(q: Quaternion) -> Quaternion {
    let r = q.iter().map(|v| v * v).sum::<f64>().sqrt();
    q.map(|v| v / r)
}

// ---------- the sealed polynomials ----------

/// Value of a canonical integer ratio with arbitrarily many digits.
fn ratio(numerator: &str, denominator: &str) -> f64 {
    let split = |text: &str| -> (f64, i32) {
        let (sign, digits) = if let Some(rest) = text.strip_prefix('-') { (-1.0, rest) } else { (1.0, text) };
        let kept = digits.len().min(25);
        (sign * digits[..kept].parse::<f64>().unwrap(), (digits.len() - kept) as i32)
    };
    let ((a, i), (b, j)) = (split(numerator), split(denominator));
    a / b * 10f64.powi(i - j)
}

struct Table(Vec<([i32; 7], [f64; 6])>);

impl Table {
    fn read(path: &str) -> Self {
        let names = ["M", "Z", "U", "V", "U0", "V0"];
        let mut map: Vec<([i32; 7], [f64; 6])> = vec![];
        for line in fs::read_to_string(path).expect("table").lines().skip(1) {
            let f: Vec<&str> = line.split(',').collect();
            assert_eq!(f.len(), 10);
            let mut key = [0; 7];
            for i in 0..7 {
                key[i] = f[i].parse().unwrap();
            }
            if map.last().map(|(k, _)| *k != key).unwrap_or(true) {
                map.push((key, [0.0; 6]));
            }
            let slot = names.iter().position(|n| *n == f[7]).unwrap();
            map.last_mut().unwrap().1[slot] = ratio(f[8], f[9]);
        }
        Table(map)
    }

    fn evaluate(&self, x: &[Quaternion; 3]) -> [f64; 6] {
        let dot = |a: &Quaternion, b: &Quaternion| a[1] * b[1] + a[2] * b[2] + a[3] * b[3];
        let [a, b, c] = x;
        let volume = a[1] * (b[2] * c[3] - b[3] * c[2]) + a[2] * (b[3] * c[1] - b[1] * c[3]) + a[3] * (b[1] * c[2] - b[2] * c[1]);
        let arguments = [a[0], b[0], c[0], dot(a, b), dot(a, c), dot(b, c), volume];
        let mut powers = [[1.0; 6]; 7];
        for i in 0..7 {
            for k in 1..6 {
                powers[i][k] = powers[i][k - 1] * arguments[i];
            }
        }
        let mut out = [0.0; 6];
        for (e, c) in &self.0 {
            let t: f64 = (0..7).map(|i| powers[i][e[i] as usize]).product();
            for i in 0..6 {
                out[i] += c[i] * t;
            }
        }
        out
    }
}

/// Multistart pattern ascent; returns the best value and ancestor.
fn maximize(table: &Table, which: usize, seed: u64, starts: usize) -> (f64, [Quaternion; 3]) {
    let mut generator = Generator(seed);
    let mut best = (f64::MIN, [[1.0, 0.0, 0.0, 0.0]; 3]);
    for start in 0..starts {
        let mut x = if start < 8 {
            [0, 1, 2].map(|i| [if start >> i & 1 == 0 { 1.0 } else { -1.0 }, 0.0, 0.0, 0.0])
        } else {
            [generator.unit(), generator.unit(), generator.unit()]
        };
        let mut value = tests(&table.evaluate(&x))[which];
        let mut step = 0.5;
        while step > 1e-6 {
            let mut improved = false;
            for _ in 0..24 {
                let y = x.map(|q| normalize([0, 1, 2, 3].map(|k| q[k] + step * generator.normal())));
                let trial = tests(&table.evaluate(&y))[which];
                if trial > value {
                    value = trial;
                    x = y;
                    improved = true;
                }
            }
            if !improved {
                step *= 0.6;
            }
        }
        if value > best.0 {
            best = (value, x);
        }
    }
    best
}

fn central_ancestors() -> Vec<[Quaternion; 3]> {
    (0..8).map(|s| [0, 1, 2].map(|i| [if s >> i & 1 == 0 { 1.0 } else { -1.0 }, 0.0, 0.0, 0.0])).collect()
}

fn fixture() -> [Quaternion; 3] {
    [[0.2, 0.4, 0.4, 0.8], [0.4, 0.2, -0.8, 0.4], [0.4, -0.8, 0.4, 0.2]]
}

fn in_parallel<T: Send + Clone, F: Fn(usize) -> T + Sync>(count: usize, threads: usize, f: F) -> Vec<T> {
    let mut out: Vec<Option<T>> = vec![None; count];
    thread::scope(|scope| {
        let f = &f;
        let handles: Vec<_> = (0..threads)
            .map(|t| scope.spawn(move || (t..count).step_by(threads).map(|i| (i, f(i))).collect::<Vec<_>>()))
            .collect();
        for h in handles {
            for (i, v) in h.join().unwrap() {
                out[i] = Some(v);
            }
        }
    });
    out.into_iter().map(|v| v.unwrap()).collect()
}

// ---------- modes ----------

fn mode_moments(table: &Table, moments_path: &str) {
    let corner = Corner::physical(2, 16, true);
    println!("features {} invariants {} frame nodes {} shared nodes {}", corner.space.size, corner.invariants, corner.nonshared.len(), corner.shared.len());
    assert_eq!((corner.space.size, corner.invariants), (14, 99));
    let held: Vec<f64> = fs::read_to_string(moments_path)
        .expect("held-out")
        .lines()
        .skip(1)
        .map(|l| {
            let f: Vec<&str> = l.split(',').collect();
            ratio(f[1], f[2])
        })
        .collect();
    let mut points = vec![fixture()];
    points.extend(central_ancestors());
    let mut generator = Generator(20261222);
    for chart in 0..8usize {
        for _ in 0..8 {
            points.push([0, 1, 2].map(|i| {
                let mut q = generator.unit();
                q[0] = q[0].abs() * if chart >> i & 1 == 0 { 1.0 } else { -1.0 };
                q
            }));
        }
    }
    let values = in_parallel(points.len(), 2, |i| corner.moments(&points[i]));
    let difference = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(x, y)| (x - y).abs()).fold(0.0, f64::max);
    println!("fixture moments {:?}", values[0]);
    println!("fixture vs held-out exact   {:.3e}", difference(&values[0], &held));
    println!("fixture vs sealed polynomial {:.3e}", difference(&values[0], &table.evaluate(&points[0])));
    let mut worst = 0.0f64;
    for (i, x) in points.iter().enumerate() {
        let d = difference(&values[i], &table.evaluate(x));
        worst = worst.max(d);
        if i < 9 || d > 1e-11 {
            println!("point {i:3} difference {d:.3e} tests {:?}", tests(&values[i]));
        }
    }
    println!("P1 worst difference over {} ancestors {worst:.3e}: {}", points.len(), if worst <= 1e-11 { "PASS" } else { "FAIL" });
}

fn mode_search(table: &Table) {
    let bounds = [0.074, 0.245, 0.171];
    let results = in_parallel(12, 2, |i| maximize(table, i % 3, 77 + i as u64, 60));
    for which in 0..3 {
        let best = results.iter().enumerate().filter(|(i, _)| i % 3 == which).map(|(_, r)| r).max_by(|a, b| a.0.total_cmp(&b.0)).unwrap();
        let spread: Vec<String> = results.iter().enumerate().filter(|(i, _)| i % 3 == which).map(|(_, r)| format!("{:.9}", r.0)).collect();
        println!("{} sup found {:.9} bound {} {} runs {:?}", ["u", "ell", "S"][which], best.0, bounds[which], if best.0 <= bounds[which] { "PASS" } else { "FAIL" }, spread);
        println!("   ancestor {:?}", best.1);
        println!("   (e0,e,w0,w,u) {:?}", energies(&table.evaluate(&best.1)));
    }
}

fn mode_tail(table: &Table) {
    // K = 3 against K = 2 in the K = 3 feature space.
    let alpha = bessel_ratios(BETA, 4);
    let full: Vec<f64> = (0..4).map(|n| (n + 1) as f64 * alpha[n] * alpha[n]).collect();
    let mut cut = full.clone();
    cut[3] = 0.0;
    let high = Corner::new(3, BETA, [&full, &full, &full], 10, false);
    let low = Corner::new(3, BETA, [&cut, &cut, &cut], 10, false);
    let mut points = vec![fixture()];
    for i in [0usize, 1, 3, 7] {
        points.push(central_ancestors()[i]);
    }
    for which in 0..3 {
        points.push(maximize(table, which, 5, 40).1);
    }
    let mut generator = Generator(9);
    while points.len() < 12 {
        points.push([generator.unit(), generator.unit(), generator.unit()]);
    }
    let result = in_parallel(points.len(), 2, |i| {
        let (mut norm, mut mean, mut ratio_high, mut total) = (0.0f64, 0.0f64, 0.0, 0.0);
        for (g, w) in &high.shared {
            let a = high.row(&points[i], g);
            let b = low.row(&points[i], g);
            let d: Vec<f64> = a.iter().zip(&b).map(|(x, y)| x - y).collect();
            norm = norm.max(d.iter().map(|v| v * v).sum::<f64>().sqrt());
            mean = mean.max(high.mean(&d).abs());
            ratio_high += w * a.iter().map(|v| v * v).sum::<f64>();
            total += w * high.mean(&a);
        }
        (norm, mean, ratio_high, total)
    });
    let worst = result.iter().fold((0.0f64, 0.0f64), |s, r| (s.0.max(r.0), s.1.max(r.1)));
    for (i, r) in result.iter().enumerate() {
        println!("ancestor {i:2} max_g ||H3-H2|| {:.6e} max_g |mean| {:.6e} M3 {:.9}", r.0, r.1, r.3);
    }
    println!("P3 {:.6e} <= .002078 and {:.6e} <= .000424: {}", worst.0, worst.1, if worst.0 <= 0.002078 && worst.1 <= 0.000424 { "PASS" } else { "FAIL" });
}

fn mode_joined() {
    // K = 1: the exact projected six-chord ratio against N41 (16).
    let corner = Corner::physical(1, 8, true);
    let n = corner.space.size;
    let block = n * n * n;
    println!("features {n} invariants {}", corner.invariants);
    let conjugations: Vec<(Vec<f64>, f64)> = sphere_rule(0.0, 12)
        .iter()
        .map(|(r, w)| {
            // Matrix of Y -> r Y r^-1 on the monomials 1, Y_0..Y_3 in orthonormal coordinates.
            let mut raw = vec![0.0; n * n];
            let list: Vec<Exponent> = {
                let mut l = vec![[0; 4]; n];
                for (e, i) in &corner.space.index {
                    l[*i] = *e;
                }
                l
            };
            for (j, e) in list.iter().enumerate() {
                if e.iter().sum::<usize>() == 0 {
                    raw[j * n + j] = 1.0;
                } else {
                    let axis = e.iter().position(|&v| v == 1).unwrap();
                    for (i, f) in list.iter().enumerate() {
                        if f.iter().sum::<usize>() == 1 {
                            let source = f.iter().position(|&v| v == 1).unwrap();
                            let mut q = [0.0; 4];
                            q[source] = 1.0;
                            raw[i * n + j] = multiply(&multiply(r, &q), &inverse(r))[axis];
                        }
                    }
                }
            }
            // L^T R L^-T : solve column by column through the inverse of L^T.
            let l = &corner.space.lower;
            let mut inverse_transpose = vec![0.0; n * n];
            for c in 0..n {
                let mut v = vec![0.0; n];
                for i in (0..n).rev() {
                    let mut s = if i == c { 1.0 } else { 0.0 };
                    for k in i + 1..n {
                        s -= l[k * n + i] * v[k];
                    }
                    v[i] = s / l[i * n + i];
                }
                for i in 0..n {
                    inverse_transpose[i * n + c] = v[i];
                }
            }
            let mut out = vec![0.0; n * n];
            for i in 0..n {
                for j in 0..n {
                    for a in i..n {
                        for b in 0..n {
                            out[i * n + j] += l[a * n + i] * raw[a * n + b] * inverse_transpose[b * n + j];
                        }
                    }
                }
            }
            (out, *w)
        })
        .collect();
    let rotate = |matrix: &[f64], r: &[f64]| -> Vec<f64> {
        // Apply r to each of the six chord indices of a block x block matrix.
        let mut current = matrix.to_vec();
        let total = block * block;
        let mut stride = 1;
        for _ in 0..6 {
            let mut next = vec![0.0; total];
            for base in 0..total {
                if base / stride % n == 0 {
                    for i in 0..n {
                        let mut s = 0.0;
                        for j in 0..n {
                            s += r[i * n + j] * current[base + j * stride];
                        }
                        next[base + i * stride] = s;
                    }
                }
            }
            current = next;
            stride *= n;
        }
        current
    };
    let mut generator = Generator(31);
    let mut pairs: Vec<[[Quaternion; 3]; 2]> = vec![];
    for a in [0usize, 1, 3, 7] {
        for b in [0usize, 7] {
            pairs.push([central_ancestors()[a], central_ancestors()[b]]);
        }
    }
    for _ in 0..40 {
        pairs.push([[generator.unit(), generator.unit(), generator.unit()], [generator.unit(), generator.unit(), generator.unit()]]);
    }
    let result = in_parallel(pairs.len(), 2, |index| {
        let [xa, xb] = &pairs[index];
        let mut joined = vec![0.0; block * block];
        for (g, w) in &corner.shared {
            let (a, b) = (corner.row(xa, g), corner.row(xb, g));
            for i in 0..block {
                for j in 0..block {
                    joined[i * block + j] += w * a[i] * b[j];
                }
            }
        }
        let mut projected = vec![0.0; block * block];
        for (r, w) in &conjugations {
            for (y, v) in projected.iter_mut().zip(rotate(&joined, r)) {
                *y += w * v;
            }
        }
        let c = &corner.space.constant;
        let unit: Vec<f64> = (0..block).map(|i| c[i / (n * n)] * c[i / n % n] * c[i % n]).collect();
        let mut mean = 0.0;
        for i in 0..block {
            for j in 0..block {
                mean += unit[i] * unit[j] * projected[i * block + j];
            }
        }
        let square: f64 = projected.iter().map(|v| v * v).sum();
        let open: f64 = joined.iter().map(|v| v * v).sum();
        let direct = square / (mean * mean) - 1.0;
        let [ea, eb] = [energies(&corner.moments(xa)), energies(&corner.moments(xb))];
        let s = |v: f64| v.max(0.0).sqrt();
        let axis_a = s(ea[0]) + s(eb[4] * ea[2]);
        let axis_b = s(eb[0]) + s(ea[4] * eb[2]);
        let b = s(ea[0] * eb[0] + (ea[1] - ea[0]) * (eb[1] - eb[0]) / 3.0);
        let j = s(ea[2] * eb[2] + (ea[3] - ea[2]) * (eb[3] - eb[2]) / 3.0);
        let bound = (axis_a * axis_a + axis_b * axis_b + (b + j) * (b + j)) / (1.0 - s(ea[4] * eb[4])).powi(2);
        (direct, open / (mean * mean) - 1.0, bound)
    });
    let mut worst = 0.0f64;
    for (i, (direct, open, bound)) in result.iter().enumerate() {
        worst = worst.max(direct / bound);
        if i < 8 || direct > bound {
            println!("pair {i:2} projected {direct:.6} open {open:.6} bound (16) {bound:.6}");
        }
    }
    let top = result.iter().map(|r| r.0).fold(0.0, f64::max);
    println!("P4 largest projected ratio {top:.6}, largest ratio direct/bound {worst:.4}: {}", if worst <= 1.0 { "PASS" } else { "FAIL" });
}

fn mode_haar() {
    let alpha = bessel_ratios(BETA, 12);
    let magnetic = bessel_ratios(BETA, 12);
    let r = |n: usize, m: usize| -> f64 {
        let low = n.abs_diff(m);
        (low..=n + m).step_by(2).map(|j| (j + 1) as f64 * alpha[j] * alpha[j]).sum::<f64>() / ((n + 1) * (m + 1)) as f64
    };
    let g_entry = |n: usize, m: usize| -> f64 { (n.abs_diff(m)..=n + m).step_by(2).map(|j| (j + 1) as f64 * magnetic[j]).sum() };
    let single = |n: usize| -> Vec<f64> { (0..3).map(|k| if k == n { (n + 1) as f64 * alpha[n] * alpha[n] } else { 0.0 }).collect() };
    let labels: Vec<[usize; 3]> = (0..27).map(|i| [i / 9, i / 3 % 3, i % 3]).collect();
    let weight = |l: &[usize; 3]| l.iter().map(|&n| (n + 1) as f64 * alpha[n] * alpha[n]).product::<f64>();
    let gamma = |l: &[usize; 3]| weight(l) * (r(l[0], l[2]) * r(l[1], l[2])).sqrt();
    let mut generator = Generator(4);
    let points: Vec<([Quaternion; 3], Quaternion)> = (0..6).map(|_| ([generator.unit(), generator.unit(), generator.unit()], generator.unit())).collect();
    let (mut worst_norm, mut worst_pair) = (0.0f64, 0.0f64);
    for magnetic_on in [false, true] {
        let corners: Vec<Corner> = labels
            .iter()
            .map(|l| {
                let w = [single(l[0]), single(l[1]), single(l[2])];
                Corner::new(2, if magnetic_on { BETA } else { 0.0 }, [&w[0], &w[1], &w[2]], 0, false)
            })
            .collect();
        for (x, g) in &points {
            let rows: Vec<Vec<f64>> = corners.iter().map(|c| c.row(x, g)).collect();
            for i in 0..27 {
                if !magnetic_on {
                    let norm: f64 = rows[i].iter().map(|v| v * v).sum();
                    worst_norm = worst_norm.max((norm / gamma(&labels[i]).powi(2) - 1.0).abs());
                } else {
                    for j in 0..27 {
                        let inner: f64 = rows[i].iter().zip(&rows[j]).map(|(a, b)| a * b).sum();
                        let bound = gamma(&labels[i]) * gamma(&labels[j]) * (0..3).map(|k| g_entry(labels[i][k], labels[j][k])).product::<f64>();
                        worst_pair = worst_pair.max(inner.abs() / bound);
                    }
                }
            }
        }
    }
    println!("P5 worst relative deviation from C0r (1): {worst_norm:.3e}: {}", if worst_norm <= 1e-12 { "PASS" } else { "FAIL" });
    println!("P6 largest |<F,W F'>| / bound: {worst_pair:.6}: {}", if worst_pair <= 1.0 + 1e-12 { "PASS" } else { "FAIL" });
    // The K = 2 tail sums themselves, with labels to 11.
    let list: Vec<[usize; 3]> = (0..6usize.pow(3)).map(|i| [i / 36, i / 6 % 6, i % 6]).collect();
    let (mut btt, mut mt) = (0.0, 0.0);
    for l in list.iter().filter(|l| l.iter().any(|&n| n > 2)) {
        mt += gamma(l) * (0..3).map(|k| g_entry(0, l[k])).product::<f64>();
        for m in list.iter().filter(|m| m.iter().any(|&n| n > 2)) {
            btt += gamma(l) * gamma(m) * (0..3).map(|k| g_entry(l[k], m[k])).product::<f64>();
        }
    }
    println!("K=2 allowances, labels to 5: h = {:.9} (claimed < .002078), m = {:.9} (claimed < .000424)", f64::sqrt(btt), mt);
}

// ---------- P7: identity of the whole table ----------

fn identity_ancestors() -> Vec<[Quaternion; 3]> {
    let mut generator = Generator(1359);
    (0..1359).map(|_| [generator.unit(), generator.unit(), generator.unit()]).collect()
}

/// Differences of the two evaluations at ancestors first..last, one line each.
fn mode_differences(table: &Table, first: usize, last: usize, threads: usize) {
    let corner = Corner::physical(2, 16, true);
    let points = identity_ancestors();
    let rows = in_parallel(last - first, threads, |i| {
        let (a, b) = (corner.moments(&points[first + i]), table.evaluate(&points[first + i]));
        [0, 1, 2, 3, 4, 5].map(|k| a[k] - b[k])
    });
    for (i, r) in rows.iter().enumerate() {
        println!("{} {}", first + i, r.map(|v| format!("{v:e}")).join(" "));
    }
}

fn mode_identity(paths: &[String], threads: usize) {
    let dimension = 1359;
    let points = identity_ancestors();
    let mut differences = vec![[f64::NAN; 6]; dimension];
    for path in paths {
        for line in fs::read_to_string(path).expect("differences").lines() {
            let f: Vec<&str> = line.split(' ').collect();
            differences[f[0].parse::<usize>().unwrap()] = std::array::from_fn(|k| f[k + 1].parse().unwrap());
        }
    }
    assert!(differences.iter().flatten().all(|v| v.is_finite()), "missing ancestors");
    let largest = differences.iter().flatten().fold(0.0f64, |s, v| s.max(v.abs()));
    println!("largest pointwise difference over {dimension} ancestors {largest:.3e}");
    // Conjugations r and -r agree, so only half of the angular nodes are needed.
    let rule: Vec<(Quaternion, f64)> = sphere_rule(0.0, 24)
        .into_iter()
        .filter(|(q, _)| q[0] > -1e-12)
        .map(|(q, w)| (q, if q[0] > 1e-12 { 2.0 * w } else { w }))
        .collect();
    let total: f64 = rule.iter().map(|r| r.1).sum();
    assert!((total - 1.0).abs() < 1e-12);
    let c = character_polynomial(&[1.0, 2.0, 3.0, 4.0, 5.0]);
    let kernel = |t: f64| (((c[4] * t + c[3]) * t + c[2]) * t + c[1]) * t + c[0];
    let rows: Vec<Vec<f64>> = in_parallel(dimension, threads, |i| {
        let mut row = vec![0.0; dimension];
        for (r, w) in &rule {
            let back = inverse(r);
            let x = points[i].map(|q| multiply(&multiply(&back, &q), r));
            for j in 0..=i {
                let mut value = *w;
                for k in 0..3 {
                    let y = &points[j][k];
                    value *= kernel(x[k][0] * y[0] + x[k][1] * y[1] + x[k][2] * y[2] + x[k][3] * y[3]);
                }
                row[j] += value;
            }
        }
        row
    });
    let lower = cholesky(&rows.concat(), dimension);
    let smallest = (0..dimension).map(|i| lower[i * dimension + i]).fold(f64::MAX, f64::min);
    println!("kernel matrix factored, smallest pivot {smallest:.3e}");
    let mut worst = 0.0f64;
    for k in 0..6 {
        let mut y = vec![0.0; dimension];
        for i in 0..dimension {
            let mut s = differences[i][k];
            for j in 0..i {
                s -= lower[i * dimension + j] * y[j];
            }
            y[i] = s / lower[i * dimension + i];
        }
        let norm = y.iter().map(|v| v * v).sum::<f64>().sqrt();
        let bound = 55f64.powf(1.5) * norm;
        worst = worst.max(bound);
        println!("moment {} L2 norm of the difference {norm:.3e} uniform bound {bound:.3e}", ["M", "Z", "U", "V", "U0", "V0"][k]);
    }
    println!("P7 uniform bound {worst:.3e}: {}", if worst < 1e-6 { "PASS" } else { "FAIL" });
}

// ---------- P8: sign cover on orthant boxes ----------

const SIDE: usize = 9;
const CELLS: usize = 531441;

/// Dense power coefficients in (s,u,v,w,z,h), last variable fastest.
fn chart_polynomial(terms: &HashMap<[i32; 7], f64>, chart: usize) -> Vec<f64> {
    let binomial = |n: usize, k: usize| -> f64 { (0..k).map(|i| (n - i) as f64 / (i + 1) as f64).product() };
    // (1-r)^a (1+r)^b in powers of r = sum of squares of the group.
    let radial = |a: usize, b: usize| -> Vec<f64> {
        let mut out = vec![0.0; a + b + 1];
        for i in 0..=a {
            for j in 0..=b {
                out[i + j] += binomial(a, i) * binomial(b, j) * if i % 2 == 0 { 1.0 } else { -1.0 };
            }
        }
        out
    };
    let mut out = vec![0.0; CELLS];
    for (e, coefficient) in terms {
        let e = e.map(|v| v as usize);
        let weight = [e[0] + e[3] + e[4] + e[6], e[1] + e[3] + e[5] + e[6], e[2] + e[4] + e[5] + e[6]];
        assert!(weight.iter().all(|&w| w <= 4));
        let sign: f64 = (0..3).map(|i| if chart >> i & 1 == 1 && e[i] % 2 == 1 { -1.0 } else { 1.0 }).product();
        let scale = coefficient * sign * 4f64.powi((e[3] + e[4] + e[5]) as i32) * 8f64.powi(e[6] as i32);
        let first = radial(e[0], 4 - weight[0]);
        let second = radial(e[1], 4 - weight[1]);
        let third = radial(e[2], 4 - weight[2]);
        for j in 0..=e[5] {
            let c = scale * binomial(e[5], j);
            for (i1, a) in first.iter().enumerate() {
                let s = 2 * i1 + e[3] + e[4] + e[6];
                for (i2, b) in second.iter().enumerate() {
                    for k in 0..=i2 {
                        let u = 2 * k + e[3] + e[5] - j;
                        let v = 2 * (i2 - k) + j + e[6];
                        let cb = c * a * b * binomial(i2, k);
                        let head = ((s * SIDE + u) * SIDE + v) * SIDE;
                        for (i3, d) in third.iter().enumerate() {
                            for l in 0..=i3 {
                                for m in 0..=i3 - l {
                                    let w = 2 * l + e[4] + e[5] - j;
                                    let z = 2 * m + j;
                                    let h = 2 * (i3 - l - m) + e[6];
                                    out[((head + w) * SIDE + z) * SIDE + h] += cb * d * binomial(i3, l) * binomial(i3 - l, m);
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

/// Sum of all absolute contributions to the chart coefficients: each group factor at (1,...,1)
/// with all signs positive, so 1+r = 1+d for a group of d variables.
fn absolute_sum(terms: &HashMap<[i32; 7], f64>) -> f64 {
    terms
        .iter()
        .map(|(e, c)| {
            let w = [e[0] + e[3] + e[4] + e[6], e[1] + e[3] + e[5] + e[6], e[2] + e[4] + e[5] + e[6]];
            let radial: f64 = (0..3).map(|i| ((i + 2) as f64).powi(e[i] + 4 - w[i])).product();
            c.abs() * radial * 4f64.powi(e[3] + e[4]) * 8f64.powi(e[5] + e[6])
        })
        .sum()
}

const STRIDES: [usize; 6] = [59049, 6561, 729, 81, 9, 1];

fn power_to_bernstein(p: &mut [f64]) {
    let binomial = |n: usize, k: usize| -> f64 { (0..k).map(|i| (n - i) as f64 / (i + 1) as f64).product() };
    let mut matrix = [[0.0; SIDE]; SIDE];
    for k in 0..SIDE {
        for j in 0..=k {
            matrix[k][j] = binomial(k, j) / binomial(8, j);
        }
    }
    for &stride in &STRIDES {
        for base in 0..CELLS {
            if base / stride % SIDE == 0 {
                let line: [f64; SIDE] = std::array::from_fn(|j| p[base + j * stride]);
                for k in 0..SIDE {
                    p[base + k * stride] = (0..=k).map(|j| matrix[k][j] * line[j]).sum();
                }
            }
        }
    }
}

fn bisect(p: &[f64], stride: usize) -> (Vec<f64>, Vec<f64>) {
    let (mut left, mut right) = (vec![0.0; CELLS], vec![0.0; CELLS]);
    for base in 0..CELLS {
        if base / stride % SIDE == 0 {
            let mut line: [f64; SIDE] = std::array::from_fn(|j| p[base + j * stride]);
            left[base] = line[0];
            right[base + 8 * stride] = line[8];
            for level in 1..SIDE {
                for j in 0..SIDE - level {
                    line[j] = 0.5 * (line[j] + line[j + 1]);
                }
                left[base + level * stride] = line[0];
                right[base + (8 - level) * stride] = line[8 - level];
            }
        }
    }
    (left, right)
}

/// Accepted leaves, deepest level and smallest accepted coefficient; None if the depth limit is reached.
fn cover(p: Vec<f64>, tolerance: f64, depth: usize, limit: usize) -> Option<(usize, usize, f64)> {
    let least = p.iter().cloned().fold(f64::MAX, f64::min);
    if least > tolerance {
        return Some((1, depth, least));
    }
    // A corner coefficient is a value: a nonpositive one is a genuine failure.
    let corner = (0..64usize).map(|m| p[(0..6).map(|i| if m >> i & 1 == 1 { 8 * STRIDES[i] } else { 0 }).sum::<usize>()]).fold(f64::MAX, f64::min);
    if depth == limit || corner <= 0.0 {
        return None;
    }
    // Split the variable with the largest total second difference.
    let best = (0..6)
        .max_by(|&a, &b| {
            let bend = |i: usize| -> f64 {
                let stride = STRIDES[i];
                (0..CELLS).filter(|c| c / stride % SIDE < 7).map(|c| (p[c] - 2.0 * p[c + stride] + p[c + 2 * stride]).abs()).fold(0.0, f64::max)
            };
            bend(a).total_cmp(&bend(b))
        })
        .unwrap();
    let (left, right) = bisect(&p, STRIDES[best]);
    drop(p);
    let a = cover(left, tolerance, depth + 1, limit)?;
    let b = cover(right, tolerance, depth + 1, limit)?;
    Some((a.0 + b.0, a.1.max(b.1), a.2.min(b.2)))
}

/// Uniform lower bounds for the mean M itself, which has degree 4 and needs no square.
fn mode_cover_mean(table: &Table, threads: usize) {
    let epsilon = 2e-14;
    for floor in [0.5605, 0.70] {
        let mut terms: HashMap<[i32; 7], f64> = table.0.iter().filter(|(_, c)| c[0] != 0.0).map(|(e, c)| (*e, c[0])).collect();
        let mut absolute: HashMap<[i32; 7], f64> = terms.iter().map(|(e, c)| (*e, c.abs())).collect();
        *terms.entry([0; 7]).or_insert(0.0) -= floor + epsilon;
        *absolute.entry([0; 7]).or_insert(0.0) += floor + epsilon;
        let rounding = 2e5 * 2f64.powi(-53) * absolute_sum(&absolute);
        let charts: Vec<Vec<f64>> = in_parallel(8, threads, |chart| chart_polynomial(&terms, chart));
        let result = in_parallel(128, threads, |index| {
            let mut p = charts[index / 16].clone();
            for (bit, axis) in [1usize, 3, 4, 5].iter().enumerate() {
                if (index % 16) >> bit & 1 == 1 {
                    for c in 0..CELLS {
                        if c / STRIDES[*axis] % SIDE % 2 == 1 {
                            p[c] = -p[c];
                        }
                    }
                }
            }
            power_to_bernstein(&mut p);
            cover(p, 2.0 * rounding, 0, 12)
        });
        let accepted = result.iter().flatten().count();
        let leaves: usize = result.iter().flatten().map(|r| r.0).sum();
        let least = result.iter().flatten().map(|r| r.2).fold(f64::MAX, f64::min);
        println!(
            "M >= {floor}: roots accepted {accepted}/128 leaves {leaves} least coefficient {least:.3e} rounding bound {rounding:.1e}: {}",
            if accepted == 128 { "PASS" } else { "FAIL" }
        );
    }
}

fn mode_cover(table: &Table, tight: bool, threads: usize) {
    let epsilon = 2e-14;
    let mut square: HashMap<[i32; 7], f64> = HashMap::new();
    let mean: Vec<([i32; 7], f64)> = table.0.iter().filter(|(_, c)| c[0] != 0.0).map(|(e, c)| (*e, if *e == [0; 7] { c[0] - epsilon } else { c[0] })).collect();
    for (e, a) in &mean {
        for (f, b) in &mean {
            *square.entry(std::array::from_fn(|i| e[i] + f[i])).or_insert(0.0) += a * b;
        }
    }
    // Each test: threshold on M^2, coefficients of (Z,U,V,U0,V0).
    let list: Vec<(&str, f64, [f64; 5])> = if tight {
        // S' = 2.4165 (U0-1) + .93025 (V0-U0-Z+1) + .0579 (V-V0), in units of M^2.
        vec![
            ("u", 1.057, [-1.0, 0.0, 0.0, 0.0, 0.0]),
            ("ell", 0.094, [1.0, 0.0, -0.6, 0.0, -0.4]),
            ("S'", 0.084 + 2.4165 - 0.93025, [0.93025, 0.0, -0.0579, -(2.4165 - 0.93025), -(0.93025 - 0.0579)]),
        ]
    } else {
        vec![
            ("u", 1.074, [-1.0, 0.0, 0.0, 0.0, 0.0]),
            ("ell", 0.245, [1.0, 0.0, -0.6, 0.0, -0.4]),
            ("S", 1.921, [1.0, 0.0, -0.15, -1.75, -0.85]),
        ]
    };
    for (name, threshold, weights) in &list {
        let mut terms: HashMap<[i32; 7], f64> = square.iter().map(|(e, c)| (*e, threshold * c)).collect();
        for (e, c) in &table.0 {
            let v: f64 = (0..5).map(|k| weights[k] * c[k + 1]).sum();
            if v != 0.0 {
                *terms.entry(*e).or_insert(0.0) += v;
            }
        }
        *terms.entry([0; 7]).or_insert(0.0) -= epsilon * weights.iter().map(|w| w.abs()).sum::<f64>();
        let charts: Vec<Vec<f64>> = in_parallel(8, threads, |chart| chart_polynomial(&terms, chart));
        let sizes: Vec<f64> = charts.iter().map(|p| p.iter().map(|v| v.abs()).sum()).collect();
        // Direct comparison of the chart polynomial with the invariant form at random points.
        let mut generator = Generator(8);
        let mut mismatch = 0.0f64;
        for (chart, p) in charts.iter().enumerate() {
            for _ in 0..3 {
                let y: [f64; 6] = std::array::from_fn(|i| if i == 0 || i == 2 { 0.7 * generator.next() } else { 1.4 * generator.next() - 0.7 });
                let value: f64 = (0..CELLS).filter(|&c| p[c] != 0.0).map(|c| p[c] * (0..6).map(|i| y[i].powi((c / STRIDES[i] % SIDE) as i32)).product::<f64>()).sum();
                let vectors = [[y[0], 0.0, 0.0], [y[1], y[2], 0.0], [y[3], y[4], y[5]]];
                let mut clear = 1.0;
                let x: [Quaternion; 3] = std::array::from_fn(|i| {
                    let r: f64 = vectors[i].iter().map(|v| v * v).sum();
                    clear *= (1.0 + r).powi(4);
                    let sign = if chart >> i & 1 == 1 { -1.0 } else { 1.0 };
                    [sign * (1.0 - r) / (1.0 + r), 2.0 * vectors[i][0] / (1.0 + r), 2.0 * vectors[i][1] / (1.0 + r), 2.0 * vectors[i][2] / (1.0 + r)]
                });
                let m = table.evaluate(&x);
                let direct = threshold * (m[0] - epsilon).powi(2) + (0..5).map(|k| weights[k] * m[k + 1]).sum::<f64>() - epsilon * weights.iter().map(|w| w.abs()).sum::<f64>();
                mismatch = mismatch.max((value - clear * direct).abs() / clear);
            }
        }
        let result = in_parallel(128, threads, |index| {
            let (chart, orthant) = (index / 16, index % 16);
            let mut p = charts[chart].clone();
            for (bit, axis) in [1usize, 3, 4, 5].iter().enumerate() {
                if orthant >> bit & 1 == 1 {
                    for c in 0..CELLS {
                        if c / STRIDES[*axis] % SIDE % 2 == 1 {
                            p[c] = -p[c];
                        }
                    }
                }
            }
            power_to_bernstein(&mut p);
            cover(p, 1e-9 * sizes[chart], 0, 24)
        });
        // A priori rounding bound: at most 2e5 rounded operations enter a coefficient, each relative
        // 2^-53, and every intermediate is bounded by the same expression with absolute values.
        let mut absolute: HashMap<[i32; 7], f64> = HashMap::new();
        for (e, a) in &mean {
            for (f, b) in &mean {
                *absolute.entry(std::array::from_fn(|i| e[i] + f[i])).or_insert(0.0) += threshold * (a * b).abs();
            }
        }
        for (e, c) in &table.0 {
            *absolute.entry(*e).or_insert(0.0) += (0..5).map(|k| (weights[k] * c[k + 1]).abs()).sum::<f64>();
        }
        let rounding = 2e5 * 2f64.powi(-53) * absolute_sum(&absolute);
        let accepted = result.iter().flatten().count();
        let leaves: usize = result.iter().flatten().map(|r| r.0).sum();
        let depth = result.iter().flatten().map(|r| r.1).max().unwrap_or(0);
        let least = result.iter().flatten().map(|r| r.2).fold(f64::MAX, f64::min);
        println!(
            "{name}: roots accepted {accepted}/128 leaves {leaves} depth {depth} least coefficient {least:.3e} rounding bound {rounding:.1e} tolerance {:.1e} chart mismatch {mismatch:.1e}: {}",
            1e-9 * sizes.iter().cloned().fold(0.0, f64::max),
            if accepted == 128 && least > rounding { "PASS" } else { "FAIL" }
        );
    }
}

fn main() {
    let arguments: Vec<String> = env::args().collect();
    match arguments.get(1).map(String::as_str) {
        Some("moments") => mode_moments(&Table::read(&arguments[2]), &arguments[3]),
        Some("search") => mode_search(&Table::read(&arguments[2])),
        Some("tail") => mode_tail(&Table::read(&arguments[2])),
        Some("joined") => mode_joined(),
        Some("differences") => mode_differences(&Table::read(&arguments[2]), arguments[3].parse().unwrap(), arguments[4].parse().unwrap(), 4),
        Some("identity") => mode_identity(&arguments[2..], 6),
        Some("cover-mean") => mode_cover_mean(&Table::read(&arguments[2]), 4),
        Some("cover") => mode_cover(&Table::read(&arguments[2]), false, 4),
        Some("cover-tight") => mode_cover(&Table::read(&arguments[2]), true, 4),
        Some("haar") => mode_haar(),
        _ => eprintln!("usage: ym_n41f11x_audit moments|search|tail|joined|haar|identity|cover|cover-tight [invariant.csv [moments.csv]]"),
    }
}
