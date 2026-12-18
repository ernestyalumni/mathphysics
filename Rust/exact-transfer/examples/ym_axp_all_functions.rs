//! YM-AXP: fixed-product conditional expectations on a ring of cells. A dense test, over all
//! functions, of the two-end norm formula and of the layer recursion, and the averaged constant
//! of a hidden-variable analog. The registered design is
//! `docs/plans/yang-mills-mass-gap/ledger/evidence/YM-AXP/registration.md`.
//!
//! Setting. A ring of N cells carries independent signs x_i = +-1 of mean m = tau^4, with
//! t = -ln m and product law mu(x) = prod_i (1 + m x_i)/2. A configuration is an integer in
//! 0..2^N; bit i set means x_i = -1. Every operator T is self-adjoint on L^2(mu) and is stored
//! as the symmetric matrix S(x,x') = sqrt(mu(x)) T(x,x') / sqrt(mu(x')), which has the same
//! eigenvalues; a function F is the vector sqrt(mu(x)) F(x).
//!
//! For a set W of cells, z_W is the product of the signs in W and E_W is the conditional
//! expectation given the signs outside W and z_W. Its matrix S_W is the orthogonal projection
//! with entries sqrt(mu(x) mu(x')) / Z_class on each class (same signs outside W, same z_W).
//! With W(y,s) = {y, ..., y+s-1} mod N, PHI_s = sum_y (I - S_{W(y,s)}), and
//!   rho_s  = sinh(t) / sinh((s-1) t),    rho2_s = sinh(2t) / sinh((s-2) t),
//!   Gamma_2 = 1,  Gamma_s = 1 + (1 - rho_s)^2 Gamma_{s-1}.
//!
//! Model A (no hidden variables)
//!   A1  smallest eigenvalue of (PHI_{s-1} - PHI_{s-2}) - (1 - rho_s)^2 (PHI_s - PHI_{s-1})
//!   A2  smallest eigenvalue of (PHI_{s-2} - PHI_{s-4}) - (1 - rho2_s)^2 (PHI_s - PHI_{s-2})
//!   A3  kappa_s = sup_F <F,(PHI_s - PHI_{s-1})F> / <F,(PHI_{s-1} - PHI_{s-2})F>
//!   A4  r_s = sup_F <F,(PHI_s - PHI_{s-1})F> / <F,PHI_s F>, all functions and linear functions
//!   A5  the norm of (S_I - S_R)(S_{I'} - S_R) for R = L u J u L', I = J u L', I' = L u J
//!
//! Model B (hidden variables). Each cell has two independent signs e, e' of mean tau^2 and
//! x = e e'. For a window R with cut set C (B1: both end cells; B2: the left end cell) and
//! interior I = R minus C, M_R F = E[ E[F | signs outside R, z_R, e_C] | x ]. The leak of the
//! window is SM_R - S_R and its denominator is I - S_R.
//!   B-win    sup of leak / denominator for one window
//!   B-all    sup of (sum of the leaks over the N windows) / PHI_s, all functions
//!   B-lin    the same over linear functions
//!   B-crude  sup of (PHI_s - PHI_{|I|}) / PHI_s
//!
//! Validations: V1 the limit of a negligible constraint at tau = 1/2; V2 the rare-flip limit of
//! the two-end norm at tau = 0.999; V3 a window variance at N = 4 against brute force.
//!
//! Suprema of ratios of quadratic forms are generalized eigenvalue problems: the denominator is
//! diagonalized, eigenvalues below 1e-10 of the largest are dropped, and the numerator is
//! checked to vanish on the dropped directions. The linear algebra is dense f64 and written
//! here: Householder tridiagonalization with implicit QL iteration, and cyclic Jacobi as an
//! independent solver. The relative residual and the orthogonality defect of every
//! eigen-decomposition with vectors are tracked and reported in the summary.
//!
//! Usage: ym_axp_all_functions [N] [tau | all] [ql | jacobi]
//! Defaults: N = 8, tau in {0.5, 0.9, 0.99, 0.999}, solver ql; N from 3 to 10. With a single
//! coupling, V1 and V2 are still evaluated at their own couplings. Progress goes to standard
//! error and the report to standard output. The exit code is 1 if any line is tagged FAIL.

use std::env;
use std::process;
use std::time::Instant;

/// Registered tolerance of the pass criteria.
const TOLERANCE: f64 = 1e-9;
/// Tolerance of identities that hold up to rounding.
const ROUNDING: f64 = 1e-12;
/// Eigenvalues of a denominator form below this multiple of its largest eigenvalue are dropped.
const KEEP_RATIO: f64 = 1e-10;
/// Bound on the numerator form on the dropped directions.
const DROPPED_LIMIT: f64 = 1e-8;
/// Bound on the relative residual and the orthogonality defect of every eigen-decomposition.
const SOLVER_LIMIT: f64 = 1e-11;
/// Up to this dimension every eigenvalue computation also computes and checks the eigenvectors.
const VERIFY_DIMENSION: usize = 512;
/// Stopping rule of cyclic Jacobi: off-diagonal norm relative to the Frobenius norm.
const JACOBI_RATIO: f64 = 1e-13;
/// Couplings of the registered design.
const REGISTERED_COUPLINGS: [f64; 4] = [0.5, 0.9, 0.99, 0.999];
/// Coupling of validation V1.
const NEGLIGIBLE_CONSTRAINT_COUPLING: f64 = 0.5;
/// Coupling of validation V2.
const RARE_FLIP_COUPLING: f64 = 0.999;

// ---------------------------------------------------------------------------------------------
// Dense helpers. Matrices are flat, row-major, n x n.
// ---------------------------------------------------------------------------------------------

/// Maximum that propagates NaN, so that a failed computation cannot pass a criterion.
fn worst(a: f64, b: f64) -> f64 {
    if a.is_nan() || b.is_nan() {
        f64::NAN
    } else {
        a.max(b)
    }
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    let mut partial = [0.0f64; 4];
    let chunks_a = a.chunks_exact(4);
    let chunks_b = b.chunks_exact(4);
    let rest_a = chunks_a.remainder();
    let rest_b = chunks_b.remainder();
    for (x, y) in chunks_a.zip(chunks_b) {
        for k in 0..4 {
            partial[k] += x[k] * y[k];
        }
    }
    let mut total = (partial[0] + partial[1]) + (partial[2] + partial[3]);
    for (x, y) in rest_a.iter().zip(rest_b) {
        total += x * y;
    }
    total
}

fn identity(n: usize) -> Vec<f64> {
    let mut a = vec![0.0; n * n];
    for i in 0..n {
        a[i * n + i] = 1.0;
    }
    a
}

/// alpha a + beta b.
fn combine(alpha: f64, a: &[f64], beta: f64, b: &[f64]) -> Vec<f64> {
    a.iter().zip(b).map(|(x, y)| alpha * x + beta * y).collect()
}

/// The product a b; zero entries of a are skipped (the matrices here are block-sparse).
fn multiply(a: &[f64], b: &[f64], n: usize) -> Vec<f64> {
    let mut c = vec![0.0; n * n];
    for i in 0..n {
        let row_a = &a[i * n..(i + 1) * n];
        let row_c = &mut c[i * n..(i + 1) * n];
        for (k, &entry) in row_a.iter().enumerate() {
            if entry == 0.0 {
                continue;
            }
            let row_b = &b[k * n..(k + 1) * n];
            for (target, &value) in row_c.iter_mut().zip(row_b) {
                *target += entry * value;
            }
        }
    }
    c
}

/// The Gram matrix a^T a.
fn gram(a: &[f64], n: usize) -> Vec<f64> {
    let mut c = vec![0.0; n * n];
    for k in 0..n {
        let row = &a[k * n..(k + 1) * n];
        for (i, &entry) in row.iter().enumerate() {
            if entry == 0.0 {
                continue;
            }
            let row_c = &mut c[i * n..(i + 1) * n];
            for (target, &value) in row_c.iter_mut().zip(row) {
                *target += entry * value;
            }
        }
    }
    c
}

fn apply_into(a: &[f64], x: &[f64], n: usize, out: &mut [f64]) {
    for i in 0..n {
        out[i] = dot(&a[i * n..(i + 1) * n], x);
    }
}

fn max_abs_difference(a: &[f64], b: &[f64]) -> f64 {
    let mut largest = 0.0;
    for (x, y) in a.iter().zip(b) {
        largest = worst(largest, (x - y).abs());
    }
    largest
}

/// max |a_ij - a_ji|.
fn asymmetry(a: &[f64], n: usize) -> f64 {
    let mut largest = 0.0;
    for i in 0..n {
        for j in (i + 1)..n {
            largest = worst(largest, (a[i * n + j] - a[j * n + i]).abs());
        }
    }
    largest
}

/// (a + a^T)/2.
fn symmetrized(a: &[f64], n: usize) -> Vec<f64> {
    let mut c = vec![0.0; n * n];
    for i in 0..n {
        for j in 0..n {
            c[i * n + j] = 0.5 * (a[i * n + j] + a[j * n + i]);
        }
    }
    c
}

/// The form a restricted to the span of the given vectors: entries v_i . (a v_j).
fn restrict(a: &[f64], basis: &[Vec<f64>], n: usize) -> Vec<f64> {
    let size = basis.len();
    let mut restricted = vec![0.0; size * size];
    let mut image = vec![0.0; n];
    for j in 0..size {
        apply_into(a, &basis[j], n, &mut image);
        for i in 0..size {
            restricted[i * size + j] = dot(&basis[i], &image);
        }
    }
    symmetrized(&restricted, size)
}

// ---------------------------------------------------------------------------------------------
// Symmetric eigen-solvers.
// ---------------------------------------------------------------------------------------------

/// Eigenvalues in ascending order; `vectors[j * n..(j + 1) * n]` is the unit eigenvector of
/// `values[j]` (empty when only eigenvalues were requested).
struct Eigen {
    n: usize,
    values: Vec<f64>,
    vectors: Vec<f64>,
}

impl Eigen {
    fn vector(&self, j: usize) -> &[f64] {
        &self.vectors[j * self.n..(j + 1) * self.n]
    }
}

/// Householder reduction of a symmetric matrix to tridiagonal form (the EISPACK routine tred2).
/// `v` is column-major, entry (row, column) at `v[column * n + row]`. On return `d` is the
/// diagonal, `e[1..]` the subdiagonal, and, if `accumulate`, `v` holds the orthogonal
/// transformation.
fn tridiagonalize(v: &mut [f64], n: usize, d: &mut [f64], e: &mut [f64], accumulate: bool) {
    for j in 0..n {
        d[j] = v[j * n + (n - 1)];
    }
    for i in (1..n).rev() {
        let mut scale = 0.0;
        let mut h = 0.0;
        for k in 0..i {
            scale += d[k].abs();
        }
        if scale == 0.0 {
            e[i] = d[i - 1];
            for j in 0..i {
                d[j] = v[j * n + (i - 1)];
                v[j * n + i] = 0.0;
                v[i * n + j] = 0.0;
            }
        } else {
            for k in 0..i {
                d[k] /= scale;
                h += d[k] * d[k];
            }
            let mut f = d[i - 1];
            let mut g = h.sqrt();
            if f > 0.0 {
                g = -g;
            }
            e[i] = scale * g;
            h -= f * g;
            d[i - 1] = f - g;
            for j in 0..i {
                e[j] = 0.0;
            }
            for j in 0..i {
                f = d[j];
                v[i * n + j] = f;
                g = e[j] + v[j * n + j] * f;
                let column = &v[j * n..(j + 1) * n];
                for k in (j + 1)..i {
                    g += column[k] * d[k];
                    e[k] += column[k] * f;
                }
                e[j] = g;
            }
            f = 0.0;
            for j in 0..i {
                e[j] /= h;
                f += e[j] * d[j];
            }
            let hh = f / (h + h);
            for j in 0..i {
                e[j] -= hh * d[j];
            }
            for j in 0..i {
                f = d[j];
                g = e[j];
                let column = &mut v[j * n..(j + 1) * n];
                for k in j..i {
                    column[k] -= f * e[k] + g * d[k];
                }
                d[j] = column[i - 1];
                column[i] = 0.0;
            }
        }
        d[i] = h;
    }
    if accumulate {
        for i in 0..n.saturating_sub(1) {
            v[i * n + (n - 1)] = v[i * n + i];
            v[i * n + i] = 1.0;
            let h = d[i + 1];
            if h != 0.0 {
                for k in 0..=i {
                    d[k] = v[(i + 1) * n + k] / h;
                }
                let (lower, upper) = v.split_at_mut((i + 1) * n);
                let reflector = &upper[..=i];
                for j in 0..=i {
                    let column = &mut lower[j * n..j * n + i + 1];
                    let g = dot(reflector, column);
                    for (target, &value) in column.iter_mut().zip(&d[..=i]) {
                        *target -= g * value;
                    }
                }
            }
            for k in 0..=i {
                v[(i + 1) * n + k] = 0.0;
            }
        }
        for j in 0..n {
            d[j] = v[j * n + (n - 1)];
            v[j * n + (n - 1)] = 0.0;
        }
        v[(n - 1) * n + (n - 1)] = 1.0;
    } else {
        for j in 0..n {
            d[j] = v[j * n + j];
        }
    }
    e[0] = 0.0;
}

/// Implicit QL iteration on a symmetric tridiagonal matrix (the EISPACK routine tql2). The
/// rotations are applied to the columns of `v` if `with_vectors`. Returns false if an
/// eigenvalue does not converge.
fn tridiagonal_ql(v: &mut [f64], n: usize, d: &mut [f64], e: &mut [f64], with_vectors: bool) -> bool {
    for i in 1..n {
        e[i - 1] = e[i];
    }
    e[n - 1] = 0.0;
    let mut f = 0.0;
    let mut tst1 = 0.0f64;
    let eps = f64::EPSILON;
    for l in 0..n {
        tst1 = tst1.max(d[l].abs() + e[l].abs());
        let mut m = l;
        while m < n - 1 {
            if e[m].abs() <= eps * tst1 {
                break;
            }
            m += 1;
        }
        if m > l {
            let mut iterations = 0;
            loop {
                iterations += 1;
                if iterations > 300 {
                    return false;
                }
                let mut g = d[l];
                let mut p = (d[l + 1] - g) / (2.0 * e[l]);
                let mut r = p.hypot(1.0);
                if p < 0.0 {
                    r = -r;
                }
                d[l] = e[l] / (p + r);
                d[l + 1] = e[l] * (p + r);
                let dl1 = d[l + 1];
                let mut h = g - d[l];
                for i in (l + 2)..n {
                    d[i] -= h;
                }
                f += h;
                p = d[m];
                let mut c = 1.0;
                let mut c2 = c;
                let mut c3 = c;
                let el1 = e[l + 1];
                let mut s = 0.0;
                let mut s2 = 0.0;
                for i in (l..m).rev() {
                    c3 = c2;
                    c2 = c;
                    s2 = s;
                    g = c * e[i];
                    h = c * p;
                    r = p.hypot(e[i]);
                    e[i + 1] = s * r;
                    s = e[i] / r;
                    c = p / r;
                    p = c * d[i] - s * g;
                    d[i + 1] = h + s * (c * g + s * d[i]);
                    if with_vectors {
                        let (lower, upper) = v.split_at_mut((i + 1) * n);
                        let first = &mut lower[i * n..(i + 1) * n];
                        let second = &mut upper[..n];
                        for (x, y) in first.iter_mut().zip(second.iter_mut()) {
                            let old = *y;
                            *y = s * *x + c * old;
                            *x = c * *x - s * old;
                        }
                    }
                }
                p = -s * s2 * c3 * el1 * e[l] / dl1;
                e[l] = s * p;
                d[l] = c * p;
                if !(e[l].abs() > eps * tst1) {
                    break;
                }
            }
        }
        d[l] += f;
        e[l] = 0.0;
    }
    true
}

fn sorted_eigen(n: usize, d: &[f64], columns: &[f64], with_vectors: bool) -> Eigen {
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&i, &j| d[i].total_cmp(&d[j]));
    let values: Vec<f64> = order.iter().map(|&i| d[i]).collect();
    let mut vectors = Vec::new();
    if with_vectors {
        vectors.reserve(n * n);
        for &i in &order {
            vectors.extend_from_slice(&columns[i * n..(i + 1) * n]);
        }
    }
    Eigen { n, values, vectors }
}

/// Householder tridiagonalization followed by implicit QL. The flag is false if the iteration
/// did not converge.
fn householder_ql_eigen(a: &[f64], n: usize, with_vectors: bool) -> (Eigen, bool) {
    if n == 0 {
        return (Eigen { n, values: Vec::new(), vectors: Vec::new() }, true);
    }
    let mut v = a.to_vec();
    let mut d = vec![0.0; n];
    let mut e = vec![0.0; n];
    tridiagonalize(&mut v, n, &mut d, &mut e, with_vectors);
    let converged = tridiagonal_ql(&mut v, n, &mut d, &mut e, with_vectors);
    (sorted_eigen(n, &d, &v, with_vectors), converged)
}

/// Cyclic Jacobi: sweeps of plane rotations over all pairs until the off-diagonal norm is below
/// `JACOBI_RATIO` times the Frobenius norm. The flag is false if 100 sweeps do not suffice.
fn jacobi_eigen(input: &[f64], n: usize) -> (Eigen, bool) {
    let mut a = symmetrized(input, n);
    let mut vectors = identity(n);
    let frobenius = a.iter().map(|x| x * x).sum::<f64>().sqrt();
    let mut converged = false;
    for _sweep in 0..100 {
        let mut off = 0.0;
        for p in 0..n {
            for q in (p + 1)..n {
                off += 2.0 * a[p * n + q] * a[p * n + q];
            }
        }
        if off.sqrt() <= JACOBI_RATIO * frobenius {
            converged = true;
            break;
        }
        for p in 0..n.saturating_sub(1) {
            for q in (p + 1)..n {
                let apq = a[p * n + q];
                if apq == 0.0 {
                    continue;
                }
                let app = a[p * n + p];
                let aqq = a[q * n + q];
                let theta = (aqq - app) / (2.0 * apq);
                let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                {
                    let (lower, upper) = a.split_at_mut(q * n);
                    let row_p = &mut lower[p * n..(p + 1) * n];
                    let row_q = &mut upper[..n];
                    for (x, y) in row_p.iter_mut().zip(row_q.iter_mut()) {
                        let old_p = *x;
                        let old_q = *y;
                        *x = c * old_p - s * old_q;
                        *y = s * old_p + c * old_q;
                    }
                }
                for k in 0..n {
                    a[k * n + p] = a[p * n + k];
                    a[k * n + q] = a[q * n + k];
                }
                a[p * n + p] = app - t * apq;
                a[q * n + q] = aqq + t * apq;
                a[p * n + q] = 0.0;
                a[q * n + p] = 0.0;
                {
                    let (lower, upper) = vectors.split_at_mut(q * n);
                    let row_p = &mut lower[p * n..(p + 1) * n];
                    let row_q = &mut upper[..n];
                    for (x, y) in row_p.iter_mut().zip(row_q.iter_mut()) {
                        let old_p = *x;
                        let old_q = *y;
                        *x = c * old_p - s * old_q;
                        *y = s * old_p + c * old_q;
                    }
                }
            }
        }
    }
    let d: Vec<f64> = (0..n).map(|i| a[i * n + i]).collect();
    (sorted_eigen(n, &d, &vectors, true), converged)
}

/// Relative residual max_j |A v_j - lambda_j v_j|_2 / |A|_F and orthogonality defect
/// max_ij |v_i . v_j - delta_ij| of a decomposition.
fn eigen_defects(a: &[f64], eigen: &Eigen) -> (f64, f64) {
    let n = eigen.n;
    let frobenius = a.iter().map(|x| x * x).sum::<f64>().sqrt();
    let scale = if frobenius > 0.0 { frobenius } else { 1.0 };
    let mut residual = 0.0;
    let mut image = vec![0.0; n];
    for j in 0..n {
        let vector = eigen.vector(j);
        apply_into(a, vector, n, &mut image);
        let mut sum = 0.0;
        for k in 0..n {
            let difference = image[k] - eigen.values[j] * vector[k];
            sum += difference * difference;
        }
        residual = worst(residual, sum.sqrt() / scale);
    }
    let mut orthogonality = 0.0;
    for i in 0..n {
        for j in i..n {
            let expected = if i == j { 1.0 } else { 0.0 };
            orthogonality = worst(orthogonality, (dot(eigen.vector(i), eigen.vector(j)) - expected).abs());
        }
    }
    (residual, orthogonality)
}

/// The solver in use and the running record of its accuracy.
struct Linalg {
    use_jacobi: bool,
    verified: usize,
    values_only: usize,
    failures: usize,
    worst_residual: f64,
    worst_orthogonality: f64,
}

impl Linalg {
    fn new(use_jacobi: bool) -> Self {
        Linalg { use_jacobi, verified: 0, values_only: 0, failures: 0, worst_residual: 0.0, worst_orthogonality: 0.0 }
    }

    /// Eigenvalues and eigenvectors; the residual and the orthogonality are recorded.
    fn eigen(&mut self, a: &[f64], n: usize) -> Eigen {
        let (mut eigen, converged) = if self.use_jacobi { jacobi_eigen(a, n) } else { householder_ql_eigen(a, n, true) };
        if !converged {
            self.failures += 1;
            for value in eigen.values.iter_mut() {
                *value = f64::NAN;
            }
        }
        let (residual, orthogonality) = eigen_defects(a, &eigen);
        self.verified += 1;
        self.worst_residual = worst(self.worst_residual, residual);
        self.worst_orthogonality = worst(self.worst_orthogonality, orthogonality);
        eigen
    }

    /// Eigenvalues in ascending order. Up to `VERIFY_DIMENSION` the vectors are computed and
    /// checked as well; above it the QL solver runs without vectors.
    fn eigenvalues(&mut self, a: &[f64], n: usize) -> Vec<f64> {
        if self.use_jacobi || n <= VERIFY_DIMENSION {
            return self.eigen(a, n).values;
        }
        let (mut eigen, converged) = householder_ql_eigen(a, n, false);
        self.values_only += 1;
        if !converged {
            self.failures += 1;
            for value in eigen.values.iter_mut() {
                *value = f64::NAN;
            }
        }
        eigen.values
    }
}

/// The result of sup_F <F,AF>/<F,BF>.
#[derive(Clone, Copy)]
struct Supremum {
    value: f64,
    dropped: usize,
    dropped_numerator: f64,
    smallest_kept_ratio: f64,
}

impl Supremum {
    fn undefined() -> Self {
        Supremum { value: f64::NAN, dropped: 0, dropped_numerator: f64::NAN, smallest_kept_ratio: f64::NAN }
    }

    fn dropped_ok(&self) -> bool {
        self.dropped_numerator < DROPPED_LIMIT
    }
}

/// sup_F <F,AF>/<F,BF> for symmetric positive semidefinite A and B, given the decomposition
/// B = U diag(b) U^T. Eigenvectors with b_k > KEEP_RATIO max b are kept; the supremum is the
/// largest eigenvalue of diag(b^-1/2) U_keep^T A U_keep diag(b^-1/2). `dropped_numerator` is the
/// largest |u^T A u| over the dropped eigenvectors; if it is not negligible the supremum is
/// infinite.
fn generalized_supremum(lin: &mut Linalg, a: &[f64], b: &Eigen) -> Supremum {
    let n = b.n;
    let mut b_max = 0.0;
    for &value in &b.values {
        b_max = worst(b_max, value);
    }
    let threshold = KEEP_RATIO * b_max;
    let kept: Vec<usize> = (0..n).filter(|&k| b.values[k] > threshold).collect();
    let size = kept.len();
    if size == 0 {
        return Supremum::undefined();
    }
    let mut image = vec![0.0; n];
    let mut dropped_numerator = 0.0;
    for k in 0..n {
        if b.values[k] > threshold {
            continue;
        }
        apply_into(a, b.vector(k), n, &mut image);
        dropped_numerator = worst(dropped_numerator, dot(b.vector(k), &image).abs());
    }
    let mut images = vec![0.0; size * n];
    for (row, &k) in kept.iter().enumerate() {
        apply_into(a, b.vector(k), n, &mut images[row * n..(row + 1) * n]);
    }
    let mut c = vec![0.0; size * size];
    for i in 0..size {
        let scale_i = b.values[kept[i]].sqrt();
        for j in i..size {
            let scale_j = b.values[kept[j]].sqrt();
            let entry = dot(b.vector(kept[i]), &images[j * n..(j + 1) * n]) / (scale_i * scale_j);
            c[i * size + j] = entry;
            c[j * size + i] = entry;
        }
    }
    drop(images);
    let values = lin.eigenvalues(&c, size);
    Supremum {
        value: values[size - 1],
        dropped: n - size,
        dropped_numerator,
        smallest_kept_ratio: b.values[kept[0]] / b_max,
    }
}

/// The same supremum over the span of the given vectors.
fn restricted_supremum(lin: &mut Linalg, a: &[f64], b: &[f64], basis: &[Vec<f64>], n: usize) -> Supremum {
    let size = basis.len();
    let a_restricted = restrict(a, basis, n);
    let b_restricted = restrict(b, basis, n);
    let b_eigen = lin.eigen(&b_restricted, size);
    generalized_supremum(lin, &a_restricted, &b_eigen)
}

// ---------------------------------------------------------------------------------------------
// The model.
// ---------------------------------------------------------------------------------------------

/// The sign of a cell in a configuration: bit set means -1.
fn sign(configuration: usize, cell: usize) -> f64 {
    if (configuration >> cell) & 1 == 1 {
        -1.0
    } else {
        1.0
    }
}

struct Model {
    cells: usize,
    dim: usize,
    tau: f64,
    m: f64,
    t: f64,
    mu: Vec<f64>,
    sqrt_mu: Vec<f64>,
}

impl Model {
    fn new(cells: usize, tau: f64) -> Self {
        let dim = 1usize << cells;
        let m = tau.powi(4);
        let t = -m.ln();
        let mut mu = vec![0.0; dim];
        for (x, weight) in mu.iter_mut().enumerate() {
            let mut product = 1.0;
            for cell in 0..cells {
                product *= (1.0 + m * sign(x, cell)) / 2.0;
            }
            *weight = product;
        }
        let sqrt_mu = mu.iter().map(|w| w.sqrt()).collect();
        Model { cells, dim, tau, m, t, mu, sqrt_mu }
    }

    /// The bit mask of the window {y, ..., y+s-1} mod N.
    fn window(&self, y: usize, s: usize) -> usize {
        let mut mask = 0usize;
        for k in 0..s {
            mask |= 1usize << ((y + k) % self.cells);
        }
        mask
    }

    /// A label of the class of each configuration: the signs outside the set and the product of
    /// the signs inside it (stored in the lowest bit of the set).
    fn class_keys(&self, mask: usize) -> Vec<usize> {
        if mask == 0 {
            return (0..self.dim).collect();
        }
        let low = mask.trailing_zeros();
        (0..self.dim)
            .map(|x| (x & !mask) | ((((x & mask).count_ones() & 1) as usize) << low))
            .collect()
    }

    /// The matrix S_W of the fixed-product conditional expectation of the set with this mask.
    /// For a set of at most one cell it is the identity.
    fn projection(&self, mask: usize) -> Vec<f64> {
        let n = self.dim;
        if mask.count_ones() <= 1 {
            return identity(n);
        }
        let keys = self.class_keys(mask);
        let mut class_weight = vec![0.0; n];
        for x in 0..n {
            class_weight[keys[x]] += self.mu[x];
        }
        let mut s = vec![0.0; n * n];
        for x in 0..n {
            for y in 0..n {
                if keys[x] == keys[y] {
                    s[x * n + y] = self.sqrt_mu[x] * self.sqrt_mu[y] / class_weight[keys[x]];
                }
            }
        }
        s
    }

    /// PHI_s = sum over the N windows of s consecutive cells of (I - S_W); zero for s <= 1.
    fn phi(&self, s: usize) -> Vec<f64> {
        let n = self.dim;
        let mut total = vec![0.0; n * n];
        if s <= 1 {
            return total;
        }
        for y in 0..self.cells {
            let projection = self.projection(self.window(y, s));
            for (target, &value) in total.iter_mut().zip(&projection) {
                *target -= value;
            }
            for x in 0..n {
                total[x * n + x] += 1.0;
            }
        }
        total
    }

    /// The vectors sqrt(mu(x)) (x_i - m), i = 0..N-1, spanning the centered linear functions.
    fn linear_basis(&self) -> Vec<Vec<f64>> {
        (0..self.cells)
            .map(|cell| (0..self.dim).map(|x| self.sqrt_mu[x] * (sign(x, cell) - self.m)).collect())
            .collect()
    }

    /// rho_s = sinh(t) / sinh((s-1) t), s >= 2.
    fn rho(&self, s: usize) -> f64 {
        self.t.sinh() / ((s as f64 - 1.0) * self.t).sinh()
    }

    /// rho2_s = sinh(2t) / sinh((s-2) t), s >= 4.
    fn rho2(&self, s: usize) -> f64 {
        (2.0 * self.t).sinh() / ((s as f64 - 2.0) * self.t).sinh()
    }

    /// Gamma_2 = 1, Gamma_s = 1 + (1 - rho_s)^2 Gamma_{s-1}; entries 0 and 1 are unused.
    fn gamma(&self) -> Vec<f64> {
        let mut gamma = vec![f64::NAN; self.cells.max(3)];
        gamma[2] = 1.0;
        for s in 3..self.cells {
            gamma[s] = 1.0 + (1.0 - self.rho(s)).powi(2) * gamma[s - 1];
        }
        gamma
    }

    /// The matrix SM_R of the hidden-variable operator of a window with the given cut cells:
    /// (M_R F)(x) = sum_{e_C} prod_{P in C} P(e_P | x_P) sum_{x' in class of x} P(x'_R | e_C, z) F(x'),
    /// P(x_R | e_C, z) proportional to prod_{P in C} P(x_P | e_P) prod_{P in I} P(x_P) on the class.
    fn hidden_operator(&self, window_mask: usize, cut: &[usize]) -> Vec<f64> {
        let n = self.dim;
        let tau2 = self.tau * self.tau;
        let keys = self.class_keys(window_mask);
        let interior: Vec<usize> = (0..self.cells)
            .filter(|&cell| (window_mask >> cell) & 1 == 1 && !cut.contains(&cell))
            .collect();
        let combinations = 1usize << cut.len();
        let mut q = vec![0.0; combinations * n];
        let mut hidden_given_x = vec![0.0; combinations * n];
        let mut q_class = vec![0.0; combinations * n];
        for e in 0..combinations {
            for x in 0..n {
                let mut q_value = 1.0;
                let mut posterior = 1.0;
                for (index, &cell) in cut.iter().enumerate() {
                    let e_sign = sign(e, index);
                    let x_sign = sign(x, cell);
                    let x_given_e = (1.0 + tau2 * x_sign * e_sign) / 2.0;
                    let joint = (1.0 + tau2 * e_sign) / 2.0 * x_given_e;
                    let x_marginal = (1.0 + self.m * x_sign) / 2.0;
                    q_value *= x_given_e;
                    posterior *= joint / x_marginal;
                }
                for &cell in &interior {
                    q_value *= (1.0 + self.m * sign(x, cell)) / 2.0;
                }
                q[e * n + x] = q_value;
                hidden_given_x[e * n + x] = posterior;
                q_class[e * n + keys[x]] += q_value;
            }
        }
        let mut operator = vec![0.0; n * n];
        for x in 0..n {
            for y in 0..n {
                if keys[x] != keys[y] {
                    continue;
                }
                let mut sum = 0.0;
                for e in 0..combinations {
                    sum += hidden_given_x[e * n + x] * q[e * n + y] / q_class[e * n + keys[x]];
                }
                operator[x * n + y] = self.sqrt_mu[x] * sum / self.sqrt_mu[y];
            }
        }
        operator
    }
}

// ---------------------------------------------------------------------------------------------
// Report: one buffer per section, printed in order at the end.
// ---------------------------------------------------------------------------------------------

const SEC_SOLVER: usize = 0;
const SEC_PROJECTION: usize = 1;
const SEC_A1: usize = 2;
const SEC_A2: usize = 3;
const SEC_A3: usize = 4;
const SEC_A4: usize = 5;
const SEC_A5: usize = 6;
const SEC_B1: usize = 7;
const SEC_B1_VERIFY: usize = 8;
const SEC_B2: usize = 9;
const SEC_B2_VERIFY: usize = 10;
const SEC_V1: usize = 11;
const SEC_V2: usize = 12;
const SEC_V3: usize = 13;
const SECTION_COUNT: usize = 14;

struct Report {
    bodies: Vec<Vec<String>>,
    pass: usize,
    fail: usize,
}

impl Report {
    fn new() -> Self {
        Report { bodies: vec![Vec::new(); SECTION_COUNT], pass: 0, fail: 0 }
    }

    fn note(&mut self, section: usize, text: String) {
        self.bodies[section].push(text);
    }

    /// A line with criteria: tagged pass if all hold, otherwise FAIL with the names of those
    /// that do not.
    fn check(&mut self, section: usize, text: String, criteria: &[(&str, bool)]) {
        let failed: Vec<&str> = criteria.iter().filter(|(_, ok)| !ok).map(|(name, _)| *name).collect();
        if failed.is_empty() {
            self.pass += 1;
            self.bodies[section].push(format!("{}  [pass]", text));
        } else {
            self.fail += 1;
            self.bodies[section].push(format!("{}  [FAIL] not satisfied: {}", text, failed.join("; ")));
        }
    }
}

fn sci(value: f64) -> String {
    format!("{:>18.10e}", value)
}

fn head(names: &[&str]) -> String {
    names.iter().map(|name| format!("{:>18}", name)).collect::<Vec<String>>().join(" ")
}

// ---------------------------------------------------------------------------------------------
// Startup self-tests.
// ---------------------------------------------------------------------------------------------

/// A fixed linear congruential generator; values in (-1/2, 1/2).
struct Generator(u64);

impl Generator {
    fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        ((self.0 >> 11) as f64) / ((1u64 << 53) as f64) - 0.5
    }
}

/// Both solvers on a random symmetric matrix and on a random positive semidefinite matrix of
/// rank 5 (a degenerate spectrum): residuals, orthogonality, and agreement of the eigenvalues.
fn solver_self_test(report: &mut Report) {
    let n = 40;
    let mut generator = Generator(20261218);
    let mut random = vec![0.0; n * n];
    for i in 0..n {
        for j in i..n {
            let value = generator.next();
            random[i * n + j] = value;
            random[j * n + i] = value;
        }
    }
    let rank = 5;
    let factors: Vec<f64> = (0..n * rank).map(|_| generator.next()).collect();
    let mut degenerate = vec![0.0; n * n];
    for i in 0..n {
        for j in 0..n {
            degenerate[i * n + j] = dot(&factors[i * rank..(i + 1) * rank], &factors[j * rank..(j + 1) * rank]);
        }
    }
    report.note(SEC_SOLVER, "relative residual max_j |A v_j - lambda_j v_j| / |A|_F and orthogonality defect max |v_i.v_j - delta_ij|, pass if both <= 1e-12;".to_string());
    report.note(SEC_SOLVER, "eigenvalue differences between solvers relative to |A|_F, pass if <= 1e-12.".to_string());
    for (name, matrix) in [("random symmetric, n = 40", &random), ("rank 5 positive semidefinite, n = 40", &degenerate)] {
        let frobenius = matrix.iter().map(|x| x * x).sum::<f64>().sqrt();
        let (ql, ql_converged) = householder_ql_eigen(matrix, n, true);
        let (ql_residual, ql_orthogonality) = eigen_defects(matrix, &ql);
        report.check(
            SEC_SOLVER,
            format!("{:<38} Householder-QL  residual {} orthogonality {}", name, sci(ql_residual), sci(ql_orthogonality)),
            &[("convergence", ql_converged), ("residual", ql_residual <= ROUNDING), ("orthogonality", ql_orthogonality <= ROUNDING)],
        );
        let (jacobi, jacobi_converged) = jacobi_eigen(matrix, n);
        let (jacobi_residual, jacobi_orthogonality) = eigen_defects(matrix, &jacobi);
        report.check(
            SEC_SOLVER,
            format!("{:<38} cyclic Jacobi   residual {} orthogonality {}", name, sci(jacobi_residual), sci(jacobi_orthogonality)),
            &[("convergence", jacobi_converged), ("residual", jacobi_residual <= ROUNDING), ("orthogonality", jacobi_orthogonality <= ROUNDING)],
        );
        let (values_only, values_converged) = householder_ql_eigen(matrix, n, false);
        let between_solvers = max_abs_difference(&ql.values, &jacobi.values) / frobenius;
        let between_modes = max_abs_difference(&ql.values, &values_only.values) / frobenius;
        report.check(
            SEC_SOLVER,
            format!("{:<38} eigenvalues: QL against Jacobi {} QL with against without vectors {}", name, sci(between_solvers), sci(between_modes)),
            &[("convergence", values_converged), ("solvers agree", between_solvers <= ROUNDING), ("modes agree", between_modes <= ROUNDING)],
        );
    }
}

/// V3: for N = 4, W = {0, 1, 2}, tau = 0.9 and F = x_0, the quantity d_W(F) = <F,(I - S_W)F>
/// from the matrix, from the definition (the conditional variance of F in each class, weighted
/// by the probability of the class), and from the closed form
/// 1 - sum_z (m + z m^2)^2 / (2 (1 + z m^3)).
fn window_variance_self_test(report: &mut Report) {
    let tau = 0.9;
    let model = Model::new(4, tau);
    let n = model.dim;
    let projection = model.projection(model.window(0, 3));
    let f: Vec<f64> = (0..n).map(|x| model.sqrt_mu[x] * sign(x, 0)).collect();
    let mut image = vec![0.0; n];
    apply_into(&projection, &f, n, &mut image);
    let from_matrix = dot(&f, &f) - dot(&f, &image);

    let m = tau.powi(4);
    let weight = |s: f64| (1.0 + m * s) / 2.0;
    let signs = [1.0, -1.0];
    let mut brute_force = 0.0;
    for &exterior in &signs {
        for &z in &signs {
            let mut class_weight = 0.0;
            let mut first = 0.0;
            let mut second = 0.0;
            for &x0 in &signs {
                for &x1 in &signs {
                    for &x2 in &signs {
                        if x0 * x1 * x2 != z {
                            continue;
                        }
                        let w = weight(x0) * weight(x1) * weight(x2) * weight(exterior);
                        class_weight += w;
                        first += w * x0;
                        second += w * x0 * x0;
                    }
                }
            }
            let mean = first / class_weight;
            brute_force += class_weight * (second / class_weight - mean * mean);
        }
    }
    let mut closed_form = 1.0;
    for &z in &signs {
        closed_form -= (m + z * m * m).powi(2) / (2.0 * (1.0 + z * m.powi(3)));
    }
    report.note(SEC_V3, "N = 4, s = 3, tau = 0.9, W = {0,1,2}, F = x_0; pass if the differences are <= 1e-12.".to_string());
    report.check(
        SEC_V3,
        format!(
            "d_W(F): matrix {} brute force {} closed form {} |matrix - brute| {} |matrix - closed| {}",
            sci(from_matrix),
            sci(brute_force),
            sci(closed_form),
            sci((from_matrix - brute_force).abs()),
            sci((from_matrix - closed_form).abs())
        ),
        &[
            ("matrix against brute force", (from_matrix - brute_force).abs() <= ROUNDING),
            ("matrix against closed form", (from_matrix - closed_form).abs() <= ROUNDING),
        ],
    );
}

// ---------------------------------------------------------------------------------------------
// The cases.
// ---------------------------------------------------------------------------------------------

/// A5: the norm of (S_I - S_R)(S_{I'} - S_R) for the window starting at cell 0, with L the
/// first `left` cells, J the next `middle` and L' the last `right`; and the formula
/// sqrt( sinh(|L| t) sinh(|L'| t) / ( sinh((|J|+|L|) t) sinh((|J|+|L'|) t) ) ).
fn two_end_norm(model: &Model, lin: &mut Linalg, left: usize, middle: usize, right: usize) -> (f64, f64) {
    let n = model.dim;
    let ones = |count: usize| (1usize << count) - 1;
    let mask_r = ones(left + middle + right);
    let mask_i = mask_r & !ones(left);
    let mask_i_prime = ones(left + middle);
    let s_r = model.projection(mask_r);
    let first = combine(1.0, &model.projection(mask_i), -1.0, &s_r);
    let second = combine(1.0, &model.projection(mask_i_prime), -1.0, &s_r);
    let product = multiply(&first, &second, n);
    let values = lin.eigenvalues(&gram(&product, n), n);
    let norm = values[n - 1].max(0.0).sqrt();
    let t = model.t;
    let (l, j, r) = (left as f64, middle as f64, right as f64);
    let formula = ((l * t).sinh() * (r * t).sinh() / (((j + l) * t).sinh() * ((j + r) * t).sinh())).sqrt();
    (if values[n - 1].is_nan() { f64::NAN } else { norm }, formula)
}

struct HiddenCase {
    cut_size: usize,
    window: Supremum,
    window_eigen: f64,
    all: Supremum,
    linear: Supremum,
    crude: Supremum,
    bound: f64,
    asymmetry: f64,
    absorption: f64,
    spectrum_min: f64,
    spectrum_max: f64,
}

/// Model B for windows of s cells. Variant 1: the cut set is both end cells; variant 2: the
/// left end cell. `phi_eigen` is the decomposition of PHI_s. If `full` is false only B-all and
/// B-lin are computed (used by validation V1 when its coupling is not in the run).
#[allow(clippy::too_many_arguments)]
fn hidden_case(
    model: &Model,
    lin: &mut Linalg,
    phi: &[Vec<f64>],
    phi_eigen: &Eigen,
    basis: &[Vec<f64>],
    gamma: &[f64],
    variant: usize,
    s: usize,
    full: bool,
) -> HiddenCase {
    let n = model.dim;
    let cells = model.cells;
    let cut_size = if variant == 1 { 2 } else { 1 };
    let mut leak_sum = vec![0.0; n * n];
    let mut asymmetry_max = 0.0;
    let mut absorption = if full { 0.0 } else { f64::NAN };
    let mut spectrum_min = f64::NAN;
    let mut spectrum_max = f64::NAN;
    let mut window = Supremum::undefined();
    let mut window_eigen = f64::NAN;
    for y in 0..cells {
        let mask = model.window(y, s);
        let cut: Vec<usize> = if variant == 1 { vec![y, (y + s - 1) % cells] } else { vec![y] };
        let raw = model.hidden_operator(mask, &cut);
        asymmetry_max = worst(asymmetry_max, asymmetry(&raw, n));
        let operator = symmetrized(&raw, n);
        drop(raw);
        let projection = model.projection(mask);
        if full {
            let product = multiply(&operator, &projection, n);
            absorption = worst(absorption, max_abs_difference(&product, &projection));
        }
        let leak = combine(1.0, &operator, -1.0, &projection);
        for (target, &value) in leak_sum.iter_mut().zip(&leak) {
            *target += value;
        }
        if full && y == 0 {
            let spectrum = lin.eigenvalues(&operator, n);
            spectrum_min = spectrum[0];
            spectrum_max = spectrum[n - 1];
            let complement = combine(1.0, &identity(n), -1.0, &projection);
            let complement_eigen = lin.eigen(&complement, n);
            window = generalized_supremum(lin, &leak, &complement_eigen);
            window_eigen = lin.eigenvalues(&leak, n)[n - 1];
        }
    }
    let all = generalized_supremum(lin, &leak_sum, phi_eigen);
    let linear = restricted_supremum(lin, &leak_sum, &phi[s], basis, n);
    drop(leak_sum);
    let mut crude = Supremum::undefined();
    let mut bound = f64::NAN;
    if full {
        let interior = s - cut_size;
        let numerator = combine(1.0, &phi[s], -1.0, &phi[interior]);
        crude = generalized_supremum(lin, &numerator, phi_eigen);
        bound = if variant == 1 {
            1.0 - (1.0 - 1.0 / gamma[s]) * (1.0 - 1.0 / gamma[s - 1])
        } else {
            1.0 / gamma[s]
        };
    }
    HiddenCase { cut_size, window, window_eigen, all, linear, crude, bound, asymmetry: asymmetry_max, absorption, spectrum_min, spectrum_max }
}

/// B-all and B-lin of one case, kept for validation V1.
struct HiddenRecord {
    tau: f64,
    variant: usize,
    s: usize,
    cut_size: usize,
    all: f64,
    linear: f64,
}

/// The norm and the formula of one case of A5, kept for validation V2.
struct TwoEndRecord {
    tau: f64,
    shape: (usize, usize, usize),
    norm: f64,
    formula: f64,
}

/// The shapes (|L|, |J|, |L'|) of A5 that fit in a window of at most N - 1 cells.
fn two_end_shapes(cells: usize) -> Vec<(usize, usize, usize)> {
    let mut shapes: Vec<(usize, usize, usize)> = (1..=5).map(|j| (1, j, 1)).collect();
    shapes.extend([(2, 2, 2), (1, 3, 2), (2, 1, 3)]);
    shapes.retain(|&(l, j, r)| l + j + r <= cells - 1);
    shapes
}

struct Run<'a> {
    lin: &'a mut Linalg,
    report: &'a mut Report,
    hidden_records: &'a mut Vec<HiddenRecord>,
    two_end_records: &'a mut Vec<TwoEndRecord>,
    start: Instant,
}

/// All sections of models A and B at one coupling.
fn run_coupling(cells: usize, tau: f64, run: &mut Run) {
    let model = Model::new(cells, tau);
    let n = model.dim;
    let label = format!("{:<6}", tau);
    eprintln!("[{:8.1} s] tau = {}: projections and PHI_s", run.start.elapsed().as_secs_f64(), tau);

    // Projection checks.
    let mut windows = vec![(0usize, 2usize), (1, 4.min(cells - 1)), (2 % cells, cells - 1)];
    windows.dedup();
    for (y, s) in windows {
        let projection = model.projection(model.window(y, s));
        let asym = asymmetry(&projection, n);
        let idempotence = max_abs_difference(&multiply(&projection, &projection, n), &projection);
        let trace: f64 = (0..n).map(|x| projection[x * n + x]).sum();
        let classes = (1usize << (cells - s + 1)) as f64;
        run.report.check(
            SEC_PROJECTION,
            format!("{} {:>3} {:>3} {} {} {} {}", label, y, s, sci(asym), sci(idempotence), sci(trace), sci(classes)),
            &[
                ("symmetric to 1e-12", asym <= ROUNDING),
                ("idempotent to 1e-12", idempotence <= ROUNDING),
                ("trace equals the number of classes to 1e-10", (trace - classes).abs() <= 1e-10),
            ],
        );
    }

    let phi: Vec<Vec<f64>> = (0..cells).map(|s| model.phi(s)).collect();
    let basis = model.linear_basis();
    let gamma = model.gamma();

    // A1.
    for s in 2..cells {
        let rho = model.rho(s);
        let factor = (1.0 - rho).powi(2);
        let form: Vec<f64> = (0..n * n).map(|i| (phi[s - 1][i] - phi[s - 2][i]) - factor * (phi[s][i] - phi[s - 1][i])).collect();
        let values = run.lin.eigenvalues(&form, n);
        run.report.check(
            SEC_A1,
            format!("{} {:>3} {} {} {} {}", label, s, sci(rho), sci(factor), sci(values[0]), sci(values[n - 1])),
            &[("lambda_min >= -1e-9", values[0] >= -TOLERANCE)],
        );
    }

    // A2.
    for s in 4..cells {
        let rho2 = model.rho2(s);
        let factor = (1.0 - rho2).powi(2);
        let form: Vec<f64> = (0..n * n).map(|i| (phi[s - 2][i] - phi[s - 4][i]) - factor * (phi[s][i] - phi[s - 2][i])).collect();
        let values = run.lin.eigenvalues(&form, n);
        run.report.check(
            SEC_A2,
            format!("{} {:>3} {} {} {} {}", label, s, sci(rho2), sci(factor), sci(values[0]), sci(values[n - 1])),
            &[("lambda_min >= -1e-9", values[0] >= -TOLERANCE)],
        );
    }

    // A3, A4, B1, B2, by window size.
    for s in 2..cells {
        eprintln!("[{:8.1} s] tau = {}: s = {}", run.start.elapsed().as_secs_f64(), tau, s);
        let phi_eigen = run.lin.eigen(&phi[s], n);
        let delta = combine(1.0, &phi[s], -1.0, &phi[s - 1]);

        if s >= 3 {
            let previous = combine(1.0, &phi[s - 1], -1.0, &phi[s - 2]);
            let previous_eigen = run.lin.eigen(&previous, n);
            let kappa = generalized_supremum(run.lin, &delta, &previous_eigen);
            let limit = (1.0 - model.rho(s)).powi(-2);
            run.report.check(
                SEC_A3,
                format!(
                    "{} {:>3} {} {} {} {:>8} {} {}",
                    label,
                    s,
                    sci(kappa.value),
                    sci(limit),
                    sci(kappa.value / limit),
                    kappa.dropped,
                    sci(kappa.dropped_numerator),
                    sci(kappa.smallest_kept_ratio)
                ),
                &[("numerator on dropped directions < 1e-8", kappa.dropped_ok())],
            );
        }

        let r = generalized_supremum(run.lin, &delta, &phi_eigen);
        let r_linear = restricted_supremum(run.lin, &delta, &phi[s], &basis, n);
        let uniform = 6.0 * (s as f64 - 1.0) / (s as f64 * (2.0 * s as f64 - 1.0));
        run.report.check(
            SEC_A4,
            format!(
                "{} {:>3} {} {} {} {} {:>8} {} {}",
                label,
                s,
                sci(r.value),
                sci(1.0 / gamma[s]),
                sci(uniform),
                sci(r_linear.value),
                r.dropped,
                sci(worst(r.dropped_numerator, r_linear.dropped_numerator)),
                sci(r.smallest_kept_ratio)
            ),
            &[
                ("r_s <= 1/Gamma_s + 1e-9", r.value <= 1.0 / gamma[s] + TOLERANCE),
                ("numerator on dropped directions < 1e-8", r.dropped_ok() && r_linear.dropped_ok()),
            ],
        );
        drop(delta);

        for variant in [1usize, 2] {
            if variant == 1 && s < 3 {
                continue;
            }
            let case = hidden_case(&model, run.lin, &phi, &phi_eigen, &basis, &gamma, variant, s, true);
            let (section, verify_section) = if variant == 1 { (SEC_B1, SEC_B1_VERIFY) } else { (SEC_B2, SEC_B2_VERIFY) };
            let dropped = worst(
                worst(case.window.dropped_numerator, case.all.dropped_numerator),
                worst(case.linear.dropped_numerator, case.crude.dropped_numerator),
            );
            run.report.check(
                section,
                format!(
                    "{} {:>3} {} {} {} {} {} {} {} {}",
                    label,
                    s,
                    sci(case.window.value),
                    sci(case.all.value),
                    sci(case.linear.value),
                    sci(case.all.value / case.linear.value),
                    sci(s as f64 * case.all.value),
                    sci(case.crude.value),
                    sci(case.bound),
                    sci(dropped)
                ),
                &[
                    ("B-all <= B-win + 1e-9", case.all.value <= case.window.value + TOLERANCE),
                    ("B-all <= B-crude + 1e-9", case.all.value <= case.crude.value + TOLERANCE),
                    ("B-crude <= bound + 1e-9", case.crude.value <= case.bound + TOLERANCE),
                    ("B-lin <= B-all + 1e-9", case.linear.value <= case.all.value + TOLERANCE),
                    ("numerator on dropped directions < 1e-8", dropped < DROPPED_LIMIT),
                ],
            );
            let window_difference = (case.window.value - case.window_eigen).abs();
            run.report.check(
                verify_section,
                format!(
                    "{} {:>3} {} {} {} {} {} {}",
                    label,
                    s,
                    sci(case.asymmetry),
                    sci(case.absorption),
                    sci(case.spectrum_min),
                    sci(case.spectrum_max),
                    sci(case.window_eigen),
                    sci(window_difference)
                ),
                &[
                    ("SM_R symmetric to 1e-12", case.asymmetry <= ROUNDING),
                    ("SM_R S_R = S_R to 1e-12", case.absorption <= ROUNDING),
                    ("spectrum of SM_R in [-1e-12, 1 + 1e-12]", case.spectrum_min >= -ROUNDING && case.spectrum_max <= 1.0 + ROUNDING),
                    ("B-win two ways to 1e-9", window_difference <= TOLERANCE),
                ],
            );
            run.hidden_records.push(HiddenRecord { tau, variant, s, cut_size: case.cut_size, all: case.all.value, linear: case.linear.value });
        }
    }
    drop(phi);

    // A5.
    eprintln!("[{:8.1} s] tau = {}: two-end norms", run.start.elapsed().as_secs_f64(), tau);
    for shape in two_end_shapes(cells) {
        let (norm, formula) = two_end_norm(&model, run.lin, shape.0, shape.1, shape.2);
        run.report.check(
            SEC_A5,
            format!(
                "{} {:>9} {} {} {} {}",
                label,
                format!("({},{},{})", shape.0, shape.1, shape.2),
                sci(norm),
                sci(formula),
                sci((norm - formula).abs()),
                sci((norm - formula).abs() / formula)
            ),
            &[("norm equals formula to 1e-9", (norm - formula).abs() <= TOLERANCE)],
        );
        run.two_end_records.push(TwoEndRecord { tau, shape, norm, formula });
    }
}

/// V1 when its coupling is not part of the run: B-all and B-lin only.
fn negligible_constraint_records(cells: usize, lin: &mut Linalg) -> Vec<HiddenRecord> {
    let tau = NEGLIGIBLE_CONSTRAINT_COUPLING;
    let model = Model::new(cells, tau);
    let n = model.dim;
    let phi: Vec<Vec<f64>> = (0..cells).map(|s| model.phi(s)).collect();
    let basis = model.linear_basis();
    let gamma = model.gamma();
    let mut records = Vec::new();
    for s in 2..cells {
        let phi_eigen = lin.eigen(&phi[s], n);
        for variant in [1usize, 2] {
            if variant == 1 && s < 3 {
                continue;
            }
            let case = hidden_case(&model, lin, &phi, &phi_eigen, &basis, &gamma, variant, s, false);
            records.push(HiddenRecord { tau, variant, s, cut_size: case.cut_size, all: case.all.value, linear: case.linear.value });
        }
    }
    records
}

fn usage() -> ! {
    eprintln!("usage: ym_axp_all_functions [N in 3..=10] [tau in (0,1) | all] [ql | jacobi]");
    process::exit(2);
}

fn main() {
    let start = Instant::now();
    let arguments: Vec<String> = env::args().collect();
    let cells: usize = match arguments.get(1) {
        Some(text) => text.parse().unwrap_or_else(|_| usage()),
        None => 8,
    };
    if !(3..=10).contains(&cells) {
        usage();
    }
    let couplings: Vec<f64> = match arguments.get(2).map(String::as_str) {
        None | Some("all") => REGISTERED_COUPLINGS.to_vec(),
        Some(text) => {
            let tau: f64 = text.parse().unwrap_or_else(|_| usage());
            if !(tau > 0.0 && tau < 1.0) {
                usage();
            }
            vec![tau]
        }
    };
    let use_jacobi = match arguments.get(3).map(String::as_str) {
        None | Some("ql") => false,
        Some("jacobi") => true,
        Some(_) => usage(),
    };

    let mut report = Report::new();
    let mut lin = Linalg::new(use_jacobi);
    let mut hidden_records: Vec<HiddenRecord> = Vec::new();
    let mut two_end_records: Vec<TwoEndRecord> = Vec::new();

    solver_self_test(&mut report);
    window_variance_self_test(&mut report);
    eprintln!("[{:8.1} s] startup self-tests: {} pass, {} FAIL", start.elapsed().as_secs_f64(), report.pass, report.fail);

    for &tau in &couplings {
        let mut run = Run { lin: &mut lin, report: &mut report, hidden_records: &mut hidden_records, two_end_records: &mut two_end_records, start };
        run_coupling(cells, tau, &mut run);
    }

    // V1: the limit of a negligible constraint.
    eprintln!("[{:8.1} s] validations", start.elapsed().as_secs_f64());
    let extra_hidden;
    let v1_records: Vec<&HiddenRecord> = if couplings.contains(&NEGLIGIBLE_CONSTRAINT_COUPLING) {
        hidden_records.iter().filter(|record| record.tau == NEGLIGIBLE_CONSTRAINT_COUPLING).collect()
    } else {
        extra_hidden = negligible_constraint_records(cells, &mut lin);
        extra_hidden.iter().collect()
    };
    let lambda = NEGLIGIBLE_CONSTRAINT_COUPLING.powi(4) / (1.0 + NEGLIGIBLE_CONSTRAINT_COUPLING.powi(4));
    for variant in [1usize, 2] {
        for record in v1_records.iter().filter(|record| record.variant == variant) {
            let diagonal = lambda * record.cut_size as f64 / record.s as f64;
            report.note(
                SEC_V1,
                format!(
                    "{:<6} {:>7} {:>3} {} {} {} {} {}",
                    record.tau,
                    format!("B{}", record.variant),
                    record.s,
                    sci(record.all),
                    sci(record.linear),
                    sci(diagonal),
                    sci(record.all / diagonal),
                    sci(record.linear / diagonal)
                ),
            );
        }
    }

    // V2: the rare-flip limit of the two-end norm.
    let v2_records: Vec<TwoEndRecord> = if couplings.contains(&RARE_FLIP_COUPLING) {
        two_end_records.into_iter().filter(|record| record.tau == RARE_FLIP_COUPLING).collect()
    } else {
        let model = Model::new(cells, RARE_FLIP_COUPLING);
        two_end_shapes(cells)
            .into_iter()
            .filter(|shape| shape.0 == 1 && shape.2 == 1)
            .map(|shape| {
                let (norm, formula) = two_end_norm(&model, &mut lin, shape.0, shape.1, shape.2);
                TwoEndRecord { tau: RARE_FLIP_COUPLING, shape, norm, formula }
            })
            .collect()
    };
    for record in v2_records.iter().filter(|record| record.shape.0 == 1 && record.shape.2 == 1) {
        let limit = 1.0 / (record.shape.1 as f64 + 1.0);
        report.note(
            SEC_V2,
            format!(
                "{:<6} {:>9} {} {} {} {}",
                record.tau,
                format!("({},{},{})", record.shape.0, record.shape.1, record.shape.2),
                sci(record.norm),
                sci(record.formula),
                sci(limit),
                sci(record.norm / limit)
            ),
        );
    }

    // The accuracy of the eigen-solver over the whole run.
    let solver_text = format!(
        "eigen-decompositions with vectors: {}; worst relative residual {}; worst orthogonality defect {}; without convergence: {}",
        lin.verified,
        sci(lin.worst_residual).trim(),
        sci(lin.worst_orthogonality).trim(),
        lin.failures
    );
    let solver_criteria = [
        ("convergence of every decomposition", lin.failures == 0),
        ("residual <= 1e-11", lin.worst_residual <= SOLVER_LIMIT),
        ("orthogonality <= 1e-11", lin.worst_orthogonality <= SOLVER_LIMIT),
    ];
    let solver_ok = solver_criteria.iter().all(|(_, ok)| *ok);
    if solver_ok {
        report.pass += 1;
    } else {
        report.fail += 1;
    }

    // Output.
    let coupling_list = couplings.iter().map(|tau| format!("{}", tau)).collect::<Vec<String>>().join(", ");
    println!("YM-AXP: fixed-product conditional expectations on a ring, all functions");
    println!("ring of N = {} cells; dimension 2^N = {}", cells, 1usize << cells);
    println!("couplings tau: {}   (m = tau^4, t = -ln m)", coupling_list);
    println!("tolerance of the pass criteria: 1e-9; identities that hold up to rounding: 1e-12");
    println!("generalized suprema: denominator eigenvalues below 1e-10 of the largest are dropped; the numerator on the dropped directions must be below 1e-8");
    println!(
        "eigen-solver: {}; every decomposition with vectors is checked (relative residual and orthogonality at most 1e-11)",
        if use_jacobi { "cyclic Jacobi (off-diagonal norm below 1e-13 of the Frobenius norm)" } else { "Householder tridiagonalization and implicit QL" }
    );
    println!("a line with a criterion ends with a bracketed pass or FAIL tag; a FAIL names the criteria not satisfied");

    let tau_s = format!("{:<6} {:>3}", "tau", "s");
    let sections: [(usize, &str, Vec<String>); SECTION_COUNT] = [
        (SEC_SOLVER, "Solver self-test (startup)", Vec::new()),
        (
            SEC_PROJECTION,
            "Projection checks: S_W for W = W(y,s) is symmetric, idempotent, and its trace is the number of classes 2^(N-s+1)",
            vec![format!("{:<6} {:>3} {:>3} {}", "tau", "y", "s", head(&["max |S - S^T|", "max |S^2 - S|", "trace", "classes"]))],
        ),
        (
            SEC_A1,
            "A1: smallest eigenvalue of (PHI_{s-1} - PHI_{s-2}) - (1 - rho_s)^2 (PHI_s - PHI_{s-1}); pass if lambda_min >= -1e-9\n(at s = 2 the matrix is zero: rho_2 = 1 and PHI_0 = PHI_1 = 0)",
            vec![format!("{} {}", tau_s, head(&["rho_s", "(1-rho_s)^2", "lambda_min", "lambda_max"]))],
        ),
        (
            SEC_A2,
            "A2: smallest eigenvalue of (PHI_{s-2} - PHI_{s-4}) - (1 - rho2_s)^2 (PHI_s - PHI_{s-2}); pass if lambda_min >= -1e-9",
            vec![format!("{} {}", tau_s, head(&["rho2_s", "(1-rho2_s)^2", "lambda_min", "lambda_max"]))],
        ),
        (
            SEC_A3,
            "A3: kappa_s = sup_F <F,(PHI_s - PHI_{s-1})F> / <F,(PHI_{s-1} - PHI_{s-2})F> against (1 - rho_s)^-2\n(the tag is the criterion on the dropped directions only)",
            vec![format!("{} {} {:>8} {}", tau_s, head(&["kappa_s", "(1-rho_s)^-2", "ratio"]), "dropped", head(&["num. on dropped", "min kept b/max b"]))],
        ),
        (
            SEC_A4,
            "A4: r_s = sup_F <F,(PHI_s - PHI_{s-1})F> / <F,PHI_s F>; pass if r_s <= 1/Gamma_s + 1e-9\n(uniform = 6(s-1)/(s(2s-1)); r_s linear = the supremum over linear functions)",
            vec![format!("{} {} {:>8} {}", tau_s, head(&["r_s", "1/Gamma_s", "uniform", "r_s linear"]), "dropped", head(&["num. on dropped", "min kept b/max b"]))],
        ),
        (
            SEC_A5,
            "A5: norm of (S_I - S_R)(S_I' - S_R), window at cell 0, against sqrt(sinh(|L|t) sinh(|L'|t) / (sinh((|J|+|L|)t) sinh((|J|+|L'|)t))); pass if they agree to 1e-9",
            vec![format!("{:<6} {:>9} {}", "tau", "(L,J,L')", head(&["norm", "formula", "|difference|", "relative"]))],
        ),
        (
            SEC_B1,
            "B1: hidden variables, cut set = both end cells of the window\npass if B-all <= B-win, B-all <= B-crude, B-crude <= bound, B-lin <= B-all (each with 1e-9) and the numerators vanish on the dropped directions\n(bound = 1 - (1 - 1/Gamma_s)(1 - 1/Gamma_{s-1}); B-crude = sup (PHI_s - PHI_{s-2})/PHI_s)",
            vec![format!("{} {}", tau_s, head(&["B-win", "B-all", "B-lin", "B-all/B-lin", "s * B-all", "B-crude", "bound", "num. on dropped"]))],
        ),
        (
            SEC_B1_VERIFY,
            "B1 verification: SM_R symmetric (before symmetrization) and SM_R S_R = S_R for every window, to 1e-12; spectrum of SM_R in [0, 1] to 1e-12;\nB-win as the largest eigenvalue of SM_R - S_R against the generalized supremum, to 1e-9",
            vec![format!("{} {}", tau_s, head(&["max |SM - SM^T|", "max |SM S - S|", "min eig SM", "max eig SM", "B-win (eig)", "|B-win diff|"]))],
        ),
        (
            SEC_B2,
            "B2: hidden variables, cut set = the left end cell of the window\npass if B-all <= B-win, B-all <= B-crude, B-crude <= bound, B-lin <= B-all (each with 1e-9) and the numerators vanish on the dropped directions\n(bound = 1/Gamma_s; B-crude = sup (PHI_s - PHI_{s-1})/PHI_s)",
            vec![format!("{} {}", tau_s, head(&["B-win", "B-all", "B-lin", "B-all/B-lin", "s * B-all", "B-crude", "bound", "num. on dropped"]))],
        ),
        (
            SEC_B2_VERIFY,
            "B2 verification: as for B1",
            vec![format!("{} {}", tau_s, head(&["max |SM - SM^T|", "max |SM S - S|", "min eig SM", "max eig SM", "B-win (eig)", "|B-win diff|"]))],
        ),
        (
            SEC_V1,
            "V1: negligible constraint, tau = 0.5: B-all and B-lin against lambda |C| / s, lambda = tau^4/(1 + tau^4) (no criterion)",
            vec![format!("{:<6} {:>7} {:>3} {}", "tau", "variant", "s", head(&["B-all", "B-lin", "lambda |C| / s", "B-all / value", "B-lin / value"]))],
        ),
        (
            SEC_V2,
            "V2: rare flips, tau = 0.999: the two-end norm for (1, j, 1) against 1/(j+1) (no criterion)",
            vec![format!("{:<6} {:>9} {}", "tau", "(L,J,L')", head(&["norm", "formula", "1/(j+1)", "norm (j+1)"]))],
        ),
        (SEC_V3, "V3: window variance against brute force (startup self-test)", Vec::new()),
    ];
    for (index, title, header) in sections.iter() {
        println!();
        println!("{}", title);
        if report.bodies[*index].is_empty() {
            println!("(no cases)");
            continue;
        }
        for line in header {
            println!("{}", line);
        }
        for line in &report.bodies[*index] {
            println!("{}", line);
        }
    }

    println!();
    println!("Summary");
    if solver_ok {
        println!("{}  [pass]", solver_text);
    } else {
        let failed: Vec<&str> = solver_criteria.iter().filter(|(_, ok)| !ok).map(|(name, _)| *name).collect();
        println!("{}  [FAIL] not satisfied: {}", solver_text, failed.join("; "));
    }
    if lin.values_only > 0 {
        println!("eigenvalue computations without vectors (dimension above {}): {}", VERIFY_DIMENSION, lin.values_only);
    }
    println!("pass lines: {}", report.pass);
    println!("FAIL lines: {}", report.fail);
    println!("total run time: {:.1} s", start.elapsed().as_secs_f64());
    if report.fail > 0 {
        process::exit(1);
    }
}
