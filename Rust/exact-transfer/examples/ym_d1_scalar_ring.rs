//! YM-D1: exact check of the layer recursion on multi-particle spaces of a free scalar field.
//!
//! Model: a ring of N sites with the Gaussian law of precision -Laplacian + m^2. A linear
//! functional sum_x g_x phi_x is represented by the vector C^(1/2) g, so that the Euclidean inner
//! product is the covariance. For a window W of consecutive sites, P_W is the orthogonal
//! projection onto the functionals of the sites outside W; the conditional expectation given
//! the field outside W acts on the n-particle space (the n-fold tensor power, which contains
//! the homogeneous chaos of degree n) as the tensor power of P_W.
//!
//! With PHI_s = sum over the N windows of s sites of (1 - P_W^(tensor n)):
//!   C1  the norm of (P_I - P_R)(P_I' - P_R), R a window of s sites, I and I' the windows without
//!       the first and the last site, against rho_s = sinh(theta)/sinh(s theta),
//!       2 cosh(theta) = 2 + m^2;
//!   C2  the smallest eigenvalue of (PHI_(s-1) - PHI_(s-2)) - (1 - rho_s)^2 (PHI_s - PHI_(s-1))
//!       for n = 1, 2, 3 (n = 3 at one mass);
//!   C3  the supremum of (PHI_s - PHI_(s-1))/PHI_s for n = 1, 2 against 1/Gamma_s,
//!       Gamma_1 = 1, Gamma_s = 1 + (1 - rho_s)^2 Gamma_(s-1), and against 6s/((s+1)(2s+1)).

const SITES: usize = 8;
const TOLERANCE: f64 = 1.0e-9;

struct Checks {
    passed: usize,
    failed: usize,
}

impl Checks {
    fn tag(&mut self, ok: bool) -> &'static str {
        if ok {
            self.passed += 1;
            "[pass]"
        } else {
            self.failed += 1;
            "[FAIL]"
        }
    }
}

/// Cyclic Jacobi for a symmetric matrix (row-major, n x n). Returns the eigenvalues and, if
/// asked, the eigenvectors as the columns of the returned matrix.
fn jacobi(input: &[f64], n: usize, with_vectors: bool) -> (Vec<f64>, Vec<f64>) {
    let mut a = input.to_vec();
    let mut v = if with_vectors {
        let mut identity = vec![0.0; n * n];
        for i in 0..n {
            identity[i * n + i] = 1.0;
        }
        identity
    } else {
        Vec::new()
    };
    let total: f64 = a.iter().map(|x| x * x).sum::<f64>().sqrt().max(1.0e-300);
    for _sweep in 0..60 {
        let mut off = 0.0;
        for p in 0..n {
            for q in (p + 1)..n {
                off += a[p * n + q] * a[p * n + q];
            }
        }
        if off.sqrt() <= 1.0e-14 * total {
            break;
        }
        for p in 0..n {
            for q in (p + 1)..n {
                let apq = a[p * n + q];
                if apq.abs() <= 1.0e-18 * total {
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
                if with_vectors {
                    for k in 0..n {
                        let vkp = v[k * n + p];
                        let vkq = v[k * n + q];
                        v[k * n + p] = c * vkp - s * vkq;
                        v[k * n + q] = s * vkp + c * vkq;
                    }
                }
            }
        }
    }
    let values = (0..n).map(|i| a[i * n + i]).collect();
    (values, v)
}

fn multiply(a: &[f64], b: &[f64], n: usize) -> Vec<f64> {
    let mut out = vec![0.0; n * n];
    for i in 0..n {
        for k in 0..n {
            let aik = a[i * n + k];
            if aik == 0.0 {
                continue;
            }
            for j in 0..n {
                out[i * n + j] += aik * b[k * n + j];
            }
        }
    }
    out
}

fn transpose(a: &[f64], n: usize) -> Vec<f64> {
    let mut out = vec![0.0; n * n];
    for i in 0..n {
        for j in 0..n {
            out[j * n + i] = a[i * n + j];
        }
    }
    out
}

fn kronecker(a: &[f64], na: usize, b: &[f64], nb: usize) -> Vec<f64> {
    let n = na * nb;
    let mut out = vec![0.0; n * n];
    for i in 0..na {
        for j in 0..na {
            let aij = a[i * na + j];
            if aij == 0.0 {
                continue;
            }
            for k in 0..nb {
                for l in 0..nb {
                    out[(i * nb + k) * n + (j * nb + l)] = aij * b[k * nb + l];
                }
            }
        }
    }
    out
}

/// The columns C^(1/2) e_x of the functionals of the single sites.
fn site_vectors(mass_squared: f64) -> Vec<Vec<f64>> {
    let n = SITES;
    let mut precision = vec![0.0; n * n];
    for i in 0..n {
        precision[i * n + i] = 2.0 + mass_squared;
        precision[i * n + (i + 1) % n] -= 1.0;
        precision[i * n + (i + n - 1) % n] -= 1.0;
    }
    let (values, vectors) = jacobi(&precision, n, true);
    // C^(1/2) = V diag(lambda^(-1/2)) V^T.
    let mut root = vec![0.0; n * n];
    for i in 0..n {
        for j in 0..n {
            let mut sum = 0.0;
            for k in 0..n {
                sum += vectors[i * n + k] * vectors[j * n + k] / values[k].sqrt();
            }
            root[i * n + j] = sum;
        }
    }
    (0..n).map(|x| (0..n).map(|i| root[i * n + x]).collect()).collect()
}

/// Orthogonal projection onto the span of the site functionals outside the window
/// {start, ..., start + length - 1} (mod N).
fn exterior_projection(sites: &[Vec<f64>], start: usize, length: usize) -> Vec<f64> {
    let n = SITES;
    let mut basis: Vec<Vec<f64>> = Vec::new();
    for x in 0..n {
        let offset = (x + n - start) % n;
        if offset < length {
            continue;
        }
        let mut w = sites[x].clone();
        for _pass in 0..2 {
            for q in &basis {
                let overlap: f64 = w.iter().zip(q.iter()).map(|(a, b)| a * b).sum();
                for (wi, qi) in w.iter_mut().zip(q.iter()) {
                    *wi -= overlap * qi;
                }
            }
        }
        let norm: f64 = w.iter().map(|a| a * a).sum::<f64>().sqrt();
        assert!(norm > 1.0e-10, "the site functionals are linearly independent");
        for wi in w.iter_mut() {
            *wi /= norm;
        }
        basis.push(w);
    }
    let mut projection = vec![0.0; n * n];
    for q in &basis {
        for i in 0..n {
            for j in 0..n {
                projection[i * n + j] += q[i] * q[j];
            }
        }
    }
    projection
}

fn tensor_power(p: &[f64], particles: usize) -> (Vec<f64>, usize) {
    let mut out = p.to_vec();
    let mut dim = SITES;
    for _ in 1..particles {
        out = kronecker(&out, dim, p, SITES);
        dim *= SITES;
    }
    (out, dim)
}

/// PHI_s for s = 0, ..., N - 1 on the n-particle space.
fn window_sums(sites: &[Vec<f64>], particles: usize) -> (Vec<Vec<f64>>, usize) {
    let dim = SITES.pow(particles as u32);
    let mut sums = vec![vec![0.0; dim * dim]];
    for length in 1..SITES {
        let mut total = vec![0.0; dim * dim];
        for start in 0..SITES {
            let (power, _) = tensor_power(&exterior_projection(sites, start, length), particles);
            for (t, p) in total.iter_mut().zip(power.iter()) {
                *t -= p;
            }
            for i in 0..dim {
                total[i * dim + i] += 1.0;
            }
        }
        sums.push(total);
    }
    (sums, dim)
}

fn difference(a: &[f64], b: &[f64]) -> Vec<f64> {
    a.iter().zip(b.iter()).map(|(x, y)| x - y).collect()
}

/// sup <F, A F>/<F, B F> for symmetric positive semidefinite A, B with ker B inside ker A.
fn generalized_supremum(a: &[f64], b: &[f64], n: usize) -> f64 {
    let (values, vectors) = jacobi(b, n, true);
    let largest = values.iter().cloned().fold(0.0, f64::max);
    let kept: Vec<usize> = (0..n).filter(|&k| values[k] > 1.0e-10 * largest).collect();
    let m = kept.len();
    // U_keep diag(b^(-1/2)), as columns.
    let mut scaled = vec![0.0; n * m];
    for (column, &k) in kept.iter().enumerate() {
        let factor = 1.0 / values[k].sqrt();
        for i in 0..n {
            scaled[i * m + column] = vectors[i * n + k] * factor;
        }
    }
    let mut a_scaled = vec![0.0; n * m];
    for i in 0..n {
        for k in 0..n {
            let aik = a[i * n + k];
            if aik == 0.0 {
                continue;
            }
            for j in 0..m {
                a_scaled[i * m + j] += aik * scaled[k * m + j];
            }
        }
    }
    let mut reduced = vec![0.0; m * m];
    for i in 0..m {
        for j in 0..m {
            let mut sum = 0.0;
            for k in 0..n {
                sum += scaled[k * m + i] * a_scaled[k * m + j];
            }
            reduced[i * m + j] = sum;
        }
    }
    let (reduced_values, _) = jacobi(&reduced, m, false);
    reduced_values.iter().cloned().fold(f64::NEG_INFINITY, f64::max)
}

fn main() {
    let mut checks = Checks { passed: 0, failed: 0 };
    println!("YM-D1: the layer recursion on multi-particle spaces of a free scalar field on a ring of {SITES} sites");
    println!();
    for &mass_squared in &[0.01f64, 0.1, 1.0] {
        let theta = (1.0 + mass_squared / 2.0).acosh();
        let rho = |s: usize| theta.sinh() / (s as f64 * theta).sinh();
        let sites = site_vectors(mass_squared);
        println!("## m^2 = {mass_squared}: theta = {theta:.10}");

        println!("  C1: norm of (P_I - P_R)(P_I' - P_R) against sinh(theta)/sinh(s theta)");
        for s in 2..SITES {
            let p_r = exterior_projection(&sites, 0, s);
            let p_i = exterior_projection(&sites, 1, s - 1);
            let p_ip = exterior_projection(&sites, 0, s - 1);
            let product = multiply(&difference(&p_i, &p_r), &difference(&p_ip, &p_r), SITES);
            let gram = multiply(&transpose(&product, SITES), &product, SITES);
            let (values, _) = jacobi(&gram, SITES, false);
            let norm = values.iter().cloned().fold(0.0, f64::max).sqrt();
            let expected = rho(s);
            println!(
                "    s = {s}: norm = {norm:.12}, formula = {expected:.12}, 1/s = {:.6}, difference {:.2e} {}",
                1.0 / s as f64,
                (norm - expected).abs(),
                checks.tag((norm - expected).abs() <= TOLERANCE)
            );
        }

        let mut gamma = vec![f64::NAN; SITES];
        gamma[1] = 1.0;
        for s in 2..SITES {
            gamma[s] = 1.0 + (1.0 - rho(s)).powi(2) * gamma[s - 1];
        }

        let most_particles = if mass_squared == 0.1 { 3 } else { 2 };
        for particles in 1..=most_particles {
            let (sums, dim) = window_sums(&sites, particles);
            println!("  n = {particles} particles (dimension {dim})");
            for s in 2..SITES {
                let lower = difference(&sums[s - 1], &sums[s - 2]);
                let upper = difference(&sums[s], &sums[s - 1]);
                let factor = (1.0 - rho(s)).powi(2);
                let gap: Vec<f64> = lower.iter().zip(upper.iter()).map(|(l, u)| l - factor * u).collect();
                let (values, _) = jacobi(&gap, dim, false);
                let smallest = values.iter().cloned().fold(f64::INFINITY, f64::min);
                let mut line = format!(
                    "    s = {s}: C2 smallest eigenvalue {smallest:.3e} {}",
                    checks.tag(smallest >= -TOLERANCE)
                );
                if particles <= 2 {
                    let supremum = generalized_supremum(&upper, &sums[s], dim);
                    let bound = 1.0 / gamma[s];
                    let uniform = 6.0 * s as f64 / ((s as f64 + 1.0) * (2.0 * s as f64 + 1.0));
                    line.push_str(&format!(
                        "; C3 sup (PHI_s - PHI_(s-1))/PHI_s = {supremum:.10}, 1/Gamma_s = {bound:.10}, uniform = {uniform:.6} {}",
                        checks.tag(supremum <= bound + TOLERANCE)
                    ));
                }
                println!("{line}");
            }
        }
        println!();
    }
    // Arithmetic on the exact formula: massless scalar field in d dimensions, a box of s layers
    // with transverse sides t. rho_i = sinh(theta)/sinh(i theta), 2 cosh(theta) = 2 + (d-1)
    // (2 - 2 cos(pi/(t+1))); Gamma_1 = 1, Gamma_i = 1 + (1 - rho_i)^2 Gamma_(i-1). Removing one
    // end layer of a cube keeps at least 1 - 1/Gamma_s; "power" = d s / Gamma_s is the growth
    // power of the averaged conditional variance of a cube that the recursion allows, to be
    // compared with d + 2 for a slowly varying linear functional and with 3 d from rho_i <= 1/i.
    println!("## Scalar cubes: the recursion with the exact rho_i (massless, transverse side t = s)");
    println!("  columns: s; loss of one layer 1/Gamma_s; power = d s/Gamma_s");
    let gamma_of = |dimension: usize, layers: usize, transverse: usize| -> f64 {
        let lambda = (dimension as f64 - 1.0)
            * (2.0 - 2.0 * (std::f64::consts::PI / (transverse as f64 + 1.0)).cos());
        let theta = (1.0 + lambda / 2.0).acosh();
        let mut gamma = 1.0;
        for i in 2..=layers {
            let rho = if theta > 0.0 {
                // sinh(theta)/sinh(i theta) without overflow.
                let x = i as f64 * theta;
                ((theta - x).exp()) * (1.0 - (-2.0 * theta).exp()) / (1.0 - (-2.0 * x).exp())
            } else {
                1.0 / i as f64
            };
            gamma = 1.0 + (1.0 - rho) * (1.0 - rho) * gamma;
        }
        gamma
    };
    let mut powers_close = true;
    for dimension in 1..=4usize {
        let mut line = format!("  d = {dimension}:");
        for &s in &[4usize, 8, 16, 32, 64, 128, 1024] {
            let gamma = gamma_of(dimension, s, s);
            let power = dimension as f64 * s as f64 / gamma;
            line.push_str(&format!(" s={s}: {:.4}, {:.3};", 1.0 / gamma, power));
            if s == 1024 && (power - (dimension as f64 + 2.0)).abs() > 0.25 {
                powers_close = false;
            }
        }
        println!("{line}");
    }
    println!(
        "  {} at s = 1024 the allowed power is within 0.25 of d + 2 in dimensions 1 to 4",
        checks.tag(powers_close)
    );
    println!(
        "  d = 4, box (4; 4,4,4): Gamma_4 = {:.6}, kept fraction {:.6}; with rho_i <= 1/i: kept {:.6}",
        gamma_of(4, 4, 4),
        1.0 - 1.0 / gamma_of(4, 4, 4),
        (4.0 * 5.0 * 9.0 / 6.0 - 16.0) / (4.0 * 5.0 * 9.0 / 6.0)
    );
    {
        let lambda = 3.0 * (2.0 - 2.0 * (std::f64::consts::PI / 5.0).cos());
        let theta = (1.0 + lambda / 2.0).acosh();
        let values: Vec<String> = (2..=6)
            .map(|i| format!("rho_{i} = {:.6}", theta.sinh() / (i as f64 * theta).sinh()))
            .collect();
        println!("  d = 4, transverse (4,4,4): theta = {theta:.6}; {}", values.join(", "));
    }
    println!();
    println!("Summary: {} passed, {} failed", checks.passed, checks.failed);
    if checks.failed > 0 {
        std::process::exit(1);
    }
}
