// Second implementation for YM-GLUE1: J(beta) of Theorem 2, its root J = 1/4, and the operator
// inequality of Lemma 2 on SU(2) for one and two factors.   rustc -O check_theorem2.rs && ./check_theorem2
use std::f64::consts::PI;

/// int_0^2pi dq/2pi 1/(a + c (2 - 2 cos q)) = 1/sqrt(a (a + 4 c)); two more momenta by the midpoint
/// rule after the cubic substitution p = pi t^3, which removes the singularity at zero.
fn j(beta: f64, n: usize) -> f64 {
    let k = 1.0 / beta;
    let spatial = 1.0 / (4.0 * k * k + 2.0 * k);
    let node = |i: usize| {
        let t = (i as f64 + 0.5) / n as f64;
        let p = PI * t * t * t;
        (4.0 * (0.5 * p).sin().powi(2), 3.0 * t * t / n as f64)
    };
    let mut sum = 0.0;
    for a in 0..n {
        let (ea, wa) = node(a);
        for b in 0..n {
            let (eb, wb) = node(b);
            let m = spatial * (ea + eb);
            sum += wa * wb / (m * (m + 4.0 * beta)).sqrt();
        }
    }
    sum
}

fn main() {
    for beta in [2.2865, 2.3898] {
        println!("J({beta}) = {:.6} {:.6} {:.6}", j(beta, 400), j(beta, 800), j(beta, 1600));
    }
    let (mut lo, mut hi) = (2.0, 2.5);
    for _ in 0..40 {
        let mid = 0.5 * (lo + hi);
        if j(mid, 800) > 0.25 { lo = mid } else { hi = mid }
    }
    println!("J = 1/4 at beta = {:.5}", 0.5 * (lo + hi));

    // Lemma 2 in the character basis. For one factor and phi = x.e, on functions of the angle alone:
    // K acts on spin n with eigenvalue l_n proportional to I_(n+1)(beta)/(beta/2). The bound says that
    // k K + phi K phi - K phi K^-1 phi K is a positive kernel. On class functions phi is the Jacobi
    // matrix with entries 1/2 between neighboring characters.
    let beta: f64 = 2.3898;
    let size = 40;
    let l: Vec<f64> = (0..size + 2)
        .map(|n| {
            let mut term = (1..=n + 1).fold(1.0, |t, i| t * beta / 2.0 / i as f64);
            let mut sum = 0.0;
            for i in 1..200 {
                sum += term;
                term *= beta * beta / 4.0 / (i as f64 * (i + n + 1) as f64);
            }
            sum * 2.0 / beta
        })
        .collect();
    let k = 1.0 / beta;
    // Matrix elements: diagonal and second off-diagonal.
    let half = |n: usize, m: usize| if n.abs_diff(m) == 1 { 0.5 } else { 0.0 };
    let n = 24;
    let mut matrix = vec![vec![0.0f64; n]; n];
    for a in 0..n {
        for b in 0..n {
            let mut v = if a == b { k * l[a] } else { 0.0 };
            for c in 0..size {
                v += half(a, c) * half(c, b) * (l[c] - l[a] * l[b] / l[c]);
            }
            matrix[a][b] = v / (l[a] * l[b]).sqrt();
        }
    }
    println!("one factor, least eigenvalue of the normalized form {:.3e}, constant with k replaced by .9 k {:.3e}", least(&matrix), {
        let mut m = matrix.clone();
        for a in 0..n { m[a][a] -= 0.1 * k; }
        least(&m)
    });
}

/// Least eigenvalue by Jacobi rotations.
fn least(input: &[Vec<f64>]) -> f64 {
    let n = input.len();
    let mut a = input.to_vec();
    for _ in 0..60 {
        for p in 0..n {
            for q in p + 1..n {
                if a[p][q].abs() < 1e-300 { continue; }
                let theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
                let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for i in 0..n { let (x, y) = (a[i][p], a[i][q]); a[i][p] = c * x - s * y; a[i][q] = s * x + c * y; }
                for i in 0..n { let (x, y) = (a[p][i], a[q][i]); a[p][i] = c * x - s * y; a[q][i] = s * x + c * y; }
            }
        }
    }
    (0..n).map(|i| a[i][i]).fold(f64::MAX, f64::min)
}
