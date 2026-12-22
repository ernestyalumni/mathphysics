//! YM-GLUE1 scalar inputs of the period-two and diagonal-quotient theorems. Double precision, no interval arithmetic: computed.
//! Usage: ym_glue1_scalar green | rate <theta0> <cell> <n_quad> | fock
//! Notation of the note: k = 1/beta, c = infrared constants, u = mean half-trace of the plaquettes of one type.
use lattice_gauge::philox::Stream;
use lattice_gauge::su2::haar;
use std::f64::consts::PI;

const BETA: f64 = 11949.0 / 5000.0;

/// exp(-x) I_n(x) by the periodic trapezoidal rule.
fn bessel_scaled(n: i32, x: f64) -> f64 {
    let m = 400;
    let ends = 0.5 * (1.0 + (-2.0 * x).exp() * if n % 2 == 0 { 1.0 } else { -1.0 });
    let sum: f64 = (1..m).map(|j| PI * j as f64 / m as f64).map(|t| (x * (t.cos() - 1.0)).exp() * (n as f64 * t).cos()).sum();
    (ends + sum) / m as f64
}

/// Integral over the Brillouin zone of 1/sum_i a_i E_i, E_i = 2(1 - cos p_i), as int_0^inf prod_i exp(-2 a_i t) I_0(2 a_i t) dt.
fn green(a: [f64; 3]) -> f64 {
    let (h, top) = (0.01, 7.0f64);
    let steps = ((top + 16.0) / h) as usize;
    let f = |y: f64| y.exp() * a.iter().map(|x| bessel_scaled(0, 2.0 * x * y.exp())).product::<f64>();
    let body: f64 = (0..=steps).map(|i| f(-16.0 + i as f64 * h) * if i == 0 || i == steps { 0.5 * h } else { h }).sum();
    let end = top.exp();
    body + 2.0 * end / a.iter().map(|x| (4.0 * PI * x * end).sqrt()).product::<f64>()
}

fn root(f: impl Fn(f64) -> f64, mut lo: f64, mut hi: f64) -> f64 {
    for _ in 0..50 {
        let mid = 0.5 * (lo + hi);
        if f(mid) > 0.0 { lo = mid } else { hi = mid }
    }
    0.5 * (lo + hi)
}

fn print_green() {
    let g = green([1.0; 3]);
    println!("G = {g:.9} (published 3D value 0.252731...)");
    let c2 = |b: f64| 2.0 / b + 4.0 / (b * b);
    let j = |b: f64| green([b, 1.0 / c2(b), 1.0 / c2(b)]);
    println!("diagonal quotient: J({BETA}) = {:.6}; J = 1/4 at beta = {:.5}", j(BETA), root(|b| j(b) - 0.25, 1.5, 3.0));
    for p in 1..=5 {
        println!("period {p}: (1 + 4/b)^P = 1 + 1/G at beta = {:.4}", 4.0 / ((1.0 + 1.0 / g).powf(1.0 / p as f64) - 1.0));
    }
    let x = 6.0 * BETA;
    println!("r(6 beta) = I_2/I_1 = {:.6}", bessel_scaled(2, x) / bessel_scaled(1, x));
}

/// The infrared constant c(zeta; u, m) of the note.
fn infrared_constant(z: f64, u: f64, m: f64) -> f64 {
    let k = 1.0 / BETA;
    let (k0, ka) = (k + 12.0 * z * z * k.powi(3), 4.0 * z * z * k * k);
    let (b0, la) = (1.0 + 16.0 * z * z * k * k, 4.0 * z * z * k);
    4.0 * (k0 * k0 + 2.0 * k0 * ka * u + ka * ka)
        + 2.0 * (k0 * (b0 + ka) * u + k0 * la + ka * (b0 + ka + la) - 4.0 * z * k * (k0 + ka * u))
        + ((b0 + la).powi(2) - 1.0 + 16.0 * (z * k).powi(4)) * m
        - 2.0 * z * k * b0 * u
        + 8.0 * z * z * k * k * (b0 + la) * m
        + 16.0 * z * z * k * k * m
        - 8.0 * (z * k).powi(3) * u
}

fn best_constant(u: f64) -> f64 {
    (0..80).map(|i| infrared_constant(i as f64 / 400.0, u, 0.25)).fold(f64::INFINITY, f64::min)
}

/// Upper bound B(l; u_s, u_t) of l1 m + ls n_s + lt n_t if every momentum channel of the loop has energy at least theta0.
fn upper(l: [f64; 3], us: f64, ut: f64, theta0: f64, n: usize) -> f64 {
    let (cs, ct) = (best_constant(us), best_constant(ut));
    let tanh = (theta0 / 2.0).tanh();
    let mut total = 0.0;
    for i in 0..n {
        for j in 0..=i {
            let (p, q) = ((i as f64 + 0.5) * PI / n as f64, (j as f64 + 0.5) * PI / n as f64);
            let cc = p.cos() + q.cos();
            let e = ct / cs * (4.0 - 2.0 * cc);
            let a = l[0] + l[1] * cc / 2.0;
            let gapped = (a + l[2] * (-theta0).exp()).max(0.0) / (tanh * (e + 4.0));
            let theta = (1.0 + e / 2.0).acosh();
            let free = if a >= l[2] {
                (a + l[2] * (-theta).exp()) / (2.0 * theta.sinh())
            } else if a + l[2] <= 0.0 {
                0.0
            } else {
                // positive part of a + lt cos x: exact endpoints are not needed, the midpoint rule is refined with n
                let m = 8 * n;
                (0..m).map(|s| (s as f64 + 0.5) * PI / m as f64).map(|x| (a + l[2] * x.cos()).max(0.0) / (e + 2.0 - 2.0 * x.cos())).sum::<f64>() / m as f64
            };
            total += if i == j { 1.0 } else { 2.0 } * ct * gapped.min(free);
        }
    }
    total / (n * n) as f64
}

fn ratio(l: [f64; 3], low: [f64; 2], high: [f64; 2], theta0: f64, n: usize) -> f64 {
    (l[0] + l[1] * low[0] * low[0] + l[2] * low[1] * low[1]) / 4.0 / upper(l, high[0], high[1], theta0, n)
}

fn optimize(low: [f64; 2], high: [f64; 2], theta0: f64, n: usize) -> (f64, [f64; 3]) {
    let mut best = (0.0, [0.0; 3]);
    for start in [[1.0, 0.0, 0.0], [0.4, 0.4, 0.2], [0.2, 0.8, 0.0], [0.2, 0.0, 0.8]] {
        let (mut l, mut step) = (start, 0.2);
        let mut r = ratio(l, low, high, theta0, n);
        while step > 0.01 {
            let mut improved = false;
            for i in 0..3 {
                for s in [step, -step] {
                    let mut t = l;
                    t[i] = (t[i] + s).max(if i == 0 { 0.1 } else { 0.0 });
                    let v = ratio(t, low, high, theta0, n);
                    if v > r + 1e-9 {
                        (r, l, improved) = (v, t, true);
                    }
                }
            }
            if !improved {
                step *= 0.5;
            }
        }
        if r > best.0 {
            best = (r, l);
        }
    }
    best
}

fn rate(theta0: f64, cell: f64, n: usize) {
    let top = 0.8975;
    let mut stack = Vec::new();
    let m = (top / cell).ceil() as usize;
    let h = top / m as f64;
    for i in 0..m {
        for j in 0..m {
            stack.push(([i as f64 * h, j as f64 * h], h));
        }
    }
    let (mut worst, mut accepted, mut smallest) = ((f64::INFINITY, [0.0; 2], [0.0; 3]), 0usize, h);
    while let Some((low, w)) = stack.pop() {
        let high = [low[0] + w, low[1] + w];
        // coarse search for the weights, then the decision with the fine quadrature
        let (_, l) = optimize(low, high, theta0, 10);
        let r = ratio(l, low, high, theta0, n);
        if r > 1.0 {
            accepted += 1;
            smallest = f64::min(smallest, w);
        } else if w > cell / 64.0 {
            for d in [[0.0, 0.0], [0.5, 0.0], [0.0, 0.5], [0.5, 0.5]] {
                stack.push(([low[0] + d[0] * w, low[1] + d[1] * w], 0.5 * w));
            }
        } else {
            println!("theta0={theta0}: NOT EXCLUDED at u_s={:.4} u_t={:.4} ratio={r:.5}", low[0], low[1]);
            return;
        }
    }
    for i in 0..=36 {
        for j in 0..=36 {
            let u = [i as f64 * top / 36.0, j as f64 * top / 36.0];
            let (_, l) = optimize(u, u, theta0, 10);
            let r = ratio(l, u, u, theta0, n);
            if r < worst.0 {
                worst = (r, u, l);
            }
        }
    }
    println!("theta0={theta0}: excluded on all cells ({accepted} accepted, smallest width {smallest:.5}); least pointwise ratio {:.5} at u={:?} weights={:?}", worst.0, worst.1, worst.2);
}

/// Smallest pivot of a Cholesky factorization of a + shift, or None if a pivot is negative.
fn smallest_pivot(mut a: Vec<Vec<f64>>, shift: f64) -> f64 {
    let n = a.len();
    let mut least = f64::INFINITY;
    for j in 0..n {
        for i in j..n {
            let s: f64 = (0..j).map(|q| a[i][q] * a[j][q]).sum();
            let v = a[i][j] + if i == j { shift } else { 0.0 } - s;
            if i == j {
                least = least.min(v);
                if v <= 0.0 {
                    return v;
                }
                a[j][j] = v.sqrt();
            } else {
                a[i][j] = v / a[j][j];
            }
        }
    }
    least
}

fn fock() {
    let k = 1.0 / BETA;
    let points: Vec<[f64; 4]> = (0..14).map(|i| haar(&mut Stream::new(7, 0, i, 0)).a).collect();
    let n = points.len();
    let dot = |x: &[f64; 4], y: &[f64; 4]| (0..4).map(|a| x[a] * y[a]).sum::<f64>();
    let kernel: Vec<Vec<f64>> = points.iter().map(|x| points.iter().map(|y| (BETA * dot(x, y)).exp()).collect()).collect();
    // inverse of the kernel matrix by Gauss-Jordan elimination
    let mut w: Vec<Vec<f64>> = (0..n).map(|i| (0..2 * n).map(|j| if j < n { kernel[i][j] } else { f64::from(u8::from(j - n == i)) }).collect()).collect();
    for c in 0..n {
        let p = w[c][c];
        w[c].iter_mut().for_each(|v| *v /= p);
        let pivot = w[c].clone();
        for (r, row) in w.iter_mut().enumerate() {
            if r != c {
                let f = row[c];
                row.iter_mut().zip(&pivot).for_each(|(v, q)| *v -= f * q);
            }
        }
    }
    for (z, broken) in [(0.0, false), (0.075, false), (0.2, false), (0.5, false), (0.2, true)] {
        let mut m = vec![vec![0.0; 4 * n]; 4 * n];
        for i in 0..n {
            for j in 0..n {
                let (x, y) = (&points[i], &points[j]); // row argument x, column argument y = x'
                let c = dot(x, y);
                let a0 = k + 4.0 * z * z * k * k * c + 12.0 * z * z * k.powi(3);
                let b0 = 1.0 + 4.0 * z * z * k * c + 16.0 * z * z * k * k;
                let sign = if broken { 1.0 } else { -1.0 };
                for a in 0..4 {
                    for b in 0..4 {
                        // <hat z_a K_x, hat z_b K_y> = T_ab(x, y) exp(beta x.y)
                        let t = if a == b { a0 } else { 0.0 } + b0 * y[a] * x[b] + sign * 2.0 * z * k * (x[a] * x[b] + y[a] * y[b]) + 4.0 * z * z * k * k * x[a] * y[b];
                        let projected: f64 = (0..n)
                            .map(|p| (0..n).map(|q| points[p][a] * kernel[i][p] * w[p][n + q] * points[q][b] * kernel[q][j]).sum::<f64>())
                            .sum();
                        m[4 * i + a][4 * j + b] = t * kernel[i][j] - projected;
                    }
                }
            }
        }
        println!("fock zeta={z} {} smallest Cholesky pivot of Gram - projection + 1e-9: {:.3e}", if broken { "NEGATIVE CONTROL" } else { "" }, smallest_pivot(m, 1e-9));
    }
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    match a.first().map(String::as_str) {
        Some("green") => print_green(),
        Some("fock") => fock(),
        Some("rate") => rate(a[1].parse().unwrap(), a[2].parse().unwrap(), a[3].parse().unwrap()),
        _ => eprintln!("usage: ym_glue1_scalar green | fock | rate theta0 cell n_quad"),
    }
}
