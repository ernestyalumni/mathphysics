// YM-R110yn: numbers for the free field. No dependencies: rustc -O free_two_point.rs
//
// phi = free real scalar field of mass pi on R^2 (the lowest mode of the small torus, side = 1).
// Smearing: the mean over a segment of length 1/4 in the direction 2, at one time.
// g(t) = covariance of two such means at time distance t = 32 * int_0^{1/4} (1/4 - u) K0(pi sqrt(t^2 + u^2)) / (2 pi) du.
// kappa(J) = E[sin(X_0) sin(X_J)] for X = phi / sqrt(g(0)) = exp(-1) sinh(g(J) / g(0)).
// J(eta) = the smallest J with -ln(kappa(J) / 3) <= (pi + eta) J.
// n(eta) = the smallest number 6 * 2^j with n >= 4 J + 4 and 3 exp(-13 n / 40) <= kappa(J) / 3 (side of the long box).
use std::f64::consts::PI;

// K0(z) = int_0^inf exp(-z cosh s) ds, trapezoidal rule (converges faster than any power)
fn k0(z: f64) -> f64 {
    let h = 1.0 / 64.0;
    let mut sum = 0.5 * (-z).exp();
    let mut n = 1;
    loop {
        let a = z * (h * n as f64).cosh();
        if a > 745.0 { break; }
        sum += (-a).exp();
        n += 1;
    }
    sum * h
}

// midpoint rule after u = v^3 / 16 * 4 (u in [0, 1/4]); this removes the logarithm at u = 0, t = 0
fn g(t: f64, m: usize) -> f64 {
    let mut sum = 0.0;
    for i in 0..m {
        let v = (i as f64 + 0.5) / m as f64;
        let u = 0.25 * v * v * v;
        let du = 0.75 * v * v / m as f64;
        sum += (0.25 - u) * k0(PI * (t * t + u * u).sqrt()) / (2.0 * PI) * du;
    }
    32.0 * sum
}

fn main() {
    let (g0, g0b) = (g(0.0, 4000), g(0.0, 8000));
    println!("variance g(0) = {:.6} (with half the step: {:.6})", g0, g0b);
    // control: K0(1) = 0.42102443824070833
    println!("control K0(1) = {:.14}", k0(1.0));
    let kappa = |j: f64| (-1.0f64).exp() * (g(j, 400) / g0b).sinh();
    for j in [1, 2, 3, 5, 10, 20, 40] {
        let k = kappa(j as f64);
        println!("J = {:3}: kappa = {:.3e}, -ln(kappa/3)/J - pi = {:.4}", j, k, -(k / 3.0).ln() / j as f64 - PI);
    }
    for eta in [1.0, 0.5, 0.2, 0.1, 0.05, 0.01] {
        let mut j = 1;
        while -(kappa(j as f64) / 3.0).ln() > (PI + eta) * j as f64 { j += 1; if j > 230 { break; } }
        if j > 230 { println!("eta = {:5}: J = more than 230 (underflow)", eta); continue; }
        let need = 40.0 / 13.0 * (9.0 / kappa(j as f64)).ln();
        let mut n = 6;
        while (n as f64) < need || n < 4 * j + 4 { n *= 2; }
        println!("eta = {:5}: J = {}, n >= {:.1}, n = {}", eta, j, need, n);
    }
}
