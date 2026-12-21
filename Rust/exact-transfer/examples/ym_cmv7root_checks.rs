//! YM-CMV7root checks T1-T3 (standard library only, one core).
//!
//! Registered in docs/plans/yang-mills-mass-gap/ledger/evidence/YM-CMV7root/registration.md.
//! T1: the profile function Theta(kappa) and its inverse, by two methods.
//! T2: amplification by separated copies on the infinite Ising chain, by exact transfer matrices.
//! T3: block energy of Fourier modes of the four-dimensional lattice Gaussian field.
//! Nothing here is a measurement of the Wilson law or of the native law.

use std::f64::consts::PI;

// ---------- normal tail ----------

/// P(|G| > h) for a standard normal G, from the error-function series or its continued fraction.
fn two_sided_tail(h: f64) -> f64 {
    let x = h / 2f64.sqrt();
    if x < 2.0 {
        let (mut term, mut sum, mut j) = (x, x, 0.0);
        while term.abs() > 1e-18 * sum.abs().max(1e-300) {
            j += 1.0;
            term *= -x * x / j;
            sum += term / (2.0 * j + 1.0);
            if j > 400.0 {
                break;
            }
        }
        1.0 - 2.0 / PI.sqrt() * sum
    } else {
        // Continued fraction erfc(x) = exp(-x^2)/sqrt(pi) * 1/(x + (1/2)/(x + 1/(x + (3/2)/(x + ...))))
        let mut tail = 0.0;
        for j in (1..=200).rev() {
            tail = (j as f64 / 2.0) / (x + tail);
        }
        (-x * x).exp() / PI.sqrt() / (x + tail)
    }
}

fn normal_density(g: f64) -> f64 {
    (-0.5 * g * g).exp() / (2.0 * PI).sqrt()
}

// ---------- the profile, method A (power series) ----------

/// (psi, psi') at g for the odd solution of psi'' - g psi' + psi/kappa = 0, psi'(0) = 1.
fn series(kappa: f64, g: f64) -> (f64, f64) {
    let (mut coefficient, mut power) = (1.0f64, g);
    let (mut value, mut slope) = (0.0, 0.0);
    let mut j = 0.0;
    loop {
        let term = coefficient * power;
        value += term;
        slope += if g == 0.0 { if j == 0.0 { 1.0 } else { 0.0 } } else { (2.0 * j + 1.0) * term / g };
        coefficient *= (2.0 * j + 1.0 - 1.0 / kappa) / ((2.0 * j + 2.0) * (2.0 * j + 3.0));
        power *= g * g;
        j += 1.0;
        if (coefficient * power).abs() < 1e-19 && j > 6.0 || j > 2000.0 {
            return (value, slope);
        }
    }
}

fn first_critical_point(kappa: f64) -> f64 {
    let step = 0.02 * kappa.sqrt();
    let mut right = step;
    while series(kappa, right).1 > 0.0 {
        right += step;
        if right > 12.0 {
            return f64::INFINITY;
        }
    }
    let mut left = right - step;
    for _ in 0..80 {
        let middle = 0.5 * (left + right);
        if series(kappa, middle).1 > 0.0 {
            left = middle;
        } else {
            right = middle;
        }
    }
    0.5 * (left + right)
}

fn theta_of(kappa: f64) -> f64 {
    if kappa >= 1.0 {
        return 0.0;
    }
    let h = first_critical_point(kappa);
    if h.is_infinite() { 0.0 } else { two_sided_tail(h) }
}

fn inverse_theta(theta: f64) -> f64 {
    let (mut low, mut high) = (1e-8f64, 1.0 - 1e-9);
    for _ in 0..70 {
        let middle = 0.5 * (low + high);
        if theta_of(middle) > theta {
            low = middle;
        } else {
            high = middle;
        }
    }
    0.5 * (low + high)
}

// ---------- the profile, method B (Runge-Kutta and quadrature) ----------

struct MethodB {
    critical_point: f64,
    identity_left: f64,
    identity_right: f64,
}

fn runge_kutta_step(kappa: f64, g: f64, y: [f64; 2], dt: f64) -> [f64; 2] {
    let field = |g: f64, y: [f64; 2]| [y[1], g * y[1] - y[0] / kappa];
    let k1 = field(g, y);
    let k2 = field(g + dt / 2.0, [y[0] + dt / 2.0 * k1[0], y[1] + dt / 2.0 * k1[1]]);
    let k3 = field(g + dt / 2.0, [y[0] + dt / 2.0 * k2[0], y[1] + dt / 2.0 * k2[1]]);
    let k4 = field(g + dt, [y[0] + dt * k3[0], y[1] + dt * k3[1]]);
    [
        y[0] + dt / 6.0 * (k1[0] + 2.0 * k2[0] + 2.0 * k3[0] + k4[0]),
        y[1] + dt / 6.0 * (k1[1] + 2.0 * k2[1] + 2.0 * k3[1] + k4[1]),
    ]
}

fn method_b(kappa: f64) -> MethodB {
    let dt = 1e-3 * kappa.sqrt();
    let (mut g, mut y) = (0.0, [0.0, 1.0]);
    // Locate the critical point: march, then refine the last step by bisection on the step length.
    loop {
        let next = runge_kutta_step(kappa, g, y, dt);
        if next[1] <= 0.0 {
            break;
        }
        y = next;
        g += dt;
    }
    let (mut low, mut high) = (0.0, dt);
    for _ in 0..60 {
        let middle = 0.5 * (low + high);
        if runge_kutta_step(kappa, g, y, middle)[1] > 0.0 { low = middle } else { high = middle }
    }
    let h = g + low;
    // Resolve [0, h] with an even number of steps and integrate by Simpson's rule.
    let count = 4000usize;
    let dh = h / count as f64;
    let (mut y, mut psi, mut slope) = ([0.0, 1.0], vec![0.0], vec![1.0]);
    for i in 0..count {
        y = runge_kutta_step(kappa, i as f64 * dh, y, dh);
        psi.push(y[0]);
        slope.push(y[1]);
    }
    let scale = 0.5 / psi[count];
    let simpson = |f: &dyn Fn(usize) -> f64| {
        let mut sum = f(0) + f(count);
        for i in 1..count {
            sum += if i % 2 == 1 { 4.0 } else { 2.0 } * f(i);
        }
        sum * dh / 3.0
    };
    let inside = simpson(&|i| normal_density(i as f64 * dh));
    let tail = 1.0 - 2.0 * inside;
    let variance = 2.0 * simpson(&|i| (scale * psi[i]).powi(2) * normal_density(i as f64 * dh)) + 0.25 * tail;
    let energy = 2.0 * simpson(&|i| (scale * slope[i]).powi(2) * normal_density(i as f64 * dh));
    MethodB { critical_point: h, identity_left: variance - kappa * energy, identity_right: 0.25 * tail }
}

fn check_t1() -> bool {
    println!("T1 profile function");
    println!("{:>8} {:>14} {:>11} {:>14} {:>11} {:>11}", "kappa", "h", "|dh|", "Theta", "|(I)|", "(1-T)/sqrt k");
    let (mut agree, mut decreasing, mut previous) = (true, true, 2.0);
    let mut small_kappa_constant = 0.0;
    for &kappa in &[0.001, 0.01, 0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 0.9, 0.95] {
        let h = first_critical_point(kappa);
        let theta = two_sided_tail(h);
        let b = method_b(kappa);
        let gap_h = (h - b.critical_point).abs();
        let gap_identity = (b.identity_left - b.identity_right).abs().max((b.identity_left - theta / 4.0).abs());
        let constant = (1.0 - theta) / kappa.sqrt();
        if kappa == 0.001 {
            small_kappa_constant = constant;
        }
        agree &= gap_h <= 1e-7 && gap_identity <= 1e-7;
        decreasing &= theta < previous;
        previous = theta;
        println!("{kappa:>8} {h:>14.10} {gap_h:>11.2e} {theta:>14.10} {gap_identity:>11.2e} {constant:>11.6}");
    }
    let limit_ok = (small_kappa_constant / (PI / 2.0).sqrt() - 1.0).abs() <= 0.02;
    let mut bound_ok = true;
    println!("{:>8} {:>14} {:>16} {:>8}", "theta", "c*(theta)", "(2/pi)(1-th)^2", "ratio");
    for &theta in &[0.01, 0.1, 0.25, 0.5, 0.75, 0.9, 0.99] {
        let (c, bound) = (inverse_theta(theta), 2.0 / PI * (1.0f64 - theta).powi(2));
        bound_ok &= c >= bound;
        println!("{theta:>8} {c:>14.9} {bound:>16.9} {:>8.4}", c / bound);
    }
    println!("T1 (a) {} (b) {} (c) {} (d) {}", verdict(agree), verdict(decreasing), verdict(limit_ok), verdict(bound_ok));
    agree && decreasing && limit_ok
}

// ---------- T2: the infinite Ising chain ----------

/// Joint law of (sum of the copies seen so far, spin at a site) with sums indexed by sum + size.
struct SumLaw {
    size: usize,
    weight: Vec<[f64; 2]>,
}

fn propagate(law: &SumLaw, correlation: f64) -> SumLaw {
    let (stay, flip) = ((1.0 + correlation) / 2.0, (1.0 - correlation) / 2.0);
    let weight = law.weight.iter().map(|w| [stay * w[0] + flip * w[1], flip * w[0] + stay * w[1]]).collect();
    SumLaw { size: law.size, weight }
}

/// Include the present spin (index 0 is -1, index 1 is +1) in the sum.
fn absorb(law: &SumLaw) -> SumLaw {
    let size = law.size + 1;
    let mut weight = vec![[0.0; 2]; 2 * size + 1];
    for (index, w) in law.weight.iter().enumerate() {
        weight[index][0] += w[0];
        weight[index + 2][1] += w[1];
    }
    SumLaw { size, weight }
}

fn check_t2() -> bool {
    println!("T2 amplification on the infinite Ising chain, b = 0.5, spacing 16");
    let (coupling, spacing) = (0.5f64, 16);
    let lambda = coupling.tanh();
    let equal = (1.0 + lambda * lambda) / 2.0;
    let energy_one = equal / (2.0 * coupling).cosh().powi(2) + (1.0 - equal);
    let gap = 1.0 - (2.0 * coupling).tanh();
    println!("E(x) = {energy_one:.9}, Var x = 1, single-site gap 1 - tanh 2b = {gap:.9}");
    let (step, one) = (lambda.powi(spacing - 1), lambda);
    let transition = |from: usize, to: usize| if from == to { (1.0 + one) / 2.0 } else { (1.0 - one) / 2.0 };
    let (mut limit_ok, mut gap_ok) = (true, true);
    println!("{:>7} {:>5} {:>13} {:>13} {:>13} {:>11}", "kappa", "N", "Var u_N", "E(u_N)", "defect/omega", "minus lim");
    for &ratio in &[2.0f64, 5.0] {
        let (omega, kappa) = (ratio * energy_one, 1.0 / ratio);
        let h = first_critical_point(kappa);
        let top = series(kappa, h).0;
        let limit = theta_of(kappa) / 4.0;
        let profile = |g: f64| {
            if g >= h { 1.0 } else if g <= -h { 0.0 } else { 0.5 + series(kappa, g).0 / (2.0 * top) }
        };
        for &copies in &[4usize, 16, 64, 256] {
            let root = (copies as f64).sqrt();
            // before[i]: law of the sum of the first i copies jointly with the spin one site before copy i+1.
            let mut before = vec![SumLaw { size: 0, weight: vec![[0.5, 0.5]] }];
            for i in 0..copies {
                let included = absorb(&propagate(&before[i], one));
                before.push(propagate(&included, step));
            }
            let total = &before[copies];
            let (mut mean, mut square) = (0.0, 0.0);
            for (index, w) in total.weight.iter().enumerate() {
                let u = profile((index as f64 - total.size as f64) / root);
                mean += (w[0] + w[1]) * u;
                square += (w[0] + w[1]) * u * u;
            }
            let variance = square - mean * mean;
            let table: Vec<f64> = (0..=2 * copies).map(|s| profile((s as f64 - copies as f64) / root)).collect();
            let mut energy = 0.0;
            for i in 0..copies {
                let (left, right) = (&before[i], &before[copies - 1 - i]);
                for a in 0..2 {
                    for b in 0..2 {
                        let up = transition(a, 1) * transition(1, b);
                        let down = transition(a, 0) * transition(0, b);
                        let q = up / (up + down);
                        let mut sum = 0.0;
                        for (la, wa) in left.weight.iter().enumerate() {
                            for (rc, wc) in right.weight.iter().enumerate() {
                                // Partial sum la - left.size + rc - right.size, with left.size + right.size = copies - 1.
                                let base = la + rc;
                                let jump = table[base + 2] - table[base];
                                sum += wa[a] * 2.0 * wc[b] * jump * jump;
                            }
                        }
                        energy += (up + down) * q * (1.0 - q) * sum;
                    }
                }
            }
            let defect = variance - energy / omega;
            let deviation = defect - limit;
            println!("{kappa:>7} {copies:>5} {variance:>13.9} {energy:>13.9} {defect:>13.9} {deviation:>11.2e}");
            if copies == 64 {
                limit_ok &= deviation.abs() <= 0.01;
            }
            if copies == 256 {
                limit_ok &= deviation.abs() <= 0.003;
            }
            gap_ok &= gap * variance <= energy;
        }
        println!("        limit Theta(kappa)/4 = {limit:.9}");
    }
    println!("T2 (a) {} (b) {}", verdict(limit_ok), verdict(gap_ok));
    limit_ok && gap_ok
}

// ---------- T3: Gaussian modes in four dimensions ----------

fn cholesky(matrix: &mut [f64], n: usize) {
    for j in 0..n {
        for k in 0..j {
            let factor = matrix[j * n + k];
            for i in j..n {
                matrix[i * n + j] -= matrix[i * n + k] * factor;
            }
        }
        let pivot = matrix[j * n + j].sqrt();
        for i in j..n {
            matrix[i * n + j] /= pivot;
        }
    }
}

/// b^T M^-1 b from the lower Cholesky factor.
fn inverse_form(factor: &[f64], n: usize, b: &[f64]) -> f64 {
    let mut y = b.to_vec();
    for i in 0..n {
        for k in 0..i {
            y[i] -= factor[i * n + k] * y[k];
        }
        y[i] /= factor[i * n + i];
    }
    y.iter().map(|v| v * v).sum()
}

fn check_t3() -> bool {
    println!("T3 four-dimensional lattice Gaussian, block energy over variance of a Fourier mode");
    let (mut torsion_ok, mut massless_ok, mut massive_ok) = (true, true, true);
    for &(side, mass) in &[(2usize, 0.0f64), (3, 0.0), (2, 0.5), (3, 0.5)] {
        let sites = side.pow(4);
        let coordinate = |index: usize, axis: usize| index / side.pow(axis as u32) % side;
        let mut matrix = vec![0.0; sites * sites];
        for i in 0..sites {
            for j in 0..sites {
                let distance: usize = (0..4).map(|a| coordinate(i, a).abs_diff(coordinate(j, a))).sum();
                matrix[i * sites + j] = match distance {
                    0 => 8.0 + mass * mass,
                    1 => -1.0,
                    _ => 0.0,
                };
            }
        }
        cholesky(&mut matrix, sites);
        let ratio = |p: f64| {
            let cosine: Vec<f64> = (0..sites).map(|i| (p * coordinate(i, 0) as f64).cos()).collect();
            let sine: Vec<f64> = (0..sites).map(|i| (p * coordinate(i, 0) as f64).sin()).collect();
            let symbol = 4.0 * (p / 2.0).sin().powi(2) + mass * mass;
            symbol * (inverse_form(&matrix, sites, &cosine) + inverse_form(&matrix, sites, &sine)) / sites as f64
        };
        let at_zero = ratio(0.0);
        println!("n = {side}, m = {mass}, e(0) = {at_zero:.9}");
        println!("{:>6} {:>13} {:>13} {:>13} {:>13}", "L", "e(p)", "e(p)/p^2", "Theta om=.1", "Theta om=.01");
        let mut previous = -1.0;
        for &wavelength in &[8.0f64, 16.0, 32.0, 64.0, 128.0, 256.0] {
            let p = 2.0 * PI / wavelength;
            let e = ratio(p);
            let (first, second) = (theta_of(e / 0.1), theta_of(e / 0.01));
            println!("{wavelength:>6} {e:>13.9} {:>13.9} {first:>13.9} {second:>13.9}", e / (p * p));
            if mass == 0.0 {
                if side == 2 && wavelength >= 64.0 {
                    torsion_ok &= (e / (p * p) / 0.25 - 1.0).abs() <= 0.01;
                }
                massless_ok &= first >= previous;
                if wavelength == 256.0 {
                    massless_ok &= first > 0.95;
                }
                previous = first;
            } else {
                massive_ok &= e >= 0.9 * at_zero && at_zero > 0.05;
            }
        }
    }
    println!("T3 (a) {} (b) {} (c) {}", verdict(torsion_ok), verdict(massless_ok), verdict(massive_ok));
    torsion_ok && massless_ok && massive_ok
}

/// Addendum 1 diagnostic: the massless modes at long wavelength.
fn diagnostic_t3d() -> bool {
    println!("T3d massless modes, long wavelengths (addendum 1)");
    let mut ok = true;
    for &(side, slope) in &[(2usize, 0.25f64), (3, 0.0)] {
        let sites = side.pow(4);
        let coordinate = |index: usize, axis: usize| index / side.pow(axis as u32) % side;
        let mut matrix = vec![0.0; sites * sites];
        for i in 0..sites {
            for j in 0..sites {
                let distance: usize = (0..4).map(|a| coordinate(i, a).abs_diff(coordinate(j, a))).sum();
                matrix[i * sites + j] = match distance {
                    0 => 8.0,
                    1 => -1.0,
                    _ => 0.0,
                };
            }
        }
        cholesky(&mut matrix, sites);
        // Slope of e(p)/|p|^2 at p = 0: the mean of Q_VV^-1 1. For side 2 it is 1/4 by hand.
        let torsion = inverse_form(&matrix, sites, &vec![1.0; sites]) / sites as f64;
        println!("n = {side}, slope at p = 0: {torsion:.12} (by hand for n = 2: {slope})");
        for &omega in &[0.1f64, 0.01] {
            let mut previous = f64::NAN;
            println!("{:>7} {:>6} {:>13} {:>13} {:>9}", "omega", "L", "e(p)", "1 - Theta", "ratio");
            for exponent in 8..=12 {
                let wavelength = 2f64.powi(exponent);
                let p = 2.0 * PI / wavelength;
                let cosine: Vec<f64> = (0..sites).map(|i| (p * coordinate(i, 0) as f64).cos()).collect();
                let sine: Vec<f64> = (0..sites).map(|i| (p * coordinate(i, 0) as f64).sin()).collect();
                let form = inverse_form(&matrix, sites, &cosine) + inverse_form(&matrix, sites, &sine);
                let e = 4.0 * (p / 2.0).sin().powi(2) * form / sites as f64;
                let missing = 1.0 - theta_of(e / omega);
                let ratio = missing / previous;
                println!("{omega:>7} {wavelength:>6} {e:>13.6e} {missing:>13.9} {ratio:>9.5}");
                if previous < 0.1 {
                    ok &= (0.49..=0.51).contains(&ratio);
                }
                if side == 3 && omega == 0.1 && exponent == 12 {
                    ok &= missing < 0.01;
                }
                previous = missing;
            }
        }
    }
    println!("T3d {}", verdict(ok));
    ok
}

fn verdict(ok: bool) -> &'static str {
    if ok { "PASS" } else { "FAIL" }
}

fn main() {
    let results = [check_t1(), check_t2(), check_t3()];
    println!("summary: T1 {} T2 {} T3 {}", verdict(results[0]), verdict(results[1]), verdict(results[2]));
    if std::env::args().any(|argument| argument == "extended") {
        diagnostic_t3d();
    }
}
