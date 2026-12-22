//! YM-R552rare: pinned block gates at rare pins in solvable one-dimensional chains.
//! Registration: docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R552rare/registration.md
//! Standard library only. Usage: ym_r552rare_pins r1 | r1b | r2 | r2b | r3
//! The runs test formulas on explicit models. They say nothing about a gauge theory.

use std::f64::consts::PI;

type Matrix = Vec<f64>; // square, row major

const LOGARITHMIC_STEPS: usize = 12;

fn multiply(left: &[f64], right: &[f64], size: usize) -> Matrix {
    let mut out = vec![0.0; size * size];
    for i in 0..size {
        for k in 0..size {
            let value = left[i * size + k];
            if value == 0.0 {
                continue;
            }
            let row = &right[k * size..(k + 1) * size];
            for (o, r) in out[i * size..(i + 1) * size].iter_mut().zip(row) {
                *o += value * r;
            }
        }
    }
    out
}

/// Power of a nonnegative matrix, rescaled at every product (only ratios are used).
fn power(base: &[f64], exponent: usize, size: usize) -> Matrix {
    let rescale = |m: &mut Matrix| {
        let largest = m.iter().cloned().fold(0.0, f64::max);
        m.iter_mut().for_each(|v| *v /= largest);
    };
    let mut result: Option<Matrix> = None;
    let mut square = base.to_vec();
    let mut e = exponent;
    while e > 0 {
        if e & 1 == 1 {
            let mut next = match &result {
                None => square.clone(),
                Some(r) => multiply(r, &square, size),
            };
            rescale(&mut next);
            result = Some(next);
        }
        e >>= 1;
        if e > 0 {
            square = multiply(&square, &square, size);
            rescale(&mut square);
        }
    }
    result.expect("positive exponent")
}

/// Largest eigenvalue of a symmetric tridiagonal matrix by bisection (Sturm sequence).
fn tridiagonal_top(diagonal: &[f64], off: &[f64]) -> f64 {
    let n = diagonal.len();
    let mut low = -2.0;
    let mut high = 2.0;
    for i in 0..n {
        let left = if i > 0 { off[i - 1].abs() } else { 0.0 };
        let right = if i + 1 < n { off[i].abs() } else { 0.0 };
        high = f64::max(high, diagonal[i] + left + right);
        low = f64::min(low, diagonal[i] - left - right);
    }
    for _ in 0..200 {
        let mid = 0.5 * (low + high);
        // count eigenvalues above mid
        let mut above = 0;
        let mut d = diagonal[0] - mid;
        if d > 0.0 {
            above += 1;
        }
        for i in 1..n {
            let previous = if d.abs() < 1e-300 { 1e-300 } else { d };
            d = diagonal[i] - mid - off[i - 1] * off[i - 1] / previous;
            if d > 0.0 {
                above += 1;
            }
        }
        if above > 0 {
            low = mid;
        } else {
            high = mid;
        }
    }
    0.5 * (low + high)
}

/// Second singular value of a joint law: the maximal correlation of its two coordinates.
fn maximal_correlation(joint: &[f64], rows: usize, columns: usize) -> f64 {
    let total: f64 = joint.iter().sum();
    let mut left = vec![0.0; rows];
    let mut right = vec![0.0; columns];
    for i in 0..rows {
        for j in 0..columns {
            let p = joint[i * columns + j] / total;
            left[i] += p;
            right[j] += p;
        }
    }
    let kernel: Vec<f64> = (0..rows * columns)
        .map(|k| {
            let (i, j) = (k / columns, k % columns);
            if left[i] < 1e-200 || right[j] < 1e-200 {
                0.0
            } else {
                joint[k] / total / (left[i].sqrt() * right[j].sqrt())
            }
        })
        .collect();
    let top: Vec<f64> = right.iter().map(|p| p.sqrt()).collect();
    let project = |v: &mut Vec<f64>, u: &[f64]| {
        let c: f64 = v.iter().zip(u).map(|(a, b)| a * b).sum();
        v.iter_mut().zip(u).for_each(|(a, b)| *a -= c * b);
    };
    let apply = |v: &[f64]| -> Vec<f64> {
        let mut w = vec![0.0; rows];
        for i in 0..rows {
            w[i] = kernel[i * columns..(i + 1) * columns].iter().zip(v).map(|(a, b)| a * b).sum();
        }
        let mut z = vec![0.0; columns];
        for i in 0..rows {
            for (o, k) in z.iter_mut().zip(&kernel[i * columns..(i + 1) * columns]) {
                *o += k * w[i];
            }
        }
        z
    };
    // Lanczos with full reorthogonalization on kernel^T kernel, orthogonal to the top vector
    let mut state = 0x9E3779B97F4A7C15u64;
    let mut vector: Vec<f64> = top
        .iter()
        .map(|t| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            t * ((state >> 11) as f64 / (1u64 << 53) as f64 - 0.5)
        })
        .collect();
    project(&mut vector, &top);
    let steps = 120.min(columns - 1);
    let mut basis: Vec<Vec<f64>> = Vec::new();
    let (mut diagonal, mut off) = (Vec::new(), Vec::new());
    for step in 0..steps {
        let norm = vector.iter().map(|v| v * v).sum::<f64>().sqrt();
        if norm < 1e-14 {
            break;
        }
        if step > 0 {
            off.push(norm);
        }
        vector.iter_mut().for_each(|v| *v /= norm);
        basis.push(vector.clone());
        let mut next = apply(&vector);
        diagonal.push(next.iter().zip(&vector).map(|(a, b)| a * b).sum::<f64>());
        for _ in 0..2 {
            project(&mut next, &top);
            for b in &basis {
                project(&mut next, b);
            }
        }
        vector = next;
    }
    off.truncate(diagonal.len().saturating_sub(1));
    tridiagonal_top(&diagonal, &off).max(0.0).sqrt()
}

struct Chain {
    grid: Vec<f64>,
    step: Matrix, // one-step transfer matrix
    potential: fn(f64) -> f64,
    mesh: f64,
    shift: f64,
}

impl Chain {
    fn new(low: f64, high: f64, spacing: f64, mesh: f64, potential: fn(f64) -> f64) -> Chain {
        let size = ((high - low) / spacing).round() as usize + 1;
        let grid: Vec<f64> = (0..size).map(|i| low + spacing * i as f64).collect();
        let shift = grid.iter().map(|x| potential(*x)).fold(f64::INFINITY, f64::min);
        let mut step = vec![0.0; size * size];
        for i in 0..size {
            for j in 0..size {
                let d = grid[i] - grid[j];
                let v = 0.5 * (potential(grid[i]) + potential(grid[j])) - shift;
                step[i * size + j] = (-d * d / (2.0 * mesh) - mesh * v).exp();
            }
        }
        Chain { grid, step, potential, mesh, shift }
    }

    /// Weight of the paths of `count` steps from the pin, as a function of the end point.
    fn from_pin(&self, pin: f64, count: usize) -> Vec<f64> {
        let size = self.grid.len();
        let mut log: Vec<f64> = self
            .grid
            .iter()
            .map(|x| {
                let d = x - pin;
                -d * d / (2.0 * self.mesh) - self.mesh * (0.5 * (self.potential)(*x) - 0.5 * self.shift)
            })
            .collect();
        let largest = log.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        log.iter_mut().for_each(|l| *l -= largest);
        // The first steps from a high pin span hundreds of decades, so they use logarithms.
        let start = LOGARITHMIC_STEPS.min(count);
        let grid = &self.grid;
        let site: Vec<f64> = grid.iter().map(|x| 0.5 * self.mesh * ((self.potential)(*x) - self.shift)).collect();
        for _ in 1..start {
            let mut next = vec![f64::NEG_INFINITY; size];
            for i in 0..size {
                let exponent = |j: usize| {
                    let d = grid[i] - grid[j];
                    log[j] - site[j] - d * d / (2.0 * self.mesh)
                };
                let top = (0..size).map(exponent).fold(f64::NEG_INFINITY, f64::max);
                let sum: f64 = (0..size).map(|j| (exponent(j) - top).exp()).sum();
                next[i] = top + sum.ln() - site[i];
            }
            let top = next.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
            next.iter_mut().for_each(|l| *l -= top);
            log = next;
        }
        let mut vector: Vec<f64> = log.iter().map(|l| l.exp()).collect();
        for _ in start..count {
            let mut next = vec![0.0; size];
            for i in 0..size {
                next[i] = self.step[i * size..(i + 1) * size].iter().zip(&vector).map(|(a, b)| a * b).sum();
            }
            let top = next.iter().cloned().fold(0.0, f64::max);
            next.iter_mut().for_each(|v| *v /= top);
            vector = next;
        }
        vector
    }

    fn angle(&self, middle: &[f64], pins: (f64, f64), count: usize) -> f64 {
        let size = self.grid.len();
        let (a, b) = (self.from_pin(pins.0, count), self.from_pin(pins.1, count));
        let mut joint = vec![0.0; size * size];
        for i in 0..size {
            for j in 0..size {
                joint[i * size + j] = a[i] * middle[i * size + j] * b[j];
            }
        }
        maximal_correlation(&joint, size, size)
    }
}

fn gaussian_angle(mesh: f64, count: usize, gap: usize) -> f64 {
    let kappa = (1.0 + mesh * mesh / 2.0).acosh();
    let s = |n: usize| (kappa * n as f64).sinh();
    s(count) / s(count + gap)
}

fn run_angles() {
    println!("R1: angle rho(y,y) = maximal correlation of phi(l) and phi(3l/2), pins at 0 and 5l/2");
    let widths = [1usize, 2, 3];
    let quadratic: fn(f64) -> f64 = |x| 0.5 * x * x;
    let quartic: fn(f64) -> f64 = |x| x.powi(4);
    let double_well: fn(f64) -> f64 = |x| (x * x - 2.0).powi(2);
    let linear: fn(f64) -> f64 = |x| x.abs();
    let wells: fn(f64) -> f64 = |x| x.abs() * (2.0 - (2.0 * PI * x).cos());
    let wide = [0.0, 0.5, 1.0, 2.0, 3.0, 5.0, 10.0, 20.0];
    let cases: [(&str, fn(f64) -> f64, f64, f64, f64, usize); 6] = [
        ("G  phi^2/2", quadratic, -8.0, 24.0, 0.08, 16),
        ("G  phi^2/2", quadratic, -8.0, 24.0, 0.08, 32),
        ("A  phi^4", quartic, -4.0, 21.0, 0.05, 32),
        ("A  phi^4", quartic, -4.0, 21.0, 0.04, 64),
        ("A2 (phi^2-2)^2", double_well, -4.5, 21.0, 0.05, 32),
        ("A2 (phi^2-2)^2", double_well, -4.5, 21.0, 0.04, 64),
    ];
    for (name, potential, low, high, spacing, inverse_mesh) in cases {
        let mesh = 1.0 / inverse_mesh as f64;
        let chain = Chain::new(low, high, spacing, mesh, potential);
        for l in widths {
            let (count, gap) = (l * inverse_mesh, l * inverse_mesh / 2);
            let middle = power(&chain.step, gap, chain.grid.len());
            print!("{name}  1/a={inverse_mesh} l={l}:");
            if name.starts_with('G') {
                print!(" formula {:.8};", gaussian_angle(mesh, count, gap));
            }
            for y in wide {
                print!(" y={y}:{:.8}", chain.angle(&middle, (y, y), count));
            }
            print!(" y=(20,-3):{:.8}", chain.angle(&middle, (20.0, -3.0), count));
            println!();
        }
    }
    for inverse_mesh in [8usize, 16] {
        let mesh = 1.0 / inverse_mesh as f64;
        let chain = Chain::new(-10.0, 40.0, 0.08, mesh, linear);
        let size = chain.grid.len();
        for l in widths {
            let (count, gap) = (l * inverse_mesh, l * inverse_mesh / 2);
            let middle = power(&chain.step, gap, size);
            let length = 2.5 * l as f64;
            let edge = length * length / 8.0 + 3.0 * length.sqrt();
            print!("B  |phi|  1/a={inverse_mesh} l={l} L^2/8+3L^(1/2)={edge:.2}:");
            for y in [0.0, 1.0, 2.0, 4.0, 6.0, 8.0, 12.0, 16.0, 24.0, 32.0] {
                print!(" y={y}:{:.6}", chain.angle(&middle, (y, y), count));
            }
            println!();
            // stationary probability that both pins exceed a level, on the half line grid
            let ground = {
                let mut v = vec![1.0; size];
                for _ in 0..(20 * inverse_mesh) {
                    let mut next = vec![0.0; size];
                    for i in 0..size {
                        next[i] = chain.step[i * size..(i + 1) * size].iter().zip(&v).map(|(a, b)| a * b).sum();
                    }
                    let n = next.iter().map(|x| x * x).sum::<f64>().sqrt();
                    next.iter_mut().for_each(|x| *x /= n);
                    v = next;
                }
                v
            };
            let patch = power(&chain.step, 2 * count + gap, size);
            let mass = |level: f64| -> f64 {
                let mut sum = 0.0;
                for i in 0..size {
                    for j in 0..size {
                        if chain.grid[i] >= level && chain.grid[j] >= level {
                            sum += ground[i] * patch[i * size + j] * ground[j];
                        }
                    }
                }
                sum
            };
            let all = mass(f64::NEG_INFINITY);
            print!("   P(both pins >= y):");
            for y in [1.0, 2.0, 4.0, 6.0, 8.0] {
                print!(" y={y}:{:.3e}", mass(y) / all);
            }
            println!();
        }
    }
    for inverse_mesh in [128usize, 256] {
        let mesh = 1.0 / inverse_mesh as f64;
        for k in [4.0f64, 16.0, 36.0, 64.0, 100.0] {
            let low = if k < 6.0 { -4.0 } else { k - 5.0 };
            let chain = Chain::new(low, k + 4.0, if inverse_mesh == 128 { 0.03 } else { 0.02 }, mesh, wells);
            for l in widths {
                let (count, gap) = (l * inverse_mesh, l * inverse_mesh / 2);
                let middle = power(&chain.step, gap, chain.grid.len());
                let mut best = (0.0, 0.0);
                for i in 0..=40 {
                    let y = k + 0.3 + 0.01 * i as f64;
                    let rho = chain.angle(&middle, (y, y), count);
                    if rho > best.0 {
                        best = (rho, y);
                    }
                }
                let flat = chain.angle(&middle, (k, k), count);
                println!(
                    "C  |phi|(2-cos)  1/a={inverse_mesh} l={l} k={k}: max rho {:.8} (1-rho {:.3e}) at y=k+{:.2}; at the well y=k: {:.6}",
                    best.0, 1.0 - best.0, best.1 - k, flat
                );
            }
        }
    }
}


/// Addendum 1: descent from high pins (A, A2) and the two-state test at balanced pins (C).
fn run_extra() {
    println!("R1b (a): descent from high pins");
    let quartic: fn(f64) -> f64 = |x| x.powi(4);
    let double_well: fn(f64) -> f64 = |x| (x * x - 2.0).powi(2);
    let wells: fn(f64) -> f64 = |x| x.abs() * (2.0 - (2.0 * PI * x).cos());
    for (name, potential) in [("A", quartic), ("A2", double_well)] {
        for (inverse_mesh, spacing) in [(64usize, 0.05), (128, 0.035)] {
            let mesh = 1.0 / inverse_mesh as f64;
            let chain = Chain::new(-4.0, 32.0, spacing, mesh, potential);
            for l in [1usize, 2, 3] {
                let (count, gap) = (l * inverse_mesh, l * inverse_mesh / 2);
                let middle = power(&chain.step, gap, chain.grid.len());
                let values: Vec<f64> = [0.0, 5.0, 10.0, 20.0, 40.0]
                    .iter()
                    .map(|y| chain.angle(&middle, (*y, *y), count))
                    .collect();
                println!(
                    "{name} 1/a={inverse_mesh} l={l}: y=0:{:.6} 5:{:.6} 10:{:.6} 20:{:.6} 40:{:.6}; decrement ratio (10->20)/(5->10) = {:.3}",
                    values[0], values[1], values[2], values[3], values[4],
                    (values[2] - values[3]) / (values[1] - values[2])
                );
            }
        }
    }
    println!("R1b (b): model C, indicator w of phi(5l/4) > k+1/2 at the balanced pin");
    let inverse_mesh = 128usize;
    let mesh = 1.0 / inverse_mesh as f64;
    for k in [16.0f64, 36.0, 64.0, 100.0] {
        let chain = Chain::new(k - 5.0, k + 4.0, 0.03, mesh, wells);
        let size = chain.grid.len();
        for l in [1usize, 2, 3] {
            let count = l * inverse_mesh;
            let quarter = power(&chain.step, count / 4, size);
            let above = |i: usize| chain.grid[i] > k + 0.5;
            // returns P(w), and the summed conditional variances of w in the two blocks
            let evaluate = |y: f64| -> (f64, f64) {
                let end = chain.from_pin(y, count);
                let to_center = |v: &[f64]| -> Vec<f64> {
                    (0..size).map(|i| quarter[i * size..(i + 1) * size].iter().zip(v).map(|(a, b)| a * b).sum()).collect()
                };
                let side = to_center(&end); // weight of one side, seen from the center
                let total: f64 = side.iter().map(|x| x * x).sum();
                let up: f64 = (0..size).filter(|i| above(*i)).map(|i| side[i] * side[i]).sum::<f64>() / total;
                // block 0 is redrawn given phi(3l/2): P(w | phi(3l/2) = x) from the other side
                let mut energy = 0.0;
                for x in 0..size {
                    let row = &quarter[x * size..(x + 1) * size];
                    let all: f64 = row.iter().zip(&side).map(|(a, b)| a * b).sum();
                    if all <= 0.0 {
                        continue;
                    }
                    let high: f64 = (0..size).filter(|i| above(*i)).map(|i| row[i] * side[i]).sum::<f64>() / all;
                    energy += end[x] * all / total * high * (1.0 - high);
                }
                (up, 2.0 * energy)
            };
            let (mut low, mut high) = (k + 0.3, k + 0.9);
            for _ in 0..40 {
                let mid = 0.5 * (low + high);
                if evaluate(mid).0 < 0.5 {
                    low = mid;
                } else {
                    high = mid;
                }
            }
            let pin = 0.5 * (low + high);
            let (up, energy) = evaluate(pin);
            println!("k={k} l={l}: pin k+{:.4}, P(w)={up:.4}, energy/variance = {:.3e}", pin - k, energy / (up * (1.0 - up)));
        }
    }
}

// ---------------------------------------------------------------- finite chain

const STATES: usize = 4; // 0, +, -, *
const BAD: usize = 3;

struct Finite {
    weight: [[f64; STATES]; STATES],
}

impl Finite {
    fn new(z: f64, p: f64, w: f64, c: f64, c_flip: f64, a: f64, e: f64) -> Finite {
        let activity = [1.0, z, z, p];
        let coupling = [[1.0, w, w, e], [w, c, c_flip, a], [w, c_flip, c, a], [e, a, a, 1.0]];
        let mut weight = [[0.0; STATES]; STATES];
        for i in 0..STATES {
            for j in 0..STATES {
                weight[i][j] = coupling[i][j] * f64::sqrt(activity[i] * activity[j]);
            }
        }
        Finite { weight }
    }

    fn power(&self, n: usize) -> [[f64; STATES]; STATES] {
        let mut out = self.weight;
        for _ in 1..n {
            let mut next = [[0.0; STATES]; STATES];
            for i in 0..STATES {
                for j in 0..STATES {
                    next[i][j] = (0..STATES).map(|k| out[i][k] * self.weight[k][j]).sum();
                }
            }
            out = next;
        }
        out
    }

    /// 1 - maximal correlation of s_0 and s_2 for pins at -1 and 3
    fn pinned_gate(&self, left: usize, right: usize) -> f64 {
        let two = self.power(2);
        let joint: Vec<f64> = (0..STATES * STATES)
            .map(|k| self.weight[left][k / STATES] * two[k / STATES][k % STATES] * self.weight[k % STATES][right])
            .collect();
        1.0 - maximal_correlation(&joint, STATES, STATES)
    }

    /// Largest two-replica probability that the pin next to `outer` is bad.
    fn escape(&self) -> f64 {
        let (two, four) = (self.power(2), self.power(4));
        let mut worst: f64 = 0.0;
        for outer in 0..STATES {
            for far in 0..STATES {
                for x in 0..STATES {
                    for x2 in 0..STATES {
                        let density: Vec<f64> = (0..STATES)
                            .map(|y| {
                                let base = self.weight[outer][y];
                                (base * two[y][x]) * (base * two[y][x2]) / (base * four[y][far])
                            })
                            .collect();
                        worst = worst.max(density[BAD] / density.iter().sum::<f64>());
                    }
                }
            }
        }
        worst
    }
}

fn cholesky_solve(factor: &[f64], size: usize, rhs: &[f64]) -> Vec<f64> {
    let mut y = rhs.to_vec();
    for i in 0..size {
        let sum: f64 = (0..i).map(|k| factor[i * size + k] * y[k]).sum();
        y[i] = (y[i] - sum) / factor[i * size + i];
    }
    for i in (0..size).rev() {
        let value = y[i] / factor[i * size + i];
        y[i] = value;
        for k in 0..i {
            y[k] -= factor[i * size + k] * value;
        }
    }
    y
}

fn cholesky(matrix: &[f64], size: usize) -> Matrix {
    let mut l = matrix.to_vec();
    for j in 0..size {
        let mut d = l[j * size + j];
        for k in 0..j {
            d -= l[j * size + k] * l[j * size + k];
        }
        assert!(d > 0.0, "not positive definite at {j}: {d}");
        let d = d.sqrt();
        l[j * size + j] = d;
        for i in j + 1..size {
            let (head, tail) = l.split_at_mut(i * size);
            let row_j = &head[j * size..j * size + j];
            let sum: f64 = tail[..j].iter().zip(row_j).map(|(a, b)| a * b).sum();
            tail[j] = (tail[j] - sum) / d;
        }
    }
    l
}

/// Largest value of the quotient of two forms, the second positive definite.
fn largest_quotient(upper: &[f64], lower: &[f64], size: usize) -> f64 {
    let factor = cholesky(lower, size);
    let mut v: Vec<f64> = (0..size).map(|i| ((i * 7919 + 13) % 1009) as f64 / 1009.0 - 0.5).collect();
    let mut quotient = 0.0;
    for iteration in 0..4000 {
        let mut image = vec![0.0; size];
        for i in 0..size {
            image[i] = upper[i * size..(i + 1) * size].iter().zip(&v).map(|(a, b)| a * b).sum();
        }
        let next = cholesky_solve(&factor, size, &image);
        let norm = next.iter().map(|x| x * x).sum::<f64>().sqrt();
        let updated: f64 = {
            let top: f64 = next
                .iter()
                .enumerate()
                .map(|(i, x)| x * upper[i * size..(i + 1) * size].iter().zip(&next).map(|(a, b)| a * b).sum::<f64>())
                .sum();
            let bottom: f64 = next
                .iter()
                .enumerate()
                .map(|(i, x)| x * lower[i * size..(i + 1) * size].iter().zip(&next).map(|(a, b)| a * b).sum::<f64>())
                .sum();
            top / bottom
        };
        v = next.iter().map(|x| x / norm).collect();
        if iteration > 20 && (updated - quotient as f64).abs() < 1e-12 * updated {
            return updated;
        }
        quotient = updated;
    }
    quotient
}

fn run_finite(cases: &[(f64, f64, f64, f64, f64)]) {
    println!("R2: chain with states 0,+,-,*; blocks {{j,j+1}}; patch {{0,1,2}}; pins -1 and 3");
    for &(z, p, c, c_flip, e) in cases {
        let chain = Finite::new(z, p, 1.0, c, c_flip, 1.0, e);
        let mut good: f64 = 1.0;
        for left in 0..STATES {
            for right in 0..STATES {
                if left != BAD && right != BAD {
                    good = good.min(chain.pinned_gate(left, right));
                }
            }
        }
        let worst = chain.pinned_gate(BAD, BAD);
        let tau = chain.escape();
        let total = 2.0 * tau;
        let s = total.sqrt();
        println!("z={z} p={p:e} c={c} c'={c_flip} e={e}: g(good pins)={good:.6} g_worst=g(*,*)={worst:.6} tau={tau:.3e}");
        let size = STATES.pow(5);
        let digit = |index: usize, site: usize| (index / STATES.pow(site as u32)) % STATES; // site 0..4 is -1..3
        let (mut largest_ratio, mut largest_plain): (f64, f64) = (0.0, 0.0);
        for outer in 0..STATES {
            for far in 0..STATES {
                let weights: Vec<f64> = (0..size)
                    .map(|k| {
                        let s: Vec<usize> = (0..5).map(|i| digit(k, i)).collect();
                        let mut w = chain.weight[outer][s[0]] * chain.weight[s[4]][far];
                        for i in 0..4 {
                            w *= chain.weight[s[i]][s[i + 1]];
                        }
                        w
                    })
                    .collect();
                let norm: f64 = weights.iter().sum();
                let weights: Vec<f64> = weights.iter().map(|w| w / norm).collect();
                // form of E Var(u | sites outside `block`) in the basis sqrt(weight)
                let form = |block: &[usize]| -> Matrix {
                    let mut out = vec![0.0; size * size];
                    let key = |k: usize| (0..5).filter(|i| !block.contains(i)).fold(0, |acc, i| acc * STATES + digit(k, i));
                    let mut classes: Vec<Vec<usize>> = vec![Vec::new(); size];
                    for k in 0..size {
                        classes[key(k)].push(k);
                    }
                    for class in classes.iter().filter(|c| !c.is_empty()) {
                        let mass: f64 = class.iter().map(|k| weights[*k]).sum();
                        for &i in class {
                            out[i * size + i] += 1.0;
                            for &j in class {
                                out[i * size + j] -= (weights[i] * weights[j]).sqrt() / mass;
                            }
                        }
                    }
                    out
                };
                let patch = form(&[1, 2, 3]);
                let (inner_a, inner_b) = (form(&[1, 2]), form(&[2, 3]));
                let (kill_a, kill_b) = (form(&[0, 1]), form(&[3, 4]));
                let scale = 1.0 - (1.0 + 1.0 / s) * total;
                let charge = (1.0 + s) * (1.0 + tau.sqrt()).powi(2);
                let mut lower = vec![0.0; size * size];
                let mut interior = vec![0.0; size * size];
                for k in 0..size * size {
                    let constant = (weights[k / size] * weights[k % size]).sqrt();
                    lower[k] = ((inner_a[k] + inner_b[k]) / good + charge * (kill_a[k] + kill_b[k])) / scale + constant;
                    interior[k] = inner_a[k] + inner_b[k] + 1e-9 * (kill_a[k] + kill_b[k]) + constant;
                }
                let ratio = largest_quotient(&patch, &lower, size);
                let plain = largest_quotient(&patch, &interior, size);
                largest_ratio = largest_ratio.max(ratio);
                largest_plain = largest_plain.max(plain);
            }
        }
        println!("   largest V_b/RHS over the 16 outer pairs: {largest_ratio:.6}  (must be <= 1)");
        println!("   largest V_b/(interior energies alone): {largest_plain:.4}; 1/g_worst = {:.4}", 1.0 / worst);
    }
}

// ---------------------------------------------------------------- constants

fn gauss_legendre(n: usize) -> Vec<(f64, f64)> {
    (0..n)
        .map(|i| {
            let mut x = (PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos();
            let mut derivative = 0.0;
            for _ in 0..100 {
                let (mut p0, mut p1) = (1.0, x);
                for k in 2..=n {
                    let p2 = ((2 * k - 1) as f64 * x * p1 - (k - 1) as f64 * p0) / k as f64;
                    p0 = p1;
                    p1 = p2;
                }
                derivative = n as f64 * (x * p1 - p0) / (x * x - 1.0);
                x -= p1 / derivative;
            }
            (x, 2.0 / ((1.0 - x * x) * derivative * derivative))
        })
        .collect()
}

fn run_constants() {
    println!("R3: constants");
    let (kappa, loss) = (0.760259f64, 0.161807f64);
    let threshold = 434927078912.0 / 2043524571361.0;
    let blocks = 16f64.powi(4);
    let shell = 18f64.powi(4) - blocks;
    println!("side 16: threshold {threshold:.6}, N = {shell}, N/|C| = {:.6}", shell / blocks);
    println!("least good gate at zero bad probability: {:.6}", 1.0 / (1.0 / threshold - shell / blocks));
    let effective = |g: f64, total: f64| -> f64 {
        let tau = total / shell;
        let mut best: f64 = 0.0;
        for i in 1..4000 {
            let s = i as f64 * 0.001;
            let scale = 1.0 - (1.0 + 1.0 / s) * total;
            if scale > 0.0 {
                best = best.max(scale / (1.0 / g + (1.0 + s) * (1.0 + tau.sqrt()).powi(2) * shell / blocks));
            }
        }
        best
    };
    for g in [0.3, 0.4, 0.5, 0.6, 0.8, 0.9, 1.0] {
        let (mut low, mut high) = (0.0, 1.0);
        for _ in 0..60 {
            let mid = 0.5 * (low + high);
            if effective(g, mid) > threshold {
                low = mid;
            } else {
                high = mid;
            }
        }
        let small = effective(g, 0.01);
        println!(
            "g={g}: admissible N tau < {low:.4} (tau < {:.2e}); at N tau = 0.01 effective gate {small:.4}, rate {:.4}",
            low / shell,
            kappa * small - loss
        );
    }
    println!("half instanton of radius R = (r+1/2)/2: charge in the centered cube of side 3/2");
    let nodes = gauss_legendre(24);
    for r in 2..=8 {
        let radius = (r as f64 + 0.5) / 2.0;
        let mut charge = 0.0;
        for (x, wx) in &nodes {
            for (y, wy) in &nodes {
                for (z, wz) in &nodes {
                    for (t, wt) in &nodes {
                        let q = 0.5625 * (x * x + y * y + z * z + t * t);
                        charge += wx * wy * wz * wt * 0.75f64.powi(4) * 6.0 * radius.powi(4)
                            / (PI * PI * (q + radius * radius).powi(4));
                    }
                }
            }
        }
        println!("r={r}: {charge:.5}; weak-coupling exponent (8 pi^2/g^2)(1 - 2 charge) = {:.2}/g^2", 8.0 * PI * PI * (1.0 - 2.0 * charge));
    }
}

fn main() {
    match std::env::args().nth(1).as_deref() {
        Some("r1") => run_angles(),
        Some("r1b") => run_extra(),
        Some("r2") => run_finite(&[(0.01, 1e-9, 60.0, 0.5, 1e-3), (0.01, 1e-11, 60.0, 0.5, 1e-3), (0.003, 1e-12, 200.0, 0.2, 1e-4)]),
        Some("r2b") => run_finite(&[(0.01, 3e-4, 60.0, 0.5, 1e-3), (0.01, 1e-3, 60.0, 0.5, 1e-3), (0.01, 4e-3, 60.0, 0.5, 1e-3), (0.003, 1e-3, 200.0, 0.2, 1e-4)]),
        Some("r3") => run_constants(),
        _ => eprintln!("usage: ym_r552rare_pins r1 | r1b | r2 | r2b | r3"),
    }
}
