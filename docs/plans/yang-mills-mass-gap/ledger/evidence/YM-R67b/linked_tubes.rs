//! Exact Z2 transfer and closed-surface sums, and independent SU(2) character checks.
#[allow(dead_code)]
#[path = "../../../../../../Rust/lattice-gauge/src/character.rs"]
mod character;

const EDGES: [(u8, u8); 7] = [(0, 1), (1, 4), (4, 3), (3, 0), (1, 2), (2, 5), (5, 4)];
// Boundary masks for the zero, left, right and joint fluxes.
const CYCLES: [u8; 4] = [0, 0b0001111, 0b1110010, 0b1111101];
type Matrix = [[u128; 4]; 4];

fn matrix_product(a: &Matrix, b: &Matrix) -> Matrix {
    std::array::from_fn(|i| std::array::from_fn(|j| (0..4).map(|k| a[i][k] * b[k][j]).sum()))
}

// One spatial link on each square, away from the shared edge, carries its orbit label.
fn orbit_edges(state: usize) -> u8 {
    ((state & 1) | ((state & 2) << 3)) as u8
}

fn link_orbit_transfer(cap_numerator: u128) -> Matrix {
    std::array::from_fn(|x| {
        let cap: u128 = (0..2)
            .map(|i| {
                if (x >> i) & 1 == 0 {
                    3 + cap_numerator
                } else {
                    3 - cap_numerator
                }
            })
            .product();
        std::array::from_fn(|y| {
            let change = orbit_edges(x) ^ orbit_edges(y);
            let gauge_sum: u128 = (0..64u8)
                .map(|g| {
                    EDGES
                        .iter()
                        .enumerate()
                        .map(|(i, &(v, w))| {
                            let bit = (change >> i) ^ (g >> v) ^ (g >> w);
                            if bit & 1 == 0 {
                                3u128
                            } else {
                                1
                            }
                        })
                        .product::<u128>()
                })
                .sum();
            assert_eq!(gauge_sum % 64, 0);
            cap * (gauge_sum / 64)
        })
    })
}

fn link_trace(time: u32, cap_numerator: u128) -> u128 {
    let one = link_orbit_transfer(cap_numerator);
    let mut power = one;
    for _ in 1..time {
        power = matrix_product(&power, &one);
    }
    (0..4).map(|i| power[i][i]).sum()
}

// Enumerate configurations of closed high-temperature plaquette surfaces by their
// temporal cuts. The cap faces between cuts are uniquely fixed by closure.
fn surface_trace(time: u32, cap_numerator: u128) -> u128 {
    let mut total = 0;
    for word in 0..4usize.pow(time) {
        let mut previous = word >> (2 * (time - 1));
        let mut weight = 1;
        for slice in 0..time {
            let flux = (word >> (2 * slice)) & 3;
            let cap_count = (previous ^ flux).count_ones();
            let wall_count = CYCLES[flux].count_ones();
            weight *= (1u128 << (7 - wall_count))
                * 3u128.pow(2 - cap_count)
                * cap_numerator.pow(cap_count);
            previous = flux;
        }
        total += weight;
    }
    total
}

fn z2_checks() {
    println!("Z2: tanh(beta_temporal)=1/2; tanh(beta_spatial)=cap_numerator/3");
    println!("cap_numerator  t  reduced_short_numerator  reduced_double_numerator  cost");
    for cap in [0, 1] {
        for t in 2..=4 {
            let short = surface_trace(t, cap);
            let double = surface_trace(2 * t, cap);
            for (m, partition) in [(t, short), (2 * t, double)] {
                assert_eq!(partition * 4u128.pow(m), link_trace(m, cap));
                if cap == 0 {
                    let n = 1u128 << (7 * m);
                    let numerator = n + (2u128 << (3 * m)) + (1u128 << m);
                    assert_eq!(partition, numerator * 9u128.pow(m));
                }
            }
            let cost = 2.0 * (short as f64).ln() - (double as f64).ln();
            println!("{cap} {t} {short} {double} {cost:.12}");
        }
    }
}

fn theta_trace(rho: &[f64], time: i32) -> f64 {
    let mut z = 0.0;
    for (left, &u) in rho.iter().enumerate() {
        for (right, &v) in rho.iter().enumerate() {
            for mid in (left.abs_diff(right)..=(left + right).min(rho.len() - 1)).step_by(2) {
                z += (u.powi(3) * rho[mid] * v.powi(3)).powi(time);
            }
        }
    }
    z
}

// SU(2) class Haar quadrature. The vertex integral sums the gauge projectors
// directly without applying the trivalent spin selection rule.
fn class_integrals(beta: f64, highest: usize, time: i32, n: usize) -> f64 {
    let mut nodes = Vec::new();
    let mut coeff = vec![0.0; highest + 1];
    for j in 1..=n {
        let theta = std::f64::consts::PI * j as f64 / (n + 1) as f64;
        let weight = 2.0 * theta.sin().powi(2) / (n + 1) as f64;
        let chars: Vec<f64> = (0..=highest)
            .map(|m| ((m + 1) as f64 * theta).sin() / theta.sin())
            .collect();
        for (m, value) in chars.iter().enumerate() {
            coeff[m] += weight * (beta * theta.cos()).exp() * value / (m + 1) as f64;
        }
        nodes.push((weight, chars));
    }
    let vacuum = coeff[0];
    for x in &mut coeff {
        *x /= vacuum;
    }
    let mut trace = 0.0;
    for (wx, x) in &nodes {
        for (wy, y) in &nodes {
            let path = |length| {
                (0..=highest)
                    .map(|m| coeff[m].powi(length * time) * x[m] * y[m])
                    .sum::<f64>()
            };
            trace += wx * wy * path(3).powi(2) * path(1);
        }
    }
    trace
}

fn su2_checks() {
    println!("SU2 temporal walls: beta  t  reduced_short  cost  largest_method_difference");
    for beta in [1.0, 4.0, 12.0] {
        let rho: Vec<_> = (0..=32)
            .map(|m| character::normalized_coefficient(m, beta))
            .collect();
        let h = (-(1.0 / beta).asinh()).exp();
        for (m, r) in rho.iter().enumerate() {
            assert!(*r <= h.powi(m as i32) + 2e-14);
        }
        for t in [2, 3, 4] {
            let z = theta_trace(&rho, t);
            let z2 = theta_trace(&rho, 2 * t);
            let upper = 1.0 / ((1.0 - h.powi(4 * t)).powi(2) * (1.0 - h.powi(6 * t)));
            assert!(z <= upper);
            let mut delta: f64 = 0.0;
            for nodes in [64, 96] {
                delta = delta.max((class_integrals(beta, 32, t, nodes) - z).abs());
                delta = delta.max((class_integrals(beta, 32, 2 * t, nodes) - z2).abs());
            }
            assert!(delta < 2e-12);
            println!(
                "{beta:.0} {t} {z:.12} {:.12} {delta:.3e}",
                2.0 * z.ln() - z2.ln()
            );
        }
    }
}

fn advance(mut point: [i32; 3], step: usize, side: i32) -> [i32; 3] {
    let axis = step / 2;
    let delta = if step % 2 == 0 { 1 } else { -1 };
    point[axis] = (point[axis] + delta).rem_euclid(side);
    point
}

// Count the distinct possible four-edge electric supports by closing walks.
// Translation invariance gives the total from the count through one vertex.
fn four_edge_supports(side: i32) -> i32 {
    let origin = [0; 3];
    let mut rooted = 0;
    for a in 0..6 {
        let x = advance(origin, a, side);
        for b in 0..6 {
            let y = advance(x, b, side);
            if y == origin {
                continue;
            }
            for c in 0..6 {
                let z = advance(y, c, side);
                if z == origin || z == x {
                    continue;
                }
                for d in 0..6 {
                    if advance(z, d, side) == origin {
                        rooted += 1;
                    }
                }
            }
        }
    }
    rooted * side.pow(3) / 8
}

fn full_lattice_checks() {
    for side in [4, 6, 8] {
        let squares = 3 * side * side * side;
        let winding = if side == 4 { 3 * side * side } else { 0 };
        let count = four_edge_supports(side);
        assert_eq!(count, squares + winding);
        println!("SU2 four-edge fundamental supports: side={side} count={count}");
    }
    // Rational steps in the worked all-orientation example at beta=5.
    assert!(26 * 100 < 51 * 51); // h=(sqrt(26)-1)/5 < 41/50.
    assert!(4 * 41u128.pow(7) < 50u128.pow(7));
    assert!(4u128 * 32u128.pow(3) < 5u128 * 31u128.pow(3));
    assert!(36 * 5 < 1 << 8);
    assert!(3u128.pow(32) < 1u128 << 51);
    println!("SU2 t=128 beta=5 gamma=1/(4F): integer steps for kappa < 2^-34 passed");
}

fn main() {
    z2_checks();
    su2_checks();
    full_lattice_checks();
}
