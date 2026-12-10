// Product-of-spheres projected gradient descent on a single weighted closed block.
use std::array::from_fn;

type Spin = [f64; 4];
type Block = [Spin; 25];

fn dot(x: Spin, y: Spin) -> f64 {
    (0..4).map(|k| x[k] * y[k]).sum()
}

fn normalize(x: Spin) -> Spin {
    let length = dot(x, x).sqrt();
    x.map(|v| v / length)
}

struct Random(u64);
impl Random {
    fn uniform(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        ((self.0 >> 12) as f64 + 0.5) / ((1u64 << 52) as f64)
    }

    fn signed(&mut self) -> f64 {
        2. * self.uniform() - 1.
    }
}

struct Edge {
    x: usize,
    y: usize,
    weight: f64,
    signs: Spin,
}

fn edges() -> Vec<Edge> {
    let mut bonds = Vec::new();
    for y in 0..5 {
        for x in 0..5 {
            let site = 5 * y + x;
            if x < 4 {
                let signs = match (x, y) {
                    (0 | 3, 0 | 4) => [1., 1., -1., -1.],
                    (1 | 2, 2) => [1., -1., 1., -1.],
                    _ => [1.; 4],
                };
                bonds.push(Edge {
                    x: site,
                    y: site + 1,
                    weight: if y == 0 || y == 4 { 0.5 } else { 1. },
                    signs,
                });
            }
            if y < 4 {
                bonds.push(Edge {
                    x: site,
                    y: site + 5,
                    weight: if x == 0 || x == 4 { 0.5 } else { 1. },
                    signs: [1.; 4],
                });
            }
        }
    }
    bonds
}

fn energy(s: &Block, edges: &[Edge]) -> f64 {
    edges
        .iter()
        .map(|b| {
            (0..4)
                .map(|k| 0.5 * b.weight * (s[b.x][k] - b.signs[k] * s[b.y][k]).powi(2))
                .sum::<f64>()
        })
        .sum()
}

fn good(s: &Block, eta: f64) -> bool {
    s.iter().all(|v| v[0] > 1. - eta) || s.iter().all(|v| v[0] < -(1. - eta))
}

// Fix c=1/2 and retract the other three coordinates to the required radius.
fn constrain(mut s: Spin) -> Spin {
    s[0] = 0.;
    let mut result = normalize(s).map(|v| v * (0.75_f64).sqrt());
    result[0] = 0.5;
    result
}

fn minimize(mut s: Block, edges: &[Edge], anchor: usize) -> (f64, f64, bool) {
    s[anchor] = constrain(s[anchor]);
    let mut step: f64 = 0.35;
    let mut current = energy(&s, edges);
    for iteration in 0..=12000 {
        let mut force = [[0.; 4]; 25];
        for b in edges {
            for k in 0..4 {
                let difference = b.weight * (b.signs[k] * s[b.y][k] - s[b.x][k]);
                force[b.x][k] += difference;
                force[b.y][k] -= b.signs[k] * difference;
            }
        }
        for site in 0..25 {
            let mut normal = s[site];
            if site == anchor {
                normal[0] = 0.;
                force[site][0] = 0.;
            }
            let radial = dot(force[site], normal) / dot(normal, normal);
            for (k, component) in normal.iter().enumerate() {
                force[site][k] -= radial * component;
            }
        }
        let norm2: f64 = force.iter().map(|&v| dot(v, v)).sum();
        if norm2 < 1e-14 || step < 1e-8 || iteration == 12000 {
            assert!(!good(&s, 0.5));
            return (current, norm2.sqrt(), iteration == 12000);
        }
        let next = from_fn(|site| {
            let v = from_fn(|k| s[site][k] + step * force[site][k]);
            if site == anchor {
                constrain(v)
            } else {
                normalize(v)
            }
        });
        let proposed = energy(&next, edges);
        if proposed <= current - 1e-4 * step * norm2 {
            s = next;
            current = proposed;
            step = (1.1 * step).min(1.);
        } else {
            step *= 0.5;
        }
    }
    unreachable!();
}

fn main() {
    let bonds = edges();
    let mut rng = Random(0xe5973b82f047a5d1);
    for eta in [0.5, 0.25, 0.01] {
        let mut low = 0;
        let mut bad = 0;
        let mut violations = 0;
        for trial in 0..20000 {
            let sign = if trial % 2 == 0 { 1. } else { -1. };
            let amplitude = 10_f64.powf(-6. + 7. * rng.uniform());
            let s = from_fn(|site| {
                let flip = trial % 5 == 0 && site == (trial / 5) % 25;
                normalize([
                    if flip { -sign } else { sign },
                    amplitude * rng.signed(),
                    amplitude * rng.signed(),
                    amplitude * rng.signed(),
                ])
            });
            let e = energy(&s, &bonds);
            let is_bad = !good(&s, eta);
            low += (e < eta / 718.) as usize;
            bad += is_bad as usize;
            violations += (e < eta / 718. && is_bad) as usize;
        }
        assert!(low > 0 && bad > 0 && violations == 0);
        println!("eta={eta:.2} trials=20000 below={low} bad={bad} violations={violations}");
    }
    let mut lowest = f64::INFINITY;
    let mut highest = 0_f64;
    let mut at = 0;
    let mut best_residual = 0.;
    let mut capped = 0;
    for anchor in 0..25 {
        let mut best = f64::INFINITY;
        let mut residual = 0.;
        for start in 0..8 {
            let s = from_fn(|_| {
                let mut v = from_fn(|_| rng.signed());
                if start < 3 {
                    v = [1., 0., 0., 0.];
                    v[start + 1] = 0.4 + rng.uniform();
                }
                normalize(v)
            });
            let (value, grad, at_cap) = minimize(s, &bonds, anchor);
            capped += at_cap as usize;
            if value < best {
                best = value;
                residual = grad;
            }
        }
        if best < lowest {
            lowest = best;
            at = anchor;
            best_residual = residual;
        }
        highest = highest.max(best);
        println!(
            "anchor=({},{}) minimum={best:.10} tangent_residual={residual:.2e}",
            anchor % 5,
            anchor / 5
        );
    }
    println!("best={lowest:.10} anchor=({},{}) residual={best_residual:.2e} largest_site_min={highest:.10} capped_starts={capped}",at%5,at/5);
}
