// Single-thread finite-torus check. Only the scalar component is cluster-updated.
use std::array::from_fn;
use std::f64::consts::TAU;

type Spin = [f64; 4];

struct Random(u64);

impl Random {
    fn uniform(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9e3779b97f4a7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
        (((z ^ (z >> 31)) >> 12) as f64 + 0.5) / ((1u64 << 52) as f64)
    }

    fn sphere3(&mut self) -> Spin {
        // Two uniform circles, with the first squared radius uniform on [0,1].
        let r = self.uniform();
        let (s, c) = (TAU * self.uniform()).sin_cos();
        let (t, d) = (TAU * self.uniform()).sin_cos();
        [
            r.sqrt() * s,
            r.sqrt() * c,
            (1. - r).sqrt() * t,
            (1. - r).sqrt() * d,
        ]
    }
}

fn dot(x: Spin, y: Spin) -> f64 {
    (0..4).map(|k| x[k] * y[k]).sum()
}

// Exact conditional sampler on S^3. The longitudinal density is
// exp(a*t)*sqrt(1-t*t) for -1 <= t <= 1.
fn heat_bath(h: Spin, kappa: f64, rng: &mut Random) -> Spin {
    let norm = dot(h, h).sqrt();
    let a = kappa * norm;
    if a < 1. {
        loop {
            let q = rng.sphere3();
            if rng.uniform() < (kappa * dot(q, h) - a).exp() {
                return q;
            }
        }
    }
    let t = loop {
        // Proposal for u=1-t is Gamma(3/2, rate a), the sum of an
        // exponential and half the square of a standard normal, divided by a.
        let half_normal_sq = -rng.uniform().ln() * (TAU * rng.uniform()).cos().powi(2);
        let u = (-rng.uniform().ln() + half_normal_sq) / a;
        if u <= 2. && rng.uniform().powi(2) <= 1. - 0.5 * u {
            break 1. - u;
        }
    };
    let z = 2. * rng.uniform() - 1.;
    let (s, c) = (TAU * rng.uniform()).sin_cos();
    let radius = (1. - t * t).sqrt();
    let ring = radius * (1. - z * z).sqrt();
    // Householder isometry sends the pole -sign(h0)*e0 to h/|h|.
    let sign = h[0].signum();
    let q = [-sign * t, ring * c, ring * s, radius * z];
    let mut axis = h.map(|v| v / norm);
    axis[0] += sign;
    let scale = 2. * dot(q, axis) / dot(axis, axis);
    from_fn(|k| q[k] - scale * axis[k])
}

struct Torus {
    neighbors: Vec<[usize; 4]>,
    signs: Vec<[Spin; 4]>,
    antipode: Vec<usize>,
}

impl Torus {
    fn new(l: usize, pinned: bool) -> Self {
        let mut neighbors = Vec::new();
        let mut signs = Vec::new();
        let mut antipode = Vec::new();
        let horizontal = |x: usize, y: usize| -> Spin {
            match (pinned, x % 4, y % 4) {
                (true, 0 | 3, 0) => [1., 1., -1., -1.],
                (true, 1 | 2, 2) => [1., -1., 1., -1.],
                _ => [1.; 4],
            }
        };
        for y in 0..l {
            for x in 0..l {
                let left = (x + l - 1) % l;
                neighbors.push([
                    y * l + left,
                    y * l + (x + 1) % l,
                    (y + l - 1) % l * l + x,
                    (y + 1) % l * l + x,
                ]);
                signs.push([horizontal(left, y), horizontal(x, y), [1.; 4], [1.; 4]]);
                antipode.push((y + l / 2) % l * l + (x + l / 2) % l);
            }
        }
        Self {
            neighbors,
            signs,
            antipode,
        }
    }

    fn molecular_field(&self, spins: &[Spin], site: usize) -> Spin {
        let mut h = [0.; 4];
        for (bond, &other) in self.neighbors[site].iter().enumerate() {
            for (k, v) in h.iter_mut().enumerate() {
                *v += self.signs[site][bond][k] * spins[other][k];
            }
        }
        h
    }

    fn sweep(&self, spins: &mut [Spin], kappa: f64, rng: &mut Random) {
        for site in 0..spins.len() {
            let h = self.molecular_field(spins, site);
            spins[site] = heat_bath(h, kappa, rng);
        }
        for site in (0..spins.len()).rev() {
            let h = self.molecular_field(spins, site);
            let norm2 = dot(h, h);
            if norm2 > 0. {
                let projection = 2. * dot(spins[site], h) / norm2;
                spins[site] = from_fn(|k| projection * h[k] - spins[site][k]);
            }
        }
        // Conditional on the imaginary coordinates, sign(c) is a ferromagnetic
        // Ising spin. Grow one Wolff cluster before flipping any signs.
        let seed = (rng.uniform() * spins.len() as f64) as usize;
        let mut cluster = vec![seed];
        let mut assigned = vec![false; spins.len()];
        assigned[seed] = true;
        let mut pos = 0;
        while pos < cluster.len() {
            let site = cluster[pos];
            for &other in &self.neighbors[site] {
                if assigned[other] {
                    continue;
                }
                let coupling = kappa * spins[site][0] * spins[other][0];
                if coupling > 0. && rng.uniform() < -(-2. * coupling).exp_m1() {
                    assigned[other] = true;
                    cluster.push(other);
                }
            }
            pos += 1;
        }
        for site in cluster {
            spins[site][0] *= -1.;
        }
    }

    fn correlation(&self, spins: &[Spin], pinned: bool) -> f64 {
        let sum: f64 = self
            .antipode
            .iter()
            .enumerate()
            .map(|(i, &j)| {
                if pinned {
                    spins[i][0] * spins[j][0]
                } else {
                    dot(spins[i], spins[j]) / 4.
                }
            })
            .sum();
        sum / spins.len() as f64
    }
}

fn conditional_control() {
    let mut rng = Random(0x9cc51f02a645378d);
    let direction = [-0.5, 0.5, 0.5, -0.5];
    for a in [0., 0.5, 1., 8., 64.] {
        let mut mass = 0.;
        let mut moment = 0.;
        for j in 0..8192 {
            let angle = std::f64::consts::PI * (j as f64 + 0.5) / 8192.;
            let t = angle.cos();
            let weight = angle.sin().powi(2) * (a * (t - 1.)).exp();
            mass += weight;
            moment += weight * t;
        }
        let target = moment / mass;
        let n = 100000;
        let mut first = [0.; 4];
        let mut second = [0.; 4];
        for _ in 0..n {
            let q = heat_bath(direction, a, &mut rng);
            for k in 0..4 {
                first[k] += q[k];
                second[k] += q[k] * q[k];
            }
        }
        let mut zmax = 0_f64;
        for k in 0..4 {
            let avg = first[k] / n as f64;
            let se = ((second[k] / n as f64 - avg * avg) / (n - 1) as f64).sqrt();
            zmax = zmax.max((avg - target * direction[k]).abs() / se);
        }
        assert!(zmax < 6.);
        println!("a={a:.1} target_axial_mean={target:.8} largest_component_deviation_se={zmax:.3}");
    }
}

fn main() {
    if std::env::args().nth(1).as_deref() == Some("control") {
        conditional_control();
        return;
    }
    const CHAINS: usize = 20;
    const BURN: usize = 1000;
    const KEEP: usize = 2000;
    println!("L kappa pinned mean se cold_mean hot_mean");
    for l in [8, 16] {
        for kappa in [2, 4, 8, 16] {
            for pinned in [false, true] {
                let torus = Torus::new(l, pinned);
                let mut means = [0.; CHAINS];
                for (chain, mean) in means.iter_mut().enumerate() {
                    let id = (((l * 32 + kappa) * 2 + pinned as usize) * CHAINS + chain) as u64;
                    let mut rng = Random(0xfedcba9876543210 ^ id.wrapping_mul(0xd1b54a32d192ed03));
                    let mut spins = vec![[1., 0., 0., 0.]; l * l];
                    if chain % 2 == 1 {
                        for s in &mut spins {
                            *s = rng.sphere3();
                        }
                    }
                    for step in 0..BURN + KEEP {
                        torus.sweep(&mut spins, kappa as f64, &mut rng);
                        if step >= BURN {
                            *mean += torus.correlation(&spins, pinned);
                        }
                    }
                    *mean /= KEEP as f64;
                    eprintln!("{l} {kappa} {pinned} {chain} {mean:.12}");
                    assert!(spins.iter().all(|&s| (dot(s, s) - 1.).abs() < 1e-12));
                }
                let avg = means.iter().sum::<f64>() / CHAINS as f64;
                let se = (means.iter().map(|v| (v - avg).powi(2)).sum::<f64>()
                    / (CHAINS * (CHAINS - 1)) as f64)
                    .sqrt();
                let cold = means.iter().step_by(2).sum::<f64>() / (CHAINS / 2) as f64;
                let hot = means.iter().skip(1).step_by(2).sum::<f64>() / (CHAINS / 2) as f64;
                println!("{l} {kappa} {pinned} {avg:.7} {se:.7} {cold:.7} {hot:.7}");
            }
        }
    }
}
