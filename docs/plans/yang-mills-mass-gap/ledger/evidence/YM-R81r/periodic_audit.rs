//! Independent numerical controls for the audit of the fixed periodic four-torus
//! weak-coupling purity order (YM-R81r).
//!
//! Part 1. Flat seam assignment. On periodic lattices L^3 x n, including n = 2 with
//!         distinct positively oriented links, the comb spanning tree inside the
//!         fundamental box leaves 3V+1 chords. Assign the identity to every tree link
//!         and nonseam chord and W_mu to every seam chord in direction mu. Every
//!         plaquette is then trivial except at the intersection of two seams, where
//!         it equals the commutator [W_mu, W_nu]; there are V/(L_mu L_nu) of them.
//! Part 2. Probe of the global comparison between the shifted Wilson action S and the
//!         chord-and-commutator cost D, over random and hill-climbed configurations
//!         near central, generic, commuting and equatorial holonomies. A numerical
//!         probe of a paper inequality, not a proof.
//! Part 3. Importance-sampling estimate of the four-holonomy integral
//!         A(delta) = E exp(-delta^-2 sum_{i<j} |Im W_i x Im W_j|^2) under Haar
//!         measure, reported as A/delta^6 and compared with (2/pi^2) log(1/delta).
//!         At moderate delta a plain Monte Carlo estimate checks the sampler.
//!
//! Single-threaded, fixed seeds, standard library only.
//! Build: rustc --edition 2021 -O periodic_audit.rs -o <scratch>/periodic_audit

use std::f64::consts::PI;

type Quaternion = [f64; 4];
const IDENTITY: Quaternion = [1.0, 0.0, 0.0, 0.0];

fn multiply(a: &Quaternion, b: &Quaternion) -> Quaternion {
    [
        a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3],
        a[0] * b[1] + a[1] * b[0] + a[2] * b[3] - a[3] * b[2],
        a[0] * b[2] - a[1] * b[3] + a[2] * b[0] + a[3] * b[1],
        a[0] * b[3] + a[1] * b[2] - a[2] * b[1] + a[3] * b[0],
    ]
}

fn inverse(q: &Quaternion) -> Quaternion {
    [q[0], -q[1], -q[2], -q[3]]
}

fn imaginary_norm_squared(q: &Quaternion) -> f64 {
    q[1] * q[1] + q[2] * q[2] + q[3] * q[3]
}

/// Bi-invariant geodesic angle to the identity, in [0, pi].
fn angle(q: &Quaternion) -> f64 {
    imaginary_norm_squared(q).sqrt().atan2(q[0])
}

/// 1 - Re q, evaluated without cancellation near the identity.
fn shifted_cost(q: &Quaternion) -> f64 {
    if q[0] > 0.0 {
        imaginary_norm_squared(q) / (1.0 + q[0])
    } else {
        1.0 - q[0]
    }
}

fn commutator(a: &Quaternion, b: &Quaternion) -> Quaternion {
    multiply(&multiply(a, b), &multiply(&inverse(a), &inverse(b)))
}

fn exponential(v: &[f64; 3]) -> Quaternion {
    let norm = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    if norm == 0.0 {
        return IDENTITY;
    }
    let scale = norm.sin() / norm;
    [norm.cos(), scale * v[0], scale * v[1], scale * v[2]]
}

fn cross(u: &[f64; 3], v: &[f64; 3]) -> [f64; 3] {
    [
        u[1] * v[2] - u[2] * v[1],
        u[2] * v[0] - u[0] * v[2],
        u[0] * v[1] - u[1] * v[0],
    ]
}

/// xoshiro256** seeded by splitmix64.
struct Generator {
    state: [u64; 4],
}

impl Generator {
    fn new(seed: u64) -> Self {
        let mut z = seed;
        let mut state = [0u64; 4];
        for word in state.iter_mut() {
            z = z.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut t = z;
            t = (t ^ (t >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            t = (t ^ (t >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            *word = t ^ (t >> 31);
        }
        Generator { state }
    }

    fn next_word(&mut self) -> u64 {
        let result = self.state[1].wrapping_mul(5).rotate_left(7).wrapping_mul(9);
        let t = self.state[1] << 17;
        self.state[2] ^= self.state[0];
        self.state[3] ^= self.state[1];
        self.state[1] ^= self.state[2];
        self.state[0] ^= self.state[3];
        self.state[2] ^= t;
        self.state[3] = self.state[3].rotate_left(45);
        result
    }

    /// Uniform on the open interval (0, 1).
    fn uniform(&mut self) -> f64 {
        ((self.next_word() >> 11) as f64 + 0.5) * (1.0 / (1u64 << 53) as f64)
    }

    fn gaussian(&mut self) -> f64 {
        let radius = (-2.0 * self.uniform().ln()).sqrt();
        radius * (2.0 * PI * self.uniform()).cos()
    }

    fn gaussian_vector(&mut self) -> [f64; 3] {
        [self.gaussian(), self.gaussian(), self.gaussian()]
    }

    fn unit_vector(&mut self) -> [f64; 3] {
        let v = self.gaussian_vector();
        let norm = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
        [v[0] / norm, v[1] / norm, v[2] / norm]
    }

    fn haar(&mut self) -> Quaternion {
        let q = [self.gaussian(), self.gaussian(), self.gaussian(), self.gaussian()];
        let norm = (q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + q[3] * q[3]).sqrt();
        [q[0] / norm, q[1] / norm, q[2] / norm, q[3] / norm]
    }

    fn sign(&mut self) -> f64 {
        if self.uniform() < 0.5 {
            1.0
        } else {
            -1.0
        }
    }

    fn below(&mut self, bound: usize) -> usize {
        ((self.uniform() * bound as f64) as usize).min(bound - 1)
    }
}

struct Lattice {
    lengths: [usize; 4],
    volume: usize,
    tree: Vec<bool>,
    selected: [usize; 4],
    chords: Vec<usize>,
}

fn link(site: usize, axis: usize) -> usize {
    4 * site + axis
}

impl Lattice {
    fn new(lengths: [usize; 4]) -> Self {
        let volume = lengths.iter().product();
        let mut lattice = Lattice {
            lengths,
            volume,
            tree: Vec::new(),
            selected: [0; 4],
            chords: Vec::new(),
        };
        // Comb tree inside the fundamental box: the parent of a site v other than the
        // origin is v - e_k, where k is the last axis with a nonzero coordinate.
        let mut tree = vec![false; 4 * volume];
        for site in 1..volume {
            let c = lattice.coordinates(site);
            let axis = (0..4).rev().find(|&a| c[a] != 0).unwrap();
            let mut parent = c;
            parent[axis] -= 1;
            tree[link(lattice.index(&parent), axis)] = true;
        }
        lattice.tree = tree;
        for axis in 0..4 {
            let mut c = [0; 4];
            c[axis] = lengths[axis] - 1;
            lattice.selected[axis] = link(lattice.index(&c), axis);
        }
        lattice.chords = (0..4 * volume).filter(|&l| !lattice.tree[l]).collect();
        lattice
    }

    fn coordinates(&self, mut site: usize) -> [usize; 4] {
        let mut c = [0; 4];
        for axis in 0..4 {
            c[axis] = site % self.lengths[axis];
            site /= self.lengths[axis];
        }
        c
    }

    fn index(&self, c: &[usize; 4]) -> usize {
        let mut site = 0;
        for axis in (0..4).rev() {
            site = site * self.lengths[axis] + c[axis];
        }
        site
    }

    fn neighbor(&self, site: usize, axis: usize) -> usize {
        let mut c = self.coordinates(site);
        c[axis] = (c[axis] + 1) % self.lengths[axis];
        self.index(&c)
    }

    fn crosses_seam(&self, site: usize, axis: usize) -> bool {
        self.coordinates(site)[axis] == self.lengths[axis] - 1
    }

    fn plaquette(&self, links: &[Quaternion], site: usize, mu: usize, nu: usize) -> Quaternion {
        let a = links[link(site, mu)];
        let b = links[link(self.neighbor(site, mu), nu)];
        let c = links[link(self.neighbor(site, nu), mu)];
        let d = links[link(site, nu)];
        multiply(&multiply(&a, &b), &multiply(&inverse(&c), &inverse(&d)))
    }

    /// Flat reference value F_e(W) of a link.
    fn reference(&self, l: usize, w: &[Quaternion; 4]) -> Quaternion {
        let (site, axis) = (l / 4, l % 4);
        if !self.tree[l] && self.crosses_seam(site, axis) {
            w[axis]
        } else {
            IDENTITY
        }
    }

    fn flat(&self, w: &[Quaternion; 4]) -> Vec<Quaternion> {
        (0..4 * self.volume).map(|l| self.reference(l, w)).collect()
    }

    fn action(&self, links: &[Quaternion]) -> f64 {
        let mut total = 0.0;
        for site in 0..self.volume {
            for mu in 0..4 {
                for nu in mu + 1..4 {
                    total += shifted_cost(&self.plaquette(links, site, mu, nu));
                }
            }
        }
        total
    }

    fn holonomies(&self, links: &[Quaternion]) -> [Quaternion; 4] {
        [
            links[self.selected[0]],
            links[self.selected[1]],
            links[self.selected[2]],
            links[self.selected[3]],
        ]
    }

    fn cost(&self, links: &[Quaternion]) -> f64 {
        let w = self.holonomies(links);
        let mut total = 0.0;
        for &l in &self.chords {
            if self.selected.contains(&l) {
                continue;
            }
            let theta = angle(&multiply(&links[l], &inverse(&self.reference(l, &w))));
            total += theta * theta;
        }
        for i in 0..4 {
            for j in i + 1..4 {
                let theta = angle(&commutator(&w[i], &w[j]));
                total += theta * theta;
            }
        }
        total
    }

    fn is_spanning_tree(&self) -> bool {
        let mut parent: Vec<usize> = (0..self.volume).collect();
        fn root(parent: &mut Vec<usize>, mut x: usize) -> usize {
            while parent[x] != x {
                parent[x] = parent[parent[x]];
                x = parent[x];
            }
            x
        }
        let mut edges = 0;
        for l in 0..4 * self.volume {
            if !self.tree[l] {
                continue;
            }
            edges += 1;
            let (a, b) = (l / 4, self.neighbor(l / 4, l % 4));
            let (ra, rb) = (root(&mut parent, a), root(&mut parent, b));
            if ra == rb {
                return false;
            }
            parent[ra] = rb;
        }
        edges == self.volume - 1
    }
}

fn shape(lengths: &[usize; 4]) -> String {
    format!("({},{},{},{})", lengths[0], lengths[1], lengths[2], lengths[3])
}

fn part_one(lattice: &Lattice, generator: &mut Generator) {
    let w = [generator.haar(), generator.haar(), generator.haar(), generator.haar()];
    let links = lattice.flat(&w);
    let mut counts = [[0usize; 4]; 4];
    let mut deviation: f64 = 0.0;
    let mut nontrivial = 0;
    for site in 0..lattice.volume {
        let c = lattice.coordinates(site);
        for mu in 0..4 {
            for nu in mu + 1..4 {
                let p = lattice.plaquette(&links, site, mu, nu);
                let corner = c[mu] == lattice.lengths[mu] - 1 && c[nu] == lattice.lengths[nu] - 1;
                let expected = if corner {
                    counts[mu][nu] += 1;
                    commutator(&w[mu], &w[nu])
                } else {
                    IDENTITY
                };
                deviation = deviation.max(angle(&multiply(&p, &inverse(&expected))));
                if angle(&p) > 1e-9 {
                    nontrivial += 1;
                }
            }
        }
    }
    let mut expected_total = 0;
    let mut plane_counts = Vec::new();
    for mu in 0..4 {
        for nu in mu + 1..4 {
            let expected = lattice.volume / (lattice.lengths[mu] * lattice.lengths[nu]);
            assert_eq!(counts[mu][nu], expected);
            expected_total += expected;
            plane_counts.push(counts[mu][nu].to_string());
        }
    }
    assert!(lattice.is_spanning_tree());
    assert_eq!(lattice.chords.len(), 3 * lattice.volume + 1);
    assert_eq!(nontrivial, expected_total);
    assert!(deviation < 1e-12);
    let seam: Vec<String> = (0..4)
        .map(|axis| {
            lattice
                .chords
                .iter()
                .filter(|&&l| l % 4 == axis && lattice.crosses_seam(l / 4, axis))
                .count()
                .to_string()
        })
        .collect();
    println!(
        "part1 shape={} V={} links={} tree_edges={} chords={} seam_chords_per_axis=[{}] \
         commutator_faces_per_plane(01,02,03,12,13,23)=[{}] nontrivial_faces={} max_angle_error={:.2e}",
        shape(&lattice.lengths),
        lattice.volume,
        4 * lattice.volume,
        lattice.volume - 1,
        lattice.chords.len(),
        seam.join(","),
        plane_counts.join(","),
        nontrivial,
        deviation
    );
}

fn base_holonomies(kind: usize, generator: &mut Generator) -> [Quaternion; 4] {
    let mut w = [IDENTITY; 4];
    let axis = generator.unit_vector();
    for q in w.iter_mut() {
        *q = match kind {
            0 => generator.haar(),
            1 | 2 => {
                let scale = if kind == 1 { 1e-2 } else { 1e-5 };
                let v = generator.gaussian_vector();
                let e = exponential(&[scale * v[0], scale * v[1], scale * v[2]]);
                let s = generator.sign();
                [s * e[0], s * e[1], s * e[2], s * e[3]]
            }
            3 => {
                let s = generator.sign();
                [s, 0.0, 0.0, 0.0]
            }
            4 => {
                let theta = PI * generator.uniform();
                [theta.cos(), theta.sin() * axis[0], theta.sin() * axis[1], theta.sin() * axis[2]]
            }
            _ => {
                let u = generator.unit_vector();
                [0.0, u[0], u[1], u[2]]
            }
        };
    }
    w
}

fn perturb(q: &Quaternion, epsilon: f64, generator: &mut Generator) -> Quaternion {
    let v = generator.gaussian_vector();
    multiply(q, &exponential(&[epsilon * v[0], epsilon * v[1], epsilon * v[2]]))
}

/// mode 0: perturb every chord; mode 1: perturb only the four selected holonomies;
/// mode 2: perturb one random nonselected chord.
fn configuration(
    lattice: &Lattice,
    base: &[Quaternion; 4],
    epsilon: f64,
    mode: usize,
    generator: &mut Generator,
) -> Vec<Quaternion> {
    let mut w = *base;
    if mode != 2 {
        for q in w.iter_mut() {
            *q = perturb(q, epsilon, generator);
        }
    }
    let mut links = lattice.flat(base);
    for axis in 0..4 {
        links[lattice.selected[axis]] = w[axis];
    }
    match mode {
        0 => {
            for &l in &lattice.chords {
                if !lattice.selected.contains(&l) {
                    links[l] = perturb(&lattice.reference(l, &w), epsilon, generator);
                }
            }
        }
        2 => loop {
            let l = lattice.chords[generator.below(lattice.chords.len())];
            if !lattice.selected.contains(&l) {
                links[l] = perturb(&links[l], epsilon, generator);
                break;
            }
        },
        _ => {}
    }
    links
}

fn ratio(lattice: &Lattice, links: &[Quaternion]) -> Option<f64> {
    let d = lattice.cost(links);
    if d > 0.0 {
        Some(lattice.action(links) / d)
    } else {
        None
    }
}

fn hill_climb(
    lattice: &Lattice,
    start: &[Quaternion],
    epsilon: f64,
    iterations: usize,
    minimize: bool,
    generator: &mut Generator,
) -> f64 {
    let mut links = start.to_vec();
    let mut best = ratio(lattice, &links).unwrap();
    for _ in 0..iterations {
        let l = lattice.chords[generator.below(lattice.chords.len())];
        let old = links[l];
        let step = epsilon * 10f64.powf(-3.0 * generator.uniform());
        links[l] = perturb(&old, step, generator);
        match ratio(lattice, &links) {
            Some(r) if (minimize && r < best) || (!minimize && r > best) => best = r,
            _ => links[l] = old,
        }
    }
    best
}

fn part_two(lattice: &Lattice, generator: &mut Generator) {
    let kinds = ["generic", "near-central(1e-2)", "near-central(1e-5)", "central", "commuting", "equatorial"];
    let epsilons = [1.0, 1e-1, 1e-3, 1e-6];
    let (mut low, mut high) = (f64::INFINITY, 0.0f64);
    let mut low_label = String::new();
    let mut probes = 0;
    let mut low_by_scale = [f64::INFINITY; 4];
    let mut low_central_by_scale = [f64::INFINITY; 4];
    for (kind, name) in kinds.iter().enumerate() {
        for (scale, &epsilon) in epsilons.iter().enumerate() {
            for mode in 0..3 {
                for _ in 0..8 {
                    let base = base_holonomies(kind, generator);
                    let links = configuration(lattice, &base, epsilon, mode, generator);
                    if let Some(r) = ratio(lattice, &links) {
                        probes += 1;
                        if r < low {
                            low = r;
                            low_label = format!("{} eps={:.0e} mode={}", name, epsilon, mode);
                        }
                        high = high.max(r);
                        low_by_scale[scale] = low_by_scale[scale].min(r);
                        if (1..=3).contains(&kind) {
                            low_central_by_scale[scale] = low_central_by_scale[scale].min(r);
                        }
                    }
                }
            }
        }
    }
    println!(
        "part2 shape={} random probes={} S/D in [{:.4}, {:.4}] (minimum at {})",
        shape(&lattice.lengths),
        probes,
        low,
        high,
        low_label
    );
    let by_scale: Vec<String> = epsilons
        .iter()
        .zip(low_by_scale.iter().zip(low_central_by_scale.iter()))
        .map(|(e, (all, central))| format!("eps={:.0e}: all {:.4}, central kinds {:.4}", e, all, central))
        .collect();
    println!("part2 shape={} minimum S/D by scale: {}", shape(&lattice.lengths), by_scale.join("; "));
    for &(kind, epsilon) in &[(3usize, 1e-3), (2usize, 1e-3), (4usize, 1e-2), (0usize, 1e-1)] {
        let base = base_holonomies(kind, generator);
        let start = configuration(lattice, &base, epsilon, 0, generator);
        let minimum = hill_climb(lattice, &start, epsilon, 3000, true, generator);
        let maximum = hill_climb(lattice, &start, epsilon, 3000, false, generator);
        println!(
            "part2 shape={} hill-climb start={} eps={:.0e}: minimum S/D={:.4} maximum S/D={:.4}",
            shape(&lattice.lengths),
            kinds[kind],
            epsilon,
            minimum,
            maximum
        );
    }
}

/// Plain Monte Carlo estimate of A(delta)/delta^6 (valid only at moderate delta).
fn plain_estimate(delta: f64, samples: usize, generator: &mut Generator) -> (f64, f64) {
    let (mut sum, mut square) = (0.0, 0.0);
    for _ in 0..samples {
        let w = [generator.haar(), generator.haar(), generator.haar(), generator.haar()];
        let mut sigma = 0.0;
        for i in 0..4 {
            for j in i + 1..4 {
                let c = cross(&[w[i][1], w[i][2], w[i][3]], &[w[j][1], w[j][2], w[j][3]]);
                sigma += c[0] * c[0] + c[1] * c[1] + c[2] * c[2];
            }
        }
        let value = (-sigma / (delta * delta)).exp() / delta.powi(6);
        sum += value;
        square += value * value;
    }
    let mean = sum / samples as f64;
    let variance = (square / samples as f64 - mean * mean).max(0.0);
    (mean, (variance / samples as f64).sqrt())
}

/// Importance-sampling estimate of A(delta)/delta^6. The imaginary part of the
/// largest holonomy is fixed along the third axis; its radius r = sin(phi) has
/// log-uniform proposal in phi on [phi_lo, pi/2]. Each other radius has uniform
/// proposal in phi on [0, phi_1], and its polar cosine t = +/-(1-s) has a
/// truncated exponential proposal in s with rate a = (r u / delta)^2.
fn importance_estimate(delta: f64, samples: usize, generator: &mut Generator) -> (f64, f64) {
    let phi_lo = 1e-2 * delta.sqrt();
    let log_range = ((PI / 2.0) / phi_lo).ln();
    let (mut sum, mut square) = (0.0, 0.0);
    for _ in 0..samples {
        let phi_one = phi_lo * (log_range * generator.uniform()).exp();
        let r = phi_one.sin();
        let mut weight = 4.0 * (4.0 / PI) * r * r * phi_one * log_range;
        let mut vectors = [[0.0f64; 3]; 3];
        for vector in vectors.iter_mut() {
            let phi = phi_one * generator.uniform();
            let u = phi.sin();
            weight *= (4.0 / PI) * u * u * phi_one;
            let a = (r * u / delta).powi(2);
            // Direction weight times exp(-a(1-t^2)), divided by delta^2:
            // (1 - e^-a)/(a delta^2) * exp(-a s (1 - s)).
            let (s, factor) = if a < 1e-12 {
                (generator.uniform(), (1.0 - 0.5 * a) / (delta * delta))
            } else {
                let mass = -(-a).exp_m1();
                (-(-generator.uniform() * mass).ln_1p() / a, mass / (r * u).powi(2))
            };
            weight *= factor * (-a * s * (1.0 - s)).exp();
            let t = if generator.uniform() < 0.5 { 1.0 - s } else { s - 1.0 };
            let azimuth = 2.0 * PI * generator.uniform();
            // sqrt(1 - t^2) computed from s, which keeps precision when s is tiny.
            let transverse = (s * (2.0 - s)).max(0.0).sqrt();
            *vector = [u * transverse * azimuth.cos(), u * transverse * azimuth.sin(), u * t];
        }
        let mut sigma = 0.0;
        for j in 0..3 {
            for k in j + 1..3 {
                let c = cross(&vectors[j], &vectors[k]);
                sigma += c[0] * c[0] + c[1] * c[1] + c[2] * c[2];
            }
        }
        weight *= (-sigma / (delta * delta)).exp();
        sum += weight;
        square += weight * weight;
    }
    let mean = sum / samples as f64;
    let variance = (square / samples as f64 - mean * mean).max(0.0);
    (mean, (variance / samples as f64).sqrt())
}

fn part_three(generator: &mut Generator) {
    let slope = 2.0 / (PI * PI);
    for &delta in &[0.5, 0.3] {
        let (plain, plain_error) = plain_estimate(delta, 4_000_000, generator);
        let (sampled, sampled_error) = importance_estimate(delta, 1_000_000, generator);
        println!(
            "part3 control delta={:.1}: plain A/delta^6={:.5} +- {:.5}, importance A/delta^6={:.5} +- {:.5}",
            delta, plain, plain_error, sampled, sampled_error
        );
    }
    let mut previous: Option<(f64, f64, f64)> = None;
    for exponent in 2..=10 {
        let delta = 10f64.powi(-exponent);
        let (value, error) = importance_estimate(delta, 2_000_000, generator);
        let remainder = value - slope * (1.0 / delta).ln();
        let increment = match previous {
            Some((v, e, d)) => format!(
                " slope_vs_log(1/delta)={:.4} +- {:.4}",
                (value - v) / (d / delta).ln(),
                (error * error + e * e).sqrt() / (d / delta).ln()
            ),
            None => String::new(),
        };
        println!(
            "part3 delta=1e-{}: A/delta^6={:.5} +- {:.5}  A/delta^6-(2/pi^2)log(1/delta)={:.5}{}",
            exponent, value, error, remainder, increment
        );
        previous = Some((value, error, delta));
    }
    println!("part3 predicted log coefficient 2/pi^2={:.5}", slope);
}

fn main() {
    let mut generator = Generator::new(0x5281_7202_6120_7001);
    let shapes = [[3, 3, 3, 2], [3, 3, 3, 3], [3, 3, 3, 4], [4, 4, 4, 2]];
    let lattices: Vec<Lattice> = shapes.iter().map(|&s| Lattice::new(s)).collect();
    for lattice in &lattices {
        part_one(lattice, &mut generator);
    }
    for lattice in &lattices {
        part_two(lattice, &mut generator);
    }
    part_three(&mut generator);
}
