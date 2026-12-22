//! YM-GLUE4 control: spectral ratio and pinned comparison norm of model D in one space dimension.
//! Standard library only. Registration: ledger/evidence/YM-GLUE4/REGISTRATION.md.

/// One-step kernel of model D on a ring, applied without storing the matrix.
struct ModelD {
    sites: usize,
    root_weight: Vec<f64>,
    coupling_factor: Vec<f64>,
}

impl ModelD {
    fn new(sites: usize, coupling: f64, color_probability: f64) -> Self {
        let states = 1usize << (2 * sites);
        let mask = (1usize << sites) - 1;
        let root_weight = (0..states)
            .map(|state| {
                let colored = ((state >> sites) & mask).count_ones() as i32;
                (color_probability.powi(colored)
                    * (1.0 - color_probability).powi(sites as i32 - colored))
                .sqrt()
            })
            .collect();
        let coupling_factor = (0..=2 * sites)
            .map(|index| (coupling * (index as f64 - sites as f64)).exp())
            .collect();
        ModelD { sites, root_weight, coupling_factor }
    }

    fn states(&self) -> usize {
        self.root_weight.len()
    }

    fn split(&self, state: usize) -> (usize, usize) {
        (state & ((1 << self.sites) - 1), state >> self.sites)
    }

    /// Bit x of the result compares x with its right neighbor.
    fn shifted(&self, bits: usize) -> usize {
        let mask = (1usize << self.sites) - 1;
        ((bits >> 1) | (bits << (self.sites - 1))) & mask
    }

    fn edge_mask(&self) -> usize {
        match self.sites {
            1 => 0,
            2 => 1,
            _ => (1usize << self.sites) - 1,
        }
    }

    /// Edges whose two ends are colored, and edges whose two spins differ.
    fn edges(&self, state: usize) -> (usize, usize) {
        let (spins, colors) = self.split(state);
        (
            colors & self.shifted(colors) & self.edge_mask(),
            (spins ^ self.shifted(spins)) & self.edge_mask(),
        )
    }

    fn entry(&self, left: usize, right: usize) -> f64 {
        let (left_colored, left_broken) = self.edges(left);
        let (right_colored, right_broken) = self.edges(right);
        if left_colored & right_broken != 0 || right_colored & left_broken != 0 {
            return 0.0;
        }
        let mask = (1usize << self.sites) - 1;
        let (left_spins, left_colors) = self.split(left);
        let (right_spins, right_colors) = self.split(right);
        let active = !left_colors & !right_colors & mask;
        let unequal = (left_spins ^ right_spins) & active;
        let sum = active.count_ones() as i32 - 2 * unequal.count_ones() as i32;
        self.root_weight[left]
            * self.root_weight[right]
            * self.coupling_factor[(sum + self.sites as i32) as usize]
    }

    fn apply(&self, vector: &[f64]) -> Vec<f64> {
        (0..self.states())
            .map(|left| {
                (0..self.states())
                    .filter(|&right| vector[right] != 0.0)
                    .map(|right| self.entry(left, right) * vector[right])
                    .sum()
            })
            .collect()
    }

    fn apply_power(&self, vector: &[f64], steps: usize) -> Vec<f64> {
        (0..steps).fold(vector.to_vec(), |current, _| self.apply(&current))
    }
}

fn dot(left: &[f64], right: &[f64]) -> f64 {
    left.iter().zip(right).map(|(a, b)| a * b).sum()
}

fn normalize(vector: &mut [f64]) -> f64 {
    let norm = dot(vector, vector).sqrt();
    vector.iter_mut().for_each(|value| *value /= norm);
    norm
}

/// Deterministic start vector without symmetry.
fn start_vector(length: usize) -> Vec<f64> {
    let mut state = 0x9E37_79B9_7F4A_7C15u64;
    (0..length)
        .map(|_| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state >> 11) as f64 / (1u64 << 53) as f64 - 0.5
        })
        .collect()
}

fn vacuum(model: &ModelD) -> (f64, Vec<f64>) {
    let mut vector = vec![1.0; model.states()];
    let mut value = 0.0;
    for _ in 0..80 {
        vector = model.apply(&vector);
        value = normalize(&mut vector);
    }
    (value, vector)
}

/// Largest absolute eigenvalue orthogonal to the vacuum, from the norm of T^2 on that subspace.
fn second_ratio(model: &ModelD, top: f64, ground: &[f64]) -> f64 {
    let mut vector = start_vector(model.states());
    let mut square = 0.0;
    for _ in 0..40 {
        let overlap = dot(&vector, ground);
        vector.iter_mut().zip(ground).for_each(|(value, g)| *value -= overlap * g);
        normalize(&mut vector);
        vector = model.apply_power(&vector, 2);
        square = dot(&vector, &vector).sqrt();
    }
    square.sqrt() / top
}

/// Norm of K_s on centered functions for the pinned law; maximal squared correlation of slices t and t+s.
fn pinned_norm(model: &ModelD, ground: &[f64], pin: usize, time: usize, stride: usize) -> f64 {
    let mut unit = vec![0.0; model.states()];
    unit[pin] = 1.0;
    let forward = model.apply_power(&unit, time);
    let forward_late = model.apply_power(&forward, stride);
    let backward = model.apply_power(ground, stride);
    let total = dot(&forward_late, ground);
    let late_law: Vec<f64> =
        forward_late.iter().zip(ground).map(|(a, g)| a * g / total).collect();
    let mut test = start_vector(model.states());
    let mut value = 0.0;
    for _ in 0..60 {
        let mean = dot(&test, &late_law);
        test.iter_mut().for_each(|entry| *entry -= mean);
        let norm = test.iter().zip(&late_law).map(|(f, q)| f * f * q).sum::<f64>().sqrt();
        test.iter_mut().for_each(|entry| *entry /= norm);
        let weighted: Vec<f64> = test.iter().zip(ground).map(|(f, g)| f * g).collect();
        let early: Vec<f64> = model
            .apply_power(&weighted, stride)
            .iter()
            .zip(&backward)
            .map(|(a, b)| a / b)
            .collect();
        let weighted_early: Vec<f64> = early.iter().zip(&forward).map(|(f, a)| f * a).collect();
        test = model
            .apply_power(&weighted_early, stride)
            .iter()
            .zip(&forward_late)
            .map(|(a, b)| if *b > 0.0 { a / b } else { 0.0 })
            .collect();
        let mean = dot(&test, &late_law);
        value = test
            .iter()
            .zip(&late_law)
            .map(|(f, q)| (f - mean) * (f - mean) * q)
            .sum::<f64>()
            .sqrt();
    }
    value
}

/// E[ E(S|y)^2 ] for a fair sign S and independent signs y of mean S m.
fn independent_columns(sites: usize, mean: f64) -> f64 {
    (0..1usize << sites)
        .map(|word| {
            let plus = word.count_ones() as i32;
            let minus = sites as i32 - plus;
            let up = ((1.0 + mean) / 2.0).powi(plus) * ((1.0 - mean) / 2.0).powi(minus);
            let down = ((1.0 - mean) / 2.0).powi(plus) * ((1.0 + mean) / 2.0).powi(minus);
            0.5 * (up - down) * (up - down) / (up + down)
        })
        .sum()
}

fn main() {
    let coupling: f64 = 0.4;
    println!("tanh J = {:.6}", coupling.tanh());
    for color_probability in [1e-4, 0.05] {
        println!("J = {coupling}, p = {color_probability}");
        println!("  L   r(L)      k(1,1)    independent columns   k(2,2)");
        for sites in 1..=6 {
            let model = ModelD::new(sites, coupling, color_probability);
            let (top, ground) = vacuum(&model);
            let ratio = second_ratio(&model, top, &ground);
            let pin = (1usize << (2 * sites)) - 1;
            let first = pinned_norm(&model, &ground, pin, 1, 1);
            let second = pinned_norm(&model, &ground, pin, 2, 2);
            println!(
                "  {sites}   {ratio:.6}  {first:.6}  {:.6}              {second:.6}",
                independent_columns(sites, coupling.tanh())
            );
        }
    }
}
