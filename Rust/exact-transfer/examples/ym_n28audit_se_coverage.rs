//! YM-N28audit check B: noncoverage of the registered N28 pooled standard-error interval under AR(1) bin means.
//! Registration: docs/plans/yang-mills-mass-gap/ledger/evidence/YM-N28audit/registration.md (check B).
//! Standard library only. Usage: ym_n28audit_se_coverage <replications> <seed>

const KS: [f64; 3] = [3.0, 6.0, 10.0];
const SIZES: [usize; 5] = [1, 2, 4, 8, 16];

struct Rng {
    s: u64,
    spare: Option<f64>,
}
impl Rng {
    fn next_u64(&mut self) -> u64 {
        self.s = self.s.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.s;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    fn uniform(&mut self) -> f64 {
        ((self.next_u64() >> 11) as f64 + 0.5) / (1u64 << 53) as f64
    }
    fn normal(&mut self) -> f64 {
        if let Some(v) = self.spare.take() {
            return v;
        }
        let r = (-2.0 * self.uniform().ln()).sqrt();
        let a = 2.0 * std::f64::consts::PI * self.uniform();
        self.spare = Some(r * a.sin());
        r * a.cos()
    }
    /// Student-t with 3 degrees of freedom scaled to unit variance.
    fn t3(&mut self) -> f64 {
        let z = self.normal();
        let c = self.normal().powi(2) + self.normal().powi(2) + self.normal().powi(2);
        z / (c / 3.0).sqrt() / 3f64.sqrt()
    }
}

/// One stream: (retained bins, largest group size B_j).
type Layout = (&'static str, Vec<(usize, usize)>);

fn stream_stats(x: &[f64], bj: usize) -> (f64, f64) {
    let n = x.len();
    let mean = x.iter().sum::<f64>() / n as f64;
    let mut var = 0.0f64;
    for &b in SIZES.iter().filter(|&&b| b <= bj) {
        let groups = n / b;
        let mut ss = 0.0;
        for g in 0..groups {
            let gm = x[g * b..(g + 1) * b].iter().sum::<f64>() / b as f64;
            ss += (gm - mean) * (gm - mean);
        }
        let v = ss / (groups as f64 - 1.0) / groups as f64;
        var = var.max(v);
    }
    (mean, var)
}

fn simulate(layout: &Layout, rho: f64, heavy: bool, reps: u64, rng: &mut Rng) -> [u64; 3] {
    let streams = &layout.1;
    let total: usize = streams.iter().map(|s| s.0).sum();
    let w: Vec<f64> = streams.iter().map(|s| s.0 as f64 / total as f64).collect();
    let k = streams.len() as f64;
    let sw2: f64 = w.iter().map(|v| v * v).sum();
    let c = (1.0 - rho * rho).sqrt();
    let mut counts = [0u64; 3];
    let mut buf = vec![0.0f64; streams.iter().map(|s| s.0).max().unwrap()];
    let mut means = vec![0.0f64; streams.len()];
    for _ in 0..reps {
        let mut maxvar = 0.0f64;
        for (j, &(n, bj)) in streams.iter().enumerate() {
            let mut v = if heavy { rng.t3() } else { rng.normal() };
            for i in 0..n {
                if i > 0 {
                    let e = if heavy { rng.t3() } else { rng.normal() };
                    v = rho * v + c * e;
                }
                buf[i] = v;
            }
            let (m, var) = stream_stats(&buf[..n], bj);
            means[j] = m;
            maxvar = maxvar.max(var);
        }
        let pooled: f64 = w.iter().zip(&means).map(|(a, b)| a * b).sum();
        let within = sw2 * maxvar;
        let between = k / (k - 1.0) * w.iter().zip(&means).map(|(a, b)| a * a * (b - pooled) * (b - pooled)).sum::<f64>();
        let se = within.max(between).sqrt();
        for (idx, &kk) in KS.iter().enumerate() {
            if pooled.abs() > kk * se {
                counts[idx] += 1;
            }
        }
    }
    counts
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let reps: u64 = a.get(1).and_then(|s| s.parse().ok()).unwrap_or(1_000_000);
    let seed: u64 = a.get(2).and_then(|s| s.parse().ok()).unwrap_or(20261220);
    let mut rng = Rng { s: seed, spare: None };
    let layouts: Vec<Layout> = vec![
        ("G6", vec![(176, 16), (176, 16), (176, 16), (176, 16), (320, 16), (320, 16)]),
        ("c", vec![(96, 16), (96, 16), (144, 16)]),
        ("d", vec![(24, 8), (80, 16)]),
        ("e", vec![(12, 4), (12, 4), (12, 4), (32, 16), (32, 16)]),
    ];
    println!("YM-N28audit check B: replications {reps} per layout and model, seed {seed}; two-sided noncoverage of pooled +- k SE");
    for layout in &layouts {
        let mut models: Vec<(f64, bool)> = [0.0, 0.5, 0.8, 0.9, 0.95, 0.98].iter().map(|&r| (r, false)).collect();
        models.push((0.9, true));
        for &(rho, heavy) in &models {
            let counts = simulate(layout, rho, heavy, reps, &mut rng);
            println!(
                "layout {:3} rho {:4} innovations {:8}: k=3 {} ({:.3e}), k=6 {} ({:.3e}), k=10 {} ({:.3e})",
                layout.0,
                rho,
                if heavy { "t3" } else { "gaussian" },
                counts[0],
                counts[0] as f64 / reps as f64,
                counts[1],
                counts[1] as f64 / reps as f64,
                counts[2],
                counts[2] as f64 / reps as f64
            );
        }
    }
}
