// Independent finite-volume sums. Run from the repository root as in README.md.
use std::f64::consts::PI;

#[derive(Clone, Copy, Debug)]
enum Dispersion {
    Lattice,
    Continuum,
}

#[derive(Default)]
struct Band {
    states: usize,
    weight: f64,
    bose_cost: f64,
}

// One representative of each signed-permutation orbit on Z/(2n).
fn band(n: usize, mass: f64, dispersion: Dispersion, shell_max: usize) -> Band {
    let mut sum = Band::default();
    for a in 0..=n {
        for b in a..=n {
            for c in b..=n {
                if a * a + b * b + c * c > shell_max {
                    continue;
                }
                let permutations = if a == c {
                    1
                } else if a == b || b == c {
                    3
                } else {
                    6
                };
                let indices = [a, b, c];
                let signs = indices.iter().filter(|&&k| k != 0 && k != n).count();
                let multiplicity = permutations * (1 << signs);
                let p = indices.map(|k| PI * k as f64 / n as f64);
                let energy = match dispersion {
                    Dispersion::Lattice => {
                        let kinetic: f64 = p.iter().map(|k| (k / 2.0).sin().powi(2)).sum();
                        2.0 * ((mass / 2.0).sinh().powi(2) + kinetic).sqrt().asinh()
                    }
                    Dispersion::Continuum => {
                        (mass * mass + p.iter().map(|k| k * k).sum::<f64>()).sqrt()
                    }
                };
                let weight = (-(n as f64) * energy).exp();
                sum.states += multiplicity;
                sum.weight += multiplicity as f64 * weight;
                sum.bose_cost += multiplicity as f64 * (weight.ln_1p() - (-weight).ln_1p());
            }
        }
    }
    if shell_max >= 3 * n * n {
        assert_eq!(sum.states, (2 * n).pow(3));
    }
    sum
}

fn cost_floor(s: f64) -> f64 {
    let s = s.min(1.0);
    2.0 * s.ln_1p() - (s * s).ln_1p()
}

fn normal_cdf(x: f64) -> f64 {
    // Simpson integration on the standard normal. The omitted left tail is below 1e-23.
    let start = -10.0;
    let step = (x.clamp(start, 10.0) - start) / 1000.0;
    let mut integral = 0.0;
    for i in 0..=1000 {
        let z = start + i as f64 * step;
        let coefficient = if i == 0 || i == 1000 {
            1.0
        } else if i % 2 == 0 {
            2.0
        } else {
            4.0
        };
        integral += coefficient * (-0.5 * z * z).exp();
    }
    step * integral / (3.0 * (2.0 * PI).sqrt())
}

fn model_power(n: usize, mass: f64, dispersion: Dispersion, shell_max: usize) {
    let sum = band(n, mass, dispersion, shell_max);
    let floor = cost_floor(sum.weight);
    let ratios = [0.99916, 0.99837, 0.99764]; // N13 planning values of r_j
    let classes = [3.0, 3.0, 1.0];
    let mut u = 1.0 / 8.0;
    let mut w0 = u;
    for (&r, &m) in ratios.iter().zip(&classes) {
        u += m * r * r / 8.0;
        w0 += m * r / 8.0;
    }
    let deficit = -(-floor).exp_m1();
    let purity_ceiling = u - w0 * w0 * deficit;
    let bound = -purity_ceiling.ln();
    let mut flux_variance = 0.0;
    for (j, (&r, &m)) in ratios.iter().zip(&classes).enumerate() {
        let derivative = -m * r * (r - w0 * deficit) / (4.0 * purity_ceiling);
        let log_ratio_se = 0.005 * ((j + 1) as f64).sqrt();
        flux_variance += (derivative * log_ratio_se).powi(2);
    }
    let se = (flux_variance + 0.002_f64.powi(2)).sqrt();
    let probability = normal_cdf((bound - 1.0 / 45.0) / se - 1.96);
    let spectrum_only = normal_cdf((floor - 1.0 / 45.0) / 0.002 - 1.96);
    println!(
        "{n} {dispersion:?} {:3} {:4} {:.7} {:.7} {:.7} {:.7} {:.7} {:.6} {:.6}",
        shell_max,
        sum.states,
        sum.bose_cost,
        floor,
        bound,
        flux_variance.sqrt(),
        se,
        probability,
        spectrum_only
    );
}

fn main() {
    println!("N06  n beta   scalar Bose     F(s_scalar+3 exp(-n E_T))");
    for (n, beta, mass, line_energy) in [
        (6, 2.25, 1.366, 2.100),
        (6, 2.30, 1.221, 1.517),
        (8, 2.35, 1.086, 1.536),
        (8, 2.40, 0.968, 1.061),
    ] {
        let sum = band(n, mass, Dispersion::Lattice, 3 * n * n);
        let rest_lines = 3.0 * (-(n as f64) * line_energy).exp();
        println!(
            "     {n} {beta:.2}   {:.8}      {:.8}",
            sum.bose_cost,
            cost_floor(sum.weight + rest_lines)
        );
    }
    let h6_mass = 1.366 + (1.221 - 1.366) * (2.2841 - 2.25) / 0.05;
    let h8_beta = 2.3 + 0.1 * ((2.30 / 8.0) / 0.369_f64).ln() / (0.266 / 0.369_f64).ln();
    let h8_mass = 1.086 + (0.968 - 1.086) * (h8_beta - 2.35) / 0.05;
    println!("H6 mass {h6_mass:.7}, H8 beta {h8_beta:.7}, mass {h8_mass:.7}");
    println!("n dispersion k^2_max states Bose_cost F(s) B flux_se total_se P_viol P_spectrum");
    for dispersion in [Dispersion::Lattice, Dispersion::Continuum] {
        for shell_max in [6, 14, 108] {
            model_power(6, h6_mass, dispersion, shell_max);
        }
        model_power(8, h8_mass, dispersion, 192);
    }
    let delta: f64 = 0.0260;
    let rho = delta / (2.0 - delta);
    let rho_se = 2.0 * 0.0046 / (2.0 - delta).powi(2);
    let width = 1.96 * rho_se / rho;
    println!(
        "F6 rho {rho:.7} se {rho_se:.7}, V2 requires center >= {:.5} and <= {:.5}",
        0.6 / (1.0 - width),
        1.06 / (1.0 + width)
    );
    let for_energy = |e: f64| cost_floor((-6.0 * e).exp());
    println!(
        "two levels, exact cost {:.7}, apparent cost {:.7}",
        for_energy(0.77),
        for_energy(0.65)
    );

    // Relative to the vacuum, a weak transition can be smaller than the
    // thermal variance of a diagonal matrix element, even with a unit gap.
    let b = (-32.0_f64).exp();
    let correlator =
        |u: f64| b / (1.0 + b).powi(2) + 1e-20 * ((-u).exp() + (u - 32.0).exp()) / (1.0 + b);
    let periodic_energy = (correlator(1.0) / correlator(2.0)).ln();
    assert!(periodic_energy < 1e-6);
    println!("unit gap, Nt=32, connected periodic effective energy {periodic_energy:.9}");
}
