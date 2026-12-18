//! YM-W3: the one-link numbers behind the strong-coupling ranges.
//!
//! For SU(2) with the weight exp((beta/2) sum_p Re tr U_p), the conditional law of one link
//! given all others has density proportional to exp(b X(U R^(-1))), X = Re tr/2, with R a unit
//! quaternion and 0 <= b <= 6 beta (six plaquettes at a link in four dimensions). Its
//! character coefficients are a_i(b) = I_(i+1)(b)/I_1(b): E[rho_i(U)] = a_i(b) rho_i(R).
//!
//! Section A checks, on a grid, the identities and bounds used in YM-R428c and in the
//! Dobrushin count: E[X] = a_1(b) by quadrature, a_i <= a_1^i, a_1 <= h(b) =
//! b (48 + b^2)/(192 + 12 b^2), a_1 <= b/4. Section B tabulates the counts that give the known
//! ranges (18 partners, 12 partners in the line-field gauge) and the per-staple count that
//! would be needed to reach the range of the seed results. Everything is arithmetic.

struct Checks {
    passed: usize,
    failed: usize,
}

impl Checks {
    fn tag(&mut self, ok: bool) -> &'static str {
        if ok {
            self.passed += 1;
            "[pass]"
        } else {
            self.failed += 1;
            "[FAIL]"
        }
    }
}

/// Modified Bessel function I_n(x) for integer n >= 0 and x >= 0, by its power series.
fn bessel_i(order: usize, x: f64) -> f64 {
    let half = x / 2.0;
    let mut term = 1.0f64;
    for k in 1..=order {
        term *= half / k as f64;
    }
    let mut sum = term;
    let mut k = 1usize;
    loop {
        term *= half * half / (k as f64 * (k + order) as f64);
        sum += term;
        if term <= 1.0e-18 * sum || k > 500 {
            break;
        }
        k += 1;
    }
    sum
}

fn coefficient(i: usize, b: f64) -> f64 {
    if b == 0.0 {
        return if i == 0 { 1.0 } else { 0.0 };
    }
    bessel_i(i + 1, b) / bessel_i(1, b)
}

/// E[cos(theta)] under the density exp(b cos(theta)) sin^2(theta) on [0, pi], by Simpson's rule.
fn mean_by_quadrature(b: f64) -> f64 {
    let steps = 20_000usize;
    let h = std::f64::consts::PI / steps as f64;
    let mut numerator = 0.0;
    let mut denominator = 0.0;
    for k in 0..=steps {
        let theta = k as f64 * h;
        let weight = if k == 0 || k == steps {
            1.0
        } else if k % 2 == 1 {
            4.0
        } else {
            2.0
        };
        let density = (b * (theta.cos() - 1.0)).exp() * theta.sin().powi(2);
        numerator += weight * theta.cos() * density;
        denominator += weight * density;
    }
    numerator / denominator
}

fn main() {
    let mut checks = Checks { passed: 0, failed: 0 };
    println!("YM-W3: one-link numbers for SU(2)");
    println!();
    println!("## A. Identities and bounds on a grid, b = 0.05, 0.10, ..., 6.00");
    let mut worst_mean = 0.0f64;
    let mut powers_ok = true;
    let mut h_ok = true;
    let mut quarter_ok = true;
    for step in 1..=120usize {
        let b = step as f64 * 0.05;
        let a1 = coefficient(1, b);
        worst_mean = worst_mean.max((mean_by_quadrature(b) - a1).abs());
        for i in 2..=8usize {
            if coefficient(i, b) > a1.powi(i as i32) * (1.0 + 1.0e-12) {
                powers_ok = false;
            }
        }
        if a1 > b * (48.0 + b * b) / (192.0 + 12.0 * b * b) + 1.0e-14 {
            h_ok = false;
        }
        if a1 > b / 4.0 + 1.0e-14 {
            quarter_ok = false;
        }
    }
    println!(
        "  {} E[X] = I_2(b)/I_1(b): largest difference from quadrature {:.2e}",
        checks.tag(worst_mean < 1.0e-10),
        worst_mean
    );
    println!("  {} a_i(b) <= a_1(b)^i for i = 2, ..., 8", checks.tag(powers_ok));
    println!("  {} a_1(b) <= h(b) = b (48 + b^2)/(192 + 12 b^2)", checks.tag(h_ok));
    println!("  {} a_1(b) <= b/4", checks.tag(quarter_ok));
    println!();

    println!("## B. Counts");
    println!("  columns: beta; 18 beta/4 (all partners); 12 beta/4 (line-field gauge); 6 beta/4 (one count per staple, not a theorem); a_1(6 beta) (one-link character factor at the largest field); a_1(beta)");
    for &(label, beta) in &[
        ("0.1", 0.1f64),
        ("2/9", 2.0 / 9.0),
        ("0.3", 0.3),
        ("1/3", 1.0 / 3.0),
        ("0.348", 0.348),
        ("0.523", 0.523),
        ("0.642", 0.642),
        ("2/3", 2.0 / 3.0),
    ] {
        println!(
            "  beta = {label:>5}: {:.4}  {:.4}  {:.4}  {:.4}  {:.4}",
            18.0 * beta / 4.0,
            12.0 * beta / 4.0,
            6.0 * beta / 4.0,
            coefficient(1, 6.0 * beta),
            coefficient(1, beta)
        );
    }
    println!(
        "  {} the three counts reach one at beta = 2/9, 1/3 and 2/3",
        checks.tag(
            (18.0 * (2.0 / 9.0) / 4.0 - 1.0f64).abs() < 1.0e-12
                && (12.0 * (1.0 / 3.0) / 4.0 - 1.0f64).abs() < 1.0e-12
                && (6.0 * (2.0 / 3.0) / 4.0 - 1.0f64).abs() < 1.0e-12
        )
    );
    println!(
        "  {} a_1(6 beta) < 1 at every coupling of the table (the one-link factor alone never excludes decay)",
        checks.tag(coefficient(1, 6.0 * 0.642) < 1.0 && coefficient(1, 4.0) < 1.0)
    );
    println!();
    println!("Summary: {} passed, {} failed", checks.passed, checks.failed);
    if checks.failed > 0 {
        std::process::exit(1);
    }
}
