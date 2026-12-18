//! YM-W2: explicit constants for the layer loss (L), for screening across a collar and for the
//! averaged constant of hypothesis (X) at strong coupling, from the decay lemma of the Hexagon
//! paper (Lemma 117) applied to the block variables.
//!
//! Inputs of the note YM-W2, for SU(2) with xi = (9/2) beta < 1:
//!   end layers of a fine box of s layers:   rho_s <= min(1, xi^(s-1)/(1-xi)),  s >= 2;
//!   recursion:  Gamma_1 = 1, Gamma_s = 1 + (1 - rho_s)^2 Gamma_(s-1); removing one end layer
//!               of s keeps at least 1 - 1/Gamma_s of the averaged conditional variance;
//!   collar of j fine layers on each side of a cube of side n':
//!               1 - delta(j) >= ( prod_{k=0}^{2j-1} (1 - 1/Gamma_(n'-k)) )^4;
//!   screening:  eps_c(j) <= min(1, xi^(j+1)/(1-xi));
//!   Lemma 7, sharper form:  rho_bar <= eps sqrt(1-delta) + sqrt(1-eps^2) sqrt(delta) if
//!               eps^2 + delta <= 1, else 1; minimized over the collar.
//! The condition of Theorem 114 with the averaged constant is rho_bar^2 + eta_bar < 1,
//! eta_bar = rho_bar (R C_F)^(1/2)/n'^2, with R = R_n' of Theorem 120 and C_F = 1/(1-alpha_n')
//! of Theorem 118; the paper's own condition has q = xi/(1-xi) in place of rho_bar.
//!
//! Section C is a consistency table in the two-dimensional Z2 control, where the end-layer
//! correlation is known in closed form: it must lie below the bound of the same lemma with
//! six partners, xi = 3 tanh(2 beta).
//!
//! Everything here is arithmetic on stated formulas.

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

/// Gamma_1, ..., Gamma_n (index 0 unused) for rho_s = min(1, xi^(s-1)/(1-xi)).
fn gammas(xi: f64, n: usize) -> Vec<f64> {
    let mut gamma = vec![0.0; n + 1];
    if n >= 1 {
        gamma[1] = 1.0;
    }
    for s in 2..=n {
        let rho = (xi.powi(s as i32 - 1) / (1.0 - xi)).min(1.0);
        gamma[s] = 1.0 + (1.0 - rho) * (1.0 - rho) * gamma[s - 1];
    }
    gamma
}

fn sharper(eps: f64, delta: f64) -> f64 {
    if eps * eps + delta <= 1.0 {
        eps * (1.0 - delta).sqrt() + (1.0 - eps * eps).sqrt() * delta.sqrt()
    } else {
        1.0
    }
}

/// (best collar, bound on rho_bar, eps at that collar, delta at that collar).
fn averaged_constant(xi: f64, n: usize) -> (usize, f64, f64, f64) {
    let gamma = gammas(xi, n);
    let mut best = (0usize, (xi / (1.0 - xi)).min(1.0), (xi / (1.0 - xi)).min(1.0), 0.0);
    let mut kept_direction = 1.0f64;
    let mut collar = 1usize;
    while 2 * collar < n {
        // Two more layers removed in each direction: sides n - 2 collar + 2 and n - 2 collar + 1.
        kept_direction *= 1.0 - 1.0 / gamma[n - 2 * collar + 2];
        kept_direction *= 1.0 - 1.0 / gamma[n - 2 * collar + 1];
        let delta = 1.0 - kept_direction.powi(4);
        let eps = (xi.powi(collar as i32 + 1) / (1.0 - xi)).min(1.0);
        let value = sharper(eps, delta);
        if value < best.1 {
            best = (collar, value, eps, delta);
        }
        collar += 1;
    }
    best
}

fn alpha(xi: f64, n: usize) -> f64 {
    let n = n as f64;
    (xi / 18.0) * (18.0 * n - 3.0) / ((1.0 - xi) * n * n)
}

fn r_constant(xi: f64, n: usize) -> f64 {
    let n = n as f64;
    (2.0 * n + 3.0).powi(4)
        + 10.0 * (n + 2.0).powi(3) * xi * (8.0 - 5.0 * xi + 4.0 * xi * xi - xi * xi * xi)
            / (1.0 - xi).powi(5)
}

/// constant^2 + constant (R C_F)^(1/2)/n^2, or infinity if alpha >= 1.
fn split_condition(xi: f64, n: usize, constant: f64) -> f64 {
    let a = alpha(xi, n);
    if a >= 1.0 {
        return f64::INFINITY;
    }
    let eta = constant * (r_constant(xi, n) / (1.0 - a)).sqrt() / (n as f64 * n as f64);
    constant * constant + eta
}

fn main() {
    let mut checks = Checks { passed: 0, failed: 0 };
    println!("YM-W2: explicit constants at strong coupling, SU(2), xi = (9/2) beta");
    println!();

    println!("## A. End-layer bound and the recursion");
    for &beta in &[0.02f64, 0.05, 1.0 / 9.0, 0.15, 0.2] {
        let xi = 4.5 * beta;
        let gamma = gammas(xi, 64);
        let rho: Vec<String> = (2..=8)
            .map(|s| format!("{:.4}", (xi.powi(s - 1) / (1.0 - xi)).min(1.0)))
            .collect();
        println!(
            "  beta = {beta:.4}, xi = {xi:.4}: rho_s (s = 2..8) <= {}; loss of one fine layer 1/Gamma_s at s = 4, 8, 16, 32, 64: {:.4}, {:.4}, {:.4}, {:.4}, {:.4}; s/Gamma_s at 64: {:.4}",
            rho.join(", "),
            1.0 / gamma[4],
            1.0 / gamma[8],
            1.0 / gamma[16],
            1.0 / gamma[32],
            1.0 / gamma[64],
            64.0 / gamma[64]
        );
    }
    let free = gammas(1.0e-12, 64);
    println!(
        "  {} for xi -> 0, Gamma_s = s (the loss of a layer is the plain fraction 1/s)",
        checks.tag((free[64] - 64.0).abs() < 1.0e-6 && (free[7] - 7.0).abs() < 1.0e-6)
    );
    println!();

    println!("## B. Averaged constant with a collar, and the condition of Theorem 114");
    println!("  columns: n'; best collar j (fine layers); eps_c(j); delta(j); bound on rho_bar^2; rho_bar^2 + eta_bar; the paper's q^2 + eta");
    let betas = [0.01f64, 0.02, 0.04, 0.05, 0.08, 0.1, 1.0 / 9.0, 0.15, 0.2, 0.22];
    let mut monotone = true;
    let mut thresholds: Vec<String> = Vec::new();
    for &beta in &betas {
        let xi = 4.5 * beta;
        let q = xi / (1.0 - xi);
        println!("  beta = {beta:.4}, xi = {xi:.4}, q = {q:.4}, q^2 = {:.4}", q * q);
        let mut previous = f64::INFINITY;
        for &n in &[8usize, 16, 32, 64, 128, 256, 1024, 4096, 16384] {
            let (collar, value, eps, delta) = averaged_constant(xi, n);
            let ours = split_condition(xi, n, value);
            let paper = split_condition(xi, n, q);
            if value > previous + 1.0e-12 {
                monotone = false;
            }
            previous = value;
            println!(
                "    n' = {n:6}: j = {collar:3}, eps_c = {eps:.5}, delta = {delta:.5}, rho_bar^2 <= {:.5}; ours {:.4}; paper {:.4}",
                value * value,
                ours,
                paper
            );
        }
        // Smallest even n' at which each condition holds, scanning a geometric grid.
        let mut first_ours: Option<usize> = None;
        let mut first_paper: Option<usize> = None;
        let mut n = 4usize;
        while n <= 4_000_000 {
            if first_paper.is_none() && split_condition(xi, n, q) < 1.0 {
                first_paper = Some(n);
            }
            if first_ours.is_none() {
                let (_, value, _, _) = averaged_constant(xi, n);
                if split_condition(xi, n, value) < 1.0 {
                    first_ours = Some(n);
                }
            }
            if first_ours.is_some() && (first_paper.is_some() || n > 100_000) {
                break;
            }
            let next = ((n as f64) * 1.05).ceil() as usize;
            n = (next + (next & 1)).max(n + 2);
        }
        let show = |value: Option<usize>| match value {
            Some(n) => format!("about {n}"),
            None => "none found".to_string(),
        };
        thresholds.push(format!(
            "  beta = {beta:.4}: first n' with rho_bar^2 + eta_bar < 1: {}; with the paper's q^2 + eta < 1: {}",
            show(first_ours),
            show(first_paper)
        ));
    }
    println!("  smallest cube side at which the condition holds (grid of ratio 1.05):");
    for line in &thresholds {
        println!("{line}");
    }
    println!(
        "  {} the bound on rho_bar does not increase with n' along the printed sizes",
        checks.tag(monotone)
    );
    let q_limit = 5.0f64.sqrt() - 2.0;
    println!(
        "  for n' -> infinity the paper's condition needs q^2 + 4 q < 1, that is q < {:.4}, xi < {:.4}, beta < {:.4}",
        q_limit,
        q_limit / (1.0 + q_limit),
        q_limit / (1.0 + q_limit) / 4.5
    );
    println!();

    println!("## C. Consistency in the two-dimensional Z2 control (aligned box of coarse sites (s; 4))");
    println!("  exact rho_s = sinh(5 theta)/sinh((5 s - 1) theta), theta = -4 log tanh(beta); bound min(1, xi^(2s-2)/(1-xi)), xi = 3 tanh(2 beta)");
    let mut below = true;
    for &beta in &[0.05f64, 0.1, 0.15, 0.17] {
        let xi = 3.0 * (2.0 * beta).tanh();
        let theta = -4.0 * beta.tanh().ln();
        let mut line = format!("  beta = {beta:.2}, xi = {xi:.4}:");
        for s in 2..=5usize {
            let big = (5 * s - 1) as f64 * theta;
            let exact = ((5.0 * theta - big).exp()) * (1.0 - (-10.0 * theta).exp())
                / (1.0 - (-2.0 * big).exp());
            let bound = if xi < 1.0 {
                (xi.powi(2 * s as i32 - 2) / (1.0 - xi)).min(1.0)
            } else {
                1.0
            };
            if exact > bound {
                below = false;
            }
            line.push_str(&format!(" s={s}: exact {exact:.3e}, bound {bound:.3e};"));
        }
        println!("{line}");
    }
    println!("  {} the exact value is below the bound in every case", checks.tag(below));
    println!();
    println!("Summary: {} passed, {} failed", checks.passed, checks.failed);
    if checks.failed > 0 {
        std::process::exit(1);
    }
}
