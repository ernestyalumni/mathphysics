//! YM-L1t: independent arithmetic for the fixed-coupling straight-path tower
//! of YM-L1r, section 2 (reviewed commit 4e5b7d9b). Registration:
//! docs/plans/yang-mills-mass-gap/ledger/evidence/YM-L1t/registration.md.
//!
//! A: exact integer bookkeeping of the cube and torus conditions.
//! B: the layer recursion Gamma_s against s - 2 xi/(1-xi)^3.
//! C: the per-level constants and the suffix products (floating point).
//! D: the rational control of YM-W2r.
//! Standard library only.

const S_MAX: usize = 1_000_000;

struct Tally {
    checks: u64,
    failures: u64,
}

impl Tally {
    fn check(&mut self, ok: bool, what: &str) {
        self.checks += 1;
        if !ok {
            self.failures += 1;
            if self.failures <= 20 {
                println!("  FAIL {}", what);
            }
        }
    }
}

// ---------------------------------------------------------------- part A

fn part_a(t: &mut Tally) {
    println!("A. bookkeeping, exact integers (u128)");
    for &n0 in &[4u128, 10, 100, 1000, 100000] {
        let l0 = 2 * (n0 + 3) + 4;
        // largest K with L_K * 8 inside 126 bits
        let mut k_max = 0u32;
        while k_max < 120 {
            let next = k_max + 1;
            let lk = l0.checked_shl(next).filter(|v| v.leading_zeros() >= 4);
            if lk.is_none() {
                break;
            }
            k_max = next;
        }
        let before = t.failures;
        let mut count = 0u64;
        for k in 1..=k_max {
            // range one: n_j = 2 n_{j-1} + 3
            let mut n = vec![n0; (k + 1) as usize];
            for j in 1..=k as usize {
                n[j] = 2 * n[j - 1] + 3;
                t.check(
                    n[j] == (1u128 << j) * (n0 + 3) - 3,
                    &format!("closed form n_j, n0={} K={} j={}", n0, k, j),
                );
            }
            let l: Vec<u128> = (0..=k).map(|j| l0 << j).collect();
            let lk = l[k as usize];
            for j in 0..=k as usize {
                t.check(
                    l[j] >= 2 * n[j] + 4 && l[j] % 2 == 0,
                    &format!("Thm 101 torus, n0={} K={} j={}", n0, k, j),
                );
            }
            for j in 1..=k as usize {
                let b = 1u128 << (k as usize - j); // side of C_j
                let big_n = 2 * b * n[j - 1]; // fine cube N_j
                // Theorem 114 for C_{j-1}: blocks 2B, coarse n_{j-1}, fine N_j
                t.check(n[j - 1] >= 2 && big_n >= 2, "Thm 114 n,n' >= 2");
                t.check(big_n >= 2 * b * n[j - 1], "Thm 114 n' >= bn");
                t.check(
                    l[j - 1] >= 2 * n[j - 1] + 4 && l[j - 1] % 2 == 0,
                    "Thm 114 coarse torus",
                );
                t.check(2 * b * l[j - 1] == lk, "Thm 114 fine torus is L_K");
                t.check(lk >= 2 * big_n + 4 && lk % 2 == 0, "Thm 114 fine torus fits");
                // Theorem 94 for C_j: blocks B, range one, coarse n_j, fine N_j
                t.check(n[j] >= 4, "Thm 94 n >= 2r+2");
                t.check(l[j] >= 2 * n[j] + 4 && l[j] % 2 == 0, "Thm 94 coarse torus");
                t.check(
                    big_n >= 2 && big_n <= b * (n[j] - 3) + 1,
                    &format!("Thm 94 N <= B(n-3)+1, n0={} K={} j={}", n0, k, j),
                );
                t.check(b * l[j] == lk && lk >= 2 * big_n + 4, "Thm 94 fine torus");
                // bounds and closed form of N_j
                let two_k = 1u128 << k;
                t.check(
                    two_k * n0 <= big_n && big_n <= two_k * (n0 + 3),
                    "2^K n0 <= N_j <= 2^K (n0+3)",
                );
                t.check(
                    big_n == two_k * (n0 + 3) - 3 * (1u128 << (k as usize - j + 1)),
                    "closed form N_j",
                );
                // kappa_j >= 1, i.e. n_j >= 2 n_{j-1}
                t.check(n[j] >= 2 * n[j - 1], "kappa_j >= 1");
                count += 1;
            }
            // telescoping of kappa: prod n_j/(2 n_{j-1}) = n_K/(2^K n0) < (n0+3)/n0
            t.check(n[k as usize] < (1u128 << k) * (n0 + 3), "n_K < 2^K (n0+3)");
            // range zero (source Proposition 130 (i)): m_j = 2 m_{j-1} + 1
            let l0z = 2 * (n0 + 1) + 4;
            let mut m = vec![n0; (k + 1) as usize];
            for j in 1..=k as usize {
                m[j] = 2 * m[j - 1] + 1;
            }
            let lkz = l0z << k;
            for j in 1..=k as usize {
                let b = 1u128 << (k as usize - j);
                let big_n = 2 * b * m[j - 1];
                let lj = l0z << j;
                let ljm = l0z << (j - 1);
                t.check(
                    ljm >= 2 * m[j - 1] + 4 && lj >= 2 * m[j] + 4 && lkz >= 2 * big_n + 4,
                    "range zero tori",
                );
                t.check(
                    m[j] >= 2 && big_n >= 2 && big_n <= b * (m[j] - 1) + 1,
                    "range zero: N <= B(n-1)+1",
                );
            }
            t.check(m[k as usize] < (1u128 << k) * (n0 + 1), "range zero n_K < 2^K (n0+1)");
            // (H1) from the Wilson law: descent to cube n0 from n' = 2^K (n0-1) + 1
            let np = (1u128 << k) * (n0 - 1) + 1;
            t.check(
                np <= (1u128 << k) * (n0 - 1) + 1 && lk >= 2 * np + 4 && l0 >= 2 * n0 + 4,
                "(H1) descent fits",
            );
        }
        println!(
            "  n0 = {:>6}: K = 1..{:>3}, {:>6} level checks, failures {}",
            n0,
            k_max,
            count,
            t.failures - before
        );
    }
}

// ---------------------------------------------------------------- part B

fn c_xi(xi: f64) -> f64 {
    2.0 * xi / (1.0 - xi).powi(3)
}

fn gamma_table(xi: f64) -> Vec<f64> {
    let mut g = vec![0.0f64; S_MAX + 1];
    g[1] = 1.0;
    let mut pw = 1.0f64; // xi^(s-1)
    for s in 2..=S_MAX {
        pw *= xi;
        let rho = (pw / (1.0 - xi)).min(1.0);
        g[s] = 1.0 + (1.0 - rho) * (1.0 - rho) * g[s - 1];
    }
    g
}

fn part_b(t: &mut Tally) {
    println!("B. layer recursion: Gamma_s >= s - C_xi, C_xi = 2 xi/(1-xi)^3, s <= {}", S_MAX);
    for &xi in &[0.09f64, 0.225, 0.45, 0.5, 0.675, 0.9, 0.95] {
        let g = gamma_table(xi);
        let c = c_xi(xi);
        let mut min_margin = f64::INFINITY;
        let mut at = 0usize;
        for s in 1..=S_MAX {
            let margin = g[s] - (s as f64 - c);
            if margin < min_margin {
                min_margin = margin;
                at = s;
            }
        }
        // tolerance for rounding: 1e-9 relative to s
        t.check(min_margin >= -1e-9 * (at as f64), &format!("Gamma bound xi={}", xi));
        let deficit = S_MAX as f64 - g[S_MAX];
        println!(
            "  xi = {:<6} C_xi = {:>12.4}  min(Gamma_s - s + C_xi) = {:>10.4e} at s = {:>7}  deficit at s_max = {:.6}",
            xi, c, min_margin, at, deficit
        );
    }
}

// ---------------------------------------------------------------- part C

struct Model {
    beta: f64,
    xi: f64,
    g: Vec<f64>,
}

impl Model {
    fn new(beta: f64) -> Model {
        let xi = 4.5 * beta;
        Model { beta, xi, g: gamma_table(xi) }
    }
    // lower bound for Gamma_s
    fn gam(&self, s: f64) -> f64 {
        if s <= S_MAX as f64 {
            self.g[s as usize]
        } else {
            s - c_xi(self.xi)
        }
    }
    fn alpha(&self, n: f64) -> f64 {
        let c = self.beta / 4.0;
        c * (18.0 * n - 3.0) / ((1.0 - self.xi) * n * n)
    }
    fn r_over_n4(&self, n: f64) -> f64 {
        let xi = self.xi;
        (2.0 + 3.0 / n).powi(4)
            + 10.0 * (1.0 + 2.0 / n).powi(3) * xi * (8.0 - 5.0 * xi + 4.0 * xi * xi - xi * xi * xi)
                / ((1.0 - xi).powi(5) * n)
    }
    /// best (rho_bar, collar) over collars, angle form (sharp = false) or
    /// the form eps^2 + (1 - eps^2) delta (sharp = true)
    fn rho_bar(&self, n: f64, sharp: bool) -> (f64, u64) {
        let xi = self.xi;
        let jmax_geo = ((n - 1.0) / 2.0).floor();
        let jmax_log = (2.0 * n.ln() / (-xi.ln())).ceil() + 20.0;
        let jmax = jmax_geo.min(jmax_log).max(0.0) as u64;
        let mut best = (1.0f64, 0u64);
        let mut logsum = 0.0f64; // 4 * sum log(1 - 1/Gamma_{N-k}), k < 2j
        let mut epsj = xi / (1.0 - xi); // xi^(j+1)/(1-xi) at j = 0
        for j in 0..=jmax {
            if j > 0 {
                for k in [2 * (j - 1), 2 * (j - 1) + 1] {
                    let gk = self.gam(n - k as f64);
                    logsum += 4.0 * (-1.0 / gk).ln_1p();
                }
                epsj *= xi;
            }
            let delta = -logsum.exp_m1();
            let eps = epsj.min(1.0);
            let rho2 = if sharp {
                eps * eps + (1.0 - eps * eps) * delta
            } else if eps * eps + delta >= 1.0 {
                1.0
            } else {
                let r = eps * (1.0 - delta).sqrt() + (1.0 - eps * eps).sqrt() * delta.sqrt();
                r * r
            };
            let r = rho2.sqrt();
            if r < best.0 {
                best = (r, j);
            }
        }
        best
    }
    /// (rho_bar^2 + eta_bar, 1/(1-eta)(1-alpha)) at fine side n
    fn level(&self, n: f64, sharp: bool) -> (f64, f64) {
        let (r, _) = self.rho_bar(n, sharp);
        let a = self.alpha(n);
        if a >= 1.0 {
            return (f64::INFINITY, f64::INFINITY);
        }
        let eta = r * (self.r_over_n4(n) / (1.0 - a)).sqrt();
        (r * r + eta, 1.0 / ((1.0 - eta) * (1.0 - a)))
    }
}

/// sup over K <= kmax of log Gamma_1(K), and max C_A; None if a factor is infinite
fn tower(m: &Model, n0: f64, kmax: u32, sharp: bool) -> Option<(f64, u32, f64)> {
    let mut sup_log = 0.0f64;
    let mut sup_at = 0u32;
    let mut max_ca = 0.0f64;
    for k in 1..=kmax {
        let two_k = 2f64.powi(k as i32);
        let mut log_g = 0.0f64;
        for j in 1..=k {
            let n_prev = 2f64.powi(j as i32 - 1) * (n0 + 3.0) - 3.0;
            let n_j = 2.0 * n_prev + 3.0;
            let big_n = two_k * (n0 + 3.0) - 3.0 * 2f64.powi((k - j + 1) as i32);
            let kappa = (n_j / (2.0 * n_prev)).powi(4);
            let (z, ca) = m.level(big_n, sharp);
            if !(z < 1.0) {
                return None;
            }
            log_g += kappa.ln() - (-z).ln_1p();
            max_ca = max_ca.max(kappa * ca);
        }
        if log_g > sup_log {
            sup_log = log_g;
            sup_at = k;
        }
    }
    Some((sup_log.exp(), sup_at, max_ca))
}

fn part_c(t: &mut Tally) {
    println!("C. tower constants (f64), K <= 120; Gamma_1(K) = prod_j C_B,j, all C_B,j >= 1");
    let kmax = 120u32;
    for &beta in &[0.05f64, 0.1, 1.0 / 9.0, 0.15, 0.2] {
        let m = Model::new(beta);
        for &sharp in &[false, true] {
            // least n0 on a grid of ratio 1.05 with every factor finite
            let mut x = 4.0f64;
            let mut found: Option<f64> = None;
            for _ in 0..400 {
                let n0 = x.ceil();
                let (z, _) = m.level(2.0 * n0, sharp);
                if z < 1.0 && tower(&m, n0, kmax, sharp).is_some() {
                    found = Some(n0);
                    break;
                }
                x *= 1.05;
            }
            let label = if sharp { "sharp" } else { "angle" };
            match found {
                None => {
                    println!("  beta = {:.4} ({}): no n0 below grid end", beta, label);
                    t.check(false, "tower n0 found");
                }
                Some(n0) => {
                    t.check(true, "tower n0 found");
                    let mut line = format!("  beta = {:.4} xi = {:.4} ({}): least n0 = {:>7}", beta, m.xi, label, n0);
                    for &mult in &[1.0f64, 2.0, 10.0] {
                        let nn = (n0 * mult).ceil();
                        match tower(&m, nn, kmax, sharp) {
                            Some((g, at, ca)) => {
                                line += &format!(" | n0={:>7}: sup_K Gamma_1 = {:.4e} (K={}), max C_A = {:.4}", nn, g, at, ca);
                            }
                            None => {
                                line += &format!(" | n0={:>7}: infinite factor", nn);
                            }
                        }
                    }
                    println!("{}", line);
                }
            }
        }
    }
    // the K -> infinity trend at one point
    let m = Model::new(0.1);
    println!("  trend at beta = 0.1, angle form, n0 = 5000: Gamma_1(K) for K = 1, 2, 4, 8, 16, 32, 64, 120");
    let mut line = String::from("   ");
    for &k in &[1u32, 2, 4, 8, 16, 32, 64, 120] {
        let two_k = 2f64.powi(k as i32);
        let n0 = 5000.0f64;
        let mut log_g = 0.0f64;
        for j in 1..=k {
            let n_prev = 2f64.powi(j as i32 - 1) * (n0 + 3.0) - 3.0;
            let n_j = 2.0 * n_prev + 3.0;
            let big_n = two_k * (n0 + 3.0) - 3.0 * 2f64.powi((k - j + 1) as i32);
            let (z, _) = m.level(big_n, false);
            log_g += ((n_j / (2.0 * n_prev)).powi(4)).ln() - (-z).ln_1p();
        }
        line += &format!(" K={}: {:.6}", k, log_g.exp());
    }
    println!("{}", line);
    println!("   limit (n0+3)^4/n0^4 = {:.6}", (5003.0f64 / 5000.0).powi(4));
}

// ---------------------------------------------------------------- part D

fn part_d(t: &mut Tally) {
    println!("D. control of YM-W2r: beta = 1/5, N = 100000, j = 60");
    let m = Model::new(0.2);
    let n = 100000.0f64;
    let j = 60u64;
    let c = c_xi(m.xi);
    let delta_bound = 8.0 * j as f64 / (n - 2.0 * j as f64 + 1.0 - c);
    let mut logsum = 0.0f64;
    for k in 0..2 * j {
        logsum += 4.0 * (-1.0 / m.gam(n - k as f64)).ln_1p();
    }
    let delta = -logsum.exp_m1();
    let eps = m.xi.powi(61) / (1.0 - m.xi);
    let rho_tri = eps + delta_bound.sqrt();
    let a = m.alpha(n);
    let factor = (m.r_over_n4(n) / (1.0 - a)).sqrt();
    println!(
        "  C_xi = {:.1}; delta (recursion) = {:.6e}, bound 480/98081 = {:.6e}; eps = {:.6e}; triangle rho <= {:.6}; alpha = {:.3e}; sqrt(R/((1-a)N^4)) = {:.6}; rho^2+eta <= {:.6}",
        c, delta, delta_bound, eps, rho_tri, a, factor, rho_tri * rho_tri + rho_tri * factor
    );
    t.check(delta <= delta_bound && delta_bound < 0.0049, "delta < 49/10000");
    t.check(eps < 0.017, "eps < 17/1000");
    t.check(rho_tri < 0.087, "rho < 87/1000");
    t.check(a < 9e-5 && factor < 8.4, "alpha, R");
    t.check(rho_tri * rho_tri + rho_tri * factor < 1.0, "rho^2 + eta < 1");
}

fn main() {
    let mut t = Tally { checks: 0, failures: 0 };
    part_a(&mut t);
    part_b(&mut t);
    part_d(&mut t);
    part_c(&mut t);
    println!("checks {} failures {}", t.checks, t.failures);
}
