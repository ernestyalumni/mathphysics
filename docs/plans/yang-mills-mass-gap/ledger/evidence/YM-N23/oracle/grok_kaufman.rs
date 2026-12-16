//! Exact partition function of the isotropic 2D nearest-neighbor Ising model
//! on an m by n torus, by Kaufman's finite-size formula.
//!
//! Weight of a configuration: exp(K * sum_{nearest neighbors} s_i s_j), s_i = ±1.
//! The sum runs over one horizontal and one vertical neighbor per site, with
//! periodic boundaries. On a circle of length 2 that counts two edges between
//! the same pair (the transfer-matrix multigraph).
//!
//! Kaufman's formula (Phys. Rev. 76, 1232 (1949)), in the arrangement of
//! Beale, Phys. Rev. Lett. 76, 78 (1996):
//!
//!   cosh(gamma_k) = cosh(2K) coth(2K) - cos(pi k / n)
//!   gamma_k = arcosh(...) >= 0 for k != 0
//!   gamma_0 = -arcosh(cosh(2K) coth(2K) - 1)  if sinh(2K) < 1  (K < K_c)
//!           =  0                               if sinh(2K) = 1  (K = K_c)
//!           = +arcosh(cosh(2K) coth(2K) - 1)  if sinh(2K) > 1  (K > K_c)
//!   K_c = (1/2) ln(1 + sqrt(2))
//!   tanh(K*) = exp(-2K), so cosh(2K*) = coth(2K).
//!
//!   C_odd  = prod_{r=0}^{n-1} 2 cosh(m * gamma_{2r+1} / 2)
//!   S_odd  = prod_{r=0}^{n-1} 2 sinh(m * gamma_{2r+1} / 2)
//!   C_even = prod_{r=0}^{n-1} 2 cosh(m * gamma_{2r}   / 2)
//!   S_even = prod_{r=0}^{n-1} 2 sinh(m * gamma_{2r}   / 2)
//!
//!   Z = (1/2) * (2 sinh(2K))^{m n / 2} * (C_odd + S_odd + C_even + S_even)
//!
//! S_even is negative when gamma_0 is negative, and zero when gamma_0 is zero.
//! The four terms are combined with a signed log-sum-exp. m is the number of
//! rows (time, the transfer-matrix power); n is the number of columns (space,
//! the mode index).
//!
//! Infinite-volume free energy per site, lim (1/N) ln Z, Onsager:
//!   f = (1/2) ln(2 sinh(2K)) + (1/(2 pi)) \int_0^{pi} gamma(theta) d theta
//!   cosh gamma(theta) = cosh(2K) coth(2K) - cos(theta), gamma(theta) >= 0.
//! The integral is Gauss–Legendre quadrature of order 160 on [0, pi].

use std::f64::consts::{LN_2, PI};

fn main() {
    let k_brute: [f64; 5] = [0.1, 0.3, 0.44068679350977147, 0.6, 1.0];
    let mut max_diff = 0.0_f64;
    let mut worst_m = 0usize;
    let mut worst_n = 0usize;
    let mut worst_k = 0.0_f64;
    let mut worst_brute = 0.0_f64;
    let mut worst_kauf = 0.0_f64;
    let mut n_comp = 0usize;
    let mut any_nonfinite = false;

    for &k in &k_brute {
        for m in 2usize..=10 {
            for n in 2usize..=10 {
                if m * n > 20 {
                    continue;
                }
                let brute = logz_brute(m, n, k);
                let kauf = logz_kaufman(m, n, k);
                let d = (brute - kauf).abs();
                n_comp += 1;
                if !d.is_finite() {
                    any_nonfinite = true;
                    println!(
                        "nonfinite m {} n {} K {:.16e} brute {:.16e} kaufman {:.16e}",
                        m, n, k, brute, kauf
                    );
                } else if d > 1e-8 {
                    println!(
                        "large_diff m {} n {} K {:.16e} brute {:.16e} kaufman {:.16e} diff {:.16e}",
                        m, n, k, brute, kauf, d
                    );
                }
                if !d.is_finite() || d > max_diff {
                    max_diff = if d.is_finite() { d } else { f64::INFINITY };
                    worst_m = m;
                    worst_n = n;
                    worst_k = k;
                    worst_brute = brute;
                    worst_kauf = kauf;
                }
            }
        }
    }

    // p = 1 in the kappa scan is a 1 x 2 torus. Check every m = 1, n >= 2, mn <= 20
    // as well, and fail if that disagrees. Those rows are not part of max_abs_diff.
    let mut max_diff_m1 = 0.0_f64;
    for &k in &k_brute {
        for n in 2usize..=20 {
            let brute = logz_brute(1, n, k);
            let kauf = logz_kaufman(1, n, k);
            let d = (brute - kauf).abs();
            if !d.is_finite() || d > max_diff_m1 {
                max_diff_m1 = if d.is_finite() { d } else { f64::INFINITY };
            }
            if !d.is_finite() || d > 1e-8 {
                println!(
                    "large_diff_m1 n {} K {:.16e} brute {:.16e} kaufman {:.16e} diff {:.16e}",
                    n, k, brute, kauf, d
                );
            }
        }
    }

    println!("n_comparisons {}", n_comp);
    println!("max_abs_diff {:.16e}", max_diff);
    println!(
        "worst m {} n {} K {:.16e} brute {:.16e} kaufman {:.16e}",
        worst_m, worst_n, worst_k, worst_brute, worst_kauf
    );
    println!("max_abs_diff_m1 {:.16e}", max_diff_m1);

    if any_nonfinite || !max_diff.is_finite() || max_diff >= 1e-10 || !max_diff_m1.is_finite() || max_diff_m1 >= 1e-10
    {
        println!("FAIL");
        std::process::exit(1);
    }
    println!("PASS");

    println!(
        "formula Z = (1/2)*(2*sinh(2K))^(m*n/2)*(C_odd + S_odd + C_even + S_even)"
    );
    println!(
        "formula C_odd = prod_r 2*cosh(m*gamma_(2r+1)/2), S_odd = prod_r 2*sinh(m*gamma_(2r+1)/2), r=0..n-1"
    );
    println!(
        "formula C_even = prod_r 2*cosh(m*gamma_(2r)/2), S_even = prod_r 2*sinh(m*gamma_(2r)/2), r=0..n-1"
    );
    println!(
        "formula cosh(gamma_k) = cosh(2K)*coth(2K) - cos(pi*k/n)"
    );
    println!(
        "formula gamma_0 = sign * arcosh(cosh(2K)*coth(2K)-1), sign = -1 if sinh(2K)<1, +1 if sinh(2K)>1, and gamma_0 = 0 if sinh(2K)=1"
    );
    let k_c = 0.5 * (1.0 + 2.0_f64.sqrt()).ln();
    println!("K_c {:.16e}", k_c);

    let k_scan: [f64; 3] = [0.3, 0.44068679350977147, 0.6];

    for &k in &k_scan {
        println!("gamma0 {:.16e} {:.16e}", k, gamma0_signed(k));
        let mut l = 2usize;
        while l <= 256 {
            let lz = logz_kaufman(l, l, k);
            println!("fsq {:.16e} {} {:.16e}", k, l, lz);
            l *= 2;
        }
        let mut p = 1usize;
        while p <= 128 {
            let z_p = logz_kaufman(p, 2 * p, k);
            let z_sq = logz_kaufman(2 * p, 2 * p, k);
            let kappa = 2.0 * z_p - z_sq;
            println!(
                "kappa {:.16e} {} {:.16e} {:.16e} {:.16e}",
                k, p, z_p, z_sq, kappa
            );
            p *= 2;
        }
    }

    // Quadrature nodes. Order 96 and 160: the difference is the convergence check.
    let nodes96 = gauss_legendre(96);
    let nodes160 = gauss_legendre(160);
    println!(
        "quadrature Gauss-Legendre order 160, mapped from [-1,1] onto [0, pi], of Onsager f = (1/2)*ln(2*sinh(2K)) + (1/(2*pi))*int_0^pi gamma(theta) d theta, with cosh(gamma(theta)) = cosh(2K)*coth(2K) - cos(theta) and gamma(theta) >= 0. Cross-checked against the equivalent integrand ln(2*cosh(2K)) + (1/(2*pi))*int_0^pi ln((1+sqrt(1-kappa^2*sin(phi)^2))/2) d phi, kappa = 2*sinh(2K)/cosh(2K)^2."
    );
    println!(
        "quad_nodes order96 {} order160 {} weight_sum96 {:.16e} weight_sum160 {:.16e}",
        nodes96.len(),
        nodes160.len(),
        weight_sum(&nodes96),
        weight_sum(&nodes160)
    );
    let sin96 = integrate_sin(&nodes96);
    let sin160 = integrate_sin(&nodes160);
    println!(
        "quad_sin_integral order96 {:.16e} order160 {:.16e} exact 2",
        sin96, sin160
    );

    let g_cat = catalan();
    let f_critical_closed = 0.5 * LN_2 + 2.0 * g_cat / PI;
    println!("catalan {:.16e}", g_cat);
    println!(
        "f_critical_closed {:.16e} definition (1/2)*ln(2) + 2*G/pi",
        f_critical_closed
    );

    for &k in &k_scan {
        let f160 = onsager_gamma(k, &nodes160);
        let f96 = onsager_gamma(k, &nodes96);
        let f_kappa = onsager_kappa(k, &nodes160);
        println!("f_inf {:.16e} {:.16e}", k, f160);
        println!(
            "f_crosscheck {:.16e} {:.16e} {:.16e} {:.16e} {:.16e}",
            k,
            f160,
            f96,
            (f160 - f96).abs(),
            (f160 - f_kappa).abs()
        );
        println!(
            "f_vs_critical_closed {:.16e} {:.16e} {:.16e}",
            k,
            f160,
            (f160 - f_critical_closed).abs()
        );
        let k_star = 0.5 * (1.0 / (2.0 * k).sinh()).asinh();
        let f_star = onsager_gamma(k_star, &nodes160);
        let residual = f160 - f_star - (2.0 * k).sinh().ln();
        println!(
            "duality {:.16e} {:.16e} {:.16e} {:.16e} {:.16e}",
            k, k_star, f160, f_star, residual
        );
        let mut l = 2usize;
        while l <= 256 {
            let lz = logz_kaufman(l, l, k);
            let per = lz / ((l * l) as f64);
            println!(
                "approach {:.16e} {} {:.16e} {:.16e} {:.16e}",
                k,
                l,
                per,
                f160,
                (per - f160).abs()
            );
            l *= 2;
        }
    }
}

fn gamma0_signed(k: f64) -> f64 {
    let s = (2.0 * k).sinh();
    let c = (2.0 * k).cosh();
    let y = (c * c) / s - 1.0;
    let g = arcosh(y);
    if s < 1.0 {
        -g
    } else if s > 1.0 {
        g
    } else {
        0.0
    }
}

fn arcosh(y: f64) -> f64 {
    if y <= 1.0 {
        return 0.0;
    }
    // ln(y + sqrt(y^2 - 1)) = ln(y + sqrt((y-1)*(y+1))), stable near y = 1.
    let ym1 = y - 1.0;
    (y + (ym1 * (y + 1.0)).sqrt()).ln()
}

fn log_two_cosh(x: f64) -> f64 {
    let a = x.abs();
    if a > 32.0 {
        // ln(2 cosh a) = a + ln(1 + exp(-2a))
        a + (-2.0 * a).exp().ln_1p()
    } else {
        (2.0 * a.cosh()).ln()
    }
}

fn log_abs_two_sinh(x: f64) -> f64 {
    let a = x.abs();
    if a == 0.0 {
        return f64::NEG_INFINITY;
    }
    if a > 32.0 {
        // ln|2 sinh a| = a + ln(1 - exp(-2a))
        a + (-(-2.0 * a).exp()).ln_1p()
    } else {
        (2.0 * a.sinh()).ln()
    }
}

struct Kahan {
    sum: f64,
    c: f64,
}

impl Kahan {
    fn new() -> Self {
        Self { sum: 0.0, c: 0.0 }
    }
    fn add(&mut self, x: f64) {
        let y = x - self.c;
        let t = self.sum + y;
        self.c = (t - self.sum) - y;
        self.sum = t;
    }
}

/// (log |cosh product|, log |sinh product|, sign of the sinh product).
/// sign is 0 when the sinh product is exactly zero.
fn sector(m: usize, n: usize, k_coup: f64, big_c: f64, odd: bool) -> (f64, f64, f64) {
    let mut log_c = Kahan::new();
    let mut log_s = Kahan::new();
    let mut sign = 1.0_f64;
    let mut sinh_zero = false;
    let sinh_2k = (2.0 * k_coup).sinh();
    for r in 0..n {
        let k_idx = if odd { 2 * r + 1 } else { 2 * r };
        let theta = PI * (k_idx as f64) / (n as f64);
        let y = big_c - theta.cos();
        let mut gamma = arcosh(y);
        // Only gamma_0 changes sign across K_c. cosh is even, so the cosh
        // product uses |gamma_0|. The sinh product picks up sign(gamma_0).
        if k_idx == 0 && sinh_2k < 1.0 {
            gamma = -gamma;
        }
        let x = 0.5 * (m as f64) * gamma;
        log_c.add(log_two_cosh(x));
        if x == 0.0 {
            sinh_zero = true;
        } else {
            if x < 0.0 {
                sign = -sign;
            }
            log_s.add(log_abs_two_sinh(x));
        }
    }
    if sinh_zero {
        (log_c.sum, f64::NEG_INFINITY, 0.0)
    } else {
        (log_c.sum, log_s.sum, sign)
    }
}

fn log_sum_exp_signed(terms: &[(f64, f64)]) -> f64 {
    let mut max_log = f64::NEG_INFINITY;
    for &(l, sgn) in terms {
        if sgn != 0.0 && l.is_finite() && l > max_log {
            max_log = l;
        }
    }
    if !max_log.is_finite() {
        return f64::NAN;
    }
    let mut acc = 0.0_f64;
    for &(l, sgn) in terms {
        if sgn > 0.0 && l.is_finite() {
            acc += (l - max_log).exp();
        }
    }
    for &(l, sgn) in terms {
        if sgn < 0.0 && l.is_finite() {
            acc += (l - max_log).exp() * sgn;
        }
    }
    if acc <= 0.0 {
        return f64::NAN;
    }
    max_log + acc.ln()
}

fn logz_kaufman(m: usize, n: usize, k: f64) -> f64 {
    let two = 2.0 * k;
    let s = two.sinh();
    let c = two.cosh();
    let big_c = (c * c) / s;
    let (lc_o, ls_o, sgn_o) = sector(m, n, k, big_c, true);
    let (lc_e, ls_e, sgn_e) = sector(m, n, k, big_c, false);
    let sum_log = log_sum_exp_signed(&[
        (lc_o, 1.0),
        (ls_o, sgn_o),
        (lc_e, 1.0),
        (ls_e, sgn_e),
    ]);
    let nsite = (m as f64) * (n as f64);
    -LN_2 + 0.5 * nsite * (2.0 * s).ln() + sum_log
}

fn spin_of(conf: u64, idx: usize) -> i32 {
    if ((conf >> idx) & 1) == 1 {
        -1
    } else {
        1
    }
}

/// Brute-force ln Z. Sites are enumerated by bits of `conf` (bit 1 means spin -1).
fn logz_brute(m: usize, n: usize, k: f64) -> f64 {
    let n_sites = m * n;
    let n_conf: u64 = 1u64 << n_sites;
    let mut sum = 0.0_f64;
    let mut comp = 0.0_f64;
    for conf in 0..n_conf {
        let mut bond: i32 = 0;
        for i in 0..m {
            let i_next = if i + 1 == m { 0 } else { i + 1 };
            for j in 0..n {
                let j_next = if j + 1 == n { 0 } else { j + 1 };
                let s = spin_of(conf, i * n + j);
                let s_right = spin_of(conf, i * n + j_next);
                let s_down = spin_of(conf, i_next * n + j);
                bond += s * s_right + s * s_down;
            }
        }
        let w = (k * (bond as f64)).exp();
        let y = w - comp;
        let t = sum + y;
        comp = (t - sum) - y;
        sum = t;
    }
    sum.ln()
}

/// (P_{n-1}(x), P_n(x)).
fn legendre_pair(n: usize, x: f64) -> (f64, f64) {
    if n == 1 {
        return (1.0, x);
    }
    let mut p_nm1 = 1.0; // P_0
    let mut p_n = x; // P_1
    for ell in 1..n {
        let p_next =
            ((2 * ell + 1) as f64 * x * p_n - ell as f64 * p_nm1) / (ell as f64 + 1.0);
        p_nm1 = p_n;
        p_n = p_next;
    }
    (p_nm1, p_n)
}

fn gauss_legendre(n: usize) -> Vec<(f64, f64)> {
    let mut nodes = Vec::with_capacity(n);
    let half = n / 2;
    for i in 0..half {
        let mut x = (PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos();
        for _ in 0..80 {
            let (p_nm1, p_n) = legendre_pair(n, x);
            let den = 1.0 - x * x;
            let dp = (n as f64) * (p_nm1 - x * p_n) / den;
            let dx = p_n / dp;
            x -= dx;
            if dx.abs() < 1e-15 {
                break;
            }
        }
        let (p_nm1, p_n) = legendre_pair(n, x);
        let den = 1.0 - x * x;
        let dp = (n as f64) * (p_nm1 - x * p_n) / den;
        let w = 2.0 / (den * dp * dp);
        nodes.push((x, w));
        nodes.push((-x, w));
    }
    nodes
}

fn weight_sum(nodes: &[(f64, f64)]) -> f64 {
    let mut s = 0.0;
    for &(_, w) in nodes {
        s += w;
    }
    s
}

/// ∫_0^π sin(theta) d theta, which equals 2. Checks the affine map.
fn integrate_sin(nodes: &[(f64, f64)]) -> f64 {
    let mut acc = 0.0;
    for &(x, w) in nodes {
        let theta = 0.5 * PI * (x + 1.0);
        acc += w * theta.sin();
    }
    acc * 0.5 * PI
}

fn onsager_gamma(k: f64, nodes: &[(f64, f64)]) -> f64 {
    let two = 2.0 * k;
    let s = two.sinh();
    let c = two.cosh();
    let big_c = (c * c) / s;
    let mut acc = 0.0;
    for &(x, w) in nodes {
        let theta = 0.5 * PI * (x + 1.0);
        let gamma = arcosh(big_c - theta.cos());
        acc += w * gamma;
    }
    // (1/(2 pi)) * ∫ = (1/(2 pi)) * (pi/2) * Σ w gamma = Σ w gamma / 4
    0.5 * (2.0 * s).ln() + acc / 4.0
}

fn onsager_kappa(k: f64, nodes: &[(f64, f64)]) -> f64 {
    let two = 2.0 * k;
    let s = two.sinh();
    let c = two.cosh();
    let kappa = 2.0 * s / (c * c);
    let mut acc = 0.0;
    for &(x, w) in nodes {
        let phi = 0.5 * PI * (x + 1.0);
        let s2 = phi.sin() * phi.sin();
        let inside = (1.0 - kappa * kappa * s2).max(0.0);
        let val = ((1.0 + inside.sqrt()) * 0.5).ln();
        acc += w * val;
    }
    (2.0 * c).ln() + acc / 4.0
}

/// Catalan's constant G = sum_{m>=0} [1/(4m+1)^2 - 1/(4m+3)^2].
fn catalan() -> f64 {
    let m_max = 5_000_000i64;
    let mut sum = 0.0;
    let mut c = 0.0;
    for m in 0..m_max {
        let mf = m as f64;
        let a = 4.0 * mf + 1.0;
        let b = 4.0 * mf + 3.0;
        let term = 1.0 / (a * a) - 1.0 / (b * b);
        let y = term - c;
        let t = sum + y;
        c = (t - sum) - y;
        sum = t;
    }
    let m = m_max as f64;
    // term(m) ~ 1/(16 m^3); Σ_{m>=M} term ≈ ∫_M^∞ dm/(16 m^3) = 1/(32 M^2).
    sum + 1.0 / (32.0 * m * m)
}
