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
//!
//! Seed mode (`kaufman seed`) fixes the row-transfer gap and evaluates
//! kappa = 2 ln Z(p, 2p) - ln Z(2p, 2p) after canceling the bulk prefactor
//! and the pieces of ln(2 cosh) and ln|2 sinh| that are linear in the gammas.
//! On both sides of K_c the gap equals |gamma_0| = 2 |K* - K|.

use std::f64::consts::{LN_2, PI};

fn main() {
    if std::env::args().skip(1).any(|arg| arg == "seed") {
        run_seed();
        return;
    }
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

// ---------------------------------------------------------------------------
// Seed mode.
//
// kappa = 2 ln Z(p, n) - ln Z(2p, n), n = 2p.
//
// ln Z(m, n) = -ln 2 + (m n / 2) ln(2 sinh 2K) + ln Σ(m)
// Σ(m) = C_odd + S_odd + C_even + S_even
//
// The bulk terms cancel because both tori have the same n:
//   2 * (p * n / 2) = 2p * n / 2.
// The -ln 2 terms leave -ln 2.
//
// Write each factor, with a = m |γ_k|,
//   ln(2 cosh(m γ/2)) = a/2 + ln(1 + e^{-a})
//   ln|2 sinh(m γ/2)| = a/2 + ln(1 - e^{-a})
// so a sector product is
//   ln|P| = (m/2) A_sector + B
//   B = ln( ∏(1+e^{-a}) + sgn ∏(1-e^{-a}) )
// Only γ_0 is negative, and only on the disordered side, so sgn_odd = +1 and
// sgn_even = -1 (disordered) or +1 (ordered).
//
// Odd and even sectors have different sums A_o, A_e. With Δ = A_o - A_e,
//   ln Σ(m) = (m/2) A_e + L(m)
//   L(m) = ln( exp((m/2) Δ + B_odd) + exp(B_even) )
// and
//   2 ln Σ(p) - ln Σ(2p) = 2 L(p) - L(2p),
// the (m/2) A_e pieces cancel because the second torus has twice the rows.
// With σ = (p/2) Δ this is evaluated as
//   σ >= 0:  2 B_odd(p) - B_odd(2p)
//            + 2 ln(1+exp(B_even(p)-B_odd(p)-σ))
//            - ln(1+exp(B_even(2p)-B_odd(2p)-2σ))
//   σ <  0:  2 B_even(p) - B_even(2p)
//            + 2 ln(1+exp(σ+B_odd(p)-B_even(p)))
//            - ln(1+exp(2σ+B_odd(2p)-B_even(2p)))
// so a large σ never appears outside an exponentially small correction.
//
// |γ(θ)| depends on the gap g = |γ_0| only:
//   cosh γ(θ) = 1 + 2 sinh^2(g/2) + 2 sin^2(θ/2)
//   γ(θ) = 2 asinh( sqrt(sinh^2(g/2) + sin^2(θ/2)) )
// with θ = π k / n. The sums A_o, A_e are accumulated in double-word
// arithmetic; κ uses g = z/p, which is the exact root of the gap equation.
// ---------------------------------------------------------------------------

#[derive(Clone, Copy)]
struct Dd {
    hi: f64,
    lo: f64,
}

impl Dd {
    fn from_f64(x: f64) -> Self {
        Self { hi: x, lo: 0.0 }
    }
    fn zero() -> Self {
        Self { hi: 0.0, lo: 0.0 }
    }
    fn one() -> Self {
        Self { hi: 1.0, lo: 0.0 }
    }
    fn to_f64(self) -> f64 {
        self.hi + self.lo
    }
    fn neg(self) -> Self {
        Self {
            hi: -self.hi,
            lo: -self.lo,
        }
    }
}

fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let s = a + b;
    let bb = s - a;
    let e = (a - (s - bb)) + (b - bb);
    (s, e)
}

fn split_f64(a: f64) -> (f64, f64) {
    // Dekker split. 2^27+1 separates a 53-bit significand into 26-bit halves.
    const C: f64 = 134217729.0;
    let t = C * a;
    let hi = t - (t - a);
    (hi, a - hi)
}

fn two_prod(a: f64, b: f64) -> (f64, f64) {
    let p = a * b;
    let (a_hi, a_lo) = split_f64(a);
    let (b_hi, b_lo) = split_f64(b);
    let e = ((a_hi * b_hi - p) + a_hi * b_lo + a_lo * b_hi) + a_lo * b_lo;
    (p, e)
}

fn dd_add(a: Dd, b: Dd) -> Dd {
    let (s1, s2) = two_sum(a.hi, b.hi);
    let (t1, t2) = two_sum(a.lo, b.lo);
    let s2 = s2 + t1;
    let (s1, s2) = two_sum(s1, s2);
    let s2 = s2 + t2;
    let (hi, lo) = two_sum(s1, s2);
    Dd { hi, lo }
}

fn dd_sub(a: Dd, b: Dd) -> Dd {
    dd_add(a, b.neg())
}

fn dd_mul(a: Dd, b: Dd) -> Dd {
    let (p, mut e) = two_prod(a.hi, b.hi);
    e = e + (a.hi * b.lo + a.lo * b.hi) + a.lo * b.lo;
    let (hi, lo) = two_sum(p, e);
    Dd { hi, lo }
}

fn dd_div(a: Dd, b: Dd) -> Dd {
    let q0 = a.hi / b.hi;
    let r0 = dd_sub(a, dd_mul(Dd::from_f64(q0), b));
    let q1 = r0.hi / b.hi;
    let r1 = dd_sub(r0, dd_mul(Dd::from_f64(q1), b));
    let q2 = r1.hi / b.hi;
    dd_add(dd_add(Dd::from_f64(q0), Dd::from_f64(q1)), Dd::from_f64(q2))
}

fn dd_sqrt(a: Dd) -> Dd {
    if a.hi == 0.0 {
        return Dd::zero();
    }
    let s0 = a.hi.sqrt();
    let s = Dd::from_f64(s0);
    // One Newton step doubles a correctly rounded sqrt to double-word precision.
    let sum = dd_add(s, dd_div(a, s));
    dd_mul(sum, Dd::from_f64(0.5))
}

fn dd_scale_pow2(a: Dd, n: i32) -> Dd {
    let s = 2.0_f64.powi(n);
    Dd {
        hi: a.hi * s,
        lo: a.lo * s,
    }
}

/// ln 2 = Σ_{k>=1} 2^{-k} / k.
fn dd_ln2() -> Dd {
    let mut sum = Dd::zero();
    let mut pow = Dd::from_f64(0.5);
    for k in 1..400 {
        sum = dd_add(sum, dd_div(pow, Dd::from_f64(k as f64)));
        pow = dd_mul(pow, Dd::from_f64(0.5));
        if pow.hi < 1e-36 {
            break;
        }
    }
    sum
}

fn dd_exp(a: Dd, ln2: Dd) -> Dd {
    let n = (a.hi / LN_2).round();
    let r = dd_sub(a, dd_mul(ln2, Dd::from_f64(n)));
    let mut term = Dd::one();
    let mut sum = Dd::one();
    for k in 1..80 {
        term = dd_div(dd_mul(term, r), Dd::from_f64(k as f64));
        sum = dd_add(sum, term);
        if term.hi.abs() <= 1e-32 * sum.hi.abs().max(1e-300) {
            break;
        }
    }
    dd_scale_pow2(sum, n as i32)
}

/// atanh y = Σ y^{2k+1} / (2k+1), |y| <= 1/3 in the calls below.
fn dd_atanh(y: Dd) -> Dd {
    let y2 = dd_mul(y, y);
    let mut term = y;
    let mut sum = y;
    for k in 1..80 {
        term = dd_mul(term, y2);
        let t = dd_div(term, Dd::from_f64((2 * k + 1) as f64));
        sum = dd_add(sum, t);
        if t.hi.abs() < 1e-32 * sum.hi.abs().max(1e-40) {
            break;
        }
    }
    sum
}

fn dd_atan(x: Dd) -> Dd {
    // Machin arguments are positive. Reduce a negative input by oddness.
    if x.hi < 0.0 {
        return dd_atan(x.neg()).neg();
    }
    let x2 = dd_mul(x, x);
    let mut term = x;
    let mut sum = x;
    let mut neg = true;
    for k in 1..100 {
        term = dd_mul(term, x2);
        let t = dd_div(term, Dd::from_f64((2 * k + 1) as f64));
        sum = if neg { dd_sub(sum, t) } else { dd_add(sum, t) };
        neg = !neg;
        if t.hi.abs() < 1e-32 * sum.hi.abs().max(1e-40) {
            break;
        }
    }
    sum
}

fn dd_ln(x: Dd, ln2: Dd) -> Dd {
    let bits = x.hi.to_bits();
    let exp = ((bits >> 52) & 0x7ff) as i32 - 1023;
    let man = f64::from_bits((bits & 0x000f_ffff_ffff_ffff) | (1023u64 << 52));
    let corr = dd_div(Dd::from_f64(x.lo), Dd::from_f64(x.hi));
    let m = dd_mul(Dd::from_f64(man), dd_add(Dd::one(), corr));
    // ln m = 2 atanh((m-1)/(m+1)), m near [1, 2).
    let y = dd_div(dd_sub(m, Dd::one()), dd_add(m, Dd::one()));
    dd_add(
        dd_mul(dd_atanh(y), Dd::from_f64(2.0)),
        dd_mul(Dd::from_f64(exp as f64), ln2),
    )
}

fn dd_asinh(x: Dd, ln2: Dd) -> Dd {
    let x2 = dd_mul(x, x);
    let s = dd_sqrt(dd_add(x2, Dd::one()));
    dd_ln(dd_add(x, s), ln2)
}

fn dd_sinh(x: Dd) -> Dd {
    let x2 = dd_mul(x, x);
    let mut term = x;
    let mut sum = x;
    for k in 1..40 {
        let den = ((2 * k) * (2 * k + 1)) as f64;
        term = dd_div(dd_mul(term, x2), Dd::from_f64(den));
        sum = dd_add(sum, term);
        if term.hi.abs() < 1e-32 * sum.hi.abs().max(1e-300) {
            break;
        }
    }
    sum
}

/// (sin a, cos a) for moderate |a|, by Taylor series.
fn dd_sincos_small(a: Dd) -> (Dd, Dd) {
    let a2 = dd_mul(a, a);
    let mut sin_term = a;
    let mut sin_sum = a;
    let mut cos_term = Dd::one();
    let mut cos_sum = Dd::one();
    for k in 1..40 {
        let sin_den = ((2 * k) * (2 * k + 1)) as f64;
        sin_term = dd_div(dd_mul(sin_term, a2), Dd::from_f64(sin_den)).neg();
        sin_sum = dd_add(sin_sum, sin_term);
        let cos_den = ((2 * k - 1) * (2 * k)) as f64;
        cos_term = dd_div(dd_mul(cos_term, a2), Dd::from_f64(cos_den)).neg();
        cos_sum = dd_add(cos_sum, cos_term);
    }
    (sin_sum, cos_sum)
}

/// π = 16 atan(1/5) - 4 atan(1/239).
fn dd_pi() -> Dd {
    let a = dd_atan(dd_div(Dd::one(), Dd::from_f64(5.0)));
    let b = dd_atan(dd_div(Dd::one(), Dd::from_f64(239.0)));
    dd_sub(
        dd_mul(a, Dd::from_f64(16.0)),
        dd_mul(b, Dd::from_f64(4.0)),
    )
}

fn dd_dist(a: Dd, target: f64) -> f64 {
    (a.hi - target) + a.lo
}

fn k_critical() -> f64 {
    0.5 * (1.0 + 2.0_f64.sqrt()).ln()
}

/// K* with tanh K* = exp(-2K).
fn k_star(k: f64) -> f64 {
    let u = (-2.0 * k).exp();
    0.5 * ((1.0 + u).ln() - (1.0 - u).ln())
}

fn gap_value(k: f64, ordered: bool) -> f64 {
    let d = k_star(k) - k;
    if ordered {
        -2.0 * d
    } else {
        2.0 * d
    }
}

fn gap_deriv(k: f64, ordered: bool) -> f64 {
    // dK*/dK = -1/sinh(2K).
    let dks = -1.0 / (2.0 * k).sinh();
    if ordered {
        2.0 * (1.0 - dks)
    } else {
        2.0 * (dks - 1.0)
    }
}

/// Closed form of the gap equation, used only as a check on the root finder.
/// Disordered: x(1+x)/(1-x) = e^t, x = e^{-2K}.
/// Ordered: (1-x)/(x(1+x)) = e^t.
fn k_closed_form(target: f64, ordered: bool) -> f64 {
    let e = target.exp();
    let disc = (1.0 + e) * (1.0 + e) + 4.0 * e;
    let root = disc.sqrt();
    let x = if ordered {
        (-(1.0 + e) + root) / (2.0 * e)
    } else {
        (-(1.0 + e) + root) / 2.0
    };
    -0.5 * x.ln()
}

/// Bisection to a 1-ulp bracket, then Newton. The returned K is whichever of
/// the two has the smaller |gap(K) - target|.
fn solve_k(target: f64, ordered: bool) -> f64 {
    let k_c = k_critical();
    let (mut lo, mut hi) = if ordered {
        (k_c, k_c + target)
    } else if k_c > target {
        (k_c - target, k_c)
    } else {
        (1e-6, k_c)
    };
    if !ordered && gap_value(lo, false) < target {
        lo = 1e-6;
    }
    let mut flo = gap_value(lo, ordered) - target;
    for _ in 0..80 {
        let mid = 0.5 * (lo + hi);
        if mid == lo || mid == hi {
            break;
        }
        let fm = gap_value(mid, ordered) - target;
        if fm == 0.0 {
            return mid;
        }
        if (fm > 0.0) == (flo > 0.0) {
            lo = mid;
            flo = fm;
        } else {
            hi = mid;
        }
    }
    let res = |k: f64| (gap_value(k, ordered) - target).abs();
    let mut best = if res(lo) <= res(hi) { lo } else { hi };
    let mut k = best;
    for _ in 0..8 {
        let g = gap_value(k, ordered);
        let step = (g - target) / gap_deriv(k, ordered);
        if !step.is_finite() || step == 0.0 {
            break;
        }
        let next = k - step;
        if next == k {
            break;
        }
        let on_side = if ordered {
            next > k_c
        } else {
            next > 0.0 && next < k_c
        };
        if !on_side {
            break;
        }
        k = next;
        if res(k) < res(best) {
            best = k;
        }
    }
    best
}

fn ln1p_exp(x: f64) -> f64 {
    // ln(1 + exp(x)), without overflow.
    if x > 0.0 {
        x + (-x).exp().ln_1p()
    } else {
        x.exp().ln_1p()
    }
}

/// ln( ∏(1+e^{-a}) + sgn ∏(1-e^{-a}) ), a = m |γ|.
fn bracket_log(gamma: &[f64], m: f64, sgn: f64) -> f64 {
    let mut bc = Kahan::new();
    let mut bs = Kahan::new();
    for &g in gamma {
        let a = m * g;
        if !(a > 0.0) {
            continue;
        }
        if a > 80.0 {
            continue;
        }
        let e = (-a).exp();
        bc.add(e.ln_1p());
        bs.add((-e).ln_1p());
    }
    let diff = bs.sum - bc.sum;
    if sgn > 0.0 {
        bc.sum + ln1p_exp(diff)
    } else {
        let r = diff.exp();
        bc.sum + (-r).ln_1p()
    }
}

/// Same bracket by a running product. Independent check of `bracket_log`.
fn bracket_log_product(gamma: &[f64], m: f64, sgn: f64) -> f64 {
    let mut pc = 1.0;
    let mut ps = 1.0;
    for &g in gamma {
        let a = m * g;
        let e = if a > 80.0 { 0.0 } else { (-a).exp() };
        pc *= 1.0 + e;
        ps *= 1.0 - e;
    }
    (pc + sgn * ps).ln()
}

fn two_l_minus_l(sigma: f64, lu_p: f64, lv_p: f64, lu_2: f64, lv_2: f64) -> f64 {
    if sigma >= 0.0 {
        let d1 = lv_p - lu_p - sigma;
        let d2 = lv_2 - lu_2 - 2.0 * sigma;
        2.0 * lu_p - lu_2 + 2.0 * ln1p_exp(d1) - ln1p_exp(d2)
    } else {
        let d1 = sigma + lu_p - lv_p;
        let d2 = 2.0 * sigma + lu_2 - lv_2;
        2.0 * lv_p - lv_2 + 2.0 * ln1p_exp(d1) - ln1p_exp(d2)
    }
}

struct Spectrum {
    g_even: Vec<f64>,
    g_odd: Vec<f64>,
    /// A_odd - A_even, in f64 after a double-word sum.
    delta: f64,
}

/// sin(π k / (2 n)) for k = 0 .. 2n, by recurrence from a Taylor step.
/// Also returns |sin(π/2) - 1| and |cos(π/2)| at step k = n, in double-word
/// residual, as a check that the recurrence has not drifted.
fn build_sin_half(n: usize, pi: Dd) -> (Vec<Dd>, f64) {
    let alpha = dd_div(pi, Dd::from_f64((2 * n) as f64));
    let (sin_a, cos_a) = dd_sincos_small(alpha);
    let mut s = Dd::zero();
    let mut c = Dd::one();
    let mut table = Vec::with_capacity(2 * n);
    let mut err = 0.0_f64;
    for k in 0..(2 * n) {
        if k == n {
            err = dd_dist(s, 1.0).abs().max((c.hi + c.lo).abs());
        }
        table.push(s);
        let ns = dd_add(dd_mul(s, cos_a), dd_mul(c, sin_a));
        let nc = dd_sub(dd_mul(c, cos_a), dd_mul(s, sin_a));
        s = ns;
        c = nc;
    }
    (table, err)
}

fn build_spectrum(gap: f64, sin_half: &[Dd], n: usize, ln2: Dd) -> Spectrum {
    let half = dd_mul(Dd::from_f64(gap), Dd::from_f64(0.5));
    let sh2 = {
        let sh = dd_sinh(half);
        dd_mul(sh, sh)
    };
    let mut g_even = Vec::with_capacity(n);
    let mut g_odd = Vec::with_capacity(n);
    let mut sum_e = Dd::zero();
    let mut sum_o = Dd::zero();
    for k in 0..(2 * n) {
        let gdd = if k == 0 {
            Dd::from_f64(gap)
        } else {
            let s2 = dd_mul(sin_half[k], sin_half[k]);
            let s = dd_sqrt(dd_add(sh2, s2));
            dd_mul(Dd::from_f64(2.0), dd_asinh(s, ln2))
        };
        if k % 2 == 0 {
            sum_e = dd_add(sum_e, gdd);
            g_even.push(gdd.to_f64());
        } else {
            sum_o = dd_add(sum_o, gdd);
            g_odd.push(gdd.to_f64());
        }
    }
    // k = 0 is the first even mode. Force the exact gap (z/p is dyadic here).
    g_even[0] = gap;
    let delta = dd_sub(sum_o, sum_e).to_f64();
    Spectrum {
        g_even,
        g_odd,
        delta,
    }
}

fn gamma_from_gap(gap: f64, theta: f64) -> f64 {
    let s = (0.5 * gap).sinh();
    let t = (0.5 * theta).sin();
    2.0 * (s * s + t * t).sqrt().asinh()
}

fn max_gamma_identity(gap: f64, n: usize, spec: &Spectrum) -> f64 {
    let mut max_d = 0.0_f64;
    for (r, &ge) in spec.g_even.iter().enumerate() {
        let theta = PI * (2 * r) as f64 / n as f64;
        max_d = max_d.max((gamma_from_gap(gap, theta) - ge).abs());
    }
    for (r, &go) in spec.g_odd.iter().enumerate() {
        let theta = PI * (2 * r + 1) as f64 / n as f64;
        max_d = max_d.max((gamma_from_gap(gap, theta) - go).abs());
    }
    max_d
}

struct SeedParts {
    sigma: f64,
    lu_p: f64,
    lv_p: f64,
    lu_2: f64,
    lv_2: f64,
}

fn seed_parts(spec: &Spectrum, p: usize, ordered: bool) -> SeedParts {
    let m1 = p as f64;
    let m2 = (2 * p) as f64;
    let sgn = if ordered { 1.0 } else { -1.0 };
    let lu_p = bracket_log(&spec.g_odd, m1, 1.0);
    let lv_p = bracket_log(&spec.g_even, m1, sgn);
    let lu_2 = bracket_log(&spec.g_odd, m2, 1.0);
    let lv_2 = bracket_log(&spec.g_even, m2, sgn);
    let sigma = 0.5 * m1 * spec.delta;
    SeedParts {
        sigma,
        lu_p,
        lv_p,
        lu_2,
        lv_2,
    }
}

fn kappa_from_parts(parts: &SeedParts) -> f64 {
    -LN_2
        + two_l_minus_l(
            parts.sigma,
            parts.lu_p,
            parts.lv_p,
            parts.lu_2,
            parts.lv_2,
        )
}

fn kappa_product(spec: &Spectrum, p: usize, ordered: bool) -> f64 {
    let m1 = p as f64;
    let m2 = (2 * p) as f64;
    let sgn = if ordered { 1.0 } else { -1.0 };
    let lu_p = bracket_log_product(&spec.g_odd, m1, 1.0);
    let lv_p = bracket_log_product(&spec.g_even, m1, sgn);
    let lu_2 = bracket_log_product(&spec.g_odd, m2, 1.0);
    let lv_2 = bracket_log_product(&spec.g_even, m2, sgn);
    let sigma = 0.5 * m1 * spec.delta;
    -LN_2 + two_l_minus_l(sigma, lu_p, lv_p, lu_2, lv_2)
}

fn kappa_direct(p: usize, k: f64) -> f64 {
    let z_rect = logz_kaufman(p, 2 * p, k);
    let z_sq = logz_kaufman(2 * p, 2 * p, k);
    2.0 * z_rect - z_sq
}

fn two_l_selftest() -> f64 {
    let mut worst = 0.0_f64;
    let cases = [
        (0.3_f64, 0.2_f64, -0.1_f64, 0.05_f64, -0.3_f64),
        (-0.5, 0.1, 0.4, -0.2, 0.3),
        (0.0, 0.2, -0.2, 0.2, -0.2),
        (2.0, -0.3, 0.7, -0.4, 0.1),
        (-2.0, 0.5, -0.6, 0.2, -0.8),
    ];
    for &(sigma, lu_p, lv_p, lu_2, lv_2) in &cases {
        let naive = 2.0 * ((sigma + lu_p).exp() + lv_p.exp()).ln()
            - ((2.0 * sigma + lu_2).exp() + lv_2.exp()).ln();
        let stable = two_l_minus_l(sigma, lu_p, lv_p, lu_2, lv_2);
        worst = worst.max((naive - stable).abs());
    }
    // Large |σ|: the sub-dominant sector is numerically zero.
    let big = two_l_minus_l(600.0, 0.2, -0.1, 0.05, -0.3);
    worst = worst.max((big - (2.0 * 0.2 - 0.05)).abs());
    let neg = two_l_minus_l(-600.0, 0.2, -0.1, 0.05, -0.3);
    worst = worst.max((neg - (2.0 * -0.1 - (-0.3))).abs());
    worst
}

fn dd_selftest(ln2: Dd) -> (f64, f64, f64, f64, f64) {
    let exp_ln = dd_dist(dd_exp(dd_ln(Dd::from_f64(1.7), ln2), ln2), 1.7).abs();
    let ln_exp = dd_dist(dd_ln(dd_exp(Dd::from_f64(0.3), ln2), ln2), 0.3).abs();
    let s2 = dd_sqrt(Dd::from_f64(2.0));
    let sqrt2 = dd_dist(dd_mul(s2, s2), 2.0).abs();
    let x = Dd::from_f64(0.2);
    let sinh_err = dd_dist(dd_asinh(dd_sinh(x), ln2), 0.2).abs();
    let (s, c) = dd_sincos_small(Dd::from_f64(0.1));
    let circle = dd_dist(dd_sub(dd_add(dd_mul(s, s), dd_mul(c, c)), Dd::one()), 0.0).abs();
    (exp_ln, ln_exp, sqrt2, sinh_err, circle)
}

fn run_seed() {
    let ln2 = dd_ln2();
    let pi = dd_pi();
    let (e_exp_ln, e_ln_exp, e_sqrt, e_sinh, e_circle) = dd_selftest(ln2);
    let e_two_l = two_l_selftest();
    let pi_tail = dd_dist(pi, PI);
    println!(
        "dd_selftest exp_ln {:.16e} ln_exp {:.16e} sqrt2 {:.16e} sinh {:.16e} sincos {:.16e} two_l {:.16e}",
        e_exp_ln, e_ln_exp, e_sqrt, e_sinh, e_circle, e_two_l
    );
    println!("dd_pi_minus_f64 {:.16e}", pi_tail);

    let k_c = k_critical();
    let gap_id_lo = (gap_value(0.3, false) - gamma0_signed(0.3).abs()).abs();
    let gap_id_hi = (gap_value(0.6, true) - gamma0_signed(0.6).abs()).abs();
    println!(
        "gap_equals_abs_gamma0 k03 {:.16e} k06 {:.16e}",
        gap_id_lo, gap_id_hi
    );
    let t03 = gap_value(0.3, false);
    let t06 = gap_value(0.6, true);
    let rt_lo = (solve_k(t03, false) - 0.3).abs();
    let rt_hi = (solve_k(t06, true) - 0.6).abs();
    let cl_lo = (k_closed_form(t03, false) - 0.3).abs();
    let cl_hi = (k_closed_form(t06, true) - 0.6).abs();
    let cl0 = (k_closed_form(0.0, false) - k_c).abs();
    println!(
        "root_roundtrip disordered {:.16e} ordered {:.16e} closed_disordered {:.16e} closed_ordered {:.16e} closed_at_0 {:.16e}",
        rt_lo, rt_hi, cl_lo, cl_hi, cl0
    );

    println!(
        "cancellation kappa = -ln(2) + (2*L(p) - L(2*p)), n = 2*p on both tori"
    );
    println!(
        "cancellation L(m) = ln( exp((m/2)*Delta + B_odd(m)) + exp(B_even(m)) ), Delta = sum_odd |gamma| - sum_even |gamma|"
    );
    println!(
        "cancellation B = ln( prod (1+exp(-m*|gamma|)) + sgn * prod (1-exp(-m*|gamma|)) ), sgn_even = -1 if K < K_c and +1 if K > K_c"
    );
    println!(
        "cancellation bulk (m*n/2)*ln(2*sinh(2*K)) drops because 2*(p*n/2) = (2*p*n/2); (m/2)*sum|gamma| drops inside 2*L(p)-L(2*p)"
    );

    let ps: [usize; 5] = [16, 64, 256, 1024, 4096];
    let mut tables: Vec<Vec<Dd>> = Vec::new();
    let mut max_circle = 0.0_f64;
    for &p in &ps {
        let n = 2 * p;
        let (table, err) = build_sin_half(n, pi);
        max_circle = max_circle.max(err);
        tables.push(table);
    }
    println!("angle_check max_abs_sin_pi_over_2_err {:.16e}", max_circle);

    let mut max_cancel = 0.0_f64;
    let mut max_cancel_p16 = 0.0_f64;
    let mut max_cancel_p64 = 0.0_f64;
    let mut worst_side = "disordered";
    let mut worst_z = 0usize;
    let mut worst_p = 0usize;
    let mut worst_direct = 0.0_f64;
    let mut worst_cancelled = 0.0_f64;
    let mut max_root_res = 0.0_f64;
    let mut max_closed = 0.0_f64;
    let mut max_ident = 0.0_f64;
    let mut max_prod = 0.0_f64;
    let mut max_pert = 0.0_f64;
    let mut max_sigma = 0.0_f64;
    let mut n_seed = 0usize;
    let mut any_bad = false;

    for &ordered in &[false, true] {
        let side = if ordered { "ordered" } else { "disordered" };
        for z in 1usize..=12 {
            for (ip, &p) in ps.iter().enumerate() {
                let gap = (z as f64) / (p as f64);
                let n = 2 * p;
                let spec = build_spectrum(gap, &tables[ip], n, ln2);
                let k = solve_k(gap, ordered);
                let parts = seed_parts(&spec, p, ordered);
                let kappa = kappa_from_parts(&parts);
                println!(
                    "seed {} z {} p {} K {:.16e} kappa {:.16e}",
                    side, z, p, k, kappa
                );
                n_seed += 1;
                if !k.is_finite() || !kappa.is_finite() {
                    any_bad = true;
                    println!("nonfinite side {} z {} p {}", side, z, p);
                }
                let on_side = if ordered { k > k_c } else { k < k_c && k > 0.0 };
                if !on_side {
                    any_bad = true;
                    println!(
                        "wrong_side {} z {} p {} K {:.16e} K_c {:.16e}",
                        side, z, p, k, k_c
                    );
                }
                let res = (gap_value(k, ordered) - gap).abs();
                max_root_res = max_root_res.max(res);
                let closed_diff = (k - k_closed_form(gap, ordered)).abs();
                max_closed = max_closed.max(closed_diff);
                max_ident = max_ident.max(max_gamma_identity(gap, n, &spec));
                let prod = kappa_product(&spec, p, ordered);
                if prod.is_finite() {
                    max_prod = max_prod.max((prod - kappa).abs());
                } else {
                    any_bad = true;
                    println!("product_nonfinite side {} z {} p {}", side, z, p);
                }
                max_sigma = max_sigma.max(parts.sigma.abs());
                let mut pert = parts.clone_parts(1e-12);
                // sigma perturbation: rebuild by hand
                pert.sigma = parts.sigma + 1e-12;
                let kappa_pert = kappa_from_parts(&pert);
                if kappa_pert.is_finite() {
                    max_pert = max_pert.max((kappa_pert - kappa).abs());
                }
                if p <= 64 {
                    let direct = kappa_direct(p, k);
                    let diff = (direct - kappa).abs();
                    if !diff.is_finite() || diff > max_cancel {
                        max_cancel = if diff.is_finite() { diff } else { f64::INFINITY };
                        worst_side = side;
                        worst_z = z;
                        worst_p = p;
                        worst_direct = direct;
                        worst_cancelled = kappa;
                    }
                    if p == 16 {
                        max_cancel_p16 = max_cancel_p16.max(diff);
                    }
                    if p == 64 {
                        max_cancel_p64 = max_cancel_p64.max(diff);
                    }
                    if !diff.is_finite() {
                        any_bad = true;
                    }
                }
            }
        }
    }

    println!("n_seed {}", n_seed);
    println!("cancel_check max_abs_diff {:.16e}", max_cancel);
    println!("cancel_check max_abs_diff_p16 {:.16e}", max_cancel_p16);
    println!("cancel_check max_abs_diff_p64 {:.16e}", max_cancel_p64);
    println!(
        "cancel_check worst {} z {} p {} direct {:.16e} cancelled {:.16e} diff {:.16e}",
        worst_side, worst_z, worst_p, worst_direct, worst_cancelled, max_cancel
    );
    println!("root_check max_abs_residual {:.16e}", max_root_res);
    println!("root_check max_abs_closed_diff {:.16e}", max_closed);
    println!("gamma_identity_check max_abs_diff {:.16e}", max_ident);
    println!("bracket_product_check max_abs_kappa_diff {:.16e}", max_prod);
    println!("sigma_perturb_1e-12 max_abs_dkappa {:.16e}", max_pert);
    println!("sigma_abs_max {:.16e}", max_sigma);

    if max_cancel_p16 > 1e-8 || max_root_res > 1e-10 || max_circle > 1e-12 || e_two_l > 1e-12
    {
        any_bad = true;
    }
    if any_bad {
        println!("seed_status FAIL");
        let _ = std::io::Write::flush(&mut std::io::stdout());
        std::process::exit(1);
    }
    println!("seed_status ok");
    let _ = std::io::Write::flush(&mut std::io::stdout());
}

impl SeedParts {
    fn clone_parts(&self, _unused: f64) -> SeedParts {
        SeedParts {
            sigma: self.sigma,
            lu_p: self.lu_p,
            lv_p: self.lv_p,
            lu_2: self.lu_2,
            lv_2: self.lv_2,
        }
    }
}
