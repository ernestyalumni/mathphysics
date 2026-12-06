//! Soluble control for YM-R69: two-dimensional U(1) Wilson theory on square tori, exact.
//!
//! On an l x l torus the V = l^2 plaquette angles have the joint law proportional to
//! prod_P exp(beta cos th_P) on the subgroup sum_P th_P = 0 (mod 2 pi): the plaquette map is a
//! surjective homomorphism of compact abelian groups onto that subgroup, so it pushes Haar
//! measure to Haar measure. Writing the subgroup's Haar measure as sum_k exp(i k sum th),
//! for distinct plaquettes P in S and per-plaquette functions h_P,
//!
//!   E[prod_{P in S} h_P(th_P)] = sum_k prod_{P in S} hhat_P(k) I_k^(V-|S|) / sum_k I_k^V,
//!   hhat(k) = (1/2 pi) int h(th) exp(beta cos th) exp(i k th) dth.
//!
//! All transforms are carried in units of I_0(beta). Two independent methods are used for the
//! transforms (a cancellation-free backward recurrence and a trapezoid quadrature), and the
//! character formula itself is checked against a direct five-dimensional quadrature over the
//! gauge-fixed links of the 2 x 2 torus.
//!
//! Insertion of the control: O(x) = u(th_P(x)) / a^2 with u = 1 - cos th (Wilson energy of one
//! plaquette, n + 1 = 1 for U(1)). The separated two-point word with tests f, g has row
//! (int f)(int g) * gamma, gamma = lim_N a^-4 E[u_1 u_2] (distinct plaquettes).

use std::f64::consts::PI;

/// Bessel data at one coupling: d[j] = 1 - I_j/I_{j-1} (j >= 1), log_rho[j] = log(I_j/I_0).
struct Bessel {
    beta: f64,
    d: Vec<f64>,
    log_rho: Vec<f64>,
}

impl Bessel {
    fn new(beta: f64, kmax: usize) -> Self {
        // Backward recurrence for q_j = I_j/I_{j-1}: q_j = 1/(2j/beta + q_{j+1}); in terms of
        // d_j = 1 - q_j: d_j = (x - d_{j+1})/(1 + x - d_{j+1}), x = 2j/beta. Start q_{m+1} = 0.
        let m = kmax + 80 + (40.0 * beta.sqrt()).ceil() as usize;
        let mut d = vec![0.0; m + 2];
        d[m + 1] = 1.0;
        for j in (1..=m).rev() {
            let x = 2.0 * j as f64 / beta;
            d[j] = (x - d[j + 1]) / (1.0 + x - d[j + 1]);
        }
        let mut log_rho = vec![0.0; m + 1];
        for j in 1..=m {
            log_rho[j] = log_rho[j - 1] + (-d[j]).ln_1p();
        }
        Bessel { beta, d, log_rho }
    }
    fn lr(&self, k: i64) -> f64 {
        self.log_rho[k.unsigned_abs() as usize]
    }
    fn rho(&self, k: i64) -> f64 {
        self.lr(k).exp()
    }
    /// Transform of u = 1 - cos th, without cancellation:
    /// k = 0: 1 - rho_1 = d_1; k != 0: rho_k (d_{k+1} - d_k/(1 - d_k))/2.
    fn u_hat(&self, k: i64) -> f64 {
        let a = k.unsigned_abs() as usize;
        if a == 0 {
            self.d[1]
        } else {
            self.rho(k) * 0.5 * (self.d[a + 1] - self.d[a] / (1.0 - self.d[a]))
        }
    }
    /// Transform of u = 1 - cos th by the plain second difference (for cross-checks).
    fn u_hat_plain(&self, k: i64) -> f64 {
        self.rho(k) - 0.5 * (self.rho(k - 1) + self.rho(k + 1))
    }
    /// Transform of u^2 = (1 - cos th)^2: a fourth difference / 4 (moderate beta only).
    fn u2_hat_plain(&self, k: i64) -> f64 {
        (self.rho(k - 2) - 4.0 * self.rho(k - 1) + 6.0 * self.rho(k) - 4.0 * self.rho(k + 1)
            + self.rho(k + 2))
            / 4.0
    }
}

/// Transform of h in units of I_0 by the trapezoid rule on [0, 2 pi) (second, independent method).
fn quad_hat(beta: f64, k: i64, h: &dyn Fn(f64) -> f64) -> f64 {
    let m = 64 + 16 * (beta.sqrt().ceil() as usize);
    let mut num = 0.0;
    let mut den = 0.0;
    for i in 0..m {
        let th = 2.0 * PI * (i as f64) / (m as f64);
        // exp(beta (cos th - 1)) = exp(-2 beta sin^2(th/2)), accurate near th = 0
        let s = (0.5 * th).sin();
        let w = (-2.0 * beta * s * s).exp();
        num += h(th) * w * ((k as f64) * th).cos();
        den += w;
    }
    num / den
}

fn u_of(th: f64) -> f64 {
    let s = (0.5 * th).sin();
    2.0 * s * s
}

/// E[prod_{P in S} h_P] for |S| = hats.len() distinct plaquettes on a torus with v plaquettes.
fn expect(b: &Bessel, v: f64, hats: &[&dyn Fn(i64) -> f64]) -> f64 {
    let s = hats.len() as f64;
    let kmax = (b.log_rho.len() - 3) as i64;
    let mut num = 0.0;
    let mut den = 0.0;
    for k in 0..=kmax {
        let mult = if k == 0 { 1.0 } else { 2.0 }; // all functions used are even in th
        let wz = (v * b.lr(k)).exp();
        let wn = ((v - s) * b.lr(k)).exp();
        let mut p = 1.0;
        for h in hats {
            p *= h(k);
        }
        num += mult * p * wn;
        den += mult * wz;
        if k > 2 && wz < 1e-300 && wn < 1e-300 {
            break;
        }
    }
    num / den
}

/// gamma_N = a^-4 E[u_1 u_2] on the torus of physical period p at mesh 1/den, beta = kappa den^2.
fn gamma(p: f64, kappa: f64, den: f64) -> f64 {
    let beta = kappa * den * den;
    let b = Bessel::new(beta, 400);
    let v = (p * den) * (p * den);
    let u = |k: i64| b.u_hat(k);
    den.powi(4) * expect(&b, v, &[&u, &u])
}

/// Direct check on the 2 x 2 torus: five free link angles after fixing a maximal tree.
/// Returns (E[u_00], E[u_00 u_11], E[u_00 u_10], E[u_00^2 u_10], E[u_00 u_10 u_01]).
fn brute_2x2(beta: f64, m: usize) -> [f64; 5] {
    let cos_t: Vec<f64> = (0..m).map(|i| (2.0 * PI * i as f64 / m as f64).cos()).collect();
    let u_t: Vec<f64> = cos_t.iter().map(|c| 1.0 - c).collect();
    // link angle index th[x][y][mu]; tree links (0,0,0), (0,0,1), (1,0,1) fixed to zero.
    let mut acc = [0.0f64; 6];
    let mi = m as i64;
    for a in 0..mi {
        for bb in 0..mi {
            for c in 0..mi {
                for e in 0..mi {
                    for f in 0..mi {
                        let mut th = [[[0i64; 2]; 2]; 2];
                        th[1][0][0] = a;
                        th[0][1][0] = bb;
                        th[1][1][0] = c;
                        th[0][1][1] = e;
                        th[1][1][1] = f;
                        let mut pl = [[0usize; 2]; 2];
                        for x in 0..2 {
                            for y in 0..2 {
                                let ang = th[x][y][0] + th[(x + 1) % 2][y][1]
                                    - th[x][(y + 1) % 2][0]
                                    - th[x][y][1];
                                pl[x][y] = ang.rem_euclid(mi) as usize;
                            }
                        }
                        let s = cos_t[pl[0][0]] + cos_t[pl[1][0]] + cos_t[pl[0][1]] + cos_t[pl[1][1]];
                        let w = (beta * (s - 4.0)).exp();
                        let u00 = u_t[pl[0][0]];
                        let u10 = u_t[pl[1][0]];
                        let u01 = u_t[pl[0][1]];
                        let u11 = u_t[pl[1][1]];
                        acc[0] += w;
                        acc[1] += w * u00;
                        acc[2] += w * u00 * u11;
                        acc[3] += w * u00 * u10;
                        acc[4] += w * u00 * u00 * u10;
                        acc[5] += w * u00 * u10 * u01;
                    }
                }
            }
        }
    }
    [acc[1] / acc[0], acc[2] / acc[0], acc[3] / acc[0], acc[4] / acc[0], acc[5] / acc[0]]
}

fn kappa_of(j: usize) -> f64 {
    2.0 + ((j as f64) + 2.0).ln().sin()
}

fn main() {
    println!("YM-R69 soluble control: two-dimensional U(1) Wilson theory on square tori, exact");
    println!();

    // ---------------------------------------------------------------- 1. transforms, two methods
    println!("[1] Bessel transforms in units of I_0: recurrence versus trapezoid quadrature");
    println!("    beta        k   rho_k (recurrence)       rel.diff rho    u_hat (recurrence)      rel.diff u_hat");
    let mut worst_rho: f64 = 0.0;
    let mut worst_u: f64 = 0.0;
    for &beta in &[0.7, 3.0, 20.0, 500.0, 1.0e4, 1.6e6] {
        let b = Bessel::new(beta, 50);
        for &k in &[0i64, 1, 2, 5] {
            let r1 = b.rho(k);
            let r2 = quad_hat(beta, k, &|_| 1.0);
            let u1 = b.u_hat(k);
            let u2 = quad_hat(beta, k, &u_of);
            let dr = ((r1 - r2) / r2).abs();
            let du = ((u1 - u2) / u2).abs();
            worst_rho = worst_rho.max(dr);
            worst_u = worst_u.max(du);
            println!("    {:<10.4e} {:>2}   {:<22.15e}  {:<14.3e}  {:<22.15e}  {:<.3e}", beta, k, r1, dr, u1, du);
        }
        let _ = b.beta;
    }
    println!("    worst relative difference: rho {:.3e}, u_hat {:.3e}", worst_rho, worst_u);
    println!();

    // ---------------------------------------------------------------- 2. character formula vs direct integral
    println!("[2] Character formula against a direct 5-dimensional trapezoid integral, 2 x 2 torus (V = 4)");
    println!("    quantities: E[u00], E[u00 u11] (diagonal), E[u00 u10] (adjacent), E[u00^2 u10], E[u00 u10 u01]");
    let mut worst_char: f64 = 0.0;
    for &beta in &[0.5, 1.3] {
        let direct = brute_2x2(beta, 32);
        let b = Bessel::new(beta, 200);
        let u = |k: i64| b.u_hat_plain(k);
        let u2 = |k: i64| b.u2_hat_plain(k);
        let ch = [
            expect(&b, 4.0, &[&u]),
            expect(&b, 4.0, &[&u, &u]),
            expect(&b, 4.0, &[&u, &u]),
            expect(&b, 4.0, &[&u2, &u]),
            expect(&b, 4.0, &[&u, &u, &u]),
        ];
        for i in 0..5 {
            let rel = ((ch[i] - direct[i]) / direct[i]).abs();
            worst_char = worst_char.max(rel);
            println!("    beta {:<4}  q{}  character {:<22.15e} direct {:<22.15e} rel.diff {:.3e}", beta, i, ch[i], direct[i], rel);
        }
    }
    println!("    worst relative difference: {:.3e}", worst_char);
    println!();

    // ---------------------------------------------------------------- 3. signed covariance response
    println!("[3] Signed response d/dbeta E[F] = sum_P Cov(F, w_P) = -sum_P Cov(F, u_P), F = u_1 u_2");
    println!("    l    beta    covariance sum            finite difference          rel.diff    contact part     distant part");
    let mut worst_cov: f64 = 0.0;
    for &(l, beta) in &[(2usize, 0.7f64), (3, 1.5), (4, 3.0), (6, 8.0), (10, 20.0), (16, 60.0)] {
        let v = (l * l) as f64;
        let ef = |bt: f64| {
            let b = Bessel::new(bt, 300);
            let u = |k: i64| b.u_hat(k);
            expect(&b, v, &[&u, &u])
        };
        let b = Bessel::new(beta, 300);
        let u = |k: i64| b.u_hat(k);
        let u2 = |k: i64| b.u2_hat_plain(k);
        let e_f = expect(&b, v, &[&u, &u]);
        let e_u = expect(&b, v, &[&u]);
        let c1 = expect(&b, v, &[&u2, &u]) - e_f * e_u; // Cov(F, u_1) = Cov(F, u_2)
        let c3 = expect(&b, v, &[&u, &u, &u]) - e_f * e_u; // Cov(F, u_P), P distinct from both
        let contact = -2.0 * c1;
        let distant = -(v - 2.0) * c3;
        let response = contact + distant;
        let h = 0.01 * beta;
        let dh = |hh: f64| (ef(beta + hh) - ef(beta - hh)) / (2.0 * hh);
        let fd = (4.0 * dh(0.5 * h) - dh(h)) / 3.0;
        let rel = ((response - fd) / fd).abs();
        worst_cov = worst_cov.max(rel);
        println!("    {:<4} {:<7} {:<24.15e}  {:<24.15e}  {:<10.3e}  {:<+15.6e}  {:<+15.6e}", l, beta, response, fd, rel, contact, distant);
    }
    println!("    worst relative difference: {:.3e}", worst_cov);
    println!();

    // ---------------------------------------------------------------- 4. fixed tuning: cutoff and volume
    println!("[4] Fixed tuning kappa: gamma_N(P) = a^-4 E[u_1 u_2], beta = kappa/a^2, a = 1/den; plane value 1/(4 kappa^2)");
    for &kappa in &[1.0f64, 2.0, 3.0] {
        println!("    kappa = {}  (1/(4 kappa^2) = {:.15e})", kappa, 1.0 / (4.0 * kappa * kappa));
        println!("      den      P=4                     P=8                     P=16                    P=32                    max_P |gamma_N(P)-gamma_N(2P)|");
        for e in 1..=6 {
            let den = 3f64.powi(e);
            let g: Vec<f64> = [4.0, 8.0, 16.0, 32.0, 64.0].iter().map(|&p| gamma(p, kappa, den)).collect();
            let mut dmax: f64 = 0.0;
            for i in 0..4 {
                dmax = dmax.max((g[i] - g[i + 1]).abs());
            }
            println!("      {:<7} {:<22.15e}  {:<22.15e}  {:<22.15e}  {:<22.15e}  {:.3e}", den, g[0], g[1], g[2], g[3], dmax);
        }
    }
    println!();

    // ---------------------------------------------------------------- 5. purity: transfer spectrum
    println!("[5] Each fixed-tuning limit is pure: transfer eigenvalue ratios rho_k^l (k in Z), unique top k = 0;");
    println!("    physical gap E_1 = -P den^2 log rho_1 -> P/(2 kappa); excited trace s = sum_(k!=0) rho_k^V on the cube");
    for &(p, kappa) in &[(4.0f64, 1.0f64), (4.0, 3.0), (16.0, 2.0)] {
        for e in [2, 4, 6] {
            let den = 3f64.powi(e);
            let beta = kappa * den * den;
            let b = Bessel::new(beta, 50);
            let gap = -p * den * den * b.lr(1);
            let v = (p * den) * (p * den);
            let mut s = 0.0;
            for k in 1..=40i64 {
                s += 2.0 * (v * b.lr(k)).exp();
            }
            println!("    P {:<4} kappa {:<3} den {:<5} E_1 {:<20.12e} P/(2 kappa) {:<10.6e} s {:.6e}", p, kappa, den, gap, p / (2.0 * kappa), s);
        }
    }
    println!();

    // ---------------------------------------------------------------- 6. tuned rows along a dyadic class
    println!("[6] Tuned rows along the dyadic class P_j = 4*2^j with kappa_j = 2 + sin(log(j+2)), beta_(N,j) = kappa_j den^2");
    println!("    common bare interval: beta in [den^2, 3 den^2], inside [c/2, 2c] for c = 2 den^2");
    println!("    j   P_j      kappa_j        gamma_N(den=81)          gamma_N(den=729)         1/(4 kappa_j^2)          normalized row (Z=2 kappa_j, den=729)");
    for j in 0..=12usize {
        let p = 4.0 * 2f64.powi(j as i32);
        let k = kappa_of(j);
        let g81 = gamma(p, k, 81.0);
        let g729 = gamma(p, k, 729.0);
        let z = 2.0 * k;
        println!("    {:<3} {:<8} {:<14.10} {:<23.15e}  {:<23.15e}  {:<23.15e}  {:.15}", j, p, k, g81, g729, 1.0 / (4.0 * k * k), z * z * g729);
    }
    println!();
    let jmax = 40_000_000usize;
    println!("    limit rows A_j = 1/(4 kappa_j^2) for j <= {} (streamed):", jmax);
    println!("    J          max_(j>=J) |A_(j+1)-A_j|   sup_(j>=J) A_j     inf_(j>=J) A_j     sum_(j<J) |A_(j+1)-A_j|");
    let thresholds = [10usize, 100, 1000, 10_000, 100_000, 1_000_000];
    let mut mx = [0.0f64; 6];
    let mut sup = [f64::MIN; 6];
    let mut inf = [f64::MAX; 6];
    let mut pre = [0.0f64; 6];
    let mut total = 0.0f64;
    let row = |j: usize| { let k = kappa_of(j); 1.0 / (4.0 * k * k) };
    let mut aj = row(0);
    for j in 0..=jmax {
        let an = row(j + 1);
        let step = (an - aj).abs();
        for t in 0..6 {
            if j == thresholds[t] {
                pre[t] = total;
            }
            if j >= thresholds[t] {
                mx[t] = mx[t].max(step);
                sup[t] = sup[t].max(aj);
                inf[t] = inf[t].min(aj);
            }
        }
        total += step;
        aj = an;
    }
    for t in 0..6 {
        println!("    {:<10} {:<25.6e}  {:<17.10}  {:<17.10}  {:.6}", thresholds[t], mx[t], sup[t], inf[t], pre[t]);
    }
    println!();

    // ---------------------------------------------------------------- 7. global change-of-measure bound versus actual B
    println!("[7] Coupling term between rows j = 0 and j = 1 on the torus of j = 1 (P = 8), insertions held fixed:");
    println!("    actual B_N = a^-4 (E_(beta_0)[u_1 u_2] - E_(beta_1)[u_1 u_2]); global bound G_N = max_s sd_s(F) (|dbeta| |dE|)^(1/2)");
    println!("    den     actual B_N               G_N                      G_N / den");
    let k0 = kappa_of(0);
    let k1 = kappa_of(1);
    for e in 2..=6 {
        let den = 3f64.powi(e);
        let p = 8.0;
        let v = (p * den) * (p * den);
        let b0 = k0 * den * den;
        let b1 = k1 * den * den;
        let mom = |bt: f64| {
            let b = Bessel::new(bt, 300);
            let u = |k: i64| b.u_hat(k);
            let uq = |k: i64| quad_hat(bt, k, &|th| { let x = u_of(th); x * x });
            let e1 = expect(&b, v, &[&u]);
            let e2 = expect(&b, v, &[&u, &u]);
            let e4 = expect(&b, v, &[&uq, &uq]);
            (e1, e2, e4)
        };
        let (eu0, ef0, _) = mom(b0);
        let (eu1, ef1, _) = mom(b1);
        let actual = den.powi(4) * (ef0 - ef1);
        let mut sd: f64 = 0.0;
        for i in 0..=4 {
            let s = b0 + (b1 - b0) * (i as f64) / 4.0;
            let (_, ef, e4) = mom(s);
            sd = sd.max(den.powi(4) * (e4 - ef * ef).max(0.0).sqrt());
        }
        let de = v * (eu0 - eu1);
        let g = sd * ((b1 - b0).abs() * de.abs()).sqrt();
        println!("    {:<7} {:<+23.15e}  {:<23.15e}  {:.6e}", den, actual, g, g / den);
    }
    println!("    limit of B_N: 1/(4 kappa_0^2) - 1/(4 kappa_1^2) = {:+.15e}", 1.0 / (4.0 * k0 * k0) - 1.0 / (4.0 * k1 * k1));
    println!();

    // ---------------------------------------------------------------- 8. a nonlocal observable separates the theories
    println!("[8] Wilson loop around a square of physical area 1 (n_A = den^2 plaquettes) on the torus P = 8:");
    println!("    E[prod_(P in R) exp(i th_P)] = sum_k rho_(k+1)^(n_A) rho_k^(V-n_A) / sum_k rho_k^V  ->  exp(-1/(2 kappa))");
    println!("    (the normalized local word of [6] is constant in j, this observable is not)");
    for &j in &[3usize, 100] {
        let k = kappa_of(j);
        let den = 729.0f64;
        let beta = k * den * den;
        let b = Bessel::new(beta, 50);
        let v = (8.0 * den) * (8.0 * den);
        let na = den * den;
        let mut num = 0.0;
        let mut dz = 0.0;
        for kk in -40i64..=40 {
            num += (na * b.lr(kk + 1) + (v - na) * b.lr(kk)).exp();
            dz += (v * b.lr(kk)).exp();
        }
        println!("    j {:<4} kappa_j {:<12.9} loop {:<20.12e} exp(-1/(2 kappa_j)) {:.12e}", j, k, num / dz, (-1.0 / (2.0 * k)).exp());
    }
}
