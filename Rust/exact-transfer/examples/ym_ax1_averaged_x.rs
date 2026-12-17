//! YM-AX1: the averaged form of hypothesis (X) of Hexagon v7, Theorem 114, in the two-dimensional
//! Z2 control of YM-HEX7b, on the class of linear functions of the coarse plaquettes, and counts
//! of cut coarse plaquettes in two, three and four dimensions.
//!
//! Control (see `ym_hex7b_x_wilson.rs`): given the coarse exterior of a cube, the fine plaquettes
//! of R are independent +-1 variables of mean tau conditioned on their product z. For a coarse
//! plaquette P with t_P touched and u_P untouched fine plaquettes, x_P is its value and e_P the
//! product of its untouched ones. With M = 4|R|, m_t the number of touched fine plaquettes of R,
//! m_u = M - m_t, and h the product of all touched ones:
//!   mu_j(z)  = (tau^j + z tau^(M-j)) / (1 + z tau^M)            mean of a product of j fine plaquettes
//!   c_t(h)   = (tau^t + h tau^(m_t-t)) / (1 + h tau^(m_t))      E[product of t touched | h]
//!   w(h; a)  = (1 + h tau^(m_t)) (tau^a + z h tau^(m_u-a)) / (2 (1 + z tau^M))
//!                                                              E[product of a untouched; h | z]
//!   G_PP = 1 - mu_4^2,  G_PQ = mu_8 - mu_4^2                    Cov(x_P, x_Q | z)
//!   L_PP = sum_h c_{t_P}(h)^2 w(h; 0) - mu_4^2
//!   L_PQ = sum_h c_{t_P}(h) c_{t_Q}(h) w(h; u_P + u_Q) - mu_4^2  Cov(E[x_P|Y], E[x_Q|Y] | z)
//! and z is averaged with the weight (1 + z tau^M)/2 of a large torus.
//!
//! For F = sum_P a_P x_P the two sides of the averaged hypothesis are the quadratic forms
//! N(a) = sum over cube positions of a^T L a and D(a) = sum over cube positions of a^T G a. They
//! are invariant under coarse translations, so the supremum of N/D over the linear class is the
//! supremum over plane waves a_P = exp(i k.P).
//!
//! Sections: A the formulas against the tables of YM-HEX7b; B the linear class for n' up to 64;
//! C counts of cut coarse plaquettes in dimensions two, three and four.
use exact_transfer::exact::{to_f64, Q};
use num_bigint::BigInt;
use num_traits::{One, Zero};

fn qi(value: i64) -> Q {
    Q::from_integer(BigInt::from(value))
}

fn qr(numerator: i64, denominator: i64) -> Q {
    Q::new(BigInt::from(numerator), BigInt::from(denominator))
}

fn qpow(base: &Q, exponent: usize) -> Q {
    let mut result = Q::one();
    let mut square = base.clone();
    let mut remaining = exponent;
    while remaining > 0 {
        if remaining & 1 == 1 {
            result = &result * &square;
        }
        remaining >>= 1;
        if remaining > 0 {
            square = &square * &square;
        }
    }
    result
}

fn show(value: &Q) -> String {
    if value.denom().is_one() {
        format!("{}", value.numer())
    } else {
        format!("{}/{}", value.numer(), value.denom())
    }
}

struct Checks {
    failed: u32,
    passed: u32,
}

impl Checks {
    fn check(&mut self, condition: bool, text: &str) {
        if condition {
            self.passed += 1;
            println!("  [pass] {text}");
        } else {
            self.failed += 1;
            println!("  [FAIL] {text}");
        }
    }
}

/// A coarse plaquette of R: coarse base point (unwrapped), plane, touched count.
struct CoarsePlaquette {
    position: Vec<i64>,
    touched: usize,
}

/// R in dimension `dimension` for the cube with base point `base` and side `side`, block side 2,
/// on the torus of fine side 2 side + 4. Coarse plaquettes in all planes mu < nu.
fn region(dimension: usize, base: &[i64], side: i64) -> Vec<CoarsePlaquette> {
    let fine_side = 2 * side + 4;
    let coarse_side = fine_side / 2;
    let wrap = |v: i64| ((v % fine_side) + fine_side) % fine_side;
    let in_cube = |x: &[i64]| (0..dimension).all(|i| wrap(x[i] - base[i]) < side);
    let shifted = |x: &[i64], direction: usize, steps: i64| {
        let mut y = x.to_vec();
        y[direction] += steps;
        y
    };
    // Coarse link (x, d), x a fine point with even coordinates: path (x, d), (x + e_d, d).
    let in_t = |x: &[i64], d: usize| in_cube(x) || in_cube(&shifted(x, d, 1));
    // Fine plaquette (x; mu, nu): links (x,mu), (x+e_mu,nu), (x+e_nu,mu), (x,nu).
    let touched = |x: &[i64], mu: usize, nu: usize| in_cube(x) || in_cube(&shifted(x, mu, 1)) || in_cube(&shifted(x, nu, 1));
    let mut result = Vec::new();
    let total = (coarse_side as usize).pow(dimension as u32);
    for index in 0..total {
        let mut coarse = vec![0i64; dimension];
        let mut rest = index;
        for c in coarse.iter_mut() {
            *c = (rest % coarse_side as usize) as i64;
            rest /= coarse_side as usize;
        }
        let x: Vec<i64> = coarse.iter().map(|c| 2 * c).collect();
        for mu in 0..dimension {
            for nu in (mu + 1)..dimension {
                let member = in_t(&x, mu) || in_t(&shifted(&x, mu, 2), nu) || in_t(&shifted(&x, nu, 2), mu) || in_t(&x, nu);
                if !member {
                    continue;
                }
                let mut count = 0;
                for i in 0..2 {
                    for j in 0..2 {
                        if touched(&shifted(&shifted(&x, mu, i), nu, j), mu, nu) {
                            count += 1;
                        }
                    }
                }
                let position = coarse.iter().map(|&c| if c > coarse_side / 2 { c - coarse_side } else { c }).collect();
                result.push(CoarsePlaquette { position, touched: count });
            }
        }
    }
    result
}

/// Coefficients of the two quadratic forms for one class, averaged over z.
struct Forms {
    g_diagonal: Q,
    g_off: Q,
    l_diagonal: [Q; 5],
    l_off: [[Q; 5]; 5],
}

fn forms(tau: &Q, plaquettes: &[CoarsePlaquette]) -> Forms {
    let one = Q::one();
    let sign = |s: i32| qi(s as i64);
    let fine_total = 4 * plaquettes.len();
    let touched_total: usize = plaquettes.iter().map(|p| p.touched).sum();
    let untouched_total = fine_total - touched_total;
    let present: Vec<usize> = (1..=4).filter(|t| plaquettes.iter().any(|p| p.touched == *t)).collect();
    let zero5 = || [Q::zero(), Q::zero(), Q::zero(), Q::zero(), Q::zero()];
    let mut result = Forms { g_diagonal: Q::zero(), g_off: Q::zero(), l_diagonal: zero5(), l_off: [zero5(), zero5(), zero5(), zero5(), zero5()] };
    for z in [1i32, -1] {
        let normal = &one + sign(z) * qpow(tau, fine_total);
        let weight = &normal / qi(2);
        let mu = |j: usize| (qpow(tau, j) + sign(z) * qpow(tau, fine_total - j)) / &normal;
        let mu4 = mu(4);
        let mu8 = if fine_total >= 8 { mu(8) } else { Q::zero() };
        result.g_diagonal += &weight * (&one - &mu4 * &mu4);
        result.g_off += &weight * (&mu8 - &mu4 * &mu4);
        let c = |t: usize, h: i32| (qpow(tau, t) + sign(h) * qpow(tau, touched_total - t)) / (&one + sign(h) * qpow(tau, touched_total));
        let w = |h: i32, a: usize| {
            // a = 0 means the empty product; a > untouched_total cannot occur for distinct plaquettes.
            (&one + sign(h) * qpow(tau, touched_total)) * (qpow(tau, a) + sign(z * h) * qpow(tau, untouched_total - a)) / (qi(2) * &normal)
        };
        for &t in &present {
            let mut diagonal = Q::zero();
            for h in [1i32, -1] {
                let ct = c(t, h);
                diagonal += &ct * &ct * w(h, 0);
            }
            result.l_diagonal[t] += &weight * (diagonal - &mu4 * &mu4);
            for &s in &present {
                let a = 8 - t - s;
                if a > untouched_total {
                    continue;
                }
                let mut off = Q::zero();
                for h in [1i32, -1] {
                    off += c(t, h) * c(s, h) * w(h, a);
                }
                result.l_off[t][s] += &weight * (off - &mu4 * &mu4);
            }
        }
    }
    result
}

/// The same coefficients in floating point, converted once.
struct FloatForms {
    g_diagonal: f64,
    g_off: f64,
    l_diagonal: [f64; 5],
    l_off: [[f64; 5]; 5],
}

fn to_float(forms: &Forms) -> FloatForms {
    let mut l_diagonal = [0.0; 5];
    let mut l_off = [[0.0; 5]; 5];
    for t in 0..5 {
        l_diagonal[t] = to_f64(&forms.l_diagonal[t]);
        for s in 0..5 {
            l_off[t][s] = to_f64(&forms.l_off[t][s]);
        }
    }
    FloatForms { g_diagonal: to_f64(&forms.g_diagonal), g_off: to_f64(&forms.g_off), l_diagonal, l_off }
}

/// The same formulas evaluated in floating point, for large cubes where exact rationals are slow.
fn forms_float(tau: f64, plaquettes: &[CoarsePlaquette]) -> FloatForms {
    let fine_total = 4 * plaquettes.len();
    let touched_total: usize = plaquettes.iter().map(|p| p.touched).sum();
    let untouched_total = fine_total - touched_total;
    let power = |k: usize| tau.powi(k as i32);
    let present: Vec<usize> = (1..=4).filter(|t| plaquettes.iter().any(|p| p.touched == *t)).collect();
    let mut result = FloatForms { g_diagonal: 0.0, g_off: 0.0, l_diagonal: [0.0; 5], l_off: [[0.0; 5]; 5] };
    for z in [1.0f64, -1.0] {
        let normal = 1.0 + z * power(fine_total);
        let weight = normal / 2.0;
        let mu = |j: usize| (power(j) + z * power(fine_total - j)) / normal;
        let mu4 = mu(4);
        let mu8 = mu(8);
        result.g_diagonal += weight * (1.0 - mu4 * mu4);
        result.g_off += weight * (mu8 - mu4 * mu4);
        let c = |t: usize, h: f64| (power(t) + h * power(touched_total - t)) / (1.0 + h * power(touched_total));
        let w = |h: f64, a: usize| (1.0 + h * power(touched_total)) * (power(a) + z * h * power(untouched_total - a)) / (2.0 * normal);
        for &t in &present {
            let mut diagonal = 0.0;
            for h in [1.0f64, -1.0] {
                diagonal += c(t, h) * c(t, h) * w(h, 0);
            }
            result.l_diagonal[t] += weight * (diagonal - mu4 * mu4);
            for &s in &present {
                let a = 8 - t - s;
                if a > untouched_total {
                    continue;
                }
                let mut off = 0.0;
                for h in [1.0f64, -1.0] {
                    off += c(t, h) * c(s, h) * w(h, a);
                }
                result.l_off[t][s] += weight * (off - mu4 * mu4);
            }
        }
    }
    result
}

/// (N, D) at k = 0 and for the trace, in floating point.
fn float_pairs(forms: &FloatForms, plaquettes: &[CoarsePlaquette]) -> ((f64, f64), (f64, f64)) {
    let mut counts = [0.0f64; 5];
    for p in plaquettes {
        counts[p.touched] += 1.0;
    }
    let size = plaquettes.len() as f64;
    let mut n_zero = 0.0;
    let mut n_trace = 0.0;
    for t in 1..=4 {
        n_trace += counts[t] * forms.l_diagonal[t];
        n_zero += counts[t] * (forms.l_diagonal[t] - forms.l_off[t][t]);
        for s in 1..=4 {
            n_zero += counts[t] * counts[s] * forms.l_off[t][s];
        }
    }
    ((n_zero, size * (forms.g_diagonal - forms.g_off) + size * size * forms.g_off), (n_trace, size * forms.g_diagonal))
}

/// (N, D) at the plane wave k for one class.
fn plane_wave(forms: &FloatForms, plaquettes: &[CoarsePlaquette], k: (f64, f64)) -> (f64, f64) {
    let mut sums = [(0.0f64, 0.0f64); 5];
    let mut n = 0.0;
    for p in plaquettes {
        let phase = k.0 * p.position[0] as f64 + k.1 * p.position[1] as f64;
        sums[p.touched].0 += phase.cos();
        sums[p.touched].1 += phase.sin();
        n += forms.l_diagonal[p.touched] - forms.l_off[p.touched][p.touched];
    }
    for t in 1..=4 {
        for s in 1..=4 {
            n += forms.l_off[t][s] * (sums[t].0 * sums[s].0 + sums[t].1 * sums[s].1);
        }
    }
    let total = (sums.iter().map(|v| v.0).sum::<f64>(), sums.iter().map(|v| v.1).sum::<f64>());
    let d = plaquettes.len() as f64 * (forms.g_diagonal - forms.g_off) + forms.g_off * (total.0 * total.0 + total.1 * total.1);
    (n, d)
}

/// Exact (N, D) at k = 0 and for the average over one plaquette (the trace), for one class.
fn exact_pairs(forms: &Forms, plaquettes: &[CoarsePlaquette]) -> ((Q, Q), (Q, Q)) {
    let mut counts = [0i64; 5];
    for p in plaquettes {
        counts[p.touched] += 1;
    }
    let size = qi(plaquettes.len() as i64);
    let mut n_zero = Q::zero();
    let mut n_trace = Q::zero();
    for t in 1..=4 {
        n_trace += qi(counts[t]) * &forms.l_diagonal[t];
        n_zero += qi(counts[t]) * (&forms.l_diagonal[t] - &forms.l_off[t][t]);
        for s in 1..=4 {
            n_zero += qi(counts[t] * counts[s]) * &forms.l_off[t][s];
        }
    }
    let d_zero = &size * (&forms.g_diagonal - &forms.g_off) + &size * &size * &forms.g_off;
    let d_trace = &size * &forms.g_diagonal;
    ((n_zero, d_zero), (n_trace, d_trace))
}

fn binomial(n: usize, k: usize) -> i64 {
    let mut value = 1i64;
    for i in 0..k {
        value = value * (n - i) as i64 / (i as i64 + 1);
    }
    value
}

fn main() {
    let mut checks = Checks { failed: 0, passed: 0 };
    let classes: [[i64; 2]; 4] = [[0, 0], [1, 0], [0, 1], [1, 1]];

    println!("## A. The formulas against the tables of YM-HEX7b");
    {
        // (tau, n', total coarse action, one plaquette) as printed by ym_hex7b_x_wilson.
        let reference = [
            (qr(9, 10), 2i64, Some(0.54950), Some(0.46598)),
            (qr(9, 10), 3, Some(0.38842), None),
            (qr(9, 10), 4, Some(0.28324), Some(0.26273)),
            (qr(999, 1000), 2, Some(0.64837), Some(0.51704)),
            (qr(999, 1000), 3, Some(0.59835), None),
            (qr(999, 1000), 4, Some(0.50895), Some(0.32996)),
        ];
        let mut all = true;
        for (tau, side, total_action, one_plaquette) in reference {
            let (mut n0, mut d0, mut nt, mut dt) = (Q::zero(), Q::zero(), Q::zero(), Q::zero());
            for base in classes {
                let plaquettes = region(2, &base, side);
                let coefficients = forms(&tau, &plaquettes);
                let ((a, b), (c, d)) = exact_pairs(&coefficients, &plaquettes);
                n0 += a;
                d0 += b;
                nt += c;
                dt += d;
            }
            let zero = to_f64(&(n0 / d0));
            let trace = to_f64(&(nt / dt));
            if let Some(value) = total_action {
                all &= (zero - value).abs() < 6e-6;
            }
            if let Some(value) = one_plaquette {
                all &= (trace - value).abs() < 6e-6;
            }
            println!("  tau = {:>8}, n' = {side}: total coarse action {zero:.5}, one plaquette {trace:.5}", show(&tau));
        }
        checks.check(all, "closed forms reproduce the ten values printed by the HEX7b control to five decimals");
    }

    println!("\n## B. The linear class: supremum over plane waves of N(k)/D(k), 48 x 48 grid of k (floating point)");
    {
        // Floating point against exact rationals at n' = 8.
        let mut worst: f64 = 0.0;
        for tau in [qr(1, 2), qr(9, 10), qr(99, 100), qr(999, 1000)] {
            for base in classes {
                let plaquettes = region(2, &base, 8);
                let exact = to_float(&forms(&tau, &plaquettes));
                let float = forms_float(to_f64(&tau), &plaquettes);
                let (a, b) = (float_pairs(&exact, &plaquettes), float_pairs(&float, &plaquettes));
                for (x, y) in [(a.0 .0, b.0 .0), (a.0 .1, b.0 .1), (a.1 .0, b.1 .0), (a.1 .1, b.1 .1)] {
                    worst = worst.max(((x - y) / x).abs());
                }
            }
        }
        println!("  largest relative difference between floating point and exact forms at n' = 8: {worst:.2e}");
        checks.check(worst < 1e-7, "floating-point forms agree with the exact ones at n' = 8 to relative 1e-7, four couplings, four classes");
    }
    println!("  columns: n'; supremum; n' x supremum; value at k = 0 (total coarse action); one plaquette (trace); cut fraction; naive = max one-plaquette ratio x cut fraction");
    let grid = 48usize;
    let mut scaling = true;
    let mut naive_violated = false;
    let mut at_zero = true;
    for tau in [qr(1, 2), qr(9, 10), qr(99, 100), qr(999, 1000), qr(9999, 10000)] {
        println!("  tau = {}", show(&tau));
        let mut products = Vec::new();
        for side in [2i64, 4, 8, 16, 32, 64, 128] {
            let mut per_class = Vec::new();
            let (mut n0, mut d0, mut nt, mut dt) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
            let (mut cut, mut all_count) = (0usize, 0usize);
            for base in classes {
                let plaquettes = region(2, &base, side);
                let coefficients = forms_float(to_f64(&tau), &plaquettes);
                let ((a, b), (c, d)) = float_pairs(&coefficients, &plaquettes);
                n0 += a;
                d0 += b;
                nt += c;
                dt += d;
                cut += plaquettes.iter().filter(|p| p.touched < 4).count();
                all_count += plaquettes.len();
                per_class.push((coefficients, plaquettes));
            }
            let mut supremum: f64 = 0.0;
            let mut argument = (0.0, 0.0);
            for i in 0..grid {
                for j in 0..grid {
                    let k = (2.0 * std::f64::consts::PI * i as f64 / grid as f64, 2.0 * std::f64::consts::PI * j as f64 / grid as f64);
                    let (mut n, mut d) = (0.0, 0.0);
                    for (coefficients, plaquettes) in &per_class {
                        let (a, b) = plane_wave(coefficients, plaquettes, k);
                        n += a;
                        d += b;
                    }
                    if d > 0.0 && n / d > supremum {
                        supremum = n / d;
                        argument = k;
                    }
                }
            }
            let zero = n0 / d0;
            let trace = nt / dt;
            let one = Q::one();
            // Largest unconstrained one-plaquette ratio: (t, u) = (1, 3).
            let largest = to_f64(&(qpow(&tau, 2) * (&one - qpow(&tau, 6)) / (&one - qpow(&tau, 8))));
            let fraction = cut as f64 / all_count as f64;
            let naive = largest * fraction;
            naive_violated |= supremum > naive * 1.0001;
            at_zero &= supremum <= zero * (1.0 + 1e-3);
            println!(
                "    n' = {side:2}: sup = {supremum:.5} at k = ({:.3}, {:.3}); n' x sup = {:.3}; k = 0: {zero:.5}; one plaquette: {trace:.5}; cut fraction {fraction:.5}; naive {naive:.5}",
                argument.0,
                argument.1,
                side as f64 * supremum
            );
            products.push(side as f64 * supremum);
        }
        // n' x supremum stays bounded.
        scaling &= products.iter().all(|v| *v < 4.0);
    }
    checks.check(scaling, "n' times the supremum over the linear class is below 4 for n' = 2, ..., 128 at each of the five couplings");
    checks.check(at_zero, "the supremum over the grid of plane waves exceeds the value at k = 0 (the total coarse action) by less than one part in a thousand in every case");
    checks.check(naive_violated, "the naive bound (largest one-plaquette ratio times the fraction of cut plaquettes) is exceeded in at least one case");

    println!("\n## C. Coarse plaquettes of R with an untouched fine plaquette in their tiling ('cut'), dimensions 2, 3, 4");
    println!("  classes of the base point by the number k of odd coordinates, multiplicity binomial(d, k)");
    let mut bounded = true;
    let mut fractions: Vec<(usize, i64, i64, i64)> = Vec::new();
    for dimension in [2usize, 3, 4] {
        let sides: &[i64] = if dimension == 4 { &[2, 4, 8, 12] } else { &[2, 4, 8, 16] };
        for &side in sides {
            let (mut cut, mut all_count) = (0i64, 0i64);
            let mut detail = String::new();
            for odd in 0..=dimension {
                let base: Vec<i64> = (0..dimension).map(|i| if i < odd { 1 } else { 0 }).collect();
                let plaquettes = region(dimension, &base, side);
                let multiplicity = binomial(dimension, odd);
                let cut_here = plaquettes.iter().filter(|p| p.touched < 4).count() as i64;
                cut += multiplicity * cut_here;
                all_count += multiplicity * plaquettes.len() as i64;
                detail += &format!(" k={odd}: {cut_here}/{}", plaquettes.len());
            }
            let fraction = cut as f64 / all_count as f64;
            bounded &= fraction * (side as f64) < 4.0;
            fractions.push((dimension, side, cut, all_count));
            println!("  d = {dimension}, n' = {side:2}: cut fraction {fraction:.5}, n' x fraction = {:.3};{detail}", fraction * side as f64);
        }
    }
    checks.check(bounded, "n' times the fraction of cut plaquettes is below 4 in every case computed");
    let same = [2i64, 4, 8].iter().all(|side| {
        let of = |d: usize| fractions.iter().find(|f| f.0 == d && f.1 == *side).map(|f| (f.2, f.3)).unwrap();
        let (a, b, c) = (of(2), of(3), of(4));
        a.0 * b.1 == b.0 * a.1 && a.0 * c.1 == c.0 * a.1
    });
    checks.check(same, "the fraction of cut plaquettes is the same in dimensions 2, 3 and 4 at n' = 2, 4, 8 (exact integer comparison)");

    println!("\n## D. The hypothesis of the counting lemma in the two-dimensional control");
    println!("  for each cut plaquette q, the direction v (axis or diagonal) with the longest run q + s v, s = 1, 2, ..., inside the uncut plaquettes of R;");
    println!("  J = number of directions used, m = shortest such run; the lemma gives N1 <= J/(J+m) N2 for the class");
    let mut lemma = true;
    for side in [4i64, 8, 16, 32, 64] {
        let mut line = format!("  n' = {side:2}:");
        let mut worst: f64 = 0.0;
        for base in classes {
            let plaquettes = region(2, &base, side);
            let uncut: std::collections::HashSet<(i64, i64)> = plaquettes.iter().filter(|p| p.touched == 4).map(|p| (p.position[0], p.position[1])).collect();
            let directions: [(i64, i64); 8] = [(1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (1, -1), (-1, 1), (-1, -1)];
            let mut used = std::collections::HashSet::new();
            let mut shortest = i64::MAX;
            let mut cut_count = 0;
            for p in plaquettes.iter().filter(|p| p.touched < 4) {
                cut_count += 1;
                let mut best = (0i64, 0usize);
                for (index, v) in directions.iter().enumerate() {
                    let mut run = 0;
                    while uncut.contains(&(p.position[0] + (run + 1) * v.0, p.position[1] + (run + 1) * v.1)) {
                        run += 1;
                    }
                    if run > best.0 {
                        best = (run, index);
                    }
                }
                used.insert(best.1);
                shortest = shortest.min(best.0);
            }
            let bound = used.len() as f64 / (used.len() as f64 + shortest as f64);
            worst = worst.max(bound);
            lemma &= shortest >= 1;
            line += &format!("  base {:?}: J = {}, m = {}, J/(J+m) = {:.4}, |C|/|R| = {:.4};", base, used.len(), shortest, bound, cut_count as f64 / plaquettes.len() as f64);
        }
        println!("{line}");
        println!("          largest J/(J+m) over the classes: {worst:.4}; times n': {:.3}", worst * side as f64);
    }
    checks.check(lemma, "every cut plaquette has an inward run of length at least one, for n' = 4, ..., 64 and all four classes");

    println!();
    if checks.failed == 0 {
        println!("ALL {} CHECKS PASSED", checks.passed);
    } else {
        println!("{} CHECKS FAILED", checks.failed);
        std::process::exit(1);
    }
}
