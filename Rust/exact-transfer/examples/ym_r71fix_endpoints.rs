//! YM-R71fix checker: exact endpoints of the YM-R71 temporal-slab bound and the YM-R70 finite
//! sign controls.
//!
//!     cargo run --release --offline --example ym_r71fix_endpoints
//!
//! Every inequality below is an `assert!` on exact rationals. Logarithms, square roots and the
//! exponential enter only through rational enclosures (Taylor partial sums with an explicit
//! remainder, integer square roots). Decimal values are printed for reading only.
//! Notes: docs/plans/yang-mills-mass-gap/notes/YM-R71fix-review-closure.md.
use exact_transfer::exact::{fmt_e, integer, power_q, q, to_f64, Q};
use num_bigint::BigInt;
use num_traits::{One, Signed, Zero};

fn factorial(n: usize) -> BigInt {
    (1..=n).fold(BigInt::one(), |acc, k| acc * BigInt::from(k))
}

/// Lower bound of exp(x) for x >= 0: the Taylor partial sum through degree n.
fn exp_lower(x: &Q, n: usize) -> Q {
    assert!(!x.is_negative());
    (0..=n).fold(Q::zero(), |acc, k| acc + power_q(x, k) / Q::from_integer(factorial(k)))
}

/// Upper bound of exp(x) for 0 <= x < n + 2: partial sum plus the geometric tail bound
/// x^(n+1)/(n+1)! * 1/(1 - x/(n+2)).
fn exp_upper(x: &Q, n: usize) -> Q {
    let ratio = x / integer(n as i64 + 2);
    assert!(ratio < Q::one());
    exp_lower(x, n)
        + power_q(x, n + 1) / Q::from_integer(factorial(n + 1)) / (Q::one() - ratio)
}

/// Enclosure (lower, upper) of exp(x) for x >= 0, as (exp(x/parts))^parts.
fn exp_bounds(x: &Q, parts: usize, n: usize) -> (Q, Q) {
    let y = x / integer(parts as i64);
    (power_q(&exp_lower(&y, n), parts), power_q(&exp_upper(&y, n), parts))
}

/// Rationals s_lo < sqrt(r) < s_hi with s_hi - s_lo = 10^-digits.
fn sqrt_bounds(r: &Q, digits: u32) -> (Q, Q) {
    assert!(r.is_positive());
    let scale = BigInt::from(10).pow(digits);
    let scaled = r.numer() * &scale * &scale / r.denom();
    let root = scaled.sqrt();
    let low = Q::new(root.clone(), scale.clone());
    let high = Q::new(root + BigInt::one(), scale);
    assert!(&low * &low <= *r && *r < &high * &high);
    (low, high)
}

/// floor(log2(r)) for a positive rational r.
fn floor_log2(r: &Q) -> i64 {
    assert!(r.is_positive());
    let mut k = r.numer().bits() as i64 - r.denom().bits() as i64;
    let two = integer(2);
    let pow2 = |e: i64| if e >= 0 { power_q(&two, e as usize) } else { Q::one() / power_q(&two, (-e) as usize) };
    while pow2(k) > *r {
        k -= 1;
    }
    while pow2(k + 1) <= *r {
        k += 1;
    }
    k
}

fn show(label: &str, value: &Q) {
    println!("{label} = {}", fmt_e(to_f64(value), 6));
}

/// Analytic constants of YM-R71: delta, D, the disk, L = log(32/delta), the explicit c,
/// the invariant boundary, the isotropic slice.
fn r71_constants() -> (Q, Q, Q) {
    println!("== YM-R71 constants (D = 256, delta = 1/(100(D+1)^2), a = 1/(D+1))");
    let d = integer(256);
    let delta = Q::one() / integer(100 * 257 * 257);
    assert!(delta == q("1/6604900"));
    let a = Q::one() / integer(257);
    let theta = &a / integer(2);
    let target = integer(32) / &delta;
    assert!(target == integer(211356800));
    let log1p_low = &delta - &delta * &delta / integer(2);
    let log1p_high = delta.clone();

    // e < 27183/10000 < 272/100 (Taylor through degree 16 with remainder).
    let e_high = exp_upper(&Q::one(), 16);
    assert!(e_high < q("27183/10000") && q("27183/10000") < q("272/100"));
    for (name, e) in [("e<2.7183", q("27183/10000")), ("e<2.72", q("272/100"))] {
        let x = integer(2) * &e * &delta;
        let departure = &x / (Q::one() - &x * &d * &d);
        assert!(departure < theta);
        println!("disk |z|<=2, paper form with {name}: departure/(a/2) = {}", fmt_e(to_f64(&(departure / &theta)), 4));
    }
    // Sharper: each neighbor deletion costs (1 - a/2)^(-1); E1 = (514/513)^257.
    let e1 = power_q(&q("514/513"), 257);
    let departure_at = |radius: &Q| -> Option<Q> {
        let x = radius * &delta * &e1;
        let denominator = Q::one() - &x * &d * &d;
        if denominator.is_positive() { Some(&x / denominator) } else { None }
    };
    let theta2 = departure_at(&integer(2)).unwrap();
    assert!(theta2 < theta);
    let eta2 = &theta2 / (Q::one() - &theta2);
    show("E1 = (514/513)^257", &e1);
    show("departure at radius 2 with E1 (theta_eff)", &theta2);
    show("eta(2) = theta_eff/(1-theta_eff), |log Z(B;z)| <= eta|B| on |z|<=2", &eta2);
    let theta60 = departure_at(&integer(60)).unwrap();
    assert!(theta60 <= theta);
    let closes61 = departure_at(&integer(61)).map_or(false, |x| x <= theta);
    assert!(!closes61);
    let eta60 = &theta60 / (Q::one() - &theta60);
    show("departure at radius 60 (induction closes; it fails at 61)", &theta60);
    show("eta(60)", &eta60);
    let radius_max = &theta / (&delta * &e1 * (Q::one() + &theta * &d * &d));
    show("largest closing radius theta/(delta E1 (1 + theta D^2))", &radius_max);

    // L = log(32/delta): enclosure by exponential bounds.
    let l_low = q("1916905/100000");
    let l_high = q("1916906/100000");
    let (_, exp_l_low_up) = exp_bounds(&l_low, 64, 24);
    let (exp_l_high_low, _) = exp_bounds(&l_high, 64, 24);
    assert!(exp_l_low_up < target && target < exp_l_high_low);
    println!("L = log(32/delta) in (19.16905, 19.16906)");
    assert!(l_high < q("96/5"));

    // Explicit constants.
    let c1_low = &log1p_low / (integer(2) * (Q::one() + &l_high));
    let c1_high = &log1p_high / (integer(2) * (Q::one() + &l_low));
    println!(
        "c1 = log(1+delta)/(2(1+L)) in ({}, {})",
        fmt_e(to_f64(&c1_low), 6),
        fmt_e(to_f64(&c1_high), 6)
    );
    let c2 = q("1/270800900");
    assert!(c2 == &delta / integer(41));
    assert!(c2 <= &log1p_low / (integer(2) * q("101/5")));
    assert!(c2 < c1_low);
    show("c2 = 1/270800900 (admissible, since L < 96/5 gives ell < (101/5)(1+beta))", &c2);

    // Invariant boundary |lambda| beta < 3 log(1+delta)/(4L) and g0^2 = 4/sqrt(beta lambda).
    let product_bound = integer(3) * &log1p_high / (integer(4) * &l_low);
    show("upper bound of |lambda| beta on the window, 3 log(1+delta)/(4L)", &product_bound);
    assert!(product_bound < q("593/100000000000"));
    let g4 = integer(16) / &product_bound;
    let (g2_low, _) = sqrt_bounds(&g4, 2);
    show("lower bound of g0^2 = 4/sqrt(beta |lambda|) on the window", &g2_low);
    assert!(g2_low > integer(51900));
    let xi_note = "anisotropy xi0 = sqrt(beta/|lambda|): no bound from the window alone";
    println!("{xi_note}");

    // Isotropic slice lambda = beta: ell(beta) = 1 iff beta <= beta1, ell <= 2 iff beta <= beta2.
    let beta1 = integer(3) / (&target - Q::one() / &target);
    let (root_low, root_high) = sqrt_bounds(&target, 12);
    let beta2_low = integer(3) / (&root_high - Q::one() / &root_low);
    let beta2_high = integer(3) / (&root_low - Q::one() / &root_high);
    show("beta1 = 3/(2 sinh L) (ell = 1 below)", &beta1);
    println!(
        "beta2 = 3/(2 sinh(L/2)) in ({}, {}) (ell <= 2 below)",
        fmt_e(to_f64(&beta2_low), 6),
        fmt_e(to_f64(&beta2_high), 6)
    );
    assert!(beta1 < &log1p_low / integer(4));
    assert!(&log1p_high / integer(4) < beta2_low);
    assert!(&log1p_high / integer(6) < beta2_low);
    println!(
        "isotropic slice: lambda = beta lies in the window exactly for 0 < beta <= log(1+delta)/4 in ({}, {})",
        fmt_e(to_f64(&(&log1p_low / integer(4))), 6),
        fmt_e(to_f64(&(&log1p_high / integer(4))), 6)
    );
    // R19's isotropic strong-coupling interval: beta <= log(301/300)/2 >= (1/300 - 1/180000)/2.
    let r19_low = (q("1/300") - q("1/180000")) / integer(2);
    assert!(&log1p_high / integer(4) < r19_low);
    show("R19 isotropic interval endpoint log(301/300)/2 is at least", &r19_low);
    (delta, eta2, eta60)
}

/// The finite SU(2) example and the crossover at beta = 5.
fn r71_example(delta: &Q, eta2: &Q, eta60: &Q) {
    println!("== YM-R71 finite example t = 65536, beta = 5, lambda = 2^-31");
    let t: i64 = 65536;
    let width: i64 = 80;
    let m = t / width;
    let last = t - (m - 1) * width;
    assert!(m == 819 && last == 96 && last >= width && last < 2 * width);
    println!("slabs: m = {m}, m-1 slabs of 80 and a last slab of {last}");
    // e^(-alpha) = sqrt(109/100) - 3/10 < 3/4 since 109/100 < (21/20)^2.
    assert!(q("109/100") < q("441/400"));
    let qq = power_q(&q("3/4"), 80);
    let electric = (Q::one() + &qq) / power_q(&(Q::one() - &qq), 3) - Q::one();
    assert!(electric < *delta);
    show("electric mark bound (1+q)/(1-q)^3 - 1 at q = (3/4)^80, divided by delta", &(&electric / delta));
    // The series bound (1+q)/(1-q)^3 - 1 <= 10q at q = 1/4 (and it is convex, zero at zero).
    let quarter = q("1/4");
    assert!((Q::one() + &quarter) / power_q(&(Q::one() - &quarter), 3) - Q::one() <= integer(10) * &quarter);
    let two31 = power_q(&integer(2), 31);
    for w in [160i64, 96] {
        let x = integer(w) / &two31;
        let magnetic = &x / (Q::one() - &x);
        assert!(magnetic < *delta);
        assert!(x <= delta - delta * delta / integer(2)); // |lambda| w <= log(1+delta)
        println!("magnetic bound x/(1-x), x = {w}/2^31: ratio to delta = {}", fmt_e(to_f64(&(magnetic / delta)), 4));
    }
    let eight_m = integer(384) * power_q(&integer(t), 3) * integer(m);
    assert!(eight_m == q("88522754275594469376"));
    let log2_8m = floor_log2(&eight_m);
    assert!(log2_8m == 66);
    println!("8M = 384 t^3 m = 88522754275594469376, 2^66 <= 8M < 2^67, so kappa < 2^(67-819) = 2^-752");
    let sharper = eta2 * &eight_m;
    let log2_sharper = floor_log2(&sharper);
    println!("with eta(2): 8 eta M < 2^{} so kappa < 2^{}", log2_sharper + 1, log2_sharper + 1 - 819);

    // Recipe (1) at beta = 5: ell = ceil(L/alpha) = 65, from (3/10 + sqrt(109/100))^64 < 32/delta <= ...^65.
    let target = integer(32) / delta;
    let (s_low, s_high) = sqrt_bounds(&q("109/100"), 15);
    let base_low = q("3/10") + s_low;
    let base_high = q("3/10") + s_high;
    assert!(power_q(&base_high, 64) < target && target <= power_q(&base_low, 65));
    println!("recipe (1) at beta = 5: ell = 65 (64 < L/alpha <= 65)");
    let m65 = t / 65;
    let last65 = t - (m65 - 1) * 65;
    assert!(m65 == 1008 && last65 == 81);
    let window65_low = (delta - delta * delta / integer(2)) / integer(130);
    assert!(Q::one() / &two31 < window65_low);
    show("window at beta = 5 with ell = 65: log(1+delta)/130 is at least", &window65_low);

    // First t at which each bound certifies kappa < 1/45 at beta = 5 with ell = 65, m >= 4.
    let bound_radius2 = |tt: i64, eta: &Q| -> Q {
        let mm = tt / 65;
        eta * integer(384) * power_q(&integer(tt), 3) * integer(mm) / power_q(&integer(2), mm as usize)
    };
    let bound_radius60 = |tt: i64| -> Q {
        let mm = tt / 65;
        let marks = integer(48) * power_q(&integer(tt), 3) * integer(mm);
        integer(4) * eta60 * marks * integer(60) / (integer(59) * power_q(&integer(60), mm as usize))
    };
    let threshold = q("1/45");
    let first = |f: &dyn Fn(i64) -> Q| -> i64 {
        (260..20000).find(|&tt| f(tt) < threshold).expect("no crossover below 20000")
    };
    let t_paper = first(&|tt| bound_radius2(tt, &Q::one()));
    let t_eta = first(&|tt| bound_radius2(tt, eta2));
    let t_60 = first(&|tt| bound_radius60(tt));
    // The bounds increase with t inside a block of fixed m; check the block before each crossover.
    assert!(bound_radius2(t_paper - 1, &Q::one()) >= threshold);
    println!("first t with 8M 2^-m < 1/45 (paper constants): t = {t_paper}, m = {}", t_paper / 65);
    println!("first t with 8 eta(2) M 2^-m < 1/45: t = {t_eta}, m = {}", t_eta / 65);
    println!("first t with 4 eta(60) M 60^-m 60/59 < 1/45: t = {t_60}, m = {}", t_60 / 65);
    // Below the crossover every smaller m fails: the bound at the first t of each block exceeds 1/45.
    for mm in 4..(t_paper / 65) {
        assert!(bound_radius2(65 * mm, &Q::one()) >= threshold);
    }
    for mm in 4..(t_60 / 65) {
        assert!(bound_radius60(65 * mm) >= threshold);
    }
    // R67b's example size t = 128 at beta = 5 has m = 1 under recipe (1).
    assert!(128 / 65 == 1);
    println!("at t = 128 and beta = 5, recipe (1) gives m = 1: no estimate");
}

fn mat_mul(a: &[Vec<Q>], b: &[Vec<Q>]) -> Vec<Vec<Q>> {
    let n = a.len();
    (0..n)
        .map(|i| (0..n).map(|j| (0..n).fold(Q::zero(), |acc, k| acc + &a[i][k] * &b[k][j])).collect())
        .collect()
}

fn mat_trace(a: &[Vec<Q>]) -> Q {
    (0..a.len()).fold(Q::zero(), |acc, i| acc + &a[i][i])
}

fn character(state: usize, mask: usize) -> i64 {
    if (state & mask).count_ones() % 2 == 0 { 1 } else { -1 }
}

/// D_n = Z_n''(0)/Z_n(0) by direct matrix insertion: Z_n'' = n sum_{k<n} Tr(A K^k A K^(n-k)).
fn curvature_matrix(kernel: &[Vec<Q>], field: &[i64], t: usize) -> Q {
    let size = kernel.len();
    let mut powers = vec![(0..size).map(|i| (0..size).map(|j| if i == j { Q::one() } else { Q::zero() }).collect::<Vec<Q>>()).collect::<Vec<_>>()];
    for _ in 0..(2 * t) {
        let next = mat_mul(powers.last().unwrap(), kernel);
        powers.push(next);
    }
    let insert = |m: &Vec<Vec<Q>>| -> Vec<Vec<Q>> {
        m.iter().enumerate().map(|(i, row)| row.iter().map(|x| x * integer(field[i])).collect()).collect()
    };
    let d = |n: usize| -> Q {
        let z = mat_trace(&powers[n]);
        let mut second = Q::zero();
        for k in 0..n {
            second += mat_trace(&mat_mul(&insert(&powers[k]), &insert(&powers[n - k])));
        }
        integer(n as i64) * second / z
    };
    integer(2) * d(t) - d(2 * t)
}

fn h_sum(h: &Q, n: usize) -> Q {
    (Q::one() + h) * (Q::one() - power_q(h, n)) / (Q::one() - h)
}

fn r70_controls() {
    println!("== YM-R70 finite sign controls (kappa''(0) = 2 D_t - D_2t)");
    // Author's model on (Z/2)^2: Fourier eigenvalues 1, a, b, b; field A = chi_1.
    let field: Vec<i64> = (0..4).map(|s| character(s, 1)).collect();
    let a = q("1/4");
    for b in [q("1/16"), q("1/2")] {
        let kernel: Vec<Vec<Q>> = (0..4)
            .map(|x| {
                (0..4)
                    .map(|y| {
                        let g = x ^ y;
                        (Q::one() + &a * integer(character(g, 1)) + &b * integer(character(g, 2) + character(g, 3)))
                            / integer(4)
                    })
                    .collect()
            })
            .collect();
        let closed = |n: usize| -> Q {
            let nn = integer(n as i64);
            &nn * (h_sum(&a, n) + integer(2) * &nn * power_q(&b, n))
                / (Q::one() + power_q(&a, n) + integer(2) * power_q(&b, n))
        };
        let mut signs = String::new();
        for t in 1..=12 {
            let matrix_value = curvature_matrix(&kernel, &field, t);
            let closed_value = integer(2) * closed(t) - closed(2 * t);
            assert!(matrix_value == closed_value);
            signs.push(if matrix_value.is_positive() { '+' } else { '-' });
            if t == 2 || t == 4 {
                println!("author's model b = {b}: t = {t}, kappa''(0) = {matrix_value}");
            }
        }
        println!("author's model b = {b}: signs t = 1..12: {signs}");
    }
    // Potts transfer K = aI + (1-a)J/4, field chi_1.
    for a in [q("1/4"), q("1/2"), q("3/4")] {
        let kernel: Vec<Vec<Q>> = (0..4)
            .map(|x| (0..4).map(|y| (if x == y { a.clone() } else { Q::zero() }) + (Q::one() - &a) / integer(4)).collect())
            .collect();
        let closed = |n: usize| -> Q {
            let nn = integer(n as i64);
            &nn * (h_sum(&a, n) + integer(2) * &nn * power_q(&a, n)) / (Q::one() + integer(3) * power_q(&a, n))
        };
        let mut signs = String::new();
        let mut first_positive = None;
        for t in 1..=20 {
            let matrix_value = curvature_matrix(&kernel, &field, t);
            let closed_value = integer(2) * closed(t) - closed(2 * t);
            assert!(matrix_value == closed_value);
            if matrix_value.is_positive() && first_positive.is_none() {
                first_positive = Some(t);
            }
            signs.push(if matrix_value.is_positive() { '+' } else { '-' });
        }
        println!("Potts a = {a}: signs t = 1..20: {signs}; first positive t = {}", first_positive.unwrap());
    }
}

fn main() {
    let (delta, eta2, eta60) = r71_constants();
    r71_example(&delta, &eta2, &eta60);
    r70_controls();
    println!("ALL ASSERTIONS PASSED");
}
