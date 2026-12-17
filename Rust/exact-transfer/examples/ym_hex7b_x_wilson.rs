//! YM-HEX7b: exact controls for hypothesis (X) of Hexagon v7, Theorem 114, in the two-dimensional
//! Z2 gauge theory with the factor-two straight-path map.
//!
//! Setting. Fine torus of even side N, links (site, direction), cube V' = links with base point in
//! x' + [0, n')^2, coarse links = products of the two links of a straight path between block
//! corners, T = coarse links whose path meets V', R = coarse plaquettes that contain a link of T.
//! A fine plaquette is "touched" when it contains a link of V'.
//!
//! Input used and not rederived here: on a two-dimensional torus the plaquettes of the Z2 Wilson
//! law are independent +-1 variables with mean tau = tanh(beta), conditioned on total product one,
//! and the two winding loops are independent of them. Given the coarse plaquettes outside R, the
//! fine plaquettes of R are therefore independent with mean tau, conditioned on their product z.
//!
//! X = coarse plaquettes of R, Y = untouched fine plaquettes of R. rho(z) is the second singular
//! value of the normalized joint table of (X, Y) given z: the norm of hypothesis (X) on
//! gauge-invariant functions for this cube and this coarse exterior.
//!
//! Sections: A geometry; B the reduction checked by enumeration of the fine plaquettes; C Haar
//! refinement, rho = 0 exactly; D rho as a function of the coupling and of the cube; E the averaged
//! form for functions of one coarse plaquette; F a hidden-sign law for which rho tends to one.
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

/// One coarse plaquette of R: its fine plaquettes, touched first.
#[derive(Clone)]
struct CoarsePlaquette {
    touched: usize,
    untouched: usize,
}

struct Region {
    plaquettes: Vec<CoarsePlaquette>,
    touched_total: usize,
    components: usize,
    touched_outside: usize,
}

/// R for the cube with base point `base` and side `side` on the fine torus of side `fine_side`.
fn region(fine_side: i64, base: (i64, i64), side: i64) -> Region {
    assert!(fine_side % 2 == 0 && fine_side >= 2 * side + 4);
    let wrap = |v: i64| ((v % fine_side) + fine_side) % fine_side;
    let in_cube = |x: i64, y: i64| wrap(x - base.0) < side && wrap(y - base.1) < side;
    // Fine plaquette (x, y): links (x,y,0), (x+1,y,1), (x,y+1,0), (x,y,1).
    let touched = |x: i64, y: i64| in_cube(x, y) || in_cube(x + 1, y) || in_cube(x, y + 1);
    // Coarse link (x, y, d): path (x,y,d), (x+e_d,d).
    let in_t = |x: i64, y: i64, d: usize| {
        let (x2, y2) = if d == 0 { (x + 1, y) } else { (x, y + 1) };
        in_cube(x, y) || in_cube(x2, y2)
    };
    // Coarse plaquette (x, y): coarse links (x,y,0), (x+2,y,1), (x,y+2,0), (x,y,1).
    let in_r = |x: i64, y: i64| in_t(x, y, 0) || in_t(x + 2, y, 1) || in_t(x, y + 2, 0) || in_t(x, y, 1);
    let coarse_side = fine_side / 2;
    let mut index = vec![usize::MAX; (coarse_side * coarse_side) as usize];
    let mut plaquettes = Vec::new();
    let mut bases = Vec::new();
    let mut touched_total = 0;
    for cy in 0..coarse_side {
        for cx in 0..coarse_side {
            let (x, y) = (2 * cx, 2 * cy);
            if !in_r(x, y) {
                continue;
            }
            let count = [(0, 0), (1, 0), (0, 1), (1, 1)].iter().filter(|(i, j)| touched(x + i, y + j)).count();
            index[(cy * coarse_side + cx) as usize] = plaquettes.len();
            plaquettes.push(CoarsePlaquette { touched: count, untouched: 4 - count });
            bases.push((cx, cy));
            touched_total += count;
        }
    }
    // Touched fine plaquettes that lie in a coarse plaquette outside R.
    let mut touched_outside = 0;
    for y in 0..fine_side {
        for x in 0..fine_side {
            if touched(x, y) && !in_r(x - x % 2, y - y % 2) {
                touched_outside += 1;
            }
        }
    }
    // Components of R under "share a link of T".
    let cw = |v: i64| ((v % coarse_side) + coarse_side) % coarse_side;
    let at = |cx: i64, cy: i64| index[(cw(cy) * coarse_side + cw(cx)) as usize];
    let mut label = vec![usize::MAX; plaquettes.len()];
    let mut components = 0;
    for start in 0..plaquettes.len() {
        if label[start] != usize::MAX {
            continue;
        }
        let mut stack = vec![start];
        label[start] = components;
        while let Some(current) = stack.pop() {
            let (cx, cy) = bases[current];
            let (x, y) = (2 * cx, 2 * cy);
            // (link in T, neighbor across that link)
            let neighbors = [
                (in_t(x, y, 0), at(cx, cy - 1)),
                (in_t(x, y + 2, 0), at(cx, cy + 1)),
                (in_t(x, y, 1), at(cx - 1, cy)),
                (in_t(x + 2, y, 1), at(cx + 1, cy)),
            ];
            for (shared, other) in neighbors {
                if shared && other != usize::MAX && label[other] == usize::MAX {
                    label[other] = components;
                    stack.push(other);
                }
            }
        }
        components += 1;
    }
    Region { plaquettes, touched_total, components, touched_outside }
}

/// Unnormalized joint weights of (X, E) given the product z of all coarse plaquettes of R, where
/// E_P is the product of the untouched fine plaquettes of P (one coordinate for each P that has
/// any). Weight = prod_P (1 + tau^touched x_P e_P)(1 + tau^untouched e_P).
fn reduced_table<Number>(region: &[CoarsePlaquette], z: i32, power: &dyn Fn(usize) -> Number, one: &Number) -> Vec<Vec<Number>>
where
    Number: Clone + std::ops::Mul<Output = Number> + std::ops::Add<Output = Number> + std::ops::Sub<Output = Number>,
{
    let count = region.len();
    let with_exterior: Vec<usize> = (0..count).filter(|&p| region[p].untouched > 0).collect();
    let mut table = Vec::with_capacity(1 << (count - 1));
    for x_bits in 0u64..(1 << (count - 1)) {
        let mut x = vec![1i32; count];
        let mut product = 1;
        for (p, value) in x.iter_mut().enumerate().take(count - 1) {
            *value = if (x_bits >> p) & 1 == 1 { -1 } else { 1 };
            product *= *value;
        }
        x[count - 1] = z * product;
        let mut row = Vec::with_capacity(1 << with_exterior.len());
        for e_bits in 0u64..(1 << with_exterior.len()) {
            let mut weight = one.clone();
            let mut slot = 0;
            for (p, plaquette) in region.iter().enumerate() {
                let e = if plaquette.untouched > 0 {
                    let value = if (e_bits >> slot) & 1 == 1 { -1 } else { 1 };
                    slot += 1;
                    value
                } else {
                    1
                };
                let a = power(plaquette.touched);
                weight = weight * if x[p] * e == 1 { one.clone() + a } else { one.clone() - a };
                if plaquette.untouched > 0 {
                    let b = power(plaquette.untouched);
                    weight = weight * if e == 1 { one.clone() + b } else { one.clone() - b };
                }
            }
            row.push(weight);
        }
        table.push(row);
    }
    table
}

/// Joint weights of (X, Y) by enumeration of the fine plaquettes of R with product z. Y lists the
/// untouched fine plaquettes one by one. `weight` maps (values of the fine plaquettes, grouped by
/// coarse plaquette) to the unnormalized weight.
fn enumerated_table(region: &[CoarsePlaquette], z: i32, weight: &dyn Fn(&[Vec<i32>]) -> Q) -> Vec<Vec<Q>> {
    let count = region.len();
    let untouched_total: usize = region.iter().map(|p| p.untouched).sum();
    let mut table = vec![vec![Q::zero(); 1 << untouched_total]; 1 << (count - 1)];
    let fine_total = 4 * count;
    for bits in 0u64..(1 << fine_total) {
        let mut spins = Vec::with_capacity(count);
        let mut product = 1;
        for p in 0..count {
            let group: Vec<i32> = (0..4).map(|k| if (bits >> (4 * p + k)) & 1 == 1 { -1 } else { 1 }).collect();
            product *= group.iter().product::<i32>();
            spins.push(group);
        }
        if product != z {
            continue;
        }
        let mut x_bits = 0usize;
        for (p, group) in spins.iter().enumerate().take(count - 1) {
            if group.iter().product::<i32>() == -1 {
                x_bits |= 1 << p;
            }
        }
        let mut y_bits = 0usize;
        let mut slot = 0;
        for (p, group) in spins.iter().enumerate() {
            // The untouched fine plaquettes are the last ones of each group.
            for value in group.iter().skip(region[p].touched) {
                if *value == -1 {
                    y_bits |= 1 << slot;
                }
                slot += 1;
            }
        }
        table[x_bits][y_bits] += weight(&spins);
    }
    table
}

/// Collapse Y (untouched fine plaquettes one by one) to E (their product in each coarse plaquette).
fn collapse(region: &[CoarsePlaquette], table: &[Vec<Q>]) -> Vec<Vec<Q>> {
    let with_exterior: Vec<usize> = (0..region.len()).filter(|&p| region[p].untouched > 0).collect();
    let mut result = vec![vec![Q::zero(); 1 << with_exterior.len()]; table.len()];
    for (x, row) in table.iter().enumerate() {
        for (y_bits, value) in row.iter().enumerate() {
            let mut e_bits = 0usize;
            let mut slot = 0;
            for (k, &p) in with_exterior.iter().enumerate() {
                let mut product = 1;
                for _ in 0..region[p].untouched {
                    if (y_bits >> slot) & 1 == 1 {
                        product = -product;
                    }
                    slot += 1;
                }
                if product == -1 {
                    e_bits |= 1 << k;
                }
            }
            result[x][e_bits] += value;
        }
    }
    result
}

/// Square of the second singular value of the normalized table p(x,y)/sqrt(p(x)p(y)).
fn rho_squared(table: &[Vec<f64>]) -> f64 {
    let rows = table.len();
    let columns = table[0].len();
    let total: f64 = table.iter().map(|row| row.iter().sum::<f64>()).sum();
    let px: Vec<f64> = table.iter().map(|row| row.iter().sum::<f64>() / total).collect();
    let mut py = vec![0.0; columns];
    for row in table {
        for (y, value) in row.iter().enumerate() {
            py[y] += value / total;
        }
    }
    // Gram matrix on the Y side, G = B^T B with B = p(x,y)/sqrt(p(x)p(y)); its top eigenvalue is one
    // with eigenvector sqrt(p(y)).
    let mut gram = vec![0.0; columns * columns];
    for (x, row) in table.iter().enumerate() {
        if px[x] <= 0.0 {
            continue;
        }
        let scaled: Vec<f64> = (0..columns).map(|y| if py[y] > 0.0 { row[y] / total / (px[x] * py[y]).sqrt() } else { 0.0 }).collect();
        for a in 0..columns {
            if scaled[a] == 0.0 {
                continue;
            }
            for b in 0..columns {
                gram[a * columns + b] += scaled[a] * scaled[b];
            }
        }
    }
    let _ = rows;
    let top: Vec<f64> = py.iter().map(|v| v.sqrt()).collect();
    let deflate = |vector: &mut Vec<f64>| {
        let overlap: f64 = vector.iter().zip(&top).map(|(a, b)| a * b).sum();
        for (v, t) in vector.iter_mut().zip(&top) {
            *v -= overlap * t;
        }
    };
    let mut vector: Vec<f64> = (0..columns).map(|y| ((y * 2654435761usize) % 1000) as f64 / 1000.0 - 0.37).collect();
    let mut value = 0.0;
    for _ in 0..200000 {
        deflate(&mut vector);
        let norm = vector.iter().map(|v| v * v).sum::<f64>().sqrt();
        if norm < 1e-300 {
            return 0.0;
        }
        for v in vector.iter_mut() {
            *v /= norm;
        }
        let mut next: Vec<f64> = (0..columns).map(|a| (0..columns).map(|b| gram[a * columns + b] * vector[b]).sum()).collect();
        deflate(&mut next);
        let new_value = next.iter().map(|v| v * v).sum::<f64>().sqrt();
        let done = (new_value - value).abs() <= 1e-13 * new_value.max(1e-30);
        value = new_value;
        vector = next;
        if done {
            break;
        }
    }
    value
}

/// Correlation ratio of one coarse plaquette without the product constraint:
/// tau^(2 touched) (1 - tau^(2 untouched)) / (1 - tau^8).
fn single_ratio(tau: &Q, plaquette: &CoarsePlaquette) -> Q {
    let one = Q::one();
    qpow(tau, 2 * plaquette.touched) * (&one - qpow(tau, 2 * plaquette.untouched)) / (&one - qpow(tau, 8))
}

/// For the function x_P of one coarse plaquette, given z: (Var(x_P | G), Var(E[x_P | F] | G)).
/// m1 = E[x_P | z]; c(h) = E[product of the touched of P | product h of all touched].
fn one_plaquette_terms(tau: &Q, region: &Region, plaquette: &CoarsePlaquette, z: i32) -> (Q, Q) {
    let one = Q::one();
    let sign = |s: i32| qi(s as i64);
    let fine_total = 4 * region.plaquettes.len();
    let touched_total = region.touched_total;
    let untouched_total = fine_total - touched_total;
    let m1 = (qpow(tau, 4) + sign(z) * qpow(tau, fine_total - 4)) / (&one + sign(z) * qpow(tau, fine_total));
    let mut second = Q::zero();
    for h in [1i32, -1] {
        let c = (qpow(tau, plaquette.touched) + sign(h) * qpow(tau, touched_total - plaquette.touched))
            / (&one + sign(h) * qpow(tau, touched_total));
        let probability = (&one + sign(h) * qpow(tau, touched_total)) * (&one + sign(z * h) * qpow(tau, untouched_total))
            / (qi(2) * (&one + sign(z) * qpow(tau, fine_total)));
        second += probability * &c * &c;
    }
    (&one - &m1 * &m1, second - &m1 * &m1)
}

fn main() {
    let mut checks = Checks { failed: 0, passed: 0 };
    let classes = [(0i64, 0i64), (1, 0), (0, 1), (1, 1)];

    println!("## A. Geometry: coarse plaquettes of R as (touched, untouched) fine plaquettes");
    let mut structural = true;
    for side in [2i64, 3, 4, 5, 6, 8] {
        for base in classes {
            let found = region(2 * side + 4, base, side);
            structural &= found.components == 1 && found.touched_outside == 0 && found.plaquettes.iter().all(|p| p.touched >= 1);
            let mut histogram = [0usize; 5];
            for p in &found.plaquettes {
                histogram[p.untouched] += 1;
            }
            println!(
                "  n' = {side}, base {:?}: |R| = {:2}, touched fine = {:3}; coarse plaquettes with 0,1,2,3 untouched: {} {} {} {}",
                base,
                found.plaquettes.len(),
                found.touched_total,
                histogram[0],
                histogram[1],
                histogram[2],
                histogram[3]
            );
        }
    }
    checks.check(structural, "every touched fine plaquette lies in R; R is one component under shared links of T; each has a touched one");

    println!("\n## B. The reduction to (x_P, e_P), checked by enumeration of the fine plaquettes (n' = 2)");
    for base in classes {
        let found = region(8, base, 2);
        if 4 * found.plaquettes.len() > 20 {
            println!("  base {:?}: {} fine plaquettes, enumeration skipped", base, 4 * found.plaquettes.len());
            continue;
        }
        let mut all = true;
        for tau in [qr(1, 2), qr(9, 10)] {
            for z in [1, -1] {
                let weight = |spins: &[Vec<i32>]| {
                    let mut w = Q::one();
                    for group in spins {
                        for &s in group {
                            w *= Q::one() + qi(s as i64) * &tau;
                        }
                    }
                    w
                };
                let direct = collapse(&found.plaquettes, &enumerated_table(&found.plaquettes, z, &weight));
                let power = |k: usize| qpow(&tau, k);
                let reduced = reduced_table(&found.plaquettes, z, &power, &Q::one());
                let direct_total: Q = direct.iter().flatten().sum();
                let reduced_total: Q = reduced.iter().flatten().sum();
                for (row_d, row_r) in direct.iter().zip(&reduced) {
                    for (d, r) in row_d.iter().zip(row_r) {
                        all &= d * &reduced_total == r * &direct_total;
                    }
                }
            }
        }
        checks.check(all, &format!("base {:?}: enumerated law of (X, E) equals the product formula, tau = 1/2 and 9/10, z = +1 and -1", base));
    }

    println!("\n## C. Haar refinement: fine plaquettes uniform given each coarse plaquette (n' = 2)");
    for base in classes {
        let found = region(8, base, 2);
        if 4 * found.plaquettes.len() > 20 {
            continue;
        }
        let kappa = qr(3, 5);
        let mut all = true;
        for z in [1, -1] {
            let weight = |spins: &[Vec<i32>]| {
                let mut w = Q::one();
                for group in spins {
                    w *= Q::one() + qi(group.iter().product::<i32>() as i64) * &kappa;
                }
                w
            };
            let table = enumerated_table(&found.plaquettes, z, &weight);
            let total: Q = table.iter().flatten().sum();
            let px: Vec<Q> = table.iter().map(|row| row.iter().sum()).collect();
            let mut py = vec![Q::zero(); table[0].len()];
            for row in &table {
                for (y, value) in row.iter().enumerate() {
                    py[y] += value;
                }
            }
            for (x, row) in table.iter().enumerate() {
                for (y, value) in row.iter().enumerate() {
                    all &= value * &total == &px[x] * &py[y];
                }
            }
        }
        checks.check(all, &format!("base {:?}: the joint law of (X, Y) is a product, so rho = 0 exactly (coarse tilt 3/5, both z)", base));
    }

    println!("\n## D. rho^2 for one cube: sup over z of the second singular value squared");
    println!("  columns: tau; then for each class of the base point: rho^2 (numerical) | max over P of the one-plaquette ratio (exact formula, no constraint)");
    let couplings = [qr(1, 100), qr(1, 10), qr(1, 2), qr(9, 10), qr(99, 100), qr(999, 1000)];
    let mut small = true;
    let mut monotone = true;
    let mut weak_limits = Vec::new();
    for side in [2i64, 3, 4] {
        println!("  n' = {side}");
        let mut last = [0.0f64; 4];
        for tau in &couplings {
            let tau_f = to_f64(tau);
            let mut line = format!("    tau = {:>8}:", show(tau));
            for (slot, base) in classes.iter().enumerate() {
                let found = region(2 * side + 4, *base, side);
                let power = |k: usize| tau_f.powi(k as i32);
                let mut best: f64 = 0.0;
                for z in [1, -1] {
                    best = best.max(rho_squared(&reduced_table(&found.plaquettes, z, &power, &1.0)));
                }
                let single = found.plaquettes.iter().map(|p| to_f64(&single_ratio(tau, p))).fold(0.0, f64::max);
                if tau_f <= 0.1 {
                    small &= best <= 1.0001 * tau_f * tau_f;
                }
                monotone &= best >= last[slot] - 1e-12;
                last[slot] = best;
                line += &format!("  {best:.6} | {single:.6}");
            }
            println!("{line}");
        }
        let top = last.iter().cloned().fold(0.0, f64::max);
        println!("    largest over the four classes at tau = 999/1000: {top:.6}");
        weak_limits.push(top);
    }
    checks.check(small, "rho^2 <= tau^2 (1 + 1e-4) for tau <= 1/10 in every case computed");
    checks.check(monotone, "rho^2 does not decrease along the six couplings in any case computed");
    checks.check(
        weak_limits.iter().all(|v| *v > 0.75 && *v < 0.81),
        "at tau = 999/1000 the largest rho^2 over the four classes lies between 0.75 and 0.81 for n' = 2, 3, 4: bounded below one, not small",
    );
    {
        // Exact one-plaquette ratios and their limits.
        let p22 = CoarsePlaquette { touched: 2, untouched: 2 };
        let p13 = CoarsePlaquette { touched: 1, untouched: 3 };
        let p31 = CoarsePlaquette { touched: 3, untouched: 1 };
        let tau = qr(1, 2);
        checks.check(single_ratio(&tau, &p22) == qr(1, 17), "one-plaquette ratio (2,2) at tau = 1/2 is tau^4/(1+tau^4) = 1/17");
        let near = qr(999_999, 1_000_000);
        let close = |plaquette: &CoarsePlaquette, limit: f64| (to_f64(&single_ratio(&near, plaquette)) - limit).abs() < 1e-5;
        checks.check(close(&p22, 0.5) && close(&p13, 0.75) && close(&p31, 0.25), "as tau -> 1 the ratio tends to untouched/4: 1/2, 3/4, 1/4");
    }

    println!("\n## E. Averaged form for functions of one coarse plaquette");
    println!("  ratio(n') = sum over cube positions of Var(E[x_P | F] | G) / sum of Var(x_P | G), z averaged with weight (1 + z tau^M)/2");
    {
        // The closed form against the tables, n' = 2 and 4.
        let tau = qr(9, 10);
        let mut all = true;
        for side in [2i64, 4] {
            for base in classes {
                let found = region(2 * side + 4, base, side);
                let power = |k: usize| qpow(&tau, k);
                for z in [1, -1] {
                    let table = reduced_table(&found.plaquettes, z, &power, &Q::one());
                    let total: Q = table.iter().flatten().sum();
                    let count = found.plaquettes.len();
                    for (p, plaquette) in found.plaquettes.iter().enumerate() {
                        let value = |x_bits: usize| -> i64 {
                            if p < count - 1 {
                                if (x_bits >> p) & 1 == 1 { -1 } else { 1 }
                            } else {
                                let ones = (x_bits as u64).count_ones() as i64;
                                z as i64 * if ones % 2 == 1 { -1 } else { 1 }
                            }
                        };
                        let mut mean = Q::zero();
                        let mut second = Q::zero();
                        for y in 0..table[0].len() {
                            let mut column = Q::zero();
                            let mut weighted = Q::zero();
                            for (x_bits, row) in table.iter().enumerate() {
                                column += &row[y];
                                weighted += qi(value(x_bits)) * &row[y];
                            }
                            mean += &weighted;
                            if !column.is_zero() {
                                second += &weighted * &weighted / &column;
                            }
                        }
                        let mean = mean / &total;
                        let second = second / &total;
                        let (variance, leak) = one_plaquette_terms(&tau, &found, plaquette, z);
                        all &= variance == Q::one() - &mean * &mean && leak == second - &mean * &mean;
                    }
                }
            }
        }
        checks.check(all, "closed forms for Var(x_P | G) and Var(E[x_P | F] | G) equal the tables, n' = 2 and 4, tau = 9/10");
    }
    let mut previous: Vec<f64> = Vec::new();
    let mut decreasing = true;
    for tau in [qr(1, 2), qr(9, 10), qr(999, 1000)] {
        let mut line = format!("  tau = {:>8}:", show(&tau));
        let mut current = Vec::new();
        for side in [2i64, 4, 8, 16, 32] {
            let mut leak_sum = Q::zero();
            let mut variance_sum = Q::zero();
            for base in classes {
                let found = region(2 * side + 4, base, side);
                let fine_total = 4 * found.plaquettes.len();
                let mut by_touched = [0i64; 5];
                for plaquette in &found.plaquettes {
                    by_touched[plaquette.touched] += 1;
                }
                for z in [1i32, -1] {
                    let weight = (Q::one() + qi(z as i64) * qpow(&tau, fine_total)) / qi(2);
                    for (touched, &multiplicity) in by_touched.iter().enumerate() {
                        if multiplicity == 0 {
                            continue;
                        }
                        let plaquette = CoarsePlaquette { touched, untouched: 4 - touched };
                        let (variance, leak) = one_plaquette_terms(&tau, &found, &plaquette, z);
                        leak_sum += &weight * leak * qi(multiplicity);
                        variance_sum += &weight * variance * qi(multiplicity);
                    }
                }
            }
            let ratio = to_f64(&(leak_sum / variance_sum));
            line += &format!("  n'={side}: {ratio:.5} (x n' = {:.3})", ratio * side as f64);
            current.push(ratio);
        }
        println!("{line}");
        decreasing &= current.windows(2).all(|w| w[1] < w[0]);
        previous = current;
    }
    checks.check(decreasing, "the averaged one-plaquette ratio decreases with n' at each coupling");
    checks.check(
        previous.last().is_some_and(|v| *v < 0.06) && previous.iter().zip([2.0, 4.0, 8.0, 16.0, 32.0]).all(|(v, n)| v * n < 2.0),
        "at tau = 999/1000 it is below 2/n' for n' = 2, ..., 32 and below 0.06 at n' = 32, while rho^2 for one cube is near 3/4",
    );

    println!("  the sum of all coarse plaquettes of R (the function F = total coarse action), from the tables:");
    {
        let mut ratios = Vec::new();
        for tau in [qr(9, 10), qr(999, 1000)] {
            let mut line = format!("  tau = {:>8}:", show(&tau));
            for side in [2i64, 3, 4] {
                let mut leak_sum = Q::zero();
                let mut variance_sum = Q::zero();
                for base in classes {
                    let found = region(2 * side + 4, base, side);
                    let count = found.plaquettes.len();
                    let power = |k: usize| qpow(&tau, k);
                    for z in [1i32, -1] {
                        let table = reduced_table(&found.plaquettes, z, &power, &Q::one());
                        let total: Q = table.iter().flatten().sum();
                        // g(x) = sum of the coarse plaquettes.
                        let value = |x_bits: usize| -> i64 {
                            let ones = (x_bits as u64).count_ones() as i64;
                            let last = z as i64 * if ones % 2 == 1 { -1 } else { 1 };
                            (count as i64 - 1) - 2 * ones + last
                        };
                        let mut mean = Q::zero();
                        let mut square = Q::zero();
                        let mut second = Q::zero();
                        for (x_bits, row) in table.iter().enumerate() {
                            let row_sum: Q = row.iter().sum();
                            mean += qi(value(x_bits)) * &row_sum;
                            square += qi(value(x_bits) * value(x_bits)) * &row_sum;
                        }
                        for y in 0..table[0].len() {
                            let mut column = Q::zero();
                            let mut weighted = Q::zero();
                            for (x_bits, row) in table.iter().enumerate() {
                                column += &row[y];
                                weighted += qi(value(x_bits)) * &row[y];
                            }
                            if !column.is_zero() {
                                second += &weighted * &weighted / &column;
                            }
                        }
                        let mean = mean / &total;
                        let weight = (Q::one() + qi(z as i64) * qpow(&tau, 4 * count)) / qi(2);
                        variance_sum += &weight * (square / &total - &mean * &mean);
                        leak_sum += &weight * (second / &total - &mean * &mean);
                    }
                }
                let ratio = to_f64(&(leak_sum / variance_sum));
                line += &format!("  n'={side}: {ratio:.5}");
                ratios.push(ratio);
            }
            println!("{line}");
        }
        checks.check(ratios.iter().all(|v| *v < 0.75), "for the total coarse action the ratio is below 3/4 in each case computed");
    }

    println!("\n## F. A hidden-sign law: fine plaquettes with mean (sign) tau in three of the four places of each coarse plaquette");
    println!("  lower bound for rho^2 at a balanced coarse exterior when the fine exterior determines the sign: E[(E[sign | X])^2], |R| coarse plaquettes of mean (sign) tau^4");
    {
        let kappa = qpow(&qr(9, 10), 4);
        let p = (Q::one() + &kappa) / qi(2);
        let q = (Q::one() - &kappa) / qi(2);
        let mut values = Vec::new();
        for count in [3usize, 8, 15, 24, 99] {
            let mut total = Q::zero();
            let mut binomial = Q::one();
            for k in 0..=count {
                let a = qpow(&p, k) * qpow(&q, count - k);
                let b = qpow(&q, k) * qpow(&p, count - k);
                let difference = &a - &b;
                total += &binomial * &difference * &difference / (qi(2) * (&a + &b));
                binomial = binomial * qi((count - k) as i64) / qi(k as i64 + 1);
            }
            values.push(to_f64(&total));
            println!("  tau = 9/10, |R| = {count:3}: {:.6}", to_f64(&total));
        }
        checks.check(values.windows(2).all(|w| w[1] > w[0]) && values[4] > 0.999, "the bound increases with |R| and exceeds 0.999 at |R| = 99");
    }

    println!();
    if checks.failed == 0 {
        println!("ALL {} CHECKS PASSED", checks.passed);
    } else {
        println!("{} CHECKS FAILED", checks.failed);
        std::process::exit(1);
    }
}
