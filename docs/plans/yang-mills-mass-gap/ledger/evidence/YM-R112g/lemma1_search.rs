// Search for a counterexample to YM-R112 Lemma 1.
//
// A model is counted only if, in each of the four directions, Z is the trace of the
// powers of a self-adjoint nonnegative operator, and Z is symmetric under all
// permutations of the sides. Constructions:
//   * gas and flat gas (tensor products of diagonal blocks; integer multiplicities);
//   * volume, surface, line and pair terms with integer bases (one eigenvalue, or an
//     integer multiplicity of eigenvalue 1 for a term that does not depend on a side);
//   * orbits of integer-base monomials m * a^x * b^y * c^u * d^v;
//   * symmetrized anisotropic gases;
//   * positive-integer mixtures of the above.
//
// The exchange identity is algebraic and is checked as a sanity test. A ratio above 1,
// on a model that passes the trace checks built into the construction, refutes the lemma.
//
// Build and run from this directory:
//   rustc -O lemma1_search.rs -o /tmp/lemma1_search && /tmp/lemma1_search

use std::f64;

fn log_sum_exp(terms: &[f64]) -> f64 {
    let mut m = f64::NEG_INFINITY;
    for &t in terms {
        if t > m {
            m = t;
        }
    }
    if !m.is_finite() {
        return m;
    }
    let mut s = 0.0;
    for &t in terms {
        s += (t - m).exp();
    }
    m + s.ln()
}

fn lse2(a: f64, b: f64) -> f64 {
    if a < b {
        lse2(b, a)
    } else if !a.is_finite() {
        a
    } else {
        a + (b - a).exp().ln_1p()
    }
}

// ---------- closed forms ----------

fn f_gas(x: [f64; 4], u: f64) -> f64 {
    let v: f64 = x.iter().product();
    let mut s = 0.0;
    for &xi in &x {
        s += (v / xi) * u.powf(xi).ln_1p();
    }
    s
}

fn f_flat(x: [f64; 4], d: f64) -> f64 {
    // log d * sum of the four triple products. Single eigenvalue in each direction,
    // multiplicity d^{product of the other three sides}.
    let mut t = 0.0;
    for i in 0..4 {
        let mut p = 1.0;
        for j in 0..4 {
            if j != i {
                p *= x[j];
            }
        }
        t += p;
    }
    t * d.ln()
}

fn f_volume(x: [f64; 4], r: f64) -> f64 {
    x.iter().product::<f64>() * r.ln()
}

fn f_surface(x: [f64; 4], r: f64, d: f64) -> f64 {
    // R^V + 2 sum_{i<j} D^{x_i x_j}. Integer R, D => integer multiplicities.
    let v: f64 = x.iter().product();
    let mut terms = vec![v * r.ln()];
    for i in 0..4 {
        for j in (i + 1)..4 {
            terms.push(2.0_f64.ln() + x[i] * x[j] * d.ln());
        }
    }
    log_sum_exp(&terms)
}

fn f_lines(x: [f64; 4], base: f64) -> f64 {
    // sum_i base^{x_i}. Constant in the other directions, integer multiplicity if base is an integer.
    let mut terms = Vec::with_capacity(4);
    for &xi in &x {
        terms.push(xi * base.ln());
    }
    log_sum_exp(&terms)
}

fn f_pairs_only(x: [f64; 4], base: f64) -> f64 {
    let mut terms = Vec::new();
    for i in 0..4 {
        for j in (i + 1)..4 {
            terms.push(x[i] * x[j] * base.ln());
        }
    }
    log_sum_exp(&terms)
}

fn f_area_pair(x: [f64; 4], p: f64, q: f64, a: f64) -> f64 {
    // Symmetrization of (P^{x y} + Q^{x y}) A^{x y u v} over the three pairings of four axes.
    // Each pairing is a trace in every direction (integer multiplicity P^{xy}±... is not needed:
    // the sum P^{xy} A^{xyuv} + Q^{xy} A^{xyuv} has two eigenvalues in the large directions and
    // integer multiplicity P^{xy}+Q^{xy} in a transverse direction). Sum of the three pairings
    // preserves both properties.
    let ln_p = p.ln();
    let ln_q = q.ln();
    let ln_a = a.ln();
    let pairings = [(0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2)];
    let mut terms = Vec::with_capacity(6);
    for &(i, j, k, l) in &pairings {
        let area = x[i] * x[j];
        let vol = x[i] * x[j] * x[k] * x[l];
        terms.push(area * ln_p + vol * ln_a);
        terms.push(area * ln_q + vol * ln_a);
    }
    log_sum_exp(&terms)
}

fn f_aniso_gas(x: [f64; 4], u: [f64; 4]) -> f64 {
    let v: f64 = x.iter().product();
    let mut s = 0.0;
    for i in 0..4 {
        s += (v / x[i]) * u[i].powf(x[i]).ln_1p();
    }
    s
}

fn permutations() -> Vec<[usize; 4]> {
    let mut out = Vec::new();
    let mut p = [0usize, 1, 2, 3];
    fn rec(p: &mut [usize; 4], k: usize, out: &mut Vec<[usize; 4]>) {
        if k == 4 {
            out.push(*p);
            return;
        }
        for i in k..4 {
            p.swap(k, i);
            rec(p, k + 1, out);
            p.swap(k, i);
        }
    }
    rec(&mut p, 0, &mut out);
    out
}

fn f_sym_aniso(x: [f64; 4], u: [f64; 4], perms: &[[usize; 4]]) -> f64 {
    let mut acc = f64::NEG_INFINITY;
    for perm in perms {
        let y = [x[perm[0]], x[perm[1]], x[perm[2]], x[perm[3]]];
        // The parameters stay tied to coordinate slots of y after we permute the sides
        // of the original x, which is the same as permuting which parameter sits on which side.
        acc = lse2(acc, f_aniso_gas(y, u));
    }
    acc
}

#[derive(Clone)]
struct Mono {
    // log coefficient + sum x_i * log r_i. r_i >= 1 integers, coefficient >= 1 integer.
    log_m: f64,
    log_r: [f64; 4],
}

fn f_monos(x: [f64; 4], monos: &[Mono]) -> f64 {
    let mut terms = Vec::with_capacity(monos.len());
    for m in monos {
        let mut t = m.log_m;
        for i in 0..4 {
            t += x[i] * m.log_r[i];
        }
        terms.push(t);
    }
    log_sum_exp(&terms)
}

fn orbit_monos(proto: &[(u32, [u32; 4])], perms: &[[usize; 4]]) -> Vec<Mono> {
    let mut out = Vec::new();
    for &(m, r) in proto {
        for perm in perms {
            let mut rr = [0u32; 4];
            for i in 0..4 {
                rr[i] = r[perm[i]];
            }
            // Skip a zero base: 0^x = 0 for x > 0.
            if rr.iter().any(|&z| z == 0) {
                continue;
            }
            out.push(Mono {
                log_m: (m as f64).ln(),
                log_r: [
                    (rr[0] as f64).ln(),
                    (rr[1] as f64).ln(),
                    (rr[2] as f64).ln(),
                    (rr[3] as f64).ln(),
                ],
            });
        }
    }
    out
}

// ---------- costs and the lemma ratio ----------

fn doubled(x: [f64; 4], i: usize) -> [f64; 4] {
    let mut y = x;
    y[i] *= 2.0;
    y
}

struct Stats {
    max_ratio: f64,
    max_ratio_pos: f64, // a + b >= 1
    max_power: f64,     // Q / (2^{a+b} kappa)
    where_ratio: String,
    where_pos: String,
    where_power: String,
    max_fact: f64,
    n_models: u64,
    n_skipped: u64,
}

impl Stats {
    fn new() -> Self {
        Self {
            max_ratio: 0.0,
            max_ratio_pos: 0.0,
            max_power: 0.0,
            where_ratio: String::new(),
            where_pos: String::new(),
            where_power: String::new(),
            max_fact: 0.0,
            n_models: 0,
            n_skipped: 0,
        }
    }
}

fn consider(stats: &mut Stats, name: &str, f: &dyn Fn([f64; 4]) -> f64, ns: &[f64], ab_max: u32) {
    stats.n_models += 1;
    let mut local_max = 0.0;
    let mut local_where = String::new();
    let mut any = false;
    for &n in ns {
        let x00 = [n, 2.0 * n, 2.0 * n, 2.0 * n];
        let kappa = 2.0 * f(x00) - f(doubled(x00, 0));
        if !kappa.is_finite() || kappa <= 1e-8 {
            stats.n_skipped += 1;
            continue;
        }
        any = true;
        // Sanity: nonnegativity, monotonicity, exchange, on a few boxes.
        for a in 0..=ab_max {
            for b in 0..=ab_max {
                let l3 = 2f64.powi(a as i32 + 1) * n;
                let l4 = 2f64.powi(b as i32 + 1) * n;
                let x = [n, 2.0 * n, l3, l4];
                let fx = f(x);
                if !fx.is_finite() {
                    stats.n_skipped += 1;
                    any = false;
                    break;
                }
                let scale = fx.abs().max(1.0);
                for i in 0..4 {
                    let pi = 2.0 * fx - f(doubled(x, i));
                    stats.max_fact = stats.max_fact.max((-pi) / scale);
                    let mono = (2.0 * f(doubled(x, i)) - f(doubled(doubled(x, i), i))) - pi;
                    stats.max_fact = stats.max_fact.max(mono / scale);
                    for j in 0..4 {
                        if i == j {
                            continue;
                        }
                        let lhs = 2.0 * f(doubled(x, j)) - f(doubled(doubled(x, j), i));
                        let rhs = 2.0 * pi - 2.0 * (2.0 * fx - f(doubled(x, j)))
                            + (2.0 * f(doubled(x, i)) - f(doubled(doubled(x, i), j)));
                        stats.max_fact = stats.max_fact.max((lhs - rhs).abs() / scale);
                    }
                }
                let q = 2.0 * fx - f(doubled(x, 0));
                let bound = (2f64.powi(a as i32 + 1) - 1.0) * (2f64.powi(b as i32 + 1) - 1.0) * kappa;
                let ratio = q / bound;
                let power = q / (2f64.powi((a + b) as i32) * kappa);
                if ratio > local_max {
                    local_max = ratio;
                    local_where = format!(
                        "{} n={} a={} b={} ratio={:.6} power={:.6} kappa={:.3e}",
                        name, n, a, b, ratio, power, kappa
                    );
                }
                if ratio > stats.max_ratio {
                    stats.max_ratio = ratio;
                    stats.where_ratio = local_where.clone();
                }
                if a + b >= 1 && ratio > stats.max_ratio_pos {
                    stats.max_ratio_pos = ratio;
                    stats.where_pos = format!(
                        "{} n={} a={} b={} ratio={:.6} power={:.6}",
                        name, n, a, b, ratio, power
                    );
                }
                if power > stats.max_power {
                    stats.max_power = power;
                    stats.where_power = format!(
                        "{} n={} a={} b={} power={:.6} ratio={:.6}",
                        name, n, a, b, power, ratio
                    );
                }
            }
        }
    }
    if any && local_max > 1.0 + 1e-7 {
        println!("EXCEED {}", local_where);
    }
}

struct XorShift(u64);
impl XorShift {
    fn next(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        self.0 = x;
        x
    }
    fn gen(&mut self, n: u32) -> u32 {
        (self.next() % n as u64) as u32
    }
    fn unit(&mut self) -> f64 {
        (self.next() as f64) / (u64::MAX as f64)
    }
}

fn main() {
    let perms = permutations();
    assert_eq!(perms.len(), 24);
    let ns_named = [1.0_f64, 2.0, 4.0];
    let ns_rand = [1.0_f64, 2.0];
    let mut stats = Stats::new();

    // Named models, including the ones in the note.
    for &u in &[0.9_f64, 0.5, 0.1, 0.01] {
        let uu = u;
        consider(
            &mut stats,
            &format!("gas u={u}"),
            &move |x| f_gas(x, uu),
            &ns_named,
            4,
        );
    }
    for &d in &[2.0_f64, 3.0, 5.0] {
        let dd = d;
        consider(
            &mut stats,
            &format!("flat d={d}"),
            &move |x| f_flat(x, dd),
            &ns_named,
            4,
        );
    }
    for &r in &[1.5_f64, 2.0, 3.0] {
        let rr = r;
        consider(
            &mut stats,
            &format!("volume R={r}"),
            &move |x| f_volume(x, rr),
            &ns_named,
            4,
        );
    }
    for &(r, d) in &[(2.0_f64, 3.0), (4.0, 8.0), (3.0, 5.0), (100.0, 1000.0)] {
        consider(
            &mut stats,
            &format!("surface R={r} D={d}"),
            &move |x| f_surface(x, r, d),
            &ns_named,
            3,
        );
    }
    for &b in &[2.0_f64, 3.0, 5.0] {
        let bb = b;
        consider(
            &mut stats,
            &format!("lines base={b}"),
            &move |x| f_lines(x, bb),
            &ns_named,
            3,
        );
        consider(
            &mut stats,
            &format!("pairs base={b}"),
            &move |x| f_pairs_only(x, bb),
            &ns_named,
            3,
        );
    }
    for &(p, q, a) in &[(2.0_f64, 1.0, 2.0), (5.0, 1.0, 2.0), (3.0, 2.0, 2.0), (4.0, 1.0, 3.0)] {
        consider(
            &mut stats,
            &format!("area-pair P={p} Q={q} A={a}"),
            &move |x| f_area_pair(x, p, q, a),
            &ns_named,
            3,
        );
    }

    // Exact extensivity checks.
    {
        let x = [1.0, 2.0, 8.0, 4.0]; // a=2, b=1 if n=1: l3=2^{3}*1=8, l4=2^{2}*1=4
        let k = 2.0 * f_flat([1.0, 2.0, 2.0, 2.0], 2.0) - f_flat([2.0, 2.0, 2.0, 2.0], 2.0);
        let q = 2.0 * f_flat(x, 2.0) - f_flat(doubled(x, 0), 2.0);
        let power = q / (2f64.powi(2 + 1) * k);
        println!("flat-gas unit: Q/(2^{{a+b}} kappa) at (a,b)=(2,1) = {power:.12}");
        assert!((power - 1.0).abs() < 1e-9);
        let g = |x: [f64; 4]| f_gas(x, 0.5);
        let k = 2.0 * g([1.0, 2.0, 2.0, 2.0]) - g([2.0, 2.0, 2.0, 2.0]);
        let q = 2.0 * g(x) - g(doubled(x, 0));
        let power = q / (8.0 * k);
        println!("gas unit:     Q/(2^{{a+b}} kappa) at (a,b)=(2,1) = {power:.12}");
        assert!((power - 1.0).abs() < 1e-9);
    }

    // c(1/19)
    {
        let kappa: f64 = 1.0 / 19.0;
        let y = kappa.exp() - 1.0;
        let c = (2.0 / y).ln() - (1.0 + y * y).ln() - (17.0 / 25.0) * kappa;
        println!("c(1/19) = {c:.12}");
        println!("c(1/19)/2 = {:.12}", c / 2.0);
        // decreasing: sample the derivative formula
        let dc = -(kappa.exp()) / y - (2.0 * y * kappa.exp()) / (1.0 + y * y) - 17.0 / 25.0;
        println!("c'(1/19) = {dc:.12} (negative means decreasing)");
    }

    // Unbalanced gas: kappa = 1/80, Q(0,3) = 8 kappa.
    {
        println!(
            "unbalanced gas bookkeeping: Q(0,3)/kappa = 8, 8/80 = {}, 1/19 = {}",
            8.0 / 80.0,
            1.0 / 19.0
        );
    }

    // Random orbit models.
    let mut rng = XorShift(0x1121_209_u64);
    let bases = [1u32, 2, 3, 4, 5];
    for sample in 0..4000 {
        let nterm = 1 + rng.gen(3);
        let mut proto = Vec::new();
        for _ in 0..nterm {
            let m = 1 + rng.gen(4);
            let r = [
                bases[rng.gen(5) as usize],
                bases[rng.gen(5) as usize],
                bases[rng.gen(5) as usize],
                bases[rng.gen(5) as usize],
            ];
            proto.push((m, r));
        }
        let monos = orbit_monos(&proto, &perms);
        let label = format!("orbit#{sample}");
        consider(&mut stats, &label, &move |x| f_monos(x, &monos), &ns_rand, 3);
    }

    // Symmetrized anisotropic gases.
    for sample in 0..2000 {
        let u = [
            0.05 + 0.9 * rng.unit(),
            0.05 + 0.9 * rng.unit(),
            0.05 + 0.9 * rng.unit(),
            0.05 + 0.9 * rng.unit(),
        ];
        let label = format!("aniso#{sample}");
        let perms_c = perms.clone();
        consider(
            &mut stats,
            &label,
            &move |x| f_sym_aniso(x, u, &perms_c),
            &ns_rand,
            3,
        );
    }

    // Mixtures: gas + flat + volume + surface + an orbit, random positive weights, in log space
    // as an integer-weight sum approximated by real weights >= 1 (real weights that are not
    // integers are NOT multiplicities). Weights here are integers.
    for sample in 0..2000 {
        let wg = 1 + rng.gen(5);
        let wf = 1 + rng.gen(5);
        let wv = rng.gen(4);
        let ws = rng.gen(4);
        let u = 0.05 + 0.9 * rng.unit();
        let d = (2 + rng.gen(4)) as f64;
        let r = (2 + rng.gen(3)) as f64;
        let sbase = (2 + rng.gen(4)) as f64;
        let proto = vec![(
            1 + rng.gen(3),
            [
                bases[rng.gen(5) as usize],
                bases[rng.gen(5) as usize],
                bases[rng.gen(5) as usize],
                bases[rng.gen(5) as usize],
            ],
        )];
        let monos = orbit_monos(&proto, &perms);
        let label = format!("mix#{sample}");
        consider(
            &mut stats,
            &label,
            &move |x| {
                let mut terms = vec![
                    (wg as f64).ln() + f_gas(x, u),
                    (wf as f64).ln() + f_flat(x, d),
                ];
                if wv > 0 {
                    terms.push((wv as f64).ln() + f_volume(x, r));
                }
                if ws > 0 {
                    terms.push((ws as f64).ln() + f_surface(x, r, sbase));
                }
                terms.push(f_monos(x, &monos));
                log_sum_exp(&terms)
            },
            &ns_rand,
            2,
        );
    }

    // Hill climb on orbit multiplicities and bases to push the ratio at (a,b) = (2,2) and (3,1).
    let mut best_climb = 1.0_f64;
    let mut best_climb_where = String::from("(none above the gas)");
    for restart in 0..200 {
        let mut proto: Vec<(u32, [u32; 4])> = (0..3)
            .map(|_| {
                (
                    1 + rng.gen(5),
                    [
                        bases[rng.gen(5) as usize],
                        bases[rng.gen(5) as usize],
                        bases[rng.gen(5) as usize],
                        bases[rng.gen(5) as usize],
                    ],
                )
            })
            .collect();
        let mut monos = orbit_monos(&proto, &perms);
        let mut score = max_power_and_ratio(&monos);
        for _step in 0..40 {
            let mut trial = proto.clone();
            let which = rng.gen(trial.len() as u32) as usize;
            match rng.gen(3) {
                0 => trial[which].0 = 1 + rng.gen(6),
                1 => {
                    let k = rng.gen(4) as usize;
                    trial[which].1[k] = bases[rng.gen(5) as usize];
                }
                _ => {
                    trial[which].1 = [
                        bases[rng.gen(5) as usize],
                        bases[rng.gen(5) as usize],
                        bases[rng.gen(5) as usize],
                        bases[rng.gen(5) as usize],
                    ];
                }
            }
            let tmonos = orbit_monos(&trial, &perms);
            let tscore = max_power_and_ratio(&tmonos);
            if tscore.0 > score.0 || (tscore.0 == score.0 && tscore.1 > score.1) {
                proto = trial;
                monos = tmonos;
                score = tscore;
            }
        }
        let label = format!("climb#{restart}");
        consider(&mut stats, &label, &move |x| f_monos(x, &monos), &ns_rand, 3);
        if score.1 > best_climb {
            best_climb = score.1;
            best_climb_where = format!("climb#{restart} power={:.6} ratio={:.6} proto={:?}", score.0, score.1, proto);
        }
    }

    // Illegal control: F = (x1 x2 x3 x4)^2, not a trace. Expected to be capable of anything;
    // we only print its ratio and do not fold it into the maximum.
    {
        let f = |x: [f64; 4]| {
            let v: f64 = x.iter().product();
            2.0 * v.ln()
        };
        let n = 1.0;
        let kappa = 2.0 * f([n, 2.0 * n, 2.0 * n, 2.0 * n]) - f([2.0 * n, 2.0 * n, 2.0 * n, 2.0 * n]);
        let mut mx: f64 = 0.0;
        for a in 0..4 {
            for b in 0..4 {
                let x = [
                    n,
                    2.0 * n,
                    2f64.powi(a + 1) * n,
                    2f64.powi(b + 1) * n,
                ];
                let q = 2.0 * f(x) - f(doubled(x, 0));
                let bound = (2f64.powi(a + 1) - 1.0) * (2f64.powi(b + 1) - 1.0) * kappa;
                mx = mx.max(q / bound);
            }
        }
        println!("illegal control F=2 log(volume), max ratio = {mx:.6} (not counted)");
    }

    println!("---");
    println!("models considered: {}", stats.n_models);
    println!("kappa-skips (kappa <= 1e-8 or non-finite): {}", stats.n_skipped);
    println!("largest fact violation (negativity, monotonicity, exchange), relative: {:.3e}", stats.max_fact);
    println!("largest lemma ratio: {:.8}", stats.max_ratio);
    println!("  at {}", stats.where_ratio);
    println!("largest lemma ratio with a+b >= 1: {:.8}", stats.max_ratio_pos);
    println!("  at {}", stats.where_pos);
    println!("largest Q/(2^{{a+b}} kappa): {:.8}", stats.max_power);
    println!("  at {}", stats.where_power);
    println!("best hill-climb mark: {best_climb_where}");
    if stats.max_ratio > 1.0 + 1e-6 || stats.max_power > 1.0 + 1e-6 {
        println!("A CHECK FAILED");
    } else if stats.max_fact > 1e-6 {
        println!("FACT VIOLATION ABOVE ROUNDING");
    } else {
        println!("NO RATIO ABOVE 1");
    }
}

/// Returns (max of Q/(2^{a+b} kappa), max lemma ratio) over n=1 and a,b <= 3.
fn max_power_and_ratio(monos: &[Mono]) -> (f64, f64) {
    let mut mp: f64 = 0.0;
    let mut mr: f64 = 0.0;
    for &n in &[1.0_f64, 2.0] {
        let x00 = [n, 2.0 * n, 2.0 * n, 2.0 * n];
        let kappa = 2.0 * f_monos(x00, monos) - f_monos(doubled(x00, 0), monos);
        if !kappa.is_finite() || kappa <= 1e-8 {
            continue;
        }
        for a in 0..4 {
            for b in 0..4 {
                let x = [
                    n,
                    2.0 * n,
                    2f64.powi(a + 1) * n,
                    2f64.powi(b + 1) * n,
                ];
                let q = 2.0 * f_monos(x, monos) - f_monos(doubled(x, 0), monos);
                if !q.is_finite() {
                    continue;
                }
                let bound = (2f64.powi(a + 1) - 1.0) * (2f64.powi(b + 1) - 1.0) * kappa;
                mr = mr.max(q / bound);
                mp = mp.max(q / (2f64.powi(a + b) * kappa));
            }
        }
    }
    (mp, mr)
}
