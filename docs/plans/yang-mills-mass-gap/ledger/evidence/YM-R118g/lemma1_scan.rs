// YM-R118g. Numerical attack on Lemma 1 in the trace class,
// after the proof was checked on paper.
//
// A pair is a finite list of eigenvalues with untwisted weights m
// and vortex weights n, 0 <= n <= m. Both partition functions are
// traces of powers. The scan reports the largest ratio of the two
// sides of the bound for Q <= 1/9, and the smallest Q at which a
// pair violates the bound.
//
// Build and run from the repository root. Binaries are built in a
// scratch folder outside the repository:
//   rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R118g/lemma1_scan.rs
//        -o build/lemma1_scan
//   nice -n 19 build/lemma1_scan

const TOL: f64 = 1e-8;

struct Term {
    ln_lambda: f64,
    ln_m: f64,
    ln_n: f64,
    n_pos: bool,
}

fn log_sum(terms: &[Term], vortex: bool, steps: u32) -> Option<f64> {
    let mut max_t = f64::NEG_INFINITY;
    let mut acc: Vec<f64> = Vec::with_capacity(terms.len());
    for t in terms {
        let lw = if vortex {
            if !t.n_pos {
                continue;
            }
            t.ln_n
        } else {
            t.ln_m
        };
        let z = lw + (steps as f64) * t.ln_lambda;
        if z > max_t {
            max_t = z;
        }
        acc.push(z);
    }
    if acc.is_empty() || max_t == f64::NEG_INFINITY {
        return None;
    }
    let mut s = 0.0;
    for z in acc {
        s += (z - max_t).exp();
    }
    Some(max_t + s.ln())
}

struct Sample {
    q: f64,
    ratio: f64,
    excess: f64,
    i_at: u32,
    first_i: u32,
    sharp_ratio: f64,
    sharp_ok: bool,
}

fn evaluate(terms: &[Term], side: u32, depth: u32) -> Option<Sample> {
    let z = |vortex, steps| log_sum(terms, vortex, steps);
    let s = side;
    let lf = z(false, s)?;
    let lg = z(true, s)?;
    let lf2 = z(false, 2 * s)?;
    let lg2 = z(true, 2 * s)?;
    let p = 2.0 * lf - lf2;
    let pv = 2.0 * lg - lg2;
    let d1 = lf2 - lg2;
    let q = p + d1;
    if !q.is_finite() || !d1.is_finite() {
        return None;
    }
    // Sharp estimate at the starting vortex cost, when it is at most 1/9.
    let mut sharp_ratio = 0.0;
    let mut sharp_ok = true;
    if pv <= 1.0 / 9.0 + 1e-12 && pv > 1e-15 {
        if let (Some(g2), Some(g4)) = (z(true, 2 * s), z(true, 4 * s)) {
            let pv_next = 2.0 * g2 - g4;
            sharp_ratio = pv_next / (pv * pv);
            // Ignore costs so small that p^2 is below the rounding floor.
            if pv >= 1e-4 && pv_next > (29.0 / 50.0) * pv * pv + 1e-7 {
                sharp_ok = false;
            }
        }
    }
    let mut ratio = 0.0;
    let mut excess = f64::NEG_INFINITY;
    let mut i_at = 0u32;
    let mut first_i = 0u32;
    for i in 1..=depth {
        let steps = s * (1u32 << i);
        let di = z(false, steps)? - z(true, steps)?;
        let rhs = (1u32 << (i - 1)) as f64 * (d1 + 0.3 * q * q);
        let gap = di - rhs;
        if gap > TOL && first_i == 0 {
            first_i = i;
        }
        if gap > excess {
            excess = gap;
            i_at = i;
            if rhs > 1e-15 {
                ratio = di / rhs;
            } else if di <= TOL {
                ratio = 1.0;
            } else {
                ratio = f64::INFINITY;
            }
        }
    }
    Some(Sample {
        q,
        ratio,
        excess,
        i_at,
        first_i,
        sharp_ratio,
        sharp_ok,
    })
}

fn main() {
    let mut failures = 0u32;
    let mut check = |name: &str, ok: bool| {
        println!("{}: {}", if ok { "ok" } else { "FAIL" }, name);
        if !ok {
            failures += 1;
        }
    };

    // Arithmetic of the proof of Lemma 1.
    check("(15/29)*(29/50) = 3/10", 15 * 10 == 50 * 3);
    check("841/202500 < 1/15", 841u32 * 15 < 202_500);
    check("29/4050 < 1/9", 29u32 * 9 < 4_050);
    check("(29/50)/81 = 29/4050", 50u32 * 81 == 4_050);
    // Weight 1/100 on eigenvalue 1/2 is not an integer multiplicity.
    // p(1) = log(40401/40100) < 301/40100 < 1/9, and
    // log(1+701/160100) > 701/160801 > (29/50)(301/40100)^2 > (29/50) p(1)^2,
    // so p(2) > (29/50) p(1)^2. Outside Spectrum.
    let left: u128 = 701u128 * 50 * 40_100 * 40_100;
    let right: u128 = 160_801u128 * 29 * 301 * 301;
    check(
        "fractional weight 1/100 breaks (29/50) by the integer comparison",
        left > right && 301 * 9 < 40_100,
    );
    println!("fractional comparison: {} > {}", left, right);

    let mut n_le: u64 = 0;
    let mut n_violate_ninth: u64 = 0;
    let mut n_sharp_fail: u64 = 0;
    let mut n_sharp_fail_int: u64 = 0;
    let mut sharp_excess_max = 0.0;
    let mut max_ratio_ninth = 0.0;
    let mut max_ratio_window = 0.0;
    let mut min_q_violate = f64::INFINITY;
    let mut max_q_clean = 0.0;
    let mut worst_clean_q = 0.0;
    let mut worst_clean_ratio = 0.0;
    let mut violate_note = String::new();
    let mut window_note = String::new();

    let mut consider = |sample: &Sample, label: &str| {
        n_le += 1;
        let integer = label.starts_with("integer") || label == "rank-one" || label == "two-point";
        if !sample.sharp_ok {
            n_sharp_fail += 1;
            if integer {
                n_sharp_fail_int += 1;
            }
            if sample.sharp_ratio > sharp_excess_max {
                sharp_excess_max = sample.sharp_ratio;
            }
        }
        let violates = sample.excess > TOL;
        if sample.q <= 1.0 / 9.0 + 1e-12 {
            if sample.ratio > max_ratio_ninth {
                max_ratio_ninth = sample.ratio;
            }
            if sample.q >= 0.05 && sample.ratio > max_ratio_window {
                max_ratio_window = sample.ratio;
                window_note = format!(
                    "{} Q={:.8} ratio={:.8} excess={:.8e} first_i={} i_at={}",
                    label, sample.q, sample.ratio, sample.excess, sample.first_i, sample.i_at
                );
            }
            if violates {
                n_violate_ninth += 1;
            }
        }
        if violates {
            if sample.q < min_q_violate {
                min_q_violate = sample.q;
                violate_note = format!(
                    "{} Q={:.8} ratio={:.8} excess={:.8} first_i={} i_at={}",
                    label, sample.q, sample.ratio, sample.excess, sample.first_i, sample.i_at
                );
            }
        } else if sample.q > max_q_clean {
            max_q_clean = sample.q;
        }
        if !violates && sample.q <= 1.0 / 9.0 && sample.ratio > worst_clean_ratio {
            worst_clean_ratio = sample.ratio;
            worst_clean_q = sample.q;
        }
    };

    // Outside the ordered class: multiplicity 1 against multiplicity 2.
    let counter = vec![Term {
        ln_lambda: 0.0,
        ln_m: 0.0,
        ln_n: 2.0_f64.ln(),
        n_pos: true,
    }];
    let c = evaluate(&counter, 1, 4).expect("counterexample");
    println!(
        "unordered multiplicity (1, 2): Q={:.6} ratio={:.6} excess={:.6} at i={}",
        c.q, c.ratio, c.excess, c.i_at
    );
    check("unordered pair violates the upper bound", c.excess > 0.1);
    check("unordered pair has Q < 1/9", c.q < 1.0 / 9.0);

    // Worst two-point density: the next cost as a function of the cost.
    let worst_next = |p: f64| -> f64 {
        let pi = (-p).exp();
        let s = (2.0 * pi - 1.0).sqrt();
        let mu = (1.0 + s) / 2.0;
        let nu = (1.0 - s) / 2.0;
        let pi4 = mu.powi(4) + nu.powi(4);
        (pi * pi / pi4).ln()
    };
    println!("two-point next cost against (29/50) p^2 and (3/5) p^2");
    for &p in &[1.0 / 9.0, 0.15, 0.16, 0.1674, 0.17, 0.18, 0.2] {
        let nxt = worst_next(p);
        println!(
            "p={:.4} next={:.6} (29/50)p^2={:.6} (3/5)p^2={:.6} next/p^2={:.4}",
            p,
            nxt,
            (29.0 / 50.0) * p * p,
            0.6 * p * p,
            nxt / (p * p)
        );
    }

    let gammas: [f64; 9] = [0.05, 0.1, 0.2, 0.35, 0.5, 0.7, 0.85, 0.95, 0.99];
    let sides = [1u32, 2, 4];

    // Two eigenvalues, integer weights, n <= m.
    for &g in &gammas {
        for m0 in 1..=6 {
            for m1 in 0..=6 {
                for n0 in 0..=m0 {
                    for n1 in 0..=m1 {
                        if n0 == 0 && n1 == 0 {
                            continue;
                        }
                        let mut terms = vec![Term {
                            ln_lambda: 0.0,
                            ln_m: (m0 as f64).ln(),
                            ln_n: if n0 > 0 { (n0 as f64).ln() } else { 0.0 },
                            n_pos: n0 > 0,
                        }];
                        if m1 > 0 {
                            terms.push(Term {
                                ln_lambda: g.ln(),
                                ln_m: (m1 as f64).ln(),
                                ln_n: if n1 > 0 { (n1 as f64).ln() } else { 0.0 },
                                n_pos: n1 > 0,
                            });
                        }
                        for &s in &sides {
                            if let Some(sample) = evaluate(&terms, s, 8) {
                                consider(&sample, "integer-two");
                            }
                        }
                    }
                }
            }
        }
    }

    // Three eigenvalues, smaller integer box.
    let fixed = [1.0_f64, 0.5, 0.15];
    for m0 in 1..=3 {
        for m1 in 0..=3 {
            for m2 in 0..=3 {
                for n0 in 0..=m0 {
                    for n1 in 0..=m1 {
                        for n2 in 0..=m2 {
                            if n0 + n1 + n2 == 0 {
                                continue;
                            }
                            let ms = [m0, m1, m2];
                            let ns = [n0, n1, n2];
                            let mut terms = Vec::new();
                            for k in 0..3 {
                                if ms[k] == 0 {
                                    continue;
                                }
                                terms.push(Term {
                                    ln_lambda: fixed[k].ln(),
                                    ln_m: (ms[k] as f64).ln(),
                                    ln_n: if ns[k] > 0 { (ns[k] as f64).ln() } else { 0.0 },
                                    n_pos: ns[k] > 0,
                                });
                            }
                            if let Some(sample) = evaluate(&terms, 1, 6) {
                                consider(&sample, "integer-three");
                            }
                        }
                    }
                }
            }
        }
    }

    // Rank-one pair with different eigenvalues. g <= f at every side
    // precisely when the untwisted eigenvalue is at least the vortex one.
    for k in 1..=40 {
        let alpha = (k as f64) * 0.005;
        let terms = vec![
            Term {
                ln_lambda: 0.0,
                ln_m: 0.0,
                ln_n: f64::NEG_INFINITY,
                n_pos: false,
            },
            Term {
                ln_lambda: -alpha,
                ln_m: f64::NEG_INFINITY,
                ln_n: 0.0,
                n_pos: true,
            },
        ];
        // Z = 1, Z^v = e^{-alpha s}. Weights sit on different eigenvalues,
        // so this is not a modewise comparison. It is still two traces,
        // and Z^v(s) <= Z(s).
        if let Some(sample) = evaluate(&terms, 1, 8) {
            consider(&sample, "rank-one");
        }
    }

    // Real weights on two shared eigenvalues, still n <= m.
    let fracs = [0.0, 0.25, 0.5, 0.75, 1.0];
    for &g in &gammas {
        for &b_over in &fracs {
            for &a_over in &fracs {
                for &b_weight in &[0.1_f64, 1.0, 4.0] {
                    let m0 = 1.0;
                    let m1 = b_weight;
                    let n0 = a_over * m0;
                    let n1 = b_over * m1;
                    if n0 == 0.0 && n1 == 0.0 {
                        continue;
                    }
                    let mut terms = Vec::new();
                    terms.push(Term {
                        ln_lambda: 0.0,
                        ln_m: 0.0,
                        ln_n: if n0 > 0.0 { n0.ln() } else { 0.0 },
                        n_pos: n0 > 0.0,
                    });
                    if m1 > 0.0 {
                        terms.push(Term {
                            ln_lambda: g.ln(),
                            ln_m: m1.ln(),
                            ln_n: if n1 > 0.0 { n1.ln() } else { 0.0 },
                            n_pos: n1 > 0.0,
                        });
                    }
                    if let Some(sample) = evaluate(&terms, 1, 8) {
                        consider(&sample, "real-coarse");
                    }
                }
            }
        }
    }

    // Dense two-level sweep, real weights, n <= m. Eigenvalue 1 with
    // untwisted weight 1, excited weight c, vortex weights a and b*c.
    for step in 1..=20 {
        let g = 0.05 + (step as f64) * 0.045;
        for ia in 0..=20 {
            let a = (ia as f64) / 20.0;
            for ib in 0..=20 {
                let b_ratio = (ib as f64) / 20.0;
                for ic in 1..=12 {
                    let c_weight = (ic as f64) * 0.5;
                    let n1 = b_ratio * c_weight;
                    if a == 0.0 && n1 == 0.0 {
                        continue;
                    }
                    let terms = vec![
                        Term {
                            ln_lambda: 0.0,
                            ln_m: 0.0,
                            ln_n: if a > 0.0 { a.ln() } else { 0.0 },
                            n_pos: a > 0.0,
                        },
                        Term {
                            ln_lambda: g.ln(),
                            ln_m: c_weight.ln(),
                            ln_n: if n1 > 0.0 { n1.ln() } else { 0.0 },
                            n_pos: n1 > 0.0,
                        },
                    ];
                    if let Some(sample) = evaluate(&terms, 1, 8) {
                        consider(&sample, "dense-two");
                    }
                }
            }
        }
    }

    // Two-point vortex, multiplicities 1 and 1, against a rank-one
    // untwisted trace normalized so that delta(1) = 0. This pair is
    // ordered by the values Z^v(1) = Z(1), not modewise.
    let mut two_min_q = f64::INFINITY;
    let mut two_note = String::new();
    let mut two_checked = 0u64;
    // Coarse steps of 0.001 from 0.101 to 0.220, then steps of 0.00002
    // from 0.166 to 0.172. The second pass locates the first failure.
    let mut targets: Vec<f64> = Vec::new();
    for k in 1..=120 {
        targets.push(0.10 + (k as f64) * 0.001);
    }
    for k in 0..=300 {
        targets.push(0.166 + (k as f64) * 0.00002);
    }
    for p_target in targets {
        let pi = (-p_target).exp();
        let disc = 2.0 * pi - 1.0;
        if disc <= 0.0 {
            continue;
        }
        let rad = disc.sqrt();
        let mu = (1.0 + rad) / 2.0;
        let nu = (1.0 - rad) / 2.0;
        let gamma = nu / mu;
        let z1 = 1.0 + gamma;
        let terms = vec![
            Term {
                ln_lambda: z1.ln(),
                ln_m: 0.0,
                ln_n: f64::NEG_INFINITY,
                n_pos: false,
            },
            Term {
                ln_lambda: 0.0,
                ln_m: f64::NEG_INFINITY,
                ln_n: 0.0,
                n_pos: true,
            },
            Term {
                ln_lambda: gamma.ln(),
                ln_m: f64::NEG_INFINITY,
                ln_n: 0.0,
                n_pos: true,
            },
        ];
        if let Some(sample) = evaluate(&terms, 1, 16) {
            two_checked += 1;
            consider(&sample, "two-point");
            if sample.excess > TOL && sample.q < two_min_q {
                two_min_q = sample.q;
                two_note = format!(
                    "gamma={:.6} Q={:.6} ratio={:.8} excess={:.6e} first_i={} i_at={}",
                    gamma, sample.q, sample.ratio, sample.excess, sample.first_i, sample.i_at
                );
            }
        }
    }
    println!("ordered samples: {}", n_le);
    println!("sharp failures among them: {}", n_sharp_fail);
    println!("sharp failures with integer multiplicities: {}", n_sharp_fail_int);
    println!("largest sharp ratio pv_next/pv^2 on those failures: {:.6}", sharp_excess_max);
    println!("two-point realizations checked: {}", two_checked);
    if two_min_q.is_finite() {
        println!("smallest Q with a two-point violation: {}", two_note);
    } else {
        println!("smallest Q with a two-point violation: none up to p=0.22");
    }
    println!("window sample: {}", window_note);
    println!("violations with Q <= 1/9: {}", n_violate_ninth);
    println!("max ratio of the two sides for Q <= 1/9: {:.8}", max_ratio_ninth);
    println!("max ratio for Q in [0.05, 1/9]: {:.8}", max_ratio_window);
    println!(
        "sample of that ratio nearest 1, at Q={:.8}, ratio={:.8}",
        worst_clean_q, worst_clean_ratio
    );
    if min_q_violate.is_finite() {
        println!("smallest Q with a violation: {:.8}", min_q_violate);
        println!("that sample: {}", violate_note);
    } else {
        println!("smallest Q with a violation: none in the scan");
    }
    println!("largest Q with no violation: {:.8}", max_q_clean);

    check("no ordered sample with Q <= 1/9 violates", n_violate_ninth == 0);
    check(
        "no integer-multiplicity sample breaks the sharp estimate",
        n_sharp_fail_int == 0,
    );
    check(
        "the ratio for Q <= 1/9 stays at most 1",
        max_ratio_ninth <= 1.0 + 1e-6,
    );

    if failures == 0 {
        println!("ALL CHECKS PASSED");
    } else {
        println!("A CHECK FAILED ({} failures)", failures);
    }
}
