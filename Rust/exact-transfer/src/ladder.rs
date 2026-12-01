//! The staged-seam ladder: sites with k states, in-slice coupling c inside the half weight, temporal
//! plaquette coupling d inside the kernel, independent at c = d = 1.
//!
//! Common configuration space (x_0..x_s ; y_0..y_{t-1}); stage weight
//! `W_R = bulk * K(z^R, y_0)` with `z^R` equal to `x_s` on the replaced sites `R` and to `y_{t-1}`
//! elsewhere. `W_empty` sums to `O_s Z_t`, `W_all` to `O_{s+t}`.
use std::collections::{BTreeMap, HashMap};

use num_bigint::BigInt;
use num_traits::{One, Signed, Zero};

use crate::exact::{
    common_denominator, from_big, fsum, lcm, ln, ln_ratio, multiply, power, q, ratio, ratio_to_f64,
    rational_power, reduced, to_f64, to_integer_matrix, QMatrix, Q,
};

#[derive(Clone)]
pub struct Site {
    pub mu: Vec<Q>,
    pub eta: Vec<Q>,
    pub g: QMatrix,
}

impl Site {
    pub fn new(mu: &[&str], eta: &[&str], g: &[&[&str]]) -> Site {
        let site = Site {
            mu: mu.iter().map(|v| q(v)).collect(),
            eta: eta.iter().map(|v| q(v)).collect(),
            g: g.iter().map(|row| row.iter().map(|v| q(v)).collect()).collect(),
        };
        let k = site.mu.len();
        assert!(site.mu.iter().sum::<Q>() == Q::one());
        assert!(site.mu.iter().chain(site.eta.iter()).all(|v| *v > Q::zero()));
        for a in 0..k {
            for b in 0..k {
                assert!(site.g[a][b] == site.g[b][a] && site.g[a][b] > Q::zero());
            }
        }
        site
    }
}

/// Excited ratio 4/5: the R58 product reference.
pub fn pref() -> Site {
    Site::new(&["1/2", "1/2"], &["1", "1"], &[&["9/10", "1/10"], &["1/10", "9/10"]])
}

/// The R58 nonuniform single-site reference.
pub fn p58() -> Site {
    Site::new(&["1/4", "3/4"], &["1", "1/2"], &[&["3/2", "1/3"], &["1/3", "5/4"]])
}

pub fn pb() -> Site {
    Site::new(&["2/3", "1/3"], &["3/4", "1"], &[&["1", "1/2"], &["1/2", "2"]])
}

/// Excited ratio 1/20.
pub fn pw() -> Site {
    Site::new(&["1/2", "1/2"], &["1", "1"], &[&["21/40", "19/40"], &["19/40", "21/40"]])
}

fn three_state(mu: &[&str]) -> Site {
    Site::new(
        mu,
        &["1", "1", "1"],
        &[&["4/5", "1/10", "1/10"], &["1/10", "4/5", "1/10"], &["1/10", "1/10", "4/5"]],
    )
}

pub fn p3a() -> Site {
    three_state(&["1/2", "1/3", "1/6"])
}

pub fn p3u() -> Site {
    three_state(&["1/3", "1/3", "1/3"])
}

pub struct Ladder {
    pub sites: Vec<Site>,
    pub states: usize,
    pub bonds: Vec<(usize, usize)>,
    pub c: Vec<Q>,
    pub d: Vec<Q>,
    pub slices: Vec<Vec<usize>>,
    pub mu: Vec<Q>,
    pub half: Vec<Q>,
    pub temporal: QMatrix,
    pub kernel: QMatrix,
}

fn broadcast(values: &[&str], count: usize) -> Vec<Q> {
    if values.len() == 1 {
        vec![q(values[0]); count]
    } else {
        assert_eq!(values.len(), count);
        values.iter().map(|v| q(v)).collect()
    }
}

impl Ladder {
    /// `c` and `d` hold one value for every bond, or a single value used on all bonds.
    pub fn new(sites: Vec<Site>, c: &[&str], d: &[&str]) -> Ladder {
        let site_count = sites.len();
        let states = sites[0].mu.len();
        assert!(sites.iter().all(|site| site.mu.len() == states));
        let bonds: Vec<(usize, usize)> = match site_count {
            1 => vec![],
            2 => vec![(0, 1)],
            _ => (0..site_count).map(|i| (i, (i + 1) % site_count)).collect(),
        };
        let c = broadcast(c, bonds.len());
        let d = broadcast(d, bonds.len());
        let slice_count = states.pow(site_count as u32);
        let slices: Vec<Vec<usize>> = (0..slice_count)
            .map(|index| {
                (0..site_count)
                    .map(|i| index / states.pow((site_count - 1 - i) as u32) % states)
                    .collect()
            })
            .collect();
        let mu: Vec<Q> = slices
            .iter()
            .map(|x| x.iter().zip(&sites).map(|(&v, site)| site.mu[v].clone()).product())
            .collect();
        let half: Vec<Q> = slices
            .iter()
            .map(|x| {
                let mut value: Q = x.iter().zip(&sites).map(|(&v, site)| site.eta[v].clone()).product();
                for (cb, &(i, j)) in c.iter().zip(&bonds) {
                    if x[i] == x[j] {
                        value *= cb;
                    }
                }
                value
            })
            .collect();
        let k = states as i64;
        let temporal: QMatrix = slices
            .iter()
            .map(|x| {
                slices
                    .iter()
                    .map(|y| {
                        let mut value: Q = (0..site_count).map(|i| sites[i].g[x[i]][y[i]].clone()).product();
                        for (db, &(i, j)) in d.iter().zip(&bonds) {
                            let twist = x[i] as i64 - y[i] as i64 - x[j] as i64 + y[j] as i64;
                            if twist.rem_euclid(k) == 0 {
                                value *= db;
                            }
                        }
                        value
                    })
                    .collect()
            })
            .collect();
        let kernel: QMatrix = (0..slice_count)
            .map(|a| (0..slice_count).map(|b| &half[a] * &temporal[a][b] * &half[b]).collect())
            .collect();
        Ladder { sites, states, bonds, c, d, slices, mu, half, temporal, kernel }
    }

    pub fn site_count(&self) -> usize {
        self.sites.len()
    }

    pub fn slice_count(&self) -> usize {
        self.slices.len()
    }

    pub fn slice_index(&self, slice: &[usize]) -> usize {
        slice.iter().fold(0, |index, &v| index * self.states + v)
    }

    /// `table[a][b]`: the slice equal to slice `a` on `replaced` and to slice `b` elsewhere.
    pub fn hybrid(&self, replaced: &[usize]) -> Vec<Vec<usize>> {
        self.slices
            .iter()
            .map(|x| {
                self.slices
                    .iter()
                    .map(|y| {
                        let mixed: Vec<usize> = (0..self.site_count())
                            .map(|i| if replaced.contains(&i) { x[i] } else { y[i] })
                            .collect();
                        self.slice_index(&mixed)
                    })
                    .collect()
            })
            .collect()
    }

    pub fn stages(&self, order: &[usize]) -> Vec<Vec<Vec<usize>>> {
        (0..=self.site_count()).map(|j| self.hybrid(&order[..j])).collect()
    }

    /// One step with the reference measure of the arrival slice: `K D`.
    pub fn step(&self) -> QMatrix {
        let n = self.slice_count();
        (0..n).map(|a| (0..n).map(|b| &self.kernel[a][b] * &self.mu[b]).collect()).collect()
    }

    pub fn is_independent(&self) -> bool {
        self.c.iter().chain(self.d.iter()).all(|v| v.is_one())
    }
}

/// Law of a stage ratio: value of rho (or r) -> unnormalized mass under the stage measure j-1.
pub type RatioLaw = BTreeMap<Q, Q>;

pub struct StageStats {
    pub q: Q,
    pub switch: Q,
    pub mean: Q,
    /// Variance of the signed observer in the equal-prior mixture, 1 - 2 switch - mean^2.
    pub variance: Q,
    pub overlap: f64,
    pub upper: f64,
    pub lower: f64,
    pub cost: f64,
    pub delta: f64,
    pub switch_floor: f64,
    pub p_same: Q,
    pub total: Q,
}

/// Exact stage diagnostics from the law of rho under the stage measure j-1 (definitions: design.md).
///
/// All sums run over integers on common denominators and are reduced once at the end, so that laws
/// with very long masses (the whole seam of 256 sites) stay cheap.
pub fn stage_stats(law: &RatioLaw) -> StageStats {
    let mass_scale = common_denominator(law.values());
    let masses: Vec<BigInt> = law.values().map(|mass| mass.numer() * (&mass_scale / mass.denom())).collect();
    let total_old: BigInt = masses.iter().sum();
    let mut ratio_scale = BigInt::one();
    let mut switch_scale = BigInt::one();
    for rho in law.keys() {
        ratio_scale = lcm(&ratio_scale, rho.denom());
        switch_scale = lcm(&switch_scale, &(rho.numer() + rho.denom()));
    }
    let two = BigInt::from(2);
    let mut new_sum = BigInt::zero();
    let mut switch_sum = BigInt::zero();
    let mut new_terms: Vec<BigInt> = Vec::with_capacity(masses.len());
    for (rho, mass) in law.keys().zip(&masses) {
        let term = mass * rho.numer() * (&ratio_scale / rho.denom());
        new_sum += &term;
        new_terms.push(term);
        switch_sum += mass * &two * rho.numer() * (&switch_scale / (rho.numer() + rho.denom()));
    }
    let old_scaled = &total_old * &ratio_scale;
    let q_value = reduced(new_sum.clone(), old_scaled.clone());
    let both = &old_scaled + &new_sum;
    let switch = reduced(&switch_sum * &ratio_scale, &switch_scale * &both);
    let mean = reduced(&new_sum - &old_scaled, both.clone());
    // variance = 1 - 2 switch - mean^2 on the common denominator of the two terms
    let (sn, sd) = (switch.numer(), switch.denom());
    let (mn, md) = (mean.numer(), mean.denom());
    let md2 = md * md;
    let variance = reduced(sd * &md2 - &two * sn * &md2 - mn * mn * sd, sd * &md2);
    let logs: Vec<f64> = law.keys().map(ln).collect();
    let old_share: Vec<f64> = masses.iter().map(|mass| ratio_to_f64(mass, &total_old)).collect();
    let new_share: Vec<f64> = new_terms.iter().map(|term| ratio_to_f64(term, &new_sum)).collect();
    let overlap = fsum(law.keys().zip(&old_share).map(|(rho, p)| p * to_f64(rho).sqrt())) / to_f64(&q_value).sqrt();
    let upper = -fsum(old_share.iter().zip(&logs).map(|(p, l)| p * l));
    let lower = -fsum(new_share.iter().zip(&logs).map(|(p, l)| p * l));
    let delta = logs.iter().fold(0.0f64, |acc, l| acc.max(l.abs()));
    let p_same = match law.keys().position(|rho| rho.is_one()) {
        Some(index) => ratio(&masses[index], &total_old),
        None => Q::zero(),
    };
    StageStats {
        cost: -ln(&q_value),
        q: q_value,
        switch,
        mean,
        variance,
        overlap,
        upper,
        lower,
        delta,
        switch_floor: 1.0 / (2.0 * (delta / 2.0).cosh().powi(2)),
        p_same,
        total: ratio(&total_old, &mass_scale),
    }
}

pub struct Enumeration {
    /// Integer stage sums W_0..W_N on a common scale.
    pub sums: Vec<BigInt>,
    /// `laws[j-1]`: law of rho_j under the stage measure j-1.
    pub laws: Vec<RatioLaw>,
    /// Wrong estimator: the replaced site's old temporal factor is not divided out.
    pub drop: Vec<Q>,
    /// Wrong estimator: the half weight of the hybrid slice is not moved.
    pub no_half: Vec<Q>,
    /// R58's wrong estimator: the mean of the new closing step in the old ensemble.
    pub whole_drop: Q,
}

fn scaled(values: &[Q]) -> (Vec<BigInt>, BigInt) {
    let common = common_denominator(values.iter());
    (values.iter().map(|v| (v * from_big(&common)).to_integer()).collect(), common)
}

/// Method E: brute force over (x_0..x_s ; y_0..y_{t-1}) with integer-scaled weights.
pub fn enumerate_stages(lad: &Ladder, s: usize, t: usize, order: &[usize]) -> Enumeration {
    let n = lad.slice_count();
    let site_count = lad.site_count();
    let (mu, _) = scaled(&lad.mu);
    let (half, half_scale) = scaled(&lad.half);
    let flat: Vec<Q> = lad.temporal.iter().flatten().cloned().collect();
    let (temporal_flat, temporal_scale) = scaled(&flat);
    let temporal = |a: usize, b: usize| &temporal_flat[a * n + b];
    let kernel: Vec<Vec<BigInt>> =
        (0..n).map(|a| (0..n).map(|b| &half[a] * temporal(a, b) * &half[b]).collect()).collect();
    let site_tables: Vec<(Vec<BigInt>, BigInt)> = lad
        .sites
        .iter()
        .map(|site| scaled(&site.g.iter().flatten().cloned().collect::<Vec<Q>>()))
        .collect();
    let hybrid = lad.stages(order);
    let mut sums = vec![BigInt::zero(); site_count + 1];
    let mut drop = vec![BigInt::zero(); site_count + 1];
    let mut no_half = vec![BigInt::zero(); site_count + 1];
    let mut whole_drop = BigInt::zero();
    let mut masses: Vec<HashMap<(usize, usize, usize), BigInt>> = vec![HashMap::new(); site_count + 1];
    let length = s + t + 1;
    let mut fields = vec![0usize; length];
    loop {
        let (x, y) = fields.split_at(s + 1);
        let mut bulk = BigInt::one();
        for &a in fields.iter() {
            bulk *= &mu[a];
        }
        for pair in x.windows(2) {
            bulk *= &kernel[pair[0]][pair[1]];
        }
        for pair in y.windows(2) {
            bulk *= &kernel[pair[0]][pair[1]];
        }
        let (xs, y0, yl) = (x[s], y[0], y[t - 1]);
        let source: Vec<usize> = (0..=site_count).map(|j| hybrid[j][xs][yl]).collect();
        sums[0] += &bulk * &kernel[source[0]][y0];
        whole_drop += &bulk * &kernel[source[0]][y0] * &kernel[source[site_count]][y0];
        for j in 1..=site_count {
            let new = &bulk * &kernel[source[j]][y0];
            let old = &bulk * &kernel[source[j - 1]][y0];
            *masses[j].entry((source[j], source[j - 1], y0)).or_insert_with(BigInt::zero) += &old;
            let i = order[j - 1];
            let k = lad.states;
            drop[j] += &new * &site_tables[i].0[lad.slices[yl][i] * k + lad.slices[y0][i]];
            no_half[j] += &bulk * &half[source[j - 1]] * &half[y0] * temporal(source[j], y0);
            sums[j] += new;
        }
        let mut position = length;
        let mut finished = true;
        while position > 0 {
            position -= 1;
            fields[position] += 1;
            if fields[position] < n {
                finished = false;
                break;
            }
            fields[position] = 0;
        }
        if finished {
            break;
        }
    }
    let kernel_scale = &half_scale * &half_scale * &temporal_scale;
    let laws = (1..=site_count)
        .map(|j| {
            let mut law = RatioLaw::new();
            for (&(new, old, y0), mass) in &masses[j] {
                let rho = &lad.kernel[new][y0] / &lad.kernel[old][y0];
                *law.entry(rho).or_insert_with(Q::zero) += from_big(mass);
            }
            law
        })
        .collect();
    Enumeration {
        drop: (1..=site_count)
            .map(|j| ratio(&drop[j], &(&sums[j - 1] * &site_tables[order[j - 1]].1)))
            .collect(),
        no_half: (1..=site_count).map(|j| ratio(&no_half[j], &sums[j - 1])).collect(),
        whole_drop: ratio(&whole_drop, &(&sums[0] * kernel_scale)),
        sums,
        laws,
    }
}

pub fn open_moment(lad: &Ladder, steps: usize) -> Q {
    let powered = rational_power(&lad.step(), steps);
    (0..lad.slice_count()).map(|a| &lad.mu[a] * powered[a].iter().sum::<Q>()).sum()
}

pub fn periodic_moment(lad: &Ladder, steps: usize) -> Q {
    let powered = rational_power(&lad.step(), steps);
    (0..lad.slice_count()).map(|a| powered[a][a].clone()).sum()
}

/// q = O_{s+t} / (O_s Z_t) by matrix powers, independent of any staging.
pub fn endpoint_ratio(lad: &Ladder, s: usize, t: usize) -> Q {
    open_moment(lad, s + t) / (open_moment(lad, s) * periodic_moment(lad, t))
}

pub struct Transfer {
    pub sums: Vec<Q>,
    pub laws: Vec<RatioLaw>,
}

/// Method T: stage sums from the dressed vector, the periodic propagator and the hybrid seam.
pub fn transfer_stages(lad: &Ladder, s: usize, t: usize, order: &[usize]) -> Transfer {
    let n = lad.slice_count();
    let site_count = lad.site_count();
    let step = lad.step();
    let open = rational_power(&step, s);
    let loop_part = rational_power(&step, t - 1);
    let alpha: Vec<Q> = (0..n).map(|a| &lad.mu[a] * open[a].iter().sum::<Q>()).collect();
    let hybrid = lad.stages(order);
    let mut sums = vec![Q::zero(); site_count + 1];
    let mut laws = vec![RatioLaw::new(); site_count];
    for xs in 0..n {
        for y0 in 0..n {
            for yl in 0..n {
                let environment = &alpha[xs] * &lad.mu[y0] * &loop_part[y0][yl];
                if environment.is_zero() {
                    continue;
                }
                let seam: Vec<&Q> = (0..=site_count).map(|j| &lad.kernel[hybrid[j][xs][yl]][y0]).collect();
                sums[0] += &environment * seam[0];
                for j in 1..=site_count {
                    sums[j] += &environment * seam[j];
                    *laws[j - 1].entry(seam[j] / seam[j - 1]).or_insert_with(Q::zero) += &environment * seam[j - 1];
                }
            }
        }
    }
    Transfer { sums, laws }
}

/// Comparison of a block at loop length t with the same block at a reference loop length T.
pub struct Reference {
    pub q: Q,
    pub cost: f64,
    /// Total variation between the boundary laws at the two loop lengths.
    pub tau: Q,
    /// Total variation between the laws of the scalar r at the two loop lengths.
    pub tau_push: Q,
    pub two_registered: f64,
    pub two_sharper: f64,
    pub two_push: f64,
}

/// Block-conditional seam ratio r_j on its boundary space, with the budgets derived from it.
pub struct Block {
    pub q: Q,
    pub cost: f64,
    pub r_min: Q,
    pub r_max: Q,
    /// sup over boundary data of -log r.
    pub sup: f64,
    /// inf over boundary data of -log r.
    pub inf: f64,
    /// Relative entropy of the boundary laws of the stage measures j-1 and j.
    pub kl: f64,
    /// Chi-square divergence of the same laws: relative variance of the block-averaged estimator.
    pub chi2: f64,
    /// Best bound eps - log(1 - P(r < exp(-eps))).
    pub good: f64,
    pub reference: Option<Reference>,
}

/// One boundary datum: its mass under the stage measures j-1 (`old`) and j (`new`), as integers on a
/// common scale, and the same two masses at the reference loop length (zero when there is none).
/// The conditional ratio is r = new / old; keeping both masses avoids all fractions until the end.
pub struct Atom {
    pub old: BigInt,
    pub new: BigInt,
    pub old_reference: BigInt,
    pub new_reference: BigInt,
}

fn minus_log(value: &Q) -> f64 {
    if *value > Q::zero() {
        -ln(value)
    } else {
        f64::INFINITY
    }
}

struct Group {
    new: BigInt,
    old: BigInt,
    mass: BigInt,
    mass_reference: BigInt,
}

/// Budgets of one block from the masses of its boundary data.
pub fn block_from_atoms(atoms: &[Atom], with_reference: bool) -> Block {
    let total_old: BigInt = atoms.iter().map(|a| &a.old).sum();
    let total_new: BigInt = atoms.iter().map(|a| &a.new).sum();
    let mut sorted: Vec<&Atom> = atoms.iter().collect();
    sorted.sort_by(|a, b| (&a.new * &b.old).cmp(&(&b.new * &a.old)));
    let mut groups: Vec<Group> = Vec::new();
    for atom in sorted {
        match groups.last_mut() {
            Some(group) if &group.new * &atom.old == &atom.new * &group.old => {
                group.mass += &atom.old;
                group.mass_reference += &atom.old_reference;
            }
            _ => groups.push(Group {
                new: atom.new.clone(),
                old: atom.old.clone(),
                mass: atom.old.clone(),
                mass_reference: atom.old_reference.clone(),
            }),
        }
    }
    let q_value = reduced(total_new.clone(), total_old.clone());
    let (lowest, highest) = (&groups[0], &groups[groups.len() - 1]);
    let r_min = reduced(lowest.new.clone(), lowest.old.clone());
    let r_max = reduced(highest.new.clone(), highest.old.clone());
    assert!(r_min <= q_value && q_value <= r_max, "sandwich inf r <= q <= sup r");
    let share = |group: &Group| ratio_to_f64(&group.mass, &total_old);
    // log(r / q) and r / q - 1 for one value of r, without reducing any fraction
    let relative = |group: &Group| (&group.new * &total_old, &group.old * &total_new);
    let kl = -fsum(groups.iter().map(|group| {
        let (numerator, denominator) = relative(group);
        share(group) * ln_ratio(&numerator, &denominator)
    }));
    let chi2 = fsum(groups.iter().map(|group| {
        let (numerator, denominator) = relative(group);
        share(group) * ratio_to_f64(&(&numerator - &denominator), &denominator).powi(2)
    }));
    let mut good = f64::INFINITY;
    let mut below = BigInt::zero();
    for group in &groups {
        good = good.min(-ln_ratio(&group.new, &group.old) - ln_ratio(&(&total_old - &below), &total_old));
        below += &group.mass;
    }
    let mut block = Block {
        cost: -ln(&q_value),
        sup: -ln_ratio(&lowest.new, &lowest.old),
        inf: -ln_ratio(&highest.new, &highest.old),
        q: q_value,
        r_min,
        r_max,
        kl,
        chi2,
        good,
        reference: None,
    };
    if with_reference {
        let total_old_reference: BigInt = atoms.iter().map(|a| &a.old_reference).sum();
        let total_new_reference: BigInt = atoms.iter().map(|a| &a.new_reference).sum();
        let q_reference = reduced(total_new_reference, total_old_reference.clone());
        let distance = |pairs: &mut dyn Iterator<Item = (&BigInt, &BigInt)>| -> Q {
            let mut sum = BigInt::zero();
            for (mass, mass_reference) in pairs {
                sum += (mass * &total_old_reference - mass_reference * &total_old).abs();
            }
            reduced(sum, BigInt::from(2) * &total_old * &total_old_reference)
        };
        let tau = distance(&mut atoms.iter().map(|a| (&a.old, &a.old_reference)));
        let tau_push = distance(&mut groups.iter().map(|group| (&group.mass, &group.mass_reference)));
        let range = &block.r_max - &block.r_min;
        let registered = Q::one() - (&block.r_max / &block.r_min - Q::one()) * &tau;
        let sharper = Q::one() - &range * &tau / &q_reference;
        let push = Q::one() - &range * &tau_push / &q_reference;
        let observed = &block.q / &q_reference;
        assert!(observed >= push && push >= sharper && sharper >= registered, "two-factor inequalities");
        block.reference = Some(Reference {
            cost: -ln(&q_reference),
            q: q_reference,
            two_registered: minus_log(&registered),
            two_sharper: minus_log(&sharper),
            two_push: minus_log(&push),
            tau,
            tau_push,
        });
    }
    block
}

/// Slice-level blocks of half-width `w` around the seam: the slices x_{s-w+1..s}, y_{0..w-1},
/// y_{t-w..t-1} are summed, the boundary datum is (x_{s-w}, y_w, y_{t-w-1}). Integer arithmetic on
/// common scales throughout.
pub fn window_stage_blocks(
    lad: &Ladder,
    s: usize,
    t: usize,
    order: &[usize],
    w: usize,
    reference_loop: Option<usize>,
) -> Vec<Block> {
    let n = lad.slice_count();
    let site_count = lad.site_count();
    assert!(w <= s && t >= 2 * w + 2);
    let (step, _) = to_integer_matrix(&lad.step());
    let (kernel, _) = to_integer_matrix(&lad.kernel);
    let (mu, _) = scaled(&lad.mu);
    let inner = power(&step, w);
    let near = multiply(&inner, &kernel);
    let dressing = power(&step, s - w);
    let alpha: Vec<BigInt> = (0..n).map(|a| &mu[a] * dressing[a].iter().sum::<BigInt>()).collect();
    let hybrid = lad.stages(order);
    let triple = |xi: usize, up: usize, up2: usize| (xi * n + up) * n + up2;
    let mut sums = vec![vec![BigInt::zero(); n * n * n]; site_count + 1];
    for xi in 0..n {
        for up2 in 0..n {
            for j in 0..=site_count {
                let mut source = vec![BigInt::zero(); n];
                for x in 0..n {
                    for y2 in 0..n {
                        source[hybrid[j][x][y2]] += &inner[xi][x] * &inner[up2][y2];
                    }
                }
                for up in 0..n {
                    sums[j][triple(xi, up, up2)] = (0..n).map(|z| &source[z] * &near[z][up]).sum();
                }
            }
        }
    }
    let exterior = |length: usize| -> Vec<BigInt> {
        let middle = power(&step, length - 2 * w - 1);
        let mut values = vec![BigInt::zero(); n * n * n];
        for xi in 0..n {
            for up in 0..n {
                for up2 in 0..n {
                    values[triple(xi, up, up2)] = &alpha[xi] * &mu[up] * &middle[up][up2];
                }
            }
        }
        values
    };
    let exterior_t = exterior(t);
    let exterior_reference = reference_loop.map(exterior);
    (1..=site_count)
        .map(|j| {
            let atoms: Vec<Atom> = (0..n * n * n)
                .map(|index| {
                    let (old_reference, new_reference) = match &exterior_reference {
                        Some(ext) => (&ext[index] * &sums[j - 1][index], &ext[index] * &sums[j][index]),
                        None => (BigInt::zero(), BigInt::zero()),
                    };
                    Atom {
                        old: &exterior_t[index] * &sums[j - 1][index],
                        new: &exterior_t[index] * &sums[j][index],
                        old_reference,
                        new_reference,
                    }
                })
                .collect();
            block_from_atoms(&atoms, exterior_reference.is_some())
        })
        .collect()
}
