use num_bigint::{BigInt, BigUint, Sign};
use std::cmp::Ordering;
use std::collections::VecDeque;

type Nat = BigUint;
fn n(x: u32) -> Nat {
    Nat::from(x)
}

#[derive(Clone)]
struct Ratio {
    top: Nat,
    bot: Nat,
}
impl Ratio {
    fn cmp(&self, rhs: &Self) -> Ordering {
        (&self.top * &rhs.bot).cmp(&(&rhs.top * &self.bot))
    }
    fn div(&self, rhs: &Self) -> Self {
        Self {
            top: &self.top * &rhs.bot,
            bot: &self.bot * &rhs.top,
        }
    }
    fn lower_digits(&self) -> Nat {
        (&self.top * n(10).pow(12)) / &self.bot
    }
    fn upper_digits(&self) -> Nat {
        (&self.top * n(10).pow(12) + &self.bot - n(1)) / &self.bot
    }
}

struct Geometry {
    edges: u32,
    masks: Vec<u64>,
    length: Vec<u32>,
    flux: Vec<usize>,
    face: Vec<usize>,
}
impl Geometry {
    fn new(lx: usize, ly: usize, lz: usize) -> Self {
        let dims = [lx, ly, lz];
        let sites = lx * ly * lz;
        let index = |p: [usize; 3]| (p[0] * ly + p[1]) * lz + p[2];
        let coord = |i: usize| [i / (ly * lz), (i / lz) % ly, i % lz];
        let neighbor = |i: usize, axis: usize| {
            let mut x = coord(i);
            x[axis] = (x[axis] + 1) % dims[axis];
            index(x)
        };
        let mut edges = Vec::new();
        let mut adjacent = vec![Vec::new(); sites];
        let mut cuts = [0u64; 3];
        for i in 0..sites {
            for axis in 0..3 {
                let e = edges.len();
                let j = neighbor(i, axis);
                edges.push((i, j));
                adjacent[i].push((j, e));
                adjacent[j].push((i, e));
                if coord(i)[axis] + 1 == dims[axis] {
                    cuts[axis] |= 1 << e;
                }
            }
        }
        let mut paths = vec![None; sites];
        paths[0] = Some(0u64);
        let mut tree = 0u64;
        let mut queue = VecDeque::from([0]);
        while let Some(x) = queue.pop_front() {
            for &(y, e) in &adjacent[x] {
                if paths[y].is_none() {
                    paths[y] = Some(paths[x].unwrap() ^ (1 << e));
                    tree |= 1 << e;
                    queue.push_back(y);
                }
            }
        }
        let mut cycles = Vec::new();
        let mut chord = vec![0; edges.len()];
        for (e, &(x, y)) in edges.iter().enumerate() {
            if tree & (1 << e) == 0 {
                chord[e] = 1 << cycles.len();
                cycles.push(paths[x].unwrap() ^ paths[y].unwrap() ^ (1 << e));
            }
        }
        let mut face = Vec::new();
        for x in 0..sites {
            for i in 0..3 {
                for j in i + 1..3 {
                    face.push(
                        chord[3 * x + i]
                            ^ chord[3 * neighbor(x, i) + j]
                            ^ chord[3 * neighbor(x, j) + i]
                            ^ chord[3 * x + j],
                    );
                }
            }
        }
        let dim = 1usize << cycles.len();
        let mut masks = vec![0u64; dim];
        let mut length = vec![0; dim];
        let mut flux = vec![0; dim];
        for z in 1..dim {
            masks[z] = masks[z & (z - 1)] ^ cycles[z.trailing_zeros() as usize];
            length[z] = masks[z].count_ones();
            for (i, c) in cuts.iter().enumerate() {
                flux[z] |= (((masks[z] & c).count_ones() & 1) as usize) << i;
            }
        }
        assert!(face.iter().all(|&p| flux[p] == 0));
        Self {
            edges: edges.len() as u32,
            masks,
            length,
            flux,
            face,
        }
    }
}
struct Sector {
    labels: Vec<usize>,
    lookup: Vec<usize>,
    shifts: Vec<Vec<usize>>,
    kinetic: Vec<Nat>,
    kf: Vec<f64>,
    u: u32,
    v: u32,
    edges: u32,
}
impl Sector {
    fn new(g: &Geometry, sector: usize, s: u32) -> Self {
        let labels: Vec<_> = (0..g.length.len())
            .filter(|&i| g.flux[i] == sector)
            .collect();
        assert_eq!(labels.len() * 8, g.length.len());
        let mut lookup = vec![usize::MAX; g.length.len()];
        for (i, &label) in labels.iter().enumerate() {
            lookup[label] = i;
        }
        let shifts = g
            .face
            .iter()
            .map(|p| labels.iter().map(|i| lookup[i ^ p]).collect())
            .collect();
        let (u, v) = (s - 1, s + 1);
        let kinetic = labels
            .iter()
            .map(|&i| n(u).pow(g.length[i]) * n(v).pow(g.edges - g.length[i]))
            .collect();
        let kf = labels
            .iter()
            .map(|&i| (u as f64 / v as f64).powi(g.length[i] as i32))
            .collect();
        Self {
            labels,
            lookup,
            shifts,
            kinetic,
            kf,
            u,
            v,
            edges: g.edges,
        }
    }
    fn magnetic(&self, mut x: Vec<Nat>) -> Vec<Nat> {
        for shift in &self.shifts {
            let next = (0..x.len())
                .map(|i| &x[i] * self.v + &x[shift[i]] * self.u)
                .collect();
            x = next;
        }
        x
    }
    // In dual neutral coordinates, flat magnetic connections give one coordinate.
    // Face currents span the neutral cycles. Edge flips generate their dual.
    fn dual_neutral(g: &Geometry, s: u32) -> Self {
        let mut basis = Vec::new();
        let mut labels = vec![0usize];
        let mut coord = vec![usize::MAX; g.length.len()];
        coord[0] = 0;
        for &face in &g.face {
            if coord[face] != usize::MAX {
                continue;
            }
            let old = labels.len();
            basis.push(g.masks[face]);
            for i in 0..old {
                let z = labels[i] ^ face;
                coord[z] = old + i;
                labels.push(z);
            }
        }
        let size = labels.len();
        assert_eq!(size * 8, g.length.len());
        let mut shifts = Vec::new();
        for e in 0..g.edges {
            let mask = basis
                .iter()
                .enumerate()
                .fold(0usize, |x, (j, c)| x | ((((c >> e) & 1) as usize) << j));
            shifts.push((0..size).map(|i| i ^ mask).collect());
        }
        let mut kinetic = Vec::new();
        let mut kf = Vec::new();
        let p = g.face.len() as u32;
        for k in 0..size {
            let h: u32 = g
                .face
                .iter()
                .map(|z| (coord[*z] & k).count_ones() & 1)
                .sum();
            kinetic.push(n(2).pow(p) * n(s).pow(p - h));
            kf.push((s as f64).powi(-(h as i32)));
        }
        Self {
            labels: (0..size).collect(),
            lookup: (0..size).collect(),
            shifts,
            kinetic,
            kf,
            u: 1,
            v: s,
            edges: g.edges,
        }
    }
    fn bounds(&self) -> (Ratio, Ratio) {
        self.principal_bounds(false)
    }
    fn principal_bounds(&self, delete_zero: bool) -> (Ratio, Ratio) {
        let len = self.labels.len();
        let mut x = vec![1.0f64; len];
        let start = usize::from(delete_zero);
        if delete_zero {
            x[0] = 0.0;
        }
        let mut y = vec![0.0f64; len];
        for _ in 0..120 {
            let previous = x.clone();
            for shift in &self.shifts {
                for i in 0..len {
                    y[i] = x[i] + (self.u as f64 / self.v as f64) * x[shift[i]];
                }
                std::mem::swap(&mut x, &mut y);
            }
            for (val, k) in x.iter_mut().zip(&self.kf) {
                *val *= k;
            }
            if delete_zero {
                x[0] = 0.0;
            }
            let max = x.iter().copied().fold(0.0, f64::max);
            for val in &mut x {
                *val /= max;
            }
            if x.iter()
                .zip(previous)
                .all(|(a, b)| (a - b).abs() <= 2e-15 * a)
            {
                break;
            }
        }
        let scale = 2.0f64.powi(100);
        let mut exact: Vec<_> = x
            .iter()
            .map(|val| Nat::from(((val * scale).round() as u128).max(1)))
            .collect();
        if delete_zero {
            exact[0] = n(0);
        }
        let mut applied = self.magnetic(exact.clone());
        for (val, k) in applied.iter_mut().zip(&self.kinetic) {
            *val *= k;
        }
        let (mut lo, mut hi) = (start, start);
        for i in start + 1..len {
            if &applied[i] * &exact[lo] < &applied[lo] * &exact[i] {
                lo = i;
            }
            if &applied[i] * &exact[hi] > &applied[hi] * &exact[i] {
                hi = i;
            }
        }
        let ratio = |i: usize| Ratio {
            top: applied[i].clone(),
            bot: exact[i].clone(),
        };
        (ratio(lo), ratio(hi))
    }
    // Inertia of x K^{-1} - M via exact leading principal minors (Bareiss).
    fn count_above(&self, x: &Ratio) -> Option<usize> {
        assert_eq!(self.labels[0], 0);
        let size = self.labels.len();
        let mut delta = vec![n(0); size];
        delta[0] = n(1);
        let kernel = self.magnetic(delta);
        let multiple = n(self.u).pow(self.edges) * n(self.v).pow(self.edges);
        let factor = &multiple * &x.bot;
        let mut a = vec![vec![BigInt::from(0); size]; size];
        for i in 0..size {
            for j in i..size {
                let entry = &kernel[self.lookup[self.labels[i] ^ self.labels[j]]];
                a[i][j] = -BigInt::from(&factor * entry);
            }
            a[i][i] += BigInt::from((&multiple / &self.kinetic[i]) * &x.top);
        }
        let mut prev = BigInt::from(1);
        let mut neg = 0;
        for k in 0..size {
            let pivot = a[k][k].clone();
            if pivot.sign() == Sign::NoSign {
                return None;
            }
            if pivot.sign() != prev.sign() {
                neg += 1;
            }
            for i in k + 1..size {
                for j in i..size {
                    let value = &pivot * &a[i][j] - &a[k][i] * &a[k][j];
                    a[i][j] = value / &prev;
                }
            }
            prev = pivot;
        }
        Some(neg)
    }
}
fn full_trace(g: &Geometry, neutral: &Sector, s: u32) -> Nat {
    let mut delta = vec![n(0); neutral.labels.len()];
    delta[0] = n(1);
    let diagonal = neutral.magnetic(delta)[0].clone();
    let kinetic: Nat = g
        .length
        .iter()
        .map(|&ell| n(s - 1).pow(ell) * n(s + 1).pow(g.edges - ell))
        .sum();
    diagonal * kinetic
}
fn main() {
    let s: u32 = std::env::args()
        .nth(1)
        .expect("integer Wilson weight")
        .parse()
        .unwrap();
    assert!([2, 3, 4, 5, 8].contains(&s));
    let a = Geometry::new(1, 2, 2);
    let b = Geometry::new(2, 2, 2);
    let small = Sector::new(&a, 0, s);
    let (sl, su) = small.bounds();
    let mut odd_bounds: Vec<_> = (1..8).map(|e| Sector::new(&a, e, s).bounds()).collect();
    let best_low = odd_bounds
        .iter()
        .map(|(l, _)| l)
        .max_by(|l, r| l.cmp(r))
        .unwrap()
        .clone();
    let contenders: Vec<_> = odd_bounds.iter().enumerate()
        .filter(|(_, (_, upper))| upper.cmp(&best_low) != Ordering::Less)
        .map(|(index, _)| index + 1)
        .collect();
    let lower_cut = Ratio {
        top: &best_low.top * n(10).pow(12),
        bot: &best_low.bot * (n(10).pow(12) + n(1)),
    };
    let neutral_above_lower_cut = small.count_above(&lower_cut);
    odd_bounds.sort_by(|(_, l), (_, r)| l.cmp(r));
    let best_high = &odd_bounds.last().unwrap().1;
    // One millionth of a part per million slack avoids exact degeneracies.
    let cut = Ratio {
        top: &best_high.top * (n(10).pow(12) + n(1)),
        bot: &best_high.bot * n(10).pow(12),
    };
    let above = small.count_above(&cut);
    let small_low = best_low.div(&su);
    let small_upper = cut.div(&sl);
    let even = Sector::new(&b, 0, s);
    println!(
        "raw_one_slice_traces {} {}",
        full_trace(&a, &small, s),
        full_trace(&b, &even, s)
    );
    let (large_ground_lower, large_ground_upper) = even.bounds();
    let (large_odd_lower, _) = Sector::new(&b, 1, s).bounds();
    let large_ratio = large_odd_lower.div(&large_ground_upper);
    let dual = Sector::dual_neutral(&b, s);
    let (dual_low, dual_high) = dual.bounds();
    assert!(dual_low.cmp(&large_ground_upper) != Ordering::Greater);
    assert!(large_ground_lower.cmp(&dual_high) != Ordering::Greater);
    let electric_deleted = even.principal_bounds(true).1;
    let magnetic_deleted = dual.principal_bounds(true).1;
    let neutral_upper = if electric_deleted.cmp(&magnetic_deleted) == Ordering::Less {
        electric_deleted
    } else {
        magnetic_deleted
    };
    let separated_neutral = neutral_upper.cmp(&large_odd_lower) == Ordering::Less;
    let neutral_ratio_upper = neutral_upper.div(&large_ground_lower);
    let mut large_contenders = Vec::new();
    let mut full_upper = neutral_upper;
    for sector in [1, 3, 7] {
        let upper = Sector::new(&b, sector, s).bounds().1;
        if upper.cmp(&large_odd_lower) != Ordering::Less {
            large_contenders.push(sector);
        }
        if upper.cmp(&full_upper) == Ordering::Greater {
            full_upper = upper;
        }
    }
    let full_ratio_upper = full_upper.div(&large_ground_lower);
    println!("small_possible_flux={contenders:?} neutral_above_strict_lower_cut={neutral_above_lower_cut:?}");
    println!("large_possible_flux_classes={large_contenders:?} separated_neutral={separated_neutral} neutral_ratio_upper_x1e12={}",
             neutral_ratio_upper.upper_digits());
    println!(
        "weight={s} small_block={} large_block={} neutral_above_cut={above:?}",
        small.labels.len(),
        b.length.len() / 8
    );
    println!(
        "small_ratio_lower_x1e12={} odd_cut_ratio_upper_x1e12={} large_ratio_lower_x1e12={}",
        small_low.lower_digits(),
        small_upper.upper_digits(),
        large_ratio.lower_digits()
    );
    println!(
        "large_ratio_above_full_small={}",
        above == Some(1) && large_ratio.cmp(&small_upper) == Ordering::Greater
    );
    println!(
        "large_full_ratio_upper_x1e12={} large_full_below_small={}",
        full_ratio_upper.upper_digits(),
        full_ratio_upper.cmp(&small_low) == Ordering::Less
    );
}
