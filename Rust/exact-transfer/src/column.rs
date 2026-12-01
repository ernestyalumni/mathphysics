//! Method S: transfer along the ring. One site's whole history (x_0..x_s, y_0..y_{t-1}) is one state;
//! the transfer between adjacent columns depends on whether each of them is already replaced.
use num_bigint::BigInt;
use num_traits::{One, Zero};

use crate::exact::{
    common_denominator, from_big, identity, multiply, power_q, ratio, to_integer_matrix, trace,
    trace_of_product, IntMatrix, QMatrix, Q,
};
use crate::ladder::{block_from_atoms, Atom, Block, Ladder, RatioLaw, Site};

pub struct Columns<'a> {
    pub lad: &'a Ladder,
    pub s: usize,
    pub t: usize,
    pub states: Vec<Vec<usize>>,
    weight_x: Vec<usize>,
    weight_y: Vec<usize>,
}

impl<'a> Columns<'a> {
    pub fn new(lad: &'a Ladder, s: usize, t: usize) -> Columns<'a> {
        let k = lad.states;
        let length = s + t + 1;
        let count = k.pow(length as u32);
        let states = (0..count)
            .map(|index| (0..length).map(|a| index / k.pow((length - 1 - a) as u32) % k).collect())
            .collect();
        // number of half weights each slice carries: one per adjacent step, plus the seam target y_0
        let weight_x = (0..=s).map(|a| (a > 0) as usize + (a < s) as usize).collect();
        let weight_y = (0..t).map(|a| (a > 0) as usize + (a + 1 < t) as usize + (a == 0) as usize).collect();
        Columns { lad, s, t, states, weight_x, weight_y }
    }

    pub fn column_count(&self) -> usize {
        self.states.len()
    }

    /// The value this column feeds into the closing step: x_s if replaced, y_{t-1} otherwise.
    fn source(&self, state: &[usize], replaced: bool) -> usize {
        if replaced {
            state[self.s]
        } else {
            state[self.s + self.t]
        }
    }

    pub fn site_vector(&self, site_index: usize, replaced: bool) -> Vec<Q> {
        let site = &self.lad.sites[site_index];
        let s = self.s;
        self.states
            .iter()
            .map(|state| {
                let (x, y) = state.split_at(s + 1);
                let z = self.source(state, replaced);
                let mut value: Q = state.iter().map(|&v| site.mu[v].clone()).product();
                for (&v, &m) in x.iter().zip(&self.weight_x) {
                    value *= power_q(&site.eta[v], m);
                }
                for (&v, &m) in y.iter().zip(&self.weight_y) {
                    value *= power_q(&site.eta[v], m);
                }
                value *= &site.eta[z] * &site.g[z][y[0]];
                for pair in x.windows(2) {
                    value *= &site.g[pair[0]][pair[1]];
                }
                for pair in y.windows(2) {
                    value *= &site.g[pair[0]][pair[1]];
                }
                value
            })
            .collect()
    }

    pub fn bond_matrix(&self, bond: usize, replaced: bool, replaced_next: bool) -> QMatrix {
        let s = self.s;
        let k = self.lad.states as i64;
        let (cb, db) = (&self.lad.c[bond], &self.lad.d[bond]);
        let aligned = |a: usize, a1: usize, b: usize, b1: usize| (a as i64 - a1 as i64 - b as i64 + b1 as i64).rem_euclid(k) == 0;
        self.states
            .iter()
            .map(|u| {
                let (xu, yu) = u.split_at(s + 1);
                let zu = self.source(u, replaced);
                self.states
                    .iter()
                    .map(|v| {
                        let (xv, yv) = v.split_at(s + 1);
                        let zv = self.source(v, replaced_next);
                        let mut in_slice = (zu == zv) as usize;
                        for a in 0..xu.len() {
                            if xu[a] == xv[a] {
                                in_slice += self.weight_x[a];
                            }
                        }
                        for a in 0..yu.len() {
                            if yu[a] == yv[a] {
                                in_slice += self.weight_y[a];
                            }
                        }
                        let mut plaquettes = aligned(zu, yu[0], zv, yv[0]) as usize;
                        for a in 0..xu.len() - 1 {
                            plaquettes += aligned(xu[a], xu[a + 1], xv[a], xv[a + 1]) as usize;
                        }
                        for a in 0..yu.len() - 1 {
                            plaquettes += aligned(yu[a], yu[a + 1], yv[a], yv[a + 1]) as usize;
                        }
                        power_q(cb, in_slice) * power_q(db, plaquettes)
                    })
                    .collect()
            })
            .collect()
    }

    /// Site factor of column `site_index` times the bond factor to the next column.
    pub fn transfer(&self, site_index: usize, replaced: bool, replaced_next: bool) -> QMatrix {
        let vector = self.site_vector(site_index, replaced);
        let matrix = self.bond_matrix(site_index, replaced, replaced_next);
        vector.iter().zip(matrix).map(|(c, row)| row.iter().map(|entry| c * entry).collect()).collect()
    }

    /// Sum of the stage weight over all configurations, for the given replaced flags of the sites.
    pub fn weight(&self, replaced: &[bool]) -> Q {
        let site_count = self.lad.site_count();
        match site_count {
            1 => self.site_vector(0, replaced[0]).iter().cloned().sum(),
            2 => {
                let first = self.site_vector(0, replaced[0]);
                let second = self.site_vector(1, replaced[1]);
                let bond = self.bond_matrix(0, replaced[0], replaced[1]);
                let mut total = Q::zero();
                for (u, row) in bond.iter().enumerate() {
                    for (v, entry) in row.iter().enumerate() {
                        total += &first[u] * entry * &second[v];
                    }
                }
                total
            }
            _ => {
                let mut product: Option<IntMatrix> = None;
                let mut scale = BigInt::one();
                for i in 0..site_count {
                    let (integers, common) = to_integer_matrix(&self.transfer(i, replaced[i], replaced[(i + 1) % site_count]));
                    scale *= common;
                    product = Some(match product {
                        None => integers,
                        Some(previous) => multiply(&previous, &integers),
                    });
                }
                ratio(&trace(&product.unwrap()), &scale)
            }
        }
    }
}

pub fn column_stage_sums(lad: &Ladder, s: usize, t: usize, order: &[usize]) -> Vec<Q> {
    let columns = Columns::new(lad, s, t);
    (0..=lad.site_count())
        .map(|j| {
            let replaced: Vec<bool> = (0..lad.site_count()).map(|i| order[..j].contains(&i)).collect();
            columns.weight(&replaced)
        })
        .collect()
}

/// Homogeneous ring with contiguous stages R_j = {0..j-1}; integer transfers on one common scale.
pub struct Ring {
    transfer: [[IntMatrix; 2]; 2],
    powers: [Vec<IntMatrix>; 2],
    pub column_count: usize,
}

impl Ring {
    pub fn new(site: &Site, c: &str, d: &str, s: usize, t: usize) -> Ring {
        let lad = Ladder::new(vec![site.clone(), site.clone(), site.clone()], &[c], &[d]);
        let columns = Columns::new(&lad, s, t);
        let raw: Vec<QMatrix> = [(false, false), (false, true), (true, false), (true, true)]
            .iter()
            .map(|&(a, b)| columns.transfer(0, a, b))
            .collect();
        let common = common_denominator(raw.iter().flatten().flatten());
        let scale = from_big(&common);
        let mut integers: Vec<IntMatrix> = raw
            .iter()
            .map(|matrix| matrix.iter().map(|row| row.iter().map(|entry| (entry * &scale).to_integer()).collect()).collect())
            .collect();
        let new_new = integers.pop().unwrap();
        let new_old = integers.pop().unwrap();
        let old_new = integers.pop().unwrap();
        let old_old = integers.pop().unwrap();
        let size = columns.column_count();
        Ring {
            transfer: [[old_old, old_new], [new_old, new_new]],
            powers: [vec![identity(size)], vec![identity(size)]],
            column_count: size,
        }
    }

    fn bond(&self, replaced: bool, replaced_next: bool) -> &IntMatrix {
        &self.transfer[replaced as usize][replaced_next as usize]
    }

    fn power(&mut self, replaced: bool, exponent: usize) -> IntMatrix {
        let label = replaced as usize;
        while self.powers[label].len() <= exponent {
            let next = multiply(self.powers[label].last().unwrap(), &self.transfer[label][label]);
            self.powers[label].push(next);
        }
        self.powers[label][exponent].clone()
    }

    /// Product of the bond transfers leaving columns start, start+1, ..., start+count-1 (mod N).
    fn chain(&self, replaced: &[bool], start: usize, count: usize) -> IntMatrix {
        let site_count = replaced.len();
        let mut product = identity(self.column_count);
        for m in start..start + count {
            product = multiply(&product, self.bond(replaced[m % site_count], replaced[(m + 1) % site_count]));
        }
        product
    }

    /// Integer stage sums W_0..W_N on a common scale.
    pub fn weights(&mut self, site_count: usize) -> Vec<BigInt> {
        let mut values = vec![trace(&self.power(false, site_count))];
        for j in 1..site_count {
            let left = multiply(&self.power(true, j - 1), self.bond(true, false));
            let right = multiply(&self.power(false, site_count - j - 1), self.bond(false, true));
            values.push(trace_of_product(&left, &right));
        }
        values.push(trace(&self.power(true, site_count)));
        values
    }

    /// Law of rho_j under the stage measure j-1, by a three-column insertion.
    pub fn stage_law(&self, site_count: usize, j: usize) -> RatioLaw {
        let replaced: Vec<bool> = (0..site_count).map(|i| i + 1 < j).collect();
        let i = j - 1;
        let previous = (i + site_count - 1) % site_count;
        let next = (i + 1) % site_count;
        let environment = self.chain(&replaced, next, site_count - 2);
        let (old_in, old_out) = (self.bond(replaced[previous], false), self.bond(false, replaced[next]));
        let (new_in, new_out) = (self.bond(replaced[previous], true), self.bond(true, replaced[next]));
        let mut law = RatioLaw::new();
        let size = self.column_count;
        for u in 0..size {
            for v in 0..size {
                for x in 0..size {
                    let old = &old_in[u][v] * &old_out[v][x];
                    let new = &new_in[u][v] * &new_out[v][x];
                    let mass = &old * &environment[x][u];
                    *law.entry(ratio(&new, &old)).or_insert_with(Q::zero) += from_big(&mass);
                }
            }
        }
        law
    }

    /// Spatial block: the columns within `radius` of the replaced one, all times; boundary = two columns.
    pub fn block(&self, site_count: usize, j: usize, radius: usize) -> Block {
        assert!(site_count >= 2 * radius + 3);
        let before: Vec<bool> = (0..site_count).map(|i| i + 1 < j).collect();
        let after: Vec<bool> = (0..site_count).map(|i| i < j).collect();
        let first = (j - 1 + 2 * site_count - radius - 1) % site_count;
        let last = (j - 1 + radius + 1) % site_count;
        let inside_old = self.chain(&before, first, 2 * radius + 2);
        let inside_new = self.chain(&after, first, 2 * radius + 2);
        let environment = self.chain(&before, last, site_count - 2 * radius - 2);
        let size = self.column_count;
        let mut atoms = Vec::with_capacity(size * size);
        for u in 0..size {
            for v in 0..size {
                atoms.push(Atom {
                    old: &inside_old[u][v] * &environment[v][u],
                    new: &inside_new[u][v] * &environment[v][u],
                    old_reference: BigInt::zero(),
                    new_reference: BigInt::zero(),
                });
            }
        }
        block_from_atoms(&atoms, false)
    }
}
