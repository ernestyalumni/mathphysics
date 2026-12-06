//! Sparse polynomials with exact rational coefficients in at most eight variables, and
//! exact integration over products of unit spheres.
//!
//! A monomial is packed into a `u64`, eight bits per variable (variable `i` occupies bits
//! `8i..8i+8`), so adding keys multiplies monomials. Degrees stay far below 255 here.
//! Sphere averages come from `qft_symbolics::sphere::sphere_monomial_average`
//! (uniform probability measure on the unit sphere of `R^d`).
use crate::field::{Ring, Q};

use qft_symbolics::sphere::sphere_monomial_average;
use std::collections::HashMap;
use std::hash::{BuildHasher, Hasher};

#[derive(Default, Clone, Copy, Debug)]
pub struct FxBuild;
pub struct FxHasher(u64);
impl Hasher for FxHasher {
    fn write(&mut self, bytes: &[u8]) {
        for b in bytes {
            self.0 = (self.0.rotate_left(5) ^ (*b as u64)).wrapping_mul(0x517c_c1b7_2722_0a95);
        }
    }
    fn write_u64(&mut self, i: u64) {
        self.0 = (self.0.rotate_left(5) ^ i).wrapping_mul(0x517c_c1b7_2722_0a95);
    }
    fn finish(&self) -> u64 {
        self.0
    }
}
impl BuildHasher for FxBuild {
    type Hasher = FxHasher;
    fn build_hasher(&self) -> FxHasher {
        FxHasher(0)
    }
}
pub type Map<V> = HashMap<u64, V, FxBuild>;

pub const PARITY_MASK: u64 = 0x0101_0101_0101_0101;

#[derive(Clone, Debug)]
pub struct Poly {
    pub t: Map<Q>,
}

impl Poly {
    pub fn var(i: usize) -> Poly {
        let mut t = Map::default();
        t.insert(1u64 << (8 * i), Q::one());
        Poly { t }
    }
    pub fn constant(c: Q) -> Poly {
        let mut t = Map::default();
        if !c.is_zero() {
            t.insert(0, c);
        }
        Poly { t }
    }
    pub fn len(&self) -> usize {
        self.t.len()
    }
    pub fn is_empty(&self) -> bool {
        self.t.is_empty()
    }
    /// Value at a rational point (used for consistency checks).
    pub fn eval(&self, x: &[Q]) -> Q {
        let mut s = Q::zero();
        for (k, c) in &self.t {
            let mut m = c.clone();
            for (i, xi) in x.iter().enumerate() {
                let e = ((k >> (8 * i)) & 0xff) as usize;
                for _ in 0..e {
                    m *= xi;
                }
            }
            s += m;
        }
        s
    }
    /// Maximal exponent sum over the variables `start..start+len`.
    pub fn degree_in(&self, start: usize, len: usize) -> usize {
        self.t
            .keys()
            .map(|k| (0..len).map(|j| ((k >> (8 * (start + j))) & 0xff) as usize).sum::<usize>())
            .max()
            .unwrap_or(0)
    }
}

impl Ring for Poly {
    fn zero() -> Self {
        Poly { t: Map::default() }
    }
    fn one() -> Self {
        Poly::constant(Q::one())
    }
    fn add(&self, o: &Self) -> Self {
        let (big, small) = if self.t.len() >= o.t.len() { (self, o) } else { (o, self) };
        let mut r = big.clone();
        for (k, c) in &small.t {
            let e = r.t.entry(*k).or_insert_with(Q::zero);
            *e += c;
        }
        r.t.retain(|_, c| !c.is_zero());
        r
    }
    fn sub(&self, o: &Self) -> Self {
        self.add(&o.neg())
    }
    fn mul(&self, o: &Self) -> Self {
        if self.t.is_empty() || o.t.is_empty() {
            return Poly::zero();
        }
        let mut r: Map<Q> = Map::default();
        r.reserve(self.t.len() * o.t.len() / 4 + 16);
        for (ka, ca) in &self.t {
            for (kb, cb) in &o.t {
                let e = r.entry(ka + kb).or_insert_with(Q::zero);
                *e += ca * cb;
            }
        }
        r.retain(|_, c| !c.is_zero());
        Poly { t: r }
    }
    fn neg(&self) -> Self {
        Poly {
            t: self.t.iter().map(|(k, c)| (*k, -c.clone())).collect(),
        }
    }
    fn scale(&self, x: &Q) -> Self {
        if x.is_zero() {
            return Poly::zero();
        }
        Poly {
            t: self.t.iter().map(|(k, c)| (*k, c * x)).collect(),
        }
    }
    fn is_zero(&self) -> bool {
        self.t.is_empty()
    }
}

/// Exact expectation over a product of uniform spheres; `groups` lists `(first variable,
/// dimension of the ambient space)`, e.g. `[(0,4),(4,4)]` for `S^3 x S^3`.
pub struct Moments {
    groups: Vec<(usize, usize)>,
    cache: Map<Q>,
}

impl Moments {
    pub fn new(groups: &[(usize, usize)]) -> Self {
        Moments {
            groups: groups.to_vec(),
            cache: Map::default(),
        }
    }
    pub fn get(&mut self, key: u64) -> Q {
        if key & PARITY_MASK != 0 {
            return Q::zero();
        }
        if let Some(v) = self.cache.get(&key) {
            return v.clone();
        }
        let mut prod = Q::one();
        for (start, dim) in &self.groups {
            let exps: Vec<u32> = (0..*dim)
                .map(|j| ((key >> (8 * (start + j))) & 0xff) as u32)
                .collect();
            prod *= sphere_monomial_average(&exps).expect("positive dimension");
            if prod.is_zero() {
                break;
            }
        }
        self.cache.insert(key, prod.clone());
        prod
    }
    pub fn expect(&mut self, p: &Poly) -> Q {
        let mut s = Q::zero();
        for (k, c) in &p.t {
            if k & PARITY_MASK != 0 {
                continue;
            }
            let m = self.get(*k);
            if !m.is_zero() {
                s += c * m;
            }
        }
        s
    }
    /// `E[a b]` without forming the product: terms are paired only when the parities of
    /// all exponents agree, since every odd moment vanishes.
    pub fn expect_product(&mut self, a: &Poly, b: &Poly) -> Q {
        let mut by_parity: HashMap<u64, Vec<(u64, Q)>, FxBuild> = HashMap::default();
        for (k, c) in &b.t {
            by_parity.entry(k & PARITY_MASK).or_default().push((*k, c.clone()));
        }
        let mut s = Q::zero();
        for (ka, ca) in &a.t {
            if let Some(list) = by_parity.get(&(ka & PARITY_MASK)) {
                let mut inner = Q::zero();
                for (kb, cb) in list {
                    let m = self.get(ka + kb);
                    if !m.is_zero() {
                        inner += cb * m;
                    }
                }
                if !inner.is_zero() {
                    s += ca * inner;
                }
            }
        }
        s
    }
}
