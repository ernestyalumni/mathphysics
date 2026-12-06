// Independent pointwise check. Compose the four actual flows in
// Q[s,t]/(s^3,t^3), carrying their log Jacobians along the moving link.
use super::*;
use lie_groups::Scalar;
use std::ops::{Add, Mul, Neg, Sub};

#[derive(Clone, Copy, Debug, PartialEq)]
struct Taylor([[Q; 3]; 3]);

impl From<Q> for Taylor {
    fn from(value: Q) -> Self {
        let mut p = [[Z; 3]; 3];
        p[0][0] = value;
        Self(p)
    }
}
impl Scalar for Taylor {
    fn from_i64(n: i64) -> Self {
        Self::from(Q::from(n))
    }
}
impl Add for Taylor {
    type Output = Self;
    fn add(self, b: Self) -> Self {
        Self(std::array::from_fn(|i| {
            std::array::from_fn(|j| self.0[i][j] + b.0[i][j])
        }))
    }
}
impl Neg for Taylor {
    type Output = Self;
    fn neg(self) -> Self {
        Self(self.0.map(|row| row.map(Neg::neg)))
    }
}
impl Sub for Taylor {
    type Output = Self;
    fn sub(self, b: Self) -> Self {
        self + (-b)
    }
}
impl Mul for Taylor {
    type Output = Self;
    fn mul(self, b: Self) -> Self {
        let mut p = [[Z; 3]; 3];
        for (i, row) in p.iter_mut().enumerate() {
            for (j, value) in row.iter_mut().enumerate() {
                for k in 0..=i {
                    for l in 0..=j {
                        *value = *value + self.0[k][l] * b.0[i - k][j - l];
                    }
                }
            }
        }
        Self(p)
    }
}

type Link = [Taylor; 4];
fn inverse([h, x, y, k]: Link) -> Link {
    [h, -x, -y, -k]
}
fn trace_word(word: &[Link]) -> Taylor {
    word.iter()
        .copied()
        .reduce(|a, b| hamilton(&a, &b))
        .unwrap()[0]
}

fn action(torus: Torus, u: Link, v: Link, w: Link) -> Taylor {
    let comm = |a, b| trace_word(&[a, b, inverse(a), inverse(b)]);
    match torus {
        Cell => comm(u, v),
        Strip => trace_word(&[w, inverse(v)]) + trace_word(&[u, v, inverse(u), inverse(w)]),
        Cube => comm(u, v) + comm(u, w) + comm(v, w),
    }
}

fn rotate(u: Link, s: Taylor) -> Link {
    let cos = Taylor::one() - Taylor::from(q(1, 2)) * s * s;
    hamilton(&[cos, Taylor::zero(), Taylor::zero(), s], &u)
}
fn shear([h, x, y, k]: Link, t: Taylor, log_j: &mut Taylor) -> Link {
    let l = x * x + y * y;
    *log_j = *log_j + Taylor::from_i64(2) * h * t - l * t * t;
    // h'=-L, k'=0, and (x+iy)'=(h-ik)(x+iy).
    let dx = h * x + k * y;
    let dy = h * y - k * x;
    let half = Taylor::from(q(1, 2));
    [
        h - l * t - h * l * t * t,
        x + t * dx + half * t * t * (-l * x + h * dx + k * dy),
        y + t * dy + half * t * t * (-l * y + h * dy - k * dx),
        k,
    ]
}
pub(super) fn verify() {
    let (mut s, mut t) = (Taylor::zero(), Taylor::zero());
    s.0[1][0] = O;
    t.0[0][1] = O;
    let v = [q(3, 5), Z, Z, q(4, 5)];
    let w = [q(1, 2), q(-1, 2), q(1, 2), q(1, 2)];
    let points = haar();
    for (u, _) in &points {
        let start = u.map(Taylor::from);
        let mut log_j = Taylor::zero();
        let first = shear(rotate(start, s), t, &mut log_j);
        let finish = shear(rotate(first, -s), -t, &mut log_j);
        for torus in [Cell, Strip, Cube] {
            let energy = |link| action(torus, link, v.map(Taylor::from), w.map(Taylor::from));
            let delta = energy(finish) - energy(start);
            for beta in [Z, O, q(3, 2)] {
                let log_density = log_j + Taylor::from(beta) * delta;
                let (_, square, remainder) = Field::Commutator.density_terms(torus, *u, v, w);
                let score2 = square[0] + beta * square[1] + beta * beta * square[2];
                // Both first directions vanish, so exp(log_density) needs
                // only the (1,1) and (2,2) coefficients at mixed order four.
                assert_eq!(log_density.0[1][1].pow(2), score2);
                assert_eq!(
                    q(4, 1) * log_density.0[2][2],
                    q(2, 1) * (remainder[0] + beta * remainder[1])
                );
            }
        }
    }
    println!(
        "direct four-flow Jacobian and action jets matched on {} link nodes x 3 tori x 3 couplings",
        points.len()
    );
}
