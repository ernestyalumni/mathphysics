//! YM-SUSY5r: exact checks registered in REGISTRATION.md.
//! Metric (+,-,-,-), index 0 is time, all tensor indices lowered unless stated.
//! Standard library only; checked i128 rationals.

use std::cmp::Ordering;
use std::ops::{Add, Div, Mul, Neg, Sub};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Rational {
    num: i128,
    den: i128,
}

fn gcd(a: i128, b: i128) -> i128 {
    if b == 0 { a.abs() } else { gcd(b, a % b) }
}

fn ratio(num: i128, den: i128) -> Rational {
    assert!(den != 0, "zero denominator");
    let g = gcd(num, den).max(1);
    let sign = if den < 0 { -1 } else { 1 };
    Rational { num: sign * num / g, den: sign * den / g }
}

fn int(n: i128) -> Rational {
    ratio(n, 1)
}

const ZERO: Rational = Rational { num: 0, den: 1 };

impl Add for Rational {
    type Output = Rational;
    fn add(self, o: Rational) -> Rational {
        let g = gcd(self.den, o.den);
        let (a, b) = (o.den / g, self.den / g);
        ratio(
            self.num.checked_mul(a).unwrap().checked_add(o.num.checked_mul(b).unwrap()).unwrap(),
            self.den.checked_mul(a).unwrap(),
        )
    }
}
impl Neg for Rational {
    type Output = Rational;
    fn neg(self) -> Rational {
        ratio(-self.num, self.den)
    }
}
impl Sub for Rational {
    type Output = Rational;
    fn sub(self, o: Rational) -> Rational {
        self + (-o)
    }
}
impl Mul for Rational {
    type Output = Rational;
    fn mul(self, o: Rational) -> Rational {
        let g1 = gcd(self.num, o.den).max(1);
        let g2 = gcd(o.num, self.den).max(1);
        ratio(
            (self.num / g1).checked_mul(o.num / g2).unwrap(),
            (self.den / g2).checked_mul(o.den / g1).unwrap(),
        )
    }
}
impl Div for Rational {
    type Output = Rational;
    fn div(self, o: Rational) -> Rational {
        self * ratio(o.den, o.num)
    }
}
impl PartialOrd for Rational {
    fn partial_cmp(&self, o: &Rational) -> Option<Ordering> {
        Some((*self - *o).num.cmp(&0))
    }
}

type Two = [[Rational; 4]; 4];
type Three = [[[Rational; 4]; 4]; 4];

fn metric(a: usize, b: usize) -> Rational {
    if a != b { ZERO } else if a == 0 { int(1) } else { int(-1) }
}

/// Raw curl (k_a T_bc - k_b T_ac)/2.
fn raw_curl(k: &[Rational; 4], t: &Two) -> Three {
    let half = ratio(1, 2);
    let mut u = [[[ZERO; 4]; 4]; 4];
    for a in 0..4 {
        for b in 0..4 {
            for c in 0..4 {
                u[a][b][c] = half * (k[a] * t[b][c] - k[b] * t[a][c]);
            }
        }
    }
    u
}

/// Trace removal, then removal of the totally antisymmetric part.
/// The input is antisymmetric in its first two indices.
fn hook(u: &Three) -> Three {
    let third = ratio(1, 3);
    let mut trace = [ZERO; 4];
    for b in 0..4 {
        for a in 0..4 {
            trace[b] = trace[b] + metric(a, a) * u[a][b][a];
        }
    }
    let mut v = [[[ZERO; 4]; 4]; 4];
    for a in 0..4 {
        for b in 0..4 {
            for c in 0..4 {
                let cyclic = third * (u[a][b][c] + u[b][c][a] + u[c][a][b]);
                v[a][b][c] = u[a][b][c]
                    - third * (metric(a, c) * trace[b] - metric(b, c) * trace[a])
                    - cyclic;
            }
        }
    }
    v
}

fn flat(t: &Three) -> Vec<Rational> {
    let mut out = Vec::with_capacity(64);
    for plane in t {
        for row in plane {
            out.extend_from_slice(row);
        }
    }
    out
}

struct Report {
    pass: u32,
    fail: u32,
}
impl Report {
    fn check(&mut self, name: &str, ok: bool) {
        if ok { self.pass += 1 } else { self.fail += 1 }
        println!("{} {}", if ok { "PASS" } else { "FAIL" }, name);
    }
}

/// Spin-two polarization sum S[ab][cd] for lowered indices at timelike k.
fn projector(k: &[Rational; 4], s: Rational) -> Vec<Vec<Rational>> {
    let mut p = [[ZERO; 4]; 4];
    for a in 0..4 {
        for b in 0..4 {
            p[a][b] = k[a] * k[b] / s - metric(a, b);
        }
    }
    let (half, third) = (ratio(1, 2), ratio(1, 3));
    let mut out = vec![vec![ZERO; 16]; 16];
    for a in 0..4 {
        for b in 0..4 {
            for c in 0..4 {
                for d in 0..4 {
                    out[4 * a + b][4 * c + d] =
                        half * (p[a][c] * p[b][d] + p[a][d] * p[b][c]) - third * p[a][b] * p[c][d];
                }
            }
        }
    }
    out
}

/// Sum over components of L S L^t for a linear map given by its columns.
fn contracted(columns: &[Vec<Rational>], sum: &[Vec<Rational>]) -> Rational {
    let mut total = ZERO;
    for component in 0..columns[0].len() {
        for x in 0..16 {
            if columns[x][component] == ZERO {
                continue;
            }
            for y in 0..16 {
                total = total + columns[x][component] * sum[x][y] * columns[y][component];
            }
        }
    }
    total
}

fn part_a(report: &mut Report) {
    // (omega, p1, p2, p3) as numerators over a common denominator.
    let samples: [([i128; 4], i128); 6] = [
        ([1, 0, 0, 0], 1),
        ([5, 0, 0, 3], 2),
        ([7, 2, 3, 6], 5),
        ([9, 1, -4, 2], 3),
        ([10, 9, 2, -3], 7),
        ([101, 100, 1, 2], 10),
    ];
    let (mut a1, mut a2, mut a3, mut a4, mut a5, mut a6) = (true, true, true, true, true, true);
    for (numerators, den) in samples {
        // Lowered momentum: spatial signs flip, which squares away but is kept.
        let k = [
            ratio(numerators[0], den),
            ratio(-numerators[1], den),
            ratio(-numerators[2], den),
            ratio(-numerators[3], den),
        ];
        let energy = k[0] * k[0];
        let momentum = k[1] * k[1] + k[2] * k[2] + k[3] * k[3];
        let s = energy - momentum;
        assert!(s > ZERO);
        let kk = energy + momentum;
        let sum = projector(&k, s);
        let (mut projected, mut removed) = (Vec::new(), Vec::new());
        for x in 0..16 {
            let mut t = [[ZERO; 4]; 4];
            t[x / 4][x % 4] = int(1);
            let raw = raw_curl(&k, &t);
            let cut = hook(&raw);
            let difference: Vec<Rational> =
                flat(&raw).iter().zip(flat(&cut)).map(|(u, v)| *u - v).collect();
            projected.push(flat(&cut));
            removed.push(difference);
        }
        let total = contracted(&projected, &sum);
        a1 &= total == ratio(1, 2) * (int(3) * kk + s + kk * kk / s);
        a2 &= contracted(&removed, &sum) == ZERO;
        let weight = s * s * total;
        let y = s / energy;
        let quotient = weight / (s * energy * energy);
        a3 &= quotient == int(2) + y - y * y / int(2)
            && quotient >= int(2)
            && quotient <= ratio(5, 2);
        let mut scalar = [[ZERO; 4]; 4];
        for b in 0..4 {
            for c in 0..4 {
                scalar[b][c] = k[b] * k[c] - s * metric(b, c);
            }
        }
        let raw = raw_curl(&k, &scalar);
        a4 &= flat(&hook(&raw)).iter().all(|v| *v == ZERO);
        a6 &= flat(&raw).iter().any(|v| *v != ZERO);
        let mut tensor = ZERO;
        for x in 0..16 {
            tensor = tensor + sum[x][x];
        }
        tensor = s * s * tensor;
        a5 &= tensor == ratio(7, 3) * s * s + int(2) * s * kk + ratio(2, 3) * kk * kk
            && tensor >= ratio(2, 3) * energy * energy;
    }
    report.check("A1 summed curl weight (3K+s+K^2/s)/2", a1);
    report.check("A2 projection removes nothing on spin two", a2);
    report.check("A3 W/(s w^4)=2+y-y^2/2 in [2,5/2]", a3);
    report.check("A4 scalar amplitude is killed", a4);
    report.check("A5 tensor weight 7/3 s^2+2sK+2/3 K^2 >= 2/3 w^4", a5);
    report.check("A6 control: raw curl of the scalar amplitude nonzero", a6);
}

/// Points as integer directions n with |n|^2 = m, and weights.
fn design(with_cube: bool) -> Vec<([i128; 3], i128, Rational)> {
    let mut points = Vec::new();
    let axis_weight = if with_cube { ratio(1, 15) } else { ratio(1, 6) };
    for i in 0..3 {
        for sign in [1, -1] {
            let mut n = [0; 3];
            n[i] = sign;
            points.push((n, 1, axis_weight));
        }
    }
    if with_cube {
        for x in [1, -1] {
            for y in [1, -1] {
                for z in [1, -1] {
                    points.push(([x, y, z], 3, ratio(3, 40)));
                }
            }
        }
    }
    points
}

fn delta(a: usize, b: usize) -> Rational {
    if a == b { int(1) } else { ZERO }
}

/// Averages of scalar and Maxwell pair tensors in units omega = 1.
fn pair_average(with_cube: bool, maxwell: bool) -> Vec<Vec<Rational>> {
    let third = ratio(1, 3);
    let mut out = vec![vec![ZERO; 9]; 9];
    for (n, square, weight) in design(with_cube) {
        let nn = |i: usize, j: usize| ratio(n[i] * n[j], square);
        for x in 0..9 {
            for y in 0..9 {
                let (i, j, k, l) = (x / 3, x % 3, y / 3, y % 3);
                let value = if maxwell {
                    let p = |a: usize, b: usize| delta(a, b) - nn(a, b);
                    int(8) * (p(i, k) * p(j, l) + p(i, l) * p(j, k) - p(i, j) * p(k, l))
                } else {
                    // t_ij = 2(delta_ij - n_i n_j); traceless part.
                    let t = |a: usize, b: usize| int(2) * (third * delta(a, b) - nn(a, b));
                    t(i, j) * t(k, l)
                };
                out[x][y] = out[x][y] + weight * value;
            }
        }
    }
    out
}

fn is_multiple(average: &[Vec<Rational>], c: Rational) -> bool {
    let (half, third) = (ratio(1, 2), ratio(1, 3));
    (0..81).all(|z| {
        let (x, y) = (z / 9, z % 9);
        let (i, j, k, l) = (x / 3, x % 3, y / 3, y % 3);
        let unit = half * (delta(i, k) * delta(j, l) + delta(i, l) * delta(j, k))
            - third * delta(i, j) * delta(k, l);
        average[x][y] == c * unit
    })
}

/// Check the scalar pair tensor against the covariant amplitude at one point.
fn scalar_tensor_agrees() -> bool {
    // n = (2,1,2)/3, omega = 1: p = (1,n), q = (1,-n), lowered indices.
    let n = [ratio(2, 3), ratio(1, 3), ratio(2, 3)];
    let p = [int(1), -n[0], -n[1], -n[2]];
    let q = [int(1), n[0], n[1], n[2]];
    let dot = p[0] * q[0] - (p[1] * q[1] + p[2] * q[2] + p[3] * q[3]);
    let t = |a: usize, b: usize| p[a] * q[b] + q[a] * p[b] - metric(a, b) * dot;
    (0..4).all(|a| t(0, a) == ZERO)
        && (0..9).all(|x| {
            let (i, j) = (x / 3, x % 3);
            t(i + 1, j + 1) == int(2) * (delta(i, j) - n[i] * n[j])
        })
}

/// Check the Maxwell polarization sum against explicit fields for n = e3.
fn maxwell_tensor_agrees() -> bool {
    let unit = [[int(1), ZERO, ZERO], [ZERO, int(1), ZERO]];
    let turn = |e: &[Rational; 3]| [-e[1], e[0], ZERO]; // e3 x e
    let mut sum = vec![vec![ZERO; 9]; 9];
    for first in &unit {
        for second in &unit {
            let (b1, b2) = (turn(first), turn(second).map(|v| -v));
            let dot: Rational = (0..3).fold(ZERO, |acc, i| acc + first[i] * second[i] + b1[i] * b2[i]);
            let t = |i: usize, j: usize| {
                delta(i, j) * dot
                    - (first[i] * second[j] + first[j] * second[i] + b1[i] * b2[j] + b1[j] * b2[i])
            };
            for x in 0..9 {
                for y in 0..9 {
                    sum[x][y] = sum[x][y] + t(x / 3, x % 3) * t(y / 3, y % 3);
                }
            }
        }
    }
    let p = |a: usize, b: usize| delta(a, b) - if a == 2 && b == 2 { int(1) } else { ZERO };
    (0..81).all(|z| {
        let (x, y) = (z / 9, z % 9);
        let (i, j, k, l) = (x / 3, x % 3, y / 3, y % 3);
        sum[x][y] == int(8) * (p(i, k) * p(j, l) + p(i, l) * p(j, k) - p(i, j) * p(k, l))
    })
}

fn part_b(report: &mut Report) {
    let scalar = ratio(8, 15);
    let maxwell = ratio(32, 5);
    report.check(
        "B1 scalar pair density 8/15 times the spin-two projector",
        scalar_tensor_agrees() && is_multiple(&pair_average(true, false), scalar),
    );
    report.check(
        "B2 Maxwell pair density 32/5, ratio 12",
        maxwell_tensor_agrees()
            && is_multiple(&pair_average(true, true), maxwell)
            && maxwell / scalar == int(12),
    );
    report.check(
        "B3 control: axis points alone are not isotropic",
        !is_multiple(&pair_average(false, false), scalar),
    );
}

fn part_c(report: &mut Report) {
    let one = int(1);
    let (mut c1, mut c2, mut c3) = (true, true, false);
    for alpha in [ratio(5, 4), ratio(3, 2), int(2), int(3), int(4)] {
        let p = alpha / (one + alpha);
        let gain = int(2) * p - one;
        let kappa = int(4) * alpha / (alpha - one);
        let threshold = int(8) * alpha / (alpha - one);
        c1 &= gain > ZERO && int(4) * p / gain == kappa && int(8) * p / gain == threshold;
        let lambda = threshold + one;
        let length = int(4) * p - kappa * gain;
        let scale = int(8) * p - lambda * gain;
        let mut n = 9;
        while !((int(8) - int(n)) * p + lambda < ZERO && (int(4) - int(n)) * p + kappa < ZERO) {
            n += 1;
            assert!(n < 1000);
        }
        c2 &= length == ZERO && scale < ZERO;
        println!("     alpha {}/{}: kappa {}/{}, lambda threshold {}/{}, N {}",
            alpha.num, alpha.den, kappa.num, kappa.den, threshold.num, threshold.den, n);
        if alpha == ratio(3, 2) {
            c3 = kappa == int(12) && threshold == int(24);
        }
    }
    let p = ratio(1, 2);
    let c4 = (0..200).all(|lambda| int(8) * p - int(lambda) * (int(2) * p - one) == int(4));
    report.check("C1 thresholds 4a/(a-1) and 8a/(a-1)", c1);
    report.check("C2 induction exponents close with finite N", c2);
    report.check("C3 alpha=3/2 gives 12 and 24", c3);
    report.check("C4 control: alpha=1 leaves exponent 4 for every lambda", c4);
}

fn part_d(report: &mut Report) {
    let (mut holds, mut control) = (true, false);
    for n in 0i128..=40 {
        for k in 0i128..=40 {
            for l in 0u32..=2 {
                for m in 0u32..=4 {
                    let left = (1 + n).pow(l) * (1 + n.max(k)).pow(m);
                    let step = (1 + (n - k).abs()).pow(l + m);
                    holds &= left <= (1 + k).pow(l + m) * step;
                    control |= left > (1 + k).pow(l) * step;
                }
            }
        }
    }
    report.check("D1 block weight inequality", holds);
    report.check("D2 control: weaker source weight fails", control);
}

fn part_e(report: &mut Report) {
    // Atom r_j at 2^-j; extremal choice saturating M(2^-j) = eps 4^-j, eps = 1.
    let depth = 20;
    let power = |j: usize| ratio(1, 1i128 << j);
    let moment_bound = |j: usize| power(j) * power(j);
    let atoms: Vec<Rational> = (0..=depth)
        .map(|j| {
            let next = if j == depth { ZERO } else { moment_bound(j + 1) };
            (moment_bound(j) - next) / power(j)
        })
        .collect();
    let (mut e1, mut e2) = (true, true);
    for j in 0..=depth {
        let mass = atoms[j..].iter().fold(ZERO, |acc, v| acc + *v);
        let moment = (j..=depth).fold(ZERO, |acc, i| acc + power(i) * atoms[i]);
        e1 &= moment == moment_bound(j) && mass <= int(4) * power(j);
        e2 &= moment <= power(j) * mass;
    }
    report.check("E1 moment bound gives mass <= 4 eps u", e1);
    report.check("E2 moment <= u times mass", e2);
}

fn main() {
    let mut report = Report { pass: 0, fail: 0 };
    part_a(&mut report);
    part_b(&mut report);
    part_c(&mut report);
    part_d(&mut report);
    part_e(&mut report);
    println!("total: {} pass, {} fail", report.pass, report.fail);
    if report.fail > 0 {
        std::process::exit(1);
    }
}
