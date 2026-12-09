use num_bigint::BigInt as Z;
use num_integer::Integer;
use num_rational::BigRational as Q;
use num_traits::{One, Zero};

fn factorial(n: usize) -> Z {
    (1..=n).product()
}

// Gaussian pairings on 2k legs, and the corresponding radial moment in R^4.
fn pairings(k: usize) -> Z {
    (1..=k).map(|j| 2 * j - 1).product()
}

fn radial(k: usize) -> Z {
    factorial(k + 1) << k
}

struct Poly {
    coeff: Vec<Z>,
    denom: Z,
}

impl Poly {
    fn exp_taylor(p: usize, q: usize, degree: usize) -> Self {
        let denom = Z::from(q).pow(degree as u32) * factorial(degree);
        let mut coeff = vec![denom.clone()];
        for j in 1..=degree {
            coeff.push(&coeff[j - 1] * p / (q * j));
        }
        Self { coeff, denom }
    }

    fn product(&self, rhs: &Self) -> Self {
        let mut coeff = vec![Z::zero(); self.coeff.len() + rhs.coeff.len() - 1];
        for (i, a) in self.coeff.iter().enumerate() {
            for (j, b) in rhs.coeff.iter().enumerate() {
                coeff[i + j] += a * b;
            }
        }
        Self {
            coeff,
            denom: &self.denom * &rhs.denom,
        }
    }

    // Integrate P(A.s) Q(B.s) over one spherical spin. The output is
    // a monomial polynomial in A.B. Pair exactly l legs across the two groups.
    fn integrate_spin(&self, rhs: &Self) -> Self {
        let degree = self.coeff.len().min(rhs.coeff.len()) - 1;
        let max_pairs = (self.coeff.len() + rhs.coeff.len() - 2) / 2;
        let common = radial(max_pairs);
        let scales: Vec<_> = (0..=max_pairs).map(|r| &common / radial(r)).collect();
        let counts = |size: usize| -> Vec<Vec<Z>> {
            (0..size)
                .map(|m| {
                    let mut choose = Z::one();
                    (0..=m)
                        .map(|l| {
                            let value = &choose * pairings((m - l) / 2);
                            choose = choose.clone() * (m - l) / (l + 1);
                            value
                        })
                        .collect()
                })
                .collect()
        };
        let side = counts(self.coeff.len().max(rhs.coeff.len()));
        let permutations: Vec<_> = (0..=degree).map(factorial).collect();
        let mut coeff = vec![Z::zero(); degree + 1];
        for (m, a) in self.coeff.iter().enumerate() {
            for n in ((m % 2)..rhs.coeff.len()).step_by(2) {
                let weight = a * &rhs.coeff[n] * &scales[(m + n) / 2];
                for l in ((m % 2)..=m.min(n)).step_by(2) {
                    let count = &side[m][l] * &side[n][l] * &permutations[l];
                    coeff[l] += &weight * count;
                }
            }
        }
        Self {
            coeff,
            denom: &self.denom * &rhs.denom * common,
        }
    }
}

#[derive(Clone, Copy)]
enum Twist {
    Flat,
    Center,
    Diagonal,
    QuarterTurn,
}

struct Integrals {
    z: Q,
    x: Q,
    y: Q,
}

// x=A.B, y=A.O B. Average P(x)Q(y) and the insertions x and y.
// The three integrals use the same exact denominator.
fn endpoints(a: &Poly, b: &Poly, twist: Twist) -> Integrals {
    let max_power = a.coeff.len().max(b.coeff.len());
    let max_pairs = (a.coeff.len() + b.coeff.len() - 1) / 2;
    let radial_scale = radial(max_pairs);
    let lcm = (1..=max_power + 1).fold(Z::one(), |u, n| u.lcm(&Z::from(n)));
    let axis_scale = &lcm * &lcm;
    let scale: Vec<_> = (0..=max_pairs).map(|r| &radial_scale / radial(r)).collect();
    let pairs: Vec<_> = (0..=max_pairs).map(pairings).collect();
    let flat: Vec<_> = (0..=max_pairs)
        .map(|r| &pairs[r] * &scale[r] * &axis_scale)
        .collect();
    let moment = |m: usize, n: usize| {
        let r = (m + n) / 2;
        match twist {
            _ if (m + n) % 2 == 1 => Z::zero(),
            Twist::Flat => flat[r].clone(),
            Twist::Center if n % 2 == 1 => -&flat[r],
            Twist::Center => flat[r].clone(),
            _ if n % 2 == 1 => Z::zero(),
            Twist::Diagonal => &flat[r] * (2 * r + 1) / ((m + 1) * (n + 1)),
            Twist::QuarterTurn => &scale[r] * &axis_scale * &pairs[m / 2] * &pairs[n / 2],
        }
    };
    let mut sums = [Z::zero(), Z::zero(), Z::zero()];
    for (m, am) in a.coeff.iter().enumerate() {
        for (n, bn) in b.coeff.iter().enumerate() {
            let weight = am * bn;
            if (m + n) % 2 == 0 {
                sums[0] += &weight * moment(m, n);
            } else {
                sums[1] += &weight * moment(m + 1, n);
                sums[2] += &weight * moment(m, n + 1);
            }
        }
    }
    let denom = &a.denom * &b.denom * radial_scale * axis_scale;
    let [z, x, y] = sums.map(|s| Q::new(s, denom.clone()));
    Integrals { z, x, y }
}

struct Bounds {
    lo: Q,
    hi: Q,
}
impl Bounds {
    fn enclose(v: &Q, error: &Q) -> Self {
        Self {
            lo: v - error,
            hi: v + error,
        }
    }
    fn over(&self, rhs: &Self) -> Self {
        assert!(rhs.lo > Q::zero() && self.lo >= Q::zero());
        Self {
            lo: &self.lo / &rhs.hi,
            hi: &self.hi / &rhs.lo,
        }
    }
    fn quarter_sum(&self, rhs: &Self, subtract: bool) -> Self {
        let four = Z::from(4);
        if subtract {
            Self {
                lo: (&self.lo - &rhs.hi) / &four,
                hi: (&self.hi - &rhs.lo) / &four,
            }
        } else {
            Self {
                lo: (&self.lo + &rhs.lo) / &four,
                hi: (&self.hi + &rhs.hi) / &four,
            }
        }
    }
    fn decimal(&self, places: usize) -> String {
        let scale = Z::from(10u8).pow(places as u32);
        let half = Q::new(1.into(), 2.into());
        let round = |x: &Q| (x * &scale + &half).floor().to_integer();
        let rounded = round(&self.lo);
        assert_eq!(
            rounded,
            round(&self.hi),
            "interval straddles a rounding boundary"
        );
        assert!(rounded >= Z::zero());
        format!("{}.{:0places$}", &rounded / &scale, &rounded % &scale)
    }
}

fn normalized(a: &Integrals, error: &Q) -> (Bounds, Bounds) {
    let z = Bounds::enclose(&a.z, error);
    (
        Bounds::enclose(&a.x, error).over(&z),
        Bounds::enclose(&a.y, error).over(&z),
    )
}

pub fn evaluate(p: usize, q: usize) {
    // Uniform absolute error for either an unnormalized numerator or a
    // partition integral on any graph here (at most seven bonds and an observable of magnitude at most one).
    let bound = (Z::from(3u8).pow(p.div_ceil(q) as u32) + Z::one()).pow(6);
    let mut degree = 2 * p.div_ceil(q);
    let error = loop {
        let k = (degree + 1) as u32;
        let err = Q::new(
            14 * &bound * Z::from(p).pow(k),
            Z::from(q).pow(k) * factorial(degree + 1),
        );
        if err < Q::new(Z::one(), Z::from(10u8).pow(28)) {
            break err;
        }
        degree += 2;
    };
    let edge = Poly::exp_taylor(p, q, degree);
    let path2 = edge.integrate_spin(&edge);
    if (p, q) == (2, 1) {
        let flat = endpoints(&path2, &path2, Twist::Flat);
        let twist = endpoints(&path2, &path2, Twist::QuarterTurn);
        let (c, ch) = normalized(&twist, &error);
        let c0 = normalized(&flat, &error).0;
        let ratio = Bounds::enclose(&twist.z, &error).over(&Bounds::enclose(&flat.z, &error));
        println!(
            "cycle C0={} C={} Ch={} Z/Z0={} C0_extra={}",
            c0.decimal(12),
            c.decimal(12),
            ch.decimal(12),
            ratio.decimal(12),
            c0.decimal(16)
        );
    }
    let path3 = path2.integrate_spin(&edge);
    let direct = edge.product(&path3);
    let flat = endpoints(&direct, &path3, Twist::Flat);
    let center = endpoints(&direct, &path3, Twist::Center);
    let diag = endpoints(&direct, &path3, Twist::Diagonal);
    let c0 = normalized(&flat, &error).0;
    let cc = Bounds::enclose(&center.x, &error).over(&Bounds::enclose(&center.z, &error));
    let (x, y) = normalized(&diag, &error);
    let m = x.quarter_sum(&y, false);
    let mp = x.quarter_sum(&y, true);
    let m0 = Bounds {
        lo: &c0.lo / Z::from(4),
        hi: &c0.hi / Z::from(4),
    };
    assert!(m.lo > m0.hi && x.hi < c0.lo && y.hi < x.lo && cc.hi < c0.lo);
    let z0 = Bounds::enclose(&flat.z, &error);
    let zc = Bounds::enclose(&center.z, &error).over(&z0);
    let zd = Bounds::enclose(&diag.z, &error).over(&z0);
    println!("theta {p}/{q} D={degree} C0={} m0={} x={} y={} m={} mp={} m/m0={} x/C0={} y/C0={} Cc={} Cc/C0={} Zc/Z0={} Zd/Z0={}",
             c0.decimal(12), m0.decimal(12), x.decimal(12), y.decimal(12), m.decimal(12), mp.decimal(12),
             m.over(&m0).decimal(12), x.over(&c0).decimal(12), y.over(&c0).decimal(12),
             cc.decimal(12), cc.over(&c0).decimal(12), zc.decimal(12), zd.decimal(12));
}
