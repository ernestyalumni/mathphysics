use lie_groups::{su2::quaternion_matrix, Complex, Matrix, RationalScalar, Scalar, So3Algebra};
use qft_symbolics::{polynomial::Poly, scalar::Q, sphere::sphere_monomial_average};
use std::collections::BTreeMap;
use std::ops::{Add, Mul, Neg, Sub};

const LABELS: usize = 4;
const MASKS: usize = 1 << LABELS;
const FULL: usize = MASKS - 1;
const COUPLING_ORDER: usize = 5;

// Each parameter can be truncated modulo its own square because the
// differentiation uses each label at most once.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Jet<T>([T; MASKS]);

impl<T: Scalar> Jet<T> {
    fn parameter(index: usize) -> Self {
        let mut result = Self::zero();
        result.0[1 << index] = T::one();
        result
    }
}

impl<T: Scalar> Add for Jet<T> {
    type Output = Self;

    fn add(self, rhs: Self) -> Self {
        Self(std::array::from_fn(|mask| {
            self.0[mask].clone() + rhs.0[mask].clone()
        }))
    }
}

impl<T: Scalar> Neg for Jet<T> {
    type Output = Self;

    fn neg(self) -> Self {
        Self(self.0.map(Neg::neg))
    }
}

impl<T: Scalar> Sub for Jet<T> {
    type Output = Self;

    fn sub(self, rhs: Self) -> Self {
        self + (-rhs)
    }
}

impl<T: Scalar> Mul for Jet<T> {
    type Output = Self;

    fn mul(self, rhs: Self) -> Self {
        let mut result = Self::zero();
        for (left_mask, left) in self.0.iter().enumerate() {
            if *left == T::zero() {
                continue;
            }
            for (right_mask, right) in rhs.0.iter().enumerate() {
                if left_mask & right_mask == 0 && *right != T::zero() {
                    let mask = left_mask | right_mask;
                    result.0[mask] = result.0[mask].clone() + left.clone() * right.clone();
                }
            }
        }
        result
    }
}

impl<T: Scalar> Scalar for Jet<T> {
    fn from_i64(value: i64) -> Self {
        let mut coefficients = std::array::from_fn(|_| T::zero());
        coefficients[0] = T::from_i64(value);
        Self(coefficients)
    }
}

impl<T: RationalScalar> RationalScalar for Jet<T> {
    fn from_q(value: Q) -> Self {
        let mut result = Self::zero();
        result.0[0] = T::from_q(value);
        result
    }
}

fn exp<T: RationalScalar + Copy, const N: usize>(
    argument: Matrix<Jet<T>, N, N>,
) -> Matrix<Jet<T>, N, N> {
    assert!(argument
        .rows()
        .iter()
        .flatten()
        .all(|v| v.0[0] == T::zero()));
    let mut term = Matrix::identity();
    let mut sum = term;
    for order in 1..=LABELS {
        term = (&term * &argument).scaled(Jet::from_q(Q::new(1, order as i128)));
        sum = &sum + &term;
    }
    sum
}

fn log<T: RationalScalar + Copy, const N: usize>(
    rotation: Matrix<Jet<T>, N, N>,
) -> Matrix<Jet<T>, N, N> {
    let increment = &rotation - &Matrix::identity();
    assert!(increment
        .rows()
        .iter()
        .flatten()
        .all(|v| v.0[0] == T::zero()));
    let mut power = increment;
    let mut sum = Matrix::zero();
    for order in 1..=LABELS {
        let sign = if order % 2 == 1 { 1 } else { -1 };
        sum = &sum + &power.scaled(Jet::from_q(Q::new(sign, order as i128)));
        power = &power * &increment;
    }
    sum
}

type Rotation = Matrix<Jet<Q>, 3, 3>;

fn coefficient(rotation: &Rotation, mask: usize) -> Matrix<Q, 3, 3> {
    rotation.map(|entry| entry.0[mask])
}

// Polynomial variable names are decimal indices for the independent
// sphere blocks. The moment cache is local to each graph integration.
struct SphereProduct<const D: usize>(BTreeMap<[u32; D], Q>);

impl<const D: usize> SphereProduct<D> {
    fn integrate(&mut self, polynomial: &Poly, blocks: usize) -> Q {
        polynomial
            .terms()
            .iter()
            .fold(Q::ZERO, |sum, (monomial, c)| {
                assert_eq!(c.im, Q::ZERO);
                let mut exponents = vec![[0; D]; blocks];
                for variable in monomial {
                    let index: usize = variable.parse().unwrap();
                    exponents[index / D][index % D] += 1;
                }
                let moment = exponents.into_iter().fold(c.re, |product, powers| {
                    product
                        * *self.0.entry(powers).or_insert_with(|| {
                            let value = sphere_monomial_average(&powers).unwrap();
                            Q::new(
                                value.numer().try_into().unwrap(),
                                value.denom().try_into().unwrap(),
                            )
                        })
                });
                sum + moment
            })
    }
}

fn spin_energy<const E: usize>(rotations: &[Rotation; E], spins: &[[Poly; 3]]) -> Jet<Poly> {
    assert_eq!(spins.len(), E + 1);
    Jet(std::array::from_fn(|mask| {
        let mut energy = Poly::zero();
        for (edge, rotation) in rotations.iter().enumerate() {
            for i in 0..3 {
                for j in 0..3 {
                    let entry = rotation[(i, j)].0[mask];
                    if !entry.is_zero() {
                        energy = energy
                            + Poly::from_q(entry)
                                * spins[edge][i].clone()
                                * spins[edge + 1][j].clone();
                    }
                }
            }
        }
        energy
    }))
}

type CouplingSeries = [Jet<Q>; COUPLING_ORDER + 1];

fn partition(energy: &Jet<Poly>, blocks: usize) -> CouplingSeries {
    let mut spheres = SphereProduct::<3>(BTreeMap::new());
    let mut term = Jet::<Poly>::one();
    std::array::from_fn(|order| {
        if order != 0 {
            term = term.clone() * energy.clone() * Jet::from_q(Q::new(1, order as i128));
        }
        Jet(std::array::from_fn(|mask| {
            spheres.integrate(&term.0[mask], blocks)
        }))
    })
}

fn series(at: &CouplingSeries, mask: usize) -> [Q; COUPLING_ORDER + 1] {
    at.map(|step| step.0[mask])
}

fn divide_series(
    numerator: [Q; COUPLING_ORDER + 1],
    denominator: [Q; COUPLING_ORDER + 1],
) -> [Q; COUPLING_ORDER + 1] {
    let mut result = [Q::ZERO; COUPLING_ORDER + 1];
    for (degree, n) in numerator.into_iter().enumerate() {
        let known = (1..=degree).fold(Q::ZERO, |sum, k| sum + denominator[k] * result[degree - k]);
        result[degree] = (n - known) / denominator[0];
    }
    result
}

fn print_series(name: &str, values: [Q; COUPLING_ORDER + 1]) {
    let values = values.map(|value| value.to_string());
    println!(
        "{name}, coefficients 0..{COUPLING_ORDER}: {}",
        values.join(", ")
    );
}

fn spin_variable(block: usize) -> [Poly; 3] {
    std::array::from_fn(|axis| Poly::var((3 * block + axis).to_string()))
}

fn spin_control() {
    let [a, b, c]: [Rotation; 3] = std::array::from_fn(|i| So3Algebra::basis(i).unwrap().matrix());
    let t: [Jet<Q>; LABELS] = std::array::from_fn(Jet::parameter);
    let zero = [Q::ZERO; COUPLING_ORDER + 1];

    let bond = spin_energy(
        &[exp(a.scaled(t[0] + t[1]))],
        &[spin_variable(0), spin_variable(1)],
    );
    let bond_z = partition(&bond, 2);
    let mut spheres = SphereProduct::<3>(BTreeMap::new());
    let [energy, first, second] = [0, 1, 3].map(|mask| bond.0[mask].clone());
    let mut weight = Poly::one();
    let local = std::array::from_fn(|degree| {
        if degree < 2 {
            Q::ZERO
        } else {
            let value = spheres.integrate(&(weight.clone() * first.clone() * first.clone()), 2);
            weight = weight.clone() * energy.clone() * Poly::from_q(Q::new(1, degree as i128 - 1));
            value
        }
    });
    let mut weight = Poly::one();
    let contact = std::array::from_fn(|degree| {
        if degree == 0 {
            Q::ZERO
        } else {
            let value = spheres.integrate(&(weight.clone() * second.clone()), 2);
            weight = weight.clone() * energy.clone() * Poly::from_q(Q::new(1, degree as i128));
            value
        }
    });
    assert_eq!(series(&bond_z, 3), zero);
    assert_eq!(contact, local.map(Neg::neg));
    assert_eq!(local[2], Q::new(2, 9));
    let bond_denominator = series(&bond_z, 0);
    println!("O(3), single free bond");
    print_series("E[X^2]", divide_series(local, bond_denominator));
    print_series("E[H_2]", divide_series(contact, bond_denominator));
    print_series("D^2 W", series(&bond_z, 3));

    let fx = a.scaled(t[0] + t[2]);
    let fy = b.scaled(t[1] + t[3]);
    let direct = [exp(fx), exp(&fy - &fx), exp(fy.scaled(-Jet::one()))];
    let residual = &(&direct[0] * &direct[1]) * &direct[2];
    let logarithm = log(residual);
    for index in 0..LABELS {
        assert_eq!(coefficient(&logarithm, 1 << index), Matrix::zero());
    }
    for i in 0..LABELS {
        for j in (i + 1)..LABELS {
            let cross_color = i % 2 != j % 2;
            assert_eq!(
                coefficient(&logarithm, (1 << i) | (1 << j)),
                coefficient(&c, 0).scaled(Q::new(i128::from(cross_color), 2))
            );
        }
    }
    assert_eq!(coefficient(&logarithm, FULL), Matrix::zero());
    assert_eq!(exp(logarithm), residual);

    let pin = [Poly::one(), Poly::zero(), Poly::zero()];
    let spins = [pin.clone(), spin_variable(0), spin_variable(1), pin];
    let lhs = partition(&spin_energy(&direct, &spins), 2);
    let rhs = partition(
        &spin_energy(&[Matrix::identity(), residual, Matrix::identity()], &spins),
        2,
    );
    assert_eq!(lhs, rhs);

    // The quadratic commutator is c/2 for the pairings 12|34 and 14|23.
    let response = partition(
        &spin_energy(
            &[
                Matrix::identity(),
                exp(c.scaled((t[0] + t[1]) * Jet::from_q(Q::new(1, 2)))),
                Matrix::identity(),
            ],
            &spins,
        ),
        2,
    );
    let denominator = series(&lhs, 0);
    let paired = series(&response, 3).map(|value| Q::from(2) * value);
    assert_eq!(series(&lhs, FULL), paired);
    assert_eq!(paired[3], Q::new(-1, 18));
    println!("O(3), three-bond path with both endpoints pinned to e1");
    println!("D B = 0, cross-color D^2 B = c/2, D_1234 B = 0");
    println!("W(dF) = W(B) in all 16 labeled coefficients at each checked coupling order");
    println!(
        "D_1234 (exp B)_11 = {}",
        coefficient(&residual, FULL)[(0, 0)]
    );
    print_series(
        "D_1234 W(dF)",
        divide_series(series(&lhs, FULL), denominator),
    );
    print_series(
        "two commutator Hessians",
        divide_series(paired, denominator),
    );
}

fn gauge_control() {
    let lift = |q: [Q; 4]| {
        quaternion_matrix(&q).map(|&value| {
            let mut jet = Jet::zero();
            jet.0[0] = value;
            jet
        })
    };
    let [a, b, c] = std::array::from_fn(|index| {
        lift(std::array::from_fn(|coordinate| {
            Q::from(i64::from(coordinate == index + 1))
        }))
    });
    let t: [Jet<Complex<Q>>; LABELS] = std::array::from_fn(Jet::parameter);
    let direction = &a.scaled(t[0] + t[2]) + &b.scaled(t[1] + t[3]);
    let exp_direction = exp(direction);
    let p = lift([Q::new(1, 2); 4]);
    let twisted_trace = (&p * &exp_direction)
        .trace()
        .0
        .map(|entry| entry.re / Q::from(2));
    let contact = [1, 5, 7, FULL].map(|mask| twisted_trace[mask]);
    assert_eq!(
        contact,
        [Q::new(-1, 2), Q::new(-1, 2), Q::new(1, 6), Q::new(1, 6)]
    );
    assert_eq!(twisted_trace[3], Q::ZERO);

    let v = lift([Q::new(3, 5), Q::ZERO, Q::ZERO, Q::new(4, 5)]);
    let v_inverse = lift([Q::new(3, 5), Q::ZERO, Q::ZERO, Q::new(-4, 5)]);
    let plaquette = &(&(&exp_direction * &v) * &exp(direction.scaled(-Jet::one()))) * &v_inverse;
    let coboundary = log(plaquette);
    let mixed = coboundary.map(|entry| entry.0[FULL]);
    let unit_c = c.map(|entry| entry.0[0]);
    let fourth = Q::new(-448, 625);
    assert_eq!(mixed, unit_c.scaled(Complex::real(fourth)));

    // In the slice V = v0 + r e3, z is the third component of Ad_U e3.
    // Integrate the curvature integrand at beta = 0 over both Haar links.
    let u0 = Poly::var("0");
    let u3 = Poly::var("3");
    let v0 = Poly::var("4");
    let z = Poly::from_i64(2) * (u0.clone() * u0 + u3.clone() * u3) - Poly::one();
    let v0_squared = v0.clone() * v0;
    let r_squared = Poly::one() - v0_squared.clone();
    let p0 = v0_squared + r_squared.clone() * z.clone();
    let integrand = Poly::from_i64(4) * p0 * r_squared * (Poly::one() - z.clone() * z);
    let haar_moment = SphereProduct::<4>(BTreeMap::new()).integrate(&integrand, 2);
    assert_eq!(haar_moment, Q::new(1, 3));

    println!("SU(2), local trace control at P = (1,1,1,1)/2 and b = 1");
    println!(
        "D_1 H, D_13 H, D_123 H, D_1234 H: {}",
        contact.map(|value| value.to_string()).join(", ")
    );
    println!("SU(2), one-cell torus Ward control");
    println!("Haar integral of tau(P) |C'(0)|^2 = {haar_moment}");
    println!("D_1234 of induced plaquette log at U = 1, V = (3+4e3)/5: {fourth} e3");
}

fn main() {
    spin_control();
    gauge_control();
}
