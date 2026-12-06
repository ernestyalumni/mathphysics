// Exact Haar cubature for the second link-flow derivative and the fourth
// derivative of its two-color commutator. All weights include normalized Haar.
mod flow_check;
use lie_groups::su2::hamilton;
use qft_symbolics::{scalar::Q, sphere::sphere_monomial_average};

type Quaternion = [Q; 4];
type Rule = Vec<(Quaternion, Q)>;
const Z: Q = Q::ZERO;
const O: Q = Q::ONE;

fn q(n: i128, d: i128) -> Q {
    Q::new(n, d)
}
fn signed(nodes: &mut Rule, point: Quaternion, weight: Q) {
    let axes: Vec<_> = (0..4).filter(|&i| point[i] != Z).collect();
    let count = 1 << axes.len();
    for mask in 0..count {
        let mut p = point;
        for (bit, &axis) in axes.iter().enumerate() {
            if mask & (1 << bit) != 0 {
                p[axis] = -p[axis];
            }
        }
        nodes.push((p, weight / q(count, 1)));
    }
}

fn haar() -> Rule {
    let mut nodes = Vec::new();
    for i in 0..4 {
        let mut p = [Z; 4];
        p[i] = O;
        signed(&mut nodes, p, q(143, 1152 * 4));
        for j in 0..4 {
            if i != j {
                let mut p = [Z; 4];
                p[i] = q(3, 5);
                p[j] = q(4, 5);
                signed(&mut nodes, p, q(625, 1152 * 12));
            }
        }
    }
    signed(&mut nodes, [q(1, 2); 4], q(1, 3));
    // Sign orbits integrate every odd monomial to zero.
    for a in 0..=3 {
        for b in 0..=3 - a {
            for c in 0..=3 - a - b {
                for d in 0..=3 - a - b - c {
                    let powers = [a, b, c, d].map(|n| 2 * n);
                    let reference = sphere_monomial_average(&powers).unwrap();
                    let value = nodes.iter().fold(Z, |sum, (p, w)| {
                        sum + *w * (0..4).fold(O, |prod, i| prod * p[i].pow(powers[i] as usize))
                    });
                    assert_eq!(
                        value,
                        q(
                            reference.numer().try_into().unwrap(),
                            reference.denom().try_into().unwrap()
                        )
                    );
                }
            }
        }
    }
    nodes
}

fn spectator() -> Rule {
    // V = v0 + r e3. Both choices of the oriented axis give the same
    // second and mixed fourth derivative, so the signed radius is symmetric.
    let mut nodes = Vec::new();
    signed(&mut nodes, [O, Z, Z, Z], q(7, 128));
    signed(&mut nodes, [Z, Z, Z, O], O - q(7, 128) - q(625, 1152));
    signed(&mut nodes, [q(3, 5), Z, Z, q(4, 5)], q(625, 1152));
    for (d, moment) in [(0, O), (2, q(1, 4)), (4, q(1, 8))] {
        assert_eq!(
            nodes.iter().fold(Z, |s, (v, w)| s + *w * v[0].pow(d)),
            moment
        );
    }
    nodes
}

#[derive(Clone, Copy)]
enum Torus {
    Cell,
    Strip,
    Cube,
}
use Torus::*;

fn dot(p: Quaternion, s: Quaternion) -> Q {
    (0..4).fold(Z, |sum, i| sum + p[i] * s[i])
}

// Polarize the two occurrences of U in the oriented plaquette trace.
fn face(left: Quaternion, right: Quaternion, v: Quaternion, w: Quaternion) -> Q {
    dot(hamilton(&left, &v), hamilton(&w, &right))
}
fn dependent(torus: Torus, left: Quaternion, right: Quaternion, v: Quaternion, w: Quaternion) -> Q {
    match torus {
        Cell => face(left, right, v, v),
        Strip => face(left, right, v, w),
        Cube => face(left, right, v, v) + face(left, right, w, w),
    }
}

#[derive(Clone, Copy)]
enum Field {
    B,
    Commutator,
}
impl Field {
    fn color(self, [_, x, y, _]: Quaternion) -> Quaternion {
        match self {
            Self::B => [Z, x, y, Z],
            Self::Commutator => [Z, y, -x, Z],
        }
    }
    fn density_terms(
        self,
        torus: Torus,
        u: Quaternion,
        v: Quaternion,
        w: Quaternion,
    ) -> (Q, [Q; 3], [Q; 2]) {
        let two = q(2, 1);
        let p = self.color(u);
        let du = hamilton(&p, &u);
        let changing_axis = hamilton(&self.color(du), &u);
        let unit_acceleration = hamilton(&p, &du);
        let ddu = std::array::from_fn(|i| changing_axis[i] + unit_acceleration[i]);
        let f = |l, r| dependent(torus, l, r, v, w);
        let other_faces = match torus {
            Cell => Z,
            Strip => dot(v, w),
            Cube => face(v, v, w, w),
        };
        let energy = f(u, u) + other_faces;
        let first = f(du, u) + f(u, du);
        let second = f(ddu, u) + two * f(du, du) + f(u, ddu);
        let div = match self {
            Self::B => two * u[0],
            Self::Commutator => -two * u[3],
        };
        let d_div = -two * (u[1].pow(2) + u[2].pow(2));
        (
            energy,
            [div * div, two * div * first, first * first],
            [d_div, second],
        )
    }
}

fn run(torus: Torus, name: &str, nodes: &Rule, field: Field) {
    let identity = vec![([O, Z, Z, Z], O)];
    let third = if matches!(torus, Cell) {
        &identity
    } else {
        nodes
    };
    let mut square = [Z; 3];
    let mut remainder = [Z; 3];
    let factor = if matches!(field, Field::B) {
        O
    } else {
        q(2, 1)
    };
    for &(v, wv) in &spectator() {
        for &(u, wu) in nodes {
            for &(w, ww) in third {
                let (f, s, r) = field.density_terms(torus, u, v, w);
                let weight = factor * wu * wv * ww;
                let weight_series = [O, f, f * f / q(2, 1)];
                for n in 0..=2 {
                    for j in 0..=n {
                        square[n] = square[n] + weight * weight_series[n - j] * s[j];
                        if j < r.len() {
                            remainder[n] = remainder[n] + weight * weight_series[n - j] * r[j];
                        }
                    }
                }
            }
        }
    }
    assert_eq!(square, remainder.map(|x| -x));
    let show = |a: [Q; 3]| format!("[{}, {}, {}]", a[0], a[1], a[2]);
    let order = if matches!(field, Field::B) { 2 } else { 4 };
    println!(
        "{name} D{order}  square {}  remainder {}  sum [0, 0, 0]",
        show(square),
        show(remainder)
    );
}

fn strip_source_hessian(nodes: &Rule) {
    // Different base vertices have independent frame averages. At one
    // vertex the squared first color insertion averages to (1-u^2)/3.
    let mut diagonal = [Z; 2];
    for (v, wv) in spectator() {
        for &(u, wu) in nodes {
            for &(w, ww) in nodes {
                let faces = [dot(w, v), face(u, u, v, w)];
                let action = faces[0] + faces[1];
                for (entry, trace) in diagonal.iter_mut().zip(faces) {
                    *entry =
                        *entry + wu * wv * ww * ((O - trace.pow(2)) / q(3, 1) - trace * action);
                }
            }
        }
    }
    assert_eq!(diagonal, [q(-1, 16); 2]);
    println!(
        "2x1 external-source Hessian beta^2 diagonals {}, {}; opposite-face curvature {}",
        diagonal[0],
        diagonal[1],
        diagonal[0] + diagonal[1]
    );
}

fn twist_moments(nodes: &Rule) {
    // Direct commutator word and the independent tensor-power character recursion.
    let mut moments = [Z; 5];
    for &(u, wu) in nodes {
        // Here we need V-moments through degree eight for the fourth power.
        // Instead fix e3 and integrate r^(2j) by the Haar moment recurrence.
        let perpendicular = u[1].pow(2) + u[2].pow(2);
        // Only the first three powers use the degree-six U cubature.
        for (n, m) in moments.iter_mut().enumerate().take(4) {
            let mut binomial = O;
            let mut radius = O;
            for j in 0..=n {
                *m = *m + wu * binomial * (-q(2, 1) * perpendicular).pow(j) * radius;
                radius = radius * q(3 + 2 * j as i128, 4 + 2 * j as i128);
                binomial = binomial * q((n - j) as i128, (j + 1) as i128);
            }
        }
    }
    // L = |u_perp|^2 is uniform on [0,1] (two coordinates out of four).
    // Conditional on V, scalar([U,V]) = 1 - 2 r^2 L.
    let mut reps = vec![1_i128];
    for n in 0..=4 {
        let schur = reps
            .iter()
            .enumerate()
            .fold(Z, |sum, (j, &m)| sum + q(m, (j + 1) as i128))
            / q(1 << n, 1);
        let mut direct = Z;
        let (mut binomial, mut radius) = (O, O);
        for j in 0..=n {
            direct = direct + binomial * q(-2, 1).pow(j) * radius / q((j + 1) as i128, 1);
            radius = radius * q(3 + 2 * j as i128, 4 + 2 * j as i128);
            binomial = binomial * q((n - j) as i128, (j + 1) as i128);
        }
        assert_eq!(schur, direct);
        if n < 4 {
            assert_eq!(direct, moments[n]);
        }
        moments[n] = direct;
        let mut next = vec![0; reps.len() + 1];
        for (j, &m) in reps.iter().enumerate() {
            next[j + 1] += m;
            if j > 0 {
                next[j - 1] += m;
            }
        }
        reps = next;
    }
    let [_, m1, m2, m3, m4] = moments;
    let cubic = m3 / q(6, 1) - m1 * m2 / q(2, 1);
    println!("cell Haar scalar moments [1, {m1}, {m2}, {m3}, {m4}]");
    println!("cell t-/t+ coefficients x, x^3: {m1}, {cubic}");
    println!(
        "cell log Z(x)-log Z(-x) coefficients x, x^3: {}, {}",
        q(2, 1) * m1,
        q(2, 1) * (cubic + m1.pow(3) / q(3, 1))
    );
}

fn main() {
    let nodes = haar();
    println!("Coefficients of beta^0, beta^1, beta^2 with unnormalized Wilson weight");
    for (torus, name) in [(Cell, "1x1"), (Strip, "2x1"), (Cube, "1x1x1")] {
        run(torus, name, &nodes, Field::B);
        run(torus, name, &nodes, Field::Commutator);
    }
    for u in [[Z, O, Z, Z], [Z, q(3, 5), Z, q(4, 5)]] {
        let (_, s, r) = Field::Commutator.density_terms(Cell, u, [Z, Z, Z, O], [O, Z, Z, Z]);
        let square = q(2, 1) * s.into_iter().fold(Z, |a, b| a + b);
        let remainder = q(2, 1) * (r[0] + r[1]);
        println!(
            "cell beta=1 k={} D4 square {square} remainder {remainder}",
            u[3]
        );
    }
    strip_source_hessian(&nodes);
    twist_moments(&nodes);
    flow_check::verify();
}
