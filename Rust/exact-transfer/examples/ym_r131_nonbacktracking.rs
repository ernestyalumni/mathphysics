//! Registered exact graph and spinor controls for YM-R131.
use exact_transfer::exact::{integer, q, Q};
use num_bigint::BigInt;
use num_traits::{One, Zero};

type Pairing = Vec<(usize, usize)>;
type Edge = (usize, usize);

fn pairings(points: &[usize]) -> Vec<Pairing> {
    if points.is_empty() {
        return vec![vec![]];
    }
    let mut result = Vec::new();
    for j in 1..points.len() {
        let rest: Vec<_> = points
            .iter()
            .enumerate()
            .filter(|&(i, _)| i != 0 && i != j)
            .map(|(_, x)| *x)
            .collect();
        for mut pairing in pairings(&rest) {
            pairing.push((points[0], points[j]));
            result.push(pairing);
        }
    }
    result
}

fn epsilon_component(pairs: &Pairing, bits: usize) -> i64 {
    let mut product = 1;
    for &(i, j) in pairs {
        let left = ((bits >> i) & 1) as i64;
        let right = ((bits >> j) & 1) as i64;
        product *= right - left;
    }
    product
}

fn spinor_checks() {
    for (k, expected) in [(1, 1), (2, 2), (3, 5)] {
        let points: Vec<_> = (0..2 * k).collect();
        let frame: i64 = pairings(&points)
            .iter()
            .map(|p| {
                (0..1 << (2 * k))
                    .map(|x| epsilon_component(p, x).pow(2))
                    .sum::<i64>()
            })
            .sum();
        let factorial = (1..=k as i64 + 1).product::<i64>();
        assert_eq!(frame, expected * factorial);
    }
    let matchings = pairings(&[0, 1, 2, 3, 4, 5]);
    let mut raw = 0;
    let mut jensen = 0;
    let mut strict = 0;
    for left in &matchings {
        for right in &matchings {
            // Only edge zero has two strands. Project them by (identity + swap)/2.
            let (mut same, mut permuted) = (0, 0);
            for x in 0..64 {
                let swap = (x & !3) | ((x & 1) << 1) | ((x & 2) >> 1);
                let l = epsilon_component(left, x);
                same += l * epsilon_component(right, x);
                permuted += l * epsilon_component(right, swap);
            }
            raw += (same + permuted).pow(2);
            if left.contains(&(0, 1)) || right.contains(&(0, 1)) {
                assert_eq!(same + permuted, 0);
            } else {
                jensen += same.pow(2) + permuted.pow(2);
                if same != permuted {
                    strict += 1;
                }
            }
        }
    }
    let exact = Q::new(raw.into(), (4 * 24 * 24).into());
    let upper = Q::new(jensen.into(), (2 * 24 * 24).into());
    assert_eq!(exact, integer(3)); // multiplicity of spin 1 in four fundamental factors
    assert!(upper > exact && strict > 0);
    println!("Haar frame traces 1,2,5; five parallel bonds (2,1,1,1,1): exact {exact}, Jensen {upper}, strict admissible pairing pairs {strict}");
}

fn directed_transitions(edges: &[Edge]) -> Vec<Vec<usize>> {
    let arcs: Vec<_> = edges.iter().flat_map(|&(v, w)| [(v, w), (w, v)]).collect();
    arcs.iter()
        .enumerate()
        .map(|(i, &(_, v))| {
            arcs.iter()
                .enumerate()
                .filter(|&(j, &(w, _))| w == v && j != (i ^ 1))
                .map(|(j, _)| j)
                .collect()
        })
        .collect()
}

fn determinant(mut a: Vec<Vec<Q>>) -> Q {
    let mut result = Q::one();
    for i in 0..a.len() {
        let Some(j) = (i..a.len()).find(|&j| !a[j][i].is_zero()) else {
            return Q::zero();
        };
        if i != j {
            a.swap(i, j);
            result = -result;
        }
        let pivot = a[i][i].clone();
        result *= &pivot;
        let upper = a[i].clone();
        for row in &mut a[i + 1..] {
            let factor = &row[i] / &pivot;
            for k in i + 1..row.len() {
                row[k] -= &factor * &upper[k];
            }
        }
    }
    result
}

fn directed_det(edges: &[Edge], t: &Q) -> Q {
    let next = directed_transitions(edges);
    let mut matrix = vec![vec![Q::zero(); next.len()]; next.len()];
    for (i, successors) in next.iter().enumerate() {
        matrix[i][i] = Q::one();
        for &j in successors {
            matrix[i][j] -= t;
        }
    }
    determinant(matrix)
}

fn fundamental_cycle_integral(length: usize) -> Q {
    // Each edge's fundamental character is twice the Euclidean scalar product.
    // Each vertex integrates two coordinates to delta/4.
    let mut nonzero = 0;
    for mut assignment in 0..4usize.pow(length as u32) {
        let mut colors = Vec::new();
        for _ in 0..length {
            colors.push(assignment % 4);
            assignment /= 4;
        }
        if (0..length).all(|i| colors[i] == colors[(i + 1) % length]) {
            nonzero += 1;
        }
    }
    integer(nonzero) / integer(2).pow(length as i32)
}

fn bessel_series(n: u32, beta: &Q) -> (Q, Q) {
    let half = beta / integer(2);
    let mut term = half.pow(n as i32) / integer((1..=n as i64).product());
    let mut sum = term.clone();
    for k in 1..=14i64 {
        term = term * &half * &half / integer(k * (k + i64::from(n)));
        sum += &term;
    }
    let ratio = &half * &half / integer(15 * (15 + i64::from(n)));
    assert!(ratio < Q::one());
    let upper = &sum + term * &ratio / (Q::one() - ratio);
    (sum, upper)
}

fn sharp_fugacity(beta: &Q) -> Q {
    let x = beta * beta;
    beta * (integer(48) + &x) / (integer(192) + integer(12) * x)
}

fn graph_controls() {
    let tree = [(0, 1), (1, 2), (1, 3), (3, 4)];
    for t in [q("1/16"), q("1/8")] {
        assert_eq!(directed_det(&tree, &t), Q::one());
        for length in [2, 3, 4] {
            let cycle: Vec<_> = (0..length).map(|j| (j, (j + 1) % length)).collect();
            assert_eq!(
                directed_det(&cycle, &t),
                (Q::one() - t.pow(length as i32)).pow(2)
            );
            assert_eq!(
                fundamental_cycle_integral(length),
                integer(2).pow(2 - length as i32)
            );
        }
    }
    for beta in [q("1/4"), q("1/2")] {
        let (i1_low, _) = bessel_series(1, &beta);
        let (_, i2_high) = bessel_series(2, &beta);
        assert!(i2_high / i1_low < sharp_fugacity(&beta));
    }
    let beta = q("1/2");
    let (at_beta, _) = bessel_series(1, &beta);
    let (_, at_double) = bessel_series(1, &(&beta * integer(2)));
    let ratio_upper = (at_double / &beta) / (integer(2) * at_beta / &beta).pow(2);
    assert!(ratio_upper < (Q::one() - sharp_fugacity(&beta).pow(2)).pow(-4));
    println!("tree, length-2 parallel cycle, triangle and square determinants and fundamental integrals pass; Bessel and two-bond Taylor enclosures pass");
}

const MULT: [i64; 7] = [1, 6, 15, 20, 15, 6, 1];

fn torus_checks() {
    let mut edges = Vec::new();
    for i in 0..64 {
        for stride in [1, 4, 16] {
            let j = if i / stride % 4 == 3 {
                i - 3 * stride
            } else {
                i + stride
            };
            edges.push((i, j));
        }
    }
    assert_eq!(edges.len(), 192);
    let next = directed_transitions(&edges);
    assert!(next.iter().all(|neighbors| neighbors.len() == 5));
    let mut traces = [0i64; 9];
    for root in 0..next.len() {
        let mut counts = vec![0i64; next.len()];
        counts[root] = 1;
        for total in &mut traces[1..] {
            let mut extended = vec![0i64; next.len()];
            for (i, successors) in next.iter().enumerate() {
                for &j in successors {
                    extended[j] += counts[i];
                }
            }
            *total += extended[root];
            counts = extended;
        }
    }
    let mut predicted = [0i64; 9];
    for (j, &mult) in MULT.iter().enumerate() {
        let lambda = 6 - 2 * j as i64;
        let (mut p, mut q) = (2, lambda);
        for value in &mut predicted[1..] {
            *value += mult * q;
            (p, q) = (q, lambda * q - 5 * p);
        }
    }
    for k in 1..=8 {
        if k % 2 == 0 {
            predicted[k] += 256;
        }
        assert_eq!(traces[k], predicted[k]);
    }
    assert_eq!(traces[4], 2 * 4 * 240);
    println!("torus 64 vertices, 192 bonds; directed traces 1 through 8: {:?}; 240 undirected four-cycles", &traces[1..]);
}

fn torus_cost(t: &Q) -> Q {
    let x = t * t;
    let mut det = (Q::one() - &x).pow(128);
    for (j, &mult) in MULT.iter().enumerate() {
        let factor = Q::one() - integer(6 - 2 * j as i64) * t + integer(5) * &x;
        det *= factor.pow(mult as i32);
    }
    assert!(det > Q::zero() && det <= Q::one());
    integer(2) * (det.pow(-2) - Q::one()).pow(2)
}

fn mesh_cost(m: i64, sharp: bool) -> Q {
    let beta = integer(m) / integer(1000);
    let t = if sharp {
        sharp_fugacity(&beta)
    } else {
        &beta / integer(4)
    };
    assert!(&t * integer(5) < Q::one());
    torus_cost(&t)
}

fn report_endpoint(threshold: i64, sharp: bool) -> i64 {
    let gate = Q::new(1.into(), threshold.into());
    let (mut pass, mut fail) = (0, 500);
    assert!(mesh_cost(pass, sharp) < gate && mesh_cost(fail, sharp) >= gate);
    while pass + 1 < fail {
        let m = (pass + fail) / 2;
        if mesh_cost(m, sharp) < gate {
            pass = m;
        } else {
            fail = m;
        }
    }
    let below = mesh_cost(pass, sharp);
    let above = mesh_cost(fail, sharp);
    let scale = BigInt::from(1_000_000_000_000i64);
    let ceiling = (below.numer() * &scale + below.denom() - BigInt::one()) / below.denom();
    let floor = above.numer() * scale / above.denom();
    println!("{}: 1/{threshold} last pass {pass}/1000 cost <= {ceiling}/1000000000000; first fail {fail}/1000 cost >= {floor}/1000000000000",
        if sharp {"fundamental majorant"} else {"bare"});
    pass
}

fn main() {
    spinor_checks();
    graph_controls();
    torus_checks();
    for (gate, older) in [(80, 326), (45, 348)] {
        let bare = report_endpoint(gate, false);
        let sharp = report_endpoint(gate, true);
        assert!(bare > older && sharp >= bare);
    }
}
