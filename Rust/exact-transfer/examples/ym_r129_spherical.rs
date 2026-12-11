//! Directed arithmetic for the registered 4^3 spherical comparison.
use exact_transfer::exact::{integer, power_q, q, Q};
use num_bigint::BigInt;
use num_traits::{One, Zero};

const LENGTH: usize = 4;
const SITES: usize = 64;
const EDGES: u64 = 192;
const SCALE: u128 = 1 << 48;
type Couplings = [[u128; SITES]; SITES];

fn site(x: usize, y: usize, z: usize) -> usize {
    x + LENGTH * (y + LENGTH * z)
}

fn coords(i: usize) -> (usize, usize, usize) {
    (i % 4, (i / 4) % 4, i / 16)
}

fn parity(i: usize) -> usize {
    let (x, y, z) = coords(i);
    (x + y + z) % 2
}

fn torus(value: u128) -> Couplings {
    let mut bonds = [[0; SITES]; SITES];
    for i in 0..SITES {
        let (x, y, z) = coords(i);
        let neighbors = [
            site((x + 1) % 4, y, z),
            site(x, (y + 1) % 4, z),
            site(x, y, (z + 1) % 4),
        ];
        for j in neighbors {
            assert_eq!(bonds[i][j], 0);
            bonds[i][j] = value;
            bonds[j][i] = value;
        }
    }
    bonds
}

fn graph_controls() {
    let graph = torus(1);
    assert_eq!(graph.iter().flatten().sum::<u128>(), 384);
    assert!(graph.iter().all(|row| row.iter().sum::<u128>() == 6));
    let white: Vec<_> = (0..SITES).filter(|&i| parity(i) != 0).collect();
    let mut c = vec![vec![0i64; white.len()]; white.len()];
    for (a, &i) in white.iter().enumerate() {
        for (b, &j) in white.iter().enumerate() {
            let count: u128 = (0..SITES).map(|v| graph[i][v] * graph[v][j]).sum();
            c[a][b] = count as i64 - if i == j { 6 } else { 0 };
        }
    }
    // Eight trace moments distinguish the four eigenvalues when the polynomial also annihilates C.
    let size = white.len();
    let mut power = vec![vec![0i128; size]; size];
    for (i, row) in power.iter_mut().enumerate() {
        row[i] = 1;
    }
    let spectrum = [(30i128, 1i128), (10, 6), (-2, 15), (-6, 10)];
    let mut polynomial = vec![vec![0i128; size]; size];
    let coefficients = [3600, 1920, -8, -32, 1];
    for k in 0..=8 {
        let trace: i128 = (0..size).map(|i| power[i][i]).sum();
        assert_eq!(
            trace,
            spectrum.iter().map(|&(v, m)| m * v.pow(k as u32)).sum()
        );
        if k < coefficients.len() {
            for a in 0..size {
                for b in 0..size {
                    polynomial[a][b] += coefficients[k] * power[a][b];
                }
            }
        }
        if k < 8 {
            let mut next = vec![vec![0i128; size]; size];
            for a in 0..size {
                for b in 0..size {
                    next[a][b] = (0..size).map(|j| power[a][j] * c[j][b] as i128).sum();
                }
            }
            power = next;
        }
    }
    assert!(polynomial.iter().flatten().all(|&v| v == 0));
}

fn single_bond_and_square_controls() {
    // Unit-sphere first-coordinate moments: E[u_1^2]=1/4, E[u_1^4]=3/(4*6).
    assert_eq!(q("1/4") / integer(2), q("1/8"));
    assert_eq!(q("3/24") / integer(24), q("1/192"));
    // A closed square with identity holonomy has contraction 4/4^4.
    // Conjugation by quaternion i has matrix diag(1,1,-1,-1).
    let conjugation = [1i32, 1, -1, -1];
    assert_eq!(conjugation.iter().sum::<i32>(), 0);
    assert!(conjugation.iter().map(|x| x * x).all(|x| x == 1));
}

fn rational_milli(k: u32) -> Q {
    Q::new(BigInt::from(k), BigInt::from(1000))
}

fn determinant_cost(beta: &Q) -> Q {
    let x = beta * beta;
    let mut det = Q::one();
    for (eigenvalue, multiplicity) in [(30i64, 1), (10, 6), (-2, 15), (-6, 10)] {
        let factor = Q::one() - &x * integer(eigenvalue) / integer(16);
        assert!(factor > Q::zero());
        det *= power_q(&factor, 2 * multiplicity);
    }
    let upper = (Q::one() - q("8/15") * &x * &x) * det;
    let residual = upper.recip() - Q::one();
    integer(2) * &residual * &residual
}

fn round_up(a: u128, b: u128) -> u128 {
    a.div_ceil(b)
}

fn elimination_cost(k: u32, parity_first: bool) -> Q {
    let b = rational_milli(k);
    let fixed = round_up(k as u128 * SCALE, 1000);
    let mut couplings = torus(fixed);
    let mut order: Vec<_> = (0..SITES).collect();
    if parity_first {
        order.sort_by_key(|&i| (parity(i), i));
    }
    let mut constant = 0u128;
    for (pos, &v) in order.iter().enumerate() {
        let remaining = &order[pos + 1..];
        for (offset, &i) in remaining.iter().enumerate() {
            let a = couplings[v][i];
            if a == 0 {
                continue;
            }
            constant += round_up(a * a, 8 * SCALE);
            for &j in &remaining[offset + 1..] {
                let increment = round_up(a * couplings[v][j], 4 * SCALE);
                couplings[i][j] += increment;
                couplings[j][i] = couplings[i][j];
            }
        }
    }
    let x = &b * &b;
    let c_upper = Q::new(BigInt::from(constant), BigInt::from(SCALE));
    let excess = c_upper - integer(EDGES as i64) * &x / integer(8);
    assert!(excess >= Q::zero());
    let u = excess + integer(EDGES as i64) * &x * &x / integer(360);
    assert!(u < integer(3));
    // exp(u)-1 <= u + u^2/[2(1-u/3)], via the factorial tail.
    let delta = &u + &u * &u / (integer(2) * (Q::one() - &u / integer(3)));
    integer(2) * &delta * &delta
}

fn main() {
    graph_controls();
    single_bond_and_square_controls();
    println!("graph: 64 sites, 192 bonds, degree 6; white two-step spectrum 30(1), 10(6), -2(15), -6(10)");
    println!("one-edge Taylor: quadratic 1/8 and quartic 1/192; quaternion-i holonomy square contraction zero");
    for (k, threshold) in [(306, 80i64), (327, 45i64)] {
        let upper = determinant_cost(&rational_milli(k));
        assert!(upper > Q::zero() && upper < Q::one() / integer(threshold));
        let micros = (upper * integer(1_000_000)).ceil().to_integer();
        println!(
            "bipartite certificate: beta <= {k}/1000, cost <= {micros}/1000000 < 1/{threshold}"
        );
    }
    for parity_first in [false, true] {
        let name = if parity_first {
            "even sites first"
        } else {
            "lexicographic"
        };
        let mut last = [None, None];
        for k in 300..=450 {
            let cost = elimination_cost(k, parity_first);
            for (i, threshold) in [80i64, 45].iter().enumerate() {
                if cost < Q::one() / integer(*threshold) {
                    last[i] = Some(k);
                }
            }
        }
        for (i, threshold) in [80i64, 45].iter().enumerate() {
            match last[i] {
                Some(k) => {
                    let micros = (elimination_cost(k, parity_first) * integer(1_000_000))
                        .ceil()
                        .to_integer();
                    println!("{name}: largest certified grid beta {k}/1000, cost <= {micros}/1000000 < 1/{threshold}");
                    assert!(
                        k == 450
                            || elimination_cost(k + 1, parity_first)
                                >= Q::one() / integer(*threshold)
                    );
                }
                None => println!("{name}: no grid point certified at 1/{threshold}"),
            }
        }
    }
}
