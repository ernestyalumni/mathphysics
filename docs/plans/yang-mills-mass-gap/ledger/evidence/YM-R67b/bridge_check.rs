//! Fixed temporal seam controls on a quaternion-group plaquette. Use normalized
//! Wilson weights at beta=log(2), with integer link kernel of row sum 17.
type Matrix = [[u64; 8]; 8];
type Pair = [[u64; 8]; 8];

// The low two bits enumerate (1,i,j,k), and the high bit is the sign.
fn mul(x: usize, y: usize) -> usize {
    let a = x & 3;
    let b = y & 3;
    let negative = a != 0 && b != 0 && (a == b || a % 3 + 1 != b);
    (x ^ y) ^ if negative { 4 } else { 0 }
}
fn inv(x: usize) -> usize {
    if x & 3 == 0 {
        x
    } else {
        x ^ 4
    }
}
fn tau(x: usize) -> i128 {
    match x {
        0 => 1,
        4 => -1,
        _ => 0,
    }
}
fn twist(left: usize, x: usize, right: usize) -> usize {
    mul(mul(left, x), inv(right))
}

fn kernel_powers(n: usize) -> Vec<Matrix> {
    let kernel: Matrix = std::array::from_fn(|x| {
        std::array::from_fn(|y| match tau(mul(inv(x), y)) {
            1 => 4,
            -1 => 1,
            _ => 2,
        })
    });
    let mut powers = vec![std::array::from_fn(|x| {
        std::array::from_fn(|y| u64::from(x == y))
    })];
    for _ in 0..n {
        let previous = powers.last().unwrap();
        powers.push(std::array::from_fn(|x| {
            std::array::from_fn(|y| (0..8).map(|i| previous[x][i] * kernel[i][y]).sum())
        }));
    }
    powers
}

fn one_link_normalizer(n: u32, left: usize, right: usize) -> i128 {
    let signs: i128 = (1usize..4)
        .map(|c| {
            if (c & (left ^ right)).count_ones() % 2 == 0 {
                1
            } else {
                -1
            }
        })
        .sum();
    17i128.pow(n) + signs + 3i128.pow(n) * 4 * tau(left) * tau(right)
}

fn correlation(k: usize, n: usize, seam: &[usize; 4], powers: &[Matrix]) -> (i128, i128) {
    let pairs: [Pair; 4] = std::array::from_fn(|e| {
        let left = seam[e];
        let right = seam[(e + 1) % 4];
        let joint: Pair = std::array::from_fn(|x| {
            std::array::from_fn(|y| powers[k][x][y] * powers[n - k][y][twist(left, x, right)])
        });
        let total: u64 = joint.iter().flatten().sum();
        assert_eq!(total as i128, one_link_normalizer(n as u32, left, right));
        joint
    });
    let denom: i128 = pairs
        .iter()
        .map(|e| e.iter().flatten().sum::<u64>() as i128)
        .product();

    // First evaluate the two marked Wilson traces by direct link-state sums.
    let states: Vec<_> = (0..4096usize)
        .filter_map(|word| {
            let x: [usize; 4] = std::array::from_fn(|e| (word >> (3 * e)) & 7);
            let sign = tau(x.iter().copied().fold(0, mul));
            if sign == 0 {
                None
            } else {
                Some((x, sign))
            }
        })
        .collect();
    let mut direct = 0;
    for (x, a) in &states {
        for (y, b) in &states {
            let weight: i128 = (0..4).map(|e| pairs[e][x[e]][y[e]] as i128).product();
            direct += a * b * weight;
        }
    }

    // Second contract edge trajectories successively in the group algebra of
    // Q8 x Q8 and insert the two plaquette characters only at the end.
    let mut partial = [[0i128; 8]; 8];
    partial[0][0] = 1;
    for edge in &pairs {
        let mut next = [[0; 8]; 8];
        for (a, row) in partial.iter().enumerate() {
            for (b, &w) in row.iter().enumerate() {
                for (x, links) in edge.iter().enumerate() {
                    for (y, &v) in links.iter().enumerate() {
                        next[mul(a, x)][mul(b, y)] += w * i128::from(v);
                    }
                }
            }
        }
        partial = next;
    }
    assert_eq!(partial.iter().flatten().sum::<i128>(), denom);
    let plus = partial[0][0] + partial[4][4] - partial[4][0] - partial[0][4];
    assert_eq!(direct, plus);
    let mean: i128 = partial
        .iter()
        .enumerate()
        .map(|(x, row)| tau(x) * row.iter().sum::<i128>())
        .sum();
    assert_eq!(mean, 0);
    (direct, denom)
}

fn main() {
    assert_eq!(mul(1, 2), 3);
    assert_eq!(mul(2, 1), 7);
    for x in 0..8 {
        for y in 0..8 {
            for z in 0..8 {
                assert_eq!(mul(mul(x, y), z), mul(x, mul(y, z)));
            }
        }
    }
    let n = 5;
    let powers = kernel_powers(n);
    for seam in [[0, 0, 0, 0], [1, 2, 3, 4], [4, 0, 4, 0]] {
        let normal: i128 = (0..4)
            .map(|i| one_link_normalizer(n as u32, seam[i], seam[(i + 1) % 4]))
            .product();
        let rows: Vec<_> = (0..n).map(|k| correlation(k, n, &seam, &powers)).collect();
        let variance = n as i128 * rows.iter().map(|&(value, _)| value).sum::<i128>();
        for (k, &(numerator, denom)) in rows.iter().enumerate() {
            assert_eq!(denom, normal);
            assert_eq!(rows[(n - k) % n], (numerator, denom));
            let j = k.min(n - k) as i32;
            let eps = |m: i32| 3.0 * (1.0f64 / 17.0).powi(m) + 4.0 * (3.0f64 / 17.0).powi(m);
            let bound = ((3.0f64 / 17.0).powi(4 * j) / 4.0 + (1.0 + eps(n as i32 - j)).powi(4)
                - 1.0)
                / (1.0 - eps(n as i32)).powi(4);
            assert!((numerator as f64 / denom as f64).abs() <= bound);
        }
        println!(
            "Q8 seam={seam:?} n={n} normalizer_numerator={normal} C(1)={:.12} variance={:.12}",
            rows[1].0 as f64 / normal as f64,
            variance as f64 / normal as f64
        );
    }
    // Conservative SU(2) window at t=128, beta=5, lambda=2^-21.
    assert!(4 * 41u128.pow(7) < 50u128.pow(7));
    assert!(2 * 41u128.pow(4) < 50u128.pow(4));
    assert!(32 * 256u128.pow(4) < 33 * 255u128.pow(4));
    assert!(128 * 5 < 1 << 10);
    assert!(33 * (24 + 1) < 32 * 32);
    assert!(80 * (3 * 512 + 1) < 256 * 512);
    println!("SU2 t=128 beta=5 lambda=2^-21: rational steps for kappa < 1/80 passed");
}
