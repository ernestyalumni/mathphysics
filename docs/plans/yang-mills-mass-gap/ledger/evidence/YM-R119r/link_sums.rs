// Direct Wilson weights in link coordinates on a periodic 2 x 2 slice.
// All matrix powers and contractions are serial. The second index is the final slice.
use std::{env, fs};

const N: usize = 32;
type Matrix = [[f64; N]; N];
type Vector = [f64; N];

fn sign(bits: u16) -> f64 {
    if bits.count_ones() % 2 == 0 {
        1.0
    } else {
        -1.0
    }
}

fn plaquette(links: u16, site: usize) -> f64 {
    let edges = [2 * site, 2 * (site ^ 1) + 1, 2 * (site ^ 2), 2 * site + 1];
    sign(links & edges.iter().fold(0, |mask, edge| mask | (1 << edge)))
}

fn multiply(a: &Matrix, b: &Matrix) -> Matrix {
    let mut c = [[0.0; N]; N];
    for i in 0..N {
        for k in 0..N {
            for j in 0..N {
                c[i][j] += a[i][k] * b[k][j];
            }
        }
    }
    c
}

fn power(a: &Matrix, mut k: usize) -> Matrix {
    let mut out = [[0.0; N]; N];
    for i in 0..N {
        out[i][i] = 1.0;
    }
    let mut base = *a;
    while k > 0 {
        if k % 2 == 1 {
            out = multiply(&out, &base);
        }
        k /= 2;
        if k > 0 {
            base = multiply(&base, &base);
        }
    }
    out
}

fn apply(a: &Matrix, v: &Vector) -> Vector {
    std::array::from_fn(|i| dot(&a[i], v))
}

fn dot(a: &Vector, b: &Vector) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

fn ground(a: &Matrix) -> (f64, Vector) {
    let mut v = [1.0 / (N as f64).sqrt(); N];
    for _ in 0..10000 {
        let w = apply(a, &v);
        let lambda = dot(&v, &w);
        let residual: f64 = (0..N).map(|i| (w[i] - lambda * v[i]).powi(2)).sum();
        if residual.sqrt() <= 3e-15 * lambda {
            return (lambda, v);
        }
        let norm = dot(&w, &w).sqrt();
        v = w.map(|x| x / norm);
    }
    panic!("unconverged Perron vector")
}

struct Slab {
    transfer: Matrix,
    temporal: Matrix,
    p: Matrix,
    pp: Matrix,
    vacuum: Vector,
}

fn build(beta: f64) -> Slab {
    // Fix the three links of a spanning tree. Every orbit has eight elements.
    let reps: Vec<u16> = (0..256).filter(|links| links & 0b1011 == 0).collect();
    assert_eq!(reps.len(), N);
    let half_weight: Vec<f64> = reps
        .iter()
        .map(|&x| (0.5 * beta * (0..4).map(|site| plaquette(x, site)).sum::<f64>()).exp())
        .collect();
    let mut transfer = [[0.0; N]; N];
    let mut temporal = [[0.0; N]; N];
    let mut p = [[0.0; N]; N];
    let mut pp = [[0.0; N]; N];
    for (i, &x) in reps.iter().enumerate() {
        p[i][i] = plaquette(x, 0);
        pp[i][i] = p[i][i] * plaquette(x, 1);
        for (j, &y) in reps.iter().enumerate() {
            for bridges in 0..16u16 {
                let mut temporal_sum = 0.0;
                let mut observed = 0.0;
                for edge in 0..8 {
                    let start = edge / 2;
                    let end = start ^ (1 << (edge % 2));
                    let endpoints = (1 << start) | (1 << end);
                    let q = sign((x ^ y) & (1 << edge)) * sign(bridges & endpoints);
                    temporal_sum += q;
                    if edge == 0 {
                        observed = q;
                    }
                }
                let weight =
                    half_weight[i] * half_weight[j] * (beta * temporal_sum).exp() / (16 * N) as f64;
                transfer[i][j] += weight;
                temporal[i][j] += weight * observed;
            }
        }
    }
    let (lambda, vacuum) = ground(&transfer);
    for a in [&mut transfer, &mut temporal] {
        for row in a {
            for x in row {
                *x /= lambda;
            }
        }
    }
    Slab {
        transfer,
        temporal,
        p,
        pp,
        vacuum,
    }
}

fn trace(a: &Matrix) -> f64 {
    (0..N).map(|i| a[i][i]).sum()
}

fn trace_product(a: &Matrix, b: &Matrix) -> f64 {
    (0..N)
        .map(|i| (0..N).map(|j| a[i][j] * b[j][i]).sum::<f64>())
        .sum()
}

fn expect(slab: &Slab, k: usize, insert: &Matrix, s: usize) -> f64 {
    trace_product(&power(&slab.transfer, k - s), insert) / trace(&power(&slab.transfer, k))
}

fn deviations(slab: &Slab, h: usize, insert: &Matrix, s: usize) -> [f64; 3] {
    let center = dot(&slab.vacuum, &apply(insert, &slab.vacuum));
    let short = expect(slab, 2 * h, insert, s);
    let long = expect(slab, 4 * h, insert, s);
    [
        (short - center).abs(),
        (long - center).abs(),
        (long - short).abs(),
    ]
}

// The conditional path inside the slab is the same under all three laws.
// The sign of an endpoint probability difference attains its full norm.
fn worst_slab_errors(slab: &Slab, h: usize) -> [f64; 3] {
    let bridge = power(&slab.transfer, h);
    let long_closing = power(&slab.transfer, 3 * h);
    let z_short = trace_product(&bridge, &bridge);
    let z_long = trace_product(&bridge, &long_closing);
    let mut errors = [0.0; 3];
    for i in 0..N {
        for j in 0..N {
            let path = bridge[i][j];
            let center = path * slab.vacuum[i] * slab.vacuum[j];
            let short = path * bridge[j][i] / z_short;
            let long = path * long_closing[j][i] / z_long;
            errors[0] += (short - center).abs();
            errors[1] += (long - center).abs();
            errors[2] += (long - short).abs();
        }
    }
    errors
}

// Allow half a printed unit and absolute rounding error in the finite sums.
fn compare_field(actual: f64, field: &str) {
    let (mantissa, exponent) = field.split_once('e').unwrap();
    let decimals = mantissa.split_once('.').unwrap().1.len() as i32;
    let unit = 10.0_f64.powi(exponent.parse::<i32>().unwrap() - decimals);
    assert!(
        (actual - field.parse::<f64>().unwrap()).abs() <= 0.5001 * unit + 2e-13,
        "reference field {field}, computed {actual:e}"
    );
}

fn main() {
    let reference = fs::read_to_string(env::args().nth(1).expect("reference table")).unwrap();
    let cases = [
        (0.20, 2),
        (0.35, 2),
        (0.35, 4),
        (0.50, 4),
        (0.65, 8),
        (0.3918, 2),
    ];
    let mut matches = 0;
    let mut checks = 0;
    println!("beta h cost 2p/(1-p) 5p observable s |E2h-center| |E4h-center| |E4h-E2h|");
    for (beta, h) in cases {
        let slab = build(beta);
        let z = |k| trace(&power(&slab.transfer, k));
        let cost = (z(h).powi(2) / z(2 * h)).ln();
        assert!(cost > 0.0 && cost <= 0.2);
        if beta == 0.3918 {
            assert!(cost > 0.199);
        }
        let bound = 2.0 * cost / (1.0 - cost);
        let strip = power(&slab.temporal, h);
        let mut fields = vec![cost, bound];
        for (name, insert, s) in [
            ("P", &slab.p, 0),
            ("PP", &slab.pp, 0),
            ("Q", &slab.temporal, 1),
            ("strip", &strip, h),
        ] {
            let [a, b, c] = deviations(&slab, h, insert, s);
            assert!(a <= bound && b <= bound && c <= 5.0 * cost);
            checks += 3;
            if name != "strip" {
                fields.extend([a, c]);
            }
            println!(
                "{beta:.5} {h} {cost:.9e} {bound:.9e} {:.9e} {name} {s} {a:.9e} {b:.9e} {c:.9e}",
                5.0 * cost
            );
        }
        let [a, b, c] = worst_slab_errors(&slab, h);
        assert!(a <= bound && b <= bound && c <= 5.0 * cost);
        checks += 3;
        println!(
            "{beta:.5} {h} {cost:.9e} {bound:.9e} {:.9e} supremum {h} {a:.9e} {b:.9e} {c:.9e}",
            5.0 * cost
        );
        if beta != 0.3918 {
            let row: Vec<_> = reference
                .lines()
                .map(|line| line.split_whitespace().collect::<Vec<_>>())
                .find(|v| {
                    v.first() == Some(&"2x2")
                        && v[1].parse::<f64>() == Ok(beta)
                        && v[2].parse::<usize>() == Ok(h)
                })
                .expect("reference row");
            for (&actual, index) in fields.iter().zip([3, 4, 6, 7, 9, 10, 12, 13]) {
                compare_field(actual, row[index]);
            }
            matches += 1;
        }
    }
    println!("PASS: {checks} lemma inequalities, {matches} reference rows (8 fields each).");
}
