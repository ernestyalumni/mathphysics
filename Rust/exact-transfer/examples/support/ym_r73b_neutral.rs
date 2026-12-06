//! The four center sectors of the width-two R73 torus. All certificates use integers.
use super::*;

fn center_orbits(classes: &[Vec<usize>], class_of: &[usize]) -> Vec<[usize; 4]> {
    // A cut across the two horizontal (vertical) links at fixed first (second) coordinate.
    let horizontal = (1 << 0) | (1 << 2);
    let vertical = (1 << 1) | (1 << 5);
    let shifts = [0, horizontal, vertical, horizontal ^ vertical];
    let mut out = vec![];
    for (i, c) in classes.iter().enumerate() {
        let row = shifts.map(|d| class_of[c[0] ^ d]);
        if row.iter().all(|j| *j >= i) {
            out.push(row);
        }
    }
    assert_eq!(out.len(), 8);
    let mut all: Vec<_> = out.iter().flatten().copied().collect();
    all.sort();
    assert_eq!(all, (0..32).collect::<Vec<_>>());
    out
}

fn sector_matrix(slab: &IPM, orbits: &[[usize; 4]], sector: usize) -> IPM {
    orbits
        .iter()
        .map(|from| {
            orbits
                .iter()
                .map(|to| {
                    let mut out = vec![];
                    for (j, target) in to.iter().enumerate() {
                        let entry = &slab[from[0]][*target];
                        let signed: IP = entry.iter().map(|c| c * sign(j & sector)).collect();
                        padd_into(&mut out, &signed);
                    }
                    trim(out)
                })
                .collect()
        })
        .collect()
}

fn boundary(faces: &[usize], s: usize) -> usize {
    faces
        .iter()
        .enumerate()
        .filter(|(i, _)| (s >> i) & 1 != 0)
        .fold(0, |b, (_, p)| b ^ p)
}

// Fourier-basis element multiplied by 20^8 9^4 at a scalar z.
// The two fillings of a xor b are A and its complement in the four faces.
fn dual_element(bounds: &[usize], a: usize, b: usize, z: i128) -> BigInt {
    let mut result = 0i128;
    for (s, &bd) in bounds.iter().enumerate() {
        let size = bd.count_ones();
        let outside = (b & !bd).count_ones();
        let e = (2 * (4 + z)).pow(size) * (5 * z).pow(outside) * 20i128.pow(8 - size - outside);
        for (filling, &face_boundary) in bounds.iter().enumerate() {
            if face_boundary != a ^ b {
                continue;
            }
            let mut m = 1;
            for j in 0..4 {
                m *= match ((filling >> j) & 1, (s >> j) & 1) {
                    (0, 0) => 9,
                    (0, 1) => 4 * z,
                    _ => 6 * z,
                };
            }
            result += e * m;
        }
    }
    BigInt::from(result)
}

// A degree-12 matrix polynomial is fixed by its values at thirteen distinct points.
fn compare_bases(mat: &IPM, den: &BigInt, reps: &[usize], bds: &[usize], sector: usize) {
    let h = if sector & 1 == 1 {
        (1 << 0) | (1 << 4)
    } else {
        0
    };
    let v = if sector & 2 == 2 {
        (1 << 1) | (1 << 3)
    } else {
        0
    };
    let cycles: Vec<usize> = bds[..8].iter().map(|b| b ^ h ^ v).collect();
    assert!(mat.iter().flatten().all(|p| deg(p) <= 12));
    let dual_den = BigInt::from(20i128.pow(8) * 9i128.pow(4));
    for z in 0..=12i128 {
        let entries: Vec<Vec<BigInt>> = mat
            .iter()
            .map(|row| {
                row.iter()
                    .map(|p| p.iter().rev().fold(BigInt::zero(), |v, c| v * z + c))
                    .collect()
            })
            .collect();
        for &a in &cycles {
            for &b in &cycles {
                let mut entry = BigInt::zero();
                for (i, x) in reps.iter().enumerate() {
                    for (j, y) in reps.iter().enumerate() {
                        entry += &entries[i][j] * sign((a & x) ^ (b & y));
                    }
                }
                assert_eq!(entry * &dual_den, dual_element(bds, a, b, z) * den * 8);
            }
        }
    }
}

fn trace_pair(mat: &IPM) -> (IP, IP) {
    let squared = mat_mul(mat, mat);
    let mut short = vec![];
    let mut double = vec![];
    for (i, row) in squared.iter().enumerate() {
        padd_into(&mut short, &row[i]);
        for (j, p) in row.iter().enumerate() {
            padd_into(&mut double, &pmul(p, &squared[j][i]));
        }
    }
    (trim(short), trim(double))
}

// Integer coefficients of d^n P((x+i*y+r*X)/d), produced by Horner substitution.
fn disk_poly(p: &IP, x: i64, y: i64, r: i64, d: i64) -> Vec<(BigInt, BigInt)> {
    let mut curr = vec![(p.last().unwrap().clone(), BigInt::zero())];
    let mut power = BigInt::one();
    for a in p.iter().rev().skip(1) {
        power *= d;
        let mut out = vec![(BigInt::zero(), BigInt::zero()); curr.len() + 1];
        out[0].0 += a * &power;
        for (k, (re, im)) in curr.iter().enumerate() {
            out[k].0 += re * x - im * y;
            out[k].1 += re * y + im * x;
            out[k + 1].0 += re * r;
            out[k + 1].1 += im * r;
        }
        curr = out;
    }
    curr
}

// The indicated monomial dominates the rest on |X|=1. Rouche gives its zero count.
fn rouche(p: &IP, x: i64, y: i64, term: usize) {
    let q = disk_poly(p, x, y, 1, 1_000_000);
    let dominant = q[term].0.abs().max(q[term].1.abs());
    let rest: BigInt = q
        .iter()
        .enumerate()
        .filter(|(j, _)| *j != term)
        .map(|(_, (re, im))| re.abs() + im.abs())
        .sum();
    assert!(
        dominant > rest,
        "failed domination at ({x},{y}), term {term}"
    );
}

pub(super) fn run() {
    let g = torus(2);
    let (classes, lookup) = gauge_classes(&g);
    let orbits = center_orbits(&classes, &lookup);
    let reps: Vec<_> = orbits.iter().map(|o| classes[o[0]][0]).collect();
    let bds: Vec<_> = (0..16).map(|s| boundary(&g.plaquettes, s)).collect();
    let (slab, den) = to_int_matrix(&z2_slab(&g, &classes, &lookup, &qr(1, 2), &qr(2, 3), 2));
    let mut traces = vec![];
    for sector in 0..4 {
        let block = sector_matrix(&slab, &orbits, sector);
        compare_bases(&block, &den, &reps, &bds, sector);
        traces.push(trace_pair(&block));
    }
    println!("Z2 2x2 torus, u=1/2 v=2/3 w=2. Four 8x8 polynomial blocks agree in link-orbit and electric-cycle bases at 13 points (degree <=12).");
    let (ns, nd) = &traces[0];
    assert_eq!(ns[0], den.pow(2));
    assert_eq!(nd[0], den.pow(4));
    assert_eq!(gcd_degree_mod_p(&primitive(ns), &primitive(nd)), Some(0));
    println!(
        "Neutral short (2 slabs) and double (4 slabs): degrees {} {}, gcd degree 0 over Q.",
        deg(ns),
        deg(nd)
    );
    for (x, r, d, expected) in [
        (0, 1, 1, [2, 4]),
        (3, 2, 4, [0, 0]),
        (15, 12, 20, [0, 2]),
        (6, 5, 8, [2, 2]),
    ] {
        let counts: Vec<_> = [ns, nd]
            .iter()
            .map(|p| {
                let q: IP = disk_poly(p, x, 0, r, d)
                    .into_iter()
                    .map(|(re, _)| re)
                    .collect();
                count_in_disk(&q, &bi(1), &bi(1)).expect("singular Schur step")
            })
            .collect();
        assert_eq!(counts, expected);
        println!(
            "center {x}/{d} radius {r}/{d}: neutral short {}, double {}",
            counts[0], counts[1]
        );
    }

    let short_one: BigInt = ns.iter().sum();
    let double_one: BigInt = nd.iter().sum();
    let numerator = &short_one * &short_one;
    assert!(numerator > double_one);
    assert!((&numerator - &double_one) * 1_000_000 < &double_one * 13);
    println!("physical neutral exp(kappa): strictly between 1 and 1 + 13/1000000");

    let mut full_short = vec![];
    let mut full_double = vec![];
    for (short, double) in &traces {
        padd_into(&mut full_short, short);
        padd_into(&mut full_double, double);
    }
    rouche(nd, 721107, 567139, 1);
    rouche(ns, 721107, 567139, 0);
    rouche(&full_double, 721107, 567139, 0);
    rouche(&full_double, 716467, 567534, 1);
    rouche(&full_short, 716467, 567534, 0);
    for (_, double) in &traces {
        rouche(double, 716467, 567534, 0);
    }
    println!("radius 1/1000000 at (721107+567139i)/1000000: neutral double 1, neutral short 0, full double 0.");
    println!("radius 1/1000000 at (716467+567534i)/1000000: full double 1, full short 0, each individual sector double 0.");
}
