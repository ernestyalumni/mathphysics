//! YM-R129r: an independent check of the strong-coupling seed certificate of YM-R129 (Claude).
//! Written from the note and design only, without the author's program.
//!
//! 1. The 4^3 torus: 64 sites, 192 bonds, bipartite; C = B^T B - 6I on the white sites; exact
//!    integer verification that (C-30)(C-10)(C+2)(C+6) = 0 and multiplicities from traces.
//! 2. The determinant certificate J(x) of the note, in exact rational arithmetic.
//! 3. The sequential spin elimination with c(z) <= exp(z^2/8), in binary64 arithmetic rounded
//!    upward after every operation (different from the author's fixed dyadic grid), for the two
//!    registered vertex orders on the grid beta = k/1000, 300 <= k <= 450; the exact 192 b^2/8 is
//!    replaced by a lower bound and 192 b^4/360 by an upper bound.
use exact_transfer::exact::{to_f64, Q};
use num_bigint::BigInt;
use num_traits::{One, Zero};

fn site(x: usize, y: usize, z: usize) -> usize {
    (x % 4) + 4 * (y % 4) + 16 * (z % 4)
}

fn coords(i: usize) -> (usize, usize, usize) {
    (i % 4, (i / 4) % 4, i / 16)
}

fn edges() -> Vec<(usize, usize)> {
    let mut e = Vec::new();
    for i in 0..64 {
        let (x, y, z) = coords(i);
        for j in [site(x + 1, y, z), site(x, y + 1, z), site(x, y, z + 1)] {
            e.push((i.min(j), i.max(j)));
        }
    }
    e.sort();
    e.dedup();
    e
}

fn matmul(a: &[Vec<i64>], b: &[Vec<i64>]) -> Vec<Vec<i64>> {
    let n = a.len();
    (0..n).map(|i| (0..n).map(|j| (0..n).map(|k| a[i][k] * b[k][j]).sum()).collect()).collect()
}

fn spectrum_check(e: &[(usize, usize)]) {
    let parity = |i: usize| { let (x, y, z) = coords(i); (x + y + z) % 2 };
    let white: Vec<usize> = (0..64).filter(|&i| parity(i) == 0).collect();
    let black: Vec<usize> = (0..64).filter(|&i| parity(i) == 1).collect();
    let adjacent = |a: usize, b: usize| e.binary_search(&(a.min(b), a.max(b))).is_ok();
    let bmat: Vec<Vec<i64>> = black.iter().map(|&b| white.iter().map(|&w| adjacent(b, w) as i64).collect()).collect();
    let n = white.len();
    let mut c: Vec<Vec<i64>> = (0..n).map(|i| (0..n).map(|j| (0..black.len()).map(|k| bmat[k][i] * bmat[k][j]).sum()).collect()).collect();
    for (i, row) in c.iter_mut().enumerate() {
        assert_eq!(row[i], 6, "white degree");
        row[i] = 0;
    }
    let shift = |s: i64| -> Vec<Vec<i64>> { (0..n).map(|i| (0..n).map(|j| c[i][j] - if i == j { s } else { 0 }).collect()).collect() };
    let product = matmul(&matmul(&shift(30), &shift(10)), &matmul(&shift(-2), &shift(-6)));
    let annihilates = product.iter().all(|r| r.iter().all(|&v| v == 0));
    let c2 = matmul(&c, &c);
    let c3 = matmul(&c2, &c);
    let tr = |m: &Vec<Vec<i64>>| (0..n).map(|i| m[i][i]).sum::<i64>();
    let traces = [n as i64, tr(&c), tr(&c2), tr(&c3)];
    // Solve sum_k m_k mu_k^p = traces[p], p = 0..3, for mu = 30, 10, -2, -6, exactly.
    let mus = [30i64, 10, -2, -6];
    let mut a: Vec<Vec<Q>> = (0..4).map(|p| mus.iter().map(|&mu| Q::from_integer(BigInt::from(mu.pow(p as u32)))).collect()).collect();
    let mut rhs: Vec<Q> = traces.iter().map(|&t| Q::from_integer(BigInt::from(t))).collect();
    for col in 0..4 {
        let pivot = (col..4).find(|&r| !a[r][col].is_zero()).unwrap();
        a.swap(col, pivot);
        rhs.swap(col, pivot);
        for r in 0..4 {
            if r != col {
                let f = &a[r][col] / &a[col][col];
                for k in 0..4 { let t = &f * &a[col][k]; a[r][k] = &a[r][k] - t; }
                let t = &f * &rhs[col];
                rhs[r] = &rhs[r] - t;
            }
        }
    }
    let mult: Vec<Q> = (0..4).map(|k| &rhs[k] / &a[k][k]).collect();
    println!("graph: {} sites, {} bonds, degree 6 at every site; white two-step matrix C: (C-30)(C-10)(C+2)(C+6) = 0: {annihilates}; traces {:?}; multiplicities of 30, 10, -2, -6: {} {} {} {}",
        64, e.len(), traces, mult[0], mult[1], mult[2], mult[3]);
}

fn pow(q: &Q, k: u32) -> Q {
    (0..k).fold(Q::one(), |acc, _| acc * q)
}

/// The determinant certificate of the note, exactly: kappa <= 2 (J - 1)^2 with x = beta^2.
fn determinant_bound(k: u64) -> Q {
    let beta = Q::new(BigInt::from(k), BigInt::from(1000));
    let x = &beta * &beta;
    let one = Q::one();
    let c = |num: i64, den: i64| Q::new(BigInt::from(num), BigInt::from(den));
    let f1 = &one - c(8, 15) * &x * &x;
    let f2 = pow(&(&one - c(30, 16) * &x), 2);
    let f3 = pow(&(&one - c(10, 16) * &x), 12);
    let f4 = pow(&(&one + c(2, 16) * &x), 30);
    let f5 = pow(&(&one + c(6, 16) * &x), 20);
    let j = &one / (f1 * f2 * f3 * f4 * f5);
    let d = j - &one;
    c(2, 1) * &d * &d
}

fn up(x: f64) -> f64 { x.next_up() }
fn down(x: f64) -> f64 { x.next_down() }

/// The elimination bound with upward rounding; returns the upper bound on kappa.
fn elimination_bound(k: u64, order: &[usize], e: &[(usize, usize)]) -> f64 {
    let b = up(k as f64 / 1000.0); // at least k/1000
    let mut j = vec![vec![0.0f64; 64]; 64];
    for &(p, q) in e { j[p][q] = b; j[q][p] = b; }
    let mut alive = vec![true; 64];
    let mut constant = 0.0f64;
    for &v in order {
        alive[v] = false;
        let nbrs: Vec<usize> = (0..64).filter(|&i| alive[i] && j[i][v] > 0.0).collect();
        for &i in &nbrs {
            constant = up(constant + up(up(j[i][v] * j[i][v]) / 8.0));
        }
        for a in 0..nbrs.len() {
            for c in a + 1..nbrs.len() {
                let (p, q) = (nbrs[a], nbrs[c]);
                let add = up(up(j[p][v] * j[q][v]) / 4.0);
                let val = up(j[p][q] + add);
                j[p][q] = val;
                j[q][p] = val;
            }
        }
        for i in 0..64 { j[i][v] = 0.0; j[v][i] = 0.0; }
    }
    // u = C_*(b) - 192 b^2/8 + 192 b^4/360, with b = k/1000 exactly in the last two terms.
    let quad = down((24 * k * k) as f64 / 1.0e6);
    let quart = up((192.0 * (k * k * k * k) as f64) / 360.0 / 1.0e12);
    let u = up(up(constant - quad) + quart);
    assert!(u < 3.0);
    let d = down(1.0 - up(u / 3.0));
    let w = up(u + up(up(u * u) / down(2.0 * d)));
    up(2.0 * up(w * w))
}

fn main() {
    println!("YM-R129r independent check (Claude)");
    let e = edges();
    spectrum_check(&e);
    let t80 = Q::new(BigInt::from(1), BigInt::from(80));
    let t45 = Q::new(BigInt::from(1), BigInt::from(45));
    let (mut last80, mut last45) = (0, 0);
    for k in 300..=450u64 {
        let kappa = determinant_bound(k);
        if kappa < t80 { last80 = k; }
        if kappa < t45 { last45 = k; }
    }
    println!("determinant certificate (exact): largest grid beta with kappa < 1/80: {last80}/1000 (bound {:.6}); next {:.6}; < 1/45: {last45}/1000 (bound {:.6}); next {:.6}",
        to_f64(&determinant_bound(last80)), to_f64(&determinant_bound(last80 + 1)), to_f64(&determinant_bound(last45)), to_f64(&determinant_bound(last45 + 1)));
    let lexicographic: Vec<usize> = (0..64).collect();
    let even_first: Vec<usize> = (0..64).filter(|&i| { let (x, y, z) = coords(i); (x + y + z) % 2 == 0 }).chain((0..64).filter(|&i| { let (x, y, z) = coords(i); (x + y + z) % 2 == 1 })).collect();
    let t80f = 1.0f64 / 80.0;
    let t45f = down(1.0f64 / 45.0);
    for (name, order) in [("lexicographic", &lexicographic), ("even sites first", &even_first)] {
        let mut row80 = None;
        let mut row45 = None;
        for k in 300..=450u64 {
            let kappa = elimination_bound(k, order, &e);
            if kappa < t80f { row80 = Some((k, kappa)); }
            if kappa < t45f { row45 = Some((k, kappa)); }
        }
        let (k80, c80) = row80.unwrap();
        let (k45, c45) = row45.unwrap();
        println!("{name}: largest certified grid beta for 1/80: {k80}/1000 (bound {c80:.6}; at {}/1000 the bound is {:.6}); for 1/45: {k45}/1000 (bound {c45:.6}; at {}/1000 the bound is {:.6})",
            k80 + 1, elimination_bound(k80 + 1, order, &e), k45 + 1, elimination_bound(k45 + 1, order, &e));
    }
}
