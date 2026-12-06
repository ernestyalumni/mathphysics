//! Independent checks for the review of YM-R71 (temporal slabs).
//!
//! A. Exact dependency degrees of the mark graph on small spatial tori.
//! B. Exact rational inequalities behind the constants and the finite SU(2) example,
//!    and floating values of the absolute constant c and of the isotropic edge.
//! C. Floating check of the Bessel ratio bound rho_{d-1} <= exp(-(d-1) alpha).
//! D. A Z2 one-square model whose slab kernels are built from brute-force bridge
//!    enumeration and explicit vertex gauge sums, compared with the fine projected
//!    transfer. Tied and untied slab parameters, a double that does not repeat the
//!    slab list, a single gauge projection per circle, and the multilinear structure
//!    of the first surviving coefficient.

use num_bigint::BigInt;
use num_rational::BigRational as Q;
use num_traits::{One, ToPrimitive, Zero};
use std::collections::{HashMap, HashSet};

fn r(n: i64, d: i64) -> Q {
    Q::new(BigInt::from(n), BigInt::from(d))
}

fn qi(n: i64) -> Q {
    Q::from_integer(BigInt::from(n))
}

fn qpow(x: &Q, n: u32) -> Q {
    let mut out = Q::one();
    for _ in 0..n {
        out = &out * x;
    }
    out
}

/// Leading 60 bits of an integer and the binary exponent removed.
fn top_bits(x: &BigInt) -> (f64, i64) {
    let b = x.bits() as i64;
    if b > 60 {
        ((x >> ((b - 60) as usize)).to_f64().unwrap(), b - 60)
    } else {
        (x.to_f64().unwrap(), 0)
    }
}

/// Floating value of a/b for display only.
fn ratio_f64(a: &Q, b: &Q) -> f64 {
    let x = a / b;
    let (n, en) = top_bits(x.numer());
    let (d, ed) = top_bits(x.denom());
    n / d * 2f64.powi((en - ed) as i32)
}

// ---------------------------------------------------------------- A

type Var = (usize, usize, usize);

fn mark_degrees(l: usize, m: usize) -> (usize, usize, usize, usize, usize) {
    let nv = l * l * l;
    let idx = |i: usize, j: usize, k: usize| (i % l) + l * ((j % l) + l * (k % l));
    let step = |v: usize, d: usize| {
        let (i, j, k) = (v % l, (v / l) % l, v / (l * l));
        match d {
            0 => idx(i + 1, j, k),
            1 => idx(i, j + 1, k),
            _ => idx(i, j, k + 1),
        }
    };
    let ne = 3 * nv;
    let pairs = [(0usize, 1usize), (0, 2), (1, 2)];
    let plaquette_edges = |p: usize| -> [usize; 4] {
        let v = p / 3;
        let (a, b) = pairs[p % 3];
        [3 * v + a, 3 * step(v, a) + b, 3 * step(v, b) + a, 3 * v + b]
    };
    // Variable kinds: 0 cut link (cut b, edge), 1 vertex gauge (slab b, vertex),
    // 2 bridge auxiliary (slab b, edge). Cut b is the left end of slab b.
    let cut = |b: usize, e: usize| -> Var { (0, b % m, e) };
    let gauge = |b: usize, v: usize| -> Var { (1, b % m, v) };
    let bridge = |b: usize, e: usize| -> Var { (2, b % m, e) };
    let mut reads: Vec<Vec<Var>> = Vec::new();
    let mut square: Vec<bool> = Vec::new();
    for b in 0..m {
        for e in 0..ne {
            let (v, w) = (e / 3, step(e / 3, e % 3));
            reads.push(vec![cut(b, e), cut(b + 1, e), gauge(b, v), gauge(b, w)]);
            square.push(false);
        }
        for p in 0..ne {
            let mut vs = Vec::new();
            for e in plaquette_edges(p) {
                let (v, w) = (e / 3, step(e / 3, e % 3));
                vs.extend([cut(b, e), cut(b + 1, e), bridge(b, e), gauge(b, v), gauge(b, w)]);
            }
            vs.sort();
            vs.dedup();
            assert_eq!(vs.len(), 16, "a square mark reads 8 cut links, 4 bridges, 4 gauges");
            reads.push(vs);
            square.push(true);
        }
    }
    let mut users: HashMap<Var, Vec<usize>> = HashMap::new();
    for (i, vs) in reads.iter().enumerate() {
        for v in vs {
            users.entry(*v).or_default().push(i);
        }
    }
    let mut max_users = [0usize; 3];
    for (v, us) in &users {
        max_users[v.0] = max_users[v.0].max(us.len());
    }
    let (mut de, mut ds) = (0, 0);
    for (i, vs) in reads.iter().enumerate() {
        let mut nb = HashSet::new();
        for v in vs {
            for &j in &users[v] {
                if j != i {
                    nb.insert(j);
                }
            }
        }
        if square[i] {
            ds = ds.max(nb.len());
        } else {
            de = de.max(nb.len());
        }
    }
    (de, ds, max_users[0], max_users[1], max_users[2])
}

fn part_a() {
    println!("A. dependency graph of the marks (exact enumeration)");
    for &(l, m) in &[(4usize, 4usize), (5, 4), (6, 5), (6, 8)] {
        let (de, ds, uc, ug, ub) = mark_degrees(l, m);
        println!(
            "  side {l} slabs {m}: max degree electric {de}, square {ds}; \
             max marks per cut link {uc}, per vertex gauge {ug}, per bridge {ub}"
        );
        assert!(de <= 152 && ds <= 152 && uc <= 10 && ug <= 18 && ub <= 4);
    }
}

// ---------------------------------------------------------------- B

fn ell(beta: f64, log32d: f64) -> f64 {
    (log32d / (1.5 / beta).asinh()).ceil()
}

fn part_b() {
    println!("B. constants (exact rationals unless marked floating)");
    let d = 256i64;
    let delta = r(1, 100 * 257 * 257);
    let e_up = r(272, 100); // e < 2.72
    let a_half = r(1, 2 * 257);
    let two_e_delta = qi(2) * &e_up * &delta;
    let lhs = &two_e_delta / (Q::one() - &two_e_delta * qi(d * d));
    assert!(lhs < a_half);
    println!(
        "  cluster sum 2e delta/(1-2e delta D^2) < a/2: ratio {:.6e}",
        ratio_f64(&lhs, &a_half)
    );
    let q = r(1, 4);
    let tail = (Q::one() + &q) / qpow(&(Q::one() - &q), 3) - Q::one();
    assert!(tail <= qi(10) * &q);
    println!("  sum_(j>=1) (j+1)^2 q^j at q=1/4 equals {tail} <= 10q");
    // Finite SU(2) example: beta = 5, t = 2^16, slabs of 80, last slab 96.
    assert!(r(21, 20) * r(21, 20) > r(109, 100)); // sqrt(1.09) - 3/10 < 3/4
    let t: i64 = 1 << 16;
    let m = t / 80;
    let last = t - (m - 1) * 80;
    assert!(m == 819 && (80..160).contains(&last));
    let q0 = qpow(&r(3, 4), 80);
    let electric = (Q::one() + &q0) / qpow(&(Q::one() - &q0), 3) - Q::one();
    assert!(electric < delta);
    let x = Q::new(BigInt::from(160), BigInt::from(1u64 << 31));
    let magnetic = &x / (Q::one() - &x);
    assert!(magnetic < delta);
    let eight_m = BigInt::from(48) * BigInt::from(2 * t).pow(3) * BigInt::from(m);
    assert!(eight_m < (BigInt::from(1) << 69usize));
    println!(
        "  example: m={m}, last slab {last}; electric/delta {:.3e}, magnetic/delta {:.3e}; \
         8M = {eight_m} < 2^69, so kappa < 2^-750",
        ratio_f64(&electric, &delta),
        ratio_f64(&magnetic, &delta)
    );
    // Floating: the slab length at beta = 5 from (1), the absolute constant and the
    // isotropic edge of the window (2).
    let df: f64 = 1.0 / (100.0 * 257.0 * 257.0);
    let log32d = (32.0 / df).ln();
    let l1p = df.ln_1p();
    println!(
        "  floating: log(32/delta) = {log32d:.6}, ell(beta=5) = {}",
        ell(5.0, log32d)
    );
    let (mut cmin, mut bmin) = (f64::INFINITY, 0.0);
    let mut beta_iso = 0.0f64;
    let n = 400_000;
    for i in 0..=n {
        let beta = 10f64.powf(-12.0 + 18.0 * i as f64 / n as f64);
        let window = l1p / (2.0 * ell(beta, log32d));
        let c = (1.0 + beta) * window;
        if c < cmin {
            cmin = c;
            bmin = beta;
        }
        if beta <= window {
            beta_iso = beta_iso.max(beta);
        }
    }
    println!(
        "  floating: inf over beta of (1+beta) log(1+delta)/(2 ell) ~ {cmin:.4e} near beta {bmin:.3e}; \
         large-beta limit 3 log(1+delta)/(4 log(32/delta)) = {:.4e}",
        3.0 * l1p / (4.0 * log32d)
    );
    println!(
        "  floating: largest isotropic coupling lambda=beta inside (2) ~ {beta_iso:.4e} \
         (log(1+delta)/4 = {:.4e})",
        l1p / 4.0
    );
    println!(
        "  analytic constant from asinh(x) >= x/sqrt(1+x^2): c = log(1+delta)/(2(1+log(32/delta))) = {:.4e}",
        l1p / (2.0 * (1.0 + log32d))
    );
    // Smallest t at which (5) certifies kappa < 1/45 with slab length (1).
    for &beta in &[1.0f64, 5.0, 20.0] {
        let l = ell(beta, log32d);
        let mut t = 4.0 * l;
        loop {
            let m = (t / l).floor();
            let log2_bound = (48.0 * (2.0 * t).powi(3) * m).log2() - m;
            if log2_bound < -(45f64.log2()) {
                break;
            }
            t += 1.0;
        }
        println!(
            "  floating: beta {beta}: ell {l}, smallest t with 8M 2^-m < 1/45 is {t} (m = {}), lambda_max = {:.4e}",
            (t / l).floor(),
            l1p / (2.0 * l)
        );
    }
}

// ---------------------------------------------------------------- C

fn bessel_i(nu: usize, x: f64) -> f64 {
    let h = x / 2.0;
    let mut term = 1.0;
    for j in 0..nu {
        term *= h / (j as f64 + 1.0);
    }
    let mut sum = term;
    let mut k = 0usize;
    loop {
        k += 1;
        term *= h * h / (k as f64 * (k + nu) as f64);
        sum += term;
        if k as f64 > x && term < sum * 1e-18 {
            break;
        }
    }
    sum
}

fn part_c() {
    println!("C. Bessel ratio bound I_d/I_1 <= exp(-(d-1) asinh(3/(2 beta))) (floating)");
    let mut worst = 0.0f64;
    for &beta in &[0.01, 0.1, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 50.0, 100.0, 200.0] {
        let alpha = (1.5f64 / beta).asinh();
        let i1 = bessel_i(1, beta);
        let mut row = 0.0f64;
        for d in 2..=40usize {
            let ratio = bessel_i(d, beta) / i1;
            let bound = (-(d as f64 - 1.0) * alpha).exp();
            row = row.max(ratio / bound);
        }
        worst = worst.max(row);
        println!("  beta {beta:>6}: max over d=2..40 of ratio/bound = {row:.9}");
    }
    assert!(worst < 1.0);
}

// ---------------------------------------------------------------- D

type Poly = Vec<Q>;
type PMat = Vec<Vec<Poly>>;
type Mat = Vec<Vec<Q>>;

fn pmul(a: &Poly, b: &Poly, cap: usize) -> Poly {
    let len = (a.len() + b.len() - 1).min(cap + 1);
    let mut c = vec![Q::zero(); len];
    for (i, x) in a.iter().enumerate() {
        if x.is_zero() {
            continue;
        }
        for (j, y) in b.iter().enumerate() {
            if i + j < len {
                c[i + j] += x * y;
            }
        }
    }
    c
}

fn padd(a: &mut Poly, b: &Poly) {
    if a.len() < b.len() {
        a.resize(b.len(), Q::zero());
    }
    for (i, y) in b.iter().enumerate() {
        a[i] += y;
    }
}

fn plog(z: &Poly) -> Poly {
    assert!(z[0].is_one());
    let mut out = vec![Q::zero(); z.len()];
    for n in 1..z.len() {
        let mut acc = Q::zero();
        for j in 1..n {
            acc += qi(j as i64) * &out[j] * &z[n - j];
        }
        out[n] = &z[n] - acc / qi(n as i64);
    }
    out
}

const NS: usize = 16;

fn bit(x: usize, e: usize) -> usize {
    (x >> e) & 1
}

fn chi(b: usize) -> i64 {
    1 - 2 * b as i64
}

fn flux(x: usize) -> i64 {
    if x.count_ones() % 2 == 0 {
        1
    } else {
        -1
    }
}

/// Edge i joins vertices i and i+1 (mod 4); a gauge configuration g has one bit per vertex.
fn gauge_act(g: usize, y: usize) -> usize {
    (0..4).fold(0, |o, i| o | ((bit(y, i) ^ bit(g, i) ^ bit(g, (i + 1) % 4)) << i))
}

struct Z2 {
    u: Q,
    trans: Vec<Vec<Q>>,
    mag: Vec<Q>,
}

impl Z2 {
    fn new(u: Q, v: Q) -> Self {
        let trans = (0..NS)
            .map(|a| {
                (0..NS)
                    .map(|b| (0..4).fold(Q::one(), |p, e| p * (Q::one() + &u * qi(chi(bit(a ^ b, e))))))
                    .collect()
            })
            .collect();
        let mag = (0..NS).map(|x| Q::one() + &v * qi(flux(x))).collect();
        Z2 { u, trans, mag }
    }

    /// Slab kernel as a 16 x 16 matrix of polynomials in the slab parameter.
    /// Entry (x, y) carries the Haar weight 1/16 of the right cut state y.
    fn slab(&self, w: usize, projected: bool) -> PMat {
        let uw = qpow(&self.u, w as u32);
        let interior = NS.pow(w as u32 - 1);
        let haar_interior = qpow(&r(1, NS as i64), w as u32 - 1);
        let mut pair: Vec<Vec<Poly>> = vec![vec![Vec::new(); NS]; NS];
        for x in 0..NS {
            for yp in 0..NS {
                // Brute-force bridge: every interior path between x and yp.
                let (mut norm, mut weighted) = (Q::zero(), Q::zero());
                let mut path = vec![0usize; w + 1];
                path[0] = x;
                path[w] = yp;
                for code in 0..interior {
                    let mut c = code;
                    for s in 1..w {
                        path[s] = c % NS;
                        c /= NS;
                    }
                    let mut weight = haar_interior.clone();
                    let mut magnetic = Q::one();
                    for s in 0..w {
                        weight *= &self.trans[path[s]][path[s + 1]];
                        magnetic *= &self.mag[path[s]];
                    }
                    weighted += &weight * &magnetic;
                    norm += weight;
                }
                let pw = (0..4).fold(Q::one(), |p, e| p * (Q::one() + &uw * qi(chi(bit(x ^ yp, e)))));
                assert_eq!(norm, pw, "path mass equals p_w");
                let mut poly: Poly = vec![Q::one()];
                for e in 0..4 {
                    poly = pmul(&poly, &vec![Q::one(), &uw * qi(chi(bit(x ^ yp, e)))], 8);
                }
                poly = pmul(&poly, &vec![Q::one(), weighted / &norm - Q::one()], 8);
                pair[x][yp] = poly;
            }
        }
        let mut out: PMat = vec![vec![Vec::new(); NS]; NS];
        for x in 0..NS {
            for y in 0..NS {
                let mut acc: Poly = vec![Q::zero()];
                if projected {
                    for g in 0..NS {
                        padd(&mut acc, &pair[x][gauge_act(g, y)]);
                    }
                    out[x][y] = acc.iter().map(|c| c / qi(256)).collect();
                } else {
                    out[x][y] = pair[x][y].iter().map(|c| c / qi(16)).collect();
                }
            }
        }
        out
    }

    /// One fine step V K P (or V K without projection), Haar weight 1/16 on the right.
    fn fine(&self, projected: bool) -> Mat {
        (0..NS)
            .map(|x| {
                (0..NS)
                    .map(|y| {
                        let k = if projected {
                            (0..NS).fold(Q::zero(), |s, g| s + &self.trans[x][gauge_act(g, y)]) / qi(16)
                        } else {
                            self.trans[x][y].clone()
                        };
                        &self.mag[x] * k / qi(16)
                    })
                    .collect()
            })
            .collect()
    }
}

fn mmul(a: &Mat, b: &Mat) -> Mat {
    (0..NS)
        .map(|i| {
            (0..NS)
                .map(|j| (0..NS).fold(Q::zero(), |s, k| s + &a[i][k] * &b[k][j]))
                .collect()
        })
        .collect()
}

fn trace(a: &Mat) -> Q {
    (0..NS).fold(Q::zero(), |s, i| s + &a[i][i])
}

fn trace_power(a: &Mat, n: usize) -> Q {
    let mut out = a.clone();
    for _ in 1..n {
        out = mmul(&out, a);
    }
    trace(&out)
}

fn peval_mat(p: &PMat, z: &Q) -> Mat {
    p.iter()
        .map(|row| {
            row.iter()
                .map(|poly| poly.iter().rev().fold(Q::zero(), |s, c| s * z + c))
                .collect()
        })
        .collect()
}

fn trace_at(blocks: &[&PMat], zs: &[Q]) -> Q {
    let mut out = peval_mat(blocks[0], &zs[0]);
    for (b, z) in blocks.iter().zip(zs).skip(1) {
        out = mmul(&out, &peval_mat(b, z));
    }
    trace(&out)
}

fn scale(p: &PMat, c: &Q) -> PMat {
    p.iter()
        .map(|row| {
            row.iter()
                .map(|poly| poly.iter().enumerate().map(|(k, x)| x * qpow(c, k as u32)).collect())
                .collect()
        })
        .collect()
}

fn trace_series(blocks: &[&PMat], cap: usize) -> Poly {
    let mut out: PMat = blocks[0].clone();
    for b in &blocks[1..] {
        let mut next: PMat = vec![vec![vec![Q::zero()]; NS]; NS];
        for i in 0..NS {
            for k in 0..NS {
                if out[i][k].iter().all(|c| c.is_zero()) {
                    continue;
                }
                for j in 0..NS {
                    let prod = pmul(&out[i][k], &b[k][j], cap);
                    padd(&mut next[i][j], &prod);
                }
            }
        }
        out = next;
    }
    let mut tr: Poly = vec![Q::zero()];
    for i in 0..NS {
        padd(&mut tr, &out[i][i]);
    }
    tr.resize(cap + 1, Q::zero());
    tr
}

fn defect(short: &[&PMat], double: &[&PMat], cap: usize) -> Poly {
    let ls = plog(&trace_series(short, cap));
    let ld = plog(&trace_series(double, cap));
    ls.iter().zip(&ld).map(|(a, b)| qi(2) * a - b).collect()
}

fn first_nonzero(p: &Poly) -> Option<(usize, Q)> {
    p.iter().enumerate().find(|(_, c)| !c.is_zero()).map(|(k, c)| (k, c.clone()))
}

fn part_d() {
    println!("D. Z2 one-square model, brute-force bridges and explicit vertex gauges");
    let widths = [2usize, 3, 2, 2, 3];
    let m = widths.len();
    let t: usize = widths.iter().sum();
    let model = Z2::new(r(1, 2), r(1, 3));
    let p2 = model.slab(2, true);
    let p3 = model.slab(3, true);
    let n2 = model.slab(2, false);
    let n3 = model.slab(3, false);
    let table: [[&PMat; 2]; 2] = [[&n2, &p2], [&n3, &p3]];
    let pick = |w: usize, projected: bool| table[w - 2][projected as usize];
    let short: Vec<&PMat> = widths.iter().map(|&w| pick(w, true)).collect();
    let double: Vec<&PMat> = short.iter().chain(short.iter()).copied().collect();
    let ones_s = vec![Q::one(); m];
    let ones_d = vec![Q::one(); 2 * m];

    // D0. Representation against the fine projected transfer.
    let fine = model.fine(true);
    let fine_free = model.fine(false);
    let (zs, zd) = (trace_at(&short, &ones_s), trace_at(&double, &ones_d));
    assert_eq!(zs, trace_power(&fine, t));
    assert_eq!(zd, trace_power(&fine, 2 * t));
    let no_p: Vec<&PMat> = widths.iter().map(|&w| pick(w, false)).collect();
    let zs_no_p = trace_at(&no_p, &ones_s);
    assert_eq!(zs_no_p, trace_power(&fine_free, t));
    assert_ne!(zs_no_p, zs);
    println!("  D0 slab traces at z=1 equal Tr[(VKP)^t] and Tr[(VKP)^(2t)], t={t}: Z_short = {zs}");
    println!("     without any gauge projection the trace is {zs_no_p} (differs)");

    // D1. A single projection per circle.
    let single_s: Vec<&PMat> = (0..m).map(|b| pick(widths[b], b == m - 1)).collect();
    let single_d: Vec<&PMat> = (0..2 * m).map(|b| pick(widths[b % m], b == 2 * m - 1)).collect();
    assert_eq!(trace_at(&single_s, &ones_s), zs);
    assert_eq!(trace_at(&single_d, &ones_d), zd);
    let marks = [r(2, 3), r(-1, 4), r(3, 5), r(-2, 5), r(1, 3)];
    for b in 0..m {
        let mut z = marks.to_vec();
        z[b] = Q::zero();
        let z2: Vec<Q> = z.iter().chain(z.iter()).cloned().collect();
        let s = trace_at(&single_s, &z);
        assert_eq!(trace_at(&single_d, &z2), &s * &s);
    }
    println!("  D1 one projection per circle: same traces, and every tied single cut factorizes");

    // D2. Tied against untied parameters on the two copies.
    let mut untied_ratio = Vec::new();
    for b in 0..m {
        let mut z = marks.to_vec();
        z[b] = Q::zero();
        let tied: Vec<Q> = z.iter().chain(z.iter()).cloned().collect();
        let mut untied = tied.clone();
        untied[m + b] = marks[b].clone(); // zero only the first copy of slab b
        let s = trace_at(&short, &z);
        assert_eq!(trace_at(&double, &tied), &s * &s);
        let u = trace_at(&double, &untied);
        assert_ne!(u, &s * &s);
        untied_ratio.push(ratio_f64(&u, &(&s * &s)));
    }
    println!("  D2 tied cut: Z_double = Z_short^2 for all {m} slabs;");
    println!("     zeroing only the first copy: Z_double/Z_short^2 = {untied_ratio:.12?}");

    // D3. First surviving coefficient and its multilinear structure.
    let cap = 2 * m;
    let def = defect(&short, &double, cap);
    let (deg, coeff) = first_nonzero(&def).unwrap();
    assert_eq!(deg, m);
    println!("  D3 widths {widths:?}: 2 log Z_short - log Z_double first nonzero at degree {deg}, coefficient {coeff}");
    assert_eq!(coeff, Q::new(BigInt::from(11175723008i64), "6731656365763916015625".parse::<BigInt>().unwrap()));
    let c = [r(2, 3), r(-1, 4), r(3, 5), r(-2, 5), r(1, 3)];
    let scaled: Vec<PMat> = short.iter().zip(&c).map(|(p, cb)| scale(p, cb)).collect();
    let ss: Vec<&PMat> = scaled.iter().collect();
    let sd: Vec<&PMat> = ss.iter().chain(ss.iter()).copied().collect();
    let def_c = defect(&ss, &sd, m);
    let prod_c = c.iter().fold(Q::one(), |p, x| p * x);
    assert!(def_c[..m].iter().all(|x| x.is_zero()));
    assert_eq!(&def_c[m] / &prod_c, coeff);
    println!("     along z_b = c_b z with c = (2/3,-1/4,3/5,-2/5,1/3): degree-{m} coefficient / prod c_b equals the same value");

    // D4. Doubles that do not repeat the identical slab list.
    let rev: Vec<usize> = widths.iter().rev().copied().collect();
    let rot: Vec<usize> = widths.iter().cycle().skip(2).take(m).copied().collect();
    for (name, second) in [("reversed", rev), ("rotated by two", rot)] {
        let dbl: Vec<&PMat> = widths.iter().chain(second.iter()).map(|&w| pick(w, true)).collect();
        assert_eq!(trace_at(&dbl, &ones_d), zd);
        let d4 = defect(&short, &dbl, m);
        match first_nonzero(&d4) {
            Some((k, v)) => println!("  D4 double = list + {name} list {second:?}: same Z at z=1, first nonzero log defect at degree {k} (m = {m}): {v}"),
            None => println!("  D4 double = list + {name} list {second:?}: same Z at z=1, no defect through degree {m}"),
        }
    }

    // D5. No magnetic term: winding coefficient 2 u^(4t) at degree 4m.
    let free_model = Z2::new(r(1, 2), Q::zero());
    let f2 = free_model.slab(2, true);
    let f3 = free_model.slab(3, true);
    let fs: Vec<&PMat> = widths.iter().map(|&w| if w == 2 { &f2 } else { &f3 }).collect();
    let fd: Vec<&PMat> = fs.iter().chain(fs.iter()).copied().collect();
    let d5 = defect(&fs, &fd, 4 * m);
    let (k5, v5) = first_nonzero(&d5).unwrap();
    assert_eq!((k5, v5.clone()), (4 * m, qi(2) * qpow(&r(1, 2), 4 * t as u32)));
    println!("  D5 spatial weight 0: first nonzero degree {k5}, coefficient {v5} = 2 u^(4t)");
}

fn main() {
    part_a();
    part_b();
    part_c();
    part_d();
    println!("all assertions passed");
}
