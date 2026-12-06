//! Independent review checks for YM-G03b. No code is shared with the
//! G03b evidence: rationals, quaternions, Haar moments and polynomials are
//! implemented here.
//!
//! A. 2x1 torus. Hessian of the partition function in deterministic
//!    right insertions on the two faces, in two color-frame prescriptions,
//!    by exact Haar integration of polynomials and by characters.
//! B. 3x2 torus with a comb tree. Which link changes give deterministic
//!    face insertions in the tree frame (exact rational quaternions).
//! C. One cell. The square and the remainder of the G03b table row 1x1
//!    by moments of the uniform disk, a method different from cubature.
//! D. L x L tori. Size of the normalized deterministic-source curvature.

use std::collections::HashMap;
use std::fmt;
use std::ops::{Add, Div, Mul, Neg, Sub};

// ------------------------------------------------------------------
// Exact rationals with overflow checks.
// ------------------------------------------------------------------

fn gcd(mut a: i128, mut b: i128) -> i128 {
    a = a.abs();
    b = b.abs();
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
struct Rat {
    n: i128,
    d: i128,
}

impl Rat {
    const ZERO: Rat = Rat { n: 0, d: 1 };
    const ONE: Rat = Rat { n: 1, d: 1 };
    fn new(n: i128, d: i128) -> Rat {
        assert!(d != 0, "zero denominator");
        let g = gcd(n, d).max(1);
        let s = if d < 0 { -1 } else { 1 };
        Rat { n: s * (n / g), d: s * (d / g) }
    }
    fn int(n: i128) -> Rat {
        Rat { n, d: 1 }
    }
}

impl Add for Rat {
    type Output = Rat;
    fn add(self, b: Rat) -> Rat {
        let g = gcd(self.d, b.d);
        let n = self
            .n
            .checked_mul(b.d / g)
            .and_then(|x| x.checked_add(b.n.checked_mul(self.d / g)?))
            .expect("rational overflow");
        let d = (self.d / g).checked_mul(b.d).expect("rational overflow");
        Rat::new(n, d)
    }
}
impl Neg for Rat {
    type Output = Rat;
    fn neg(self) -> Rat {
        Rat { n: -self.n, d: self.d }
    }
}
impl Sub for Rat {
    type Output = Rat;
    fn sub(self, b: Rat) -> Rat {
        self + (-b)
    }
}
impl Mul for Rat {
    type Output = Rat;
    fn mul(self, b: Rat) -> Rat {
        let g1 = gcd(self.n, b.d).max(1);
        let g2 = gcd(b.n, self.d).max(1);
        let n = (self.n / g1).checked_mul(b.n / g2).expect("rational overflow");
        let d = (self.d / g2).checked_mul(b.d / g1).expect("rational overflow");
        Rat::new(n, d)
    }
}
impl Div for Rat {
    type Output = Rat;
    fn div(self, b: Rat) -> Rat {
        assert!(b.n != 0, "division by zero");
        self * Rat::new(b.d, b.n)
    }
}
impl fmt::Display for Rat {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        if self.d == 1 {
            write!(f, "{}", self.n)
        } else {
            write!(f, "{}/{}", self.n, self.d)
        }
    }
}

fn show(v: &[Rat]) -> String {
    let parts: Vec<String> = v.iter().map(|x| x.to_string()).collect();
    format!("[{}]", parts.join(", "))
}

fn factorial(n: usize) -> i128 {
    (1..=n as i128).product()
}

// ------------------------------------------------------------------
// Part A. Integer polynomials in the 12 quaternion components of the
// three free links U, V, W of the 2x1 torus in tree gauge.
// Exponents are packed in 5-bit fields.
// ------------------------------------------------------------------

const BITS: u32 = 5;
const NVAR: usize = 12;
type Poly = HashMap<u64, i128>;

fn parity_mask() -> u64 {
    (0..NVAR).fold(0u64, |m, i| m | (1u64 << (BITS as usize * i)))
}

fn exponent(key: u64, i: usize) -> u32 {
    ((key >> (BITS as usize * i)) & 31) as u32
}

fn variable(i: usize) -> Poly {
    let mut p = Poly::new();
    p.insert(1u64 << (BITS as usize * i), 1);
    p
}

fn constant(c: i128) -> Poly {
    let mut p = Poly::new();
    if c != 0 {
        p.insert(0, c);
    }
    p
}

fn padd(a: &Poly, b: &Poly, sign: i128) -> Poly {
    let mut r = a.clone();
    for (&k, &c) in b {
        *r.entry(k).or_insert(0) += sign * c;
    }
    r.retain(|_, c| *c != 0);
    r
}

fn pmul(a: &Poly, b: &Poly) -> Poly {
    let mut r = Poly::with_capacity(a.len() * 4);
    for (&ka, &ca) in a {
        for (&kb, &cb) in b {
            let e = r.entry(ka + kb).or_insert(0);
            *e = e
                .checked_add(ca.checked_mul(cb).expect("overflow"))
                .expect("overflow");
        }
    }
    r.retain(|_, c| *c != 0);
    for &k in r.keys() {
        for i in 0..NVAR {
            assert!(exponent(k, i) < 24, "exponent field too small");
        }
    }
    r
}

type QPoly = [Poly; 4];

fn qmul(a: &QPoly, b: &QPoly) -> QPoly {
    let t = |i: usize, j: usize| pmul(&a[i], &b[j]);
    let r0 = padd(&padd(&padd(&t(0, 0), &t(1, 1), -1), &t(2, 2), -1), &t(3, 3), -1);
    let r1 = padd(&padd(&padd(&t(0, 1), &t(1, 0), 1), &t(2, 3), 1), &t(3, 2), -1);
    let r2 = padd(&padd(&padd(&t(0, 2), &t(1, 3), -1), &t(2, 0), 1), &t(3, 1), 1);
    let r3 = padd(&padd(&padd(&t(0, 3), &t(1, 2), 1), &t(2, 1), -1), &t(3, 0), 1);
    [r0, r1, r2, r3]
}

fn qconj(a: &QPoly) -> QPoly {
    let neg = |p: &Poly| padd(&Poly::new(), p, -1);
    [a[0].clone(), neg(&a[1]), neg(&a[2]), neg(&a[3])]
}

fn link(first: usize) -> QPoly {
    [
        variable(first),
        variable(first + 1),
        variable(first + 2),
        variable(first + 3),
    ]
}

/// Largest half-degree per link that the moment table supports.
const HALF_MAX: usize = 6;

/// Probability Haar moments on S^3, scaled by 2^HALF_MAX (HALF_MAX+1)!:
/// E[prod x_i^(2 a_i)] = prod (2 a_i - 1)!! / (2^A (A+1)!), A = sum a_i.
fn moment_table() -> Vec<i128> {
    let scale_pow = 1i128 << HALF_MAX;
    let scale_fact = factorial(HALF_MAX + 1);
    let double_factorial = |a: usize| -> i128 { (0..a).map(|j| (2 * j + 1) as i128).product() };
    let mut table = vec![-1i128; 7usize.pow(4)];
    for a0 in 0..=HALF_MAX {
        for a1 in 0..=HALF_MAX {
            for a2 in 0..=HALF_MAX {
                for a3 in 0..=HALF_MAX {
                    let total = a0 + a1 + a2 + a3;
                    if total > HALF_MAX {
                        continue;
                    }
                    let numerator: i128 = [a0, a1, a2, a3]
                        .iter()
                        .map(|&a| double_factorial(a))
                        .product();
                    let value = numerator * (scale_pow >> total) * scale_fact / factorial(total + 1);
                    assert_eq!(
                        numerator * (scale_pow >> total) * scale_fact % factorial(total + 1),
                        0
                    );
                    table[((a0 * 7 + a1) * 7 + a2) * 7 + a3] = value;
                }
            }
        }
    }
    table
}

fn table_moment(table: &[i128], half: [usize; 4]) -> Rat {
    let v = table[((half[0] * 7 + half[1]) * 7 + half[2]) * 7 + half[3]];
    assert!(v >= 0);
    Rat::new(v, (1i128 << HALF_MAX) * factorial(HALF_MAX + 1))
}

fn check_moments(table: &[i128]) {
    // Single values against the Beta-function formula by hand.
    assert_eq!(table_moment(table, [1, 0, 0, 0]), Rat::new(1, 4));
    assert_eq!(table_moment(table, [2, 0, 0, 0]), Rat::new(1, 8));
    assert_eq!(table_moment(table, [1, 1, 0, 0]), Rat::new(1, 24));
    // E[(x.x)^n] = 1 for every n up to HALF_MAX (multinomial expansion).
    for n in 0..=HALF_MAX {
        let mut sum = Rat::ZERO;
        for a0 in 0..=n {
            for a1 in 0..=n - a0 {
                for a2 in 0..=n - a0 - a1 {
                    let a3 = n - a0 - a1 - a2;
                    let multinomial = factorial(n)
                        / (factorial(a0) * factorial(a1) * factorial(a2) * factorial(a3));
                    sum = sum + Rat::int(multinomial) * table_moment(table, [a0, a1, a2, a3]);
                }
            }
        }
        assert_eq!(sum, Rat::ONE, "sphere moment normalization fails at n={n}");
    }
}

/// Exact probability-Haar integral of the product a*b over three links.
fn integrate_product(table: &[i128], a: &Poly, b: &Poly) -> Rat {
    let mask = parity_mask();
    let bv: Vec<(u64, i128)> = b.iter().map(|(&k, &c)| (k, c)).collect();
    let mut sum: i128 = 0;
    for (&ka, &ca) in a {
        for &(kb, cb) in &bv {
            let k = ka + kb;
            if k & mask != 0 {
                continue;
            }
            let mut m: i128 = 1;
            for l in 0..3 {
                let half = [0, 1, 2, 3].map(|i| (exponent(k, 4 * l + i) / 2) as usize);
                assert!(half.iter().sum::<usize>() <= HALF_MAX, "moment table too small");
                let v = table[((half[0] * 7 + half[1]) * 7 + half[2]) * 7 + half[3]];
                m = m.checked_mul(v).expect("overflow");
            }
            let term = ca
                .checked_mul(cb)
                .and_then(|x| x.checked_mul(m))
                .expect("overflow");
            sum = sum.checked_add(term).expect("overflow");
        }
    }
    let scale = (1i128 << HALF_MAX) * factorial(HALF_MAX + 1);
    Rat::new(sum, scale * scale * scale)
}

/// Truncated power series in beta with rational coefficients.
fn series_mul(a: &[Rat], b: &[Rat], order: usize) -> Vec<Rat> {
    let mut r = vec![Rat::ZERO; order + 1];
    for i in 0..=order {
        for j in 0..=order - i {
            if i < a.len() && j < b.len() {
                r[i + j] = r[i + j] + a[i] * b[j];
            }
        }
    }
    r
}

/// Characters: c_m(beta) = sum_n beta^n N(n,m) / (n! 2^n), where N(n,m)
/// is the multiplicity of the spin-m/2 representation in the n-th tensor
/// power of the fundamental one.
fn character_coefficients(order: usize) -> Vec<Vec<Rat>> {
    let mut c = vec![vec![Rat::ZERO; order + 1]; order + 1];
    let mut multiplicity = vec![1i128];
    for n in 0..=order {
        for (m, &mult) in multiplicity.iter().enumerate() {
            if mult != 0 && m <= order {
                c[m][n] = Rat::new(mult, factorial(n) * (1i128 << n));
            }
        }
        let mut next = vec![0i128; multiplicity.len() + 1];
        for (m, &mult) in multiplicity.iter().enumerate() {
            next[m + 1] += mult;
            if m > 0 {
                next[m - 1] += mult;
            }
        }
        multiplicity = next;
    }
    c
}

fn part_a(order: usize) {
    let table = moment_table();
    check_moments(&table);
    // Tree gauge on the 2x1 torus: first horizontal link = 1, U the
    // returning horizontal link, V and W the vertical loops at the two sites.
    let u = link(0);
    let v = link(4);
    let w = link(8);
    let p1 = qmul(&w, &qconj(&v));
    let p2 = qmul(&qmul(&qmul(&u, &v), &qconj(&u)), &qconj(&w));
    // tau(P) and tau(P e3) = -(P)_3.
    let t1 = p1[0].clone();
    let t2 = p2[0].clone();
    let s1 = padd(&Poly::new(), &p1[3], -1);
    let s2 = padd(&Poly::new(), &p2[3], -1);
    let f = padd(&t1, &t2, 1);

    let mut powers = vec![constant(1)];
    for n in 1..=order {
        let next = pmul(&powers[n - 1], &f);
        powers.push(next);
        if 2 * n >= order {
            break;
        }
    }
    let power = |n: usize| -> &Poly { &powers[n] };
    // Exact integral of g F^n, split as (g F^(n - n/2)) (F^(n/2)).
    let int_g_fn = |g: &Poly, n: usize| -> Rat {
        let low = n / 2;
        let high = n - low;
        let mut left = g.clone();
        for _ in 0..high {
            left = pmul(&left, &f);
        }
        integrate_product(&table, &left, power(low))
    };
    let inv_fact = |n: usize| Rat::new(1, factorial(n));

    let one = constant(1);
    let s11 = pmul(&s1, &s1);
    let s22 = pmul(&s2, &s2);
    let s12 = pmul(&s1, &s2);
    let mut z = vec![Rat::ZERO; order + 1];
    let mut h11 = vec![Rat::ZERO; order + 1];
    let mut h22 = vec![Rat::ZERO; order + 1];
    let mut h12 = vec![Rat::ZERO; order + 1];
    for k in 0..=order {
        z[k] = int_g_fn(&one, k) * inv_fact(k);
        if k >= 1 {
            h11[k] = h11[k] - int_g_fn(&t1, k - 1) * inv_fact(k - 1);
            h22[k] = h22[k] - int_g_fn(&t2, k - 1) * inv_fact(k - 1);
        }
        if k >= 2 {
            h11[k] = h11[k] + int_g_fn(&s11, k - 2) * inv_fact(k - 2);
            h22[k] = h22[k] + int_g_fn(&s22, k - 2) * inv_fact(k - 2);
            h12[k] = h12[k] + int_g_fn(&s12, k - 2) * inv_fact(k - 2);
        }
    }

    // Characters. Common frame (tree gauge): integrating W gives
    // Z(g1,g2) = sum_m (c_m/d_m)^2 chi_m(g1 g2)/d_m, so all three entries
    // equal -kappa. Independent vertex frames: Z = sum_m (c_m/d_m)^2
    // chi_m(g1) chi_m(g2)/d_m^2, so the cross entry vanishes.
    let c = character_coefficients(order);
    let mut z_char = vec![Rat::ZERO; order + 1];
    let mut kappa = vec![Rat::ZERO; order + 1];
    for m in 0..=order {
        let d = Rat::int(m as i128 + 1);
        let cm: Vec<Rat> = c[m].iter().map(|&x| x / d).collect();
        let w = series_mul(&cm, &cm, order);
        let weight = Rat::new((m * (m + 2)) as i128, 3);
        for k in 0..=order {
            z_char[k] = z_char[k] + w[k];
            kappa[k] = kappa[k] + w[k] * weight;
        }
    }
    let minus_kappa: Vec<Rat> = kappa.iter().map(|&x| -x).collect();
    assert_eq!(z, z_char, "partition function");
    assert_eq!(h11, minus_kappa, "H11");
    assert_eq!(h22, minus_kappa, "H22");
    assert_eq!(h12, minus_kappa, "H12 (common frame)");
    let tree: Vec<Rat> = (0..=order).map(|k| h11[k] + h22[k] - h12[k] - h12[k]).collect();
    let averaged: Vec<Rat> = (0..=order).map(|k| h11[k] + h22[k]).collect();
    assert!(tree.iter().all(|x| *x == Rat::ZERO));

    println!("A. 2x1 torus, right insertions exp(t1 X), exp(t2 X) on the two faces, |X|=1.");
    println!("   Coefficients of beta^0..beta^{order}, probability Haar, unnormalized.");
    println!("   Z        Haar polynomial integration {}", show(&z));
    println!("            characters                  {}", show(&z_char));
    println!("   H11      Haar {}", show(&h11));
    println!("   H22      Haar {}", show(&h22));
    println!("   H12      Haar {}  (common tree frame)", show(&h12));
    println!("   -kappa   characters {}", show(&minus_kappa));
    println!("   direction (X,-X), common tree frame:          {}", show(&tree));
    println!("   direction (X,-X), independent vertex frames:  {}", show(&averaged));
    println!(
        "   polynomial sizes: F {} terms, F^2 {} terms",
        f.len(),
        powers.get(2).map_or(0, |p| p.len())
    );
}

// ------------------------------------------------------------------
// Part B. Exact rational quaternions on the 3x2 torus with a comb tree.
// ------------------------------------------------------------------

type Q4 = [Rat; 4];

fn q(a: i128, b: i128, c: i128, d: i128, n: i128) -> Q4 {
    assert_eq!(a * a + b * b + c * c + d * d, n * n, "not a unit quaternion");
    [Rat::new(a, n), Rat::new(b, n), Rat::new(c, n), Rat::new(d, n)]
}

fn hmul(a: &Q4, b: &Q4) -> Q4 {
    [
        a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3],
        a[0] * b[1] + a[1] * b[0] + a[2] * b[3] - a[3] * b[2],
        a[0] * b[2] - a[1] * b[3] + a[2] * b[0] + a[3] * b[1],
        a[0] * b[3] + a[1] * b[2] - a[2] * b[1] + a[3] * b[0],
    ]
}

fn hconj(a: &Q4) -> Q4 {
    [a[0], -a[1], -a[2], -a[3]]
}

const LX: usize = 3;
const LY: usize = 2;

#[derive(Clone)]
struct Lattice {
    x: [[Q4; LY]; LX],
    y: [[Q4; LY]; LX],
}

impl Lattice {
    fn face(&self, i: usize, j: usize) -> Q4 {
        let (ip, jp) = ((i + 1) % LX, (j + 1) % LY);
        let a = hmul(&self.x[i][j], &self.y[ip][j]);
        let b = hmul(&a, &hconj(&self.x[i][jp]));
        hmul(&b, &hconj(&self.y[i][j]))
    }
}

fn comb_lattice(pool: &[Q4]) -> Lattice {
    let one = [Rat::ONE, Rat::ZERO, Rat::ZERO, Rat::ZERO];
    let mut lat = Lattice {
        x: [[one; LY]; LX],
        y: [[one; LY]; LX],
    };
    // Tree: Y(0,0) and X(0,j), X(1,j). Everything else is free.
    let free = [
        (true, 2, 0),
        (true, 2, 1),
        (false, 1, 0),
        (false, 1, 1),
        (false, 2, 0),
        (false, 2, 1),
        (false, 0, 1),
    ];
    for (n, &(is_x, i, j)) in free.iter().enumerate() {
        if is_x {
            lat.x[i][j] = pool[n];
        } else {
            lat.y[i][j] = pool[n];
        }
    }
    lat
}

fn part_b() {
    let g = q(1, 2, 2, 4, 5);
    let pools = [
        [
            q(2, 3, 6, 0, 7),
            q(1, 4, 8, 0, 9),
            q(2, 4, 5, 6, 9),
            q(1, 1, 1, 1, 2),
            q(3, 4, 0, 0, 5),
            q(2, 1, 2, 0, 3),
            q(1, 2, 2, 0, 3),
        ],
        [
            q(0, 3, 0, 4, 5),
            q(2, 6, 3, 0, 7),
            q(1, -1, 1, 1, 2),
            q(4, 0, 8, 1, 9),
            q(1, 2, 0, 2, 3),
            q(6, 2, 0, 3, 7),
            q(0, 0, 3, 4, 5),
        ],
    ];
    println!("B. 3x2 torus, comb tree (Y(0,0), X(0,j), X(1,j) set to 1), left increment by a fixed g.");
    for (label, pool) in ["config 1", "config 2"].iter().zip(pools.iter()) {
        let lat = comb_lattice(pool);
        // Interior vertical links: both incident faces get g, g^{-1} on the right.
        for col in [1usize, 2] {
            let mut moved = lat.clone();
            moved.y[col][0] = hmul(&g, &lat.y[col][0]);
            for i in 0..LX {
                for j in 0..LY {
                    let expected = if j == 0 && i == col - 1 {
                        hmul(&lat.face(i, j), &g)
                    } else if j == 0 && i == col {
                        hmul(&lat.face(i, j), &hconj(&g))
                    } else {
                        lat.face(i, j)
                    };
                    let got = moved.face(i, j);
                    // Left insertion at the base equals a right insertion inside the trace.
                    assert_eq!(got[0], expected[0], "trace mismatch col {col} face ({i},{j})");
                }
            }
        }
        // Wrapping horizontal link X(2,0): face (2,0) gets a deterministic insertion,
        // face (2,1) gets g^{-1} transported by Y(2,1).
        let mut moved = lat.clone();
        moved.x[2][0] = hmul(&g, &lat.x[2][0]);
        let transported = hmul(&hmul(&lat.y[2][1], &hconj(&g)), &hconj(&lat.y[2][1]));
        assert_eq!(moved.face(2, 1), hmul(&lat.face(2, 1), &transported));
        let deterministic = hmul(&lat.face(2, 1), &hconj(&g))[0];
        println!(
            "   {label}: interior vertical links exact; wrapping X(2,0): insertion on face (2,1) = {}, trace {} vs deterministic {}",
            show(&transported),
            moved.face(2, 1)[0],
            deterministic
        );
    }
}

// ------------------------------------------------------------------
// Part C. One cell, V = v0 + r e3. Functions of U = h + .. + k e3 through
// (h,k), uniform on the unit disk; R = r^2 = 1 - v0^2.
// Polynomials in (beta, h, k, R) with rational coefficients.
// ------------------------------------------------------------------

type CPoly = HashMap<[u8; 4], Rat>;

fn cterm(c: Rat, e: [u8; 4]) -> CPoly {
    let mut p = CPoly::new();
    p.insert(e, c);
    p
}
fn cadd(a: &CPoly, b: &CPoly) -> CPoly {
    let mut r = a.clone();
    for (k, &c) in b {
        let e = r.entry(*k).or_insert(Rat::ZERO);
        *e = *e + c;
    }
    r.retain(|_, c| *c != Rat::ZERO);
    r
}
fn cscale(a: &CPoly, s: Rat) -> CPoly {
    a.iter().map(|(k, &c)| (*k, c * s)).collect()
}
fn cmul(a: &CPoly, b: &CPoly, beta_order: u8) -> CPoly {
    let mut r = CPoly::new();
    for (ka, &ca) in a {
        for (kb, &cb) in b {
            let k = [ka[0] + kb[0], ka[1] + kb[1], ka[2] + kb[2], ka[3] + kb[3]];
            if k[0] > beta_order {
                continue;
            }
            let e = r.entry(k).or_insert(Rat::ZERO);
            *e = *e + ca * cb;
        }
    }
    r.retain(|_, c| *c != Rat::ZERO);
    r
}

fn double_factorial_odd(a: usize) -> i128 {
    (0..a).map(|j| (2 * j + 1) as i128).product()
}

/// E over the uniform disk of h^a k^b, and E over the spectator of R^c.
fn disk_spectator_moment(a: u8, b: u8, c: u8) -> Rat {
    if a % 2 == 1 || b % 2 == 1 {
        return Rat::ZERO;
    }
    let (a, b, c) = ((a / 2) as usize, (b / 2) as usize, c as usize);
    // E[cos^2a sin^2b] = (2a-1)!!(2b-1)!!/(2a+2b)!!, E[rho^(2(a+b))] = 1/(a+b+1).
    let even_double_factorial = |n: usize| -> i128 { (1..=n).map(|j| 2 * j as i128).product() };
    let angular = Rat::new(
        double_factorial_odd(a) * double_factorial_odd(b),
        even_double_factorial(a + b),
    );
    let radial = Rat::new(1, (a + b + 1) as i128);
    // v0 = cos(theta), density (2/pi) sin^2(theta) on [0, pi]:
    // E[sin^(2c) theta] = 2 (2c+1)!! / (2c+2)!!.
    let spectator = Rat::new(
        2 * double_factorial_odd(c + 1),
        even_double_factorial(c + 1),
    );
    angular * radial * spectator
}

fn part_c(order: u8) {
    let one = cterm(Rat::ONE, [0, 0, 0, 0]);
    let beta = cterm(Rat::ONE, [1, 0, 0, 0]);
    let h = cterm(Rat::ONE, [0, 1, 0, 0]);
    let k = cterm(Rat::ONE, [0, 0, 1, 0]);
    let r2 = cterm(Rat::ONE, [0, 0, 0, 1]);
    let big = 2 * order + 4;
    let m = |a: &CPoly, b: &CPoly| cmul(a, b, big);
    let num = |n: i128, d: i128| cterm(Rat::new(n, d), [0, 0, 0, 0]);
    // L = 1 - h^2 - k^2, f = 1 - 2 R L.
    let l = cadd(&cadd(&one, &cscale(&m(&h, &h), -Rat::ONE)), &cscale(&m(&k, &k), -Rat::ONE));
    let rl = m(&r2, &l);
    let f = cadd(&one, &cscale(&rl, Rat::int(-2)));
    let brl = m(&beta, &rl);
    // sigma_B = 2h(1 - 2 beta R L); B sigma_B = -L(2 - 4 beta R L + 8 beta R h^2).
    let sigma_b = m(&cscale(&h, Rat::int(2)), &cadd(&one, &cscale(&brl, Rat::int(-2))));
    let b_sigma_b = cscale(
        &m(
            &l,
            &cadd(
                &cadd(&num(2, 1), &cscale(&brl, Rat::int(-4))),
                &cscale(&m(&m(&beta, &r2), &m(&h, &h)), Rat::int(8)),
            ),
        ),
        -Rat::ONE,
    );
    // sigma_C = 2k(2 beta R L - 1); C sigma_C = L(4 beta R L - 2 - 8 beta R k^2).
    let sigma_c = m(&cscale(&k, Rat::int(2)), &cadd(&cscale(&brl, Rat::int(2)), &num(-1, 1)));
    let c_sigma_c = m(
        &l,
        &cadd(
            &cadd(&cscale(&brl, Rat::int(4)), &num(-2, 1)),
            &cscale(&m(&m(&beta, &r2), &m(&k, &k)), Rat::int(-8)),
        ),
    );
    // e^(beta f) through beta^order.
    let mut weight = one.clone();
    let mut term = one.clone();
    for n in 1..=order {
        term = cscale(&cmul(&term, &m(&beta, &f), order), Rat::new(1, n as i128));
        weight = cadd(&weight, &term);
    }
    let integrate = |p: &CPoly| -> Vec<Rat> {
        let mut out = vec![Rat::ZERO; order as usize + 1];
        for (e, &c) in p {
            if e[0] <= order {
                out[e[0] as usize] = out[e[0] as usize] + c * disk_spectator_moment(e[1], e[2], e[3]);
            }
        }
        out
    };
    let rows = [
        ("D2", &sigma_b, &b_sigma_b, Rat::ONE),
        ("D4", &sigma_c, &c_sigma_c, Rat::int(2)),
    ];
    println!("C. One cell by disk moments, coefficients of beta^0..beta^{order}, unnormalized Haar.");
    for (name, sigma, y_sigma, factor) in rows {
        let square = integrate(&cmul(&weight, &cmul(sigma, sigma, order), order));
        let remainder = integrate(&cmul(&weight, y_sigma, order));
        let square: Vec<Rat> = square.iter().map(|&x| x * factor).collect();
        let remainder: Vec<Rat> = remainder.iter().map(|&x| x * factor).collect();
        for (a, b) in square.iter().zip(&remainder) {
            assert_eq!(*a + *b, Rat::ZERO);
        }
        println!("   1x1 {name} square {}  remainder {}", show(&square), show(&remainder));
    }
}

// ------------------------------------------------------------------
// Part D. Normalized one-face curvature on L x L tori with independent
// vertex frames: -sum_{m>=1} a_m^F m(m+2)/3 / sum_m a_m^F, F = L^2,
// a_m = c_m/(d_m c_0) = I_{m+1}(beta)/I_1(beta). Floating point.
// ------------------------------------------------------------------

fn bessel_i(n: usize, x: f64) -> f64 {
    let mut term = (x / 2.0).powi(n as i32) / (1..=n).map(|j| j as f64).product::<f64>();
    let mut sum = term;
    for k in 1..200 {
        term *= (x / 2.0) * (x / 2.0) / (k as f64 * (k + n) as f64);
        sum += term;
        if term < 1e-300 {
            break;
        }
    }
    sum
}

fn part_d() {
    println!("D. Normalized one-face curvature -D2W on L x L tori (independent vertex frames), double precision.");
    let max_m = 60;
    // Second method for a_m: the tensor-power character series in floating point.
    let mut worst: f64 = 0.0;
    for &beta in &[1.0f64, 2.0, 4.0] {
        let mut mult = vec![1.0f64];
        let mut c = vec![0.0f64; max_m + 1];
        let mut scale = 1.0f64;
        for n in 0..400 {
            for (m, &x) in mult.iter().enumerate() {
                if m <= max_m {
                    c[m] += scale * x;
                }
            }
            let mut next = vec![0.0f64; mult.len() + 1];
            for (m, &x) in mult.iter().enumerate() {
                next[m + 1] += x;
                if m > 0 {
                    next[m - 1] += x;
                }
            }
            mult = next;
            scale *= beta / (2.0 * (n + 1) as f64);
        }
        for m in 1..=6 {
            let series = c[m] / ((m + 1) as f64 * c[0]);
            let bessel = bessel_i(m + 1, beta) / bessel_i(1, beta);
            worst = worst.max((series / bessel - 1.0).abs());
        }
    }
    println!("   a_m: Bessel ratio vs character series, max relative difference {:.1e}", worst);
    for &beta in &[1.0f64, 2.0, 4.0] {
        let a: Vec<f64> = (0..=max_m)
            .map(|m| bessel_i(m + 1, beta) / bessel_i(1, beta))
            .collect();
        let mut line = format!("   beta={beta}: a_1={:.4}", a[1]);
        for l in [1usize, 2, 4, 8] {
            let faces = (l * l) as i32;
            let den: f64 = a.iter().map(|x| x.powi(faces)).sum();
            let num: f64 = (1..=max_m)
                .map(|m| a[m].powi(faces) * (m * (m + 2)) as f64 / 3.0)
                .sum();
            line += &format!("  L={l}: {:.3e}", num / den);
        }
        println!("{line}");
    }
}

fn main() {
    let order: usize = std::env::args()
        .nth(1)
        .map(|s| s.parse().expect("order"))
        .unwrap_or(4);
    part_a(order);
    part_b();
    part_c(4);
    part_d();
}
