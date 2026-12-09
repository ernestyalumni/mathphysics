//! YM-R73 checker: complex zeros of the short and doubled temporal-slab polynomials.
//!
//! From Rust/exact-transfer:
//!     cargo run --release --offline --example ym_r73_slab_zeros -- <mode>
//! Modes: control, second, curve, square, strips, torus, s3.
//!
//! Every mark of every slab is multiplied by one complex variable z. Both copies of a slab in the
//! doubled circle carry the same width, the same marks and the same z, so
//!     Z_s(z) = Tr prod_b T_b(z),   Z_d(z) = Tr (prod_b T_b(z))^2,   Z_s(0) = Z_d(0) = 1,
//! where T_b(z) is the gauge-reduced slab kernel (YM-R71). The radius of convergence of
//! log(Z_s^2 / Z_d) about z = 0 is the smallest modulus of a zero of the numerator or the
//! denominator of Z_s^2 / Z_d in lowest terms.
//!
//! All partition polynomials are exact (integer coefficients over a common denominator).
//! Numbers marked "~" come from a floating-point Aberth iteration and only locate roots.
//! Statements marked "certified" are exact Schur-Cohn counts of zeros in |z| < r at rational r
//! (a completed count also excludes zeros on |z| = r).
#[path = "support/ym_r73b_neutral.rs"]
mod neutral;

use std::env;
use std::f64::consts::PI;

use exact_transfer::exact::{gcd, ratio_to_f64, Q};
use num_bigint::BigInt;
use num_traits::{One, Signed, Zero};

type IP = Vec<BigInt>;
type QP = Vec<Q>;
type QPM = Vec<Vec<QP>>;
type IPM = Vec<Vec<IP>>;

fn bi(v: i64) -> BigInt {
    BigInt::from(v)
}

fn qr(n: i64, d: i64) -> Q {
    Q::new(bi(n), bi(d))
}

fn qs(x: &Q) -> String {
    if x.denom().is_one() {
        format!("{}", x.numer())
    } else {
        format!("{}/{}", x.numer(), x.denom())
    }
}

// ---------------------------------------------------------------- integer polynomials

fn trim(mut p: IP) -> IP {
    while p.len() > 1 && p.last().unwrap().is_zero() {
        p.pop();
    }
    if p.is_empty() {
        p.push(BigInt::zero());
    }
    p
}

fn deg(p: &IP) -> usize {
    p.len() - 1
}

fn is_zero_poly(p: &IP) -> bool {
    p.iter().all(|c| c.is_zero())
}

fn pmul(a: &IP, b: &IP) -> IP {
    let mut c = vec![BigInt::zero(); a.len() + b.len() - 1];
    for (i, x) in a.iter().enumerate() {
        if x.is_zero() {
            continue;
        }
        for (j, y) in b.iter().enumerate() {
            if !y.is_zero() {
                c[i + j] += x * y;
            }
        }
    }
    c
}

fn padd_into(acc: &mut IP, b: &IP) {
    if acc.len() < b.len() {
        acc.resize(b.len(), BigInt::zero());
    }
    for (i, y) in b.iter().enumerate() {
        acc[i] += y;
    }
}

fn content(p: &IP) -> BigInt {
    let mut g = BigInt::zero();
    for c in p {
        if !c.is_zero() {
            g = gcd(&g, c);
            if g.is_one() {
                break;
            }
        }
    }
    g
}

/// Divide by the content; the sign is left unchanged.
fn primitive(p: &IP) -> IP {
    let c = content(p);
    if c.is_zero() || c.is_one() {
        return trim(p.clone());
    }
    trim(p.iter().map(|x| x / &c).collect())
}

/// Remainder of a modulo b up to a nonzero integer factor, kept primitive.
fn prem(a: &IP, b: &IP) -> IP {
    let mut r = trim(a.clone());
    let db = deg(b);
    let lb = b[db].clone();
    while !is_zero_poly(&r) && deg(&r) >= db {
        let dr = deg(&r);
        let lr = r[dr].clone();
        for x in r.iter_mut() {
            *x *= &lb;
        }
        for (j, y) in b.iter().enumerate() {
            r[j + dr - db] -= &lr * y;
        }
        assert!(r[dr].is_zero());
        r.pop();
        r = primitive(&trim(r));
    }
    r
}

fn poly_gcd(a: &IP, b: &IP) -> IP {
    let (mut x, mut y) = (primitive(a), primitive(b));
    if deg(&x) < deg(&y) {
        std::mem::swap(&mut x, &mut y);
    }
    while !is_zero_poly(&y) {
        let r = prem(&x, &y);
        x = y;
        y = r;
    }
    let mut g = primitive(&x);
    if g.last().unwrap().is_negative() {
        g = g.iter().map(|c| -c).collect();
    }
    g
}

const PRIME: u64 = (1u64 << 61) - 1;

fn mod_p(x: &BigInt) -> u64 {
    let p = BigInt::from(PRIME);
    let r = ((x % &p) + &p) % &p;
    r.to_string().parse::<u64>().unwrap()
}

fn mulmod(a: u64, b: u64) -> u64 {
    ((a as u128 * b as u128) % PRIME as u128) as u64
}

fn powmod(mut a: u64, mut e: u64) -> u64 {
    let mut r = 1u64;
    while e > 0 {
        if e & 1 == 1 {
            r = mulmod(r, a);
        }
        a = mulmod(a, a);
        e >>= 1;
    }
    r
}

/// Degree of gcd(a mod p, b mod p) over F_p, p = 2^61 - 1, or None if p divides lc(a).
/// If it is 0, gcd(a, b) over Q is constant: a common factor h in Z[z] (Gauss) has lc(h) | lc(a),
/// so h mod p keeps its degree and divides both reductions.
fn gcd_degree_mod_p(a: &IP, b: &IP) -> Option<usize> {
    let red = |p: &IP| -> Vec<u64> {
        let mut v: Vec<u64> = p.iter().map(mod_p).collect();
        while v.len() > 1 && *v.last().unwrap() == 0 {
            v.pop();
        }
        v
    };
    let (mut x, mut y) = (red(a), red(b));
    if x.len() != a.len() {
        return None;
    }
    if x.len() < y.len() {
        std::mem::swap(&mut x, &mut y);
    }
    let is_zero = |v: &Vec<u64>| v.len() == 1 && v[0] == 0;
    while !is_zero(&y) {
        // x <- x mod y
        let inv = powmod(*y.last().unwrap(), PRIME - 2);
        while x.len() >= y.len() && !is_zero(&x) {
            let shift = x.len() - y.len();
            let coef = mulmod(*x.last().unwrap(), inv);
            for (j, c) in y.iter().enumerate() {
                let t = mulmod(coef, *c);
                x[j + shift] = (x[j + shift] + PRIME - t) % PRIME;
            }
            debug_assert_eq!(*x.last().unwrap(), 0);
            x.pop();
            while x.len() > 1 && *x.last().unwrap() == 0 {
                x.pop();
            }
            if x.is_empty() {
                x.push(0);
            }
        }
        std::mem::swap(&mut x, &mut y);
    }
    Some(x.len() - 1)
}

/// Exact quotient a / b over the rationals, returned as a primitive integer polynomial.
fn pdiv_exact(a: &IP, b: &IP) -> IP {
    let db = deg(b);
    let mut r: Vec<Q> = a.iter().map(|c| Q::from_integer(c.clone())).collect();
    let lb = Q::from_integer(b[db].clone());
    let da = deg(a);
    let mut quotient = vec![Q::zero(); da - db + 1];
    for k in (0..=da - db).rev() {
        let coef = &r[k + db] / &lb;
        for (j, y) in b.iter().enumerate() {
            r[k + j] -= &coef * Q::from_integer(y.clone());
        }
        quotient[k] = coef;
    }
    assert!(r.iter().all(|c| c.is_zero()), "inexact polynomial division");
    let mut den = BigInt::one();
    for c in &quotient {
        den = &den / gcd(&den, c.denom()) * c.denom();
    }
    primitive(&quotient.iter().map(|c| c.numer() * (&den / c.denom())).collect())
}

fn peval_q(p: &IP, z: &Q) -> Q {
    let mut acc = Q::zero();
    for c in p.iter().rev() {
        acc = acc * z + Q::from_integer(c.clone());
    }
    acc
}

// ---------------------------------------------------------------- Schur-Cohn counts

/// Number of zeros of p in |z| < rn/rd, or None if the Schur-Cohn recursion breaks down
/// (which happens in particular when p has a zero on |z| = rn/rd). Requires p(0) != 0.
fn count_in_disk(p: &IP, rn: &BigInt, rd: &BigInt) -> Option<usize> {
    let p = trim(p.clone());
    assert!(!p[0].is_zero());
    let n = deg(&p);
    let mut pow_n = vec![BigInt::one(); n + 1];
    let mut pow_d = vec![BigInt::one(); n + 1];
    for k in 1..=n {
        pow_n[k] = &pow_n[k - 1] * rn;
        pow_d[k] = &pow_d[k - 1] * rd;
    }
    let mut q: IP = (0..=n).map(|k| &p[k] * &pow_n[k] * &pow_d[n - k]).collect();
    q = primitive(&q);
    let mut offset: i64 = 0;
    let mut sign: i64 = 1;
    let mut hint = BigInt::one();
    loop {
        let n = deg(&q);
        if n == 0 {
            assert!(offset >= 0);
            return Some(offset as usize);
        }
        let a0 = q[0].clone();
        let an = q[n].clone();
        let d = &a0 * &a0 - &an * &an;
        if d.is_zero() {
            return None;
        }
        let mut t: IP = trim((0..n).map(|k| &a0 * &q[k] - &an * &q[n - k]).collect());
        // Speed only: the content of t usually contains the previous constant term; divide out
        // its common part first so that the remaining content computation is cheap.
        let g0 = gcd(&t[0], &hint);
        if !g0.is_one() && !g0.is_zero() && t.iter().all(|x| (x % &g0).is_zero()) {
            t = t.iter().map(|x| x / &g0).collect();
        }
        let t = primitive(&t);
        hint = a0.abs();
        if d.is_negative() {
            offset += sign * n as i64;
            sign = -sign;
        }
        q = t;
    }
}

fn rational_radius(x: f64, bits: u32) -> (BigInt, BigInt) {
    let den = BigInt::one() << bits;
    let num = (x * 2f64.powi(bits as i32)).round() as i64;
    (bi(num.max(1)), den)
}

/// Certified annulus for the smallest root modulus, starting from the floating estimate rho.
fn certify_nearest(p: &IP, rho: f64) -> Option<(f64, f64, usize)> {
    for eps in [1e-6, 1e-4, 1e-3, 1e-2] {
        let (ln, ld) = rational_radius(rho * (1.0 - eps), 24);
        let (hn, hd) = rational_radius(rho * (1.0 + eps), 24);
        if let (Some(0), Some(c)) = (count_in_disk(p, &ln, &ld), count_in_disk(p, &hn, &hd)) {
            if c >= 1 {
                return Some((ratio_to_f64(&ln, &ld), ratio_to_f64(&hn, &hd), c));
            }
        }
    }
    None
}

/// Count in |z| < r; on a breakdown (for example zeros on |z| = r) report the counts at
/// r -+ 2^-20 instead, as "lo..hi" (zeros with |z| < r - 2^-20, and with |z| < r + 2^-20).
fn count_str(p: &IP, r: i64) -> String {
    match count_in_disk(p, &bi(r), &bi(1)) {
        Some(c) => format!("{}", c),
        None => {
            let d = BigInt::one() << 20u32;
            let lo = count_in_disk(p, &(bi(r) * &d - 1), &d);
            let hi = count_in_disk(p, &(bi(r) * &d + 1), &d);
            let f = |c: Option<usize>| c.map(|x| x.to_string()).unwrap_or("?".to_string());
            format!("{}..{} (zeros near |z|={})", f(lo), f(hi), r)
        }
    }
}

/// Count in |z| < r, falling back to |z| < r - 2^-20 on a breakdown.
fn count_below(p: &IP, r: i64) -> Option<usize> {
    count_in_disk(p, &bi(r), &bi(1)).or_else(|| {
        let d = BigInt::one() << 20u32;
        count_in_disk(p, &(bi(r) * &d - 1), &d)
    })
}

// ---------------------------------------------------------------- floating roots (guide only)

#[derive(Clone, Copy, Debug)]
struct C {
    re: f64,
    im: f64,
}

impl C {
    fn new(re: f64, im: f64) -> C {
        C { re, im }
    }
    fn add(self, o: C) -> C {
        C::new(self.re + o.re, self.im + o.im)
    }
    fn sub(self, o: C) -> C {
        C::new(self.re - o.re, self.im - o.im)
    }
    fn mul(self, o: C) -> C {
        C::new(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)
    }
    fn div(self, o: C) -> C {
        // Smith's algorithm: avoids underflow and overflow of |o|^2
        if o.re.abs() >= o.im.abs() {
            let r = o.im / o.re;
            let d = o.re + o.im * r;
            C::new((self.re + self.im * r) / d, (self.im - self.re * r) / d)
        } else {
            let r = o.re / o.im;
            let d = o.re * r + o.im;
            C::new((self.re * r + self.im) / d, (self.im * r - self.re) / d)
        }
    }
    fn scale(self, s: f64) -> C {
        C::new(self.re * s, self.im * s)
    }
    fn abs(self) -> f64 {
        self.re.hypot(self.im)
    }
}

/// Newton ratio p(z)/p'(z), evaluated through the reversed polynomial when |z| > 1.
fn newton_ratio(c: &[f64], z: C) -> C {
    let n = c.len() - 1;
    if z.abs() <= 1.0 {
        let mut p = C::new(c[n], 0.0);
        let mut dp = C::new(0.0, 0.0);
        for k in (0..n).rev() {
            dp = dp.mul(z).add(p);
            p = p.mul(z).add(C::new(c[k], 0.0));
        }
        p.div(dp)
    } else {
        let y = C::new(1.0, 0.0).div(z);
        let mut p = C::new(c[0], 0.0);
        let mut dp = C::new(0.0, 0.0);
        for k in 1..=n {
            dp = dp.mul(y).add(p);
            p = p.mul(y).add(C::new(c[k], 0.0));
        }
        // p(z) = z^n P(y), p'(z) = z^(n-1) (n P - y P')
        z.mul(p).div(p.scale(n as f64).sub(y.mul(dp)))
    }
}

fn aberth(p: &IP) -> Vec<C> {
    if deg(p) == 0 {
        return vec![];
    }
    let c: Vec<f64> = p.iter().map(|x| ratio_to_f64(x, &p[0])).collect();
    aberth_f(&c)
}

fn fmt_c(z: C) -> String {
    format!("{:+.6}{:+.6}i", z.re, z.im)
}

// ---------------------------------------------------------------- polynomial matrices

fn to_int_matrix(m: &QPM) -> (IPM, BigInt) {
    let mut den = BigInt::one();
    for row in m {
        for p in row {
            for c in p {
                den = &den / gcd(&den, c.denom()) * c.denom();
            }
        }
    }
    let im = m
        .iter()
        .map(|row| {
            row.iter()
                .map(|p| trim(p.iter().map(|c| c.numer() * (&den / c.denom())).collect()))
                .collect()
        })
        .collect();
    (im, den)
}

fn mat_mul(a: &IPM, b: &IPM) -> IPM {
    let n = a.len();
    let mut out = vec![vec![vec![BigInt::zero()]; n]; n];
    for i in 0..n {
        for k in 0..n {
            if is_zero_poly(&a[i][k]) {
                continue;
            }
            for j in 0..n {
                if is_zero_poly(&b[k][j]) {
                    continue;
                }
                let prod = pmul(&a[i][k], &b[k][j]);
                padd_into(&mut out[i][j], &prod);
            }
        }
    }
    out.into_iter().map(|row| row.into_iter().map(trim).collect()).collect()
}

struct Circle {
    zs: IP,     // Z_s * den
    zd: IP,     // Z_d * den^2
    den: BigInt,
}

fn circle(slabs: &[(IPM, BigInt)]) -> Circle {
    let mut m = slabs[0].0.clone();
    let mut den = slabs[0].1.clone();
    for (mat, d) in &slabs[1..] {
        m = mat_mul(&m, mat);
        den *= d;
    }
    let n = m.len();
    let mut zs = vec![BigInt::zero()];
    let mut zd = vec![BigInt::zero()];
    for i in 0..n {
        padd_into(&mut zs, &m[i][i]);
        for j in 0..n {
            padd_into(&mut zd, &pmul(&m[i][j], &m[j][i]));
        }
    }
    let (zs, zd) = (trim(zs), trim(zd));
    assert_eq!(zs[0], den, "Z_s(0) must be one");
    assert_eq!(zd[0], &den * &den, "Z_d(0) must be one");
    Circle { zs, zd, den }
}

fn log_series(p: &[Q], order: usize) -> Vec<Q> {
    assert!(p[0].is_one());
    let get = |k: usize| if k < p.len() { p[k].clone() } else { Q::zero() };
    let mut out = vec![Q::zero(); order + 1];
    for n in 1..=order {
        let mut acc = get(n) * Q::from_integer(bi(n as i64));
        for j in 1..n {
            acc -= Q::from_integer(bi(j as i64)) * &out[j] * get(n - j);
        }
        out[n] = acc / Q::from_integer(bi(n as i64));
    }
    out
}

fn defect_series(c: &Circle, order: usize) -> Vec<Q> {
    let d2 = &c.den * &c.den;
    let s: Vec<Q> = c.zs.iter().map(|x| Q::new(x.clone(), c.den.clone())).collect();
    let d: Vec<Q> = c.zd.iter().map(|x| Q::new(x.clone(), d2.clone())).collect();
    let (ls, ld) = (log_series(&s, order), log_series(&d, order));
    ls.iter().zip(ld.iter()).map(|(a, b)| a * Q::from_integer(bi(2)) - b).collect()
}

struct RootReport {
    all: Vec<C>,
    nearest: Vec<C>,
    rho: f64,
    cert: Option<(f64, f64, usize)>,
}

fn nearest_roots(p: &IP, certify: bool) -> RootReport {
    let roots = aberth(p);
    if roots.is_empty() {
        return RootReport { all: vec![], nearest: vec![], rho: f64::INFINITY, cert: None };
    }
    let rho = roots[0].abs();
    let nearest: Vec<C> = roots.iter().cloned().filter(|z| z.abs() < rho * (1.0 + 1e-6)).collect();
    let cert = if certify { certify_nearest(p, rho) } else { None };
    RootReport { all: roots, nearest, rho, cert }
}

fn describe(name: &str, p: &IP, r: &RootReport) -> String {
    let locs: Vec<String> = r.nearest.iter().take(2).map(|z| fmt_c(*z)).collect();
    let cert = match r.cert {
        Some((lo, hi, c)) => format!("certified {} zero(s) in {:.9} <= |z| < {:.9}", c, lo, hi),
        None => "not certified".to_string(),
    };
    let (c1, c2) = (count_str(p, 1), count_str(p, 2));
    // Guard: the floating roots must reproduce the exact counts, else the location is unreliable.
    let f1 = r.all.iter().filter(|z| z.abs() < 1.0).count().to_string();
    let f2 = r.all.iter().filter(|z| z.abs() < 2.0).count().to_string();
    let guard = if r.all.len() == deg(p) && f1 == c1 && f2 == c2 {
        String::new()
    } else {
        format!(" [floating roots disagree: {} of {} finite, {} and {} inside]", r.all.len(), deg(p), f1, f2)
    };
    format!(
        "    {:<9} deg {:>4}  nearest ~{} |z|~{:.7}  {}; zeros in |z|<1: {}, in |z|<2: {} (certified){}",
        name,
        deg(p),
        locs.join(", "),
        r.rho,
        cert,
        c1,
        c2,
        guard
    )
}

/// Full analysis of one short circle and its exact double.
fn analyze(label: &str, slabs: &[(IPM, BigInt)], m: usize, certify: bool) -> f64 {
    let clock = std::time::Instant::now();
    let c = circle(slabs);
    let defect = defect_series(&c, m + 1);
    assert!(defect[..m].iter().all(|x| x.is_zero()), "defect below degree m");
    let ps = primitive(&c.zs);
    let pd = primitive(&c.zd);
    // gcd over Q: decided by the modular test when it gives degree 0, else by the integer PRS
    let g = match gcd_degree_mod_p(&ps, &pd) {
        Some(0) => vec![BigInt::one()],
        _ => poly_gcd(&ps, &pd),
    };
    let (num, den, gdeg) = if deg(&g) == 0 {
        (ps.clone(), pd.clone(), 0)
    } else {
        let s2 = pmul(&ps, &ps);
        let big_g = poly_gcd(&s2, &pd);
        (pdiv_exact(&s2, &big_g), pdiv_exact(&pd, &big_g), deg(&big_g))
    };
    eprintln!("{}: circle and gcd {:.1} s", label, clock.elapsed().as_secs_f64());
    let rs = nearest_roots(&ps, certify);
    eprintln!("{}: Z_short roots {:.1} s", label, clock.elapsed().as_secs_f64());
    let rd = nearest_roots(&pd, certify);
    let (rn, rden) = if gdeg == 0 {
        (None, None)
    } else {
        (Some(nearest_roots(&num, certify)), Some(nearest_roots(&den, certify)))
    };
    let zs1 = peval_q(&c.zs, &Q::one()) / Q::from_integer(c.den.clone());
    let zd1 = peval_q(&c.zd, &Q::one()) / Q::from_integer(&c.den * &c.den);
    assert!(zs1.is_positive() && zd1.is_positive());
    let kappa = exact_transfer::exact::ln(&(&zs1 * &zs1 / &zd1));
    println!(
        "{} | m={} | deg Zs={} Zd={} | deg gcd(Zs,Zd)={} | defect zero below degree {}; [z^{}] = {}",
        label,
        m,
        deg(&ps),
        deg(&pd),
        deg(&g),
        m,
        m,
        qs(&defect[m])
    );
    println!("{}", describe("Z_short", &ps, &rs));
    println!("{}", describe("Z_double", &pd, &rd));
    let radius = match (&rn, &rden) {
        (Some(a), Some(b)) => {
            println!("{}", describe("red.num", &num, a));
            println!("{}", describe("red.den", &den, b));
            a.rho.min(b.rho)
        }
        _ => rs.rho.min(rd.rho),
    };
    let which = if gdeg > 0 {
        "reduced ratio"
    } else if rs.rho <= rd.rho {
        "zero of Z_short"
    } else {
        "zero of Z_double"
    };
    println!(
        "    radius of log(Zs^2/Zd) about 0: ~{:.7} (nearest singularity: {}); kappa at z=1: {:.6e}",
        radius, which, kappa
    );
    radius
}

// ---------------------------------------------------------------- Z2 spatial graphs

struct Z2Graph {
    name: String,
    links: usize,
    flips: Vec<usize>,      // gauge generator masks, one per vertex
    plaquettes: Vec<usize>, // link masks
}

fn strip(k: usize) -> Z2Graph {
    // vertices (r, c), r in {0,1}, c in 0..=k; horizontal links h(r,c) = r*k + c; vertical v(c) = 2k + c
    let h = |r: usize, c: usize| r * k + c;
    let v = |c: usize| 2 * k + c;
    let mut flips = vec![];
    for r in 0..2 {
        for c in 0..=k {
            let mut mask = 1usize << v(c);
            if c > 0 {
                mask |= 1 << h(r, c - 1);
            }
            if c < k {
                mask |= 1 << h(r, c);
            }
            flips.push(mask);
        }
    }
    let plaquettes = (0..k).map(|c| (1 << h(0, c)) | (1 << h(1, c)) | (1 << v(c)) | (1 << v(c + 1))).collect();
    Z2Graph { name: format!("Z2 1x{} strip", k), links: 3 * k + 1, flips, plaquettes }
}

fn torus(l: usize) -> Z2Graph {
    let x = |i: usize, j: usize| 2 * ((i % l) * l + (j % l));
    let y = |i: usize, j: usize| 2 * ((i % l) * l + (j % l)) + 1;
    let mut flips = vec![];
    let mut plaquettes = vec![];
    for i in 0..l {
        for j in 0..l {
            flips.push((1 << x(i, j)) ^ (1 << x(i + l - 1, j)) ^ (1 << y(i, j)) ^ (1 << y(i, j + l - 1)));
            plaquettes.push((1 << x(i, j)) | (1 << y(i + 1, j)) | (1 << x(i, j + 1)) | (1 << y(i, j)));
        }
    }
    Z2Graph { name: format!("Z2 {}x{} periodic torus", l, l), links: 2 * l * l, flips, plaquettes }
}

fn gauge_classes(g: &Z2Graph) -> (Vec<Vec<usize>>, Vec<usize>) {
    let s = 1usize << g.links;
    let mut class_of = vec![usize::MAX; s];
    let mut classes = vec![];
    for start in 0..s {
        if class_of[start] != usize::MAX {
            continue;
        }
        let id = classes.len();
        let mut members = vec![start];
        class_of[start] = id;
        let mut i = 0;
        while i < members.len() {
            let x = members[i];
            for f in &g.flips {
                let y = x ^ f;
                if class_of[y] == usize::MAX {
                    class_of[y] = id;
                    members.push(y);
                }
            }
            i += 1;
        }
        members.sort();
        classes.push(members);
    }
    (classes, class_of)
}

fn sign(bits: usize) -> i64 {
    if bits.count_ones() % 2 == 0 {
        1
    } else {
        -1
    }
}

/// Reduced slab kernel T_n(z) on gauge classes: entry [c][c'] = 2^-L sum_{y in c'} of the
/// electric polynomial prod_e (1 + z u^n s_e) times the bridge-conditional magnetic polynomial
/// E[prod_p (1 + z f_p) | x, y], x the representative of c.
fn z2_slab(g: &Z2Graph, classes: &[Vec<usize>], class_of: &[usize], u: &Q, v: &Q, n: usize) -> QPM {
    let l = g.links;
    let s = 1usize << l;
    let np = g.plaquettes.len();
    let (ua, ub) = (u.numer().clone(), u.denom().clone());
    let (va, vb) = (v.numer().clone(), v.denom().clone());
    let k0 = &ub + &ua;
    let k1 = &ub - &ua;
    let un = u.pow(n as i32);
    // electric polynomial by number of disagreeing links
    let elec: Vec<QP> = (0..=l)
        .map(|dis| {
            let mut p: QP = vec![Q::one()];
            for e in 0..l {
                let f = if e < dis { -un.clone() } else { un.clone() };
                let mut q = vec![Q::zero(); p.len() + 1];
                for (i, c) in p.iter().enumerate() {
                    q[i] += c;
                    q[i + 1] += c * &f;
                }
                p = q;
            }
            p
        })
        .collect();
    let nc = classes.len();
    let mut out: QPM = vec![vec![vec![Q::zero(); l + np + 1]; nc]; nc];
    let haar = Q::new(BigInt::one(), BigInt::from(s as u64));
    for (ci, cls) in classes.iter().enumerate() {
        let x = cls[0];
        // r_T(y) = [e_x (D_T K)^n](y) with integer scaling
        let mut rows: Vec<Vec<BigInt>> = Vec::with_capacity(1 << np);
        for t in 0..(1usize << np) {
            let dvals: Vec<BigInt> = (0..s)
                .map(|st| {
                    let mut d = BigInt::one();
                    for p in 0..np {
                        if t >> p & 1 == 1 {
                            d *= &vb + &va * bi(sign(st & g.plaquettes[p]));
                        }
                    }
                    d
                })
                .collect();
            let mut w = vec![BigInt::zero(); s];
            w[x] = BigInt::one();
            for _ in 0..n {
                for st in 0..s {
                    if !w[st].is_zero() {
                        w[st] *= &dvals[st];
                    }
                }
                for e in 0..l {
                    let bit = 1usize << e;
                    for st in 0..s {
                        if st & bit == 0 {
                            let a = w[st].clone();
                            let b = w[st | bit].clone();
                            w[st] = &k0 * &a + &k1 * &b;
                            w[st | bit] = &k1 * &a + &k0 * &b;
                        }
                    }
                }
            }
            rows.push(w);
        }
        for y in 0..s {
            // G_T = r_T / (vb^{|T| n} r_empty)
            let base = &rows[0][y];
            let gt: Vec<Q> = (0..(1usize << np))
                .map(|t| {
                    let scale = vb.pow((t.count_ones() as usize * n) as u32);
                    Q::new(rows[t][y].clone(), base * scale)
                })
                .collect();
            // magnetic polynomial: sum_T z^{|T|} sum_{T' subset T} (-1)^{|T|-|T'|} G_{T'}
            let mut mag: QP = vec![Q::zero(); np + 1];
            for t in 0..(1usize << np) {
                let mut moment = Q::zero();
                let mut sub = t;
                loop {
                    let term = &gt[sub];
                    if (t.count_ones() - sub.count_ones()) % 2 == 0 {
                        moment += term;
                    } else {
                        moment -= term;
                    }
                    if sub == 0 {
                        break;
                    }
                    sub = (sub - 1) & t;
                }
                mag[t.count_ones() as usize] += moment;
            }
            let dis = ((x ^ y).count_ones()) as usize;
            let e = &elec[dis];
            let target = &mut out[ci][class_of[y]];
            for (i, a) in e.iter().enumerate() {
                for (j, b) in mag.iter().enumerate() {
                    target[i + j] += a * b * &haar;
                }
            }
        }
    }
    out
}

fn z2_slabs(g: &Z2Graph, u: &Q, v: &Q, widths: &[usize]) -> Vec<(IPM, BigInt)> {
    let (classes, class_of) = gauge_classes(g);
    let mut cache: std::collections::BTreeMap<usize, (IPM, BigInt)> = Default::default();
    widths
        .iter()
        .map(|&w| {
            cache
                .entry(w)
                .or_insert_with(|| to_int_matrix(&z2_slab(g, &classes, &class_of, u, v, w)))
                .clone()
        })
        .collect()
}

// ---------------------------------------------------------------- S3 on the one-plaquette torus

fn s3_tables() -> (Vec<[usize; 3]>, Vec<Vec<usize>>) {
    let group: Vec<[usize; 3]> =
        vec![[0, 1, 2], [0, 2, 1], [1, 0, 2], [1, 2, 0], [2, 0, 1], [2, 1, 0]];
    let idx = |p: [usize; 3]| group.iter().position(|q| *q == p).unwrap();
    let mul: Vec<Vec<usize>> = (0..6)
        .map(|g| (0..6).map(|h| idx([group[g][group[h][0]], group[g][group[h][1]], group[g][group[h][2]]])).collect())
        .collect();
    (group, mul)
}

/// The S3 model of YM-R71 (two spatial holonomies a, b; one plaquette with holonomy aba^-1b^-1;
/// single-link step: keep with probability 1/2, else redraw Haar), with commutator weight
/// 1 + v [ab != ba] at every slice. v = 1 is the YM-R71 control.
fn s3_slab(v: &Q, w: usize) -> QPM {
    let (_, mul) = s3_tables();
    let inv: Vec<usize> = (0..6).map(|g| (0..6).find(|&h| mul[g][h] == 0).unwrap()).collect();
    let states: Vec<(usize, usize)> = (0..36).map(|i| (i / 6, i % 6)).collect();
    let mut orbit_of = vec![usize::MAX; 36];
    let mut orbits: Vec<Vec<usize>> = vec![];
    for i in 0..36 {
        if orbit_of[i] != usize::MAX {
            continue;
        }
        let (a, b) = states[i];
        let mut members: Vec<usize> =
            (0..6).map(|h| 6 * mul[mul[h][a]][inv[h]] + mul[mul[h][b]][inv[h]]).collect();
        members.sort();
        members.dedup();
        for &mbr in &members {
            orbit_of[mbr] = orbits.len();
        }
        orbits.push(members);
    }
    assert_eq!(orbits.len(), 11);
    let (va, vb) = (v.numer().clone(), v.denom().clone());
    let nc: Vec<bool> = states.iter().map(|&(a, b)| mul[a][b] != mul[b][a]).collect();
    let base: Vec<Vec<BigInt>> = (0..36)
        .map(|x| {
            (0..36)
                .map(|y| {
                    let (a, b) = states[x];
                    let (c, d) = states[y];
                    bi(if a == c { 7 } else { 1 }) * bi(if b == d { 7 } else { 1 })
                })
                .collect()
        })
        .collect();
    let dmul: Vec<BigInt> = (0..36).map(|x| if nc[x] { &vb + &va } else { vb.clone() }).collect();
    let mut free = (0..36).map(|i| (0..36).map(|j| bi((i == j) as i64)).collect::<Vec<_>>()).collect::<Vec<_>>();
    let mut full = free.clone();
    let mm = |a: &Vec<Vec<BigInt>>, b: &Vec<Vec<BigInt>>| -> Vec<Vec<BigInt>> {
        (0..36)
            .map(|i| (0..36).map(|j| (0..36).map(|k| &a[i][k] * &b[k][j]).sum()).collect())
            .collect()
    };
    let dressed: Vec<Vec<BigInt>> = (0..36).map(|i| base[i].iter().map(|c| c * &dmul[i]).collect()).collect();
    for _ in 0..w {
        free = mm(&free, &base);
        full = mm(&full, &dressed);
    }
    let two_w = bi(2).pow(w as u32);
    let mut out: QPM = vec![vec![vec![Q::zero(); 4]; 11]; 11];
    for (i, orb) in orbits.iter().enumerate() {
        let x = orb[0];
        for y in 0..36 {
            let (a, b) = states[x];
            let (c, d) = states[y];
            let d1 = Q::new(bi(if a == c { 5 } else { -1 }), two_w.clone());
            let d2 = Q::new(bi(if b == d { 5 } else { -1 }), two_w.clone());
            let bundle = Q::new(full[x][y].clone(), &free[x][y] * vb.pow(w as u32)) - Q::one();
            let marks = [d1, d2, bundle];
            let mut p: QP = vec![Q::one()];
            for f in &marks {
                let mut q = vec![Q::zero(); p.len() + 1];
                for (k, c) in p.iter().enumerate() {
                    q[k] += c;
                    q[k + 1] += c * f;
                }
                p = q;
            }
            let target = &mut out[i][orbit_of[y]];
            for k in 0..4 {
                target[k] += &p[k] / Q::from_integer(bi(36));
            }
        }
    }
    out
}

fn s3_slabs(v: &Q, widths: &[usize]) -> Vec<(IPM, BigInt)> {
    widths.iter().map(|&w| to_int_matrix(&s3_slab(v, w))).collect()
}

// ---------------------------------------------------------------- modes

/// Second representation for S3: unreduced 36-state kernels, bridges enumerated path by path,
/// the vertex gauge (simultaneous conjugation) summed explicitly; compared with the orbit-reduced
/// polynomials at 10m+1 rational points. Also brackets the real zero of Z_short by a sign change.
fn second_s3() {
    println!("== Second transfer representation for S3 (unreduced 36-state paths, explicit conjugation sum)");
    let v = Q::one();
    let ws = [2usize, 3, 2, 3, 2];
    let m = ws.len();
    let (_, mul) = s3_tables();
    let inv: Vec<usize> = (0..6).map(|g| (0..6).find(|&h| mul[g][h] == 0).unwrap()).collect();
    let states: Vec<(usize, usize)> = (0..36).map(|i| (i / 6, i % 6)).collect();
    let conj = |h: usize, s: usize| -> usize {
        let (a, b) = states[s];
        6 * mul[mul[h][a]][inv[h]] + mul[mul[h][b]][inv[h]]
    };
    // single-link step law relative to counting measure: 7/12 stay, 1/12 each other element
    let step = |a: usize, b: usize| -> Q {
        let (x1, x2) = states[a];
        let (y1, y2) = states[b];
        let f = |s: bool| if s { qr(7, 12) } else { qr(1, 12) };
        f(x1 == y1) * f(x2 == y2)
    };
    let weight = |s: usize| -> Q {
        let (a, b) = states[s];
        if mul[a][b] != mul[b][a] {
            Q::one() + &v
        } else {
            Q::one()
        }
    };
    let steps: Vec<Vec<Q>> = (0..36).map(|a| (0..36).map(|b| step(a, b)).collect()).collect();
    let mut gbar_by_width = std::collections::BTreeMap::new();
    for &n in ws.iter() {
        if gbar_by_width.contains_key(&n) {
            continue;
        }
        let mut gbar = vec![vec![Q::zero(); 36]; 36];
        for x in 0..36 {
            for y in 0..36 {
                let mut mass = Q::zero();
                let mut weighted = Q::zero();
                for code in 0..36usize.pow((n - 1) as u32) {
                    let mut path = vec![x];
                    let mut c = code;
                    for _ in 0..n - 1 {
                        path.push(c % 36);
                        c /= 36;
                    }
                    path.push(y);
                    let mut wgt = Q::one();
                    let mut mag = Q::one();
                    for s in 0..n {
                        wgt *= &steps[path[s]][path[s + 1]];
                        mag *= weight(path[s]);
                    }
                    weighted += &wgt * &mag;
                    mass += wgt;
                }
                // bridge mass = p_n(x^-1 y) / 36 per link pair, p_n = 1 + (6 delta - 1) / 2^n per link
                let (a, b) = states[x];
                let (c, d) = states[y];
                let pn = |same: bool| Q::one() + Q::new(bi(if same { 5 } else { -1 }), bi(2).pow(n as u32));
                assert_eq!(mass, pn(a == c) * pn(b == d) / Q::from_integer(bi(36)), "bridge mass");
                gbar[x][y] = weighted / mass;
            }
        }
        gbar_by_width.insert(n, gbar);
    }
    let kernel = |n: usize, z: &Q| -> Vec<Vec<Q>> {
        let gbar = &gbar_by_width[&n];
        (0..36)
            .map(|x| {
                (0..36)
                    .map(|xp| {
                        let mut acc = Q::zero();
                        for h in 0..6 {
                            let y = conj(h, xp);
                            let (a, b) = states[x];
                            let (c, d) = states[y];
                            let e = |same: bool| Q::new(bi(if same { 5 } else { -1 }), bi(2).pow(n as u32));
                            acc += (Q::one() + z * e(a == c))
                                * (Q::one() + z * e(b == d))
                                * (Q::one() + z * (&gbar[x][y] - Q::one()));
                        }
                        acc / Q::from_integer(bi(6))
                    })
                    .collect()
            })
            .collect()
    };
    let qmm = |a: &Vec<Vec<Q>>, b: &Vec<Vec<Q>>| -> Vec<Vec<Q>> {
        (0..36)
            .map(|i| (0..36).map(|j| (0..36).map(|k| &a[i][k] * &b[k][j]).sum()).collect())
            .collect()
    };
    let reduced = circle(&s3_slabs(&v, &ws));
    let haar = Q::from_integer(bi(36));
    let points = 6 * m + 1;
    for j in 0..points {
        let z = Q::new(bi(j as i64 - 3 * m as i64), bi(4));
        let mut prod = kernel(ws[0], &z);
        for &n in &ws[1..] {
            prod = qmm(&prod, &kernel(n, &z));
        }
        let zs: Q = (0..36).map(|i| prod[i][i].clone()).sum::<Q>() / haar.pow(m as i32);
        let sq = qmm(&prod, &prod);
        let zd: Q = (0..36).map(|i| sq[i][i].clone()).sum::<Q>() / haar.pow(2 * m as i32);
        let rs = peval_q(&reduced.zs, &z) / Q::from_integer(reduced.den.clone());
        let rd = peval_q(&reduced.zd, &z) / Q::from_integer(&reduced.den * &reduced.den);
        assert_eq!(zs, rs, "Z_short differs at z = {}", qs(&z));
        assert_eq!(zd, rd, "Z_double differs at z = {}", qs(&z));
    }
    println!(
        "S3 v=1 widths (2,3,2,3,2): unreduced and reduced Z_short (deg {}) and Z_double (deg {}) agree at {} points z = k/4, -15 <= k <= 15: identical polynomials",
        deg(&reduced.zs),
        deg(&reduced.zd),
        points
    );
    let a = qr(-3945627, 10000000);
    let b = qr(-3945635, 10000000);
    let (fa, fb) = (peval_q(&reduced.zs, &a), peval_q(&reduced.zs, &b));
    println!(
        "sign change of Z_short on [{}, {}]: signs {} and {} (exact evaluation): a real zero lies in this interval",
        qs(&b),
        qs(&a),
        if fa.is_positive() { "+" } else { "-" },
        if fb.is_positive() { "+" } else { "-" }
    );
}

/// Finite-period witnesses on one Z2 square (u = 1/2): the smallest number m of equal slabs for
/// which Z_short has a zero in |z| < r (exact Schur-Cohn counts), and the certified nearest zero.
fn witness() {
    println!("== One Z2 square, u = 1/2, equal widths: first period with zeros inside |z| < r (certified)");
    let u = qr(1, 2);
    let sq = strip(1);
    for (v, w, r) in [
        (qr(1, 3), 1usize, 2i64),
        (qr(9, 10), 4, 2),
        (qr(1, 2), 24, 2),
        (qr(9, 10), 12, 1),
        (qr(9, 10), 16, 1),
        (qr(2, 3), 24, 1),
    ] {
        let (_, br) = branch(&u, &v, w);
        let mut found = None;
        for m in 1..=40usize {
            let c = circle(&z2_slabs(&sq, &u, &v, &vec![w; m]));
            let ps = primitive(&c.zs);
            if let Some(k) = count_below(&ps, r) {
                if k > 0 {
                    found = Some((m, k, ps));
                    break;
                }
            }
        }
        match found {
            Some((m, k, ps)) => {
                let rr = nearest_roots(&ps, true);
                let cert = match rr.cert {
                    Some((lo, hi, c)) => format!("certified {} zero(s) in {:.7} <= |z| < {:.7}", c, lo, hi),
                    None => "annulus not certified".to_string(),
                };
                println!(
                    "v={} w={} |z_b|~{:.7}: m={} slabs (t={}) is the first period with zeros of Z_short in |z|<{}: {} zero(s) (certified); nearest ~{} {}",
                    qs(&v), w, br.rho, m, m * w, r, k, fmt_c(rr.nearest[0]), cert
                );
            }
            None => println!("v={} w={} |z_b|~{:.7}: no zeros of Z_short in |z|<{} for m <= 40", qs(&v), w, br.rho, r),
        }
    }
}

/// Consistency of the exact disk counts with the floating roots.
fn check_counts() {
    let lin = |a: i64, b: i64| -> IP { vec![bi(a), bi(b)] };
    let common = pmul(&lin(1, 1), &lin(2, 3));
    let other = pmul(&lin(1, 1), &lin(5, -1));
    let coprime = pmul(&lin(7, 2), &lin(5, -1));
    println!(
        "modular gcd test: common factor -> {:?} (PRS degree {}), coprime -> {:?} (PRS degree {})",
        gcd_degree_mod_p(&common, &other),
        deg(&poly_gcd(&common, &other)),
        gcd_degree_mod_p(&common, &coprime),
        deg(&poly_gcd(&common, &coprime))
    );
    let u = qr(1, 2);
    let sq = strip(1);
    for (v, w, m) in [(qr(1, 3), 1usize, 8usize), (qr(1, 3), 1, 40), (qr(9, 10), 4, 8), (qr(9, 10), 12, 6)] {
        let c = circle(&z2_slabs(&sq, &u, &v, &vec![w; m]));
        let ps = primitive(&c.zs);
        let roots = aberth(&ps);
        for r in [1i64, 2] {
            let fl = roots.iter().filter(|z| z.abs() < r as f64).count();
            println!(
                "v={} w={} m={} r={}: floating roots inside {} of {}, exact count {}; nearest ~{} |z|~{:.6}",
                qs(&v), w, m, r, fl, roots.len(), count_str(&ps, r), fmt_c(roots[0]), roots[0].abs()
            );
        }
    }
    let (tau, delta) = tau_delta(&u, &qr(1, 3), 1);
    println!("v=1/3 w=1 tau = {:?}", tau);
    println!("v=1/3 w=1 delta = {:?}", delta);
}

/// Correction check for the 1x2 strip at u = 1/2, v = 9/10, widths 12 x 4. The bracket
/// [448089/524288, 224045/262144] for the nearest zero of Z_double, and the bound 0.883998 for
/// Z_short, were first obtained by the PI's independent exact counts; this mode recounts them.
/// Second argument: "d" (Z_double), "s" (Z_short) or absent (both).
fn bracket() {
    println!("== 1x2 strip, u=1/2, v=9/10, widths 12x4: exact counts near the nearest zeros");
    let c = circle(&z2_slabs(&strip(2), &qr(1, 2), &qr(9, 10), &vec![12usize; 4]));
    let ps = primitive(&c.zs);
    let pd = primitive(&c.zd);
    println!("deg Z_short {}, deg Z_double {}, gcd degree mod 2^61-1: {:?}", deg(&ps), deg(&pd), gcd_degree_mod_p(&ps, &pd));
    let which = env::args().nth(2).unwrap_or_default();
    let radii_d: [(i64, i64); 5] = [(448089, 524288), (224045, 262144), (437, 512), (219, 256), (1, 1)];
    let radii_s: [(i64, i64); 4] = [(441999, 500000), (219, 256), (89, 100), (1, 1)];
    for (name, p, radii) in [("Z_double", &pd, &radii_d[..]), ("Z_short", &ps, &radii_s[..])] {
        if !which.is_empty() && !name.to_lowercase().ends_with(&which) && !(which == "d" && name == "Z_double") && !(which == "s" && name == "Z_short") {
            continue;
        }
        for &(n, d) in radii {
            let cnt = count_in_disk(p, &bi(n), &bi(d));
            println!("{} zeros in |z| < {}/{} = {:.9}: {:?} (exact)", name, n, d, n as f64 / d as f64, cnt);
        }
        let r = nearest_roots(p, false);
        println!("{} floating candidates for the nearest zeros (not a certificate): ~{} |z|~{:.7}", name, r.nearest.iter().take(2).map(|z| fmt_c(*z)).collect::<Vec<_>>().join(", "), r.rho);
    }
}

fn widths_str(ws: &[usize]) -> String {
    let s: Vec<String> = ws.iter().map(|w| w.to_string()).collect();
    format!("({})", s.join(","))
}

fn control() {
    println!("== Replays of the YM-R71 exact controls in this code");
    let (u, v) = (qr(1, 2), qr(1, 3));
    let ws = [2, 3, 2, 2, 3];
    let sq = strip(1);
    for vv in [qr(0, 1), v.clone()] {
        let slabs = z2_slabs(&sq, &u, &vv, &ws);
        let c = circle(&slabs);
        let zs1 = peval_q(&c.zs, &Q::one()) / Q::from_integer(c.den.clone());
        let defect = defect_series(&c, 4 * ws.len());
        let first = defect.iter().position(|x| !x.is_zero()).unwrap();
        println!(
            "Z2 square u=1/2 v={} widths {}: Z_short(1) = {}; first nonzero defect degree {} coefficient {}",
            qs(&vv),
            widths_str(&ws),
            qs(&zs1),
            first,
            qs(&defect[first])
        );
    }
    let ws3 = [2, 3, 2, 3, 2];
    let slabs = s3_slabs(&Q::one(), &ws3);
    let c = circle(&slabs);
    let zs1 = peval_q(&c.zs, &Q::one()) / Q::from_integer(c.den.clone());
    let defect = defect_series(&c, 6);
    println!(
        "S3 v=1 widths {}: Z_short(1) = {}; defect coefficients 0..5 zero below 5: {}; [z^5] = {}",
        widths_str(&ws3),
        qs(&zs1),
        defect[..5].iter().all(|x| x.is_zero()),
        qs(&defect[5])
    );
    println!();
    println!("== Decisive controls: the YM-R71 parameters themselves");
    analyze("Z2 square u=1/2 v=1/3 widths (2,3,2,2,3)", &z2_slabs(&sq, &u, &v, &ws), 5, true);
    analyze("S3 1x1 torus v=1 widths (2,3,2,3,2)", &s3_slabs(&Q::one(), &ws3), 5, true);
}

/// Second representation: the unreduced 16-state kernel of one Z2 square (links labeled around
/// the cycle), with bridges enumerated path by path and the vertex gauges summed explicitly.
/// Z_short and Z_double are evaluated at 10m+1 rational points and compared with the reduced
/// polynomials; agreement at more points than the degree proves the polynomials equal.
fn second() {
    println!("== Second transfer representation (unreduced 16-state paths, explicit gauge sum)");
    let (u, v) = (qr(1, 2), qr(1, 3));
    let ws = [2usize, 3, 2, 2, 3];
    let m = ws.len();
    let flips: Vec<usize> = (0..4).map(|i| (1 << i) | (1 << ((i + 3) % 4))).collect();
    let gauge: Vec<usize> = (0..16usize)
        .map(|g| (0..4).filter(|i| g >> i & 1 == 1).fold(0, |acc, i| acc ^ flips[i]))
        .collect();
    let step = |a: usize, b: usize| -> Q {
        let mut w = Q::one();
        for e in 0..4 {
            let s = if (a ^ b) >> e & 1 == 0 { Q::one() } else { -Q::one() };
            w *= (Q::one() + &u * s) / Q::from_integer(bi(2));
        }
        w
    };
    let flux = |a: usize| Q::from_integer(bi(sign(a)));
    let mut gbar_by_width = std::collections::BTreeMap::new();
    for &n in ws.iter() {
        if gbar_by_width.contains_key(&n) {
            continue;
        }
        let mut gbar = vec![vec![Q::zero(); 16]; 16];
        for x in 0..16 {
            for y in 0..16 {
                let mut mass = Q::zero();
                let mut weighted = Q::zero();
                let interior = 16usize.pow((n - 1) as u32);
                for code in 0..interior {
                    let mut path = vec![x];
                    let mut c = code;
                    for _ in 0..n - 1 {
                        path.push(c % 16);
                        c /= 16;
                    }
                    path.push(y);
                    let mut wgt = Q::one();
                    let mut mag = Q::one();
                    for s in 0..n {
                        wgt *= step(path[s], path[s + 1]);
                        mag *= Q::one() + &v * flux(path[s]);
                    }
                    weighted += &wgt * &mag;
                    mass += wgt;
                }
                let mut expect = Q::one();
                for e in 0..4 {
                    let s = if (x ^ y) >> e & 1 == 0 { Q::one() } else { -Q::one() };
                    expect *= (Q::one() + u.pow(n as i32) * s) / Q::from_integer(bi(2));
                }
                assert_eq!(mass, expect, "bridge mass");
                gbar[x][y] = weighted / mass;
            }
        }
        gbar_by_width.insert(n, gbar);
    }
    let kernel = |n: usize, z: &Q| -> Vec<Vec<Q>> {
        let gbar = &gbar_by_width[&n];
        let un = u.pow(n as i32);
        (0..16)
            .map(|x| {
                (0..16)
                    .map(|xp| {
                        let mut acc = Q::zero();
                        for g in 0..16 {
                            let y = xp ^ gauge[g];
                            let mut val = Q::one() + z * (&gbar[x][y] - Q::one());
                            for e in 0..4 {
                                let s = if (x ^ y) >> e & 1 == 0 { Q::one() } else { -Q::one() };
                                val *= Q::one() + z * &un * s;
                            }
                            acc += val;
                        }
                        acc / Q::from_integer(bi(16))
                    })
                    .collect()
            })
            .collect()
    };
    let qmm = |a: &Vec<Vec<Q>>, b: &Vec<Vec<Q>>| -> Vec<Vec<Q>> {
        (0..16)
            .map(|i| (0..16).map(|j| (0..16).map(|k| &a[i][k] * &b[k][j]).sum()).collect())
            .collect()
    };
    let reduced = circle(&z2_slabs(&strip(1), &u, &v, &ws));
    let points = 10 * m + 1;
    let mut agree = 0;
    for j in 0..points {
        let z = Q::new(bi(j as i64 - 5 * m as i64), bi(3));
        let mut prod = kernel(ws[0], &z);
        for &n in &ws[1..] {
            prod = qmm(&prod, &kernel(n, &z));
        }
        let sixteen = Q::from_integer(bi(16));
        let zs: Q = (0..16).map(|i| prod[i][i].clone()).sum::<Q>() / sixteen.pow(m as i32);
        let sq = qmm(&prod, &prod);
        let zd: Q = (0..16).map(|i| sq[i][i].clone()).sum::<Q>() / sixteen.pow(2 * m as i32);
        let rs = peval_q(&reduced.zs, &z) / Q::from_integer(reduced.den.clone());
        let rd = peval_q(&reduced.zd, &z) / Q::from_integer(&reduced.den * &reduced.den);
        assert_eq!(zs, rs, "Z_short differs at z = {}", qs(&z));
        assert_eq!(zd, rd, "Z_double differs at z = {}", qs(&z));
        agree += 1;
    }
    println!(
        "Z2 square u=1/2 v=1/3 widths (2,3,2,2,3): unreduced and reduced Z_short (deg {}) and Z_double (deg {}) agree at {} points z = k/3, -25 <= k <= 25: identical polynomials",
        deg(&reduced.zs),
        deg(&reduced.zd),
        agree
    );
}

/// One square, equal widths w: Z_s = nu1^m + nu2^m, so every zero satisfies |nu1| = |nu2|,
/// i.e. tau(z)^2 / delta(z) in [0,4] for tau, delta the trace and determinant of T_w(z).
/// rho_inf(w) = distance from 0 to that curve (floating scan over c in [0,4]).
fn tau_delta(u: &Q, v: &Q, w: usize) -> (IP, IP) {
    let slabs = z2_slabs(&strip(1), u, v, &[w]);
    let (t, _) = &slabs[0];
    let tau = {
        let mut p = t[0][0].clone();
        padd_into(&mut p, &t[1][1]);
        trim(p)
    };
    let delta = {
        let mut p = pmul(&t[0][0], &t[1][1]);
        let q: IP = pmul(&t[0][1], &t[1][0]).iter().map(|c| -c).collect();
        padd_into(&mut p, &q);
        trim(p)
    };
    assert!(delta[0].is_zero(), "rank one at z = 0");
    (tau, delta)
}

/// Branch points of the two slab eigenvalues: zeros of the discriminant tau^2 - 4 delta (exact).
fn branch(u: &Q, v: &Q, w: usize) -> (IP, RootReport) {
    let (tau, delta) = tau_delta(u, v, w);
    let mut disc = pmul(&tau, &tau);
    let q: IP = delta.iter().map(|c| -(c * bi(4))).collect();
    padd_into(&mut disc, &q);
    let disc = primitive(&trim(disc));
    let r = nearest_roots(&disc, true);
    (disc, r)
}

fn branch_mode() {
    println!("== One Z2 square, u = 1/2: branch points of the slab eigenvalues (zeros of tau^2 - 4 delta)");
    println!("   Every zero of Z_short and Z_double for equal widths lies on |nu1| = |nu2|; the zeros with");
    println!("   tau^2/delta = 4 cos^2(pi/2m) converge to these branch points as m grows.");
    let u = qr(1, 2);
    for v in [qr(1, 10), qr(1, 3), qr(1, 2), qr(2, 3), qr(9, 10)] {
        for w in [1usize, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64] {
            let (disc, r) = branch(&u, &v, w);
            let (rinf, cstar, _) = curve_radius(&u, &v, w);
            let cert = match r.cert {
                Some((lo, hi, c)) => format!("certified {} in [{:.7}, {:.7})", c, lo, hi),
                None => "not certified".to_string(),
            };
            println!(
                "v={:<5} w={:>2} | branch point ~{} |z_b|~{:.7} {} | disc zeros in |z|<1: {} | curve distance ~{:.7} at c~{:.4}",
                qs(&v),
                w,
                r.nearest.iter().take(2).map(|z| fmt_c(*z)).collect::<Vec<_>>().join(", "),
                r.rho,
                cert,
                count_str(&disc, 1),
                rinf,
                cstar
            );
        }
    }
}

fn curve_radius(u: &Q, v: &Q, w: usize) -> (f64, f64, C) {
    let (tau, delta) = tau_delta(u, v, w);
    let tau2 = pmul(&tau, &tau);
    let eval = |c: f64| -> (f64, C) {
        // tau^2 - c delta, coefficients scaled to floats relative to tau2[0]
        let n = tau2.len().max(delta.len());
        let mut co: Vec<f64> = vec![0.0; n];
        for k in 0..n {
            let a = if k < tau2.len() { ratio_to_f64(&tau2[k], &tau2[0]) } else { 0.0 };
            let b = if k < delta.len() { ratio_to_f64(&delta[k], &tau2[0]) } else { 0.0 };
            co[k] = a - c * b;
        }
        while co.len() > 1 && co.last().unwrap().abs() < 1e-300 {
            co.pop();
        }
        let roots = aberth_f(&co);
        if roots.is_empty() {
            eprintln!("curve_radius: no finite floating roots at c = {} (coefficients {:?})", c, co);
            return (f64::INFINITY, C::new(f64::NAN, f64::NAN));
        }
        let z = roots[0];
        (z.abs(), z)
    };
    let mut best = (f64::INFINITY, 0.0, C::new(0.0, 0.0));
    let grid = 4000;
    for i in 0..=grid {
        let c = 4.0 * i as f64 / grid as f64;
        let (r, z) = eval(c);
        if r < best.0 {
            best = (r, c, z);
        }
    }
    // golden-section refinement around the best grid point
    let (mut lo, mut hi) = ((best.1 - 4.0 / grid as f64).max(0.0), (best.1 + 4.0 / grid as f64).min(4.0));
    for _ in 0..60 {
        let a = lo + (hi - lo) * 0.381966;
        let b = lo + (hi - lo) * 0.618034;
        if eval(a).0 < eval(b).0 {
            hi = b;
        } else {
            lo = a;
        }
    }
    let c = 0.5 * (lo + hi);
    let (r, z) = eval(c);
    if r < best.0 {
        best = (r, c, z);
    }
    best
}

fn aberth_f(c_in: &[f64]) -> Vec<C> {
    // Floating coefficients with c[0] != 0. Top coefficients below 1e-200 of the largest one are
    // dropped: they move only roots of modulus far beyond the ones located here.
    let big = c_in.iter().fold(0f64, |a, b| a.max(b.abs()));
    let mut c: Vec<f64> = c_in.to_vec();
    while c.len() > 1 && !(c.last().unwrap().abs() > 1e-200 * big) {
        c.pop();
    }
    let c = &c[..];
    let n = c.len() - 1;
    if n == 0 {
        return vec![];
    }
    // Initial points from the Newton polygon (upper convex hull of (k, log|c_k|)): for each hull
    // edge from i to j, j - i points on the circle of radius (|c_i|/|c_j|)^(1/(j-i)).
    let logs: Vec<f64> = c.iter().map(|x| if *x == 0.0 { f64::NEG_INFINITY } else { x.abs().ln() }).collect();
    let mut hull: Vec<usize> = vec![];
    for k in 0..=n {
        if !logs[k].is_finite() {
            continue;
        }
        while hull.len() >= 2 {
            let (a, b) = (hull[hull.len() - 2], hull[hull.len() - 1]);
            let cross = (b - a) as f64 * (logs[k] - logs[a]) - (k - a) as f64 * (logs[b] - logs[a]);
            if cross >= 0.0 {
                hull.pop();
            } else {
                break;
            }
        }
        hull.push(k);
    }
    let mut z: Vec<C> = Vec::with_capacity(n);
    for e in hull.windows(2) {
        let (i, j) = (e[0], e[1]);
        let radius = ((logs[i] - logs[j]) / (j - i) as f64).exp();
        for q in 0..(j - i) {
            let a = 2.0 * PI * q as f64 / (j - i) as f64 + 0.4 + i as f64;
            z.push(C::new(radius * a.cos(), radius * a.sin()));
        }
    }
    assert_eq!(z.len(), n);
    for _ in 0..5000 {
        let mut worst: f64 = 0.0;
        for k in 0..n {
            let ratio = newton_ratio(c, z[k]);
            let mut s = C::new(0.0, 0.0);
            for j in 0..n {
                if j != k {
                    s = s.add(C::new(1.0, 0.0).div(z[k].sub(z[j])));
                }
            }
            let w = ratio.div(C::new(1.0, 0.0).sub(ratio.mul(s)));
            z[k] = z[k].sub(w);
            worst = worst.max(w.abs() / z[k].abs().max(1e-300));
        }
        if worst < 1e-15 {
            break;
        }
    }
    let mut z: Vec<C> = z.into_iter().filter(|r| r.abs().is_finite()).collect();
    z.sort_by(|a, b| a.abs().partial_cmp(&b.abs()).unwrap());
    z
}

fn curve() {
    println!("== One square, equal widths: limit radius rho_inf(w) = dist(0, {{|nu1| = |nu2|}}) (floating)");
    let u = qr(1, 2);
    for v in [qr(0, 1), qr(1, 10), qr(1, 5), qr(1, 3), qr(1, 2), qr(2, 3), qr(9, 10)] {
        let mut line = format!("u=1/2 v={:<5}", qs(&v));
        for w in [1usize, 2, 3, 4, 6, 8] {
            let (r, c, _) = curve_radius(&u, &v, w);
            line += &format!(" | w={} rho_inf~{:.5} (c~{:.3})", w, r, c);
        }
        println!("{}", line);
    }
}

fn square() {
    println!("== One Z2 square, u = 1/2: magnetic weight v, width w, period t = m w");
    let u = qr(1, 2);
    let sq = strip(1);
    for v in [qr(1, 10), qr(1, 3), qr(2, 3), qr(9, 10)] {
        for w in [1usize, 2, 3, 4] {
            let (rinf, cstar, zstar) = curve_radius(&u, &v, w);
            println!(
                "-- v={} w={}: equimodular-curve distance rho_inf ~{:.7} at ~{} (tau^2/delta = {:.4})",
                qs(&v),
                w,
                rinf,
                fmt_c(zstar),
                cstar
            );
            for m in [1usize, 2, 4, 8, 16] {
                let ws = vec![w; m];
                let label = format!("Z2 square u=1/2 v={} widths {}x{}", qs(&v), w, m);
                analyze(&label, &z2_slabs(&sq, &u, &v, &ws), m, m <= 8);
            }
        }
    }
}

fn strips() {
    println!("== Z2 strips 1x1, 1x2, 1x3 at u = 1/2: spatial size at fixed slab data");
    let u = qr(1, 2);
    for k in [1usize, 2, 3] {
        let g = strip(k);
        let (classes, _) = gauge_classes(&g);
        println!("-- {}: {} links, {} plaquettes, {} gauge classes", g.name, g.links, g.plaquettes.len(), classes.len());
    }
    let cases = [
        (qr(1, 10), 2usize),
        (qr(1, 3), 2),
        (qr(1, 3), 3),
        (qr(2, 3), 3),
        (qr(9, 10), 4),
        (qr(9, 10), 12),
        (qr(2, 3), 24),
    ];
    // optional second argument: comma-separated case indices (default: all)
    let pick: Option<Vec<usize>> = env::args().nth(2).map(|a| a.split(',').map(|x| x.parse().unwrap()).collect());
    for (index, (v, w)) in cases.into_iter().enumerate() {
        if let Some(p) = &pick {
            if !p.contains(&index) {
                continue;
            }
        }
        for m in [2usize, 4] {
            for k in [1usize, 2, 3] {
                let g = strip(k);
                let ws = vec![w; m];
                let label = format!("{} u=1/2 v={} widths {}x{}", g.name, qs(&v), w, m);
                analyze(&label, &z2_slabs(&g, &u, &v, &ws), m, m == 2);
            }
        }
    }
}

fn torus_mode() {
    let u = qr(1, 2);
    let g = torus(2);
    let (classes, _) = gauge_classes(&g);
    println!("== {}: {} links, {} plaquettes, {} gauge classes", g.name, g.links, g.plaquettes.len(), classes.len());
    for v in [qr(1, 10), qr(1, 3), qr(2, 3)] {
        for m in [2usize, 4] {
            let ws = vec![2usize; m];
            let label = format!("{} u=1/2 v={} widths 2x{}", g.name, qs(&v), m);
            analyze(&label, &z2_slabs(&g, &u, &v, &ws), m, m <= 2);
        }
    }
}

fn s3_mode() {
    println!("== S3 on the one-plaquette torus (two holonomies, commutator weight 1 + v[ab != ba])");
    for v in [qr(1, 10), qr(1, 3), qr(1, 1)] {
        for w in [2usize, 3] {
            for m in [2usize, 4, 8] {
                let ws = vec![w; m];
                let label = format!("S3 1x1 torus v={} widths {}x{}", qs(&v), w, m);
                analyze(&label, &s3_slabs(&v, &ws), m, m <= 4);
            }
        }
    }
}

fn main() {
    let mode = env::args().nth(1).unwrap_or_else(|| "control".to_string());
    match mode.as_str() {
        "control" => control(),
        "second" => second(),
        "curve" => curve(),
        "branch" => branch_mode(),
        "second-s3" => second_s3(),
        "witness" => witness(),
        "check" => check_counts(),
        "neutral" => neutral::run(),
        "bracket" => bracket(),
        "square" => square(),
        "strips" => strips(),
        "torus" => torus_mode(),
        "s3" => s3_mode(),
        _ => panic!("unknown mode {}", mode),
    }
}
