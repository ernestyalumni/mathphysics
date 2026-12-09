//! YM-R109 evidence. The SU(2) layer model of Durhuus and Froehlich on small graphs.
//!
//! Conventions. A spin is g in SU(2), written S in S^3 (g = S^0 + i S.sigma). A bond carries
//! the weight exp(kappa * a0(g_x^{-1} b g_y t^{-1})), a0 = (1/2) tr, kappa = 2 beta_DF (this is
//! the coupling called beta in YM-R108). exp(kappa a0) = sum_d c_d chi_d, c_d = 2 d I_d(kappa)/kappa,
//! d = 1, 2, 3, ... the dimension of the representation.
//!
//! Sections (all printed in order):
//!  control   the 4-cycle numbers of ledger/evidence/YM-R108/cycle_diamagnetic.report.txt
//!  theta     two plaquettes sharing a bond: no field; center holonomy (-1, +1); the diagonal
//!            field b = t with holonomy i on one plaquette and 1 on its neighbor
//!  gauss     exact coefficients of 1/kappa as kappa -> infinity for diagonal fields with values
//!            in the quaternion group (theta graph and ladders)
//!
//! Character sums are evaluated in outward-rounded fixed-point interval arithmetic with rational
//! kappa, including a bound for the truncated tails; the Gaussian coefficients are exact rationals.

use num_bigint::BigInt;
use num_rational::BigRational;
use num_traits::{One, Signed, ToPrimitive, Zero};
use std::cmp::{max, min};

type Q = BigRational;
const PREC: usize = 288;

fn qi(n: i64) -> Q {
    Q::from_integer(BigInt::from(n))
}
fn qr(n: i64, d: i64) -> Q {
    Q::new(BigInt::from(n), BigInt::from(d))
}
fn pow2() -> BigInt {
    BigInt::one() << PREC
}
fn floor_div(n: &BigInt, d: &BigInt) -> BigInt {
    // d > 0
    if n.is_negative() {
        let m: BigInt = -n;
        -((m + d - BigInt::one()) / d)
    } else {
        n / d
    }
}
fn ceil_div(n: &BigInt, d: &BigInt) -> BigInt {
    let m: BigInt = -n;
    -floor_div(&m, d)
}
fn floor_shr(n: &BigInt) -> BigInt {
    floor_div(n, &pow2())
}
fn ceil_shr(n: &BigInt) -> BigInt {
    ceil_div(n, &pow2())
}

/// An interval [lo, hi] / 2^PREC that contains the real number it stands for.
#[derive(Clone, Debug)]
struct Iv {
    lo: BigInt,
    hi: BigInt,
}

impl Iv {
    fn zero() -> Iv {
        Iv { lo: BigInt::zero(), hi: BigInt::zero() }
    }
    fn one() -> Iv {
        Iv { lo: pow2(), hi: pow2() }
    }
    fn from_q(q: &Q) -> Iv {
        let n: BigInt = q.numer() << PREC;
        Iv { lo: floor_div(&n, q.denom()), hi: ceil_div(&n, q.denom()) }
    }
    fn add(&self, o: &Iv) -> Iv {
        Iv { lo: &self.lo + &o.lo, hi: &self.hi + &o.hi }
    }
    fn sub(&self, o: &Iv) -> Iv {
        Iv { lo: &self.lo - &o.hi, hi: &self.hi - &o.lo }
    }
    fn neg(&self) -> Iv {
        Iv { lo: -&self.hi, hi: -&self.lo }
    }
    fn mul(&self, o: &Iv) -> Iv {
        let p = [&self.lo * &o.lo, &self.lo * &o.hi, &self.hi * &o.lo, &self.hi * &o.hi];
        let mut mn = p[0].clone();
        let mut mx = p[0].clone();
        for x in &p[1..] {
            if *x < mn {
                mn = x.clone();
            }
            if *x > mx {
                mx = x.clone();
            }
        }
        Iv { lo: floor_shr(&mn), hi: ceil_shr(&mx) }
    }
    fn mul_q(&self, q: &Q) -> Iv {
        let (a, b) = if q.is_negative() { (&self.hi, &self.lo) } else { (&self.lo, &self.hi) };
        Iv { lo: floor_div(&(a * q.numer()), q.denom()), hi: ceil_div(&(b * q.numer()), q.denom()) }
    }
    fn recip(&self) -> Iv {
        assert!(self.lo.is_positive(), "reciprocal of an interval that is not positive");
        let n: BigInt = BigInt::one() << (2 * PREC);
        Iv { lo: floor_div(&n, &self.hi), hi: ceil_div(&n, &self.lo) }
    }
    fn div(&self, o: &Iv) -> Iv {
        self.mul(&o.recip())
    }
    fn powi(&self, n: u32) -> Iv {
        let mut r = Iv::one();
        for _ in 0..n {
            r = r.mul(self);
        }
        r
    }
    fn abs_hi(&self) -> BigInt {
        max(self.lo.abs(), self.hi.abs())
    }
    /// Enlarge by a nonnegative rational on both sides.
    fn widen(&self, b: &Q) -> Iv {
        let w = Iv::from_q(b).hi;
        Iv { lo: &self.lo - &w, hi: &self.hi + &w }
    }
    fn mid(&self) -> f64 {
        Q::new(&self.lo + &self.hi, BigInt::one() << (PREC + 1)).to_f64().unwrap()
    }
    fn rad(&self) -> f64 {
        Q::new(&self.hi - &self.lo, BigInt::one() << (PREC + 1)).to_f64().unwrap()
    }
    fn certainly_gt(&self, o: &Iv) -> bool {
        self.lo > o.hi
    }
    fn certainly_lt(&self, o: &Iv) -> bool {
        self.hi < o.lo
    }
    fn overlaps(&self, o: &Iv) -> bool {
        !(self.certainly_gt(o) || self.certainly_lt(o))
    }
    fn show(&self) -> String {
        format!("{:.12} (+-{:.0e})", self.mid(), self.rad())
    }
}

/// Character coefficients c_d(kappa), d = 1..=dmax+1, as intervals, and a rational bound
/// `tailb` >= sum over d >= dmax of tau_d, where c_d <= tau_d = 3 (kappa/2)^(d-1)/(d-1)!.
struct Coefs {
    dmax: usize,
    c: Vec<Iv>,
    tailb: Q,
}

fn coefs(kappa: &Q, dmax: usize) -> Coefs {
    let half = kappa / qi(2);
    let h2 = &half * &half;
    // c_d = (h^(d-1)/(d-1)!) sum_k h^(2k) d!/(k!(k+d)!) <= (h^(d-1)/(d-1)!) exp(h^2/(d+1)),
    // and exp(h^2/(d+1)) <= e < 3 as soon as h^2 <= d + 1.
    assert!(h2 <= qi(dmax as i64 - 1), "dmax too small for the tail bound");
    let mut c = vec![Iv::zero()];
    let mut p = Q::one(); // h^(d-1)/(d-1)!
    let mut p_dmax = Q::zero();
    let mut p_before = Q::zero();
    for d in 1..=dmax + 1 {
        if d > 1 {
            p = &p * &half / qi(d as i64 - 1);
        }
        if d == dmax {
            p_dmax = p.clone();
        }
        if d + 2 == dmax {
            p_before = p.clone();
        }
        let mut term = Iv::from_q(&p);
        let mut sum = term.clone();
        let mut k: i64 = 0;
        loop {
            let ratio = &h2 / qi((k + 1) * (k + d as i64 + 1));
            term = term.mul_q(&ratio);
            sum = sum.add(&term);
            k += 1;
            let next = &h2 / qi((k + 1) * (k + d as i64 + 1));
            if next <= qr(1, 2) && term.hi <= BigInt::from(16) {
                break;
            }
        }
        // the omitted terms sum to at most the last term kept (ratios <= 1/2 from here on)
        sum.hi = &sum.hi + &term.hi + BigInt::one();
        c.push(sum);
    }
    assert!(qi(3) * &p_before <= Q::one(), "coefficients beyond dmax-2 must be at most one");
    let rho = &half / qi(dmax as i64);
    assert!(rho <= qr(1, 2));
    let tailb = qi(3) * &p_dmax / (Q::one() - rho);
    Coefs { dmax, c, tailb }
}

/// w_n(d) = c_d^n / d^(n-1): the coefficient of chi_d in the n-fold convolution (a chain of n bonds).
fn w(cf: &Coefs, n: u32, d: usize) -> Iv {
    if d == 0 {
        return Iv::zero();
    }
    cf.c[d].powi(n).mul_q(&Q::new(BigInt::one(), BigInt::from(d as u64).pow(n - 1)))
}
fn arr_w(cf: &Coefs, n: u32) -> Vec<Iv> {
    (0..=cf.dmax).map(|d| w(cf, n, d)).collect()
}
/// Coefficients of a0 * W_m: b_m(k) = (w_m(k-1) + w_m(k+1))/2 (chi_2 chi_d = chi_{d-1} + chi_{d+1}).
fn b(cf: &Coefs, m: u32, k: usize) -> Iv {
    if k == 0 {
        return Iv::zero();
    }
    w(cf, m, k - 1).add(&w(cf, m, k + 1)).mul_q(&qr(1, 2))
}
/// A chain of n bonds with a0 inserted on its first m bonds: sum_k b_m(k) (c_k/k)^(n-m) chi_k.
fn arr_ins(cf: &Coefs, n: u32, m: u32) -> Vec<Iv> {
    (0..=cf.dmax)
        .map(|k| {
            if k == 0 {
                Iv::zero()
            } else {
                b(cf, m, k).mul(&cf.c[k].mul_q(&qr(1, k as i64)).powi(n - m))
            }
        })
        .collect()
}
/// Multiply the coefficient of chi_d by eps^(d-1): the class function evaluated at eps * u.
fn signed(a: &[Iv], eps: i32) -> Vec<Iv> {
    a.iter()
        .enumerate()
        .map(|(d, x)| if eps < 0 && d > 0 && d % 2 == 0 { x.neg() } else { x.clone() })
        .collect()
}
/// Multiply the coefficient of chi_d by a rational factor f(d).
fn scaled(a: &[Iv], f: &dyn Fn(usize) -> Q) -> Vec<Iv> {
    a.iter().enumerate().map(|(d, x)| if d == 0 { Iv::zero() } else { x.mul_q(&f(d)) }).collect()
}

/// sum over d1, d2, d3 <= dmax with chi_{d2} contained in chi_{d1} chi_{d3} of f1[d1] f2[d2] f3[d3]:
/// the Haar integral of the product of three class functions on SU(2). The omitted terms are
/// bounded with `tailb`: every coefficient with index d > dmax is at most tau_{d-1} in modulus.
fn sum3(cf: &Coefs, f1: &[Iv], f2: &[Iv], f3: &[Iv]) -> Iv {
    let dm = cf.dmax;
    let mut acc = Iv::zero();
    for d1 in 1..=dm {
        for d3 in 1..=dm {
            let p13 = f1[d1].mul(&f3[d3]);
            let lo2 = (if d1 > d3 { d1 - d3 } else { d3 - d1 }) + 1;
            let hi2 = min(d1 + d3 - 1, dm);
            let mut d2 = lo2;
            while d2 <= hi2 {
                acc = acc.add(&p13.mul(&f2[d2]));
                d2 += 2;
            }
        }
    }
    let total = |f: &[Iv]| -> Q {
        let mut s = BigInt::zero();
        for x in f {
            s += x.abs_hi();
        }
        Q::new(s, pow2()) + &cf.tailb
    };
    let (a1, a2, a3) = (total(f1), total(f2), total(f3));
    let tb = &cf.tailb * (&a2 * &a3 + &a1 * &a3 + &a1 * &a2);
    acc.widen(&tb)
}

/// chi_d at an element with a0 = t: U_{d-1}(t), exact.
fn chi_table(t: &Q, dmax: usize) -> Vec<Q> {
    let mut u = vec![Q::zero(), Q::one()];
    for d in 2..=dmax {
        let next = qi(2) * t * &u[d - 1] - &u[d - 2];
        u.push(next);
    }
    u
}

fn dmax_for(kappa: &Q) -> usize {
    let k = kappa.to_f64().unwrap();
    if k <= 2.0 {
        32
    } else if k <= 4.0 {
        40
    } else if k <= 8.0 {
        56
    } else {
        72
    }
}

// ------------------------------------------------------------------------------------------
// control: the N-cycle with one holonomy (formulas of ledger/evidence/YM-R108/cycle_general.py)
// ------------------------------------------------------------------------------------------
fn cycle(cf: &Coefs, n: u32, m: u32, chi: &[Q]) -> (Iv, Iv) {
    let wn = arr_w(cf, n);
    let ins = arr_ins(cf, n, m);
    let mut z = Iv::zero();
    let mut num = Iv::zero();
    for d in 1..=cf.dmax {
        z = z.add(&wn[d].mul_q(&chi[d]));
        num = num.add(&ins[d].mul_q(&chi[d]));
    }
    // |chi_d| <= d and the coefficient with index d > dmax is at most tau_{d-1}
    let tb = &cf.tailb * qi(2 * (cf.dmax as i64 + 1));
    (z.widen(&tb), num.widen(&tb))
}

fn control() {
    println!("== control: 4-cycle, opposite sites, kappa = 2 (YM-R108 prints C(1) = 0.34586208,");
    println!("   C(h) = 0.18438432 and Z(h)/Z(1) = 0.873538 at theta = pi/2)");
    let kappa = qi(2);
    let cf = coefs(&kappa, 32);
    let chi1: Vec<Q> = (0..=cf.dmax).map(|d| qi(d as i64)).collect();
    let chih = chi_table(&Q::zero(), cf.dmax);
    let (z1, n1) = cycle(&cf, 4, 2, &chi1);
    let (zh, nh) = cycle(&cf, 4, 2, &chih);
    println!("   C(1)        = {}", n1.div(&z1).show());
    println!("   C(h)        = {}", nh.div(&zh).show());
    println!("   Z(h)/Z(1)   = {}", zh.div(&z1).show());
}

// ------------------------------------------------------------------------------------------
// theta graph: sites A, B joined by the shared bond, by a left chain of three bonds and by a
// right chain of three bonds (two plaquettes sharing the bond AB)
// ------------------------------------------------------------------------------------------
fn theta() {
    println!("== theta graph: two plaquettes sharing the bond AB");
    println!("   N1 = <a0(g_A^-1 g_B)> (no transport; the shared bond carries no field)");
    println!("   Nh = <a0(g_A^-1 h g_B h^-1)> (transport along the left chain)");
    println!("   M  = <S_A S_B^T>, the 4x4 matrix of (1.35) in real form; free: M = (N1/4) 1");
    let chi_i_full = chi_table(&Q::zero(), 80);
    for kappa in [qr(1, 2), qi(1), qi(2), qi(3), qi(4), qi(6), qi(8), qi(12)] {
        let dm = dmax_for(&kappa);
        let cf = coefs(&kappa, dm);
        let w1 = arr_w(&cf, 1);
        let w3 = arr_w(&cf, 3);
        let b1 = arr_ins(&cf, 1, 1);
        let b3 = arr_ins(&cf, 3, 3);
        // no field
        let z0 = sum3(&cf, &w3, &w1, &w3);
        let n0 = sum3(&cf, &w3, &b1, &w3).div(&z0);
        let n0_check = sum3(&cf, &b3, &w1, &w3).div(&z0);
        assert!(n0.overlaps(&n0_check), "free: insertion on the shared bond and on a chain disagree");
        // center holonomy -1 through the left plaquette, +1 through the right one
        let w3m = signed(&w3, -1);
        let zc = sum3(&cf, &w3m, &w1, &w3);
        let nc = sum3(&cf, &w3m, &b1, &w3).div(&zc);
        // diagonal field b = t with holonomy h = i through the left plaquette, 1 through the right
        let g = |d: usize| -> Q {
            let x = &chi_i_full[d] / qi(d as i64);
            &x * &x
        };
        let w3g = scaled(&w3, &g);
        let b3g = scaled(&b3, &g);
        let zd = sum3(&cf, &w3g, &w1, &w3);
        let n1 = sum3(&cf, &w3g, &b1, &w3).div(&zd);
        let n1_check = sum3(&cf, &w3g, &w1, &b3).div(&zd);
        assert!(n1.overlaps(&n1_check), "diagonal: the two insertions without transport disagree");
        let nh = sum3(&cf, &b3g, &w1, &w3).div(&zd);
        let quarter = qr(1, 4);
        let m00 = n1.add(&nh).mul_q(&quarter); // = M^00 = M^11
        let m22 = n1.sub(&nh).mul_q(&quarter); // = M^22 = M^33
        let free_el = n0.mul_q(&quarter);
        println!("   kappa = {} (dmax {})", kappa, dm);
        println!("     free:      N1 = {}   M entries = {}", n0.show(), free_el.show());
        println!(
            "     center (-1,+1): Z/Z0 = {}   N1 = {}   |N1|/free = {}",
            zc.div(&z0).show(),
            nc.show(),
            nc.div(&n0).show()
        );
        println!("     diagonal h = i: Z/Z0 = {}", zd.div(&z0).show());
        println!("        N1 = {}   Nh = {}", n1.show(), nh.show());
        println!("        M^00 = M^11 = {}   M^22 = M^33 = {}", m00.show(), m22.show());
        println!(
            "        with transport:    N1/free = {}   Nh/free = {}",
            n1.div(&n0).show(),
            nh.div(&n0).show()
        );
        let verdict = if m00.certainly_gt(&free_el) {
            "VIOLATED (certified)"
        } else if m00.certainly_lt(&free_el) {
            "holds (certified)"
        } else {
            "undecided"
        };
        println!(
            "        without transport: M^00/free entry = {}   matrix-element inequality {}",
            m00.div(&free_el).show(),
            verdict
        );
        let tr_ok = n1.certainly_lt(&n0) && nh.certainly_lt(&n0) && nh.certainly_gt(&n0.neg());
        println!("        transported inequality max(|N1|,|Nh|) <= free N1: {}", if tr_ok { "holds (certified)" } else { "NOT certified" });
    }
}

// ------------------------------------------------------------------------------------------
// gauss: diagonal fields b = t with values in {1, i, j, k}. Around S = (1,0,0,0) the weight is
// exp(-(kappa/2) sum_a (v^a, L^a v^a)), L^a the signed graph Laplacian of component a, so that
//   <S_x . O_h S_y> = 1 - rho_h/(2 kappa) + O(kappa^-2),  rho_h = sum_a [G^a_xx + G^a_yy - 2 eps^a(h) G^a_xy],
//   <S^0_x S^0_y>   = 1 - mu/(2 kappa) + O(kappa^-2),      mu = sum_a [G^a_xx + G^a_yy],
// with G^a = (L^a)^-1; without field <S_x . S_y> = 1 - 3 R_eff(x,y)/(2 kappa) + O(kappa^-2).
// ------------------------------------------------------------------------------------------
struct Graph {
    n: usize,
    bonds: Vec<(usize, usize, u8)>, // field value on the bond: 0 = 1, 1 = i, 2 = j, 3 = k
}
fn eps(a: u8, v: u8) -> i64 {
    if v == 0 || v == a {
        1
    } else {
        -1
    }
}
fn laplacian(g: &Graph, a: u8) -> Vec<Vec<Q>> {
    let mut l = vec![vec![Q::zero(); g.n]; g.n];
    for &(x, y, v) in &g.bonds {
        let e = if a == 0 { 1 } else { eps(a, v) };
        l[x][x] += Q::one();
        l[y][y] += Q::one();
        l[x][y] -= qi(e);
        l[y][x] -= qi(e);
    }
    l
}
fn solve(mut a: Vec<Vec<Q>>, mut rhs: Vec<Q>) -> Vec<Q> {
    let n = rhs.len();
    for col in 0..n {
        let piv = (col..n).find(|&r| !a[r][col].is_zero()).expect("singular matrix");
        a.swap(col, piv);
        rhs.swap(col, piv);
        let inv = Q::one() / a[col][col].clone();
        for r in 0..n {
            if r != col && !a[r][col].is_zero() {
                let f = &a[r][col] * &inv;
                for c in col..n {
                    let t = &a[col][c] * &f;
                    a[r][c] -= t;
                }
                let t = &rhs[col] * &f;
                rhs[r] -= t;
            }
        }
    }
    (0..n).map(|i| &rhs[i] / &a[i][i]).collect()
}
fn unit(n: usize, i: usize) -> Vec<Q> {
    (0..n).map(|k| if k == i { Q::one() } else { Q::zero() }).collect()
}
fn r_eff(g: &Graph, x: usize, y: usize) -> Q {
    // ground y
    let l = laplacian(g, 0);
    let keep: Vec<usize> = (0..g.n).filter(|&i| i != y).collect();
    let a: Vec<Vec<Q>> = keep.iter().map(|&i| keep.iter().map(|&j| l[i][j].clone()).collect()).collect();
    let pos = keep.iter().position(|&i| i == x).unwrap();
    solve(a, unit(keep.len(), pos))[pos].clone()
}
fn gauss_report(name: &str, g: &Graph, x: usize, y: usize) {
    let r3 = qi(3) * r_eff(g, x, y);
    let mut mu = Q::zero();
    let mut gxy = Vec::new();
    for a in 1..=3u8 {
        let l = laplacian(g, a);
        let ux = solve(l.clone(), unit(g.n, x));
        let uy = solve(l, unit(g.n, y));
        mu += &ux[x] + &uy[y];
        gxy.push(ux[y].clone());
    }
    let mut rhos = Vec::new();
    for h in 0..=3u8 {
        let mut s = Q::zero();
        for a in 1..=3u8 {
            s += qi(eps(a, h)) * &gxy[(a - 1) as usize];
        }
        rhos.push(&mu - qi(2) * s);
    }
    let rmin = rhos.iter().min().unwrap().clone();
    println!(
        "   {}: free 3 R_eff = {} = {:.4};  field: mu = {} = {:.4}, rho_(1,i,j,k) = ({}, {}, {}, {}), min = {:.4}",
        name,
        r3,
        r3.to_f64().unwrap(),
        mu,
        mu.to_f64().unwrap(),
        rhos[0],
        rhos[1],
        rhos[2],
        rhos[3],
        rmin.to_f64().unwrap()
    );
    println!(
        "      transported two-point function exceeds the field-free one at large kappa: {}",
        if rmin < r3 { "YES (min rho < 3 R_eff)" } else { "no" }
    );
}
fn theta_graph(vl: u8, vr: u8) -> Graph {
    // A = 0, B = 1, left chain 2, 3, right chain 4, 5
    Graph { n: 6, bonds: vec![(0, 1, 0), (0, 2, 0), (2, 3, 0), (3, 1, vl), (0, 4, 0), (4, 5, 0), (5, 1, vr)] }
}
fn ladder(len: usize) -> Graph {
    // top rail 0..len, bottom rail len..2 len; plaquette n has holonomy i (n even) or j (n odd),
    // carried by the bottom bond n
    let mut bonds = Vec::new();
    for n in 0..len {
        bonds.push((n, len + n, 0));
        if n + 1 < len {
            bonds.push((n, n + 1, 0));
            bonds.push((len + n, len + n + 1, if n % 2 == 0 { 1 } else { 2 }));
        }
    }
    Graph { n: 2 * len, bonds }
}
fn gauss() {
    println!("== gauss: exact coefficients of 1/(2 kappa) for diagonal fields with values in {{1, i, j, k}}");
    // (with holonomies (i, 1) the first component is not pinned and L^1 is singular: that case is
    // treated at finite kappa in the section `theta`)
    gauss_report("theta, holonomies (i, j), pair A B", &theta_graph(1, 2), 0, 1);
    for len in [3usize, 4, 5, 6, 8, 12, 16] {
        gauss_report(
            &format!("ladder 2 x {}, holonomies i, j alternating, ends of the top rail", len),
            &ladder(len),
            0,
            len - 1,
        );
    }
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let want = |s: &str| args.is_empty() || args.iter().any(|a| a == s);
    if want("control") {
        control();
    }
    if want("theta") {
        theta();
    }
    if want("gauss") {
        gauss();
    }
}
