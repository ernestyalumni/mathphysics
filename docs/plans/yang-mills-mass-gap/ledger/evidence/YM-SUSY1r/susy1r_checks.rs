//! YM-SUSY1r: exact checks for the red-team review of Xu, arXiv:2612.20720v2,
//! Section 7 and Appendices D-E.  Standard library only; exact rational arithmetic.
//! Signature (+,-,-,-).  All tensors carry lower indices unless stated.
//!
//! Part A. The projection Pi of (7.1) on three-index tensors: antisymmetrize in the first two
//!         indices, then remove the trace and the totally antisymmetric part.  Checks Pi^2 = Pi,
//!         rank 16, symmetry with respect to the Minkowski pairing, and that Pi annihilates
//!         pure-trace tensors v_a g_bc and totally symmetric k_a k_b k_c.  Consequence: D = Pi dT
//!         is blind to the trace of T and to improvement terms (d_b d_c - g_bc box) X.
//! Part B. The test tensor of (E.1)-(E.2), symbolically, with R = 1: polynomials in (t,x,y,z)
//!         times theta^{(j)}(t).  Checks antisymmetry, tracelessness, Pi C = C, both divergence
//!         identities (E.2), compact time support of C and of w - a theta, the homogeneity that
//!         makes C a function of x/R, the future limit C = 0, w = a, and the pairing identity
//!         <C, Pi X> = <C, X> at sample points.
//! Part C. Free massless comparators: vacuum-to-two-particle amplitudes of D = Pi dT for the
//!         massless scalar (canonical and improved T) and the Maxwell field, at integer null
//!         momenta.  Checks conservation, the trace, improvement independence, the closed form
//!         Pi dT = -(1/2) Pi((p1^p2)(p1-p2)) for the scalar, and nonvanishing of D.
//! Part D. Invariants of the null rotations fixing p = (1,0,0,1) on vectors, symmetric and
//!         antisymmetric two-tensors (the little-group claim of Appendix D.1).
//! Part E. Exponent arithmetic of the iteration (E.4)-(E.5) and of the interpolation (7.5).

use std::collections::BTreeMap;
use std::ops::{Add, Div, Mul, Neg, Sub};

// ---------------------------------------------------------------- rationals
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Q {
    n: i128,
    d: i128,
}

fn gcd(a: i128, b: i128) -> i128 {
    let (mut a, mut b) = (a.abs(), b.abs());
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

impl Q {
    fn new(n: i128, d: i128) -> Q {
        assert!(d != 0, "zero denominator");
        if n == 0 {
            return Q { n: 0, d: 1 };
        }
        let g = gcd(n, d);
        let s = if d < 0 { -1 } else { 1 };
        Q { n: s * n / g, d: s * d / g }
    }
    fn int(n: i128) -> Q {
        Q { n, d: 1 }
    }
    fn zero() -> Q {
        Q { n: 0, d: 1 }
    }
    fn is_zero(self) -> bool {
        self.n == 0
    }
}
impl Add for Q {
    type Output = Q;
    fn add(self, o: Q) -> Q {
        Q::new(self.n * o.d + o.n * self.d, self.d * o.d)
    }
}
impl Neg for Q {
    type Output = Q;
    fn neg(self) -> Q {
        Q { n: -self.n, d: self.d }
    }
}
impl Sub for Q {
    type Output = Q;
    fn sub(self, o: Q) -> Q {
        self + (-o)
    }
}
impl Mul for Q {
    type Output = Q;
    fn mul(self, o: Q) -> Q {
        Q::new(self.n * o.n, self.d * o.d)
    }
}
impl Div for Q {
    type Output = Q;
    fn div(self, o: Q) -> Q {
        assert!(o.n != 0, "division by zero");
        Q::new(self.n * o.d, self.d * o.n)
    }
}
impl std::fmt::Display for Q {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        if self.d == 1 {
            write!(f, "{}", self.n)
        } else {
            write!(f, "{}/{}", self.n, self.d)
        }
    }
}

const METRIC: [i128; 4] = [1, -1, -1, -1];
fn gq(i: usize) -> Q {
    Q::int(METRIC[i])
}
fn ix(a: usize, b: usize, c: usize) -> usize {
    16 * a + 4 * b + c
}

static FAILURES: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
fn check(label: &str, ok: bool) {
    println!("[{}] {}", if ok { "PASS" } else { "FAIL" }, label);
    if !ok {
        FAILURES.fetch_add(1, std::sync::atomic::Ordering::SeqCst);
    }
}

// ---------------------------------------------------------------- linear algebra over Q
fn rref(mut m: Vec<Vec<Q>>) -> (Vec<Vec<Q>>, Vec<usize>) {
    let rows = m.len();
    if rows == 0 {
        return (m, vec![]);
    }
    let cols = m[0].len();
    let mut r = 0;
    let mut pivots = vec![];
    for c in 0..cols {
        if r == rows {
            break;
        }
        let piv = (r..rows).find(|&i| !m[i][c].is_zero());
        if let Some(p) = piv {
            m.swap(r, p);
            let pv = m[r][c];
            for j in 0..cols {
                m[r][j] = m[r][j] / pv;
            }
            for i in 0..rows {
                if i != r && !m[i][c].is_zero() {
                    let f = m[i][c];
                    for j in 0..cols {
                        let v = m[r][j];
                        m[i][j] = m[i][j] - f * v;
                    }
                }
            }
            pivots.push(c);
            r += 1;
        }
    }
    (m, pivots)
}

fn rank(m: Vec<Vec<Q>>) -> usize {
    rref(m).1.len()
}

/// Basis of the kernel of m (rows x cols).
fn nullspace(m: Vec<Vec<Q>>, cols: usize) -> Vec<Vec<Q>> {
    let (r, pivots) = if m.is_empty() { (vec![], vec![]) } else { rref(m) };
    let free: Vec<usize> = (0..cols).filter(|c| !pivots.contains(c)).collect();
    let mut basis = vec![];
    for &f in &free {
        let mut v = vec![Q::zero(); cols];
        v[f] = Q::int(1);
        for (i, &pc) in pivots.iter().enumerate() {
            v[pc] = -r[i][f];
        }
        basis.push(v);
    }
    basis
}

// ---------------------------------------------------------------- Part A: the projection Pi
fn antisym12(x: &[Q]) -> Vec<Q> {
    let mut y = vec![Q::zero(); 64];
    for a in 0..4 {
        for b in 0..4 {
            for c in 0..4 {
                y[ix(a, b, c)] = (x[ix(a, b, c)] - x[ix(b, a, c)]) * Q::new(1, 2);
            }
        }
    }
    y
}
/// t_b = g^{ac} X_{abc}
fn trace13(x: &[Q]) -> Vec<Q> {
    let mut t = vec![Q::zero(); 4];
    for b in 0..4 {
        for a in 0..4 {
            t[b] = t[b] + gq(a) * x[ix(a, b, a)];
        }
    }
    t
}
/// (g_ac v_b - g_bc v_a); its trace is 3 v_b.
fn pure_trace(v: &[Q]) -> Vec<Q> {
    let mut y = vec![Q::zero(); 64];
    for a in 0..4 {
        for b in 0..4 {
            for c in 0..4 {
                let mut s = Q::zero();
                if a == c {
                    s = s + gq(a) * v[b];
                }
                if b == c {
                    s = s - gq(b) * v[a];
                }
                y[ix(a, b, c)] = s;
            }
        }
    }
    y
}
/// totally antisymmetric part
fn alt(x: &[Q]) -> Vec<Q> {
    let mut y = vec![Q::zero(); 64];
    for a in 0..4 {
        for b in 0..4 {
            for c in 0..4 {
                let s = x[ix(a, b, c)] + x[ix(b, c, a)] + x[ix(c, a, b)]
                    - x[ix(b, a, c)]
                    - x[ix(a, c, b)]
                    - x[ix(c, b, a)];
                y[ix(a, b, c)] = s * Q::new(1, 6);
            }
        }
    }
    y
}
fn proj(x: &[Q]) -> Vec<Q> {
    let y = antisym12(x);
    let t = trace13(&y);
    let pt = pure_trace(&t);
    let al = alt(&y);
    (0..64).map(|i| y[i] - pt[i] * Q::new(1, 3) - al[i]).collect()
}
/// <X,Y> = X^{abc} Y_{abc}
fn pair3(x: &[Q], y: &[Q]) -> Q {
    let mut s = Q::zero();
    for a in 0..4 {
        for b in 0..4 {
            for c in 0..4 {
                s = s + gq(a) * gq(b) * gq(c) * x[ix(a, b, c)] * y[ix(a, b, c)];
            }
        }
    }
    s
}
fn all_zero(x: &[Q]) -> bool {
    x.iter().all(|q| q.is_zero())
}
/// deterministic small-integer pseudo-random sequence
struct Lcg(u64);
impl Lcg {
    fn next(&mut self) -> i128 {
        self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        ((self.0 >> 33) % 11) as i128 - 5
    }
}

fn pi_matrix() -> Vec<Vec<Q>> {
    // column j = proj(e_j); stored as m[i][j]
    let mut m = vec![vec![Q::zero(); 64]; 64];
    for j in 0..64 {
        let mut e = vec![Q::zero(); 64];
        e[j] = Q::int(1);
        let p = proj(&e);
        for i in 0..64 {
            m[i][j] = p[i];
        }
    }
    m
}

fn part_a() {
    println!("== Part A: the projection Pi of (7.1)");
    let m = pi_matrix();
    // Pi^2 = Pi
    let mut sq_ok = true;
    for i in 0..64 {
        for j in 0..64 {
            let mut s = Q::zero();
            for k in 0..64 {
                if !m[i][k].is_zero() && !m[k][j].is_zero() {
                    s = s + m[i][k] * m[k][j];
                }
            }
            if s != m[i][j] {
                sq_ok = false;
            }
        }
    }
    check("A1 Pi^2 = Pi", sq_ok);
    let r = rank(m.clone());
    println!("     rank Pi = {}", r);
    check("A2 rank Pi = 16 (the (1/2,3/2)+(3/2,1/2) hook)", r == 16);
    // symmetry: w_i Pi_ij = Pi_ji w_j, with w the pairing weights
    let w = |i: usize| gq(i / 16) * gq((i / 4) % 4) * gq(i % 4);
    let mut sym_ok = true;
    for i in 0..64 {
        for j in 0..64 {
            if w(i) * m[i][j] != m[j][i] * w(j) {
                sym_ok = false;
            }
        }
    }
    check("A3 Pi is symmetric for the Minkowski pairing: <X,Pi Y> = <Pi X,Y>", sym_ok);
    // Pi kills v_a g_bc (trace of T) and k_a k_b k_c
    let mut rng = Lcg(20261220);
    let mut kill_trace = true;
    let mut kill_sym = true;
    let mut kill_impr = true;
    for _ in 0..20 {
        let v: Vec<Q> = (0..4).map(|_| Q::int(rng.next())).collect();
        let k: Vec<Q> = (0..4).map(|_| Q::int(rng.next())).collect();
        let mut x = vec![Q::zero(); 64];
        let mut y = vec![Q::zero(); 64];
        let mut z = vec![Q::zero(); 64];
        let k2 = (0..4).fold(Q::zero(), |s, i| s + gq(i) * k[i] * k[i]);
        for a in 0..4 {
            for b in 0..4 {
                for c in 0..4 {
                    let gbc = if b == c { gq(b) } else { Q::zero() };
                    x[ix(a, b, c)] = v[a] * gbc;
                    y[ix(a, b, c)] = k[a] * k[b] * k[c];
                    // derivative of an improvement term: k_a (k_b k_c - g_bc k^2)
                    z[ix(a, b, c)] = k[a] * (k[b] * k[c] - gbc * k2);
                }
            }
        }
        kill_trace &= all_zero(&proj(&x));
        kill_sym &= all_zero(&proj(&y));
        kill_impr &= all_zero(&proj(&z));
    }
    check("A4 Pi(v_a g_bc) = 0: D = Pi dT does not see the trace of T", kill_trace);
    check("A5 Pi(k_a k_b k_c) = 0", kill_sym);
    check("A6 Pi(k_a (k_b k_c - g_bc k^2)) = 0: D is blind to improvement terms", kill_impr);
}

// ---------------------------------------------------------------- Part B: polynomial calculus
type Key = (u8, [u8; 4]); // (order j of theta^{(j)}(t), exponents of t,x,y,z)
#[derive(Clone, Debug, Default, PartialEq)]
struct Poly(BTreeMap<Key, Q>);
impl Poly {
    fn zero() -> Poly {
        Poly(BTreeMap::new())
    }
    fn add_term(&mut self, k: Key, c: Q) {
        if c.is_zero() {
            return;
        }
        let cur = self.0.get(&k).copied().unwrap_or(Q::zero());
        let nv = cur + c;
        if nv.is_zero() {
            self.0.remove(&k);
        } else {
            self.0.insert(k, nv);
        }
    }
    fn add(&self, o: &Poly) -> Poly {
        let mut r = self.clone();
        for (k, c) in &o.0 {
            r.add_term(*k, *c);
        }
        r
    }
    fn scale(&self, s: Q) -> Poly {
        let mut r = Poly::zero();
        for (k, c) in &self.0 {
            r.add_term(*k, *c * s);
        }
        r
    }
    fn sub(&self, o: &Poly) -> Poly {
        self.add(&o.scale(Q::int(-1)))
    }
    /// d/dx^mu with theta = theta(t): d_0 theta^{(j)} = theta^{(j+1)}
    fn deriv(&self, mu: usize) -> Poly {
        let mut r = Poly::zero();
        for (&(j, e), &c) in &self.0 {
            if e[mu] > 0 {
                let mut e2 = e;
                e2[mu] -= 1;
                r.add_term((j, e2), c * Q::int(e[mu] as i128));
            }
            if mu == 0 {
                r.add_term((j + 1, e), c);
            }
        }
        r
    }
    fn is_zero(&self) -> bool {
        self.0.is_empty()
    }
    /// theta = 1, all derivatives of theta = 0 (the future of the step)
    fn future(&self) -> Poly {
        let mut r = Poly::zero();
        for (&(j, e), &c) in &self.0 {
            if j == 0 {
                r.add_term((0, e), c);
            }
        }
        r
    }
    fn eval(&self, pt: &[Q; 4], th: &[Q]) -> Q {
        let mut s = Q::zero();
        for (&(j, e), &c) in &self.0 {
            let mut v = c * th[j as usize];
            for mu in 0..4 {
                for _ in 0..e[mu] {
                    v = v * pt[mu];
                }
            }
            s = s + v;
        }
        s
    }
}

fn part_b() {
    println!("== Part B: the test tensor (E.1)-(E.2), R = 1, a = basis covectors");
    let mut x2 = Poly::zero(); // x^2 = t^2 - x^2 - y^2 - z^2, times theta
    x2.add_term((0, [2, 0, 0, 0]), Q::int(1));
    x2.add_term((0, [0, 2, 0, 0]), Q::int(-1));
    x2.add_term((0, [0, 0, 2, 0]), Q::int(-1));
    x2.add_term((0, [0, 0, 0, 2]), Q::int(-1));
    let pim = pi_matrix();
    let mut ok = [true; 12];
    for s in 0..4 {
        // V_nu = (1/6) x^2 a_nu theta, a_nu = delta_{nu s}
        let v: Vec<Poly> = (0..4)
            .map(|nu| if nu == s { x2.scale(Q::new(1, 6)) } else { Poly::zero() })
            .collect();
        let bt: Vec<Vec<Poly>> = (0..4)
            .map(|a| (0..4).map(|b| v[b].deriv(a).sub(&v[a].deriv(b))).collect())
            .collect();
        let w: Vec<Poly> = (0..4)
            .map(|b| (0..4).fold(Poly::zero(), |acc, a| acc.add(&bt[a][b].deriv(a).scale(gq(a)))))
            .collect();
        let mut c = vec![Poly::zero(); 64];
        for a in 0..4 {
            for b in 0..4 {
                for cc in 0..4 {
                    let mut e = bt[a][b].deriv(cc).scale(Q::int(3));
                    if a == cc {
                        e = e.sub(&w[b].scale(gq(a)));
                    }
                    if b == cc {
                        e = e.add(&w[a].scale(gq(b)));
                    }
                    c[ix(a, b, cc)] = e.scale(Q::new(1, 2));
                }
            }
        }
        // B1 antisymmetry
        for a in 0..4 {
            for b in 0..4 {
                for cc in 0..4 {
                    if !c[ix(a, b, cc)].add(&c[ix(b, a, cc)]).is_zero() {
                        ok[0] = false;
                    }
                }
            }
        }
        // B2 traceless g^{ac} C_abc = 0
        for b in 0..4 {
            let t = (0..4).fold(Poly::zero(), |acc, a| acc.add(&c[ix(a, b, a)].scale(gq(a))));
            if !t.is_zero() {
                ok[1] = false;
            }
        }
        // B3 Pi C = C, componentwise with the matrix of Part A
        for i in 0..64 {
            let mut pc = Poly::zero();
            for j in 0..64 {
                if !pim[i][j].is_zero() {
                    pc = pc.add(&c[j].scale(pim[i][j]));
                }
            }
            if pc != c[i] {
                ok[2] = false;
            }
        }
        // B4 d^a C_abc = d_c w_b ; B5 d^c C_abc = box B_ab = d_a w_b - d_b w_a
        for b in 0..4 {
            for cc in 0..4 {
                let div1 = (0..4).fold(Poly::zero(), |acc, a| acc.add(&c[ix(a, b, cc)].deriv(a).scale(gq(a))));
                if div1 != w[b].deriv(cc) {
                    ok[3] = false;
                }
            }
        }
        for a in 0..4 {
            for b in 0..4 {
                let div3 = (0..4).fold(Poly::zero(), |acc, cc| acc.add(&c[ix(a, b, cc)].deriv(cc).scale(gq(cc))));
                let boxb = (0..4).fold(Poly::zero(), |acc, cc| acc.add(&bt[a][b].deriv(cc).deriv(cc).scale(gq(cc))));
                let dw = w[b].deriv(a).sub(&w[a].deriv(b));
                if div3 != dw || boxb != dw {
                    ok[4] = false;
                }
            }
        }
        // B6 C has no theta^{(0)} term: support in the time slab where theta' or theta'' != 0
        for i in 0..64 {
            if c[i].0.keys().any(|&(j, _)| j == 0) {
                ok[5] = false;
            }
        }
        // B7 w_b - a_b theta has no theta^{(0)} term
        for b in 0..4 {
            let mut d = w[b].clone();
            if b == s {
                d.add_term((0, [0, 0, 0, 0]), Q::int(-1));
            }
            if d.0.keys().any(|&(j, _)| j == 0) {
                ok[6] = false;
            }
        }
        // B8 homogeneity: every term of C and of w has polynomial degree = theta order,
        //    so with theta(t/R) restored C and w are functions of x/R with no extra power of R.
        for p in c.iter().chain(w.iter()) {
            for &(j, e) in p.0.keys() {
                let deg: u8 = e.iter().sum();
                if deg != j {
                    ok[7] = false;
                }
            }
        }
        // B9 future: C = 0, w = a
        for i in 0..64 {
            if !c[i].future().is_zero() {
                ok[8] = false;
            }
        }
        for b in 0..4 {
            let mut expect = Poly::zero();
            if b == s {
                expect.add_term((0, [0, 0, 0, 0]), Q::int(1));
            }
            if w[b].future() != expect {
                ok[9] = false;
            }
        }
        // B10 <C, Pi X> = <C, X> and <C, X> = <C, Pi X> for random X at sample points,
        //     with arbitrary rational values of theta and its derivatives
        let mut rng = Lcg(77 + s as u64);
        for _ in 0..6 {
            let pt = [Q::int(rng.next()), Q::int(rng.next()), Q::int(rng.next()), Q::int(rng.next())];
            let th: Vec<Q> = (0..6).map(|_| Q::new(rng.next(), 7)).collect();
            let cv: Vec<Q> = c.iter().map(|p| p.eval(&pt, &th)).collect();
            let xr: Vec<Q> = (0..64).map(|_| Q::int(rng.next())).collect();
            if pair3(&cv, &proj(&xr)) != pair3(&cv, &xr) {
                ok[10] = false;
            }
        }
        // B11 C is not identically zero (the test is nontrivial)
        if c.iter().all(|p| p.is_zero()) {
            ok[11] = false;
        }
    }
    check("B1 C_abc = -C_bac", ok[0]);
    check("B2 g^{ac} C_abc = 0", ok[1]);
    check("B3 Pi C = C", ok[2]);
    check("B4 d^a C_abc = d_c w_b   (first identity of (E.2))", ok[3]);
    check("B5 d^c C_abc = box B_ab = d_a w_b - d_b w_a   (second identity of (E.2))", ok[4]);
    check("B6 C involves only theta', theta'', ... (compact time support |t| <= R)", ok[5]);
    check("B7 w - a theta involves only theta', theta'', ... (compact time support)", ok[6]);
    check("B8 C and w are functions of x/R (degree = theta order in every term)", ok[7]);
    check("B9 future of the step: C = 0, w = a", ok[8] && ok[9]);
    check("B10 <C, Pi X> = <C, X> at sample points (so trace of T irrelevant)", ok[10]);
    check("B11 C is not identically zero", ok[11]);
    // negative control: with 2 in place of 3 in (E.1) the tensor is no longer traceless
    let v0: Vec<Poly> = (0..4).map(|nu| if nu == 0 { x2.scale(Q::new(1, 6)) } else { Poly::zero() }).collect();
    let b0: Vec<Vec<Poly>> = (0..4)
        .map(|a| (0..4).map(|b| v0[b].deriv(a).sub(&v0[a].deriv(b))).collect())
        .collect();
    let w0: Vec<Poly> = (0..4)
        .map(|b| (0..4).fold(Poly::zero(), |acc, a| acc.add(&b0[a][b].deriv(a).scale(gq(a)))))
        .collect();
    let mut bad_trace = false;
    for b in 0..4 {
        let mut t = Poly::zero();
        for a in 0..4 {
            // C'_aba = (1/2)(2 d_a B_ab - g_aa w_b + g_ba w_a), contracted with g^{aa}
            let mut e = b0[a][b].deriv(a).scale(Q::int(2));
            e = e.sub(&w0[b].scale(gq(a)));
            if b == a {
                e = e.add(&w0[a].scale(gq(b)));
            }
            t = t.add(&e.scale(Q::new(1, 2)).scale(gq(a)));
        }
        if !t.is_zero() {
            bad_trace = true;
        }
    }
    check("B12 control: coefficient 2 instead of 3 in (E.1) is detected (trace != 0)", bad_trace);
}

// ---------------------------------------------------------------- Part C: comparators
fn lower(p: [i128; 4]) -> Vec<Q> {
    (0..4).map(|i| gq(i) * Q::int(p[i])).collect()
}
fn dot_l(p: &[Q], q: &[Q]) -> Q {
    (0..4).fold(Q::zero(), |s, i| s + gq(i) * p[i] * q[i])
}
fn outer3(k: &[Q], m: &[Vec<Q>]) -> Vec<Q> {
    let mut x = vec![Q::zero(); 64];
    for a in 0..4 {
        for b in 0..4 {
            for c in 0..4 {
                x[ix(a, b, c)] = k[a] * m[b][c];
            }
        }
    }
    x
}
fn conserved(k: &[Q], m: &[Vec<Q>]) -> bool {
    (0..4).all(|c| (0..4).fold(Q::zero(), |s, b| s + gq(b) * k[b] * m[b][c]).is_zero())
}
fn trace2(m: &[Vec<Q>]) -> Q {
    (0..4).fold(Q::zero(), |s, b| s + gq(b) * m[b][b])
}
fn euclid_norm2(x: &[Q]) -> Q {
    x.iter().fold(Q::zero(), |s, &q| s + q * q)
}

fn scalar_amp(p1: &[Q], p2: &[Q], xi: Q) -> Vec<Vec<Q>> {
    // <p1 p2| T_bc(0) |0> up to an overall constant, for
    // T = d phi d phi - (1/2) g (d phi)^2 - xi (d d - g box) phi^2
    let k: Vec<Q> = (0..4).map(|i| p1[i] + p2[i]).collect();
    let pp = dot_l(p1, p2);
    let k2 = dot_l(&k, &k);
    let mut m = vec![vec![Q::zero(); 4]; 4];
    for b in 0..4 {
        for c in 0..4 {
            let gbc = if b == c { gq(b) } else { Q::zero() };
            m[b][c] = -(p1[b] * p2[c] + p2[b] * p1[c]) + gbc * pp
                - xi * (Q::int(-2) * k[b] * k[c] + Q::int(2) * gbc * k2);
        }
    }
    m
}

fn maxwell_amp(p1: &[Q], e1: &[Q], p2: &[Q], e2: &[Q]) -> Vec<Vec<Q>> {
    // F_i = p_i ^ e_i ; T(F1,F2) = F1_{bl} F2_c^l + F2_{bl} F1_c^l - (1/2) g_bc F1.F2
    let f = |p: &[Q], e: &[Q]| -> Vec<Vec<Q>> {
        (0..4).map(|m| (0..4).map(|n| p[m] * e[n] - p[n] * e[m]).collect()).collect()
    };
    let f1 = f(p1, e1);
    let f2 = f(p2, e2);
    let mut ff = Q::zero();
    for a in 0..4 {
        for b in 0..4 {
            ff = ff + gq(a) * gq(b) * f1[a][b] * f2[a][b];
        }
    }
    let mut t = vec![vec![Q::zero(); 4]; 4];
    for b in 0..4 {
        for c in 0..4 {
            let mut s = Q::zero();
            for l in 0..4 {
                s = s + gq(l) * (f1[b][l] * f2[c][l] + f2[b][l] * f1[c][l]);
            }
            let gbc = if b == c { gq(b) } else { Q::zero() };
            t[b][c] = s - Q::new(1, 2) * gbc * ff;
        }
    }
    t
}

fn part_c() {
    println!("== Part C: free massless comparators (vacuum-to-two-particle amplitudes of D)");
    // integer null momenta (contravariant components)
    let moms: [[i128; 4]; 4] = [[3, 1, 2, 2], [7, 2, -3, 6], [9, -4, 4, 7], [9, 1, 4, 8]];
    for m in &moms {
        assert_eq!(m[0] * m[0], m[1] * m[1] + m[2] * m[2] + m[3] * m[3]);
    }
    let mut ok = [true; 8];
    let mut witness = Q::zero();
    for i in 0..moms.len() {
        for j in (i + 1)..moms.len() {
            let p1 = lower(moms[i]);
            let p2 = lower(moms[j]);
            let k: Vec<Q> = (0..4).map(|a| p1[a] + p2[a]).collect();
            let pp = dot_l(&p1, &p2);
            let mc = scalar_amp(&p1, &p2, Q::zero());
            let mi = scalar_amp(&p1, &p2, Q::new(1, 6));
            ok[0] &= conserved(&k, &mc) && conserved(&k, &mi);
            ok[1] &= trace2(&mc) == Q::int(2) * pp && trace2(&mi).is_zero() && !pp.is_zero();
            let dc = proj(&outer3(&k, &mc));
            let di = proj(&outer3(&k, &mi));
            ok[2] &= dc == di;
            // closed form: -(1/2) Pi((p1^p2)_ab (p1-p2)_c)
            let mut wedge = vec![Q::zero(); 64];
            for a in 0..4 {
                for b in 0..4 {
                    for c in 0..4 {
                        wedge[ix(a, b, c)] = (p1[a] * p2[b] - p1[b] * p2[a]) * (p1[c] - p2[c]);
                    }
                }
            }
            let cf: Vec<Q> = proj(&wedge).iter().map(|&q| q * Q::new(-1, 2)).collect();
            ok[3] &= dc == cf;
            ok[4] &= !all_zero(&dc);
            if i == 0 && j == 1 {
                witness = euclid_norm2(&dc);
            }
        }
    }
    check("C1 scalar: two-particle amplitude of T is conserved (canonical and improved)", ok[0]);
    check("C2 scalar: trace = 2 p1.p2 (canonical), 0 (improved, xi = 1/6)", ok[1]);
    check("C3 scalar: D amplitude identical for canonical and improved T", ok[2]);
    check("C4 scalar: Pi dT amplitude = -(1/2) Pi((p1^p2)(p1-p2))", ok[3]);
    check("C5 scalar: D amplitude nonzero for every non-collinear pair", ok[4]);
    {
        // negative control: dropping the metric term of T breaks conservation
        let p1 = lower(moms[0]);
        let p2 = lower(moms[1]);
        let k: Vec<Q> = (0..4).map(|a| p1[a] + p2[a]).collect();
        let bad: Vec<Vec<Q>> = (0..4)
            .map(|b| (0..4).map(|c| -(p1[b] * p2[c] + p2[b] * p1[c])).collect())
            .collect();
        check("C9 control: T without its metric term is detected as not conserved", !conserved(&k, &bad));
        // collinear control: p2 = 3 p1 gives p1^p2 = 0 and a vanishing D amplitude
        let p3: Vec<Q> = p1.iter().map(|&q| q * Q::int(3)).collect();
        let k3: Vec<Q> = (0..4).map(|a| p1[a] + p3[a]).collect();
        let dcol = proj(&outer3(&k3, &scalar_amp(&p1, &p3, Q::zero())));
        check("C10 control: collinear pair (null total momentum) gives D amplitude 0", all_zero(&dcol));
    }
    println!("     witness: Euclidean sum of squares of D components, pair (0,1) = {}", witness);
    // Maxwell: polarizations orthogonal to the momenta (contravariant components)
    let p = [[3i128, 1, 2, 2], [7, 2, -3, 6]];
    let eps = [[[0i128, 2, -1, 0], [0, 0, 1, -1]], [[0, 3, 2, 0], [0, 3, 0, -1]]];
    let mut mok = [true; 3];
    let mut mwit = Q::zero();
    for a in 0..2 {
        for b in 0..2 {
            let p1 = lower(p[0]);
            let p2 = lower(p[1]);
            let e1 = lower(eps[0][a]);
            let e2 = lower(eps[1][b]);
            assert!(dot_l(&p1, &e1).is_zero() && dot_l(&p2, &e2).is_zero());
            let k: Vec<Q> = (0..4).map(|i| p1[i] + p2[i]).collect();
            let t = maxwell_amp(&p1, &e1, &p2, &e2);
            mok[0] &= conserved(&k, &t);
            mok[1] &= trace2(&t).is_zero();
            let d = proj(&outer3(&k, &t));
            mok[2] &= !all_zero(&d);
            if a == 0 && b == 0 {
                mwit = euclid_norm2(&d);
            }
        }
    }
    check("C6 Maxwell: two-photon amplitude of T is conserved", mok[0]);
    check("C7 Maxwell: two-photon amplitude of T is traceless", mok[1]);
    check("C8 Maxwell: D amplitude nonzero for all four polarization pairs", mok[2]);
    println!("     witness: Euclidean sum of squares of D components, first pair = {}", mwit);
}

// ---------------------------------------------------------------- Part D: null rotations
fn matmul(a: &[Vec<Q>], b: &[Vec<Q>]) -> Vec<Vec<Q>> {
    let n = a.len();
    (0..n)
        .map(|i| (0..n).map(|j| (0..n).fold(Q::zero(), |s, k| s + a[i][k] * b[k][j])).collect())
        .collect()
}
fn transpose(a: &[Vec<Q>]) -> Vec<Vec<Q>> {
    let n = a.len();
    (0..n).map(|i| (0..n).map(|j| a[j][i]).collect()).collect()
}
fn madd(a: &[Vec<Q>], b: &[Vec<Q>], s: Q) -> Vec<Vec<Q>> {
    let n = a.len();
    (0..n).map(|i| (0..n).map(|j| a[i][j] + s * b[i][j]).collect()).collect()
}

fn part_d() {
    println!("== Part D: invariants of the null rotations fixing p = (1,0,0,1)");
    // Lorentz generators on contravariant vectors: (L_rs)^m_n = d^m_r g_sn - d^m_s g_rn
    let mut gens = vec![];
    for r in 0..4 {
        for s in (r + 1)..4 {
            let mut m = vec![vec![Q::zero(); 4]; 4];
            for mu in 0..4 {
                for nu in 0..4 {
                    let mut v = Q::zero();
                    if mu == r && nu == s {
                        v = v + gq(s);
                    }
                    if mu == s && nu == r {
                        v = v - gq(r);
                    }
                    m[mu][nu] = v;
                }
            }
            gens.push(m);
        }
    }
    let p = [Q::int(1), Q::zero(), Q::zero(), Q::int(1)];
    // stabilizer: sum_k c_k L_k p = 0
    let a: Vec<Vec<Q>> = (0..4)
        .map(|mu| gens.iter().map(|g| (0..4).fold(Q::zero(), |s, nu| s + g[mu][nu] * p[nu])).collect())
        .collect();
    let stab_coeffs = nullspace(a, 6);
    check("D1 stabilizer of p in so(1,3) has dimension 3", stab_coeffs.len() == 3);
    let stab: Vec<Vec<Vec<Q>>> = stab_coeffs
        .iter()
        .map(|c| {
            let mut m = vec![vec![Q::zero(); 4]; 4];
            for (k, g) in gens.iter().enumerate() {
                m = madd(&m, g, c[k]);
            }
            m
        })
        .collect();
    // null rotations = derived algebra [stab, stab]
    let mut comm = vec![];
    for i in 0..3 {
        for j in (i + 1)..3 {
            let c = madd(&matmul(&stab[i], &stab[j]), &matmul(&stab[j], &stab[i]), Q::int(-1));
            comm.push(c);
        }
    }
    let flat: Vec<Vec<Q>> = comm.iter().map(|m| m.iter().flatten().copied().collect()).collect();
    let (rr, piv) = rref(flat);
    let nnull = piv.len();
    check("D2 null rotations [stab,stab] span dimension 2", nnull == 2);
    let nulls: Vec<Vec<Vec<Q>>> = (0..nnull)
        .map(|i| (0..4).map(|mu| (0..4).map(|nu| rr[i][4 * mu + nu]).collect()).collect())
        .collect();
    let nil_ok = nulls.iter().all(|n| {
        let n3 = matmul(&matmul(n, n), n);
        n3.iter().flatten().all(|q| q.is_zero())
    });
    check("D3 null rotations are nilpotent on vectors (N^3 = 0)", nil_ok);
    // invariants on V
    let mut rows = vec![];
    for n in &nulls {
        for mu in 0..4 {
            rows.push(n[mu].clone());
        }
    }
    let kv = nullspace(rows, 4);
    let p_in = kv.len() == 1 && (kv[0][1].is_zero() && kv[0][2].is_zero() && kv[0][0] == kv[0][3]);
    check("D4 null-rotation invariant vectors = span{p}", p_in);
    // symmetric and antisymmetric two-tensors S^{mn}: X.S = X S + S X^T
    for (name, sym) in [("symmetric", true), ("antisymmetric", false)] {
        let mut basis = vec![];
        for mu in 0..4 {
            for nu in mu..4 {
                if !sym && mu == nu {
                    continue;
                }
                let mut s = vec![vec![Q::zero(); 4]; 4];
                s[mu][nu] = Q::int(1);
                if mu != nu {
                    s[nu][mu] = if sym { Q::int(1) } else { Q::int(-1) };
                }
                basis.push(s);
            }
        }
        let nb = basis.len();
        let mut rows = vec![vec![Q::zero(); nb]; 32];
        for (ni, n) in nulls.iter().enumerate() {
            for (bi, s) in basis.iter().enumerate() {
                let act = madd(&matmul(n, s), &matmul(s, &transpose(n)), Q::int(1));
                for mu in 0..4 {
                    for nu in 0..4 {
                        rows[16 * ni + 4 * mu + nu][bi] = act[mu][nu];
                    }
                }
            }
        }
        let k = nullspace(rows, nb);
        println!("     invariant {} two-tensors: dimension {}", name, k.len());
        if sym {
            // check p p^T and g^{-1} = diag(1,-1,-1,-1) are invariant
            let inv = |s: &Vec<Vec<Q>>| {
                nulls.iter().all(|n| {
                    madd(&matmul(n, s), &matmul(s, &transpose(n)), Q::int(1)).iter().flatten().all(|q| q.is_zero())
                })
            };
            let pp: Vec<Vec<Q>> = (0..4).map(|i| (0..4).map(|j| p[i] * p[j]).collect()).collect();
            let gi: Vec<Vec<Q>> = (0..4)
                .map(|i| (0..4).map(|j| if i == j { gq(i) } else { Q::zero() }).collect())
                .collect();
            check(
                "D5 invariant symmetric two-tensors = span{p p, g^-1} (dimension 2)",
                k.len() == 2 && inv(&pp) && inv(&gi),
            );
            // conservation p_m S^{mn} = 0 on a p p + b g^{-1}: (p.p) a p^n + b p^n = b p^n
            let pl = lower([1, 0, 0, 1]);
            let cons_g = (0..4).map(|nn| (0..4).fold(Q::zero(), |s, m| s + pl[m] * gi[m][nn])).collect::<Vec<_>>();
            check("D6 conservation removes g^-1 (p_m g^{mn} = p^n != 0)", !cons_g.iter().all(|q| q.is_zero()));
        } else {
            check("D7 invariant two-forms have dimension 2 (p^e1, p^e2: Maxwell-type)", k.len() == 2);
        }
    }
}

// ---------------------------------------------------------------- Part E: exponents of (E.5)
fn pow2(e: i32) -> Q {
    if e >= 0 {
        Q::int(1i128 << e)
    } else {
        Q::new(1, 1i128 << (-e))
    }
}

fn part_e() {
    println!("== Part E: exponent arithmetic of (E.4)-(E.5) and (7.5)");
    // E_n = (e/2)(1 + 2^-n) in units of e; h_n = E_n - E_{n+1}; R_n = L 2^{2n}/e
    let mut ok = true;
    for n in 0..20 {
        let en = Q::new(1, 2) * (Q::int(1) + pow2(-n));
        let en1 = Q::new(1, 2) * (Q::int(1) + pow2(-(n + 1)));
        let hn = en - en1;
        ok &= hn == pow2(-n - 2);
        // R_n h_n / L = 2^{2n} * 2^{-n-2} = 2^{n-2}
        ok &= pow2(2 * n) * hn == pow2(n - 2);
    }
    check("E1 h_n = e 2^{-n-2} and R_n h_n = L 2^{n-2}", ok);
    // low-energy commutator term: R_n^4 B(E_n)^2 / e^6 = L^4 2^{8n} b_n^2:
    // powers of e: -4 (from R^4) + 10 (from B^2 = e^10 b^2) - 6 = 0
    check("E2 powers of e in R_n^4 B(E_n)^2 / e^6 cancel", -4 + 10 - 6 == 0);
    // (7.5): b <~ s^{3/2} + g/s, optimum s = g^{2/5}, b <~ g^{3/5}; with g <~ b^2: b <~ b^{6/5}
    let s_exp = Q::new(2, 5);
    let lhs = Q::new(3, 2) * s_exp; // s^{3/2} at s = g^{2/5}
    let rhs = Q::int(1) - s_exp; // g/s
    check("E3 at s = g^{2/5}: s^{3/2} and g/s are both g^{3/5}", lhs == Q::new(3, 5) && rhs == Q::new(3, 5));
    check("E4 composite exponent 2 * 3/5 = 6/5 > 1 (superlinear)", Q::int(2) * Q::new(3, 5) == Q::new(6, 5));
    // induction b_n <= c0 L^-12 2^-25n, first term C L^{12/5} 2^{24n/5} b_n^{6/5}
    let l_exp = Q::new(12, 5) + Q::new(6, 5) * Q::int(-12);
    let n_exp = Q::new(24, 5) + Q::new(6, 5) * Q::int(-25);
    println!("     first term: L exponent {}, 2^n exponent {}", l_exp, n_exp);
    check("E5 first term = C c0^{6/5} L^-12 2^{-126 n/5} (paper's display)", l_exp == Q::int(-12) && n_exp == Q::new(-126, 5));
    check("E6 -126/5 < -25: the first term closes the induction for small c0", n_exp.n * 1 < -25 * n_exp.d);
    // second term C_N L^{(12-3N)/5} 2^{(24-3N)n/5} <= (1/2) c0 L^-12 2^{-25(n+1)}
    let mut nmin = 0;
    for nn in 1..200i128 {
        let two = Q::new(24 - 3 * nn, 5);
        let ell = Q::new(12 - 3 * nn, 5) + Q::int(12);
        if two.n <= -25 * two.d && ell.n < 0 {
            nmin = nn;
            break;
        }
    }
    println!("     smallest integer N for the second term: {}", nmin);
    check("E7 second term closes for N >= 50; the paper's N > max(55, 2m) suffices", nmin == 50);
}

fn main() {
    part_a();
    part_b();
    part_c();
    part_d();
    part_e();
    let f = FAILURES.load(std::sync::atomic::Ordering::SeqCst);
    println!("== failures: {}", f);
    if f > 0 {
        std::process::exit(1);
    }
}
