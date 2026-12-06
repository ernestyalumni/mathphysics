//! Quaternions, 3x3 matrices and the multilinear parameter ring.
//!
//! `TR<R>` is `R[t1,t2,t3,t4]/(t1^2,...,t4^2)`: an element is a list of 16 coefficients
//! indexed by subsets `S` of `{1,2,3,4}` (bit `r-1` of the index set means `t_r` occurs).
//! The coefficient of `t_1 t_2 t_3 t_4` of `f(t_1 A_1 + ... + t_4 A_4)` is the mixed
//! derivative `D_{1234} f`, and likewise for every subset. The `t_r` commute with
//! everything, so `R` may be non-commutative (quaternions, matrices); products keep the
//! order of the factors. An element with zero constant term is nilpotent of order five,
//! so `exp` and `log` below are exact finite sums.
use crate::field::{q, Ring, Q};

pub const ALL: usize = 15;

/// Index of the subset given as a list of parameter numbers `1..=4`.
pub fn mask(rs: &[usize]) -> usize {
    rs.iter().map(|r| 1usize << (r - 1)).sum()
}

pub fn subset_name(s: usize) -> String {
    let mut out = String::new();
    for r in 0..4 {
        if s & (1 << r) != 0 {
            out.push_str(&format!("{}", r + 1));
        }
    }
    if out.is_empty() {
        out.push('0');
    }
    out
}

// ---------------------------------------------------------------- quaternions

/// `q0 + q1 i + q2 j + q3 k`. With `e_j = -i sigma_j` the units `i, j, k` are `e_1, e_2,
/// e_3`; `tau(q) = q0 = (1/2) Re tr` of the corresponding SU(2) matrix.
#[derive(Clone, Debug)]
pub struct Quat<R>(pub [R; 4]);

impl<R: Ring> Quat<R> {
    pub fn new(a: R, b: R, c: R, d: R) -> Self {
        Quat([a, b, c, d])
    }
    pub fn from_scalar(x: R) -> Self {
        Quat([x, R::zero(), R::zero(), R::zero()])
    }
    pub fn conj(&self) -> Self {
        Quat([
            self.0[0].clone(),
            self.0[1].neg(),
            self.0[2].neg(),
            self.0[3].neg(),
        ])
    }
    pub fn re(&self) -> R {
        self.0[0].clone()
    }
    pub fn map<S: Ring>(&self, f: impl Fn(&R) -> S) -> Quat<S> {
        Quat([f(&self.0[0]), f(&self.0[1]), f(&self.0[2]), f(&self.0[3])])
    }
    pub fn comm(&self, o: &Self) -> Self {
        self.mul(o).sub(&o.mul(self))
    }
}

impl<R: Ring> Ring for Quat<R> {
    fn zero() -> Self {
        Quat([R::zero(), R::zero(), R::zero(), R::zero()])
    }
    fn one() -> Self {
        Quat([R::one(), R::zero(), R::zero(), R::zero()])
    }
    fn add(&self, o: &Self) -> Self {
        Quat([
            self.0[0].add(&o.0[0]),
            self.0[1].add(&o.0[1]),
            self.0[2].add(&o.0[2]),
            self.0[3].add(&o.0[3]),
        ])
    }
    fn sub(&self, o: &Self) -> Self {
        Quat([
            self.0[0].sub(&o.0[0]),
            self.0[1].sub(&o.0[1]),
            self.0[2].sub(&o.0[2]),
            self.0[3].sub(&o.0[3]),
        ])
    }
    fn mul(&self, o: &Self) -> Self {
        let (a, b) = (&self.0, &o.0);
        let m = |x: &R, y: &R| -> Option<R> {
            if x.is_zero() || y.is_zero() {
                None
            } else {
                Some(x.mul(y))
            }
        };
        let acc = |terms: [(i32, Option<R>); 4]| -> R {
            let mut s = R::zero();
            for (sign, t) in terms {
                if let Some(t) = t {
                    s = if sign > 0 { s.add(&t) } else { s.sub(&t) };
                }
            }
            s
        };
        Quat([
            acc([
                (1, m(&a[0], &b[0])),
                (-1, m(&a[1], &b[1])),
                (-1, m(&a[2], &b[2])),
                (-1, m(&a[3], &b[3])),
            ]),
            acc([
                (1, m(&a[0], &b[1])),
                (1, m(&a[1], &b[0])),
                (1, m(&a[2], &b[3])),
                (-1, m(&a[3], &b[2])),
            ]),
            acc([
                (1, m(&a[0], &b[2])),
                (-1, m(&a[1], &b[3])),
                (1, m(&a[2], &b[0])),
                (1, m(&a[3], &b[1])),
            ]),
            acc([
                (1, m(&a[0], &b[3])),
                (1, m(&a[1], &b[2])),
                (-1, m(&a[2], &b[1])),
                (1, m(&a[3], &b[0])),
            ]),
        ])
    }
    fn neg(&self) -> Self {
        self.map(|x| x.neg())
    }
    fn scale(&self, x: &Q) -> Self {
        self.map(|y| y.scale(x))
    }
    fn is_zero(&self) -> bool {
        self.0.iter().all(|x| x.is_zero())
    }
}

/// `Ad(g) x = g x conj(g)`; for a unit quaternion this is the rotation `g x g^{-1}`.
pub fn ad<R: Ring>(g: &Quat<R>, x: &Quat<R>) -> Quat<R> {
    g.mul(x).mul(&g.conj())
}

/// Imaginary unit quaternion `e_j` (j = 1,2,3) with rational scalars.
pub fn e_unit(j: usize) -> Quat<Q> {
    let mut c = [Q::zero(), Q::zero(), Q::zero(), Q::zero()];
    c[j] = q(1, 1);
    Quat(c)
}

pub fn quat_q(a: i64, b: i64, c: i64, d: i64, den: i64) -> Quat<Q> {
    Quat([q(a, den), q(b, den), q(c, den), q(d, den)])
}

// ---------------------------------------------------------------- 3x3 matrices

#[derive(Clone, Debug)]
pub struct Mat3<R>(pub [[R; 3]; 3]);

impl<R: Ring> Mat3<R> {
    pub fn from_fn(f: impl Fn(usize, usize) -> R) -> Self {
        Mat3(std::array::from_fn(|i| std::array::from_fn(|j| f(i, j))))
    }
}

impl<R: Ring> Ring for Mat3<R> {
    fn zero() -> Self {
        Mat3::from_fn(|_, _| R::zero())
    }
    fn one() -> Self {
        Mat3::from_fn(|i, j| if i == j { R::one() } else { R::zero() })
    }
    fn add(&self, o: &Self) -> Self {
        Mat3::from_fn(|i, j| self.0[i][j].add(&o.0[i][j]))
    }
    fn sub(&self, o: &Self) -> Self {
        Mat3::from_fn(|i, j| self.0[i][j].sub(&o.0[i][j]))
    }
    fn mul(&self, o: &Self) -> Self {
        Mat3::from_fn(|i, j| {
            let mut s = R::zero();
            for k in 0..3 {
                if !self.0[i][k].is_zero() && !o.0[k][j].is_zero() {
                    s = s.add(&self.0[i][k].mul(&o.0[k][j]));
                }
            }
            s
        })
    }
    fn neg(&self) -> Self {
        Mat3::from_fn(|i, j| self.0[i][j].neg())
    }
    fn scale(&self, x: &Q) -> Self {
        Mat3::from_fn(|i, j| self.0[i][j].scale(x))
    }
    fn is_zero(&self) -> bool {
        self.0.iter().all(|r| r.iter().all(|x| x.is_zero()))
    }
}

// ---------------------------------------------------------------- parameter ring

#[derive(Clone, Debug)]
pub struct TR<R>(pub Vec<R>);

impl<R: Ring> TR<R> {
    pub fn constant(x: R) -> Self {
        let mut v = vec![R::zero(); 16];
        v[0] = x;
        TR(v)
    }
    /// `sum_r t_r x_r` from pairs `(r, x_r)` with `r` in `1..=4`.
    pub fn linear(pairs: &[(usize, R)]) -> Self {
        let mut v = vec![R::zero(); 16];
        for (r, x) in pairs {
            let s = 1usize << (r - 1);
            v[s] = v[s].add(x);
        }
        TR(v)
    }
    pub fn map<S: Ring>(&self, f: impl Fn(&R) -> S) -> TR<S> {
        TR(self.0.iter().map(f).collect())
    }
    pub fn comp(&self, s: usize) -> &R {
        &self.0[s]
    }
    /// Multiply every coefficient on the left by a parameter-free element.
    pub fn lmul(&self, g: &R) -> Self {
        self.map(|x| if x.is_zero() { R::zero() } else { g.mul(x) })
    }
    pub fn rmul(&self, g: &R) -> Self {
        self.map(|x| if x.is_zero() { R::zero() } else { x.mul(g) })
    }
    /// `exp` of an element with zero constant term (exact: `X^5 = 0`).
    pub fn exp_nil(&self) -> Self {
        assert!(self.0[0].is_zero(), "exp_nil needs a zero constant term");
        let mut res = Self::one();
        let mut term = Self::one();
        for k in 1..=4i64 {
            term = term.mul(self).scale(&q(1, k));
            res = res.add(&term);
        }
        res
    }
    /// `log` of `1 + Y` with `Y` of zero constant term. `exact_check` asserts that the
    /// constant term of the argument is exactly one (exact scalars); with floating point
    /// the constant term is set to one, its exact value, before the series is summed.
    pub fn log_unip(&self, exact_check: bool) -> Self {
        let mut y = self.sub(&Self::one());
        if exact_check {
            assert!(y.0[0].is_zero(), "log_unip needs constant term exactly one");
        }
        y.0[0] = R::zero();
        let mut res = Self::zero();
        let mut pw = Self::one();
        for k in 1..=4i64 {
            pw = pw.mul(&y);
            let c = if k % 2 == 1 { q(1, k) } else { q(-1, k) };
            res = res.add(&pw.scale(&c));
        }
        res
    }
}

impl<R: Ring> Ring for TR<R> {
    fn zero() -> Self {
        TR(vec![R::zero(); 16])
    }
    fn one() -> Self {
        TR::constant(R::one())
    }
    fn add(&self, o: &Self) -> Self {
        TR(self.0.iter().zip(o.0.iter()).map(|(a, b)| a.add(b)).collect())
    }
    fn sub(&self, o: &Self) -> Self {
        TR(self.0.iter().zip(o.0.iter()).map(|(a, b)| a.sub(b)).collect())
    }
    fn mul(&self, o: &Self) -> Self {
        let mut c = vec![R::zero(); 16];
        for s in 0..16usize {
            let mut acc: Option<R> = None;
            let mut a = s;
            loop {
                let b = s ^ a;
                if !self.0[a].is_zero() && !o.0[b].is_zero() {
                    let p = self.0[a].mul(&o.0[b]);
                    acc = Some(match acc {
                        None => p,
                        Some(x) => x.add(&p),
                    });
                }
                if a == 0 {
                    break;
                }
                a = (a - 1) & s;
            }
            if let Some(x) = acc {
                c[s] = x;
            }
        }
        TR(c)
    }
    fn neg(&self) -> Self {
        self.map(|x| x.neg())
    }
    fn scale(&self, x: &Q) -> Self {
        self.map(|y| y.scale(x))
    }
    fn is_zero(&self) -> bool {
        self.0.iter().all(|x| x.is_zero())
    }
}

/// Quaternion-valued parameter-ring elements: `Ad`, real part, commutator.
pub fn ad_tr<R: Ring>(g: &Quat<R>, x: &TR<Quat<R>>) -> TR<Quat<R>> {
    x.map(|y| if y.is_zero() { Quat::zero() } else { ad(g, y) })
}

pub fn re_tr<R: Ring>(x: &TR<Quat<R>>) -> TR<R> {
    x.map(|y| y.re())
}

pub fn const_tr<R: Ring>(g: &Quat<R>) -> TR<Quat<R>> {
    TR::constant(g.clone())
}

pub fn conj_tr<R: Ring>(x: &TR<Quat<R>>) -> TR<Quat<R>> {
    x.map(|y| y.conj())
}
