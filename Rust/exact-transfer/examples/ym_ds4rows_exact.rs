// YM-DS4rows: independent exact recomputation of the DS4/DS4b final rows and
// of the capped split thresholds. Standard library only; own big integers and
// rationals. Registration: docs/plans/yang-mills-mass-gap/ledger/evidence/
// YM-DS4rows/registration.md (committed before this program was compiled).
//
// Usage: ym_ds4rows_exact <path to published output-refined.txt>
//
// No decision uses floating point; f64 appears only in one informative
// power iteration (clearly labeled) and in printed decimals.

use std::cmp::Ordering;
use std::collections::{BTreeMap, HashMap};
use std::sync::atomic::{AtomicBool, AtomicU32, Ordering as AtomicOrdering};

// ---------------------------------------------------------------- Nat
#[derive(Clone, Debug, PartialEq, Eq)]
struct Nat(Vec<u32>);

impl Nat {
    fn zero() -> Nat {
        Nat(Vec::new())
    }
    fn one() -> Nat {
        Nat(vec![1])
    }
    fn from_u64(x: u64) -> Nat {
        let mut n = Nat(vec![x as u32, (x >> 32) as u32]);
        n.trim();
        n
    }
    fn trim(&mut self) {
        while let Some(&0) = self.0.last() {
            self.0.pop();
        }
    }
    fn is_zero(&self) -> bool {
        self.0.is_empty()
    }
    fn cmp_n(&self, o: &Nat) -> Ordering {
        if self.0.len() != o.0.len() {
            return self.0.len().cmp(&o.0.len());
        }
        for i in (0..self.0.len()).rev() {
            if self.0[i] != o.0[i] {
                return self.0[i].cmp(&o.0[i]);
            }
        }
        Ordering::Equal
    }
    fn add(&self, o: &Nat) -> Nat {
        let (a, b) = if self.0.len() >= o.0.len() { (&self.0, &o.0) } else { (&o.0, &self.0) };
        let mut r = Vec::with_capacity(a.len() + 1);
        let mut c = 0u64;
        for i in 0..a.len() {
            let s = a[i] as u64 + if i < b.len() { b[i] as u64 } else { 0 } + c;
            r.push(s as u32);
            c = s >> 32;
        }
        if c > 0 {
            r.push(c as u32);
        }
        Nat(r)
    }
    fn sub(&self, o: &Nat) -> Nat {
        let mut r = Vec::with_capacity(self.0.len());
        let mut borrow = 0i64;
        for i in 0..self.0.len() {
            let mut d = self.0[i] as i64 - borrow - if i < o.0.len() { o.0[i] as i64 } else { 0 };
            if d < 0 {
                d += 1i64 << 32;
                borrow = 1;
            } else {
                borrow = 0;
            }
            r.push(d as u32);
        }
        assert!(borrow == 0 && o.0.len() <= self.0.len(), "Nat::sub underflow");
        let mut n = Nat(r);
        n.trim();
        n
    }
    fn mul(&self, o: &Nat) -> Nat {
        if self.is_zero() || o.is_zero() {
            return Nat::zero();
        }
        let mut r = vec![0u32; self.0.len() + o.0.len()];
        for i in 0..self.0.len() {
            let a = self.0[i] as u64;
            let mut c = 0u64;
            for j in 0..o.0.len() {
                let t = a * (o.0[j] as u64) + r[i + j] as u64 + c;
                r[i + j] = t as u32;
                c = t >> 32;
            }
            r[i + o.0.len()] = c as u32;
        }
        let mut n = Nat(r);
        n.trim();
        n
    }
    fn mul_small(&self, m: u32) -> Nat {
        let mut r = Vec::with_capacity(self.0.len() + 1);
        let mut c = 0u64;
        for &x in &self.0 {
            let t = x as u64 * m as u64 + c;
            r.push(t as u32);
            c = t >> 32;
        }
        if c > 0 {
            r.push(c as u32);
        }
        let mut n = Nat(r);
        n.trim();
        n
    }
    fn divrem_small(&self, d: u32) -> (Nat, u32) {
        let mut q = vec![0u32; self.0.len()];
        let mut rem = 0u64;
        for i in (0..self.0.len()).rev() {
            let cur = (rem << 32) | self.0[i] as u64;
            q[i] = (cur / d as u64) as u32;
            rem = cur % d as u64;
        }
        let mut n = Nat(q);
        n.trim();
        (n, rem as u32)
    }
    fn shl(&self, s: usize) -> Nat {
        let limbs = s / 32;
        let b = s % 32;
        let mut r = vec![0u32; limbs];
        if b == 0 {
            r.extend_from_slice(&self.0);
        } else {
            let mut c = 0u32;
            for &x in &self.0 {
                r.push((x << b) | c);
                c = x >> (32 - b);
            }
            if c > 0 {
                r.push(c);
            }
        }
        let mut n = Nat(r);
        n.trim();
        n
    }
    fn shr(&self, s: usize) -> Nat {
        let limbs = s / 32;
        if limbs >= self.0.len() {
            return Nat::zero();
        }
        let b = s % 32;
        let src = &self.0[limbs..];
        let mut r = Vec::with_capacity(src.len());
        for i in 0..src.len() {
            let lo = src[i] >> b;
            let hi = if b > 0 && i + 1 < src.len() { src[i + 1] << (32 - b) } else { 0 };
            r.push(lo | hi);
        }
        let mut n = Nat(r);
        n.trim();
        n
    }
    fn bit_len(&self) -> usize {
        match self.0.last() {
            None => 0,
            Some(&t) => 32 * (self.0.len() - 1) + (32 - t.leading_zeros() as usize),
        }
    }
    // Knuth algorithm D.
    fn divrem(&self, d: &Nat) -> (Nat, Nat) {
        assert!(!d.is_zero(), "division by zero");
        if self.cmp_n(d) == Ordering::Less {
            return (Nat::zero(), self.clone());
        }
        if d.0.len() == 1 {
            let (q, r) = self.divrem_small(d.0[0]);
            return (q, Nat::from_u64(r as u64));
        }
        let s = d.0.last().unwrap().leading_zeros() as usize;
        let v = d.shl(s).0;
        let mut u = self.shl(s).0;
        u.resize(self.0.len() + 1, 0);
        let n = v.len();
        let m = self.0.len() - n;
        let mut q = vec![0u32; m + 1];
        let base: u64 = 1u64 << 32;
        for j in (0..=m).rev() {
            let num = ((u[j + n] as u64) << 32) | u[j + n - 1] as u64;
            let mut qhat = num / v[n - 1] as u64;
            let mut rhat = num % v[n - 1] as u64;
            while qhat >= base || qhat * (v[n - 2] as u64) > ((rhat << 32) | u[j + n - 2] as u64) {
                qhat -= 1;
                rhat += v[n - 1] as u64;
                if rhat >= base {
                    break;
                }
            }
            let mut borrow = 0i64;
            let mut carry = 0u64;
            for i in 0..n {
                let p = qhat * (v[i] as u64) + carry;
                carry = p >> 32;
                let sub = u[i + j] as i64 - borrow - (p & 0xffff_ffff) as i64;
                u[i + j] = sub as u32;
                borrow = if sub < 0 { 1 } else { 0 };
            }
            let sub = u[j + n] as i64 - borrow - carry as i64;
            u[j + n] = sub as u32;
            if sub < 0 {
                qhat -= 1;
                let mut c = 0u64;
                for i in 0..n {
                    let s2 = u[i + j] as u64 + v[i] as u64 + c;
                    u[i + j] = s2 as u32;
                    c = s2 >> 32;
                }
                u[j + n] = u[j + n].wrapping_add(c as u32);
            }
            q[j] = qhat as u32;
        }
        let mut qn = Nat(q);
        qn.trim();
        let mut rn = Nat(u[..n].to_vec());
        rn.trim();
        (qn, rn.shr(s))
    }
    fn pow(&self, mut e: u32) -> Nat {
        let mut base = self.clone();
        let mut r = Nat::one();
        while e > 0 {
            if e & 1 == 1 {
                r = r.mul(&base);
            }
            e >>= 1;
            if e > 0 {
                base = base.mul(&base);
            }
        }
        r
    }
    fn gcd(a: &Nat, b: &Nat) -> Nat {
        let mut a = a.clone();
        let mut b = b.clone();
        while !b.is_zero() {
            let r = a.divrem(&b).1;
            a = b;
            b = r;
        }
        a
    }
    fn isqrt(&self) -> Nat {
        if self.is_zero() {
            return Nat::zero();
        }
        let mut x = Nat::one().shl((self.bit_len() + 1) / 2);
        loop {
            let y = x.add(&self.divrem(&x).0).shr(1);
            if y.cmp_n(&x) != Ordering::Less {
                return x;
            }
            x = y;
        }
    }
    fn to_dec(&self) -> String {
        if self.is_zero() {
            return "0".to_string();
        }
        let mut chunks = Vec::new();
        let mut cur = self.clone();
        while !cur.is_zero() {
            let (q, r) = cur.divrem_small(1_000_000_000);
            chunks.push(r);
            cur = q;
        }
        let mut s = format!("{}", chunks.pop().unwrap());
        while let Some(c) = chunks.pop() {
            s.push_str(&format!("{:09}", c));
        }
        s
    }
    fn from_dec(s: &str) -> Nat {
        let mut n = Nat::zero();
        for ch in s.bytes() {
            assert!(ch.is_ascii_digit(), "bad digit in {}", s);
            n = n.mul_small(10).add(&Nat::from_u64((ch - b'0') as u64));
        }
        n
    }
    fn pow10(k: u32) -> Nat {
        Nat::from_u64(10).pow(k)
    }
    fn to_u64(&self) -> u64 {
        assert!(self.0.len() <= 2);
        let mut r = 0u64;
        for i in (0..self.0.len()).rev() {
            r = (r << 32) | self.0[i] as u64;
        }
        r
    }
}

// ---------------------------------------------------------------- Z
#[derive(Clone, Debug)]
struct Z {
    neg: bool,
    m: Nat,
}

impl Z {
    fn norm(neg: bool, m: Nat) -> Z {
        Z { neg: neg && !m.is_zero(), m }
    }
    fn from_nat(m: Nat) -> Z {
        Z { neg: false, m }
    }
    fn is_zero(&self) -> bool {
        self.m.is_zero()
    }
    fn mul(&self, o: &Z) -> Z {
        Z::norm(self.neg != o.neg, self.m.mul(&o.m))
    }
    fn add(&self, o: &Z) -> Z {
        if self.neg == o.neg {
            return Z::norm(self.neg, self.m.add(&o.m));
        }
        match self.m.cmp_n(&o.m) {
            Ordering::Equal => Z::norm(false, Nat::zero()),
            Ordering::Greater => Z::norm(self.neg, self.m.sub(&o.m)),
            Ordering::Less => Z::norm(o.neg, o.m.sub(&self.m)),
        }
    }
    fn negate(&self) -> Z {
        Z::norm(!self.neg, self.m.clone())
    }
    fn sub(&self, o: &Z) -> Z {
        self.add(&o.negate())
    }
    fn div_exact(&self, o: &Z) -> Z {
        let (q, r) = self.m.divrem(&o.m);
        assert!(r.is_zero(), "inexact Bareiss division");
        Z::norm(self.neg != o.neg, q)
    }
}

// ---------------------------------------------------------------- Q
#[derive(Clone, Debug)]
struct Q {
    neg: bool,
    n: Nat,
    d: Nat,
}

fn qi(i: i64) -> Q {
    Q { neg: i < 0, n: Nat::from_u64(i.unsigned_abs()), d: Nat::one() }
}
fn qf(a: i64, b: i64) -> Q {
    assert!(b > 0);
    Q::norm(a < 0, Nat::from_u64(a.unsigned_abs()), Nat::from_u64(b as u64))
}

impl Q {
    fn norm(neg: bool, n: Nat, d: Nat) -> Q {
        if n.is_zero() {
            return Q { neg: false, n, d: Nat::one() };
        }
        let g = Nat::gcd(&n, &d);
        if g == Nat::one() {
            Q { neg, n, d }
        } else {
            Q { neg, n: n.divrem(&g).0, d: d.divrem(&g).0 }
        }
    }
    fn from_nat(n: Nat) -> Q {
        Q { neg: false, n, d: Nat::one() }
    }
    fn is_zero(&self) -> bool {
        self.n.is_zero()
    }
    fn add(&self, o: &Q) -> Q {
        let a = self.n.mul(&o.d);
        let b = o.n.mul(&self.d);
        let d = self.d.mul(&o.d);
        if self.neg == o.neg {
            return Q::norm(self.neg, a.add(&b), d);
        }
        match a.cmp_n(&b) {
            Ordering::Equal => qi(0),
            Ordering::Greater => Q::norm(self.neg, a.sub(&b), d),
            Ordering::Less => Q::norm(o.neg, b.sub(&a), d),
        }
    }
    fn negate(&self) -> Q {
        Q { neg: !self.neg && !self.n.is_zero(), n: self.n.clone(), d: self.d.clone() }
    }
    fn sub(&self, o: &Q) -> Q {
        self.add(&o.negate())
    }
    fn mul(&self, o: &Q) -> Q {
        Q::norm(self.neg != o.neg, self.n.mul(&o.n), self.d.mul(&o.d))
    }
    fn div(&self, o: &Q) -> Q {
        assert!(!o.is_zero());
        Q::norm(self.neg != o.neg, self.n.mul(&o.d), self.d.mul(&o.n))
    }
    fn cmp_q(&self, o: &Q) -> Ordering {
        if self.neg != o.neg {
            return if self.neg { Ordering::Less } else { Ordering::Greater };
        }
        let l = self.n.mul(&o.d);
        let r = o.n.mul(&self.d);
        let c = l.cmp_n(&r);
        if self.neg {
            c.reverse()
        } else {
            c
        }
    }
    fn lt(&self, o: &Q) -> bool {
        self.cmp_q(o) == Ordering::Less
    }
    fn le(&self, o: &Q) -> bool {
        self.cmp_q(o) != Ordering::Greater
    }
    fn gt(&self, o: &Q) -> bool {
        self.cmp_q(o) == Ordering::Greater
    }
    fn is_pos(&self) -> bool {
        !self.neg && !self.n.is_zero()
    }
    fn qmax(&self, o: &Q) -> Q {
        if self.lt(o) {
            o.clone()
        } else {
            self.clone()
        }
    }
    fn qmin(&self, o: &Q) -> Q {
        if o.lt(self) {
            o.clone()
        } else {
            self.clone()
        }
    }
    fn sq(&self) -> Q {
        self.mul(self)
    }
    fn mul_i(&self, k: i64) -> Q {
        self.mul(&qi(k))
    }
    fn pow(&self, e: u32) -> Q {
        // numerator and denominator are coprime, so powers stay reduced
        Q { neg: self.neg && e % 2 == 1, n: self.n.pow(e), d: self.d.pow(e) }
    }
    fn inv(&self) -> Q {
        qi(1).div(self)
    }
    // ceil(self * scale), self >= 0
    fn ceil_scaled(&self, scale: &Nat) -> Nat {
        assert!(!self.neg || self.n.is_zero());
        let (q, r) = self.n.mul(scale).divrem(&self.d);
        if r.is_zero() {
            q
        } else {
            q.add(&Nat::one())
        }
    }
    fn floor_scaled(&self, scale: &Nat) -> Nat {
        assert!(!self.neg || self.n.is_zero());
        self.n.mul(scale).divrem(&self.d).0
    }
    fn floor_int(&self) -> Nat {
        self.floor_scaled(&Nat::one())
    }
    fn ceil_int(&self) -> Nat {
        self.ceil_scaled(&Nat::one())
    }
    // truncated decimal with `digits` fractional digits
    fn dec(&self, digits: u32) -> String {
        let scaled = self.n.mul(&Nat::pow10(digits)).divrem(&self.d).0;
        let s = scaled.to_dec();
        let digits = digits as usize;
        let s = if s.len() <= digits { format!("{}{}", "0".repeat(digits + 1 - s.len()), s) } else { s };
        let (ip, fp) = s.split_at(s.len() - digits);
        format!("{}{}.{}", if self.neg { "-" } else { "" }, ip, fp)
    }
    fn to_f64(&self) -> f64 {
        self.dec(17).parse().unwrap()
    }
    fn from_dec(s: &str) -> Q {
        let (neg, body) = if let Some(r) = s.strip_prefix('-') { (true, r) } else { (false, s) };
        let (ip, fp) = match body.split_once('.') {
            Some((a, b)) => (a, b),
            None => (body, ""),
        };
        let ip = if ip.is_empty() { "0" } else { ip };
        let n = Nat::from_dec(&format!("{}{}", ip, fp));
        Q::norm(neg, n, Nat::pow10(fp.len() as u32))
    }
    fn from_frac_str(s: &str) -> Q {
        let (a, b) = s.split_once('/').unwrap();
        Q::norm(false, Nat::from_dec(a), Nat::from_dec(b))
    }
}

// outward square-root enclosure at denominator 10^30 (x >= 0)
static SQRT_DIGITS: AtomicU32 = AtomicU32::new(30);
static MIMIC_G: AtomicBool = AtomicBool::new(false);

fn sqrt_bounds(x: &Q) -> (Q, Q) {
    assert!(!x.neg);
    let dg = SQRT_DIGITS.load(AtomicOrdering::Relaxed);
    let scale = Nat::pow10(2 * dg);
    let y = x.floor_scaled(&scale);
    let s = y.isqrt();
    let den = Nat::pow10(dg);
    let lo = Q::norm(false, s.clone(), den.clone());
    let hi = Q::norm(false, s.add(&Nat::one()), den);
    (lo, hi)
}
fn sqrt_lo(x: &Q) -> Q {
    sqrt_bounds(x).0
}
fn sqrt_hi(x: &Q) -> Q {
    sqrt_bounds(x).1
}

// ---------------------------------------------------------------- convention
#[derive(Clone)]
struct Conv {
    name: &'static str,
    kappa: Q,       // upper bound of sqrt(tau/3)
    tight_exp: bool, // rigorous Taylor upper bound for exp instead of 1+x+x^2
    refined: bool,  // DS4b: min with radial oscillation and tangential D
}

fn conv_published(refined: bool) -> Conv {
    Conv {
        name: if refined { "published-roundings refined" } else { "published-roundings original DS4" },
        kappa: qf(289, 1000),
        tight_exp: false,
        refined,
    }
}
fn conv_tight() -> Conv {
    Conv { name: "tight roundings refined", kappa: sqrt_hi(&qf(1, 12)), tight_exp: true, refined: true }
}

fn exp_upper(x: &Q, tight: bool) -> Q {
    assert!(!x.neg && x.le(&qi(1)));
    if !tight {
        return qi(1).add(x).add(&x.sq());
    }
    // sum_{n<=14} x^n/n! + x^15/15! / (1 - x/16)
    let mut term = qi(1);
    let mut sum = qi(1);
    for n in 1..=14 {
        term = term.mul(x).div(&qi(n));
        sum = sum.add(&term);
    }
    let next = term.mul(x).div(&qi(15));
    let tail = next.div(&qi(1).sub(&x.div(&qi(16))));
    sum.add(&tail)
}

// ---------------------------------------------------------------- coefficients
#[derive(Clone)]
struct Coef {
    beta: Q,
    omega: Q,
    a: Q,
    m: Q,
    t: Vec<Q>,
    c: Vec<Q>,
    d: Vec<Q>,
    dorig: Vec<Q>,
    dref: Vec<Q>,
}

fn ldiff(rho: &Q, beta: &Q) -> Q {
    let b2 = beta.sq();
    let b3 = b2.mul(beta);
    rho.div(&qi(48))
        .add(&beta.div(&qi(96)))
        .add(&rho.pow(3).div(&qi(384)))
        .add(&rho.sq().mul(beta).div(&qi(256)))
        .add(&rho.mul(&b2).div(&qi(384)))
        .add(&b3.div(&qi(1536)))
}

fn coefs(beta: &Q, cv: &Conv) -> Coef {
    let b2 = beta.sq();
    let b3 = b2.mul(beta);
    let b4 = b2.sq();
    let tau = qf(1, 4);
    let six_b = beta.mul_i(6);
    let u_hi = qi(1).add(&sqrt_hi(&six_b.sq().add(&qi(9))));
    assert!(u_hi.lt(&qi(8)));
    let lam = qi(8).sub(&u_hi).div(&u_hi.sq());
    let om0 = b2.mul(&tau.sub(&lam)).div(&qi(2));
    let omrad = b4.mul_i(121).div(&qi(384));
    let omega = if cv.refined { om0.qmin(&omrad) } else { om0.clone() };
    let a = beta.mul_i(5).div(&qi(1).add(&sqrt_lo(&beta.sq().mul_i(25).add(&qi(9)))));
    let lt = beta.mul_i(11).div(&qi(96)).add(
        &qf(25, 768).add(&qf(5, 576)).add(&qf(1, 1536)).mul(&b3),
    );
    // M: min(6b/16, max(6b/24, G)) when 6b <= 2.088, else 6b/16
    let k6 = six_b.clone();
    let m16 = k6.div(&qi(16));
    let m = if k6.le(&qf(2088, 1000)) {
        let (vlo_s, vhi_s) = sqrt_bounds(&k6.sq().add(&qf(25, 4)));
        let v = qf(3, 2).add(&vlo_s);
        let g = if MIMIC_G.load(AtomicOrdering::Relaxed) {
            // post-hoc mimic of the author's form: v_hi in the numerator, v_lo in the denominator
            let vh = qf(3, 2).add(&vhi_s);
            k6.mul(&vh.mul_i(5).add(&qi(8))).div(&v.add(&qi(1)).mul(&v.pow(3)))
        } else {
            k6.mul(&v.mul_i(5).add(&qi(8))).div(&v.add(&qi(1)).mul(&v.pow(3)))
        };
        m16.qmin(&k6.div(&qi(24)).qmax(&g))
    } else {
        m16
    };
    let mut t = Vec::new();
    let mut c = Vec::new();
    let mut d = Vec::new();
    let mut dorig = Vec::new();
    let mut dref = Vec::new();
    let five_b = beta.mul_i(5);
    for r in 0..=6i64 {
        let x = omega.mul_i(r);
        let e = exp_upper(&x, cv.tight_exp);
        let s = tau.add(&e.sub(&qi(1)).mul(&e).mul(&cv.kappa));
        let tr = beta.mul(&s);
        let cr = beta.mul(&s).mul(&a).add(&qf(5, 3).mul(&b3).mul(&lt).mul(&e));
        let dor = b2.mul(&s).mul(&tau).add(&b3.mul(&m).mul(&e).div(&qi(3)));
        // 64-bin enclosure of the supremum (2)
        let mut best = qi(0);
        for i in 0..64i64 {
            let lo = five_b.mul_i(i).div(&qi(64));
            let hi = five_b.mul_i(i + 1).div(&qi(64));
            let fac = qi(1).div(&qi(1).add(&sqrt_lo(&lo.sq().add(&qi(9)))));
            let term = b2.mul(&s).mul(&fac).add(&b3.mul(&e).mul(&ldiff(&hi, beta)).div(&qi(3)));
            best = best.qmax(&term);
        }
        let dr = if cv.refined { dor.qmin(&best) } else { dor.clone() };
        t.push(tr);
        c.push(cr);
        d.push(dr);
        dorig.push(dor);
        dref.push(best);
    }
    Coef { beta: beta.clone(), omega, a, m, t, c, d, dorig, dref }
}

// ---------------------------------------------------------------- geometry
struct Geom {
    l: usize,
    plaqs: Vec<[usize; 4]>,
    link_plaqs: Vec<Vec<usize>>,
    link_vertex: Vec<usize>,
    link_dir: Vec<usize>,
    coords: Vec<[usize; 4]>,
}

fn build_geom(l: usize) -> Geom {
    let nv = l * l * l * l;
    let mut coords = Vec::with_capacity(nv);
    for v in 0..nv {
        let mut x = v;
        let mut c = [0usize; 4];
        for i in 0..4 {
            c[i] = x % l;
            x /= l;
        }
        coords.push(c);
    }
    let idx = |c: [usize; 4]| c[0] + l * (c[1] + l * (c[2] + l * c[3]));
    let shift = |v: usize, mu: usize| {
        let mut c = coords[v];
        c[mu] = (c[mu] + 1) % l;
        idx(c)
    };
    let mut plaqs = Vec::new();
    for v in 0..nv {
        for mu in 0..4 {
            for nu in (mu + 1)..4 {
                plaqs.push([v * 4 + mu, shift(v, mu) * 4 + nu, shift(v, nu) * 4 + mu, v * 4 + nu]);
            }
        }
    }
    let mut link_plaqs = vec![Vec::new(); nv * 4];
    for (p, ls) in plaqs.iter().enumerate() {
        for &lk in ls {
            link_plaqs[lk].push(p);
        }
    }
    let mut link_vertex = Vec::new();
    let mut link_dir = Vec::new();
    for lk in 0..nv * 4 {
        link_vertex.push(lk / 4);
        link_dir.push(lk % 4);
    }
    Geom { l, plaqs, link_plaqs, link_vertex, link_dir, coords }
}

// class index = pos*4 + dir, pos = the 4-bit string read as a binary number
fn class_of(g: &Geom, lk: usize, rev: bool) -> usize {
    let c = g.coords[g.link_vertex[lk]];
    let b: Vec<usize> = (0..4).map(|i| c[if rev { 3 - i } else { i }] % 2).collect();
    let pos = b[0] * 8 + b[1] * 4 + b[2] * 2 + b[3];
    pos * 4 + g.link_dir[lk]
}
fn label_to_class(s: &str) -> usize {
    let (p, d) = s.split_once(':').unwrap();
    let pos = usize::from_str_radix(p, 2).unwrap();
    pos * 4 + d.parse::<usize>().unwrap()
}
fn class_label(c: usize) -> String {
    format!("{:04b}:{}", c / 4, c % 4)
}

#[derive(Clone)]
struct Pattern {
    name: String,
    elim: [bool; 64],
    free: [bool; 64],
}

#[derive(Clone, PartialEq, Eq, PartialOrd, Ord, Debug)]
struct Agg {
    direct: Vec<(u8, u32)>,
    js: Vec<(Vec<(u8, u32)>, Vec<(u8, u32)>)>,
}

struct GeomResult {
    aggs: BTreeMap<usize, Agg>,
    r_of: [i32; 64],
    n_elim: usize,
    n_free: usize,
}

fn tomap(m: BTreeMap<u8, u32>) -> Vec<(u8, u32)> {
    m.into_iter().collect()
}

fn analyze(g: &Geom, rev: bool, pat: &Pattern) -> Result<GeomResult, String> {
    let nl = g.link_plaqs.len();
    let cl: Vec<usize> = (0..nl).map(|lk| class_of(g, lk, rev)).collect();
    let is_elim: Vec<bool> = (0..nl).map(|lk| pat.elim[cl[lk]]).collect();
    let is_free: Vec<bool> = (0..nl).map(|lk| pat.free[cl[lk]]).collect();
    let mut elim_in: Vec<Option<usize>> = vec![None; g.plaqs.len()];
    for (p, ls) in g.plaqs.iter().enumerate() {
        let mut cnt = 0;
        for &lk in ls {
            if is_elim[lk] {
                cnt += 1;
                elim_in[p] = Some(lk);
            }
        }
        if cnt > 1 {
            return Err(format!("plaquette {} contains {} eliminated links (independence gate)", p, cnt));
        }
    }
    let mut r_of = [-1i32; 64];
    for lk in 0..nl {
        if is_free[lk] && !is_elim[lk] {
            let r = g.link_plaqs[lk].iter().filter(|&&p| elim_in[p].is_some()).count() as i32;
            let c = cl[lk];
            if r_of[c] >= 0 && r_of[c] != r {
                return Err(format!("r_h not class-consistent for class {}", class_label(c)));
            }
            r_of[c] = r;
        }
    }
    let mut aggs: BTreeMap<usize, Agg> = BTreeMap::new();
    for k in 0..nl {
        if !(is_free[k] && !is_elim[k]) {
            continue;
        }
        let surv = |h: usize| is_free[h] && !is_elim[h];
        let mut direct: BTreeMap<u8, u32> = BTreeMap::new();
        let mut js = Vec::new();
        for &p in &g.link_plaqs[k] {
            for &h in &g.plaqs[p] {
                if h != k && surv(h) {
                    *direct.entry(cl[h] as u8).or_insert(0) += 1;
                }
            }
            if let Some(j) = elim_in[p] {
                let mut same: BTreeMap<u8, u32> = BTreeMap::new();
                let mut other: BTreeMap<u8, u32> = BTreeMap::new();
                for &h in &g.plaqs[p] {
                    if h != k && h != j && surv(h) {
                        *same.entry(cl[h] as u8).or_insert(0) += 1;
                    }
                }
                for &q in &g.link_plaqs[j] {
                    if q == p {
                        continue;
                    }
                    for &h in &g.plaqs[q] {
                        if h != j && surv(h) {
                            *other.entry(cl[h] as u8).or_insert(0) += 1;
                        }
                    }
                }
                js.push((tomap(same), tomap(other)));
            }
        }
        js.sort();
        let agg = Agg { direct: tomap(direct), js };
        match aggs.get(&cl[k]) {
            Some(prev) => {
                if *prev != agg {
                    return Err(format!("translates of class {} give different rows", class_label(cl[k])));
                }
            }
            None => {
                aggs.insert(cl[k], agg);
            }
        }
    }
    let n_elim = (0..nl).filter(|&lk| is_elim[lk]).count();
    let n_free = (0..nl).filter(|&lk| is_free[lk]).count();
    Ok(GeomResult { aggs, r_of, n_elim, n_free })
}

// ---------------------------------------------------------------- rows
fn row_b(agg: &Agg, w: &[Q], r_of: &[i32; 64], cf: &Coef) -> Q {
    let mut b = qi(0);
    for &(c, n) in &agg.direct {
        let c = c as usize;
        b = b.add(&w[c].mul(&cf.t[r_of[c] as usize]).mul_i(n as i64));
    }
    for (same, other) in &agg.js {
        let mut delta = qi(0);
        for &(c, n) in same {
            let c = c as usize;
            let r = r_of[c] as usize;
            delta = delta.add(&w[c].mul(&cf.c[r].sub(&cf.t[r])).mul_i(n as i64));
        }
        for &(c, n) in other {
            let c = c as usize;
            let r = r_of[c] as usize;
            delta = delta.add(&w[c].mul(&cf.d[r]).mul_i(n as i64));
        }
        if delta.is_pos() {
            b = b.add(&delta);
        }
    }
    b
}

// returns (alpha, worst class, per-class (class, B, w, B/w))
fn alpha_of(
    res: &GeomResult,
    w: &[Q],
    cf: &Coef,
) -> (Q, usize, Vec<(usize, Q, Q)>) {
    let mut best = qi(-1);
    let mut worst = 0usize;
    let mut rows = Vec::new();
    for (&c, agg) in &res.aggs {
        let b = row_b(agg, w, &res.r_of, cf);
        let ratio = b.div(&w[c]);
        if ratio.gt(&best) {
            best = ratio.clone();
            worst = c;
        }
        rows.push((c, b, ratio));
    }
    (best, worst, rows)
}

fn row_vec(agg: &Agg, w: &[Q], r_of: &[i32; 64], cf: &Coef) -> Vec<Q> {
    let mut row = vec![qi(0); 64];
    for &(c, n) in &agg.direct {
        let c = c as usize;
        row[c] = row[c].add(&cf.t[r_of[c] as usize].mul_i(n as i64));
    }
    for (same, other) in &agg.js {
        let mut delta = qi(0);
        for &(c, n) in same {
            let c = c as usize;
            let r = r_of[c] as usize;
            delta = delta.add(&w[c].mul(&cf.c[r].sub(&cf.t[r])).mul_i(n as i64));
        }
        for &(c, n) in other {
            let c = c as usize;
            let r = r_of[c] as usize;
            delta = delta.add(&w[c].mul(&cf.d[r]).mul_i(n as i64));
        }
        if delta.is_pos() {
            for &(c, n) in same {
                let c = c as usize;
                let r = r_of[c] as usize;
                row[c] = row[c].add(&cf.c[r].sub(&cf.t[r]).mul_i(n as i64));
            }
            for &(c, n) in other {
                let c = c as usize;
                let r = r_of[c] as usize;
                row[c] = row[c].add(&cf.d[r].mul_i(n as i64));
            }
        }
    }
    row
}

// ---------------------------------------------------------------- published file
#[derive(Clone, Debug)]
struct PubRow {
    pattern: String,
    beta_str: String,
    decimal: Q,
    passes: bool,
    worst: String,
    elim: Vec<String>,
    weights: Vec<(String, u64)>,
    old: Option<Q>,
    tcd: Option<(Q, Q, Q)>,
    exact: Option<Q>,
}

fn parse_published(text: &str) -> (Vec<String>, Vec<PubRow>) {
    let mut fixed = Vec::new();
    let mut rows: Vec<PubRow> = Vec::new();
    for line in text.lines() {
        if let Some(rest) = line.strip_prefix("fixed perfect eliminated pattern ") {
            fixed = rest.split_whitespace().map(|s| s.to_string()).collect();
            continue;
        }
        let toks: Vec<&str> = line.split_whitespace().collect();
        if toks.len() < 2 {
            continue;
        }
        if line.starts_with(" eliminated ") {
            let last = rows.last_mut().unwrap();
            last.elim = toks[1..].iter().map(|s| s.to_string()).collect();
            continue;
        }
        if line.starts_with(" weights ") {
            let last = rows.last_mut().unwrap();
            last.weights = toks[1]
                .split(',')
                .map(|kv| {
                    let (k, v) = kv.split_once('=').unwrap();
                    (k.to_string(), v.parse::<u64>().unwrap())
                })
                .collect();
            continue;
        }
        if toks[0].ends_with("-refined") && toks[1].starts_with('.') {
            let find = |key: &str| toks.iter().position(|&t| t == key);
            let dec_i = find("decimal").expect("decimal");
            let decimal = Q::from_dec(toks[dec_i + 1]);
            let passes = toks[find("passes").unwrap() + 1] == "True";
            let worst = find("worst").map(|i| toks[i + 1].to_string()).unwrap_or_default();
            let old = find("old").map(|i| Q::from_dec(toks[i + 1]));
            let exact = if toks[dec_i - 1].contains('/') { Some(Q::from_frac_str(toks[dec_i - 1])) } else { None };
            let tcd = find("t,C,D").map(|i| {
                (Q::from_dec(toks[i + 1]), Q::from_dec(toks[i + 2]), Q::from_dec(toks[i + 3]))
            });
            rows.push(PubRow {
                pattern: toks[0].trim_end_matches("-refined").to_string(),
                beta_str: toks[1].to_string(),
                decimal,
                passes,
                worst,
                elim: Vec::new(),
                weights: Vec::new(),
                old,
                tcd,
                exact,
            });
        }
    }
    (fixed, rows)
}

fn beta_of(s: &str) -> Q {
    Q::from_dec(s)
}

fn sci_diff(mine: &Q, publ: &Q) -> String {
    let d = mine.sub(publ);
    format!("{:+.3e}", d.to_f64())
}

// ---------------------------------------------------------------- main helpers
struct Out {
    mismatches: Vec<String>,
}

fn pattern_from(name: &str, elim: &[String], free_labels: &[String]) -> Pattern {
    let mut e = [false; 64];
    let mut f = [false; 64];
    for s in elim {
        let c = label_to_class(s);
        e[c] = true;
        f[c] = true;
    }
    for s in free_labels {
        f[label_to_class(s)] = true;
    }
    Pattern { name: name.to_string(), elim: e, free: f }
}

fn universal_pattern(fixed: &[String]) -> Pattern {
    let mut e = [false; 64];
    for s in fixed {
        e[label_to_class(s)] = true;
    }
    Pattern { name: "universal".to_string(), elim: e, free: [true; 64] }
}

fn unit_weights(pat: &Pattern) -> Vec<Q> {
    (0..64).map(|c| if pat.free[c] && !pat.elim[c] { qi(1) } else { qi(0) }).collect()
}

fn weights_from(pat: &Pattern, ws: &[(String, u64)]) -> Result<Vec<Q>, String> {
    let mut w = vec![qi(0); 64];
    for (k, v) in ws {
        let c = label_to_class(k);
        if !pat.free[c] || pat.elim[c] {
            return Err(format!("weight for non-survivor class {}", k));
        }
        if *v == 0 {
            return Err("zero weight".into());
        }
        w[c] = qi(*v as i64);
    }
    for c in 0..64 {
        if pat.free[c] && !pat.elim[c] && w[c].is_zero() {
            return Err(format!("survivor class {} has no weight", class_label(c)));
        }
    }
    Ok(w)
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let path = args.get(1).expect("usage: ym_ds4rows_exact <output-refined.txt>");
    let text = std::fs::read_to_string(path).expect("read published file");
    let mut out = Out { mismatches: Vec::new() };
    // post-hoc mode (only after the primary result was committed): the author's
    // coarser square-root enclosure (10^-6) and form of the third-derivative bound
    let mimic = args.get(2).map(|s| s == "mimic-sqrt6").unwrap_or(false);
    if mimic {
        SQRT_DIGITS.store(6, AtomicOrdering::Relaxed);
        MIMIC_G.store(true, AtomicOrdering::Relaxed);
        println!("POST-HOC MODE: sqrt enclosure at 10^-6 and the author's form of the third-derivative bound; compared with the published exact fractions");
    }

    println!("== 0. big-number self-tests");
    selftest();

    let (fixed, rows) = parse_published(&text);
    println!("published rows parsed: {} (fixed pattern entries {})", rows.len(), fixed.len());

    // geometries
    let geoms: Vec<Geom> = [4usize, 6, 8].iter().map(|&l| build_geom(l)).collect();

    println!("\n== 1. gates: independence, bit order, mutation");
    let uni = universal_pattern(&fixed);
    let mut rev_choice = None;
    for &rev in &[false, true] {
        let mut ok = true;
        for g in &geoms {
            match analyze(g, rev, &uni) {
                Ok(r) => println!(
                    "universal L={} bit-order {}: independent, {} eliminated links, {} free links, classes with rows {}",
                    g.l,
                    if rev { "reversed" } else { "string digit i = axis i" },
                    r.n_elim,
                    r.n_free,
                    r.aggs.len()
                ),
                Err(e) => {
                    println!("universal L={} bit-order {}: REJECTED ({})", g.l, if rev { "reversed" } else { "direct" }, e);
                    ok = false;
                }
            }
        }
        if ok && rev_choice.is_none() {
            rev_choice = Some(rev);
        }
    }
    // W4F and G116 under both bit orders (independence of their J, 49 or 60 free classes)
    for pname in ["G116", "W4F"] {
        let row = rows.iter().find(|r| r.pattern == pname).unwrap();
        let free_labels: Vec<String> = row.weights.iter().map(|(k, _)| k.clone()).collect();
        let pat = pattern_from(pname, &row.elim, &free_labels);
        let nfree = pat.free.iter().filter(|&&x| x).count();
        println!("{}: free classes {} (expected {}), eliminated classes {}", pname, nfree, if pname == "G116" { 60 } else { 49 }, row.elim.len());
        for &rev in &[false, true] {
            match analyze(&geoms[0], rev, &pat) {
                Ok(_) => println!("  L=4 bit-order {}: independent", if rev { "reversed" } else { "direct" }),
                Err(e) => println!("  L=4 bit-order {}: REJECTED ({})", if rev { "reversed" } else { "direct" }, e),
            }
        }
    }
    // mutation control: add an adjacent class
    {
        let mut mutated = uni.clone();
        let c = label_to_class("0000:0"); // shares the 0-2 plaquette at the origin with 0000:2
        mutated.elim[c] = true;
        let r = analyze(&geoms[0], false, &mutated);
        println!("mutation control (add class 0000:0 to J): {}", match r { Ok(_) => "ACCEPTED (control failed)".to_string(), Err(e) => format!("rejected as expected: {}", e) });
        if r_is_ok(&analyze(&geoms[0], false, &mutated)) {
            out.mismatches.push("mutation control accepted".into());
        }
        // shifted pattern: change one eliminated direction, expect different rows or rejection
        let mut shifted = uni.clone();
        shifted.elim[label_to_class("0000:2")] = false;
        shifted.elim[label_to_class("0000:3")] = true;
        match analyze(&geoms[0], false, &shifted) {
            Ok(_) => println!("shifted universal pattern (0000:2 -> 0000:3) is also independent: not a gate"),
            Err(e) => println!("shifted universal pattern rejected: {}", e),
        }
    }
    let rev = match rev_choice {
        Some(r) => r,
        None => {
            println!("NO BIT ORDER passes the independence gate for the universal pattern");
            out.mismatches.push("universal pattern fails independence under both bit orders".into());
            false
        }
    };
    println!("bit order used: {}", if rev { "reversed (string digit i = axis 3-i)" } else { "string digit i = axis i" });
    // Which orders pass for W4F and G116 at all sides
    let mut rev_w = rev;
    {
        for pname in ["G116", "W4F"] {
            let row = rows.iter().find(|r| r.pattern == pname).unwrap();
            let free_labels: Vec<String> = row.weights.iter().map(|(k, _)| k.clone()).collect();
            let pat = pattern_from(pname, &row.elim, &free_labels);
            if analyze(&geoms[0], rev, &pat).is_err() {
                println!("{}: independence fails under the chosen bit order", pname);
                out.mismatches.push(format!("{} independence fails under chosen order", pname));
                rev_w = !rev;
            }
        }
    }
    let rev = rev_w;

    // geometry analysis on sides 4, 6, 8: rows must be identical across sides
    println!("\n== 2. geometry rows on sides 4, 6, 8");
    let mut pats: Vec<(String, Pattern)> = vec![("universal".to_string(), uni.clone())];
    for pname in ["G116", "W4F"] {
        let row = rows.iter().find(|r| r.pattern == pname).unwrap();
        let free_labels: Vec<String> = row.weights.iter().map(|(k, _)| k.clone()).collect();
        pats.push((pname.to_string(), pattern_from(pname, &row.elim, &free_labels)));
    }
    let mut geo_results: HashMap<String, GeomResult> = HashMap::new();
    for (name, pat) in &pats {
        let mut first: Option<GeomResult> = None;
        for g in &geoms {
            let r = match analyze(g, rev, pat) {
                Ok(r) => r,
                Err(e) => {
                    println!("{} L={}: ERROR {}", name, g.l, e);
                    out.mismatches.push(format!("{} L={} geometry error {}", name, g.l, e));
                    continue;
                }
            };
            if let Some(f) = &first {
                if f.aggs != r.aggs || f.r_of != r.r_of {
                    println!("{} L={}: rows differ from side 4", name, g.l);
                    out.mismatches.push(format!("{} rows differ between sides", name));
                } else {
                    println!("{} L={}: all {} class rows identical to side 4 (exact integer counts)", name, g.l, r.aggs.len());
                }
            } else {
                println!("{} L={}: {} survivor classes, {} eliminated links, {} free links", name, g.l, r.aggs.len(), r.n_elim, r.n_free);
                first = Some(r);
            }
        }
        if let Some(f) = first {
            geo_results.insert(name.clone(), f);
        }
    }
    // partner-count histogram of universal
    {
        let r = &geo_results["universal"];
        let mut hist: BTreeMap<String, usize> = BTreeMap::new();
        for agg in r.aggs.values() {
            let d: u32 = agg.direct.iter().map(|x| x.1).sum();
            let nj = agg.js.len();
            let mut s_same = Vec::new();
            let mut s_other = Vec::new();
            for (same, other) in &agg.js {
                s_same.push(same.iter().map(|x| x.1).sum::<u32>());
                s_other.push(other.iter().map(|x| x.1).sum::<u32>());
            }
            s_same.sort();
            s_other.sort();
            let key = format!("surviving partners {}, eliminated partners {}, same-plaquette survivors per j {:?}, other survivors per j {:?}", d, nj, s_same, s_other);
            *hist.entry(key).or_insert(0) += 1;
        }
        for (k, v) in hist {
            println!("universal histogram over {} classes: {}", v, k);
        }
        let rs: Vec<i32> = (0..64).filter(|&c| r.r_of[c] >= 0).map(|c| r.r_of[c]).collect();
        println!("universal r_h values: min {} max {}", rs.iter().min().unwrap(), rs.iter().max().unwrap());
    }

    // ---------------------------------------------------------- universal rows
    println!("\n== 3. universal pattern, unit weights (published-roundings convention)");
    let cvp = conv_published(true);
    let cvo = conv_published(false);
    let cvt = conv_tight();
    let uni_geo = &geo_results["universal"];
    let w1 = unit_weights(&uni);
    for r in rows.iter().filter(|r| r.pattern == "universal") {
        let beta = beta_of(&r.beta_str);
        let cf = coefs(&beta, &cvp);
        let (alpha, worst, _) = alpha_of(uni_geo, &w1, &cf);
        let formula = cf.t[6].mul_i(12).add(
            &qi(0).qmax(&cf.c[6].sub(&cf.t[6]).mul_i(2).add(&cf.d[6].mul_i(15))).mul_i(6),
        );
        let med = cf.c[6].sub(&cf.t[6]).mul_i(2).add(&cf.d[6].mul_i(15));
        let pass = alpha.lt(&qi(1));
        let cfo = coefs(&beta, &cvo);
        let (alpha_old, _, _) = alpha_of(uni_geo, &w1, &cfo);
        let cft = coefs(&beta, &cvt);
        let (alpha_t, _, _) = alpha_of(uni_geo, &w1, &cft);
        let (pt, pc, pd) = r.tcd.clone().unwrap();
        println!(
            "universal {}: alpha {} (published {}, diff {}); formula==geometry {}; pass {} (published {}); worst class {}",
            r.beta_str, alpha.dec(15), r.decimal.dec(15), sci_diff(&alpha, &r.decimal), alpha.cmp_q(&formula) == Ordering::Equal, pass, r.passes, class_label(worst)
        );
        println!(
            "    t6 {} (pub {}, d {}), C6 {} (pub {}, d {}), D6 {} (pub {}, d {}), 2(C-t)+15D = {} sign {}",
            cf.t[6].dec(15), pt.dec(15), sci_diff(&cf.t[6], &pt),
            cf.c[6].dec(15), pc.dec(15), sci_diff(&cf.c[6], &pc),
            cf.d[6].dec(15), pd.dec(15), sci_diff(&cf.d[6], &pd),
            med.dec(12), if med.is_pos() { "positive" } else { "nonpositive" }
        );
        println!(
            "    omega {} (rad {}, om0 {}), A {}, M {}, D_orig6 {}, D_ref6 {}",
            cf.omega.dec(12), beta.pow(4).mul_i(121).div(&qi(384)).dec(12), cfo.omega.dec(12), cf.a.dec(12), cf.m.dec(12), cf.dorig[6].dec(12), cf.dref[6].dec(12)
        );
        println!(
            "    original DS4 alpha {} (published old {}, diff {}); tight-roundings alpha {} (diff to published {})",
            alpha_old.dec(15), r.old.clone().unwrap().dec(15), sci_diff(&alpha_old, r.old.as_ref().unwrap()), alpha_t.dec(15), sci_diff(&alpha_t, &r.decimal)
        );
        if pass != r.passes {
            out.mismatches.push(format!("universal {} verdict differs", r.beta_str));
        }
        if alpha.cmp_q(&formula) != Ordering::Equal {
            out.mismatches.push(format!("universal {} formula vs geometry", r.beta_str));
        }
        let tol = qf(1, 1_000_000_000);
        let diff = alpha.sub(&r.decimal);
        if tol.lt(&diff) || tol.lt(&diff.negate()) {
            out.mismatches.push(format!("universal {} alpha differs by more than 1e-9: {}", r.beta_str, sci_diff(&alpha, &r.decimal)));
        }
        if let Some(ex) = &r.exact {
            let eq = alpha.cmp_q(ex) == Ordering::Equal;
            println!("    exact fraction equal to the published one: {}", eq);
            if mimic && !eq {
                out.mismatches.push(format!("universal {} exact fraction differs even with the author's roundings", r.beta_str));
            }
        }
        if r.beta_str == ".32" {
            println!("    EXACT universal .32: alpha = {}/{}", alpha.n.to_dec(), alpha.d.to_dec());
            println!("    published exact fraction 71514686332288526827641528/72759576141834259033203125");
        }
    }

    // ---------------------------------------------------------- weighted rows
    println!("\n== 4. weighted patterns G116 and W4F with the published integer weights");
    let mut endpoint_solves: Vec<(String, String)> = Vec::new();
    for pname in ["G116", "W4F"] {
        let pat = pats.iter().find(|p| p.0 == pname).unwrap().1.clone();
        let geo = &geo_results[pname];
        let r_hist: BTreeMap<i32, usize> = {
            let mut m = BTreeMap::new();
            for c in 0..64 {
                if geo.r_of[c] >= 0 {
                    *m.entry(geo.r_of[c]).or_insert(0) += 1;
                }
            }
            m
        };
        println!("{}: classes by r_h {:?}", pname, r_hist);
        for r in rows.iter().filter(|r| r.pattern == pname) {
            let beta = beta_of(&r.beta_str);
            let w = match weights_from(&pat, &r.weights) {
                Ok(w) => w,
                Err(e) => {
                    println!("{} {}: weights gate failed: {}", pname, r.beta_str, e);
                    out.mismatches.push(format!("{} {} weights gate: {}", pname, r.beta_str, e));
                    continue;
                }
            };
            let cf = coefs(&beta, &cvp);
            let (alpha, worst, rowv) = alpha_of(geo, &w, &cf);
            let pass = alpha.lt(&qi(1));
            let cft = coefs(&beta, &cvt);
            let (alpha_t, _, _) = alpha_of(geo, &w, &cft);
            let mut slack_min = qi(10);
            for (_, _, ratio) in &rowv {
                let s = qi(1).sub(ratio);
                if s.lt(&slack_min) {
                    slack_min = s;
                }
            }
            println!(
                "{} {}: alpha {} (published {}, diff {}); pass {} (published {}); worst {} (published {}); tight-roundings alpha {}; min slack 1-B/w {}",
                pname, r.beta_str, alpha.dec(15), r.decimal.dec(15), sci_diff(&alpha, &r.decimal), pass, r.passes,
                class_label(worst), r.worst, alpha_t.dec(15), slack_min.dec(12)
            );
            if pass != r.passes {
                out.mismatches.push(format!("{} {} verdict differs", pname, r.beta_str));
            }
            if class_label(worst) != r.worst {
                out.mismatches.push(format!("{} {} worst class {} vs published {}", pname, r.beta_str, class_label(worst), r.worst));
            }
            let tol = qf(1, 1_000_000_000);
            let diff = alpha.sub(&r.decimal);
            if tol.lt(&diff) || tol.lt(&diff.negate()) {
                out.mismatches.push(format!("{} {} alpha differs by more than 1e-9: {}", pname, r.beta_str, sci_diff(&alpha, &r.decimal)));
            }
            if let Some(ex) = &r.exact {
                let eq = alpha.cmp_q(ex) == Ordering::Equal;
                println!("    exact fraction equal to the published one: {}", eq);
                if mimic && !eq {
                    out.mismatches.push(format!("{} {} exact fraction differs even with the author's roundings", pname, r.beta_str));
                }
            }
            println!(
                "    informative (floating point, no decision): spectral radius of the map frozen at these weights {:.9}; every weight choice with this selection has alpha >= this",
                float_perron(geo, &pat, &w, &cf)
            );
            let wmax = r.weights.iter().map(|x| x.1).max().unwrap();
            let wmin = r.weights.iter().map(|x| x.1).min().unwrap();
            if (pname == "G116" && r.beta_str == ".32") || (pname == "W4F" && r.beta_str == ".37") {
                println!("    EXACT {} {}: alpha = {}/{}", pname, r.beta_str, alpha.n.to_dec(), alpha.d.to_dec());
                println!("    weights min {} max {} zeta {}", wmin, wmax, qf(wmax as i64, wmin as i64).dec(6));
                endpoint_solves.push((pname.to_string(), r.beta_str.clone()));
            }
            if pname == "W4F" && r.beta_str == ".37" {
                // Residual at every class, and the .37 weights at .38 as an extra control
                let mut lines = Vec::new();
                for (c, b, ratio) in &rowv {
                    lines.push(format!("{}:{}", class_label(*c), qi(1).sub(ratio).dec(6)));
                    let _ = b;
                }
                println!("    residual 1-B/w per class: {}", lines.join(" "));
                let cf38 = coefs(&qf(38, 100), &cvp);
                let (a38, _, _) = alpha_of(geo, &w, &cf38);
                println!("    control: W4F .37 weights evaluated at .38: alpha {} (pass {})", a38.dec(15), a38.lt(&qi(1)));
            }
        }
    }

    // ---------------------------------------------------------- direct solve
    if mimic {
        println!("\n== post-hoc mode ends here; mismatches under the author's roundings:");
        if out.mismatches.is_empty() {
            println!("none: every universal and weighted exact fraction equals the published one");
        } else {
            for m in &out.mismatches {
                println!("MISMATCH: {}", m);
            }
        }
        return;
    }
    println!("\n== 5. direct exact linear solve (independent of the published integer weights)");
    let mut solve_targets: Vec<(String, String)> = vec![("universal".to_string(), ".32".to_string())];
    solve_targets.extend(endpoint_solves.clone());
    for (pname, bstr) in &solve_targets {
        let pat = pats.iter().find(|p| &p.0 == pname).unwrap().1.clone();
        let geo = &geo_results[pname];
        let beta = beta_of(bstr);
        let cf = coefs(&beta, &cvp);
        let w0 = if pname == "universal" {
            unit_weights(&pat)
        } else {
            let row = rows.iter().find(|r| &r.pattern == pname && &r.beta_str == bstr).unwrap();
            weights_from(&pat, &row.weights).unwrap()
        };
        direct_solve(pname, bstr, geo, &pat, &cf, w0, &mut out);
    }

    // ---------------------------------------------------------- monotonicity
    println!("\n== 6. endpoint monotonicity on lower beta (weights of the endpoint row, constants evaluated at each beta)");
    for (pname, bstr) in &solve_targets {
        let pat = pats.iter().find(|p| &p.0 == pname).unwrap().1.clone();
        let geo = &geo_results[pname];
        let w = if pname == "universal" {
            unit_weights(&pat)
        } else {
            let row = rows.iter().find(|r| &r.pattern == pname && &r.beta_str == bstr).unwrap();
            weights_from(&pat, &row.weights).unwrap()
        };
        let top = beta_of(bstr);
        let mut prev_alpha: Option<Q> = None;
        let mut prev_cf: Option<Coef> = None;
        let mut ok = true;
        let mut npts = 0;
        let step = qf(5, 1000);
        let mut b = step.clone();
        let mut last = qi(0);
        while !top.lt(&b) {
            let cf = coefs(&b, &cvp);
            let (alpha, _, _) = alpha_of(geo, &w, &cf);
            if let Some(pa) = &prev_alpha {
                if alpha.lt(pa) {
                    ok = false;
                    println!("  {} alpha decreases at beta {}", pname, b.dec(3));
                }
            }
            if let Some(pc) = &prev_cf {
                for r in 1..=6 {
                    if cf.t[r].lt(&pc.t[r]) || cf.c[r].lt(&pc.c[r]) || cf.d[r].lt(&pc.d[r]) {
                        ok = false;
                        println!("  {} coefficient (r={}) decreases at beta {}", pname, r, b.dec(3));
                    }
                }
            }
            if !alpha.lt(&qi(1)) {
                ok = false;
                println!("  {} alpha not below one at beta {}", pname, b.dec(3));
            }
            prev_alpha = Some(alpha.clone());
            prev_cf = Some(cf);
            last = alpha;
            npts += 1;
            b = b.add(&step);
        }
        println!("{} (endpoint {}): grid of {} points (step .005), alpha nondecreasing and below one, t_r,C_r,D_r nondecreasing: {} (last alpha {})", pname, bstr, npts, ok, last.dec(12));
        if !ok {
            out.mismatches.push(format!("{} monotonicity grid failed", pname));
        }
    }

    // ---------------------------------------------------------- sizes
    println!("\n== 7. capped split thresholds (DS4c and DS4d)");
    // exact endpoint alpha and T from this program's own coefficients
    let u32c = coefs(&qf(32, 100), &cvp);
    let (a_u, _, _) = alpha_of(uni_geo, &w1, &u32c);
    let w4 = rows.iter().find(|r| r.pattern == "W4F" && r.beta_str == ".37").unwrap();
    let w4pat = &pats.iter().find(|p| p.0 == "W4F").unwrap().1;
    let w4w = weights_from(w4pat, &w4.weights).unwrap();
    let c37 = coefs(&qf(37, 100), &cvp);
    let (a_w, _, _) = alpha_of(&geo_results["W4F"], &w4w, &c37);
    println!("endpoint checks: universal alpha {} <= .983: {}; W4F alpha {} <= .965: {}", a_u.dec(15), a_u.le(&qf(983, 1000)), a_w.dec(15), a_w.le(&qf(965, 1000)));
    let wmax = w4.weights.iter().map(|x| x.1).max().unwrap();
    let wmin = w4.weights.iter().map(|x| x.1).min().unwrap();
    println!("W4F weights max/min {}/{} <= 27/20: {}", wmax, wmin, qf(wmax as i64, wmin as i64).le(&qf(27, 20)));
    if !(a_u.le(&qf(983, 1000)) && a_w.le(&qf(965, 1000)) && qf(wmax as i64, wmin as i64).le(&qf(27, 20))) {
        out.mismatches.push("conservative alpha or zeta input of sizes fails".into());
    }
    let t_u = u32c.t[6].clone();
    let t_w = c37.t[6].clone();
    println!("T universal {} (published 0.08190753039490065), T W4F {} (published 0.0965670775249237)", t_u.dec(17), t_w.dec(16));
    sizes(
        "universal .32",
        &qf(32, 100),
        &qf(983, 1000),
        &qi(1),
        &qf(1, 200),
        &t_u,
        &SizePub { k0: 128.83391821883254, kell: 312.6629331478261, sell: 25454689.839847963, rtail: 1954855585091144.2, j: 2077, n4c: "1954855585091146", r0: 1153, sstar: 2219, sdef: 2620.0, n4d: 467052 },
        &mut out,
    );
    sizes(
        "W4F .37",
        &qf(37, 100),
        &qf(965, 1000),
        &qf(27, 20),
        &qf(3, 250),
        &t_w,
        &SizePub { k0: 104.81019642558655, kell: 333.31246963041275, sell: 4827986.748781516, rtail: 64361055658928.03, j: 875, n4c: "64361055658930", r0: 488, sstar: 862, sdef: 1029.6666666666667, n4d: 196686 },
        &mut out,
    );

    println!("\n== 8. summary of mismatches with the published values");
    if out.mismatches.is_empty() {
        println!("none");
    } else {
        for m in &out.mismatches {
            println!("MISMATCH: {}", m);
        }
    }
}

// informative only (floating point, no decision): spectral radius of the linear map
// M_S obtained by freezing, at the weights w, which eliminated partners contribute.
// Since f >= M_S for every such selection, rho(M_S) <= the optimal alpha over all weights.
fn float_perron(geo: &GeomResult, pat: &Pattern, w: &[Q], cf: &Coef) -> f64 {
    let surv: Vec<usize> = (0..64).filter(|&c| pat.free[c] && !pat.elim[c]).collect();
    let n = surv.len();
    let rv: Vec<Vec<f64>> = surv
        .iter()
        .map(|&c| {
            let r = row_vec(&geo.aggs[&c], w, &geo.r_of, cf);
            surv.iter().map(|&c2| r[c2].to_f64()).collect()
        })
        .collect();
    let mut v = vec![1.0f64; n];
    let mut lam = 0.0;
    for _ in 0..4000 {
        let mut nv = vec![0.0; n];
        for i in 0..n {
            for j in 0..n {
                nv[i] += rv[i][j] * v[j];
            }
        }
        let s: f64 = nv.iter().cloned().fold(0.0, f64::max);
        lam = s;
        v = nv.iter().map(|x| x / s).collect();
    }
    lam
}

fn r_is_ok<T>(r: &Result<T, String>) -> bool {
    r.is_ok()
}

fn selftest() {
    // products and divisions against u128 arithmetic
    let mut x: u128 = 0x1234_5678_9abc_def0_1357_9bdf_0246_8ace;
    for i in 0..200u32 {
        x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407u128 + i as u128);
        let a = Nat(vec![x as u32, (x >> 32) as u32, (x >> 64) as u32, (x >> 96) as u32]);
        let mut a = a;
        a.trim();
        let y = (x >> 7) | 1;
        let b = Nat(vec![y as u32, (y >> 32) as u32, (y >> 64) as u32, (y >> 96) as u32]);
        let mut b = b;
        b.trim();
        let (q, r) = a.divrem(&b);
        assert!(q.mul(&b).add(&r) == a, "divrem identity");
        assert!(r.cmp_n(&b) == Ordering::Less);
        let lq = x / y;
        let lr = x % y;
        let lqn = { let mut n = Nat(vec![lq as u32, (lq >> 32) as u32, (lq >> 64) as u32, (lq >> 96) as u32]); n.trim(); n };
        let lrn = { let mut n = Nat(vec![lr as u32, (lr >> 32) as u32, (lr >> 64) as u32, (lr >> 96) as u32]); n.trim(); n };
        assert!(q == lqn && r == lrn, "u128 divrem agreement");
    }
    // large identity: (10^100 + 7)^3 / (10^100 + 7)
    let big = Nat::pow10(100).add(&Nat::from_u64(7));
    let cube = big.pow(3);
    let (q, r) = cube.divrem(&big);
    assert!(r.is_zero() && q == big.pow(2));
    // decimal round trip
    let s = "123456789012345678901234567890123456789";
    assert!(Nat::from_dec(s).to_dec() == s);
    // isqrt
    let n = Nat::from_dec("1000000000000000000000000000000000000000000000000000000000000000000002");
    let sq = n.isqrt();
    assert!(sq.mul(&sq).cmp_n(&n) != Ordering::Greater);
    let s1 = sq.add(&Nat::one());
    assert!(s1.mul(&s1).cmp_n(&n) == Ordering::Greater);
    // gcd
    let g = Nat::gcd(&Nat::from_dec("123456789123456789123456789").mul(&Nat::from_u64(35)), &Nat::from_dec("123456789123456789123456789").mul(&Nat::from_u64(21)));
    assert!(g == Nat::from_dec("123456789123456789123456789").mul(&Nat::from_u64(7)));
    // rational sanity
    let a = qf(1, 3).add(&qf(1, 6));
    assert!(a.cmp_q(&qf(1, 2)) == Ordering::Equal);
    let r2 = sqrt_hi(&qi(2));
    assert!(r2.sq().gt(&qi(2)) && sqrt_lo(&qi(2)).sq().lt(&qi(2)));
    println!("self-tests passed (200 u128 divisions, big division identity, decimal round trip, isqrt, gcd, rational, sqrt enclosure)");
}

// ---------------------------------------------------------------- direct solve
fn direct_solve(
    pname: &str,
    bstr: &str,
    geo: &GeomResult,
    pat: &Pattern,
    cf: &Coef,
    w0: Vec<Q>,
    out: &mut Out,
) {
    let surv: Vec<usize> = (0..64).filter(|&c| pat.free[c] && !pat.elim[c]).collect();
    let n = surv.len();
    let scale = Nat::pow10(20);
    let mut w = w0.clone();
    let mut final_ok = false;
    for iter in 0..5 {
        // matrix from the selection at the weights w
        let mut a: Vec<Vec<Z>> = Vec::new();
        for (i, &c) in surv.iter().enumerate() {
            let rv = row_vec(&geo.aggs[&c], &w, &geo.r_of, cf);
            let mut line = Vec::new();
            for (j, &c2) in surv.iter().enumerate() {
                let up = Z::from_nat(rv[c2].ceil_scaled(&scale));
                let diag = if i == j { Z::from_nat(scale.clone()) } else { Z::norm(false, Nat::zero()) };
                line.push(diag.sub(&up));
            }
            line.push(Z::from_nat(scale.clone()));
            a.push(line);
        }
        // fraction-free Gauss-Jordan (Bareiss)
        let mut prev = Z::from_nat(Nat::one());
        let mut fail = None;
        for k in 0..n {
            if a[k][k].is_zero() {
                fail = Some(k);
                break;
            }
            let p = a[k][k].clone();
            for i in 0..n {
                if i == k {
                    continue;
                }
                let aik = a[i][k].clone();
                for j in 0..=n {
                    if j == k {
                        continue;
                    }
                    let val = p.mul(&a[i][j]).sub(&aik.mul(&a[k][j])).div_exact(&prev);
                    a[i][j] = val;
                }
                a[i][k] = Z::norm(false, Nat::zero());
            }
            prev = p;
        }
        if let Some(k) = fail {
            println!("{} {}: zero pivot at {} (matrix not an M-matrix: no certificate)", pname, bstr, k);
            out.mismatches.push(format!("{} {} direct solve zero pivot", pname, bstr));
            return;
        }
        let det = a[0][0].clone();
        let mut xs = Vec::new();
        let mut all_pos = true;
        for i in 0..n {
            let num = a[i][n].clone();
            // w_i = num / det (det = a[i][i])
            let same_sign = num.neg == det.neg;
            if !same_sign || num.is_zero() {
                all_pos = false;
            }
            xs.push(num.m.clone());
        }
        if !all_pos {
            println!("{} {}: solution not componentwise positive (iteration {})", pname, bstr, iter);
            out.mismatches.push(format!("{} {} direct solve not positive", pname, bstr));
            return;
        }
        // nonlinear check with integer weights xs (common scaling is irrelevant, homogeneous)
        let mut wn = vec![qi(0); 64];
        for (i, &c) in surv.iter().enumerate() {
            wn[c] = Q::from_nat(xs[i].clone());
        }
        let (alpha, worst, rowv) = alpha_of(geo, &wn, cf);
        let selection_changed = {
            let mut changed = false;
            for &c in &surv {
                let r1 = row_vec(&geo.aggs[&c], &w, &geo.r_of, cf);
                let r2 = row_vec(&geo.aggs[&c], &wn, &geo.r_of, cf);
                for t in 0..64 {
                    if r1[t].cmp_q(&r2[t]) != Ordering::Equal {
                        changed = true;
                    }
                }
            }
            changed
        };
        let mut minratio_gap = qi(10);
        for (c, _, ratio) in &rowv {
            let _ = c;
            let g = qi(1).sub(ratio);
            if g.lt(&minratio_gap) {
                minratio_gap = g;
            }
        }
        println!(
            "{} {} direct solve iteration {}: {} classes, solution positive; nonlinear alpha at solved weights {} (worst {}), selection changed {}",
            pname, bstr, iter, n, alpha.dec(15), class_label(worst), selection_changed
        );
        let weights_str: Vec<String> = surv
            .iter()
            .enumerate()
            .map(|(i, &c)| format!("{}:{}", class_label(c), Q::norm(false, xs[i].clone(), xs[0].clone()).dec(5)))
            .take(6)
            .collect();
        println!("    solved weights relative to the first class (first six): {}", weights_str.join(" "));
        if !selection_changed {
            println!(
                "    selection consistent: f(w) = M_sel w <= w - (unit vector)(rounded outward at 1e-20); exact alpha < 1: {}; ratio spread = max (B/w) = {}",
                alpha.lt(&qi(1)),
                alpha.dec(15)
            );
            final_ok = alpha.lt(&qi(1));
            // informative floating Perron power iteration on the selected linear map
            let rv: Vec<Vec<f64>> = surv
                .iter()
                .map(|&c| {
                    let r = row_vec(&geo.aggs[&c], &wn, &geo.r_of, cf);
                    surv.iter().map(|&c2| r[c2].to_f64()).collect()
                })
                .collect();
            let mut v = vec![1.0f64; n];
            let mut lam = 0.0;
            for _ in 0..2000 {
                let mut nv = vec![0.0; n];
                for i in 0..n {
                    for j in 0..n {
                        nv[i] += rv[i][j] * v[j];
                    }
                }
                let s: f64 = nv.iter().cloned().fold(0.0, f64::max);
                lam = s;
                v = nv.iter().map(|x| x / s).collect();
            }
            println!("    informative (floating point, no decision): spectral radius of the selected map {:.12}", lam);
            break;
        }
        w = wn;
    }
    if !final_ok {
        out.mismatches.push(format!("{} {} direct solve did not certify", pname, bstr));
    }
}

// ---------------------------------------------------------------- sizes
struct SizePub {
    k0: f64,
    kell: f64,
    sell: f64,
    rtail: f64,
    j: u64,
    n4c: &'static str,
    r0: u64,
    sstar: u64,
    sdef: f64,
    n4d: u64,
}

fn rel(mine: &Q, publ: f64) -> String {
    let m = mine.to_f64();
    format!("{:+.2e}", (m - publ) / publ)
}

// smallest integer n >= lo with pred(n) true, pred monotone (false then true)
fn min_int(lo: u64, pred: &dyn Fn(u64) -> bool) -> u64 {
    let mut hi = lo.max(1);
    while !pred(hi) {
        hi *= 2;
    }
    let mut l = lo;
    if pred(l) {
        return l;
    }
    // pred(l) false, pred(hi) true
    while hi - l > 1 {
        let mid = (l + hi) / 2;
        if pred(mid) {
            hi = mid;
        } else {
            l = mid;
        }
    }
    hi
}

fn even_ceil(x: &Q) -> Nat {
    let c = x.ceil_int();
    if c.divrem_small(2).1 == 0 {
        c
    } else {
        c.add(&Nat::one())
    }
}

fn sizes(name: &str, beta: &Q, alpha: &Q, zeta: &Q, ell: &Q, tdirect: &Q, p: &SizePub, out: &mut Out) {
    println!("--- {}: alpha {} zeta {} ell {} T {}", name, alpha.dec(3), zeta.dec(3), ell.dec(4), tdirect.dec(12));
    let one = qi(1);
    let trec = beta.div(&qi(4));
    let ex = |x: &Q| exp_upper(x, false);
    let e1 = ex(ell);
    let e2 = ex(&ell.mul_i(2));
    let e32 = ex(&ell.mul(&qf(3, 2)));
    let e12 = ex(&ell.div(&qi(2)));
    let ii = zeta.mul(&alpha.qmax(&tdirect.mul_i(18)));
    let k0 = one.add(&trec.mul_i(6)).mul(&ii).div(&one.sub(alpha)).add(&trec.mul_i(6));
    let kell = one
        .add(&trec.mul_i(6).mul(&e1))
        .mul(&ii)
        .mul(&e2)
        .div(&one.sub(&alpha.mul(&e2)))
        .add(&trec.mul_i(6).mul(&e1));
    assert!(alpha.mul(&e2).lt(&one));
    let q = one.div(&one.add(ell)); // upper bound of exp(-ell)
    let omq = one.sub(&q);
    let sell = kell.mul(&e32).mul_i(2).div(&omq.sq());
    let s3 = one.add(&q.mul_i(4)).add(&q.sq()).div(&omq.pow(4)).sub(&one);
    // j: K q^(j-1) <= 1/100  <=>  K * 100 <= (1+ell)^(j-1)
    let onepl = one.add(ell);
    let j = {
        let target = kell.mul_i(100);
        1 + min_int(0, &|m| onepl.pow(m as u32).cmp_q(&target) != Ordering::Less)
    };
    let jq = Q::from_nat(Nat::from_u64(j));
    let n1 = qi(30);
    let n2 = k0.mul_i(36);
    let n3 = kell.mul(&e12).mul(&s3).mul_i(640);
    let n4 = sell.add(&jq.mul_i(2)).sub(&one).add(&jq.mul_i(80000));
    let nmax = n1.qmax(&n2).qmax(&n3).qmax(&n4);
    let n_c = even_ceil(&nmax);
    println!("DS4c: K0 {} (rel diff to published {}), K_ell {} ({}), S_ell {} ({}), S3 {}", k0.dec(10), rel(&k0, p.k0), kell.dec(10), rel(&kell, p.kell), sell.dec(6), rel(&sell, p.sell), s3.dec(4));
    println!("DS4c: R-tail threshold {} (rel {}), j {} (published {}), thresholds 30 / {} / {} / {}", n3.dec(2), rel(&n3, p.rtail), j, p.j, n2.dec(3), n3.dec(1), n4.dec(3));
    println!("DS4c: certified even N = {} (published {})", n_c.to_dec(), p.n4c);
    if j != p.j {
        out.mismatches.push(format!("{} DS4c j {} vs {}", name, j, p.j));
    }
    if n_c.to_dec() != p.n4c {
        out.mismatches.push(format!("{} DS4c N {} vs published {}", name, n_c.to_dec(), p.n4c));
    }
    // DS4c closing inequalities at N and at N-2
    for nn in [n_c.clone(), n_c.sub(&Nat::from_u64(2))] {
        let nq = Q::from_nat(nn.clone());
        let cf = one.div(&one.sub(&k0.mul(&nq.inv().mul_i(18).sub(&nq.sq().inv().mul_i(3)))));
        let near = nq.mul_i(2).add(&qi(3)).pow(4);
        let r = near.add(&kell.mul(&e12).mul(&nq.add(&qi(2)).pow(3)).mul(&s3).mul_i(80));
        let rn4 = r.div(&nq.pow(4));
        let delta = jq.mul_i(8).div(&nq.sub(&jq.mul_i(2)).add(&one).sub(&sell));
        let eps = kell.mul(&q.pow((j - 1) as u32));
        let rho = qf(1, 100).add(&sqrt_hi(&delta));
        let eta_sq = rho.sq().mul(&cf).mul(&rn4);
        let eta = sqrt_hi(&eta_sq);
        let ok = cf.le(&qi(2)) && rn4.le(&qi(21)) && delta.le(&qf(1, 10000)) && eps.le(&qf(1, 100)) && rho.le(&qf(2, 100)) && eta.lt(&qf(13, 100)) && rho.sq().add(&eta).lt(&one);
        println!(
            "DS4c at N={}: C_F {} R/N^4 {} delta {:.4e} eps {} rho {} eta {} -> all closing inequalities {}",
            nn.to_dec(), cf.dec(12), rn4.dec(9), delta.to_f64(), eps.dec(6), rho.dec(6), eta.dec(5), ok
        );
        if nn == n_c && !ok {
            out.mismatches.push(format!("{} DS4c closing inequalities fail at N", name));
        }
    }
    // DS4d
    let r0 = 1 + min_int(0, &|m| onepl.pow(m as u32).cmp_q(&kell) != Ordering::Less);
    // K q^(s-4) <= ell  <=>  K <= ell (1+ell)^(s-4); s >= 4
    let sstar = 4 + min_int(0, &|m| ell.mul(&onepl.pow(m as u32)).cmp_q(&kell) != Ordering::Less);
    let sdef = Q::from_nat(Nat::from_u64(sstar)).sub(&one).add(&ell.mul(&q).mul_i(2).div(&omq.sq()));
    let s0 = q.div(&omq);
    let s1 = q.div(&omq.sq());
    let s2 = q.mul(&one.add(&q)).div(&omq.pow(3));
    let s3p = q.mul(&one.add(&q.mul_i(4)).add(&q.sq())).div(&omq.pow(4));
    let r0q = Q::from_nat(Nat::from_u64(r0));
    let rbound = |nq: &Q| -> Q {
        let m = nq.add(&one).add(&r0q);
        let near = nq.mul_i(2).add(&r0q.mul_i(2)).add(&qi(3)).pow(4);
        let far = m.pow(3).mul(&s0).add(&m.sq().mul(&s1).mul_i(3)).add(&m.mul(&s2).mul_i(3)).add(&s3p);
        near.add(&far.mul_i(80))
    };
    let thr1 = k0.mul_i(198);
    let thr2 = sdef.add(&jq.mul_i(2)).sub(&one).add(&jq.mul_i(8).div(&qf(19, 100).sq()));
    let mut nd = even_ceil(&thr1.qmax(&thr2));
    loop {
        let nq = Q::from_nat(nd.clone());
        if rbound(&nq).div(&nq.pow(4)).le(&qi(18)) {
            break;
        }
        nd = nd.add(&Nat::from_u64(2));
    }
    println!("DS4d: r0 {} (published {}), s* {} ({}), S {} ({}), j {}", r0, p.r0, sstar, p.sstar, sdef.dec(6), p.sdef, j);
    println!("DS4d: thresholds 198 K0 = {}, layer = {}; certified even N = {} (published {})", thr1.dec(3), thr2.dec(3), nd.to_dec(), p.n4d);
    if r0 != p.r0 {
        out.mismatches.push(format!("{} DS4d r0 {} vs {}", name, r0, p.r0));
    }
    if sstar != p.sstar {
        out.mismatches.push(format!("{} DS4d s* {} vs {}", name, sstar, p.sstar));
    }
    if nd.to_u64() != p.n4d {
        out.mismatches.push(format!("{} DS4d N {} vs {}", name, nd.to_dec(), p.n4d));
    }
    for nn in [nd.clone(), nd.sub(&Nat::from_u64(2))] {
        let nq = Q::from_nat(nn.clone());
        let cfv = one.div(&one.sub(&k0.mul(&nq.inv().mul_i(18).sub(&nq.sq().inv().mul_i(3)))));
        let rn4 = rbound(&nq).div(&nq.pow(4));
        let delta = jq.mul_i(8).div(&nq.sub(&jq.mul_i(2)).add(&one).sub(&sdef));
        let eps = kell.mul(&q.pow((j - 1) as u32));
        let rho = qf(1, 100).add(&sqrt_hi(&delta));
        let eta_sq = rho.sq().mul(&cfv).mul(&rn4);
        let ok = cfv.le(&qf(11, 10))
            && rn4.le(&qi(18))
            && delta.le(&qf(19, 100).sq())
            && eps.le(&qf(1, 100))
            && eta_sq.le(&qf(792, 1000))
            && rho.sq().add(&sqrt_hi(&eta_sq)).lt(&one);
        println!(
            "DS4d at N={}: C_F {} R/N^4 {} delta {:.5} eps {} rho {} eta^2 {} -> all closing inequalities {}",
            nn.to_dec(), cfv.dec(9), rn4.dec(6), delta.to_f64(), eps.dec(6), rho.dec(6), eta_sq.dec(6), ok
        );
        if nn == nd && !ok {
            out.mismatches.push(format!("{} DS4d closing inequalities fail at N", name));
        }
    }
}
