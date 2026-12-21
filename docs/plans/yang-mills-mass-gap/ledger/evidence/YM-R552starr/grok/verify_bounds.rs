//! Independent exact checks for YM-R552star.
//! Standard library only, one thread.

use std::collections::HashMap;
use std::env;

const BASE: u64 = 1_000_000_000;

#[derive(Clone, Debug)]
struct Big {
    neg: bool,
    d: Vec<u32>,
}

impl Big {
    fn zero() -> Self {
        Big { neg: false, d: vec![] }
    }
    fn is_zero(&self) -> bool {
        self.d.is_empty()
    }
    fn norm(&mut self) {
        while self.d.last().copied() == Some(0) {
            self.d.pop();
        }
        if self.d.is_empty() {
            self.neg = false;
        }
    }
    fn from_u64(mut x: u64) -> Self {
        let mut d = Vec::new();
        while x > 0 {
            d.push((x % BASE) as u32);
            x /= BASE;
        }
        Big { neg: false, d }
    }
    fn from_i64(x: i64) -> Self {
        if x < 0 {
            let mut t = Big::from_u64((-x) as u64);
            t.neg = true;
            t.norm();
            t
        } else {
            Big::from_u64(x as u64)
        }
    }
    fn cmp_abs(&self, o: &Self) -> i32 {
        if self.d.len() != o.d.len() {
            return if self.d.len() > o.d.len() { 1 } else { -1 };
        }
        for i in (0..self.d.len()).rev() {
            if self.d[i] != o.d[i] {
                return if self.d[i] > o.d[i] { 1 } else { -1 };
            }
        }
        0
    }
    fn add_abs(a: &Self, b: &Self) -> Self {
        let n = a.d.len().max(b.d.len());
        let mut d = Vec::with_capacity(n + 1);
        let mut carry = 0u64;
        for i in 0..n {
            let av = if i < a.d.len() { a.d[i] as u64 } else { 0 };
            let bv = if i < b.d.len() { b.d[i] as u64 } else { 0 };
            let s = av + bv + carry;
            d.push((s % BASE) as u32);
            carry = s / BASE;
        }
        if carry > 0 {
            d.push(carry as u32);
        }
        let mut r = Big { neg: false, d };
        r.norm();
        r
    }
    fn sub_abs(a: &Self, b: &Self) -> Self {
        // a >= b in absolute value
        let mut d = Vec::with_capacity(a.d.len());
        let mut borrow = 0i64;
        for i in 0..a.d.len() {
            let av = a.d[i] as i64;
            let bv = if i < b.d.len() { b.d[i] as i64 } else { 0 };
            let mut v = av - bv - borrow;
            if v < 0 {
                v += BASE as i64;
                borrow = 1;
            } else {
                borrow = 0;
            }
            d.push(v as u32);
        }
        let mut r = Big { neg: false, d };
        r.norm();
        r
    }
    fn add(&self, o: &Self) -> Self {
        if self.neg == o.neg {
            let mut r = Big::add_abs(self, o);
            r.neg = self.neg && !r.is_zero();
            r
        } else if self.cmp_abs(o) >= 0 {
            let mut r = Big::sub_abs(self, o);
            r.neg = self.neg && !r.is_zero();
            r
        } else {
            let mut r = Big::sub_abs(o, self);
            r.neg = o.neg && !r.is_zero();
            r
        }
    }
    fn sub(&self, o: &Self) -> Self {
        let mut t = o.clone();
        if !t.is_zero() {
            t.neg = !t.neg;
        }
        self.add(&t)
    }
    fn mul(&self, o: &Self) -> Self {
        if self.is_zero() || o.is_zero() {
            return Big::zero();
        }
        let mut acc = vec![0u64; self.d.len() + o.d.len()];
        for i in 0..self.d.len() {
            let mut carry = 0u64;
            for j in 0..o.d.len() {
                let t = acc[i + j] + self.d[i] as u64 * o.d[j] as u64 + carry;
                acc[i + j] = t % BASE;
                carry = t / BASE;
            }
            let mut k = i + o.d.len();
            while carry > 0 {
                if k == acc.len() {
                    acc.push(0);
                }
                let t = acc[k] + carry;
                acc[k] = t % BASE;
                carry = t / BASE;
                k += 1;
            }
        }
        let d: Vec<u32> = acc.into_iter().map(|x| x as u32).collect();
        let mut r = Big {
            neg: self.neg ^ o.neg,
            d,
        };
        r.norm();
        r
    }
    fn div2(&self) -> (Self, u32) {
        let mut d = vec![0u32; self.d.len()];
        let mut rem = 0u64;
        for i in (0..self.d.len()).rev() {
            let cur = rem * BASE + self.d[i] as u64;
            d[i] = (cur / 2) as u32;
            rem = cur % 2;
        }
        let mut q = Big { neg: false, d };
        q.norm();
        (q, rem as u32)
    }
    fn shl1_add(&self, bit: u32) -> Self {
        let mut d = Vec::with_capacity(self.d.len() + 1);
        let mut carry = bit as u64;
        for &dig in &self.d {
            let t = (dig as u64) * 2 + carry;
            d.push((t % BASE) as u32);
            carry = t / BASE;
        }
        if carry > 0 {
            d.push(carry as u32);
        }
        let mut r = Big { neg: false, d };
        r.norm();
        r
    }
    fn div_mod(&self, o: &Self) -> (Self, Self) {
        if o.is_zero() {
            panic!("div0");
        }
        let nb = self.abs();
        let db = o.abs();
        if nb.cmp_abs(&db) < 0 {
            return (Big::zero(), self.clone());
        }
        // bits of the dividend, most significant first
        let mut bits = Vec::new();
        let mut t = nb.clone();
        while !t.is_zero() {
            let (q, r) = t.div2();
            bits.push(r);
            t = q;
        }
        let mut qdigits_bits: Vec<u32> = Vec::new();
        let mut r = Big::zero();
        for &bit in bits.iter().rev() {
            r = r.shl1_add(bit);
            if r.cmp_abs(&db) >= 0 {
                r = Big::sub_abs(&r, &db);
                qdigits_bits.push(1);
            } else {
                qdigits_bits.push(0);
            }
        }
        // qdigits_bits is MSB first
        let mut q = Big::zero();
        for bit in qdigits_bits {
            q = q.shl1_add(bit);
        }
        if (self.neg ^ o.neg) && !q.is_zero() {
            q.neg = true;
        }
        if self.neg && !r.is_zero() {
            r.neg = true;
        }
        (q, r)
    }
    fn abs(&self) -> Self {
        let mut t = self.clone();
        t.neg = false;
        t
    }
    fn gcd(a: &Self, b: &Self) -> Self {
        let mut x = a.abs();
        let mut y = b.abs();
        while !y.is_zero() {
            let r = x.div_mod(&y).1;
            x = y;
            y = r;
        }
        x
    }
}

impl PartialEq for Big {
    fn eq(&self, o: &Self) -> bool {
        self.neg == o.neg && self.d == o.d
    }
}

#[derive(Clone, Debug)]
struct Q {
    n: Big,
    d: Big, // > 0
}

impl Q {
    fn zero() -> Self {
        Q {
            n: Big::zero(),
            d: Big::from_u64(1),
        }
    }
    fn one() -> Self {
        Q {
            n: Big::from_u64(1),
            d: Big::from_u64(1),
        }
    }
    fn from_i64(x: i64) -> Self {
        Q {
            n: Big::from_i64(x),
            d: Big::from_u64(1),
        }
    }
    fn from_frac(n: i64, d: i64) -> Self {
        if d == 0 {
            panic!("zero den");
        }
        let mut q = Q {
            n: Big::from_i64(n),
            d: Big::from_i64(d.abs()),
        };
        if d < 0 && !q.n.is_zero() {
            q.n.neg = !q.n.neg;
        }
        q.reduce();
        q
    }
    fn reduce(&mut self) {
        if self.n.is_zero() {
            self.d = Big::from_u64(1);
            self.n.neg = false;
            return;
        }
        let sign = self.n.neg;
        let an = self.n.abs();
        let g = Big::gcd(&an, &self.d);
        self.n = an.div_mod(&g).0;
        self.n.neg = sign && !self.n.is_zero();
        self.d = self.d.abs().div_mod(&g).0;
        self.d.neg = false;
        if self.d.is_zero() {
            panic!("zero denominator after reduce");
        }
    }
    fn add(&self, o: &Self) -> Self {
        // n1/d1 + n2/d2 = (n1 d2 + n2 d1) / (d1 d2)
        let mut r = Q {
            n: self.n.mul(&o.d).add(&o.n.mul(&self.d)),
            d: self.d.mul(&o.d),
        };
        r.reduce();
        r
    }
    fn sub(&self, o: &Self) -> Self {
        let mut r = Q {
            n: self.n.mul(&o.d).sub(&o.n.mul(&self.d)),
            d: self.d.mul(&o.d),
        };
        r.reduce();
        r
    }
    fn mul(&self, o: &Self) -> Self {
        let mut r = Q {
            n: self.n.mul(&o.n),
            d: self.d.mul(&o.d),
        };
        r.reduce();
        r
    }
    fn div(&self, o: &Self) -> Self {
        if o.n.is_zero() {
            panic!("q div0");
        }
        let mut nn = self.n.mul(&o.d);
        let mut dd = self.d.mul(&o.n.abs());
        if o.n.neg && !nn.is_zero() {
            nn.neg = !nn.neg;
        }
        let mut r = Q { n: nn, d: dd };
        r.reduce();
        r
    }
    fn neg(&self) -> Self {
        let mut t = self.clone();
        if !t.n.is_zero() {
            t.n.neg = !t.n.neg;
        }
        t
    }
    fn cmp(&self, o: &Self) -> i32 {
        // compare n1 d2 vs n2 d1
        let a = self.n.mul(&o.d);
        let b = o.n.mul(&self.d);
        if a.neg != b.neg {
            return if a.neg { -1 } else { 1 };
        }
        let c = a.cmp_abs(&b);
        if a.neg {
            -c
        } else {
            c
        }
    }
    fn is_zero(&self) -> bool {
        self.n.is_zero()
    }
    fn is_neg(&self) -> bool {
        self.n.neg
    }
    fn abs(&self) -> Self {
        let mut t = self.clone();
        t.n.neg = false;
        t
    }
    /// decimal approximation, `digits` after the point, with a round-down (truncation toward 0)
    fn decimal(&self, digits: usize) -> String {
        let sign = if self.n.neg { "-" } else { "" };
        let (q, mut r) = self.n.abs().div_mod(&self.d);
        let mut s = format!("{}{}", sign, big_to_string(&q));
        s.push('.');
        for _ in 0..digits {
            r = r.mul(&Big::from_u64(10));
            let (dig, rr) = r.div_mod(&self.d);
            r = rr;
            let ch = if dig.is_zero() {
                '0'
            } else {
                char::from_digit(dig.d[0], 10).unwrap()
            };
            s.push(ch);
        }
        s
    }
}

fn big_to_string(b: &Big) -> String {
    if b.is_zero() {
        return "0".into();
    }
    let mut parts: Vec<String> = b.d.iter().rev().map(|x| x.to_string()).collect();
    // pad
    for i in 1..parts.len() {
        parts[i] = format!("{:09}", b.d[b.d.len() - 1 - i]);
    }
    parts.concat()
}

fn q_show(q: &Q) -> String {
    if q.d.d.len() == 1 && q.d.d[0] == 1 && !q.d.neg {
        big_signed(&q.n)
    } else {
        format!("{}/{}", big_signed(&q.n), big_to_string(&q.d))
    }
}

fn big_signed(b: &Big) -> String {
    if b.neg {
        format!("-{}", big_to_string(b))
    } else {
        big_to_string(b)
    }
}

#[derive(Clone)]
struct Iv {
    lo: Q,
    hi: Q,
}

fn iv_pt(q: Q) -> Iv {
    Iv { lo: q.clone(), hi: q }
}

fn iv_add(a: &Iv, b: &Iv) -> Iv {
    Iv { lo: a.lo.add(&b.lo), hi: a.hi.add(&b.hi) }
}

fn iv_sub(a: &Iv, b: &Iv) -> Iv {
    Iv { lo: a.lo.sub(&b.hi), hi: a.hi.sub(&b.lo) }
}

fn iv_mul(a: &Iv, b: &Iv) -> Iv {
    // both intervals positive
    Iv { lo: a.lo.mul(&b.lo), hi: a.hi.mul(&b.hi) }
}

fn iv_div(a: &Iv, b: &Iv) -> Iv {
    if b.lo.is_neg() || b.lo.is_zero() {
        panic!("div interval not positive");
    }
    Iv { lo: a.lo.div(&b.hi), hi: a.hi.div(&b.lo) }
}

fn iv_scale(a: &Iv, q: &Q) -> Iv {
    if q.is_neg() {
        Iv { lo: a.hi.mul(q), hi: a.lo.mul(q) }
    } else {
        Iv { lo: a.lo.mul(q), hi: a.hi.mul(q) }
    }
}

fn pow_q(q: &Q, n: u32) -> Q {
    let mut r = Q::one();
    let mut b = q.clone();
    let mut e = n;
    while e > 0 {
        if e & 1 == 1 {
            r = r.mul(&b);
        }
        e >>= 1;
        if e > 0 {
            b = b.mul(&b);
        }
    }
    r
}

fn floor_pos(q: &Q, digits: u32) -> Q {
    let mut scale = Big::from_u64(1);
    for _ in 0..digits {
        scale = scale.mul(&Big::from_u64(10));
    }
    let num = q.n.abs().mul(&scale);
    let (quot, _) = num.div_mod(&q.d);
    let mut out = Q { n: quot, d: scale };
    if q.n.neg && !out.n.is_zero() {
        out.n.neg = true;
    }
    out.reduce();
    out
}

fn ceil_pos(q: &Q, digits: u32) -> Q {
    let mut scale = Big::from_u64(1);
    for _ in 0..digits {
        scale = scale.mul(&Big::from_u64(10));
    }
    let num = q.n.abs().mul(&scale);
    let (quot, rem) = num.div_mod(&q.d);
    let mut qout = quot;
    if !rem.is_zero() {
        qout = qout.add(&Big::from_u64(1));
    }
    let mut out = Q { n: qout, d: scale };
    if q.n.neg && !out.n.is_zero() {
        // ceiling of a negative is toward zero if we built from abs; not used
        out.n.neg = true;
    }
    out.reduce();
    out
}

fn coarsen_to(iv: &Iv, digits: u32) -> Iv {
    Iv { lo: floor_pos(&iv.lo, digits), hi: ceil_pos(&iv.hi, digits) }
}

fn coarsen(iv: &Iv) -> Iv {
    coarsen_to(iv, 20)
}

fn contains(iv: &Iv, q: &Q) -> bool {
    iv.lo.cmp(q) <= 0 && iv.hi.cmp(q) >= 0
}

fn pi_bounds() -> Iv {
    // pi = 16 atan(1/5) - 4 atan(1/239), alternating series
    fn atan_iv(x: &Q, terms: u32) -> Iv {
        let mut sum = Q::zero();
        let mut xpow = x.clone(); // x^{2k+1}
        let x2 = x.mul(x);
        let mut last_term = Q::zero();
        for k in 0..terms {
            let term = xpow.div(&Q::from_i64(2 * k as i64 + 1));
            if k % 2 == 0 {
                sum = sum.add(&term);
            } else {
                sum = sum.sub(&term);
            }
            last_term = term;
            xpow = xpow.mul(&x2);
        }
        // next term is smaller and opposite the last included if terms>=1 and x<1
        // remainder has the sign of the next term (k=terms) and smaller magnitude than that term
        let next = xpow.div(&Q::from_i64(2 * terms as i64 + 1));
        let _ = last_term;
        if terms % 2 == 0 {
            // next term positive: sum < atan < sum+next
            Iv { lo: sum.clone(), hi: sum.add(&next) }
        } else {
            // next term negative: sum+next < atan < sum
            Iv { lo: sum.sub(&next), hi: sum }
        }
    }
    let a5 = atan_iv(&Q::from_frac(1, 5), 30);
    let a239 = atan_iv(&Q::from_frac(1, 239), 8);
    let sixteen = Q::from_i64(16);
    let four = Q::from_i64(4);
    coarsen_to(
        &Iv {
            lo: a5.lo.mul(&sixteen).sub(&a239.hi.mul(&four)),
            hi: a5.hi.mul(&sixteen).sub(&a239.lo.mul(&four)),
        },
        30,
    )
}

const SC: i128 = 1_000_000_000_000_000_000; // 1e18

fn q_floor_sc(q: &Q) -> i128 {
    let sc = Big::from_u64(SC as u64); // SC does not fit in u64
    let _ = sc;
    // q * 1e18, floor. 1e18 = 10^18.
    let mut scale = Big::from_u64(1);
    for _ in 0..18 {
        scale = scale.mul(&Big::from_u64(10));
    }
    let num = q.n.abs().mul(&scale);
    let (quot, _) = num.div_mod(&q.d);
    let s = big_to_i128(&quot);
    if q.n.neg { -s } else { s }
}

fn q_ceil_sc(q: &Q) -> i128 {
    let mut scale = Big::from_u64(1);
    for _ in 0..18 {
        scale = scale.mul(&Big::from_u64(10));
    }
    let num = q.n.abs().mul(&scale);
    let (quot, rem) = num.div_mod(&q.d);
    let mut s = big_to_i128(&quot);
    if !rem.is_zero() {
        s += 1;
    }
    if q.n.neg { -s } else { s }
}

fn big_to_i128(b: &Big) -> i128 {
    let mut x: i128 = 0;
    for d in b.d.iter().rev() {
        x = x * (BASE as i128) + *d as i128;
    }
    if b.neg { -x } else { x }
}

fn fix_to_q(x: i128) -> Q {
    let mut scale = Big::from_u64(1);
    for _ in 0..18 {
        scale = scale.mul(&Big::from_u64(10));
    }
    let neg = x < 0;
    let ax = if neg { -x } else { x };
    let mut n = Big::from_u64((ax as u128 % (BASE as u128)) as u64);
    // general
    let mut v = if neg { -x } else { x } as u128;
    let mut digits = Vec::new();
    if v == 0 {
        return Q::zero();
    }
    while v > 0 {
        digits.push((v % BASE as u128) as u32);
        v /= BASE as u128;
    }
    let mut nb = Big { neg: false, d: digits };
    nb.norm();
    if neg {
        nb.neg = true;
    }
    let mut q = Q { n: nb, d: scale };
    q.reduce();
    let _ = n;
    q
}

fn mul_div_sc(a: i128, b: i128) -> (i128, i128) {
    // a*b / SC, return (floor, ceil) for the mathematical value. a,b may be negative.
    let neg = (a < 0) ^ (b < 0);
    let aa = (a.unsigned_abs() as u128);
    let bb = (b.unsigned_abs() as u128);
    let prod = aa * bb; // fits: angles give < 1e37
    let sc = SC as u128;
    let q = prod / sc;
    let r = prod % sc;
    let mut lo = q as i128;
    let mut hi = q as i128;
    if r != 0 {
        hi += 1;
    }
    if neg {
        // value = -prod/SC, floor is more negative
        let flo = if r == 0 { -(q as i128) } else { -(q as i128) - 1 };
        let cei = -(q as i128);
        (flo, cei)
    } else {
        (lo, hi)
    }
}

fn floor_div_i128(a: i128, den: i128) -> i128 {
    if a >= 0 {
        a / den
    } else {
        let q = a / den;
        let r = a % den;
        if r != 0 { q - 1 } else { q }
    }
}

fn ceil_div_i128(a: i128, den: i128) -> i128 {
    if a >= 0 {
        let q = a / den;
        if a % den != 0 { q + 1 } else { q }
    } else {
        a / den
    }
}

fn iv_mul_div_sc(a0: i128, a1: i128, b0: i128, b1: i128) -> (i128, i128) {
    let mut lo = i128::MAX;
    let mut hi = i128::MIN;
    for &a in &[a0, a1] {
        for &b in &[b0, b1] {
            let (f, c) = mul_div_sc(a, b);
            if f < lo { lo = f; }
            if c > hi { hi = c; }
        }
    }
    (lo, hi)
}

fn iv_div_den(lo: i128, hi: i128, den: i128) -> (i128, i128) {
    (floor_div_i128(lo, den), ceil_div_i128(hi, den))
}

/// Enclosure of sin(x/SC). The Taylor terms decrease from the first term when
/// x^2 < 6, which holds for every angle strictly below pi/2. The tail after
/// the last included term lies between 0 and that next term.
fn sin_enclose(x: i128) -> (i128, i128) {
    if x < 0 {
        panic!("sin_enclose expects x >= 0");
    }
    if x == 0 {
        return (0, 0);
    }
    let (x2_lo, x2_hi) = mul_div_sc(x, x);
    if x2_hi >= 6 * SC {
        panic!("sin series not decreasing");
    }
    let mut t_lo = x;
    let mut t_hi = x;
    let mut s_lo = x;
    let mut s_hi = x;
    for k in 1..=14 {
        let den: i128 = (2 * k) * (2 * k + 1);
        let prod = iv_mul_div_sc(t_lo, t_hi, x2_lo, x2_hi);
        let quot = iv_div_den(prod.0, prod.1, den);
        let n_lo = -quot.1;
        let n_hi = -quot.0;
        if k == 14 {
            let rem_lo = n_lo.min(0);
            let rem_hi = n_hi.max(0);
            let lo = s_lo + rem_lo;
            let hi = s_hi + rem_hi;
            if lo > hi {
                panic!("sin enclosure inverted");
            }
            return (lo, hi);
        }
        t_lo = n_lo;
        t_hi = n_hi;
        s_lo += t_lo;
        s_hi += t_hi;
    }
    unreachable!()
}

/// Enclosure of cos(x/SC). After the linear term the Taylor terms decrease when
/// x^2 < 12. The tail is bounded by the first omitted term.
fn cos_enclose(x: i128) -> (i128, i128) {
    if x < 0 {
        panic!("cos_enclose expects x >= 0");
    }
    if x == 0 {
        return (SC, SC);
    }
    let (x2_lo, x2_hi) = mul_div_sc(x, x);
    if x2_hi >= 12 * SC {
        panic!("cos series not decreasing after the first term");
    }
    let mut t_lo = SC;
    let mut t_hi = SC;
    let mut s_lo = SC;
    let mut s_hi = SC;
    for k in 1..=14 {
        let den: i128 = (2 * k - 1) * (2 * k);
        let prod = iv_mul_div_sc(t_lo, t_hi, x2_lo, x2_hi);
        let quot = iv_div_den(prod.0, prod.1, den);
        let n_lo = -quot.1;
        let n_hi = -quot.0;
        if k == 14 {
            let rem_lo = n_lo.min(0);
            let rem_hi = n_hi.max(0);
            let lo = s_lo + rem_lo;
            let hi = s_hi + rem_hi;
            if lo > hi {
                panic!("cos enclosure inverted");
            }
            return (lo, hi);
        }
        t_lo = n_lo;
        t_hi = n_hi;
        s_lo += t_lo;
        s_hi += t_hi;
    }
    unreachable!()
}

fn sin_fix(x_lo: i128, x_hi: i128) -> (i128, i128) {
    // sin is increasing on [0, pi/2].
    let (lo, _) = sin_enclose(x_lo);
    let (_, hi) = sin_enclose(x_hi);
    if lo > hi {
        panic!("sin_fix inverted");
    }
    (lo, hi)
}

fn cos_fix(x_lo: i128, x_hi: i128) -> (i128, i128) {
    // cos is decreasing on [0, pi/2].
    let (lo, _) = cos_enclose(x_hi);
    let (_, hi) = cos_enclose(x_lo);
    if lo > hi {
        panic!("cos_fix inverted");
    }
    (lo, hi)
}

fn sin_bounds_at(x: &Q, _terms: u32) -> Iv {
    let z = q_floor_sc(x);
    let (lo, hi) = sin_fix(z, q_ceil_sc(x));
    Iv { lo: fix_to_q(lo), hi: fix_to_q(hi) }
}

fn cos_bounds_at(x: &Q, _terms: u32) -> Iv {
    let (lo, hi) = cos_fix(q_floor_sc(x), q_ceil_sc(x));
    Iv { lo: fix_to_q(lo), hi: fix_to_q(hi) }
}

#[derive(Clone)]
struct Mode {
    u: Iv,
    p: Iv,
}

fn mode_table(r: i64, pi: &Iv) -> Vec<Mode> {
    let mut out = Vec::new();
    let den = Q::from_i64(2 * (r + 1));
    for j in (1..=r).filter(|j| j % 2 == 1) {
        let jf = Q::from_i64(j);
        let th_lo = pi.lo.mul(&jf).div(&den);
        let th_hi = pi.hi.mul(&jf).div(&den);
        let s_lo = sin_bounds_at(&th_lo, 18).lo;
        let s_hi = sin_bounds_at(&th_hi, 18).hi;
        let c_lo = cos_bounds_at(&th_hi, 18).lo;
        let c_hi = cos_bounds_at(&th_lo, 18).hi;
        if c_lo.cmp(&Q::zero()) <= 0 {
            panic!("cos not positive r {} j {}", r, j);
        }
        let u = Iv {
            lo: s_lo.mul(&s_lo).div(&c_hi.mul(&c_hi)),
            hi: s_hi.mul(&s_hi).div(&c_lo.mul(&c_lo)),
        };
        let u = coarsen(&u);
        let scale = Q::from_i64(r * (r + 1));
        let two = Q::from_i64(2);
        // P = 2/(r(r+1) u)
        let p = Iv {
            lo: two.div(&scale.mul(&u.hi)),
            hi: two.div(&scale.mul(&u.lo)),
        };
        out.push(Mode { u, p: coarsen(&p) });
    }
    out
}

fn expect_q(sides: [i64; 4], tables: &[Vec<Mode>]) -> Iv {
    // tables aligned with sides, but we pass the four tables directly
    let t = tables;
    let mut acc = iv_pt(Q::zero());
    let four = Q::from_i64(4);
    let one = Q::one();
    for a in &t[0] {
        for b in &t[1] {
            for c in &t[2] {
                for d in &t[3] {
                    let prob = iv_mul(&iv_mul(&a.p, &b.p), &iv_mul(&c.p, &d.p));
                    let one_u = [
                        iv_add(&iv_pt(one.clone()), &a.u),
                        iv_add(&iv_pt(one.clone()), &b.u),
                        iv_add(&iv_pt(one.clone()), &c.u),
                        iv_add(&iv_pt(one.clone()), &d.u),
                    ];
                    let prod = iv_mul(&iv_mul(&one_u[0], &one_u[1]), &iv_mul(&one_u[2], &one_u[3]));
                    let sumu = iv_add(&iv_add(&a.u, &b.u), &iv_add(&c.u, &d.u));
                    let term = iv_div(&iv_mul(&prob, &prod), &iv_scale(&sumu, &four));
                    // Outward coarsening keeps the enclosure and stops the denominator from growing.
                    acc = coarsen(&iv_add(&acc, &coarsen(&term)));
                }
            }
        }
    }
    coarsen(&acc)
}

fn gamma_of(e: &Iv) -> Iv {
    // 1/E, E positive
    iv_div(&iv_pt(Q::one()), e)
}

fn report_gamma(label: &str, sides: [i64; 4], g: &Iv) {
    println!(
        "{} sides {:?} gamma in [{}, {}]",
        label,
        sides,
        g.lo.decimal(10),
        g.hi.decimal(10)
    );
}

fn trig_and_exp_selftest(pi: &Iv) {
    let half = Q::from_frac(1, 2);
    let sixth_lo = pi.lo.div(&Q::from_i64(6));
    let sixth_hi = pi.hi.div(&Q::from_i64(6));
    let s6 = Iv {
        lo: sin_bounds_at(&sixth_lo, 0).lo,
        hi: sin_bounds_at(&sixth_hi, 0).hi,
    };
    println!(
        "sin(pi/6) [{}, {}] contains 1/2? {}",
        s6.lo.decimal(14),
        s6.hi.decimal(14),
        contains(&s6, &half)
    );
    let third_lo = pi.lo.div(&Q::from_i64(3));
    let third_hi = pi.hi.div(&Q::from_i64(3));
    let c3 = Iv {
        lo: cos_bounds_at(&third_hi, 0).lo,
        hi: cos_bounds_at(&third_lo, 0).hi,
    };
    println!(
        "cos(pi/3) [{}, {}] contains 1/2? {}",
        c3.lo.decimal(14),
        c3.hi.decimal(14),
        contains(&c3, &half)
    );
    let halfpi_lo = pi.lo.div(&Q::from_i64(2));
    let halfpi_hi = pi.hi.div(&Q::from_i64(2));
    let s90 = Iv {
        lo: sin_bounds_at(&halfpi_lo, 0).lo,
        hi: sin_bounds_at(&halfpi_hi, 0).hi,
    };
    println!(
        "sin(pi/2) [{}, {}] contains 1? {}",
        s90.lo.decimal(14),
        s90.hi.decimal(14),
        contains(&s90, &Q::one())
    );
    // exp(1) must meet the 25-term series window, which contains e.
    let mut sum = Q::one();
    let mut term = Q::one();
    for k in 1..25 {
        term = term.div(&Q::from_i64(k));
        sum = sum.add(&term);
    }
    let next = term.div(&Q::from_i64(25));
    let eiv = exp_bounds(&Q::one(), 40);
    let lo_ok = eiv.lo.cmp(&sum.add(&next)) <= 0;
    let hi_ok = eiv.hi.cmp(&sum) >= 0;
    println!(
        "exp(1) [{}, {}] meets series window? {}",
        eiv.lo.decimal(14),
        eiv.hi.decimal(14),
        lo_ok && hi_ok
    );
    if !contains(&s6, &half) || !contains(&c3, &half) || !contains(&s90, &Q::one()) || !lo_ok || !hi_ok {
        panic!("trig/exp selftest failed");
    }
}

fn check_calibration(pi: &Iv) {
    println!("pi in [{}, {}]", pi.lo.decimal(20), pi.hi.decimal(20));
    trig_and_exp_selftest(pi);
    // 22/7 is a famous upper bound; 333/106 lower-ish. Just print containment of 355/113 neighborhood.
    let cache: Vec<Vec<Mode>> = (0..=6).map(|r| if r == 0 { Vec::new() } else { mode_table(r, pi) }).collect();
    for r in 1..=6 {
        let mut s = iv_pt(Q::zero());
        for m in &cache[r as usize] {
            s = iv_add(&s, &m.p);
        }
        println!(
            "r={} modes {} sum P in [{}, {}]",
            r,
            cache[r as usize].len(),
            s.lo.decimal(12),
            s.hi.decimal(12)
        );
    }
    let targets = [
        (2i64, 27i64, 16i64),
        (3, 567, 376),
        (4, 625, 501),
    ];
    for (r, n, d) in targets {
        let t = mode_table(r, pi);
        let tables = [&t, &t, &t, &t];
        // expect_q wants a slice of vecs; rebuild
        let owned = [t.clone(), t.clone(), t.clone(), t.clone()];
        let e = expect_q([r, r, r, r], &owned);
        let g = gamma_of(&e);
        let exact = Q::from_frac(n, d);
        println!(
            "cube {} gamma [{}, {}] contains {}/{}? {}  E [{}, {}]",
            r,
            g.lo.decimal(12),
            g.hi.decimal(12),
            n,
            d,
            contains(&g, &exact),
            e.lo.decimal(12),
            e.hi.decimal(12)
        );
        if !contains(&g, &exact) {
            println!("CALIBRATION FAIL cube {}", r);
        }
    }
    let _ = cache;
}

fn check_samples(pi: &Iv) {
    let specs = [
        ([5, 5, 5, 5], "cube5"),
        ([6, 5, 5, 5], "6x5x5x5"),
        ([6, 6, 5, 4], "6x6x5x4"),
        ([6, 6, 6, 6], "cube6"),
    ];
    for (sides, name) in specs {
        let tables: Vec<Vec<Mode>> = sides.iter().map(|&r| mode_table(r, pi)).collect();
        let e = expect_q(sides, &tables);
        let g = gamma_of(&e);
        report_gamma(name, sides, &g);
        let one = Q::one();
        if g.hi.cmp(&one) < 0 {
            println!("  UPPER < 1, so gamma < 1");
        } else if g.lo.cmp(&one) > 0 {
            println!("  LOWER > 1, so gamma > 1");
        } else {
            println!("  interval straddles 1");
        }
    }
}

fn check_shape_census(pi: &Iv) {
    // cache mode tables 1..=15
    let tables: Vec<Vec<Mode>> = (0..=15).map(|r| if r == 0 { Vec::new() } else { mode_table(r, pi) }).collect();
    let mut outside = Vec::new();
    let mut side5 = Vec::new();
    for r1 in 1..=15 {
        for r2 in 1..=r1 {
            for r3 in 1..=r2 {
                for r4 in 1..=r3 {
                    let prod = r1 * r2 * r3 * r4;
                    if r1 <= 5 {
                        side5.push([r1, r2, r3, r4]);
                    }
                    if prod > 750 {
                        continue;
                    }
                    let in_a = r4 <= 2;
                    let in_b = r3 == 3 && r4 == 3;
                    if !in_a && !in_b {
                        outside.push([r1, r2, r3, r4]);
                    }
                }
            }
        }
    }
    println!("shapes outside (a)(b) with product <= 750: {}", outside.len());
    println!("shapes with sides <= 5 (r1>=...>=r4): {}", side5.len());
    let mut below = Vec::new();
    let mut above = 0i32;
    let mut straddles = 0i32;
    let mut min_lo = Q::from_i64(100);
    let mut min_label = [0i64; 4];
    for s in &outside {
        let ts = [
            tables[s[0] as usize].clone(),
            tables[s[1] as usize].clone(),
            tables[s[2] as usize].clone(),
            tables[s[3] as usize].clone(),
        ];
        let g = gamma_of(&expect_q(*s, &ts));
        if g.hi.cmp(&Q::one()) < 0 {
            below.push((*s, g.lo.decimal(8), g.hi.decimal(8)));
        } else if g.lo.cmp(&Q::one()) <= 0 {
            straddles += 1;
            println!("  straddles 1: {:?} [{}, {}]", s, g.lo.decimal(8), g.hi.decimal(8));
        } else {
            above += 1;
        }
        if g.lo.cmp(&min_lo) < 0 {
            min_lo = g.lo.clone();
            min_label = *s;
        }
    }
    println!("outside (a)(b), product<=750, proved gamma>1: {}", above);
    println!("outside (a)(b), product<=750, gamma upper<1: {}", below.len());
    for b in &below {
        println!("  {:?} in [{}, {}]", b.0, b.1, b.2);
    }
    println!("straddling 1: {}", straddles);
    println!("smallest lower endpoint at {:?} value {}", min_label, min_lo.decimal(8));

    let mut s5_below = 0i32;
    let mut s5_min = Q::from_i64(100);
    let mut s5_at = [0i64; 4];
    for s in &side5 {
        let ts = [
            tables[s[0] as usize].clone(),
            tables[s[1] as usize].clone(),
            tables[s[2] as usize].clone(),
            tables[s[3] as usize].clone(),
        ];
        let g = gamma_of(&expect_q(*s, &ts));
        if g.hi.cmp(&Q::one()) < 0 {
            s5_below += 1;
            println!("  side<=5 below 1: {:?}", s);
        }
        if g.lo.cmp(&s5_min) < 0 {
            s5_min = g.lo.clone();
            s5_at = *s;
        }
    }
    println!(
        "sides<=5 with gamma upper<1: {} ; smallest lower at {:?} = {}",
        s5_below,
        s5_at,
        s5_min.decimal(8)
    );
}

fn exp_bounds(x: &Q, terms: u32) -> Iv {
    // x >= 0 and x < terms. Each term is coarsened to 18 decimals outward,
    // so the lower sum is <= the partial sum and the upper sum plus a
    // geometric tail is >= exp(x).
    if x.is_neg() {
        panic!("exp_bounds expects x >= 0");
    }
    if x.cmp(&Q::from_i64(terms as i64)) >= 0 {
        panic!("exp tail needs x < terms");
    }
    let mut sum_lo = Q::one();
    let mut sum_hi = Q::one();
    let mut term_lo = Q::one();
    let mut term_hi = Q::one();
    for k in 1..terms {
        let den = Q::from_i64(k as i64);
        term_lo = floor_pos(&term_lo.mul(x).div(&den), 18);
        term_hi = ceil_pos(&term_hi.mul(x).div(&den), 18);
        sum_lo = sum_lo.add(&term_lo);
        sum_hi = sum_hi.add(&term_hi);
    }
    let next_hi = ceil_pos(&term_hi.mul(x).div(&Q::from_i64(terms as i64)), 18);
    let ratio = x.div(&Q::from_i64(terms as i64));
    let tail = next_hi.div(&Q::one().sub(&ratio));
    Iv { lo: sum_lo, hi: sum_hi.add(&tail) }
}

fn ln_bounds(w: &Q, terms: u32) -> Iv {
    // w > 1. u = (w-1)/(w+1) in (0,1).
    // ln w = 2 sum_{k=0}^{∞} u^{2k+1}/(2k+1), tail after N terms
    // < 2 * u^{2N+1}/((2N+1)(1-u^2)).
    // Powers are coarsened to 16 decimals so denominators stay short.
    if w.cmp(&Q::one()) <= 0 {
        panic!("ln_bounds expects w > 1");
    }
    let u_exact = w.sub(&Q::one()).div(&w.add(&Q::one()));
    let u_lo = floor_pos(&u_exact, 16);
    let u_hi = ceil_pos(&u_exact, 16);
    if u_lo.is_neg() || u_hi.cmp(&Q::one()) >= 0 {
        panic!("u out of (0,1)");
    }
    let u2_lo = floor_pos(&u_lo.mul(&u_lo), 16);
    let u2_hi = ceil_pos(&u_hi.mul(&u_hi), 16);
    if u2_hi.cmp(&Q::one()) >= 0 {
        panic!("u^2 tail ratio");
    }
    let mut p_lo = u_lo.clone();
    let mut p_hi = u_hi.clone();
    let mut sum_lo = Q::zero();
    let mut sum_hi = Q::zero();
    for k in 0..terms {
        let den = Q::from_i64(2 * k as i64 + 1);
        sum_lo = sum_lo.add(&floor_pos(&p_lo.div(&den), 16));
        sum_hi = sum_hi.add(&ceil_pos(&p_hi.div(&den), 16));
        p_lo = floor_pos(&p_lo.mul(&u2_lo), 16);
        p_hi = ceil_pos(&p_hi.mul(&u2_hi), 16);
    }
    let next = p_hi.div(&Q::from_i64(2 * terms as i64 + 1));
    let tail = next.div(&Q::one().sub(&u2_hi));
    let two = Q::from_i64(2);
    Iv { lo: sum_lo.mul(&two), hi: sum_hi.add(&tail).mul(&two) }
}

fn isqrt(n: &Big) -> Big {
    if n.is_zero() {
        return Big::zero();
    }
    let mut x = n.abs();
    loop {
        let (q, _) = n.div_mod(&x);
        let (y, _) = x.add(&q).div2();
        if y.cmp_abs(&x) >= 0 {
            return x;
        }
        x = y;
    }
}

fn sqrt_bounds(s: &Q) -> Iv {
    // sqrt(n/d) = sqrt(n*d*S^2)/(d*S), S = 10^18, so the gap is one unit of S.
    if s.is_neg() || s.is_zero() {
        panic!("sqrt of nonpositive");
    }
    let mut scale = Big::from_u64(1);
    for _ in 0..18 {
        scale = scale.mul(&Big::from_u64(10));
    }
    let m = s.n.abs().mul(&s.d).mul(&scale).mul(&scale);
    let r = isqrt(&m);
    let den = s.d.mul(&scale);
    let mut lo = Q { n: r.clone(), d: den.clone() };
    lo.reduce();
    let perfect = r.mul(&r).cmp_abs(&m) == 0;
    let hi_n = if perfect { r } else { r.add(&Big::from_u64(1)) };
    let mut hi = Q { n: hi_n, d: den };
    hi.reduce();
    Iv { lo, hi }
}

fn arcsinh_bounds(z: &Q) -> Iv {
    // ln(z + sqrt(z^2+1)), then coarsened. z > 0.
    let s = sqrt_bounds(&z.mul(z).add(&Q::one()));
    let arg_lo = floor_pos(&z.add(&s.lo), 20);
    let arg_hi = ceil_pos(&z.add(&s.hi), 20);
    if arg_lo.cmp(&Q::one()) <= 0 {
        panic!("arcsinh arg");
    }
    let ln_lo = ln_bounds(&arg_lo, 30).lo;
    let ln_hi = ln_bounds(&arg_hi, 30).hi;
    coarsen_to(&Iv { lo: ln_lo, hi: ln_hi }, 16)
}

fn kappa_gap(ml: i64, n: i64, plus_one: bool) -> Iv {
    // kappa = 2 arcsinh(mu/2), mu = ml/n, gap = h or h+1, h=floor(n/2)
    let mu = Q::from_frac(ml, n);
    let half = mu.div(&Q::from_i64(2));
    let a = arcsinh_bounds(&half);
    let two = Q::from_i64(2);
    let h = n / 2;
    let gap = if plus_one { h + 1 } else { h };
    let g = Q::from_i64(gap);
    Iv { lo: a.lo.mul(&two).mul(&g), hi: a.hi.mul(&two).mul(&g) }
}

fn one_minus_exp_pow(x_lo: &Q, power: u32) -> Q {
    // lower bound of (1 - exp(-x))^power given x >= x_lo > 0
    // exp(-x) <= exp(-x_lo) <= 1/exp_lo(x_lo)
    let e = exp_bounds(x_lo, 60);
    let rho_hi = Q::one().div(&e.lo); // upper bound of e^{-x}
    let base = Q::one().sub(&rho_hi);
    if base.is_neg() || base.is_zero() {
        panic!("base not positive");
    }
    pow_q(&base, power)
}

fn check_section6() {
    let t6 = Q::from_frac(37388479795, 43172762984);
    let t7 = Q::from_frac(39917366858579, 55481353566432);
    let t8 = Q::from_frac(255567258048, 422323349053);
    let t16 = Q::from_frac(434927078912, 2043524571361);
    println!("thresholds {} {} {} {}", t6.decimal(8), t7.decimal(8), t8.decimal(8), t16.decimal(8));

    // rational cubic lower bound for n>=5, ml=9, gap=h+1
    let mut cubic_ok = true;
    let mut cubic_min = Q::from_i64(100);
    for n in 5..=200 {
        let h1 = n / 2 + 1;
        let mu = Q::from_frac(9, n);
        let mu3 = mu.mul(&mu).mul(&mu);
        let corr = mu3.div(&Q::from_i64(48));
        let l = mu.sub(&corr).mul(&Q::from_i64(h1));
        let target = Q::from_frac(9, 2);
        if l.cmp(&target) < 0 {
            cubic_ok = false;
            println!("cubic bound below 4.5 at n={} L={}", n, l.decimal(8));
        }
        if l.cmp(&cubic_min) < 0 {
            cubic_min = l;
        }
    }
    println!("ml=9 cubic lower bound >= 4.5 for n=5..200? {} closest {}", cubic_ok, cubic_min.decimal(8));

    for n in [2i64, 3, 4] {
        let kg = kappa_gap(9, n, true);
        let target = Q::from_frac(9, 2);
        println!(
            "n={} kappa(h+1) in [{}, {}] >= 4.5? {}",
            n,
            kg.lo.decimal(8),
            kg.hi.decimal(8),
            kg.lo.cmp(&target) >= 0
        );
    }

    let half = Q::from_frac(9, 2);
    let lower = one_minus_exp_pow(&half, 12);
    let cap = Q::from_frac(8745, 10000);
    let cap2 = Q::from_frac(86603, 100000);
    println!("(1-e^{{-9/2}})^12 >= {}", lower.decimal(12));
    println!("  >= 0.8745? {}  >= 0.86603? {}  > side6 threshold? {}",
        lower.cmp(&cap) >= 0,
        lower.cmp(&cap2) >= 0,
        lower.cmp(&t6) > 0);

    // Proca ml=10, gap = h, claim n=6,8,10 and all n>=12
    let mut proca_fail = Vec::new();
    for n in 2..=200 {
        let kg = kappa_gap(10, n, false);
        if kg.lo.is_zero() || kg.lo.is_neg() {
            println!("proca ml=10 n={} gap lower {}", n, kg.lo.decimal(6));
            continue;
        }
        let lower = one_minus_exp_pow(&kg.lo, 12);
        let pass = lower.cmp(&t6) > 0;
        let claimed = n == 6 || n == 8 || n == 10 || n >= 12;
        if claimed && !pass {
            proca_fail.push(n);
            println!("PROCA CLAIM FAIL n={} lower {} gap {}", n, lower.decimal(8), kg.lo.decimal(6));
        }
        if !claimed && pass && n <= 16 {
            println!("proca ml=10 also passes unclaimed n={} lower {}", n, lower.decimal(8));
        }
    }
    println!("proca ml=10 claimed failures among n=2..200: {:?}", proca_fail);

    // ml=9 Proca: even n>=16 and all n>=68
    let mut p9_fail = Vec::new();
    for n in 2..=200 {
        let kg = kappa_gap(9, n, false);
        if kg.lo.cmp(&Q::zero()) <= 0 {
            continue;
        }
        let lower = one_minus_exp_pow(&kg.lo, 12);
        let pass = lower.cmp(&t6) > 0;
        let claimed = (n % 2 == 0 && n >= 16) || n >= 68;
        if claimed && !pass {
            p9_fail.push(n);
            println!("PROCA ml=9 CLAIM FAIL n={} lower {}", n, lower.decimal(8));
        }
    }
    println!("proca ml=9 claimed failures n=2..200: {:?}", p9_fail);

    // Tail n >= 201. h >= (n-1)/2, and L(n) = (n-1)/2 * (mu - mu^3/48) is increasing, so n=201 is the worst.
    for (ml, label) in [(10i64, "ml=10"), (9, "ml=9")] {
        let n = 201i64;
        let h1 = (n - 1) / 2;
        let mu = Q::from_frac(ml, n);
        let corr = mu.mul(&mu).mul(&mu).div(&Q::from_i64(48));
        let l = mu.sub(&corr).mul(&Q::from_i64(h1));
        let lower = one_minus_exp_pow(&l, 12);
        println!(
            "tail {} n>=201 cubic exponent {}  (1-e^{{-L}})^12 >= {} > T6? {}",
            label,
            l.decimal(8),
            lower.decimal(10),
            lower.cmp(&t6) > 0
        );
    }

    // massless upper bounds
    let pi = pi_bounds();
    for r in [6i64, 7, 8, 16] {
        let mut max_hi = Q::zero();
        let mut at = 0i64;
        for n in 2..=40 {
            let h = n / 2;
            let big_n = r * n + h + 1;
            let mlen = n + h + 1;
            let ang_small_lo = pi.lo.div(&Q::from_i64(2 * big_n));
            let ang_small_hi = pi.hi.div(&Q::from_i64(2 * big_n));
            let ang_big_lo = pi.lo.div(&Q::from_i64(2 * mlen));
            let ang_big_hi = pi.hi.div(&Q::from_i64(2 * mlen));
            // sin(small)/sin(big), small < big, both in (0, pi/2)
            let s_small_hi = sin_bounds_at(&ang_small_hi, 16).hi;
            let s_big_lo = sin_bounds_at(&ang_big_lo, 16).lo;
            let ratio = s_small_hi.div(&s_big_lo);
            let ratio2 = ratio.mul(&ratio);
            let factor = Q::one().add(&Q::from_i64(2 * (r - 1) * h).div(&Q::from_i64(big_n)));
            let f4 = pow_q(&factor, 4);
            let upper = ratio2.mul(&f4);
            if upper.cmp(&max_hi) > 0 {
                max_hi = upper;
                at = n;
            }
        }
        let thresh = match r {
            6 => t6.clone(),
            7 => t7.clone(),
            8 => t8.clone(),
            _ => t16.clone(),
        };
        println!(
            "massless r={} max rigorous upper {} at n={}  < threshold {}? {}",
            r,
            max_hi.decimal(8),
            at,
            thresh.decimal(8),
            max_hi.cmp(&thresh) < 0
        );
    }

    // U(1) displayed expression
    let u1 = pow_q(&Q::from_frac(3, 13), 2)
        .mul(&Q::from_frac(18, 13))
        .mul(&pow_q(&Q::from_frac(23, 13), 3));
    println!("U(1) expression = {} ≈ {}", q_show(&u1), u1.decimal(8));

    // lambda at g=0.95 side 6
    let kappa = Q::from_frac(1122491837584, 991967816189);
    let loss = Q::from_frac(972100474670, 991967816189);
    let lam = kappa.mul(&Q::from_frac(95, 100)).sub(&loss);
    println!("lambda at g=0.95: {} ≈ {}  vs 0.095: cmp {}", q_show(&lam), lam.decimal(8), lam.cmp(&Q::from_frac(95, 1000)));

    // split angles
    let a8 = pow_q(&Q::from_frac(9591, 10000), 12);
    let a8b = pow_q(&Q::from_frac(9590, 10000), 12);
    println!("(0.9591)^12 = {} > T8? {}", a8.decimal(10), a8.cmp(&t8) > 0);
    println!("(0.9590)^12 = {} > T8? {}", a8b.decimal(10), a8b.cmp(&t8) > 0);
    let a16 = pow_q(&Q::from_frac(908, 1000), 16);
    let a16b = pow_q(&Q::from_frac(907, 1000), 16);
    println!("(0.908)^16 = {} > T16? {}", a16.decimal(10), a16.cmp(&t16) > 0);
    println!("(0.907)^16 = {} > T16? {}", a16b.decimal(10), a16b.cmp(&t16) > 0);

    // m w l claims: -ln(0.0409) and -ln(0.092)
    let ln_factor = ln_bounds(&Q::from_frac(10000, 9591), 30);
    println!("-ln(0.9591)=ln(10000/9591) in [{}, {}]", ln_factor.lo.decimal(8), ln_factor.hi.decimal(8));
    let ln_angle = ln_bounds(&Q::from_frac(10000, 409), 40);
    println!(
        "-ln(0.0409)=ln(10000/409) in [{}, {}]  <= 3.2? {}  <= 3.20? {}",
        ln_angle.lo.decimal(8),
        ln_angle.hi.decimal(8),
        ln_angle.hi.cmp(&Q::from_frac(32, 10)) <= 0,
        ln_angle.hi.cmp(&Q::from_frac(320, 100)) <= 0
    );
    let ln092 = ln_bounds(&Q::from_frac(1000, 92), 40);
    println!(
        "-ln(0.092)=ln(1000/92) in [{}, {}]  <= 2.4? {}",
        ln092.lo.decimal(8),
        ln092.hi.decimal(8),
        ln092.hi.cmp(&Q::from_frac(24, 10)) <= 0
    );
}

fn b2_scan() {
    // Floating-point search, not a proof. Slack = (1+eps) - site form.
    fn cosh(x: f64) -> f64 {
        let e = x.exp();
        0.5 * (e + 1.0 / e)
    }
    let mut global = f64::INFINITY;
    let mut where_s = String::new();
    let mut neg = 0i32;
    for h in 1..=64 {
        let big_h = (h + 1) as f64;
        // mu log spaced
        let mut mu = 1e-4_f64;
        while mu < 100.0 {
            let theta = (1.0 + mu * mu).acosh();
            let eps = 1.0 / (cosh(big_h * theta / 2.0) - 1.0);
            let mut c = vec![0.0; (h + 2) as usize];
            let half = (h + 1) / 2;
            for j in 0..=half {
                c[j as usize] = 1.0 - eps * (cosh(j as f64 * theta) - 1.0);
            }
            let h1 = (h + 1) as usize;
            for j in 0..=h1 {
                if j > half as usize {
                    c[j] = -c[h1 - j];
                }
            }
            let mut worst = f64::INFINITY;
            for j in 0..=h1 {
                let cj = c[j];
                let sx = 0.5 * (1.0 + cj * cj);
                let mut diff = 0.0;
                if j > 0 {
                    diff += cj * (cj - c[j - 1]) / 2.0;
                }
                if j < h1 {
                    diff += cj * (cj - c[j + 1]) / 2.0;
                }
                // j=0 outside edge is not in c[-1]; the formula above only counts the inside edge.
                // That matches the overlap-edge analysis (outside contribution is 0).
                let val = sx + diff / (mu * mu);
                let slack = 1.0 + eps - val;
                if slack < worst {
                    worst = slack;
                }
            }
            if worst < global {
                global = worst;
                where_s = format!("h={} mu={:.6} eps={:.6}", h, mu, eps);
            }
            if worst < -1e-9 {
                neg += 1;
                if neg <= 5 {
                    println!("B2 NEG h={} mu={} slack={}", h, mu, worst);
                }
            }
            mu *= 1.15;
        }
    }
    println!("b2 f64 scan (not a proof): min slack {} at {} ; negative hits {}", global, where_s, neg);
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let cmd = args.get(0).map(|s| s.as_str()).unwrap_or("all");
    if cmd == "all" || cmd == "gamma" {
        let pi = pi_bounds();
        check_calibration(&pi);
        check_samples(&pi);
    }
    if cmd == "all" || cmd == "shapes" {
        let pi = pi_bounds();
        check_shape_census(&pi);
    }
    if cmd == "all" || cmd == "sec6" {
        check_section6();
    }
    if cmd == "all" || cmd == "b2" {
        b2_scan();
    }
}
