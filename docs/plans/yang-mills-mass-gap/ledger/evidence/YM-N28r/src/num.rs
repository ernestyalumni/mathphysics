//! Exact arithmetic (signed big integers, unnormalized rationals, rational intervals), SHA-256 and a tiny JSON reader.
//! Standard library only.
use std::cmp::Ordering;

// ---------------------------------------------------------------------------------------------------------------
// Big integers

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Big {
    pub neg: bool,
    pub mag: Vec<u32>, // little endian, no trailing zero words; zero is the empty vector with neg == false
}

fn trim(v: &mut Vec<u32>) {
    while let Some(&0) = v.last() {
        v.pop();
    }
}

fn cmp_mag(a: &[u32], b: &[u32]) -> Ordering {
    if a.len() != b.len() {
        return a.len().cmp(&b.len());
    }
    for i in (0..a.len()).rev() {
        if a[i] != b[i] {
            return a[i].cmp(&b[i]);
        }
    }
    Ordering::Equal
}

fn add_mag(a: &[u32], b: &[u32]) -> Vec<u32> {
    let (long, short) = if a.len() >= b.len() { (a, b) } else { (b, a) };
    let mut r = Vec::with_capacity(long.len() + 1);
    let mut carry = 0u64;
    for i in 0..long.len() {
        let s = long[i] as u64 + if i < short.len() { short[i] as u64 } else { 0 } + carry;
        r.push(s as u32);
        carry = s >> 32;
    }
    if carry > 0 {
        r.push(carry as u32);
    }
    r
}

/// a - b with a >= b in magnitude.
fn sub_mag(a: &[u32], b: &[u32]) -> Vec<u32> {
    let mut r = Vec::with_capacity(a.len());
    let mut borrow = 0i64;
    for i in 0..a.len() {
        let mut d = a[i] as i64 - borrow - if i < b.len() { b[i] as i64 } else { 0 };
        if d < 0 {
            d += 1i64 << 32;
            borrow = 1;
        } else {
            borrow = 0;
        }
        r.push(d as u32);
    }
    assert!(borrow == 0, "sub_mag underflow");
    trim(&mut r);
    r
}

fn mul_mag(a: &[u32], b: &[u32]) -> Vec<u32> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut r = vec![0u32; a.len() + b.len()];
    for i in 0..a.len() {
        let ai = a[i] as u64;
        if ai == 0 {
            continue;
        }
        let mut carry = 0u64;
        for j in 0..b.len() {
            let cur = r[i + j] as u64 + ai * (b[j] as u64) + carry;
            r[i + j] = cur as u32;
            carry = cur >> 32;
        }
        let mut k = i + b.len();
        while carry > 0 {
            let cur = r[k] as u64 + carry;
            r[k] = cur as u32;
            carry = cur >> 32;
            k += 1;
        }
    }
    trim(&mut r);
    r
}

impl Big {
    pub fn zero() -> Big {
        Big { neg: false, mag: Vec::new() }
    }
    pub fn from_i128(v: i128) -> Big {
        let neg = v < 0;
        let mut u = v.unsigned_abs();
        let mut mag = Vec::new();
        while u > 0 {
            mag.push(u as u32);
            u >>= 32;
        }
        Big { neg: neg && !mag.is_empty(), mag }
    }
    pub fn from_u64(v: u64) -> Big {
        Big::from_i128(v as i128)
    }
    pub fn is_zero(&self) -> bool {
        self.mag.is_empty()
    }
    pub fn sign(&self) -> i32 {
        if self.mag.is_empty() {
            0
        } else if self.neg {
            -1
        } else {
            1
        }
    }
    pub fn neg(&self) -> Big {
        if self.is_zero() {
            self.clone()
        } else {
            Big { neg: !self.neg, mag: self.mag.clone() }
        }
    }
    pub fn abs(&self) -> Big {
        Big { neg: false, mag: self.mag.clone() }
    }
    pub fn add(&self, o: &Big) -> Big {
        if self.neg == o.neg {
            let mag = add_mag(&self.mag, &o.mag);
            return Big { neg: self.neg && !mag.is_empty(), mag };
        }
        match cmp_mag(&self.mag, &o.mag) {
            Ordering::Equal => Big::zero(),
            Ordering::Greater => Big { neg: self.neg, mag: sub_mag(&self.mag, &o.mag) },
            Ordering::Less => Big { neg: o.neg, mag: sub_mag(&o.mag, &self.mag) },
        }
    }
    pub fn sub(&self, o: &Big) -> Big {
        self.add(&o.neg())
    }
    pub fn mul(&self, o: &Big) -> Big {
        let mag = mul_mag(&self.mag, &o.mag);
        Big { neg: (self.neg != o.neg) && !mag.is_empty(), mag }
    }
    pub fn mul_i128(&self, k: i128) -> Big {
        self.mul(&Big::from_i128(k))
    }
    pub fn cmp(&self, o: &Big) -> Ordering {
        match (self.sign(), o.sign()) {
            (a, b) if a != b => a.cmp(&b),
            (0, _) => Ordering::Equal,
            (1, _) => cmp_mag(&self.mag, &o.mag),
            _ => cmp_mag(&o.mag, &self.mag),
        }
    }
    pub fn pow(&self, mut e: u32) -> Big {
        let mut base = self.clone();
        let mut r = Big::from_i128(1);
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
    pub fn bit_len(&self) -> usize {
        match self.mag.last() {
            None => 0,
            Some(&top) => (self.mag.len() - 1) * 32 + (32 - top.leading_zeros() as usize),
        }
    }
    /// Magnitude divided by a small number; returns (quotient magnitude as Big with sign of self, remainder).
    pub fn divmod_small(&self, k: u32) -> (Big, u32) {
        let mut q = vec![0u32; self.mag.len()];
        let mut rem = 0u64;
        for i in (0..self.mag.len()).rev() {
            let cur = (rem << 32) | self.mag[i] as u64;
            q[i] = (cur / k as u64) as u32;
            rem = cur % k as u64;
        }
        trim(&mut q);
        (Big { neg: self.neg && !q.is_empty(), mag: q }, rem as u32)
    }
    pub fn to_dec(&self) -> String {
        if self.is_zero() {
            return "0".to_string();
        }
        let mut parts: Vec<u32> = Vec::new();
        let mut cur = self.abs();
        while !cur.is_zero() {
            let (q, r) = cur.divmod_small(1_000_000_000);
            parts.push(r);
            cur = q;
        }
        let mut s = String::new();
        if self.neg {
            s.push('-');
        }
        s.push_str(&format!("{}", parts[parts.len() - 1]));
        for p in parts.iter().rev().skip(1) {
            s.push_str(&format!("{:09}", p));
        }
        s
    }
    /// Top 64 bits of the magnitude as (mantissa, shift): magnitude ~ mantissa * 2^shift.
    fn top64(&self) -> (u64, i64) {
        let bl = self.bit_len();
        if bl <= 64 {
            let mut v = 0u64;
            for i in (0..self.mag.len()).rev() {
                v = (v << 32) | self.mag[i] as u64;
            }
            return (v, 0);
        }
        let shift = bl - 64;
        let ws = shift / 32;
        let bs = shift % 32;
        let mut v: u128 = 0;
        for i in (ws..self.mag.len().min(ws + 4)).rev() {
            v = (v << 32) | self.mag[i] as u128;
        }
        let v = (v >> bs) as u64;
        (v, shift as i64)
    }
    pub fn to_f64_ratio(&self, d: &Big) -> f64 {
        if self.is_zero() {
            return 0.0;
        }
        let (mn, sn) = self.top64();
        let (md, sd) = d.top64();
        let m = mn as f64 / md as f64;
        let e = sn - sd;
        let sgn = if self.neg != d.neg { -1.0 } else { 1.0 };
        let e = e.clamp(-2000, 2000);
        sgn * m * 2f64.powi(e as i32)
    }
}

// ---------------------------------------------------------------------------------------------------------------
// Rationals, not normalized

#[derive(Clone, Debug)]
pub struct Q {
    pub n: Big,
    pub d: Big, // always positive
}

impl Q {
    pub fn new(n: Big, d: Big) -> Q {
        assert!(d.sign() > 0, "nonpositive denominator");
        Q { n, d }
    }
    pub fn int(v: i128) -> Q {
        Q { n: Big::from_i128(v), d: Big::from_i128(1) }
    }
    pub fn frac(n: i128, d: i128) -> Q {
        assert!(d > 0);
        Q { n: Big::from_i128(n), d: Big::from_i128(d) }
    }
    pub fn zero() -> Q {
        Q::int(0)
    }
    pub fn add(&self, o: &Q) -> Q {
        if self.d == o.d {
            Q { n: self.n.add(&o.n), d: self.d.clone() }
        } else {
            Q { n: self.n.mul(&o.d).add(&o.n.mul(&self.d)), d: self.d.mul(&o.d) }
        }
    }
    pub fn neg(&self) -> Q {
        Q { n: self.n.neg(), d: self.d.clone() }
    }
    pub fn sub(&self, o: &Q) -> Q {
        self.add(&o.neg())
    }
    pub fn mul(&self, o: &Q) -> Q {
        Q { n: self.n.mul(&o.n), d: self.d.mul(&o.d) }
    }
    pub fn cmp(&self, o: &Q) -> Ordering {
        if self.d == o.d {
            self.n.cmp(&o.n)
        } else {
            self.n.mul(&o.d).cmp(&o.n.mul(&self.d))
        }
    }
    pub fn sign(&self) -> i32 {
        self.n.sign()
    }
    pub fn pow(&self, e: u32) -> Q {
        Q { n: self.n.pow(e), d: self.d.pow(e) }
    }
    pub fn to_f64(&self) -> f64 {
        self.n.to_f64_ratio(&self.d)
    }
    pub fn lt(&self, o: &Q) -> bool {
        self.cmp(o) == Ordering::Less
    }
    pub fn le(&self, o: &Q) -> bool {
        self.cmp(o) != Ordering::Greater
    }
    pub fn gt(&self, o: &Q) -> bool {
        self.cmp(o) == Ordering::Greater
    }
    pub fn ge(&self, o: &Q) -> bool {
        self.cmp(o) != Ordering::Less
    }
    pub fn eq(&self, o: &Q) -> bool {
        self.cmp(o) == Ordering::Equal
    }
}

#[derive(Clone, Debug)]
pub struct Iv {
    pub lo: Q,
    pub hi: Q,
}

impl Iv {
    pub fn point(q: Q) -> Iv {
        Iv { lo: q.clone(), hi: q }
    }
    pub fn zero() -> Iv {
        Iv::point(Q::zero())
    }
    pub fn add(&self, o: &Iv) -> Iv {
        Iv { lo: self.lo.add(&o.lo), hi: self.hi.add(&o.hi) }
    }
    pub fn sub(&self, o: &Iv) -> Iv {
        Iv { lo: self.lo.sub(&o.hi), hi: self.hi.sub(&o.lo) }
    }
    pub fn scale(&self, c: &Q) -> Iv {
        if c.sign() >= 0 {
            Iv { lo: self.lo.mul(c), hi: self.hi.mul(c) }
        } else {
            Iv { lo: self.hi.mul(c), hi: self.lo.mul(c) }
        }
    }
    pub fn mul(&self, o: &Iv) -> Iv {
        let c = [self.lo.mul(&o.lo), self.lo.mul(&o.hi), self.hi.mul(&o.lo), self.hi.mul(&o.hi)];
        let mut lo = c[0].clone();
        let mut hi = c[0].clone();
        for x in c.iter().skip(1) {
            if x.lt(&lo) {
                lo = x.clone();
            }
            if x.gt(&hi) {
                hi = x.clone();
            }
        }
        Iv { lo, hi }
    }
    /// Exact range of x^2 for x in the interval (minimum zero when the interval contains zero).
    pub fn square(&self) -> Iv {
        let l2 = self.lo.mul(&self.lo);
        let h2 = self.hi.mul(&self.hi);
        if self.lo.sign() >= 0 {
            Iv { lo: l2, hi: h2 }
        } else if self.hi.sign() <= 0 {
            Iv { lo: h2, hi: l2 }
        } else {
            Iv { lo: Q::zero(), hi: if l2.gt(&h2) { l2 } else { h2 } }
        }
    }
}

// ---------------------------------------------------------------------------------------------------------------
// SHA-256

pub struct Sha256 {
    h: [u32; 8],
    buf: Vec<u8>,
    len: u64,
}

const K256: [u32; 64] = [
    0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4, 0xab1c5ed5, 0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3,
    0x72be5d74, 0x80deb1fe, 0x9bdc06a7, 0xc19bf174, 0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc, 0x2de92c6f, 0x4a7484aa, 0x5cb0a9dc, 0x76f988da,
    0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7, 0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967, 0x27b70a85, 0x2e1b2138, 0x4d2c6dfc, 0x53380d13,
    0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85, 0xa2bfe8a1, 0xa81a664b, 0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070,
    0x19a4c116, 0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3, 0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208,
    0x90befffa, 0xa4506ceb, 0xbef9a3f7, 0xc67178f2,
];

impl Sha256 {
    pub fn new() -> Sha256 {
        Sha256 {
            h: [0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a, 0x510e527f, 0x9b05688c, 0x1f83d9ab, 0x5be0cd19],
            buf: Vec::new(),
            len: 0,
        }
    }
    fn block(&mut self, b: &[u8]) {
        let mut w = [0u32; 64];
        for i in 0..16 {
            w[i] = u32::from_be_bytes([b[4 * i], b[4 * i + 1], b[4 * i + 2], b[4 * i + 3]]);
        }
        for i in 16..64 {
            let s0 = w[i - 15].rotate_right(7) ^ w[i - 15].rotate_right(18) ^ (w[i - 15] >> 3);
            let s1 = w[i - 2].rotate_right(17) ^ w[i - 2].rotate_right(19) ^ (w[i - 2] >> 10);
            w[i] = w[i - 16].wrapping_add(s0).wrapping_add(w[i - 7]).wrapping_add(s1);
        }
        let mut v = self.h;
        for i in 0..64 {
            let s1 = v[4].rotate_right(6) ^ v[4].rotate_right(11) ^ v[4].rotate_right(25);
            let ch = (v[4] & v[5]) ^ (!v[4] & v[6]);
            let t1 = v[7].wrapping_add(s1).wrapping_add(ch).wrapping_add(K256[i]).wrapping_add(w[i]);
            let s0 = v[0].rotate_right(2) ^ v[0].rotate_right(13) ^ v[0].rotate_right(22);
            let mj = (v[0] & v[1]) ^ (v[0] & v[2]) ^ (v[1] & v[2]);
            let t2 = s0.wrapping_add(mj);
            v[7] = v[6];
            v[6] = v[5];
            v[5] = v[4];
            v[4] = v[3].wrapping_add(t1);
            v[3] = v[2];
            v[2] = v[1];
            v[1] = v[0];
            v[0] = t1.wrapping_add(t2);
        }
        for i in 0..8 {
            self.h[i] = self.h[i].wrapping_add(v[i]);
        }
    }
    pub fn update(&mut self, data: &[u8]) {
        self.len += data.len() as u64;
        self.buf.extend_from_slice(data);
        let full = self.buf.len() / 64 * 64;
        if full > 0 {
            let chunk: Vec<u8> = self.buf[..full].to_vec();
            for c in chunk.chunks(64) {
                self.block(c);
            }
            self.buf.drain(..full);
        }
    }
    pub fn finish_hex(mut self) -> String {
        let bit_len = self.len * 8;
        let mut pad = vec![0x80u8];
        while (self.buf.len() + pad.len()) % 64 != 56 {
            pad.push(0);
        }
        pad.extend_from_slice(&bit_len.to_be_bytes());
        let tail: Vec<u8> = self.buf.iter().cloned().chain(pad.into_iter()).collect();
        for c in tail.chunks(64) {
            self.block(c);
        }
        self.h.iter().map(|x| format!("{:08x}", x)).collect::<String>()
    }
}

pub fn sha256_hex(data: &[u8]) -> String {
    let mut s = Sha256::new();
    s.update(data);
    s.finish_hex()
}

// ---------------------------------------------------------------------------------------------------------------
// Minimal JSON reader (objects, arrays, strings without escapes beyond \" and \\, numbers)

#[derive(Debug, Clone)]
pub enum J {
    Str(String),
    Num(f64),
    Arr(Vec<J>),
    Obj(Vec<(String, J)>),
}

impl J {
    pub fn get(&self, k: &str) -> Option<&J> {
        match self {
            J::Obj(v) => v.iter().find(|(a, _)| a == k).map(|(_, b)| b),
            _ => None,
        }
    }
    pub fn str(&self) -> Option<&str> {
        match self {
            J::Str(s) => Some(s),
            _ => None,
        }
    }
    pub fn num(&self) -> Option<f64> {
        match self {
            J::Num(x) => Some(*x),
            _ => None,
        }
    }
}

pub fn parse_json(s: &str) -> Result<J, String> {
    let b: Vec<char> = s.chars().collect();
    let mut i = 0;
    let v = pj(&b, &mut i)?;
    Ok(v)
}

fn skip_ws(b: &[char], i: &mut usize) {
    while *i < b.len() && b[*i].is_whitespace() {
        *i += 1;
    }
}

fn pj(b: &[char], i: &mut usize) -> Result<J, String> {
    skip_ws(b, i);
    if *i >= b.len() {
        return Err("unexpected end".into());
    }
    match b[*i] {
        '{' => {
            *i += 1;
            let mut v = Vec::new();
            loop {
                skip_ws(b, i);
                if b[*i] == '}' {
                    *i += 1;
                    break;
                }
                let k = match pj(b, i)? {
                    J::Str(s) => s,
                    _ => return Err("key not string".into()),
                };
                skip_ws(b, i);
                if b[*i] != ':' {
                    return Err("expected :".into());
                }
                *i += 1;
                let val = pj(b, i)?;
                v.push((k, val));
                skip_ws(b, i);
                if b[*i] == ',' {
                    *i += 1;
                }
            }
            Ok(J::Obj(v))
        }
        '[' => {
            *i += 1;
            let mut v = Vec::new();
            loop {
                skip_ws(b, i);
                if b[*i] == ']' {
                    *i += 1;
                    break;
                }
                v.push(pj(b, i)?);
                skip_ws(b, i);
                if b[*i] == ',' {
                    *i += 1;
                }
            }
            Ok(J::Arr(v))
        }
        '"' => {
            *i += 1;
            let mut s = String::new();
            while b[*i] != '"' {
                if b[*i] == '\\' {
                    *i += 1;
                }
                s.push(b[*i]);
                *i += 1;
            }
            *i += 1;
            Ok(J::Str(s))
        }
        _ => {
            let st = *i;
            while *i < b.len() && (b[*i].is_ascii_digit() || "+-.eE".contains(b[*i])) {
                *i += 1;
            }
            let t: String = b[st..*i].iter().collect();
            t.parse::<f64>().map(J::Num).map_err(|_| format!("bad number {t}"))
        }
    }
}
