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

fn selftest_arith() {
    let a = Q::from_frac(2, 4);
    let b = Q::from_frac(1, 2);
    assert!(a.cmp(&b) == 0, "reduce");
    let c = a.add(&b);
    assert!(c.cmp(&Q::from_i64(1)) == 0, "add");
    let d = Q::from_frac(-3, 6).mul(&Q::from_frac(4, -2));
    // (-1/2)*(-2) = 1
    assert!(d.cmp(&Q::from_i64(1)) == 0, "mul signs got {}", q_show(&d));
    // division oracle on small ints
    let mut seed = 1u64;
    for _ in 0..200 {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        let x = (seed % 50_000) as i64 - 25_000;
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        let y = (seed % 50_000) as i64 - 25_000;
        if y == 0 {
            continue;
        }
        let xb = Big::from_i64(x);
        let yb = Big::from_i64(y);
        let (q, r) = xb.div_mod(&yb);
        // x = q*y + r, |r| < |y|
        let rec = q.mul(&yb).add(&r);
        assert!(rec == xb, "div reconstruct {} / {}", x, y);
        assert!(r.cmp_abs(&yb) < 0, "rem");
    }
    // large
    let big = Big::from_u64(10).mul(&Big::from_u64(10)); // placeholder
    let mut p10 = Big::from_u64(1);
    for _ in 0..40 {
        p10 = p10.mul(&Big::from_u64(10));
    }
    let mut p20 = Big::from_u64(1);
    for _ in 0..20 {
        p20 = p20.mul(&Big::from_u64(10));
    }
    let (q, r) = p10.div_mod(&p20);
    assert!(r.is_zero());
    let mut expect = Big::from_u64(1);
    for _ in 0..20 {
        expect = expect.mul(&Big::from_u64(10));
    }
    assert!(q == expect, "10^40/10^20");
    let _ = big;
    // chebyshev T_3(x)=4x^3-3x
    let x = Q::from_frac(3, 5);
    let t = chebyshev(3, &x);
    // 4*(27/125) - 9/5 = 108/125 - 225/125 = -117/125
    assert!(t.cmp(&Q::from_frac(-117, 125)) == 0, "T3 {}", q_show(&t));
    println!("arith selftest ok");
}

fn chebyshev(n: usize, x: &Q) -> Q {
    if n == 0 {
        return Q::one();
    }
    if n == 1 {
        return x.clone();
    }
    let mut a = Q::one();
    let mut b = x.clone();
    for _ in 2..=n {
        // T_k = 2x T_{k-1} - T_{k-2}
        let t = Q::from_i64(2).mul(x).mul(&b).sub(&a);
        a = b;
        b = t;
    }
    b
}

fn chebyshev_table(max_n: usize, x: &Q) -> Vec<Q> {
    let mut v = Vec::with_capacity(max_n + 1);
    v.push(Q::one());
    if max_n == 0 {
        return v;
    }
    v.push(x.clone());
    for n in 2..=max_n {
        let t = Q::from_i64(2).mul(x).mul(&v[n - 1]).sub(&v[n - 2]);
        v.push(t);
    }
    v
}

struct CertSpec {
    name: &'static str,
    sides: [usize; 4],
    weights: &'static str,
    /// three atoms, each four cosines as (num, den)
    atoms: [[(i64, i64); 4]; 3],
    /// published threshold num/den, if any
    thresh: Option<(i64, i64)>,
    /// optional published (N, M_num, masses, kappa_num, loss_num) all over N
    published: Option<Published>,
}

struct Published {
    n: &'static str,
    m_num: &'static str,
    masses: [&'static str; 3],
    kappa: &'static str,
    loss: &'static str,
}

fn parse_big(s: &str) -> Big {
    let s = s.trim();
    let neg = s.starts_with('-');
    let s = if neg { &s[1..] } else { s };
    let mut acc = Big::zero();
    for ch in s.chars() {
        acc = acc.mul(&Big::from_u64(10));
        acc = acc.add(&Big::from_u64(ch.to_digit(10).unwrap() as u64));
    }
    acc.neg = neg && !acc.is_zero();
    acc
}

fn q_from_big_frac(n: Big, d: Big) -> Q {
    let mut q = Q { n, d };
    q.reduce();
    q
}

fn perms4() -> Vec<[usize; 4]> {
    let mut out = Vec::new();
    let mut a = [0, 1, 2, 3];
    fn rec(a: &mut [usize; 4], k: usize, out: &mut Vec<[usize; 4]>) {
        if k == 4 {
            out.push(*a);
            return;
        }
        for i in k..4 {
            a.swap(k, i);
            rec(a, k + 1, out);
            a.swap(k, i);
        }
    }
    rec(&mut a, 0, &mut out);
    out
}

fn weight_grid(sides: [usize; 4], spec: &str, cube: bool) -> (Vec<i64>, i64, i64) {
    let mut map: HashMap<String, i64> = HashMap::new();
    for tok in spec.split_whitespace() {
        if tok.is_empty() {
            continue;
        }
        let (k, v) = tok.split_once(':').unwrap();
        map.insert(k.to_string(), v.parse().unwrap());
    }
    let n0 = sides[0];
    let n1 = sides[1];
    let n2 = sides[2];
    let n3 = sides[3];
    let mut w = vec![0i64; n0 * n1 * n2 * n3];
    let mut idx = 0;
    let mut sumw = 0i64;
    let mut sumsq = 0i64;
    for z0 in 0..n0 {
        for z1 in 0..n1 {
            for z2 in 0..n2 {
                for z3 in 0..n3 {
                    let ds = [
                        z0.min(n0 - 1 - z0),
                        z1.min(n1 - 1 - z1),
                        z2.min(n2 - 1 - z2),
                        z3.min(n3 - 1 - z3),
                    ];
                    let key = if cube {
                        let mut t = ds;
                        t.sort();
                        format!("{}{}{}{}", t[0], t[1], t[2], t[3])
                    } else {
                        let mut a = [ds[0], ds[1]];
                        let mut b = [ds[2], ds[3]];
                        a.sort();
                        b.sort();
                        format!("{}{}{}{}", a[0], a[1], b[0], b[1])
                    };
                    let val = *map.get(&key).unwrap_or_else(|| panic!("missing key {}", key));
                    w[idx] = val;
                    sumw += val;
                    sumsq += val * val;
                    idx += 1;
                }
            }
        }
    }
    assert_eq!(idx, w.len());
    (w, sumw, sumsq)
}

fn index4(z: [usize; 4], sides: [usize; 4]) -> usize {
    ((z[0] * sides[1] + z[1]) * sides[2] + z[2]) * sides[3] + z[3]
}

/// Raw autocorrelation C_delta = sum_z w(z) w(z+delta), delta nonnegative sorted not required.
/// Stored for all deltas with components in -(s-1)..=(s-1) via a hashmap of i64 keys.
fn autocor(sides: [usize; 4], w: &[i64]) -> HashMap<[i32; 4], i64> {
    let mut map: HashMap<[i32; 4], i64> = HashMap::new();
    let ns: Vec<Vec<usize>> = sides.iter().map(|&n| (0..n).collect()).collect();
    // nested via index
    let total: usize = sides.iter().product();
    for ia in 0..total {
        let za = unindex(ia, sides);
        let wa = w[ia];
        if wa == 0 {
            continue;
        }
        for ib in 0..total {
            let zb = unindex(ib, sides);
            let wb = w[ib];
            if wb == 0 {
                continue;
            }
            let d = [
                zb[0] as i32 - za[0] as i32,
                zb[1] as i32 - za[1] as i32,
                zb[2] as i32 - za[2] as i32,
                zb[3] as i32 - za[3] as i32,
            ];
            *map.entry(d).or_insert(0) += wa * wb;
        }
    }
    let _ = ns;
    map
}

fn unindex(mut i: usize, sides: [usize; 4]) -> [usize; 4] {
    let mut z = [0; 4];
    for k in (0..4).rev() {
        z[k] = i % sides[k];
        i /= sides[k];
    }
    z
}

fn orbit_beta(delta_abs: [usize; 4], tables: &[Vec<Q>; 4], perms: &[[usize; 4]]) -> Q {
    // tables[coord][n] = T_n(c_coord)
    let mut acc = Q::zero();
    for p in perms {
        let mut prod = Q::one();
        for mu in 0..4 {
            let cidx = p[mu];
            let n = delta_abs[mu];
            prod = prod.mul(&tables[cidx][n]);
        }
        acc = acc.add(&prod);
    }
    acc.div(&Q::from_i64(24))
}

fn solve_system(a: &mut [Vec<Q>], b: &mut [Q]) -> Vec<Q> {
    let n = b.len();
    for col in 0..n {
        let mut piv = col;
        for r in col..n {
            if a[r][col].cmp(&a[piv][col].abs()) != 0 && !a[r][col].is_zero() {
                // choose nonzero; prefer later only if current is zero
            }
            if !a[r][col].is_zero() && a[piv][col].is_zero() {
                piv = r;
            }
        }
        if a[piv][col].is_zero() {
            // search any
            for r in col..n {
                if !a[r][col].is_zero() {
                    piv = r;
                    break;
                }
            }
        }
        if a[piv][col].is_zero() {
            panic!("singular system at col {}", col);
        }
        a.swap(col, piv);
        b.swap(col, piv);
        let inv = Q::one().div(&a[col][col]);
        for j in col..n {
            a[col][j] = a[col][j].mul(&inv);
        }
        b[col] = b[col].mul(&inv);
        for r in 0..n {
            if r == col {
                continue;
            }
            let f = a[r][col].clone();
            if f.is_zero() {
                continue;
            }
            for j in col..n {
                let t = f.mul(&a[col][j]);
                a[r][j] = a[r][j].sub(&t);
            }
            let t = f.mul(&b[col]);
            b[r] = b[r].sub(&t);
        }
    }
    b.to_vec()
}

fn run_cert(spec: &CertSpec) {
    println!("\n=== {} sides {:?} ===", spec.name, spec.sides);
    let cube = spec.sides.iter().all(|&s| s == spec.sides[0]);
    let (w, sumw, sumsq) = weight_grid(spec.sides, spec.weights, cube);
    let blocks: i64 = spec.sides.iter().map(|&s| s as i64).product();
    println!(
        "blocks {}  W {}  C0 {}  weight entries used",
        blocks, sumw, sumsq
    );
    // positivity of weights
    assert!(w.iter().all(|&x| x > 0), "nonpositive weight");
    let perms = perms4();
    let max_off = spec.sides.iter().copied().max().unwrap() - 1;
    // build chebyshev tables per atom per cosine component
    // C map
    println!("autocorrelation...");
    let cmap = if cube {
        // compute only through nonnegative representatives by direct sum, store all sign variants of sorted? 
        // For cubes the full double loop is |C|^2. side 16 is 65536^2 = 4e9 too slow.
        // Compute per sorted delta.
        autocor_sorted(spec.sides, &w)
    } else {
        autocor(spec.sides, &w)
    };
    println!("C entries {}", cmap.len());

    let c_of = |d: [usize; 4]| -> Q {
        if cube {
            let mut s = d;
            s.sort();
            let key = [
                s[3] as i32,
                s[2] as i32,
                s[1] as i32,
                s[0] as i32,
            ];
            // stored as descending? I'll store sorted ascending as i32
            let key = [s[0] as i32, s[1] as i32, s[2] as i32, s[3] as i32];
            Q::from_i64(*cmap.get(&key).unwrap_or(&0))
        } else {
            // average over coordinate permutations
            let mut acc: i128 = 0;
            for p in &perms {
                let dd = [
                    d[p[0]] as i32,
                    d[p[1]] as i32,
                    d[p[2]] as i32,
                    d[p[3]] as i32,
                ];
                // also the raw map has signed keys; our d is nonnegative, try all sign patterns? 
                // C is even, so nonnegative is enough if we stored signed and even.
                let v = cmap.get(&dd).copied().unwrap_or(0);
                acc += v as i128;
            }
            // acc / 24 as rational
            Q::from_frac(acc as i64, 24) // MAY overflow i64 for side? box is small, C ~ 900*1000^2 ~ 9e8, sum of 24 fits i64
        }
    };
    // Fix the i64 cast: for the box, values fit. Assert.
    let _ = c_of;

    // Rebuild c_of properly for the box using i128 without the frac cast bug if acc doesn't fit in the helper.
    // I'll recompute below inline.

    let c_val = |d: [usize; 4]| -> Q {
        if cube {
            let mut s = d;
            s.sort();
            let key = [s[0] as i32, s[1] as i32, s[2] as i32, s[3] as i32];
            Q::from_i64(*cmap.get(&key).unwrap_or(&0))
        } else {
            let mut acc = 0i128;
            for p in &perms {
                let dd = [
                    d[p[0]] as i32,
                    d[p[1]] as i32,
                    d[p[2]] as i32,
                    d[p[3]] as i32,
                ];
                acc += cmap.get(&dd).copied().unwrap_or(0) as i128;
            }
            // Q = acc/24
            q_i128(acc, 24)
        }
    };

    // symmetry spot-check for cubes: C stored only sorted; evenness is by construction.
    let types: [[usize; 4]; 4] = [
        [1, 0, 0, 0],
        [1, 1, 0, 0],
        [1, 1, 1, 0],
        [1, 1, 1, 1],
    ];
    let mut betas = vec![vec![Q::zero(); 4]; 3];
    let mut tables_ok = true;
    for (ai, atom) in spec.atoms.iter().enumerate() {
        let mut tables: [Vec<Q>; 4] = [
            vec![],
            vec![],
            vec![],
            vec![],
        ];
        for c in 0..4 {
            let x = Q::from_frac(atom[c].0, atom[c].1);
            // |x|<=1
            if x.abs().cmp(&Q::one()) > 0 {
                tables_ok = false;
            }
            tables[c] = chebyshev_table(max_off, &x);
            for t in &tables[c] {
                // T^2 <= 1
                if t.mul(t).cmp(&Q::one()) > 0 {
                    println!("CHEBYSHEV EXCEEDS 1 atom {} value {}", ai, q_show(t));
                    tables_ok = false;
                }
            }
        }
        for s in 0..4 {
            betas[ai][s] = orbit_beta(types[s], &tables, &perms);
        }
        // stash tables in a side channel by recomputing later for far offsets
        let _ = tables;
    }
    println!("chebyshev |T|<=1: {}", tables_ok);

    let mut mat = vec![vec![Q::zero(); 4]; 4];
    let mut rhs = vec![Q::one(); 4];
    for s in 0..4 {
        mat[s][0] = c_val(types[s]);
        for ai in 0..3 {
            mat[s][ai + 1] = betas[ai][s].clone();
        }
        println!(
            "near type {:?} C={} betas {} {} {}",
            types[s],
            q_show(&mat[s][0]),
            q_show(&betas[0][s]),
            q_show(&betas[1][s]),
            q_show(&betas[2][s])
        );
    }
    let sol = solve_system(&mut mat, &mut rhs);
    let mcoef = &sol[0];
    let masses = [&sol[1], &sol[2], &sol[3]];
    println!("M = {}", q_show(mcoef));
    println!(
        "masses {}  {}  {}",
        q_show(masses[0]),
        q_show(masses[1]),
        q_show(masses[2])
    );
    let positive = !mcoef.is_neg()
        && !mcoef.is_zero()
        && masses.iter().all(|m| !m.is_neg() && !m.is_zero());
    println!("M>0 and masses>0: {}", positive);
    let b0 = masses[0].add(masses[1]).add(masses[2]);
    println!("b0 = {} <= 1? {}", q_show(&b0), b0.cmp(&Q::one()) <= 0);

    // verify near equations exactly with a fresh multiply
    let mut near_ok = true;
    for s in 0..4 {
        let mut v = mcoef.mul(&c_val(types[s]));
        for ai in 0..3 {
            v = v.add(&masses[ai].mul(&betas[ai][s]));
        }
        let err = v.sub(&Q::one());
        if !err.is_zero() {
            near_ok = false;
            println!("NEAR FAIL type {:?} residual {}", types[s], q_show(&err));
        }
    }
    println!("near equations exact: {}", near_ok);

    // far offsets
    println!("far scan...");
    // recompute chebyshev tables once
    let mut all_tables: Vec<[Vec<Q>; 4]> = Vec::new();
    for atom in &spec.atoms {
        let mut tables: [Vec<Q>; 4] = [vec![], vec![], vec![], vec![]];
        for c in 0..4 {
            let x = Q::from_frac(atom[c].0, atom[c].1);
            tables[c] = chebyshev_table(max_off, &x);
        }
        all_tables.push(tables);
    }
    let mut min_coeff = Q::from_i64(1000);
    let mut min_at = [0usize; 4];
    let mut neg_count = 0usize;
    let mut zero_count = 0usize;
    let mut checked = 0usize;
    // all sorted nonnegative tuples
    for a in 0..=max_off {
        for b in 0..=a.min(max_off) {
            // we'll generate nondecreasing by nested bounds differently
        }
    }
    fn rec_delta(
        pos: usize,
        prev: usize,
        max_off: usize,
        cur: &mut [usize; 4],
        visit: &mut dyn FnMut([usize; 4]),
    ) {
        if pos == 4 {
            visit(*cur);
            return;
        }
        for v in prev..=max_off {
            cur[pos] = v;
            rec_delta(pos + 1, v, max_off, cur, visit);
        }
    }
    let mut cur = [0usize; 4];
    rec_delta(0, 0, max_off, &mut cur, &mut |d| {
        let far = d[3] >= 2; // sorted ascending, so max is d[3]
        if d == [0, 0, 0, 0] || !far {
            return;
        }
        // in range of some coordinate of the raw patch: for cubes |d_i|<=side-1 already.
        // skip deltas that are identically out of every orientation: if every coord > max side-1, impossible since max_off = max side - 1.
        checked += 1;
        let mut c = c_val(d);
        let mut bdel = Q::zero();
        for ai in 0..3 {
            let beta = orbit_beta(d, &all_tables[ai], &perms);
            bdel = bdel.add(&masses[ai].mul(&beta));
        }
        let coeff = Q::one().sub(&mcoef.mul(&c)).sub(&bdel);
        if coeff.is_neg() {
            neg_count += 1;
            if neg_count <= 5 {
                println!(
                    "NEG far {:?} coeff {}",
                    d,
                    coeff.decimal(12)
                );
            }
        } else if coeff.is_zero() {
            zero_count += 1;
        }
        if coeff.cmp(&min_coeff) < 0 {
            min_coeff = coeff.clone();
            min_at = d;
        }
        let _ = c;
    });
    println!(
        "far offsets checked {}  negative {}  zero {}",
        checked, neg_count, zero_count
    );
    println!(
        "min far coeff at {:?} = {}",
        min_at,
        min_coeff.decimal(20)
    );

    let wq = Q::from_i64(sumw);
    let kappa = mcoef.mul(&wq).mul(&wq).div(&Q::from_i64(blocks));
    let loss = mcoef.mul(&Q::from_i64(sumsq)).add(&b0).sub(&Q::one());
    let g0 = loss.div(&kappa);
    println!("kappa {}", kappa.decimal(12));
    println!("loss  {}", loss.decimal(12));
    println!("g0    {}", g0.decimal(12));
    println!("kappa exact {}", q_show(&kappa));
    println!("loss exact {}", q_show(&loss));
    println!("g0 exact {}", q_show(&g0));
    if let Some((tn, td)) = spec.thresh {
        let t = Q::from_frac(tn, td);
        println!(
            "matches published threshold {}: {}",
            q_show(&t),
            g0.cmp(&t) == 0
        );
    }
    if let Some(p) = spec.published.as_ref() {
        let n = parse_big(p.n);
        let m_pub = q_from_big_frac(parse_big(p.m_num), n.clone());
        println!("published M match: {}", mcoef.cmp(&m_pub) == 0);
        for i in 0..3 {
            let mp = q_from_big_frac(parse_big(p.masses[i]), n.clone());
            println!("published mass {} match: {}", i, masses[i].cmp(&mp) == 0);
        }
        let kp = q_from_big_frac(parse_big(p.kappa), n.clone());
        let lp = q_from_big_frac(parse_big(p.loss), n);
        println!("published kappa match: {}", kappa.cmp(&kp) == 0);
        println!("published loss match: {}", loss.cmp(&lp) == 0);
    }
    let rate = kappa.sub(&loss);
    println!("rate at g=1 {}", rate.decimal(8));
    let _ = index4;
}

fn q_i128(n: i128, d: i128) -> Q {
    assert!(d != 0);
    // split into i64 if it fits, else via decimal string
    if n >= i64::MIN as i128 && n <= i64::MAX as i128 && d.abs() <= i64::MAX as i128 {
        Q::from_frac(n as i64, d as i64)
    } else {
        q_from_big_frac(big_from_i128(n), big_from_i128(d.abs()))
    }
}

fn big_from_i128(mut x: i128) -> Big {
    let neg = x < 0;
    if neg {
        x = -x;
    }
    let mut d = Vec::new();
    let base = BASE as i128;
    while x > 0 {
        d.push((x % base) as u32);
        x /= base;
    }
    Big { neg, d }
}

fn autocor_sorted(sides: [usize; 4], w: &[i64]) -> HashMap<[i32; 4], i64> {
    let n = sides[0];
    assert!(sides.iter().all(|&s| s == n));
    let max_off = n - 1;
    let mut map = HashMap::new();
    // precompute flat weights
    let mut cur = [0usize; 4];
    fn rec(
        pos: usize,
        prev: usize,
        max_off: usize,
        cur: &mut [usize; 4],
        visit: &mut dyn FnMut([usize; 4]),
    ) {
        if pos == 4 {
            visit(*cur);
            return;
        }
        for v in prev..=max_off {
            cur[pos] = v;
            rec(pos + 1, v, max_off, cur, visit);
        }
    }
    rec(0, 0, max_off, &mut cur, &mut |d| {
        // sum over z where z+d in range. d sorted ascending.
        // Because of full symmetry, C of sorted d equals C of that offset.
        let mut acc: i128 = 0;
        for z0 in 0..(n - d[0]) {
            for z1 in 0..(n - d[1]) {
                for z2 in 0..(n - d[2]) {
                    let base = ((z0 * n + z1) * n + z2) * n;
                    let base2 = (((z0 + d[0]) * n + (z1 + d[1])) * n + (z2 + d[2])) * n;
                    for z3 in 0..(n - d[3]) {
                        acc += w[base + z3] as i128 * w[base2 + z3 + d[3]] as i128;
                    }
                }
            }
        }
        let key = [d[0] as i32, d[1] as i32, d[2] as i32, d[3] as i32];
        if acc > i64::MAX as i128 {
            panic!("C overflow");
        }
        map.insert(key, acc as i64);
    });
    map
}

fn certificates() -> Vec<CertSpec> {
    vec![
        CertSpec {
            name: "cube 6",
            sides: [6, 6, 6, 6],
            weights: "0000:226 0001:238 0002:241 0011:287 0012:302 0022:324 0111:403 0112:429 \
                       0122:472 0222:530 1111:627 1112:670 1122:752 1222:859 2222:1000",
            atoms: [
                [(-1, 1), (-1, 1), (1, 2), (1, 2)],
                [(-1, 1), (-1, 1), (3, 5), (3, 5)],
                [(-4, 9), (-4, 9), (-4, 9), (-4, 9)],
            ],
            thresh: Some((37388479795, 43172762984)),
            published: Some(Published {
                n: "991967816189",
                m_num: "4329",
                masses: ["400251153328", "143333475675", "110223015408"],
                kappa: "1122491837584",
                loss: "972100474670",
            }),
        },
        CertSpec {
            name: "cube 7",
            sides: [7, 7, 7, 7],
            weights: "0000:185 0001:191 0002:200 0003:202 0011:231 0012:246 0013:250 0022:269 0023:272 0033:279 \
                      0111:322 0112:347 0113:355 0122:387 0123:395 0133:408 0222:442 0223:452 0233:467 0333:485 \
                      1111:494 1112:537 1113:558 1122:608 1123:629 1133:656 1222:707 1223:730 1233:761 1333:798 \
                      2222:840 2223:867 2233:904 2333:948 3333:1000",
            atoms: [
                [(-1, 1), (-1, 1), (1, 2), (1, 2)],
                [(-1, 1), (-1, 1), (3, 5), (3, 5)],
                [(-3, 7), (-3, 7), (-3, 7), (-3, 7)],
            ],
            thresh: Some((39917366858579, 55481353566432)),
            published: None,
        },
        CertSpec {
            name: "cube 8",
            sides: [8, 8, 8, 8],
            weights: "0000:156 0001:162 0002:170 0003:173 0011:197 0012:212 0013:217 0022:232 0023:239 0033:247 \
                      0111:276 0112:301 0113:311 0122:338 0123:351 0133:368 0222:390 0223:407 0233:429 0333:454 \
                      1111:426 1112:470 1113:492 1122:538 1123:565 1133:597 1222:633 1223:668 1233:710 1333:758 \
                      2222:759 2223:807 2233:863 2333:927 3333:1000",
            atoms: [
                [(-1, 1), (-1, 1), (1, 2), (1, 2)],
                [(-1, 1), (-1, 1), (3, 5), (3, 5)],
                [(-3, 7), (-3, 7), (-3, 7), (-3, 7)],
            ],
            thresh: Some((255567258048, 422323349053)),
            published: None,
        },
        CertSpec {
            name: "box 6655",
            sides: [6, 6, 5, 5],
            weights: "0000:266 0001:271 0002:281 0011:325 0012:339 0022:363 0100:273 0101:325 0102:342 0111:450 \
                      0112:469 0122:507 0200:284 0201:344 0202:367 0211:479 0212:513 0222:563 1100:327 1101:451 \
                      1102:473 1111:684 1112:710 1122:777 1200:347 1201:480 1202:518 1211:733 1212:791 1222:874 \
                      2200:374 2201:527 2202:577 2211:815 2212:894 2222:1000",
            atoms: [
                [(-1, 1), (-1, 1), (1, 2), (1, 2)],
                [(-1, 1), (-1, 1), (5, 7), (5, 7)],
                [(-3, 7), (-3, 7), (-3, 7), (-3, 7)],
            ],
            thresh: Some((812174009425, 841238520256)),
            published: None,
        },
    ]
}

fn cube16() -> CertSpec {
    CertSpec {
        name: "cube 16",
        sides: [16, 16, 16, 16],
        weights: include_str!("certificate-data.txt"), // placeholder, replaced below
        atoms: [
            [(-1, 1), (-1, 1), (1, 2), (1, 2)],
            [(-1, 1), (-1, 1), (3, 5), (3, 5)],
            [(-3, 7), (-3, 7), (-3, 7), (-3, 7)],
        ],
        thresh: Some((434927078912, 2043524571361)),
        published: None,
    }
}

fn main() {
    let args: Vec<String> = env::args().skip(1).collect();
    let cmd = args.get(0).map(|s| s.as_str()).unwrap_or("side6");
    selftest_arith();
    match cmd {
        "side6" => run_cert(&certificates()[0]),
        "side7" => run_cert(&certificates()[1]),
        "side8" => run_cert(&certificates()[2]),
        "box" => run_cert(&certificates()[3]),
        "side16" => {
            // weights are embedded by reading the data file's cube 16 string — passed via the function below
            run_cert(&load_cube16());
        }
        _ => {
            println!("usage: side6|side7|side8|box|side16");
        }
    }
}

fn load_cube16() -> CertSpec {
    // The weight string is compiled in from the certificate text by extracting between the cube 16 quotes.
    // To keep this file self-contained we parse certificate-data.txt at runtime.
    let text = std::fs::read_to_string("certificate-data.txt").expect("certificate-data");
    let marker = "name: \"cube 16\"";
    let i = text.find(marker).expect("cube 16");
    let rest = &text[i..];
    let q1 = rest.find("parse_weights(").unwrap();
    let rest = &rest[q1..];
    let start = rest.find('"').unwrap();
    // weights may be multiple quoted strings concatenated. Collect until the closing of atoms.
    let mut weights = String::new();
    let bytes = rest[start..].as_bytes();
    let mut i = 0;
    while i < bytes.len() {
        if bytes[i] == b'"' {
            i += 1;
            while i < bytes.len() && bytes[i] != b'"' {
                let ch = bytes[i] as char;
                if ch != '\\' && ch != '\n' && ch != '\r' {
                    weights.push(ch);
                }
                i += 1;
            }
            i += 1; // closing quote
        } else if bytes[i] == b')' {
            break;
        } else {
            i += 1;
        }
    }
    // leak to 'static via Box — actually CertSpec wants &'static str. Change approach: run inline.
    // We'll store in a leaked box.
    let leaked: &'static str = Box::leak(weights.into_boxed_str());
    CertSpec {
        name: "cube 16",
        sides: [16, 16, 16, 16],
        weights: leaked,
        atoms: [
            [(-1, 1), (-1, 1), (1, 2), (1, 2)],
            [(-1, 1), (-1, 1), (3, 5), (3, 5)],
            [(-3, 7), (-3, 7), (-3, 7), (-3, 7)],
        ],
        thresh: Some((434927078912, 2043524571361)),
        published: None,
    }
}

#[allow(dead_code)]
fn _keep() {
    let _ = cube16();
}
