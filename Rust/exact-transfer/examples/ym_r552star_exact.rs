//! YM-R552star, exact part: rational verification of the covered-family obstruction and of the
//! full-cube certificates. No floating-point number enters any verdict.
//!
//! Registration: docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R552star/{registration,addendum-1}.md
//! Standard library only. One core.
//!
//! Modes
//!   --selftest        integer arithmetic checks
//!   --e1              gamma_I of the axis adversary for the finite list of box shapes
//!   --e2              dual certificates (weights and atoms are written in this file)
//!   --identity      cross-check of the certificates on test vectors by direct sums (double precision, no verdict)
//!   --e3              the polynomial inequality for boxes with smallest side 2
//!   --e4              gamma of the axis adversary for every subset of {0,1}^4
//!   --e5, --f5       split angles of pinned Maxwell and Proca fields against the bound of addendum 4 (exact, float)

use std::cmp::Ordering;
use std::collections::{BTreeMap, HashMap};

// ---------------------------------------------------------------------------------------------
// Integers: sign and magnitude, 32-bit limbs, little endian
// ---------------------------------------------------------------------------------------------

#[derive(Clone, Debug, PartialEq, Eq)]
struct Int {
    negative: bool,
    limbs: Vec<u32>,
}

fn trim(v: &mut Vec<u32>) {
    while v.last() == Some(&0) {
        v.pop();
    }
}

fn compare_magnitude(a: &[u32], b: &[u32]) -> Ordering {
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

fn add_magnitude(a: &[u32], b: &[u32]) -> Vec<u32> {
    let mut out = Vec::with_capacity(a.len().max(b.len()) + 1);
    let mut carry = 0u64;
    for i in 0..a.len().max(b.len()) {
        let s = carry + *a.get(i).unwrap_or(&0) as u64 + *b.get(i).unwrap_or(&0) as u64;
        out.push(s as u32);
        carry = s >> 32;
    }
    if carry > 0 {
        out.push(carry as u32);
    }
    out
}

/// a - b for a >= b.
fn subtract_magnitude(a: &[u32], b: &[u32]) -> Vec<u32> {
    let mut out = Vec::with_capacity(a.len());
    let mut borrow = 0i64;
    for i in 0..a.len() {
        let mut d = a[i] as i64 - borrow - *b.get(i).unwrap_or(&0) as i64;
        if d < 0 {
            d += 1 << 32;
            borrow = 1;
        } else {
            borrow = 0;
        }
        out.push(d as u32);
    }
    assert_eq!(borrow, 0);
    trim(&mut out);
    out
}

/// Quotient and remainder of magnitudes (long division, Knuth's Algorithm D).
fn divide_magnitude(a: &[u32], b: &[u32]) -> (Vec<u32>, Vec<u32>) {
    assert!(!b.is_empty());
    if compare_magnitude(a, b) == Ordering::Less {
        return (Vec::new(), a.to_vec());
    }
    if b.len() == 1 {
        let d = b[0] as u64;
        let mut q = vec![0u32; a.len()];
        let mut r = 0u64;
        for i in (0..a.len()).rev() {
            let cur = (r << 32) | a[i] as u64;
            q[i] = (cur / d) as u32;
            r = cur % d;
        }
        trim(&mut q);
        let mut rem = vec![r as u32];
        trim(&mut rem);
        return (q, rem);
    }
    let shift = b[b.len() - 1].leading_zeros();
    let shl = |v: &[u32]| -> Vec<u32> {
        let mut out = Vec::with_capacity(v.len() + 1);
        let mut carry = 0u64;
        for x in v {
            let y = ((*x as u64) << shift) | carry;
            out.push(y as u32);
            carry = y >> 32;
        }
        out.push(carry as u32);
        out
    };
    let mut u = shl(a);
    let mut v = shl(b);
    trim(&mut v);
    let n = v.len();
    let m = u.len() - n;
    let mut q = vec![0u32; m];
    let base = 1u64 << 32;
    for j in (0..m).rev() {
        let top = ((u[j + n] as u64) << 32) | u[j + n - 1] as u64;
        let mut qhat = top / v[n - 1] as u64;
        let mut rhat = top % v[n - 1] as u64;
        while qhat >= base || qhat * v[n - 2] as u64 > ((rhat << 32) | u[j + n - 2] as u64) {
            qhat -= 1;
            rhat += v[n - 1] as u64;
            if rhat >= base {
                break;
            }
        }
        let mut borrow = 0i64;
        let mut carry = 0u64;
        for i in 0..n {
            let p = qhat * v[i] as u64 + carry;
            carry = p >> 32;
            let t = u[i + j] as i64 - borrow - (p & 0xffff_ffff) as i64;
            u[i + j] = t as u32;
            borrow = if t < 0 { 1 } else { 0 };
        }
        let t = u[j + n] as i64 - borrow - carry as i64;
        u[j + n] = t as u32;
        if t < 0 {
            qhat -= 1;
            let mut c = 0u64;
            for i in 0..n {
                let s = u[i + j] as u64 + v[i] as u64 + c;
                u[i + j] = s as u32;
                c = s >> 32;
            }
            u[j + n] = (u[j + n] as u64 + c) as u32;
        }
        q[j] = qhat as u32;
    }
    trim(&mut q);
    let mut r = u[..n].to_vec();
    if shift > 0 {
        for i in 0..n {
            let high = if i + 1 < n { (r[i + 1] as u64) << (32 - shift) } else { 0 };
            r[i] = (((r[i] >> shift) as u64) | (high & 0xffff_ffff)) as u32;
        }
    }
    trim(&mut r);
    (q, r)
}

impl Int {
    fn new(x: i64) -> Int {
        let mut limbs = vec![x.unsigned_abs() as u32, (x.unsigned_abs() >> 32) as u32];
        trim(&mut limbs);
        Int { negative: x < 0, limbs }
    }
    fn is_zero(&self) -> bool {
        self.limbs.is_empty()
    }
    fn is_one(&self) -> bool {
        !self.negative && self.limbs == [1]
    }
    fn signum(&self) -> i32 {
        if self.is_zero() {
            0
        } else if self.negative {
            -1
        } else {
            1
        }
    }
    fn make(negative: bool, mut limbs: Vec<u32>) -> Int {
        trim(&mut limbs);
        let negative = negative && !limbs.is_empty();
        Int { negative, limbs }
    }
    fn neg(&self) -> Int {
        Int::make(!self.negative, self.limbs.clone())
    }
    fn add(&self, o: &Int) -> Int {
        if self.negative == o.negative {
            return Int::make(self.negative, add_magnitude(&self.limbs, &o.limbs));
        }
        match compare_magnitude(&self.limbs, &o.limbs) {
            Ordering::Equal => Int::new(0),
            Ordering::Greater => Int::make(self.negative, subtract_magnitude(&self.limbs, &o.limbs)),
            Ordering::Less => Int::make(o.negative, subtract_magnitude(&o.limbs, &self.limbs)),
        }
    }
    fn sub(&self, o: &Int) -> Int {
        self.add(&o.neg())
    }
    fn mul(&self, o: &Int) -> Int {
        if self.is_zero() || o.is_zero() {
            return Int::new(0);
        }
        let mut out = vec![0u32; self.limbs.len() + o.limbs.len()];
        for (i, a) in self.limbs.iter().enumerate() {
            let mut carry = 0u64;
            for (j, b) in o.limbs.iter().enumerate() {
                let t = *a as u64 * *b as u64 + out[i + j] as u64 + carry;
                out[i + j] = t as u32;
                carry = t >> 32;
            }
            out[i + o.limbs.len()] = carry as u32;
        }
        Int::make(self.negative != o.negative, out)
    }
    /// Truncated division; the remainder has the sign of the dividend.
    fn divrem(&self, o: &Int) -> (Int, Int) {
        let (q, r) = divide_magnitude(&self.limbs, &o.limbs);
        (Int::make(self.negative != o.negative, q), Int::make(self.negative, r))
    }
    fn exact_div(&self, o: &Int) -> Int {
        let (q, r) = self.divrem(o);
        assert!(r.is_zero(), "inexact division");
        q
    }
    fn gcd(&self, o: &Int) -> Int {
        let mut a = Int::make(false, self.limbs.clone());
        let mut b = Int::make(false, o.limbs.clone());
        while !b.is_zero() {
            let r = a.divrem(&b).1;
            a = b;
            b = r;
        }
        a
    }
    fn to_string(&self) -> String {
        if self.is_zero() {
            return "0".into();
        }
        let mut digits = Vec::new();
        let mut v = self.limbs.clone();
        while !v.is_empty() {
            let (q, r) = divide_magnitude(&v, &[1_000_000_000]);
            digits.push(*r.first().unwrap_or(&0));
            v = q;
        }
        let mut s = String::new();
        if self.negative {
            s.push('-');
        }
        s += &format!("{}", digits.pop().unwrap());
        while let Some(d) = digits.pop() {
            s += &format!("{:09}", d);
        }
        s
    }
    fn to_f64(&self) -> f64 {
        let mut x = 0.0;
        for l in self.limbs.iter().rev() {
            x = x * 4294967296.0 + *l as f64;
        }
        if self.negative {
            -x
        } else {
            x
        }
    }
}

// ---------------------------------------------------------------------------------------------
// Rationals
// ---------------------------------------------------------------------------------------------

#[derive(Clone, Debug, PartialEq, Eq)]
struct Rat {
    num: Int,
    den: Int,
}

impl Rat {
    fn new(num: Int, den: Int) -> Rat {
        assert!(!den.is_zero());
        let g = num.gcd(&den);
        let (mut num, mut den) = if g.is_one() { (num, den) } else { (num.exact_div(&g), den.exact_div(&g)) };
        if den.negative {
            num = num.neg();
            den = den.neg();
        }
        Rat { num, den }
    }
    fn int(x: i64) -> Rat {
        Rat { num: Int::new(x), den: Int::new(1) }
    }
    fn frac(a: i64, b: i64) -> Rat {
        Rat::new(Int::new(a), Int::new(b))
    }
    fn add(&self, o: &Rat) -> Rat {
        Rat::new(self.num.mul(&o.den).add(&o.num.mul(&self.den)), self.den.mul(&o.den))
    }
    fn sub(&self, o: &Rat) -> Rat {
        Rat::new(self.num.mul(&o.den).sub(&o.num.mul(&self.den)), self.den.mul(&o.den))
    }
    fn mul(&self, o: &Rat) -> Rat {
        Rat::new(self.num.mul(&o.num), self.den.mul(&o.den))
    }
    fn div(&self, o: &Rat) -> Rat {
        Rat::new(self.num.mul(&o.den), self.den.mul(&o.num))
    }
    fn signum(&self) -> i32 {
        self.num.signum()
    }
    fn less(&self, o: &Rat) -> bool {
        self.sub(o).signum() < 0
    }
    fn to_f64(&self) -> f64 {
        // scale so that both parts fit the double range
        let shift = self.den.limbs.len().max(self.num.limbs.len()).saturating_sub(20);
        let cut = |x: &Int| Int::make(x.negative, x.limbs[shift.min(x.limbs.len())..].to_vec()).to_f64();
        cut(&self.num) / cut(&self.den)
    }
    fn to_string(&self) -> String {
        format!("{}/{}", self.num.to_string(), self.den.to_string())
    }
}

// ---------------------------------------------------------------------------------------------
// Boxes and offsets
// ---------------------------------------------------------------------------------------------

fn canonical(offset: [i32; 4]) -> [i32; 4] {
    let mut a = offset.map(|x| x.abs());
    a.sort_unstable_by(|x, y| y.cmp(x));
    a
}

fn box_points(sides: &[i32; 4]) -> Vec<[i32; 4]> {
    let mut v = Vec::new();
    for a in 0..sides[0] {
        for b in 0..sides[1] {
            for c in 0..sides[2] {
                for d in 0..sides[3] {
                    v.push([a, b, c, d]);
                }
            }
        }
    }
    v
}

/// Orbit label of a point under reflections and exchanges of equal sides (sides sorted, descending).
fn fold_point(sides: &[i32; 4], z: &[i32; 4]) -> [i32; 4] {
    let mut f = [0i32; 4];
    for m in 0..4 {
        f[m] = z[m].min(sides[m] - 1 - z[m]);
    }
    let mut start = 0;
    while start < 4 {
        let mut end = start + 1;
        while end < 4 && sides[end] == sides[start] {
            end += 1;
        }
        f[start..end].sort_unstable();
        start = end;
    }
    f
}

/// 16 times the axis adversary: G_0 = 1, 1/4 on the axis neighbors, -1/16 on the offsets in {-1,0,1}^4
/// with three or four nonzero entries, 0 elsewhere.
fn axis_adversary_16(offset: [i32; 4]) -> i64 {
    match canonical(offset) {
        [0, 0, 0, 0] => 16,
        [1, 0, 0, 0] => 4,
        [1, 1, 1, 0] | [1, 1, 1, 1] => -1,
        _ => 0,
    }
}

/// Exact gamma_I = |I| / (1^T T_I^{-1} 1) for the axis adversary; None if a pivot is not positive.
fn gamma_axis(sides: [i32; 4]) -> Option<Rat> {
    let points = box_points(&sides);
    let mut index: HashMap<[i32; 4], usize> = HashMap::new();
    let mut label = HashMap::new();
    let mut sizes: Vec<i64> = Vec::new();
    for z in &points {
        let next = sizes.len();
        let id = *index.entry(fold_point(&sides, z)).or_insert(next);
        if id == next {
            sizes.push(0);
        }
        sizes[id] += 1;
        label.insert(*z, id);
    }
    let m = sizes.len();
    // quadratic form of 16 T on vectors constant on orbits, augmented by the orbit sizes
    let mut a = vec![vec![0i64; m + 1]; m];
    for z in &points {
        let i = label[z];
        for x in -1..=1 {
            for y in -1..=1 {
                for s in -1..=1 {
                    for t in -1..=1 {
                        let w = [z[0] + x, z[1] + y, z[2] + s, z[3] + t];
                        if let Some(&j) = label.get(&w) {
                            a[i][j] += axis_adversary_16([x, y, s, t]);
                        }
                    }
                }
            }
        }
    }
    for i in 0..m {
        a[i][m] = sizes[i];
    }
    let mut b: Vec<Vec<Int>> = a.iter().map(|r| r.iter().map(|x| Int::new(*x)).collect()).collect();
    // fraction-free elimination on the bordered matrix [[A, n], [n^T, 0]]
    b.push((0..=m).map(|j| if j < m { Int::new(sizes[j]) } else { Int::new(0) }).collect());
    let mut previous = Int::new(1);
    for k in 0..m {
        if b[k][k].signum() <= 0 {
            return None; // leading principal minors must be positive
        }
        for i in k + 1..=m {
            for j in k + 1..=m {
                let t = b[i][j].mul(&b[k][k]).sub(&b[i][k].mul(&b[k][j]));
                b[i][j] = t.exact_div(&previous);
            }
        }
        previous = b[k][k].clone();
    }
    // bordered determinant = - det(A) n^T A^{-1} n, and 1^T T^{-1} 1 = 16 n^T A^{-1} n
    let quadratic = Rat::new(b[m][m].neg(), previous);
    let volume: i64 = sides.iter().map(|s| *s as i64).product();
    Some(Rat::int(volume).div(&quadratic.mul(&Rat::int(16))))
}

fn run_e1() {
    println!("E1: exact gamma_I of the axis adversary");
    let one = Rat::int(1);
    for r in 1..=6 {
        println!("  cube {}: {}", r, gamma_axis([r; 4]).unwrap().to_string());
    }
    // (a) all shapes with sides at most 5
    let mut count = 0;
    let mut below = 0;
    let mut least: Option<(Rat, [i32; 4])> = None;
    for a in 1..=5 {
        for b in 1..=a {
            for c in 1..=b {
                for d in 1..=c {
                    let g = gamma_axis([a, b, c, d]).expect("pivot");
                    count += 1;
                    if g.less(&one) {
                        below += 1;
                    }
                    if a > 1 && (least.is_none() || g.less(&least.as_ref().unwrap().0)) {
                        least = Some((g, [a, b, c, d]));
                    }
                }
            }
        }
    }
    let l = least.unwrap();
    println!("  (a) sides at most 5: {} shapes, {} with gamma < 1; least over shapes with more than one block {} = {:.9} at {:?}", count, below, l.0.to_string(), l.0.to_f64(), l.1);
    // (b) all shapes with at most 750 blocks, smallest side >= 3, second smallest side >= 4
    let mut count = 0;
    let mut largest_side = 0;
    let mut list: Vec<(i32, [i32; 4])> = Vec::new();
    for d in 3..=5 {
        for c in 4.max(d)..=30 {
            for b in c..=60 {
                for a in b..=60 {
                    if a * b * c * d <= 750 {
                        list.push((a * b * c * d, [a, b, c, d]));
                    }
                }
            }
        }
    }
    list.sort();
    let mut least: Option<(Rat, [i32; 4])> = None;
    let mut exceptions = Vec::new();
    for (v, s) in &list {
        let g = gamma_axis(*s).expect("pivot");
        count += 1;
        largest_side = largest_side.max(s[0]);
        if g.less(&one) {
            exceptions.push((*v, *s, g.to_string(), g.to_f64()));
        } else if least.is_none() || g.less(&least.as_ref().unwrap().0) {
            least = Some((g, *s));
        }
    }
    let l = least.unwrap();
    println!("  (b) at most 750 blocks, smallest side >= 3, second smallest >= 4: {} shapes, largest side {}", count, largest_side);
    println!("      least gamma among those >= 1: {} = {:.9} at {:?}", l.0.to_string(), l.0.to_f64(), l.1);
    println!("      shapes with gamma < 1: {:?}", exceptions);
    // (c) spot checks: the 2^s families, and members of the two infinite families treated on paper
    println!("  (c) spot checks");
    for s in [[2, 1, 1, 1], [2, 2, 1, 1], [2, 2, 2, 1], [2, 2, 2, 2], [11, 10, 9, 1], [12, 12, 12, 1], [11, 10, 9, 2], [12, 12, 12, 2], [12, 11, 3, 3], [16, 16, 3, 3]] {
        let g = gamma_axis(s).expect("pivot");
        println!("      {:?}: {:.9}  at least one: {}", s, g.to_f64(), !g.less(&one));
    }
}

// ---------------------------------------------------------------------------------------------
// E2: dual certificates
// ---------------------------------------------------------------------------------------------

struct Certificate {
    name: &'static str,
    sides: [i32; 4],
    /// integer weight by orbit label (distance to the nearest face in each coordinate, sorted)
    weights: Vec<([i32; 4], i64)>,
    /// cosines of the three atoms of the positive measure (averaged over coordinate permutations)
    atoms: Vec<[(i64, i64); 4]>,
}

fn permutations4() -> Vec<[usize; 4]> {
    let mut v = Vec::new();
    for a in 0..4 {
        for b in 0..4 {
            for c in 0..4 {
                for d in 0..4 {
                    if a != b && a != c && a != d && b != c && b != d && c != d {
                        v.push([a, b, c, d]);
                    }
                }
            }
        }
    }
    v
}

/// Chebyshev values T_0(x), ..., T_n(x).
fn chebyshev(x: &Rat, n: usize) -> Vec<Rat> {
    let mut t = vec![Rat::int(1), x.clone()];
    for j in 2..=n {
        let next = x.mul(&t[j - 1]).mul(&Rat::int(2)).sub(&t[j - 2]);
        t.push(next);
    }
    t.truncate(n + 1);
    t
}

fn solve_square(mut a: Vec<Vec<Rat>>, mut b: Vec<Rat>) -> Vec<Rat> {
    let n = b.len();
    for k in 0..n {
        let p = (k..n).find(|i| a[*i][k].signum() != 0).expect("singular system");
        a.swap(k, p);
        b.swap(k, p);
        for i in 0..n {
            if i != k && a[i][k].signum() != 0 {
                let f = a[i][k].div(&a[k][k]);
                for j in k..n {
                    a[i][j] = a[i][j].sub(&f.mul(&a[k][j]));
                }
                b[i] = b[i].sub(&f.mul(&b[k]));
            }
        }
    }
    (0..n).map(|i| b[i].div(&a[i][i])).collect()
}

/// Returns the verdict and, for the cross-check, [A, masses, loss, least far slack] in double precision.
fn verify(certificate: &Certificate) -> (bool, Vec<f64>) {
    let sides = certificate.sides;
    println!("E2 certificate {}: box {:?}, {} blocks", certificate.name, sides, sides.iter().product::<i32>());
    let weights: HashMap<[i32; 4], i64> = certificate.weights.iter().cloned().collect();
    let points = box_points(&sides);
    let value: Vec<i64> = points
        .iter()
        .map(|z| *weights.get(&fold_point(&sides, z)).unwrap_or_else(|| panic!("no weight for {:?}", fold_point(&sides, z))))
        .collect();
    let total: i64 = value.iter().sum();
    // orbit sizes
    let range = sides[0] - 1;
    let mut multiplicity: BTreeMap<[i32; 4], i64> = BTreeMap::new();
    for a in -range..=range {
        for b in -range..=range {
            for c in -range..=range {
                for d in -range..=range {
                    *multiplicity.entry(canonical([a, b, c, d])).or_insert(0) += 1;
                }
            }
        }
    }
    // autocorrelation, summed over all offsets of each orbit under the hyperoctahedral group. The weight is
    // reflection invariant, so it is enough to sum over the coordinate permutations of one offset.
    let perms = permutations4();
    let strides = [(sides[1] * sides[2] * sides[3]) as usize, (sides[2] * sides[3]) as usize, sides[3] as usize, 1];
    let lag = |o: [i32; 4]| -> i64 {
        let mut s = 0;
        for a in 0..sides[0] - o[0] {
            for b in 0..sides[1] - o[1] {
                for c in 0..sides[2] - o[2] {
                    for d in 0..sides[3] - o[3] {
                        let x = a as usize * strides[0] + b as usize * strides[1] + c as usize * strides[2] + d as usize;
                        let y = (a + o[0]) as usize * strides[0] + (b + o[1]) as usize * strides[1] + (c + o[2]) as usize * strides[2] + (d + o[3]) as usize;
                        s += value[x] * value[y];
                    }
                }
            }
        }
        s
    };
    let cubic = sides[0] == sides[3];
    let correlation: BTreeMap<[i32; 4], i64> = multiplicity
        .iter()
        .map(|(o, m)| {
            if cubic {
                return (*o, m * lag(*o));
            }
            let s: i64 = perms.iter().map(|p| lag([o[p[0]], o[p[1]], o[p[2]], o[p[3]]])).sum();
            assert_eq!(s * m % 24, 0);
            (*o, s * m / 24)
        })
        .collect();
    let atom_values: Vec<BTreeMap<[i32; 4], Rat>> = certificate
        .atoms
        .iter()
        .map(|atom| {
            let t: Vec<Vec<Rat>> = atom.iter().map(|(p, q)| chebyshev(&Rat::frac(*p, *q), range as usize)).collect();
            multiplicity
                .keys()
                .map(|o| {
                    let mut s = Rat::int(0);
                    for p in &perms {
                        let mut x = Rat::int(1);
                        for m in 0..4 {
                            x = x.mul(&t[p[m]][o[m] as usize]);
                        }
                        s = s.add(&x);
                    }
                    (*o, s.div(&Rat::int(24)))
                })
                .collect()
        })
        .collect();
    let patch = |o: &[i32; 4]| Rat::frac(*correlation.get(o).unwrap_or(&0), multiplicity[o]);
    // unknowns: patch multiplier A and the three masses; equations: coefficient one on the four adjacent orbits
    let adjacent = [[1, 0, 0, 0], [1, 1, 0, 0], [1, 1, 1, 0], [1, 1, 1, 1]];
    let matrix: Vec<Vec<Rat>> = adjacent
        .iter()
        .map(|o| {
            let mut row = vec![patch(o)];
            row.extend(atom_values.iter().map(|v| v[o].clone()));
            row
        })
        .collect();
    let solution = solve_square(matrix, vec![Rat::int(1); 4]);
    let mut valid = true;
    for (i, x) in solution.iter().enumerate() {
        let name = if i == 0 { "patch multiplier A".to_string() } else { format!("mass of atom {:?}", certificate.atoms[i - 1]) };
        println!("  {} = {:.10}  {}", name, x.to_f64(), if x.signum() > 0 { "positive" } else { "NOT POSITIVE" });
        valid &= x.signum() > 0;
    }
    let coefficient = |o: &[i32; 4]| -> Rat {
        let mut s = solution[0].mul(&patch(o));
        for (m, v) in solution[1..].iter().zip(&atom_values) {
            s = s.add(&m.mul(&v[o]));
        }
        s
    };
    let one = Rat::int(1);
    for o in &adjacent {
        valid &= coefficient(o) == one;
    }
    let mass = solution[1..].iter().fold(Rat::int(0), |s, x| s.add(x));
    println!("  total mass b_0 = {:.10}, at most one: {}", mass.to_f64(), !one.less(&mass));
    valid &= !one.less(&mass);
    let mut far = 0;
    let mut least: Option<(Rat, [i32; 4])> = None;
    for o in multiplicity.keys() {
        if o[0] >= 2 {
            far += 1;
            let slack = one.sub(&coefficient(o));
            if slack.signum() < 0 {
                valid = false;
                println!("  NEGATIVE far slack {:.3e} at {:?}", slack.to_f64(), o);
            }
            if least.is_none() || slack.less(&least.as_ref().unwrap().0) {
                least = Some((slack, *o));
            }
        }
    }
    let l = least.unwrap();
    println!("  {} far orbits, least slack {:.6e} at {:?}", far, l.0.to_f64(), l.1);
    // lambda(g) = kappa g - loss, with kappa = A W^2 / |I| and loss = A C_0 + b_0 - 1
    let volume: i64 = sides.iter().map(|s| *s as i64).product();
    let kappa = solution[0].mul(&Rat::new(Int::new(total).mul(&Int::new(total)), Int::new(volume)));
    let loss = coefficient(&[0, 0, 0, 0]).sub(&one);
    let threshold = loss.div(&kappa);
    println!("  kappa = {:.10}, loss = {:.10}, rate at g = 1: {:.10}", kappa.to_f64(), loss.to_f64(), kappa.sub(&loss).to_f64());
    println!("  threshold = {:.12}, below one: {}", threshold.to_f64(), threshold.less(&one));
    for (p, q) in [(867, 1000), (870, 1000), (88, 100), (9, 10), (72, 100), (73, 100), (61, 100), (62, 100), (97, 100), (98, 100)] {
        if threshold.less(&Rat::frac(p, q)) {
            print!("  threshold < {}/{}", p, q);
        }
    }
    println!();
    println!("  weight sum W = {}, C_0 = {}", total, value.iter().map(|x| x * x).sum::<i64>());
    println!("  exact A = {}", solution[0].to_string());
    println!("  exact kappa = {}, exact loss = {}", kappa.to_string(), loss.to_string());
    for x in &solution[1..] {
        println!("  exact mass = {}", x.to_string());
    }
    println!("  exact threshold = {}", threshold.to_string());
    println!("  verdict: {}", if valid && threshold.less(&one) { "VALID" } else { "INVALID" });
    let mut constants: Vec<f64> = solution.iter().map(|x| x.to_f64()).collect();
    constants.push(loss.to_f64());
    constants.push(l.0.to_f64());
    (valid && threshold.less(&one), constants)
}

fn certificates() -> Vec<Certificate> {
    let half = [(-1, 1), (-1, 1), (1, 2), (1, 2)];
    let three_fifths = [(-1, 1), (-1, 1), (3, 5), (3, 5)];
    let four_ninths = [(-4, 9), (-4, 9), (-4, 9), (-4, 9)];
    let five_sevenths = [(-1, 1), (-1, 1), (5, 7), (5, 7)];
    let three_sevenths = [(-3, 7), (-3, 7), (-3, 7), (-3, 7)];
    vec![
        Certificate {
            name: "cube 6",
            sides: [6; 4],
            weights: parse_weights(
                "0000:226 0001:238 0002:241 0011:287 0012:302 0022:324 0111:403 0112:429 \
                 0122:472 0222:530 1111:627 1112:670 1122:752 1222:859 2222:1000",
            ),
            atoms: vec![half, three_fifths, four_ninths],
        },
        Certificate {
            name: "cube 7",
            sides: [7; 4],
            weights: parse_weights(
                "0000:185 0001:191 0002:200 0003:202 0011:231 0012:246 0013:250 0022:269 0023:272 0033:279 \
                 0111:322 0112:347 0113:355 0122:387 0123:395 0133:408 0222:442 0223:452 0233:467 0333:485 \
                 1111:494 1112:537 1113:558 1122:608 1123:629 1133:656 1222:707 1223:730 1233:761 1333:798 \
                 2222:840 2223:867 2233:904 2333:948 3333:1000",
            ),
            atoms: vec![half, three_fifths, three_sevenths],
        },
        Certificate {
            name: "cube 8",
            sides: [8; 4],
            weights: parse_weights(
                "0000:156 0001:162 0002:170 0003:173 0011:197 0012:212 0013:217 0022:232 0023:239 0033:247 \
                 0111:276 0112:301 0113:311 0122:338 0123:351 0133:368 0222:390 0223:407 0233:429 0333:454 \
                 1111:426 1112:470 1113:492 1122:538 1123:565 1133:597 1222:633 1223:668 1233:710 1333:758 \
                 2222:759 2223:807 2233:863 2333:927 3333:1000",
            ),
            atoms: vec![half, three_fifths, three_sevenths],
        },
        Certificate {
            name: "cube 16",
            sides: [16; 4],
            weights: parse_weights(
                "0000:47 0001:49 0002:52 0003:53 0004:54 0005:55 0006:55 0007:55 0011:60 0012:66 \
                 0013:69 0014:70 0015:71 0016:72 0017:72 0022:74 0023:77 0024:80 0025:81 0026:82 \
                 0027:83 0033:82 0034:85 0035:87 0036:88 0037:89 0044:89 0045:91 0046:92 0047:93 \
                 0055:93 0056:94 0057:95 0066:96 0067:96 0077:97 0111:86 0112:96 0113:101 0114:105 \
                 0115:107 0116:108 0117:108 0122:110 0123:118 0124:123 0125:126 0126:127 0127:128 0133:128 \
                 0134:134 0135:137 0136:139 0137:140 0144:140 0145:144 0146:147 0147:148 0155:149 0156:152 \
                 0157:153 0166:154 0167:156 0177:157 0222:131 0223:142 0224:149 0225:153 0226:155 0227:156 \
                 0233:155 0234:164 0235:169 0236:172 0237:173 0244:173 0245:179 0246:183 0247:184 0255:186 \
                 0256:190 0257:191 0266:194 0267:196 0277:197 0333:172 0334:182 0335:189 0336:193 0337:194 \
                 0344:194 0345:202 0346:206 0347:208 0355:210 0356:215 0357:217 0366:220 0367:222 0377:225 \
                 0444:208 0445:217 0446:222 0447:224 0455:226 0456:232 0457:234 0466:238 0467:241 0477:243 \
                 0555:236 0556:243 0557:246 0566:249 0567:252 0577:256 0666:256 0667:260 0677:263 0777:267 \
                 1111:136 1112:153 1113:165 1114:171 1115:175 1116:177 1117:178 1122:181 1123:196 1124:205 \
                 1125:211 1126:214 1127:216 1133:216 1134:227 1135:234 1136:238 1137:240 1144:240 1145:249 \
                 1146:253 1147:256 1155:258 1156:263 1157:265 1166:269 1167:271 1177:274 1222:219 1223:241 \
                 1224:255 1225:263 1226:268 1227:270 1233:268 1234:285 1235:295 1236:301 1237:304 1244:304 \
                 1245:316 1246:323 1247:326 1255:329 1256:336 1257:340 1266:345 1267:348 1277:352 1333:302 \
                 1334:322 1335:335 1336:342 1337:346 1344:345 1345:360 1346:369 1347:373 1355:377 1356:387 \
                 1357:391 1366:397 1367:402 1377:407 1444:373 1445:390 1446:400 1447:405 1455:409 1456:420 \
                 1457:426 1466:432 1467:438 1477:444 1555:430 1556:443 1557:448 1566:456 1567:462 1577:469 \
                 1666:470 1667:477 1677:483 1777:491 2222:273 2223:304 2224:323 2225:335 2226:342 2227:345 \
                 2233:341 2234:365 2235:380 2236:389 2237:393 2244:393 2245:410 2246:420 2247:425 2255:429 \
                 2256:440 2257:445 2266:452 2267:458 2277:463 2333:388 2334:418 2335:436 2336:447 2337:453 \
                 2344:452 2345:473 2346:486 2347:492 2355:497 2356:511 2357:518 2366:526 2367:533 2377:541 \
                 2444:491 2445:516 2446:531 2447:538 2455:543 2456:560 2457:568 2466:578 2467:586 2477:594 \
                 2555:574 2556:592 2557:600 2566:611 2567:620 2577:630 2666:632 2667:642 2677:651 2777:662 \
                 3333:446 3334:482 3335:506 3336:520 3337:526 3344:524 3345:552 3346:568 3347:575 3355:582 \
                 3356:599 3357:608 3366:618 3367:627 3377:637 3444:573 3445:604 3446:623 3447:632 3455:639 \
                 3456:660 3457:670 3466:682 3467:693 3477:703 3555:677 3556:700 3557:711 3566:725 3567:736 \
                 3577:748 3666:751 3667:763 3677:776 3777:789 4444:629 4445:665 4446:688 4447:698 4455:706 \
                 4456:730 4457:741 4466:756 4467:768 4477:781 4555:750 4556:777 4557:789 4566:805 4567:819 \
                 4577:833 4666:836 4667:850 4677:865 4777:880 5555:799 5556:828 5557:842 5566:860 5567:875 \
                 5577:890 5666:893 5667:909 5677:926 5777:943 6666:929 6667:946 6677:963 6777:981 7777:1000",
            ),
            atoms: vec![half, three_fifths, three_sevenths],
        },
        Certificate {
            name: "box 6 x 6 x 5 x 5",
            sides: [6, 6, 5, 5],
            weights: parse_weights(
                "0000:266 0001:271 0002:281 0011:325 0012:339 0022:363 0100:273 0101:325 0102:342 0111:450 \
                 0112:469 0122:507 0200:284 0201:344 0202:367 0211:479 0212:513 0222:563 1100:327 1101:451 \
                 1102:473 1111:684 1112:710 1122:777 1200:347 1201:480 1202:518 1211:733 1212:791 1222:874 \
                 2200:374 2201:527 2202:577 2211:815 2212:894 2222:1000",
            ),
            atoms: vec![half, five_sevenths, three_sevenths],
        },
    ]
}

/// "abcd:w" gives weight w to the points at distances a, b, c, d from the nearest faces.
fn parse_weights(text: &str) -> Vec<([i32; 4], i64)> {
    text.split_whitespace()
        .map(|token| {
            let (label, value) = token.split_once(':').unwrap();
            let d: Vec<i32> = label.bytes().map(|b| (b - b'0') as i32).collect();
            ([d[0], d[1], d[2], d[3]], value.parse().unwrap())
        })
        .collect()
}

/// Cross-check in double precision, by direct sums that use neither the correlation nor the Chebyshev routine.
/// For a finitely supported vector field f put
///   R = |sum f|^2 + loss sum |f|^2 - A sum_b |sum_z w_z f_{b+z}|^2 - sum_j m_j avg |sum_x e^{i k x} f_x|^2.
/// The certificate says R = sum over far offsets of slack_delta G_delta. So R = 0 when f lives on {0,1}^4,
/// and R = 2 slack_delta when f is the indicator of {0, delta}.
fn identity_check(certificate: &Certificate) {
    let (_, constants) = verify(certificate);
    let sides = certificate.sides;
    let weights: HashMap<[i32; 4], i64> = certificate.weights.iter().cloned().collect();
    let points = box_points(&sides);
    let w: Vec<f64> = points.iter().map(|z| weights[&fold_point(&sides, z)] as f64).collect();
    let perms = permutations4();
    let distinct: Vec<[usize; 4]> = {
        let mut seen: Vec<[i32; 4]> = Vec::new();
        perms
            .iter()
            .filter(|p| {
                let s = [sides[p[0]], sides[p[1]], sides[p[2]], sides[p[3]]];
                if seen.contains(&s) {
                    false
                } else {
                    seen.push(s);
                    true
                }
            })
            .cloned()
            .collect()
    };
    let remainder = |f: &[([i32; 4], [f64; 3])]| -> f64 {
        let mut sum = [0.0; 3];
        let mut square = 0.0;
        for (_, v) in f {
            for c in 0..3 {
                sum[c] += v[c];
                square += v[c] * v[c];
            }
        }
        let mut r = sum.iter().map(|x| x * x).sum::<f64>() + constants[4] * square;
        for p in &distinct {
            let mut table: HashMap<[i32; 4], [f64; 3]> = HashMap::new();
            for (z, weight) in points.iter().zip(&w) {
                for (x, v) in f {
                    let b = [x[0] - z[p[0]], x[1] - z[p[1]], x[2] - z[p[2]], x[3] - z[p[3]]];
                    let t = table.entry(b).or_insert([0.0; 3]);
                    for c in 0..3 {
                        t[c] += weight * v[c];
                    }
                }
            }
            let patch: f64 = table.values().map(|t| t.iter().map(|x| x * x).sum::<f64>()).sum();
            r -= constants[0] * patch / distinct.len() as f64;
        }
        for (j, atom) in certificate.atoms.iter().enumerate() {
            let k: Vec<f64> = atom.iter().map(|(p, q)| (*p as f64 / *q as f64).acos()).collect();
            let mut average = 0.0;
            for p in &perms {
                for signs in 0..16 {
                    let (mut re, mut im) = ([0.0; 3], [0.0; 3]);
                    for (x, v) in f {
                        let phase: f64 = (0..4).map(|m| if signs >> m & 1 == 1 { -k[p[m]] } else { k[p[m]] } * x[m] as f64).sum();
                        for c in 0..3 {
                            re[c] += phase.cos() * v[c];
                            im[c] += phase.sin() * v[c];
                        }
                    }
                    average += re.iter().chain(&im).map(|x| x * x).sum::<f64>() / 384.0;
                }
            }
            r -= constants[1 + j] * average;
        }
        r
    };
    let mut seed = 12345u64;
    let mut random = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (seed >> 40) as f64 / (1u64 << 23) as f64 - 1.0
    };
    let mut worst: f64 = 0.0;
    for _ in 0..20 {
        let f: Vec<([i32; 4], [f64; 3])> = box_points(&[2; 4]).into_iter().map(|x| (x, [random(), random(), random()])).collect();
        let square: f64 = f.iter().map(|(_, v)| v.iter().map(|x| x * x).sum::<f64>()).sum();
        worst = worst.max((remainder(&f) / square).abs());
    }
    let mut least = (f64::INFINITY, [0; 4]);
    let range = (sides[0] + 1).min(9);
    let mut count = 0;
    for a in 2..=range {
        for b in 0..=a {
            for c in 0..=b {
                for d in 0..=c {
                    let r = remainder(&[([0; 4], [1.0, 0.0, 0.0]), ([a, b, c, d], [1.0, 0.0, 0.0])]) / 2.0;
                    count += 1;
                    if r < least.0 {
                        least = (r, [a, b, c, d]);
                    }
                }
            }
        }
    }
    println!("  cross-check: |R|/G_0 on 20 random fields on {{0,1}}^4 at most {:.1e}; least far slack over {} offsets {:.9e} at {:?} (exact {:.9e})", worst, count, least.0, least.1, constants[5]);
}

// ---------------------------------------------------------------------------------------------
// E3: polynomial inequality in three variables
// ---------------------------------------------------------------------------------------------

type Poly = BTreeMap<[u32; 3], Rat>;

fn poly_add(a: &Poly, b: &Poly, factor: &Rat) -> Poly {
    let mut out = a.clone();
    for (e, c) in b {
        let t = out.get(e).cloned().unwrap_or(Rat::int(0)).add(&c.mul(factor));
        if t.signum() == 0 {
            out.remove(e);
        } else {
            out.insert(*e, t);
        }
    }
    out
}

fn poly_mul(a: &Poly, b: &Poly) -> Poly {
    let mut out: Poly = BTreeMap::new();
    for (e, c) in a {
        for (f, d) in b {
            let key = [e[0] + f[0], e[1] + f[1], e[2] + f[2]];
            let t = out.get(&key).cloned().unwrap_or(Rat::int(0)).add(&c.mul(d));
            out.insert(key, t);
        }
    }
    out.retain(|_, c| c.signum() != 0);
    out
}

fn monomial(e: [u32; 3], c: Rat) -> Poly {
    let mut p = BTreeMap::new();
    p.insert(e, c);
    p
}

/// With x_i = u_i (u_i - 1)/(1 + u_i) and e_1, e_2, e_3 the elementary symmetric polynomials of u, prove
///   (-2 e_1 + e_2 + e_3)/(1 + 3 e_1) <= alpha sum x_i + kappa sum_{i != j} u_i x_j   for u >= 0.
fn run_e3() {
    let zero: Poly = BTreeMap::new();
    let one = monomial([0; 3], Rat::int(1));
    let u: Vec<Poly> = (0..3)
        .map(|i| {
            let mut e = [0; 3];
            e[i] = 1;
            monomial(e, Rat::int(1))
        })
        .collect();
    let unit = Rat::int(1);
    let plus: Vec<Poly> = (0..3).map(|i| poly_add(&one, &u[i], &unit)).collect();
    let e1 = poly_add(&poly_add(&u[0], &u[1], &unit), &u[2], &unit);
    let e2 = poly_add(&poly_add(&poly_mul(&u[0], &u[1]), &poly_mul(&u[0], &u[2]), &unit), &poly_mul(&u[1], &u[2]), &unit);
    let e3 = poly_mul(&poly_mul(&u[0], &u[1]), &u[2]);
    let denominator = poly_add(&one, &e1, &Rat::int(3));
    let all = poly_mul(&poly_mul(&plus[0], &plus[1]), &plus[2]);
    println!("E3: (-2 e1 + e2 + e3)/(1 + 3 e1) <= alpha sum x_i + kappa sum u_i x_j, x = u(u-1)/(1+u)");
    for (alpha, kappa) in [(Rat::frac(1, 2), Rat::frac(1, 27)), (Rat::frac(1, 2), Rat::frac(1, 16)), (Rat::frac(1, 2), Rat::frac(1, 8)), (Rat::frac(1, 4), Rat::frac(1, 16)), (Rat::frac(1, 4), Rat::frac(1, 8))] {
        // right side times prod (1 + u_i)
        let mut right = zero.clone();
        for j in 0..3 {
            let others = poly_mul(&plus[(j + 1) % 3], &plus[(j + 2) % 3]);
            let x = poly_mul(&poly_mul(&u[j], &poly_add(&u[j], &one, &Rat::int(-1))), &others);
            right = poly_add(&right, &x, &alpha);
            let rest = poly_add(&u[(j + 1) % 3], &u[(j + 2) % 3], &unit);
            right = poly_add(&right, &poly_mul(&x, &rest), &kappa);
        }
        let left = poly_add(&poly_add(&e2, &e3, &unit), &e1, &Rat::int(-2));
        let mut difference = poly_add(&poly_mul(&right, &denominator), &poly_mul(&left, &all), &Rat::int(-1));
        let power = poly_add(&one, &e1, &unit);
        let mut found = None;
        for n in 0..=60 {
            if difference.values().all(|c| c.signum() > 0) {
                found = Some(n);
                break;
            }
            difference = poly_mul(&difference, &power);
        }
        println!("  alpha {} kappa {}: {}", alpha.to_string(), kappa.to_string(), match found {
            Some(n) => format!("VALID, all {} coefficients of (1 + e1)^{} times the difference are positive", difference.len(), n),
            None => "not shown up to power 60".into(),
        });
    }
}

/// gamma_F >= 1/2 for the axis adversary and every nonempty subset F of {0,1}^4 (exact).
fn run_e4() {
    let points = box_points(&[2; 4]);
    let half = Rat::frac(1, 2);
    let one = Rat::int(1);
    let (mut below_half, mut below_one) = (0, 0);
    let mut least: Option<(Rat, u32)> = None;
    for mask in 1u32..1 << 16 {
        let f: Vec<[i32; 4]> = (0..16).filter(|i| mask >> i & 1 == 1).map(|i| points[i]).collect();
        let g = gamma_points(&f).expect("pivot");
        if g.less(&half) {
            below_half += 1;
        }
        if g.less(&one) {
            below_one += 1;
        }
        if least.is_none() || g.less(&least.as_ref().unwrap().0) {
            least = Some((g, mask));
        }
    }
    let (g, mask) = least.unwrap();
    let f: Vec<[i32; 4]> = (0..16).filter(|i| mask >> i & 1 == 1).map(|i| points[i]).collect();
    println!("E4: 65535 subsets of {{0,1}}^4: {} with gamma < 1/2, {} with gamma < 1", below_half, below_one);
    println!("  least gamma {} = {:.9} at {:?}", g.to_string(), g.to_f64(), f);
}

/// Exact gamma of the axis adversary for an arbitrary finite set of indices.
fn gamma_points(points: &[[i32; 4]]) -> Option<Rat> {
    let m = points.len();
    let mut b: Vec<Vec<Int>> = points
        .iter()
        .map(|x| {
            let mut row: Vec<Int> = points.iter().map(|y| Int::new(axis_adversary_16([x[0] - y[0], x[1] - y[1], x[2] - y[2], x[3] - y[3]]))).collect();
            row.push(Int::new(1));
            row
        })
        .collect();
    b.push((0..=m).map(|j| Int::new(if j < m { 1 } else { 0 })).collect());
    let mut previous = Int::new(1);
    for k in 0..m {
        if b[k][k].signum() <= 0 {
            return None;
        }
        for i in k + 1..=m {
            for j in k + 1..=m {
                let t = b[i][j].mul(&b[k][k]).sub(&b[i][k].mul(&b[k][j]));
                b[i][j] = t.exact_div(&previous);
            }
        }
        previous = b[k][k].clone();
    }
    let quadratic = Rat::new(b[m][m].neg(), previous);
    Some(Rat::int(m as i64).div(&quadratic.mul(&Rat::int(16))))
}

// ---------------------------------------------------------------------------------------------
// E5: split angles of the pinned lattice Maxwell and Proca fields
// ---------------------------------------------------------------------------------------------

/// Links (base site, direction) of [0, T) x M that are kept after fixing the gauge in each time slice, and the
/// integer matrix d^T d + mass on them. Links with base site outside the box are pinned to zero.
fn vector_field(t: i64, l: [i64; 3], mass: i64) -> (Vec<([i64; 4], usize)>, Vec<Vec<i64>>) {
    let side = [t, l[0], l[1], l[2]];
    let inside = |x: &[i64; 4]| (0..4).all(|m| x[m] >= 0 && x[m] < side[m]);
    let mut links = Vec::new();
    for a in 0..side[0] {
        for b in 0..side[1] {
            for c in 0..side[2] {
                for d in 0..side[3] {
                    for mu in 0..4 {
                        // a vertex is free if all its coordinates are at least one; its link from below in
                        // direction 1 is set to zero (Maxwell only)
                        let fixed = mass == 0 && mu == 1 && a >= 1 && b + 1 < side[1] && c >= 1 && d >= 1;
                        if !fixed {
                            links.push(([a, b, c, d], mu));
                        }
                    }
                }
            }
        }
    }
    let index: HashMap<([i64; 4], usize), usize> = links.iter().cloned().enumerate().map(|(i, k)| (k, i)).collect();
    let mut k = vec![vec![0i64; links.len()]; links.len()];
    for (i, row) in k.iter_mut().enumerate() {
        row[i] = mass;
    }
    for a in -1..side[0] {
        for b in -1..side[1] {
            for c in -1..side[2] {
                for d in -1..side[3] {
                    let x = [a, b, c, d];
                    for mu in 0..4 {
                        for nu in mu + 1..4 {
                            let mut plus_mu = x;
                            plus_mu[mu] += 1;
                            let mut plus_nu = x;
                            plus_nu[nu] += 1;
                            let edges = [(x, mu, 1), (plus_mu, nu, 1), (plus_nu, mu, -1), (x, nu, -1)];
                            let present: Vec<(usize, i64)> = edges
                                .iter()
                                .filter(|(y, _, _)| inside(y))
                                .filter_map(|(y, m, s)| index.get(&(*y, *m)).map(|i| (*i, *s)))
                                .collect();
                            for (i, s) in &present {
                                for (j, r) in &present {
                                    k[*i][*j] += s * r;
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    (links, k)
}

/// q E(y, w, x) - (q - p) (E(y, w1, 0) + E(0, w2, x)) in the order w, w1, w2, y, x, where Y, W, X are the links
/// with t < a, a <= t <= b, t > b. The maximal correlation of Y and X is at most p/q exactly when the last
/// |Y| + |X| pivots are nonnegative (the first |W| are positive and the next 2|W| negative).
fn split_matrix(links: &[([i64; 4], usize)], k: &[Vec<i64>], a: i64, b: i64, p: i64, q: i64) -> (usize, Vec<Vec<i64>>) {
    let pick = |f: &dyn Fn(i64) -> bool| -> Vec<usize> { (0..links.len()).filter(|i| f(links[*i].0[0])).collect() };
    let y = pick(&|t| t < a);
    let w = pick(&|t| t >= a && t <= b);
    let x = pick(&|t| t > b);
    // (link, copy): copy 0 for w, 1 for w1, 2 for w2; y belongs to copies 0 and 1, x to copies 0 and 2
    let mut order: Vec<(usize, Vec<usize>)> = Vec::new();
    for c in 0..3 {
        order.extend(w.iter().map(|i| (*i, vec![c])));
    }
    order.extend(y.iter().map(|i| (*i, vec![0, 1])));
    order.extend(x.iter().map(|i| (*i, vec![0, 2])));
    let factor = [q, p - q, p - q];
    let matrix = order
        .iter()
        .map(|(i, u)| {
            order
                .iter()
                .map(|(j, v)| (0..3).filter(|c| u.contains(c) && v.contains(c)).map(|c| factor[c] * k[*i][*j]).sum())
                .collect()
        })
        .collect();
    (w.len(), matrix)
}

fn expected_sign(row: usize, w: usize) -> i32 {
    if row >= w && row < 3 * w {
        -1
    } else {
        1
    }
}

fn split_holds_exactly(w: usize, matrix: &[Vec<i64>]) -> bool {
    let n = matrix.len();
    let mut b: Vec<Vec<Int>> = matrix.iter().map(|r| r.iter().map(|x| Int::new(*x)).collect()).collect();
    let mut previous = Int::new(1);
    for k in 0..n {
        if b[k][k].signum() * previous.signum() != expected_sign(k, w) {
            return false;
        }
        let pivot = b[k][k].clone();
        for i in k + 1..n {
            for j in i..n {
                let t = b[i][j].mul(&pivot).sub(&b[k][i].mul(&b[k][j]));
                b[i][j] = t.exact_div(&previous);
            }
        }
        previous = pivot;
    }
    true
}

fn split_holds_float(w: usize, matrix: &[Vec<i64>]) -> bool {
    let n = matrix.len();
    let mut b: Vec<Vec<f64>> = matrix.iter().map(|r| r.iter().map(|x| *x as f64).collect()).collect();
    for k in 0..n {
        if b[k][k] * expected_sign(k, w) as f64 <= 1e-9 {
            return false;
        }
        for i in k + 1..n {
            let f = b[k][i] / b[k][k];
            if f != 0.0 {
                for j in i..n {
                    let s = b[k][j];
                    b[i][j] -= f * s;
                }
            }
        }
    }
    true
}

/// The bound of addendum 4 on rho, from lambda, S = a + 1, S' = T - b - 1 and h.
fn split_bound(lambda: f64, t: i64, a: i64, b: i64) -> f64 {
    let c = 1.0 + lambda / 2.0;
    let kappa = (c + (c * c - 1.0).sqrt()).ln();
    let h = b - a + 1;
    let (s, u) = (a + 1, t - b - 1);
    let sh = |j: i64| (kappa * j as f64).sinh();
    (sh(s) * sh(u) / (sh(s + h) * sh(u + h))).sqrt()
}

fn run_e5(floating: bool) {
    println!("{}: maximal correlation across a split, pinned vector fields (links at base sites)", if floating { "F5" } else { "E5" });
    let cases: Vec<(i64, [i64; 3], i64, i64)> = if floating {
        vec![(4, [2, 2, 2], 1, 1), (4, [2, 2, 2], 1, 2), (5, [2, 2, 2], 2, 2), (5, [2, 2, 1], 2, 2), (5, [3, 3, 1], 2, 2), (5, [3, 3, 2], 2, 2), (5, [3, 3, 3], 2, 2)]
    } else {
        vec![(4, [2, 2, 1], 1, 1), (4, [2, 2, 1], 1, 2), (5, [2, 2, 1], 2, 2), (4, [2, 2, 2], 1, 1), (4, [2, 2, 2], 1, 2)]
    };
    for (t, l, a, b) in cases {
        for mass in [0i64, 1] {
            let mut e: Vec<f64> = l.iter().map(|x| 2.0 - 2.0 * (std::f64::consts::PI / (*x as f64 + 1.0)).cos()).collect();
            e.sort_by(|x, y| x.partial_cmp(y).unwrap());
            let bound = split_bound(mass as f64 + e[0] + e[1], t, a, b);
            let (links, k) = vector_field(t, l, mass);
            let q = 1000;
            let name = if mass == 0 { "Maxwell" } else { "Proca mu^2 = 1" };
            print!("  {:15} T {} M {:?} overlap [{}, {}] links {}: bound {:.6}", name, t, l, a, b, links.len(), bound);
            if floating {
                let (mut low, mut high) = (0i64, 1_000_000i64);
                while high - low > 1 {
                    let mid = (low + high) / 2;
                    let (w, m) = split_matrix(&links, &k, a, b, mid, 1_000_000);
                    if split_holds_float(w, &m) {
                        high = mid;
                    } else {
                        low = mid;
                    }
                }
                println!("  actual {:.6}  {}", high as f64 / 1e6, if (high as f64 / 1e6) <= bound + 2e-6 { "below the bound" } else { "ABOVE THE BOUND" });
            } else {
                let p = (bound * q as f64 - 1e-9).ceil() as i64;
                let (w, m) = split_matrix(&links, &k, a, b, p, q);
                println!("  rho <= {}/{}: {}", p, q, if split_holds_exactly(w, &m) { "VALID" } else { "NOT SHOWN" });
            }
        }
    }
}

fn selftest() {
    // (a b + r) divided by b returns a and r; decimal output against i128
    let mut x: u64 = 0x9e37_79b9_7f4a_7c15;
    let mut next = || {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        x
    };
    let mut checks = 0;
    for round in 0..20000 {
        let la = 1 + (next() % 9) as usize;
        let lb = 1 + (next() % 6) as usize;
        let limb = |r: u64| match r % 5 {
            0 => 0u32,
            1 => u32::MAX,
            2 => 0x8000_0000,
            _ => (r >> 16) as u32,
        };
        let a = Int::make(next() % 2 == 0, (0..la).map(|_| limb(next())).collect());
        let b = Int::make(next() % 2 == 0, (0..lb).map(|_| limb(next())).collect());
        if b.is_zero() {
            continue;
        }
        let r = Int::make(false, (0..lb).map(|_| limb(next())).collect()).divrem(&b).1;
        let r = Int::make(false, r.limbs);
        let sum = Int::make(false, a.limbs.clone()).mul(&Int::make(false, b.limbs.clone())).add(&r);
        let (q, s) = sum.divrem(&Int::make(false, b.limbs.clone()));
        assert!(q.limbs == a.limbs && s == r, "division failed in round {}", round);
        assert_eq!(a.add(&b).sub(&b), a);
        checks += 1;
    }
    for _ in 0..2000 {
        let a = (next() >> 2) as i64 * if next() % 2 == 0 { 1 } else { -1 };
        let b = (next() >> 2) as i64;
        let p = Int::new(a).mul(&Int::new(b)).add(&Int::new(b));
        assert_eq!(p.to_string(), (a as i128 * b as i128 + b as i128).to_string());
        checks += 1;
    }
    println!("selftest: {} checks passed", checks);
}

fn main() {
    match std::env::args().nth(1).as_deref() {
        Some("--selftest") => selftest(),
        Some("--e1") => run_e1(),
        Some("--e2") => {
            let results: Vec<bool> = certificates().iter().map(|c| verify(c).0).collect();
            println!("E2: {} of {} certificates valid", results.iter().filter(|x| **x).count(), results.len());
        }
        Some("--identity") => certificates().iter().for_each(identity_check),
        Some("--e3") => run_e3(),
        Some("--e4") => run_e4(),
        Some("--e5") => run_e5(false),
        Some("--f5") => run_e5(true),
        _ => eprintln!("modes: --selftest | --e1 | --e2 | --identity | --e3 | --e4 | --e5 | --f5"),
    }
}
