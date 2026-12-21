//! Independent audit of the closed-form steps of YM-N38ja (reviewer claude-opus55-n38ja-rev).
//!
//! Part A: the constants d -> E -> v -> q in exact integer arithmetic.
//! Part B: the 47 primitive features. Harmonic and homogeneous in each chord, invariant under common
//!         conjugation, eigenvectors of the three radial Casimirs with the stated labels, Haar norms,
//!         and the number of admissible labelings. These identities characterize the spin-network
//!         basis and do not use the strand construction that produced the file.
//! Part C: the 349-term invariant dictionary expanded again in the twelve quaternion coordinates.
//! Part D: (f64, positive series) the magnetic Gram, the omitted-spin tail and the mean bound that
//!         N38ja reads as data; the polynomial P evaluated in Cartesian and in (a, b, sign) variables.
//!
//! Usage: binary EVIDENCE_DIRECTORY   (docs/plans/yang-mills-mass-gap/ledger/evidence)
use std::cmp::Ordering;
use std::collections::BTreeMap;
use std::fs;

// ---------- small signed big integers (standard library only) ----------
#[derive(Clone, Debug, PartialEq, Eq)]
struct Big { neg: bool, mag: Vec<u32> }
fn trim(mut v: Vec<u32>) -> Vec<u32> { while v.last() == Some(&0) { v.pop(); } v }
fn cmp_mag(a: &[u32], b: &[u32]) -> Ordering {
    if a.len() != b.len() { return a.len().cmp(&b.len()); }
    for i in (0..a.len()).rev() { if a[i] != b[i] { return a[i].cmp(&b[i]); } }
    Ordering::Equal
}
fn add_mag(a: &[u32], b: &[u32]) -> Vec<u32> {
    let mut out = Vec::new(); let mut carry = 0u64;
    for i in 0..a.len().max(b.len()) {
        let t = carry + *a.get(i).unwrap_or(&0) as u64 + *b.get(i).unwrap_or(&0) as u64;
        out.push(t as u32); carry = t >> 32;
    }
    out.push(carry as u32); trim(out)
}
fn sub_mag(a: &[u32], b: &[u32]) -> Vec<u32> {
    let mut out = Vec::new(); let mut borrow = 0i64;
    for i in 0..a.len() {
        let mut t = a[i] as i64 - borrow - *b.get(i).unwrap_or(&0) as i64;
        borrow = 0; if t < 0 { t += 1 << 32; borrow = 1; }
        out.push(t as u32);
    }
    assert_eq!(borrow, 0); trim(out)
}
impl Big {
    fn new(n: i128) -> Big {
        let mut m = n.unsigned_abs(); let mut mag = Vec::new();
        while m > 0 { mag.push(m as u32); m >>= 32; }
        Big { neg: n < 0, mag }
    }
    fn parse(s: &str) -> Big {
        let (neg, digits) = match s.strip_prefix('-') { Some(t) => (true, t), None => (false, s) };
        let mut r = Big::new(0);
        for c in digits.chars() { r = r.mul(&Big::new(10)).add(&Big::new(c.to_digit(10).unwrap() as i128)); }
        r.neg = neg && !r.mag.is_empty(); r
    }
    fn neg(&self) -> Big { Big { neg: !self.neg && !self.mag.is_empty(), mag: self.mag.clone() } }
    fn add(&self, b: &Big) -> Big {
        if self.neg == b.neg { return Big { neg: self.neg, mag: add_mag(&self.mag, &b.mag) }; }
        match cmp_mag(&self.mag, &b.mag) {
            Ordering::Equal => Big::new(0),
            Ordering::Greater => Big { neg: self.neg, mag: sub_mag(&self.mag, &b.mag) },
            Ordering::Less => Big { neg: b.neg, mag: sub_mag(&b.mag, &self.mag) },
        }
    }
    fn sub(&self, b: &Big) -> Big { self.add(&b.neg()) }
    fn mul(&self, b: &Big) -> Big {
        if self.mag.is_empty() || b.mag.is_empty() { return Big::new(0); }
        let mut out = vec![0u32; self.mag.len() + b.mag.len()];
        for (i, &x) in self.mag.iter().enumerate() {
            let mut carry = 0u64;
            for (j, &y) in b.mag.iter().enumerate() {
                let t = x as u64 * y as u64 + out[i + j] as u64 + carry;
                out[i + j] = t as u32; carry = t >> 32;
            }
            out[i + b.mag.len()] = carry as u32;
        }
        Big { neg: self.neg != b.neg, mag: trim(out) }
    }
    fn sign(&self) -> i32 { if self.mag.is_empty() { 0 } else if self.neg { -1 } else { 1 } }
}
/// Exact rational with positive denominator; not reduced.
#[derive(Clone, Debug)]
struct Rat { n: Big, d: Big }
impl Rat {
    fn new(n: i128, d: i128) -> Rat { assert!(d > 0); Rat { n: Big::new(n), d: Big::new(d) } }
    fn parse(s: &str) -> Rat {
        match s.split_once('/') { Some((a, b)) => Rat { n: Big::parse(a), d: Big::parse(b) }, None => Rat { n: Big::parse(s), d: Big::new(1) } }
    }
    fn add(&self, b: &Rat) -> Rat { Rat { n: self.n.mul(&b.d).add(&b.n.mul(&self.d)), d: self.d.mul(&b.d) } }
    fn sub(&self, b: &Rat) -> Rat { Rat { n: self.n.mul(&b.d).sub(&b.n.mul(&self.d)), d: self.d.mul(&b.d) } }
    fn mul(&self, b: &Rat) -> Rat { Rat { n: self.n.mul(&b.n), d: self.d.mul(&b.d) } }
    fn div(&self, b: &Rat) -> Rat { assert!(b.n.sign() > 0); Rat { n: self.n.mul(&b.d), d: self.d.mul(&b.n) } }
    fn sign(&self) -> i32 { self.n.sign() }
    fn lt(&self, b: &Rat) -> bool { self.sub(b).sign() < 0 }
    fn eq(&self, b: &Rat) -> bool { self.sub(b).sign() == 0 }
    fn f(&self) -> f64 {
        let g = |b: &Big| b.mag.iter().rev().fold(0.0f64, |s, &x| s * 4294967296.0 + x as f64) * if b.neg { -1.0 } else { 1.0 };
        let (mut a, mut b) = (self.n.clone(), self.d.clone());
        while a.mag.len() > 28 && b.mag.len() > 28 { a.mag.remove(0); b.mag.remove(0); }
        g(&a) / g(&b)
    }
}
fn parse_f(s: &str) -> f64 { Rat::parse(s).f() }

struct Tally { pass: usize, fail: usize }
impl Tally {
    fn check(&mut self, name: &str, ok: bool) {
        if ok { self.pass += 1 } else { self.fail += 1 }
        println!("{} {}", if ok { "ok  " } else { "FAIL" }, name);
    }
}

// ---------- integer polynomials in the twelve coordinates ----------
type Exp = [u8; 12];
type Poly = BTreeMap<Exp, i64>;
fn padd(p: &mut Poly, e: Exp, c: i64) {
    let v = p.entry(e).or_insert(0); *v += c; if *v == 0 { p.remove(&e); }
}
fn pmul(a: &Poly, b: &Poly) -> Poly {
    let mut r = Poly::new();
    for (e, c) in a { for (f, d) in b { let mut g = *e; for i in 0..12 { g[i] += f[i]; } padd(&mut r, g, c * d); } }
    r
}
/// Quaternion product e_i e_j = sign e_k.
fn ham(i: usize, j: usize) -> (usize, i64) {
    if i == 0 || j == 0 { return (i + j, 1); }
    if i == j { return (0, -1); }
    (6 - i - j, if matches!((i, j), (1, 2) | (2, 3) | (3, 1)) { 1 } else { -1 })
}
/// First-order variation of p under q -> e_a q (left) or q -> q e_a (right) on one chord, times `s`.
fn vary(p: &Poly, chord: usize, a: usize, left: bool, s: i64, out: &mut Poly) {
    for (e, c) in p {
        for j in 0..4 {
            let (k, sign) = if left { ham(a, j) } else { ham(j, a) };
            // coordinate k of the variation receives sign * q_j
            let (jk, jj) = (4 * chord + k, 4 * chord + j);
            if e[jk] == 0 { continue; }
            let mut f = *e; f[jk] -= 1; f[jj] += 1;
            padd(out, f, s * sign * c * e[jk] as i64);
        }
    }
}
/// A generator is a list of (chord, left?, sign).
fn casimir(p: &Poly, gen: &[(usize, bool, i64)]) -> Poly {
    let mut total = Poly::new();
    for a in 1..4 {
        let mut once = Poly::new();
        for &(c, l, s) in gen { vary(p, c, a, l, s, &mut once); }
        for &(c, l, s) in gen { vary(&once, c, a, l, s, &mut total); }
    }
    total
}
fn is_multiple(p: &Poly, q: &Poly, m: i64) -> bool {
    let mut r = q.clone(); for (e, c) in p { padd(&mut r, *e, -m * c); } r.is_empty()
}

// ---------- f64 scalar functions ----------
fn zeta(n: usize, b: f64) -> f64 { // (b/2)^n sum_k (b/2)^{2k}/(k!(k+n+1)!)
    let x = b / 2.0; let mut t = 1.0; for k in 1..=n { t *= x / k as f64; } t /= (n + 1) as f64;
    let mut s = 0.0; for k in 0..60 { s += t; t *= x * x / ((k + 1) as f64 * (k + n + 2) as f64); } s
}
/// Unnormalized integral of q^m exp(s q0) over the unit quaternions.
fn moment(m: [usize; 4], s: f64) -> f64 {
    if m[1] % 2 + m[2] % 2 + m[3] % 2 > 0 { return 0.0; }
    let odd = |n: usize| { let mut r = 1.0; let mut i = n as i64 - 1; while i > 0 { r *= i as f64; i -= 2; } r };
    let mut total = 0.0; let mut coefficient = 1.0; // s^k/k!
    for k in 0..90usize {
        let m0 = m[0] + k;
        if m0 % 2 == 0 {
            let deg = m0 + m[1] + m[2] + m[3];
            let mut den = 1.0; let mut i = 4; while i <= deg + 2 { den *= i as f64; i += 2; }
            total += coefficient * odd(m0) * odd(m[1]) * odd(m[2]) * odd(m[3]) / den;
        }
        coefficient *= s / (k + 1) as f64;
    }
    total
}
struct Rng(u64);
impl Rng {
    fn next(&mut self) -> f64 { self.0 ^= self.0 << 13; self.0 ^= self.0 >> 7; self.0 ^= self.0 << 17; (self.0 >> 11) as f64 / 9007199254740992.0 }
    fn unit(&mut self) -> [f64; 4] {
        loop {
            let v: Vec<f64> = (0..4).map(|_| 2.0 * self.next() - 1.0).collect();
            let n: f64 = v.iter().map(|x| x * x).sum::<f64>();
            if n > 1e-4 && n < 1.0 { let r = n.sqrt(); return [v[0] / r, v[1] / r, v[2] / r, v[3] / r]; }
        }
    }
}
const EDGES: [(usize, usize); 6] = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)];
const INC: [[usize; 3]; 4] = [[0, 1, 2], [0, 3, 4], [1, 3, 5], [2, 4, 5]];
fn admissible(s: &[usize; 6]) -> bool {
    INC.iter().all(|r| { let t = s[r[0]] + s[r[1]] + s[r[2]]; t % 2 == 0 && r.iter().all(|&i| 2 * s[i] <= t) })
}
fn chord_sets() -> Vec<[usize; 3]> { // complements of the sixteen spanning trees
    let mut out = Vec::new();
    for m in 0u32..64 {
        if m.count_ones() != 3 { continue; }
        let tree: Vec<usize> = (0..6).filter(|i| m >> i & 1 == 1).collect();
        let mut root = [0usize, 1, 2, 3];
        let mut cyc = false;
        for &t in &tree { let (a, b) = EDGES[t]; if root[a] == root[b] { cyc = true; } let (x, y) = (root[a], root[b]); for r in root.iter_mut() { if *r == x { *r = y; } } }
        if !cyc { let c: Vec<usize> = (0..6).filter(|i| m >> i & 1 == 0).collect(); out.push([c[0], c[1], c[2]]); }
    }
    out
}
fn sup_square(s: &[usize; 6], chords: &[[usize; 3]]) -> f64 {
    let d = |i: usize| (s[i] + 1) as f64;
    let all: f64 = (0..6).map(d).product();
    chords.iter().map(|c| (d(c[0]) * d(c[1]) * d(c[2])).powi(2)).fold(all, f64::min)
}

fn main() {
    let dir = std::env::args().nth(1).expect("evidence directory");
    let read = |p: &str| fs::read_to_string(format!("{dir}/{p}")).unwrap();
    let mut t = Tally { pass: 0, fail: 0 };

    println!("== A. constants");
    let one = Rat::new(1, 1);
    let d = Rat::new(7116, 1_000_000);
    let row = read("YM-N38h/row-control.csv");
    let global: Vec<&str> = row.lines().find(|l| l.starts_with("11949/5000,global")).unwrap().split(',').collect();
    let (tail_up, mean_hi) = (Rat::parse(global[2]), Rat::parse(global[4]));
    t.check("registered tail upper < d", tail_up.lt(&d));
    t.check("global mean upper < 3/2", mean_hi.lt(&Rat::new(3, 2)));
    t.check("kernel floor 307147677/10^9 > 5d", d.mul(&Rat::new(5, 1)).lt(&Rat::new(307147677, 1_000_000_000)));
    let r8 = Rat::new(283, 100);
    t.check("8 < (283/100)^2, so 3 - sqrt 8 > 17/100", Rat::new(8, 1).lt(&r8.mul(&r8)));
    let shrink = one.sub(&d.mul(&Rat::new(17, 150)));
    let e = shrink.mul(&shrink).div(&Rat::new(8, 1));
    t.check("E = 155998076626561/1250000000000000", e.eq(&Rat::new(155998076626561, 1_250_000_000_000_000)));
    t.check("E < 124799/10^6 < 1/8", e.lt(&Rat::new(124799, 1_000_000)) && Rat::new(124799, 1_000_000).lt(&Rat::new(1, 8)));
    let diameter_ok = |v: &Rat, e: &Rat| { let w = v.mul(&one.sub(e)).sub(e); w.sign() > 0 && !w.mul(&w).lt(&e.mul(&one.add(e))) };
    let v = Rat::new(57069, 100_000);
    t.check("v(E) <= 57069/100000", diameter_ok(&v, &e));
    t.check("v(E) >  57068/100000 (the stated decimal is the least at this resolution)", !diameter_ok(&Rat::new(57068, 100_000), &e));
    let v2 = v.mul(&v); let q = v2.div(&one.sub(&v2));
    t.check("v^2/(1-v^2) = 3256870761/6743129239 < 483/1000", q.eq(&Rat::new(3256870761, 6743129239)) && q.lt(&Rat::new(483, 1000)));
    t.check("the same quotient exceeds 482/1000", Rat::new(482, 1000).lt(&q));
    let v0 = Rat::new(4, 7); let v02 = v0.mul(&v0);
    t.check("e = 1/8 alone gives v = 4/7 and q = 16/33", diameter_ok(&v0, &Rat::new(1, 8)) && v02.div(&one.sub(&v02)).eq(&Rat::new(16, 33)));
    println!("     E = {:.10}, v* = {:.5}, q* = {:.7}, 16/33 = {:.7}", e.f(), v.f(), q.f(), 16.0 / 33.0);
    println!("     1/sqrt 3 - v* = {:.6}; 1/sqrt 2 - v* = {:.6}", 1.0 / 3f64.sqrt() - v.f(), 0.5f64.sqrt() - v.f());

    println!("== B. features");
    let mut labels: Vec<[usize; 6]> = Vec::new(); let mut norms: Vec<Rat> = Vec::new();
    for l in read("YM-N38e/states.csv").lines().skip(1) {
        let f: Vec<&str> = l.split(',').collect();
        let v: Vec<usize> = f[1].chars().map(|c| c.to_digit(10).unwrap() as usize).collect();
        labels.push([v[0], v[1], v[2], v[3], v[4], v[5]]); norms.push(Rat::parse(f[2]));
    }
    let mut features: Vec<Poly> = vec![Poly::new(); labels.len()];
    for l in read("YM-N38e/features.csv").lines().skip(1) {
        let f: Vec<&str> = l.split(',').collect();
        let mut e = [0u8; 12]; for (i, c) in f[1].chars().enumerate() { e[i] = c.to_digit(16).unwrap() as u8; }
        assert!(f[3] == "0"); features[f[0].parse::<usize>().unwrap()].insert(e, f[2].parse().unwrap());
    }
    let mut all = Vec::new();
    for m in 0..729usize { let mut s = [0; 6]; let mut k = m; for i in (0..6).rev() { s[i] = k % 3; k /= 3; } if admissible(&s) { all.push(s); } }
    t.check("the admissible labelings with twice-spins at most two are exactly the 47 states", all.len() == 47 && all.iter().all(|s| labels.contains(s)) && labels.len() == 47);
    t.check("1838 Cartesian terms", features.iter().map(|p| p.len()).sum::<usize>() == 1838);
    let homogeneous = features.iter().zip(&labels).all(|(p, s)| p.keys().all(|e| (0..3).all(|c| (0..4).map(|i| e[4 * c + i] as usize).sum::<usize>() == s[3 + c])));
    t.check("homogeneous in each chord with degree equal to the rim label", homogeneous);
    let harmonic = features.iter().all(|p| (0..3).all(|c| {
        let mut r = Poly::new();
        for (e, k) in p { for i in 0..4 { let j = 4 * c + i; if e[j] >= 2 { let mut f = *e; f[j] -= 2; padd(&mut r, f, k * e[j] as i64 * (e[j] as i64 - 1)); } } }
        r.is_empty() }));
    t.check("harmonic in each chord, hence pure spin n/2 on each rim path", harmonic);
    let conj = features.iter().all(|p| (1..4).all(|a| { let mut r = Poly::new(); for c in 0..3 { vary(p, c, a, true, 1, &mut r); vary(p, c, a, false, -1, &mut r); } r.is_empty() }));
    t.check("invariant under common conjugation", conj);
    // Rim path matrices are the inverses of q1 (12), q2 (13), q3 (23). A radial link i moves the paths at vertex i.
    let gens: [Vec<(usize, bool, i64)>; 3] = [vec![(0, false, -1), (1, false, -1)], vec![(0, true, 1), (2, false, -1)], vec![(1, true, 1), (2, true, 1)]];
    for (v, g) in gens.iter().enumerate() {
        let ok = features.iter().zip(&labels).all(|(p, s)| { let n = s[v] as i64; is_multiple(p, &casimir(p, g), -n * (n + 2)) });
        t.check(&format!("radial Casimir at vertex {} equals -n(n+2) with the stated label", v + 1), ok);
    }
    let haar = |p: &Poly| -> (i128, i128) { // integral of p, each chord of fixed even degree
        let mut num = 0i128; let mut den = 1i128;
        for (e, c) in p {
            let mut term = *c as i128; let mut dd = 1i128;
            for k in 0..3 { let mut deg = 0; for i in 0..4 { let n = e[4 * k + i]; deg += n as i128; if n % 2 == 1 { term = 0; } let mut j = n as i128 - 1; while j > 0 { term *= j; j -= 2; } } let mut j = 4; while j <= deg + 2 { dd *= j; j += 2; } }
            num += term; den = dd;
        }
        (num, den)
    };
    let mut ok = true; let mut orth = true;
    for i in 0..47 { for j in i..47 {
        let (n, dd) = haar(&pmul(&features[i], &features[j]));
        if i == j { ok &= Rat::new(n, dd).eq(&norms[i]); } else { orth &= n == 0; }
    } }
    t.check("Haar norms equal the norm2 column", ok);
    t.check("all 1081 pairs of distinct states are orthogonal", orth);

    println!("== C. invariant dictionary");
    let mono = |terms: &[(&[usize], i64)]| { let mut p = Poly::new(); for (v, c) in terms { let mut e = [0u8; 12]; for &i in *v { e[i] += 1; } padd(&mut p, e, *c); } p };
    let dot = |i: usize, j: usize| { let mut p = Poly::new(); for k in 1..4 { let mut e = [0u8; 12]; e[4 * i + k] += 1; e[4 * j + k] += 1; padd(&mut p, e, 1); } p };
    let generators: Vec<Poly> = vec![mono(&[(&[0], 1)]), mono(&[(&[4], 1)]), mono(&[(&[8], 1)]), dot(0, 0), dot(0, 1), dot(0, 2), dot(1, 1), dot(1, 2), dot(2, 2),
        mono(&[(&[1, 6, 11], 1), (&[2, 7, 9], 1), (&[3, 5, 10], 1), (&[3, 6, 9], -1), (&[1, 7, 10], -1), (&[2, 5, 11], -1)])];
    let mut dictionary: Vec<Vec<([usize; 10], i64, i64)>> = vec![Vec::new(); 47];
    for l in read("YM-N38j/invariant-features.csv").lines().skip(1) {
        let f: Vec<&str> = l.split(',').collect();
        let mut e = [0usize; 10]; for i in 0..10 { e[i] = f[1 + i].parse().unwrap(); }
        let (n, dd) = match f[11].split_once('/') { Some((a, b)) => (a.parse().unwrap(), b.parse().unwrap()), None => (f[11].parse().unwrap(), 1i64) };
        dictionary[f[0].parse::<usize>().unwrap()].push((e, n, dd));
    }
    t.check("349 invariant terms", dictionary.iter().map(|v| v.len()).sum::<usize>() == 349);
    let expands = (0..47).all(|s| {
        let gcd = |mut a: i64, mut b: i64| { while b != 0 { let r = a % b; a = b; b = r; } a };
        let lcd = dictionary[s].iter().fold(1i64, |l, x| l / gcd(l, x.2) * x.2);
        let mut p = Poly::new();
        for (e, n, dd) in &dictionary[s] { let mut m = mono(&[(&[], n * (lcd / dd))]); for i in 0..10 { for _ in 0..e[i] { m = pmul(&m, &generators[i]); } } for (f, c) in m { padd(&mut p, f, c); } }
        let mut r = p; for (e, c) in &features[s] { padd(&mut r, *e, -c * lcd); } r.is_empty() });
    t.check("every dictionary expands to its feature, coefficient by coefficient", expands);

    println!("== D. quantities read as data (f64 with positive series)");
    let beta = 11949.0 / 5000.0;
    let a: Vec<f64> = (0..40).map(|n| zeta(n, beta) / zeta(0, beta)).collect();
    println!("     a_1..a_4 = {:.12} {:.12} {:.12} {:.12}", a[1], a[2], a[3], a[4]);
    let mut table: BTreeMap<[usize; 4], f64> = BTreeMap::new();
    let z = moment([0; 4], beta);
    let mut gram = vec![vec![0.0; 47]; 47];
    for i in 0..47 { for j in i..47 {
        let mut s = 0.0;
        for (e, c) in pmul(&features[i], &features[j]) {
            let mut v = c as f64;
            for k in 0..3 { let m = [e[4 * k] as usize, e[4 * k + 1] as usize, e[4 * k + 2] as usize, e[4 * k + 3] as usize]; v *= *table.entry(m).or_insert_with(|| moment(m, beta) / z); }
            s += v;
        }
        gram[i][j] = s; gram[j][i] = s;
    } }
    let mut worst = 0.0f64; let mut seen = 0; let mut width = 0.0f64;
    for l in read("YM-N39d/gram.csv").lines().skip(1) {
        let f: Vec<&str> = l.split(',').collect(); if f[0] != "11949/5000" { continue; }
        let (i, j): (usize, usize) = (f[1].parse().unwrap(), f[2].parse().unwrap());
        let (lo, hi) = (parse_f(f[3]), parse_f(f[4])); seen += 1; width = width.max(hi - lo);
        worst = worst.max((lo - gram[i][j]).max(gram[i][j] - hi));
    }
    println!("     Gram rows {seen}, largest width {width:.2e}, largest distance outside the interval {worst:.2e}");
    t.check("the Gram at density prod exp(beta tau)/Z agrees with N39d within 1e-13", seen == 1128 && worst < 1e-13);
    let chords = chord_sets();
    t.check("sixteen spanning trees", chords.len() == 16);
    let c_label = |s: &[usize; 6]| a[s[0]] * a[s[1]] * a[s[2]] * (a[s[3]] * a[s[4]] * a[s[5]]).powi(2);
    let winf = (3.0 * beta).exp() / z.powi(3);
    let mut omitted = 0.0;
    for m in 0..8usize.pow(6) {
        let mut s = [0; 6]; let mut k = m; for i in 0..6 { s[i] = k % 8; k /= 8; }
        if *s.iter().max().unwrap() <= 2 || !admissible(&s) { continue; }
        omitted += sup_square(&s, &chords) * c_label(&s).powi(2);
    }
    let sum = |p: i32| (0..38).map(|n| (n + 1) as f64 * a[n].powi(p)).sum::<f64>();
    let rest = |p: i32| (8..38).map(|n| (n + 1) as f64 * a[n].powi(p)).sum::<f64>();
    let union = 3.0 * rest(2) * sum(2).powi(2) * sum(4).powi(3) + 3.0 * rest(4) * sum(2).powi(3) * sum(4).powi(2);
    let delta = (winf * (omitted + union)).sqrt();
    println!("     sup density {winf:.6}, omitted-spin L2 tail {delta:.12}, registered {:.12}", tail_up.f());
    t.check("omitted-spin tail <= registered upper < d", delta <= tail_up.f() + 1e-12);
    let ci: Vec<f64> = (0..47).map(|i| c_label(&labels[i]) / norms[i].f()).collect();
    let mean_up = 1.0 + (1..47).map(|i| ci[i] * gram[0][i].abs() * (norms[i].f() * sup_square(&labels[i], &chords)).sqrt()).sum::<f64>() + delta;
    println!("     row mean upper {mean_up:.12}, registered {:.12}", mean_hi.f());
    // The registered union tail uses factorial majorants of the Bessel ratios; compare the parts without the tail.
    t.check("row mean upper without its tail reproduced to 1e-12", ((mean_up - delta) - (mean_hi.f() - tail_up.f())).abs() < 1e-12);
    t.check("row mean upper <= registered upper", mean_up <= mean_hi.f());

    // P in Cartesian variables and in the variables (a1,a2,a3,b12,b13,b23,sign) of the cover.
    let eval = |p: &Poly, x: &[f64; 12]| p.iter().map(|(e, c)| { let mut v = *c as f64; for i in 0..12 { for _ in 0..e[i] { v *= x[i]; } } v }).sum::<f64>();
    let dval = 0.007116;
    let row = |f: &[f64]| { let u: f64 = (0..47).map(|i| ci[i] * gram[0][i] * f[i]).sum(); let mut second = 0.0; for i in 0..47 { for j in 0..47 { second += ci[i] * ci[j] * gram[i][j] * f[i] * f[j]; } } (u, second - u * u) };
    let mut rng = Rng(0x9e3779b97f4a7c15); let mut gap = 0.0f64; let mut supfail = 0; let mut least = f64::MAX; let mut largest = 0.0f64; let mut mask = [0usize; 2];
    for trial in 0..20000 {
        let mut x = [0.0; 12];
        for c in 0..3 { let mut u = rng.unit(); if trial % 7 == c { u = [1.0, 0.0, 0.0, 0.0]; } if trial % 11 == 0 { u[3] = 0.0; let n = u.iter().map(|y| y * y).sum::<f64>().sqrt(); for y in u.iter_mut() { *y /= n; } } x[4 * c..4 * c + 4].copy_from_slice(&u); }
        let f: Vec<f64> = features.iter().map(|p| eval(p, &x)).collect();
        for i in 0..47 { if f[i] * f[i] > norms[i].f() * sup_square(&labels[i], &chords) * (1.0 + 1e-12) { supfail += 1; } }
        // invariant variables; an arbitrary unit vector replaces a zero imaginary part
        let av = [x[0], x[4], x[8]]; let mut unit = [[0.0; 3]; 3]; let mut r = [0.0; 3];
        for c in 0..3 { let w = [x[4 * c + 1], x[4 * c + 2], x[4 * c + 3]]; let n = (w[0] * w[0] + w[1] * w[1] + w[2] * w[2]).sqrt(); r[c] = (1.0 - av[c] * av[c]).max(0.0).sqrt(); unit[c] = if n > 0.0 { [w[0] / n, w[1] / n, w[2] / n] } else { [0.0, 0.0, 1.0] }; }
        let dt = |i: usize, j: usize| unit[i][0] * unit[j][0] + unit[i][1] * unit[j][1] + unit[i][2] * unit[j][2];
        let (b12, b13, b23) = (dt(0, 1), dt(0, 2), dt(1, 2));
        let det = unit[0][0] * (unit[1][1] * unit[2][2] - unit[1][2] * unit[2][1]) - unit[0][1] * (unit[1][0] * unit[2][2] - unit[1][2] * unit[2][0]) + unit[0][2] * (unit[1][0] * unit[2][1] - unit[1][1] * unit[2][0]);
        let sign = if det < 0.0 { mask[1] += 1; -1.0 } else { mask[0] += 1; 1.0 };
        let big_d = (1.0 + 2.0 * b12 * b13 * b23 - b12 * b12 - b13 * b13 - b23 * b23).max(0.0);
        let gen = [av[0], av[1], av[2], r[0] * r[0], r[0] * r[1] * b12, r[0] * r[2] * b13, r[1] * r[1], r[1] * r[2] * b23, r[2] * r[2], sign * r[0] * r[1] * r[2] * big_d.sqrt()];
        let g: Vec<f64> = dictionary.iter().map(|w| w.iter().map(|(e, n, dd)| { let mut v = *n as f64 / *dd as f64; for i in 0..10 { v *= gen[i].powi(e[i] as i32); } v }).sum()).collect();
        let (u1, v1) = row(&f); let (u2, v2) = row(&g);
        let p1 = (u1 - 4.0 * dval).powi(2) - 8.0 * v1; let p2 = (u2 - 4.0 * dval).powi(2) - 8.0 * v2;
        gap = gap.max((p1 - p2).abs()); least = least.min(p1); largest = largest.max(v1 / (u1 * u1));
    }
    println!("     20000 configurations: chart counts {:?}, largest difference of P between the two forms {gap:.2e}", mask);
    println!("     least sampled P {least:.6}, largest sampled truncated ratio V/u^2 {largest:.6}");
    t.check("P agrees in the Cartesian and the invariant variables on both charts", gap < 1e-7 && mask[0] > 1000 && mask[1] > 1000);
    t.check("spin-network supremum bounds hold on the sample", supfail == 0);
    t.check("P is positive on the sample", least > 0.0);
    println!("== E. the recorded cover: partition only, and P at the box centers");
    let cover = read("YM-N38ja/cover-primary.json");
    let list = |key: &str| -> Vec<String> { let i = cover.find(&format!("\"{key}\":[")).unwrap() + key.len() + 4; let mut depth = 1; let mut j = i; let b = cover.as_bytes(); while depth > 0 { if b[j] == b'[' { depth += 1 } if b[j] == b']' { depth -= 1 } j += 1; } let body = &cover[i..j - 1]; if body.is_empty() { Vec::new() } else { body.trim_matches(|c| c == '[' || c == ']').split("],[").map(|x| x.to_string()).collect() } };
    let leaves = list("passed");
    t.check("470 leaves; no exterior, stopped or pending entry", leaves.len() == 470 && list("exterior").is_empty() && list("depth_stop").is_empty() && list("pending").is_empty());
    let mut paths: [Vec<String>; 2] = [Vec::new(), Vec::new()]; let mut least_leaf = f64::MAX; let mut centers = 0; let mut below = 0; let q80 = 2f64.powi(80);
    for l in &leaves {
        let f: Vec<&str> = l.split(',').collect(); let m: usize = f[0].trim().parse().unwrap(); let path = f[1].trim().trim_matches('"').to_string();
        let best = Big::parse(f[2].trim()); let value = Rat { n: best.clone(), d: Big::new(1) }.f() / q80;
        if best.sign() <= 0 { below += 1000; } least_leaf = least_leaf.min(value);
        let mut b = [(-1.0f64, 1.0f64); 6];
        for bit in path.chars() { let mut i = 0; for j in 1..6 { if b[j].1 - b[j].0 > b[i].1 - b[i].0 { i = j; } } let mid = (b[i].0 + b[i].1) / 2.0; if bit == '0' { b[i].1 = mid } else { b[i].0 = mid } }
        let c: Vec<f64> = b.iter().map(|x| (x.0 + x.1) / 2.0).collect();
        let dd = 1.0 + 2.0 * c[3] * c[4] * c[5] - c[3] * c[3] - c[4] * c[4] - c[5] * c[5];
        if dd >= 0.0 {
            centers += 1; let r: Vec<f64> = (0..3).map(|i| (1.0 - c[i] * c[i]).sqrt()).collect(); let s = if m == 1 { -1.0 } else { 1.0 };
            let gen = [c[0], c[1], c[2], r[0] * r[0], r[0] * r[1] * c[3], r[0] * r[2] * c[4], r[1] * r[1], r[1] * r[2] * c[5], r[2] * r[2], s * r[0] * r[1] * r[2] * dd.sqrt()];
            let g: Vec<f64> = dictionary.iter().map(|w| w.iter().map(|(e, n, k)| { let mut v = *n as f64 / *k as f64; for i in 0..10 { v *= gen[i].powi(e[i] as i32); } v }).sum()).collect();
            let (u, v) = row(&g); if (u - 4.0 * dval).powi(2) - 8.0 * v < value { below += 1; }
        }
        paths[m].push(path);
    }
    let complete = paths.iter().all(|v| { let depth = v.iter().map(|p| p.len()).max().unwrap(); let kraft: u64 = v.iter().map(|p| 1u64 << (depth - p.len())).sum(); let mut w = v.clone(); w.sort(); kraft == 1u64 << depth && w.windows(2).all(|x| !x[1].starts_with(x[0].as_str())) });
    println!("     leaves per chart {} and {}, least recorded lower bound {least_leaf:.9}, centers in the domain {centers}", paths[0].len(), paths[1].len());
    t.check("both charts: the leaves are prefix-free with Kraft sum one, a complete partition of the root box", complete);
    t.check("every recorded lower bound is positive and at most P at the box center", below == 0);
    println!("checks passed {}, failed {}", t.pass, t.fail);
}
