//! YM-R103r: independent exact checks of the decisive numbers in YM-R103.
//!
//! A. The sufficient coupling window of condition (1), enclosed in exact rational
//!    arithmetic; a certified point just inside it; and the exact trade-off between
//!    the size of bB and the gap bound (2).
//! B. The cluster constants D = 32768 and d = 14: d^2 x < 1 and (d+1) S < 1,
//!    with x = 32 e / D, using a rational enclosure of Euler's number.
//! C. Geometry: the equal-time co-plaquette degree of a link on periodic cubic
//!    tori, the girth of the spatial torus, and connected cell-set counts through
//!    a fixed cell compared with the bound d^(2(k-1)).
//! D. The gauge-averaging lemma behind the factor four, tested for finite
//!    non-abelian subgroups of SU(2) (quaternion group Q8 and binary tetrahedral
//!    group 2T, both constructed explicitly), with Z2 = {+1, -1} as the abelian
//!    contrast: exact dimensions of the gauge-invariant subspace carrying the
//!    excitation projection Q on a prescribed link set and P elsewhere.
//!
//! All arithmetic is exact (big rationals, or checked 128-bit integers); the only
//! floating-point numbers printed are labeled as such and decide nothing.

use num_bigint::BigInt;
use num_rational::BigRational;
use num_traits::{One, Signed, ToPrimitive, Zero};
use std::collections::HashMap;

type Q = BigRational;

fn qi(n: i64) -> Q {
    Q::from_integer(BigInt::from(n))
}

fn qr(n: i64, d: i64) -> Q {
    Q::new(BigInt::from(n), BigInt::from(d))
}

fn two_pow_neg(k: usize) -> Q {
    Q::new(BigInt::one(), BigInt::one() << k)
}

fn ten_pow(k: i64) -> Q {
    let p = num_traits::pow(BigInt::from(10), k.unsigned_abs() as usize);
    if k >= 0 {
        Q::from_integer(p)
    } else {
        Q::new(BigInt::one(), p)
    }
}

/// Closed rational interval [lo, hi].
#[derive(Clone, Debug)]
struct Iv {
    lo: Q,
    hi: Q,
}

/// ln 2 = 2 artanh(1/3) = 2 sum_{k>=0} 3^{-(2k+1)}/(2k+1); the tail after n terms
/// is at most 2 * 3^{-(2n+1)}/(2n+1) * 9/8.
fn ln2() -> Iv {
    let n: i64 = 45;
    let ninth = qr(1, 9);
    let mut p = qr(1, 3);
    let mut s = Q::zero();
    for k in 0..n {
        s += &p / qi(2 * k + 1);
        p = &p * &ninth;
    }
    let lo = qi(2) * &s;
    let tail = qi(2) * &p / qi(2 * n + 1) * qr(9, 8);
    let hi = &lo + tail;
    Iv { lo, hi }
}

/// e = sum 1/k!; after n terms the tail is at most 2/(n+1)!.
fn euler() -> Iv {
    let n: i64 = 40;
    let mut term = Q::one();
    let mut s = Q::one();
    for k in 1..=n {
        term = term / qi(k);
        s += &term;
    }
    let tail = qi(2) * &term / qi(n + 1);
    Iv {
        lo: s.clone(),
        hi: s + tail,
    }
}

/// For 0 < x < 1: x - x^2/2 <= ln(1+x) <= x - x^2/2 + x^3/3.
fn ln1p_small(x: &Q) -> Iv {
    assert!(x.is_positive() && x < &Q::one());
    let x2 = x * x;
    let x3 = &x2 * x;
    let lo = x - &x2 / qi(2);
    let hi = &lo + &x3 / qi(3);
    Iv { lo, hi }
}

/// Scientific notation with `digits` significant digits, rounded down or up.
fn sci(r: &Q, digits: usize, up: bool) -> String {
    assert!(r.is_positive());
    let bits = r.numer().bits() as i64 - r.denom().bits() as i64;
    let mut e = ((bits as f64) * std::f64::consts::LOG10_2).floor() as i64;
    while r >= &ten_pow(e + 1) {
        e += 1;
    }
    while r < &ten_pow(e) {
        e -= 1;
    }
    let m = r * ten_pow(digits as i64 - 1 - e);
    let int = if up { m.ceil() } else { m.floor() }.to_integer();
    let mut s = int.to_string();
    if s.len() > digits {
        e += 1;
        s.truncate(digits);
    }
    format!("{}.{}e{}", &s[..1], &s[1..], e)
}

fn approx_ln(r: &Q) -> f64 {
    // floating, for illustration only: ln r from bit lengths and a mantissa
    let nb = r.numer().bits() as i64;
    let db = r.denom().bits() as i64;
    let shift = nb - db;
    let scaled = if shift >= 0 {
        r / Q::from_integer(BigInt::one() << (shift as usize))
    } else {
        r * Q::from_integer(BigInt::one() << ((-shift) as usize))
    };
    scaled.to_f64().unwrap().ln() + (shift as f64) * std::f64::consts::LN_2
}

// ---------------------------------------------------------------------------
// A. The coupling window
// ---------------------------------------------------------------------------

fn part_a() {
    println!("== A. Sufficient coupling window of condition (1) ==");
    let l2 = ln2();
    println!(
        "ln 2 in [{}, {}]",
        sci(&l2.lo, 30, false),
        sci(&l2.hi, 30, true)
    );
    // D = 2^15, log D = 15 ln 2, D^{-4} = 2^{-60}.
    let a: usize = 15;
    let ln_d = Iv {
        lo: qi(a as i64) * &l2.lo,
        hi: qi(a as i64) * &l2.hi,
    };
    let x = two_pow_neg(4 * a);
    let lp = ln1p_small(&x);
    let three_halves = qr(3, 2);
    // Endpoint c* = (3/2) ln(1 + D^{-4}) / ln D  (= log_2(1 + 2^{-60}) / 10).
    let c_lo = &three_halves * &lp.lo / &ln_d.hi;
    let c_hi = &three_halves * &lp.hi / &ln_d.lo;
    println!(
        "window endpoint c* = (3/2) ln(1+D^-4)/ln D in [{}, {}]",
        sci(&c_lo, 15, false),
        sci(&c_hi, 15, true)
    );
    let claim_lo = qi(1_251_335) * ten_pow(-25);
    let claim_hi = qi(1_251_345) * ten_pow(-25);
    assert!(c_lo >= claim_lo && c_hi < claim_hi);
    println!("  rounds to 1.25134e-19 as stated in the note: ok");
    assert!(c_hi < qr(1, 256));
    println!("  c* < 1/256 (YM-R98c uniqueness range): ok");

    // A certified point just inside: u = 15 ln2_hi + 1e-7 > ln D,
    // e^{-4u} = 2^{-60} e^{-4 Delta}, Delta = u - ln D <= Delta_hi, e^{-t} >= 1 - t.
    let u = qi(a as i64) * &l2.hi + ten_pow(-7);
    let delta_hi = &u - qi(a as i64) * &l2.lo;
    assert!(qi(4) * &delta_hi < Q::one());
    let y_lo = &x * (Q::one() - qi(4) * &delta_hi);
    let lp_lo = &y_lo - &y_lo * &y_lo / qi(2);
    let bb_in = &three_halves * &lp_lo / &u;
    assert!(bb_in.is_positive() && bb_in < c_lo);
    let rel = (&c_lo - &bb_in) / &c_lo;
    let bg_hi = qi(6) * &delta_hi / &u;
    println!(
        "certified interior point: eT = u = 15*ln2_hi + 1e-7 satisfies (1) for bB <= {} (relative distance to c* below {})",
        sci(&bb_in, 12, false),
        sci(&rel, 3, true)
    );
    println!(
        "  there B*g(T) = 6(1 - ln D/u) <= {}: the bound (2) degenerates at the end of the window",
        sci(&bg_hi, 4, true)
    );

    // Exact trade-off: with u = rho ln D and p = 4 rho * 15 = 60 rho an integer,
    // e^{-4u} = 2^{-p} exactly, condition (1) holds iff
    //   bB <= c(p) = (3/2) ln(1 + 2^{-p}) / u = 6 ln(1 + 2^{-p}) / (p ln 2),
    // and then B g(T) = 6 (1 - 60/p). By monotonicity c(p) is the largest bB at
    // which (1)-(2) certify B*Delta >= 6(1 - 60/p).
    println!();
    println!("exact trade-off: (1)-(2) certify B*Delta >= 6(1 - 60/p) iff bB <= c(p) = 6 ln(1+2^-p)/(p ln 2)");
    println!(
        "{:>6} {:>12} {:>26} {:>26} {:>22}",
        "p", "B*g", "c(p) lower", "c(p) upper", "(6-B*g)*ln(1/c) [float]"
    );
    let marks: [(i64, &str); 8] = [
        (60, "window end"),
        (62, "beats YM-R98 log2/6 and YM-R98c log2/4"),
        (80, "equals free single-edge rate 3/2"),
        (120, "half the free plaquette value"),
        (240, ""),
        (600, ""),
        (6000, ""),
        (60000, ""),
    ];
    for (p, note) in marks.iter() {
        let p = *p;
        let xp = two_pow_neg(p as usize);
        let lpp = ln1p_small(&xp);
        let lo = qi(6) * &lpp.lo / (qi(p) * &l2.hi);
        let hi = qi(6) * &lpp.hi / (qi(p) * &l2.lo);
        let bg = qi(6) * (Q::one() - qr(60, p));
        let lnc = -approx_ln(&lo);
        let six_minus = (qi(6) - &bg).to_f64().unwrap();
        println!(
            "{:>6} {:>12} {:>26} {:>26} {:>22.3}   {}",
            p,
            format!("{:.6}", bg.to_f64().unwrap()),
            sci(&lo, 8, false),
            sci(&hi, 8, true),
            six_minus * lnc,
            note
        );
    }
    // R98 rate log(2)/6 = 0.1155..., R98c rate log(2)/4 = 0.1733...: B g at p = 62 is 6/31.
    let bg62 = qr(6, 31);
    assert!(bg62 > qr(1733, 10000) && bg62 > qr(1156, 10000));
    assert!(qr(1733, 10000) > l2.hi.clone() / qi(4) - qr(1, 10000));
    println!("  (6 - B*g) ln(1/c) tends to 360 ln 2 = 249.53: the approach to 6 is only logarithmic in 1/(bB)");
    println!();
}

// ---------------------------------------------------------------------------
// B. Cluster constants
// ---------------------------------------------------------------------------

fn part_b() {
    println!("== B. Cluster constants (D = 32768, d = 14) ==");
    let e = euler();
    println!("e in [{}, {}]", sci(&e.lo, 25, false), sci(&e.hi, 25, true));
    let d: i64 = 14;
    let big_d = qi(32768);
    let cases: [(&str, Q); 2] = [("e (rational upper bound)", e.hi.clone()), ("11/4 (author's bound)", qr(11, 4))];
    for (name, eu) in cases.iter() {
        let x = qi(32) * eu / &big_d;
        let dx = qi(d * d) * &x;
        assert!(dx < Q::one());
        let s = &x / (Q::one() - &dx);
        let kp = qi(d + 1) * &s;
        assert!(kp < Q::one());
        println!(
            "  with {}: d^2 x = {} < 1, S <= {}, (d+1) S <= {} < 1",
            name,
            sci(&dx, 6, true),
            sci(&s, 6, true),
            sci(&kp, 6, true)
        );
        if *name == "11/4 (author's bound)" {
            assert_eq!(kp, qr(33, 388));
            println!("    equals the author's 33/388 exactly");
        }
    }
    // Smallest D for which the same counting closes: x (d^2 + d + 1) <= 1.
    let dmin32 = qi(32) * &e.hi * qi(d * d + d + 1);
    let dmin16 = qi(16) * &e.hi * qi(d * d + d + 1);
    println!(
        "  observation: the argument closes for D >= 32 e (d^2+d+1) <= {}; with the sharper pattern count 16^m (boundary bits <= m) for D >= {}",
        sci(&dmin32, 6, true),
        sci(&dmin16, 6, true)
    );
    println!();
}

// ---------------------------------------------------------------------------
// C. Geometry
// ---------------------------------------------------------------------------

struct Torus {
    l: usize,
}

impl Torus {
    fn n_sites(&self) -> usize {
        self.l * self.l * self.l
    }
    fn n_links(&self) -> usize {
        3 * self.n_sites()
    }
    fn coords(&self, s: usize) -> [usize; 3] {
        let l = self.l;
        [s % l, (s / l) % l, s / (l * l)]
    }
    fn site(&self, c: [usize; 3]) -> usize {
        let l = self.l;
        c[0] + l * (c[1] + l * c[2])
    }
    fn shift(&self, s: usize, dir: usize, step: i64) -> usize {
        let l = self.l as i64;
        let mut c = self.coords(s);
        c[dir] = ((c[dir] as i64 + step).rem_euclid(l)) as usize;
        self.site(c)
    }
    fn link(&self, s: usize, dir: usize) -> usize {
        3 * s + dir
    }
    fn ends(&self, e: usize) -> (usize, usize) {
        let s = e / 3;
        let d = e % 3;
        (s, self.shift(s, d, 1))
    }
    fn plaquette(&self, s: usize, mu: usize, nu: usize) -> [usize; 4] {
        [
            self.link(s, mu),
            self.link(self.shift(s, mu, 1), nu),
            self.link(self.shift(s, nu, 1), mu),
            self.link(s, nu),
        ]
    }
    fn plaquettes(&self) -> Vec<[usize; 4]> {
        let mut out = Vec::new();
        for s in 0..self.n_sites() {
            for mu in 0..3 {
                for nu in (mu + 1)..3 {
                    out.push(self.plaquette(s, mu, nu));
                }
            }
        }
        out
    }
    /// Equal-time co-plaquette neighbors of each link (distinct, excluding itself).
    fn coplaquette(&self) -> Vec<Vec<usize>> {
        let mut nb: Vec<Vec<usize>> = vec![Vec::new(); self.n_links()];
        for p in self.plaquettes() {
            for &a in p.iter() {
                for &b in p.iter() {
                    if a != b {
                        nb[a].push(b);
                    }
                }
            }
        }
        for v in nb.iter_mut() {
            v.sort();
            v.dedup();
        }
        nb
    }
    /// Girth of the spatial torus as a multigraph (edges = links).
    fn girth(&self) -> usize {
        let n = self.n_sites();
        let mut adj: Vec<Vec<(usize, usize)>> = vec![Vec::new(); n];
        for e in 0..self.n_links() {
            let (a, b) = self.ends(e);
            adj[a].push((b, e));
            adj[b].push((a, e));
        }
        let mut best = usize::MAX;
        for root in 0..n {
            let mut dist = vec![usize::MAX; n];
            let mut parent = vec![usize::MAX; n];
            let mut queue = std::collections::VecDeque::new();
            dist[root] = 0;
            queue.push_back(root);
            while let Some(v) = queue.pop_front() {
                for &(w, e) in adj[v].iter() {
                    if e == parent[v] {
                        continue;
                    }
                    if dist[w] == usize::MAX {
                        dist[w] = dist[v] + 1;
                        parent[w] = e;
                        queue.push_back(w);
                    } else {
                        best = best.min(dist[v] + dist[w] + 1);
                    }
                }
            }
        }
        best
    }
}

/// Enumerate every connected vertex set of size <= kmax containing `root`, each
/// exactly once (Redelmeier's method without the translation restriction).
fn enumerate_connected<F: FnMut(&[usize])>(nbrs: &[Vec<usize>], root: usize, kmax: usize, f: &mut F) {
    let mut seen = vec![false; nbrs.len()];
    seen[root] = true;
    let mut current = Vec::new();
    rec(nbrs, vec![root], kmax, &mut seen, &mut current, f);
}

fn rec<F: FnMut(&[usize])>(
    nbrs: &[Vec<usize>],
    mut untried: Vec<usize>,
    kmax: usize,
    seen: &mut Vec<bool>,
    current: &mut Vec<usize>,
    f: &mut F,
) {
    while let Some(v) = untried.pop() {
        current.push(v);
        f(current);
        if current.len() < kmax {
            let mut next = untried.clone();
            let mut added = Vec::new();
            for &w in nbrs[v].iter() {
                if !seen[w] {
                    seen[w] = true;
                    added.push(w);
                    next.push(w);
                }
            }
            rec(nbrs, next, kmax, seen, current, f);
            for w in added {
                seen[w] = false;
            }
        }
        current.pop();
    }
}

fn part_c() {
    println!("== C. Cell-graph geometry on periodic cubic tori ==");
    for l in 2..=6 {
        let t = Torus { l };
        let nb = t.coplaquette();
        let mut hist: HashMap<usize, usize> = HashMap::new();
        for v in nb.iter() {
            *hist.entry(v.len()).or_insert(0) += 1;
        }
        let mut keys: Vec<_> = hist.keys().cloned().collect();
        keys.sort();
        let degs: Vec<String> = keys.iter().map(|k| format!("{} links have {}", hist[k], k)).collect();
        println!(
            "  L = {}: equal-time co-plaquette neighbors: {}; spatial girth = {}",
            l,
            degs.join(", "),
            t.girth()
        );
        if l >= 3 {
            assert!(hist.len() == 1 && hist.contains_key(&12));
        }
        if l >= 4 {
            assert_eq!(t.girth(), 4);
        }
    }
    println!("  hence d = 12 + 2 = 14 for every L >= 3, and every cycle has length >= 4 exactly when L >= 4 (girth 3 at L = 3)");

    // Connected cell sets through a fixed cell: L = 6, 13 slabs, root in the middle.
    let l = 6;
    let kmax = 6;
    let nt = 2 * kmax + 1;
    let t = Torus { l };
    let co = t.coplaquette();
    let nl = t.n_links();
    let mut cells: Vec<Vec<usize>> = vec![Vec::new(); nl * nt];
    for time in 0..nt {
        for e in 0..nl {
            let id = time * nl + e;
            for &f in co[e].iter() {
                cells[id].push(time * nl + f);
            }
            if time > 0 {
                cells[id].push((time - 1) * nl + e);
            }
            if time + 1 < nt {
                cells[id].push((time + 1) * nl + e);
            }
        }
    }
    let root = kmax * nl;
    assert_eq!(cells[root].len(), 14);
    let mut counts = vec![0u64; kmax + 1];
    enumerate_connected(&cells, root, kmax, &mut |s: &[usize]| counts[s.len()] += 1);
    println!("  connected cell sets through a fixed cell (L = 6, interior slab):");
    for k in 1..=kmax {
        let bound = 196u64.pow((k - 1) as u32);
        assert!(counts[k] <= bound);
        println!(
            "    k = {}: {:>10}   bound d^(2(k-1)) = {:>14}   ratio {:.3e}",
            k,
            counts[k],
            bound,
            counts[k] as f64 / bound as f64
        );
    }
    println!();
}

// ---------------------------------------------------------------------------
// D. Finite subgroups of SU(2) and the gauge-averaging lemma
// ---------------------------------------------------------------------------

/// Unit quaternion with doubled integer coordinates: (a + b i + c j + d k)/2.
type Quat = [i64; 4];

fn qmul(p: &Quat, q: &Quat) -> Quat {
    let r = [
        p[0] * q[0] - p[1] * q[1] - p[2] * q[2] - p[3] * q[3],
        p[0] * q[1] + p[1] * q[0] + p[2] * q[3] - p[3] * q[2],
        p[0] * q[2] - p[1] * q[3] + p[2] * q[0] + p[3] * q[1],
        p[0] * q[3] + p[1] * q[2] - p[2] * q[1] + p[3] * q[0],
    ];
    for x in r.iter() {
        assert!(x % 2 == 0);
    }
    [r[0] / 2, r[1] / 2, r[2] / 2, r[3] / 2]
}

fn qinv(p: &Quat) -> Quat {
    [p[0], -p[1], -p[2], -p[3]]
}

struct Group {
    name: &'static str,
    order: i128,
    class_sizes: Vec<i128>,
}

fn build_group(name: &'static str, elems: Vec<Quat>) -> Group {
    let n = elems.len();
    let index: HashMap<Quat, usize> = elems.iter().cloned().enumerate().map(|(i, g)| (g, i)).collect();
    assert_eq!(index.len(), n);
    for g in elems.iter() {
        assert_eq!(g.iter().map(|x| x * x).sum::<i64>(), 4);
        for h in elems.iter() {
            assert!(index.contains_key(&qmul(g, h)), "{} not closed", name);
        }
    }
    let mut class_of = vec![usize::MAX; n];
    let mut sizes = Vec::new();
    for i in 0..n {
        if class_of[i] != usize::MAX {
            continue;
        }
        let c = sizes.len();
        let mut size = 0;
        for h in elems.iter() {
            let conj = qmul(&qmul(h, &elems[i]), &qinv(h));
            let j = index[&conj];
            if class_of[j] == usize::MAX {
                class_of[j] = c;
                size += 1;
            }
        }
        sizes.push(size as i128);
    }
    Group {
        name,
        order: n as i128,
        class_sizes: sizes,
    }
}

fn groups() -> Vec<Group> {
    let mut z2 = Vec::new();
    for s in [2, -2] {
        z2.push([s, 0, 0, 0]);
    }
    let mut q8 = Vec::new();
    for k in 0..4 {
        for s in [2, -2] {
            let mut g = [0; 4];
            g[k] = s;
            q8.push(g);
        }
    }
    let mut t2 = q8.clone();
    for a in [1, -1] {
        for b in [1, -1] {
            for c in [1, -1] {
                for d in [1, -1] {
                    t2.push([a, b, c, d]);
                }
            }
        }
    }
    vec![
        build_group("Z2", z2),
        build_group("Q8", q8),
        build_group("2T", t2),
    ]
}

/// dim of the G^V-invariant subspace of (tensor over e in E of L^2_0(G)), where the
/// site group acts on a link by f(U) -> f(g_s^{-1} U g_t). By the character formula
/// it is |G|^{-|V|} sum over class assignments c of prod_v |K_{c_v}|
/// prod_{(s,t)} ([c_s = c_t] |G|/|K_{c_s}| - 1).
fn inv_dim(g: &Group, nv: usize, edges: &[(usize, usize)]) -> i128 {
    let nc = g.class_sizes.len();
    let w = |a: usize, b: usize| -> i128 {
        if a == b {
            g.order / g.class_sizes[a] - 1
        } else {
            -1
        }
    };
    let mut assign = vec![0usize; nv];
    let mut total: i128 = 0;
    'outer: loop {
        let mut term: i128 = 1;
        for v in 0..nv {
            term = term.checked_mul(g.class_sizes[assign[v]]).unwrap();
        }
        for &(s, t) in edges.iter() {
            term = term.checked_mul(w(assign[s], assign[t])).unwrap();
            if term == 0 {
                break;
            }
        }
        total = total.checked_add(term).unwrap();
        let mut i = 0;
        loop {
            if i == nv {
                break 'outer;
            }
            assign[i] += 1;
            if assign[i] < nc {
                break;
            }
            assign[i] = 0;
            i += 1;
        }
    }
    let denom = g.order.checked_pow(nv as u32).unwrap();
    assert!(total % denom == 0, "non-integral dimension");
    total / denom
}

/// Relabel the endpoints of a link set; return (vertex count, edges, has a degree-one vertex).
fn link_graph(t: &Torus, links: &[usize]) -> (usize, Vec<(usize, usize)>, bool) {
    let mut ids: HashMap<usize, usize> = HashMap::new();
    let mut edges = Vec::new();
    let mut deg: Vec<usize> = Vec::new();
    for &e in links.iter() {
        let (a, b) = t.ends(e);
        let mut id = |s: usize, deg: &mut Vec<usize>| -> usize {
            let n = ids.len();
            let k = *ids.entry(s).or_insert(n);
            if k == deg.len() {
                deg.push(0);
            }
            k
        };
        let ia = id(a, &mut deg);
        let ib = id(b, &mut deg);
        deg[ia] += 1;
        deg[ib] += 1;
        edges.push((ia, ib));
    }
    let leaf = deg.iter().any(|&d| d == 1);
    (ids.len(), edges, leaf)
}

fn part_d() {
    println!("== D. Gauge-averaging lemma for finite subgroups of SU(2) ==");
    let gs = groups();
    for g in gs.iter() {
        println!(
            "  {}: order {}, {} classes, class sizes {:?}",
            g.name,
            g.order,
            g.class_sizes.len(),
            g.class_sizes
        );
        // Leaf identity: sum_c |K_c| w(c, c') = 0 for every class c'.
        let nc = g.class_sizes.len();
        for cp in 0..nc {
            let mut s: i128 = 0;
            for c in 0..nc {
                let w = if c == cp { g.order / g.class_sizes[c] - 1 } else { -1 };
                s += g.class_sizes[c] * w;
            }
            assert_eq!(s, 0);
        }
    }
    println!("  leaf identity sum_c |K_c| ([c = c'] |G|/|K_c| - 1) = 0 holds for every class c' of every group:");
    println!("  the gauge average at a degree-one vertex is the projection P on its only excited link");

    // Exhaustive: all connected link sets of size <= 4 through a fixed link.
    for l in 2..=5 {
        let t = Torus { l };
        let nl = t.n_links();
        let mut adj: Vec<Vec<usize>> = vec![Vec::new(); nl];
        for e in 0..nl {
            let (a, b) = t.ends(e);
            for f in 0..nl {
                if f == e {
                    continue;
                }
                let (c, d) = t.ends(f);
                if a == c || a == d || b == c || b == d {
                    adj[e].push(f);
                }
            }
        }
        let mut sets: Vec<Vec<usize>> = Vec::new();
        enumerate_connected(&adj, 0, 4, &mut |s: &[usize]| sets.push(s.to_vec()));
        let mut per_size = vec![0usize; 5];
        // (group index, size) -> number of sets with nonzero invariant dimension
        let mut nonzero = vec![vec![0usize; 5]; gs.len()];
        let mut leaf_violations = 0usize;
        let mut dims_at_min: Vec<Vec<i128>> = vec![Vec::new(); gs.len()];
        for s in sets.iter() {
            let (nv, edges, leaf) = link_graph(&t, s);
            per_size[s.len()] += 1;
            for (gi, g) in gs.iter().enumerate() {
                let dim = inv_dim(g, nv, &edges);
                assert!(dim >= 0);
                if dim > 0 {
                    nonzero[gi][s.len()] += 1;
                    if leaf {
                        leaf_violations += 1;
                    }
                    dims_at_min[gi].push(dim);
                }
            }
        }
        assert_eq!(leaf_violations, 0);
        let girth = t.girth();
        println!(
            "  L = {} (girth {}): connected link sets through a fixed link, sizes 1..4: {:?}",
            l,
            girth,
            &per_size[1..]
        );
        for (gi, g) in gs.iter().enumerate() {
            let first = (1..=4).find(|&k| nonzero[gi][k] > 0);
            println!(
                "    {}: sets with a nonzero invariant subspace by size {:?}; smallest such size {:?}; dimensions met {:?}",
                g.name,
                &nonzero[gi][1..],
                first,
                {
                    let mut d = dims_at_min[gi].clone();
                    d.sort();
                    d.dedup();
                    d
                }
            );
            assert_eq!(first, Some(girth.min(4)).filter(|&k| k <= 4));
        }
        println!("    no set with a degree-one vertex carries an invariant vector (all groups)");
    }

    // Named configurations on L = 6, away from any winding.
    let t = Torus { l: 6 };
    let s0 = t.site([1, 1, 1]);
    let sx = t.shift(s0, 0, 1);
    let p_xy = t.plaquette(s0, 0, 1);
    let p_xy_next = t.plaquette(sx, 0, 1);
    let p_xz = t.plaquette(s0, 0, 2);
    let union = |a: &[usize], b: &[usize]| -> Vec<usize> {
        let mut v: Vec<usize> = a.iter().chain(b.iter()).cloned().collect();
        v.sort();
        v.dedup();
        v
    };
    let symdiff = |a: &[usize], b: &[usize]| -> Vec<usize> {
        let mut v: Vec<usize> = a.iter().filter(|x| !b.contains(x)).chain(b.iter().filter(|x| !a.contains(x))).cloned().collect();
        v.sort();
        v
    };
    let mut cube: Vec<usize> = Vec::new();
    for mu in 0..3 {
        for nu in 0..3 {
            if mu == nu {
                continue;
            }
            for &base in [s0, t.shift(s0, nu, 1)].iter() {
                for &b2 in [base, t.shift(base, 3 - mu - nu, 1)].iter() {
                    cube.push(t.link(b2, mu));
                }
            }
        }
    }
    cube.sort();
    cube.dedup();
    assert_eq!(cube.len(), 12);
    let star = vec![t.link(s0, 0), t.link(s0, 1), t.link(s0, 2)];
    let dangling = union(&p_xy, &[t.link(s0, 2)]);
    let configs: Vec<(&str, Vec<usize>)> = vec![
        ("three links at one site (star)", star),
        ("plaquette", p_xy.to_vec()),
        ("plaquette plus a dangling link", dangling),
        ("1x2 rectangle boundary (6 links)", symdiff(&p_xy, &p_xy_next)),
        ("two coplanar plaquettes, all 7 links", union(&p_xy, &p_xy_next)),
        ("two orthogonal plaquettes sharing a link, all 7 links", union(&p_xy, &p_xz)),
        ("all 12 edges of an elementary cube", cube),
    ];
    println!("  named link sets on L = 6 (invariant dimension for Z2, Q8, 2T):");
    for (name, links) in configs.iter() {
        let (nv, edges, leaf) = link_graph(&t, links);
        let dims: Vec<i128> = gs.iter().map(|g| inv_dim(g, nv, &edges)).collect();
        if *leaf {
            assert!(dims.iter().all(|&d| d == 0));
        }
        println!(
            "    {:<52} links {:>2}, sites {:>2}, degree-one site {:<5} dims {:?}",
            name,
            links.len(),
            nv,
            leaf,
            dims
        );
    }
    println!("  Z2 sees only even-degree supports (mod-two cycles); the non-abelian groups also carry");
    println!("  invariants on supports with degree-three sites, so the binary control of YM-R103 cannot");
    println!("  test the non-abelian lemma; the lemma itself (no invariant with a degree-one site) holds in all cases");
    println!();
}

fn main() {
    part_a();
    part_b();
    part_c();
    part_d();
    println!("all assertions passed");
}
