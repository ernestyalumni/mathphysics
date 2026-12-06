//! YM-R68fix: lifted block densities on winding cycles, in exact rational arithmetic.
//!
//! Part A reconstructs, from its stated inputs only, the winding-cycle tag example of the
//! YM-R68b review: site signs with mass 1/2, edge factors 1 + eta V_e t_x t_y on a cycle,
//! eta = 1/2, compared on the connected and on the trivial double cover.
//!
//! Part B is a finite model with the structure of the pinned November block (Block.lean:31-67,
//! Patch.lean:96-173): gauge group Z2, three patch points, frame tags with the minimizing and
//! fallback branches, connectors, bond tags with the `usesBest` and fallback branches, and the
//! normalized edge noise. The density is computed both literally (sum over site and bond tags of
//! likelihood times noise) and in factored form (bond tags summed edge by edge), and the lifted
//! density on time, space and full double covers of a 3 x 2 coarse torus is compared with the
//! d-th power of the base density for every base output.
//!
//! Part C checks the corrected bounds: the seam-cut bound, the cycle (Birkhoff) bound, the exact
//! two-tag identity K^2 - K~ = 2 c^2 det M and the k-free cross-ratio bound over cyclic rotations.
//!
//! Part D recomputes the scope examples of the independent check: three tags on a twisted 2-cycle
//! with K~ = K^2, and a coupled (2,1) cycle on the 2 x 5 torus under three covers.
//!
//! Standard library only; every rational operation is checked for overflow.

use std::cmp::Ordering;
use std::fmt;

// ---------------------------------------------------------------- exact rationals

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Q {
    n: i128,
    d: i128,
}

fn gcd(a: i128, b: i128) -> i128 {
    let (mut a, mut b) = (a.abs(), b.abs());
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
}

impl Q {
    fn new(n: i128, d: i128) -> Q {
        assert!(d != 0, "zero denominator");
        let g = gcd(n, d);
        let s = if d < 0 { -1 } else { 1 };
        Q { n: s * (n / g), d: s * (d / g) }
    }
    fn int(n: i128) -> Q {
        Q { n, d: 1 }
    }
    fn zero() -> Q {
        Q::int(0)
    }
    fn one() -> Q {
        Q::int(1)
    }
    fn add(self, o: Q) -> Q {
        let g = gcd(self.d, o.d);
        let l = (self.d / g).checked_mul(o.d).expect("overflow");
        let a = self.n.checked_mul(l / self.d).expect("overflow");
        let b = o.n.checked_mul(l / o.d).expect("overflow");
        Q::new(a.checked_add(b).expect("overflow"), l)
    }
    fn neg(self) -> Q {
        Q { n: -self.n, d: self.d }
    }
    fn sub(self, o: Q) -> Q {
        self.add(o.neg())
    }
    fn mul(self, o: Q) -> Q {
        if self.n == 0 || o.n == 0 {
            return Q::zero();
        }
        let g1 = gcd(self.n, o.d);
        let g2 = gcd(o.n, self.d);
        let n = (self.n / g1).checked_mul(o.n / g2).expect("overflow");
        let d = (self.d / g2).checked_mul(o.d / g1).expect("overflow");
        Q::new(n, d)
    }
    fn inv(self) -> Q {
        assert!(self.n != 0, "inverse of zero");
        Q::new(self.d, self.n)
    }
    fn div(self, o: Q) -> Q {
        self.mul(o.inv())
    }
    fn pow(self, k: u32) -> Q {
        let mut r = Q::one();
        for _ in 0..k {
            r = r.mul(self);
        }
        r
    }
    fn cmpq(self, o: Q) -> Ordering {
        let a = self.n.checked_mul(o.d).expect("overflow");
        let b = o.n.checked_mul(self.d).expect("overflow");
        a.cmp(&b)
    }
}

impl fmt::Display for Q {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        if self.d == 1 {
            write!(f, "{}", self.n)
        } else {
            write!(f, "{}/{}", self.n, self.d)
        }
    }
}

// ---------------------------------------------------------------- unsigned big integers

/// Nonnegative integer, little-endian 64-bit limbs. Only addition, multiplication and
/// comparison are needed: scaled partition functions are sums of products of nonnegative
/// integers.
#[derive(Clone, Debug, PartialEq, Eq)]
struct Big(Vec<u64>);

impl Big {
    fn from(x: u64) -> Big {
        Big(vec![x])
    }
    fn trim(mut self) -> Big {
        while self.0.len() > 1 && *self.0.last().unwrap() == 0 {
            self.0.pop();
        }
        self
    }
    fn add(&self, o: &Big) -> Big {
        let n = self.0.len().max(o.0.len());
        let mut r = Vec::with_capacity(n + 1);
        let mut carry = 0u128;
        for i in 0..n {
            let s = *self.0.get(i).unwrap_or(&0) as u128 + *o.0.get(i).unwrap_or(&0) as u128 + carry;
            r.push(s as u64);
            carry = s >> 64;
        }
        if carry > 0 {
            r.push(carry as u64);
        }
        Big(r).trim()
    }
    fn mul(&self, o: &Big) -> Big {
        let mut r = vec![0u64; self.0.len() + o.0.len()];
        for (i, &a) in self.0.iter().enumerate() {
            let mut carry = 0u128;
            for (j, &b) in o.0.iter().enumerate() {
                let cur = r[i + j] as u128 + (a as u128) * (b as u128) + carry;
                r[i + j] = cur as u64;
                carry = cur >> 64;
            }
            let mut k = i + o.0.len();
            while carry > 0 {
                let cur = r[k] as u128 + carry;
                r[k] = cur as u64;
                carry = cur >> 64;
                k += 1;
            }
        }
        Big(r).trim()
    }
    fn pow(&self, k: u32) -> Big {
        let mut r = Big::from(1);
        for _ in 0..k {
            r = r.mul(self);
        }
        r
    }
    fn cmpb(&self, o: &Big) -> Ordering {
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
    fn is_zero(&self) -> bool {
        self.0.iter().all(|&l| l == 0)
    }
    /// Natural logarithm, from the two leading limbs (relative error below 1e-15).
    fn ln(&self) -> f64 {
        let n = self.0.len();
        if n == 1 {
            return (self.0[0] as f64).ln();
        }
        let top = (self.0[n - 1] as f64) * 2f64.powi(64) + self.0[n - 2] as f64;
        top.ln() + 64.0 * (n as f64 - 2.0) * std::f64::consts::LN_2
    }
    fn f(&self) -> f64 {
        self.ln().exp()
    }
}

// ---------------------------------------------------------------- graphs and covers

/// Directed multigraph: sites 0..sites, positive edges (tail, head).
struct Graph {
    sites: usize,
    edges: Vec<(usize, usize)>,
}

/// Coarse torus with `t` time slices and `s` spatial sites. Site x = ti*s + si. With dirs = 1 only
/// time edges are present (edge index x); with dirs = 2 edge 2x is the time edge x -> x + e0 and
/// edge 2x + 1 the spatial edge x -> x + e1.
fn torus(t: usize, s: usize, dirs: usize) -> Graph {
    let mut edges = Vec::new();
    for ti in 0..t {
        for si in 0..s {
            let x = ti * s + si;
            edges.push((x, ((ti + 1) % t) * s + si));
            if dirs == 2 {
                edges.push((x, ti * s + (si + 1) % s));
            }
        }
    }
    Graph { sites: t * s, edges }
}

/// Covering map of the (a t) x (b s) torus onto the t x s torus, on sites and on edges.
fn projection(t: usize, s: usize, a: usize, b: usize, dirs: usize) -> (Vec<usize>, Vec<usize>) {
    let (ct, cs) = (a * t, b * s);
    let mut sp = vec![0; ct * cs];
    let mut ep = vec![0; ct * cs * dirs];
    for ti in 0..ct {
        for si in 0..cs {
            let xc = ti * cs + si;
            let xb = (ti % t) * s + si % s;
            sp[xc] = xb;
            for d in 0..dirs {
                ep[xc * dirs + d] = xb * dirs + d;
            }
        }
    }
    (sp, ep)
}

/// Check that (sp, ep) is a covering of graphs: edges map to edges with matching endpoints, and
/// every base edge has exactly `deg` preimages.
fn check_cover(base: &Graph, cover: &Graph, sp: &[usize], ep: &[usize], deg: usize) {
    let mut count = vec![0usize; base.edges.len()];
    for (ec, &(a, b)) in cover.edges.iter().enumerate() {
        let eb = ep[ec];
        assert_eq!(base.edges[eb], (sp[a], sp[b]), "projection is not a graph map");
        count[eb] += 1;
    }
    assert!(count.iter().all(|&c| c == deg), "fiber sizes differ from the degree");
}

/// Number of connected components of the subgraph on `active` sites using the edges with both
/// endpoints active and not excluded.
fn components(g: &Graph, active: &[bool], excluded: &[bool]) -> usize {
    let mut parent: Vec<usize> = (0..g.sites).collect();
    fn find(p: &mut Vec<usize>, x: usize) -> usize {
        let mut r = x;
        while p[r] != r {
            r = p[r];
        }
        let mut y = x;
        while p[y] != r {
            let nxt = p[y];
            p[y] = r;
            y = nxt;
        }
        r
    }
    for (e, &(a, b)) in g.edges.iter().enumerate() {
        if active[a] && active[b] && !excluded[e] {
            let (ra, rb) = (find(&mut parent, a), find(&mut parent, b));
            if ra != rb {
                parent[ra] = rb;
            }
        }
    }
    (0..g.sites).filter(|&x| active[x] && find(&mut parent, x) == x).count()
}

/// The inverse image of every component of the active graph is `deg` disjoint copies.
fn trivially_covered(
    base: &Graph,
    cover: &Graph,
    sp: &[usize],
    ep: &[usize],
    active: &[bool],
    excluded: &[bool],
    deg: usize,
) -> bool {
    let ac: Vec<bool> = sp.iter().map(|&x| active[x]).collect();
    let xc: Vec<bool> = ep.iter().map(|&e| excluded[e]).collect();
    components(cover, &ac, &xc) == deg * components(base, active, excluded)
}

// ---------------------------------------------------------------- factored tag models

/// Site masses m[x][s] and edge tables w[e][s_tail][s_head], already evaluated at the output.
#[derive(Clone)]
struct TagModel {
    k: usize,
    m: Vec<Vec<Q>>,
    w: Vec<Vec<Vec<Q>>>,
}

/// Partition function by brute force over all site-tag fields.
fn z_brute(g: &Graph, tm: &TagModel) -> Q {
    let (n, k) = (g.sites, tm.k);
    let total = k.pow(n as u32);
    let mut s = vec![0usize; n];
    let mut z = Q::zero();
    for code in 0..total {
        let mut c = code;
        for x in 0..n {
            s[x] = c % k;
            c /= k;
        }
        let mut term = Q::one();
        for x in 0..n {
            term = term.mul(tm.m[x][s[x]]);
        }
        if term.n == 0 {
            continue;
        }
        for (e, &(a, b)) in g.edges.iter().enumerate() {
            term = term.mul(tm.w[e][s[a]][s[b]]);
        }
        z = z.add(term);
    }
    z
}

type Mat = Vec<Vec<Q>>;

fn mat_mul(a: &Mat, b: &Mat) -> Mat {
    let n = a.len();
    let mut c = vec![vec![Q::zero(); n]; n];
    for i in 0..n {
        for l in 0..n {
            if a[i][l].n == 0 {
                continue;
            }
            for j in 0..n {
                c[i][j] = c[i][j].add(a[i][l].mul(b[l][j]));
            }
        }
    }
    c
}

fn trace(a: &Mat) -> Q {
    (0..a.len()).fold(Q::zero(), |z, i| z.add(a[i][i]))
}


/// A tag model with integer tables: site masses times MASS_SCALE, edge factors times EDGE_SCALE.
/// A cover of degree d has d times as many sites and edges, so the scale factors of K~ and of
/// K^d agree, and K~ = K^d holds exactly when the scaled integers satisfy the same identity.
#[derive(Clone, PartialEq, Eq, Debug)]
struct IntModel {
    k: usize,
    m: Vec<Vec<u64>>,
    w: Vec<Vec<Vec<u64>>>,
}

const MASS_SCALE: i128 = 2;
const EDGE_SCALE: i128 = 24;

fn to_int(q: Q, scale: i128) -> u64 {
    let s = q.mul(Q::int(scale));
    assert!(s.d == 1 && s.n >= 0, "scaled table entry is not a nonnegative integer");
    s.n as u64
}

fn scaled(tm: &TagModel) -> IntModel {
    IntModel {
        k: tm.k,
        m: tm.m.iter().map(|r| r.iter().map(|&q| to_int(q, MASS_SCALE)).collect()).collect(),
        w: tm
            .w
            .iter()
            .map(|t| t.iter().map(|r| r.iter().map(|&q| to_int(q, EDGE_SCALE)).collect()).collect())
            .collect(),
    }
}

fn lift_int(im: &IntModel, sp: &[usize], ep: &[usize]) -> IntModel {
    IntModel {
        k: im.k,
        m: sp.iter().map(|&x| im.m[x].clone()).collect(),
        w: ep.iter().map(|&e| im.w[e].clone()).collect(),
    }
}

fn zb_brute(g: &Graph, im: &IntModel) -> Big {
    let (n, k) = (g.sites, im.k);
    let mut s = vec![0usize; n];
    let mut z = Big::from(0);
    for code in 0..k.pow(n as u32) {
        let mut c = code;
        for x in 0..n {
            s[x] = c % k;
            c /= k;
        }
        if (0..n).any(|x| im.m[x][s[x]] == 0) {
            continue;
        }
        let mut term = Big::from(1);
        for x in 0..n {
            term = term.mul(&Big::from(im.m[x][s[x]]));
        }
        for (e, &(a, b)) in g.edges.iter().enumerate() {
            term = term.mul(&Big::from(im.w[e][s[a]][s[b]]));
        }
        z = z.add(&term);
    }
    z
}

type BigMat = Vec<Vec<Big>>;

fn bmat_mul(a: &BigMat, b: &BigMat) -> BigMat {
    let n = a.len();
    let mut c = vec![vec![Big::from(0); n]; n];
    for i in 0..n {
        for l in 0..n {
            if a[i][l].is_zero() {
                continue;
            }
            for j in 0..n {
                c[i][j] = c[i][j].add(&a[i][l].mul(&b[l][j]));
            }
        }
    }
    c
}

fn btrace(a: &BigMat) -> Big {
    (0..a.len()).fold(Big::from(0), |z, i| z.add(&a[i][i]))
}

/// Scaled partition function on a t x s torus by the exact time transfer matrix.
fn zb_transfer(t: usize, s: usize, dirs: usize, im: &IntModel) -> Big {
    let k = im.k;
    let states = k.pow(s as u32);
    let digit = |a: usize, i: usize| (a / k.pow(i as u32)) % k;
    let mut prod: Option<BigMat> = None;
    for ti in 0..t {
        let mut tr = vec![vec![Big::from(0); states]; states];
        for a in 0..states {
            let mut diag = Big::from(1);
            for si in 0..s {
                let x = ti * s + si;
                diag = diag.mul(&Big::from(im.m[x][digit(a, si)]));
                if dirs == 2 {
                    diag = diag.mul(&Big::from(im.w[x * 2 + 1][digit(a, si)][digit(a, (si + 1) % s)]));
                }
            }
            if diag.is_zero() {
                continue;
            }
            for b in 0..states {
                let mut v = diag.clone();
                for si in 0..s {
                    let x = ti * s + si;
                    v = v.mul(&Big::from(im.w[x * dirs][digit(a, si)][digit(b, si)]));
                }
                tr[a][b] = v;
            }
        }
        prod = Some(match prod {
            None => tr,
            Some(p) => bmat_mul(&p, &tr),
        });
    }
    btrace(&prod.unwrap())
}

// ---------------------------------------------------------------- part A: the toy example

fn sign(a: usize) -> i128 {
    if a == 0 {
        1
    } else {
        -1
    }
}

/// Site signs t in {+1,-1} (tag 0 is +1) with mass 1/2, edge factor 1 + eta V_e t_x t_y.
fn toy_model(g: &Graph, eta: Q, v: &[i128]) -> TagModel {
    let half = Q::new(1, 2);
    TagModel {
        k: 2,
        m: vec![vec![half, half]; g.sites],
        w: (0..g.edges.len())
            .map(|e| {
                (0..2)
                    .map(|a| {
                        (0..2)
                            .map(|b| Q::one().add(eta.mul(Q::int(v[e] * sign(a) * sign(b)))))
                            .collect()
                    })
                    .collect()
            })
            .collect(),
    }
}

fn ring(n: usize) -> Graph {
    torus(n, 1, 1)
}

/// Two disjoint copies of the n-cycle with their projection onto one copy.
fn trivial_double_ring(n: usize) -> (Graph, Vec<usize>, Vec<usize>) {
    let mut edges = Vec::new();
    for j in 0..2 {
        for i in 0..n {
            edges.push((j * n + i, j * n + (i + 1) % n));
        }
    }
    let sp: Vec<usize> = (0..2 * n).map(|x| x % n).collect();
    let ep = sp.clone();
    (Graph { sites: 2 * n, edges }, sp, ep)
}

fn all_outputs(edges: usize) -> Vec<Vec<i128>> {
    (0..1usize << edges)
        .map(|c| (0..edges).map(|e| if (c >> e) & 1 == 0 { 1 } else { -1 }).collect())
        .collect()
}

fn part_a() {
    println!("[A] Winding-cycle tag example, reconstructed from its inputs");
    println!("    inputs: base graph = n-cycle, site tags t in {{+1,-1}} with mass 1/2,");
    println!("    edge factor 1 + eta V_e t_x t_y, output prior = uniform signs, eta = 1/2");
    let eta = Q::new(1, 2);
    let n = 3;
    let base = ring(n);
    let conn = ring(2 * n);
    let (sp, ep) = projection(n, 1, 2, 1, 1);
    check_cover(&base, &conn, &sp, &ep, 2);
    let (triv, tsp, tep) = trivial_double_ring(n);
    check_cover(&base, &triv, &tsp, &tep, 2);

    let ones = vec![1i128; n];
    let k = z_brute(&base, &toy_model(&base, eta, &ones));
    let lifted: Vec<i128> = ep.iter().map(|&e| ones[e]).collect();
    let kc = z_brute(&conn, &toy_model(&conn, eta, &lifted));
    let lifted_t: Vec<i128> = tep.iter().map(|&e| ones[e]).collect();
    let kt = z_brute(&triv, &toy_model(&triv, eta, &lifted_t));
    println!("    n = 3, V = 1:  K = {k},  K^2 = {},  connected double cover (6-cycle) K~ = {kc},  trivial double cover K~ = {kt}", k.mul(k));
    assert_eq!(k, Q::new(9, 8));
    assert_eq!(k.mul(k), Q::new(81, 64));
    assert_eq!(kc, Q::new(65, 64));
    assert_eq!(kt, Q::new(81, 64));

    // every base output, grouped by the cycle product V_C
    for vc in [1i128, -1] {
        let mut seen: Vec<(Q, Q, Q)> = Vec::new();
        for v in all_outputs(n) {
            if v.iter().product::<i128>() != vc {
                continue;
            }
            let k = z_brute(&base, &toy_model(&base, eta, &v));
            let lv: Vec<i128> = ep.iter().map(|&e| v[e]).collect();
            let kc = z_brute(&conn, &toy_model(&conn, eta, &lv));
            let ltv: Vec<i128> = tep.iter().map(|&e| v[e]).collect();
            let kt = z_brute(&triv, &toy_model(&triv, eta, &ltv));
            assert_eq!(kt, k.mul(k));
            if !seen.contains(&(k, k.mul(k), kc)) {
                seen.push((k, k.mul(k), kc));
            }
        }
        for (k, k2, kc) in seen {
            println!("    n = 3, V_C = {vc:+}: K = {k}, K^2 = {k2}, K~(connected) = {kc}, K~(trivial) = K^2");
        }
    }

    // mass of the kernel on the base and on the connected cover
    let mb = all_outputs(n).iter().fold(Q::zero(), |z, v| {
        z.add(z_brute(&base, &toy_model(&base, eta, v)))
    });
    let mc = all_outputs(2 * n).iter().fold(Q::zero(), |z, v| {
        z.add(z_brute(&conn, &toy_model(&conn, eta, v)))
    });
    let mb = mb.div(Q::int(1 << n));
    let mc = mc.div(Q::int(1 << (2 * n)));
    println!("    kernel mass: base {mb}, connected cover {mc}");
    assert_eq!(mb, Q::one());
    assert_eq!(mc, Q::one());

    // cycle length dependence and the transfer-matrix identity
    for n in 3..=8usize {
        let base = ring(n);
        let conn = ring(2 * n);
        let (_, ep) = projection(n, 1, 2, 1, 1);
        for vc in [1i128, -1] {
            let mut v = vec![1i128; n];
            v[0] = vc;
            let k = z_brute(&base, &toy_model(&base, eta, &v));
            let lv: Vec<i128> = ep.iter().map(|&e| v[e]).collect();
            let kc = z_brute(&conn, &toy_model(&conn, eta, &lv));
            // transfer matrix around the cycle: M = prod_e D W_e, D = diag(1/2, 1/2)
            let tm = toy_model(&base, eta, &v);
            let mut m: Mat = vec![vec![Q::one(), Q::zero()], vec![Q::zero(), Q::one()]];
            for e in 0..n {
                let de: Mat = (0..2)
                    .map(|a| (0..2).map(|b| tm.m[e][a].mul(tm.w[e][a][b])).collect())
                    .collect();
                m = mat_mul(&m, &de);
            }
            let det = m[0][0].mul(m[1][1]).sub(m[0][1].mul(m[1][0]));
            assert_eq!(trace(&m), k);
            assert_eq!(trace(&mat_mul(&m, &m)), kc);
            assert_eq!(k.mul(k).sub(kc), det.mul(Q::int(2)));
            assert_eq!(det, eta.pow(n as u32).mul(Q::int(vc)));
            if vc == 1 {
                println!(
                    "    n = {n}: K(1)^2 - K~(lift 1) = {} = 2 eta^n = 2 det M;  K~/K^2 = {}",
                    k.mul(k).sub(kc),
                    kc.div(k.mul(k))
                );
            }
        }
    }
    println!("    checked for n = 3..8 and V_C = +1, -1: K = tr M, K~ = tr M^2, K^2 - K~ = 2 det M = 2 eta^n V_C");
}

// ---------------------------------------------------------------- part B: November-structured block

const NPTS: usize = 3; // patch points; point 0 is the center
type Field = [i128; NPTS]; // values in Z2 = {+1, -1}

/// Patch.weight. In the source it is a J-fold convolution of the uniform weight on an L-block,
/// whose center carries a small share for J >= 4, L >= 3; uniform weights keep the center from
/// dominating the bond cost.
fn weight(_z: usize) -> Q {
    Q::new(1, NPTS as i128)
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Branch {
    Min,
    Fallback,
}

#[derive(Clone)]
struct SiteData {
    branch: Branch,
    selected: Field,
    axial: Vec<Field>,
    eligible: Vec<bool>,
}

#[derive(Clone)]
struct Block {
    ktags: usize,
    eta: Q,
    predictor_cut: Q,
    sites: Vec<SiteData>,
    transport: Vec<Field>,
}

impl Block {
    /// Patch.frame: the selected frame on the minimizing branch, the axial frame of the tag otherwise.
    fn frame(&self, x: usize, tag: usize) -> Field {
        match self.sites[x].branch {
            Branch::Min => self.sites[x].selected,
            Branch::Fallback => self.sites[x].axial[tag],
        }
    }
    /// Patch.frameMass: uniform over all tags on the minimizing branch, uniform over the eligible
    /// tags otherwise.
    fn frame_mass(&self, x: usize, tag: usize) -> Q {
        let sd = &self.sites[x];
        match sd.branch {
            Branch::Min => Q::new(1, self.ktags as i128),
            Branch::Fallback => {
                let c = sd.eligible.iter().filter(|&&b| b).count() as i128;
                if sd.eligible[tag] {
                    Q::new(1, c)
                } else {
                    Q::zero()
                }
            }
        }
    }
    /// StepData.connector: frame at the tail, times the straight transport, times the inverse
    /// frame at the head (inverse is the identity map on Z2).
    fn connector(&self, g: &Graph, e: usize, st: usize, sh: usize) -> Field {
        let (a, b) = g.edges[e];
        let (fa, fb, tr) = (self.frame(a, st), self.frame(b, sh), self.transport[e]);
        let mut y = [0i128; NPTS];
        for z in 0..NPTS {
            y[z] = fa[z] * tr[z] * fb[z];
        }
        y
    }
    /// Patch.bondCost with price(+1) = 0, price(-1) = 1.
    fn bond_cost(y: &Field, u: i128) -> Q {
        (0..NPTS).fold(Q::zero(), |c, z| if y[z] * u == 1 { c } else { c.add(weight(z)) })
    }
    /// Patch.best: a fixed choice of minimizer (+1 on ties).
    fn best(y: &Field) -> i128 {
        if Block::bond_cost(y, 1).cmpq(Block::bond_cost(y, -1)) != Ordering::Greater {
            1
        } else {
            -1
        }
    }
    fn uses_best(&self, y: &Field) -> bool {
        Block::bond_cost(y, Block::best(y)).cmpq(self.predictor_cut) == Ordering::Less
    }
    fn predictor_mass(&self, y: &Field, r: usize) -> Q {
        if self.uses_best(y) {
            Q::new(1, NPTS as i128)
        } else {
            weight(r)
        }
    }
    fn predict(&self, y: &Field, r: usize) -> i128 {
        if self.uses_best(y) {
            Block::best(y)
        } else {
            y[r]
        }
    }
    /// Normalized penalty density of Block.noise on Z2 against uniform probability: 1 + eta v.
    fn h(&self, v: i128) -> Q {
        Q::one().add(self.eta.mul(Q::int(v)))
    }
    /// Edge factor with the bond tag summed: sum_r predictorMass * noise.
    fn edge_factor(&self, g: &Graph, e: usize, st: usize, sh: usize, v: i128) -> Q {
        let y = self.connector(g, e, st, sh);
        (0..NPTS).fold(Q::zero(), |acc, r| {
            acc.add(self.predictor_mass(&y, r).mul(self.h(v * self.predict(&y, r))))
        })
    }
    fn tag_model(&self, g: &Graph, v: &[i128]) -> TagModel {
        TagModel {
            k: self.ktags,
            m: (0..g.sites)
                .map(|x| (0..self.ktags).map(|s| self.frame_mass(x, s)).collect())
                .collect(),
            w: (0..g.edges.len())
                .map(|e| {
                    (0..self.ktags)
                        .map(|a| (0..self.ktags).map(|b| self.edge_factor(g, e, a, b, v[e])).collect())
                        .collect()
                })
                .collect(),
        }
    }
    /// StepData.density literally: sum over site tags and bond tags of likelihood times noise.
    fn density_literal(&self, g: &Graph, v: &[i128]) -> Q {
        let (n, ne, k) = (g.sites, g.edges.len(), self.ktags);
        let mut s = vec![0usize; n];
        let mut b = vec![0usize; ne];
        let mut z = Q::zero();
        for sc in 0..k.pow(n as u32) {
            let mut c = sc;
            for x in 0..n {
                s[x] = c % k;
                c /= k;
            }
            let mut site_part = Q::one();
            for x in 0..n {
                site_part = site_part.mul(self.frame_mass(x, s[x]));
            }
            if site_part.n == 0 {
                continue;
            }
            let ys: Vec<Field> = (0..ne)
                .map(|e| self.connector(g, e, s[g.edges[e].0], s[g.edges[e].1]))
                .collect();
            for bc in 0..NPTS.pow(ne as u32) {
                let mut c = bc;
                for e in 0..ne {
                    b[e] = c % NPTS;
                    c /= NPTS;
                }
                let mut lik = site_part;
                for e in 0..ne {
                    lik = lik.mul(self.predictor_mass(&ys[e], b[e]));
                }
                let mut noise = Q::one();
                for e in 0..ne {
                    noise = noise.mul(self.h(v[e] * self.predict(&ys[e], b[e])));
                }
                z = z.add(lik.mul(noise));
            }
        }
        z
    }
    fn lift(&self, sp: &[usize], ep: &[usize]) -> Block {
        Block {
            ktags: self.ktags,
            eta: self.eta,
            predictor_cut: self.predictor_cut,
            sites: sp.iter().map(|&x| self.sites[x].clone()).collect(),
            transport: ep.iter().map(|&e| self.transport[e]).collect(),
        }
    }
    /// A site is active when its tag can change its frame: fallback branch and at least two
    /// eligible tags with different axial frames.
    fn active(&self) -> Vec<bool> {
        self.sites
            .iter()
            .map(|sd| {
                sd.branch == Branch::Fallback && {
                    let fr: Vec<Field> =
                        (0..sd.axial.len()).filter(|&t| sd.eligible[t]).map(|t| sd.axial[t]).collect();
                    fr.iter().any(|f| *f != fr[0])
                }
            })
            .collect()
    }
}

struct Lcg(u64);
impl Lcg {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        self.0 >> 33
    }
    fn sign(&mut self) -> i128 {
        if self.next() & 1 == 0 {
            1
        } else {
            -1
        }
    }
    fn field(&mut self, centered: bool) -> Field {
        let mut f = [0i128; NPTS];
        for z in 0..NPTS {
            f[z] = self.sign();
        }
        if centered {
            f[0] = 1;
        }
        f
    }
}

/// Block data on a graph: fallback at the listed sites (all tags eligible, distinct frames),
/// minimizing elsewhere; pseudo-random transports and frames from a fixed seed.
fn make_block(g: &Graph, fallback: &[usize], cut: Q, seed: u64) -> Block {
    let mut rng = Lcg(seed);
    let ktags = 2;
    let sites = (0..g.sites)
        .map(|x| {
            let selected = rng.field(true);
            let a0 = rng.field(true);
            let mut a1 = rng.field(true);
            while a1 == a0 {
                a1 = rng.field(true);
            }
            SiteData {
                branch: if fallback.contains(&x) { Branch::Fallback } else { Branch::Min },
                selected,
                axial: vec![a0, a1],
                eligible: vec![true; ktags],
            }
        })
        .collect();
    let transport = (0..g.edges.len()).map(|_| rng.field(false)).collect();
    Block { ktags, eta: Q::new(1, 2), predictor_cut: cut, sites, transport }
}

/// An edge couples its endpoint tags when its table, restricted to tags of positive mass, is not
/// of product form f(s) g(s'). A product-form table is a pair of site fields and couples nothing.
fn coupling(im: &IntModel, g: &Graph, e: usize) -> bool {
    let (a, b) = g.edges[e];
    let ta: Vec<usize> = (0..im.k).filter(|&s| im.m[a][s] > 0).collect();
    let tb: Vec<usize> = (0..im.k).filter(|&s| im.m[b][s] > 0).collect();
    let w = &im.w[e];
    for &s in &ta {
        for &s2 in &ta {
            for &u in &tb {
                for &u2 in &tb {
                    // rank one iff every 2 x 2 minor vanishes
                    if (w[s][u] as u128) * (w[s2][u2] as u128) != (w[s][u2] as u128) * (w[s2][u] as u128) {
                        return true;
                    }
                }
            }
        }
    }
    false
}

/// make_block with the first seed (from seed0 on) at which every active-active edge couples at
/// the output V = 1, so that the scenario actually tests its active loop.
fn make_coupled_block(g: &Graph, fallback: &[usize], cut: Q, seed0: u64) -> Block {
    for seed in seed0..seed0 + 10_000 {
        let blk = make_block(g, fallback, cut, seed);
        let active = blk.active();
        let im = scaled(&blk.tag_model(g, &vec![1; g.edges.len()]));
        if g.edges.iter().enumerate().all(|(e, &(a, b))| !(active[a] && active[b]) || coupling(&im, g, e)) {
            return blk;
        }
    }
    panic!("no coupled seed found");
}

struct CoverCase {
    name: &'static str,
    a: usize,
    b: usize,
}

const COVERS: [CoverCase; 3] = [
    CoverCase { name: "time double cover 6x2 (d=2)", a: 2, b: 1 },
    CoverCase { name: "space double cover 3x4 (d=2)", a: 1, b: 2 },
    CoverCase { name: "full double cover 6x4 (d=4)", a: 2, b: 2 },
];

fn part_b() -> Vec<(String, Block)> {
    println!();
    println!("[B] November-structured Z2 block (three patch points, two frame tags, eta = 1/2)");

    // B0. Literal Block.lean density equals the factored form (bond tags summed edge by edge).
    let mut literal_checks = 0;
    for (gname, g, fb) in [
        ("3-cycle", ring(3), vec![0usize, 1, 2]),
        ("6-cycle", ring(6), vec![0, 1, 3, 4]),
        ("2x2 torus", torus(2, 2, 2), vec![0, 3]),
    ] {
        for cut in [Q::zero(), Q::new(1, 4), Q::one()] {
            for seed in [11u64, 12] {
                let blk = make_block(&g, &fb, cut, seed);
                let mut rng = Lcg(seed + 100);
                let outs: Vec<Vec<i128>> = vec![
                    vec![1; g.edges.len()],
                    (0..g.edges.len()).map(|_| rng.sign()).collect(),
                ];
                for v in outs {
                    let lit = blk.density_literal(&g, &v);
                    let fac = z_brute(&g, &blk.tag_model(&g, &v));
                    assert_eq!(lit, fac, "literal and factored densities differ on {gname}");
                    literal_checks += 1;
                }
            }
        }
    }
    println!("    literal sum over (site tags, bond tags) = factored sum over site tags: {literal_checks} cases (3-cycle, 6-cycle, 2x2 torus; predictor cuts 0, 1/4, 1)");

    // Scenarios on the 3 x 2 coarse torus. Site (ti, si) has index 2 ti + si.
    let (t, s, dirs) = (3usize, 2usize, 2usize);
    let base = torus(t, s, dirs);
    let time_loop = vec![0usize, 2, 4]; // (0,0), (1,0), (2,0)
    let space_loop = vec![0usize, 1]; // (0,0), (0,1)
    let all: Vec<usize> = (0..6).collect();
    let b4 = make_coupled_block(&base, &time_loop, Q::one(), 1);
    // B7: as B4, but the fallback site (1,0) has a single eligible tag, so it is inert.
    let mut b7 = b4.clone();
    b7.sites[2].eligible = vec![true, false];
    let scenarios: Vec<(String, Block)> = vec![
        ("B1 minimizing everywhere, no connector on usesBest (cut 0)".into(), make_block(&base, &[], Q::zero(), 1)),
        ("B2 minimizing everywhere, every connector on usesBest (cut 1)".into(), make_block(&base, &[], Q::one(), 1)),
        ("B3 fallback on a spatial loop, every connector on usesBest".into(), make_coupled_block(&base, &space_loop, Q::one(), 1)),
        ("B4 fallback on a time loop, every connector on usesBest".into(), b4),
        ("B5 fallback on a time loop, no connector on usesBest".into(), make_coupled_block(&base, &time_loop, Q::zero(), 1)),
        ("B6 fallback everywhere, predictor cut 1/4 (mixed)".into(), make_coupled_block(&base, &all, Q::new(1, 4), 1)),
        ("B7 as B4 with one inert fallback site (single eligible tag)".into(), b7),
    ];

    let outputs = all_outputs(base.edges.len());
    for (name, blk) in &scenarios {
        println!("  {name}");
        let active = blk.active();
        let none = vec![false; base.edges.len()];
        let im1 = scaled(&blk.tag_model(&base, &vec![1; base.edges.len()]));
        let coupled: Vec<usize> = (0..base.edges.len())
            .filter(|&e| active[base.edges[e].0] && active[base.edges[e].1] && coupling(&im1, &base, e))
            .collect();
        println!(
            "    active sites {:?}; coupling active-active edges at V = 1: {:?}",
            (0..6).filter(|&x| active[x]).collect::<Vec<_>>(),
            coupled
        );
        for cc in &COVERS {
            let cover = torus(cc.a * t, cc.b * s, dirs);
            let (sp, ep) = projection(t, s, cc.a, cc.b, dirs);
            let deg = cc.a * cc.b;
            check_cover(&base, &cover, &sp, &ep, deg);
            let trivial = trivially_covered(&base, &cover, &sp, &ep, &active, &none, deg);
            let lifted = blk.lift(&sp, &ep);
            // the 16-state covers are evaluated on every eighth output (V = 1 included)
            let stride = if cc.b == 1 { 1 } else { 8 };
            let (mut tested, mut equal, mut twisted, mut twisted_equal) = (0usize, 0usize, 0usize, 0usize);
            let mut at_one = 0.0f64;
            let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
            for (iv, v) in outputs.iter().enumerate().step_by(stride) {
                tested += 1;
                let im = scaled(&blk.tag_model(&base, v));
                // coupling graph at this output: active sites, coupling active-active edges
                let not_coupling: Vec<bool> = (0..base.edges.len()).map(|e| !coupling(&im, &base, e)).collect();
                let untwisted = trivially_covered(&base, &cover, &sp, &ep, &active, &not_coupling, deg);
                let k = zb_transfer(t, s, dirs, &im);
                let imc = lift_int(&im, &sp, &ep);
                if iv == 0 {
                    // the lifted block's own tables equal the pulled-back tables (lift identities)
                    let lv: Vec<i128> = ep.iter().map(|&e| v[e]).collect();
                    assert_eq!(imc, scaled(&lifted.tag_model(&cover, &lv)));
                    // cross-check the transfer method by brute force where feasible
                    assert_eq!(k, zb_brute(&base, &im));
                    if deg == 2 {
                        assert_eq!(zb_transfer(cc.a * t, cc.b * s, dirs, &imc), zb_brute(&cover, &imc));
                    }
                }
                let kc = zb_transfer(cc.a * t, cc.b * s, dirs, &imc);
                let kd = k.pow(deg as u32);
                let eq = kc == kd;
                if eq {
                    equal += 1;
                }
                if untwisted {
                    assert!(eq, "identity must hold when the coupling graph is trivially covered");
                } else {
                    twisted += 1;
                    if eq {
                        twisted_equal += 1;
                    }
                }
                let lr = kc.ln() - kd.ln();
                lo = lo.min(lr);
                hi = hi.max(lr);
                if iv == 0 {
                    at_one = lr;
                }
            }
            println!(
                "    {:<29} active graph untwisted: {:<5} | K~ = K^d exactly at {:>4}/{:<4} | coupling graph twisted at {:>4}, of these equal at {:>4} | log(K~/K^d) at V=1 {:+.4e}, range [{:+.3e}, {:+.3e}]",
                cc.name, trivial, equal, tested, twisted, twisted_equal, at_one, lo, hi
            );
            if trivial {
                assert_eq!(equal, tested, "identity must hold when the active graph is trivially covered");
            }
        }
    }
    scenarios
}

// ---------------------------------------------------------------- part C: corrected bounds

/// (max, min) of an edge table over tag pairs with positive mass at both ends.
fn extremes(im: &IntModel, e: usize, a: usize, b: usize) -> (u64, u64) {
    let (mut hi, mut lo) = (0u64, u64::MAX);
    for sa in 0..im.k {
        for sb in 0..im.k {
            if im.m[a][sa] == 0 || im.m[b][sb] == 0 {
                continue;
            }
            hi = hi.max(im.w[e][sa][sb]);
            lo = lo.min(im.w[e][sa][sb]);
        }
    }
    assert!(lo > 0);
    (hi, lo)
}

fn part_c(scenarios: &[(String, Block)]) {
    println!();
    println!("[C] Corrected bounds off the minimizing branch (time double cover, d = 2)");
    let (t, s, dirs) = (3usize, 2usize, 2usize);
    let base = torus(t, s, dirs);
    let cover = torus(2 * t, s, dirs);
    let (sp, ep) = projection(t, s, 2, 1, dirs);
    let outputs = all_outputs(base.edges.len());

    // C1. Seam cut: F = active-active time edges from slice t-1 to slice 0.
    for (name, blk) in scenarios {
        let active = blk.active();
        let seam: Vec<bool> = (0..base.edges.len())
            .map(|e| {
                let (a, b) = base.edges[e];
                e % 2 == 0 && a / s == t - 1 && active[a] && active[b]
            })
            .collect();
        let none = vec![false; base.edges.len()];
        if trivially_covered(&base, &cover, &sp, &ep, &active, &none, 2) {
            continue;
        }
        assert!(trivially_covered(&base, &cover, &sp, &ep, &active, &seam, 2), "seam cut must untwist the cover");
        let (mut worst, mut violations) = (0.0f64, 0usize);
        for v in &outputs {
            let im = scaled(&blk.tag_model(&base, v));
            let k = zb_transfer(t, s, dirs, &im);
            let kc = zb_transfer(2 * t, s, dirs, &lift_int(&im, &sp, &ep));
            // rho_F = H / L with H, L the products of the maxima and minima over the seam cut
            let (mut h, mut l) = (Big::from(1), Big::from(1));
            for e in 0..base.edges.len() {
                if seam[e] {
                    let (hi, lo) = extremes(&im, e, base.edges[e].0, base.edges[e].1);
                    h = h.mul(&Big::from(hi));
                    l = l.mul(&Big::from(lo));
                }
            }
            // rho_F^-2 <= kc / k^2 <= rho_F^2, cross-multiplied
            let k2 = k.pow(2);
            let lower_ok = kc.mul(&h.pow(2)).cmpb(&k2.mul(&l.pow(2))) != Ordering::Less;
            let upper_ok = kc.mul(&l.pow(2)).cmpb(&k2.mul(&h.pow(2))) != Ordering::Greater;
            if !(lower_ok && upper_ok) {
                violations += 1;
            }
            if h != l {
                worst = worst.max((kc.ln() - k2.ln()).abs() / (2.0 * (h.ln() - l.ln())));
            }
        }
        println!(
            "  {name}\n    seam-cut bound rho_F^-d <= K~/K^d <= rho_F^d: {} violations in {} outputs; max |log(K~/K^d)| / (d log rho_F) = {:.4}",
            violations,
            outputs.len(),
            worst
        );
        assert_eq!(violations, 0);
    }

    // C2. Cycle bound for B4: the active set is one time cycle at spatial position 0.
    let (name, blk) = &scenarios[3];
    let active = blk.active();
    assert_eq!(active, vec![true, false, true, false, true, false]);
    let (mut worst_gap, mut max_ratio_dev) = (f64::INFINITY, 0.0f64);
    let (mut coupled_outputs, mut fixed_rotation_exceeds) = (0usize, 0usize);
    let (mut max_bound_use, mut max_log_over_delta) = (0.0f64, 0.0f64);
    for v in &outputs {
        let im = scaled(&blk.tag_model(&base, v));
        let k = zb_transfer(t, s, dirs, &im);
        let kc = zb_transfer(2 * t, s, dirs, &lift_int(&im, &sp, &ep));
        // Inert sites have a tag-independent frame, so every factor at them is the same for both
        // of their tags; fix their tag to 0 and collect their scaled masses (sum 2 per site).
        // Active site (ti, 0) carries a site field from its two spatial edges; the cycle transfer
        // matrix is M = prod_ti D_ti W_ti with W_ti the time edge (ti,0) -> (ti+1,0).
        let mut inert_const = Big::from(1);
        for (e, &(a, b)) in base.edges.iter().enumerate() {
            if !active[a] && !active[b] {
                for sa in 0..2 {
                    for sb in 0..2 {
                        assert_eq!(im.w[e][sa][sb], im.w[e][0][0]);
                    }
                }
                inert_const = inert_const.mul(&Big::from(im.w[e][0][0]));
            }
        }
        for x in 0..6 {
            if !active[x] {
                inert_const = inert_const.mul(&Big::from(im.m[x][0] + im.m[x][1]));
            }
        }
        // slice factors X_ti = D_ti W_ti and their oscillations rho_ti
        let mut xs: Vec<BigMat> = Vec::new();
        let mut rhos: Vec<f64> = Vec::new();
        let mut all_couple = true;
        for ti in 0..t {
            let x = ti * s; // active site (ti, 0)
            let y = x + 1; // inert neighbor (ti, 1)
            let mut d: BigMat = vec![vec![Big::from(0), Big::from(0)], vec![Big::from(0), Big::from(0)]];
            for a in 0..2 {
                assert_eq!(im.w[2 * x + 1][a][0], im.w[2 * x + 1][a][1]);
                assert_eq!(im.w[2 * y + 1][0][a], im.w[2 * y + 1][1][a]);
                d[a][a] = Big::from(im.m[x][a])
                    .mul(&Big::from(im.w[2 * x + 1][a][0]))
                    .mul(&Big::from(im.w[2 * y + 1][0][a]));
            }
            let we: BigMat =
                (0..2).map(|a| (0..2).map(|b| Big::from(im.w[2 * x][a][b])).collect()).collect();
            all_couple &= coupling(&im, &base, 2 * x);
            xs.push(bmat_mul(&d, &we));
            let (hi, lo) = extremes(&im, 2 * x, x, (x + s) % 6);
            rhos.push(hi as f64 / lo as f64);
        }
        let taus: Vec<f64> = rhos.iter().map(|r| (r - 1.0) / (r + 1.0)).collect();
        let r_bound: f64 = taus.iter().product();
        let m = bmat_mul(&bmat_mul(&xs[0], &xs[1]), &xs[2]);
        assert_eq!(k, inert_const.mul(&btrace(&m)));
        assert_eq!(kc, inert_const.pow(2).mul(&btrace(&bmat_mul(&m, &m))));
        // two tags: K^2 - K~ = 2 c^2 det M exactly (unsigned form), so K~ != K^2 when det M != 0
        let c2 = inert_const.pow(2).mul(&Big::from(2));
        assert_eq!(
            k.pow(2).add(&c2.mul(&m[0][1].mul(&m[1][0]))),
            kc.add(&c2.mul(&m[0][0].mul(&m[1][1])))
        );
        if all_couple {
            coupled_outputs += 1;
            assert!(kc != k.pow(2), "two tags on one coupled winding cycle must break the identity");
        }
        // k-free bound: |log(K~/K^2)| <= Delta(M_rot) for every cyclic rotation (exact, via the
        // cross ratio of the 2 x 2 matrix), and Delta(M_e) <= 2 log rho_e prod_(f != e) tau_f when
        // the edge e is the rightmost factor (floating point, Birkhoff contraction (B1)).
        let k2 = k.pow(2);
        let mut min_delta = f64::INFINITY;
        for (rot, e_last) in [((0, 1, 2), 2usize), ((1, 2, 0), 0), ((2, 0, 1), 1)] {
            let mr = bmat_mul(&bmat_mul(&xs[rot.0], &xs[rot.1]), &xs[rot.2]);
            let (p, q2) = (mr[0][0].mul(&mr[1][1]), mr[0][1].mul(&mr[1][0]));
            let (num, den) = if p.cmpb(&q2) != Ordering::Less { (p, q2) } else { (q2, p) };
            // e^-Delta <= kc / k^2 <= e^Delta, cross-multiplied with e^Delta = num / den
            assert!(kc.mul(&num).cmpb(&k2.mul(&den)) != Ordering::Less);
            assert!(kc.mul(&den).cmpb(&k2.mul(&num)) != Ordering::Greater);
            let delta = num.ln() - den.ln();
            min_delta = min_delta.min(delta);
            let bound = 2.0 * rhos[e_last].ln()
                * (0..t).filter(|&f| f != e_last).map(|f| taus[f]).product::<f64>();
            assert!(delta <= bound + 1e-12, "Delta(M_e) bound violated");
            max_bound_use = max_bound_use.max(delta / bound);
            if rot == (0, 1, 2) {
                let min_all = (0..t)
                    .map(|e| 2.0 * rhos[e].ln() * (0..t).filter(|&f| f != e).map(|f| taus[f]).product::<f64>())
                    .fold(f64::INFINITY, f64::min);
                if delta > min_all + 1e-12 {
                    fixed_rotation_exceeds += 1;
                }
            }
        }
        max_log_over_delta = max_log_over_delta.max((kc.ln() - k2.ln()).abs() / min_delta);
        // eigenvalues of the 2 x 2 positive matrix M (floating point)
        let mf: Vec<Vec<f64>> = m.iter().map(|r| r.iter().map(|b| b.f()).collect()).collect();
        let (tr, det) = (mf[0][0] + mf[1][1], mf[0][0] * mf[1][1] - mf[0][1] * mf[1][0]);
        let disc = (tr * tr - 4.0 * det).max(0.0).sqrt();
        let (l0, l1) = ((tr + disc) / 2.0, (tr - disc) / 2.0);
        let q = l1 / l0;
        worst_gap = worst_gap.min(r_bound - q.abs());
        let ratio = (kc.ln() - k.pow(2).ln()).exp();
        let predicted = (1.0 + q * q) / ((1.0 + q) * (1.0 + q));
        max_ratio_dev = max_ratio_dev.max((ratio - predicted).abs());
        assert!(q.abs() <= r_bound + 1e-12, "Birkhoff bound violated");
    }
    println!(
        "  {name}\n    exact: K = c tr M, K~ = c^2 tr M^2 for all {} outputs; Birkhoff |l1/l0| <= prod (rho_e-1)/(rho_e+1): min slack {:.3e}; K~/K^2 = (1+q^2)/(1+q)^2 to {:.1e}",
        outputs.len(),
        worst_gap,
        max_ratio_dev
    );
    println!(
        "    exact: K^2 - K~ = 2 c^2 det M at all outputs; all three cycle edges couple at {coupled_outputs} outputs, and K~ != K^2 at each of them"
    );
    println!(
        "    k-free bound: e^-Delta(M_rot) <= K~/K^2 <= e^Delta(M_rot) exactly for every rotation; Delta(M_e) <= 2 log rho_e prod_(f!=e) tau_f (rightmost e) at all outputs, max ratio {:.4}; max |log(K~/K^2)| / min_rot Delta = {:.4}; fixed rotation exceeds min_e bound at {} outputs",
        max_bound_use, max_log_over_delta, fixed_rotation_exceeds
    );

    // C3. Toy cycle: the Birkhoff bound is attained; the k-free bound for comparison.
    let eta = Q::new(1, 2);
    let rho = Q::one().add(eta).div(Q::one().sub(eta));
    let r = rho.sub(Q::one()).div(rho.add(Q::one())).pow(3);
    let lower = Q::one().add(r.pow(2)).div(Q::one().add(r).pow(2));
    println!(
        "  toy 3-cycle: rho = {rho}, r = ((rho-1)/(rho+1))^3 = {r}, (1+r^2)/(1+r)^2 = {lower} = K~/K^2 = (65/64)/(81/64)"
    );
    assert_eq!(lower, Q::new(65, 81));
    // M is proportional to [[1+r, 1-r], [1-r, 1+r]]: Delta(M) = 2 log((1+r)/(1-r)) = 2 log(9/7)
    let delta_toy = 2.0 * (9.0f64 / 7.0).ln();
    let bound_toy = 2.0 * 3.0f64.ln() * 0.25;
    let log_toy = (65.0f64 / 81.0).ln().abs();
    println!(
        "  toy 3-cycle, k-free bound: |log(K~/K^2)| = {log_toy:.4} <= Delta(M) = 2 log(9/7) = {delta_toy:.4} <= 2 log(rho) tau^2 = {bound_toy:.4}"
    );
    assert!(log_toy <= delta_toy && delta_toy <= bound_toy);
}

// ---------------------------------------------------------------- part D: scope of the hypothesis

fn small(b: &Big) -> u128 {
    assert!(b.0.len() <= 2);
    b.0[0] as u128 + if b.0.len() == 2 { (b.0[1] as u128) << 64 } else { 0 }
}

fn part_d() {
    println!();
    println!("[D] Scope of the hypothesis (examples of the independent check, recomputed)");

    // D1. Three tags on a coupled 2-cycle winding the time direction: twisted, yet K~ = K^2.
    let base = ring(2);
    let a: Vec<Vec<u64>> = vec![vec![2, 4, 1], vec![1, 2, 4], vec![4, 1, 2]]; // circ(2,4,1)
    let b: Vec<Vec<u64>> = vec![vec![2, 2, 1], vec![2, 1, 1], vec![1, 1, 1]];
    let im = IntModel { k: 3, m: vec![vec![1; 3]; 2], w: vec![a, b] };
    assert!(coupling(&im, &base, 0) && coupling(&im, &base, 1));
    let k = zb_brute(&base, &im);
    assert_eq!(small(&k), 28);
    for deg in [2usize, 3] {
        let cover = ring(2 * deg);
        let (sp, ep) = projection(2, 1, deg, 1, 1);
        check_cover(&base, &cover, &sp, &ep, deg);
        let twisted = !trivially_covered(&base, &cover, &sp, &ep, &[true, true], &[false, false], deg);
        assert!(twisted);
        let kc = zb_brute(&cover, &lift_int(&im, &sp, &ep));
        println!(
            "  three tags, tables circ(2,4,1) and [[2,2,1],[2,1,1],[1,1,1]] on a coupled time 2-cycle: time {deg}-fold cover twisted: {twisted}; K = {}, K~ = {}, K^{deg} = {}",
            small(&k),
            small(&kc),
            small(&k.pow(deg as u32))
        );
        if deg == 2 {
            assert_eq!(small(&kc), 784);
        } else {
            assert!(kc != k.pow(3));
        }
    }

    // D2. A coupled cycle of homology class (2,1) on the 2 x 5 torus (time side 2, space side 5).
    let (t, s, dirs) = (2usize, 5usize, 2usize);
    let base = torus(t, s, dirs);
    let mut cyc_sites = Vec::new();
    let mut cyc_edges = Vec::new();
    let (mut ti, mut si) = (0usize, 0usize);
    for dir in [0usize, 1, 0, 1, 0, 1, 0, 1, 1] {
        let x = ti * s + si;
        cyc_sites.push(x);
        cyc_edges.push(x * dirs + dir);
        if dir == 0 {
            ti = (ti + 1) % t;
        } else {
            si = (si + 1) % s;
        }
    }
    assert_eq!((ti, si), (0, 0));
    let mut sorted = cyc_sites.clone();
    sorted.sort();
    sorted.dedup();
    assert_eq!(sorted.len(), 9, "the (2,1) cycle is simple");
    let active: Vec<bool> = (0..base.sites).map(|x| cyc_sites.contains(&x)).collect();
    let excluded: Vec<bool> = (0..base.edges.len()).map(|e| !cyc_edges.contains(&e)).collect();
    let covers = [("time double cover 4x5", 2usize, 1usize), ("space double cover 2x10", 1, 2), ("time triple cover 6x5", 3, 1)];
    let mut equal = [0usize; 3];
    let seeds = 8u64;
    for seed in 0..seeds {
        let mut rng = Lcg(1000 + seed);
        let w: Vec<Vec<Vec<u64>>> = (0..base.edges.len())
            .map(|e| {
                if excluded[e] {
                    vec![vec![1, 1], vec![1, 1]]
                } else {
                    loop {
                        let tb: Vec<Vec<u64>> =
                            (0..2).map(|_| (0..2).map(|_| rng.next() % 9 + 1).collect()).collect();
                        if tb[0][0] * tb[1][1] != tb[0][1] * tb[1][0] {
                            break tb;
                        }
                    }
                }
            })
            .collect();
        let m: Vec<Vec<u64>> = (0..base.sites).map(|x| if active[x] { vec![1, 1] } else { vec![1, 0] }).collect();
        let im = IntModel { k: 2, m, w };
        let k = zb_brute(&base, &im);
        assert_eq!(k, zb_transfer(t, s, dirs, &im));
        for (ic, &(_, a, bb)) in covers.iter().enumerate() {
            let cover = torus(a * t, bb * s, dirs);
            let (sp, ep) = projection(t, s, a, bb, dirs);
            let deg = a * bb;
            check_cover(&base, &cover, &sp, &ep, deg);
            let imc = lift_int(&im, &sp, &ep);
            let kc = if bb == 1 { zb_transfer(a * t, s, dirs, &imc) } else { zb_brute(&cover, &imc) };
            if kc == k.pow(deg as u32) {
                equal[ic] += 1;
            }
        }
    }
    for (ic, &(name, a, bb)) in covers.iter().enumerate() {
        let cover = torus(a * t, bb * s, dirs);
        let (sp, ep) = projection(t, s, a, bb, dirs);
        let untwisted = trivially_covered(&base, &cover, &sp, &ep, &active, &excluded, a * bb);
        println!(
            "  coupled (2,1) cycle on the 2x5 torus, {name}: cycle lifts to closed walks: {untwisted}; K~ = K^d at {}/{seeds} random coupled tables",
            equal[ic]
        );
        if untwisted {
            assert_eq!(equal[ic], seeds as usize);
        }
    }
}

fn main() {
    part_a();
    let scenarios = part_b();
    part_c(&scenarios);
    part_d();
    println!();
    println!("all checks passed");
}
