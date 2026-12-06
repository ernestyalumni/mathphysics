//! YM-R71 second review (critic b): exact checks of the temporal-slab cover argument.
//!
//!     cargo run --release --offline --example ym_r71_review_b -- constants
//!     cargo run --release --offline --example ym_r71_review_b -- graph
//!     cargo run --release --offline --example ym_r71_review_b -- group q8 theta
//!     cargo run --release --offline --example ym_r71_review_b -- group 2t theta
//!     cargo run --release --offline --example ym_r71_review_b -- group q8 square
//!     cargo run --release --offline --example ym_r71_review_b -- group 2t square
//!     cargo run --release --offline --example ym_r71_review_b -- group q8 square 1,3,2,4,1   (optional widths)
//!     cargo run --release --offline --example ym_r71_review_b -- bessel
//!
//! Identities are asserted; measured quantities are printed. The `bessel` part is a floating-point
//! sanity check only. Notation and purpose: notes/YM-R71-claude-review-b.md.
use std::collections::{HashMap, HashSet};

use exact_transfer::exact::{
    common_denominator, from_big, integer, power_q, q, ratio, to_f64, IntMatrix, Q, QMatrix,
};
use num_bigint::BigInt;
use num_traits::{One, ToPrimitive, Zero};

fn big(v: i128) -> BigInt {
    BigInt::from(v)
}

fn qq(n: i128, d: i128) -> Q {
    Q::new(big(n), big(d))
}

// ---------------------------------------------------------------------------------------------
// Part 1. Constants of the paper, in exact rational arithmetic.
// ---------------------------------------------------------------------------------------------

fn constants() {
    let delta = qq(1, 100 * 257 * 257);
    let dmax = integer(256);
    let d2 = &dmax * &dmax;
    let theta = qq(1, 514); // a/2 with a = 1/(D+1)
    // Rational enclosure of e from the Taylor series: sum to 1/12! plus remainder below 2/13!.
    let mut e_lo = Q::zero();
    let mut factorial = BigInt::one();
    for k in 0..=12u32 {
        if k > 0 {
            factorial *= k;
        }
        e_lo += Q::new(BigInt::one(), factorial.clone());
    }
    let e_hi = &e_lo + Q::new(big(2), factorial * 13);
    let e_up = q("27183/10000");
    assert!(e_hi < e_up && e_lo > q("27182/10000"));

    // Paper: 2 e delta / (1 - 2 e delta D^2) < a/2.
    let x = integer(2) * &e_up * &delta;
    assert!(&x * &d2 < Q::one());
    let paper = &x / (Q::one() - &x * &d2);
    assert!(paper < theta);
    println!("disk (paper form, e<27183/10000): departure bound {} < a/2 = {}", to_f64(&paper), to_f64(&theta));

    // Independent form: each deletion costs at most 1/(1-theta); at most (D+1)|C|-1 deletions.
    let e1 = power_q(&q("514/513"), 257);
    assert!(e1 < e_lo);
    let y = integer(2) * &delta * &e1;
    let mine = &y / (Q::one() - &y * &d2);
    assert!(mine < theta);
    let eta = &mine / (Q::one() - &mine); // bound on |Log| of each deletion ratio
    let radius = &theta / (&delta * &e1 * (Q::one() + &theta * &d2));
    println!(
        "disk (reviewer form, factor (514/513)^257 = {:.6}): departure bound {} ; |log Z(B,z)| <= {} |B| on |z|<=2",
        to_f64(&e1),
        to_f64(&mine),
        to_f64(&eta)
    );
    println!("largest radius closing the same induction with the same counting: {:.4}", to_f64(&radius));
    assert!(radius > integer(36));

    // Electric series bound: (1+q)/(1-q)^3 - 1 <= 10 q at q = 1/4 (the ratio is increasing in q).
    let quarter = qq(1, 4);
    let s = (Q::one() + &quarter) / power_q(&(Q::one() - &quarter), 3) - Q::one();
    assert!(s <= integer(10) * &quarter);
    println!("(1+q)/(1-q)^3-1 at q=1/4: {} <= 10q", s);

    // Explicit absolute constant c = 1/(41*100*257^2).
    // L = log(32/delta) < 96/5 because e^(1/5) > 18321/15000 (Taylor partial sum).
    let thirty_two_over_delta = integer(32) / &delta;
    assert!(thirty_two_over_delta == integer(211356800));
    assert!(power_q(&q("18321/15000"), 96) > thirty_two_over_delta);
    let c = qq(1, 41 * 100 * 257 * 257);
    // ell <= L(1 + 2 beta/3) + 1 <= (L+1)(1+beta) < (101/5)(1+beta); log(1+delta) >= delta - delta^2/2.
    let need = integer(2) * q("101/5") * &c;
    assert!(need <= &delta - &delta * &delta / integer(2));
    println!("explicit window constant c = 1/{} satisfies 2 ell(beta) c/(1+beta) <= log(1+delta) for all beta>0", 41 * 100 * 257 * 257);

    // Finite SU(2) example of the paper: t = 2^16, beta = 5, lambda = 2^-31, slab length 80.
    assert!(q("441/400") > q("109/100")); // sqrt(1+0.09) < 21/20, so exp(-alpha) < 3/4
    let qe = power_q(&q("3/4"), 80);
    let electric = (Q::one() + &qe) / power_q(&(Q::one() - &qe), 3) - Q::one();
    assert!(electric < delta);
    let xm = Q::new(big(160), BigInt::one() << 31);
    let magnetic = &xm / (Q::one() - &xm);
    assert!(magnetic < delta);
    let t: i128 = 65536;
    let m = t / 80;
    let last = t - (m - 1) * 80;
    assert!(m == 819 && (80..160).contains(&last));
    let marks = big(6) * big(2 * t).pow(3) * big(m);
    assert!(big(8) * &marks < (BigInt::one() << 69));
    let log2_paper = (8.0 * marks.to_f64().unwrap()).log2() - m as f64;
    let log2_mine = log2_paper + to_f64(&eta).log2();
    println!(
        "finite example: electric mark < {:.3e}, magnetic mark < {:.3e}, delta = {:.3e}; m = {}, last slab {}",
        to_f64(&electric),
        to_f64(&magnetic),
        to_f64(&delta),
        m,
        last
    );
    println!(
        "  kappa <= 8 M 2^-m = 2^{:.2} (paper < 2^-750); with the log bound eta: 2^{:.2}",
        log2_paper, log2_mine
    );
    let alpha5 = (0.3f64).asinh();
    let ell5 = ((32.0 / to_f64(&delta)).ln() / alpha5).ceil();
    println!("  recipe (1) at beta=5 gives ell = {} (the example uses 80)", ell5);
}

// ---------------------------------------------------------------------------------------------
// Part 2. The dependency graph of the marks on a periodic cubic spatial torus.
// ---------------------------------------------------------------------------------------------

fn graph() {
    let mut worst_square = 0usize;
    let mut worst_electric = 0usize;
    for side in 2..=5usize {
        let nv = side * side * side;
        let site = |x: usize, y: usize, z: usize| (x % side) + side * ((y % side) + side * (z % side));
        let coords = |v: usize| (v % side, (v / side) % side, v / (side * side));
        let shift = |v: usize, dir: usize| {
            let (x, y, z) = coords(v);
            match dir {
                0 => site(x + 1, y, z),
                1 => site(x, y + 1, z),
                _ => site(x, y, z + 1),
            }
        };
        // edge e = 3 v + dir from v to v + dir; plaquette (v, d1 < d2)
        let ne = 3 * nv;
        let edge_ends = |e: usize| (e / 3, shift(e / 3, e % 3));
        let mut plaquettes: Vec<(Vec<usize>, Vec<usize>)> = Vec::new();
        for v in 0..nv {
            for (d1, d2) in [(0, 1), (0, 2), (1, 2)] {
                let v1 = shift(v, d1);
                let v2 = shift(v, d2);
                let v12 = shift(v1, d2);
                let edges = vec![3 * v + d1, 3 * v1 + d2, 3 * v2 + d1, 3 * v + d2];
                plaquettes.push((edges, vec![v, v1, v12, v2]));
            }
        }
        let np = plaquettes.len();
        for m in 1..=5usize {
            // variables: cut (b,e), gauge (b,v), bridge (b,e)
            let cut = |b: usize, e: usize| (b % m) * ne + e;
            let gauge = |b: usize, v: usize| m * ne + b * nv + v;
            let bridge = |b: usize, e: usize| m * ne + m * nv + b * ne + e;
            let mut reads: Vec<Vec<usize>> = Vec::new();
            let mut is_square = Vec::new();
            for b in 0..m {
                for e in 0..ne {
                    let (s, t) = edge_ends(e);
                    let mut r = vec![cut(b, e), cut(b + 1, e), gauge(b, s), gauge(b, t)];
                    r.sort();
                    r.dedup();
                    reads.push(r);
                    is_square.push(false);
                }
                for (edges, verts) in &plaquettes {
                    let mut r = Vec::new();
                    for &e in edges {
                        r.push(cut(b, e));
                        r.push(cut(b + 1, e));
                        r.push(bridge(b, e));
                    }
                    for &v in verts {
                        r.push(gauge(b, v));
                    }
                    r.sort();
                    r.dedup();
                    reads.push(r);
                    is_square.push(true);
                }
            }
            let nvars = m * ne + m * nv + m * ne;
            let mut users: Vec<Vec<usize>> = vec![Vec::new(); nvars];
            for (i, r) in reads.iter().enumerate() {
                for &v in r {
                    users[v].push(i);
                }
            }
            let mut max_sq = 0;
            let mut max_el = 0;
            let mut max_users = 0;
            let neighbors = |i: usize| {
                let mut set: HashSet<usize> = HashSet::new();
                for &v in &reads[i] {
                    for &j in &users[v] {
                        if j != i {
                            set.insert(j);
                        }
                    }
                }
                set
            };
            for i in 0..reads.len() {
                let d = neighbors(i).len();
                if is_square[i] {
                    max_sq = max_sq.max(d);
                } else {
                    max_el = max_el.max(d);
                }
            }
            for u in &users {
                max_users = max_users.max(u.len());
            }
            assert!(max_sq <= 152 && max_el <= 52 && max_users <= 18);
            worst_square = worst_square.max(max_sq);
            worst_electric = worst_electric.max(max_el);
            // connected sets of size 3 through one square mark in the middle slab
            let x = (m / 2) * (ne + np) + ne + np / 2;
            assert!(is_square[x]);
            let nx = neighbors(x);
            let mut triples: HashSet<(usize, usize)> = HashSet::new();
            for &u in &nx {
                let nu = neighbors(u);
                for &v in nx.iter().chain(nu.iter()) {
                    if v != x && v != u {
                        triples.insert((u.min(v), u.max(v)));
                    }
                }
            }
            if side >= 4 && m >= 3 {
                println!(
                    "side {} slabs {}: marks {}, max degree square {} electric {}, max marks per variable {}, connected 3-sets through a square mark {}",
                    side,
                    m,
                    reads.len(),
                    max_sq,
                    max_el,
                    max_users,
                    triples.len()
                );
            }
        }
    }
    println!(
        "all sides 2..5 and 1..5 slabs: max square degree {} <= 152, max electric degree {} <= 52, D = 256",
        worst_square, worst_electric
    );
}

// ---------------------------------------------------------------------------------------------
// Part 3. Finite subgroups of SU(2) on small spatial complexes: the slab representation.
// ---------------------------------------------------------------------------------------------

/// Unit quaternions with doubled integer coordinates (2a, 2b, 2c, 2d).
fn qmul(p: [i64; 4], r: [i64; 4]) -> [i64; 4] {
    let [a1, b1, c1, d1] = p;
    let [a2, b2, c2, d2] = r;
    let out = [
        a1 * a2 - b1 * b2 - c1 * c2 - d1 * d2,
        a1 * b2 + b1 * a2 + c1 * d2 - d1 * c2,
        a1 * c2 - b1 * d2 + c1 * a2 + d1 * b2,
        a1 * d2 + b1 * c2 - c1 * b2 + d1 * a2,
    ];
    out.map(|v| {
        assert!(v % 2 == 0);
        v / 2
    })
}

struct Group {
    n: usize,
    mul: Vec<Vec<usize>>,
    inv: Vec<usize>,
    /// twice the SU(2) half trace tau = Re q
    a2: Vec<i64>,
    class: Vec<usize>,
    nclass: usize,
    id: usize,
    gens: Vec<usize>,
}

fn make_group(name: &str) -> Group {
    let generators: Vec<[i64; 4]> = match name {
        "q8" => vec![[0, 2, 0, 0], [0, 0, 2, 0]],
        "2t" => vec![[0, 2, 0, 0], [0, 0, 2, 0], [1, 1, 1, 1]],
        _ => panic!("group must be q8 or 2t"),
    };
    let mut elems = vec![[2, 0, 0, 0]];
    let mut i = 0;
    while i < elems.len() {
        for g in &generators {
            let p = qmul(elems[i], *g);
            if !elems.contains(&p) {
                elems.push(p);
            }
        }
        i += 1;
    }
    elems.sort();
    for e in &elems {
        assert!(e.iter().map(|v| v * v).sum::<i64>() == 4);
    }
    let n = elems.len();
    let index: HashMap<[i64; 4], usize> = elems.iter().enumerate().map(|(i, e)| (*e, i)).collect();
    let mul: Vec<Vec<usize>> =
        (0..n).map(|i| (0..n).map(|j| index[&qmul(elems[i], elems[j])]).collect()).collect();
    let id = index[&[2, 0, 0, 0]];
    let inv: Vec<usize> = (0..n).map(|i| (0..n).find(|&j| mul[i][j] == id).unwrap()).collect();
    let a2: Vec<i64> = elems.iter().map(|e| e[0]).collect();
    let mut class = vec![usize::MAX; n];
    let mut nclass = 0;
    for g in 0..n {
        if class[g] == usize::MAX {
            for h in 0..n {
                class[mul[mul[h][g]][inv[h]]] = nclass;
            }
            nclass += 1;
        }
    }
    let gens = generators.iter().map(|g| index[g]).collect();
    Group { n, mul, inv, a2, class, nclass, id, gens }
}

struct Complex {
    nv: usize,
    edges: Vec<(usize, usize)>,
    plaquettes: Vec<Vec<(usize, bool)>>,
}

fn make_complex(name: &str) -> Complex {
    match name {
        // two vertices, three parallel links, two bigons sharing the middle link
        "theta" => Complex {
            nv: 2,
            edges: vec![(0, 1), (0, 1), (0, 1)],
            plaquettes: vec![vec![(0, true), (1, false)], vec![(1, true), (2, false)]],
        },
        // one square: four vertices, four links, one plaquette
        "square" => Complex {
            nv: 4,
            edges: vec![(0, 1), (1, 2), (2, 3), (3, 0)],
            plaquettes: vec![vec![(0, true), (1, true), (2, true), (3, true)]],
        },
        _ => panic!("complex must be theta or square"),
    }
}

/// Weights: temporal one-link density k = (4 + 2 tau)/4 against normalized Haar (a positive class
/// function of mean one); magnetic factor v = (6 + 2 tau + 4 tau^2)/8 per plaquette and time slice.
fn kint(g: &Group, x: usize) -> i128 {
    (4 + g.a2[x]) as i128
}
fn vint(g: &Group, x: usize) -> i128 {
    let a = g.a2[x] as i128;
    6 + a + a * a
}
const K_SCALE: i128 = 4;
const V_SCALE: i128 = 8;

struct Model {
    g: Group,
    cx: Complex,
    ne: usize,
    np: usize,
    big_n: usize,
    pow_n: Vec<usize>,
    orbit: Vec<usize>,
    reps: Vec<usize>,
    sizes: Vec<usize>,
    /// vprod[mask][state] = product over plaquettes in mask of vint(holonomy)
    vprod: Vec<Vec<i128>>,
}

impl Model {
    fn digit(&self, x: usize, e: usize) -> usize {
        (x / self.pow_n[e]) % self.g.n
    }
    fn act(&self, gauge: &[usize], x: usize) -> usize {
        let g = &self.g;
        let mut y = 0;
        for (e, &(s, t)) in self.cx.edges.iter().enumerate() {
            let d = g.mul[g.mul[gauge[s]][self.digit(x, e)]][g.inv[gauge[t]]];
            y += d * self.pow_n[e];
        }
        y
    }
    fn holonomy(&self, p: usize, x: usize) -> usize {
        let g = &self.g;
        let mut h = g.id;
        for &(e, forward) in &self.cx.plaquettes[p] {
            let d = self.digit(x, e);
            h = g.mul[h][if forward { d } else { g.inv[d] }];
        }
        h
    }
    fn new(g: Group, cx: Complex) -> Model {
        let ne = cx.edges.len();
        let np = cx.plaquettes.len();
        let pow_n: Vec<usize> = (0..=ne).map(|e| g.n.pow(e as u32)).collect();
        let big_n = pow_n[ne];
        let mut model = Model {
            g,
            cx,
            ne,
            np,
            big_n,
            pow_n,
            orbit: vec![usize::MAX; big_n],
            reps: Vec::new(),
            sizes: Vec::new(),
            vprod: Vec::new(),
        };
        // gauge orbits by breadth-first search with single-vertex generator moves
        for x in 0..big_n {
            if model.orbit[x] != usize::MAX {
                continue;
            }
            let id = model.reps.len();
            model.reps.push(x);
            model.orbit[x] = id;
            let mut queue = vec![x];
            let mut k = 0;
            while k < queue.len() {
                let s = queue[k];
                k += 1;
                for v in 0..model.cx.nv {
                    for &gen in &model.g.gens {
                        let mut gauge = vec![model.g.id; model.cx.nv];
                        gauge[v] = gen;
                        let y = model.act(&gauge, s);
                        if model.orbit[y] == usize::MAX {
                            model.orbit[y] = id;
                            queue.push(y);
                        }
                    }
                }
            }
            model.sizes.push(queue.len());
        }
        let hol: Vec<Vec<usize>> = (0..np).map(|p| (0..big_n).map(|x| model.holonomy(p, x)).collect()).collect();
        // gauge invariance of the plaquette class
        for x in (0..big_n).step_by(97) {
            let gauge: Vec<usize> = (0..model.cx.nv).map(|v| (x + 5 * v + 1) % model.g.n).collect();
            let y = model.act(&gauge, x);
            for p in 0..np {
                assert_eq!(model.g.class[hol[p][x]], model.g.class[hol[p][y]]);
            }
        }
        model.vprod = (0..1usize << np)
            .map(|mask| {
                (0..big_n)
                    .map(|x| (0..np).filter(|p| mask >> p & 1 == 1).map(|p| vint(&model.g, hol[p][x])).product())
                    .collect()
            })
            .collect();
        model
    }

    /// One temporal step on a row vector: new(y) = sum_u old(u) prod_e kint(u_e^-1 y_e).
    fn convolve(&self, old: &[i128]) -> Vec<i128> {
        let g = &self.g;
        let mut cur = old.to_vec();
        for e in 0..self.ne {
            let stride = self.pow_n[e];
            let mut next = vec![0i128; cur.len()];
            for (y, slot) in next.iter_mut().enumerate() {
                let ye = (y / stride) % g.n;
                let base = y - ye * stride;
                let mut s: i128 = 0;
                for u in 0..g.n {
                    let v = cur[base + u * stride];
                    if v != 0 {
                        s = s.checked_add(v.checked_mul(kint(g, g.mul[g.inv[u]][ye])).unwrap()).unwrap();
                    }
                }
                *slot = s;
            }
            cur = next;
        }
        cur
    }
}

/// Per slab width: the coefficient matrices M^(k) on gauge orbits (entry (O, O') = integral of
/// the degree-k part of the slab kernel from the representative of O over the orbit O').
struct Slab {
    coeffs: Vec<QMatrix>,
    total: QMatrix,
}

fn popcount(x: usize) -> usize {
    x.count_ones() as usize
}

fn build_slabs(model: &Model, wmax: usize) -> Vec<Option<Slab>> {
    let g = &model.g;
    let (ne, np, nn) = (model.ne, model.np, model.big_n);
    let no = model.reps.len();
    let full = (1usize << np) - 1;
    // w-step convolution powers of the one-link weight, as class functions
    let mut kw: Vec<Vec<i128>> = vec![(0..g.n).map(|x| kint(g, x)).collect()];
    for _ in 1..wmax {
        let prev = kw.last().unwrap();
        let next: Vec<i128> =
            (0..g.n).map(|x| (0..g.n).map(|h| prev[h] * kint(g, g.mul[g.inv[h]][x])).sum()).collect();
        kw.push(next);
    }
    // all gauge images of each orbit representative, for the explicit gauge average
    let gauges: Vec<Vec<usize>> = (0..g.n.pow(model.cx.nv as u32))
        .map(|mut c| {
            (0..model.cx.nv)
                .map(|_| {
                    let d = c % g.n;
                    c /= g.n;
                    d
                })
                .collect()
        })
        .collect();
    let images: Vec<Vec<usize>> =
        model.reps.iter().map(|&r| gauges.iter().map(|gauge| model.act(gauge, r)).collect()).collect();
    let mut numer: Vec<Vec<Vec<Vec<BigInt>>>> =
        vec![vec![vec![vec![BigInt::zero(); no]; no]; ne + np + 1]; wmax + 1];
    let mut r1: Vec<Vec<Vec<BigInt>>> = vec![vec![vec![BigInt::zero(); no]; no]; wmax + 1];
    let mut den: Vec<BigInt> = vec![BigInt::one(); wmax + 1];
    let mut den1: Vec<BigInt> = vec![BigInt::one(); wmax + 1];
    let mut coef: Vec<Vec<Vec<BigInt>>> = vec![Vec::new(); wmax + 1];
    let nct = g.nclass.pow(ne as u32);
    for w in 1..=wmax {
        let dw = big(K_SCALE).pow(w as u32) * big(g.n as i128).pow(w as u32 - 1);
        let mut kwc = vec![BigInt::zero(); g.nclass];
        for x in 0..g.n {
            assert!(kw[w - 1][x] > 0);
            kwc[g.class[x]] = big(kw[w - 1][x]);
        }
        for x in 0..g.n {
            assert!(big(kw[w - 1][x]) == kwc[g.class[x]]); // class function
        }
        let total: i128 = kw[w - 1].iter().sum();
        assert!(big(total) == &dw * big(g.n as i128)); // the normalized w-step density has mean one
        let lb = kwc.iter().fold(BigInt::one(), |acc, v| exact_transfer::exact::lcm(&acc, v));
        den1[w] = big(nn as i128) * dw.pow(ne as u32) * big(V_SCALE).pow((np * w) as u32);
        den[w] = &den1[w] * lb.pow(ne as u32);
        coef[w] = (0..nct)
            .map(|c| {
                let cls: Vec<usize> = (0..ne).map(|e| (c / g.nclass.pow(e as u32)) % g.nclass).collect();
                (0..1usize << ne)
                    .map(|a| {
                        let mut v = dw.pow((ne - popcount(a)) as u32);
                        for e in 0..ne {
                            if a >> e & 1 == 1 {
                                v *= &kwc[cls[e]] - &dw;
                            }
                            v *= &lb / &kwc[cls[e]];
                        }
                        v
                    })
                    .collect()
            })
            .collect();
    }
    for (i, &rep) in model.reps.iter().enumerate() {
        // rows[mask](y) = sum over paths from rep of prod_s V_mask(u_s) prod kint, slices 0..w-1
        let mut rows: Vec<Vec<i128>> = (0..1usize << np)
            .map(|mask| {
                let mut r = vec![0i128; nn];
                r[rep] = model.vprod[mask][rep];
                r
            })
            .collect();
        let rep_digits: Vec<usize> = (0..ne).map(|e| model.digit(rep, e)).collect();
        for w in 1..=wmax {
            rows = rows.iter().map(|r| model.convolve(r)).collect();
            let mut acc: HashMap<(usize, usize), Vec<i128>> = HashMap::new();
            for y in 0..nn {
                let o = model.orbit[y];
                let mut c = 0;
                for e in (0..ne).rev() {
                    c = c * g.nclass + g.class[g.mul[g.inv[rep_digits[e]]][model.digit(y, e)]];
                }
                let entry = acc.entry((o, c)).or_insert_with(|| vec![0i128; 1 << np]);
                for s in 0..1usize << np {
                    // numerator of E_bridge[prod_{p in s} f_p], by inclusion-exclusion over subsets
                    let mut v: i128 = 0;
                    for sp in 0..1usize << np {
                        if sp & !s != 0 {
                            continue;
                        }
                        let scale = V_SCALE.pow(((np - popcount(sp)) * w) as u32);
                        let term = rows[sp][y].checked_mul(scale).unwrap();
                        v = if popcount(s ^ sp) % 2 == 0 { v.checked_add(term) } else { v.checked_sub(term) }
                            .unwrap();
                    }
                    entry[s] = entry[s].checked_add(v).unwrap();
                }
                r1[w][i][o] += big(rows[full][y]);
            }
            for ((o, c), sums) in &acc {
                for a in 0..1usize << ne {
                    for (s, &sum) in sums.iter().enumerate() {
                        if sum != 0 {
                            numer[w][popcount(a) + popcount(s)][i][*o] += &coef[w][*c][a] * big(sum);
                        }
                    }
                }
            }
            // explicit average over independent vertex gauges at the right cut equals the orbit sum
            for o in 0..no {
                let s: BigInt = images[o].iter().map(|&y| big(rows[full][y])).sum();
                assert!(s * big(model.sizes[o] as i128) == &r1[w][i][o] * big(gauges.len() as i128));
            }
            // magnetic factor of slice w, which belongs to the next width
            for (mask, r) in rows.iter_mut().enumerate() {
                for (y, v) in r.iter_mut().enumerate() {
                    *v = v.checked_mul(model.vprod[mask][y]).unwrap();
                }
            }
        }
    }
    let mut slabs: Vec<Option<Slab>> = vec![None];
    for w in 1..=wmax {
        let coeffs: Vec<QMatrix> = numer[w]
            .iter()
            .map(|mat| mat.iter().map(|row| row.iter().map(|v| ratio(v, &den[w])).collect()).collect())
            .collect();
        let total: QMatrix = r1[w].iter().map(|row| row.iter().map(|v| ratio(v, &den1[w])).collect()).collect();
        for i in 0..no {
            for o in 0..no {
                // no marks: the constant kernel (rank-one projection onto constants)
                assert!(coeffs[0][i][o] == qq(model.sizes[o] as i128, nn as i128));
                let s: Q = coeffs.iter().map(|c| c[i][o].clone()).sum();
                assert!(s == total[i][o]);
            }
        }
        slabs.push(Some(Slab { coeffs, total }));
    }
    slabs
}

fn fine_step(model: &Model) -> QMatrix {
    let g = &model.g;
    let (ne, np, nn) = (model.ne, model.np, model.big_n);
    let no = model.reps.len();
    let full = (1usize << np) - 1;
    let mut m = vec![vec![BigInt::zero(); no]; no];
    for (i, &rep) in model.reps.iter().enumerate() {
        for y in 0..nn {
            let mut k: i128 = 1;
            for e in 0..ne {
                k *= kint(g, g.mul[g.inv[model.digit(rep, e)]][model.digit(y, e)]);
            }
            m[i][model.orbit[y]] += big(k);
        }
        for o in 0..no {
            m[i][o] *= big(model.vprod[full][rep]);
        }
    }
    let scale = big(nn as i128) * big(V_SCALE).pow(np as u32) * big(K_SCALE).pow(ne as u32);
    m.iter().map(|row| row.iter().map(|v| ratio(v, &scale)).collect()).collect()
}

fn to_int(mats: &[QMatrix]) -> (Vec<IntMatrix>, BigInt) {
    let common = common_denominator(mats.iter().flatten().flatten());
    let ints = mats
        .iter()
        .map(|m| m.iter().map(|row| row.iter().map(|v| (v * from_big(&common)).to_integer()).collect()).collect())
        .collect();
    (ints, common)
}

fn mm(a: &IntMatrix, b: &IntMatrix) -> IntMatrix {
    let m = b[0].len();
    let mut out = vec![vec![BigInt::zero(); m]; a.len()];
    for (i, row) in a.iter().enumerate() {
        for (l, x) in row.iter().enumerate() {
            if x.is_zero() {
                continue;
            }
            for j in 0..m {
                out[i][j] += x * &b[l][j];
            }
        }
    }
    out
}

fn add_into(acc: &mut IntMatrix, x: &IntMatrix) {
    for (r, s) in acc.iter_mut().zip(x) {
        for (u, v) in r.iter_mut().zip(s) {
            *u += v;
        }
    }
}

fn trace_int(a: &IntMatrix) -> BigInt {
    (0..a.len()).map(|i| a[i][i].clone()).sum()
}

/// Formal series of the periodic trace of the slab product, truncated at `order`.
fn series_trace(ints: &[&(Vec<IntMatrix>, BigInt)], order: usize) -> Vec<Q> {
    let mut poly: Vec<IntMatrix> = ints[0].0.iter().take(order + 1).cloned().collect();
    let mut scale = ints[0].1.clone();
    for (coeffs, s) in &ints[1..] {
        let top = (poly.len() - 1 + coeffs.len() - 1).min(order);
        let mut next: Vec<Option<IntMatrix>> = vec![None; top + 1];
        for (i, p) in poly.iter().enumerate() {
            for (j, c) in coeffs.iter().enumerate() {
                if i + j > order {
                    break;
                }
                let prod = mm(p, c);
                match &mut next[i + j] {
                    None => next[i + j] = Some(prod),
                    Some(acc) => add_into(acc, &prod),
                }
            }
        }
        poly = next.into_iter().map(|x| x.unwrap()).collect();
        scale *= s;
    }
    poly.iter().map(|p| ratio(&trace_int(p), &scale)).collect()
}

fn log_series(z: &[Q]) -> Vec<Q> {
    assert!(z[0] == Q::one());
    let mut out = vec![Q::zero(); z.len()];
    for k in 1..z.len() {
        let mut corr = Q::zero();
        for j in 1..k {
            corr += integer(j as i64) * &out[j] * &z[k - j];
        }
        out[k] = &z[k] - corr / integer(k as i64);
    }
    out
}

fn product_trace(mats: &[&QMatrix]) -> Q {
    let ints: Vec<(Vec<IntMatrix>, BigInt)> = mats.iter().map(|m| to_int(&[(*m).clone()])).collect();
    let mut acc = ints[0].0[0].clone();
    let mut scale = ints[0].1.clone();
    for (m, s) in &ints[1..] {
        acc = mm(&acc, &m[0]);
        scale *= s;
    }
    ratio(&trace_int(&acc), &scale)
}

type CInt = (BigInt, BigInt);
struct CMat {
    re: IntMatrix,
    im: IntMatrix,
}

fn cmul(a: &CMat, b: &CMat) -> CMat {
    let (ac, bd, ad, bc) = (mm(&a.re, &b.re), mm(&a.im, &b.im), mm(&a.re, &b.im), mm(&a.im, &b.re));
    let n = ac.len();
    let mut re = ac;
    let mut im = ad;
    for i in 0..n {
        for j in 0..n {
            re[i][j] -= &bd[i][j];
            im[i][j] += &bc[i][j];
        }
    }
    CMat { re, im }
}

fn ctrace(a: &CMat) -> CInt {
    (trace_int(&a.re), trace_int(&a.im))
}

fn cprod(x: &CInt, y: &CInt) -> CInt {
    (&x.0 * &y.0 - &x.1 * &y.1, &x.0 * &y.1 + &x.1 * &y.0)
}

/// Integer form of the slab matrix at z = (p + i q)/r: sum_k (p + i q)^k r^(K-k) C_k.
fn eval_gauss(coeffs: &[IntMatrix], z: (i64, i64, i64)) -> CMat {
    let (p, qn, r) = z;
    let top = coeffs.len() - 1;
    let n = coeffs[0].len();
    let mut re = vec![vec![BigInt::zero(); n]; n];
    let mut im = vec![vec![BigInt::zero(); n]; n];
    let mut power: CInt = (BigInt::one(), BigInt::zero());
    for (k, c) in coeffs.iter().enumerate() {
        let rk = BigInt::from(r).pow((top - k) as u32);
        let (wr, wi) = (&power.0 * &rk, &power.1 * &rk);
        for i in 0..n {
            for j in 0..n {
                if !c[i][j].is_zero() {
                    re[i][j] += &wr * &c[i][j];
                    im[i][j] += &wi * &c[i][j];
                }
            }
        }
        power = cprod(&power, &(BigInt::from(p), BigInt::from(qn)));
    }
    CMat { re, im }
}

fn chain(ints: &[&(Vec<IntMatrix>, BigInt)], zs: &[(i64, i64, i64)]) -> CMat {
    let mut acc = eval_gauss(&ints[0].0, zs[0]);
    for (slab, z) in ints[1..].iter().zip(&zs[1..]) {
        acc = cmul(&acc, &eval_gauss(&slab.0, *z));
    }
    acc
}

fn convolve_big(model: &Model, old: &[BigInt]) -> Vec<BigInt> {
    let g = &model.g;
    let mut cur = old.to_vec();
    for e in 0..model.ne {
        let stride = model.pow_n[e];
        let mut next = vec![BigInt::zero(); cur.len()];
        for (y, slot) in next.iter_mut().enumerate() {
            let ye = (y / stride) % g.n;
            let base = y - ye * stride;
            for u in 0..g.n {
                let v = &cur[base + u * stride];
                if !v.is_zero() {
                    *slot += v * big(kint(g, g.mul[g.inv[u]][ye]));
                }
            }
        }
        cur = next;
    }
    cur
}

/// R67b-style reduction: temporal links gauge-fixed except one closing seam, Tr[(VK)^n P] as a
/// twisted trace; also the trace with no gauge projection at all, Tr[(VK)^n].
fn seam_traces(model: &Model, steps: &[usize]) -> Vec<(Q, Q)> {
    let (ne, np, nn) = (model.ne, model.np, model.big_n);
    let full = (1usize << np) - 1;
    let ng = model.g.n.pow(model.cx.nv as u32);
    let gauges: Vec<Vec<usize>> = (0..ng)
        .map(|mut c| {
            (0..model.cx.nv)
                .map(|_| {
                    let d = c % model.g.n;
                    c /= model.g.n;
                    d
                })
                .collect()
        })
        .collect();
    let nmax = *steps.iter().max().unwrap();
    let mut twisted = vec![Q::zero(); steps.len()];
    let mut plain = vec![Q::zero(); steps.len()];
    for (o, &rep) in model.reps.iter().enumerate() {
        let mut row = vec![BigInt::zero(); nn];
        row[rep] = BigInt::one();
        for n in 1..=nmax {
            for (y, v) in row.iter_mut().enumerate() {
                *v *= big(model.vprod[full][y]);
            }
            row = convolve_big(model, &row);
            if let Some(idx) = steps.iter().position(|&s| s == n) {
                let norm = big(V_SCALE).pow((np * n) as u32)
                    * big(K_SCALE).pow((ne * n) as u32)
                    * big(nn as i128).pow(n as u32 - 1);
                let weight = qq(model.sizes[o] as i128, nn as i128);
                let tw: BigInt = gauges.iter().map(|gauge| row[model.act(gauge, rep)].clone()).sum();
                twisted[idx] += &weight * ratio(&tw, &(&norm * big(ng as i128)));
                plain[idx] += &weight * ratio(&row[rep], &norm);
            }
        }
    }
    twisted.into_iter().zip(plain).collect()
}

fn first_nonzero(v: &[Q]) -> Option<usize> {
    v.iter().position(|x| !x.is_zero())
}

fn group(gname: &str, cname: &str, widths: Option<&String>) {
    let model = Model::new(make_group(gname), make_complex(cname));
    let no = model.reps.len();
    println!(
        "group {} (order {}, {} classes), complex {} ({} vertices, {} links, {} plaquettes): {} link states, {} gauge orbits",
        gname,
        model.g.n,
        model.g.nclass,
        cname,
        model.cx.nv,
        model.ne,
        model.np,
        model.big_n,
        no
    );
    let list: Vec<usize> = match widths {
        Some(text) => text.split(',').map(|w| w.parse().expect("slab width")).collect(),
        None => vec![2, 3, 2, 4, 2],
    };
    assert!(list.len() == 5 && list.iter().all(|&w| (1..=4).contains(&w)) && list[0] + list[list.len() - 1] <= 4);
    let m = list.len();
    let t: usize = list.iter().sum();
    let wmax = 4;
    let slabs = build_slabs(&model, wmax);
    println!(
        "slab kernels for widths 1..{}: explicit average over independent vertex gauges = orbit sum; marks off = constant kernel; sum of degrees = full kernel",
        wmax
    );
    let ints: Vec<Option<(Vec<IntMatrix>, BigInt)>> =
        slabs.iter().map(|s| s.as_ref().map(|s| to_int(&s.coeffs))).collect();
    let slab_of = |w: usize| ints[w].as_ref().unwrap();
    let total_of = |w: usize| &slabs[w].as_ref().unwrap().total;

    // fine transfer with the gauge projection at every time step
    let fine = fine_step(&model);
    let (fine_int, fine_scale) = to_int(&[fine]);
    let fine_trace = |n: usize| {
        let mut acc = fine_int[0].clone();
        for _ in 1..n {
            acc = mm(&acc, &fine_int[0]);
        }
        ratio(&trace_int(&acc), &fine_scale.pow(n as u32))
    };
    let (z_t, z_2t) = (fine_trace(t), fine_trace(2 * t));

    let double: Vec<usize> = list.iter().chain(list.iter()).cloned().collect();
    let mut rotated = double.clone();
    rotated.rotate_left(3);
    let mut merged: Vec<usize> = list[..m - 1].to_vec();
    merged.push(list[m - 1] + list[0]);
    merged.extend_from_slice(&list[1..]);
    let mut swapped = list.clone();
    swapped.swap(1, 2);
    let permuted: Vec<usize> = list.iter().chain(swapped.iter()).cloned().collect();
    let z1 = |ws: &[usize]| product_trace(&ws.iter().map(|&w| total_of(w)).collect::<Vec<_>>());
    assert!(z1(&list) == z_t);
    for ws in [&double, &rotated, &merged, &permuted] {
        assert!(z1(ws) == z_2t);
    }
    println!("short list {:?} (t = {}), double = list twice", list, t);
    println!(
        "  slab product at z=1 equals the fine projected transfer at t and 2t (also for the rotated, seam-merged {:?} and permuted {:?} doubles)",
        merged, permuted
    );
    let ratio_cover = &z_t * &z_t / &z_2t;
    assert!(ratio_cover >= Q::one()); // kappa >= 0
    println!(
        "  Z_t = {:.15e}, Z_2t = {:.15e}, Z_t^2/Z_2t - 1 = {:.6e} (exact rational, kappa = log of 1 plus this)",
        to_f64(&z_t),
        to_f64(&z_2t),
        to_f64(&(&ratio_cover - Q::one()))
    );
    if model.big_n <= 4096 {
        let traces = seam_traces(&model, &[t, 2 * t]);
        assert!(traces[0].0 == z_t && traces[1].0 == z_2t);
        assert!(traces[0].1 != z_t && traces[1].1 != z_2t);
        println!(
            "  single closing seam (one gauge projection per period) reproduces Z_t and Z_2t; no projection gives Z_t = {:.15e} instead",
            to_f64(&traces[0].1)
        );
    }

    // formal series with one parameter per slab, specialized to a common z
    let order = if no <= 40 { m + 5 } else { m + 1 };
    let refs = |ws: &[usize]| ws.iter().map(|&w| slab_of(w)).collect::<Vec<_>>();
    let ls = log_series(&series_trace(&refs(&list), order));
    let ld = log_series(&series_trace(&refs(&double), order));
    let defect: Vec<Q> = ls.iter().zip(&ld).map(|(a, b)| integer(2) * a - b).collect();
    assert!(defect[..m].iter().all(|x| x.is_zero()));
    assert!(ls[1..m].iter().all(|x| !x.is_zero()));
    println!(
        "  short log coefficients 1..{} are nonzero: {}",
        m - 1,
        ls[1..m].iter().map(|x| format!("{:.6e}", to_f64(x))).collect::<Vec<_>>().join(" ")
    );
    println!("  2 log Z_short - log Z_double: coefficients 0..{} vanish; degree {} = {}", m - 1, m, defect[m]);
    match first_nonzero(&defect) {
        Some(k) => println!("  first nonzero defect coefficient: degree {} = {:.6e}", k, to_f64(&defect[k])),
        None => println!("  defect vanishes through degree {}", order),
    }
    // second method for the first surviving coefficient: 2 Tr prod_b (D_b Q), Q = 1 - constant kernel
    let nn = model.big_n as i128;
    let qmat: QMatrix = (0..no)
        .map(|i| {
            (0..no)
                .map(|j| if i == j { Q::one() } else { Q::zero() } - qq(model.sizes[j] as i128, nn))
                .collect()
        })
        .collect();
    let dq: Vec<QMatrix> = list
        .iter()
        .map(|&w| {
            let (d, s) = to_int(&[slabs[w].as_ref().unwrap().coeffs[1].clone()]);
            let (qi, qs) = to_int(&[qmat.clone()]);
            let prod = mm(&d[0], &qi[0]);
            let sc = &s * &qs;
            prod.iter().map(|row| row.iter().map(|v| ratio(v, &sc)).collect()).collect()
        })
        .collect();
    let leading = integer(2) * product_trace(&dq.iter().collect::<Vec<_>>());
    assert!(leading == defect[m]);
    let nonzero_dq: Vec<bool> = dq.iter().map(|d| d.iter().flatten().any(|v| !v.is_zero())).collect();
    println!(
        "  independent value 2 Tr prod_b(D_b Q) agrees exactly; D_b Q nonzero for the slabs: {:?}",
        nonzero_dq
    );
    if no <= 40 {
        let lr = log_series(&series_trace(&refs(&rotated), order));
        assert!(lr == ld);
        println!("  doubled list rotated by three slabs (copy seam moved inside): identical series");
    }
    let short_order = m;
    let ls_short = &ls[..=short_order];
    for (name, ws) in [("seam-merged", &merged), ("permuted second copy", &permuted)] {
        let lx = log_series(&series_trace(&refs(ws), short_order));
        let d: Vec<Q> = ls_short.iter().zip(&lx).map(|(a, b)| integer(2) * a - b).collect();
        match first_nonzero(&d) {
            Some(k) => println!(
                "  {} double {:?}: same Z(1), but the defect is already nonzero at degree {} ({:.6e})",
                name,
                ws,
                k,
                to_f64(&d[k])
            ),
            None => println!("  {} double {:?}: defect vanishes through degree {}", name, ws, short_order),
        }
    }

    // multi-parameter factorization at Gaussian rational parameters
    let zs: Vec<(i64, i64, i64)> = vec![(2, 1, 3), (-1, 2, 5), (3, -2, 7), (1, 1, 2), (-2, -3, 11)];
    let zs2: Vec<(i64, i64, i64)> = vec![(1, -1, 4), (2, 3, 5), (-3, 1, 7), (1, 2, 3), (4, -1, 9)];
    let short_refs = refs(&list);
    let other = chain(&short_refs, &zs2);
    let mut violations = 0;
    for cut in 0..m {
        let mut z = zs.clone();
        z[cut] = (0, 0, 1);
        let tm = chain(&short_refs, &z);
        let tr = ctrace(&tm);
        assert!(cprod(&tr, &tr) == ctrace(&cmul(&tm, &tm)));
        // the same cut in only one copy (parameters not shared by the copies) does not factor
        if cprod(&tr, &ctrace(&other)) != ctrace(&cmul(&tm, &other)) {
            violations += 1;
        }
    }
    println!(
        "  every single slab parameter set to zero (others complex): Z_double = Z_short^2 exactly, {} of {} cuts",
        m, m
    );
    println!(
        "  cutting one copy only (unshared parameters): factorization fails at {} of {} cuts",
        violations, m
    );
}

fn bessel() {
    // log I_nu(beta) by its positive series, summed in log space
    let log_i = |nu: f64, beta: f64| {
        let terms: Vec<f64> = (0..4000)
            .map(|j| {
                let j = j as f64;
                (2.0 * j + nu) * (beta / 2.0).ln() - ln_gamma(j + 1.0) - ln_gamma(j + nu + 1.0)
            })
            .collect();
        let top = terms.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        top + terms.iter().map(|t| (t - top).exp()).sum::<f64>().ln()
    };
    let mut worst: f64 = 0.0;
    for &beta in &[0.05, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 50.0] {
        for k in 1..=12 {
            let r = (log_i(k as f64 + 1.0, beta) - log_i(k as f64, beta)).exp();
            let bound = (-((k as f64 + 0.5) / beta).asinh()).exp();
            assert!(r < bound);
            worst = worst.max(r / bound);
        }
    }
    println!("Bessel ratio bound r_k < exp(-asinh((k+1/2)/beta)): largest ratio r_k/bound = {:.6} (floating point)", worst);
    let beta = 5.0;
    for &w in &[65.0, 80.0] {
        let alpha = (1.5f64 / beta).asinh();
        let qv = (-w * alpha).exp();
        let bound = (1.0 + qv) / (1.0 - qv).powi(3) - 1.0;
        let exact: f64 = (1..200)
            .map(|j| {
                let rho = (log_i(j as f64 + 1.0, beta) - log_i(1.0, beta)).exp();
                ((j + 1) * (j + 1)) as f64 * rho.powf(w)
            })
            .sum();
        println!("beta=5, w={}: sup|p_w - 1| = {:.4e} (attained at the identity), series bound {:.4e}", w, exact, bound);
    }
}

fn ln_gamma(x: f64) -> f64 {
    // Lanczos approximation (g = 7, n = 9), adequate for this sanity check
    let c = [
        0.999_999_999_999_809_9,
        676.520_368_121_885_1,
        -1_259.139_216_722_402_8,
        771.323_428_777_653_1,
        -176.615_029_162_140_6,
        12.507_343_278_686_905,
        -0.138_571_095_265_720_12,
        9.984_369_578_019_572e-6,
        1.505_632_735_149_311_6e-7,
    ];
    if x < 0.5 {
        return (std::f64::consts::PI / (std::f64::consts::PI * x).sin()).ln() - ln_gamma(1.0 - x);
    }
    let x = x - 1.0;
    let mut a = c[0];
    let tt = x + 7.5;
    for (i, ci) in c.iter().enumerate().skip(1) {
        a += ci / (x + i as f64);
    }
    0.5 * (2.0 * std::f64::consts::PI).ln() + (x + 0.5) * tt.ln() - tt + a.ln()
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    match args.get(1).map(|s| s.as_str()) {
        Some("constants") => constants(),
        Some("graph") => graph(),
        Some("group") => group(&args[2], &args[3], args.get(4)),
        Some("bessel") => bessel(),
        _ => eprintln!("usage: constants | graph | group q8|2t theta|square | bessel"),
    }
}
