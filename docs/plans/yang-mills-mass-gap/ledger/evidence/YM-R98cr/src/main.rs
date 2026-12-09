//! YM-R98cr: independent check of the decisive constants of YM-R98c.
//!
//! Every analytic quantity is enclosed in an interval with rational endpoints.
//! Products and quotients are rounded outward to the dyadic grid 2^-PREC, so
//! every printed bound is rigorous.  Lattice geometry is checked by exact
//! integer enumeration.  Units: energies and rates are in units of 1/B,
//! couplings are x = bB, block times are tau = T0/B.

use num_bigint::BigInt;
use num_rational::BigRational;
use num_traits::{One, Signed, ToPrimitive, Zero};
use std::collections::{BTreeMap, BTreeSet, VecDeque};

type Q = BigRational;

const PREC: usize = 320;

fn q(n: i64, d: i64) -> Q {
    Q::new(BigInt::from(n), BigInt::from(d))
}

fn qi(n: i64) -> Q {
    Q::from_integer(BigInt::from(n))
}

fn round_down(x: &Q) -> Q {
    let s = BigInt::one() << PREC;
    let t = x * Q::from_integer(s.clone());
    Q::new(t.floor().to_integer(), s)
}

fn round_up(x: &Q) -> Q {
    let s = BigInt::one() << PREC;
    let t = x * Q::from_integer(s.clone());
    Q::new(t.ceil().to_integer(), s)
}

fn to_f64(x: &Q) -> f64 {
    let r = round_down(x);
    r.numer().to_f64().unwrap() / r.denom().to_f64().unwrap()
}

#[derive(Clone, Debug)]
struct Iv {
    lo: Q,
    hi: Q,
}

impl Iv {
    fn new(lo: Q, hi: Q) -> Iv {
        assert!(lo <= hi, "inverted interval");
        Iv { lo, hi }
    }
    fn pt(x: Q) -> Iv {
        Iv { lo: x.clone(), hi: x }
    }
    fn add(&self, o: &Iv) -> Iv {
        Iv::new(&self.lo + &o.lo, &self.hi + &o.hi)
    }
    fn sub(&self, o: &Iv) -> Iv {
        Iv::new(&self.lo - &o.hi, &self.hi - &o.lo)
    }
    fn mul(&self, o: &Iv) -> Iv {
        let c = [
            &self.lo * &o.lo,
            &self.lo * &o.hi,
            &self.hi * &o.lo,
            &self.hi * &o.hi,
        ];
        let mut lo = c[0].clone();
        let mut hi = c[0].clone();
        for v in c.iter().skip(1) {
            if *v < lo {
                lo = v.clone();
            }
            if *v > hi {
                hi = v.clone();
            }
        }
        Iv::new(round_down(&lo), round_up(&hi))
    }
    fn recip(&self) -> Iv {
        assert!(self.lo.is_positive() || self.hi.is_negative(), "reciprocal of an interval containing zero");
        Iv::new(round_down(&(Q::one() / &self.hi)), round_up(&(Q::one() / &self.lo)))
    }
    fn div(&self, o: &Iv) -> Iv {
        self.mul(&o.recip())
    }
    fn mulq(&self, c: &Q) -> Iv {
        self.mul(&Iv::pt(c.clone()))
    }
    fn powu(&self, mut n: u64) -> Iv {
        let mut base = self.clone();
        let mut acc = Iv::pt(Q::one());
        while n > 0 {
            if n & 1 == 1 {
                acc = acc.mul(&base);
            }
            base = base.mul(&base);
            n >>= 1;
        }
        acc
    }
    fn lo_f(&self) -> f64 {
        to_f64(&self.lo)
    }
    fn hi_f(&self) -> f64 {
        to_f64(&self.hi)
    }
}

/// Enclosure of exp(x) for rational x: halve to |y| <= 1/2, Taylor polynomial
/// with outward-rounded terms and remainder 2 y^(N+1)/(N+1)!, then square back.
fn exp_q(x: &Q) -> Iv {
    if x.is_negative() {
        return exp_q(&(-x)).recip();
    }
    let half = q(1, 2);
    let mut y = x.clone();
    let mut k = 0u32;
    while y > half {
        y /= qi(2);
        k += 1;
    }
    let n = 90i64;
    let (mut tlo, mut thi) = (Q::one(), Q::one());
    let (mut slo, mut shi) = (Q::one(), Q::one());
    for j in 1..=n {
        tlo = round_down(&(&tlo * &y / qi(j)));
        thi = round_up(&(&thi * &y / qi(j)));
        slo += &tlo;
        shi += &thi;
    }
    let rem = round_up(&(&thi * &y / qi(n + 1) * qi(2)));
    let mut iv = Iv::new(slo, shi + rem);
    for _ in 0..k {
        iv = iv.mul(&iv);
    }
    iv
}

fn exp_iv(x: &Iv) -> Iv {
    Iv::new(exp_q(&x.lo).lo, exp_q(&x.hi).hi)
}

/// ln 2 = 2 artanh(1/3) = 2 sum_k 3^-(2k+1)/(2k+1), with the geometric tail.
fn ln2() -> Iv {
    let n = 200i64;
    let (mut slo, mut shi) = (Q::zero(), Q::zero());
    let mut p = q(1, 3);
    for k in 0..n {
        let t = &p / qi(2 * k + 1);
        slo += round_down(&t);
        shi += round_up(&t);
        p *= q(1, 9);
    }
    let tail = round_up(&(&p / qi(2 * n + 1) * q(9, 8)));
    Iv::new(slo * qi(2), (shi + tail) * qi(2))
}

/// S(y) = (1+y)/(1-y)^3 - 1 = (4y - 3y^2 + y^3)/(1-y)^3, increasing on [0,1).
fn s_point(y: &Q) -> Iv {
    let yi = Iv::pt(y.clone());
    let one = Iv::pt(Q::one());
    let num = yi
        .mulq(&qi(4))
        .sub(&yi.mul(&yi).mulq(&qi(3)))
        .add(&yi.powu(3));
    num.div(&one.sub(&yi).powu(3))
}

fn s_iv(y: &Iv) -> Iv {
    Iv::new(s_point(&y.lo).lo, s_point(&y.hi).hi)
}

/// Upper bound of delta = (r-1)/(r+1), r = ((1+eps)/(1-eps)) e^c,
/// i.e. delta = tanh(artanh(eps) + c/2) (YM-R98 positivity-ratio lemma).
fn delta_upper(eps: &Q, c: &Q) -> Q {
    let one = Iv::pt(Q::one());
    let e = Iv::pt(eps.clone());
    let r = one.add(&e).div(&one.sub(&e)).mul(&exp_q(c));
    one.sub(&Iv::pt(qi(2)).div(&r.add(&one))).hi
}

// ---------------------------------------------------------------- geometry

type Site = [i64; 3];
type Edge = (Site, usize);

fn unit(i: usize) -> Site {
    let mut v = [0; 3];
    v[i] = 1;
    v
}

fn plus(a: Site, b: Site) -> Site {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

fn wrap(a: Site, l: Option<i64>) -> Site {
    match l {
        None => a,
        Some(l) => [a[0].rem_euclid(l), a[1].rem_euclid(l), a[2].rem_euclid(l)],
    }
}

fn plaquette(x: Site, mu: usize, nu: usize, l: Option<i64>) -> [Edge; 4] {
    [
        (wrap(x, l), mu),
        (wrap(plus(x, unit(mu)), l), nu),
        (wrap(plus(x, unit(nu)), l), mu),
        (wrap(x, l), nu),
    ]
}

/// Sites over which plaquette bases are enumerated.
fn bases(l: Option<i64>) -> Vec<Site> {
    let r: Vec<i64> = match l {
        None => (-2..=2).collect(),
        Some(l) => (0..l).collect(),
    };
    let mut v = Vec::new();
    for &a in &r {
        for &b in &r {
            for &c in &r {
                v.push([a, b, c]);
            }
        }
    }
    v
}

struct NeighborReport {
    plaquettes: usize,
    distinct_neighbors: usize,
    max_shared: usize,
    influence_multiplicity: usize,
    max_norm: i64,
}

/// Plaquettes containing the edge (0, dir); the other edges in them, how many
/// of those plaquettes each one shares with the edge, and base displacements.
fn neighbors(dir: usize, l: Option<i64>) -> NeighborReport {
    let e: Edge = ([0, 0, 0], dir);
    let mut plaqs: BTreeSet<(Site, usize, usize)> = BTreeSet::new();
    let mut shared: BTreeMap<Edge, usize> = BTreeMap::new();
    for x in bases(l) {
        for mu in 0..3 {
            for nu in (mu + 1)..3 {
                let p = plaquette(x, mu, nu, l);
                if p.iter().any(|f| *f == e) {
                    assert!(plaqs.insert((wrap(x, l), mu, nu)));
                    let others: BTreeSet<Edge> = p.iter().filter(|f| **f != e).cloned().collect();
                    for f in others {
                        *shared.entry(f).or_insert(0) += 1;
                    }
                }
            }
        }
    }
    let max_norm = shared
        .keys()
        .map(|(s, _)| s.iter().map(|c| c.abs()).max().unwrap())
        .max()
        .unwrap();
    NeighborReport {
        plaquettes: plaqs.len(),
        distinct_neighbors: shared.len(),
        max_shared: *shared.values().max().unwrap(),
        influence_multiplicity: shared.values().sum(),
        max_norm,
    }
}

/// Girth of the edge multigraph: a periodic torus of side l, or an open box.
fn girth(l: Option<i64>, box_side: i64) -> usize {
    let side = l.unwrap_or(box_side);
    let idx = |s: Site| -> usize { ((s[0] * side + s[1]) * side + s[2]) as usize };
    let nv = (side * side * side) as usize;
    let mut adj: Vec<Vec<(usize, usize)>> = vec![Vec::new(); nv];
    let mut eid = 0usize;
    for a in 0..side {
        for b in 0..side {
            for c in 0..side {
                let x = [a, b, c];
                for mu in 0..3 {
                    let y = plus(x, unit(mu));
                    let y = match l {
                        Some(_) => wrap(y, l),
                        None => {
                            if y[mu] >= side {
                                continue;
                            }
                            y
                        }
                    };
                    let (u, v) = (idx(x), idx(y));
                    assert!(u != v, "self-loop");
                    adj[u].push((v, eid));
                    adj[v].push((u, eid));
                    eid += 1;
                }
            }
        }
    }
    let mut best = usize::MAX;
    for root in 0..nv {
        let mut dist = vec![usize::MAX; nv];
        let mut parent = vec![usize::MAX; nv];
        let mut queue = VecDeque::new();
        dist[root] = 0;
        queue.push_back(root);
        while let Some(u) = queue.pop_front() {
            for &(v, e) in &adj[u] {
                if e == parent[u] {
                    continue;
                }
                if dist[v] == usize::MAX {
                    dist[v] = dist[u] + 1;
                    parent[v] = e;
                    queue.push_back(v);
                } else {
                    best = best.min(dist[u] + dist[v] + 1);
                }
            }
        }
    }
    best
}

fn geometry() {
    println!("== A. Lattice geometry (exact enumeration)");
    for (name, l) in [
        ("Z^3", None),
        ("torus L=2", Some(2)),
        ("torus L=3", Some(3)),
        ("torus L=4", Some(4)),
        ("torus L=5", Some(5)),
    ] {
        for dir in 0..3 {
            let r = neighbors(dir, l);
            if dir == 0 {
                print!(
                    "{name}: plaquettes per edge {}, distinct other edges {}, max plaquettes shared with one neighbor {}, influence multiplicity {}",
                    r.plaquettes, r.distinct_neighbors, r.max_shared, r.influence_multiplicity
                );
                if l.is_none() {
                    print!(", max-norm base displacement {}", r.max_norm);
                }
                println!();
            }
            assert_eq!(r.influence_multiplicity, 12);
            if l.is_none() || l.unwrap() >= 3 {
                assert_eq!(r.plaquettes, 4);
                assert_eq!(r.distinct_neighbors, 12);
                assert_eq!(r.max_shared, 1);
            }
            if l.is_none() {
                assert_eq!(r.max_norm, 1);
            }
        }
    }
    for (name, l, side) in [
        ("open box 5^3 in Z^3", None, 5),
        ("torus L=2", Some(2), 0),
        ("torus L=3", Some(3), 0),
        ("torus L=4", Some(4), 0),
        ("torus L=5", Some(5), 0),
    ] {
        let g = girth(l, side);
        println!(
            "{name}: girth {g}; least free gauge-invariant energy {} / B (fundamental loop, 3/(2B) per edge)",
            g as f64 * 1.5
        );
        if l.is_none() || l.unwrap() >= 4 {
            assert_eq!(g, 4);
        }
    }
}

// --------------------------------------------------------------- constants

struct Consts {
    l2: Iv,
    eps: Iv,
}

fn constants() -> Consts {
    println!("== B. Analytic constants");
    let e6 = exp_q(&qi(6));
    assert!(e6.lo > qi(400));
    println!("e^6 in [{:.12}, {:.12}] > 400", e6.lo_f(), e6.hi_f());
    let em6 = exp_q(&qi(-6));
    let eps = s_iv(&em6);
    println!("eps = S(e^-6) in [{:.12e}, {:.12e}]", eps.lo_f(), eps.hi_f());
    let s400 = s_point(&q(1, 400));
    assert!(s400.hi < q(1, 98));
    assert!(eps.hi < s400.lo || eps.hi <= s400.hi);
    println!("S(1/400) in [{:.12e}, {:.12e}] < 1/98 = {:.12e}", s400.lo_f(), s400.hi_f(), 1.0 / 98.0);
    // True sup |k_{4B} - 1| = sum_{d>=2} d^2 exp(-2(d^2-1)) (attained at the identity).
    let em2 = exp_q(&qi(-2));
    let mut dev = Iv::pt(Q::zero());
    for d in 2..=6u64 {
        dev = dev.add(&em2.powu(d * d - 1).mulq(&qi((d * d) as i64)));
    }
    // tail d >= 7: d^2 e^{-2(d^2-1)} <= d^2 y^(d-1), y = e^-6; sum <= 49 y^6 (1+y)/(1-y)^3
    let y = Iv::pt(em6.hi.clone());
    let one = Iv::pt(Q::one());
    let tail = y.powu(6).mulq(&qi(49)).mul(&one.add(&y)).div(&one.sub(&y).powu(3));
    let dev = Iv::new(dev.lo, dev.hi + tail.hi);
    assert!(dev.hi < eps.lo);
    println!(
        "exact free-kernel deviation at block time 4B: [{:.12e}, {:.12e}] (below eps)",
        dev.lo_f(),
        dev.hi_f()
    );
    // delta at the extreme 4bh*ell = 1/16, i.e. c = 8 b h ell = 1/8
    let d_exact = delta_upper(&eps.hi, &q(1, 8));
    let d_lin = &eps.hi + q(1, 16);
    assert!(d_exact <= d_lin);
    assert!(d_lin < q(3, 40));
    println!(
        "delta <= tanh(artanh eps + 1/16) <= {:.12} <= eps + 1/16 <= {:.12} < 3/40 = 0.075",
        to_f64(&d_exact),
        to_f64(&d_lin)
    );
    // YM-R98 quoted delta < 0.072430 with eps = S(1/400)
    let d98 = delta_upper(&s400.hi, &q(1, 8));
    assert!(d98 < q(72430, 1000000));
    println!("YM-R98 value: tanh(artanh S(1/400) + 1/16) <= {:.12} < 0.072430", to_f64(&d98));
    // the rational chain of YM-R98c
    let delta = q(3, 40);
    let row = q(48, 64) / (Q::one() - qi(2) * &delta);
    let zeta = q(17, 16);
    assert_eq!(row, q(15, 17));
    assert_eq!(&zeta * &row, q(15, 16));
    assert_eq!(qi(2) / (Q::one() - &zeta * &row), qi(32));
    println!("R <= (48/64)/(1-2*3/40) = 15/17; zeta R = 15/16; pin constant 2/(1 - zeta R) = 32 (exact)");
    let row_exact = Iv::pt(q(3, 4)).div(&Iv::pt(Q::one() - qi(2) * &d_exact));
    println!("R with the certified delta instead of 3/40: <= {:.12}", row_exact.hi_f());
    let l2 = ln2();
    let gamma = l2.mulq(&q(1, 4));
    println!(
        "ln 2 in [{:.15}, {:.15}]; rate gamma B = ln2/4 in [{:.15}, {:.15}]",
        l2.lo_f(),
        l2.hi_f(),
        gamma.lo_f(),
        gamma.hi_f()
    );
    println!(
        "free rates for comparison: unprojected single edge 3/2, gauge-invariant plaquette 6; ratios to gamma B: {:.4} and {:.4}",
        1.5 / gamma.lo_f(),
        6.0 / gamma.lo_f()
    );
    Consts { l2, eps }
}

// -------------------------------------------------- rows and supersolution

fn theta(ell: u64, l2: &Iv) -> Iv {
    let e = qi(ell as i64);
    exp_iv(&Iv::new(&l2.lo / &e, &l2.hi / &e))
}

fn rows(c: &Consts) {
    println!("== C. Exact time-weighted row with theta = 2^(1/ell), delta = 3/40, a = 1/(64 ell)");
    let one_m_2d = q(17, 20);
    let mut worst = 0.0f64;
    let mut at1 = 0.0f64;
    let mut at64 = 0.0f64;
    for ell in 1..=64u64 {
        let th = theta(ell, &c.l2);
        let t = th.sub(&Iv::pt(Q::one()));
        let sum = Iv::pt(qi(2)).div(&t.mulq(&one_m_2d)).sub(&Iv::pt(Q::one()));
        assert!(sum.hi <= qi(4 * ell as i64) / &one_m_2d);
        let row = sum.mulq(&(qi(12) * q(1, 64 * ell as i64)));
        assert!(row.hi <= q(15, 17));
        worst = worst.max(row.hi_f());
        if ell == 1 {
            at1 = row.hi_f();
        }
        if ell == 64 {
            at64 = row.hi_f();
        }
    }
    let rinf = Iv::pt(q(3, 8)).div(&c.l2.mulq(&one_m_2d));
    println!(
        "row(ell) <= 15/17 for ell = 1..64: max {:.9} (ell=1 {:.9}, ell=64 {:.9}); continuum limit (3/8)/(ln2 * 17/20) in [{:.9}, {:.9}]",
        worst,
        at1,
        at64,
        rinf.lo_f(),
        rinf.hi_f()
    );
}

/// Finite strip [0,M] of one column with neighbors at depth d-1 (or a torus,
/// no spatial term): direct + 12 a sum_s D(j-s) B_k(s) <= B_i(j).
fn strip_check(ell: u64, m: usize, depths: &[u32], l2: &Iv) -> f64 {
    let th = theta(ell, l2);
    let inv = th.recip();
    let mut pw = vec![Iv::pt(Q::one())];
    for j in 1..=m {
        let next = pw[j - 1].mul(&inv);
        pw.push(next);
    }
    let delta = q(3, 40);
    let kmax = m / ell as usize + 1;
    let mut dpow = vec![Q::one()];
    for k in 1..=kmax {
        let next = &dpow[k - 1] * &delta;
        dpow.push(next);
    }
    let a = q(1, 64 * ell as i64);
    let zeta_inv = q(16, 17);
    let mut worst = 0.0f64;
    for j in 1..m {
        let temporal_lo = &pw[j].lo + &pw[m - j].lo;
        let direct = &dpow[j / ell as usize] + &dpow[(m - j) / ell as usize];
        let mut s1 = Q::zero();
        let mut s0 = Q::zero();
        for s in 1..m {
            let k = (if s > j { s - j } else { j - s }) / ell as usize;
            s1 += round_up(&(&dpow[k] * (&pw[s].hi + &pw[m - s].hi)));
            s0 += &dpow[k];
        }
        let w = qi(12) * &a;
        // torus: constant 2/(1-R) <= 17 and no spatial term
        let lhs_t = &direct + &w * qi(17) * &s1;
        let rhs_t = qi(17) * &temporal_lo;
        assert!(lhs_t <= rhs_t, "torus supersolution fails at ell={ell} M={m} j={j}");
        worst = worst.max(to_f64(&(&lhs_t / &rhs_t)));
        for &d in depths {
            let zd = zeta_inv.clone().pow(d as i32);
            let zd1 = zeta_inv.clone().pow(d as i32 - 1);
            let lhs = &direct + &w * qi(32) * (&s1 + &zd1 * &s0);
            let rhs = qi(32) * (&temporal_lo + &zd);
            assert!(lhs <= rhs, "strip supersolution fails at ell={ell} M={m} j={j} d={d}");
            worst = worst.max(to_f64(&(&lhs / &rhs)));
        }
    }
    worst
}

fn strips(c: &Consts) {
    println!("== D. Finite-strip supersolution with the actual theta = 2^(1/ell)");
    let depths = [1u32, 2, 3, 5, 8];
    let mut cases = 0usize;
    let mut worst = 0.0f64;
    for ell in [1u64, 2, 3, 4, 6, 8, 12, 16] {
        let e = ell as usize;
        for m in [e + 1, 3 * e + 2, 7 * e + 3, 12 * e + 5] {
            let w = strip_check(ell, m, &depths, &c.l2);
            worst = worst.max(w);
            cases += 1;
        }
    }
    println!(
        "{cases} (ell, M) strips, all interior times, depths {:?} and the periodic torus: max (direct + neighbor)/B = {:.9} <= 1",
        depths, worst
    );
}

// ------------------------------------------------------------- thresholds

fn thresholds(c: &Consts) {
    println!("== E. Coupling thresholds of the chain (block time 4B, x = bB)");
    let one = Iv::pt(Q::one());
    let one_m_2s = one.sub(&c.eps.mulq(&qi(2)));
    // R = 192x/(1-2 delta), delta <= eps + 16x
    let x1 = one_m_2s.mulq(&q(1, 224));
    let x32 = one_m_2s.mulq(&q(15, 3744));
    // exact continuum row with block 4B: 96x/(ln2 (1-2delta)) < 1
    let den = Iv::pt(qi(96)).div(&c.l2).add(&Iv::pt(qi(32)));
    let xinf = one_m_2s.div(&den);
    assert!(x32.lo > q(1, 256));
    println!(
        "constants 32 and 17/16 (R <= 15/17) hold for x <= {:.9} (1/x = {:.4}); 1/256 = {:.9} is inside, endpoint included",
        x32.lo_f(),
        1.0 / x32.lo_f(),
        1.0 / 256.0
    );
    println!(
        "rate ln2/(4B) with some zeta > 1 (R < 1) for x < {:.9} (1/x = {:.4})",
        x1.lo_f(),
        1.0 / x1.lo_f()
    );
    println!(
        "same block with the exact continuum row integral: x < {:.9} (1/x = {:.4})",
        xinf.lo_f(),
        1.0 / xinf.lo_f()
    );
}

fn s_f64(y: f64) -> f64 {
    (4.0 * y - 3.0 * y * y + y * y * y) / (1.0 - y).powi(3)
}

fn xmax_f64(kb: f64, tau: f64) -> f64 {
    let z = (kb * tau).exp();
    let s = s_f64((-1.5 * tau).exp());
    (1.0 - z * s) / (28.0 * tau * z)
}

/// Certified lower bound of x_max = (1 - z s)/(28 tau z), z = e^(kb tau), s = S(e^(-3 tau/2)).
fn xmax_iv(kb: &Q, tau: &Q) -> Iv {
    let z = exp_q(&(kb * tau));
    let s = s_iv(&exp_q(&(-(q(3, 2) * tau))));
    Iv::pt(Q::one()).sub(&z.mul(&s)).div(&z.mulq(&(qi(28) * tau)))
}

fn best_tau(kb: f64) -> (f64, f64) {
    let mut best = (0.0, f64::NEG_INFINITY);
    let mut t = 0.05;
    while t <= 80.0 {
        let v = xmax_f64(kb, t);
        if v > best.1 {
            best = (t, v);
        }
        t += 0.01;
    }
    best
}

fn small_coupling() {
    println!("== F. General block criterion of YM-R98c (Small magnetic coupling): gap >= kappa if x < (1 - z s)/(28 tau z)");
    for (num, den) in [(1i64, 4i64), (1, 2), (3, 4), (1, 1), (5, 4), (7, 5), (29, 20)] {
        let kb = q(num, den);
        let (t, _) = best_tau(num as f64 / den as f64);
        let tau = q((t * 100.0).round() as i64, 100);
        let x = xmax_iv(&kb, &tau);
        assert!(x.lo.is_positive());
        println!(
            "kappa B = {}/{}: tau = T0/B = {}, sufficient x = bB < {:.6e} (certified lower end)",
            num,
            den,
            to_f64(&tau),
            x.lo_f()
        );
    }
    // largest kappa certified at the endpoint x = 1/256
    let target = 1.0 / 256.0;
    let (mut lo, mut hi) = (0.1f64, 1.5f64);
    for _ in 0..60 {
        let mid = 0.5 * (lo + hi);
        if best_tau(mid).1 > target {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let kb = q((lo * 1000.0).floor() as i64, 1000);
    let (t, _) = best_tau(to_f64(&kb));
    let tau = q((t * 100.0).round() as i64, 100);
    let x = xmax_iv(&kb, &tau);
    assert!(x.lo > q(1, 256));
    println!(
        "at x = 1/256 the same criterion certifies kappa B = {} (tau = {}), versus ln2/4 = 0.1733 stated",
        to_f64(&kb),
        to_f64(&tau)
    );
}

fn main() {
    println!("YM-R98cr: independent check of YM-R98c (rational intervals, outward rounding 2^-{PREC})");
    geometry();
    let c = constants();
    rows(&c);
    strips(&c);
    thresholds(&c);
    small_coupling();
    println!("all assertions passed");
}
