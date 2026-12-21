//! YM-NA2, block clusters: the 1/beta coefficient of the gate of a finite set
//! of overlapping blocks (addendum 2 of the registration).
//!
//! The function u_0 is linear in the slice coordinates of one common spanning
//! forest T. Every block is treated in its own forest T_i, in which the block
//! update resamples exactly the block's links outside T_i. In those
//! coordinates u_0 has quadratic and cubic terms, from
//! X_l = log(g_p U_l g_q^-1) with g the T-path holonomies.

use super::*;

#[path = "lean.rs"]
pub mod lean;

type Site = [i32; 4];
type Link = (Site, usize);
type Word = Vec<(usize, f64)>;
type SparseRows = Vec<Vec<(usize, f64)>>;

struct Cluster {
    links: Vec<Link>,
    nl: usize,
    nc: usize,
    collar: Vec<Link>,
    plaq: Vec<Plaquette>,
    ends: Vec<[Option<usize>; 2]>,
    nv: usize,
    incident: Vec<Vec<usize>>,
    block: Vec<Vec<bool>>,    // block x link
    interior: Vec<Vec<bool>>, // block x vertex
}

fn step(x: &Site, mu: usize, s: i32) -> Site {
    let mut y = *x;
    y[mu] += s;
    y
}

impl Cluster {
    fn new(n: i32, h: i32, offsets: &[Site]) -> Self {
        let l = n + h;
        let inb = |b: &Site, x: &Site| (0..4).all(|k| x[k] >= n * b[k] && x[k] < n * b[k] + l);
        let ind = |x: &Site| offsets.iter().any(|b| inb(b, x));
        let top = offsets.iter().flat_map(|b| b.iter()).max().unwrap() * n + l + 1;
        let mut sites: Vec<Site> = Vec::new();
        for a in -1..top {
            for b in -1..top {
                for c in -1..top {
                    for d in -1..top {
                        sites.push([a, b, c, d]);
                    }
                }
            }
        }
        let mut vid: HashMap<Site, usize> = HashMap::new();
        let mut lid: HashMap<Link, usize> = HashMap::new();
        let mut links: Vec<Link> = Vec::new();
        for x in &sites {
            if !ind(x) {
                continue;
            }
            if (0..4).all(|k| ind(&step(x, k, -1))) {
                let k = vid.len();
                vid.insert(*x, k);
            }
            for mu in 0..4 {
                lid.insert((*x, mu), links.len());
                links.push((*x, mu));
            }
        }
        let nl = links.len();
        let nv = vid.len();
        let mut ends = Vec::new();
        let mut incident = vec![Vec::new(); nv];
        for (i, (x, mu)) in links.iter().enumerate() {
            let e = [vid.get(x).copied(), vid.get(&step(x, *mu, 1)).copied()];
            for v in e.iter().flatten() {
                incident[*v].push(i);
            }
            ends.push(e);
        }
        let block: Vec<Vec<bool>> =
            offsets.iter().map(|b| links.iter().map(|(x, _)| inb(b, x)).collect()).collect();
        let interior = block
            .iter()
            .map(|b| incident.iter().map(|inc| inc.len() == 8 && inc.iter().all(|&l| b[l])).collect())
            .collect();
        let mut cid: HashMap<Link, usize> = HashMap::new();
        let mut collar = Vec::new();
        let mut plaq = Vec::new();
        for x in &sites {
            for mu in 0..4 {
                for nu in mu + 1..4 {
                    let ls = [
                        ((*x, mu), 1.0),
                        ((step(x, mu, 1), nu), 1.0),
                        ((step(x, nu, 1), mu), -1.0),
                        ((*x, nu), -1.0),
                    ];
                    if !ls.iter().any(|l| lid.contains_key(&l.0)) {
                        continue;
                    }
                    let legs = ls
                        .iter()
                        .map(|(l, s)| match lid.get(l) {
                            Some(&i) => (i, *s),
                            None => {
                                let k = cid.len();
                                let j = *cid.entry(*l).or_insert_with(|| {
                                    collar.push(*l);
                                    k
                                });
                                (nl + j, *s)
                            }
                        })
                        .collect();
                    plaq.push(Plaquette { legs });
                }
            }
        }
        Cluster { links, nl, nc: collar.len(), collar, plaq, ends, nv, incident, block, interior }
    }

    /// Spanning forest rooted at the pinned vertices. For a block, vertices
    /// that are not interior to it are reached first and outside the block.
    fn forest(&self, block: Option<usize>, rng: &mut Rng) -> Forest {
        let mut parent: Vec<Option<(usize, bool)>> = vec![None; self.nv];
        let mut depth = vec![usize::MAX; self.nv];
        let stages = if block.is_some() { 2 } else { 1 };
        for stage in 0..stages {
            loop {
                let mut found: Vec<(usize, usize, bool)> = Vec::new();
                let mut best = usize::MAX;
                for v in 0..self.nv {
                    if depth[v] != usize::MAX {
                        continue;
                    }
                    if let (Some(b), 0) = (block, stage) {
                        if self.interior[b][v] {
                            continue;
                        }
                    }
                    for &l in &self.incident[v] {
                        if let (Some(b), 0) = (block, stage) {
                            if self.block[b][l] {
                                continue;
                            }
                        }
                        let fwd = self.ends[l][1] == Some(v);
                        let other = if fwd { self.ends[l][0] } else { self.ends[l][1] };
                        let dep = match other {
                            None => 0,
                            Some(w) => depth[w],
                        };
                        if dep == usize::MAX {
                            continue;
                        }
                        if dep < best {
                            best = dep;
                            found.clear();
                        }
                        if dep == best {
                            found.push((v, l, fwd));
                        }
                    }
                }
                if found.is_empty() {
                    break;
                }
                // one random parent for each vertex of this layer
                let mut i = 0;
                while i < found.len() {
                    let v = found[i].0;
                    let mut j = i;
                    while j < found.len() && found[j].0 == v {
                        j += 1;
                    }
                    let k = i + ((rng.next() * (j - i) as f64) as usize).min(j - i - 1);
                    parent[v] = Some((found[k].1, found[k].2));
                    depth[v] = best + 1;
                    i = j;
                }
            }
        }
        let mut tree = vec![false; self.nl];
        let mut paths: Vec<Word> = vec![Vec::new(); self.nv];
        let mut order: Vec<usize> = (0..self.nv).collect();
        order.sort_by_key(|&v| depth[v]);
        for v in order {
            let (l, fwd) = parent[v].expect("vertex not reached");
            assert!(!tree[l]);
            tree[l] = true;
            if let Some(b) = block {
                assert!(!self.block[b][l] || self.interior[b][v], "bad link in the block forest");
            }
            let other = if fwd { self.ends[l][0] } else { self.ends[l][1] };
            let mut p = match other {
                None => Vec::new(),
                Some(w) => paths[w].clone(),
            };
            p.push((l, if fwd { 1.0 } else { -1.0 }));
            paths[v] = p;
        }
        Forest { tree, paths }
    }

    /// The word g_p U_l g_q^-1 with the letters in `skip` removed.
    fn word(&self, f: &Forest, l: usize, skip: Option<&Forest>) -> Word {
        let keep = |x: &usize| skip.map_or(true, |s| !s.tree[*x]);
        let mut w: Word = Vec::new();
        if let Some(p) = self.ends[l][0] {
            w.extend(f.paths[p].iter().filter(|x| keep(&x.0)));
        }
        if keep(&l) {
            w.push((l, 1.0));
        }
        if let Some(q) = self.ends[l][1] {
            w.extend(f.paths[q].iter().rev().filter(|x| keep(&x.0)).map(|x| (x.0, -x.1)));
        }
        // free reduction
        let mut r: Word = Vec::new();
        for x in w {
            match r.last() {
                Some(y) if y.0 == x.0 && y.1 == -x.1 => {
                    r.pop();
                }
                _ => r.push(x),
            }
        }
        r
    }

    /// Linear gauge map to the slice of `f`, as sparse rows.
    fn gauge_rows(&self, f: &Forest, skip: Option<&Forest>) -> SparseRows {
        (0..self.nl)
            .map(|l| {
                if f.tree[l] {
                    return Vec::new();
                }
                let mut h: HashMap<usize, f64> = HashMap::new();
                for (k, s) in self.word(f, l, skip) {
                    *h.entry(k).or_insert(0.0) += s;
                }
                let mut r: Vec<(usize, f64)> = h.into_iter().filter(|x| x.1 != 0.0).collect();
                r.sort_by_key(|x| x.0);
                r
            })
            .collect()
    }
}

struct Forest {
    tree: Vec<bool>,
    paths: Vec<Word>,
}

/// Quadratic form on all links (rows: links of D; columns: links and collar).
fn full_quadratic(c: &Cluster) -> SparseRows {
    let mut q: Vec<HashMap<usize, f64>> = vec![HashMap::new(); c.nl];
    for p in &c.plaq {
        for &(i, si) in &p.legs {
            if i < c.nl {
                for &(j, sj) in &p.legs {
                    *q[i].entry(j).or_insert(0.0) += si * sj;
                }
            }
        }
    }
    compress(q).rows
}

/// Rows of the antisymmetric matrix t(w, ., .) for the rows in `rows`, all
/// columns (links and collar).
fn cubic_rows(c: &Cluster, w: &[f64], rows: &[Option<usize>], n: usize) -> Vec<HashMap<usize, f64>> {
    let mut t: Vec<HashMap<usize, f64>> = vec![HashMap::new(); n];
    for p in &c.plaq {
        for a in 0..4 {
            for b in a + 1..4 {
                for d in b + 1..4 {
                    let (ia, sa) = p.legs[a];
                    let (ib, sb) = p.legs[b];
                    let (id, sd) = p.legs[d];
                    let s = sa * sb * sd;
                    let val = |i: usize| if i < w.len() { w[i] } else { 0.0 };
                    let mut put = |i: usize, j: usize, v: f64| {
                        if v == 0.0 {
                            return;
                        }
                        if i < c.nl {
                            if let Some(r) = rows[i] {
                                *t[r].entry(j).or_insert(0.0) += v;
                            }
                        }
                        if j < c.nl {
                            if let Some(r) = rows[j] {
                                *t[r].entry(i).or_insert(0.0) -= v;
                            }
                        }
                    };
                    put(ib, id, s * val(ia));
                    put(ia, id, -s * val(ib));
                    put(ia, ib, s * val(id));
                }
            }
        }
    }
    t
}

/// Contraction of the third-order term of log(prod exp X_i): one leg on psi,
/// two legs contracted with the covariance x (color-diagonal).
fn third_order(w: &Word, psi: &[f64], x: &dyn Fn(usize, usize) -> f64) -> f64 {
    let m = w.len();
    let p: Vec<f64> = w.iter().map(|&(l, s)| s * psi[l]).collect();
    if p.iter().all(|&v| v == 0.0) {
        return 0.0;
    }
    let mut g = vec![0.0; m * m];
    let mut var = 0.0;
    for i in 0..m {
        for j in 0..m {
            g[i * m + j] = w[i].1 * w[j].1 * x(w[i].0, w[j].0);
            var += g[i * m + j];
        }
    }
    let mut r = 5.0 / 6.0 * var * p.iter().sum::<f64>();
    for i in 0..m {
        for j in i..m {
            for k in j..m {
                let f = if i == j && j == k {
                    1.0 / 6.0
                } else if i == j || j == k {
                    0.5
                } else {
                    1.0
                };
                r += f * (-3.0 * g[i * m + j] * p[k] - 3.0 * g[j * m + k] * p[i] + g[i * m + k] * p[j]);
            }
        }
    }
    r
}

/// Quartic bilinear form (Wilson, artifact, U(1)) for covariance x.
fn quartic_sum(c: &Cluster, psi: &[f64], x: &dyn Fn(usize, usize) -> f64) -> [f64; 3] {
    let mut r = [0.0; 3];
    for p in &c.plaq {
        let q = leg_vec(p, psi);
        if q.iter().all(|&v| v == 0.0) {
            continue;
        }
        let mut g = [[0.0; 4]; 4];
        for (a, &(i, si)) in p.legs.iter().enumerate() {
            for (b, &(j, sj)) in p.legs.iter().enumerate() {
                g[a][b] = si * sj * x(i, j);
            }
        }
        let t = quartic_bilinear(4, &g, &q, &q);
        r[0] += t.0;
        r[1] += t.1;
        r[2] += t.2;
    }
    r
}

struct BlockData {
    links: Vec<usize>,           // block links outside T_i
    k: Mat,                      // conditional covariance on them
    out: SparseRows,             // rows: slice links of T (compact index); columns: position in `links`
    rows_out: Vec<usize>,        // compact slice links with nonempty rows
}

struct Engine {
    n: usize,
    slot: Vec<Option<usize>>, // link -> compact index of the slice of T
    list: Vec<usize>,
    q: SparseRows, // compact quadratic form
    blocks: Vec<BlockData>,
}

fn mul_rows(a: &SparseRows, b: &Mat) -> Mat {
    let mut m = Mat::zeros(a.len(), b.c);
    for (i, r) in a.iter().enumerate() {
        for &(k, v) in r {
            axpy(v, &b.a[k * b.c..(k + 1) * b.c], &mut m.a[i * b.c..(i + 1) * b.c]);
        }
    }
    m
}

impl Engine {
    /// The action of A on antisymmetric two-tensors in field space:
    /// S W = sum_i (W - P_i W P_i^T). Returns (S W, <W, S W>, <W, W>) in the
    /// inner product tr(X Q Y^T Q).
    fn apply_s(&self, w: &Mat) -> (Mat, f64, f64) {
        let n = self.n;
        let qw = mul_rows(&self.q, w);
        let mut y = Mat::zeros(n, n);
        for b in &self.blocks {
            let m = b.links.len();
            // R = out^T (Q W)
            let mut r = Mat::zeros(m, n);
            for &x in &b.rows_out {
                for &(k, v) in &b.out[x] {
                    let (s, t) = (x * n, k * n);
                    axpy(v, &qw.a[s..s + n], &mut r.a[t..t + n]);
                }
            }
            // inner m x m matrix R Q out
            let mut inner = Mat::zeros(m, m);
            // (Q out)[x][k], sparse accumulation through rows of out
            for &x in &b.rows_out {
                for &(j, qv) in &self.q[x] {
                    for &(k, v) in &b.out[x] {
                        let f = qv * v;
                        for i in 0..m {
                            inner.a[i * m + k] += f * r.a[i * n + j];
                        }
                    }
                }
            }
            let kr = b.k.mul(&r);
            for &x in &b.rows_out {
                for &(k, v) in &b.out[x] {
                    let (s, t) = (x * n, k * n);
                    axpy(v, &kr.a[t..t + n], &mut y.a[s..s + n]);
                }
            }
            let e = b.k.mul(&inner).mul(&b.k);
            for &x in &b.rows_out {
                for &(k, v) in &b.out[x] {
                    for &x2 in &b.rows_out {
                        let mut s = 0.0;
                        for &(k2, v2) in &b.out[x2] {
                            s += v2 * e.a[k * m + k2];
                        }
                        // half of the antisymmetric last term, see below
                        y.a[x * n + x2] -= 0.5 * v * s;
                    }
                }
            }
        }
        // S W = Y - Y^T for antisymmetric W, exactly antisymmetric
        for i in 0..n {
            for j in 0..=i {
                let v = y.a[i * n + j] - y.a[j * n + i];
                y.a[i * n + j] = v;
                y.a[j * n + i] = -v;
            }
        }
        let (mut a1, mut a2) = (0.0, 0.0);
        for i in 0..n {
            let t = self.row_q(&qw.a[i * n..(i + 1) * n]);
            a1 += dot(&t, &y.a[i * n..(i + 1) * n]);
            a2 += dot(&t, &w.a[i * n..(i + 1) * n]);
        }
        (y, a1, a2)
    }
    fn row_q(&self, row: &[f64]) -> Vec<f64> {
        self.q.iter().map(|r| r.iter().map(|&(k, v)| v * row[k]).sum()).collect()
    }
    /// tr(X Q X^T Q) without temporaries of the size of X.
    fn norm2(&self, x: &Mat) -> f64 {
        let n = self.n;
        let mut s = 0.0;
        for i in 0..n {
            let mut t = vec![0.0; n];
            for &(k, v) in &self.q[i] {
                axpy(v, &x.a[k * n..(k + 1) * n], &mut t);
            }
            s += dot(&self.row_q(&t), &x.a[i * n..(i + 1) * n]);
        }
        s
    }
    fn right_q(&self, a: &Mat) -> Mat {
        let n = self.n;
        let mut m = Mat::zeros(a.r, n);
        for i in 0..a.r {
            let row = &a.a[i * n..(i + 1) * n];
            let out = &mut m.a[i * n..(i + 1) * n];
            for (j, r) in self.q.iter().enumerate() {
                let mut s = 0.0;
                for &(k, v) in r {
                    s += v * row[k];
                }
                out[j] = s;
            }
        }
        m
    }
}

#[allow(dead_code)]
pub struct Outcome {
    pub g0: f64,
    pub mult: usize,
    pub wilson: f64,
    pub art: f64,
    pub u1: f64,
    pub pins: Option<f64>,
}

/// Geometry, gauge forests, Gaussian law and lowest eigenspace of a cluster.
struct Prepared {
    c: Cluster,
    t: Forest,
    en: Engine,
    forests: Vec<Forest>,
    qf: SparseRows,
    d: Packed,
    g0: f64,
    basis: Vec<Vec<f64>>,
}

fn prepare(n: i32, h: i32, offsets: &[Site], seed: u64) -> Prepared {
    let c = Cluster::new(n, h, offsets);
    let mut rng = Rng(seed);
    let t = c.forest(None, &mut rng);
    let mut slot = vec![None; c.nl];
    let mut list = Vec::new();
    for l in 0..c.nl {
        if !t.tree[l] {
            slot[l] = Some(list.len());
            list.push(l);
        }
    }
    let nn = list.len();
    println!(
        "blocks {}, links {}, slice links {}, free vertices {}, collar links {}, plaquettes {}",
        offsets.len(), c.nl, nn, c.nv, c.nc, c.plaq.len()
    );
    let qf = full_quadratic(&c);
    let q: SparseRows = list
        .iter()
        .map(|&l| qf[l].iter().filter(|x| x.0 < c.nl).filter_map(|&(k, v)| slot[k].map(|s| (s, v))).collect())
        .collect();
    let mut d = Packed::zeros(nn);
    for (i, r) in q.iter().enumerate() {
        for &(j, v) in r {
            if j <= i {
                d.add(i, j, v);
            }
        }
    }
    d.invert();
    // blocks
    let mut forests = Vec::new();
    let mut blocks = Vec::new();
    for b in 0..offsets.len() {
        let f = c.forest(Some(b), &mut rng);
        let links: Vec<usize> = (0..c.nl).filter(|&l| c.block[b][l] && !f.tree[l]).collect();
        let m = links.len();
        let mut pos = vec![None; c.nl];
        for (k, &l) in links.iter().enumerate() {
            pos[l] = Some(k);
        }
        let mut kq = Mat::zeros(m, m);
        for (k, &l) in links.iter().enumerate() {
            for &(j, v) in &qf[l] {
                if j < c.nl {
                    if let Some(p) = pos[j] {
                        kq.set(k, p, v);
                    }
                }
            }
        }
        let k = kq.inverse_spd();
        let rows = c.gauge_rows(&t, Some(&f));
        let out: SparseRows = list
            .iter()
            .map(|&l| rows[l].iter().filter_map(|&(j, v)| pos[j].map(|p| (p, v))).collect())
            .collect();
        let rows_out = (0..nn).filter(|&x| !out[x].is_empty()).collect();
        blocks.push(BlockData { links, k, out, rows_out });
        forests.push(f);
    }
    let en = Engine { n: nn, slot, list, q, blocks };
    // sum of the conditional covariances, inverted
    let mut sd = Packed::zeros(nn);
    for b in &en.blocks {
        let m = b.links.len();
        for &x in &b.rows_out {
            let mut tmp = vec![0.0; m];
            for &(k, v) in &b.out[x] {
                axpy(v, &b.k.a[k * m..(k + 1) * m], &mut tmp);
            }
            for &y in &b.rows_out {
                if y <= x {
                    let s: f64 = b.out[y].iter().map(|&(k, v)| v * tmp[k]).sum();
                    sd.add(x, y, s);
                }
            }
        }
    }
    sd.invert();
    let qmul_vec = |x: &[f64]| -> Vec<f64> {
        en.q.iter().map(|r| r.iter().map(|&(k, v)| v * x[k]).sum()).collect()
    };
    // subspace iteration with A^{-1} = D (sum D_i)^{-1}, orthogonal for Q
    let k = 10.min(nn);
    let mut xs: Vec<Vec<f64>> = (0..k).map(|_| (0..nn).map(|_| rng.gauss()).collect()).collect();
    let mut vals = vec![0.0; k];
    let mut calm = 0;
    let mut converged = false;
    for _ in 0..2000 {
        for i in 0..k {
            for _ in 0..2 {
                let qi = qmul_vec(&xs[i]);
                let cs: Vec<f64> = (0..i).map(|j| dot(&qi, &xs[j])).collect();
                for j in 0..i {
                    let y = xs[j].clone();
                    axpy(-cs[j], &y, &mut xs[i]);
                }
            }
            let s = 1.0 / dot(&qmul_vec(&xs[i]), &xs[i]).sqrt();
            for v in xs[i].iter_mut() {
                *v *= s;
            }
        }
        let zs: Vec<Vec<f64>> = xs.iter().map(|x| sd.mul(x)).collect();
        let mut m = Mat::zeros(k, k);
        for i in 0..k {
            for j in 0..k {
                m.set(i, j, dot(&xs[i], &zs[j]));
            }
        }
        let (e, v) = jacobi(&m);
        let new: Vec<f64> = e.iter().map(|x| 1.0 / x).collect();
        let change = (0..3).map(|i| (new[i] - vals[i]).abs()).fold(0.0, f64::max);
        vals = new;
        let rot = |src: &Vec<Vec<f64>>| -> Vec<Vec<f64>> {
            (0..k)
                .map(|i| {
                    let mut y = vec![0.0; nn];
                    for j in 0..k {
                        axpy(v.at(j, i), &src[j], &mut y);
                    }
                    y
                })
                .collect()
        };
        calm = if change < 1e-13 { calm + 1 } else { 0 };
        if calm > 25 {
            xs = rot(&xs);
            converged = true;
            break;
        }
        xs = rot(&zs).iter().map(|z| d.mul(z)).collect();
    }
    assert!(converged, "subspace iteration did not converge");
    let mut mult = 1;
    while mult < k && (vals[mult] - vals[0]).abs() < 1e-7 * vals[0] {
        mult += 1;
    }
    let show: Vec<String> = vals.iter().take(6).map(|x| format!("{:.8}", x)).collect();
    println!("lowest eigenvalues on linear functions: {}   multiplicity {}", show.join(" "), mult);
    let g0 = vals[0];
    // An orthonormal basis of the lowest eigenspace that does not depend on the
    // forest: Gram-Schmidt on the projections of gauge-invariant probes with
    // fixed random plaquette weights. `vector` selects the basis element.
    let mut basis: Vec<Vec<f64>> = Vec::new();
    for iv in 0..mult {
        let mut wr = Rng(1000 + iv as u64);
        let mut probe = vec![0.0; nn];
        for pl in &c.plaq {
            let g = wr.gauss();
            for &(l, s) in &pl.legs {
                if l < c.nl {
                    if let Some(x) = en.slot[l] {
                        probe[x] += g * s;
                    }
                }
            }
        }
        let mut p = vec![0.0; nn];
        for x in xs.iter().take(mult) {
            axpy(dot(&probe, x), x, &mut p);
        }
        for _ in 0..2 {
            for y in &basis {
                let s = dot(&qmul_vec(&p), y);
                axpy(-s, y, &mut p);
            }
        }
        let s = 1.0 / dot(&qmul_vec(&p), &p).sqrt();
        basis.push(p.iter().map(|v| v * s).collect());
    }
    Prepared { c, t, en, forests, qf, d, g0, basis }
}

/// Gate and its 1/beta coefficient for the cluster with the given offsets.
pub fn run(n: i32, h: i32, offsets: &[Site], seed: u64, pins: u8, vector: usize, tol: f64) -> Outcome {
    let Prepared { c, t, en, forests, qf, d, g0, basis } = prepare(n, h, offsets, seed);
    let nn = en.n;
    let mult = basis.len();
    let phi = basis[vector % mult].clone();
    let qmul_vec = |x: &[f64]| -> Vec<f64> {
        en.q.iter().map(|r| r.iter().map(|&(k, v)| v * x[k]).sum()).collect()
    };
    let alpha_c = qmul_vec(&phi);
    let mut phi_l = vec![0.0; c.nl];
    let mut alpha = vec![0.0; c.nl];
    for (x, &l) in en.list.iter().enumerate() {
        phi_l[l] = phi[x];
        alpha[l] = alpha_c[x];
    }
    let dmat = {
        let mut m = Mat::zeros(nn, nn);
        for i in 0..nn {
            let (a, b) = (i * nn, (i + 1) * nn);
            d.row(i, &mut m.a[a..b]);
        }
        m
    };
    drop(d);
    // covariance of the law in the slice of T, on links and collar
    let cov_t = |i: usize, j: usize| -> f64 {
        if i < c.nl && j < c.nl {
            match (en.slot[i], en.slot[j]) {
                (Some(a), Some(b)) => dmat.at(a, b),
                _ => 0.0,
            }
        } else {
            0.0
        }
    };
    let slice_rows: Vec<Option<usize>> = en.slot.clone();
    let mphi = cubic_rows(&c, &phi_l, &slice_rows, nn);

    // background covariance from outside D (Feynman gauge on the collar)
    let g_out: Option<Outside> = if pins > 0 { Some(outside_covariance(&c, &en, &qf, &dmat, pins == 2)) } else { None };
    // variance terms of u_0
    let bub = |m: &Vec<HashMap<usize, f64>>| -> Mat {
        // M (rows x links) times D (links x slice)
        let mut r = Mat::zeros(m.len(), nn);
        for (i, h) in m.iter().enumerate() {
            for (&k, &v) in h {
                if k < c.nl {
                    if let Some(x) = en.slot[k] {
                        axpy(v, &dmat.a[x * nn..(x + 1) * nn], &mut r.a[i * nn..(i + 1) * nn]);
                    }
                }
            }
        }
        r
    };
    let quart_phi = quartic_sum(&c, &phi_l, &cov_t);
    let md = bub(&mphi); // M D, slice x slice
    // D D (M, M) = sum_{jj'} D_jj' (M D M^T)_jj'
    let mdm = {
        let mut s = 0.0;
        for i in 0..nn {
            // row i of M D M^T contracted with D
            let row = &md.a[i * nn..(i + 1) * nn];
            for (j, h) in mphi.iter().enumerate() {
                let mut t = 0.0;
                for (&k, &v) in h {
                    if k < c.nl {
                        if let Some(x) = en.slot[k] {
                            t += v * row[x];
                        }
                    }
                }
                s += t * dmat.a[i * nn + j];
            }
        }
        s
    };
    let haar = |p: &[f64]| 2.0 / 3.0 * dot(p, p);
    let var2 = -quart_phi[0] - haar(&phi) + mdm;
    let mut num2 = 0.0;
    let mut num_art = 0.0;
    let mut num_u1 = 0.0;
    let mut num_pin = 0.0;
    let (mut pin_art, mut pin_u1) = (0.0, 0.0);
    // P = (sum_i out_i K_i M~_i Pi_i) R, slice x collar, R the background map
    let mut pmat = if pins > 0 { Mat::zeros(nn, c.nc) } else { Mat::zeros(0, 0) };
    let mut fmat = Mat::zeros(nn, nn);
    let mut check_energy = 0.0;
    for (ib, b) in en.blocks.iter().enumerate() {
        let f = &forests[ib];
        let m = b.links.len();
        let mut pos: Vec<Option<usize>> = vec![None; c.nl];
        for (k, &l) in b.links.iter().enumerate() {
            pos[l] = Some(k);
        }
        // linear part of u_0 in the slice of T_i, on the block
        let mut a = vec![0.0; m];
        for (x, r) in b.out.iter().enumerate() {
            for &(k, v) in r {
                a[k] += v * alpha_c[x];
            }
        }
        let ps: Vec<f64> = (0..m).map(|i| dot(&b.k.a[i * m..(i + 1) * m], &a)).collect();
        check_energy += dot(&a, &ps);
        let mut psi = vec![0.0; c.nl];
        for (k, &l) in b.links.iter().enumerate() {
            psi[l] = ps[k];
        }
        // gauge map into the slice of T_i, extended by the identity on the collar
        let pi = c.gauge_rows(f, None);
        // M~ = M_psi - H
        let mut mt = cubic_rows(&c, &psi, &pos, m);
        let mut words: Vec<(f64, Word)> = Vec::new();
        // The trial functions are also nonlinear in the slice of T_i. With
        // N_2 the second-order term of X_l, a trial function linear in X_l
        // contributes sum_{a<b} (psi_b x_a - psi_a x_b) to its covariance with
        // u_0. `trans` holds these rows, composed with Pi_i.
        let mut trans: Vec<(usize, HashMap<usize, f64>)> = Vec::new();
        for (x, &l) in en.list.iter().enumerate() {
            let w = c.word(&t, l, Some(f));
            if !w.iter().any(|x| pos[x.0].is_some()) {
                continue;
            }
            let mut row: HashMap<usize, f64> = HashMap::new();
            for i in 0..w.len() {
                for j in i + 1..w.len() {
                    let s = w[i].1 * w[j].1;
                    for (k, v) in [(w[i].0, s * psi[w[j].0]), (w[j].0, -s * psi[w[i].0])] {
                        if v != 0.0 {
                            for &(q, u) in &pi[k] {
                                *row.entry(q).or_insert(0.0) += u * v;
                            }
                        }
                    }
                }
            }
            trans.push((x, row));
            if alpha[l] == 0.0 {
                continue;
            }
            for i in 0..w.len() {
                for j in i + 1..w.len() {
                    let v = alpha[l] * w[i].1 * w[j].1;
                    if let Some(r) = pos[w[i].0] {
                        *mt[r].entry(w[j].0).or_insert(0.0) -= v;
                    }
                    if let Some(r) = pos[w[j].0] {
                        *mt[r].entry(w[i].0).or_insert(0.0) += v;
                    }
                }
            }
            if w.len() > 1 {
                words.push((alpha[l], w));
            }
        }
        // M~ Pi_i, rows of the block, columns ext (slice of T fields)
        let mut mp: Vec<HashMap<usize, f64>> = vec![HashMap::new(); m];
        for (r, h) in mt.iter().enumerate() {
            for (&k, &v) in h {
                if k < c.nl {
                    for &(j, s) in &pi[k] {
                        *mp[r].entry(j).or_insert(0.0) += v * s;
                    }
                } else {
                    *mp[r].entry(k).or_insert(0.0) += v;
                }
            }
        }
        let one = |x: &dyn Fn(usize, usize) -> f64| -> ([f64; 3], f64) {
            // tadpoles with covariance x given in the slice of T
            let xi = |i: usize, j: usize| -> f64 {
                let single_i = [(i, 1.0)];
                let single_j = [(j, 1.0)];
                let ri: &[(usize, f64)] = if i < c.nl { &pi[i] } else { &single_i };
                let rj: &[(usize, f64)] = if j < c.nl { &pi[j] } else { &single_j };
                let mut s = 0.0;
                for &(p, u) in ri {
                    for &(q, v) in rj {
                        s += u * v * x(p, q);
                    }
                }
                s
            };
            let qs = quartic_sum(&c, &psi, &xi);
            let th: f64 = words.iter().map(|(al, w)| al * third_order(w, &psi, &xi)).sum();
            (qs, th)
        };
        let (qs, th) = one(&cov_t);
        // bubbles: 2 K D (M~, M~) - K K (M~, M~)
        let j1 = bub(&mp); // block x slice
        let mut b1 = 0.0;
        for r in 0..m {
            let row = &j1.a[r * nn..(r + 1) * nn];
            for (s, h) in mp.iter().enumerate() {
                let mut t1 = 0.0;
                for (&k, &v) in h {
                    if k < c.nl {
                        if let Some(x) = en.slot[k] {
                            t1 += v * row[x];
                        }
                    }
                }
                b1 += t1 * b.k.a[r * m + s];
            }
        }
        let mut mbb = Mat::zeros(m, m);
        for (r, h) in mt.iter().enumerate() {
            for (&k, &v) in h {
                if k < c.nl {
                    if let Some(p) = pos[k] {
                        mbb.set(r, p, v);
                    }
                }
            }
        }
        let kmk = b.k.mul(&mbb).mul(&b.k);
        let b2 = dot(&kmk.a, &mbb.a);
        num2 += -qs[0] - haar(&ps) + 2.0 * th + 2.0 * b1 - b2;
        num_art -= qs[1];
        num_u1 -= qs[2];
        // cubic source on two-tensors
        let kj = b.k.mul(&j1);
        for &x in &b.rows_out {
            for &(k, v) in &b.out[x] {
                let (s, t1) = (x * nn, k * nn);
                axpy(v, &kj.a[t1..t1 + nn], &mut fmat.a[s..s + nn]);
            }
        }
        for (x, row) in &trans {
            for (&k, &v) in row {
                if k < c.nl {
                    if let Some(y) = en.slot[k] {
                        axpy(-v, &dmat.a[y * nn..(y + 1) * nn], &mut fmat.a[x * nn..(x + 1) * nn]);
                    }
                }
            }
        }
        for &x in &b.rows_out {
            for &(k, v) in &b.out[x] {
                for &y in &b.rows_out {
                    let s: f64 = b.out[y].iter().map(|&(k2, v2)| v2 * kmk.a[k * m + k2]).sum();
                    // stored as half, antisymmetrized below
                    fmat.a[x * nn + y] -= 0.5 * v * s;
                }
            }
        }
        if let Some(g) = &g_out {
            let gx = |i: usize, j: usize| g.at(&c, &en, i, j);
            let (qs, th) = one(&gx);
            let jr = g.background(&c, &en, &mp);
            let kjr = b.k.mul(&jr);
            let bg = dot(&g.right(&jr).a, &kjr.a);
            num_pin += -qs[0] + 2.0 * th + 2.0 * bg;
            pin_art -= qs[1];
            pin_u1 -= qs[2];
            for &x in &b.rows_out {
                for &(k, v) in &b.out[x] {
                    let (s, t1) = (x * c.nc, k * c.nc);
                    axpy(v, &kjr.a[t1..t1 + c.nc], &mut pmat.a[s..s + c.nc]);
                }
            }
            for (x, row) in &trans {
                let out = &mut pmat.a[x * c.nc..(x + 1) * c.nc];
                g.add_row(&c, &en, row, -1.0, out);
            }
        }
    }
    assert!((check_energy - g0).abs() < 1e-7, "block energies {} against g0 {}", check_energy, g0);
    let diag = num2 - g0 * var2;
    let art = num_art + g0 * quart_phi[1];
    let u1 = num_u1 + g0 * quart_phi[2];
    // F = X - X^T - (K M K part) - g0 D M D
    for i in 0..nn {
        for j in 0..i {
            let a = fmat.a[i * nn + j] - fmat.a[j * nn + i];
            fmat.a[i * nn + j] = a;
            fmat.a[j * nn + i] = -a;
        }
        fmat.a[i * nn + i] = 0.0;
    }
    for i in 0..nn {
        for k in 0..nn {
            let f = -g0 * dmat.a[i * nn + k];
            axpy(f, &md.a[k * nn..(k + 1) * nn], &mut fmat.a[i * nn..(i + 1) * nn]);
        }
    }
    drop(md);

    // pins
    let mut pin_total = None;
    if let Some(mut g) = g_out {
        let qp = quartic_sum(&c, &phi_l, &|i: usize, j: usize| g.at(&c, &en, i, j));
        let mr = g.background(&c, &en, &mphi); // slice x collar
        // only the collar covariance is needed from here on
        g.r = Mat::zeros(0, 0);
        g.rg = Mat::zeros(0, 0);
        g.dd = Mat::zeros(0, 0);
        let dmr = dmat.mul(&mr);
        let bg = g.trace(&mr, &dmr);
        let diag_pin = num_pin - g0 * (-qp[0] + 2.0 * bg);
        pin_art += g0 * qp[1];
        pin_u1 += g0 * qp[2];
        axpy(-g0, &dmr.a, &mut pmat.a);
        drop(dmr);
        // source covariance P G P^T
        let pg = g.right(&pmat);
        let mut src = Mat::zeros(nn, nn);
        for i in 0..nn {
            for j in 0..=i {
                let v = dot(&pg.a[i * c.nc..(i + 1) * c.nc], &pmat.a[j * c.nc..(j + 1) * c.nc]);
                src.set(i, j, v);
                src.set(j, i, v);
            }
        }
        // first-order term on the lowest eigenspace, and its complement
        let qx: Vec<Vec<f64>> = basis.iter().map(|x| qmul_vec(x)).collect();
        let first: f64 = qx
            .iter()
            .map(|y| {
                let s: Vec<f64> = (0..nn).map(|i| dot(&src.a[i * nn..(i + 1) * nn], y)).collect();
                dot(&s, y)
            })
            .sum();
        // norm term of degenerate perturbation theory, - lambda_1 V_1:
        // -2 sum_x (Q x)^T L G M_phi^T x over the lowest eigenspace
        let mut norm = 0.0;
        for (x, y) in basis.iter().zip(&qx) {
            let mut a = vec![0.0; c.nc];
            for i in 0..nn {
                axpy(y[i], &pg.a[i * c.nc..(i + 1) * c.nc], &mut a);
            }
            for i in 0..nn {
                norm -= 2.0 * x[i] * dot(&a, &mr.a[i * c.nc..(i + 1) * c.nc]);
            }
        }
        drop(pg);
        drop(mr);
        // project the source off the lowest eigenspace: f -> f - x (x^T Q f)
        for (x, y) in basis.iter().zip(&qx) {
            let s: Vec<f64> = (0..nn).map(|i| dot(&src.a[i * nn..(i + 1) * nn], y)).collect();
            let t1 = dot(&s, y);
            for i in 0..nn {
                for j in 0..nn {
                    src.a[i * nn + j] += -s[i] * x[j] - x[i] * s[j] + t1 * x[i] * x[j];
                }
            }
        }
        // form Q (sum D_i) Q - g0 Q + sum (Q x)(Q x)^T, inverted
        let mut form = Packed::zeros(nn);
        for b in &en.blocks {
            // rows of Q out K (Q out)^T
            let m = b.links.len();
            let mut qo: HashMap<usize, Vec<f64>> = HashMap::new();
            for &x in &b.rows_out {
                for &(j, qv) in &en.q[x] {
                    let e = qo.entry(j).or_insert_with(|| vec![0.0; m]);
                    for &(k, v) in &b.out[x] {
                        e[k] += qv * v;
                    }
                }
            }
            let mut keys: Vec<usize> = qo.keys().copied().collect();
            keys.sort();
            for &i in &keys {
                let e = &qo[&i];
                if e.iter().all(|v| v.abs() < 1e-14) {
                    continue;
                }
                let ke: Vec<f64> = (0..m).map(|r| dot(&b.k.a[r * m..(r + 1) * m], e)).collect();
                for &j in &keys {
                    if j <= i {
                        form.add(i, j, dot(&ke, &qo[&j]));
                    }
                }
            }
        }
        for (i, r) in en.q.iter().enumerate() {
            for &(j, v) in r {
                if j <= i {
                    form.add(i, j, -g0 * v);
                }
            }
        }
        for y in &qx {
            for i in 0..nn {
                for j in 0..=i {
                    form.add(i, j, y[i] * y[j]);
                }
            }
        }
        form.invert();
        // mixing = -2 tr( Q src Q form^{-1} )
        let sq = en.right_q(&src);
        let qsq = mul_rows(&en.q, &sq);
        let mut mix = 0.0;
        for i in 0..nn {
            for j in 0..nn {
                mix -= 2.0 * qsq.a[i * nn + j] * form.get(i, j);
            }
        }
        println!(
            "pins from the exterior: diagonal {:+.8} mixing {:+.8} norm {:+.8} sum {:+.8}; first-order weight per color {:.6e}",
            diag_pin,
            mix,
            norm,
            diag_pin + mix + norm,
            first
        );
        pin_total = Some(diag_pin + mix + norm);
    }
    drop(pmat);
    drop(dmat);

    // conjugate gradients for (S - g0) W = F in the inner product tr(X Q Y^T Q)
    let mut r = fmat;
    let mut rr = en.norm2(&r);
    let mut p = if tol < 1.0 { r.clone() } else { Mat::zeros(0, 0) };
    let rr0 = rr;
    let mut mix = 0.0; // <F, W>, built from the step lengths
    let mut its = 0;
    while its < 200 && rr > tol * tol * rr0 {
        let (mut sp, psp, pp) = en.apply_s(&p);
        axpy(-g0, &p.a, &mut sp.a);
        let pap = psp - g0 * pp;
        if pap <= 0.0 {
            // rounding floor: accept only if the iteration has essentially converged
            let res = (rr / rr0).sqrt();
            println!("iteration stopped at the rounding floor, relative residual {:.1e}, curvature {:.1e}", res, pap / pp);
            assert!(res < 1e-4, "quadratic sector not above g0");
            break;
        }
        let al = rr / pap;
        axpy(-al, &sp.a, &mut r.a);
        drop(sp);
        mix += al * rr;
        let new = en.norm2(&r);
        let be = new / rr;
        for (x, y) in p.a.iter_mut().zip(&r.a) {
            *x = y + be * *x;
        }
        rr = new;
        its += 1;
    }
    println!(
        "flat pins: diagonal {:+.8} mixing {:+.8} ({} iterations, residual {:.1e}, |F|^2 {:.6})",
        diag,
        -mix,
        its,
        (rr / rr0).sqrt(),
        rr0
    );
    let wilson = diag - mix;
    println!(
        "g_0 = {:.10}   c_flat Wilson {:+.8}  Manton {:+.8}  U(1) Wilson {:+.8}  (5/3)U(1) - artifact {:+.1e}",
        g0,
        wilson,
        wilson - art,
        u1,
        5.0 / 3.0 * u1 - art
    );
    println!("  relative c_flat/g_0: Wilson {:+.6} Manton {:+.6} U(1) {:+.6}", wilson / g0, (wilson - art) / g0, u1 / g0);
    if let Some(p) = pin_total {
        println!(
            "  c_pins {:+.8}  relative {:+.6}   check C4, typical pins: SU(2) artifact {:+.1e}, U(1) Wilson {:+.1e}",
            wilson + p,
            (wilson + p) / g0,
            art + pin_art,
            u1 + pin_u1
        );
    }
    Outcome { g0, mult, wilson, art, u1, pins: pin_total }
}

/// Classical background from outside D: B = R y on the slice of T, B = y on the
/// collar, y Gaussian with covariance G (Feynman gauge, block diagonal in the
/// direction), or a single pure-gauge vector for check C3.
struct Outside {
    r: Mat,  // slice x collar
    rg: Mat, // R G
    dd: Mat, // R G R^T
    dir: Vec<Vec<usize>>,
    pos: Vec<(usize, usize)>,
    gb: Vec<Mat>,
    y: Option<Vec<f64>>,
}

impl Outside {
    fn right(&self, a: &Mat) -> Mat {
        let mut m = Mat::zeros(a.r, a.c);
        if let Some(y) = &self.y {
            for i in 0..a.r {
                let t = dot(&a.a[i * a.c..(i + 1) * a.c], y);
                axpy(t, y, &mut m.a[i * a.c..(i + 1) * a.c]);
            }
            return m;
        }
        for (ids, g) in self.dir.iter().zip(&self.gb) {
            for i in 0..a.r {
                let row: Vec<f64> = ids.iter().map(|&k| a.a[i * a.c + k]).collect();
                if row.iter().all(|&v| v == 0.0) {
                    continue;
                }
                for (j, &k) in ids.iter().enumerate() {
                    m.a[i * a.c + k] = dot(&row, &g.a[j * g.c..(j + 1) * g.c]);
                }
            }
        }
        m
    }
    /// tr(A G B^T), in slabs of rows to limit memory.
    fn trace(&self, a: &Mat, b: &Mat) -> f64 {
        let mut s = 0.0;
        let mut i = 0;
        while i < a.r {
            let j = (i + 128).min(a.r);
            let slab = Mat { r: j - i, c: a.c, a: a.a[i * a.c..j * a.c].to_vec() };
            s += dot(&self.right(&slab).a, &b.a[i * a.c..j * a.c]);
            i = j;
        }
        s
    }
    fn collar_cov(&self, i: usize, j: usize) -> f64 {
        if let Some(y) = &self.y {
            return y[i] * y[j];
        }
        let (a, b) = (self.pos[i], self.pos[j]);
        if a.0 == b.0 {
            self.gb[a.0].at(a.1, b.1)
        } else {
            0.0
        }
    }
    /// Covariance of the background at two links or collar links.
    fn at(&self, c: &Cluster, en: &Engine, i: usize, j: usize) -> f64 {
        match (i < c.nl, j < c.nl) {
            (true, true) => match (en.slot[i], en.slot[j]) {
                (Some(a), Some(b)) => self.dd.at(a, b),
                _ => 0.0,
            },
            (true, false) => en.slot[i].map_or(0.0, |a| self.rg.at(a, j - c.nl)),
            (false, true) => en.slot[j].map_or(0.0, |a| self.rg.at(a, i - c.nl)),
            (false, false) => self.collar_cov(i - c.nl, j - c.nl),
        }
    }
    fn add_row(&self, c: &Cluster, en: &Engine, row: &HashMap<usize, f64>, f: f64, out: &mut [f64]) {
        for (&k, &v) in row {
            if k < c.nl {
                if let Some(x) = en.slot[k] {
                    axpy(f * v, &self.r.a[x * c.nc..(x + 1) * c.nc], out);
                }
            } else {
                out[k - c.nl] += f * v;
            }
        }
    }
    fn background(&self, c: &Cluster, en: &Engine, rows: &[HashMap<usize, f64>]) -> Mat {
        let mut m = Mat::zeros(rows.len(), c.nc);
        for (i, h) in rows.iter().enumerate() {
            self.add_row(c, en, h, 1.0, &mut m.a[i * c.nc..(i + 1) * c.nc]);
        }
        m
    }
}

fn outside_covariance(c: &Cluster, en: &Engine, qf: &SparseRows, d: &Mat, pure_gauge: bool) -> Outside {
    let nn = en.n;
    let mut dir = vec![Vec::new(); 4];
    let mut pos = Vec::new();
    for (k, l) in c.collar.iter().enumerate() {
        pos.push((l.1, dir[l.1].len()));
        dir[l.1].push(k);
    }
    let mut gb = Vec::new();
    let mut y = None;
    if pure_gauge {
        // y = d(lambda) for a random function lambda: must give zero (check C3)
        let mut rng = Rng(77);
        let mut lam: HashMap<Site, f64> = HashMap::new();
        let mut v = vec![0.0; c.nc];
        for (k, (x, mu)) in c.collar.iter().enumerate() {
            let a = *lam.entry(*x).or_insert_with(|| rng.gauss());
            let b = *lam.entry(step(x, *mu, 1)).or_insert_with(|| rng.gauss());
            v[k] = b - a;
        }
        y = Some(v);
    } else {
        let far = c.collar.iter().flat_map(|l| l.0.iter()).fold(0, |a, &x| a.max(x)) + 2;
        let green = LatticeGreen::new(far as usize);
        let mut table: HashMap<Site, f64> = HashMap::new();
        for ids in &dir {
            let mut g = Mat::zeros(ids.len(), ids.len());
            for (a, &i) in ids.iter().enumerate() {
                for (b, &j) in ids[..=a].iter().enumerate() {
                    let mut x = [0; 4];
                    for k in 0..4 {
                        x[k] = (c.collar[i].0[k] - c.collar[j].0[k]).abs();
                    }
                    x.sort();
                    let v = *table.entry(x).or_insert_with(|| green.at(x));
                    g.set(a, b, v);
                    g.set(b, a, v);
                }
            }
            gb.push(g);
        }
    }
    // R = -D Q_DC
    let mut qdc = Mat::zeros(nn, c.nc);
    for (x, &l) in en.list.iter().enumerate() {
        for &(j, v) in &qf[l] {
            if j >= c.nl {
                qdc.a[x * c.nc + j - c.nl] -= v;
            }
        }
    }
    let mut r = Mat::zeros(nn, c.nc);
    for i in 0..nn {
        for k in 0..nn {
            let f = d.at(i, k);
            axpy(f, &qdc.a[k * c.nc..(k + 1) * c.nc], &mut r.a[i * c.nc..(i + 1) * c.nc]);
        }
    }
    drop(qdc);
    let mut o = Outside { r, rg: Mat::zeros(0, 0), dd: Mat::zeros(nn, nn), dir, pos, gb, y };
    o.rg = o.right(&o.r);
    for i in 0..nn {
        for j in 0..=i {
            let v = dot(&o.rg.a[i * c.nc..(i + 1) * c.nc], &o.r.a[j * c.nc..(j + 1) * c.nc]);
            o.dd.set(i, j, v);
            o.dd.set(j, i, v);
        }
    }
    o
}

pub fn box_offsets(r: [i32; 4]) -> Vec<Site> {
    let mut v = Vec::new();
    for a in 0..r[0] {
        for b in 0..r[1] {
            for c in 0..r[2] {
                for d in 0..r[3] {
                    v.push([a, b, c, d]);
                }
            }
        }
    }
    v
}

/// Gaussian (Maxwell) gate of a cluster, matrix-free: smallest eigenvalue of
/// A = sum_i D_i Q on fields modulo gauge, by Lanczos in the Q inner product
/// with full reorthogonalization.
pub fn gaussian_gate(n: i32, h: i32, offsets: &[Site], steps: usize) {
    let c = Cluster::new(n, h, offsets);
    let qf = full_quadratic(&c);
    let one = Cluster::new(n, h, &[[0; 4]]);
    let mut rng = Rng(5);
    let f = one.forest(None, &mut rng);
    let q1 = full_quadratic(&one);
    let loc: Vec<usize> = (0..one.nl).filter(|&l| !f.tree[l]).collect();
    let mut k = Mat::zeros(loc.len(), loc.len());
    for (i, &l) in loc.iter().enumerate() {
        for &(j, v) in &q1[l] {
            if let Ok(p) = loc.binary_search(&j) {
                k.set(i, p, v);
            }
        }
    }
    let k = k.inverse_spd();
    let index: HashMap<Link, usize> = c.links.iter().enumerate().map(|(i, l)| (*l, i)).collect();
    let maps: Vec<Vec<usize>> = offsets
        .iter()
        .map(|b| {
            loc.iter()
                .map(|&l| {
                    let (x, mu) = one.links[l];
                    index[&([x[0] + n * b[0], x[1] + n * b[1], x[2] + n * b[2], x[3] + n * b[3]], mu)]
                })
                .collect()
        })
        .collect();
    let qx = |x: &[f64]| -> Vec<f64> {
        qf.iter().map(|r| r.iter().filter(|t| t.0 < c.nl).map(|&(j, v)| v * x[j]).sum()).collect()
    };
    let m = loc.len();
    let apply = |y: &[f64]| -> Vec<f64> {
        let mut out = vec![0.0; c.nl];
        for mp in &maps {
            let r: Vec<f64> = mp.iter().map(|&i| y[i]).collect();
            for (a, &i) in mp.iter().enumerate() {
                out[i] += dot(&k.a[a * m..(a + 1) * m], &r);
            }
        }
        out
    };
    // Q has the gauge directions as null space; every iterate is brought back
    // to the slice of one forest, otherwise rounding grows along them.
    let slice = c.forest(None, &mut rng);
    let project = |x: &mut Vec<f64>| {
        let lam: Vec<f64> = slice.paths.iter().map(|p| p.iter().map(|&(l, s)| s * x[l]).sum()).collect();
        for (l, e) in c.ends.iter().enumerate() {
            x[l] += e[0].map_or(0.0, |v| lam[v]) - e[1].map_or(0.0, |v| lam[v]);
            if slice.tree[l] {
                x[l] = 0.0;
            }
        }
    };
    let mut vs: Vec<Vec<f64>> = Vec::new();
    let mut qs: Vec<Vec<f64>> = Vec::new();
    let mut v: Vec<f64> = (0..c.nl).map(|_| rng.gauss()).collect();
    let (mut al, mut be): (Vec<f64>, Vec<f64>) = (Vec::new(), Vec::new());
    for it in 0..steps {
        project(&mut v);
        let mut q = qx(&v);
        for _ in 0..2 {
            for (a, b) in vs.iter().zip(&qs) {
                let s = dot(b, &v);
                axpy(-s, a, &mut v);
                axpy(-s, b, &mut q);
            }
        }
        q = qx(&v);
        let nrm = dot(&q, &v).max(0.0).sqrt();
        let exhausted = it > 0 && nrm < 1e-9;
        if exhausted || it + 1 == steps || (it > 0 && it % 20 == 0) {
            // Ritz vector and its Rayleigh quotient, evaluated afresh
            let k = al.len();
            let mut t = Mat::zeros(k, k);
            for i in 0..k {
                t.set(i, i, al[i]);
                if i > 0 {
                    t.set(i, i - 1, be[i - 1]);
                    t.set(i - 1, i, be[i - 1]);
                }
            }
            let (e, y) = jacobi(&t);
            let mut x = vec![0.0; c.nl];
            for i in 0..k {
                axpy(y.at(i, k - 1), &vs[i], &mut x);
            }
            let q1 = qx(&x);
            let ax = apply(&q1);
            let ray = dot(&ax, &q1) / dot(&x, &q1);
            let res: Vec<f64> = ax.iter().zip(&x).map(|(a, b)| a - ray * b).collect();
            let rn = (dot(&qx(&res), &res).max(0.0) / dot(&x, &q1)).sqrt();
            println!("  step {:4}: Ritz {:.10} Rayleigh {:.10} residual {:.1e} highest {:.6}", k, e[k - 1], ray, rn, e[0]);
            if exhausted || rn < 1e-9 {
                break;
            }
        }
        if it > 0 {
            be.push(nrm);
        }
        for x in v.iter_mut().chain(q.iter_mut()) {
            *x /= nrm;
        }
        let w = apply(&q);
        al.push(dot(&w, &q));
        vs.push(v);
        qs.push(q);
        v = w;
    }
}
