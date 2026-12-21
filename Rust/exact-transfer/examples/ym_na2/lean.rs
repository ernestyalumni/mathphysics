//! YM-NA2, typical pins on larger clusters (addendum 6).
//!
//! For pins drawn from the law's own exterior the total field has the
//! covariance C of the infinite lattice, in every gauge. The local terms then
//! need only the lattice propagator, and the terms with the pinned propagator D
//! are evaluated row by row in single precision. Two separate runs, `diagonal`
//! and `quadratic`, keep the memory below the cap.

use super::*;

struct MatF {
    n: usize,
    a: Vec<f32>,
}

impl MatF {
    fn zeros(r: usize, c: usize) -> Self {
        MatF { n: c, a: vec![0.0; r * c] }
    }
    fn row(&self, i: usize) -> &[f32] {
        &self.a[i * self.n..(i + 1) * self.n]
    }
    fn row_mut(&mut self, i: usize) -> &mut [f32] {
        &mut self.a[i * self.n..(i + 1) * self.n]
    }
}

#[inline]
fn axpyf(f: f32, x: &[f32], y: &mut [f32]) {
    for (a, b) in x.iter().zip(y.iter_mut()) {
        *b += f * a;
    }
}

/// Dot product of single-precision vectors, accumulated in double precision.
#[inline]
fn dotf(a: &[f32], b: &[f32]) -> f64 {
    let mut s = [0.0f64; 8];
    let m = a.len() / 8 * 8;
    for (x, y) in a[..m].chunks_exact(8).zip(b[..m].chunks_exact(8)) {
        for k in 0..8 {
            s[k] += x[k] as f64 * y[k] as f64;
        }
    }
    let mut t: f64 = s.iter().sum();
    for (x, y) in a[m..].iter().zip(&b[m..]) {
        t += *x as f64 * *y as f64;
    }
    t
}

/// Short dot product in single precision, for block matrices.
#[inline]
fn dots(a: &[f32], b: &[f32]) -> f32 {
    let mut s = [0.0f32; 16];
    let m = a.len() / 16 * 16;
    for (x, y) in a[..m].chunks_exact(16).zip(b[..m].chunks_exact(16)) {
        for k in 0..16 {
            s[k] += x[k] * y[k];
        }
    }
    let mut t: f32 = s.iter().sum();
    for (x, y) in a[m..].iter().zip(&b[m..]) {
        t += x * y;
    }
    t
}

/// Lattice propagator in Feynman gauge between links and collar links.
struct Total {
    m: usize,
    table: Vec<f64>,
    place: Vec<Link>, // links, then collar links
}

impl Total {
    fn new(c: &Cluster) -> Self {
        let place: Vec<Link> = c.links.iter().chain(&c.collar).copied().collect();
        let far = place.iter().flat_map(|l| l.0.iter()).fold(0, |a, &x| a.max(x)) + 2;
        let m = far as usize + 1;
        let green = LatticeGreen::new(m);
        let mut table = vec![0.0; m * m * m * m];
        for a in 0..m {
            for b in 0..=a {
                for x in 0..=b {
                    for y in 0..=x {
                        let v = green.at([a as i32, b as i32, x as i32, y as i32]);
                        let p = [a, b, x, y];
                        for i in 0..4 {
                            for j in 0..4 {
                                for k in 0..4 {
                                    let l = 6usize.wrapping_sub(i + j + k);
                                    if i != j && j != k && i != k && l < 4 {
                                        table[((p[i] * m + p[j]) * m + p[k]) * m + p[l]] = v;
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        Total { m, table, place }
    }
    #[inline]
    fn at(&self, i: usize, j: usize) -> f64 {
        let (a, b) = (&self.place[i], &self.place[j]);
        if a.1 != b.1 {
            return 0.0;
        }
        let mut k = 0;
        for t in 0..4 {
            k = k * self.m + (a.0[t] - b.0[t]).unsigned_abs() as usize;
        }
        self.table[k]
    }
}

/// Complete tree gauge. In Feynman gauge the law of the links in D given the
/// pins is not the gauge-invariant kernel. It is in a gauge that is fixed
/// completely by one spanning tree, so the forest is continued through the
/// collar: `mu[v]` is the sum of the field along the tree path to the pinned
/// vertex v, in terms of collar links.
struct Frames {
    mu: HashMap<Site, Word>,
}

impl Frames {
    fn new(c: &Cluster) -> Self {
        let mut at: HashMap<Site, Vec<(usize, Site, f64)>> = HashMap::new();
        for (k, (x, mu)) in c.collar.iter().enumerate() {
            let y = step(x, *mu, 1);
            at.entry(*x).or_default().push((c.nl + k, y, 1.0));
            at.entry(y).or_default().push((c.nl + k, *x, -1.0));
        }
        // vertices inside D that are free do not touch collar links
        let root = c.collar[0].0;
        let mut mu: HashMap<Site, Word> = HashMap::new();
        mu.insert(root, Vec::new());
        let mut queue = vec![root];
        let mut head = 0;
        while head < queue.len() {
            let v = queue[head];
            head += 1;
            for &(l, w, s) in &at[&v] {
                if !mu.contains_key(&w) {
                    let mut p = mu[&v].clone();
                    p.push((l, s));
                    mu.insert(w, p);
                    queue.push(w);
                }
            }
        }
        assert_eq!(mu.len(), at.len(), "the collar is not connected");
        Frames { mu }
    }
    /// Rows of the map from a field on links and collar to the slice of the
    /// forest `f`, continued through the collar.
    fn rows(&self, c: &Cluster, f: &Forest) -> SparseRows {
        let sum = |h: &mut HashMap<usize, f64>, site: &Site, v: Option<usize>, sign: f64| {
            let start = match v {
                None => *site,
                Some(v) => {
                    let p = &f.paths[v];
                    for &(l, s) in p {
                        *h.entry(l).or_insert(0.0) += sign * s;
                    }
                    let (l, s) = p[0];
                    let (x, mu) = c.links[l];
                    if s > 0.0 {
                        x
                    } else {
                        step(&x, mu, 1)
                    }
                }
            };
            for &(l, s) in &self.mu[&start] {
                *h.entry(l).or_insert(0.0) += sign * s;
            }
        };
        (0..c.nl + c.nc)
            .map(|l| {
                let (link, ends) = if l < c.nl { (c.links[l], c.ends[l]) } else { (c.collar[l - c.nl], [None, None]) };
                if l < c.nl && f.tree[l] {
                    return Vec::new();
                }
                let mut h: HashMap<usize, f64> = HashMap::new();
                h.insert(l, 1.0);
                sum(&mut h, &link.0, ends[0], 1.0);
                sum(&mut h, &step(&link.0, link.1, 1), ends[1], -1.0);
                h.into_iter().filter(|x| x.1 != 0.0).collect()
            })
            .collect()
    }
}

/// Per-block pieces of the map from the total field to the first-order source.
struct Piece {
    support: Vec<u32>,
    kd: Vec<f32>, // block links x support
    trans: Vec<(usize, Vec<(u32, f32)>)>,
}

/// Rows of M composed with a linear map given by sparse rows.
fn compose(m: &[HashMap<usize, f64>], map: &SparseRows) -> Vec<Vec<(usize, f64)>> {
    m.iter()
        .map(|h| {
            let mut r: HashMap<usize, f64> = HashMap::new();
            for (&k, &v) in h {
                for &(j, s) in &map[k] {
                    *r.entry(j).or_insert(0.0) += v * s;
                }
            }
            r.into_iter().filter(|x| x.1 != 0.0).collect()
        })
        .collect()
}

fn f32_rows(d: &Packed) -> MatF {
    let n = d.dim;
    let mut m = MatF::zeros(n, n);
    for i in 0..n {
        let s = row_start(i);
        for j in 0..=i {
            let v = d.a[s + j] as f32;
            m.a[i * n + j] = v;
            m.a[j * n + i] = v;
        }
    }
    m
}

pub fn run(n: i32, h: i32, offsets: &[Site], seed: u64, vector: usize, quadratic: bool, tol: f64) {
    let Prepared { c, t, en, forests, qf, d, g0, basis } = prepare(n, h, offsets, seed);
    let nn = en.n;
    let d = {
        let m = f32_rows(&d);
        drop(d);
        m
    };
    let phi = &basis[vector % basis.len()];
    let alpha: Vec<f64> = en.q.iter().map(|r| r.iter().map(|&(k, v)| v * phi[k]).sum()).collect();
    let mut phi_l = vec![0.0; c.nl];
    for (x, &l) in en.list.iter().enumerate() {
        phi_l[l] = phi[x];
    }
    let mphi = cubic_rows(&c, &phi_l, &en.slot, nn);
    let total = Total::new(&c);
    let frames = Frames::new(&c);
    // covariance of the total field in the slice of a forest, given its rows
    let sliced = |rows: &SparseRows, i: usize, j: usize| -> f64 {
        let mut s = 0.0;
        for &(p, u) in &rows[i] {
            for &(q, v) in &rows[j] {
                s += u * v * total.at(p, q);
            }
        }
        s
    };
    let haar = |p: &[f64]| 2.0 / 3.0 * dot(p, p);
    let mut num = 0.0;
    let mut pieces: Vec<Piece> = Vec::new();
    let mut ff = if quadratic { MatF::zeros(nn, nn) } else { MatF::zeros(0, 0) };
    for (ib, b) in en.blocks.iter().enumerate() {
        let f = &forests[ib];
        let m = b.links.len();
        let mut pos: Vec<Option<usize>> = vec![None; c.nl];
        for (k, &l) in b.links.iter().enumerate() {
            pos[l] = Some(k);
        }
        let mut a = vec![0.0; m];
        for (x, r) in b.out.iter().enumerate() {
            for &(k, v) in r {
                a[k] += v * alpha[x];
            }
        }
        let ps: Vec<f64> = (0..m).map(|i| dot(&b.k.a[i * m..(i + 1) * m], &a)).collect();
        let mut psi = vec![0.0; c.nl];
        for (k, &l) in b.links.iter().enumerate() {
            psi[l] = ps[k];
        }
        let pi = c.gauge_rows(f, None);
        let ext = if quadratic { Vec::new() } else { frames.rows(&c, f) };
        let mut mt = cubic_rows(&c, &psi, &pos, m);
        let mut third = 0.0;
        let mut trans = Vec::new();
        for (x, &l) in en.list.iter().enumerate() {
            let w = c.word(&t, l, Some(f));
            if !w.iter().any(|y| pos[y.0].is_some()) {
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
                    let v = alpha[x] * s;
                    if let Some(r) = pos[w[i].0] {
                        *mt[r].entry(w[j].0).or_insert(0.0) -= v;
                    }
                    if let Some(r) = pos[w[j].0] {
                        *mt[r].entry(w[i].0).or_insert(0.0) += v;
                    }
                }
            }
            if !row.is_empty() {
                trans.push((x, row.into_iter().map(|(k, v)| (k as u32, v as f32)).collect()));
            }
            if !quadratic && w.len() > 1 && alpha[x] != 0.0 {
                third += alpha[x] * third_order(&w, &psi, &|i, j| sliced(&ext, i, j));
            }
        }
        // M~ composed with the gauge map into the slice of T_i
        let mut support: Vec<usize> = Vec::new();
        let mut where_: HashMap<usize, usize> = HashMap::new();
        let mut rows: Vec<Vec<(usize, f64)>> = Vec::new();
        for h in &mt {
            let mut r: HashMap<usize, f64> = HashMap::new();
            for (&k, &v) in h {
                if k < c.nl {
                    for &(j, s) in &pi[k] {
                        *r.entry(j).or_insert(0.0) += v * s;
                    }
                } else {
                    *r.entry(k).or_insert(0.0) += v;
                }
            }
            let mut out = Vec::new();
            for (k, v) in r {
                let u = *where_.entry(k).or_insert_with(|| {
                    support.push(k);
                    support.len() - 1
                });
                out.push((u, v));
            }
            rows.push(out);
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
        if !quadratic {
            // M~ on the total field in Feynman gauge
            let mut sup: Vec<usize> = Vec::new();
            let mut place: HashMap<usize, usize> = HashMap::new();
            let rows: Vec<Vec<(usize, f64)>> = compose(&mt, &ext)
                .into_iter()
                .map(|r| {
                    r.into_iter()
                        .map(|(k, v)| {
                            let u = *place.entry(k).or_insert_with(|| {
                                sup.push(k);
                                sup.len() - 1
                            });
                            (u, v)
                        })
                        .collect()
                })
                .collect();
            let u = sup.len();
            let mut cu = Mat::zeros(u, u);
            for i in 0..u {
                for j in 0..=i {
                    let v = total.at(sup[i], sup[j]);
                    cu.set(i, j, v);
                    cu.set(j, i, v);
                }
            }
            let mut bubble = 0.0;
            for r in 0..m {
                let mut tmp = vec![0.0; u];
                for &(k, v) in &rows[r] {
                    axpy(v, &cu.a[k * u..(k + 1) * u], &mut tmp);
                }
                for s in 0..m {
                    let t1: f64 = rows[s].iter().map(|&(k, v)| v * tmp[k]).sum();
                    bubble += t1 * b.k.at(r, s);
                }
            }
            let qs = quartic_sum(&c, &psi, &|i, j| sliced(&ext, i, j));
            num += -qs[0] - haar(&ps) + 2.0 * third + 2.0 * bubble - dot(&kmk.a, &mbb.a);
        } else {
            for &x in &b.rows_out {
                for &(k, v) in &b.out[x] {
                    for &y in &b.rows_out {
                        let s: f64 = b.out[y].iter().map(|&(k2, v2)| v2 * kmk.a[k * m + k2]).sum();
                        ff.a[x * nn + y] -= (0.5 * v * s) as f32;
                    }
                }
            }
        }
        // K M~ Pi_i on the support
        let u = support.len();
        let mut kd = vec![0.0f32; m * u];
        for r in 0..m {
            let mut tmp = vec![0.0; u];
            for s in 0..m {
                let f = b.k.at(r, s);
                for &(k, v) in &rows[s] {
                    tmp[k] += f * v;
                }
            }
            for (x, y) in kd[r * u..(r + 1) * u].iter_mut().zip(&tmp) {
                *x = *y as f32;
            }
        }
        pieces.push(Piece { support: support.iter().map(|&x| x as u32).collect(), kd, trans });
    }
    // rows of L = sum_i out_i K_i M~_i Pi_i - transport terms, on links and collar
    let ne = c.nl + c.nc;
    let mut trans_index: Vec<Vec<(usize, usize)>> = vec![Vec::new(); nn];
    for (ip, p) in pieces.iter().enumerate() {
        for (k, tr) in p.trans.iter().enumerate() {
            trans_index[tr.0].push((ip, k));
        }
    }
    let add_l_row = |x: usize, f: f64, out: &mut Vec<f64>| {
        for (b, p) in en.blocks.iter().zip(&pieces) {
            let u = p.support.len();
            for &(k, v) in &b.out[x] {
                let g = f * v;
                for (s, w) in p.support.iter().zip(&p.kd[k * u..(k + 1) * u]) {
                    out[*s as usize] += g * *w as f64;
                }
            }
        }
        for &(ip, k) in &trans_index[x] {
            for &(s, w) in &pieces[ip].trans[k].1 {
                out[s as usize] -= f * w as f64;
            }
        }
    };
    if quadratic {
        solve_quadratic(&c, &en, &d, g0, &mphi, &add_l_row, ff, tol);
        return;
    }

    // variance of u_0: -quartic - Haar + 2 D C - D D
    let pit = frames.rows(&c, &t);
    let quart = quartic_sum(&c, &phi_l, &|i, j| sliced(&pit, i, j));
    let (mut dc, mut dd) = (0.0, 0.0);
    {
        // rows of M_phi composed with the gauge map, on the total field
        let feyn = compose(&mphi, &pit);
        let slice: Vec<Vec<(usize, f64)>> = mphi
            .iter()
            .map(|h| h.iter().filter(|x| *x.0 < c.nl).filter_map(|(k, v)| en.slot[*k].map(|s| (s, *v))).collect())
            .collect();
        for i in 0..nn {
            let mut t1 = vec![0.0; ne];
            for &(k, v) in &feyn[i] {
                for (j, y) in t1.iter_mut().enumerate() {
                    *y += v * total.at(k, j);
                }
            }
            let mut t2 = vec![0.0f32; nn];
            for &(k, v) in &slice[i] {
                axpyf(v as f32, d.row(k), &mut t2);
            }
            let di = d.row(i);
            for j in 0..nn {
                let a: f64 = feyn[j].iter().map(|&(k, v)| v * t1[k]).sum();
                let b: f64 = slice[j].iter().map(|&(k, v)| v * t2[k] as f64).sum();
                dc += di[j] as f64 * a;
                dd += di[j] as f64 * b;
            }
        }
    }
    let var = -quart[0] - haar(phi) + 2.0 * dc - dd;
    let diag = num - g0 * var;

    // P = N R: the source of the mixing with linear functions, as a function of
    // the collar field; N = Q L - g0 M_phi, background on the slice = -D Q_DC y
    let qdc: Vec<Vec<(usize, f32)>> = en
        .list
        .iter()
        .map(|&l| qf[l].iter().filter(|x| x.0 >= c.nl).map(|&(j, v)| (j - c.nl, v as f32)).collect())
        .collect();
    let to_collar = |v: &[f64]| -> Vec<f32> {
        // v on links and collar -> collar covector
        let mut t = vec![0.0f32; nn];
        for (x, &l) in en.list.iter().enumerate() {
            if v[l] != 0.0 {
                axpyf(v[l] as f32, d.row(x), &mut t);
            }
        }
        let mut o: Vec<f32> = v[c.nl..].iter().map(|&x| x as f32).collect();
        for (x, r) in qdc.iter().enumerate() {
            for &(j, w) in r {
                o[j] -= t[x] * w;
            }
        }
        // the pins are those of the complete tree gauge
        let mut e = vec![0.0f32; c.nc];
        for (k, &w) in o.iter().enumerate() {
            for &(j, s) in &pit[c.nl + k] {
                e[j - c.nl] += w * s as f32;
            }
        }
        e
    };
    let mut p = MatF::zeros(nn, c.nc);
    for i in 0..nn {
        let mut v = vec![0.0; ne];
        for &(x, q) in &en.q[i] {
            add_l_row(x, q, &mut v);
        }
        for (&k, &w) in &mphi[i] {
            v[k] -= g0 * w;
        }
        p.row_mut(i).copy_from_slice(&to_collar(&v));
    }
    // norm term: -2 sum_x (x^T P) G (R^T M_phi^T x)
    let mut dir: Vec<Vec<usize>> = vec![Vec::new(); 4];
    for (k, l) in c.collar.iter().enumerate() {
        dir[l.1].push(k);
    }
    let gblocks: Vec<MatF> = dir
        .iter()
        .map(|ids| {
            let mut g = MatF::zeros(ids.len(), ids.len());
            for (a, &i) in ids.iter().enumerate() {
                for (b, &j) in ids.iter().enumerate() {
                    g.a[a * ids.len() + b] = total.at(c.nl + i, c.nl + j) as f32;
                }
            }
            g
        })
        .collect();
    let times_g = |v: &[f32]| -> Vec<f32> {
        let mut o = vec![0.0f32; c.nc];
        for (ids, g) in dir.iter().zip(&gblocks) {
            let s: Vec<f32> = ids.iter().map(|&k| v[k]).collect();
            for (a, &k) in ids.iter().enumerate() {
                o[k] = dotf(g.row(a), &s) as f32;
            }
        }
        o
    };
    let mut norm = 0.0;
    let mut low = 0.0; // sum_x (x^T N) C (x^T N)^T, removed from the inverse form
    for x in &basis {
        let mut a = vec![0.0f32; c.nc];
        for i in 0..nn {
            axpyf(x[i] as f32, p.row(i), &mut a);
        }
        let ga = times_g(&a);
        let mut v = vec![0.0; ne];
        for (i, h) in mphi.iter().enumerate() {
            for (&k, &w) in h {
                v[k] += x[i] * w;
            }
        }
        norm -= 2.0 * dotf(&ga, &to_collar(&v));
        low += dotf(&ga, &a);
    }
    drop(d);
    drop(pieces);
    // inverse of Q (sum D_i) Q - g0 Q + sum (Q x)(Q x)^T
    let mut form = Packed::zeros(nn);
    for b in &en.blocks {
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
    for x in &basis {
        let y: Vec<f64> = en.q.iter().map(|r| r.iter().map(|&(k, v)| v * x[k]).sum()).collect();
        for i in 0..nn {
            for j in 0..=i {
                form.add(i, j, y[i] * y[j]);
            }
        }
    }
    form.invert();
    let mut tr = 0.0;
    for i in 0..nn {
        let g = times_g(p.row(i));
        for j in 0..=i {
            let w = if i == j { 1.0 } else { 2.0 };
            tr += w * form.get(i, j) * dotf(&g, p.row(j));
        }
    }
    let mix = -2.0 * (tr - low);
    println!(
        "typical pins, without the quadratic sector: diagonal {:+.8} linear mixing {:+.8} norm {:+.8} subtotal {:+.8} (g_0 = {:.10}); first-order weight {:.6e}",
        diag,
        mix,
        norm,
        diag + mix + norm,
        g0,
        low
    );
}

/// The mixing with quadratic functions, < F, (S - g0)^{-1} F >.
#[allow(clippy::too_many_arguments)]
fn solve_quadratic(
    c: &Cluster,
    en: &Engine,
    d: &MatF,
    g0: f64,
    mphi: &[HashMap<usize, f64>],
    add_l_row: &dyn Fn(usize, f64, &mut Vec<f64>),
    mut f: MatF,
    tol: f64,
) {
    let nn = en.n;
    {
        let mut v = vec![0.0; c.nl + c.nc];
        for x in 0..nn {
            for y in v.iter_mut() {
                *y = 0.0;
            }
            add_l_row(x, 1.0, &mut v);
            for (y, &l) in en.list.iter().enumerate() {
                if v[l] != 0.0 {
                    axpyf(v[l] as f32, d.row(y), f.row_mut(x));
                }
            }
        }
        for i in 0..nn {
            for j in 0..=i {
                let a = f.a[i * nn + j] - f.a[j * nn + i];
                f.a[i * nn + j] = a;
                f.a[j * nn + i] = -a;
            }
        }
        let mut md = MatF::zeros(nn, nn);
        for (i, h) in mphi.iter().enumerate() {
            for (&k, &w) in h {
                if k < c.nl {
                    if let Some(s) = en.slot[k] {
                        axpyf(w as f32, d.row(s), md.row_mut(i));
                    }
                }
            }
        }
        for i in 0..nn {
            let di = d.row(i);
            for k in 0..nn {
                axpyf(-(g0 as f32) * di[k], md.row(k), f.row_mut(i));
            }
        }
    }
    let kf: Vec<Vec<f32>> = en.blocks.iter().map(|b| b.k.a.iter().map(|&x| x as f32).collect()).collect();
    let q: Vec<Vec<(usize, f32)>> =
        en.q.iter().map(|r| r.iter().map(|&(k, v)| (k, v as f32)).collect()).collect();
    let times_q = |w: &[f32]| -> Vec<f32> { q.iter().map(|r| r.iter().map(|&(k, v)| v * w[k]).sum()).collect() };
    let q_row = |m: &MatF, i: usize| -> Vec<f32> {
        let mut t = vec![0.0f32; nn];
        for &(k, v) in &q[i] {
            axpyf(v, m.row(k), &mut t);
        }
        t
    };
    let norm2 = |m: &MatF| -> f64 { (0..nn).map(|i| dotf(&times_q(&q_row(m, i)), m.row(i))).sum() };
    // y = S p, with <p, S p> and <p, p>
    let apply = |p: &MatF, y: &mut MatF| -> (f64, f64) {
        for v in y.a.iter_mut() {
            *v = 0.0;
        }
        for j in 0..nn {
            let w = times_q(p.row(j));
            let yj = y.row_mut(j);
            for (b, k) in en.blocks.iter().zip(&kf) {
                let m = b.links.len();
                let mut r = vec![0.0f32; m];
                for &x in &b.rows_out {
                    for &(i, v) in &b.out[x] {
                        r[i] += v as f32 * w[x];
                    }
                }
                if r.iter().all(|&v| v == 0.0) {
                    continue;
                }
                let z: Vec<f32> = (0..m).map(|i| dots(&k[i * m..(i + 1) * m], &r)).collect();
                for &x in &b.rows_out {
                    for &(i, v) in &b.out[x] {
                        yj[x] += v as f32 * z[i];
                    }
                }
            }
        }
        for b in &en.blocks {
            let m = b.links.len();
            let mut inner = Mat::zeros(m, m);
            for &x in &b.rows_out {
                let t = times_q(&q_row(p, x));
                let mut e = vec![0.0f64; m];
                for &x2 in &b.rows_out {
                    for &(i, v) in &b.out[x2] {
                        e[i] += v * t[x2] as f64;
                    }
                }
                for &(i, v) in &b.out[x] {
                    axpy(v, &e, &mut inner.a[i * m..(i + 1) * m]);
                }
            }
            let z = b.k.mul(&inner).mul(&b.k);
            for &x in &b.rows_out {
                let mut e = vec![0.0f64; m];
                for &(i, v) in &b.out[x] {
                    axpy(v, &z.a[i * m..(i + 1) * m], &mut e);
                }
                for &x2 in &b.rows_out {
                    let s: f64 = b.out[x2].iter().map(|&(i, v)| v * e[i]).sum();
                    y.a[x * nn + x2] -= (0.5 * s) as f32;
                }
            }
        }
        for i in 0..nn {
            for j in 0..=i {
                let v = y.a[i * nn + j] - y.a[j * nn + i];
                y.a[i * nn + j] = v;
                y.a[j * nn + i] = -v;
            }
        }
        let (mut a1, mut a2) = (0.0, 0.0);
        for i in 0..nn {
            let t = times_q(&q_row(p, i));
            a1 += dotf(&t, y.row(i));
            a2 += dotf(&t, p.row(i));
        }
        (a1, a2)
    };
    let mut r = f;
    let mut p = MatF { n: nn, a: r.a.clone() };
    let mut y = MatF::zeros(nn, nn);
    let rr0 = norm2(&r);
    let mut rr = rr0;
    let mut best = rr0;
    let mut mix = 0.0;
    let mut its = 0;
    while its < 200 && rr > tol * tol * rr0 {
        let (a1, a2) = apply(&p, &mut y);
        if a1 - g0 * a2 <= 0.0 || (its > 0 && rr > 4.0 * best) {
            // rounding floor of single precision
            println!("iteration stopped at the rounding floor, relative residual {:.1e}", (rr / rr0).sqrt());
            assert!((best / rr0).sqrt() < 1e-1, "quadratic sector not above g0");
            break;
        }
        best = best.min(rr);
        let al = rr / (a1 - g0 * a2);
        for ((x, s), t) in r.a.iter_mut().zip(&y.a).zip(&p.a) {
            *x -= al as f32 * (s - g0 as f32 * t);
        }
        mix += al * rr;
        let new = norm2(&r);
        let be = (new / rr) as f32;
        for (x, s) in p.a.iter_mut().zip(&r.a) {
            *x = s + be * *x;
        }
        rr = new;
        its += 1;
        if its % 5 == 0 {
            eprintln!("iteration {}: mixing {:.8} residual {:.1e}", its, mix, (rr / rr0).sqrt());
        }
    }
    println!(
        "quadratic sector: mixing {:+.8} ({} iterations, residual {:.1e}, |F|^2 {:.6}; g_0 = {:.10})",
        -mix,
        its,
        (rr / rr0).sqrt(),
        rr0,
        g0
    );
}
