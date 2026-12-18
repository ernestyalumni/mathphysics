//! YM-DS1 prototype: single-link Dobrushin and a plaquette-family
//! Dobrushin–Shlosman condition for Z2 lattice gauge theory on Z^4,
//! in three period-two gauges (the source's line field, the gauge of its
//! Lemma 116, the forest of YM-W4).
//!
//! Registration: docs/plans/yang-mills-mass-gap/ledger/evidence/YM-DS1/
//! prototype-registration.md (committed before this program existed).
//!
//! Weight exp(beta * sum_p sigma_p). Metric: discrete on {+1,-1}, Hamming on
//! blocks. Boundary conditions: every plaquette sign with a free link outside
//! the block is a free variable (a superset; conservative).
//!
//! Standard library only. Run from Rust/exact-transfer:
//!   nice -n 19 cargo run -q --offline --release --example ym_ds1_z2_prototype

use std::collections::{BTreeSet, HashMap};
use std::time::Instant;

type Site = [i64; 4];

#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug, PartialOrd, Ord)]
struct Link {
    x: Site,
    mu: usize,
}

#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug, PartialOrd, Ord)]
struct Plaq {
    x: Site,
    mu: usize,
    nu: usize,
}

fn shift(x: Site, mu: usize, d: i64) -> Site {
    let mut y = x;
    y[mu] += d;
    y
}

fn class_of(x: &Site) -> usize {
    let mut idx = 0;
    for a in 0..4 {
        idx = idx * 2 + (x[a].rem_euclid(2) as usize);
    }
    idx
}

fn site_of_class(c: usize) -> Site {
    [((c >> 3) & 1) as i64, ((c >> 2) & 1) as i64, ((c >> 1) & 1) as i64, (c & 1) as i64]
}

fn plaq_links(p: &Plaq) -> [Link; 4] {
    [
        Link { x: p.x, mu: p.mu },
        Link { x: shift(p.x, p.mu, 1), mu: p.nu },
        Link { x: shift(p.x, p.nu, 1), mu: p.mu },
        Link { x: p.x, mu: p.nu },
    ]
}

fn plaqs_of(l: &Link) -> Vec<Plaq> {
    let mut v = Vec::with_capacity(6);
    for nu in 0..4 {
        if nu == l.mu {
            continue;
        }
        let (a, b) = if l.mu < nu { (l.mu, nu) } else { (nu, l.mu) };
        v.push(Plaq { x: l.x, mu: a, nu: b });
        v.push(Plaq { x: shift(l.x, nu, -1), mu: a, nu: b });
    }
    v
}

struct Gauge {
    name: &'static str,
    fixed: [[bool; 4]; 16],
}

impl Gauge {
    fn is_fixed(&self, l: &Link) -> bool {
        self.fixed[class_of(&l.x)][l.mu]
    }
}

fn parse_classes(list: &[(&str, usize)]) -> [[bool; 4]; 16] {
    let mut f = [[false; 4]; 16];
    for (digits, mu) in list {
        let b: Vec<usize> = digits.chars().map(|c| c.to_digit(10).unwrap() as usize).collect();
        let idx = b[0] * 8 + b[1] * 4 + b[2] * 2 + b[3];
        f[idx][*mu] = true;
    }
    f
}

/// Exhaustive search for a period-two direction field with exactly one fixed
/// link in every plaquette (the source's Lemma 8 condition, checked directly).
fn find_line_field() -> Option<[usize; 16]> {
    fn count_fixed(sig: &[usize; 16], x: Site, mu: usize, nu: usize) -> usize {
        let p = Plaq { x, mu, nu };
        plaq_links(&p).iter().filter(|l| sig[class_of(&l.x)] == l.mu).count()
    }
    fn rec(k: usize, sig: &mut [usize; 16]) -> bool {
        if k == 16 {
            return true;
        }
        for d in 0..4 {
            sig[k] = d;
            let mut ok = true;
            'outer: for c in 0..=k {
                let x = site_of_class(c);
                for mu in 0..4 {
                    for nu in (mu + 1)..4 {
                        let c1 = class_of(&shift(x, mu, 1));
                        let c2 = class_of(&shift(x, nu, 1));
                        if c1 <= k && c2 <= k && count_fixed(sig, x, mu, nu) != 1 {
                            ok = false;
                            break 'outer;
                        }
                    }
                }
            }
            if ok && rec(k + 1, sig) {
                return true;
            }
        }
        false
    }
    let mut sig = [0usize; 16];
    if rec(0, &mut sig) {
        Some(sig)
    } else {
        None
    }
}

// ---------------------------------------------------------------- W1 solver

/// W1 between two probability vectors on {0,1}^m (bit i set = y_i = -1) for
/// the cost sum_i cost[i] [y_i != y'_i], by successive shortest paths on the
/// hypercube graph. Returns (value, dual gap, max Lipschitz violation).
fn w1_hypercube(m: usize, mu: &[f64], nu: &[f64], cost: &[f64]) -> (f64, f64, f64) {
    let n = 1usize << m;
    let eps = 1e-13;
    let mut flow = vec![0.0f64; n * m];
    let mut exc: Vec<f64> = (0..n).map(|u| mu[u] - nu[u]).collect();
    let mut iters = 0usize;
    loop {
        iters += 1;
        assert!(iters < 100 * n * n + 100, "w1 solver did not terminate");
        let has_source = exc.iter().any(|&e| e > eps);
        if !has_source {
            break;
        }
        let inf = f64::INFINITY;
        let mut dist = vec![inf; n];
        let mut pred: Vec<Option<(usize, usize, bool)>> = vec![None; n];
        for u in 0..n {
            if exc[u] > eps {
                dist[u] = 0.0;
            }
        }
        for _round in 0..(n + 1) {
            let mut changed = false;
            for u in 0..n {
                if dist[u] == inf {
                    continue;
                }
                for i in 0..m {
                    let v = u ^ (1 << i);
                    // forward arc u -> v
                    let nd = dist[u] + cost[i];
                    if nd < dist[v] - 1e-13 {
                        dist[v] = nd;
                        pred[v] = Some((u, i, true));
                        changed = true;
                    }
                    // residual of arc v -> u
                    if flow[v * m + i] > eps {
                        let nd2 = dist[u] - cost[i];
                        if nd2 < dist[v] - 1e-13 {
                            dist[v] = nd2;
                            pred[v] = Some((u, i, false));
                            changed = true;
                        }
                    }
                }
            }
            if !changed {
                break;
            }
        }
        // sink with least distance
        let mut t = usize::MAX;
        for u in 0..n {
            if exc[u] < -eps && (t == usize::MAX || dist[u] < dist[t]) {
                t = u;
            }
        }
        if t == usize::MAX {
            // only rounding residue left: total positive excess must be tiny
            let pos: f64 = exc.iter().filter(|&&e| e > 0.0).sum();
            assert!(pos < 1e-11, "excess imbalance {}", pos);
            break;
        }
        // trace back
        let mut path = Vec::new();
        let mut v = t;
        let mut guard = 0;
        while let Some((u, i, fwd)) = pred[v] {
            path.push((u, v, i, fwd));
            v = u;
            guard += 1;
            assert!(guard <= n + 1, "cycle in predecessor chain");
        }
        let s = v;
        assert!(exc[s] > eps, "path does not start at a source");
        let mut delta = exc[s].min(-exc[t]);
        for &(_u, v2, i, fwd) in &path {
            if !fwd {
                delta = delta.min(flow[v2 * m + i]);
            }
        }
        for &(u, v2, i, fwd) in &path {
            if fwd {
                flow[u * m + i] += delta;
            } else {
                flow[v2 * m + i] -= delta;
                if flow[v2 * m + i] < 0.0 {
                    flow[v2 * m + i] = 0.0;
                }
            }
        }
        exc[s] -= delta;
        exc[t] += delta;
        // absorb tiny residues
        for e in exc.iter_mut() {
            if e.abs() <= eps {
                *e = 0.0;
            }
        }
    }
    let mut primal = 0.0;
    for u in 0..n {
        for i in 0..m {
            primal += flow[u * m + i] * cost[i];
        }
    }
    // dual: potentials by Bellman-Ford from all nodes on the residual graph
    let mut p = vec![0.0f64; n];
    for _round in 0..(n + 2) {
        let mut changed = false;
        for u in 0..n {
            for i in 0..m {
                let v = u ^ (1 << i);
                if p[u] + cost[i] < p[v] - 1e-14 {
                    p[v] = p[u] + cost[i];
                    changed = true;
                }
                if flow[v * m + i] > 1e-13 && p[u] - cost[i] < p[v] - 1e-14 {
                    p[v] = p[u] - cost[i];
                    changed = true;
                }
            }
        }
        if !changed {
            break;
        }
    }
    let mut lip = 0.0f64;
    for u in 0..n {
        for i in 0..m {
            let v = u ^ (1 << i);
            lip = lip.max((p[u] - p[v]).abs() - cost[i]);
        }
    }
    let dual: f64 = (0..n).map(|u| p[u] * (nu[u] - mu[u])).sum();
    (primal, (primal - dual).abs(), lip)
}

// ------------------------------------------------------------ block patterns

/// One block link: number of fully fixed field plaquettes, number of free-sign
/// field plaquettes (not containing k), and whether one field plaquette
/// contains k.
#[derive(Clone, PartialEq, Eq, Hash, PartialOrd, Ord, Debug)]
struct LinkPat {
    frozen: u8,
    free: u8,
    has_k: bool,
    /// bits of the weight of this block link in the metric (1.0 unweighted)
    w_bits: u64,
}

#[derive(Clone, PartialEq, Eq, Hash, Debug)]
struct Pattern {
    internal: bool,
    /// sign of the internal plaquette term (+1 for whole blocks; free for truncated ones)
    isign: i8,
    links: Vec<LinkPat>,
}

fn block_law(beta: f64, internal: bool, isign: i8, h: &[i64]) -> Vec<f64> {
    let m = h.len();
    let n = 1usize << m;
    let mut w = vec![0.0f64; n];
    let mut e_max = f64::NEG_INFINITY;
    let mut ex = vec![0.0f64; n];
    for u in 0..n {
        let mut e = 0.0;
        let mut prod = 1i64;
        for i in 0..m {
            let y = if (u >> i) & 1 == 1 { -1i64 } else { 1 };
            prod *= y;
            e += (h[i] * y) as f64;
        }
        if internal {
            e += (isign as i64 * prod) as f64;
        }
        ex[u] = beta * e;
        e_max = e_max.max(ex[u]);
    }
    let mut z = 0.0;
    for u in 0..n {
        w[u] = (ex[u] - e_max).exp();
        z += w[u];
    }
    for u in 0..n {
        w[u] /= z;
    }
    w
}

struct Stats {
    calls: u64,
    max_gap: f64,
    max_lip: f64,
}

/// sup over boundary fields of W1(mu_h, mu_h') for the pattern.
fn pattern_sup(beta: f64, pat: &Pattern, st: &mut Stats) -> f64 {
    let m = pat.links.len();
    // ranges
    let mut choices: Vec<Vec<(i64, i64)>> = Vec::with_capacity(m);
    for lp in &pat.links {
        let f = lp.frozen as i64;
        let fr = lp.free as i64;
        let mut c = Vec::new();
        let mut r = f - fr;
        while r <= f + fr {
            if lp.has_k {
                c.push((r + 1, r - 1));
                c.push((r - 1, r + 1));
            } else {
                c.push((r, r));
            }
            r += 2;
        }
        choices.push(c);
    }
    let cost: Vec<f64> = pat.links.iter().map(|lp| f64::from_bits(lp.w_bits)).collect();
    let mut idx = vec![0usize; m];
    let mut best = 0.0f64;
    let mut h = vec![0i64; m];
    let mut h2 = vec![0i64; m];
    loop {
        for i in 0..m {
            h[i] = choices[i][idx[i]].0;
            h2[i] = choices[i][idx[i]].1;
        }
        let a = block_law(beta, pat.internal, pat.isign, &h);
        let b = block_law(beta, pat.internal, pat.isign, &h2);
        let (w, gap, lip) = w1_hypercube(m, &a, &b, &cost);
        st.calls += 1;
        st.max_gap = st.max_gap.max(gap);
        st.max_lip = st.max_lip.max(lip);
        best = best.max(w);
        // next
        let mut j = 0;
        loop {
            if j == m {
                return best;
            }
            idx[j] += 1;
            if idx[j] < choices[j].len() {
                break;
            }
            idx[j] = 0;
            j += 1;
        }
    }
}

/// Pattern of the block `block` (free links), with `internal` the plaquette
/// whose free links are the block (None for a single-link block), relative to
/// the flipped free link k.
fn make_pattern(g: &Gauge, block: &[Link], internal: Option<&Plaq>, k: &Link) -> Pattern {
    make_pattern_w(g, block, internal, k, &|_l: &Link| 1.0)
}

fn make_pattern_w(
    g: &Gauge,
    block: &[Link],
    internal: Option<&Plaq>,
    k: &Link,
    wt: &dyn Fn(&Link) -> f64,
) -> Pattern {
    let bset: BTreeSet<Link> = block.iter().cloned().collect();
    let mut links = Vec::new();
    for i in block {
        let mut frozen = 0u8;
        let mut free = 0u8;
        let mut has_k = false;
        for q in plaqs_of(i) {
            if Some(&q) == internal {
                continue;
            }
            let others: Vec<Link> = plaq_links(&q).iter().cloned().filter(|l| l != i).collect();
            for o in &others {
                assert!(!bset.contains(o), "field plaquette meets the block twice");
            }
            if others.contains(k) {
                assert!(!has_k);
                has_k = true;
            } else if others.iter().all(|o| g.is_fixed(o)) {
                frozen += 1;
            } else {
                free += 1;
            }
        }
        links.push(LinkPat { frozen, free, has_k, w_bits: wt(i).to_bits() });
    }
    links.sort();
    Pattern { internal: internal.is_some(), isign: 1, links }
}

struct Model {
    free_reps: Vec<Link>,
    // per free class rep k: single-link patterns (one per free partner e)
    single: Vec<Vec<(Link, Pattern)>>,
    // per free class rep k: plaquette-block patterns (blocks not containing k)
    plaq: Vec<Vec<(Plaq, Pattern)>>,
    // number of blocks containing k
    r_k: Vec<usize>,
}

fn free_partners(g: &Gauge, l: &Link) -> Vec<Link> {
    let mut s = BTreeSet::new();
    for q in plaqs_of(l) {
        for o in plaq_links(&q) {
            if o != *l && !g.is_fixed(&o) {
                s.insert(o);
            }
        }
    }
    s.into_iter().collect()
}

fn build(g: &Gauge) -> Model {
    let mut free_reps = Vec::new();
    for c in 0..16 {
        for mu in 0..4 {
            let l = Link { x: site_of_class(c), mu };
            if !g.is_fixed(&l) {
                free_reps.push(l);
            }
        }
    }
    let mut single = Vec::new();
    let mut plaq = Vec::new();
    let mut r_k = Vec::new();
    for k in &free_reps {
        let parts = free_partners(g, k);
        let mut sv = Vec::new();
        for e in &parts {
            sv.push((*e, make_pattern(g, &[*e], None, k)));
        }
        single.push(sv);
        let mut blocks = BTreeSet::new();
        for i in &parts {
            for p in plaqs_of(i) {
                if !plaq_links(&p).contains(k) {
                    blocks.insert(p);
                }
            }
        }
        let mut pv = Vec::new();
        for p in &blocks {
            let b: Vec<Link> = plaq_links(p).iter().cloned().filter(|l| !g.is_fixed(l)).collect();
            pv.push((*p, make_pattern(g, &b, Some(p), k)));
        }
        plaq.push(pv);
        let rk = plaqs_of(k)
            .iter()
            .filter(|p| plaq_links(p).iter().any(|l| !g.is_fixed(l)))
            .count();
        r_k.push(rk);
    }
    Model { free_reps, single, plaq, r_k }
}

struct Eval {
    col_max: f64,
    row_max: f64,
    perron: f64,
    ds_max: f64,
    ds_worst: usize,
}

fn evaluate(md: &Model, beta: f64, st: &mut Stats, want_single: bool, want_ds: bool) -> Eval {
    let mut cache: HashMap<Pattern, f64> = HashMap::new();
    let mut get = |p: &Pattern, st: &mut Stats| -> f64 {
        if let Some(v) = cache.get(p) {
            return *v;
        }
        let v = pattern_sup(beta, p, st);
        cache.insert(p.clone(), v);
        v
    };
    let nfree = md.free_reps.len();
    let mut col_max = 0.0f64;
    let mut perron = 0.0;
    let mut row_max = 0.0f64;
    if want_single {
        // class index of a free link
        let mut cls_idx = HashMap::new();
        for (a, l) in md.free_reps.iter().enumerate() {
            cls_idx.insert((class_of(&l.x), l.mu), a);
        }
        // M[a][b] = influence of class-b links on rep e of class a (row form)
        let mut mat = vec![vec![0.0f64; nfree]; nfree];
        for kb in 0..nfree {
            let mut col = 0.0;
            for (e, pat) in &md.single[kb] {
                let c = get(pat, st);
                col += c;
                // translate so that e becomes its class rep: influence of k on e
                let a = cls_idx[&(class_of(&e.x), e.mu)];
                mat[a][kb] += c;
            }
            col_max = col_max.max(col);
        }
        for a in 0..nfree {
            let r: f64 = mat[a].iter().sum();
            row_max = row_max.max(r);
        }
        // Perron root by power iteration on M + I (primitive), then subtract one
        let mut v = vec![1.0f64; nfree];
        let mut lam = 0.0;
        for _ in 0..5000 {
            let mut w = v.clone();
            for a in 0..nfree {
                for b in 0..nfree {
                    w[a] += mat[a][b] * v[b];
                }
            }
            let nrm = w.iter().cloned().fold(0.0f64, f64::max);
            for a in 0..nfree {
                w[a] /= nrm;
            }
            lam = nrm - 1.0;
            v = w;
        }
        perron = lam;
    }
    let mut ds_max = 0.0f64;
    let mut ds_worst = 0usize;
    if want_ds {
        for kb in 0..nfree {
            let mut l = 0.0;
            for (_p, pat) in &md.plaq[kb] {
                l += get(pat, st);
            }
            let ratio = l / md.r_k[kb] as f64;
            if ratio > ds_max {
                ds_max = ratio;
                ds_worst = kb;
            }
        }
    }
    Eval { col_max, row_max, perron, ds_max, ds_worst }
}

/// Addendum A: weighted plaquette family. Weights = left Perron vector of the
/// single-link class matrix at the same beta (column form). Returns
/// (max_k L^w_k / R_k, min w, max w, Perron root).
fn weighted_ds(g: &Gauge, md: &Model, beta: f64, st: &mut Stats) -> (f64, f64, f64, f64) {
    let nfree = md.free_reps.len();
    let mut cls_idx = HashMap::new();
    for (a, l) in md.free_reps.iter().enumerate() {
        cls_idx.insert((class_of(&l.x), l.mu), a);
    }
    let mut cache1: HashMap<Pattern, f64> = HashMap::new();
    let mut mat = vec![vec![0.0f64; nfree]; nfree];
    for kb in 0..nfree {
        for (e, pat) in &md.single[kb] {
            let c = *cache1.entry(pat.clone()).or_insert_with(|| pattern_sup(beta, pat, st));
            let a = cls_idx[&(class_of(&e.x), e.mu)];
            mat[a][kb] += c;
        }
    }
    // left Perron vector: sum_a mat[a][b] w_a = rho w_b
    let mut w = vec![1.0f64; nfree];
    let mut rho = 0.0;
    for _ in 0..20000 {
        let mut nw = w.clone();
        for b in 0..nfree {
            for a in 0..nfree {
                nw[b] += mat[a][b] * w[a];
            }
        }
        let nrm = nw.iter().cloned().fold(0.0f64, f64::max);
        for b in 0..nfree {
            nw[b] /= nrm;
        }
        rho = nrm - 1.0;
        w = nw;
    }
    let wmin = w.iter().cloned().fold(f64::INFINITY, f64::min);
    let wmax = w.iter().cloned().fold(0.0f64, f64::max);
    let wt = |l: &Link| -> f64 { w[cls_idx[&(class_of(&l.x), l.mu)]] };
    let mut cache: HashMap<Pattern, f64> = HashMap::new();
    let mut ratio_max = 0.0f64;
    for (kb, k) in md.free_reps.iter().enumerate() {
        let mut lsum = 0.0;
        for (p, _) in &md.plaq[kb] {
            let b: Vec<Link> = plaq_links(p).iter().cloned().filter(|l| !g.is_fixed(l)).collect();
            let pat = make_pattern_w(g, &b, Some(p), k, &wt);
            let s = *cache.entry(pat.clone()).or_insert_with(|| pattern_sup(beta, &pat, st));
            lsum += s / w[kb];
        }
        ratio_max = ratio_max.max(lsum / md.r_k[kb] as f64);
    }
    (ratio_max, wmin, wmax, rho)
}

/// Addendum B: hereditary plaquette family. For each block, the maximum over
/// nonempty subsets Q of its free links (the others frozen) and, for proper
/// subsets, over the sign of the internal plaquette term. Weighted (left
/// Perron vector at the same beta) if `weighted`. If `full_only`, only Q = B
/// (check B1). Returns (max ratio, histogram of the size of the maximizing
/// subset relative to the block size: [same size, one less, two less, three less]).
fn hereditary_ds(
    g: &Gauge,
    md: &Model,
    beta: f64,
    st: &mut Stats,
    weighted: bool,
    full_only: bool,
) -> (f64, [usize; 4]) {
    let nfree = md.free_reps.len();
    let mut cls_idx = HashMap::new();
    for (a, l) in md.free_reps.iter().enumerate() {
        cls_idx.insert((class_of(&l.x), l.mu), a);
    }
    let mut w = vec![1.0f64; nfree];
    if weighted {
        let mut cache1: HashMap<Pattern, f64> = HashMap::new();
        let mut mat = vec![vec![0.0f64; nfree]; nfree];
        for kb in 0..nfree {
            for (e, pat) in &md.single[kb] {
                let c = *cache1.entry(pat.clone()).or_insert_with(|| pattern_sup(beta, pat, st));
                let a = cls_idx[&(class_of(&e.x), e.mu)];
                mat[a][kb] += c;
            }
        }
        for _ in 0..20000 {
            let mut nw = w.clone();
            for b in 0..nfree {
                for a in 0..nfree {
                    nw[b] += mat[a][b] * w[a];
                }
            }
            let nrm = nw.iter().cloned().fold(0.0f64, f64::max);
            for b in 0..nfree {
                nw[b] /= nrm;
            }
            w = nw;
        }
    }
    let wt = |l: &Link| -> f64 { w[cls_idx[&(class_of(&l.x), l.mu)]] };
    let mut cache: HashMap<Pattern, f64> = HashMap::new();
    let mut ratio_max = 0.0f64;
    let mut hist = [0usize; 4];
    for (kb, k) in md.free_reps.iter().enumerate() {
        let mut lsum = 0.0;
        for (p, _) in &md.plaq[kb] {
            let b: Vec<Link> = plaq_links(p).iter().cloned().filter(|l| !g.is_fixed(l)).collect();
            let nb = b.len();
            let mut best = 0.0f64;
            let mut best_drop = 0usize;
            for mask in 1usize..(1 << nb) {
                if full_only && mask != (1 << nb) - 1 {
                    continue;
                }
                let q: Vec<Link> = (0..nb).filter(|i| (mask >> i) & 1 == 1).map(|i| b[i]).collect();
                let signs: &[i8] = if q.len() == nb { &[1] } else { &[1, -1] };
                for &s in signs {
                    let mut pat = make_pattern_w(g, &q, Some(p), k, &wt);
                    pat.isign = s;
                    let v = *cache.entry(pat.clone()).or_insert_with(|| pattern_sup(beta, &pat, st)) / w[kb];
                    if v > best + 1e-15 {
                        best = v;
                        best_drop = nb - q.len();
                    }
                }
            }
            if best > 0.0 {
                hist[best_drop.min(3)] += 1;
            }
            lsum += best;
        }
        ratio_max = ratio_max.max(lsum / md.r_k[kb] as f64);
    }
    (ratio_max, hist)
}

fn run_hereditary(gauges: &[Gauge], beta_cc: f64, mut all_ok: bool, t0: Instant) {
    println!("\n==== addendum B: hereditary plaquette family (prototype-addendum-hereditary.md) ====");
    for g in gauges {
        let is_lf = g.name.starts_with("LF");
        let is_w4 = g.name.starts_with("W4F");
        if !is_lf && !is_w4 {
            continue;
        }
        println!("\n-- gauge {} --", g.name);
        let md = build(g);
        let mut st = Stats { calls: 0, max_gap: 0.0, max_lip: 0.0 };
        if is_w4 {
            let (r_full, _) = hereditary_ds(g, &md, beta_cc, &mut st, true, true);
            let b1 = (r_full - 0.957622).abs() < 1e-6;
            println!("B1 whole blocks only, weighted, at beta_cc: ratio {:.7} (addendum A: 0.957622): {}", r_full, b1);
            all_ok &= b1;
            let t1 = Instant::now();
            let (r_cc, hist) = hereditary_ds(g, &md, beta_cc, &mut st, true, false);
            let dt = t1.elapsed().as_secs_f64();
            println!(
                "W4F weighted hereditary ratio at beta_cc = {:.7}: {:.6}  ({})  [{:.1} s]",
                beta_cc,
                r_cc,
                if r_cc < 1.0 { "PASSES_CEILING_HEREDITARY" } else { "BELOW" },
                dt
            );
            println!(
                "  maximizing subset relative to the block, over (block, k) pairs: whole {}, one link frozen {}, two frozen {}, three frozen {}",
                hist[0], hist[1], hist[2], hist[3]
            );
            let (r_pw, _) = hereditary_ds(g, &md, 0.0829946, &mut st, true, false);
            println!("W4F weighted hereditary ratio at beta_Pw = 0.0829946: {:.6}", r_pw);
            if dt < 120.0 {
                let b = bisect_tol(|b| hereditary_ds(g, &md, b, &mut st, true, false).0, 0.0700, 0.0830, 1e-5);
                println!(
                    "beta_Ph (W4F, weighted, hereditary) = {:.6}; against the ceiling {:.7}: {}",
                    b,
                    beta_cc,
                    if b > beta_cc { "PASSES" } else { "BELOW" }
                );
            } else {
                println!("evaluation slower than two minutes: threshold not computed (registered fallback)");
            }
        }
        if is_lf {
            let (r, hist) = hereditary_ds(g, &md, 0.0929782, &mut st, false, false);
            println!(
                "LF unweighted hereditary ratio at beta_P = 0.0929782: {:.6}; maximizing subsets: whole {}, one frozen {}, two frozen {}",
                r, hist[0], hist[1], hist[2]
            );
        }
        println!(
            "W1 calls {}; max dual gap {:.2e}; max Lipschitz violation {:.2e}",
            st.calls, st.max_gap, st.max_lip
        );
        all_ok &= st.max_gap < 1e-12 && st.max_lip < 1e-12;
    }
    println!("\nall checks pass: {}", all_ok);
    println!("elapsed {:.1} s", t0.elapsed().as_secs_f64());
}

fn bisect<F: FnMut(f64) -> f64>(mut f: F, lo0: f64, hi0: f64) -> f64 {
    let (mut lo, mut hi) = (lo0, hi0);
    assert!(f(lo) < 1.0 && f(hi) > 1.0, "bisection bracket");
    while hi - lo > 1e-8 {
        let mid = 0.5 * (lo + hi);
        if f(mid) < 1.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

fn artanh(x: f64) -> f64 {
    0.5 * ((1.0 + x) / (1.0 - x)).ln()
}

// -------------------------------------------------------------- checks

fn lcg(state: &mut u64) -> f64 {
    *state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
    ((*state >> 11) as f64) / ((1u64 << 53) as f64)
}

fn check_w1() -> bool {
    let mut ok = true;
    // one coordinate
    let (w, _, _) = w1_hypercube(1, &[0.3, 0.7], &[0.6, 0.4], &[1.0]);
    println!("C3a one coordinate: W1 = {:.15} (expected 0.3)", w);
    ok &= (w - 0.3).abs() < 1e-14;
    // product measures
    let mut s = 12345u64;
    let mut worst_prod = 0.0f64;
    for _ in 0..2000 {
        let m = 1 + (lcg(&mut s) * 4.0) as usize;
        let m = m.min(4);
        let pa: Vec<f64> = (0..m).map(|_| lcg(&mut s)).collect();
        let pb: Vec<f64> = (0..m).map(|_| lcg(&mut s)).collect();
        let n = 1 << m;
        let mut a = vec![1.0; n];
        let mut b = vec![1.0; n];
        for u in 0..n {
            for i in 0..m {
                let bit = (u >> i) & 1;
                a[u] *= if bit == 1 { pa[i] } else { 1.0 - pa[i] };
                b[u] *= if bit == 1 { pb[i] } else { 1.0 - pb[i] };
            }
        }
        let expect: f64 = (0..m).map(|i| (pa[i] - pb[i]).abs()).sum();
        let (w, _, _) = w1_hypercube(m, &a, &b, &vec![1.0; m]);
        worst_prod = worst_prod.max((w - expect).abs());
    }
    println!("C3b product measures, 2000 pairs: max |W1 - sum TV| = {:.2e}", worst_prod);
    ok &= worst_prod < 1e-12;
    // random pairs: dual equality and lower bound by marginals
    let mut max_gap = 0.0f64;
    let mut max_lip = 0.0f64;
    let mut lb_viol = 0.0f64;
    for _ in 0..20000 {
        let m = 1 + ((lcg(&mut s) * 4.0) as usize).min(3);
        let n = 1 << m;
        let mut a: Vec<f64> = (0..n).map(|_| lcg(&mut s)).collect();
        let mut b: Vec<f64> = (0..n).map(|_| lcg(&mut s)).collect();
        let za: f64 = a.iter().sum();
        let zb: f64 = b.iter().sum();
        a.iter_mut().for_each(|x| *x /= za);
        b.iter_mut().for_each(|x| *x /= zb);
        let (w, gap, lip) = w1_hypercube(m, &a, &b, &vec![1.0; m]);
        max_gap = max_gap.max(gap);
        max_lip = max_lip.max(lip);
        let mut lb = 0.0;
        for i in 0..m {
            let ma: f64 = (0..n).filter(|u| (u >> i) & 1 == 1).map(|u| a[u]).sum();
            let mb: f64 = (0..n).filter(|u| (u >> i) & 1 == 1).map(|u| b[u]).sum();
            lb += (ma - mb).abs();
        }
        lb_viol = lb_viol.max(lb - w);
    }
    println!(
        "C3c random pairs, 20000: max dual gap {:.2e}, max Lipschitz violation {:.2e}, max (marginal bound - W1) {:.2e}",
        max_gap, max_lip, lb_viol
    );
    ok &= max_gap < 1e-12 && max_lip < 1e-12 && lb_viol < 1e-12;
    ok
}

fn bisect_tol<F: FnMut(f64) -> f64>(mut f: F, lo0: f64, hi0: f64, tol: f64) -> f64 {
    let (mut lo, mut hi) = (lo0, hi0);
    assert!(f(lo) < 1.0 && f(hi) > 1.0, "bisection bracket");
    while hi - lo > tol {
        let mid = 0.5 * (lo + hi);
        if f(mid) < 1.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

fn run_weighted(gauges: &[Gauge], beta_cc: f64, mut all_ok: bool, t0: Instant) {
    println!("\n==== addendum A: weighted plaquette family (prototype-addendum-weighted.md) ====");
    let mut rows = Vec::new();
    for g in gauges {
        println!("\n-- gauge {} --", g.name);
        let md = build(g);
        let mut st = Stats { calls: 0, max_gap: 0.0, max_lip: 0.0 };
        let brho = bisect(|b| evaluate(&md, b, &mut st, true, false).perron, 1e-4, 0.3);
        let t1 = Instant::now();
        let (r_cc, wmin, wmax, rho_cc) = weighted_ds(g, &md, beta_cc, &mut st);
        let dt = t1.elapsed().as_secs_f64();
        println!(
            "at beta_cc = {:.7}: weighted plaquette L/R max = {:.6}; single-link Perron root {:.6}; weights min {:.6} max {:.6}; evaluation {:.1} s",
            beta_cc, r_cc, rho_cc, wmin, wmax, dt
        );
        let bpw = if dt < 60.0 {
            Some(bisect_tol(|b| weighted_ds(g, &md, b, &mut st).0, 1e-3, 0.1, 1e-6))
        } else {
            None
        };
        match bpw {
            Some(b) => {
                println!("beta_rho = {:.7}; beta_Pw (weighted plaquette family) = {:.7}; beta_Pw / beta_rho = {:.5}", brho, b, b / brho);
                println!(
                    "verdict against the class ceiling {:.7}: {}",
                    beta_cc,
                    if b > beta_cc { "PASSES_CEILING" } else { "BELOW_CEILING" }
                );
                println!("A-P3 (beta_Pw > beta_rho): {}", b > brho);
                if g.name.starts_with("LF") {
                    let a1 = (wmax - wmin) < 1e-12 && (b - 0.0929782).abs() < 1e-6;
                    println!("A1 (LF weights constant, beta_Pw = beta_P of the registered run): {}", a1);
                    all_ok &= a1;
                }
                rows.push((g.name, brho, b));
            }
            None => println!("evaluation slower than one minute: threshold not computed (registered fallback)"),
        }
        println!(
            "W1 calls {}; max dual gap {:.2e}; max Lipschitz violation {:.2e}",
            st.calls, st.max_gap, st.max_lip
        );
        all_ok &= st.max_gap < 1e-12 && st.max_lip < 1e-12;
    }
    println!("\n==== addendum A summary ====");
    println!("gauge | beta_rho | beta_Pw | beta_Pw/beta_rho | ceiling");
    for (n, br, b) in &rows {
        println!("{} | {:.6} | {:.6} | {:.4} | {}", n, br, b, b / br, if *b > beta_cc { "PASSES" } else { "BELOW" });
    }
    println!("\nall checks pass: {}", all_ok);
    println!("elapsed {:.1} s", t0.elapsed().as_secs_f64());
}

fn main() {
    let t0 = Instant::now();
    println!("YM-DS1 Z2 prototype (registration: prototype-registration.md)");
    println!("weight exp(beta sum_p sigma_p); Hamming metric; sup over a superset of boundary signs\n");
    let mut all_ok = check_w1();

    // gauges
    let sig = find_line_field().expect("no line field found");
    let mut lf = [[false; 4]; 16];
    for c in 0..16 {
        lf[c][sig[c]] = true;
    }
    // C2: one fixed link per plaquette, straight lines
    let lf_gauge = Gauge { name: "LF (line field of the source)", fixed: lf };
    let mut c2 = true;
    for c in 0..16 {
        let x = site_of_class(c);
        for mu in 0..4 {
            for nu in (mu + 1)..4 {
                let n = plaq_links(&Plaq { x, mu, nu }).iter().filter(|l| lf_gauge.is_fixed(l)).count();
                c2 &= n == 1;
            }
        }
        let d = sig[c];
        c2 &= sig[class_of(&shift(x, d, 1))] == d;
    }
    println!("C2 line field sigma (classes x0x1x2x3 = 0000..1111): {:?}; one fixed link per plaquette and straight lines: {}", sig, c2);
    all_ok &= c2;

    let g116 = Gauge {
        name: "G116 (first link of every coarse path fixed)",
        fixed: parse_classes(&[("0000", 0), ("0000", 1), ("0000", 2), ("0000", 3)]),
    };
    let w4f = Gauge {
        name: "W4F (forest of YM-W4, E4)",
        fixed: parse_classes(&[
            ("0000", 0), ("0000", 1), ("0000", 2), ("0000", 3),
            ("1100", 0), ("1100", 2), ("1010", 2), ("1010", 3),
            ("0110", 1), ("1001", 3), ("0101", 1), ("0011", 1),
            ("1011", 1), ("0111", 0), ("1111", 2),
        ]),
    };
    let gauges = [lf_gauge, g116, w4f];
    let beta_cc = artanh(98.0 / 620.0) / 2.0;
    println!("\nZ2 class ceiling (620/49) tanh(2b)/2 = 1: beta_cc = {:.7}", beta_cc);
    if std::env::args().any(|a| a == "weighted") {
        run_weighted(&gauges, beta_cc, all_ok, t0);
        return;
    }
    if std::env::args().any(|a| a == "hereditary") {
        run_hereditary(&gauges, beta_cc, all_ok, t0);
        return;
    }

    let mut summary = Vec::new();
    for g in gauges.iter() {
        println!("\n==== gauge {} ====", g.name);
        let md = build(g);
        let nfree = md.free_reps.len();
        // C1 counts
        let mut hist = [0usize; 19];
        for k in &md.free_reps {
            hist[free_partners(g, k).len()] += 1;
        }
        let kmax = (0..19).rev().find(|&i| hist[i] > 0).unwrap();
        print!("free classes {}, free-partner histogram per cell:", nfree);
        for i in 0..19 {
            if hist[i] > 0 {
                print!(" {}:{}", i, hist[i]);
            }
        }
        println!("  (K = {})", kmax);
        let c1 = if g.name.starts_with("LF") {
            hist[12] == nfree && nfree == 48
        } else if g.name.starts_with("G116") {
            kmax == 18 && nfree == 60
        } else {
            nfree == 49
                && hist[10] == 1
                && hist[11] == 6
                && hist[12] == 5
                && hist[13] == 13
                && hist[14] == 11
                && hist[15] == 13
        };
        println!("C1 counts as registered: {}", c1);
        all_ok &= c1;
        let rk_ok = md.r_k.iter().all(|&r| r == 6);
        println!("blocks containing each free link: all six: {}", rk_ok);
        all_ok &= rk_ok;
        let npat: usize = md.plaq.iter().map(|v| v.len()).sum();
        let mut distinct = BTreeSet::new();
        for v in &md.plaq {
            for (_, p) in v {
                distinct.insert(format!("{:?}", p));
            }
        }
        println!("plaquette blocks touching partners, summed over classes: {}; distinct patterns: {}", npat, distinct.len());
        let mut sizes = [0usize; 5];
        for v in &md.plaq {
            for (_, p) in v {
                sizes[p.links.len()] += 1;
            }
        }
        println!("block sizes (free links per plaquette) among them: 1:{} 2:{} 3:{} 4:{}", sizes[1], sizes[2], sizes[3], sizes[4]);

        let mut st = Stats { calls: 0, max_gap: 0.0, max_lip: 0.0 };
        // C4: single-link coefficient = tanh(2b)/2 when at most three of the other five are fixed
        let b_test = 0.07;
        let mut c4 = true;
        for (kb, _k) in md.free_reps.iter().enumerate() {
            for (_e, pat) in &md.single[kb] {
                let lp = &pat.links[0];
                let c = pattern_sup(b_test, pat, &mut st);
                if lp.frozen <= 3 {
                    c4 &= (c - (2.0 * b_test).tanh() / 2.0).abs() < 1e-13;
                }
            }
        }
        println!("C4 single-link coefficient tanh(2b)/2 where at most three of the other five plaquettes are fixed (b = 0.07): {}", c4);
        all_ok &= c4;
        // C5: small beta
        let b0 = 1e-4;
        let ev0 = evaluate(&md, b0, &mut st, true, true);
        let c0 = (2.0 * b0).tanh() / 2.0;
        let mut first_order_max = 0.0f64;
        for kb in 0..nfree {
            let mut cnt = 0usize;
            for (_, p) in &md.plaq[kb] {
                cnt += p.links.iter().filter(|l| l.has_k).count();
            }
            first_order_max = first_order_max.max(cnt as f64 / md.r_k[kb] as f64);
        }
        println!(
            "C5 beta = 1e-4: max L/R / (tanh(2b)/2) = {:.5}, first-order count max = {:.5}; column max / c = {:.5}",
            ev0.ds_max / c0, first_order_max, ev0.col_max / c0
        );
        let c5 = (ev0.ds_max / c0 - first_order_max).abs() < 0.01 * first_order_max;
        all_ok &= c5;

        let b1 = bisect(|b| evaluate(&md, b, &mut st, true, false).col_max, 1e-4, 0.3);
        let brho = bisect(|b| evaluate(&md, b, &mut st, true, false).perron, 1e-4, 0.3);
        let brow = bisect(|b| evaluate(&md, b, &mut st, true, false).row_max, 1e-4, 0.3);
        let bp = bisect(|b| evaluate(&md, b, &mut st, false, true).ds_max, 1e-4, 0.3);
        let evp = evaluate(&md, bp, &mut st, false, true);
        let wk = md.free_reps[evp.ds_worst];
        println!("beta_1   (max column sum = 1)      = {:.7}", b1);
        println!("beta_row (max row sum = 1)         = {:.7}", brow);
        println!("beta_rho (Perron root = 1)         = {:.7}", brho);
        println!("beta_P   (plaquette family, L/R=1) = {:.7}   worst class: x={:?} mu={}", bp, wk.x, wk.mu);
        println!("gain beta_P / beta_1 = {:.5};  beta_P / beta_rho = {:.5}", bp / b1, bp / brho);
        println!(
            "verdict against the class ceiling {:.7}: {}",
            beta_cc,
            if bp > beta_cc { "PASSES_CEILING" } else { "BELOW_CEILING" }
        );
        for &b in &[0.05, 0.06, 0.07, 0.0797, 0.09] {
            let ev = evaluate(&md, b, &mut st, true, true);
            println!(
                "  beta {:.4}: col max {:.5}  row max {:.5}  Perron {:.5}  plaquette L/R max {:.5}",
                b, ev.col_max, ev.row_max, ev.perron, ev.ds_max
            );
        }
        println!(
            "W1 calls {}; max dual gap {:.2e}; max Lipschitz violation {:.2e}",
            st.calls, st.max_gap, st.max_lip
        );
        all_ok &= st.max_gap < 1e-12 && st.max_lip < 1e-12;
        let _ = ev0.row_max;
        summary.push((g.name, kmax, b1, brho, bp));
    }
    println!("\n==== summary ====");
    println!("gauge | K | beta_1 | beta_rho | beta_P | beta_P/beta_1 | ceiling");
    for (n, k, b1, br, bp) in &summary {
        println!(
            "{} | {} | {:.5} | {:.5} | {:.5} | {:.4} | {}",
            n, k, b1, br, bp, bp / b1,
            if *bp > beta_cc { "PASSES" } else { "BELOW" }
        );
    }
    println!("\nall checks pass: {}", all_ok);
    println!("elapsed {:.1} s", t0.elapsed().as_secs_f64());
}
