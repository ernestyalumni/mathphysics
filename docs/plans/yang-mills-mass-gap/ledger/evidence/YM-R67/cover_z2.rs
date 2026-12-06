//! YM-R67 finite control. Z2 lattice gauge theory on B = C_t x T^2_m and on its time double
//! D = C_{2t} x T^2_m. With u = tanh(beta), Z = cosh(beta)^P * sum over closed plaquette sets S of
//! u^|S|; the prefactor cancels in kappa = 2 log Z(B) - log Z(D) because P(D) = 2 P(B).
//!
//! Method A (transfer trace): the generating polynomial Tr T^n, truncated at degree K, where T acts
//! on even spatial link sets E (electric flux) with T(E,E') = u^|E'| * sum_{F : dF = E+E'} u^|F|.
//! Method B (graph expansion): connected closed plaquette sets (polymers, compatible = link-disjoint),
//! clusters of one or two polymers (enough below order 3 * minimal polymer size), each classified
//! by its covering behaviour: in B, nontrivial monodromy of the support in the cover D -> B; in D,
//! a link support that meets its own deck translate. The program checks, order by order:
//!   (1) DFS surface enumerator = transfer trace (and = a Gray-code enumeration of the
//!       two-cycle space of the three-dimensional complex, when requested);
//!   (2) cluster sum of all clusters = log of the transfer trace (completeness of the expansion);
//!   (3) lifting: sum over D clusters with deck-free support = 2 * sum over B clusters of trivial
//!       monodromy, also restricted to clusters meeting the cut;
//!   (4) kappa from the transfer trace = 2 R_B - R_D from the non-lifting clusters.
//! Usage: cover_z2 <m> <t> <K> [gray] [full=u1,u2,...]   (full = dense float transfer, m = 3 only)
//! Build: rustc --edition 2021 -O -C overflow-checks=on cover_z2.rs
use std::collections::{HashMap, HashSet, VecDeque};

const PLANES: [(usize, usize); 3] = [(0, 1), (0, 2), (1, 2)];

struct Geo {
    n: usize,
    m: usize,
    nsites: usize,
    plaq_links: Vec<[usize; 4]>,
    link_plaqs: Vec<Vec<usize>>,
}

impl Geo {
    fn new(n: usize, m: usize) -> Geo {
        assert!(n >= 2 && m >= 2, "all periods must be at least two");
        let nsites = n * m * m;
        let mut g = Geo { n, m, nsites, plaq_links: vec![[0; 4]; 3 * nsites], link_plaqs: vec![Vec::new(); 3 * nsites] };
        for s in 0..nsites {
            for (pl, &(mu, nu)) in PLANES.iter().enumerate() {
                let l = [3 * s + mu, 3 * g.shift(s, mu) + nu, 3 * g.shift(s, nu) + mu, 3 * s + nu];
                let distinct: HashSet<usize> = l.iter().copied().collect();
                assert_eq!(distinct.len(), 4);
                g.plaq_links[3 * s + pl] = l;
                for &k in &l {
                    g.link_plaqs[k].push(3 * s + pl);
                }
            }
        }
        g
    }
    fn site(&self, x0: usize, x1: usize, x2: usize) -> usize {
        x0 % self.n + self.n * (x1 % self.m + self.m * (x2 % self.m))
    }
    fn coords(&self, s: usize) -> (usize, usize, usize) {
        (s % self.n, (s / self.n) % self.m, s / (self.n * self.m))
    }
    fn shift(&self, s: usize, dir: usize) -> usize {
        let (a, b, c) = self.coords(s);
        match dir {
            0 => self.site(a + 1, b, c),
            1 => self.site(a, b + 1, c),
            _ => self.site(a, b, c + 1),
        }
    }
    fn count(&self) -> usize {
        3 * self.nsites
    }
    /// Does the link touch one of the given time slices?
    fn link_touches(&self, l: usize, slices: &[usize]) -> bool {
        let (x0, _, _) = self.coords(l / 3);
        slices.contains(&x0) || (l % 3 == 0 && slices.contains(&((x0 + 1) % self.n)))
    }
}

fn words(nbits: usize) -> usize {
    (nbits + 63) / 64
}
fn bset(b: &mut [u64], i: usize) {
    b[i / 64] |= 1u64 << (i % 64);
}
fn bget(b: &[u64], i: usize) -> bool {
    (b[i / 64] >> (i % 64)) & 1 == 1
}
fn bcount(b: &[u64]) -> usize {
    b.iter().map(|w| w.count_ones() as usize).sum()
}
fn bmeet(a: &[u64], b: &[u64]) -> bool {
    a.iter().zip(b).any(|(x, y)| x & y != 0)
}
fn bits(b: &[u64]) -> Vec<usize> {
    let mut v = Vec::new();
    for (w, &x) in b.iter().enumerate() {
        let mut y = x;
        while y != 0 {
            v.push(64 * w + y.trailing_zeros() as usize);
            y &= y - 1;
        }
    }
    v
}

/// The spatial torus T^2_m: links (y, d) with index 2*(y1 + m*y2) + (d - 1), plaquettes y.
struct Slice {
    m: usize,
    /// (boundary, plaquette mask, |F|, |F| + |dF|), sorted by the last entry.
    fsets: Vec<(u64, u32, usize, usize)>,
    bd_map: HashMap<u64, Vec<(u32, usize)>>,
    z1_all: Vec<u64>,
}

fn slink(m: usize, y1: usize, y2: usize, d: usize) -> usize {
    2 * ((y1 % m) + m * (y2 % m)) + (d - 1)
}

impl Slice {
    fn new(m: usize) -> Slice {
        assert!(m * m <= 25 && 2 * m * m <= 64);
        let np = m * m;
        let mut plaq_bd = vec![0u64; np];
        for y2 in 0..m {
            for y1 in 0..m {
                let y = y1 + m * y2;
                for l in [slink(m, y1, y2, 1), slink(m, y1 + 1, y2, 2), slink(m, y1, y2 + 1, 1), slink(m, y1, y2, 2)] {
                    plaq_bd[y] ^= 1u64 << l;
                }
                assert_eq!(plaq_bd[y].count_ones(), 4);
            }
        }
        let mut fsets = Vec::with_capacity(1 << np);
        let mut bd_map: HashMap<u64, Vec<(u32, usize)>> = HashMap::new();
        for mask in 0u32..(1u32 << np) {
            let mut bd = 0u64;
            for y in 0..np {
                if (mask >> y) & 1 == 1 {
                    bd ^= plaq_bd[y];
                }
            }
            let size = mask.count_ones() as usize;
            fsets.push((bd, mask, size, size + bd.count_ones() as usize));
            bd_map.entry(bd).or_default().push((mask, size));
        }
        fsets.sort_by_key(|f| (f.3, f.1));
        for list in bd_map.values() {
            assert_eq!(list.len(), 2, "each boundary has exactly the preimages F and its complement");
        }
        // Basis of the even link sets: m*m - 1 plaquette boundaries and two straight loops.
        let mut basis: Vec<u64> = plaq_bd[..np - 1].to_vec();
        let mut loop1 = 0u64;
        let mut loop2 = 0u64;
        for k in 0..m {
            loop1 |= 1u64 << slink(m, k, 0, 1);
            loop2 |= 1u64 << slink(m, 0, k, 2);
        }
        basis.push(loop1);
        basis.push(loop2);
        let dim = basis.len();
        let mut z1_all = vec![0u64];
        let mut cur = 0u64;
        for i in 1u64..(1u64 << dim) {
            cur ^= basis[i.trailing_zeros() as usize];
            z1_all.push(cur);
        }
        let distinct: HashSet<u64> = z1_all.iter().copied().collect();
        assert_eq!(distinct.len(), 1 << dim, "basis of the even link sets is independent");
        for &e in &z1_all {
            for y2 in 0..m {
                for y1 in 0..m {
                    let deg = [slink(m, y1, y2, 1), slink(m, y1 + m - 1, y2, 1), slink(m, y1, y2, 2), slink(m, y1, y2 + m - 1, 2)]
                        .iter()
                        .filter(|&&l| (e >> l) & 1 == 1)
                        .count();
                    assert_eq!(deg % 2, 0);
                }
            }
        }
        if m == 3 {
            // dim Z_1 = L - V + 1; check by brute force that no other even set exists.
            let mut even = 0usize;
            for e in 0u64..(1u64 << (2 * m * m)) {
                let mut ok = true;
                'site: for y2 in 0..m {
                    for y1 in 0..m {
                        let deg = [slink(m, y1, y2, 1), slink(m, y1 + m - 1, y2, 1), slink(m, y1, y2, 2), slink(m, y1, y2 + m - 1, 2)]
                            .iter()
                            .filter(|&&l| (e >> l) & 1 == 1)
                            .count();
                        if deg % 2 == 1 {
                            ok = false;
                            break 'site;
                        }
                    }
                }
                if ok {
                    even += 1;
                }
            }
            assert_eq!(even, 1 << dim);
        }
        Slice { m, fsets, bd_map, z1_all }
    }
    fn is_boundary(&self, e: u64) -> bool {
        self.bd_map.contains_key(&e)
    }
}

type Poly = Vec<i128>;

fn pmul_add(acc: &mut Poly, p: &Poly, q: &Poly, k: usize) {
    for a in 0..=k {
        if p[a] == 0 {
            continue;
        }
        for b in 0..=(k - a) {
            if q[b] != 0 {
                acc[a + b] += p[a] * q[b];
            }
        }
    }
}

/// Method A: Tr T^n truncated at degree k.
fn transfer_series(sl: &Slice, n: usize, k: usize) -> Poly {
    let states: Vec<u64> = sl.z1_all.iter().copied().filter(|e| e.count_ones() as usize <= k).collect();
    let idx: HashMap<u64, usize> = states.iter().enumerate().map(|(i, &e)| (e, i)).collect();
    let mut t: Vec<Vec<(usize, Poly)>> = Vec::with_capacity(states.len());
    for &e in &states {
        let pe = e.count_ones() as usize;
        let mut row: HashMap<usize, Poly> = HashMap::new();
        for &(bd, _mask, size, c0) in &sl.fsets {
            if c0 > k + pe {
                break;
            }
            let e2 = e ^ bd;
            let deg = size + e2.count_ones() as usize;
            if deg > k {
                continue;
            }
            if let Some(&j) = idx.get(&e2) {
                row.entry(j).or_insert_with(|| vec![0; k + 1])[deg] += 1;
            }
        }
        t.push(row.into_iter().collect());
    }
    let mut mpow = t.clone();
    for _ in 1..n {
        let mut next = Vec::with_capacity(states.len());
        for row in &mpow {
            let mut acc: HashMap<usize, Poly> = HashMap::new();
            for (j, p) in row {
                for (l, q) in &t[*j] {
                    let e = acc.entry(*l).or_insert_with(|| vec![0; k + 1]);
                    pmul_add(e, p, q, k);
                }
            }
            next.push(acc.into_iter().filter(|(_, p)| p.iter().any(|&c| c != 0)).collect());
        }
        mpow = next;
    }
    let mut tr = vec![0i128; k + 1];
    for (i, row) in mpow.iter().enumerate() {
        for (j, p) in row {
            if *j == i {
                for d in 0..=k {
                    tr[d] += p[d];
                }
            }
        }
    }
    tr
}

/// n * [u^n] log Z, an integer when Z has integer coefficients and Z(0) = 1.
fn log_numerators(a: &Poly) -> Vec<i128> {
    assert_eq!(a[0], 1);
    let k = a.len() - 1;
    let mut c = vec![0i128; k + 1];
    for n in 1..=k {
        let mut v = n as i128 * a[n];
        for j in 1..n {
            v -= c[j] * a[n - j];
        }
        c[n] = v;
    }
    c
}

struct Polymer {
    size: usize,
    plaqs: Vec<usize>,
    pbits: Vec<u64>,
    lbits: Vec<u64>,
    flux: bool,
    slabs: usize,
}

/// Enumerate every closed plaquette set of size <= k by its slices; return the weight
/// enumerator and the connected ones.
fn surfaces(geo: &Geo, sl: &Slice, k: usize) -> (Vec<u64>, Vec<Polymer>) {
    let n = geo.n;
    let m = sl.m;
    let mut hist = vec![0u64; k + 1];
    let mut polys = Vec::new();
    let mut es = vec![0u64; n];
    let mut fs = vec![0u32; n];
    #[allow(clippy::too_many_arguments)]
    fn rec(s: usize, es: &mut Vec<u64>, fs: &mut Vec<u32>, cost: usize, k: usize, geo: &Geo, sl: &Slice, hist: &mut Vec<u64>, polys: &mut Vec<Polymer>) {
        let n = es.len();
        if s == n {
            let need = es[n - 1] ^ es[0];
            if let Some(list) = sl.bd_map.get(&need) {
                for &(mask, size) in list {
                    if cost + size <= k {
                        fs[0] = mask;
                        emit(es, fs, cost + size, geo, sl, hist, polys);
                    }
                }
            }
            return;
        }
        let prev = es[s - 1];
        let pc = prev.count_ones() as usize;
        for &(bd, mask, size, c0) in &sl.fsets {
            if c0 > k - cost + pc {
                break;
            }
            let e = prev ^ bd;
            let c = cost + size + e.count_ones() as usize;
            if c > k {
                continue;
            }
            es[s] = e;
            fs[s] = mask;
            rec(s + 1, es, fs, c, k, geo, sl, hist, polys);
        }
    }
    fn emit(es: &[u64], fs: &[u32], size: usize, geo: &Geo, sl: &Slice, hist: &mut Vec<u64>, polys: &mut Vec<Polymer>) {
        hist[size] += 1;
        if size == 0 {
            return;
        }
        let m = sl.m;
        let mut plaqs = Vec::with_capacity(size);
        let mut slabs = 0;
        for (s, &e) in es.iter().enumerate() {
            if e != 0 {
                slabs += 1;
            }
            let mut y = e;
            while y != 0 {
                let l = y.trailing_zeros() as usize;
                y &= y - 1;
                let (cell, d) = (l / 2, l % 2);
                plaqs.push(3 * geo.site(s, cell % m, cell / m) + d);
            }
            let mut f = fs[s];
            while f != 0 {
                let c = f.trailing_zeros() as usize;
                f &= f - 1;
                plaqs.push(3 * geo.site(s, c % m, c / m) + 2);
            }
        }
        assert_eq!(plaqs.len(), size);
        let w = words(geo.count());
        let mut pbits = vec![0u64; w];
        let mut parity = vec![0u8; geo.count()];
        for &p in &plaqs {
            bset(&mut pbits, p);
            for &l in &geo.plaq_links[p] {
                parity[l] ^= 1;
            }
        }
        assert!(parity.iter().all(|&x| x == 0), "slice enumeration produced a non-closed set");
        // link connectivity
        let mut seen = HashSet::new();
        let mut queue = VecDeque::from([plaqs[0]]);
        seen.insert(plaqs[0]);
        while let Some(p) = queue.pop_front() {
            for &l in &geo.plaq_links[p] {
                for &q in &geo.link_plaqs[l] {
                    if bget(&pbits, q) && seen.insert(q) {
                        queue.push_back(q);
                    }
                }
            }
        }
        if seen.len() != size {
            return;
        }
        let mut lbits = vec![0u64; w];
        for &p in &plaqs {
            for &l in &geo.plaq_links[p] {
                bset(&mut lbits, l);
            }
        }
        let flux = es.iter().any(|&e| e != 0 && !sl.is_boundary(e));
        polys.push(Polymer { size, plaqs, pbits, lbits, flux, slabs });
    }
    for &e0 in &sl.z1_all {
        let c = e0.count_ones() as usize;
        if c > k {
            continue;
        }
        es[0] = e0;
        rec(1, &mut es, &mut fs, c, k, geo, sl, &mut hist, &mut polys);
    }
    let _ = m;
    (hist, polys)
}

/// Independent check: Gray-code enumeration of the two-cycle space of the 3D complex.
fn gray_hist(geo: &Geo, k: usize) -> Vec<u64> {
    let np = geo.count();
    let wl = words(geo.count());
    let wp = words(np);
    let mut pivots: HashMap<usize, (Vec<u64>, Vec<u64>)> = HashMap::new();
    let mut kernel: Vec<Vec<u64>> = Vec::new();
    for p in 0..np {
        let mut v = vec![0u64; wl];
        for &l in &geo.plaq_links[p] {
            bset(&mut v, l);
        }
        let mut comb = vec![0u64; wp];
        bset(&mut comb, p);
        loop {
            let lead = bits(&v).first().copied();
            match lead {
                None => {
                    kernel.push(comb);
                    break;
                }
                Some(b) => {
                    if let Some((pv, pc)) = pivots.get(&b) {
                        for i in 0..wl {
                            v[i] ^= pv[i];
                        }
                        for i in 0..wp {
                            comb[i] ^= pc[i];
                        }
                    } else {
                        pivots.insert(b, (v, comb));
                        break;
                    }
                }
            }
        }
    }
    let dim = kernel.len();
    eprintln!("# gray: plaquettes {np} rank {} cycle dimension {dim}", pivots.len());
    assert!(dim <= 40, "cycle space too large for enumeration");
    let mut hist = vec![0u64; np + 1];
    let mut cur = vec![0u64; wp];
    hist[0] = 1;
    for i in 1u64..(1u64 << dim) {
        let b = &kernel[i.trailing_zeros() as usize];
        for j in 0..wp {
            cur[j] ^= b[j];
        }
        hist[bcount(&cur)] += 1;
    }
    hist.truncate(k + 1);
    hist
}

/// Nontrivial monodromy of a B support in the double cover D -> B.
fn nontrivial_monodromy(support: &[usize], in_support: &HashSet<usize>, gb: &Geo, gd: &Geo) -> bool {
    let t = gb.n;
    let lift = |p: usize, sheet: usize| -> usize {
        let (x0, x1, x2) = gb.coords(p / 3);
        3 * gd.site(x0 + sheet * t, x1, x2) + p % 3
    };
    let proj = |l: usize| -> usize {
        let (y0, y1, y2) = gd.coords(l / 3);
        3 * gb.site(y0 % t, y1, y2) + l % 3
    };
    let mut sheet: HashMap<usize, usize> = HashMap::new();
    let mut queue = VecDeque::new();
    sheet.insert(support[0], 0);
    queue.push_back(support[0]);
    while let Some(p) = queue.pop_front() {
        let sp = sheet[&p];
        for &lt in &gd.plaq_links[lift(p, sp)] {
            let l = proj(lt);
            for &q in &gb.link_plaqs[l] {
                if !in_support.contains(&q) {
                    continue;
                }
                let sq = if gd.plaq_links[lift(q, 0)].contains(&lt) {
                    0
                } else {
                    assert!(gd.plaq_links[lift(q, 1)].contains(&lt));
                    1
                };
                match sheet.get(&q) {
                    None => {
                        sheet.insert(q, sq);
                        queue.push_back(q);
                    }
                    Some(&x) if x != sq => return true,
                    _ => {}
                }
            }
        }
    }
    assert_eq!(sheet.len(), support.len(), "cluster support must be connected");
    false
}

/// A D link support that meets its own deck translate.
fn deck_meets(lbits: &[u64], gd: &Geo, t: usize) -> bool {
    bits(lbits).into_iter().any(|l| {
        let (y0, y1, y2) = gd.coords(l / 3);
        bget(lbits, 3 * gd.site(y0 + t, y1, y2) + l % 3)
    })
}

#[derive(Default, Clone)]
struct Sums {
    all: Vec<i128>,
    lift: Vec<i128>,
    lift_cut: Vec<i128>,
    rest: Vec<i128>,
    rest_singles: Vec<i128>,
}

/// Cluster sums in units of 1/2 (single polymer: +2, ordered incompatible pair: -1).
fn cluster_sums(polys: &[Polymer], geo: &Geo, k: usize, classify: &dyn Fn(&[usize], &[u64]) -> bool, cut: &[usize]) -> Sums {
    let mut s = Sums { all: vec![0; k + 1], lift: vec![0; k + 1], lift_cut: vec![0; k + 1], rest: vec![0; k + 1], rest_singles: vec![0; k + 1] };
    let minsize = polys.iter().map(|p| p.size).min().unwrap();
    assert!(3 * minsize > k, "triples of polymers would contribute at order {k}");
    let mut by_link: Vec<Vec<usize>> = vec![Vec::new(); geo.count()];
    for (i, p) in polys.iter().enumerate() {
        for l in bits(&p.lbits) {
            by_link[l].push(i);
        }
    }
    let mut add = |plaqs: Vec<usize>, lb: Vec<u64>, order: usize, w: i128, single: bool| {
        let rest = classify(&plaqs, &lb);
        s.all[order] += w;
        if rest {
            s.rest[order] += w;
            if single {
                s.rest_singles[order] += w;
            }
        } else {
            s.lift[order] += w;
            if bits(&lb).into_iter().any(|l| geo.link_touches(l, cut)) {
                s.lift_cut[order] += w;
            }
        }
    };
    for p in polys {
        add(p.plaqs.clone(), p.lbits.clone(), p.size, 2, true);
    }
    for p in polys {
        if p.size + minsize > k {
            continue;
        }
        let mut partners = HashSet::new();
        for l in bits(&p.lbits) {
            for &j in &by_link[l] {
                if p.size + polys[j].size <= k {
                    partners.insert(j);
                }
            }
        }
        for j in partners {
            let q = &polys[j];
            assert!(bmeet(&p.lbits, &q.lbits));
            let mut pb = p.pbits.clone();
            let mut lb = p.lbits.clone();
            for w in 0..pb.len() {
                pb[w] |= q.pbits[w];
                lb[w] |= q.lbits[w];
            }
            add(bits(&pb), lb, p.size + q.size, -1, false);
        }
    }
    s
}

/// Dense floating transfer on all even flux states (m = 3): kappa at coupling u.
fn full_kappa(sl: &Slice, t: usize, u: f64) -> f64 {
    let st = &sl.z1_all;
    let d = st.len();
    let mut tm = vec![0f64; d * d];
    for i in 0..d {
        for j in 0..d {
            if let Some(list) = sl.bd_map.get(&(st[i] ^ st[j])) {
                let w: f64 = list.iter().map(|&(_, size)| u.powi(size as i32)).sum();
                tm[i * d + j] = w * u.powi(st[j].count_ones() as i32);
            }
        }
    }
    let mul = |a: &Vec<f64>, b: &Vec<f64>| -> Vec<f64> {
        let mut c = vec![0f64; d * d];
        for i in 0..d {
            for l in 0..d {
                let x = a[i * d + l];
                if x == 0.0 {
                    continue;
                }
                for j in 0..d {
                    c[i * d + j] += x * b[l * d + j];
                }
            }
        }
        c
    };
    let mut p = tm.clone();
    for _ in 1..t {
        p = mul(&p, &tm);
    }
    let zb: f64 = (0..d).map(|i| p[i * d + i]).sum();
    let p2 = mul(&p, &p);
    let zd: f64 = (0..d).map(|i| p2[i * d + i]).sum();
    2.0 * (zb - 1.0).ln_1p() - (zd - 1.0).ln_1p()
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 4 {
        eprintln!("usage: cover_z2 <m> <t> <K> [gray] [full=u1,u2,...]");
        std::process::exit(2);
    }
    let m: usize = args[1].parse().unwrap();
    let t: usize = args[2].parse().unwrap();
    let k: usize = args[3].parse().unwrap();
    let gray = args.iter().any(|a| a == "gray");
    let full: Vec<f64> = args.iter().filter_map(|a| a.strip_prefix("full=")).flat_map(|s| s.split(',').map(|x| x.parse::<f64>().unwrap()).collect::<Vec<_>>()).collect();
    let sl = Slice::new(m);
    let gb = Geo::new(t, m);
    let gd = Geo::new(2 * t, m);
    println!("# YM-R67 cover_z2: Z2 gauge theory, B = {t}x{m}x{m}, D = {}x{m}x{m}, series in u = tanh(beta) through order {k}", 2 * t);
    println!("# flux states {} (dim Z_1 = {}), spatial plaquette subsets {}", sl.z1_all.len(), sl.z1_all.len().trailing_zeros(), sl.fsets.len());

    let za = transfer_series(&sl, t, k);
    let zd = transfer_series(&sl, 2 * t, k);
    let (hb, pb) = surfaces(&gb, &sl, k);
    let (hd, pd) = surfaces(&gd, &sl, k);
    for d in 0..=k {
        assert_eq!(za[d], hb[d] as i128, "B: transfer trace and slice enumeration differ at order {d}");
        assert_eq!(zd[d], hd[d] as i128, "D: transfer trace and slice enumeration differ at order {d}");
    }
    println!("CHECK transfer trace = slice enumeration of closed sets, B and D, orders 0..{k}: pass");
    if gray {
        let g = gray_hist(&gb, k);
        for d in 0..=k {
            assert_eq!(g[d], hb[d], "B: Gray-code cycle enumeration differs at order {d}");
        }
        println!("CHECK Gray-code enumeration of the 2-cycle space of B = slice enumeration, orders 0..{k}: pass");
    }
    let cb = log_numerators(&za);
    let cd = log_numerators(&zd);

    let mono = |plaqs: &[usize], _lb: &[u64]| -> bool {
        let set: HashSet<usize> = plaqs.iter().copied().collect();
        nontrivial_monodromy(plaqs, &set, &gb, &gd)
    };
    let deck = |_plaqs: &[usize], lb: &[u64]| -> bool { deck_meets(lb, &gd, t) };
    let sb = cluster_sums(&pb, &gb, k, &mono, &[0]);
    let sd = cluster_sums(&pd, &gd, k, &deck, &[0, t]);
    println!("# polymers with at most {k} plaquettes: B {} (minimal size {}), D {} (minimal size {})", pb.len(), pb.iter().map(|p| p.size).min().unwrap(), pd.len(), pd.iter().map(|p| p.size).min().unwrap());

    let mut ok_complete = true;
    let mut ok_lift = true;
    let mut ok_kappa = true;
    println!("# columns: order | Z_B coeff | Z_D coeff | n*[u^n]log Z_B | n*[u^n]log Z_D | n*kappa_n (transfer) | 2*R_B,n | 2*R_D,n | 2*lift_B,n | 2*lift_D,n | 2*cut_B,n | 2*cut_D,n | 2*R_B,n singles | 2*R_D,n singles");
    println!("# (cluster columns in units of 1/2; lift = trivial-monodromy B clusters / deck-free D clusters; cut = those lifting clusters that meet the cut)");
    for d in 1..=k {
        let kap_t = 2 * cb[d] - cd[d];
        let di = d as i128;
        if di * sb.all[d] != 2 * cb[d] || di * sd.all[d] != 2 * cd[d] {
            ok_complete = false;
        }
        if sd.lift[d] != 2 * sb.lift[d] || sd.lift_cut[d] != 2 * sb.lift_cut[d] {
            ok_lift = false;
        }
        if di * (2 * sb.rest[d] - sd.rest[d]) != 2 * kap_t {
            ok_kappa = false;
        }
        println!(
            "{d}\t{}\t{}\t{}\t{}\t{kap_t}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            za[d], zd[d], cb[d], cd[d], sb.rest[d], sd.rest[d], sb.lift[d], sd.lift[d], sb.lift_cut[d], sd.lift_cut[d], sb.rest_singles[d], sd.rest_singles[d]
        );
    }
    println!("CHECK cluster sum over all clusters = log transfer trace, B and D: {}", if ok_complete { "pass" } else { "FAIL" });
    println!("CHECK lifting bijection (deck-free D clusters = 2 x trivial-monodromy B clusters, also on the cut): {}", if ok_lift { "pass" } else { "FAIL" });
    println!("CHECK kappa(transfer) = 2 R_B - R_D (non-lifting clusters): {}", if ok_kappa { "pass" } else { "FAIL" });

    // Leading nonzero winding contribution and its polymers.
    let lead = (1..=k).find(|&d| 2 * cb[d] - cd[d] != 0);
    match lead {
        Some(d) => {
            let num = 2 * cb[d] - cd[d];
            println!("LEADING kappa = ({num}/{d}) u^{d} + O(u^{})", d + 1);
            let wind: Vec<&Polymer> = pb.iter().filter(|p| p.size == d && mono(&p.plaqs, &p.lbits)).collect();
            let flux = wind.iter().filter(|p| p.flux).count();
            println!("LEADING B winding polymers of size {d}: {} ({} in a nonzero flux sector, {} flux-free); slabs occupied: {:?}", wind.len(), flux, wind.len() - flux, wind.iter().map(|p| p.slabs).collect::<HashSet<_>>());
            let dres = pd.iter().filter(|p| p.size == d && deck_meets(&p.lbits, &gd, t)).count();
            println!("LEADING D deck-meeting polymers of size {d}: {dres}; single-polymer part of 2R_B at this order: {}", sb.rest_singles[d]);
        }
        None => println!("LEADING kappa vanishes through order {k}"),
    }
    let first_b = (1..=k).find(|&d| cb[d] != 0);
    if let Some(d) = first_b {
        println!("NOTE first nonzero order of log Z_B: {d} (coefficient {}/{d}); kappa vanishes below order {}", cb[d], lead.unwrap_or(k + 1));
    }
    if !full.is_empty() {
        assert_eq!(m, 3, "dense transfer only for m = 3");
        for u in full {
            let exact = full_kappa(&sl, t, u);
            let series: f64 = (1..=k).map(|d| (2 * cb[d] - cd[d]) as f64 / d as f64 * u.powi(d as i32)).sum();
            println!("FULL u={u}\tkappa(dense transfer)={exact:.12e}\tseries through order {k}={series:.12e}\tdifference={:.3e}\tu^{}={:.3e}", exact - series, k + 1, u.powi(k as i32 + 1));
        }
    }
    if !(ok_complete && ok_lift && ok_kappa) {
        std::process::exit(1);
    }
}
