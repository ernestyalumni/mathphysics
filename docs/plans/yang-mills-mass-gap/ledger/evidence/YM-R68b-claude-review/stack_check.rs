// Independent exact integration of the decoupled four-dimensional Z2 stack of YM-R68b.
//
// Method (different from the author's row transfer and perimeter algebra): every Haar
// integral of Z2 link variables is a character integral, E[prod_{l in C} U_l] = [C = 0].
// Expanding prod_p (1 + a U_p) prod_e (1 + eta V_e X_e) over subsets (S of fine faces,
// T of coarse edges) leaves exactly the pairs with dS + iota(T) = 0 over the fine links,
// where iota(T) is the union of the straight fine paths. The surviving pairs form a GF(2)
// kernel. It is computed from the raw four-dimensional incidence, split into connected
// components by union-find, and each component kernel is enumerated completely.
// No plane decomposition is put in by hand: it is read off the components.
//
// Build and run (standard library only):
//   rustc --edition=2021 -C opt-level=2 stack_check.rs -o <private>/stack_check && <private>/stack_check

use std::collections::BTreeMap;

const B: usize = 3; // block factor

struct Geometry {
    fine: [usize; 4],
    coarse: [usize; 4],
}

impl Geometry {
    fn new(fine: [usize; 4]) -> Self {
        let mut coarse = [0; 4];
        for i in 0..4 {
            assert_eq!(fine[i] % B, 0);
            coarse[i] = fine[i] / B;
        }
        Geometry { fine, coarse }
    }
    fn site(&self, x: [usize; 4]) -> usize {
        let s = self.fine;
        (x[0] % s[0]) + s[0] * ((x[1] % s[1]) + s[1] * ((x[2] % s[2]) + s[2] * (x[3] % s[3])))
    }
    fn link(&self, x: [usize; 4], dir: usize) -> usize {
        4 * self.site(x) + dir
    }
    fn sites(&self) -> Vec<[usize; 4]> {
        let s = self.fine;
        let mut out = Vec::new();
        for x3 in 0..s[3] {
            for x2 in 0..s[2] {
                for x1 in 0..s[1] {
                    for x0 in 0..s[0] {
                        out.push([x0, x1, x2, x3]);
                    }
                }
            }
        }
        out
    }
    fn coarse_sites(&self) -> Vec<[usize; 4]> {
        let c = self.coarse;
        let mut out = Vec::new();
        for x3 in 0..c[3] {
            for x2 in 0..c[2] {
                for x1 in 0..c[1] {
                    for x0 in 0..c[0] {
                        out.push([x0, x1, x2, x3]);
                    }
                }
            }
        }
        out
    }
}

fn plus(mut x: [usize; 4], dir: usize, by: usize) -> [usize; 4] {
    x[dir] += by;
    x
}

#[derive(Clone, Debug)]
enum Var {
    Face([usize; 4]),
    Coarse([usize; 4], usize),
}

fn find(parent: &mut Vec<usize>, i: usize) -> usize {
    let mut r = i;
    while parent[r] != r {
        r = parent[r];
    }
    let mut j = i;
    while parent[j] != r {
        let n = parent[j];
        parent[j] = r;
        j = n;
    }
    r
}

/// One connected component of the face / coarse-edge incidence and its complete GF(2) kernel.
struct ComponentResult {
    faces: usize,
    coarse: Vec<usize>, // global variable indices of coarse edges in this component
    kernel_dim: usize,
    // every kernel element as (number of fine faces in S, coarse edges in T)
    elements: Vec<(usize, Vec<usize>)>,
}

fn analyze(g: &Geometry, with_coarse: bool) -> (Vec<Var>, Vec<ComponentResult>) {
    let mut vars: Vec<Var> = Vec::new();
    for x in g.sites() {
        vars.push(Var::Face(x)); // the (0,1) plaquette at x
    }
    if with_coarse {
        for xc in g.coarse_sites() {
            for d in 0..4 {
                vars.push(Var::Coarse(xc, d));
            }
        }
    }
    let links_of = |v: &Var| -> Vec<usize> {
        match *v {
            Var::Face(x) => vec![
                g.link(x, 0),
                g.link(plus(x, 0, 1), 1),
                g.link(plus(x, 1, 1), 0),
                g.link(x, 1),
            ],
            Var::Coarse(xc, d) => {
                let base = [B * xc[0], B * xc[1], B * xc[2], B * xc[3]];
                (0..B).map(|k| g.link(plus(base, d, k), d)).collect()
            }
        }
    };
    let var_links: Vec<Vec<usize>> = vars.iter().map(|v| {
        let mut l = links_of(v);
        l.sort();
        let n = l.len();
        l.dedup();
        assert_eq!(l.len(), n, "a variable touches a link twice");
        l
    }).collect();
    let nlinks = 4 * g.sites().len();
    let mut parent: Vec<usize> = (0..vars.len()).collect();
    let mut owner: Vec<Option<usize>> = vec![None; nlinks];
    for (vi, ls) in var_links.iter().enumerate() {
        for &l in ls {
            match owner[l] {
                None => owner[l] = Some(vi),
                Some(o) => {
                    let (a, b) = (find(&mut parent, o), find(&mut parent, vi));
                    if a != b {
                        parent[a] = b;
                    }
                }
            }
        }
    }
    let mut groups: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for vi in 0..vars.len() {
        let r = find(&mut parent, vi);
        groups.entry(r).or_default().push(vi);
    }
    let mut results = Vec::new();
    for (_, members) in groups {
        // local link indexing
        let mut local: BTreeMap<usize, usize> = BTreeMap::new();
        for &vi in &members {
            for &l in &var_links[vi] {
                let n = local.len();
                local.entry(l).or_insert(n);
            }
        }
        let nl = local.len();
        let nv = members.len();
        let wl = (nl + 63) / 64;
        let wv = (nv + 63) / 64;
        // column elimination with tags
        let mut basis: Vec<(Vec<u64>, Vec<u64>, usize)> = Vec::new(); // (vector, tag, pivot)
        let mut kernel: Vec<Vec<u64>> = Vec::new();
        for (j, &vi) in members.iter().enumerate() {
            let mut v = vec![0u64; wl];
            for &l in &var_links[vi] {
                let k = local[&l];
                v[k / 64] ^= 1 << (k % 64);
            }
            let mut t = vec![0u64; wv];
            t[j / 64] ^= 1 << (j % 64);
            for (bv, bt, p) in &basis {
                if v[p / 64] >> (p % 64) & 1 == 1 {
                    for w in 0..wl {
                        v[w] ^= bv[w];
                    }
                    for w in 0..wv {
                        t[w] ^= bt[w];
                    }
                }
            }
            match (0..nl).find(|&k| v[k / 64] >> (k % 64) & 1 == 1) {
                Some(p) => {
                    // keep basis fully reduced at the new pivot
                    for (bv, bt, _) in basis.iter_mut() {
                        if bv[p / 64] >> (p % 64) & 1 == 1 {
                            for w in 0..wl {
                                bv[w] ^= v[w];
                            }
                            for w in 0..wv {
                                bt[w] ^= t[w];
                            }
                        }
                    }
                    basis.push((v, t, p));
                }
                None => kernel.push(t),
            }
        }
        let k = kernel.len();
        assert!(k <= 20, "kernel too large to enumerate: {k}");
        // each kernel basis vector, re-expanded from the raw incidence, has zero fine boundary
        for t in &kernel {
            let mut parity: BTreeMap<usize, bool> = BTreeMap::new();
            for (j, &vi) in members.iter().enumerate() {
                if t[j / 64] >> (j % 64) & 1 == 1 {
                    for &l in &var_links[vi] {
                        *parity.entry(l).or_insert(false) ^= true;
                    }
                }
            }
            assert!(parity.values().all(|&odd| !odd), "kernel vector with nonzero boundary");
        }
        let mut elements = Vec::with_capacity(1 << k);
        let mut cur = vec![0u64; wv];
        for code in 0u64..(1u64 << k) {
            if code > 0 {
                // Gray code step
                let bit = code.trailing_zeros() as usize;
                for w in 0..wv {
                    cur[w] ^= kernel[bit][w];
                }
            }
            let mut faces = 0;
            let mut coarse = Vec::new();
            for (j, &vi) in members.iter().enumerate() {
                if cur[j / 64] >> (j % 64) & 1 == 1 {
                    match vars[vi] {
                        Var::Face(_) => faces += 1,
                        Var::Coarse(..) => coarse.push(vi),
                    }
                }
            }
            elements.push((faces, coarse));
        }
        let nf = members.iter().filter(|&&vi| matches!(vars[vi], Var::Face(_))).count();
        let coarse: Vec<usize> = members.iter().copied().filter(|&vi| matches!(vars[vi], Var::Coarse(..))).collect();
        results.push(ComponentResult { faces: nf, coarse, kernel_dim: k, elements });
    }
    (vars, results)
}

// Exact dyadic rationals: value = num / 2^SCALE.
const SCALE: u32 = 100;
fn dyadic(exp: u32) -> i128 {
    assert!(exp <= SCALE);
    1i128 << (SCALE - exp)
}

fn gcd(mut a: u128, mut b: u128) -> u128 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}
fn reduce(n: u128, d: u128) -> (u128, u128) {
    let g = gcd(n, d);
    (n / g, d / g)
}

/// Formula (4) of the note evaluated directly on a coarse c0 x c1 periodic plane:
/// F(V) = sum over subsets S of coarse plaquettes of q^|S| eta^|dS| V_dS, q = eta = 1/2.
fn formula4(c0: usize, c1: usize, vsign: &dyn Fn(usize, usize, usize) -> i128) -> i128 {
    let np = c0 * c1;
    assert!(np <= 20);
    let mut total = 0i128;
    for s in 0u32..(1u32 << np) {
        // boundary edges: (x,y,dir) toggled
        let mut edge = vec![false; 2 * np];
        let eidx = |x: usize, y: usize, d: usize| 2 * ((y % c1) * c0 + (x % c0)) + d;
        for p in 0..np {
            if s >> p & 1 == 1 {
                let (x, y) = (p % c0, p / c0);
                for e in [eidx(x, y, 0), eidx(x + 1, y, 1), eidx(x, y + 1, 0), eidx(x, y, 1)] {
                    edge[e] ^= true;
                }
            }
        }
        let mut sign = 1i128;
        let mut nb = 0u32;
        for y in 0..c1 {
            for x in 0..c0 {
                for d in 0..2 {
                    if edge[eidx(x, y, d)] {
                        nb += 1;
                        sign *= vsign(x, y, d);
                    }
                }
            }
        }
        total += sign * dyadic(s.count_ones() + nb);
    }
    total
}

fn run(fine: [usize; 4]) -> (BTreeMap<(usize, usize), usize>, Vec<(usize, i128)>) {
    let g = Geometry::new(fine);
    println!("box fine {:?} coarse {:?}", g.fine, g.coarse);
    // 1. faces only: fine partition function
    let (_, comps0) = analyze(&g, false);
    let mut zfine: BTreeMap<(usize, usize), usize> = BTreeMap::new(); // (faces, kernel dim) -> count
    for c in &comps0 {
        *zfine.entry((c.faces, c.kernel_dim)).or_default() += 1;
        if c.kernel_dim == 1 {
            let sizes: Vec<usize> = c.elements.iter().map(|e| e.0).collect();
            assert_eq!(sizes, vec![0, c.faces]);
        }
    }
    println!("  fine faces-only components (faces, kernel dim) -> count: {:?}", zfine);
    // 2. faces plus coarse edges with noise
    let (vars, comps) = analyze(&g, true);
    let mut kinds: BTreeMap<(usize, usize), usize> = BTreeMap::new(); // (faces, coarse edges) -> count
    let mut masses: Vec<(usize, i128)> = Vec::new(); // (faces, Zhat numerator) per component with faces
    for c in &comps {
        *kinds.entry((c.faces, c.coarse.len())).or_default() += 1;
        if c.faces == 0 {
            assert_eq!(c.kernel_dim, 0);
            continue;
        }
        // mass: integrate V, i.e. keep T empty
        let mut z = 0i128;
        for (f, t) in &c.elements {
            assert_eq!(f % 9, 0, "face count not a multiple of b^2");
            if t.is_empty() {
                z += dyadic((f / 9) as u32);
            }
        }
        masses.push((c.faces, z));
    }
    println!("  components (faces, coarse edges) -> count: {:?}", kinds);
    // 3. check formula (4) on one retained plane at three outputs
    let retained: Vec<&ComponentResult> = comps.iter().filter(|c| c.faces > 0 && !c.coarse.is_empty()).collect();
    let c = retained[0];
    // coarse coordinates of its edges: all share transverse coarse coordinates
    let coords: Vec<([usize; 4], usize)> = c.coarse.iter().map(|&vi| match vars[vi] {
        Var::Coarse(x, d) => (x, d),
        _ => unreachable!(),
    }).collect();
    let (t2, t3) = (coords[0].0[2], coords[0].0[3]);
    assert!(coords.iter().all(|(x, d)| x[2] == t2 && x[3] == t3 && *d < 2));
    let (c0, c1) = (g.coarse[0], g.coarse[1]);
    assert_eq!(coords.len(), 2 * c0 * c1);
    let patterns: [&dyn Fn(usize, usize, usize) -> i128; 3] = [
        &|_, _, _| 1,
        &|x, y, d| if (x, y, d) == (0, 0, 0) { -1 } else { 1 },
        &|x, y, d| if (3 * x + 5 * y + 7 * d) % 4 == 1 { -1 } else { 1 },
    ];
    for (pi, pat) in patterns.iter().enumerate() {
        let mut fv = 0i128;
        for (f, t) in &c.elements {
            let mut sign = 1i128;
            for &vi in t {
                if let Var::Coarse(x, d) = vars[vi] {
                    sign *= pat(x[0], x[1], d);
                }
            }
            fv += sign * dyadic((f / 9) as u32 + t.len() as u32);
        }
        let direct = formula4(c0, c1, *pat);
        assert_eq!(fv, direct, "kernel enumeration disagrees with formula (4)");
        let (n, d) = reduce(fv as u128, 1u128 << SCALE);
        println!("  retained plane F(V) at pattern {pi}: kernel sum = formula (4) = {n}/{d}");
    }
    (kinds, masses)
}

fn main() {
    let (kb, mb) = run([6, 12, 12, 12]);
    let (kd, md) = run([12, 12, 12, 12]);
    // Each plane mass, exact.
    let zb: Vec<i128> = mb.iter().map(|m| m.1).collect();
    let zd: Vec<i128> = md.iter().map(|m| m.1).collect();
    assert!(zb.iter().all(|&z| z == zb[0]) && zd.iter().all(|&z| z == zd[0]));
    let (nb, db) = reduce(zb[0] as u128, 1u128 << SCALE);
    let (nd, dd) = reduce(zd[0] as u128, 1u128 << SCALE);
    println!("plane masses: B {nb}/{db}, D {nd}/{dd}; planes B {}, D {}", zb.len(), zd.len());
    assert_eq!((nb, db, nd, dd), (257, 256, 65537, 65536));
    // single-plane purity Z_D,plane / Z_B,plane^2
    let (pn, pd) = reduce(nd * db * db, dd * nb * nb);
    println!("single-plane purity {pn}/{pd}");
    assert_eq!((pn, pd), (65537, 66049));
    // classify: discarded = components without coarse edges but with faces
    let disc_b: usize = kb.iter().filter(|((f, c), _)| *f > 0 && *c == 0).map(|(_, n)| n).sum();
    let ret_b: usize = kb.iter().filter(|((f, c), _)| *f > 0 && *c > 0).map(|(_, n)| n).sum();
    let disc_d: usize = kd.iter().filter(|((f, c), _)| *f > 0 && *c == 0).map(|(_, n)| n).sum();
    let ret_d: usize = kd.iter().filter(|((f, c), _)| *f > 0 && *c > 0).map(|(_, n)| n).sum();
    println!("discarded planes B {disc_b}, D {disc_d}; retained planes B {ret_b}, D {ret_d}");
    assert_eq!((disc_b, disc_d, ret_b, ret_d), (128, 128, 16, 16));
    // kappa = 2 log Z_B - log Z_D = (disc + ret) * (-log purity); share of the scalar:
    let total = disc_b + ret_b;
    println!("scalar share of kappa = {disc_b}/{total}");
    assert_eq!(9 * disc_b, 8 * total);
    let (ln, ld) = reduce(total as u128 * (pd - pn), pd);
    println!("kappa >= {total}(1 - {pn}/{pd}) = {ln}/{ld}");
    let kappa = total as f64 * ((pd as f64) / (pn as f64)).ln();
    println!("kappa = {total} ln({pd}/{pn}) = {kappa:.12}");
    tag_cover_density();
}

/// Active random site tags break K~(lift U, lift V) = K(U,V)^2 on a winding cycle:
/// density E_t prod_e (1 + eta V_e t_x t_y) with fair sign tags, eta = 1/2, all V_e = +1,
/// summed by brute force on a 3-cycle and on its connected double cover, the 6-cycle.
fn tag_cover_density() {
    let density = |n: usize| -> (i128, i128) {
        // numerator over 2^n (tags) * 2^n (eta factors)
        let mut num = 0i128;
        for tags in 0u32..(1u32 << n) {
            let mut w = 1i128;
            for x in 0..n {
                let tx = if tags >> x & 1 == 1 { -1 } else { 1 };
                let ty = if tags >> ((x + 1) % n) & 1 == 1 { -1 } else { 1 };
                w *= 2 + tx * ty; // 2 (1 + t_x t_y / 2)
            }
            num += w;
        }
        (num, 1i128 << (2 * n))
    };
    let (nb, db) = density(3);
    let (nd, dd) = density(6);
    let (bn, bd) = reduce(nb as u128, db as u128);
    let (dn, ddn) = reduce(nd as u128, dd as u128);
    let (sn, sd) = reduce((nb * nb) as u128, (db * db) as u128);
    println!("tag model: base 3-cycle density {bn}/{bd}, its square {sn}/{sd}, lifted 6-cycle density {dn}/{ddn}");
    assert_eq!((bn, bd, sn, sd, dn, ddn), (9, 8, 81, 64, 65, 64));
}
