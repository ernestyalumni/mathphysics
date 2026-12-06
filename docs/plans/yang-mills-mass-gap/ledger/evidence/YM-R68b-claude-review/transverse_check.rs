// Independent check of the degree-four transverse coefficient of YM-R68b (commit 27aa962).
//
// Model: Z2 links on a periodic 4D box, factor (1 + a U_p) on (0,1) faces and (1 + t_o U_p)
// on the five other orientations o. Z(t)/Z(0) = sum over sets S of inactive faces with even
// multiplicity on every transverse (axis 2,3) link of t^S <U_{C(S)}>_active, where C(S) is the
// active-link boundary and <.> is the product of decoupled (0,1)-plane expectations.
//
// Differences from the author's checker: (i) a full link -> face incidence index is built for
// the whole box, (ii) all sets of at most four inactive faces that are connected through shared
// transverse links and contain a root face are enumerated breadth-first (no "first unpaid link"
// rule), (iii) supports are counted by translation canonical forms and stabilizers rather than
// by rooted counts divided by the support size, (iv) each active plane equation dS = C is solved
// by GF(2) Gaussian elimination, with the kernel dimension checked to be one.
// A transverse-even set of at most four faces is a disjoint union of connected transverse-even
// sets (components share no transverse link); the program checks that the smallest connected
// one has at least three faces, so every such set is connected.
//
// Build and run (standard library only):
//   rustc --edition=2021 -C opt-level=2 transverse_check.rs -o <private>/transverse_check

use std::collections::{BTreeMap, BTreeSet, HashSet};

const ORIENT: [(usize, usize); 5] = [(0, 2), (0, 3), (1, 2), (1, 3), (2, 3)];

struct BoxGeom {
    s: [usize; 4],
    vol: usize,
}

impl BoxGeom {
    fn new(s: [usize; 4]) -> Self {
        BoxGeom { s, vol: s.iter().product() }
    }
    fn coords(&self, i: usize) -> [usize; 4] {
        let s = self.s;
        [i % s[0], (i / s[0]) % s[1], (i / (s[0] * s[1])) % s[2], i / (s[0] * s[1] * s[2])]
    }
    fn index(&self, x: [usize; 4]) -> usize {
        let s = self.s;
        (x[0] % s[0]) + s[0] * ((x[1] % s[1]) + s[1] * ((x[2] % s[2]) + s[2] * (x[3] % s[3])))
    }
    fn shift(&self, x: [usize; 4], d: usize) -> [usize; 4] {
        let mut y = x;
        y[d] = (y[d] + 1) % self.s[d];
        y
    }
    /// links of face (site i, orientation o) as 4*site+axis, following square i j
    fn face_links(&self, f: usize) -> [usize; 4] {
        let (o, i) = (f / self.vol, f % self.vol);
        let (p, q) = ORIENT[o];
        let x = self.coords(i);
        [
            4 * i + p,
            4 * self.index(self.shift(x, p)) + q,
            4 * self.index(self.shift(x, q)) + p,
            4 * i + q,
        ]
    }
    fn boundary(&self, faces: &[usize]) -> BTreeSet<usize> {
        let mut b = BTreeSet::new();
        for &f in faces {
            for l in self.face_links(f) {
                if !b.remove(&l) {
                    b.insert(l);
                }
            }
        }
        b
    }
}

/// Solve dS = C on the (0,1) plane at transverse coordinates (z,w) by Gaussian elimination.
/// Returns the size of the smaller solution, or None if C is not a boundary.
fn plane_fill(g: &BoxGeom, z: usize, w: usize, c: &BTreeSet<usize>) -> Option<usize> {
    let (l0, l1) = (g.s[0], g.s[1]);
    let area = l0 * l1;
    let words = (area + 64) / 64; // one extra bit for the right-hand side
    let rhs_bit = area;
    // equations: one per active link of this plane
    let mut rows: BTreeMap<usize, Vec<u64>> = BTreeMap::new();
    for y in 0..l1 {
        for x in 0..l0 {
            let fidx = y * l0 + x;
            let site = g.index([x, y, z, w]);
            let ls = [
                4 * site,
                4 * g.index([(x + 1) % l0, y, z, w]) + 1,
                4 * g.index([x, (y + 1) % l1, z, w]),
                4 * site + 1,
            ];
            for l in ls {
                let r = rows.entry(l).or_insert_with(|| vec![0u64; words]);
                r[fidx / 64] ^= 1 << (fidx % 64);
            }
        }
    }
    for &l in c {
        let site = l / 4;
        let x = g.coords(site);
        if x[2] == z && x[3] == w && l % 4 < 2 {
            let r = rows.get_mut(&l).expect("active boundary link not in plane");
            r[rhs_bit / 64] ^= 1 << (rhs_bit % 64);
        }
    }
    let mut eqs: Vec<Vec<u64>> = rows.into_values().collect();
    let bit = |v: &Vec<u64>, k: usize| v[k / 64] >> (k % 64) & 1 == 1;
    let mut pivots = Vec::new();
    let mut r = 0;
    for col in 0..area {
        if let Some(p) = (r..eqs.len()).find(|&i| bit(&eqs[i], col)) {
            eqs.swap(r, p);
            for i in 0..eqs.len() {
                if i != r && bit(&eqs[i], col) {
                    let pr = eqs[r].clone();
                    for k in 0..words {
                        eqs[i][k] ^= pr[k];
                    }
                }
            }
            pivots.push(col);
            r += 1;
        }
    }
    assert_eq!(r, area - 1, "plane kernel dimension is not one");
    if eqs[r..].iter().any(|e| bit(e, rhs_bit)) {
        return None;
    }
    // particular solution with the free variable set to zero
    let mut sol = vec![false; area];
    for (i, &col) in pivots.iter().enumerate() {
        sol[col] = bit(&eqs[i], rhs_bit);
    }
    let ones = sol.iter().filter(|&&b| b).count();
    Some(ones.min(area - ones))
}

type Key = ([usize; 5], Option<Vec<usize>>);

fn analyze(s: [usize; 4]) -> BTreeMap<Key, usize> {
    let g = BoxGeom::new(s);
    let nfaces = 5 * g.vol;
    let mut link_faces: Vec<Vec<usize>> = vec![Vec::new(); 4 * g.vol];
    for f in 0..nfaces {
        for l in g.face_links(f) {
            if !link_faces[l].contains(&f) {
                link_faces[l].push(f);
            }
        }
    }
    let neighbors = |f: usize| -> Vec<usize> {
        let mut out = Vec::new();
        for l in g.face_links(f) {
            if l % 4 >= 2 {
                for &h in &link_faces[l] {
                    if h != f && !out.contains(&h) {
                        out.push(h);
                    }
                }
            }
        }
        out
    };
    let mut canon: BTreeSet<Vec<(usize, [usize; 4])>> = BTreeSet::new();
    let mut least = usize::MAX;
    for o in 0..5 {
        let root = o * g.vol; // orientation o at the origin
        let mut level: HashSet<Vec<usize>> = HashSet::from([vec![root]]);
        for size in 1..=4 {
            let mut next = HashSet::new();
            for set in &level {
                let b = g.boundary(set);
                if b.iter().all(|l| l % 4 < 2) {
                    least = least.min(size);
                    // canonical form under translations
                    let form = set.iter().map(|&f| {
                        let x = g.coords(f % g.vol);
                        (f / g.vol, x)
                    }).collect::<Vec<_>>();
                    let best = form.iter().map(|&(_, x0)| {
                        let mut t: Vec<(usize, [usize; 4])> = form.iter().map(|&(oo, x)| {
                            let mut y = [0; 4];
                            for d in 0..4 {
                                y[d] = (x[d] + g.s[d] - x0[d]) % g.s[d];
                            }
                            (oo, y)
                        }).collect();
                        t.sort();
                        t
                    }).min().unwrap();
                    canon.insert(best);
                }
                if size < 4 {
                    for &f in set {
                        for h in neighbors(f) {
                            if !set.contains(&h) {
                                let mut t = set.clone();
                                t.push(h);
                                t.sort();
                                next.insert(t);
                            }
                        }
                    }
                }
            }
            level = next;
        }
    }
    assert!(least >= 3, "a transverse-even set of size {least} exists; unions not excluded");
    let mut out: BTreeMap<Key, usize> = BTreeMap::new();
    for form in canon {
        let faces: Vec<usize> = form.iter().map(|&(o, x)| o * g.vol + g.index(x)).collect();
        // stabilizer size
        let set: BTreeSet<(usize, [usize; 4])> = form.iter().copied().collect();
        let mut stab = 0;
        for tau in 0..g.vol {
            let t = g.coords(tau);
            if form.iter().all(|&(o, x)| {
                let mut y = x;
                for d in 0..4 {
                    y[d] = (x[d] + t[d]) % g.s[d];
                }
                set.contains(&(o, y))
            }) {
                stab += 1;
            }
        }
        assert_eq!(g.vol % stab, 0);
        let number = g.vol / stab;
        let mut degree = [0usize; 5];
        for &(o, _) in &form {
            degree[o] += 1;
        }
        let b = g.boundary(&faces);
        let planes: BTreeSet<(usize, usize)> = b.iter().map(|&l| {
            let x = g.coords(l / 4);
            (x[2], x[3])
        }).collect();
        let mut fills = Some(Vec::new());
        for (z, w) in planes {
            match plane_fill(&g, z, w, &b) {
                Some(k) => {
                    if let Some(v) = fills.as_mut() {
                        v.push(k)
                    }
                }
                None => {
                    fills = None;
                    break;
                }
            }
        }
        if let Some(v) = fills.as_mut() {
            v.sort();
        }
        *out.entry((degree, fills)).or_default() += number;
    }
    out
}

fn expectation(fills: &Option<Vec<usize>>, area: usize, a: f64) -> f64 {
    match fills {
        None => 0.0,
        Some(v) => v.iter().map(|&k| (a.powi(k as i32) + a.powi((area - k) as i32)) / (1.0 + a.powi(area as i32))).product(),
    }
}

fn main() {
    let a = 2f64.powf(-1.0 / 9.0);
    let boxes = [
        [6, 12, 12, 12],
        [12, 12, 12, 12],
        [3, 5, 5, 5],
        [5, 5, 2, 2],
        [5, 6, 2, 3],
        [4, 6, 3, 3],
        [5, 5, 1, 5],
    ];
    let mut results = Vec::new();
    for s in boxes {
        let r = analyze(s);
        println!("{s:?} (orientation order 02,03,12,13,23)");
        for ((d, f), n) in &r {
            println!("  {d:?} fills {f:?}: {n}");
        }
        results.push((s, r));
    }
    // hypothesis boxes: only tubes, V of each type
    for (s, r) in &results {
        let v: usize = s.iter().product();
        let ok_hyp = s[0] >= 5 && s[1] >= 5 && s[2] >= 2 && s[3] >= 2 && s[2] * s[3] > 4;
        if ok_hyp {
            let expected = BTreeMap::from([
                (([0, 2, 0, 2, 0], Some(vec![1, 1])), v),
                (([2, 0, 2, 0, 0], Some(vec![1, 1])), v),
            ]);
            assert_eq!(r, &expected, "box {s:?} satisfies the hypotheses but has other supports");
        }
    }
    // quartic coefficient of kappa for common t on (B, D)
    let coef = |r: &BTreeMap<Key, usize>, area: usize| -> f64 {
        r.iter().filter(|((d, _), _)| d.iter().sum::<usize>() == 4)
            .map(|((_, f), n)| *n as f64 * expectation(f, area, a)).sum()
    };
    let cb = coef(&results[0].1, 72);
    let cd = coef(&results[1].1, 144);
    let kappa4 = 2.0 * cb - cd;
    // closed form: 4V (m_A - m_2A)(m_A + m_2A) with the factored difference
    let m = |area: i32| (a + a.powi(area - 1)) / (1.0 + a.powi(area));
    let diff = (1.0 - a * a) * a.powi(71) * (1.0 - a.powi(72)) / ((1.0 + a.powi(72)) * (1.0 + a.powi(144)));
    let closed = 4.0 * 10368.0 * diff * (m(72) + m(144));
    println!("quartic coefficient of kappa (common t): enumeration {kappa4:.10}, closed form {closed:.10}, m_A - m_2A direct {:.12e} factored {:.12e}",
             m(72) - m(144), diff);
    assert!((kappa4 - closed).abs() < 1e-9 * closed && (kappa4 - 45.9072309530).abs() < 1e-9);
}
