//! YM-DS2cr: exact check that the W4F fixed links lift, on even tori, to a
//! union of finite trees with one site of each residue and one coarse site
//! each, and that the tree gauge maps every marked last link to its coarse
//! path product (reviewed commit 5ca76ee2). Registration:
//! docs/plans/yang-mills-mass-gap/ledger/evidence/YM-DS2cr/registration.md.
//! Standard library only.

const FOREST: [(&str, usize); 15] = [
    ("0000", 0), ("0000", 1), ("0000", 2), ("0000", 3), ("1100", 0), ("1100", 2), ("1010", 2), ("1010", 3),
    ("0110", 1), ("1001", 3), ("0101", 1), ("0011", 1), ("1011", 1), ("0111", 0), ("1111", 2),
];

fn residue_index(bits: &[usize; 4]) -> usize {
    bits[0] + 2 * bits[1] + 4 * bits[2] + 8 * bits[3]
}

fn find(p: &mut Vec<usize>, mut v: usize) -> usize {
    while p[v] != v {
        p[v] = p[p[v]];
        v = p[v];
    }
    v
}

type Q = [f64; 4];
fn qmul(a: Q, b: Q) -> Q {
    [
        a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3],
        a[0] * b[1] + a[1] * b[0] + a[2] * b[3] - a[3] * b[2],
        a[0] * b[2] - a[1] * b[3] + a[2] * b[0] + a[3] * b[1],
        a[0] * b[3] + a[1] * b[2] - a[2] * b[1] + a[3] * b[0],
    ]
}
fn qinv(a: Q) -> Q {
    [a[0], -a[1], -a[2], -a[3]]
}
fn qdist(a: Q, b: Q) -> f64 {
    (0..4).map(|i| (a[i] - b[i]).powi(2)).sum::<f64>().sqrt()
}

fn main() {
    let mut checks = 0u32;
    let mut fails = 0u32;
    let mut check = |ok: bool, what: &str| {
        checks += 1;
        if !ok {
            fails += 1;
            println!("  FAIL {}", what);
        }
    };
    let mut fixed = [[false; 4]; 16];
    for (s, mu) in FOREST.iter() {
        let b: Vec<usize> = s.chars().map(|c| if c == '1' { 1 } else { 0 }).collect();
        fixed[residue_index(&[b[0], b[1], b[2], b[3]])][*mu] = true;
    }
    // (i) quotient graph on residues
    let mut qp: Vec<usize> = (0..16).collect();
    let mut qedges = 0;
    let mut double = false;
    for r in 0..16usize {
        for mu in 0..4 {
            if fixed[r][mu] {
                qedges += 1;
                let t = r ^ (1 << mu);
                if fixed[t][mu] {
                    double = true;
                }
                let (a, b) = (find(&mut qp, r), find(&mut qp, t));
                qp[a] = b;
            }
        }
    }
    let roots: std::collections::BTreeSet<usize> = (0..16).map(|v| find(&mut qp, v)).collect();
    println!("quotient: {} edges, {} components, double edge {}", qedges, roots.len(), double);
    check(qedges == 15 && roots.len() == 1 && !double, "quotient tree");
    // (iv) first links fixed, last links free
    let first_ok = (0..4).all(|mu| fixed[0][mu]);
    let last_ok = (0..4).all(|mu| !fixed[1 << mu][mu]);
    println!("first links (0000;mu) fixed: {}; last links (e_mu;mu) free: {}", first_ok, last_ok);
    check(first_ok && last_ok, "first and last links");

    let mut seed = 0x243F6A8885A308D3u64;
    let mut rnd = move || {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        ((seed >> 11) as f64 + 0.5) / ((1u64 << 53) as f64)
    };
    for side in [4usize, 6, 8, 10] {
        let n = side.pow(4);
        let coord = |v: usize| -> [usize; 4] { [v / (side * side * side), (v / (side * side)) % side, (v / side) % side, v % side] };
        let index = |c: [usize; 4]| -> usize { ((c[0] * side + c[1]) * side + c[2]) * side + c[3] };
        let step = |v: usize, mu: usize| -> usize {
            let mut c = coord(v);
            c[mu] = (c[mu] + 1) % side;
            index(c)
        };
        let is_fixed = |v: usize, mu: usize| -> bool {
            let c = coord(v);
            fixed[residue_index(&[c[0] % 2, c[1] % 2, c[2] % 2, c[3] % 2])][mu]
        };
        let mut p: Vec<usize> = (0..n).collect();
        let mut edges = 0usize;
        for v in 0..n {
            for mu in 0..4 {
                if is_fixed(v, mu) {
                    edges += 1;
                    let (a, b) = (find(&mut p, v), find(&mut p, step(v, mu)));
                    if a != b {
                        p[a] = b;
                    }
                }
            }
        }
        let mut comp: std::collections::HashMap<usize, Vec<usize>> = std::collections::HashMap::new();
        for v in 0..n {
            let r = find(&mut p, v);
            comp.entry(r).or_default().push(v);
        }
        let mut ok = true;
        for (_, vs) in comp.iter() {
            let mut res = [0usize; 16];
            let mut coarse = 0;
            for &v in vs {
                let c = coord(v);
                res[residue_index(&[c[0] % 2, c[1] % 2, c[2] % 2, c[3] % 2])] += 1;
                if c.iter().all(|&x| x % 2 == 0) {
                    coarse += 1;
                }
            }
            if vs.len() != 16 || res.iter().any(|&k| k != 1) || coarse != 1 {
                ok = false;
            }
        }
        let forest = edges == n - comp.len();
        println!("side {:>2}: sites {:>6}, fixed links {:>6}, components {:>5}; each component 16 sites, one per residue, one coarse: {}; edges = sites - components: {}", side, n, edges, comp.len(), ok, forest);
        check(ok && forest, "lifted forest");
        if side <= 6 {
            // (v) gauge fixing by tree products
            let mut u: Vec<[Q; 4]> = vec![[[1.0, 0.0, 0.0, 0.0]; 4]; n];
            for v in 0..n {
                for mu in 0..4 {
                    let mut q = [0.0; 4];
                    for k in 0..4 {
                        // Box-Muller
                        let (a, b) = (rnd(), rnd());
                        q[k] = (-2.0 * a.ln()).sqrt() * (2.0 * std::f64::consts::PI * b).cos();
                    }
                    let nn = q.iter().map(|x| x * x).sum::<f64>().sqrt();
                    u[v][mu] = [q[0] / nn, q[1] / nn, q[2] / nn, q[3] / nn];
                }
            }
            // h by breadth-first search from the coarse sites over fixed links
            let mut h: Vec<Option<Q>> = vec![None; n];
            let mut queue = std::collections::VecDeque::new();
            for v in 0..n {
                if coord(v).iter().all(|&x| x % 2 == 0) {
                    h[v] = Some([1.0, 0.0, 0.0, 0.0]);
                    queue.push_back(v);
                }
            }
            // backward neighbors: link (w, mu) with step(w, mu) = v
            while let Some(v) = queue.pop_front() {
                let hv = h[v].unwrap();
                for mu in 0..4 {
                    if is_fixed(v, mu) {
                        let t = step(v, mu);
                        if h[t].is_none() {
                            h[t] = Some(qmul(hv, u[v][mu])); // h(t) = h(v) U
                            queue.push_back(t);
                        }
                    }
                    let mut c = coord(v);
                    c[mu] = (c[mu] + side - 1) % side;
                    let w = index(c);
                    if is_fixed(w, mu) && h[w].is_none() {
                        h[w] = Some(qmul(hv, qinv(u[w][mu]))); // h(w) U_(w,mu) = h(v)
                        queue.push_back(w);
                    }
                }
            }
            let all = h.iter().all(|x| x.is_some());
            let mut worst_f = 0.0f64;
            let mut worst_c = 0.0f64;
            for v in 0..n {
                for mu in 0..4 {
                    let t = step(v, mu);
                    let g = qmul(qmul(h[v].unwrap(), u[v][mu]), qinv(h[t].unwrap()));
                    if is_fixed(v, mu) {
                        worst_f = worst_f.max(qdist(g, [1.0, 0.0, 0.0, 0.0]));
                    }
                    let c = coord(v);
                    if c.iter().all(|&x| x % 2 == 0) {
                        // coarse path from v in direction mu: first link (v,mu), last link (t,mu)
                        let t2 = step(t, mu);
                        let last = qmul(qmul(h[t].unwrap(), u[t][mu]), qinv(h[t2].unwrap()));
                        let path = qmul(u[v][mu], u[t][mu]);
                        worst_c = worst_c.max(qdist(last, path));
                    }
                }
            }
            println!("  gauge: h defined everywhere {}; max |hU - I| on fixed links {:.2e}; max |last - path product| {:.2e}", all, worst_f, worst_c);
            check(all && worst_f < 1e-12 && worst_c < 1e-12, "tree gauge");
        }
    }
    println!("checks {} failures {}", checks, fails);
}
