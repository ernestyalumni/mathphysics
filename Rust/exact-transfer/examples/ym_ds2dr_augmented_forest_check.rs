//! YM-DS2dr: exact check of the augmented W4F forest of YM-DS2d (reviewed
//! commit e7b175f7) for even straight-path factors b. Registration:
//! docs/plans/yang-mills-mass-gap/ledger/evidence/YM-DS2dr/registration.md.
//! Standard library only.

const FOREST: [(&str, usize); 15] = [
    ("0000", 0), ("0000", 1), ("0000", 2), ("0000", 3), ("1100", 0), ("1100", 2), ("1010", 2), ("1010", 3),
    ("0110", 1), ("1001", 3), ("0101", 1), ("0011", 1), ("1011", 1), ("0111", 0), ("1111", 2),
];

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
fn find(p: &mut Vec<usize>, mut v: usize) -> usize {
    while p[v] != v {
        p[v] = p[p[v]];
        v = p[v];
    }
    v
}

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        ((self.0 >> 11) as f64 + 0.5) / ((1u64 << 53) as f64)
    }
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
    let mut w4f = [[false; 4]; 16];
    for (s, mu) in FOREST.iter() {
        let b: Vec<usize> = s.chars().map(|c| if c == '1' { 1 } else { 0 }).collect();
        w4f[b[0] + 2 * b[1] + 4 * b[2] + 8 * b[3]][*mu] = true;
    }
    let mut rng = Rng(0x9E3779B97F4A7C15);
    for b in [2usize, 4, 6, 8] {
        for l in [3usize, 4] {
            let side = b * l;
            if side > 32 {
                continue;
            }
            let n = side.pow(4);
            let coord = |v: usize| -> [usize; 4] { [v / (side * side * side), (v / (side * side)) % side, (v / side) % side, v % side] };
            let index = |c: [usize; 4]| -> usize { ((c[0] * side + c[1]) * side + c[2]) * side + c[3] };
            let step = |v: usize, mu: usize, k: usize| -> usize {
                let mut c = coord(v);
                c[mu] = (c[mu] + k) % side;
                index(c)
            };
            for trial in 0..3 {
                let mut fixed = vec![false; 4 * n];
                for v in 0..n {
                    let c = coord(v);
                    let r = (c[0] % 2) + 2 * (c[1] % 2) + 4 * (c[2] % 2) + 8 * (c[3] % 2);
                    for mu in 0..4 {
                        fixed[4 * v + mu] = w4f[r][mu];
                    }
                }
                // long paths from b-grid sites
                let mut marks: Vec<(usize, usize, usize)> = Vec::new(); // (start site, mu, mark link id)
                for v in 0..n {
                    let c = coord(v);
                    if !c.iter().all(|&x| x % b == 0) {
                        continue;
                    }
                    for mu in 0..4 {
                        let segs = b / 2;
                        let keep = ((rng.next() * segs as f64) as usize).min(segs - 1);
                        let mut mark = 0;
                        for k in 0..segs {
                            let last_site = step(v, mu, 2 * k + 1);
                            let id = 4 * last_site + mu;
                            if k == keep {
                                mark = id;
                            } else {
                                fixed[id] = true;
                            }
                        }
                        marks.push((v, mu, mark));
                    }
                }
                // (iii) every long-path link except the mark is fixed, the mark is free
                let mut path_ok = true;
                for &(v, mu, mark) in &marks {
                    for i in 0..b {
                        let id = 4 * step(v, mu, i) + mu;
                        if (id == mark) == fixed[id] {
                            path_ok = false;
                        }
                    }
                }
                // (i), (ii)
                let mut p: Vec<usize> = (0..n).collect();
                let mut edges = 0usize;
                for v in 0..n {
                    for mu in 0..4 {
                        if fixed[4 * v + mu] {
                            edges += 1;
                            let (x, y) = (find(&mut p, v), find(&mut p, step(v, mu, 1)));
                            if x != y {
                                p[x] = y;
                            }
                        }
                    }
                }
                let mut grid_count: std::collections::HashMap<usize, usize> = std::collections::HashMap::new();
                let mut comps = std::collections::HashSet::new();
                for v in 0..n {
                    let rt = find(&mut p, v);
                    comps.insert(rt);
                    if coord(v).iter().all(|&x| x % b == 0) {
                        *grid_count.entry(rt).or_insert(0) += 1;
                    }
                }
                let forest = edges == n - comps.len();
                let one_grid = grid_count.values().all(|&k| k <= 1);
                if trial == 0 {
                    println!("b {} L {} side {:>2}: sites {:>7}, fixed {:>7}, components {:>6}; forest {}; at most one b-grid site per component {}; path links fixed except mark {}", b, l, side, n, edges, comps.len(), forest, one_grid, path_ok);
                }
                check(forest && one_grid && path_ok, "augmented forest");
                // (iv) gauge on smaller tori
                if side <= 16 && trial == 0 {
                    let mut u: Vec<Q> = Vec::with_capacity(4 * n);
                    for _ in 0..4 * n {
                        let mut q = [0.0; 4];
                        for k in 0..4 {
                            let (a, bb) = (rng.next(), rng.next());
                            q[k] = (-2.0 * a.ln()).sqrt() * (2.0 * std::f64::consts::PI * bb).cos();
                        }
                        let nn = q.iter().map(|x| x * x).sum::<f64>().sqrt();
                        u.push([q[0] / nn, q[1] / nn, q[2] / nn, q[3] / nn]);
                    }
                    // roots: the b-grid site of the component, else its smallest even site
                    let mut root_of: std::collections::HashMap<usize, usize> = std::collections::HashMap::new();
                    for v in 0..n {
                        let c = coord(v);
                        let rt = find(&mut p, v);
                        if c.iter().all(|&x| x % b == 0) {
                            root_of.insert(rt, v);
                        }
                    }
                    for v in 0..n {
                        let c = coord(v);
                        let rt = find(&mut p, v);
                        if c.iter().all(|&x| x % 2 == 0) && !root_of.contains_key(&rt) {
                            root_of.insert(rt, v);
                        }
                    }
                    let mut h: Vec<Option<Q>> = vec![None; n];
                    let mut queue = std::collections::VecDeque::new();
                    for (_, &v) in root_of.iter() {
                        h[v] = Some([1.0, 0.0, 0.0, 0.0]);
                        queue.push_back(v);
                    }
                    while let Some(v) = queue.pop_front() {
                        let hv = h[v].unwrap();
                        for mu in 0..4 {
                            if fixed[4 * v + mu] {
                                let t = step(v, mu, 1);
                                if h[t].is_none() {
                                    h[t] = Some(qmul(hv, u[4 * v + mu]));
                                    queue.push_back(t);
                                }
                            }
                            let w = step(v, mu, side - 1);
                            if fixed[4 * w + mu] && h[w].is_none() {
                                h[w] = Some(qmul(hv, qinv(u[4 * w + mu])));
                                queue.push_back(w);
                            }
                        }
                    }
                    let all = h.iter().all(|x| x.is_some());
                    let mut worst_f = 0.0f64;
                    for v in 0..n {
                        for mu in 0..4 {
                            if fixed[4 * v + mu] {
                                let t = step(v, mu, 1);
                                let g = qmul(qmul(h[v].unwrap(), u[4 * v + mu]), qinv(h[t].unwrap()));
                                worst_f = worst_f.max(qdist(g, [1.0, 0.0, 0.0, 0.0]));
                            }
                        }
                    }
                    let mut worst_m = 0.0f64;
                    for &(v, mu, mark) in &marks {
                        let mut prod = [1.0, 0.0, 0.0, 0.0];
                        for i in 0..b {
                            prod = qmul(prod, u[4 * step(v, mu, i) + mu]);
                        }
                        let ms = mark / 4;
                        let mt = step(ms, mu, 1);
                        let g = qmul(qmul(h[ms].unwrap(), u[mark]), qinv(h[mt].unwrap()));
                        worst_m = worst_m.max(qdist(g, prod));
                    }
                    println!("  gauge: h defined everywhere {}; max |hU - I| on fixed links {:.2e}; max |mark - long-path product| {:.2e}", all, worst_f, worst_m);
                    check(all && worst_f < 1e-12 && worst_m < 1e-12, "augmented gauge");
                }
            }
        }
    }
    println!("checks {} failures {}", checks, fails);
}
