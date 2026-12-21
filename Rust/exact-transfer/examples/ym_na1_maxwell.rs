//! YM-NA1 design input and control values: exact pinned lattice Maxwell law on the union of two corner-touching blocks.
//!
//! Standard library only, one thread. Build: rustc -O --edition 2021 -C codegen-units=1 ym_na1_maxwell.rs
//!
//! Geometry (YM-R552bi): V_0 = [0, n+h)^4, V_e = n e + [0, n+h)^4 with h = floor(n/2), D = V_0 u V_e, e with three or
//! four entries one. Free links are the links with base site in D; all other links are pinned at zero. The law is the
//! Gaussian with precision K = d^T d restricted to the free links (d = lattice curl), modulo gauge transformations at
//! the vertices that no pinned link touches. Every linear functional used below is invariant under those, so conjugate
//! gradients on the singular but consistent system gives exact covariances J K^+ J'.
//!
//! Subcommands
//!   optimum S N [iters]      maximal correlation of linear invariant functions of the exclusive parts (alternating
//!                            block projections, the Maxwell value of delta_s); S = 3 or 4.
//!   features S N             the V-family features of the NA1 registration: exact C_xx, C_xy, C_yy, the canonical
//!                            correlation of their span, and the single best feature.
//!   edge M N...              two-dimensional reduction at an edge: free scalar of mass M (lattice units M = m l / N) on
//!                            the three-quadrant L with Dirichlet data on the fourth; maximal correlation of the
//!                            opposite quadrants, box half-side N, against 1/(2 cosh(pi p / 2)).
use std::env;

// ------------------------------------------------------------------------------------------------------------------
// box geometry: coordinates -1 .. top, stored with shift 1

struct Geo {
    side: [usize; 4],
    stride: [usize; 4],
    sites: usize,
    n: i64,
    h: i64,
    e: [i64; 4],
    /// 0 pinned, 1 V_0 only, 2 overlap, 3 V_e only
    region: Vec<u8>,
}

impl Geo {
    fn new(s: usize, n: usize) -> Geo {
        let h = n / 2;
        let e = if s == 3 { [1, 1, 1, 0] } else { [1, 1, 1, 1] };
        let mut side = [0; 4];
        for m in 0..4 {
            side[m] = n + h + n * e[m] as usize + 2;
        }
        let stride = [1, side[0], side[0] * side[1], side[0] * side[1] * side[2]];
        let sites = side.iter().product();
        let mut g = Geo { side, stride, sites, n: n as i64, h: h as i64, e, region: vec![0; sites] };
        for i in 0..sites {
            let x = g.coord(i);
            let top = g.n + g.h;
            let a = (0..4).all(|m| x[m] >= 0 && x[m] < top);
            let b = (0..4).all(|m| x[m] >= g.n * g.e[m] && x[m] < g.n * g.e[m] + top);
            g.region[i] = match (a, b) {
                (true, false) => 1,
                (true, true) => 2,
                (false, true) => 3,
                _ => 0,
            };
        }
        g
    }
    fn coord(&self, i: usize) -> [i64; 4] {
        let mut x = [0; 4];
        for m in 0..4 {
            x[m] = ((i / self.stride[m]) % self.side[m]) as i64 - 1;
        }
        x
    }
    fn site(&self, x: [i64; 4]) -> usize {
        (0..4).map(|m| {
            let c = x[m] + 1;
            assert!(c >= 0 && (c as usize) < self.side[m], "site outside the stored box");
            c as usize * self.stride[m]
        }).sum()
    }
    /// y = K x on the free links listed in `free` (base sites); x must vanish on every link outside `free`.
    fn apply(&self, free: &[usize], x: &[f64], y: &mut [f64]) {
        for &s in free {
            for mu in 0..4 {
                let a = x[4 * s + mu];
                let sm = s + self.stride[mu];
                let mut t = 0.0;
                for nu in 0..4 {
                    if nu == mu {
                        continue;
                    }
                    let sn = s + self.stride[nu];
                    let dn = s - self.stride[nu];
                    // forward plaquette: A_mu(s) + A_nu(s+mu) - A_mu(s+nu) - A_nu(s)
                    t += a + x[4 * sm + nu] - x[4 * sn + mu] - x[4 * s + nu];
                    // backward plaquette: A_mu(s-nu) + A_nu(s-nu+mu) - A_mu(s) - A_nu(s-nu), weight -1
                    t -= x[4 * dn + mu] + x[4 * (dn + self.stride[mu]) + nu] - a - x[4 * dn + nu];
                }
                y[4 * s + mu] = t;
            }
        }
    }
    /// Vertices whose gauge transformation moves only links based in `free`.
    fn interior(&self, free: &[usize]) -> Vec<usize> {
        let mut inside = vec![false; self.sites];
        for &s in free {
            inside[s] = true;
        }
        free.iter().copied().filter(|&s| (0..4).all(|m| inside[s - self.stride[m]])).collect()
    }
    /// y += G G^T x with G the gradient from `interior`. For an invariant right side (G^T b = 0) the solution of
    /// (K + G G^T) x = b solves K x = b, and the operator is positive definite.
    fn gauge_term(&self, interior: &[usize], x: &[f64], y: &mut [f64]) {
        for &v in interior {
            let mut c = 0.0;
            for m in 0..4 {
                c += x[4 * v + m] - x[4 * (v - self.stride[m]) + m];
            }
            for m in 0..4 {
                y[4 * v + m] += c;
                y[4 * (v - self.stride[m]) + m] -= c;
            }
        }
    }
    /// Solve K x = b on the links based in `free`. b must be orthogonal to the gauge modes of that set.
    fn solve(&self, free: &[usize], b: &[f64], tol: f64) -> (Vec<f64>, usize, f64) {
        let len = 4 * self.sites;
        let interior = self.interior(free);
        let mut x = vec![0.0; len];
        let mut r = vec![0.0; len];
        let mut p = vec![0.0; len];
        let mut q = vec![0.0; len];
        let mut rr = 0.0;
        for &s in free {
            for m in 0..4 {
                let v = b[4 * s + m];
                r[4 * s + m] = v;
                p[4 * s + m] = v;
                rr += v * v;
            }
        }
        let b0 = rr;
        if b0 == 0.0 {
            return (x, 0, 0.0);
        }
        let mut it = 0;
        while rr > tol * tol * b0 && it < 5000 {
            self.apply(free, &p, &mut q);
            self.gauge_term(&interior, &p, &mut q);
            let mut pq = 0.0;
            for &s in free {
                for m in 0..4 {
                    pq += p[4 * s + m] * q[4 * s + m];
                }
            }
            let al = rr / pq;
            let mut nn = 0.0;
            for &s in free {
                for m in 0..4 {
                    let k = 4 * s + m;
                    x[k] += al * p[k];
                    r[k] -= al * q[k];
                    nn += r[k] * r[k];
                }
            }
            let be = nn / rr;
            for &s in free {
                for m in 0..4 {
                    let k = 4 * s + m;
                    p[k] = r[k] + be * p[k];
                }
            }
            rr = nn;
            it += 1;
        }
        (x, it, (rr / b0).sqrt())
    }
    fn list(&self, keep: &[u8]) -> Vec<usize> {
        (0..self.sites).filter(|&i| keep.contains(&self.region[i])).collect()
    }
}

fn dot(free: &[usize], a: &[f64], b: &[f64]) -> f64 {
    let mut t = 0.0;
    for &s in free {
        for m in 0..4 {
            t += a[4 * s + m] * b[4 * s + m];
        }
    }
    t
}

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^= z >> 31;
        (z >> 11) as f64 / (1u64 << 53) as f64 - 0.5
    }
}

/// E[J . A | links of the other exclusive part] as a functional on that part: -K_{to,block} K_{block,block}^+ J.
fn project(g: &Geo, block: &[usize], to: &[usize], j: &[f64]) -> Vec<f64> {
    let (z, _, _) = g.solve(block, j, 1e-10);
    let mut out = vec![0.0; 4 * g.sites];
    // K restricted: rows in `to`, columns in `block`; `to` and `block` are disjoint, z vanishes outside block
    g.apply(to, &z, &mut out);
    for v in out.iter_mut() {
        *v = -*v;
    }
    out
}

fn optimum(s: usize, n: usize, iters: usize) {
    let g = Geo::new(s, n);
    let (x0, v0) = (g.list(&[1]), g.list(&[1, 2]));
    let (xe, ve) = (g.list(&[3]), g.list(&[2, 3]));
    let all = g.list(&[1, 2, 3]);
    // start: curl transpose of random plaquette weights on plaquettes inside V_0-only u pinned
    let mut rng = Rng(12345);
    let mut j = vec![0.0; 4 * g.sites];
    for i in 0..g.sites {
        let x = g.coord(i);
        for mu in 0..4 {
            for nu in mu + 1..4 {
                if x[mu] + 1 >= g.side[mu] as i64 - 1 || x[nu] + 1 >= g.side[nu] as i64 - 1 {
                    continue;
                }
                let (sm, sn) = (i + g.stride[mu], i + g.stride[nu]);
                let ok = |t: usize| g.region[t] == 0 || g.region[t] == 1;
                if !(ok(i) && ok(sm) && ok(sn)) {
                    continue;
                }
                let c = rng.next();
                for (t, d, sg) in [(i, mu, 1.0), (sm, nu, 1.0), (sn, mu, -1.0), (i, nu, -1.0)] {
                    if g.region[t] == 1 {
                        j[4 * t + d] += sg * c;
                    }
                }
            }
        }
    }
    let mut rho = 0.0;
    for it in 0..iters {
        let (z, _, _) = g.solve(&all, &j, 1e-10);
        let v = dot(&x0, &j, &z);
        let je = project(&g, &v0, &xe, &j);
        // E[f | V_e only]: variance ratio
        let (ze, _, _) = g.solve(&all, &je, 1e-10);
        let ve2 = dot(&xe, &je, &ze);
        let r = (ve2 / v).sqrt();
        let jn = project(&g, &ve, &x0, &je);
        let c = 1.0 / ve2.sqrt();
        j = jn.iter().map(|t| t * c).collect();
        let done = (r - rho).abs() < 1e-7;
        rho = r;
        if it % 5 == 4 || done {
            println!("  iter {:3} rho {:.8}", it + 1, rho);
        }
        if done {
            break;
        }
    }
    println!("OPTIMUM maxwell s={s} n={n} h={} free_links={} rho={rho:.6}", g.h, 4 * all.len());
}

/// Random invariant functional on the exclusive part `want`: curl transpose of random plaquette weights on the
/// plaquettes whose free links all belong to that part.
fn random_invariant(g: &Geo, want: u8, rng: &mut Rng) -> Vec<f64> {
    let mut j = vec![0.0; 4 * g.sites];
    for i in 0..g.sites {
        let x = g.coord(i);
        for mu in 0..4 {
            for nu in mu + 1..4 {
                if x[mu] + 1 >= g.side[mu] as i64 - 1 || x[nu] + 1 >= g.side[nu] as i64 - 1 {
                    continue;
                }
                let (sm, sn) = (i + g.stride[mu], i + g.stride[nu]);
                let ok = |t: usize| g.region[t] == 0 || g.region[t] == want;
                if !(ok(i) && ok(sm) && ok(sn)) {
                    continue;
                }
                let c = rng.next();
                for (t, d, sg) in [(i, mu, 1.0), (sm, nu, 1.0), (sn, mu, -1.0), (i, nu, -1.0)] {
                    if g.region[t] == want {
                        j[4 * t + d] += sg * c;
                    }
                }
            }
        }
    }
    j
}

/// Symmetric eigenproblem by cyclic Jacobi; eigenvalues in decreasing order, eigenvectors in columns.
fn jacobi(a: &[Vec<f64>]) -> (Vec<f64>, Vec<Vec<f64>>) {
    let n = a.len();
    let mut a = a.to_vec();
    let mut v = vec![vec![0.0; n]; n];
    for i in 0..n {
        v[i][i] = 1.0;
    }
    for _ in 0..100 {
        let mut off = 0.0;
        for p in 0..n {
            for q in p + 1..n {
                off += a[p][q] * a[p][q];
                if a[p][q].abs() < 1e-300 {
                    continue;
                }
                let th = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
                let t = th.signum() / (th.abs() + (th * th + 1.0).sqrt());
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for k in 0..n {
                    let (x, y) = (a[k][p], a[k][q]);
                    a[k][p] = c * x - s * y;
                    a[k][q] = s * x + c * y;
                }
                for k in 0..n {
                    let (x, y) = (a[p][k], a[q][k]);
                    a[p][k] = c * x - s * y;
                    a[q][k] = s * x + c * y;
                }
                for k in 0..n {
                    let (x, y) = (v[k][p], v[k][q]);
                    v[k][p] = c * x - s * y;
                    v[k][q] = s * x + c * y;
                }
            }
        }
        if off < 1e-28 {
            break;
        }
    }
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&x, &y| a[y][y].partial_cmp(&a[x][x]).unwrap());
    let vals = order.iter().map(|&i| a[i][i]).collect();
    let vecs = (0..n).map(|r| order.iter().map(|&c| v[r][c]).collect()).collect();
    (vals, vecs)
}

fn combine(vs: &[Vec<f64>], w: &[Vec<f64>], c: usize) -> Vec<f64> {
    let mut out = vec![0.0; vs[0].len()];
    for (k, v) in vs.iter().enumerate() {
        let a = w[k][c];
        if a != 0.0 {
            for (o, x) in out.iter_mut().zip(v) {
                *o += a * x;
            }
        }
    }
    out
}

fn gather(list: &[usize], full: &[f64]) -> Vec<f64> {
    let mut out = Vec::with_capacity(4 * list.len());
    for &s in list {
        out.extend_from_slice(&full[4 * s..4 * s + 4]);
    }
    out
}
fn scatter(g: &Geo, list: &[usize], c: &[f64]) -> Vec<f64> {
    let mut out = vec![0.0; 4 * g.sites];
    for (k, &s) in list.iter().enumerate() {
        out[4 * s..4 * s + 4].copy_from_slice(&c[4 * k..4 * k + 4]);
    }
    out
}
fn vdot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

const MAGIC: u32 = 0x4E41_3157;

/// Block iteration for the `m` leading canonical pairs (f_k on V_0-only, h_k on V_e-only, unit conditional variance,
/// covariance rho_k). File, little endian: u32 magic, s, n, h, m; m f32 rho; then for V_0-only and for V_e-only:
/// u32 number of links L, and L records of u32 link id (4 * box site + direction; the box has coordinates -1 .. top in
/// every direction, first coordinate fastest) followed by m f32 weights. Links with all weights below 1e-9 of the
/// largest are left out: by the Markov property only links that share a plaquette with the other block carry weight.
fn modes(s: usize, n: usize, m: usize, iters: usize, path: Option<&str>) {
    let g = Geo::new(s, n);
    let (x0, v0) = (g.list(&[1]), g.list(&[1, 2]));
    let (xe, ve) = (g.list(&[3]), g.list(&[2, 3]));
    let all = g.list(&[1, 2, 3]);
    let mut rng = Rng(20261221);
    let extra = m + 4;
    let mut f: Vec<Vec<f64>> = (0..extra).map(|_| gather(&x0, &random_invariant(&g, 1, &mut rng))).collect();
    let mut old = vec![0.0; extra];
    let mut h: Vec<Vec<f64>> = Vec::new();
    for it in 0..iters {
        let kf: Vec<Vec<f64>> = f.iter().map(|v| gather(&x0, &g.solve(&all, &scatter(&g, &x0, v), 1e-9).0)).collect();
        let c: Vec<Vec<f64>> = (0..extra).map(|a| (0..extra).map(|b| vdot(&f[a], &kf[b])).collect()).collect();
        let (val, vec) = jacobi(&c);
        let w: Vec<Vec<f64>> = (0..extra).map(|r| (0..extra).map(|k| vec[r][k] / val[k].sqrt()).collect()).collect();
        let fo: Vec<Vec<f64>> = (0..extra).map(|k| combine(&f, &w, k)).collect();
        let kfo: Vec<Vec<f64>> = (0..extra).map(|k| combine(&kf, &w, k)).collect();
        let ho: Vec<Vec<f64>> = fo.iter().map(|v| gather(&xe, &project(&g, &v0, &xe, &scatter(&g, &x0, v)))).collect();
        let bo: Vec<Vec<f64>> = ho.iter().map(|v| gather(&x0, &project(&g, &ve, &x0, &scatter(&g, &xe, v)))).collect();
        let t: Vec<Vec<f64>> = (0..extra)
            .map(|a| (0..extra).map(|b| 0.5 * (vdot(&kfo[a], &bo[b]) + vdot(&kfo[b], &bo[a]))).collect())
            .collect();
        let (val, vec) = jacobi(&t);
        let rho: Vec<f64> = val.iter().map(|v| v.max(0.0).sqrt()).collect();
        let change = (0..m).map(|k| (rho[k] - old[k]).abs()).fold(0.0, f64::max);
        old = rho.clone();
        if change < 1e-5 || it + 1 == iters {
            f = (0..m).map(|k| combine(&fo, &vec, k)).collect();
            h = (0..m).map(|k| combine(&ho, &vec, k).iter().map(|v| v / rho[k]).collect()).collect();
            println!("  stopped after {} iterations, largest change {change:.1e}", it + 1);
            break;
        }
        f = (0..extra).map(|k| combine(&bo, &vec, k)).collect();
        for (k, v) in f.iter_mut().enumerate() {
            let c = 1.0 / rho[k].max(1e-12).powi(2);
            v.iter_mut().for_each(|x| *x *= c);
        }
    }
    let shown: Vec<String> = old[..m].iter().map(|r| format!("{r:.6}")).collect();
    println!("MODES maxwell s={s} n={n} h={} m={m} rho {}", g.h, shown.join(" "));
    let mut b: Vec<u8> = Vec::new();
    for v in [MAGIC, s as u32, n as u32, g.h as u32, m as u32] {
        b.extend(v.to_le_bytes());
    }
    for r in &old[..m] {
        b.extend((*r as f32).to_le_bytes());
    }
    for (list, j) in [(&x0, &f), (&xe, &h)] {
        let top = j.iter().flat_map(|v| v.iter()).fold(0.0f64, |a, v| a.max(v.abs()));
        let keep: Vec<usize> = (0..4 * list.len()).filter(|&k| j.iter().any(|v| v[k].abs() > 1e-9 * top)).collect();
        println!("  links with weight {} of {}", keep.len(), 4 * list.len());
        b.extend((keep.len() as u32).to_le_bytes());
        for k in keep {
            b.extend(((4 * list[k / 4] + k % 4) as u32).to_le_bytes());
            for v in j {
                b.extend((v[k] as f32).to_le_bytes());
            }
        }
    }
    if let Some(p) = path {
        std::fs::write(p, b).unwrap();
        println!("  wrote {p}");
    }
}


// ------------------------------------------------------------------------------------------------------------------
// features: averages of the transported along-edge links over distance bins from the edge

const BINS: [(i64, i64); 4] = [(0, 0), (1, 1), (2, 3), (4, 7)];

fn bins(limit: i64) -> Vec<(i64, i64)> {
    BINS.iter().filter(|b| b.0 < limit).map(|b| (b.0, b.1.min(limit - 1))).collect()
}

/// Functional of one feature: side 0 = V_0 only, 1 = V_e only; edge x_i = n, x_j = n + h; polarization mu.
fn feature(g: &Geo, side: usize, i: usize, j: usize, mu: usize, pb: (i64, i64), qb: (i64, i64), prof: (u8, u8)) -> Vec<f64> {
    // the transverse family uses links along i in V_0 (whose far endpoint must stay out of the overlap) and along j in V_e
    let shift = if side == 0 && mu == i { 1 } else { 0 };
    let wave = |t: i64, m: usize, w: u8| {
        let (lo, hi) = if g.e[m] == 1 { (g.n, g.n + g.h) } else { (0, g.n + g.h) };
        if w == 0 { 1.0 } else { (std::f64::consts::PI * (t - lo) as f64 / (hi - lo) as f64 + std::f64::consts::PI * 0.5 / (hi - lo) as f64).sin() }
    };
    let mut out = vec![0.0; 4 * g.sites];
    let along: Vec<usize> = (0..4).filter(|&m| m != i && m != j).collect();
    let range = |m: usize| if g.e[m] == 1 { (g.n, g.n + g.h) } else { (0, g.n + g.h) };
    let (a, b) = (along[0], along[1]);
    let mut count = 0.0;
    for p in pb.0..=pb.1 {
        for q in qb.0..=qb.1 {
            for xa in range(a).0..range(a).1 {
                for xb in range(b).0..range(b).1 {
                    let mut x = [0i64; 4];
                    x[a] = xa;
                    x[b] = xb;
                    if side == 0 {
                        x[i] = g.n - 1 - p - shift;
                        x[j] = g.n + g.h - 1 - q;
                    } else {
                        x[i] = g.n + q;
                        x[j] = g.n + g.h + p;
                    }
                    let mut y = x;
                    y[mu] += 1;
                    count += 1.0;
                    let amp = wave(xa, a, prof.0) * wave(xb, b, prof.1);
                    out[4 * g.site(x) + mu] += amp;
                    // closed by the transports from x and x+mu to the pinned set
                    for (start, sg) in [(x, 1.0), (y, -1.0)] {
                        // root <- start, then the link, then x+mu -> root: J is minus path(x) plus path(y) in the
                        // outward direction, i.e. the current enters at the root of x and leaves at the root of y
                        let mut z = start;
                        if side == 0 {
                            while z[j] < g.n + g.h {
                                out[4 * g.site(z) + j] -= sg * amp;
                                z[j] += 1;
                            }
                        } else {
                            while z[i] > g.n {
                                z[i] -= 1;
                                out[4 * g.site(z) + i] += sg * amp;
                            }
                        }
                    }
                }
            }
        }
    }
    for i in 0..g.sites {
        for m in 0..4 {
            let k = 4 * i + m;
            if out[k] != 0.0 {
                let want = if side == 0 { 1 } else { 3 };
                if g.region[i] == 0 {
                    out[k] = 0.0; // pinned links carry no fluctuation
                } else {
                    assert_eq!(g.region[i], want, "feature leaves its exclusive part");
                    out[k] /= count;
                }
            }
        }
    }
    out
}

fn check_invariance(g: &Geo, j: &[f64]) -> f64 {
    let mut worst: f64 = 0.0;
    for i in 0..g.sites {
        if g.region[i] == 0 {
            continue;
        }
        let touched = (0..4).any(|m| g.region[i - g.stride[m]] == 0);
        if touched {
            continue;
        }
        let div: f64 = (0..4).map(|m| j[4 * i + m] - j[4 * (i - g.stride[m]) + m]).sum();
        worst = worst.max(div.abs());
    }
    worst
}

/// Cholesky factor (lower) of a small symmetric matrix.
fn chol(a: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let n = a.len();
    let mut l = vec![vec![0.0; n]; n];
    for i in 0..n {
        for j in 0..=i {
            let mut t = a[i][j];
            for k in 0..j {
                t -= l[i][k] * l[j][k];
            }
            if i == j {
                assert!(t > 0.0, "not positive definite at {i}: {t}");
                l[i][i] = t.sqrt();
            } else {
                l[i][j] = t / l[j][j];
            }
        }
    }
    l
}
fn lower_solve(l: &[Vec<f64>], b: &[f64]) -> Vec<f64> {
    let mut x = b.to_vec();
    for i in 0..x.len() {
        for k in 0..i {
            x[i] -= l[i][k] * x[k];
        }
        x[i] /= l[i][i];
    }
    x
}

/// Largest canonical correlation.
fn cca(cxx: &[Vec<f64>], cxy: &[Vec<f64>], cyy: &[Vec<f64>]) -> f64 {
    let (lx, ly) = (chol(cxx), chol(cyy));
    let k = cxx.len();
    // M = Lx^{-1} Cxy Ly^{-T}
    let mut half = vec![vec![0.0; k]; k];
    for c in 0..k {
        let col: Vec<f64> = (0..k).map(|r| cxy[r][c]).collect();
        let s = lower_solve(&lx, &col);
        for r in 0..k {
            half[r][c] = s[r];
        }
    }
    let m: Vec<Vec<f64>> = (0..k).map(|r| lower_solve(&ly, &half[r])).collect();
    let mut v = vec![1.0; k];
    let mut s = 0.0;
    for _ in 0..2000 {
        let u: Vec<f64> = (0..k).map(|r| (0..k).map(|c| m[r][c] * v[c]).sum()).collect();
        let w: Vec<f64> = (0..k).map(|c| (0..k).map(|r| m[r][c] * u[r]).sum()).collect();
        let nv = w.iter().map(|t| t * t).sum::<f64>().sqrt();
        let nu = u.iter().map(|t| t * t).sum::<f64>().sqrt();
        let old = v.iter().map(|t| t * t).sum::<f64>().sqrt();
        s = nu / old;
        v = w.iter().map(|t| t / nv).collect();
    }
    s
}

fn features(s: usize, n: usize, family: &str, profiles: &[(u8, u8)]) {
    let g = Geo::new(s, n);
    let all = g.list(&[1, 2, 3]);
    let ps = bins(if family == "T" { g.n - 1 } else { g.n });
    let qs = bins(g.n + g.h);
    let mut labels: Vec<((i64, i64), (i64, i64), (u8, u8))> = Vec::new();
    for &w in profiles {
        for &p in &ps {
            for &q in &qs {
                labels.push((p, q, w));
            }
        }
    }
    let k = labels.len();
    // by permutation symmetry one edge suffices; the two polarizations differ only for s = 3
    let (i, j) = (0, 1);
    let mut cxx = vec![vec![0.0; k]; k];
    let mut cyy = cxx.clone();
    let mut cxy = cxx.clone();
    let dirs: Vec<(usize, usize)> = if family == "T" { vec![(i, j)] } else { vec![(2, 2), (3, 3)] };
    for (mx, my) in dirs {
        let mu = mx;
        let x: Vec<Vec<f64>> = labels.iter().map(|&(p, q, w)| feature(&g, 0, i, j, mx, p, q, w)).collect();
        let y: Vec<Vec<f64>> = labels.iter().map(|&(p, q, w)| feature(&g, 1, i, j, my, p, q, w)).collect();
        let div = x.iter().chain(&y).map(|f| check_invariance(&g, f)).fold(0.0, f64::max);
        let sx: Vec<Vec<f64>> = x.iter().map(|f| g.solve(&all, f, 1e-11).0).collect();
        let sy: Vec<Vec<f64>> = y.iter().map(|f| g.solve(&all, f, 1e-11).0).collect();
        let mut pxx = vec![vec![0.0; k]; k];
        let mut pxy = pxx.clone();
        let mut pyy = pxx.clone();
        for r in 0..k {
            for c in 0..k {
                pxx[r][c] = dot(&all, &x[r], &sx[c]);
                pxy[r][c] = dot(&all, &x[r], &sy[c]);
                pyy[r][c] = dot(&all, &y[r], &sy[c]);
                cxx[r][c] += pxx[r][c];
                cxy[r][c] += pxy[r][c];
                cyy[r][c] += pyy[r][c];
            }
        }
        println!("FEATURES s={s} n={n} mu={mu} K={k} max interior divergence {div:.1e} cca {:.6}", cca(&pxx, &pxy, &pyy));
    }
    let mut best = (0.0, 0);
    for r in 0..k {
        let c = cxy[r][r] / (cxx[r][r] * cyy[r][r]).sqrt();
        println!("  feature p{:?} q{:?} w{:?} var_x {:.6e} var_y {:.6e} corr {:.6}", labels[r].0, labels[r].1, labels[r].2, cxx[r][r], cyy[r][r], c);
        if c.abs() > best.0 {
            best = (c.abs(), r);
        }
    }
    println!("FEATURES s={s} n={n} family {family} profiles {profiles:?} pooled cca {:.6} best single {:.6} at p{:?} q{:?}", cca(&cxx, &cxy, &cyy), best.0, labels[best.1].0, labels[best.1].1);
}

// ------------------------------------------------------------------------------------------------------------------
// two-dimensional edge problem

fn edge(mass: f64, n: usize) -> f64 {
    // sites (a, b) in [0, 2n)^2; quadrant a < n, b >= n pinned; box exterior pinned
    let w = 2 * n + 2;
    let reg = |a: i64, b: i64| -> u8 {
        let t = 2 * n as i64;
        let m = n as i64;
        if a < 0 || b < 0 || a >= t || b >= t || (a < m && b >= m) {
            0
        } else if a < m {
            1
        } else if b < m {
            2
        } else {
            3
        }
    };
    let id = |a: i64, b: i64| ((a + 1) as usize) * w + (b + 1) as usize;
    let mut region = vec![0u8; w * w];
    for a in 0..2 * n as i64 {
        for b in 0..2 * n as i64 {
            region[id(a, b)] = reg(a, b);
        }
    }
    let list = |keep: &[u8]| -> Vec<usize> { (0..w * w).filter(|&i| keep.contains(&region[i])).collect() };
    let apply = |free: &[usize], x: &[f64], y: &mut [f64]| {
        for &i in free {
            y[i] = (4.0 + mass * mass) * x[i] - x[i - 1] - x[i + 1] - x[i - w] - x[i + w];
        }
    };
    let solve = |free: &[usize], b: &[f64]| -> Vec<f64> {
        let mut x = vec![0.0; w * w];
        let mut r = vec![0.0; w * w];
        for &i in free {
            r[i] = b[i];
        }
        let mut p = r.clone();
        let mut q = vec![0.0; w * w];
        let mut rr: f64 = r.iter().map(|t| t * t).sum();
        let b0 = rr;
        while rr > 1e-22 * b0 {
            apply(free, &p, &mut q);
            let pq: f64 = free.iter().map(|&i| p[i] * q[i]).sum();
            let al = rr / pq;
            let mut nn = 0.0;
            for &i in free {
                x[i] += al * p[i];
                r[i] -= al * q[i];
                nn += r[i] * r[i];
            }
            let be = nn / rr;
            for &i in free {
                p[i] = r[i] + be * p[i];
            }
            rr = nn;
        }
        x
    };
    let (x0, v0, xe, ve, all) = (list(&[1]), list(&[1, 2]), list(&[3]), list(&[2, 3]), list(&[1, 2, 3]));
    let mut j = vec![0.0; w * w];
    for &i in &x0 {
        j[i] = 1.0;
    }
    let mut rho = 0.0;
    for _ in 0..400 {
        let z = solve(&all, &j);
        let v: f64 = x0.iter().map(|&i| j[i] * z[i]).sum();
        let zz = solve(&v0, &j);
        let mut je = vec![0.0; w * w];
        apply(&xe, &zz, &mut je);
        let mut fe = vec![0.0; w * w];
        for &i in &xe {
            fe[i] = -je[i];
        }
        let ze = solve(&all, &fe);
        let v2: f64 = xe.iter().map(|&i| fe[i] * ze[i]).sum();
        let r = (v2 / v).sqrt();
        let zb = solve(&ve, &fe);
        let mut jb = vec![0.0; w * w];
        apply(&x0, &zb, &mut jb);
        j = vec![0.0; w * w];
        for &i in &x0 {
            j[i] = -jb[i] / v2.sqrt();
        }
        if (r - rho).abs() < 1e-9 {
            rho = r;
            break;
        }
        rho = r;
    }
    rho
}

fn main() {
    let a: Vec<String> = env::args().skip(1).collect();
    let num = |i: usize| -> usize { a[i].parse().unwrap() };
    match a.first().map(|s| s.as_str()) {
        Some("optimum") => optimum(num(1), num(2), if a.len() > 3 { num(3) } else { 200 }),
        Some("modes") => modes(num(1), num(2), num(3), num(4), a.get(5).map(|t| t.as_str())),
        Some("features") => {
            // features S N L|T profile...   with a profile such as 01 (uniform along the first, half sine along the second)
            let w: Vec<(u8, u8)> = a[4..].iter().map(|t| (t.as_bytes()[0] - b'0', t.as_bytes()[1] - b'0')).collect();
            features(num(1), num(2), &a[3], &w)
        }
        Some("edge") => {
            let ml: f64 = a[1].parse().unwrap();
            for t in &a[2..] {
                let n: usize = t.parse().unwrap();
                let rho = edge(ml / n as f64, n);
                // invert rho = 1/(2 cosh(pi p/2))
                let p = 2.0 / std::f64::consts::PI * (0.5 / rho).acosh();
                println!("EDGE ml={ml} n={n} rho={rho:.6} p={p:.4} pi/p - ln n = {:.4}", std::f64::consts::PI / p - (n as f64).ln());
            }
        }
        _ => eprintln!("usage: optimum S N [iters] | features S N | edge ML N..."),
    }
}
