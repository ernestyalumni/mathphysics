//! Registered controls for the cross-family review of YM-N40 (YM-N40-opus-review).
//! Standard library only. See ledger/evidence/YM-N40-opus-review/registration.md.
//!
//! I.   Incidence counts of the lifted slab specification on periodic cubic tori.
//! II.  Exact rational endpoints of the two stated windows, and their sharp integers.
//! III. The bridge-seed lift against the two-step transfer in Z2, in integers.
//! IV.  Exact single-site influences of the lifted Z2 law against the per-factor charges.
//! V.   The comparison matrix against the true pinned conditional, both directions.
//! VI.  The six-link character: averaged product and residual norm on the quaternion group.

use std::collections::BTreeSet;

// ---------------------------------------------------------------- I. incidence

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Debug)]
enum Var {
    X(usize, usize), // cut, edge
    G(usize, usize), // slab, vertex
    S(usize, usize), // slab, edge
}

fn kind(v: Var) -> usize {
    match v {
        Var::X(..) => 0,
        Var::G(..) => 1,
        Var::S(..) => 2,
    }
}

struct Torus {
    side: usize,
}

impl Torus {
    fn vertex(&self, c: [usize; 3]) -> usize {
        c[0] + self.side * (c[1] + self.side * c[2])
    }
    fn shift(&self, mut c: [usize; 3], axis: usize) -> [usize; 3] {
        c[axis] = (c[axis] + 1) % self.side;
        c
    }
    fn sites(&self) -> Vec<[usize; 3]> {
        let n = self.side;
        let mut out = Vec::new();
        for a in 0..n {
            for b in 0..n {
                for c in 0..n {
                    out.push([a, b, c]);
                }
            }
        }
        out
    }
    fn edge(&self, c: [usize; 3], axis: usize) -> usize {
        3 * self.vertex(c) + axis
    }
    /// (edge, tail vertex, head vertex)
    fn edges(&self) -> Vec<(usize, usize, usize)> {
        let mut out = Vec::new();
        for c in self.sites() {
            for axis in 0..3 {
                out.push((self.edge(c, axis), self.vertex(c), self.vertex(self.shift(c, axis))));
            }
        }
        out
    }
    /// (four edges, four vertices)
    fn plaquettes(&self) -> Vec<([usize; 4], [usize; 4])> {
        let mut out = Vec::new();
        for c in self.sites() {
            for (p, q) in [(0, 1), (0, 2), (1, 2)] {
                let cp = self.shift(c, p);
                let cq = self.shift(c, q);
                let cpq = self.shift(cp, q);
                out.push((
                    [self.edge(c, p), self.edge(cp, q), self.edge(cq, p), self.edge(c, q)],
                    [self.vertex(c), self.vertex(cp), self.vertex(cq), self.vertex(cpq)],
                ));
            }
        }
        out
    }
}

/// Row sums by (source type, factor class): temporal, coarse magnetic, one interior level.
fn incidence(side: usize) -> [[[usize; 3]; 3]; 3] {
    let torus = Torus { side };
    let mut factors: Vec<(usize, BTreeSet<Var>)> = Vec::new();
    for slab in 0..2 {
        for (e, v, w) in torus.edges() {
            factors.push((
                0,
                [Var::X(slab, e), Var::X(slab + 1, e), Var::G(slab, v), Var::G(slab, w)].into(),
            ));
        }
        for (es, vs) in torus.plaquettes() {
            let mut set = BTreeSet::new();
            for e in es {
                set.insert(Var::X(slab, e));
                set.insert(Var::X(slab + 1, e));
                set.insert(Var::S(slab, e));
            }
            for v in vs {
                set.insert(Var::G(slab, v));
            }
            assert_eq!(set.len(), 16);
            factors.push((2, set));
        }
    }
    for (es, _) in torus.plaquettes() {
        let set: BTreeSet<Var> = es.iter().map(|&e| Var::X(1, e)).collect();
        assert_eq!(set.len(), 4);
        factors.push((1, set));
    }
    let mut worst = [[[0usize; 3]; 3]; 3];
    let mut variables = Vec::new();
    for (e, _, _) in torus.edges() {
        variables.push(Var::X(1, e));
        variables.push(Var::S(0, e));
    }
    for v in 0..side * side * side {
        variables.push(Var::G(0, v));
    }
    for i in variables {
        let mut row = [[0usize; 3]; 3];
        for (class, set) in &factors {
            if set.contains(&i) {
                for &j in set {
                    if j != i {
                        row[kind(j)][*class] += 1;
                    }
                }
            }
        }
        for a in 0..3 {
            for b in 0..3 {
                worst[kind(i)][a][b] = worst[kind(i)][a][b].max(row[a][b]);
            }
        }
    }
    worst
}

// ------------------------------------------------------- II. rational endpoints

/// True iff 3 (a/b)^2 <= 1.
fn passes(a: i128, b: i128) -> bool {
    3 * a * a <= b * b
}

/// alpha rows with eps = en/ed, a = |beta_s| <= an/ad, t = tn/td; numerators over ed*ad*td.
fn alpha_rows(en: i128, ed: i128, an: i128, ad: i128, tn: i128, td: i128) -> ([i128; 3], i128) {
    let den = ed * ad * td;
    let eps = en * ad * td;
    let a = an * ed * td;
    let t = tn * ed * ad;
    ([8 * eps + 12 * a + 120 * t, 14 * eps + 116 * t, 124 * t], den)
}

fn endpoints() {
    // exp(6) > 400 from the positive series.
    let mut factorial: i128 = 1;
    for k in 1..=18 {
        factorial *= k;
    }
    let mut sum: i128 = 0;
    let mut term = factorial;
    for k in 0..=18i128 {
        sum += term;
        term = term * 6 / (k + 1);
    }
    println!("exp6_partial_sum_exceeds_400 {}", sum > 400 * factorial);
    // eps = (1+x)/(1-x)^3 - 1 at x = 1/400.
    let (en, ed) = (401 * 400 * 400 - 399i128.pow(3), 399i128.pow(3));
    println!("eps_general {:.9}", en as f64 / ed as f64);
    // d|beta_s| <= 1/n : 12a+120t <= 120/n with t = (d-1)a <= 1/n.  Use a absorbed in t row.
    let window = |n: i128, factor: i128| {
        // interior levels up to factor*d - 1, so 12a + 120t <= 120*factor/n etc.
        let rows = [8 * en * n + 120 * factor * ed, 14 * en * n + 116 * factor * ed, 124 * factor * ed];
        let den = ed * n;
        (rows, den, rows.iter().all(|&r| passes(r, den)))
    };
    let (rows, den, ok) = window(267, 1);
    println!(
        "window_267 rows {:.6} {:.6} {:.6} pass {}",
        rows[0] as f64 / den as f64,
        rows[1] as f64 / den as f64,
        rows[2] as f64 / den as f64,
        ok
    );
    let sharp = (1..2000).find(|&n| window(n, 1).2).unwrap();
    let sharp2 = (1..2000).find(|&n| window(n, 2).2).unwrap();
    println!("smallest_integer_equal_blocks {} smallest_integer_blocks_up_to_2d {}", sharp, sharp2);
    // d = 10 : x = 1/1024, |beta_s| <= 1/2000, t = 9/2000.
    let (en, ed) = (1025 * 1024 * 1024 - 1023i128.pow(3), 1023i128.pow(3));
    let (rows, den) = alpha_rows(en, ed, 1, 2000, 9, 2000);
    println!(
        "stride_ten eps {:.9} rows {:.9} {:.9} {:.9} pass {}",
        en as f64 / ed as f64,
        rows[0] as f64 / den as f64,
        rows[1] as f64 / den as f64,
        rows[2] as f64 / den as f64,
        rows.iter().all(|&r| passes(r, den))
    );
    let sharp = (1000..4000)
        .find(|&n| {
            let (r, d) = alpha_rows(en, ed, 1, n, 9, n);
            r.iter().all(|&x| passes(x, d))
        })
        .unwrap();
    println!("smallest_integer_stride_ten {}", sharp);
    // I_2(12/5) < I_1(12/5)/2 : sum y^(2k)/(k!(k+1)!) (y/(k+2)-1/2), y = 6/5, all terms k>=1 negative.
    let y = 1.2f64;
    let mut t = 1.0;
    let mut s = 0.0;
    for k in 0..12 {
        s += t * (y / (k as f64 + 2.0) - 0.5);
        t *= y * y / ((k as f64 + 1.0) * (k as f64 + 2.0));
    }
    println!("bessel_ratio_minus_half_numerator {:.6}", s);
    // Largest value of beta_s*beta_t in the window as beta_t grows, and the bare coupling.
    println!("sup_beta_product 1/{} minimal_g0_squared {:.2}", 267 * 6, 4.0 * ((267 * 6) as f64).sqrt());
}

// ---------------------------------------------------- III. Z2 bridge-seed lift

/// Two unit squares sharing one edge: seven edges, six vertices.
const EDGES: [(usize, usize); 7] = [(0, 1), (1, 2), (3, 4), (4, 5), (0, 3), (1, 4), (2, 5)];
const FACES: [[usize; 4]; 2] = [[0, 5, 2, 4], [1, 6, 3, 5]];

fn bit(word: usize, i: usize) -> usize {
    (word >> i) & 1
}

/// Interior spin (0 or 1) from the left end a, the framed right end b and a seed in {0,1,2}.
fn bridge(a: usize, b: usize, seed: usize) -> usize {
    if a == b {
        if seed < 2 { a } else { 1 - a }
    } else if seed == 0 {
        a
    } else {
        b
    }
}

fn lift_identity() {
    // rho = 1/2: one-step weight 3 (equal) or 1; two-step weight 5 or 3; seeds 5,4,1 of 10.
    // a = 1/3: face weight 4 (even) or 2.
    let one = [3u128, 1];
    let two = [5u128, 3];
    let seed_weight = [5u128, 4, 1];
    let face = [4u128, 2];
    let mut checked = 0;
    let mut state: u64 = 20261221;
    for _ in 0..48 {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        let x = (state >> 40) as usize & 127;
        let y = (state >> 50) as usize & 127;
        let mut direct: u128 = 0;
        let mut lifted: u128 = 0;
        for g in 0..64usize {
            let framed: Vec<usize> =
                (0..7).map(|e| bit(y, e) ^ bit(g, EDGES[e].0) ^ bit(g, EDGES[e].1)).collect();
            for sigma in 0..128usize {
                let mut w = 1u128;
                for e in 0..7 {
                    w *= one[bit(x, e) ^ bit(sigma, e)] * one[bit(sigma, e) ^ framed[e]];
                }
                for f in FACES {
                    w *= face[f.iter().fold(0, |s, &e| s ^ bit(sigma, e))];
                }
                direct += w;
            }
            let ends: u128 = (0..7).map(|e| two[bit(x, e) ^ framed[e]]).product();
            for code in 0..2187usize {
                let mut c = code;
                let mut w = ends;
                let mut path = [0usize; 7];
                for (e, p) in path.iter_mut().enumerate() {
                    let s = c % 3;
                    c /= 3;
                    w *= seed_weight[s];
                    *p = bridge(bit(x, e), framed[e], s);
                }
                for f in FACES {
                    w *= face[f.iter().fold(0, |s, &e| s ^ path[e])];
                }
                lifted += w;
            }
        }
        // direct/(2^6 2^7 4^7 9) = lifted/(2^6 4^7 10^7 9)
        assert_eq!(direct * 10u128.pow(7), lifted * 128);
        checked += 1;
    }
    println!("z2_lift_identity_pairs {} exact true", checked);
}

// ------------------------------------------------ IV. exact lifted influences

/// One square, one slab of two steps, both coarse faces. Variables: x0-3, y4-7, g8-11, s12-15.
fn influences(rho: f64, a: f64) {
    let square = [(0usize, 1usize), (1, 2), (2, 3), (3, 0)];
    let eps = rho * rho;
    let p = (1.0 + rho) * (1.0 + rho) / ((1.0 + rho).powi(2) + (1.0 - rho).powi(2));
    let seed_weight = [0.5, p - 0.5, 1.0 - p];
    let card = |i: usize| if i < 12 { 2 } else { 3 };
    let weight = |v: &[usize; 16]| -> f64 {
        let mut w = 1.0;
        let (mut left, mut mid, mut right) = (0, 0, 0);
        for e in 0..4 {
            let framed = v[4 + e] ^ v[8 + square[e].0] ^ v[8 + square[e].1];
            w *= if v[e] == framed { 1.0 + eps } else { 1.0 - eps };
            w *= seed_weight[v[12 + e]];
            left ^= v[e];
            right ^= v[4 + e];
            mid ^= bridge(v[e], framed, v[12 + e]);
        }
        for f in [left, mid, right] {
            w *= if f == 0 { 1.0 + a } else { 1.0 - a };
        }
        w
    };
    let charge = |i: usize, j: usize| -> f64 {
        let mut c = a; // the interior face contains every variable
        for lo in [0, 4] {
            if (lo..lo + 4).contains(&i) && (lo..lo + 4).contains(&j) {
                c += a;
            }
        }
        for e in 0..4 {
            let set = [e, 4 + e, 8 + square[e].0, 8 + square[e].1];
            if set.contains(&i) && set.contains(&j) {
                c += eps;
            }
        }
        c
    };
    let mut worst_ratio = 0.0f64;
    let mut worst_pair = (0, 0);
    let mut violations = 0;
    for i in 0..16 {
        for j in 0..16 {
            if i == j {
                continue;
            }
            let others: Vec<usize> = (0..16).filter(|&k| k != i && k != j).collect();
            let total: usize = others.iter().map(|&k| card(k)).product();
            let mut best = 0.0f64;
            for code in 0..total {
                let mut c = code;
                let mut v = [0usize; 16];
                for &k in &others {
                    v[k] = c % card(k);
                    c /= card(k);
                }
                let mut rows: Vec<Vec<f64>> = Vec::new();
                for vj in 0..card(j) {
                    v[j] = vj;
                    let mut row: Vec<f64> = (0..card(i))
                        .map(|vi| {
                            v[i] = vi;
                            weight(&v)
                        })
                        .collect();
                    let s: f64 = row.iter().sum();
                    row.iter_mut().for_each(|r| *r /= s);
                    rows.push(row);
                }
                for p in 0..rows.len() {
                    for q in 0..p {
                        let tv: f64 =
                            rows[p].iter().zip(&rows[q]).map(|(s, t)| (s - t).abs()).sum::<f64>() / 2.0;
                        best = best.max(tv);
                    }
                }
            }
            let ratio = best / charge(i, j);
            if best > charge(i, j) + 1e-12 {
                violations += 1;
            }
            if ratio > worst_ratio {
                worst_ratio = ratio;
                worst_pair = (i, j);
            }
        }
    }
    println!(
        "influence rho {} a {} violations {} largest_ratio_to_charge {:.6} at {:?}",
        rho, a, violations, worst_ratio, worst_pair
    );
}

// ------------------------------------------ V. comparison on the pinned ring

struct Strip {
    frames: bool,
    eps: f64,
    a: f64,
}

/// Two-step kernel on the four links of one square. States are 4-bit words.
fn two_step(rho: f64, a: f64, frames: bool) -> Vec<Vec<f64>> {
    let square = [(0usize, 1usize), (1, 2), (2, 3), (3, 0)];
    let face = |w: usize| if w.count_ones() % 2 == 0 { 1.0 + a } else { 1.0 - a };
    let step = |u: usize| {
        let d = u.count_ones() as i32;
        (1.0 + rho).powi(4 - d) * (1.0 - rho).powi(d) / 16.0
    };
    let gauge: Vec<usize> = if frames {
        (0..16)
            .map(|g: usize| (0..4).map(|e| (bit(g, square[e].0) ^ bit(g, square[e].1)) << e).sum())
            .collect()
    } else {
        vec![0]
    };
    (0..16)
        .map(|x: usize| {
            (0..16)
                .map(|y: usize| {
                    let mut s = 0.0;
                    for &g in &gauge {
                        for z in 0..16usize {
                            s += step(x ^ z) * face(z) * step(z ^ y ^ g);
                        }
                    }
                    s / gauge.len() as f64
                })
                .collect()
        })
        .collect()
}

/// Per-factor influence matrix on the arc U1 -(slab)- Y -(slab)- B with B fixed, W=2.
/// Free: y 0-3, then per slab g 4, s 4. Boundary J: u 0-3. Returns H (free x 4) and alpha.
fn comparison(strip: &Strip) -> (Vec<[f64; 4]>, f64) {
    let square = [(0usize, 1usize), (1, 2), (2, 3), (3, 0)];
    // global indices: u 0-3, y 4-7, slab1 g 8-11 s 12-15, slab2 g 16-19 s 20-23
    let mut c = vec![vec![0.0f64; 24]; 24];
    let mut add = |set: &[usize], h: f64| {
        for &i in set {
            for &j in set {
                if i != j {
                    c[i][j] += h;
                }
            }
        }
    };
    add(&[4, 5, 6, 7], strip.a);
    for slab in 0..2 {
        let (gb, sb) = (8 + 8 * slab, 12 + 8 * slab);
        let mut face: Vec<usize> = Vec::new();
        for e in 0..4 {
            let mut set: Vec<usize> = if slab == 0 { vec![e, 4 + e] } else { vec![4 + e] };
            if strip.frames {
                set.push(gb + square[e].0);
                set.push(gb + square[e].1);
                face.push(gb + e);
            }
            add(&set, strip.eps);
            if slab == 0 {
                face.push(e);
            }
            face.push(4 + e);
            face.push(sb + e);
        }
        add(&face, strip.a);
    }
    let weight = |i: usize| -> f64 {
        if i < 8 {
            2.0
        } else if (i - 8) % 8 < 4 {
            3.0
        } else {
            1.0
        }
    };
    let alpha = (4..24)
        .map(|i| (0..24).map(|j| c[i][j] * weight(j) / weight(i)).sum::<f64>())
        .fold(0.0, f64::max);
    let mut h = vec![[0.0f64; 4]; 24];
    if alpha < 1.0 {
        for _ in 0..4000 {
            let mut next = vec![[0.0f64; 4]; 24];
            for i in 4..24 {
                for j in 0..4 {
                    next[i][j] = c[i][j] + (4..24).map(|k| c[i][k] * h[k][j]).sum::<f64>();
                }
            }
            h = next;
        }
    }
    (h[4..8].to_vec(), alpha)
}

fn oscillations(f: &[f64]) -> [f64; 4] {
    let mut out = [0.0f64; 4];
    for (j, o) in out.iter_mut().enumerate() {
        for w in 0..16usize {
            *o = o.max((f[w] - f[w ^ (1 << j)]).abs());
        }
    }
    out
}

/// Largest eigenvalue of L*L on centered functions; rows of `joint` are u, columns y.
fn centered_top(joint: &[Vec<f64>]) -> f64 {
    let n = joint.len();
    let total: f64 = joint.iter().flatten().sum();
    let pu: Vec<f64> = joint.iter().map(|r| r.iter().sum::<f64>() / total).collect();
    let py: Vec<f64> = (0..n).map(|y| joint.iter().map(|r| r[y]).sum::<f64>() / total).collect();
    // Correction after run 1: subtract the constant mode in the kernel, not in the iterate.
    // For eigenvalues near round-off the iterate returned to the constant function.
    let kernel: Vec<Vec<f64>> =
        (0..n).map(|u| (0..n).map(|y| joint[u][y] / (total * pu[u] * py[y]) - 1.0).collect()).collect();
    let mut f: Vec<f64> = (0..n).map(|y| ((y * 7 + 3) % 11) as f64 + 0.1 * y as f64).collect();
    let mut value = 0.0;
    for _ in 0..3000 {
        let norm = f.iter().zip(&py).map(|(a, b)| a * a * b).sum::<f64>().sqrt();
        if norm < 1e-300 {
            return 0.0;
        }
        f.iter_mut().for_each(|a| *a /= norm);
        let lf: Vec<f64> =
            (0..n).map(|u| (0..n).map(|y| kernel[u][y] * f[y] * py[y]).sum::<f64>()).collect();
        value = lf.iter().zip(&pu).map(|(a, b)| a * a * b).sum();
        f = (0..n).map(|y| (0..n).map(|u| kernel[u][y] * lf[u] * pu[u]).sum::<f64>()).collect();
    }
    value
}

fn ring_test() {
    let mut cases = 0;
    let mut violations = 0;
    let mut tight = [0.0f64; 2];
    let mut top_ratio = 0.0f64;
    for frames in [false, true] {
        for rho in [0.05f64, 0.1, 0.15, 0.2, 0.25] {
            for a in [-0.012f64, 0.0, 0.004, 0.008, 0.012, 0.016] {
                let strip = Strip { frames, eps: rho * rho, a: a.abs() };
                let (h, alpha) = comparison(&strip);
                if alpha >= 1.0 {
                    continue;
                }
                let t = two_step(rho, a, frames);
                let face = |w: usize| if w.count_ones() % 2 == 0 { 1.0 + a } else { 1.0 - a };
                for b in 0..16usize {
                    // forward: Y given U1=u with return B=b; backward by reversal symmetry of t.
                    let joint: Vec<Vec<f64>> = (0..16)
                        .map(|u| {
                            (0..16).map(|y| face(u) * t[b][u] * t[u][y] * face(y) * t[y][b]).collect()
                        })
                        .collect();
                    let top = centered_top(&joint);
                    if top > alpha * alpha + 1e-12 {
                        violations += 1;
                    }
                    top_ratio = top_ratio.max(top / (alpha * alpha));
                    for character in 1..16usize {
                        let f: Vec<f64> = (0..16usize)
                            .map(|y| if (y & character).count_ones() % 2 == 0 { 1.0 } else { -1.0 })
                            .collect();
                        let lf: Vec<f64> = (0..16)
                            .map(|u| {
                                let s: f64 = joint[u].iter().sum();
                                joint[u].iter().zip(&f).map(|(p, q)| p * q).sum::<f64>() / s
                            })
                            .collect();
                        let (of, ol) = (oscillations(&f), oscillations(&lf));
                        for j in 0..4 {
                            let bound: f64 = (0..4).map(|i| of[i] * h[i][j]).sum();
                            cases += 1;
                            if ol[j] > bound + 1e-12 {
                                violations += 1;
                            }
                            if bound > 0.0 {
                                let k = frames as usize;
                                tight[k] = tight[k].max(ol[j] / bound);
                            }
                        }
                    }
                }
            }
        }
    }
    println!(
        "pinned_ring cases {} violations {} tightest_fixed_frames {:.6} tightest_free_frames {:.6} largest_top_over_alpha2 {:.6}",
        cases, violations, tight[0], tight[1], top_ratio
    );
}

// --------------------------------------------------- VI. six-link character

type Quaternion = [i64; 4];

fn multiply(p: Quaternion, q: Quaternion) -> Quaternion {
    [
        p[0] * q[0] - p[1] * q[1] - p[2] * q[2] - p[3] * q[3],
        p[0] * q[1] + p[1] * q[0] + p[2] * q[3] - p[3] * q[2],
        p[0] * q[2] - p[1] * q[3] + p[2] * q[0] + p[3] * q[1],
        p[0] * q[3] + p[1] * q[2] - p[2] * q[1] + p[3] * q[0],
    ]
}

fn conjugate(p: Quaternion) -> Quaternion {
    [p[0], -p[1], -p[2], -p[3]]
}

fn six_link() {
    // Q8 is a spherical 3-design; every integrand below has degree at most two per variable.
    let mut group: Vec<Quaternion> = Vec::new();
    for i in 0..4 {
        for s in [1, -1] {
            let mut q = [0; 4];
            q[i] = s;
            group.push(q);
        }
    }
    let character = |q: Quaternion| 2 * q[0];
    let mut averages_agree = true;
    let (mut full, mut product, mut residual) = (0i64, 0i64, 0i64);
    for &p in &group {
        for &q in &group {
            let mut sum = 0;
            for &g in &group {
                let rotated = multiply(multiply(g, conjugate(q)), conjugate(g));
                sum += character(multiply(p, rotated));
            }
            // sum/8 = chi(p) chi(q)/2
            averages_agree &= sum == 4 * character(p) * character(q);
            let chi = character(multiply(p, conjugate(q)));
            let half_product = character(p) * character(q); // twice the projection
            full += chi * chi;
            product += half_product * half_product; // 4 times
            residual += (2 * chi - half_product).pow(2); // 4 times
        }
    }
    println!(
        "six_link average_identity {} norm_full {}/64 norm_projection {}/256 norm_residual {}/256",
        averages_agree, full, product, residual
    );
}

fn main() {
    for side in [3, 4, 5] {
        let w = incidence(side);
        for (i, name) in ["X", "G", "S"].iter().enumerate() {
            println!(
                "incidence L {} row {} [temporal,coarse,interior] from X {:?} from G {:?} from S {:?}",
                side, name, w[i][0], w[i][1], w[i][2]
            );
        }
    }
    endpoints();
    lift_identity();
    influences(0.5, 1.0 / 3.0);
    influences(0.2, 0.05);
    ring_test();
    six_link();
}
