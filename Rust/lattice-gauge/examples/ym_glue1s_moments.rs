//! YM-GLUE1s: tests of the moment step of YM-GLUE1, Theorem 3 (period-two slab). Double precision; computed, not certified.
//! Usage:
//!   ym_glue1s_moments exact                         finite subgroups of SU(2) on small layer graphs, complete summation
//!   ym_glue1s_moments mc <L> <T> <beta> <therm> <meas> <every> <seed>    SU(2) on 2 x L x L x T, all moments by direction
//!   ym_glue1s_moments dual                          brute-force quadrature of the bound B, and the control at beta = 1.2
//!   ym_glue1s_moments finite <cells>                least left/right over a cell list with the mean over the momenta of the L x L torus
//! Notation of the note: x, y the two links of the short direction, x^ = V0 x' V1^-1, phi = x.y, phi' = x^.y^, chi = x.y^, chi' = x^.y,
//! C1 = x.x^, C2 = y.y^.
use lattice_gauge::philox::Stream;
use lattice_gauge::su2::{heat_bath, overrelax, Quaternion};
use std::f64::consts::PI;

type Mat = [[f64; 4]; 4];

fn dot(p: Quaternion, q: Quaternion) -> f64 {
    (0..4).map(|i| p.a[i] * q.a[i]).sum()
}
fn frob(a: &Mat, b: &Mat) -> f64 {
    (0..16).map(|i| a[i / 4][i % 4] * b[i / 4][i % 4]).sum()
}

/// <z^_a K_x, z^_b K_x'> / K(x, x') for z^_a = z_a (1 + zeta - zeta |z|^2), derived again by normal ordering.
fn tensor(zeta: f64, k: f64, x: Quaternion, xp: Quaternion) -> Mat {
    let c = dot(x, xp);
    let (d, b) = (k + zeta * zeta * (4.0 * k * k * c + 12.0 * k.powi(3)), 1.0 + zeta * zeta * (4.0 * k * c + 16.0 * k * k));
    std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            (if i == j { d } else { 0.0 }) + b * xp.a[i] * x.a[j] - 2.0 * zeta * k * (x.a[i] * x.a[j] + xp.a[i] * xp.a[j]) + 4.0 * zeta * zeta * k * k * x.a[i] * xp.a[j]
        })
    })
}

/// c(zeta; u, m) of the note, written from its displayed formula.
fn constant(zeta: f64, u: f64, m: f64, k: f64) -> f64 {
    let (k0, kap) = (k + 12.0 * zeta * zeta * k.powi(3), 4.0 * zeta * zeta * k * k);
    let (b0, lam) = (1.0 + 16.0 * zeta * zeta * k * k, 4.0 * zeta * zeta * k);
    4.0 * (k0 * k0 + 2.0 * k0 * kap * u + kap * kap) + 2.0 * (k0 * (b0 + kap) * u + k0 * lam + kap * (b0 + kap + lam) - 4.0 * zeta * k * (k0 + kap * u))
        + ((b0 + lam).powi(2) - 1.0 + 16.0 * (zeta * k).powi(4) + 2.0 * kap * (b0 + lam) + 4.0 * kap) * m
        - 2.0 * zeta * k * b0 * u
        - 8.0 * (zeta * k).powi(3) * u
}

// ---------------------------------------------------------------- exact finite-group test

fn group(name: &str) -> Vec<Quaternion> {
    let mut g = Vec::new();
    for i in 0..4 {
        for s in [1.0, -1.0] {
            let mut a = [0.0; 4];
            a[i] = s;
            g.push(Quaternion { a });
        }
    }
    if name == "2T" {
        for bits in 0..16 {
            g.push(Quaternion { a: std::array::from_fn(|i| if bits >> i & 1 == 1 { 0.5 } else { -0.5 }) });
        }
    }
    g
}

/// Names of the tested quantities. Each must be nonnegative.
const NAMES: [&str; 14] = [
    "m - 1/4", "n - u^2/4", "phi' chi - u/4", "phi chi' - u/4", "phi chi - u/4", "phi' chi' - u/4", "C1 phi' chi", "C1 phi chi'", "C2 phi chi", "C2 phi' chi'",
    "m - chi^2", "c - Psi, zeta 0", "c - Psi, zeta .075", "c - Psi, zeta .2",
];
const ZETAS: [f64; 3] = [0.0, 0.075, 0.2];

/// Layer graph: `sites`, bonds (p, p', index of the loop variable or usize::MAX for a tree bond gauge-fixed to 1), base plaquettes as loop indices.
struct Layer {
    sites: usize,
    bonds: Vec<(usize, usize, usize)>,
    loops: usize,
    plaquettes: Vec<usize>,
}

fn exact(name: &str, layer: &Layer, title: &str, beta: f64) {
    let g = group(name);
    let (order, k) = (g.len(), 1.0 / beta);
    let states = order.pow(layer.loops as u32);
    let one = Quaternion::IDENTITY;
    let link = |v: usize, b: &(usize, usize, usize)| if b.2 == usize::MAX { one } else { g[v / order.pow(b.2 as u32) % order] };
    let mut z = 0.0;
    let bonds = layer.bonds.len();
    // sums over bonds: u, m, n, four mixed moments, four with C, chi^2, Psi - phi phi' at three zeta
    let mut sum = vec![[0.0f64; 15]; bonds];
    let mut least = f64::INFINITY; // least conditional value of tr(N M'_0)
    // With one loop, a constant gauge transformation of layer 0 moves v0 in its conjugacy class: one representative with the class size.
    let multiplicity: Vec<f64> = (0..states)
        .map(|v| {
            if layer.loops != 1 {
                return 1.0;
            }
            let class: Vec<usize> = (0..order).filter(|&w| g.iter().any(|h| dot(h.mul(g[v]).mul(h.conj()), g[w]) > 0.999)).collect();
            if class[0] == v { class.len() as f64 } else { 0.0 }
        })
        .collect();
    for v0 in (0..states).filter(|&v| multiplicity[v] > 0.0) {
        for v1 in 0..states {
            let base: f64 = layer.plaquettes.iter().map(|&p| g[v0 / order.pow(p as u32) % order].a[0] + g[v1 / order.pow(p as u32) % order].a[0]).sum();
            let vs: Vec<(Quaternion, Quaternion)> = layer.bonds.iter().map(|b| (link(v0, b), link(v1, b).conj())).collect();
            // conditional moments of x for every bond: M, M', N, E C1 x x^, and the three tensors
            let mut acc = vec![[[[0.0f64; 4]; 4]; 9]; bonds];
            let mut zx = 0.0;
            let mut idx = vec![0usize; layer.sites];
            loop {
                let moved: Vec<(Quaternion, Quaternion)> = layer.bonds.iter().zip(&vs).map(|(b, v)| (g[idx[b.0]], v.0.mul(g[idx[b.1]]).mul(v.1))).collect();
                let w = (beta * moved.iter().map(|(x, y)| dot(*x, *y) - 1.0).sum::<f64>()).exp();
                zx += w;
                for (a, (x, xh)) in acc.iter_mut().zip(&moved) {
                    let c = dot(*x, *xh);
                    let t = ZETAS.map(|zeta| tensor(zeta, k, *x, *xh));
                    for i in 0..4 {
                        for j in 0..4 {
                            a[0][i][j] += w * x.a[i] * x.a[j];
                            a[1][i][j] += w * xh.a[i] * xh.a[j];
                            a[2][i][j] += w * x.a[i] * xh.a[j];
                            a[3][i][j] += w * c * x.a[i] * xh.a[j];
                            a[4][i][j] += w * t[0][i][j];
                            a[5][i][j] += w * t[1][i][j];
                            a[6][i][j] += w * t[2][i][j];
                        }
                    }
                }
                let mut p = 0;
                while p < layer.sites {
                    idx[p] += 1;
                    if idx[p] < order {
                        break;
                    }
                    idx[p] = 0;
                    p += 1;
                }
                if p == layer.sites {
                    break;
                }
            }
            let weight = multiplicity[v0] * (beta * base).exp() * zx * zx;
            z += weight;
            for (s, a) in sum.iter_mut().zip(&acc) {
                let e: Vec<Mat> = a.iter().map(|m| m.map(|r| r.map(|v| v / zx))).collect();
                let (m, mp, n, cn) = (&e[0], &e[1], &e[2], &e[3]);
                let u: f64 = (0..4).map(|i| n[i][i]).sum();
                let nn = frob(n, n);
                least = least.min(frob(n, mp) - u / 4.0);
                // N and M are x moments; those of y are the same matrices
                let values = [
                    u, frob(m, m), nn, frob(n, mp), frob(n, m), frob(m, n), frob(mp, n),
                    frob(cn, mp), frob(cn, m), frob(m, cn), frob(mp, cn), frob(m, mp),
                    frob(&e[4], &e[4]) - nn, frob(&e[5], &e[5]) - nn, frob(&e[6], &e[6]) - nn,
                ];
                // tr(N M') = frob(N, M') because M' is symmetric
                s.iter_mut().zip(values).for_each(|(s, v)| *s += weight * v);
            }
        }
    }
    let mut worst = [f64::INFINITY; 14];
    let (mut ulo, mut uhi) = (1.0f64, 0.0f64);
    for s in &sum {
        let e: Vec<f64> = s.iter().map(|v| v / z).collect();
        let (u, m) = (e[0], e[1]);
        (ulo, uhi) = (ulo.min(u), uhi.max(u));
        let test = [
            m - 0.25, e[2] - u * u / 4.0, e[3] - u / 4.0, e[4] - u / 4.0, e[5] - u / 4.0, e[6] - u / 4.0, e[7], e[8], e[9], e[10], m - e[11],
            constant(0.0, u, m, k) - e[12], constant(0.075, u, m, k) - e[13], constant(0.2, u, m, k) - e[14],
        ];
        worst.iter_mut().zip(test).for_each(|(w, t)| *w = w.min(t));
    }
    let bad: Vec<String> = worst.iter().zip(NAMES).filter(|(w, _)| **w < -1e-12 * (1.0 + 4.0 * k * k)).map(|(w, n)| format!("{n}: {w:.3e}")).collect();
    println!("{name} {title} beta {beta}: u in [{ulo:.4}, {uhi:.4}], least conditional tr(N M'_0) {least:.2e}; least values: phi'chi-u/4 {:.2e}, C1 phi'chi {:.2e}, n-u^2/4 {:.2e}, c-Psi {:.3} {:.3} {:.3}; violated: {}",
        worst[2], worst[6], worst[1], worst[11], worst[12], worst[13], if bad.is_empty() { "none".into() } else { bad.join(", ") });
}

fn run_exact() {
    let free = usize::MAX;
    let ring3 = Layer { sites: 3, bonds: vec![(0, 1, free), (1, 2, free), (2, 0, 0)], loops: 1, plaquettes: vec![] };
    let square = Layer { sites: 4, bonds: vec![(0, 1, free), (1, 2, free), (2, 3, free), (3, 0, 0)], loops: 1, plaquettes: vec![0] };
    // two sites joined by three bonds: one homogeneous graph with two independent loops, one of them a plaquette
    let ring2 = Layer { sites: 2, bonds: vec![(0, 1, free), (1, 0, 0)], loops: 1, plaquettes: vec![0] };
    let triple = Layer { sites: 2, bonds: vec![(0, 1, free), (0, 1, 0), (0, 1, 1)], loops: 2, plaquettes: vec![0] };
    for beta in [0.3, 1.0, 2.3898, 5.0, 12.0] {
        exact("2T", &ring3, "ring of 3 sites", beta);
        exact("Q8", &square, "square with its plaquette", beta);
        exact("2T", &ring2, "ring of 2 sites with a plaquette", beta);
        exact("Q8", &triple, "2 sites, 3 bonds", beta);
        frustrated(beta, 200);
    }
    println!("negative control, beta = -1: the bond kernel is not positive definite, so the sign statements must fail");
    exact("Q8", &square, "square with its plaquette", -1.0);
}

/// Conditional value of tr(N M'_0) at frozen random layer variables on the complete graph with 4 sites (x in 2T, V Haar in SU(2)).
/// The proof gives a sign only after the average over V; this records whether single V violate it.
fn frustrated(beta: f64, samples: u32) {
    use lattice_gauge::su2::haar;
    let g = group("2T");
    // bonds in the order (0,1), (0,2), (0,3), (1,2), (1,3), (2,3)
    let (mut least, mut negative) = (f64::INFINITY, 0);
    for sample in 0..samples {
        let v: Vec<(Quaternion, Quaternion)> = (0..6).map(|b| (haar(&mut Stream::new(11, sample, b, 0)), haar(&mut Stream::new(11, sample, b, 1)).conj())).collect();
        // factor tables w[b][i][j] = exp(beta x_i . V0 x_j V1^-1)
        let w: Vec<Vec<f64>> = v.iter().map(|v| (0..576).map(|t| (beta * dot(g[t / 24], v.0.mul(g[t % 24]).mul(v.1))).exp()).collect()).collect();
        let (mut z, mut n, mut mp) = (0.0, [[0.0; 4]; 4], [[0.0; 4]; 4]);
        for i in 0..24 {
            for j in 0..24 {
                let mut weight = 0.0;
                for a in 0..24 {
                    for b in 0..24 {
                        weight += w[1][24 * i + a] * w[2][24 * i + b] * w[3][24 * j + a] * w[4][24 * j + b] * w[5][24 * a + b];
                    }
                }
                weight *= w[0][24 * i + j];
                let (x, xh) = (g[i], v[0].0.mul(g[j]).mul(v[0].1));
                z += weight;
                for r in 0..4 {
                    for c in 0..4 {
                        n[r][c] += weight * x.a[r] * xh.a[c];
                        mp[r][c] += weight * xh.a[r] * xh.a[c];
                    }
                }
            }
        }
        let value = frob(&n, &mp) / (z * z) - (0..4).map(|r| n[r][r]).sum::<f64>() / (4.0 * z);
        least = least.min(value);
        negative += u32::from(value < -1e-9);
    }
    println!("frozen random V on K4, beta {beta}: conditional tr(N M'_0) negative for {negative} of {samples}, least value {least:.4}");
}

// ---------------------------------------------------------------- Monte Carlo on 2 x L x L x T

struct Torus {
    sides: [usize; 4],
}

impl Torus {
    fn step(&self, s: usize, mu: usize, up: bool) -> usize {
        let mut stride = 1;
        for d in 0..mu {
            stride *= self.sides[d];
        }
        let (n, x) = (self.sides[mu], s / stride % self.sides[mu]);
        let y = if up { (x + 1) % n } else { (x + n - 1) % n };
        s - x * stride + y * stride
    }
    fn staple(&self, u: &[Quaternion], s: usize, mu: usize) -> Quaternion {
        let at = |s: usize, d: usize| u[4 * s + d];
        let mut w = Quaternion::ZERO;
        for nu in (0..4).filter(|&n| n != mu) {
            let (f, b, sn) = (self.step(s, mu, true), self.step(s, nu, false), self.step(s, nu, true));
            w = w.add(at(f, nu).mul(at(sn, mu).conj()).mul(at(s, nu).conj()));
            w = w.add(at(self.step(b, mu, true), nu).conj().mul(at(b, mu).conj()).mul(at(b, nu)));
        }
        w
    }
}

fn monte_carlo(l: usize, t: usize, beta: f64, therm: usize, meas: usize, every: usize, seed: u64) {
    let lat = Torus { sides: [2, l, l, t] };
    let sites = 2 * l * l * t;
    let k = 1.0 / beta;
    let mut u = vec![Quaternion::IDENTITY; 4 * sites];
    // per reading: for the classes space, time: u, n, 4 mixed, 4 with C, chi chi', Psi at zeta 0 and .075; then m; then g(p) for all p
    const W: usize = 13;
    let volume = l * l * t;
    let mut rows: Vec<Vec<f64>> = Vec::new();
    for step in 0..therm + meas * every {
        for i in 0..4 * sites {
            u[i] = heat_bath(lat.staple(&u, i / 4, i % 4), beta, &mut Stream::new(seed, step as u32, i as u32, 0));
        }
        for i in 0..4 * sites {
            u[i] = overrelax(u[i], lat.staple(&u, i / 4, i % 4)).normalized();
        }
        if step < therm || (step - therm) % every != 0 {
            continue;
        }
        let mut row = vec![0.0; 2 * W + 1 + volume];
        let mut phi = vec![0.0; volume];
        for s in (0..sites).step_by(2) {
            let (x, y) = (u[4 * s], u[4 * (s + 1)].conj());
            phi[s / 2] = dot(x, y);
            row[2 * W] += phi[s / 2] * phi[s / 2] / volume as f64;
            for d in 1..4 {
                let q = lat.step(s, d, true);
                let (v0, v1) = (u[4 * s + d], u[4 * (s + 1) + d].conj());
                let (xh, yh) = (v0.mul(u[4 * q]).mul(v1), v0.mul(u[4 * (q + 1)].conj()).mul(v1));
                let (c1, c2, f, fp, h, hp) = (dot(x, xh), dot(y, yh), dot(x, y), dot(xh, yh), dot(x, yh), dot(xh, y));
                let psi = |zeta: f64| frob(&tensor(zeta, k, x, xh), &tensor(zeta, k, y, yh)) - f * fp;
                let values = [0.5 * (c1 + c2), f * fp, fp * h, f * hp, f * h, fp * hp, c1 * fp * h, c1 * f * hp, c2 * f * h, c2 * fp * hp, h * hp, psi(0.0), psi(0.075)];
                let (class, share) = if d == 3 { (W, 1.0) } else { (0, 0.5) };
                for (i, v) in values.iter().enumerate() {
                    row[class + i] += share * v / volume as f64;
                }
            }
        }
        for p in 0..volume {
            let (a, b, c) = (p % l, p / l % l, p / (l * l));
            let (mut re, mut im) = (0.0, 0.0);
            for (x, f) in phi.iter().enumerate() {
                let angle = 2.0 * PI * ((a * (x % l) + b * (x / l % l)) as f64 / l as f64 + (c * (x / (l * l))) as f64 / t as f64);
                re += f * angle.cos();
                im += f * angle.sin();
            }
            row[2 * W + 1 + p] = (re * re + im * im) / volume as f64;
        }
        rows.push(row);
    }
    let mean = |f: &dyn Fn(&[f64]) -> f64| {
        let b = 20;
        let size = rows.len() / b;
        let blocks: Vec<Vec<f64>> = (0..b).map(|j| (0..rows[0].len()).map(|c| rows[j * size..(j + 1) * size].iter().map(|r| r[c]).sum::<f64>() / size as f64).collect()).collect();
        let total: Vec<f64> = (0..rows[0].len()).map(|c| blocks.iter().map(|r| r[c]).sum::<f64>() / b as f64).collect();
        let jack: Vec<f64> = blocks.iter().map(|r| f(&total.iter().zip(r).map(|(t, x)| (t * b as f64 - x) / (b - 1) as f64).collect::<Vec<_>>())).collect();
        let avg = jack.iter().sum::<f64>() / b as f64;
        (f(&total), (jack.iter().map(|j| (j - avg).powi(2)).sum::<f64>() * (b - 1) as f64 / b as f64).sqrt())
    };
    println!("mc 2 x {l} x {l} x {t} beta {beta} therm {therm} meas {meas} every {every} seed {seed}");
    let show = |name: String, f: &dyn Fn(&[f64]) -> f64| {
        let (v, e) = mean(f);
        println!("  {name:<34} {v:+.6} +- {e:.6}{}", if v < -3.0 * e { "   VIOLATION" } else { "" });
    };
    show("m".into(), &|r| r[2 * W]);
    show("m - 1/4".into(), &|r| r[2 * W] - 0.25);
    for (class, name) in [(0, "space"), (W, "time")] {
        show(format!("{name}: u"), &|r| r[class]);
        show(format!("{name}: n"), &|r| r[class + 1]);
        show(format!("{name}: n - u^2/4"), &|r| r[class + 1] - r[class] * r[class] / 4.0);
        for (i, q) in ["phi' chi", "phi chi'", "phi chi", "phi' chi'"].iter().enumerate() {
            show(format!("{name}: {q} - u/4"), &|r| r[class + 2 + i] - r[class] / 4.0);
        }
        for (i, q) in ["C1 phi' chi", "C1 phi chi'", "C2 phi chi", "C2 phi' chi'"].iter().enumerate() {
            show(format!("{name}: {q}"), &|r| r[class + 6 + i]);
        }
        show(format!("{name}: m - |chi chi'|"), &|r| r[2 * W] - r[class + 10].abs());
        show(format!("{name}: c - Psi, zeta 0"), &|r| constant(0.0, r[class], r[2 * W], k) - r[class + 11]);
        show(format!("{name}: c - Psi, zeta .075"), &|r| constant(0.075, r[class], r[2 * W], k) - r[class + 12]);
    }
    // infrared bound with the constant c(.075; u, m) at every p != 0
    let bound = |r: &[f64], p: usize| {
        let e = |j: usize, n: usize| 2.0 - 2.0 * (2.0 * PI * j as f64 / n as f64).cos();
        let (cs, ct) = (constant(0.075, r[0], r[2 * W], k), constant(0.075, r[W], r[2 * W], k));
        r[2 * W + 1 + p] * ((e(p % l, l) + e(p / l % l, l)) / cs + e(p / (l * l), t) / ct)
    };
    let largest = (1..volume).map(|p| (mean(&|r| bound(r, p)), p)).max_by(|a, b| a.0 .0.total_cmp(&b.0 .0)).unwrap();
    println!("  largest g(p) sum_i E_i/c_i over p != 0: {:.4} +- {:.4} at p index {} (must be <= 1)", largest.0 .0, largest.0 .1, largest.1);
}

// ---------------------------------------------------------------- brute-force quadrature of B

/// B by the midpoint rule in (p_2, p_3) and in q, straight from the definitions of b_1 and b_2; no closed form.
fn brute(l: [f64; 3], cs: f64, ct: f64, eps: f64, n: usize, nq: usize) -> f64 {
    let tanh = (1.0 - eps) / (1.0 + eps);
    let cosines: Vec<f64> = (0..nq).map(|j| (PI * (j as f64 + 0.5) / nq as f64).cos()).collect();
    let mut total = 0.0;
    for i in 0..n {
        for j in 0..=i {
            let (c2, c3) = ((PI * (i as f64 + 0.5) / n as f64).cos(), (PI * (j as f64 + 0.5) / n as f64).cos());
            let space = (4.0 - 2.0 * c2 - 2.0 * c3) / cs;
            let w = l[0] + l[1] * (c2 + c3) / 2.0;
            let b1 = (w + l[2] * eps).max(0.0) / (tanh * (space + 4.0 / ct));
            let b2 = cosines.iter().map(|c| (w + l[2] * c).max(0.0) / (space + (2.0 - 2.0 * c) / ct)).sum::<f64>() / nq as f64;
            total += if i == j { 1.0 } else { 2.0 } * b1.min(b2);
        }
    }
    total / (n * n) as f64
}

fn dual() {
    let best = |u: f64, k: f64| (0..=400).map(|z| constant(z as f64 / 1000.0, u, 0.25, k)).fold(f64::INFINITY, f64::min);
    let eps = (1.0f64 / 3.0).sqrt();
    let k = 5000.0 / 11949.0;
    println!("beta 2.3898, theta0 = (1/2) log 3: left/right of (1) at a point, brute-force quadrature");
    for (u, l) in [([0.55, 0.55], [0.375, 0.4, 0.125]), ([0.0, 0.0], [1.0, 0.0, 0.0]), ([0.8, 0.3], [0.5, 0.5, 0.1]), ([0.65, 0.65], [0.3, 0.4, 0.3])] {
        let left = (l[0] + l[1] * u[0] * u[0] + l[2] * u[1] * u[1]) / 4.0;
        let b = brute(l, best(u[0], k), best(u[1], k), eps, 96, 4000);
        println!("  u {u:?} l {l:?}: left {left:.6} B {b:.6} ratio {:.5}", left / b);
    }
    // Control: at beta = 1.2 the slab is disordered. If its gap exceeds theta0, the measured moments must satisfy the inequality for ALL weights.
    println!("control beta 1.2: largest (l1 m + ls n + lt n)/B over a weight grid with m, n, u as measured in YM-GLUE1 (.250292, .021464, .289889); must be <= 1");
    let (m, n, u, k) = (0.250292, 0.021464, 0.289889, 1.0 / 1.2);
    let c = (0..=400).map(|z| constant(z as f64 / 1000.0, u, m, k)).fold(f64::INFINITY, f64::min);
    let mut top = (0.0, [0.0; 3]);
    for i in 0..=10 {
        for j in 0..=10 - i {
            let l = [(10 - i - j) as f64 / 10.0, i as f64 / 10.0, j as f64 / 10.0];
            let r = (l[0] * m + l[1] * n + l[2] * n) / brute(l, c, c, eps, 32, 1000).max(1e-300);
            if r > top.0 {
                top = (r, l);
            }
        }
    }
    println!("  largest ratio {:.4} at {:?}", top.0, top.1);
    println!("measured moments at beta 2.3898, L = 8 (.475561, .409791, u .652573): largest ratio over the same weights; > 1 means gap < theta0");
    let (m, n, u, k) = (0.475561, 0.409791, 0.652573, 5000.0 / 11949.0);
    let c = (0..=400).map(|z| constant(z as f64 / 1000.0, u, m, k)).fold(f64::INFINITY, f64::min);
    let mut top = (0.0, [0.0; 3]);
    for i in 0..=10 {
        for j in 0..=10 - i {
            let l = [(10 - i - j) as f64 / 10.0, i as f64 / 10.0, j as f64 / 10.0];
            let r = (l[0] * m + l[1] * n + l[2] * n) / brute(l, c, c, eps, 32, 1000).max(1e-300);
            if r > top.0 {
                top = (r, l);
            }
        }
    }
    println!("  largest ratio {:.4} at {:?}", top.0, top.1);
}

/// Direct sum over the momenta (2 pi/L) Z_L^2 with a numerical q integral; second evaluation of the mode `volumes` of ym_glue1s_certify.
fn finite(path: &str) {
    let k = 5000.0 / 11949.0;
    let eps = (1.0f64 / 3.0).sqrt();
    let tanh = (1.0 - eps) / (1.0 + eps);
    let text = std::fs::read_to_string(path).unwrap();
    let rows: Vec<Vec<f64>> = text.lines().filter(|l| !l.starts_with('#')).map(|l| l.split_whitespace().map(|x| x.parse().unwrap()).collect()).collect();
    let roots = rows[0][0];
    let cosines: Vec<f64> = (0..4000).map(|j| (PI * (j as f64 + 0.5) / 4000.0).cos()).collect();
    for size in [4usize, 6, 8, 10, 12, 14, 16, 24] {
        let mut least = (f64::INFINITY, [0.0; 2]);
        for r in &rows[1..] {
            let h = 0.8975 / (roots * 2f64.powf(r[0]));
            let (low, l) = ([r[1] * h, r[2] * h], [r[3], r[4], r[5]]);
            let c = [constant(r[6] / 1000.0, low[0] + h, 0.25, k), constant(r[7] / 1000.0, low[1] + h, 0.25, k)];
            let mut b = 0.0;
            for i in 0..size {
                for j in 0..=i {
                    let s = (2.0 * PI * i as f64 / size as f64).cos() + (2.0 * PI * j as f64 / size as f64).cos();
                    let (space, w) = ((4.0 - 2.0 * s) / c[0], l[0] + l[1] * s / 2.0);
                    let b1 = (w + l[2] * eps).max(0.0) / (tanh * (space + 4.0 / c[1]));
                    let b2 = if i + j == 0 { f64::INFINITY } else { cosines.iter().map(|q| (w + l[2] * q).max(0.0) / (space + (2.0 - 2.0 * q) / c[1])).sum::<f64>() / 4000.0 };
                    b += if i == j { 1.0 } else { 2.0 } * b1.min(b2) / (size * size) as f64;
                }
            }
            let ratio = (l[0] + l[1] * low[0] * low[0] + l[2] * low[1] * low[1]) / 4.0 / b;
            if ratio < least.0 {
                least = (ratio, low);
            }
        }
        println!("  L = {size}: least left/right {:.5} at u >= {:?}", least.0, least.1);
    }
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let n = |i: usize| a[i].parse::<usize>().unwrap();
    match a.first().map(String::as_str) {
        Some("exact") => run_exact(),
        Some("mc") => monte_carlo(n(1), n(2), a[3].parse().unwrap(), n(4), n(5), n(6), n(7) as u64),
        Some("dual") => dual(),
        Some("finite") => finite(&a[1]),
        _ => eprintln!("usage: ym_glue1s_moments exact | mc <L> <T> <beta> <therm> <meas> <every> <seed> | dual"),
    }
}
