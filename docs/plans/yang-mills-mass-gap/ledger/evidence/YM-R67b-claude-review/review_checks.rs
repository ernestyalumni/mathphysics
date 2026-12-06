//! Independent review checks for YM-R67b (parts A and B).
//!
//! Nothing here reuses the author's code or Rust/lattice-gauge. The SU(2) coefficients
//! rho_a = I_{a+1}(beta)/I_1(beta) come from the backward (Miller) recurrence for the
//! successive Bessel ratios, not from the power series or from quadrature.
use std::collections::HashSet;

// ---------------------------------------------------------------- SU(2) coefficients

/// rho_a for a = 0..=top, from r_{k-1} = 1/(2k/beta + r_k), r_k = I_{k+1}/I_k.
fn rho(beta: f64, top: usize) -> Vec<f64> {
    let start = 600usize;
    let mut ratio = vec![0.0f64; start + 1];
    for k in (1..=start).rev() {
        ratio[k - 1] = 1.0 / (2.0 * k as f64 / beta + ratio[k]);
    }
    // ratio[k] = I_{k+1}/I_k for k >= 0; rho_a = prod_{k=1}^{a} ratio[k].
    let mut out = vec![1.0f64; top + 1];
    for a in 1..=top {
        out[a] = out[a - 1] * ratio[a];
    }
    out
}

/// Haar quadrature for SU(2) class functions: nodes theta_j = j pi/(N+1),
/// weights 2 sin^2(theta_j)/(N+1); exact for polynomials in cos(theta) of degree < 2N.
fn class_nodes(n: usize) -> Vec<(f64, f64)> {
    (1..=n)
        .map(|j| {
            let theta = std::f64::consts::PI * j as f64 / (n + 1) as f64;
            (theta, 2.0 * theta.sin().powi(2) / (n + 1) as f64)
        })
        .collect()
}

fn chi(a: usize, theta: f64) -> f64 {
    ((a + 1) as f64 * theta).sin() / theta.sin()
}

// ---------------------------------------------------------------- symmetric eigenvalues

/// Cyclic Jacobi; returns eigenvalues in decreasing order.
fn eigenvalues(mut m: Vec<Vec<f64>>) -> Vec<f64> {
    let n = m.len();
    for _sweep in 0..100 {
        let mut off = 0.0;
        for i in 0..n {
            for j in 0..n {
                if i != j {
                    off += m[i][j] * m[i][j];
                }
            }
        }
        if off < 1e-300 {
            break;
        }
        for p in 0..n {
            for q in (p + 1)..n {
                if m[p][q].abs() < 1e-300 {
                    continue;
                }
                let theta = (m[q][q] - m[p][p]) / (2.0 * m[p][q]);
                let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
                let t = if theta == 0.0 { 1.0 } else { t };
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for k in 0..n {
                    let mkp = m[k][p];
                    let mkq = m[k][q];
                    m[k][p] = c * mkp - s * mkq;
                    m[k][q] = s * mkp + c * mkq;
                }
                for k in 0..n {
                    let mpk = m[p][k];
                    let mqk = m[q][k];
                    m[p][k] = c * mpk - s * mqk;
                    m[q][k] = s * mpk + c * mqk;
                }
            }
        }
    }
    let mut ev: Vec<f64> = (0..n).map(|i| m[i][i]).collect();
    ev.sort_by(|a, b| b.partial_cmp(a).unwrap());
    ev
}

// ---------------------------------------------------------------- A1: theta graph

fn theta_trace_ijk(rho: &[f64], m: i32) -> f64 {
    // (a,b,c) = (i+j, i+k, j+k), weight rho_a^3 rho_b rho_c^3.
    let top = rho.len() - 1;
    let mut z = 0.0;
    for i in 0..=top {
        for j in 0..=(top - i) {
            for k in 0..=(top - i.max(j)) {
                let (a, b, c) = (i + j, i + k, j + k);
                if a > top || b > top || c > top {
                    continue;
                }
                z += (rho[a].powi(3) * rho[b] * rho[c].powi(3)).powi(m);
            }
        }
    }
    z
}

fn part_a_theta() {
    println!("[A1] theta graph, temporal walls only: rho by Miller recurrence, (i,j,k) sum to label 80");
    // Trivalent and bivalent intertwiner dimensions from Haar quadrature of characters.
    let nodes = class_nodes(200);
    for a in 0..=12usize {
        for b in 0..=12usize {
            let two: f64 = nodes.iter().map(|&(t, w)| w * chi(a, t) * chi(b, t)).sum();
            assert!((two - if a == b { 1.0 } else { 0.0 }).abs() < 1e-12);
            for c in 0..=12usize {
                let three: f64 = nodes
                    .iter()
                    .map(|&(t, w)| w * chi(a, t) * chi(b, t) * chi(c, t))
                    .sum();
                let admissible = c >= a.abs_diff(b) && c <= a + b && (a + b + c) % 2 == 0;
                assert!((three - if admissible { 1.0 } else { 0.0 }).abs() < 1e-12);
            }
        }
    }
    println!("  intertwiner dimensions: bivalent delta_ab, trivalent triangle+parity (labels <= 12) ok");
    // Author's printed values (control.txt of f6e66a8), reduced_short and cost.
    let author = [
        (1.0, 2, 1.000022194570, 0.000044388402),
        (1.0, 3, 1.000000073758, 0.000000147517),
        (1.0, 4, 1.000000000245, 0.000000000491),
        (4.0, 2, 1.078180487450, 0.148036255346),
        (4.0, 3, 1.013748772679, 0.027223012191),
        (4.0, 4, 1.002516679255, 0.005023976829),
        (12.0, 2, 2.321776116986, 1.409853589337),
        (12.0, 3, 1.607163417209, 0.854780533341),
        (12.0, 4, 1.316282310505, 0.517136835017),
    ];
    let mut worst: f64 = 0.0;
    for &(beta, t, z_author, cost_author) in &author {
        let r = rho(beta, 80);
        let h = (-(1.5 / beta).asinh()).exp();
        for (a, &x) in r.iter().enumerate() {
            assert!(x <= h.powi(a as i32) * (1.0 + 1e-12), "rho_a <= h^a fails");
        }
        let z = theta_trace_ijk(&r, t);
        let z2 = theta_trace_ijk(&r, 2 * t);
        let cost = 2.0 * z.ln() - z2.ln();
        let upper = 1.0 / ((1.0 - h.powi(4 * t)).powi(2) * (1.0 - h.powi(6 * t)));
        assert!(z <= upper);
        worst = worst.max((z - z_author).abs()).max((cost - cost_author).abs());
        println!(
            "  beta={beta:>4} t={t} Z_t={z:.12} cost={cost:.12} strong-h upper={upper:.6}"
        );
    }
    assert!(worst < 2e-12);
    println!("  largest difference from the author's printed values: {worst:.2e}");
    // Tail constant: 3*34^2*q^2/(1-(6/35)^2) with q = 6^33/34!.
    let log_q = 33.0 * 6f64.ln() - (1..=34).map(|k| (k as f64).ln()).sum::<f64>();
    let tail = 3.0 * 34.0 * 34.0 * (2.0 * log_q).exp() / (1.0 - (6.0f64 / 35.0).powi(2));
    assert!(tail < 1e-22);
    // The other two path sums: sum_b rho_b^m <= 33 + tail < 34 for beta <= 12, m >= 2.
    let r12 = rho(12.0, 200);
    let s: f64 = r12.iter().map(|x| x * x).sum();
    assert!(s < 34.0);
    println!("  omitted-label tail constant = {tail:.3e} (< 1e-22); sum_b rho_b(12)^2 = {s:.4} (< 34)");
}

// ---------------------------------------------------------------- A2: Z2 two squares

fn z2_matrix(u: f64, v: f64) -> Vec<Vec<f64>> {
    let len = [0, 4, 4, 6];
    (0..4)
        .map(|f| {
            (0..4)
                .map(|g| {
                    let c = v.powi(((f ^ g) as u32).count_ones() as i32);
                    u.powi(len[f] / 2) * c * u.powi(len[g] / 2)
                })
                .collect()
        })
        .collect()
}

fn part_a_z2() {
    println!("[A2] Z2 two squares: exact integer trace route and the min-max bound");
    // Integer route: 576^m Zhat_m = Tr[(64 D)(9 C)]^m at u=1/2, v=cap/3; author numerators are 1152^m Zhat_m.
    let author: [(u128, u32, u128); 10] = [
        (0, 2, 1337796),
        (0, 3, 1529576136),
        (0, 4, 1761258879504),
        (0, 6, 2337302514569772096),
        (0, 8, 3101843147926366571675904),
        (1, 2, 1375876),
        (1, 3, 1598932872),
        (1, 4, 1868852966416),
        (1, 6, 2554757191803648064),
        (1, 8, 3492470959609715319275776),
    ];
    for &(cap, m, numer) in &author {
        // 64 D = diag(64, 4, 4, 1) for u = 1/2; 9 C has entries 3 or cap per flux bit.
        let d = [64u128, 4, 4, 1];
        let mat: [[u128; 4]; 4] = std::array::from_fn(|f| {
            std::array::from_fn(|g| {
                let x = if (f ^ g) & 1 == 0 { 3 } else { cap };
                let y = if (f ^ g) & 2 == 0 { 3 } else { cap };
                d[f] * x * y
            })
        });
        let mut p = mat;
        for _ in 1..m {
            p = std::array::from_fn(|i| std::array::from_fn(|j| (0..4).map(|k| p[i][k] * mat[k][j]).sum()));
        }
        let tr: u128 = (0..4).map(|i| p[i][i]).sum();
        assert_eq!(tr * 2u128.pow(m), numer, "cap={cap} m={m}");
    }
    println!("  Tr[(64D)(9C)]^m * 2^m equals the author's surface numerators (10 rows) ok");
    // min-max inequality s_m <= (1+v)^{2m}(2u^{4m}+u^{6m}) on a grid.
    let mut tight: f64 = 0.0;
    for ui in 1..=9 {
        let u = ui as f64 / 10.0;
        for vi in 0..=9 {
            let v = vi as f64 / 10.0;
            let ev = eigenvalues(z2_matrix(u, v));
            assert!(ev[0] >= 1.0 - 1e-12);
            for m in 1..=8 {
                let s: f64 = ev[1..].iter().map(|x| (x / ev[0]).powi(m)).sum();
                let bound = (1.0 + v).powi(2 * m) * (2.0 * u.powi(4 * m) + u.powi(6 * m));
                assert!(s <= bound * (1.0 + 1e-10) + 1e-300);
                if bound > 0.0 {
                    tight = tight.max(s / bound);
                }
            }
        }
    }
    println!("  s_m <= (1+v)^(2m)(2u^(4m)+u^(6m)) on u,v in tenths, m=1..8 ok; max ratio {tight:.4}");
}

// ---------------------------------------------------------------- A3/B: single plaquette tube

/// Physical transfer on one spatial square (four links, four temporal walls at beta, one
/// spatial plaquette at gamma), in the orthonormal character basis of the holonomy.
fn plaquette_tube(beta: f64, gamma: f64, top: usize) -> (Vec<f64>, Vec<Vec<f64>>) {
    let r = rho(beta, top);
    let b: Vec<f64> = r.iter().map(|x| x.powi(4)).collect();
    let nodes = class_nodes(400);
    let v: Vec<Vec<f64>> = (0..=top)
        .map(|a| {
            (0..=top)
                .map(|c| {
                    nodes
                        .iter()
                        .map(|&(t, w)| w * (gamma * t.cos()).exp() * chi(a, t) * chi(c, t))
                        .sum()
                })
                .collect()
        })
        .collect();
    let t: Vec<Vec<f64>> = (0..=top)
        .map(|a| (0..=top).map(|c| b[a].sqrt() * v[a][c] * b[c].sqrt()).collect())
        .collect();
    (b, t)
}

fn part_a_operator() {
    println!("[A3] magnetic comparison on one spatial square (F=1), continuous SU(2), labels <= 60");
    for &beta in &[1.0, 2.0, 5.0] {
        for &gamma in &[0.1, 1.0, 3.0, 10.0] {
            let (b, t) = plaquette_tube(beta, gamma, 60);
            let ev = eigenvalues(t.clone());
            let mean_v = t[0][0] / b[0];
            // lambda_0(T) >= int V >= 1 and lambda_j(T) <= e^{gamma} lambda_j(B).
            assert!(mean_v >= 1.0 && ev[0] >= mean_v * (1.0 - 1e-12));
            let mut bs = b.clone();
            bs.sort_by(|x, y| y.partial_cmp(x).unwrap());
            for j in 0..ev.len() {
                assert!(ev[j] <= gamma.exp() * bs[j] * (1.0 + 1e-9) + 1e-300);
            }
            for &tt in &[2, 4, 8] {
                let s: f64 = ev[1..].iter().map(|x| (x / ev[0]).powi(tt)).sum();
                let excited: f64 = bs[1..].iter().map(|x| x.powi(tt)).sum();
                let bound = (tt as f64 * gamma).exp() * excited;
                assert!(s <= bound * (1.0 + 1e-9));
                if tt == 4 {
                    println!(
                        "  beta={beta} gamma={gamma:>4}: lambda0={:.6} >= int V={mean_v:.6}; s_4={s:.3e} <= e^(4 gamma)(Tr B^4-1)={bound:.3e}",
                        ev[0]
                    );
                }
            }
        }
    }
}

fn part_b_plaquette() {
    println!("[B1] continuous SU(2), one spatial square: exact log M_n and averaged variance vs the bridge bounds");
    let top = 60;
    for &(beta, ns) in &[(1.0, [4usize, 8, 16]), (2.0, [8, 16, 32]), (5.0, [32, 48, 64])] {
        let r = rho(beta, top);
        let eps = |m: usize| -> f64 {
            (1..=top).map(|a| ((a + 1) * (a + 1)) as f64 * r[a].powi(m as i32)).sum()
        };
        let h = r[1].powi(4);
        for &n in &ns {
            let en = eps(n);
            assert!(en < 1.0);
            let bn = n as f64
                * ((1.0 + h) / (4.0 * (1.0 - h)) + n as f64 * ((1.0 + eps((n + 1) / 2)).powi(4) - 1.0))
                / (1.0 - en).powi(4);
            // Exact averaged two-time function from the character basis: X = cos(theta).
            let b: Vec<f64> = r.iter().map(|x| x.powi(4)).collect();
            let z0: f64 = b.iter().map(|x| x.powi(n as i32)).sum();
            let mut var = 0.0;
            for k in 0..n {
                let mut c = 0.0;
                for a in 0..top {
                    // X_{a,a+1} = X_{a+1,a} = 1/2
                    c += 0.25
                        * (b[a].powi((n - k) as i32) * b[a + 1].powi(k as i32)
                            + b[a + 1].powi((n - k) as i32) * b[a].powi(k as i32));
                }
                var += c / z0;
            }
            var *= n as f64;
            assert!(var <= bn);
            for &gamma in &[0.01, 0.1, 0.5] {
                let (_, t) = plaquette_tube(beta, gamma, top);
                let ev = eigenvalues(t);
                let zg: f64 = ev.iter().map(|x| x.powi(n as i32)).sum();
                let log_m = (zg / z0).ln();
                let bound = 2.0 * gamma * gamma * (4.0 * gamma * n as f64).exp() * bn;
                assert!(log_m >= -1e-12 && log_m <= bound);
                if gamma == 0.1 {
                    println!(
                        "  beta={beta} n={n:>2}: E[Y^2]={var:.4} <= B_n={bn:.4}; gamma=0.1: log M_n={log_m:.4e} <= {bound:.3e}"
                    );
                }
            }
        }
    }
}

// ---------------------------------------------------------------- B2: Z2 two squares interpolation

fn part_b_z2() {
    println!("[B2] Z2 two squares (shared edge in two plaquettes): exact log M_n vs 2 F gamma^2 e^(4 gamma n) B_n");
    let mut worst: f64 = 0.0;
    for &u in &[0.3f64, 0.5, 0.7] {
        for &n in &[4usize, 8, 16] {
            let eps = |m: usize| u.powi(m as i32);
            let h: f64 = u.powi(4);
            if eps(n) >= 1.0 {
                continue;
            }
            // Z2 analogue: E f^2 = 1 instead of 1/4.
            let bn = n as f64
                * ((1.0 + h) / (1.0 - h) + n as f64 * ((1.0 + eps((n + 1) / 2)).powi(4) - 1.0))
                / (1.0 - eps(n)).powi(4);
            let z0: f64 = eigenvalues(z2_matrix(u, 0.0)).iter().map(|x| x.powi(n as i32)).sum();
            for &gamma in &[0.01f64, 0.05, 0.2, 1.0] {
                let v = (gamma as f64).tanh();
                let zg: f64 = eigenvalues(z2_matrix(u, v)).iter().map(|x| x.powi(n as i32)).sum();
                let log_m = 2.0 * n as f64 * (gamma as f64).cosh().ln() + (zg / z0).ln();
                let bound = 2.0 * 2.0 * gamma * gamma * (4.0 * gamma * n as f64).exp() * bn;
                assert!(log_m >= -1e-12 && log_m <= bound, "u={u} n={n} gamma={gamma}");
                worst = worst.max(log_m / bound);
            }
        }
    }
    println!("  all rows ok; largest ratio log M_n / bound = {worst:.4}");
}

// ---------------------------------------------------------------- A4: lattice animals

fn edges_of(side: usize) -> Vec<(usize, usize)> {
    let idx = |x: usize, y: usize, z: usize| x + side * (y + side * z);
    let mut e = Vec::new();
    for z in 0..side {
        for y in 0..side {
            for x in 0..side {
                let v = idx(x, y, z);
                e.push((v, idx((x + 1) % side, y, z)));
                e.push((v, idx(x, (y + 1) % side, z)));
                e.push((v, idx(x, y, (z + 1) % side)));
            }
        }
    }
    e
}

fn part_a_animals(side: usize, kmax: usize) {
    println!("[A4] connected edge sets containing a fixed vertex, periodic side {side}");
    let edges = edges_of(side);
    let nv = side * side * side;
    let mut incident = vec![Vec::new(); nv];
    for (i, &(a, b)) in edges.iter().enumerate() {
        incident[a].push(i as u16);
        incident[b].push(i as u16);
    }
    for list in &incident {
        assert_eq!(list.len(), 6);
    }
    let mut layer: HashSet<Vec<u16>> = incident[0].iter().map(|&e| vec![e]).collect();
    for k in 1..=kmax {
        // Count, and count supports with every vertex of degree >= 2 (Gauss-law admissible).
        let mut admissible = 0usize;
        for set in &layer {
            let mut deg = std::collections::HashMap::new();
            for &e in set {
                let (a, b) = edges[e as usize];
                *deg.entry(a).or_insert(0) += 1;
                *deg.entry(b).or_insert(0) += 1;
            }
            if deg.values().all(|&d| d >= 2) {
                admissible += 1;
            }
        }
        let bound = 36f64.powi(k as i32);
        assert!((layer.len() as f64) <= bound);
        if k < 4 {
            assert_eq!(admissible, 0);
        }
        println!(
            "  k={k}: rooted connected sets {:>8} (36^k = {bound:.3e}); with min degree >= 2: {admissible}",
            layer.len()
        );
        if k == kmax {
            break;
        }
        let mut next = HashSet::new();
        for set in &layer {
            let mut verts: Vec<usize> = Vec::new();
            for &e in set {
                verts.push(edges[e as usize].0);
                verts.push(edges[e as usize].1);
            }
            for &v in &verts {
                for &e in &incident[v] {
                    if !set.contains(&e) {
                        let mut s = set.clone();
                        s.push(e);
                        s.sort_unstable();
                        next.insert(s);
                    }
                }
            }
        }
        layer = next;
    }
}

// ---------------------------------------------------------------- finite examples

fn finite_examples() {
    println!("[A5/B3] t=128, beta=5 examples: exact integer chains and actual values");
    // Part A chain: kappa < 2^-34 at gamma = 1/(4F).
    assert!(26 * 100 < 51 * 51); // sqrt(26) < 5.1, so exp(-asinh(1/5)) = (sqrt(26)-1)/5 < 41/50
    assert!(4 * 41u128.pow(7) < 50u128.pow(7)); // (41/50)^7 < 1/4
    assert!(126 <= 128); // y < (1/4)^18 = 2^-36
    // z/y = (4-3y+y^2)/(1-y)^3 <= 4*32^3/31^3 < 5 for y <= 1/32
    assert!(4 * 32u128.pow(3) < 5 * 31u128.pow(3));
    assert!(36 * 5 < 256); // 36 z < 2^-28
    // A = N (36z)^4/(1-36z) < 2^24 2^-112 (1 + 2^-27) < 2^-87
    // e^32 < 3^32 < 2^51; s_t < 2^51 * 2A < 2^-35; kappa <= 2 s_t < 2^-34.
    assert!(3u128.pow(32) < 1u128 << 51);
    // Part B chain at gamma = 2^-21: kappa < 2^-85 + 3/256 < 1/80.
    assert!(2 * 41u128.pow(4) < 50u128.pow(4)); // rho_1^4 < 1/2
    // eps_64 < 5 * 2^-18 < 2^-15; t((1+eps)^4 - 1) < 128 * 5 * 2^-15 < 1/32
    assert!(128 * 5 < 1 << 10);
    // (1 - 2^-33)^-4 < (256/255)^4 < 33/32
    assert!(32 * 256u128.pow(4) < 33 * 255u128.pow(4));
    // B_t/t < (3/4 + 1/32)(33/32) = 825/1024 < 1
    assert!(25 * 33 < 32 * 32);
    // 8 F t gamma^2 = 8 * 3 * 2^31 * 2^-42 = 3/256, and 3/256 + 2^-85 < 1/80
    assert!(8 * 3 * (1u128 << 31) == 3 * (1u128 << 34) && 3 * 80 < 256);
    // Actual values with the strong exponent and the true rho_1.
    let beta: f64 = 5.0;
    let t = 128.0f64;
    let n_sites = 256f64.powi(3);
    let f = 3.0 * n_sites;
    let alpha = (1.5 / beta).asinh();
    let y = (-t * alpha).exp();
    // z = (1+y)/(1-y)^3 - 1 written without cancellation.
    let z = y * (4.0 - 3.0 * y + y * y) / (1.0 - y).powi(3);
    let a_exp = n_sites * (36.0 * z).powi(4) / (1.0 - 36.0 * z);
    let gamma_a = 1.0 / (4.0 * f);
    let s_a = (t * gamma_a * f).exp() * a_exp.exp_m1();
    println!(
        "  part A, gamma=1/(4F)={gamma_a:.3e}: y={y:.3e}, z={z:.3e}, A={a_exp:.3e}, s_t bound={s_a:.3e} (claimed < 2^-35={:.3e})",
        2f64.powi(-35)
    );
    assert!(s_a > 0.0 && s_a < 2f64.powi(-35));
    let r = rho(beta, 200);
    let eps = |m: usize| -> f64 { (1..=200).map(|a| ((a + 1) * (a + 1)) as f64 * r[a].powi(m as i32)).sum() };
    let h = r[1].powi(4);
    let n = 128usize;
    let bn = n as f64 * ((1.0 + h) / (4.0 * (1.0 - h)) + n as f64 * ((1.0 + eps(64)).powi(4) - 1.0))
        / (1.0 - eps(128)).powi(4);
    let gamma_b = 2f64.powi(-21);
    let corr = 4.0 * f * gamma_b * gamma_b * (4.0 * gamma_b * t).exp() * bn;
    println!(
        "  part B, gamma=2^-21: rho_1={:.6}, h={h:.6}, eps_64={:.3e}, B_t/t={:.4}, magnetic term={corr:.6} (< 3/256={:.6})",
        r[1],
        eps(64),
        bn / t,
        3.0 / 256.0
    );
    assert!(corr < 3.0 / 256.0);
    println!("  integer chains of both examples ok");
}

// ---------------------------------------------------------------- asymptotic windows

fn windows() {
    println!("[A6/B4] growth of the sufficient conditions along beta = log t");
    println!("  log2 t | A: 4t alpha - t gamma F - log N at gamma=c/(beta t^3), c=0.2 / c=0.3 | B: gamma_B (bound=1/160) | gamma_B * F | gamma_A=0.2/(beta t^3)");
    for k in [7, 10, 14, 20, 30] {
        let t = 2f64.powi(k);
        let beta = t.ln();
        let alpha = (1.5 / beta).asinh();
        let n_sites = (2.0 * t).powi(3);
        let f = 3.0 * n_sites;
        let d = |c: f64| 4.0 * t * alpha - t * (c / (beta * t.powi(3))) * f - n_sites.ln();
        // Part B: B_t ~ t (1+h)/(4(1-h)) with h = rho_1^4; neglect eps (tiny here).
        let r = rho(beta, 4);
        let h = r[1].powi(4);
        let bt = t * (1.0 + h) / (4.0 * (1.0 - h));
        let gamma_b = (1.0 / (160.0 * 4.0 * f * bt)).sqrt();
        println!(
            "  {k:>6} | {:>12.3} / {:>12.3} | {gamma_b:.3e} | {:.3e} | {:.3e}",
            d(0.2),
            d(0.3),
            gamma_b * f,
            0.2 / (beta * t.powi(3))
        );
    }
}

fn main() {
    part_a_theta();
    part_a_z2();
    part_a_operator();
    part_a_animals(4, 7);
    part_a_animals(6, 6);
    finite_examples();
    part_b_plaquette();
    part_b_z2();
    windows();
}
