// YM-R111: checks of the external field used in the note.
//
// The field lives on the bonds of the torus (Z/M)^2, M a multiple of 4, with values in the
// quaternion group Q8, and has period 4 in both directions. In the period cell it is trivial
// except on four horizontal bonds:
//     (0,0)-(1,0) -> i,   (3,0)-(4,0) -> i^{-1},   (1,2)-(2,2) -> j,   (2,2)-(3,2) -> j^{-1}.
// Equivalently: it is the extension, by the reflections in the lines x1 in 2Z and x2 in 2Z, of
// the field on {0,1,2}^2 that is trivial except for (0,0)-(1,0) -> i and (1,2)-(2,2) -> j.
//
// Checked here, with exact arithmetic in Q8 for 1 and 2:
//   1. the field has period 4 and is invariant under every reflection in a line x1 = a or
//      x2 = a with a even (the note uses a in 4Z only);
//   2. the plaquette holonomies; the block {0,...,4}^2 contains plaquettes with holonomy +-i and
//      with holonomy +-j, and its bonds with trivial field connect its 25 sites; the lengths of
//      the paths of trivial bonds used in the note for the explicit bound on the block energy;
//   3. the quadratic form of the block energy at the constant configuration S = e0, in the
//      directions transverse to e0, is positive definite (smallest eigenvalue printed);
//   4. the arithmetic of the explicit threshold of the note;
//   5. a numerical estimate (coordinate descent, not rigorous) of the smallest block energy on
//      configurations in which one spin has first component 1/2.
//
// Build and run:  rustc -O pinned_field.rs -o pinned_field && ./pinned_field > pinned_field.txt

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
struct Q {
    sign: i8, // +1 or -1
    axis: u8, // 0: 1, 1: i, 2: j, 3: k
}

const ONE: Q = Q { sign: 1, axis: 0 };
const QI: Q = Q { sign: 1, axis: 1 };
const QJ: Q = Q { sign: 1, axis: 2 };

fn mul(a: Q, b: Q) -> Q {
    let s = a.sign * b.sign;
    match (a.axis, b.axis) {
        (0, x) => Q { sign: s, axis: x },
        (x, 0) => Q { sign: s, axis: x },
        (x, y) if x == y => Q { sign: -s, axis: 0 },
        (1, 2) => Q { sign: s, axis: 3 },
        (2, 3) => Q { sign: s, axis: 1 },
        (3, 1) => Q { sign: s, axis: 2 },
        (2, 1) => Q { sign: -s, axis: 3 },
        (3, 2) => Q { sign: -s, axis: 1 },
        (1, 3) => Q { sign: -s, axis: 2 },
        _ => unreachable!(),
    }
}

fn inv(a: Q) -> Q {
    if a.axis == 0 { a } else { Q { sign: -a.sign, axis: a.axis } }
}

fn name(a: Q) -> String {
    let s = if a.sign > 0 { "+" } else { "-" };
    let c = ["1", "i", "j", "k"][a.axis as usize];
    format!("{}{}", s, c)
}

// Sign of the action of conjugation by a on the imaginary unit number c (1: i, 2: j, 3: k).
fn rot_sign(a: Q, c: usize) -> f64 {
    if a.axis == 0 || a.axis as usize == c { 1.0 } else { -1.0 }
}

fn fold(x: i64) -> i64 {
    [0, 1, 2, 1][x.rem_euclid(4) as usize]
}

// Field on {0,1,2}^2: horizontal bond from (a,b) to (a+1,b), a in {0,1}, b in {0,1,2}.
fn base_h(a: i64, b: i64) -> Q {
    if a == 0 && b == 0 { QI } else if a == 1 && b == 2 { QJ } else { ONE }
}

// Horizontal bond of the torus from (x,y) to (x+1,y).
fn h(x: i64, y: i64) -> Q {
    let (f0, f1) = (fold(x), fold(x + 1));
    if f0 < f1 { base_h(f0, fold(y)) } else { inv(base_h(f1, fold(y))) }
}

// Vertical bond of the torus from (x,y) to (x,y+1): trivial.
fn v(_x: i64, _y: i64) -> Q {
    ONE
}

// Holonomy of the plaquette with lower left corner (x,y): right, up, left, down.
fn holonomy(x: i64, y: i64) -> Q {
    mul(mul(mul(h(x, y), v(x + 1, y)), inv(h(x, y + 1))), inv(v(x, y)))
}

// The 40 bonds of the block {0,...,4}^2: (site, site, field, weight). Sites are numbered 5*y + x.
// The weight is 1/2 for the 16 bonds on the boundary of the block and 1 for the 24 others.
fn block_bonds() -> Vec<(usize, usize, Q, f64)> {
    let idx = |x: i64, y: i64| (5 * y + x) as usize;
    let mut bonds = Vec::new();
    for y in 0..5i64 {
        for x in 0..4i64 {
            let w = if y == 0 || y == 4 { 0.5 } else { 1.0 };
            bonds.push((idx(x, y), idx(x + 1, y), h(x, y), w));
        }
    }
    for y in 0..4i64 {
        for x in 0..5i64 {
            let w = if x == 0 || x == 4 { 0.5 } else { 1.0 };
            bonds.push((idx(x, y), idx(x, y + 1), v(x, y), w));
        }
    }
    bonds
}

// Jacobi eigenvalue iteration for a symmetric matrix; returns the sorted eigenvalues.
fn eigenvalues(mut a: Vec<Vec<f64>>) -> Vec<f64> {
    let n = a.len();
    for _sweep in 0..300 {
        let mut off = 0.0;
        for p in 0..n {
            for q in (p + 1)..n {
                off += a[p][q] * a[p][q];
            }
        }
        if off < 1e-30 {
            break;
        }
        for p in 0..n {
            for q in (p + 1)..n {
                if a[p][q].abs() < 1e-300 {
                    continue;
                }
                let theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
                let t = if theta == 0.0 {
                    1.0
                } else {
                    theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt())
                };
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for k in 0..n {
                    let akp = a[k][p];
                    let akq = a[k][q];
                    a[k][p] = c * akp - s * akq;
                    a[k][q] = s * akp + c * akq;
                }
                for k in 0..n {
                    let apk = a[p][k];
                    let aqk = a[q][k];
                    a[p][k] = c * apk - s * aqk;
                    a[q][k] = s * apk + c * aqk;
                }
            }
        }
    }
    let mut ev: Vec<f64> = (0..n).map(|i| a[i][i]).collect();
    ev.sort_by(|x, y| x.partial_cmp(y).unwrap());
    ev
}

// A small deterministic generator for the starting points of item 5.
struct Lcg(u64);
impl Lcg {
    fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        ((self.0 >> 11) as f64) / ((1u64 << 53) as f64)
    }
}

fn apply(b: Q, s: [f64; 4]) -> [f64; 4] {
    [s[0], rot_sign(b, 1) * s[1], rot_sign(b, 2) * s[2], rot_sign(b, 3) * s[3]]
}

fn block_energy(bonds: &[(usize, usize, Q, f64)], s: &[[f64; 4]]) -> f64 {
    let mut e = 0.0;
    for &(p, q, b, w) in bonds {
        let t = apply(b, s[q]);
        let dot: f64 = (0..4).map(|m| s[p][m] * t[m]).sum();
        e += w * (1.0 - dot);
    }
    e
}

fn main() {
    let mut all_ok = true;

    println!("YM-R111: the field on (Z/M)^2");
    println!();
    println!("Field on one period cell: horizontal bond h(x,y) from (x,y) to (x+1,y), x, y in 0..4.");
    for y in (0..4).rev() {
        let row: Vec<String> = (0..4).map(|x| name(h(x, y))).collect();
        println!("  y = {}   h: {}", y, row.join("  "));
    }
    println!("  all vertical bonds are trivial by definition");
    println!();

    // 1. Period and reflection invariance, on tori of side 4, 8, 16, 24.
    println!("1. Period 4 and invariance under the reflections in the lines x1 = a and x2 = a, a even");
    for &m in &[4i64, 8, 16, 24] {
        let mut ok = true;
        let mut count = 0;
        let mut a = 0;
        while a < m {
            for y in 0..m {
                for x in 0..m {
                    // reflection in x1 = a: the oriented bond (x,y)->(x+1,y) goes to
                    // (2a-x,y)->(2a-x-1,y), which is the bond h(2a-x-1,y) reversed
                    if inv(h(2 * a - x - 1, y)) != h(x, y) { ok = false; }
                    if v(2 * a - x, y) != v(x, y) { ok = false; }
                    // reflection in x2 = a
                    if h(x, 2 * a - y) != h(x, y) { ok = false; }
                    if inv(v(x, 2 * a - y - 1)) != v(x, y) { ok = false; }
                    count += 4;
                }
            }
            a += 2;
        }
        for y in 0..m {
            for x in 0..m {
                if h(x + 4, y) != h(x, y) || h(x, y + 4) != h(x, y) { ok = false; }
            }
        }
        println!("  M = {:2}: {} bond comparisons, period 4 and invariant: {}", m, count, ok);
        all_ok &= ok;
    }
    println!();

    // 2. Holonomies; the block {0,...,4}^2.
    println!("2. Plaquette holonomies on one period cell (lower left corner (x,y))");
    let mut has_i = false;
    let mut has_j = false;
    for y in (0..4).rev() {
        let row: Vec<String> = (0..4).map(|x| name(holonomy(x, y))).collect();
        println!("  y = {}   {}", y, row.join("  "));
        for x in 0..4 {
            let u = holonomy(x, y);
            if u.axis == 1 { has_i = true; }
            if u.axis == 2 { has_j = true; }
        }
    }
    let bonds = block_bonds();
    let nontrivial: Vec<String> = bonds
        .iter()
        .filter(|b| b.2.axis != 0)
        .map(|b| format!("({},{})-({},{}) {}", b.0 % 5, b.0 / 5, b.1 % 5, b.1 / 5, name(b.2)))
        .collect();
    println!("  block {{0,...,4}}^2: {} bonds, nontrivial: {}", bonds.len(), nontrivial.join("; "));
    // distances in the graph of trivial bonds, from the site (0,0)
    let mut dist = vec![usize::MAX; 25];
    dist[0] = 0;
    let mut changed = true;
    while changed {
        changed = false;
        for &(p, q, b, _) in &bonds {
            if b.axis != 0 { continue; }
            if dist[p] != usize::MAX && dist[p] + 1 < dist[q] { dist[q] = dist[p] + 1; changed = true; }
            if dist[q] != usize::MAX && dist[q] + 1 < dist[p] { dist[p] = dist[q] + 1; changed = true; }
        }
    }
    let connected = dist.iter().all(|&d| d != usize::MAX);
    let far = *dist.iter().max().unwrap();
    let idx = |x: usize, y: usize| 5 * y + x;
    println!("  trivial bonds connect the 25 sites: {}; largest distance from (0,0) along trivial bonds: {}", connected, far);
    println!(
        "  distances along trivial bonds from (0,0): to (1,0): {}, to (1,2): {}; from (1,2) to (2,2): 3 by (1,1),(2,1) (bonds checked below)",
        dist[idx(1, 0)], dist[idx(1, 2)]
    );
    let path_ok = v(1, 1) == ONE && h(1, 1) == ONE && v(2, 1) == ONE;
    println!("  bonds (1,1)-(1,2), (1,1)-(2,1), (2,1)-(2,2) trivial: {}", path_ok);
    let ok2 = has_i && has_j && connected && bonds.len() == 40 && far <= 8
        && dist[idx(1, 0)] == 3 && dist[idx(1, 2)] == 3 && path_ok;
    println!("  holonomy of axis i present: {}, of axis j present: {}", has_i, has_j);
    all_ok &= ok2;
    println!();

    // 3. Quadratic form of the block energy at S = e0 in the transverse directions.
    // E = sum_b w_b (1 - <S_x, Ad(b) S_y>); to second order in the transverse parts,
    // E = (1/2) sum_b w_b |v_x - R(b) v_y|^2, and R(b) is diagonal, so the form splits into three
    // forms on R^25, one for each imaginary unit.
    println!("3. Transverse quadratic form of the block energy at S = e0 (block {{0,...,4}}^2)");
    let mut global_min = f64::INFINITY;
    for c in 1..=3usize {
        let mut a = vec![vec![0.0f64; 25]; 25];
        for &(p, q, b, w) in &bonds {
            let r = rot_sign(b, c);
            a[p][p] += 0.5 * w;
            a[q][q] += 0.5 * w;
            a[p][q] -= 0.5 * w * r;
            a[q][p] -= 0.5 * w * r;
        }
        let ev = eigenvalues(a);
        let unit = ["", "i", "j", "k"][c];
        println!("  unit {}: smallest eigenvalue {:.6}, largest {:.6}", unit, ev[0], ev[24]);
        if ev[0] < global_min { global_min = ev[0]; }
    }
    println!("  smallest eigenvalue over the three units: {:.6}", global_min);
    all_ok &= global_min > 1e-6;
    println!();

    // 4. The arithmetic of the explicit threshold.
    // a = 8/(3 pi^3) bounds the measure of a cap of radius eps <= 1 from below by a eps^3.
    // w(kappa) = a^{-16} e^{64} kappa^{24} exp(-kappa delta), delta = 1/1436; needed: w <= 1/2144.
    println!("4. Arithmetic of the threshold");
    let pi = std::f64::consts::PI;
    let a = 8.0 / (3.0 * pi * pi * pi);
    let delta = 1.0 / 1436.0;
    let ln_w = |kappa: f64| -16.0 * a.ln() + 64.0 + 24.0 * kappa.ln() - kappa * delta;
    let target = -(2144.0f64).ln();
    println!("  a = {:.6}, 16 ln(1/a) = {:.4}, ln(1/2144) = {:.4}", a, -16.0 * a.ln(), target);
    for &kappa in &[6.0e5f64, 6.2e5, 6.3e5, 7.0e5, 1.0e6] {
        println!("  kappa = {:.2e}: ln w = {:+.3}  (needed: at most {:.3})", kappa, ln_w(kappa), target);
    }
    let ok4 = ln_w(6.3e5) <= target && 1.0 / 1436.0 - 24.0 / 6.3e5 > 0.0;
    println!("  ln w is decreasing for kappa > 24 * 1436 = {}; threshold 6.3e5 suffices: {}", 24 * 1436, ok4);
    // constants of the bound on the block energy
    let v_p_sq: f64 = 10.0 * 10.0 + 4.0 * 4.0;
    let v_z = v_p_sq.sqrt() + 16.0;
    println!("  constants of the energy bound: |v_p|^2 <= {} eps, |v_z| <= {:.4} sqrt(eps), |v_z|^2 <= {:.2} eps (718 used)", v_p_sq, v_z, v_z * v_z);
    all_ok &= ok4 && v_z * v_z <= 718.0;
    println!();

    // 5. Numerical estimate of the smallest block energy with one spin at first component 1/2.
    println!("5. Numerical estimate (coordinate descent, not rigorous): smallest block energy with c = 1/2 at one site");
    let mut nbrs: Vec<Vec<(usize, Q, f64)>> = vec![Vec::new(); 25];
    for &(p, q, b, w) in &bonds {
        nbrs[p].push((q, b, w));
        nbrs[q].push((p, b, w)); // Ad(b) is an involution for b in Q8
    }
    let mut rng = Lcg(20261210);
    let mut best = f64::INFINITY;
    let mut best_site = 0;
    let mut worst_of_sites = 0.0f64;
    for z0 in 0..25usize {
        let mut best_here = f64::INFINITY;
        for _start in 0..40 {
            let mut s = vec![[1.0f64, 0.0, 0.0, 0.0]; 25];
            // random direction for the transverse part of the constrained spin
            let mut d = [rng.next() - 0.5, rng.next() - 0.5, rng.next() - 0.5];
            let n = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt().max(1e-12);
            for m in 0..3 { d[m] /= n; }
            let r = (0.75f64).sqrt();
            s[z0] = [0.5, r * d[0], r * d[1], r * d[2]];
            for _sweep in 0..4000 {
                for x in 0..25usize {
                    let mut f = [0.0f64; 4];
                    for &(y, b, w) in &nbrs[x] {
                        let t = apply(b, s[y]);
                        for m in 0..4 { f[m] += w * t[m]; }
                    }
                    if x == z0 {
                        let n = (f[1] * f[1] + f[2] * f[2] + f[3] * f[3]).sqrt();
                        if n > 1e-14 {
                            s[x] = [0.5, r * f[1] / n, r * f[2] / n, r * f[3] / n];
                        }
                    } else {
                        let n = (f[0] * f[0] + f[1] * f[1] + f[2] * f[2] + f[3] * f[3]).sqrt();
                        if n > 1e-14 {
                            s[x] = [f[0] / n, f[1] / n, f[2] / n, f[3] / n];
                        }
                    }
                }
            }
            let e = block_energy(&bonds, &s);
            if e < best_here { best_here = e; }
        }
        if best_here < best { best = best_here; best_site = z0; }
        if best_here > worst_of_sites { worst_of_sites = best_here; }
    }
    println!(
        "  over the 25 sites and 40 starts each: smallest energy found {:.6} (site ({},{})); largest of the per-site minima {:.6}",
        best, best_site % 5, best_site / 5, worst_of_sites
    );
    println!("  rigorous lower bound used in the note for the same quantity: 1/1436 = {:.6}", delta);
    all_ok &= best > delta;
    println!();
    println!("{}", if all_ok { "ALL CHECKS PASSED" } else { "A CHECK FAILED" });
}
