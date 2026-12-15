//! YM-R428c D2 review controls (Claude), written from the note at 01b85110.
//! (a) The XOR four-colouring of section 3: every elementary square of the periodic 4^3 slice
//!     must carry four distinct colours.
//! (b) The marked derivatives (6) and the overlap moments (7), by brute force on the theta graph
//!     (two vertices, three parallel bonds): a_k = (1/prod k_e!) sum over vertex matchings with no
//!     same-bond pair of 4^{components}. Compare [t^n] dZ/dz_e and the factorial second derivative
//!     with Z(u_e u_d + 2 Tr P_e R P_d R), and the second factorial overlap moment J of (7)
//!     with sum a_k a_l O(O-1); a variant without the diagonal terms must fail.

fn colour_check() {
    let l = 4usize;
    let u = [0u8, 2, 1];
    let d = |a: usize, b: usize| -> u8 { let (x, y) = (a.min(b), a.max(b)); match (x, y) { (0, 1) => 1, (0, 2) => 3, (1, 2) => 2, _ => unreachable!() } };
    let colour = |v: [usize; 3], a: usize| -> u8 { let mut c = u[a]; for i in 0..3 { if i != a && v[i] % 2 == 1 { c ^= d(a, i); } } c };
    let (mut squares, mut bad) = (0, 0);
    for x in 0..l { for y in 0..l { for z in 0..l { let v = [x, y, z];
        for a in 0..3 { for b in a + 1..3 {
            let mut va = v; va[a] = (va[a] + 1) % l; let mut vb = v; vb[b] = (vb[b] + 1) % l;
            let cs = [colour(v, a), colour(vb, a), colour(v, b), colour(va, b)];
            squares += 1;
            let distinct = (0..4).all(|i| (i + 1..4).all(|j| cs[i] != cs[j]));
            if !distinct { bad += 1; }
        } }
    } } }
    println!("colouring: {squares} squares on the 4^3 slice, {bad} with a repeated colour");
}

/// Short-distance counts of section 2 by brute force: for each square, the squares sharing exactly
/// one bond, sharing two or more, and sharing none; and whether any square other than P contains
/// two bonds of P.
fn square_counts() {
    let l = 4usize;
    let bond = |v: [usize; 3], a: usize| -> usize { a * 64 + v[0] + 4 * v[1] + 16 * v[2] };
    let mut sq: Vec<[usize; 4]> = Vec::new();
    for x in 0..l { for y in 0..l { for z in 0..l { let v = [x, y, z];
        for a in 0..3 { for b in a + 1..3 {
            let mut va = v; va[a] = (va[a] + 1) % l; let mut vb = v; vb[b] = (vb[b] + 1) % l;
            sq.push([bond(v, a), bond(vb, a), bond(v, b), bond(va, b)]);
        } }
    } } }
    let (mut one, mut two, mut none) = (0usize, 0usize, 0usize);
    for p in &sq { for q in &sq { if p == q { continue; }
        let shared = p.iter().filter(|e| q.contains(e)).count();
        match shared { 0 => none += 1, 1 => one += 1, _ => two += 1 }
    } }
    let mut per_bond = vec![0usize; 192];
    for p in &sq { for &e in p { per_bond[e] += 1; } }
    println!("square counts: {} squares; ordered pairs sharing one bond {one} (= {} per square), sharing two or more {two}, sharing none {none} (= {} per square); squares per bond min {} max {}",
        sq.len(), one / sq.len(), none / sq.len(), per_bond.iter().min().unwrap(), per_bond.iter().max().unwrap());
}

fn matchings(ends: &[usize]) -> Vec<Vec<(usize, usize)>> {
    if ends.is_empty() { return vec![vec![]]; }
    let mut out = Vec::new();
    for j in 1..ends.len() {
        if ends[0] / 100 == ends[j] / 100 { continue; }
        let rest: Vec<usize> = ends[1..].iter().enumerate().filter(|(i, _)| *i + 1 != j).map(|(_, &x)| x).collect();
        for mut m in matchings(&rest) { m.push((ends[0], ends[j])); out.push(m); }
    }
    out
}

fn weight(k: [usize; 3]) -> f64 {
    let codes: Vec<usize> = (0..3).flat_map(|e| (0..k[e]).map(move |s| 100 * e + s)).collect();
    if codes.len() % 2 == 1 { return 0.0; }
    let ms = matchings(&codes);
    let pos = |c: usize| codes.iter().position(|&x| x == c).unwrap();
    fn find(p: &mut Vec<usize>, i: usize) -> usize { if p[i] != i { let r = find(p, p[i]); p[i] = r; } p[i] }
    let mut sum = 0.0;
    for a in &ms { for c in &ms {
        let mut parent: Vec<usize> = (0..codes.len()).collect();
        for &(x, y) in a.iter().chain(c.iter()) { let (rx, ry) = (find(&mut parent, pos(x)), find(&mut parent, pos(y))); if rx != ry { parent[rx] = ry; } }
        let comps = (0..codes.len()).filter(|&i| find(&mut parent, i) == i).count();
        sum += 4f64.powi(comps as i32);
    } }
    let f = |n: usize| (1..=n).map(|i| i as f64).product::<f64>();
    sum / (f(k[0]) * f(k[1]) * f(k[2]))
}

type M6 = [[f64; 6]; 6];
fn mul(a: &M6, b: &M6) -> M6 { let mut c = [[0.0; 6]; 6]; for i in 0..6 { for j in 0..6 { for k in 0..6 { c[i][j] += a[i][k] * b[k][j]; } } } c }

fn main() {
    println!("YM-R428c D2 controls (Claude)");
    colour_check();
    square_counts();
    let nmax = 8usize;
    // brute-force labels by degree
    let mut labels: Vec<Vec<([usize; 3], f64)>> = vec![vec![]; nmax + 1];
    for n in 0..=nmax { for k0 in 0..=n { for k1 in 0..=n - k0 { let k = [k0, k1, n - k0 - k1]; let w = weight(k); if w != 0.0 { labels[n].push((k, w)); } } } }
    // determinant side: B on arcs idx(e,d) = 2e+d; successor of (e,d) is (f,1-d), f != e
    let idx = |e: usize, d: usize| 2 * e + d;
    let mut b: M6 = [[0.0; 6]; 6];
    for e in 0..3 { for d in 0..2 { for f in 0..3 { if f != e { b[idx(e, d)][idx(f, 1 - d)] = 1.0; } } } }
    let mut pw = vec![[[0.0; 6]; 6]; nmax + 1]; // B^j
    for i in 0..6 { pw[0][i][i] = 1.0; }
    for j in 1..=nmax { pw[j] = mul(&pw[j - 1], &b); }
    // Z series
    let mut logz = vec![0.0; nmax + 1];
    for n in 1..=nmax { logz[n] = 2.0 * (0..6).map(|i| pw[n][i][i]).sum::<f64>() / n as f64; }
    let mut z = vec![0.0; nmax + 1]; z[0] = 1.0;
    for n in 1..=nmax { z[n] = (1..=n).map(|k| k as f64 * logz[k] * z[n - k]).sum::<f64>() / n as f64; }
    let tr_pe = |m: &M6, e: usize| m[idx(e, 0)][idx(e, 0)] + m[idx(e, 1)][idx(e, 1)];
    // u_e(t) = 2 Tr P_e R, R = sum_{j>=1} B^j t^j
    let ue: Vec<Vec<f64>> = (0..3).map(|e| (0..=nmax).map(|j| if j == 0 { 0.0 } else { 2.0 * tr_pe(&pw[j], e) }).collect()).collect();
    // Tr(P_e R P_d R) coefficient at t^n: sum_{j+j'=n, j,j'>=1} sum_{a in e, c in d} (B^j)_{a c} (B^{j'})_{c a}
    let arcs = |e: usize| [idx(e, 0), idx(e, 1)];
    let mut worst: f64 = 0.0;
    for e in 0..3 { for dd in 0..3 {
        for n in 0..=nmax {
            // series product Z * (u_e u_d + 2 Tr P_e R P_d R) at t^n
            let mut rhs = 0.0;
            for p in 0..=n { let q = n - p;
                let mut inner = 0.0;
                for i in 0..=q { inner += ue[e][i] * ue[dd][q - i]; }
                for j in 1..q { let jp = q - j; for &a in &arcs(e) { for &c in &arcs(dd) { inner += 2.0 * pw[j][a][c] * pw[jp][c][a]; } } }
                rhs += z[p] * inner;
            }
            let lhs: f64 = labels[n].iter().map(|(k, w)| w * if e == dd { (k[e] * k[e].saturating_sub(1)) as f64 } else { (k[e] * k[dd]) as f64 }).sum();
            worst = worst.max((lhs - rhs).abs() / lhs.abs().max(1.0));
        }
    } }
    println!("marked second derivatives (6), all e,d and degrees 0..{nmax}: worst relative difference {worst:.2e}");
    // first derivative check
    let mut worst1: f64 = 0.0;
    for e in 0..3 { for n in 0..=nmax {
        let rhs: f64 = (0..=n).map(|p| z[p] * ue[e][n - p]).sum();
        let lhs: f64 = labels[n].iter().map(|(k, w)| w * k[e] as f64).sum();
        worst1 = worst1.max((lhs - rhs).abs() / lhs.abs().max(1.0));
    } }
    println!("marked first derivatives (6): worst relative difference {worst1:.2e}");
    // (7): J for degree pairs (n, m), brute force sum a_k a_l O(O-1) vs moment formula, and without diagonal terms
    let mom = |n: usize, e: usize, dd: usize| -> f64 { labels[n].iter().map(|(k, w)| w * if e == dd { (k[e] * k[e].saturating_sub(1)) as f64 } else { (k[e] * k[dd]) as f64 }).sum() };
    let first = |n: usize, e: usize| -> f64 { labels[n].iter().map(|(k, w)| w * k[e] as f64).sum() };
    for (n, m) in [(4usize, 4usize), (4, 6), (6, 6), (6, 8), (8, 8)] {
        let mut brute = 0.0; let mut brute_l = 0.0; let mut brute_t = 0.0;
        for (k, wk) in &labels[n] { for (l, wl) in &labels[m] {
            let o: usize = (0..3).map(|e| k[e] * l[e]).sum();
            brute += wk * wl * (o * o.saturating_sub(1)) as f64; brute_l += wk * wl * o as f64; brute_t += wk * wl;
        } }
        let mut j_formula = 0.0; let mut j_nodiag = 0.0; let mut l_formula = 0.0;
        for e in 0..3 { for dd in 0..3 { j_formula += mom(n, e, dd) * mom(m, e, dd); } j_formula += mom(n, e, e) * first(m, e) + first(n, e) * mom(m, e, e); l_formula += first(n, e) * first(m, e); }
        for e in 0..3 { for dd in 0..3 { j_nodiag += mom(n, e, dd) * mom(m, e, dd); } }
        let t_formula = z[n] * z[m];
        println!("degrees ({n},{m}): T {brute_t:.1} vs {t_formula:.1}; L {brute_l:.1} vs {l_formula:.1}; J brute {brute:.1}, formula (7) {j_formula:.1} {}, without diagonal terms {j_nodiag:.1} {}",
            if (brute - j_formula).abs() <= 1e-9 * brute.max(1.0) { "AGREE" } else { "DIFFER" },
            if (brute - j_nodiag).abs() <= 1e-9 * brute.max(1.0) { "agrees" } else { "fails (negative control)" });
    }
}
