//! YM-R428d (Claude): an independent replay of the YM-R428c D sufficient bounds D0 and D1 on the
//! spatial side-four slice, written from the note (pin a068e134) without the producer's or the
//! independent reader's code. Binary64 is ample here: the endpoint margins are about two percent.
//!
//! Majorant mass by Ihara–Bass on the 6-regular torus with a Z2 seam mask w:
//!   Z*_w = det(I - xB_w)^{-2},  det(I - xB_w) = (1-x^2)^{E-V} prod_k (1 - x lambda_k(w) + 5 x^2),
//!   lambda_k(w) = sum_i 2 cos((2 pi k_i + pi w_i)/L).
//! Flux masses F_f = (1/8) sum_w (-1)^{w.f} Z*_w - [f=0];  degree sums H_f = x dF_f/dx.

const L: usize = 4;

fn h(b: f64) -> f64 { b * (48.0 + b * b) / (192.0 + 12.0 * b * b) }

/// log det(I - x B_w) and its x-derivative.
fn logdet(x: f64, w: [usize; 3]) -> (f64, f64) {
    let v = (L * L * L) as f64;
    let e = 3.0 * v;
    let mut ld = (e - v) * (1.0 - x * x).ln();
    let mut d = (e - v) * (-2.0 * x) / (1.0 - x * x);
    for k0 in 0..L { for k1 in 0..L { for k2 in 0..L {
        let k = [k0, k1, k2];
        let lam: f64 = (0..3).map(|i| 2.0 * ((2.0 * std::f64::consts::PI * k[i] as f64 + std::f64::consts::PI * w[i] as f64) / L as f64).cos()).sum();
        let p = 1.0 - x * lam + 5.0 * x * x;
        assert!(p > 0.0);
        ld += p.ln();
        d += (-lam + 10.0 * x) / p;
    } } }
    (ld, d)
}

/// Flux masses F_f and degree sums H_f for the eight sectors f (bit order f0 + 2 f1 + 4 f2).
fn flux_masses(x: f64) -> ([f64; 8], [f64; 8]) {
    let mut zw = [0.0; 8];
    let mut hw = [0.0; 8];
    for m in 0..8 {
        let w = [m & 1, (m >> 1) & 1, (m >> 2) & 1];
        let (ld, d) = logdet(x, w);
        let z = (-2.0 * ld).exp();
        zw[m] = z;
        hw[m] = x * (-2.0 * d) * z; // x dZ/dx
    }
    let mut f = [0.0; 8];
    let mut hf = [0.0; 8];
    for fl in 0..8usize {
        for m in 0..8usize {
            let sign = if ((fl & m).count_ones()) % 2 == 0 { 1.0 } else { -1.0 };
            f[fl] += sign * zw[m] / 8.0;
            hf[fl] += sign * hw[m] / 8.0;
        }
    }
    f[0] -= 1.0; // remove the empty label
    (f, hf)
}

/// Equation (6).
fn u_bound(t: f64, fx: f64, fy: f64, hx: f64, hy: f64, e: f64, r: f64, extra_j_cap: f64) -> f64 {
    if fx == 0.0 || fy == 0.0 || t == 0.0 { return 0.0; }
    let b0 = t.min((hx * fy + fx * hy + 12.0 * fx * fy) / e);
    let j0 = b0.min(hx * fy / e).min(fx * hy / e).min(extra_j_cap);
    (t - b0) * r.powi(4) + (b0 - j0) * r * r + j0
}

fn d0(beta: f64) -> f64 {
    let x = h(beta);
    let r = h(4.0 * beta);
    let e = 3.0 * (L * L * L) as f64;
    let (f, hf) = flux_masses(x);
    let ft: f64 = f.iter().sum();
    let ht: f64 = hf.iter().sum();
    2.0 * u_bound(ft * ft, ft, ft, ht, ht, e, r, f64::INFINITY)
}

fn d1(beta: f64) -> f64 {
    let x = h(beta);
    let r = h(4.0 * beta);
    let u = r * 4.0 * beta / 6.0;
    let e = 3.0 * (L * L * L) as f64;
    let (f, hf) = flux_masses(x);
    // Low family on side four: 192 squares (flux 0), 16 straight winding cycles per direction (flux e_i).
    let mc = 4.0 * x.powi(4);
    let mut flow = [0.0; 8];
    flow[0] = 192.0 * mc;
    for i in 0..3 { flow[1 << i] = 16.0 * mc; }
    let hlow: Vec<f64> = flow.iter().map(|v| 4.0 * v).collect();
    // Coefficientwise these differences are nonnegative; in binary64 they can round slightly below
    // zero at small coupling, where both terms are tiny. Clamp, after checking the size of the error.
    let fhigh: Vec<f64> = (0..8).map(|k| { let v = f[k] - flow[k]; assert!(v > -1e-12); v.max(0.0) }).collect();
    let hhigh: Vec<f64> = (0..8).map(|k| { let v = hf[k] - hlow[k]; assert!(v > -1e-12); v.max(0.0) }).collect();
    let (fl, hl, fh, hh): (f64, f64, f64, f64) = (flow.iter().sum(), hlow.iter().sum(), fhigh.iter().sum(), hhigh.iter().sum());
    // Low-low, equation (7) and the side-four table.
    let asq = x.powi(4) * (1.0 + 3.0 * u);
    let awd = x.powi(4) * (1.0 + 3.0 * u.powi(4));
    let ll = 192.0 * asq * asq
        + 36672.0 * (asq * asq).min(mc * mc * r.powi(4))
        + 48.0 * awd * awd
        + 192.0 * (awd * awd).min(mc * mc * r.powi(8))
        + 528.0 * (awd * awd).min(mc * mc * r.powi(16));
    let t_lh: f64 = (0..8).map(|k| flow[k] * fhigh[k]).sum();
    let t_hh: f64 = (0..8).map(|k| fhigh[k] * fhigh[k]).sum();
    let ulh = u_bound(t_lh, fl, fh, hl, hh, e, r, mc * fh);
    let uhh = u_bound(t_hh, fh, fh, hh, hh, e, r, f64::INFINITY);
    2.0 * (ll + 2.0 * ulh + uhh)
}

/// Adversarial control of equation (4) on the theta graph: two vertices v, w joined by three
/// parallel bonds. Brute force: sum over labels k (strands per bond) of
/// (1/prod k_e!) sum over pairs of vertex matchings with no two ends of one bond paired at a vertex,
/// weight 4^{components}; compare with [x^n] det(I - xB)^{-2} for the non-backtracking matrix B.
fn theta_control(max_n: usize, exclude_same_bond: bool) {
    // matchings of a list of strand ends (labelled by their bond) with no same-bond pair
    fn matchings(ends: &[usize], excl: bool) -> Vec<Vec<(usize, usize)>> {
        if ends.is_empty() { return vec![vec![]]; }
        let mut out = Vec::new();
        for j in 1..ends.len() {
            if excl && ends[0] / 100 == ends[j] / 100 { continue; } // same bond (bond id = code / 100)
            let rest: Vec<usize> = ends[1..].iter().enumerate().filter(|(i, _)| *i + 1 != j).map(|(_, &x)| x).collect();
            for mut m in matchings(&rest, excl) { m.push((ends[0], ends[j])); out.push(m); }
        }
        out
    }
    // series of det(I - xB)^{-2} by exp(sum 2 tr(B^n) x^n / n)
    // oriented bonds: (e, dir) for e in 0..3, dir 0: v->w, 1: w->v; the successor of (e, d) is any (f, 1-d), f != e.
    let idx = |e: usize, d: usize| 2 * e + d;
    let mut b = [[0f64; 6]; 6];
    for e in 0..3 { for d in 0..2 { for f in 0..3 { if f != e { b[idx(e, d)][idx(f, 1 - d)] = 1.0; } } } }
    let mut p = b;
    let mut logz = vec![0f64; max_n + 1];
    for n in 1..=max_n {
        let tr: f64 = (0..6).map(|i| p[i][i]).sum();
        logz[n] = 2.0 * tr / n as f64;
        let mut q = [[0f64; 6]; 6];
        for i in 0..6 { for j in 0..6 { for k in 0..6 { q[i][j] += p[i][k] * b[k][j]; } } }
        p = q;
    }
    let mut z = vec![0f64; max_n + 1];
    z[0] = 1.0;
    for n in 1..=max_n { // z' = (logz)' z
        let s: f64 = (1..=n).map(|k| k as f64 * logz[k] * z[n - k]).sum();
        z[n] = s / n as f64;
    }
    let fact = |k: usize| (1..=k).map(|i| i as f64).product::<f64>();
    for n in 1..=max_n {
        let mut brute = 0.0;
        for k0 in 0..=n { for k1 in 0..=n - k0 { let k2 = n - k0 - k1; let k = [k0, k1, k2];
            // strand s of bond e has code 100*e + s; its v-end and w-end are both labelled by the code
            let codes: Vec<usize> = (0..3).flat_map(|e| (0..k[e]).map(move |s| 100 * e + s)).collect();
            if codes.len() % 2 == 1 { continue; }
            let mv = matchings(&codes, exclude_same_bond);
            let mw = matchings(&codes, exclude_same_bond);
            let mut sum = 0.0;
            for a in &mv { for c in &mw {
                // components: strands are nodes; each pair at v and at w is an edge; count cycles
                let pos = |code: usize| codes.iter().position(|&x| x == code).unwrap();
                let mut parent: Vec<usize> = (0..codes.len()).collect();
                fn find(p: &mut Vec<usize>, i: usize) -> usize { if p[i] != i { let r = find(p, p[i]); p[i] = r; } p[i] }
                for &(x, y) in a.iter().chain(c.iter()) { let (rx, ry) = (find(&mut parent, pos(x)), find(&mut parent, pos(y))); if rx != ry { parent[rx] = ry; } }
                let comps = (0..codes.len()).filter(|&i| find(&mut parent, i) == i).count();
                sum += 4f64.powi(comps as i32);
            } }
            brute += sum / (fact(k0) * fact(k1) * fact(k2));
        } }
        println!("theta control (same-bond pairs {}) n={n}: brute force {brute:.6}  [x^n] det(I-xB)^-2 {:.6}  {}", if exclude_same_bond { "excluded" } else { "ALLOWED, negative control" }, z[n], if (brute - z[n]).abs() <= 1e-9 * z[n].max(1.0) { "AGREE" } else { "DIFFER" });
    }
}

fn main() {
    println!("YM-R428d independent replay of D0/D1 at L=4 (Claude; written from the note at a068e134)");
    theta_control(8, true);
    theta_control(6, false);
    let claims: [(&str, f64, f64, f64, f64, f64); 4] = [
        ("D0 1/80", 1.0 / 80.0, 0.491, 0.012269714952071, 0.492, 0.012572286053971),
        ("D0 1/45", 1.0 / 45.0, 0.515, 0.021990020338020, 0.516, 0.022530714427515),
        ("D1 1/80", 1.0 / 80.0, 0.523, 0.012382163456565, 0.524, 0.012709682892010),
        ("D1 1/45", 1.0 / 45.0, 0.545, 0.021956661723606, 0.546, 0.022535047871947),
    ];
    for (name, thr, b_pass, v_pass, b_next, v_next) in claims {
        let f = if name.starts_with("D0") { d0 } else { d1 };
        let (a, b) = (f(b_pass), f(b_next));
        println!("{name}: beta {b_pass}: {a:.15} (note {v_pass:.15}, rel diff {:.1e}) pass={}; beta {b_next}: {b:.15} (note {v_next:.15}, rel diff {:.1e}) fails={}",
            (a - v_pass).abs() / v_pass, a < thr, (b - v_next).abs() / v_next, b >= thr);
    }
    let beta = 0.5;
    let x = h(beta);
    let r = h(4.0 * beta);
    println!("at beta=0.500: x={x:.6} r={r:.6} D0={:.8} D1={:.8}", d0(beta), d1(beta));
    // Grid scan: the largest grid point (step 0.001) passing each test.
    for (name, thr, f) in [("D0", 1.0 / 80.0, d0 as fn(f64) -> f64), ("D0", 1.0 / 45.0, d0), ("D1", 1.0 / 80.0, d1), ("D1", 1.0 / 45.0, d1)] {
        let last = (200..=750).map(|k| k as f64 / 1000.0).take_while(|&b| f(b) < thr).last().unwrap();
        println!("scan {name} threshold {thr:.6}: last passing grid beta {last:.3}");
    }
}
