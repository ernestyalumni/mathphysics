//! YM-A09r2: exact finite-group control of the center-paired Wilson trace of YM-A09 (Claude).
//!
//! The gauge group is the quaternion group Q8 = {±1, ±i, ±j, ±k} inside SU(2). It contains the
//! center -1, its two-dimensional representation is irreducible, and exp(beta tau) with
//! tau = Re Tr / 2 has nonnegative character coefficients, so the statements of YM-A09 hold with
//! normalized counting measure in place of Haar measure and need no quadrature. Each claim is
//! tested by comparing a direct sum over all link configurations of a small four-dimensional
//! torus with a transfer-matrix trace on the slice whose three periods are one (every spatial
//! link a self-link, every pair of parallel plaquette edges coinciding).
//!
//! Price p(P) = 1 - tau(P); weight exp(-beta p(P)). The vortex partition V uses p(-P) = 1 + tau(P)
//! on the plaquettes of the plane of axes 0 and 1 based at x0 = x1 = 0 (A09's axes 1 and 2).

const ELEMENTS: [[i32; 4]; 8] = [
    [1, 0, 0, 0], [-1, 0, 0, 0], [0, 1, 0, 0], [0, -1, 0, 0],
    [0, 0, 1, 0], [0, 0, -1, 0], [0, 0, 0, 1], [0, 0, 0, -1],
];

struct Q8 {
    mul: [[usize; 8]; 8],
    inv: [usize; 8],
    neg: [usize; 8],
}

fn index_of(q: [i32; 4]) -> usize {
    ELEMENTS.iter().position(|&e| e == q).expect("closed under multiplication")
}

impl Q8 {
    fn new() -> Q8 {
        let product = |a: [i32; 4], b: [i32; 4]| [
            a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3],
            a[0] * b[1] + a[1] * b[0] + a[2] * b[3] - a[3] * b[2],
            a[0] * b[2] - a[1] * b[3] + a[2] * b[0] + a[3] * b[1],
            a[0] * b[3] + a[1] * b[2] - a[2] * b[1] + a[3] * b[0],
        ];
        let mut mul = [[0; 8]; 8];
        for a in 0..8 {
            for b in 0..8 {
                mul[a][b] = index_of(product(ELEMENTS[a], ELEMENTS[b]));
            }
        }
        let inv = std::array::from_fn(|a| index_of([ELEMENTS[a][0], -ELEMENTS[a][1], -ELEMENTS[a][2], -ELEMENTS[a][3]]));
        let neg = std::array::from_fn(|a| index_of([-ELEMENTS[a][0], -ELEMENTS[a][1], -ELEMENTS[a][2], -ELEMENTS[a][3]]));
        Q8 { mul, inv, neg }
    }
    fn tau(&self, a: usize) -> f64 { ELEMENTS[a][0] as f64 }
    /// a b c^{-1} d^{-1}
    fn plaquette(&self, a: usize, b: usize, c: usize, d: usize) -> usize {
        self.mul[self.mul[self.mul[a][b]][self.inv[c]]][self.inv[d]]
    }
}

#[derive(Clone, Copy, PartialEq)]
enum Stack { None, Signed, WholePriceReversed }

/// Direct normalized sum over all link configurations of the torus with sides `l`.
/// `stacks` lists the axis-0 coordinates x0 at which the (0,1) plaquettes based at x1 = 0 are modified.
fn direct(g: &Q8, l: [usize; 4], beta: f64, kind: Stack, stacks: &[usize]) -> f64 {
    let sites = l.iter().product::<usize>();
    let coord = |s: usize| { let mut c = [0; 4]; let mut r = s; for k in 0..4 { c[k] = r % l[k]; r /= l[k]; } c };
    let site = |c: [usize; 4]| (0..4).rev().fold(0, |acc, k| acc * l[k] + c[k]);
    let step = |s: usize, mu: usize| { let mut c = coord(s); c[mu] = (c[mu] + 1) % l[mu]; site(c) };
    let link = |s: usize, mu: usize| 4 * s + mu;
    // plaquettes: (four links, modified?)
    let mut plaq = Vec::new();
    for s in 0..sites {
        for mu in 0..4 {
            for nu in mu + 1..4 {
                let c = coord(s);
                let modified = mu == 0 && nu == 1 && c[1] == 0 && stacks.contains(&c[0]);
                plaq.push(([link(s, mu), link(step(s, mu), nu), link(step(s, nu), mu), link(s, nu)], modified));
            }
        }
    }
    let n = 4 * sites;
    let w = |a: usize| (-beta * (1.0 - g.tau(a))).exp();
    let modified_weight = |a: usize| match kind {
        Stack::None => w(a),
        Stack::Signed => (-beta * (1.0 + g.tau(a))).exp(),
        Stack::WholePriceReversed => (beta * (1.0 - g.tau(a))).exp(),
    };
    let mut u = vec![0usize; n];
    // Neumaier compensated summation: up to 8^8 positive terms.
    let (mut total, mut carry) = (0.0f64, 0.0f64);
    loop {
        let mut weight = 1.0;
        for &(e, m) in &plaq {
            let p = g.plaquette(u[e[0]], u[e[1]], u[e[2]], u[e[3]]);
            weight *= if m { modified_weight(p) } else { w(p) };
        }
        let s = total + weight;
        carry += if total.abs() >= weight.abs() { (total - s) + weight } else { (weight - s) + total };
        total = s;
        let mut k = 0;
        loop {
            if k == n { return (total + carry) / 8f64.powi(n as i32); }
            u[k] += 1;
            if u[k] < 8 { break; }
            u[k] = 0;
            k += 1;
        }
    }
}

type Mat = Vec<Vec<f64>>;

fn matmul(a: &Mat, b: &Mat) -> Mat {
    let n = a.len();
    let mut c = vec![vec![0.0; n]; n];
    for i in 0..n { for k in 0..n { let x = a[i][k]; if x != 0.0 { for j in 0..n { c[i][j] += x * b[k][j]; } } } }
    c
}

/// Cholesky of a + delta I; true if it succeeds (a >= -delta in the order of symmetric matrices).
fn cholesky_ok(a: &Mat, delta: f64) -> bool {
    let n = a.len();
    let mut l = vec![vec![0.0; n]; n];
    for i in 0..n {
        for j in 0..=i {
            let mut s = a[i][j] + if i == j { delta } else { 0.0 };
            for k in 0..j { s -= l[i][k] * l[j][k]; }
            if i == j { if s <= 0.0 { return false; } l[i][i] = s.sqrt(); } else { l[i][j] = s / l[j][j]; }
        }
    }
    true
}

/// The slice with all three spatial periods one, spatial directions `dirs` (in order), cut along the
/// remaining axis. State X = (X_d) for d in dirs; index = sum X_d 8^k. Returns (M, h) with
/// M(X,Y) = K(X,Y)/512 and K = h E h. If `vortex` is set, the spatial plaquette of the plane of
/// axes 0 and 1 (present when both are spatial) carries the signed weight.
fn slice_transfer(g: &Q8, beta: f64, dirs: [usize; 3], vortex: bool) -> (Mat, Vec<f64>) {
    let w = |a: usize| (-beta * (1.0 - g.tau(a))).exp();
    let wv = |a: usize| (-beta * (1.0 + g.tau(a))).exp();
    let decode = |x: usize| [x % 8, (x / 8) % 8, x / 64];
    let h: Vec<f64> = (0..512).map(|x| {
        let xs = decode(x);
        let mut prod = 1.0;
        for a in 0..3 { for b in a + 1..3 {
            let p = g.plaquette(xs[a], xs[b], xs[a], xs[b]);
            let signed = vortex && dirs[a] == 0 && dirs[b] == 1;
            prod *= if signed { wv(p) } else { w(p) };
        } }
        prod.sqrt()
    }).collect();
    let mut m = vec![vec![0.0; 512]; 512];
    for x in 0..512 {
        let xs = decode(x);
        for y in 0..512 {
            let ys = decode(y);
            // mixed plaquette for a self-link of direction d: X_d u Y_d^{-1} u^{-1}
            let e: f64 = (0..8).map(|u| (0..3).map(|a| w(g.plaquette(xs[a], u, ys[a], u))).product::<f64>()).sum::<f64>() / 8.0;
            m[x][y] = h[x] * e * h[y] / 512.0;
        }
    }
    (m, h)
}

fn trace(m: &Mat) -> f64 { (0..m.len()).map(|i| m[i][i]).sum() }

fn rel(a: f64, b: f64) -> f64 { (a - b).abs() / b.abs().max(1e-300) }

fn main() {
    let g = Q8::new();
    let mut fails = 0;
    let mut check = |name: &str, ok: bool, detail: String| {
        println!("{} {name}: {detail}", if ok { "PASS" } else { "FAIL" });
        if !ok { fails += 1; }
    };
    println!("YM-A09r2 Q8 control (Claude). Tolerance 1e-10 relative unless stated.");
    for beta in [0.7f64, 1.9] {
        println!("--- beta = {beta}");
        // Transfer along axis 0, slice directions (1,2,3), all periods one.
        let (m, h) = slice_transfer(&g, beta, [1, 2, 3], false);
        let sym = (0..512).all(|x| (0..512).all(|y| (m[x][y] - m[y][x]).abs() <= 1e-15 * m[x][y].abs().max(1e-300)));
        // center involution: flip the axis-1 links based at x1 = 0 (all of them, period one) = slot 0
        let c = |x: usize| { let a = x % 8; x - a + g.neg[a] };
        let inv_ok = (0..512).all(|x| (0..512).all(|y| (m[c(x)][c(y)] - m[x][y]).abs() <= 1e-14 * m[x][y]));
        let h_ok = (0..512).all(|x| (h[c(x)] - h[x]).abs() <= 1e-15 * h[x]);
        check("kernel symmetric; h(cX)=h(X); K(cX,cY)=K(X,Y)", sym && inv_ok && h_ok, format!("{sym} {h_ok} {inv_ok}"));
        let tr_m: f64 = trace(&m);
        check("M positive semidefinite (Cholesky of M + 1e-13 Tr M)", cholesky_ok(&m, 1e-13 * tr_m), String::new());
        let mut powers = vec![m.clone()];
        for _ in 1..4 { let next = matmul(powers.last().unwrap(), &m); powers.push(next); }
        let paired = |p: &Mat| (0..512).map(|x| p[c(x)][x]).sum::<f64>();
        for t in 1..=2usize {
            let z = direct(&g, [t, 1, 1, 1], beta, Stack::None, &[]);
            let v = direct(&g, [t, 1, 1, 1], beta, Stack::Signed, &[0]);
            let tz = trace(&powers[t - 1]);
            let tv = paired(&powers[t - 1]);
            check(&format!("t={t}: Tr M^t = Z({t},1,1,1)"), rel(tz, z) < 1e-10, format!("{tz:.12e} vs {z:.12e}"));
            check(&format!("t={t}: sum_X M^t(cX,X) = V({t},1,1,1)"), rel(tv, v) < 1e-10, format!("{tv:.12e} vs {v:.12e}"));
            let wrong = direct(&g, [t, 1, 1, 1], beta, Stack::WholePriceReversed, &[0]);
            check(&format!("t={t}: negative control, whole price reversed on the stack, differs"), rel(tv, wrong) > 1e-3, format!("{wrong:.6e}"));
            check(&format!("t={t}: V < Z"), v < z, format!("(Z-V)/2 = {:.6e}", (z - v) / 2.0));
        }
        // location and parity of the stack at t = 2
        let v0 = direct(&g, [2, 1, 1, 1], beta, Stack::Signed, &[0]);
        let v1 = direct(&g, [2, 1, 1, 1], beta, Stack::Signed, &[1]);
        let v01 = direct(&g, [2, 1, 1, 1], beta, Stack::Signed, &[0, 1]);
        let z2 = direct(&g, [2, 1, 1, 1], beta, Stack::None, &[]);
        check("t=2: stack at x0=1 gives the same V (translation)", rel(v1, v0) < 1e-10, format!("{v1:.12e}"));
        check("t=2: two stacks give Z (even parity is removable)", rel(v01, z2) < 1e-10, format!("{v01:.12e} vs {z2:.12e}"));
        // exchange of axes 0 and 1
        let v_swapped = direct(&g, [1, 2, 1, 1], beta, Stack::Signed, &[0]);
        check("exchange: V(1,2,1,1) = V(2,1,1,1)", rel(v_swapped, v0) < 1e-10, format!("{v_swapped:.12e}"));
        let z_swapped = direct(&g, [1, 1, 2, 1], beta, Stack::None, &[]);
        check("permutation: Z(1,1,2,1) = Z(2,1,1,1)", rel(z_swapped, z2) < 1e-10, format!("{z_swapped:.12e}"));
        // strict odd weight through the common matrix: g(X) = Tr X_1, odd, norm one, E g = lambda g
        let cb: f64 = (0..8).map(|a| (beta * g.tau(a)).exp()).sum::<f64>() / 8.0;
        let cbp: f64 = (0..8).map(|a| g.tau(a) * (beta * g.tau(a)).exp()).sum::<f64>() / 8.0;
        let lambda = ((-beta).exp() * cb).powi(3) * (cbp / cb);
        let gf: Vec<f64> = (0..512).map(|x| 2.0 * g.tau(x % 8)).collect();
        let norm: f64 = gf.iter().map(|v| v * v).sum::<f64>() / 512.0;
        let psi: Vec<f64> = (0..512).map(|x| gf[x] / h[x]).collect();
        let odd = (0..512).all(|x| (psi[c(x)] + psi[x]).abs() < 1e-14 * psi[x].abs().max(1.0));
        // E g = lambda g, with E = K/(h h): (E g)(X) = sum_Y M(X,Y)/(h(X) h(Y)) g(Y)
        let eig_err = (0..512).map(|x| {
            let eg: f64 = (0..512).map(|y| m[x][y] / (h[x] * h[y]) * gf[y]).sum();
            (eg - lambda * gf[x]).abs()
        }).fold(0.0, f64::max);
        check("g odd, norm one, E g = lambda g with lambda = (e^-b c_b)^3 rho", odd && (norm - 1.0).abs() < 1e-14 && eig_err < 1e-12 * lambda,
            format!("lambda = {lambda:.10e}, max |Eg - lambda g| = {eig_err:.2e}"));
        let num: f64 = (0..512).map(|x| psi[x] * (0..512).map(|y| m[x][y] * psi[y]).sum::<f64>()).sum::<f64>() / 512.0;
        let den: f64 = psi.iter().map(|v| v * v).sum::<f64>() / 512.0;
        check("Rayleigh numerator <psi, K psi> of psi = g/h equals lambda", rel(num, lambda) < 1e-10, format!("{num:.10e}"));
        let r = num / den;
        for t in 1..=4usize {
            let odd_trace = (trace(&powers[t - 1]) - paired(&powers[t - 1])) / 2.0;
            check(&format!("t={t}: Tr(P_- M^t) = (Z-V)/2 >= (lambda / int psi^2)^t"), odd_trace >= r.powi(t as i32) * (1.0 - 1e-12),
                format!("{odd_trace:.6e} >= {:.6e}", r.powi(t as i32)));
        }
        // transverse twisted transfer: cut along axis 2, slice directions (0,1,3), signed spatial (0,1) plaquette
        let (mv, _) = slice_transfer(&g, beta, [0, 1, 3], true);
        check("twisted transverse M_v positive semidefinite", cholesky_ok(&mv, 1e-13 * trace(&mv)), String::new());
        let mv2 = matmul(&mv, &mv);
        for (t, p) in [(1usize, &mv), (2, &mv2)] {
            let v = direct(&g, [1, 1, t, 1], beta, Stack::Signed, &[0]);
            let tv = trace(p);
            check(&format!("t={t}: Tr M_v^t = V(1,1,{t},1)"), rel(tv, v) < 1e-10, format!("{tv:.12e} vs {v:.12e}"));
        }
    }
    println!("{}", if fails == 0 { "ALL CHECKS PASSED".to_string() } else { format!("{fails} CHECKS FAILED") });
}
