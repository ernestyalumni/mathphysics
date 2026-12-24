//! YM-R107p. First correction in 1/beta to log Z_a of SU(2) on the box (L1, L2; l3, l4) with a center twist in the
//! plane (3, 4), Wilson weight exp(beta sum_p eps_p a_0(U_p)):
//!     log Z_a = beta |P| - (9V/2) log beta + const + w_1/beta + O(beta^-2).
//! w_1 is the sum of the diagrams with two loops around the twist-eating flat connection. No integrals, no fits:
//! propagators are finite sums over the momenta allowed for each color, diagrams are finite sums over positions.
//!
//! Links are V = (sqrt(1-|y|^2), y) times the flat connection; F = y1 + y2 - y3 - y4 on a plaquette with links
//! 1 = (x,mu), 2 = (x+mu,nu), 3 = (x+nu,mu), 4 = (x,nu); 1 - a_0 = |V1 V2 - V4 V3|^2/2. Gauge fixing term
//! |div y|^2/(2 alpha), Faddeev-Popov operator M w = div(-s D w + (w(x) + w(x+mu)) x y), s = sqrt(1-|y|^2).
//!
//! usage: first_correction w  L1 L2 l3 l4 [alpha] [threads]     parts of w_1 and w_1/(6V)
//!        first_correction k  n  L2 l3 l4 [alpha] [threads]     kappa_G and kappa_1 = 2 w_1(n,L2) - w_1(2n,L2)
use std::f64::consts::PI;
use std::thread;

const H: i64 = 3; // halo of the tables
const ANTI: [[bool; 4]; 3] = [[false, false, false, true], [false, false, true, false], [false, false, true, true]];

/// compensated sum
#[derive(Clone, Copy, Default)]
struct Sum { s: f64, c: f64 }
impl Sum {
    fn add(&mut self, x: f64) {
        let t = self.s + x;
        self.c += if self.s.abs() >= x.abs() { (self.s - t) + x } else { (x - t) + self.s };
        self.s = t;
    }
    fn get(&self) -> f64 { self.s + self.c }
}

struct Table {
    e: [usize; 4],       // extended sides
    st: [usize; 4],      // strides
    w: [Vec<f64>; 3],    // W(x) = (1/V) sum_k cos(kx)/khat^2, with halo and signs, per color
    h: [Vec<f64>; 3],    // H(x) = (1/V) sum_k cos(kx)/khat^4
    alpha: f64,
}

fn transform(l: [usize; 4], anti: [bool; 4], power: i32) -> Vec<f64> {
    let v: usize = l.iter().product();
    // momentum pi m/L with m = 2n or 2n + 1; phases are reduced in integers to keep all digits
    let m = |d: usize, n: usize| 2 * n + usize::from(anti[d]);
    let mut a = vec![0.0; v];
    let idx = |x: [usize; 4]| ((x[0] * l[1] + x[1]) * l[2] + x[2]) * l[3] + x[3];
    for n0 in 0..l[0] { for n1 in 0..l[1] { for n2 in 0..l[2] { for n3 in 0..l[3] {
        let n = [n0, n1, n2, n3];
        let k2: f64 = (0..4).map(|d| 4.0 * (PI * m(d, n[d]) as f64 / (2 * l[d]) as f64).sin().powi(2)).sum();
        a[idx(n)] = k2.powi(-power) / v as f64;
    }}}}
    // the summand is even in every momentum separately, so cosines are enough
    for d in 0..4 {
        let ld = l[d];
        let mut c = vec![0.0; ld * ld];
        for x in 0..ld { for n in 0..ld { c[x * ld + n] = (PI * ((m(d, n) * x) % (2 * ld)) as f64 / ld as f64).cos(); } }
        let inner: usize = l[d + 1..].iter().product();
        let outer = v / (inner * ld);
        let mut b = vec![0.0; v];
        for o in 0..outer { for x in 0..ld { for n in 0..ld {
            let f = c[x * ld + n];
            let (s, t) = ((o * ld + x) * inner, (o * ld + n) * inner);
            for i in 0..inner { b[s + i] += f * a[t + i]; }
        }}}
        a = b;
    }
    a
}

impl Table {
    fn new(l: [usize; 4], alpha: f64) -> Table {
        let e = [0, 1, 2, 3].map(|d| l[d] + 2 * H as usize);
        let st = [e[1] * e[2] * e[3], e[2] * e[3], e[3], 1];
        let ext = |c: usize, power: i32| {
            let a = transform(l, ANTI[c], power);
            let mut t = vec![0.0; e.iter().product()];
            let wrap = |d: usize, i: usize| {
                let x = i as i64 - H;
                let q = x.div_euclid(l[d] as i64);
                (x.rem_euclid(l[d] as i64) as usize, if ANTI[c][d] && q.rem_euclid(2) == 1 { -1.0 } else { 1.0 })
            };
            for i0 in 0..e[0] { let (x0, s0) = wrap(0, i0); for i1 in 0..e[1] { let (x1, s1) = wrap(1, i1);
            for i2 in 0..e[2] { let (x2, s2) = wrap(2, i2); for i3 in 0..e[3] { let (x3, s3) = wrap(3, i3);
                t[i0 * st[0] + i1 * st[1] + i2 * st[2] + i3] =
                    s0 * s1 * s2 * s3 * a[((x0 * l[1] + x1) * l[2] + x2) * l[3] + x3];
            }}}}
            t
        };
        Table { e, st, w: [ext(0, 1), ext(1, 1), ext(2, 1)], h: [ext(0, 2), ext(1, 2), ext(2, 2)], alpha }
    }
    /// index of a point x with -H <= x_d < L_d + H
    fn at(&self, x: [i64; 4]) -> usize {
        debug_assert!((0..4).all(|d| x[d] >= -H && x[d] < self.e[d] as i64 - H));
        (0..4).map(|d| (x[d] + H) as usize * self.st[d]).sum()
    }
    /// <y_mu(x) y_nu(0)> for color c at table index i of x
    #[inline(always)]
    fn g(&self, c: usize, mu: usize, nu: usize, i: usize) -> f64 {
        let mut r = if mu == nu { self.w[c][i] } else { 0.0 };
        if self.alpha != 1.0 {
            let h = &self.h[c];
            let (m, n) = (self.st[mu], self.st[nu]);
            r -= (1.0 - self.alpha) * (h[i + m - n] - h[i + m] - h[i - n] + h[i]);
        }
        r
    }
}

/// the four links of a plaquette with corner 0: (position, direction)
fn links(mu: usize, nu: usize) -> [([i64; 4], usize); 4] {
    let u = |d: usize| { let mut e = [0i64; 4]; e[d] = 1; e };
    [([0; 4], mu), (u(mu), nu), (u(nu), mu), ([0; 4], nu)]
}
const PLANES: [(usize, usize); 6] = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)];

/// cubic vertex: S_3 = sum t[i][j][k] y_i^1 y_j^2 y_k^3 = [134] + [234] - [123] - [124]
fn cubic() -> Vec<(usize, usize, usize, f64)> {
    let mut v = vec![];
    for (a, b, c, s) in [(0, 2, 3, 1.0), (1, 2, 3, 1.0), (0, 1, 2, -1.0), (0, 1, 3, -1.0)] {
        for (p, q) in [([a, b, c], 1.0), ([b, c, a], 1.0), ([c, a, b], 1.0), ([b, a, c], -1.0), ([a, c, b], -1.0), ([c, b, a], -1.0)] {
            v.push((p[0], p[1], p[2], s * q));
        }
    }
    v
}

/// [cubic vertex squared, quartic vertex, Haar measure, ghost seagull, ghost loop], all divided by V
fn parts(l: [usize; 4], alpha: f64, threads: usize) -> [f64; 5] {
    let t = Table::new(l, alpha);
    let o = t.at([0; 4]);
    let sub = |a: [i64; 4], b: [i64; 4]| [a[0] - b[0], a[1] - b[1], a[2] - b[2], a[3] - b[3]];
    // quartic vertex
    let mut quartic = 0.0;
    for (mu, nu) in PLANES {
        let ln = links(mu, nu);
        let mut g = [[[0.0; 4]; 4]; 3];
        for c in 0..3 { for i in 0..4 { for j in 0..4 { g[c][i][j] = t.g(c, ln[i].1, ln[j].1, t.at(sub(ln[i].0, ln[j].0))); } } }
        // <(yi x yj).(yk x yl)>
        let cc = |i: usize, j: usize, k: usize, m: usize| {
            let mut s = 0.0;
            for a in 0..3 { for b in 0..3 { if a != b { s += g[a][i][k] * g[b][j][m] - g[a][i][m] * g[b][j][k]; } } }
            s
        };
        // <(yi.yj)(yk.yk)>
        let dd = |i: usize, j: usize, k: usize| {
            let (mut s, mut p, mut q) = (0.0, 0.0, 0.0);
            for a in 0..3 { p += g[a][i][j]; q += g[a][k][k]; s += 2.0 * g[a][i][k] * g[a][j][k]; }
            s + p * q
        };
        let c2 = cc(0, 1, 0, 1) + cc(2, 3, 2, 3) + 2.0 * cc(0, 1, 2, 3);
        let f = [1.0, 1.0, -1.0, -1.0];
        let mut ft = 0.0;
        for i in 0..4 {
            ft += f[i] * 0.5 * (-dd(i, 1, 0) - dd(i, 0, 1) + dd(i, 2, 3) + dd(i, 3, 2));
        }
        let (mut uu, mut vv, mut s2) = (0.0, 0.0, 0.0);
        for a in 0..3 {
            let q = |i: usize, j: usize, k: usize, m: usize| g[a][i][k] + g[a][i][m] + g[a][j][k] + g[a][j][m];
            let (x, y, z) = (q(0, 1, 0, 1), q(2, 3, 2, 3), q(0, 1, 2, 3));
            uu += x; vv += y; s2 += x * x + y * y - 2.0 * z * z;
        }
        // (|v|^2 - |u|^2)^2/8
        let d0 = ((uu - vv).powi(2) + 2.0 * s2) / 8.0;
        quartic -= c2 / 2.0 + ft + d0;
    }
    let gm: Vec<f64> = (0..4).map(|m| (0..3).map(|c| t.g(c, m, m, o)).sum()).collect();
    let haar = gm.iter().sum::<f64>() / 2.0;
    let mut seagull = 0.0;
    for a in 0..3 { for m in 0..4 { seagull -= gm[m] * (t.w[a][o] - t.w[a][o + t.st[m]]); } }
    // sums over the displacement x
    let tv = cubic();
    let lk: Vec<[([i64; 4], usize); 4]> = PLANES.iter().map(|&(m, n)| links(m, n)).collect();
    let slices: Vec<(f64, f64)> = thread::scope(|s| {
        let hs: Vec<_> = (0..threads).map(|id| {
            let (t, tv, lk) = (&t, &tv, &lk);
            s.spawn(move || {
                let mut out = vec![];
                // offsets of link pairs: position(i) - position(j) - x, with x the displacement of the second plaquette
                let mut off = vec![[[0isize; 4]; 4]; 36];
                for p in 0..6 { for q in 0..6 { for i in 0..4 { for j in 0..4 {
                    off[6 * p + q][i][j] = (0..4).map(|d| (lk[p][i].0[d] - lk[q][j].0[d]) as isize * t.st[d] as isize).sum();
                }}}}
                for x0 in (id..l[0]).step_by(threads) {
                    let (mut ths, mut gls) = (Sum::default(), Sum::default());
                    for x1 in 0..l[1] { for x2 in 0..l[2] { for x3 in 0..l[3] {
                        let b = t.at([x0 as i64, x1 as i64, x2 as i64, x3 as i64]) as isize;
                        let (mut th, mut gl) = (0.0, 0.0);
                        for p in 0..6 { for q in 0..6 {
                            let mut g = [[[0.0; 4]; 4]; 3];
                            for i in 0..4 { for j in 0..4 {
                                let (m, n) = (lk[p][i].1, lk[q][j].1);
                                if m == n || t.alpha != 1.0 {
                                    let k = (b + off[6 * p + q][i][j]) as usize;
                                    for c in 0..3 { g[c][i][j] = t.g(c, m, n, k); }
                                }
                            }}
                            for &(i1, i2, i3, s) in tv { for &(j1, j2, j3, r) in tv {
                                th += s * r * g[0][i1][j1] * g[1][i2][j2] * g[2][i3][j3];
                            }}
                        }}
                        let b = b as usize;
                        for m in 0..4 { for n in 0..4 {
                            if m != n && t.alpha == 1.0 { continue; }
                            let (sm, sn) = (t.st[m], t.st[n]);
                            for c in 0..3 {
                                let (a, d) = ((c + 1) % 3, (c + 2) % 3);
                                let gb = t.g(c, n, m, b);
                                let qa = |w: &Vec<f64>| w[b] - w[b - sm] + w[b + sn] - w[b + sn - sm];
                                let qc = |w: &Vec<f64>| w[b] - w[b + sn] + w[b - sm] - w[b - sm + sn];
                                gl += gb * (qa(&t.w[a]) * qc(&t.w[d]) + qa(&t.w[d]) * qc(&t.w[a]));
                            }
                        }}
                        ths.add(th);
                        gls.add(gl);
                    }}}
                    out.push((ths.get(), gls.get()));
                }
                out
            })
        }).collect();
        hs.into_iter().flat_map(|h| h.join().unwrap()).collect()
    });
    let (mut a, mut b) = (Sum::default(), Sum::default());
    for x in &slices { a.add(x.0); b.add(x.1); }
    let (theta, loop_) = (a.get() / 2.0, b.get() / 2.0);
    [theta, quartic, haar, seagull, loop_]
}

fn kappa_gauss(n: usize, l2: usize, l3: usize, l4: usize) -> f64 {
    let l = [n, l2, l3, l4];
    let mut s = 0.0;
    for c in 0..3 { for a in 0..l2 { for b in 0..l3 { for d in 0..l4 {
        let p = |i: usize, m: usize| 2.0 * PI * (m as f64 + if ANTI[c][i] { 0.5 } else { 0.0 }) / l[i] as f64;
        let ch = 4.0 - p(1, a).cos() - p(2, b).cos() - p(3, d).cos();
        s -= 2.0 * (n as f64 * ch.acosh() / 2.0).tanh().ln();
    }}}}
    s
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let u = |i: usize| a[i].parse::<usize>().unwrap();
    let l = [u(2), u(3), u(4), u(5)];
    let alpha: f64 = a.get(6).map_or(1.0, |s| s.parse().unwrap());
    let th: usize = a.get(7).map_or(1, |s| s.parse().unwrap());
    let v = |l: [usize; 4]| l.iter().product::<usize>() as f64;
    match a[1].as_str() {
        "w" => {
            let p = parts(l, alpha, th);
            let w: f64 = p.iter().sum();
            println!("L {:?} alpha {} cubic^2 {:.12} quartic {:.12} haar {:.12} seagull {:.12} ghost loop {:.12}", l, alpha, p[0], p[1], p[2], p[3], p[4]);
            println!("  w1/V {:.12}  w1/(6V) {:.12}  w1 {:.10}", w, w / 6.0, w * v(l));
        }
        "k" => {
            let d = [2 * l[0], l[1], l[2], l[3]];
            let (pb, pd) = (parts(l, alpha, th), parts(d, alpha, th));
            let k1: f64 = v(d) * (0..5).map(|i| pb[i] - pd[i]).sum::<f64>();
            let kg = kappa_gauss(l[0], l[1], l[2], l[3]);
            println!("n {} L2 {} l {} {} alpha {} kappa_G {:.8} kappa_1 {:.8} ratio {:.6} w1/(6V) {:.10}", l[0], l[1], l[2], l[3], alpha, kg, k1, k1 / kg,
                pb.iter().sum::<f64>() / 6.0);
        }
        _ => panic!("w or k"),
    }
}
