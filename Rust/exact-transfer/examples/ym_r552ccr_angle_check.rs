//! CC-X1: checks for the independent review of R552by, bz, ca, cb and cc.
//!
//! Registered in docs/plans/yang-mills-mass-gap/notes/YM-R552cc-opus-review.md before running.
//! Standard library only. Part 1 is exact (i128 rationals); the other parts use f64.

use std::ops::{Add, Div, Mul, Sub};

// ---------------------------------------------------------------- rationals
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Q {
    n: i128,
    d: i128,
}
fn gcd(a: i128, b: i128) -> i128 {
    if b == 0 {
        a.abs()
    } else {
        gcd(b, a % b)
    }
}
fn q(n: i128, d: i128) -> Q {
    assert!(d != 0);
    let g = gcd(n, d).max(1);
    let s = if d < 0 { -1 } else { 1 };
    Q { n: s * n / g, d: s * d / g }
}
impl Add for Q {
    type Output = Q;
    fn add(self, o: Q) -> Q {
        let g = gcd(self.d, o.d).max(1);
        q(self.n * (o.d / g) + o.n * (self.d / g), self.d / g * o.d)
    }
}
impl Sub for Q {
    type Output = Q;
    fn sub(self, o: Q) -> Q {
        self + Q { n: -o.n, d: o.d }
    }
}
impl Mul for Q {
    type Output = Q;
    fn mul(self, o: Q) -> Q {
        let g1 = gcd(self.n, o.d).max(1);
        let g2 = gcd(o.n, self.d).max(1);
        q((self.n / g1) * (o.n / g2), (self.d / g2) * (o.d / g1))
    }
}
impl Div for Q {
    type Output = Q;
    fn div(self, o: Q) -> Q {
        self * q(o.d, o.n)
    }
}
impl Q {
    fn f(self) -> f64 {
        self.n as f64 / self.d as f64
    }
    fn pow(self, k: u32) -> Q {
        let mut r = q(1, 1);
        for _ in 0..k {
            r = r * self;
        }
        r
    }
}
const ONE: Q = Q { n: 1, d: 1 };
const ZERO: Q = Q { n: 0, d: 1 };

// one-bit transition probability at k strides, stationary probability p of state 1
fn pt(z: Q, p: Q, k: u32, i: usize, j: usize) -> Q {
    let zk = z.pow(k);
    let pj = if j == 1 { p } else { ONE - p };
    let same = if i == j { zk } else { ZERO };
    same + (ONE - zk) * pj
}

/// squared correlation of a 2 x 2 nonnegative table (unnormalized)
fn corr2(t: [[Q; 2]; 2]) -> Q {
    let r0 = t[0][0] + t[0][1];
    let r1 = t[1][0] + t[1][1];
    let c0 = t[0][0] + t[1][0];
    let c1 = t[0][1] + t[1][1];
    let det = t[0][0] * t[1][1] - t[0][1] * t[1][0];
    det * det / (r0 * r1 * c0 * c1)
}

fn part1() -> bool {
    let mut ok = true;
    // 1a. one biased bit, p = z^3, at stride one
    println!("part1a biased bit p=z^3: z, corr at pins (1,1), e(1,1;rho=1/2), ring weight m=8 and m=16");
    for zi in [2i128, 3, 4, 5, 8] {
        let z = q(1, zi);
        let p = z.pow(3);
        let mut t = [[ZERO; 2]; 2];
        for u in 0..2 {
            for v in 0..2 {
                t[u][v] = pt(z, p, 1, 1, u) * pt(z, p, 1, u, v) * pt(z, p, 1, v, 1);
            }
        }
        let c = (ONE + z.pow(2) - z.pow(3)) / ((ONE + z) * (ONE + z - z.pow(3)));
        ok &= corr2(t) == c * c;
        let mass = t[0][0] + t[0][1] + t[1][0] + t[1][1];
        ok &= mass == pt(z, p, 3, 1, 1);
        let qq = (t[1][0] + t[1][1]) / mass;
        ok &= qq == (t[0][1] + t[1][1]) / mass;
        let e = q(4, 1) * qq * (ONE - qq) * (c - q(1, 2));
        ok &= e.n > 0;
        let w = |m: u32| pt(z, p, 3, 1, 1) * pt(z, p, m - 3, 1, 1) / (ONE + z.pow(m));
        println!(
            "  z=1/{zi} corr={}/{}={:.6} e={:.6} w8={:.3e} w16={:.3e}",
            c.n,
            c.d,
            c.f(),
            e.f(),
            w(8).f(),
            w(16).f()
        );
        ok &= w(16).f() >= (p * p).f();
    }
    // 1b. every stride: z = 1/2, bit k has p = z^(3k), stride k
    let mut last = 0.0;
    for k in 1..=9u32 {
        let z = q(1, 2).pow(k);
        let c = (ONE + z.pow(2) - z.pow(3)) / ((ONE + z) * (ONE + z - z.pow(3)));
        ok &= (c - q(1, 2)).n > 0 && c.f() > last;
        last = c.f();
    }
    println!("part1b stride family: corr > 1/2 and increasing for strides 1..9, last={last:.6}");

    // 1c. two cells. s1 = sigma, s2 = sigma tau. sigma fair with z, tau fresh with P(-1)=eps
    let z = q(3, 4);
    let eps = q(1, 64);
    let sg = |a: usize| if a == 0 { 1i128 } else { -1 };
    let ks = |k: u32, a: usize, b: usize| (ONE + q(sg(a) * sg(b), 1) * z.pow(k)) * q(1, 2);
    let target = z / (ONE + z * z);
    let mut worst = 0.0f64;
    for x in 0..2 {
        for y in 0..2 {
            let mut t = [[ZERO; 2]; 2];
            for u in 0..2 {
                for v in 0..2 {
                    t[u][v] = ks(1, x, u) * ks(1, u, v) * ks(1, v, y);
                }
            }
            ok &= corr2(t) == target * target;
        }
    }
    // mean absolute conditional covariance of cell 1 given pins and cell 2 (f64)
    let wt = |t: usize| if t == 1 { eps.f() } else { 1.0 - eps.f() };
    let mut total = 0.0;
    let mut cell2 = 0.0f64;
    for x in 0..2 {
        for y in 0..2 {
            for c2u in 0..2 {
                for c2v in 0..2 {
                    // cell 1 values a, b given cell-2 readings
                    let mut m = [[0.0; 2]; 2];
                    let mut mm = [[0.0; 2]; 2];
                    for a in 0..2 {
                        for b in 0..2 {
                            let base = ks(1, x, a).f() * ks(1, a, b).f() * ks(1, b, y).f() * ks(5, y, x).f();
                            m[a][b] = base * wt(a ^ c2u) * wt(b ^ c2v);
                            // cell 2 given cell 1 = (c2u, c2v)
                            let base2 = ks(1, x, c2u).f() * ks(1, c2u, c2v).f() * ks(1, c2v, y).f() * ks(5, y, x).f();
                            mm[a][b] = base2 * wt(a ^ c2u) * wt(b ^ c2v);
                        }
                    }
                    for (tab, out) in [(m, &mut total), (mm, &mut cell2)] {
                        let s = tab[0][0] + tab[0][1] + tab[1][0] + tab[1][1];
                        let det = tab[0][0] * tab[1][1] - tab[0][1] * tab[1][0];
                        *out += 4.0 * (det / s).abs();
                    }
                }
            }
        }
    }
    let norm: f64 = (1.0 + z.f().powi(8)) / 2.0 * 2.0 / 1.0;
    // sum over x,y,u,v of the sigma cycle equals 1 + z^8
    total /= norm;
    cell2 /= norm;
    worst = worst.max(total);
    let bound = 4.0 * eps.f() * (1.0 - eps.f());
    println!(
        "part1c locked cells: joint corr={:.6} mean |cov| cell1|cell2={:.3e} (bound {:.3e}) cell2|cell1={:.1e}",
        target.f(),
        worst,
        bound,
        cell2
    );
    ok &= total <= bound && cell2 < 1e-15;
    // parity pair: s1 fresh fair, tau = s1 s2 slow with z. cell marginals independent, parity slow
    let mut par = true;
    for x in 0..2 {
        for y in 0..2 {
            // table for (s2(u), s2(v)) with s2 = s1 tau, s1 fresh
            let mut t = [[ZERO; 2]; 2];
            for tu in 0..2 {
                for tv in 0..2 {
                    for a in 0..2usize {
                        for b in 0..2usize {
                            let w = ks(1, x, tu) * ks(1, tu, tv) * ks(1, tv, y) * q(1, 4);
                            t[a ^ tu][b ^ tv] = t[a ^ tu][b ^ tv] + w;
                        }
                    }
                }
            }
            par &= corr2(t) == ZERO;
        }
    }
    println!("part1c parity cells: both marginal cell correlations exactly zero: {par}");
    ok &= par;

    // 1d. R552cc identities for one fair bit at the four-step node
    for (zn, zd, m) in [(1i128, 3i128, 8u32), (1, 5, 8), (2, 5, 10), (1, 2, 12)] {
        let z = q(zn, zd);
        let k = |j: u32, a: usize, b: usize| ONE + q(sg(a) * sg(b), 1) * z.pow(j);
        let s = ONE + z.pow(m);
        let h = q(1, 2);
        let (mut ej, mut er, mut er1, mut exy, mut inv) = (ZERO, ZERO, ZERO, ZERO, ZERO);
        for x in 0..2 {
            for y in 0..2 {
                let pin = k(4, x, y) * k(m - 4, y, x) / s * h * h;
                exy = exy + pin * q(sg(x) * sg(y), 1);
                let mut t = [[ZERO; 2]; 2];
                for u in 0..2 {
                    for v in 0..2 {
                        let j = k(1, x, u) * k(2, u, v) * k(1, v, y) / k(4, x, y) * h * h;
                        t[u][v] = j;
                    }
                }
                for u in 0..2 {
                    for v in 0..2 {
                        let uv = q(sg(u) * sg(v), 1);
                        let r = (t[u][0] + t[u][1]) * (t[0][v] + t[1][v]);
                        let lik = t[u][v] / r;
                        let f = k(2, u, v) * k(4, x, y) / (k(3, u, y) * k(3, x, v));
                        ok &= lik == f;
                        ej = ej + pin * t[u][v] * uv;
                        er = er + pin * r * uv;
                        er1 = er1 + pin * r * lik;
                        inv = inv + pin * r / lik;
                    }
                }
                let c = z.pow(2) * (ONE - z.pow(2)) / (ONE - z.pow(6));
                ok &= corr2(t) == c * c;
            }
        }
        ok &= er1 == ONE;
        ok &= ej == (z.pow(2) + z.pow(m - 2)) / s;
        ok &= exy == (z.pow(4) + z.pow(m - 4)) / s;
        println!(
            "part1d z={zn}/{zd} m={m}: E_J uv={:.6} E_R uv={:.6} (z^4={:.6}) (E_R 1/r - 1)/z^4={:.4}",
            ej.f(),
            er.f(),
            z.pow(4).f(),
            (inv - ONE).f() / z.pow(4).f()
        );
    }
    ok
}

// ---------------------------------------------------------------- f64 linear algebra
struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x >> 12;
        x ^= x << 25;
        x ^= x >> 27;
        self.0 = x;
        x.wrapping_mul(0x2545F4914F6CDD1D)
    }
    fn unif(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64
    }
}
type M = Vec<Vec<f64>>;
fn zeros(n: usize) -> M {
    vec![vec![0.0; n]; n]
}
/// Jacobi eigen decomposition of a symmetric matrix: (values, vectors as columns)
fn eig(a: &M) -> (Vec<f64>, M) {
    let n = a.len();
    let mut a = a.clone();
    let mut v = zeros(n);
    for i in 0..n {
        v[i][i] = 1.0;
    }
    for _ in 0..60 {
        let mut off = 0.0;
        for i in 0..n {
            for j in 0..i {
                off += a[i][j] * a[i][j];
            }
        }
        if off < 1e-30 {
            break;
        }
        for p in 0..n {
            for r in (p + 1)..n {
                if a[p][r].abs() < 1e-300 {
                    continue;
                }
                let th = (a[r][r] - a[p][p]) / (2.0 * a[p][r]);
                let t = th.signum() / (th.abs() + (th * th + 1.0).sqrt());
                let t = if th == 0.0 { 1.0 } else { t };
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for k in 0..n {
                    let (x, y) = (a[k][p], a[k][r]);
                    a[k][p] = c * x - s * y;
                    a[k][r] = s * x + c * y;
                }
                for k in 0..n {
                    let (x, y) = (a[p][k], a[r][k]);
                    a[p][k] = c * x - s * y;
                    a[r][k] = s * x + c * y;
                }
                for k in 0..n {
                    let (x, y) = (v[k][p], v[k][r]);
                    v[k][p] = c * x - s * y;
                    v[k][r] = s * x + c * y;
                }
            }
        }
    }
    ((0..n).map(|i| a[i][i]).collect(), v)
}
fn sing(s: &M) -> Vec<f64> {
    let n = s.len();
    let mut g = zeros(n);
    for i in 0..n {
        for j in 0..n {
            for k in 0..n {
                g[i][j] += s[k][i] * s[k][j];
            }
        }
    }
    let mut e: Vec<f64> = eig(&g).0.iter().map(|x| x.max(0.0).sqrt()).collect();
    e.sort_by(|a, b| b.partial_cmp(a).unwrap());
    e
}

/// A positive ground-normalized semigroup on n points (counting measure).
struct Sg {
    n: usize,
    en: Vec<f64>,
    vec: M,
}
impl Sg {
    fn random(n: usize, scale: f64, r: &mut Rng) -> Sg {
        let mut h = zeros(n);
        for i in 0..n {
            for j in 0..i {
                let w = -scale * (r.unif() * 6.0 - 5.0).exp();
                h[i][j] = w;
                h[j][i] = w;
            }
            h[i][i] = scale * 3.0 * r.unif();
        }
        let (mut e, v) = eig(&h);
        let m = e.iter().cloned().fold(f64::INFINITY, f64::min);
        for x in e.iter_mut() {
            *x -= m;
        }
        Sg { n, en: e, vec: v }
    }
    fn k(&self, t: f64) -> M {
        self.band(t, -1.0, f64::INFINITY)
    }
    fn band(&self, t: f64, lo: f64, hi: f64) -> M {
        let mut k = zeros(self.n);
        for l in 0..self.n {
            if self.en[l] >= lo && self.en[l] < hi {
                let w = (-t * self.en[l]).exp();
                for i in 0..self.n {
                    for j in 0..self.n {
                        k[i][j] += w * self.vec[i][l] * self.vec[j][l];
                    }
                }
            }
        }
        k
    }
    fn s(&self, t: f64) -> f64 {
        self.en.iter().map(|e| (-t * e).exp()).sum()
    }
}
/// divide by the square roots of the reference density (kernel relative to mu)
fn rel(k: &M, mu: &[f64]) -> M {
    let n = mu.len();
    let mut r = zeros(n);
    for i in 0..n {
        for j in 0..n {
            r[i][j] = k[i][j] / (mu[i] * mu[j]).sqrt();
        }
    }
    r
}

fn part2(rng: &mut Rng) -> bool {
    // R552by (4), the projected square and R552bz (2), all evaluated exactly up to rounding
    let mut ok = true;
    let (mut r4, mut rsq, mut r47) = (0.0f64, 0.0f64, 0.0f64);
    for trial in 0..3000 {
        let n = 3 + (rng.next() % 4) as usize;
        let sg = Sg::random(n, (rng.unif() * 4.0 - 2.0).exp(), rng);
        let (a, b, c) = (1.0, 0.8 + 0.4 * rng.unif(), 1.0);
        let tau = 2.8 * rng.unif() + 0.05;
        let s = sg.s(tau);
        let kt = sg.k(tau);
        let mu: Vec<f64> = (0..n).map(|i| kt[i][i] / s).collect();
        let (ka, kb, kc) = (rel(&sg.k(a), &mu), rel(&sg.k(b), &mu), rel(&sg.k(c), &mu));
        // random partition
        let cells: Vec<usize> = (0..n).map(|_| (rng.next() % 3) as usize).collect();
        let avg = |k: &M| -> M {
            let mut r = zeros(n);
            for i in 0..n {
                for j in 0..n {
                    let (mut x, mut m1, mut m2) = (0.0, 0.0, 0.0);
                    for p in 0..n {
                        if cells[p] == cells[i] {
                            m1 += mu[p];
                        }
                        if cells[p] == cells[j] {
                            m2 += mu[p];
                        }
                    }
                    for p in 0..n {
                        for l in 0..n {
                            if cells[p] == cells[i] && cells[l] == cells[j] {
                                x += mu[p] * mu[l] * k[p][l];
                            }
                        }
                    }
                    r[i][j] = x / (m1 * m2);
                }
            }
            r
        };
        let qb = avg(&kb);
        let mut rr = zeros(n);
        for i in 0..n {
            for j in 0..n {
                rr[i][j] = kb[i][j] - qb[i][j];
            }
        }
        // integral of b(M_xy)
        let mut lhs = 0.0;
        for x in 0..n {
            for y in 0..n {
                let mut best = 0.0f64;
                for f in 0..(1usize << (n - 1)) {
                    let mut tot = 0.0;
                    for v in 0..n {
                        let mut z = 0.0;
                        for u in 0..n {
                            let sgn = if (f >> u) & 1 == 1 { -1.0 } else { 1.0 };
                            z += sgn * mu[u] * ka[x][u] * rr[u][v];
                        }
                        tot += (z * mu[v] * kc[v][y]).abs();
                    }
                    best = best.max(tot);
                }
                lhs += mu[x] * mu[y] * best;
            }
        }
        // R*R relative to mu
        let mut z = zeros(n);
        for i in 0..n {
            for j in 0..n {
                for l in 0..n {
                    z[i][j] += rr[l][i] * mu[l] * rr[l][j];
                }
            }
        }
        let k2c = rel(&sg.k(2.0 * c), &mu);
        let k2b = rel(&sg.k(2.0 * b), &mu);
        let (mut th, mut z3, mut b3) = (0.0, 0.0, 0.0);
        for i in 0..n {
            for j in 0..n {
                let w = mu[i] * mu[j];
                th += w * k2c[i][j] * z[i][j] * z[i][j];
                z3 += w * z[i][j].abs().powi(3);
                b3 += w * k2b[i][j].abs().powi(3);
            }
        }
        let rhs = (sg.s(4.0 * a) * th).powf(0.25);
        if rhs > 1e-9 {
            r4 = r4.max(lhs / rhs);
        }
        rsq = rsq.max((z3 / b3).powf(1.0 / 3.0) / 4.0);
        // R552bz (2) with a random clipping of C, several T
        let mut r = vec![0.0; n];
        let mut ell = 0.0;
        for v in 0..n {
            for y in 0..n {
                let d = kc[v][y] * rng.unif().powi(4);
                r[v] += mu[y] * d;
                ell += mu[v] * mu[y] * d;
            }
        }
        let d2: f64 = (0..n).map(|v| mu[v] * r[v] * r[v]).sum();
        for t in [0.0, 0.5, 1.0, 2.0, 4.0] {
            let bound = s.sqrt() * (tau * t / 2.0f64).exp() * ell + (-c * t).exp();
            r47 = r47.max(d2 / bound);
        }
        if trial == 0 && lhs <= 0.0 {
            ok = false;
        }
    }
    println!("part2 trials=3000 max ratios (must be <= 1): BY(4)={r4:.4} projected-square={rsq:.4} BZ(2)={r47:.4}");
    ok & (r4 <= 1.0 + 1e-9) & (rsq <= 1.0 + 1e-9) & (r47 <= 1.0 + 1e-9)
}

fn weak_defect_lower(j: &M, rho: f64, rng: &mut Rng) -> f64 {
    // local search for sup (|cov| - rho sd sd)_+ over the unit box; a lower bound for e
    let n = j.len();
    let mu: Vec<f64> = (0..n).map(|i| j[i].iter().sum()).collect();
    let nu: Vec<f64> = (0..n).map(|k| (0..n).map(|i| j[i][k]).sum()).collect();
    let val = |f: &[f64], g: &[f64]| -> f64 {
        let (mut a, mut b, mut c, mut a2, mut b2) = (0.0, 0.0, 0.0, 0.0, 0.0);
        for i in 0..n {
            a += mu[i] * f[i];
            a2 += mu[i] * f[i] * f[i];
            b += nu[i] * g[i];
            b2 += nu[i] * g[i] * g[i];
            for k in 0..n {
                c += j[i][k] * f[i] * g[k];
            }
        }
        (c - a * b).abs() - rho * ((a2 - a * a).max(0.0) * (b2 - b * b).max(0.0)).sqrt()
    };
    let mut best = 0.0f64;
    for start in 0..12 {
        let mut f: Vec<f64> = (0..n).map(|i| if start < 4 { if (start >> (i % 2)) & 1 == 1 { 1.0 } else { -1.0 } } else { 2.0 * rng.unif() - 1.0 }).collect();
        let mut g: Vec<f64> = (0..n).map(|_| 2.0 * rng.unif() - 1.0).collect();
        let mut cur = val(&f, &g);
        for _ in 0..30 {
            let before = cur;
            for i in 0..2 * n {
                let old = if i < n { f[i] } else { g[i - n] };
                let mut bx = old;
                for s in 0..=20 {
                    let x = -1.0 + 0.1 * s as f64;
                    if i < n {
                        f[i] = x
                    } else {
                        g[i - n] = x
                    }
                    let c = val(&f, &g);
                    if c > cur {
                        cur = c;
                        bx = x;
                    }
                }
                if i < n {
                    f[i] = bx
                } else {
                    g[i - n] = bx
                }
            }
            if cur - before < 1e-12 {
                break;
            }
        }
        best = best.max(cur);
    }
    best
}

/// normalized conditional prediction in the Haar representation, R552ca (1)
fn predict(a: &[f64], b: &M, c: &[f64], d: &[f64], f: &[f64]) -> M {
    let n = a.len();
    let mut t = zeros(n);
    for u in 0..n {
        for v in 0..n {
            t[u][v] = (a[u] / d[u]).sqrt() * b[u][v] * (c[v] / f[v]).sqrt();
        }
    }
    t
}
fn restrict(t: &M, us: usize, vs: usize) -> M {
    let n = t.len();
    let mut s = zeros(n);
    for u in 0..n {
        for v in 0..n {
            if (us >> u) & 1 == 1 && (vs >> v) & 1 == 1 {
                s[u][v] = t[u][v];
            }
        }
    }
    s
}
fn xr(sv: &[f64], r: i32) -> f64 {
    let mut t = 0.0;
    for i in 0..sv.len() {
        for j in 0..i {
            t += (sv[i] * sv[j]).powi(2 * r);
        }
    }
    t.powf(1.0 / (2 * r) as f64)
}

fn part3(rng: &mut Rng) -> bool {
    // R552ca (2) both sides, and CB (1), (7), (11)-(13) on random semigroups; reference pins and actual pins
    let mut ok = true;
    let (mut left, mut right) = (0.0f64, 0.0f64);
    let (mut pow_lo, mut pow_hi) = (0.0f64, 0.0f64);
    let mut rat = [0.0f64; 5];
    let sets = [(1.5f64, 1i32, 20.0f64, 0.8f64, 1.0f64), (2.4, 2, 5.0, 0.45, 0.5)];
    let phi = |m: f64| (-m * m / 2.0).exp() / (2.0 * std::f64::consts::PI).sqrt();
    let tail = |m: f64| {
        // integral of the normal density above m by Simpson on [m, m+12]
        let (k, h) = (2000, 12.0 / 2000.0);
        let mut s = phi(m) + phi(m + 12.0);
        for i in 1..k {
            s += phi(m + i as f64 * h) * if i % 2 == 1 { 4.0 } else { 2.0 };
        }
        s * h / 3.0
    };
    let ms: Vec<(f64, f64)> = (0..40).map(|i| 1.0 + 0.1 * i as f64).map(|m| (m, (2.0 * (m * phi(m) + tail(m))).sqrt())).collect();
    for trial in 0..240 {
        let n = 3 + (trial % 2) as usize;
        let sg = Sg::random(n, (rng.unif() * 5.0 - 3.0).exp(), rng);
        let full = 1usize << n;
        let (tau, p, qq, g1, g2) = sets[trial % sets.len()];
        let delta = [0.5, 0.1, 0.02][trial % 3];
        let rho = [0.1, 0.25, 0.4][(trial / 3) % 3];
        let r = 4 + (trial % 5) as i32;
        let per = 8.0;
        let s = sg.s(tau);
        let kt = sg.k(tau);
        let xi: Vec<f64> = (0..n).map(|i| kt[i][i] / s).collect();
        let k1 = rel(&sg.k(1.0), &xi);
        let k2 = rel(&sg.k(2.0), &xi);
        let k3 = rel(&sg.k(3.0), &xi);
        let k5 = rel(&sg.k(per - 3.0), &xi);
        let sp = sg.s(per);
        let jmax = sg.en.iter().cloned().fold(0.0, f64::max).floor() as usize;
        let bands: Vec<M> = (0..=jmax).map(|j| rel(&sg.band(1.0, j as f64, j as f64 + 1.0), &xi)).collect();
        let c1 = tau.exp() / (1.0 - (-(2.0 - (1.0 - 1.0 / qq) * tau)).exp()).sqrt();
        let c2 = c1 / (1.0 - (-(g2 - g1)).exp());
        let lj = |j: usize| c2 * s.powf(2.5) / delta * (-g1 * j as f64).exp();
        let mut iv = vec![0.0; jmax + 1];
        let mut hs = vec![0.0; jmax + 1];
        let (mut loss, mut mom, mut epsi) = (0.0, 0.0, 0.0);
        for x in 0..n {
            for y in 0..n {
                let ax: Vec<f64> = (0..n).map(|u| k1[x][u]).collect();
                let cy: Vec<f64> = (0..n).map(|v| k1[v][y]).collect();
                let dy: Vec<f64> = (0..n).map(|u| k2[u][y]).collect();
                let fx: Vec<f64> = (0..n).map(|v| k2[x][v]).collect();
                let zz = k3[x][y];
                let pin = zz * k5[y][x] / sp * xi[x] * xi[y];
                let ref0 = xi[x] * xi[y];
                // matrices in the orthonormal basis of L2(xi): multiply by sqrt(xi xi)
                let orth = |k: &M| -> M {
                    let mut m = zeros(n);
                    for i in 0..n {
                        for j in 0..n {
                            m[i][j] = k[i][j] * (xi[i] * xi[j]).sqrt();
                        }
                    }
                    m
                };
                let t = predict(&ax, &orth(&k1), &cy, &dy, &fx);
                let mu: Vec<f64> = (0..n).map(|u| ax[u] * dy[u] / zz * xi[u]).collect();
                let nu: Vec<f64> = (0..n).map(|v| fx[v] * cy[v] / zz * xi[v]).collect();
                // rows R_j and retained sets
                let (mut us, mut vs) = (0usize, 0usize);
                let mut bad = vec![false; n];
                for (j, bj) in bands.iter().enumerate() {
                    for u in 0..n {
                        let mut rj = 0.0;
                        for w in 0..n {
                            let mut yy = 0.0;
                            for v in 0..n {
                                yy += bj[u][v] * cy[v] * bj[w][v] * xi[v];
                            }
                            rj += ax[w] * yy.abs() * xi[w];
                        }
                        iv[j] += ref0 * ax[u] * rj * xi[u];
                        if rj > lj(j) * dy[u] {
                            bad[u] = true;
                        }
                    }
                }
                for u in 0..n {
                    if dy[u] >= delta && !bad[u] {
                        us |= 1 << u;
                    }
                    if fx[u] >= delta {
                        vs |= 1 << u;
                    }
                }
                for u in 0..n {
                    if (us >> u) & 1 == 0 {
                        loss += pin * mu[u];
                    }
                    if (vs >> u) & 1 == 0 {
                        loss += pin * nu[u];
                    }
                }
                for (j, bj) in bands.iter().enumerate() {
                    let tj = restrict(&predict(&ax, &orth(bj), &cy, &dy, &fx), us, vs);
                    let sv = sing(&tj);
                    rat[1] = rat[1].max(sv[0] * sv[0] / (lj(j) / delta));
                    hs[j] += ref0 * sv.iter().map(|x| x * x).sum::<f64>();
                }
                let s0 = sing(&restrict(&t, us, vs));
                mom += ref0 * s0.iter().map(|x| x.powi(2 * p)).sum::<f64>();
                // infima over all set pairs
                let (mut pinf, mut prr) = (1.0f64, 1.0f64);
                for a in 1..full {
                    for b in 1..full {
                        let sv = sing(&restrict(&t, a, b));
                        let mut l = 0.0;
                        for u in 0..n {
                            if (a >> u) & 1 == 0 {
                                l += mu[u];
                            }
                            if (b >> u) & 1 == 0 {
                                l += nu[u];
                            }
                        }
                        let x0 = sv[0] * sv[1];
                        let xx = xr(&sv, r);
                        let tr: f64 = sv.iter().map(|x| x.powi(2 * p)).sum();
                        pow_lo = pow_lo.max(x0 - xx);
                        pow_hi = pow_hi.max(xx - x0.powf(1.0 - p as f64 / r as f64) * tr.powf(1.0 / r as f64));
                        pinf = pinf.min(l + (x0 - rho).max(0.0));
                        prr = prr.min(l + (xx - rho).max(0.0));
                    }
                }
                epsi += pin * (prr - pinf);
                // R552ca (2) at this pin pair
                let mut jt = zeros(n);
                for u in 0..n {
                    for v in 0..n {
                        jt[u][v] = ax[u] * k1[u][v] * cy[v] / zz * xi[u] * xi[v];
                    }
                }
                let e = weak_defect_lower(&jt, rho, rng);
                left = left.max(e - 6.0 * pinf);
                let ub = ms.iter().map(|(m, d)| 2.0 * (2.0 * m * m * e + 4.0 * (1.0 + rho) * d).sqrt()).fold(f64::INFINITY, f64::min);
                right = right.max(pinf - ub);
            }
        }
        for j in 0..=jmax {
            rat[0] = rat[0].max(iv[j] / (c1 * s.powf(1.5) * (-g2 * j as f64).exp()));
            rat[2] = rat[2].max(hs[j] / (s / delta / delta * tau.exp() * ((tau - 2.0) * j as f64).exp()));
        }
        rat[3] = rat[3].max(loss / (3.0 * delta));
        let lam = (-((p - 1) as f64 * g1 + 2.0 - tau) / (2 * p) as f64).exp();
        let c3 = c2.powi(p - 1) * tau.exp() / (1.0 - lam).powi(2 * p);
        let m13 = c3 * s.powf((5 * p - 3) as f64 / 2.0) * delta.powi(-2 * p);
        rat[4] = rat[4].max(mom / m13);
        let b7 = 3.0 * delta + p as f64 / r as f64 + ((1.0 + c3) * s.powf((5 * p + 3) as f64 / 2.0) * delta.powi(-2 * p)).powf(1.0 / r as f64) - 1.0;
        ok &= epsi >= -1e-10 && epsi <= b7;
    }
    println!("part3 R552ca (2): max(e_lower - 6 Psi)={left:.3e} max(Psi - upper(e_lower))={right:.3e}");
    println!("part3 R552cb (1): max violation lower={pow_lo:.1e} upper={pow_hi:.1e}");
    println!(
        "part3 R552cb max ratios (<= 1): (11)={:.3e} (12op)={:.3e} (12hs)={:.3e} loss/3delta={:.3e} (13)={:.3e}",
        rat[0], rat[1], rat[2], rat[3], rat[4]
    );
    ok & (left <= 1e-9) & (right <= 1e-9) & (pow_lo <= 1e-7) & (pow_hi <= 1e-7) & rat.iter().all(|x| *x <= 1.0 + 1e-9)
}

fn part4() -> bool {
    // collective Gaussian mode on n cells: joint angle against every per-cell angle
    let mut ok = true;
    let prec = |z: f64| [(1.0 + z * z) / (1.0 - z * z), z / (1.0 - z * z)];
    let corr = |p: [f64; 2]| p[1] / p[0];
    for (zeta, eta) in [(0.9f64, 0.1f64), (0.99, 0.1), (0.999, 0.05)] {
        let (pz, pe) = (prec(zeta), prec(eta));
        // covariance blocks [diag, off] are inverses of [[a,-b],[-b,a]]
        let inv = |p: [f64; 2]| {
            let d = p[0] * p[0] - p[1] * p[1];
            [p[0] / d, p[1] / d]
        };
        let (sz, se) = (inv(pz), inv(pe));
        let mut line = String::new();
        for n in [2usize, 8, 64, 512, 4096] {
            let nf = n as f64;
            let given_rest = corr([pz[0] / nf + (1.0 - 1.0 / nf) * pe[0], pz[1] / nf + (1.0 - 1.0 / nf) * pe[1]]);
            // conditional on k other cells, in the symmetric/antisymmetric eigenbasis of the 2 x 2 blocks
            let mut worst = 0.0f64;
            for k in 0..n {
                let kf = k as f64 / nf;
                let ev = |a: f64, b: f64| a + (b - a) / nf / (1.0 + kf * (b - a) / a);
                let plus = ev(se[0] + se[1], sz[0] + sz[1]);
                let minus = ev(se[0] - se[1], sz[0] - sz[1]);
                let c = (plus - minus) / (plus + minus);
                worst = worst.max(c.abs());
                if k == n - 1 {
                    ok &= (c - given_rest).abs() < 1e-9;
                }
            }
            line += &format!(" n={n}:{worst:.5}");
            if n == 4096 && zeta < 0.95 {
                ok &= worst < corr(pe) + 0.01;
            }
        }
        println!("part4 joint={:.5} cell target={:.5} worst per-cell over all conditioning sizes:{line}", corr(pz), corr(pe));
    }
    ok
}

fn part5() -> bool {
    // R552cc at the four-step node. exact equality against approach from above
    let mut ok = true;
    let logr = |z: f64, m: i32| -> (f64, f64, f64) {
        // E_R log r, Var_R log r, E_R 1/r - 1 for one coordinate; stable small-z arithmetic via ln_1p
        let sg = [1.0, -1.0];
        let (mut a, mut b, mut c) = (0.0, 0.0, 0.0);
        for x in sg {
            for y in sg {
                let pin = 0.25 * (1.0 + z.powi(4) * x * y) * (1.0 + z.powi(m - 4) * x * y) / (1.0 + z.powi(m));
                let den = 1.0 + z.powi(4) * x * y;
                let mu = (z * x + z.powi(3) * y) / den;
                let nu = (z.powi(3) * x + z * y) / den;
                for u in sg {
                    for v in sg {
                        let w = pin * 0.25 * (1.0 + mu * u) * (1.0 + nu * v);
                        let l = (z * z * u * v).ln_1p() + (z.powi(4) * x * y).ln_1p() - (z.powi(3) * u * y).ln_1p() - (z.powi(3) * x * v).ln_1p();
                        a += w * l;
                        b += w * l * l;
                        c += w * (-l).exp_m1();
                    }
                }
            }
        }
        (a, b - a * a, c)
    };
    let mut prev = f64::INFINITY;
    for e in [2.0f64, 4.0, 6.0, 8.0, 10.0, 12.0] {
        let ln = e * std::f64::consts::LN_10;
        let n = ln.exp();
        let (m1, v1, i1) = logr((-ln / 4.0).exp(), 8);
        let tau = 4.0 + 1.0 / ln.sqrt();
        let (m2, v2, _) = logr((-ln / tau).exp(), 8);
        let cheb = (n * v2) / (n * m2).powi(2);
        println!(
            "part5 n=1e{e}: exact 4h: E_R log r={:.4} Var={:.4} E_R 1/r <= {:.4} | above: E_R log r={:.4} Var={:.4} Var/mean^2={:.4}",
            n * m1,
            n * v1,
            (n * i1).exp(),
            n * m2,
            n * v2,
            cheb
        );
        ok &= (n * i1).exp() < 10.0 && cheb < prev;
        prev = cheb;
    }
    ok
}

fn main() {
    let mut rng = Rng(0x9E3779B97F4A7C15);
    let a = part1();
    println!("part1={a}");
    let b = part2(&mut rng);
    println!("part2={b}");
    let c = part3(&mut rng);
    println!("part3={c}");
    let d = part4();
    println!("part4={d}");
    let e = part5();
    println!("part5={e}");
    println!("verdict: part1={a} part2={b} part3={c} part4={d} part5={e}");
}
