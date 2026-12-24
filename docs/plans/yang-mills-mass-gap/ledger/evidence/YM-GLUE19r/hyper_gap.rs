// YM-GLUE19r: variational upper bounds for the gap of the one-link heat bath on a small complex of SU(2) links with
// fields, written from the statement of YM-GLUE19 (registration at 0f154da1) and not from its programs.
//
// Law: exp( beta ( sum_p w_p + sum_l <U_l, V_l> ) ), w_p the half trace of the plaquette, <.,.> the scalar product of unit
// quaternions as vectors of R^4. h = sum_l (1 - E_l), E_l the conditional expectation over link l. For every f
//     R(f) = sum_l E Var_l(f) / Var(f)  >=  gap(h).
// f ranges over the span of functions of degree at most one in each link: the 4 nl link components (basis B1) and, with
// them, the plaquettes (basis B2). For such f, Var_l is a closed form in the field K_l = beta (V_l + inside staples):
// Cov_l(U_l) = m_par c c^T + m_perp (1 - c c^T), c = K/|K|, m_perp = A/|K|, m_par = 1 - A^2 - 3A/|K|, A = I_2/I_1(|K|).
// The best vector comes from one run (train), its quotient from an independent run (test).
//
//   hyper_gap validate
//   hyper_gap scan <beta> <sweeps> <replicas>                      families S1 to S3 of the registration, basis B1
//   hyper_gap anneal <beta> <start: file or random> <seed> <moves> <sweeps> <out file>     S4, basis B1
//   hyper_gap final <beta> <field file> <sweeps> <replicas> <seed>                         S5, basis B2
//   hyper_gap table <beta> <sweeps> <replicas> <field files...>                            S7 (addendum 1), basis B1
//   hyper_gap local <beta> <field file> <sweeps> <replicas> <out file>                     S8 (addendum 1), basis B1
//   hyper_gap lag <beta> <field file or zero> <train sweeps> <unit times> <replicas> <seed>   L (addendum 1)
//   hyper_gap lagcheck                                                                     V4, V5 (addendum 1)
//   hyper_gap means <beta> <field file or zero> <sweeps> <replicas> <seed>                 basis B4 (addendum 2)
// A field file has 32 lines of four numbers, links in the order: direction 0..3, then sites 0..15 with bit mu clear.
//
// Build: rustc -O hyper_gap.rs -o hyper_gap      (four threads at most; run with nice -n 19)

use std::thread;

type Q = [f64; 4];
fn qmul(a: &Q, b: &Q) -> Q {
    [
        a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3],
        a[0] * b[1] + a[1] * b[0] + a[2] * b[3] - a[3] * b[2],
        a[0] * b[2] - a[1] * b[3] + a[2] * b[0] + a[3] * b[1],
        a[0] * b[3] + a[1] * b[2] - a[2] * b[1] + a[3] * b[0],
    ]
}
fn qconj(a: &Q) -> Q {
    [a[0], -a[1], -a[2], -a[3]]
}
fn dot(a: &Q, b: &Q) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3]
}
const ONE: Q = [1.0, 0.0, 0.0, 0.0];

struct Rng([u64; 4]);
impl Rng {
    fn new(seed: u64) -> Rng {
        let mut z = seed.wrapping_mul(0x9E3779B97F4A7C15).wrapping_add(0x1234567);
        let mut next = || {
            z = z.wrapping_add(0x9E3779B97F4A7C15);
            let mut x = z;
            x = (x ^ (x >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
            x = (x ^ (x >> 27)).wrapping_mul(0x94D049BB133111EB);
            x ^ (x >> 31)
        };
        Rng([next(), next(), next(), next()])
    }
    fn next(&mut self) -> u64 {
        let s = &mut self.0;
        let r = s[1].wrapping_mul(5).rotate_left(7).wrapping_mul(9);
        let t = s[1] << 17;
        s[2] ^= s[0];
        s[3] ^= s[1];
        s[1] ^= s[2];
        s[0] ^= s[3];
        s[2] ^= t;
        s[3] = s[3].rotate_left(45);
        r
    }
    fn u(&mut self) -> f64 {
        ((self.next() >> 11) as f64 + 0.5) / 9007199254740992.0
    }
    fn gauss(&mut self) -> f64 {
        (-2.0 * self.u().ln()).sqrt() * (2.0 * std::f64::consts::PI * self.u()).cos()
    }
    fn dir3(&mut self) -> [f64; 3] {
        let z = 2.0 * self.u() - 1.0;
        let p = 2.0 * std::f64::consts::PI * self.u();
        let r = (1.0 - z * z).max(0.0).sqrt();
        [r * p.cos(), r * p.sin(), z]
    }
    fn haar(&mut self) -> Q {
        loop {
            let q = [self.gauss(), self.gauss(), self.gauss(), self.gauss()];
            let n = dot(&q, &q).sqrt();
            if n > 1e-12 {
                return [q[0] / n, q[1] / n, q[2] / n, q[3] / n];
            }
        }
    }
    /// s with density (1 - s^2)^(1/2) e^(kappa s) on [-1, 1].
    fn tilt(&mut self, kappa: f64) -> f64 {
        loop {
            let r = self.u();
            let s = if kappa < 1e-9 {
                2.0 * r - 1.0
            } else {
                let e = (-2.0 * kappa).exp();
                1.0 + (e + r * (1.0 - e)).ln() / kappa
            };
            let v = self.u();
            if v * v <= 1.0 - s * s {
                return s;
            }
        }
    }
}

/// (A, m_par, m_perp) for the law exp(kappa s) on the three-sphere: A = I_2/I_1.
fn moments(kappa: f64) -> (f64, f64, f64) {
    if kappa < 1e-6 {
        return (kappa / 4.0, 0.25, 0.25);
    }
    let h = 0.5 * kappa;
    // I_1 and I_2 by their power series, scaled by a common factor
    let (mut t1, mut t2) = (h, 0.5 * h * h);
    let (mut i1, mut i2) = (t1, t2);
    for k in 1..200 {
        let kf = k as f64;
        t1 *= h * h / (kf * (kf + 1.0));
        t2 *= h * h / (kf * (kf + 2.0));
        i1 += t1;
        i2 += t2;
        if t1 < 1e-17 * i1 {
            break;
        }
    }
    let a = i2 / i1;
    (a, 1.0 - a * a - 3.0 * a / kappa, a / kappa)
}

/// A complex of links and plaquettes. A plaquette is U_a U_b U_c^-1 U_d^-1 with the four (link, inverted) in this order.
#[derive(Clone)]
struct Complex {
    nl: usize,
    plaq: Vec<[(usize, bool); 4]>,
    inc: Vec<Vec<(usize, usize)>>, // for each link: (plaquette, position)
}
impl Complex {
    fn new(nl: usize, plaq: Vec<[(usize, bool); 4]>) -> Complex {
        let mut inc = vec![Vec::new(); nl];
        for (p, pl) in plaq.iter().enumerate() {
            for (pos, &(l, _)) in pl.iter().enumerate() {
                inc[l].push((p, pos));
            }
        }
        Complex { nl, plaq, inc }
    }
    /// The hypercube {0,1}^4: 32 links, 24 plaquettes.
    fn hypercube() -> Complex {
        let mut id = [[usize::MAX; 4]; 16];
        let mut nl = 0;
        for mu in 0..4 {
            for x in 0..16 {
                if x >> mu & 1 == 0 {
                    id[x][mu] = nl;
                    nl += 1;
                }
            }
        }
        let mut plaq = Vec::new();
        for mu in 0..4 {
            for nu in (mu + 1)..4 {
                for x in 0..16usize {
                    if x >> mu & 1 == 0 && x >> nu & 1 == 0 {
                        plaq.push([(id[x][mu], false), (id[x | 1 << mu][nu], false), (id[x | 1 << nu][mu], true), (id[x][nu], true)]);
                    }
                }
            }
        }
        Complex::new(nl, plaq)
    }
    /// One plaquette of four links.
    fn plaquette() -> Complex {
        Complex::new(4, vec![[(0, false), (1, false), (2, true), (3, true)]])
    }
    fn elem(u: &[Q], e: (usize, bool)) -> Q {
        if e.1 {
            qconj(&u[e.0])
        } else {
            u[e.0]
        }
    }
    /// G with w_p = <U_l, G>, for the link at position pos of plaquette p.
    fn gvec(&self, u: &[Q], p: usize, pos: usize) -> Q {
        let pl = &self.plaq[p];
        let r = qmul(&qmul(&Complex::elem(u, pl[(pos + 1) % 4]), &Complex::elem(u, pl[(pos + 2) % 4])), &Complex::elem(u, pl[(pos + 3) % 4]));
        if pl[pos].1 {
            r
        } else {
            qconj(&r)
        }
    }
    fn wp(&self, u: &[Q], p: usize) -> f64 {
        let pl = &self.plaq[p];
        qmul(&qmul(&Complex::elem(u, pl[0]), &Complex::elem(u, pl[1])), &qmul(&Complex::elem(u, pl[2]), &Complex::elem(u, pl[3])))[0]
    }
    fn field(&self, u: &[Q], v: &[Q], beta: f64, l: usize) -> Q {
        let mut k = v[l];
        for &(p, pos) in &self.inc[l] {
            let g = self.gvec(u, p, pos);
            for i in 0..4 {
                k[i] += g[i];
            }
        }
        [beta * k[0], beta * k[1], beta * k[2], beta * k[3]]
    }
    fn heat_bath_sweep(&self, u: &mut [Q], v: &[Q], beta: f64, rng: &mut Rng) {
        for l in 0..self.nl {
            let k = self.field(u, v, beta, l);
            let kappa = dot(&k, &k).sqrt();
            if kappa < 1e-12 {
                u[l] = rng.haar();
                continue;
            }
            let c = [k[0] / kappa, k[1] / kappa, k[2] / kappa, k[3] / kappa];
            let s = rng.tilt(kappa);
            let n = rng.dir3();
            let t = (1.0 - s * s).max(0.0).sqrt();
            let mut x = qmul(&[s, t * n[0], t * n[1], t * n[2]], &c);
            let z = dot(&x, &x).sqrt();
            for e in x.iter_mut() {
                *e /= z;
            }
            u[l] = x;
        }
    }
    /// Metropolis sweep with a random rotation of each link (used only for validation V3).
    fn metropolis_sweep(&self, u: &mut [Q], v: &[Q], beta: f64, rng: &mut Rng) {
        for l in 0..self.nl {
            let k = self.field(u, v, beta, l);
            let n = rng.dir3();
            let a = 0.8 * (2.0 * rng.u() - 1.0);
            let r = [a.cos(), a.sin() * n[0], a.sin() * n[1], a.sin() * n[2]];
            let new = qmul(&r, &u[l]);
            if rng.u() < (dot(&new, &k) - dot(&u[l], &k)).exp() {
                u[l] = new;
            }
        }
    }
}

/// Sums for the matrices of numerator (a) and covariance (s1, s2) in a basis of nb functions.
struct Acc {
    nb: usize,
    n: f64,
    s1: Vec<f64>,
    s2: Vec<f64>,
    a: Vec<f64>,
}
impl Acc {
    fn new(nb: usize) -> Acc {
        Acc { nb, n: 0.0, s1: vec![0.0; nb], s2: vec![0.0; nb * nb], a: vec![0.0; nb * nb] }
    }
    fn matrices(&self) -> (Vec<f64>, Vec<f64>) {
        let nb = self.nb;
        let mut c = vec![0.0; nb * nb];
        let mut a = vec![0.0; nb * nb];
        for i in 0..nb {
            for j in 0..nb {
                let (lo, hi) = if i <= j { (i, j) } else { (j, i) };
                c[i * nb + j] = self.s2[lo * nb + hi] / self.n - self.s1[i] * self.s1[j] / (self.n * self.n);
                a[i * nb + j] = self.a[lo * nb + hi] / self.n;
            }
        }
        (a, c)
    }
}

/// One measurement: adds the present configuration to the sums. with_plaq: basis B2 (links and plaquettes), else B1.
fn measure(cx: &Complex, u: &[Q], v: &[Q], beta: f64, with_plaq: bool, acc: &mut Acc, phi: &mut Vec<f64>) {
    let nb = acc.nb;
    let nlc = 4 * cx.nl;
    for l in 0..cx.nl {
        for i in 0..4 {
            phi[4 * l + i] = u[l][i];
        }
    }
    if with_plaq {
        for p in 0..cx.plaq.len() {
            phi[nlc + p] = cx.wp(u, p);
        }
    }
    acc.n += 1.0;
    for i in 0..nb {
        acc.s1[i] += phi[i];
        let pi = phi[i];
        let row = &mut acc.s2[i * nb..(i + 1) * nb];
        for j in i..nb {
            row[j] += pi * phi[j];
        }
    }
    for l in 0..cx.nl {
        let k = cx.field(u, v, beta, l);
        let kappa = dot(&k, &k).sqrt();
        let (_, mpar, mperp) = moments(kappa);
        let c = if kappa > 1e-12 { [k[0] / kappa, k[1] / kappa, k[2] / kappa, k[3] / kappa] } else { ONE };
        let mut sig = [[0.0f64; 4]; 4];
        for i in 0..4 {
            for j in 0..4 {
                sig[i][j] = (mpar - mperp) * c[i] * c[j] + if i == j { mperp } else { 0.0 };
            }
        }
        for i in 0..4 {
            for j in i..4 {
                acc.a[(4 * l + i) * nb + 4 * l + j] += sig[i][j];
            }
        }
        if with_plaq {
            let gs: Vec<(usize, Q, Q)> = cx.inc[l]
                .iter()
                .map(|&(p, pos)| {
                    let g = cx.gvec(u, p, pos);
                    let mut sg = [0.0; 4];
                    for i in 0..4 {
                        for j in 0..4 {
                            sg[i] += sig[i][j] * g[j];
                        }
                    }
                    (p, g, sg)
                })
                .collect();
            for (p, _, sg) in &gs {
                for i in 0..4 {
                    acc.a[(4 * l + i) * nb + nlc + p] += sg[i]; // link index < plaquette index: upper triangle
                }
            }
            for (p, _, sgp) in &gs {
                for (q, gq, _) in &gs {
                    if p <= q {
                        acc.a[(nlc + p) * nb + nlc + q] += dot(sgp, gq);
                    }
                }
            }
        }
    }
}

fn run_chain(cx: &Complex, v: &[Q], beta: f64, with_plaq: bool, sweeps: usize, seed: u64) -> Acc {
    let nb = 4 * cx.nl + if with_plaq { cx.plaq.len() } else { 0 };
    let mut rng = Rng::new(seed);
    let mut u: Vec<Q> = (0..cx.nl).map(|_| rng.haar()).collect();
    for _ in 0..200 {
        cx.heat_bath_sweep(&mut u, v, beta, &mut rng);
    }
    let mut acc = Acc::new(nb);
    let mut phi = vec![0.0; nb];
    for _ in 0..sweeps {
        cx.heat_bath_sweep(&mut u, v, beta, &mut rng);
        measure(cx, &u, v, beta, with_plaq, &mut acc, &mut phi);
    }
    acc
}

// ---------------------------------------------------------------- linear algebra (dense, row major)

fn cholesky(c: &[f64], n: usize) -> Vec<f64> {
    let mut l = vec![0.0; n * n];
    let tr: f64 = (0..n).map(|i| c[i * n + i]).sum::<f64>() / n as f64;
    for i in 0..n {
        for j in 0..=i {
            let mut s = c[i * n + j] + if i == j { 1e-12 * tr } else { 0.0 };
            for k in 0..j {
                s -= l[i * n + k] * l[j * n + k];
            }
            if i == j {
                l[i * n + i] = s.max(1e-300).sqrt();
            } else {
                l[i * n + j] = s / l[j * n + j];
            }
        }
    }
    l
}

/// Eigenvalues and eigenvectors (columns of v) of a symmetric matrix by cyclic Jacobi rotations.
fn jacobi(m: &mut [f64], n: usize) -> Vec<f64> {
    let mut v = vec![0.0; n * n];
    for i in 0..n {
        v[i * n + i] = 1.0;
    }
    for _ in 0..60 {
        let mut off = 0.0;
        for i in 0..n {
            for j in (i + 1)..n {
                off += m[i * n + j] * m[i * n + j];
            }
        }
        if off < 1e-22 {
            break;
        }
        for p in 0..n {
            for q in (p + 1)..n {
                let apq = m[p * n + q];
                if apq.abs() < 1e-300 {
                    continue;
                }
                let theta = 0.5 * (2.0 * apq).atan2(m[q * n + q] - m[p * n + p]);
                let (s, c) = theta.sin_cos();
                for k in 0..n {
                    let (akp, akq) = (m[k * n + p], m[k * n + q]);
                    m[k * n + p] = c * akp - s * akq;
                    m[k * n + q] = s * akp + c * akq;
                }
                for k in 0..n {
                    let (apk, aqk) = (m[p * n + k], m[q * n + k]);
                    m[p * n + k] = c * apk - s * aqk;
                    m[q * n + k] = s * apk + c * aqk;
                }
                for k in 0..n {
                    let (vkp, vkq) = (v[k * n + p], v[k * n + q]);
                    v[k * n + p] = c * vkp - s * vkq;
                    v[k * n + q] = s * vkp + c * vkq;
                }
            }
        }
    }
    v
}

/// Smallest lambda and its vector for a x = lambda c x.
fn geneig_min(a: &[f64], c: &[f64], n: usize) -> (f64, Vec<f64>) {
    let l = cholesky(c, n);
    // m = L^-1 a L^-T
    let mut y = vec![0.0; n * n]; // y = L^-1 a
    for col in 0..n {
        for i in 0..n {
            let mut s = a[i * n + col];
            for k in 0..i {
                s -= l[i * n + k] * y[k * n + col];
            }
            y[i * n + col] = s / l[i * n + i];
        }
    }
    let mut m = vec![0.0; n * n]; // m = y L^-T : solve m L^T = y row by row
    for row in 0..n {
        for j in 0..n {
            let mut s = y[row * n + j];
            for k in 0..j {
                s -= m[row * n + k] * l[j * n + k];
            }
            m[row * n + j] = s / l[j * n + j];
        }
    }
    for i in 0..n {
        for j in (i + 1)..n {
            let s = 0.5 * (m[i * n + j] + m[j * n + i]);
            m[i * n + j] = s;
            m[j * n + i] = s;
        }
    }
    let v = jacobi(&mut m, n);
    let mut best = 0;
    for i in 1..n {
        if m[i * n + i] < m[best * n + best] {
            best = i;
        }
    }
    // x = L^-T w
    let w: Vec<f64> = (0..n).map(|k| v[k * n + best]).collect();
    let mut x = vec![0.0; n];
    for i in (0..n).rev() {
        let mut s = w[i];
        for k in (i + 1)..n {
            s -= l[k * n + i] * x[k];
        }
        x[i] = s / l[i * n + i];
    }
    (m[best * n + best], x)
}

fn quotient(a: &[f64], c: &[f64], x: &[f64], n: usize) -> f64 {
    let (mut num, mut den) = (0.0, 0.0);
    for i in 0..n {
        for j in 0..n {
            num += x[i] * a[i * n + j] * x[j];
            den += x[i] * c[i * n + j] * x[j];
        }
    }
    num / den
}

/// (smallest generalized eigenvalue on the train run, quotient of its vector on the test run).
fn evaluate(cx: &Complex, v: &[Q], beta: f64, with_plaq: bool, sweeps: usize, seed: u64) -> (f64, f64) {
    let train = run_chain(cx, v, beta, with_plaq, sweeps, seed.wrapping_mul(2).wrapping_add(1));
    let test = run_chain(cx, v, beta, with_plaq, sweeps, seed.wrapping_mul(2).wrapping_add(2));
    let nb = train.nb;
    let (a1, c1) = train.matrices();
    let (a2, c2) = test.matrices();
    let (lam, x) = geneig_min(&a1, &c1, nb);
    (lam, quotient(&a2, &c2, &x, nb))
}

/// Mean and standard error of the test quotient over independent replicas (four threads).
fn replicas(cx: &Complex, v: &[Q], beta: f64, with_plaq: bool, sweeps: usize, nrep: usize, seed: u64) -> (f64, f64, f64) {
    let mut out: Vec<(f64, f64)> = Vec::new();
    let mut r = 0;
    while r < nrep {
        let hs: Vec<_> = (r..(r + 4).min(nrep))
            .map(|i| {
                let (cx, v) = (cx.clone(), v.to_vec());
                thread::spawn(move || evaluate(&cx, &v, beta, with_plaq, sweeps, seed.wrapping_add(1000 * i as u64 + 17)))
            })
            .collect();
        for h in hs {
            out.push(h.join().unwrap());
        }
        r += 4;
    }
    let n = out.len() as f64;
    let mt = out.iter().map(|o| o.1).sum::<f64>() / n;
    let se = if out.len() > 1 { (out.iter().map(|o| (o.1 - mt).powi(2)).sum::<f64>() / (n - 1.0) / n).sqrt() } else { f64::NAN };
    (out.iter().map(|o| o.0).sum::<f64>() / n, mt, se)
}

// ---------------------------------------------------------------- fields

fn scaled(q: Q, s: f64) -> Q {
    [q[0] * s, q[1] * s, q[2] * s, q[3] * s]
}

/// Signs on the links of the hypercube such that the plaquettes listed in `odd` have flux -1 and the others +1, if such
/// signs exist (solved by elimination over the field of two elements). Returns None otherwise.
fn signs_with_flux(cx: &Complex, odd: &[bool]) -> Option<Vec<f64>> {
    let (np, nl) = (cx.plaq.len(), cx.nl);
    let mut m: Vec<Vec<u8>> = (0..np)
        .map(|p| {
            let mut row = vec![0u8; nl + 1];
            for &(l, _) in &cx.plaq[p] {
                row[l] ^= 1;
            }
            row[nl] = odd[p] as u8;
            row
        })
        .collect();
    let mut pivots = Vec::new();
    let mut r = 0;
    for col in 0..nl {
        if let Some(i) = (r..np).find(|&i| m[i][col] == 1) {
            m.swap(r, i);
            for k in 0..np {
                if k != r && m[k][col] == 1 {
                    for j in 0..=nl {
                        m[k][j] ^= m[r][j];
                    }
                }
            }
            pivots.push(col);
            r += 1;
        }
    }
    if (r..np).any(|i| m[i][nl] == 1) {
        return None;
    }
    let mut s = vec![1.0; nl];
    for (i, &col) in pivots.iter().enumerate() {
        if m[i][nl] == 1 {
            s[col] = -1.0;
        }
    }
    Some(s)
}

fn read_field(path: &str) -> Vec<Q> {
    std::fs::read_to_string(path)
        .expect("field file")
        .lines()
        .filter(|l| !l.trim().is_empty() && !l.starts_with('#'))
        .map(|l| {
            let x: Vec<f64> = l.split_whitespace().map(|t| t.parse().unwrap()).collect();
            [x[0], x[1], x[2], x[3]]
        })
        .collect()
}

fn write_field(path: &str, v: &[Q], header: &str) {
    let mut s = format!("# {header}\n");
    for q in v {
        s += &format!("{:.6} {:.6} {:.6} {:.6}\n", q[0], q[1], q[2], q[3]);
    }
    std::fs::write(path, s).unwrap();
}

fn clip(q: &mut Q) {
    let n = dot(q, q).sqrt();
    if n > 3.0 {
        for e in q.iter_mut() {
            *e *= 3.0 / n;
        }
    }
}

// ---------------------------------------------------------------- modes

fn validate() {
    // V1: beta = 0, V = 0 on the hypercube: every link function has quotient 1 and the plaquette has 4.
    let cx = Complex::hypercube();
    println!("hypercube: {} links, {} plaquettes; plaquettes through a link: {:?}", cx.nl, cx.plaq.len(), cx.inc.iter().map(|x| x.len()).collect::<std::collections::BTreeSet<_>>());
    let v0 = vec![[0.0; 4]; cx.nl];
    let (lam, mt, se) = replicas(&cx, &v0, 0.0, false, 20000, 8, 1);
    println!("V1. beta = 0, V = 0, basis B1: smallest train eigenvalue {:.4}, test quotient {:.4} +- {:.4} (exact 1): {}", lam, mt, se, if ((mt - 1.0) / se).abs() <= 3.0 { "PASS" } else { "FAIL" });
    // quotient of the plaquette function alone at beta = 0: exactly 4
    let acc = run_chain(&cx, &v0, 0.0, true, 40000, 5);
    let (a, c) = acc.matrices();
    let nb = acc.nb;
    let mut x = vec![0.0; nb];
    x[4 * cx.nl] = 1.0;
    println!("    quotient of one plaquette function at beta = 0: {:.4} (exact 4)", quotient(&a, &c, &x, nb));
    // V2: one plaquette of four links, V = 0, beta = 1.3: R(w) = 4 exactly (both variances equal A'(beta)).
    let pq = Complex::plaquette();
    let vz = vec![[0.0; 4]; 4];
    let mut vals = Vec::new();
    for rep in 0..8 {
        let acc = run_chain(&pq, &vz, 1.3, true, 40000, 100 + rep);
        let (a, c) = acc.matrices();
        let mut x = vec![0.0; acc.nb];
        x[16] = 1.0;
        vals.push(quotient(&a, &c, &x, acc.nb));
    }
    let m = vals.iter().sum::<f64>() / 8.0;
    let se = (vals.iter().map(|x| (x - m).powi(2)).sum::<f64>() / 7.0 / 8.0).sqrt();
    let (aa, mpar, _) = moments(1.3);
    println!("V2. one plaquette, beta = 1.3: quotient of w {:.4} +- {:.4} (exact 4; A = {:.5}, A' = {:.5}): {}", m, se, aa, mpar, if ((m - 4.0) / se).abs() <= 3.0 { "PASS" } else { "FAIL" });
    // V3: mean plaquette of the hypercube, V = 0, beta = 1.0: heat bath against Metropolis.
    let beta = 1.0;
    let mean_plaq = |metropolis: bool, seed: u64| -> f64 {
        let mut rng = Rng::new(seed);
        let mut u: Vec<Q> = (0..cx.nl).map(|_| rng.haar()).collect();
        let mut s = 0.0;
        let n = 40000;
        for i in 0..n + 500 {
            if metropolis {
                cx.metropolis_sweep(&mut u, &v0, beta, &mut rng);
            } else {
                cx.heat_bath_sweep(&mut u, &v0, beta, &mut rng);
            }
            if i >= 500 {
                s += (0..cx.plaq.len()).map(|p| cx.wp(&u, p)).sum::<f64>() / cx.plaq.len() as f64;
            }
        }
        s / n as f64
    };
    let stat = |metropolis: bool| -> (f64, f64) {
        let v: Vec<f64> = (0..8).map(|r| mean_plaq(metropolis, 300 + r + if metropolis { 50 } else { 0 })).collect();
        let m = v.iter().sum::<f64>() / 8.0;
        (m, (v.iter().map(|x| (x - m).powi(2)).sum::<f64>() / 7.0 / 8.0).sqrt())
    };
    let (hb, ehb) = stat(false);
    let (me, eme) = stat(true);
    let z = (hb - me) / (ehb * ehb + eme * eme).sqrt();
    println!("V3. hypercube, V = 0, beta = 1: mean plaquette heat bath {:.5} +- {:.5}, Metropolis {:.5} +- {:.5}, difference {:+.2} standard errors: {}", hb, ehb, me, eme, z, if z.abs() <= 3.0 { "PASS" } else { "FAIL" });
}

fn scan(beta: f64, sweeps: usize, nrep: usize) {
    let cx = Complex::hypercube();
    let np = cx.plaq.len();
    let mut rng = Rng::new(777);
    let mut fields: Vec<(String, Vec<Q>)> = Vec::new();
    for &v in &[0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0] {
        fields.push((format!("S1 aligned v = {v}"), vec![scaled(ONE, v); cx.nl]));
    }
    // plaquette p has index order (mu < nu) blocks of four: orientation index = p / 4
    let all = vec![true; np];
    let one_orientation: Vec<bool> = (0..np).map(|p| p / 4 == 0).collect();
    let mut random_half;
    let s_half = loop {
        random_half = (0..np).map(|_| rng.u() < 0.5).collect::<Vec<bool>>();
        if let Some(s) = signs_with_flux(&cx, &random_half) {
            break s;
        }
    };
    let patterns = [("flux -1 through every plaquette", signs_with_flux(&cx, &all)), ("flux -1 through the plaquettes of one orientation", signs_with_flux(&cx, &one_orientation)), ("flux -1 through a random set of plaquettes", Some(s_half))];
    for (name, s) in patterns.iter() {
        match s {
            None => println!("S2 {name}: no such signs exist on the hypercube"),
            Some(s) => {
                for &v in &[1.0, 2.0, 3.0] {
                    fields.push((format!("S2 signs, {name}, v = {v}"), s.iter().map(|x| scaled(ONE, v * x)).collect()));
                }
            }
        }
    }
    let units: [Q; 4] = [[1.0, 0.0, 0.0, 0.0], [0.0, 1.0, 0.0, 0.0], [0.0, 0.0, 1.0, 0.0], [0.0, 0.0, 0.0, 1.0]];
    let dirs: Vec<Q> = (0..cx.nl).map(|_| rng.haar()).collect();
    for &v in &[1.0, 2.0, 3.0] {
        fields.push((format!("S3 V = v q_mu (1, i, j, k by direction), v = {v}"), (0..cx.nl).map(|l| scaled(units[l / 8], v)).collect()));
        fields.push((format!("S3 random directions, |V| = {v}"), dirs.iter().map(|q| scaled(*q, v)).collect()));
    }
    println!("scan at beta = {beta}, basis B1, {sweeps} sweeps per run, {nrep} replicas (train and test runs each)");
    println!("{:<70} {:>10} {:>10} {:>8}", "field", "train min", "test R", "+-");
    for (i, (name, v)) in fields.iter().enumerate() {
        let (lam, mt, se) = replicas(&cx, v, beta, false, sweeps, nrep, 5000 + 97 * i as u64);
        println!("{:<70} {:>10.4} {:>10.4} {:>8.4}", name, lam, mt, se);
        write_field(&format!("field_scan_beta{beta}_{i:02}.txt"), v, name);
    }
}

fn anneal(beta: f64, start: &str, seed: u64, moves: usize, sweeps: usize, out: &str) {
    let cx = Complex::hypercube();
    let mut rng = Rng::new(seed);
    let mut v: Vec<Q> = if start == "random" { (0..cx.nl).map(|_| scaled(rng.haar(), 3.0 * rng.u())).collect() } else { read_field(start) };
    let crn = 424242 + seed; // common random numbers for every evaluation of this run
    let obj = |v: &[Q]| evaluate(&cx, v, beta, false, sweeps, crn).1;
    let mut cur = obj(&v);
    let (mut best, mut vbest) = (cur, v.clone());
    println!("anneal beta = {beta}, start {start}, seed {seed}, {moves} moves, {sweeps} sweeps per run, basis B1, common random numbers");
    println!("move 0: value {:.4}", cur);
    // sites of each link, for the rotation move
    let mut ends = vec![(0usize, 0usize); cx.nl];
    let mut nl = 0;
    for mu in 0..4 {
        for x in 0..16usize {
            if x >> mu & 1 == 0 {
                ends[nl] = (x, x | 1 << mu);
                nl += 1;
            }
        }
    }
    for mv in 1..=moves {
        let temp = 0.02 * (0.1f64).powf(mv as f64 / moves as f64);
        let mut w = v.clone();
        let kind = rng.u();
        if kind < 0.1 {
            // rotation at one site: an exact symmetry of the problem, kept because it was registered
            let x = (rng.next() % 16) as usize;
            let n = rng.dir3();
            let a = 0.5 * rng.gauss();
            let g = [a.cos(), a.sin() * n[0], a.sin() * n[1], a.sin() * n[2]];
            for l in 0..cx.nl {
                if ends[l].0 == x {
                    w[l] = qmul(&g, &w[l]);
                }
                if ends[l].1 == x {
                    w[l] = qmul(&w[l], &qconj(&g));
                }
            }
        } else {
            let l = (rng.next() % cx.nl as u64) as usize;
            if kind < 0.2 {
                w[l] = scaled(w[l], -1.0);
            } else if kind < 0.4 {
                let f = (0.4 * rng.gauss()).exp();
                w[l] = scaled(w[l], f);
            } else {
                for e in w[l].iter_mut() {
                    *e += 0.6 * rng.gauss();
                }
            }
            clip(&mut w[l]);
        }
        let val = obj(&w);
        if val < cur || rng.u() < ((cur - val) / temp).exp() {
            v = w;
            cur = val;
            if cur < best {
                best = cur;
                vbest = v.clone();
            }
        }
        if mv % 50 == 0 {
            println!("move {mv}: current {:.4}, best {:.4}, temperature {:.4}", cur, best, temp);
        }
    }
    write_field(out, &vbest, &format!("annealed at beta {beta} from {start}, seed {seed}, best value {:.4} with common random numbers", best));
    println!("best value with common random numbers {:.4}; field written to {out}", best);
}

fn final_eval(beta: f64, file: &str, sweeps: usize, nrep: usize, seed: u64) {
    let cx = Complex::hypercube();
    let v = read_field(file);
    assert!(v.len() == cx.nl);
    let norms: Vec<f64> = v.iter().map(|q| dot(q, q).sqrt()).collect();
    let (l1, m1, e1) = replicas(&cx, &v, beta, false, sweeps, nrep, seed);
    let (l2, m2, e2) = replicas(&cx, &v, beta, true, sweeps, nrep, seed + 7);
    println!("{file} at beta = {beta}: |V| from {:.3} to {:.3}; {sweeps} sweeps, {nrep} replicas", norms.iter().cloned().fold(f64::MAX, f64::min), norms.iter().cloned().fold(0.0, f64::max));
    println!("    basis B1: train min {:.4}, test R {:.4} +- {:.4}", l1, m1, e1);
    println!("    basis B2: train min {:.4}, test R {:.4} +- {:.4}   (R + 3 sigma = {:.4}; refutes (K_2) if below .5)", l2, m2, e2, m2 + 3.0 * e2);
}

// ---------------------------------------------------------------- addendum 1: table, local search, time lags

fn table(beta: f64, sweeps: usize, nrep: usize, files: &[String]) {
    let cx = Complex::hypercube();
    println!("table at beta = {beta}, basis B1, {sweeps} sweeps per run, {nrep} replicas (train and test runs each)");
    println!("{:<60} {:>10} {:>10} {:>8}", "field file", "train min", "test R", "+-");
    for (i, f) in files.iter().enumerate() {
        let v = read_field(f);
        assert!(v.len() == cx.nl);
        let (lam, mt, se) = replicas(&cx, &v, beta, false, sweeps, nrep, 90000 + 131 * i as u64);
        let name = f.rsplit('/').next().unwrap();
        println!("{:<60} {:>10.4} {:>10.4} {:>8.4}", name, lam, mt, se);
    }
}

fn local(beta: f64, file: &str, sweeps: usize, nrep: usize, out: &str) {
    let cx = Complex::hypercube();
    let mut v = read_field(file);
    let mut seed = 31337u64;
    let mut eval = |v: &[Q]| {
        seed += 7919;
        let (_, m, e) = replicas(&cx, v, beta, false, sweeps, nrep, seed);
        (m, e)
    };
    let (mut cur, mut ecur) = eval(&v);
    println!("local search at beta = {beta} from {file}: start {:.4} +- {:.4}; {sweeps} sweeps, {nrep} replicas", cur, ecur);
    let th = std::f64::consts::PI / 6.0;
    for pass in 0..2 {
        let mut accepted = 0;
        for l in 0..cx.nl {
            for trial in 0..7 {
                let mut w = v.clone();
                if trial == 0 {
                    w[l] = scaled(w[l], 0.8);
                } else {
                    let a = (trial - 1) / 2;
                    let sg = if trial % 2 == 1 { 1.0 } else { -1.0 };
                    let mut r = [th.cos(), 0.0, 0.0, 0.0];
                    r[1 + a] = sg * th.sin();
                    w[l] = qmul(&w[l], &r);
                }
                let (val, e) = eval(&w);
                if val - cur < -2.0 * (e * e + ecur * ecur).sqrt() {
                    println!("  pass {pass} link {l} trial {trial}: {:.4} -> {:.4} +- {:.4}, accepted", cur, val, e);
                    v = w;
                    cur = val;
                    ecur = e;
                    accepted += 1;
                }
            }
        }
        println!("pass {pass}: {accepted} changes accepted, value {:.4} +- {:.4}", cur, ecur);
    }
    write_field(out, &v, &format!("local search at beta {beta} from {file}, last accepted value {:.4}", cur));
    println!("field written to {out}");
}

/// Draw link l from its conditional law.
fn heat_bath_link(cx: &Complex, u: &mut [Q], v: &[Q], beta: f64, l: usize, rng: &mut Rng) {
    let k = cx.field(u, v, beta, l);
    let kappa = dot(&k, &k).sqrt();
    if kappa < 1e-12 {
        u[l] = rng.haar();
        return;
    }
    let c = [k[0] / kappa, k[1] / kappa, k[2] / kappa, k[3] / kappa];
    let s = rng.tilt(kappa);
    let n = rng.dir3();
    let t = (1.0 - s * s).max(0.0).sqrt();
    let mut x = qmul(&[s, t * n[0], t * n[1], t * n[2]], &c);
    let z = dot(&x, &x).sqrt();
    for e in x.iter_mut() {
        *e /= z;
    }
    u[l] = x;
}

const NLAG: usize = 6;

/// One replica of the lag measurement. Returns (closed-form quotient of the train vector on an independent run,
/// 32 (1 - C(1)/C(0)) from single steps, G_0 .. G_4).
fn lag_replica(cx: &Complex, v: &[Q], beta: f64, train_sweeps: usize, units: usize, seed: u64) -> Vec<f64> {
    let nlinks = cx.nl as f64;
    let train = run_chain(cx, v, beta, false, train_sweeps, seed.wrapping_mul(3).wrapping_add(1));
    let nb = train.nb;
    let (a1, c1) = train.matrices();
    let (_, x) = geneig_min(&a1, &c1, nb);
    let test = run_chain(cx, v, beta, false, train_sweeps, seed.wrapping_mul(3).wrapping_add(2));
    let (a2, c2) = test.matrices();
    let closed = quotient(&a2, &c2, &x, nb);
    // time series with random choice of the link
    let mut rng = Rng::new(seed.wrapping_mul(3).wrapping_add(3));
    let mut u: Vec<Q> = (0..cx.nl).map(|_| rng.haar()).collect();
    for _ in 0..500 {
        cx.heat_bath_sweep(&mut u, v, beta, &mut rng);
    }
    let fval = |u: &[Q]| -> f64 { (0..cx.nl).map(|l| (0..4).map(|i| x[4 * l + i] * u[l][i]).sum::<f64>()).sum() };
    let mut f = fval(&u);
    let mut series = Vec::with_capacity(units);
    let (mut s_f, mut s_ff, mut s_fg, mut ns) = (0.0, 0.0, 0.0, 0.0);
    for t in 0..units {
        for _ in 0..cx.nl {
            let l = (rng.next() % cx.nl as u64) as usize;
            let old = u[l];
            heat_bath_link(cx, &mut u, v, beta, l, &mut rng);
            let mut g = f;
            for i in 0..4 {
                g += x[4 * l + i] * (u[l][i] - old[i]);
            }
            s_f += 0.5 * (f + g);
            s_ff += 0.5 * (f * f + g * g);
            s_fg += f * g;
            ns += 1.0;
            f = g;
        }
        if t % 4096 == 0 {
            f = fval(&u); // remove accumulated rounding
        }
        series.push(f);
    }
    let mean1 = s_f / ns;
    let c0 = s_ff / ns - mean1 * mean1;
    let c1s = s_fg / ns - mean1 * mean1;
    let mut out = vec![closed, nlinks * (1.0 - c1s / c0)];
    let n = series.len();
    let mean = series.iter().sum::<f64>() / n as f64;
    let cov: Vec<f64> = (0..NLAG).map(|tau| (0..n - tau).map(|t| (series[t] - mean) * (series[t + tau] - mean)).sum::<f64>() / (n - tau) as f64).collect();
    for tau in 0..NLAG - 1 {
        let r = cov[tau + 1] / cov[tau];
        out.push(if r > 0.0 { nlinks * (1.0 - r.powf(1.0 / nlinks)) } else { f64::NAN });
    }
    out
}

fn lag_stats(cx: &Complex, v: &[Q], beta: f64, train_sweeps: usize, units: usize, nrep: usize, seed: u64) -> Vec<(f64, f64)> {
    let mut rows: Vec<Vec<f64>> = Vec::new();
    let mut r = 0;
    while r < nrep {
        let hs: Vec<_> = (r..(r + 4).min(nrep))
            .map(|i| {
                let (cx, v) = (cx.clone(), v.to_vec());
                thread::spawn(move || lag_replica(&cx, &v, beta, train_sweeps, units, seed.wrapping_add(7001 * i as u64 + 5)))
            })
            .collect();
        for h in hs {
            rows.push(h.join().unwrap());
        }
        r += 4;
    }
    let n = rows.len() as f64;
    (0..rows[0].len())
        .map(|k| {
            let m = rows.iter().map(|x| x[k]).sum::<f64>() / n;
            (m, (rows.iter().map(|x| (x[k] - m).powi(2)).sum::<f64>() / (n - 1.0) / n).sqrt())
        })
        .collect()
}

fn lag(beta: f64, file: &str, train_sweeps: usize, units: usize, nrep: usize, seed: u64) {
    let cx = Complex::hypercube();
    let v = if file == "zero" { vec![[0.0; 4]; cx.nl] } else { read_field(file) };
    let st = lag_stats(&cx, &v, beta, train_sweeps, units, nrep, seed);
    println!("lag: {file} at beta = {beta}; vector from {train_sweeps} sweeps, {units} unit times per replica, {nrep} replicas, seed {seed}");
    println!("    closed-form quotient of the vector          {:.4} +- {:.4}", st[0].0, st[0].1);
    println!("    32 (1 - C(1)/C(0)) from single steps        {:.4} +- {:.4}", st[1].0, st[1].1);
    for tau in 0..NLAG - 1 {
        let (m, e) = st[2 + tau];
        println!("    G_{tau} = {:.4} +- {:.4}    (G + 3 sigma = {:.4})", m, e, m + 3.0 * e);
    }
}

fn lagcheck() {
    let cx = Complex::hypercube();
    let v0 = vec![[0.0; 4]; cx.nl];
    let st = lag_stats(&cx, &v0, 0.0, 20000, 400000, 8, 11);
    println!("V4. beta = 0, V = 0: closed form {:.4} +- {:.4}, single steps {:.4} +- {:.4}", st[0].0, st[0].1, st[1].0, st[1].1);
    let mut ok = true;
    for tau in 0..NLAG - 1 {
        let (m, e) = st[2 + tau];
        let pass = ((m - 1.0) / e).abs() <= 3.0;
        ok &= pass;
        println!("    G_{tau} = {:.4} +- {:.4} (exact 1): {}", m, e, if pass { "PASS" } else { "FAIL" });
    }
    println!("V4: {}", if ok { "PASS" } else { "FAIL" });
    // V5: three fields of the scan at beta = 1
    let aligned = vec![scaled(ONE, 2.0); cx.nl];
    let one: Vec<bool> = (0..cx.plaq.len()).map(|p| p / 4 == 0).collect();
    let s = signs_with_flux(&cx, &one).unwrap();
    let signs: Vec<Q> = s.iter().map(|x| scaled(ONE, 3.0 * x)).collect();
    let mut rng = Rng::new(99);
    let random: Vec<Q> = (0..cx.nl).map(|_| scaled(rng.haar(), 3.0)).collect();
    for (name, v) in [("aligned v = 2", aligned), ("signs, one orientation, v = 3", signs), ("random directions, |V| = 3", random)] {
        let st = lag_stats(&cx, &v, 1.0, 50000, 400000, 8, 23);
        let z = (st[0].0 - st[1].0) / (st[0].1 * st[0].1 + st[1].1 * st[1].1).sqrt();
        println!("V5. {name}, beta = 1: closed form {:.4} +- {:.4}, single steps {:.4} +- {:.4}, difference {:+.2} standard errors: {}", st[0].0, st[0].1, st[1].0, st[1].1, z, if z.abs() <= 3.0 { "PASS" } else { "FAIL" });
        print!("    ");
        for tau in 0..NLAG - 1 {
            print!("G_{tau} = {:.4}({:.0})  ", st[2 + tau].0, 1e4 * st[2 + tau].1);
        }
        println!();
    }
}

// ---------------------------------------------------------------- addendum 2: basis B4 (links and their conditional means)

/// Conditional mean of link l given the others: A(|K|) K/|K|.
fn cond_mean(cx: &Complex, u: &[Q], v: &[Q], beta: f64, l: usize) -> Q {
    let k = cx.field(u, v, beta, l);
    let kappa = dot(&k, &k).sqrt();
    if kappa < 1e-12 {
        return [0.0; 4];
    }
    let (a, _, _) = moments(kappa);
    scaled(k, a / kappa)
}

/// Sums for basis B4: phi = (U, M), 8 nl functions. a_um_rs is a second estimate of the block <U, h M> by drawing
/// the link again, kept as a check of the estimator used for the block <M, h M>.
struct Acc4 {
    nb: usize,
    n: f64,
    s1: Vec<f64>,
    s2: Vec<f64>,
    a: Vec<f64>,
    a_um_rs: Vec<f64>,
}

fn run_chain4(cx: &Complex, v: &[Q], beta: f64, sweeps: usize, seed: u64) -> Acc4 {
    let nl = cx.nl;
    let nh = 4 * nl;
    let nb = 8 * nl;
    let nbrs: Vec<Vec<usize>> = (0..nl)
        .map(|j| {
            let mut w: Vec<usize> = Vec::new();
            for &(p, _) in &cx.inc[j] {
                for &(l, _) in &cx.plaq[p] {
                    if l != j && !w.contains(&l) {
                        w.push(l);
                    }
                }
            }
            w
        })
        .collect();
    let mut rng = Rng::new(seed);
    let mut u: Vec<Q> = (0..nl).map(|_| rng.haar()).collect();
    for _ in 0..300 {
        cx.heat_bath_sweep(&mut u, v, beta, &mut rng);
    }
    let mut acc = Acc4 { nb, n: 0.0, s1: vec![0.0; nb], s2: vec![0.0; nb * nb], a: vec![0.0; nb * nb], a_um_rs: vec![0.0; nh * nh] };
    let mut phi = vec![0.0; nb];
    let mut dm: Vec<Q> = Vec::with_capacity(16);
    for _ in 0..sweeps {
        for j in 0..nl {
            dm.clear();
            for &l in &nbrs[j] {
                dm.push(cond_mean(cx, &u, v, beta, l));
            }
            let old = u[j];
            heat_bath_link(cx, &mut u, v, beta, j, &mut rng);
            for (i, &l) in nbrs[j].iter().enumerate() {
                let m = cond_mean(cx, &u, v, beta, l);
                for c in 0..4 {
                    dm[i][c] = m[c] - dm[i][c];
                }
            }
            for (i1, &l1) in nbrs[j].iter().enumerate() {
                for c1 in 0..4 {
                    let x = 0.5 * dm[i1][c1];
                    let row = (nh + 4 * l1 + c1) * nb + nh;
                    for (i2, &l2) in nbrs[j].iter().enumerate() {
                        for c2 in 0..4 {
                            acc.a[row + 4 * l2 + c2] += x * dm[i2][c2];
                        }
                    }
                }
            }
            for c1 in 0..4 {
                let x = 0.5 * (u[j][c1] - old[c1]);
                for (i2, &l2) in nbrs[j].iter().enumerate() {
                    for c2 in 0..4 {
                        acc.a_um_rs[(4 * j + c1) * nh + 4 * l2 + c2] += x * dm[i2][c2];
                    }
                }
            }
        }
        // equal-time part
        for l in 0..nl {
            let k = cx.field(&u, v, beta, l);
            let kappa = dot(&k, &k).sqrt();
            let (a, mpar, mperp) = moments(kappa);
            let c = if kappa > 1e-12 { [k[0] / kappa, k[1] / kappa, k[2] / kappa, k[3] / kappa] } else { ONE };
            for i in 0..4 {
                phi[4 * l + i] = u[l][i];
                phi[nh + 4 * l + i] = if kappa > 1e-12 { a * c[i] } else { 0.0 };
                for j in 0..4 {
                    acc.a[(4 * l + i) * nb + 4 * l + j] += (mpar - mperp) * c[i] * c[j] + if i == j { mperp } else { 0.0 };
                }
            }
        }
        acc.n += 1.0;
        for i in 0..nb {
            acc.s1[i] += phi[i];
            let pi = phi[i];
            let row = &mut acc.s2[i * nb..(i + 1) * nb];
            for j in i..nb {
                row[j] += pi * phi[j];
            }
        }
        for i in 0..nh {
            let d = phi[i] - phi[nh + i];
            let row = &mut acc.a[i * nb + nh..(i + 1) * nb];
            for j in 0..nh {
                row[j] += d * phi[nh + j];
            }
        }
    }
    acc
}

impl Acc4 {
    /// (numerator matrix, covariance matrix), both symmetric, nb x nb.
    fn matrices(&self) -> (Vec<f64>, Vec<f64>) {
        let nb = self.nb;
        let nh = nb / 2;
        let mut c = vec![0.0; nb * nb];
        let mut a = vec![0.0; nb * nb];
        for i in 0..nb {
            for j in 0..nb {
                let (lo, hi) = if i <= j { (i, j) } else { (j, i) };
                c[i * nb + j] = self.s2[lo * nb + hi] / self.n - self.s1[i] * self.s1[j] / (self.n * self.n);
            }
        }
        for i in 0..nh {
            for j in 0..nh {
                a[i * nb + j] = self.a[i * nb + j] / self.n; // block U U: closed form, symmetric
                let um = self.a[i * nb + nh + j] / self.n; // block U M
                a[i * nb + nh + j] = um;
                a[(nh + j) * nb + i] = um;
                a[(nh + i) * nb + nh + j] = 0.5 * (self.a[(nh + i) * nb + nh + j] + self.a[(nh + j) * nb + nh + i]) / self.n;
            }
        }
        (a, c)
    }
}

/// Restriction of an nb x nb matrix to the span of the rows of t (k x nb).
fn restrict(m: &[f64], nb: usize, t: &[Vec<f64>]) -> Vec<f64> {
    let k = t.len();
    let mt: Vec<Vec<f64>> = t.iter().map(|row| (0..nb).map(|i| (0..nb).map(|j| m[i * nb + j] * row[j]).sum()).collect()).collect();
    let mut out = vec![0.0; k * k];
    for a in 0..k {
        for b in 0..k {
            out[a * k + b] = (0..nb).map(|i| t[a][i] * mt[b][i]).sum();
        }
    }
    out
}

/// The kk slowest vectors of the pencil (a, c), by repeated deflation is avoided: all eigenvectors from one solve.
fn geneig_lowest(a: &[f64], c: &[f64], n: usize, kk: usize) -> Vec<Vec<f64>> {
    let l = cholesky(c, n);
    let mut y = vec![0.0; n * n];
    for col in 0..n {
        for i in 0..n {
            let mut s = a[i * n + col];
            for k in 0..i {
                s -= l[i * n + k] * y[k * n + col];
            }
            y[i * n + col] = s / l[i * n + i];
        }
    }
    let mut m = vec![0.0; n * n];
    for row in 0..n {
        for j in 0..n {
            let mut s = y[row * n + j];
            for k in 0..j {
                s -= m[row * n + k] * l[j * n + k];
            }
            m[row * n + j] = s / l[j * n + j];
        }
    }
    for i in 0..n {
        for j in (i + 1)..n {
            let s = 0.5 * (m[i * n + j] + m[j * n + i]);
            m[i * n + j] = s;
            m[j * n + i] = s;
        }
    }
    let v = jacobi(&mut m, n);
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&p, &q| m[p * n + p].partial_cmp(&m[q * n + q]).unwrap());
    order[..kk]
        .iter()
        .map(|&b| {
            let w: Vec<f64> = (0..n).map(|k| v[k * n + b]).collect();
            let mut x = vec![0.0; n];
            for i in (0..n).rev() {
                let mut s = w[i];
                for k in (i + 1)..n {
                    s -= l[k * n + i] * x[k];
                }
                x[i] = s / l[i * n + i];
            }
            x
        })
        .collect()
}

/// One replica: test quotients of train vectors for (B1; span{f, hf}; span of f_i, h f_i for the 8 slowest f_i; all of B4),
/// then the two estimates of <f, h (x.M)> for the check.
fn means_replica(cx: &Complex, v: &[Q], beta: f64, sweeps: usize, seed: u64) -> Vec<f64> {
    let train = run_chain4(cx, v, beta, sweeps, seed.wrapping_mul(5).wrapping_add(1));
    let test = run_chain4(cx, v, beta, sweeps, seed.wrapping_mul(5).wrapping_add(2));
    let nb = train.nb;
    let nh = nb / 2;
    let (a1, c1) = train.matrices();
    let (a2, c2) = test.matrices();
    let sub = |m: &[f64]| -> Vec<f64> { (0..nh * nh).map(|k| m[(k / nh) * nb + k % nh]).collect() };
    let (a1u, c1u) = (sub(&a1), sub(&c1));
    let slow = geneig_lowest(&a1u, &c1u, nh, 8);
    let embed = |x: &[f64], with_m: bool| -> Vec<f64> {
        let mut r = vec![0.0; nb];
        for i in 0..nh {
            r[i] = x[i];
            if with_m {
                r[nh + i] = -x[i];
            }
        }
        r
    };
    let mut out = Vec::new();
    // B1
    out.push(quotient(&a2, &c2, &embed(&slow[0], false), nb));
    // Krylov spaces
    for kk in [1usize, 8] {
        let mut t: Vec<Vec<f64>> = Vec::new();
        for x in &slow[..kk] {
            t.push(embed(x, false));
            t.push(embed(x, true));
        }
        let (ar, cr) = (restrict(&a1, nb, &t), restrict(&c1, nb, &t));
        let (_, y) = geneig_min(&ar, &cr, 2 * kk);
        let full: Vec<f64> = (0..nb).map(|i| (0..2 * kk).map(|a| y[a] * t[a][i]).sum()).collect();
        out.push(quotient(&a2, &c2, &full, nb));
    }
    // all of B4
    let (_, x4) = geneig_min(&a1, &c1, nb);
    out.push(quotient(&a2, &c2, &x4, nb));
    // check of the estimator with a drawn link: <f, h (x.M)> in two ways on the test run
    let x = &slow[0];
    let (mut direct, mut redrawn) = (0.0, 0.0);
    for i in 0..nh {
        for j in 0..nh {
            direct += x[i] * a2[i * nb + nh + j] * x[j];
            redrawn += x[i] * 0.5 * (test.a_um_rs[i * nh + j] + test.a_um_rs[j * nh + i]) / test.n * x[j];
        }
    }
    let norm: f64 = (0..nh).map(|i| (0..nh).map(|j| x[i] * c2[i * nb + j] * x[j]).sum::<f64>()).sum();
    out.push(direct / norm);
    out.push(redrawn / norm);
    out.push((direct - redrawn) / norm);
    out
}

fn means(beta: f64, file: &str, sweeps: usize, nrep: usize, seed: u64) {
    let cx = Complex::hypercube();
    let v = if file == "zero" { vec![[0.0; 4]; cx.nl] } else { read_field(file) };
    let mut rows: Vec<Vec<f64>> = Vec::new();
    let mut r = 0;
    while r < nrep {
        let hs: Vec<_> = (r..(r + 4).min(nrep))
            .map(|i| {
                let (cx, v) = (cx.clone(), v.clone());
                thread::spawn(move || means_replica(&cx, &v, beta, sweeps, seed.wrapping_add(9001 * i as u64 + 3)))
            })
            .collect();
        for h in hs {
            rows.push(h.join().unwrap());
        }
        r += 4;
    }
    let n = rows.len() as f64;
    let st: Vec<(f64, f64)> = (0..rows[0].len())
        .map(|k| {
            let m = rows.iter().map(|x| x[k]).sum::<f64>() / n;
            (m, (rows.iter().map(|x| (x[k] - m).powi(2)).sum::<f64>() / (n - 1.0) / n).sqrt())
        })
        .collect();
    println!("means: {file} at beta = {beta}; {sweeps} sweeps per run, {nrep} replicas, seed {seed}; vectors from one run, values from another");
    let names = ["B1 (link components)", "span of f and h f, f the best of B1", "span of f_i and h f_i, 8 slowest of B1", "B4 (link components and conditional means)"];
    for k in 0..4 {
        println!("    {:<46} {:.4} +- {:.4}    (value + 3 sigma = {:.4})", names[k], st[k].0, st[k].1, st[k].0 + 3.0 * st[k].1);
    }
    println!("    check <f, h (x.M)>/<f,f>: direct {:.5} +- {:.5}, with a drawn link {:.5} +- {:.5}, difference {:+.5} +- {:.5}", st[4].0, st[4].1, st[5].0, st[5].1, st[6].0, st[6].1);
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let p = |i: usize| a[i].parse::<f64>().unwrap();
    let n = |i: usize| a[i].parse::<usize>().unwrap();
    match a.get(1).map(|s| s.as_str()) {
        Some("validate") => validate(),
        Some("scan") => scan(p(2), n(3), n(4)),
        Some("anneal") => anneal(p(2), &a[3], n(4) as u64, n(5), n(6), &a[7]),
        Some("final") => final_eval(p(2), &a[3], n(4), n(5), n(6) as u64),
        Some("table") => table(p(2), n(3), n(4), &a[5..]),
        Some("local") => local(p(2), &a[3], n(4), n(5), &a[6]),
        Some("lag") => lag(p(2), &a[3], n(4), n(5), n(6), n(7) as u64),
        Some("lagcheck") => lagcheck(),
        Some("means") => means(p(2), &a[3], n(4), n(5), n(6) as u64),
        _ => println!("usage: validate | scan <beta> <sweeps> <replicas> | anneal <beta> <file or random> <seed> <moves> <sweeps> <out> | final <beta> <file> <sweeps> <replicas> <seed>"),
    }
}
