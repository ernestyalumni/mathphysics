// YM-GLUE16: independent.rs of YM-GLUE14 (Kimi K3.1 Pro, repaired) with links held on lines of spacing b; patch by claude-mac-b.
// Independent program for YM-GLUE14, written by Kimi K3.1 Pro from a description of the model.
// Read line by line by claude-mac-b; two repairs (random streams; equation for B), marked below.
use std::env;
use std::f64::consts::PI;
use std::thread;

#[derive(Clone, Copy, Debug)]
struct Q([f64; 4]);

impl Q {
    #[inline] fn zero() -> Q { Q([0.0; 4]) }
    #[inline] fn one() -> Q { Q([1.0, 0.0, 0.0, 0.0]) }
    #[inline] fn add(self, b: Q) -> Q {
        Q([self.0[0] + b.0[0], self.0[1] + b.0[1],
           self.0[2] + b.0[2], self.0[3] + b.0[3]])
    }
    #[inline] fn sub(self, b: Q) -> Q {
        Q([self.0[0] - b.0[0], self.0[1] - b.0[1],
           self.0[2] - b.0[2], self.0[3] - b.0[3]])
    }
    #[inline] fn scale(self, a: f64) -> Q {
        Q([a * self.0[0], a * self.0[1], a * self.0[2], a * self.0[3]])
    }
    #[inline] fn dot(self, b: Q) -> f64 {
        self.0[0] * b.0[0] + self.0[1] * b.0[1]
            + self.0[2] * b.0[2] + self.0[3] * b.0[3]
    }
    #[inline] fn norm2(self) -> f64 { self.dot(self) }
    #[inline] fn norm(self) -> f64 { self.norm2().sqrt() }
    #[inline] fn normalized(self) -> Q { self.scale(1.0 / self.norm()) }
    #[inline] fn conj(self) -> Q {
        Q([self.0[0], -self.0[1], -self.0[2], -self.0[3]])
    }
    #[inline]
    fn mul(self, b: Q) -> Q {
        let a = self.0;
        let b = b.0;
        Q([
            a[0]*b[0] - a[1]*b[1] - a[2]*b[2] - a[3]*b[3],
            a[0]*b[1] + a[1]*b[0] + a[2]*b[3] - a[3]*b[2],
            a[0]*b[2] - a[1]*b[3] + a[2]*b[0] + a[3]*b[1],
            a[0]*b[3] + a[1]*b[2] - a[2]*b[1] + a[3]*b[0],
        ])
    }
    #[inline]
    fn imaginary_basis(i: usize) -> Q {
        let mut q = Q::zero();
        q.0[i + 1] = 1.0;
        q
    }
}

struct Rng {
    state: u64,
    spare: Option<f64>,
}

impl Rng {
    fn new(seed: u64) -> Rng { Rng { state: seed, spare: None } }

    #[inline]
    fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e3779b97f4a7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
        z ^ (z >> 31)
    }

    #[inline]
    fn open(&mut self) -> f64 {
        ((self.next_u64() >> 11) as f64 + 0.5) * (1.0 / 9007199254740992.0)
    }

    fn normal(&mut self) -> f64 {
        if let Some(x) = self.spare.take() { return x; }
        let r = (-2.0 * self.open().ln()).sqrt();
        let th = 2.0 * PI * self.open();
        self.spare = Some(r * th.sin());
        r * th.cos()
    }

    fn index(&mut self, n: usize) -> usize {
        ((self.open() * n as f64) as usize).min(n - 1)
    }
}

fn random_q(rng: &mut Rng) -> Q {
    loop {
        let q = Q([rng.normal(), rng.normal(), rng.normal(), rng.normal()]);
        if q.norm2() > 1.0e-24 { return q.normalized(); }
    }
}

fn random_tangent(u: Q, rng: &mut Rng) -> Q {
    loop {
        let v = Q([rng.normal(), rng.normal(), rng.normal(), rng.normal()]);
        let p = v.sub(u.scale(v.dot(u)));
        if p.norm2() > 1.0e-24 { return p.normalized(); }
    }
}

struct Topology {
    l: usize,
    n_sites: usize,
    plus: Vec<[usize; 4]>,
    minus: Vec<[usize; 4]>,
    even: Vec<usize>,
    odd: Vec<usize>,
}

#[inline] fn link_index(site: usize, mu: usize) -> usize { 4 * site + mu }

fn flat(c: [usize; 4], l: usize) -> usize {
    c[0] + l * (c[1] + l * (c[2] + l * c[3]))
}

impl Topology {
    fn new(l: usize) -> Topology {
        let n_sites = l.pow(4);
        let mut plus = Vec::with_capacity(n_sites);
        let mut minus = Vec::with_capacity(n_sites);
        let mut even = Vec::new();
        let mut odd = Vec::new();

        for site in 0..n_sites {
            let mut z = site;
            let mut c = [0usize; 4];
            for a in 0..4 {
                c[a] = z % l;
                z /= l;
            }
            if c.iter().sum::<usize>() % 2 == 0 { even.push(site); }
            else { odd.push(site); }

            let mut p = [0usize; 4];
            let mut m = [0usize; 4];
            for mu in 0..4 {
                let mut cp = c;
                let mut cm = c;
                cp[mu] = (cp[mu] + 1) % l;
                cm[mu] = (cm[mu] + l - 1) % l;
                p[mu] = flat(cp, l);
                m[mu] = flat(cm, l);
            }
            plus.push(p);
            minus.push(m);
        }
        Topology { l, n_sites, plus, minus, even, odd }
    }
}

// K and its product-rule derivative for one oriented link.
fn staple(top: &Topology, u: &[Q], d: &[Q], site: usize, mu: usize, beta: f64) -> (Q, Q) {
    let mut k = Q::zero();
    let mut dk = Q::zero();
    let xmu = top.plus[site][mu];

    for nu in 0..4 {
        if nu == mu { continue; }

        // Forward plaquette: S = U_nu(x) U_mu(x+nu) U_nu(x+mu)^*.
        let xnu = top.plus[site][nu];
        let i0 = link_index(site, nu);
        let i1 = link_index(xmu, nu);
        let i2 = link_index(xnu, mu);
        let v0 = u[i0];
        let v1 = u[i1];
        let w = u[i2];
        k = k.add(v0.mul(w).mul(v1.conj()));
        dk = dk.add(d[i0].mul(w).mul(v1.conj()));
        dk = dk.add(v0.mul(d[i2]).mul(v1.conj()));
        dk = dk.add(v0.mul(w).mul(d[i1].conj()));

        // Backward plaquette: S = U_nu(y)^* U_mu(y) U_nu(y+mu), y=x-nu.
        let y = top.minus[site][nu];
        let ymu = top.plus[y][mu];
        let j0 = link_index(y, nu);
        let j1 = link_index(y, mu);
        let j2 = link_index(ymu, nu);
        let v = u[j0];
        let b = u[j1];
        let c = u[j2];
        k = k.add(v.conj().mul(b).mul(c));
        dk = dk.add(d[j0].conj().mul(b).mul(c));
        dk = dk.add(v.conj().mul(d[j1]).mul(c));
        dk = dk.add(v.conj().mul(b).mul(d[j2]));
    }
    (k.scale(beta), dk.scale(beta))
}

fn mean_plaquette(top: &Topology, u: &[Q]) -> f64 {
    let mut sum = 0.0;
    for x in 0..top.n_sites {
        for mu in 0..4 {
            let xmu = top.plus[x][mu];
            for nu in (mu + 1)..4 {
                let xnu = top.plus[x][nu];
                let p = u[link_index(x, mu)]
                    .mul(u[link_index(xmu, nu)])
                    .mul(u[link_index(xnu, mu)].conj())
                    .mul(u[link_index(x, nu)].conj());
                sum += p.0[0];
            }
        }
    }
    sum / (6 * top.n_sites) as f64
}

fn mean_s(k: f64) -> f64 {
    if k == 0.0 { return 0.0; }
    // Continued fraction for I_2(k)/I_1(k).
    let mut tail = 0.0;
    for m in (0..=80usize).rev() {
        let den = 2.0 * (2 + m) as f64 / k + tail;
        tail = 1.0 / den;
    }
    tail
}

fn solve_dense(mut a: Vec<f64>, mut rhs: Vec<f64>, n: usize) -> Vec<f64> {
    for i in 0..n {
        let mut scale = 0.0f64;
        for j in 0..n { scale = scale.max(a[i*n+j].abs()); }
        if scale > 0.0 {
            for j in 0..n { a[i*n+j] /= scale; }
            rhs[i] /= scale;
        }
    }

    for col in 0..n {
        let mut pivot = col;
        let mut largest = a[col*n+col].abs();
        for i in (col + 1)..n {
            let v = a[i*n+col].abs();
            if v > largest { largest = v; pivot = i; }
        }
        assert!(largest > 1.0e-13, "singular collocation system");
        if pivot != col {
            for j in 0..n { a.swap(col*n+j, pivot*n+j); }
            rhs.swap(col, pivot);
        }
        for i in (col + 1)..n {
            let f = a[i*n+col] / a[col*n+col];
            a[i*n+col] = 0.0;
            for j in (col + 1)..n { a[i*n+j] -= f * a[col*n+j]; }
            rhs[i] -= f * rhs[col];
        }
    }

    let mut x = vec![0.0; n];
    for i in (0..n).rev() {
        let mut v = rhs[i];
        for j in (i + 1)..n { v -= a[i*n+j] * x[j]; }
        x[i] = v / a[i*n+i];
    }
    x
}

struct Cheb {
    x: Vec<f64>,
    d: Vec<f64>,
    d2: Vec<f64>,
    weight: Vec<f64>,
}

impl Cheb {
    fn new(degree: usize) -> Cheb {
        let n = degree + 1;
        let mut x = vec![0.0; n];
        let mut c = vec![0.0; n];
        let mut weight = vec![0.0; n];
        for j in 0..n {
            x[j] = (PI * j as f64 / degree as f64).cos();
            let endpoint = j == 0 || j == degree;
            c[j] = if endpoint { 2.0 } else { 1.0 };
            if j % 2 == 1 { c[j] = -c[j]; }
            weight[j] = if endpoint { 0.5 } else { 1.0 };
            if j % 2 == 1 { weight[j] = -weight[j]; }
        }

        let mut d = vec![0.0; n*n];
        for i in 0..n {
            let mut row_sum = 0.0;
            for j in 0..n {
                if i != j {
                    let v = (c[i] / c[j]) / (x[i] - x[j]);
                    d[i*n+j] = v;
                    row_sum += v;
                }
            }
            d[i*n+i] = -row_sum;
        }

        let mut d2 = vec![0.0; n*n];
        for i in 0..n {
            for j in 0..n {
                let mut v = 0.0;
                for k in 0..n { v += d[i*n+k] * d[k*n+j]; }
                d2[i*n+j] = v;
            }
        }
        Cheb { x, d, d2, weight }
    }

    // Repaired by the reviewer: the first-order equation for B is solvable only for a = E s,
    // so its square collocation matrix is singular. Its derivative,
    //   (1-s^2) B'' + (kappa (1-s^2) - 5 s) B' - (3 + 2 kappa s) B = -1,
    // has exactly one regular solution. The value a = 1 - 3 B(1) is then a check.
    fn solve_odes(&self, k: f64, a: f64) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
        let n = self.x.len();
        let mut mb = vec![0.0; n*n];
        let mut mg = vec![0.0; n*n];
        let mut rb = vec![0.0; n];
        let rg = vec![-1.0; n];

        for i in 0..n {
            let s = self.x[i];
            let r2 = 1.0 - s*s;
            for j in 0..n {
                let dv = self.d[i*n+j];
                mb[i*n+j] = r2 * self.d2[i*n+j] + (k*r2 - 5.0*s) * dv;
                mg[i*n+j] = r2 * self.d2[i*n+j] + (k*r2 - 5.0*s) * dv;
            }
            mb[i*n+i] -= 3.0 + 2.0*k*s;
            mg[i*n+i] -= 3.0 + k*s;
            rb[i] = -1.0;
        }

        let b = solve_dense(mb, rb, n);
        assert!((1.0 - 3.0*b[0] - a).abs() < 1.0e-8, "mean of s from B disagrees at kappa {}", k);
        let g = solve_dense(mg, rg, n);
        let mut gp = vec![0.0; n];
        for i in 0..n {
            for j in 0..n { gp[i] += self.d[i*n+j] * g[j]; }
        }
        (b, g, gp)
    }

    fn eval3(&self, s: f64, b: &[f64], g: &[f64], gp: &[f64]) -> (f64, f64, f64) {
        for j in 0..self.x.len() {
            if (s - self.x[j]).abs() < 1.0e-15 {
                return (b[j], g[j], gp[j]);
            }
        }
        let mut den = 0.0;
        let mut nb = 0.0;
        let mut ng = 0.0;
        let mut nd = 0.0;
        for j in 0..self.x.len() {
            let w = self.weight[j] / (s - self.x[j]);
            den += w;
            nb += w * b[j];
            ng += w * g[j];
            nd += w * gp[j];
        }
        (nb / den, ng / den, nd / den)
    }
}

struct OdeTable {
    kmax: f64,
    nk: usize,
    ns: usize,
    dk: f64,
    ds: f64,
    b: Vec<f64>,
    g: Vec<f64>,
    gp: Vec<f64>,
}

impl OdeTable {
    fn new(kmax: f64) -> OdeTable {
        let kmax = kmax.max(0.025);
        let nk = (kmax / 0.025).ceil().max(1.0) as usize;
        let ns = 2000usize;
        let dk = kmax / nk as f64;
        let ds = 2.0 / ns as f64;
        let stride = ns + 1;
        let len = (nk + 1) * stride;
        let mut b = vec![0.0; len];
        let mut g = vec![0.0; len];
        let mut gp = vec![0.0; len];

        let degree = if kmax <= 16.0 { 72 } else if kmax <= 32.0 { 96 } else { 128 };
        let cheb = Cheb::new(degree);

        for ki in 0..=nk {
            let k = ki as f64 * dk;
            if ki == 0 {
                for j in 0..stride {
                    b[ki*stride+j] = 1.0 / 3.0;
                    g[ki*stride+j] = 1.0 / 3.0;
                }
                continue;
            }
            let (bn, gn, gpn) = cheb.solve_odes(k, mean_s(k));
            for j in 0..stride {
                let s = -1.0 + j as f64 * ds;
                let v = cheb.eval3(s, &bn, &gn, &gpn);
                b[ki*stride+j] = v.0;
                g[ki*stride+j] = v.1;
                gp[ki*stride+j] = v.2;
            }
        }
        OdeTable { kmax, nk, ns, dk, ds, b, g, gp }
    }

    #[inline]
    fn interpolate(a: &[f64], stride: usize, i: usize, j: usize, tk: f64, ts: f64) -> f64 {
        let p00 = a[i*stride+j];
        let p01 = a[i*stride+j+1];
        let p10 = a[(i+1)*stride+j];
        let p11 = a[(i+1)*stride+j+1];
        (1.0-tk) * ((1.0-ts)*p00 + ts*p01)
            + tk * ((1.0-ts)*p10 + ts*p11)
    }

    #[inline]
    fn values(&self, kappa: f64, s: f64) -> (f64, f64, f64) {
        let kp = (kappa.max(0.0).min(self.kmax) / self.dk).min(self.nk as f64);
        let mut ki = kp.floor() as usize;
        let tk;
        if ki >= self.nk { ki = self.nk - 1; tk = 1.0; }
        else { tk = kp - ki as f64; }

        let sp = ((s.clamp(-1.0, 1.0) + 1.0) / self.ds).min(self.ns as f64);
        let mut sj = sp.floor() as usize;
        let ts;
        if sj >= self.ns { sj = self.ns - 1; ts = 1.0; }
        else { ts = sp - sj as f64; }

        let stride = self.ns + 1;
        (
            Self::interpolate(&self.b, stride, ki, sj, tk, ts),
            Self::interpolate(&self.g, stride, ki, sj, tk, ts),
            Self::interpolate(&self.gp, stride, ki, sj, tk, ts),
        )
    }
}

// Exact rejection sampling from sqrt(1-s^2) exp(kappa*s).
fn draw_link(rng: &mut Rng, kappa: f64, c: Q) -> Q {
    if kappa <= 1.0e-12 { return random_q(rng); }

    if kappa <= 1.0 {
        loop {
            let u = random_q(rng);
            let s = u.dot(c);
            if rng.open() <= (kappa * (s - 1.0)).exp() { return u; }
        }
    }

    loop {
        let z1 = rng.normal();
        let z2 = rng.normal();
        let z3 = rng.normal();
        // Gamma(3/2, rate=kappa), using a chi-square with three degrees of freedom.
        let x = (z1*z1 + z2*z2 + z3*z3) / (2.0*kappa);
        if x > 2.0 { continue; }
        if rng.open() > (1.0 - 0.5*x).sqrt() { continue; }

        let s = 1.0 - x;
        let n = loop {
            let v = Q([rng.normal(), rng.normal(), rng.normal(), rng.normal()]);
            let p = v.sub(c.scale(v.dot(c)));
            if p.norm2() > 1.0e-24 { break p.normalized(); }
        };
        return c.scale(s).add(n.scale((x * (2.0 - x)).sqrt()));
    }
}

fn update_link(
    top: &Topology, links: &mut [Q], tangent: &mut [Q], table: &OdeTable,
    rng: &mut Rng, site: usize, mu: usize, beta: f64,
) {
    let idx = link_index(site, mu);
    let (k, dk) = staple(top, links, tangent, site, mu, beta);
    let kappa = k.norm();
    let c = if kappa > 1.0e-14 {
        k.scale(1.0 / kappa)
    } else if dk.norm2() > 1.0e-28 {
        dk.normalized()
    } else {
        Q::one()
    };

    let k1 = dk.dot(c);
    let k2 = dk.sub(c.scale(k1));
    let u = draw_link(rng, kappa, c);
    let s = u.dot(c).clamp(-1.0, 1.0);
    let (bv, gv, gpv) = table.values(kappa, s);

    let pc = c.sub(u.scale(s));
    let pk2 = k2.sub(u.scale(u.dot(k2)));
    let mut b = pc.scale(k1 * bv)
        .add(pk2.scale(gv))
        .add(pc.scale(gpv * u.dot(k2)));
    b = b.sub(u.scale(b.dot(u)));

    links[idx] = u;
    tangent[idx] = b;
}

// Incremental imaginary phi is omega times the exact eight-link minimizer.
fn gauge_step(top: &Topology, u: &[Q], d: &mut [Q], omega: f64) {
    for parity in 0..2 {
        let sites = if parity == 0 { &top.even } else { &top.odd };
        for &x in sites {
            let mut ell = [0.0; 3];
            for mu in 0..4 {
                let out = link_index(x, mu);
                let y = top.minus[x][mu];
                let incoming = link_index(y, mu);
                for j in 0..3 {
                    let e = Q::imaginary_basis(j);
                    ell[j] += d[out].dot(e.mul(u[out]));
                    ell[j] -= d[incoming].dot(u[incoming].mul(e));
                }
            }
            let p = Q([
                0.0,
                -omega * ell[0] / 8.0,
                -omega * ell[1] / 8.0,
                -omega * ell[2] / 8.0,
            ]);
            for mu in 0..4 {
                let out = link_index(x, mu);
                let y = top.minus[x][mu];
                let incoming = link_index(y, mu);
                d[out] = d[out].add(p.mul(u[out]));
                d[incoming] = d[incoming].sub(u[incoming].mul(p));
            }
        }
    }
}

fn sweep(
    top: &Topology, links: &mut [Q], tangent: &mut [Q], table: &OdeTable,
    rng: &mut Rng, beta: f64, omega: f64, held: Option<&[bool]>,
) {
    for mu in 0..4 {
        for parity in 0..2 {
            let sites = if parity == 0 { &top.even } else { &top.odd };
            for &x in sites {
                if let Some(h) = held { if h[link_index(x, mu)] { continue; } }
                update_link(top, links, tangent, table, rng, x, mu, beta);
            }
            gauge_step(top, links, tangent, omega);
        }
    }
}

struct History {
    slope: f64,
    samples: Vec<f64>,
    plaquette: f64,
}

#[allow(clippy::too_many_arguments)]
fn run_worker(
    worker: usize, begin: usize, end: usize, beta: f64, t_max: usize, seed: u64,
    top: &Topology, table: &OdeTable, times: &[usize], spacing: usize, directions: usize,
) -> Vec<History> {
    if begin == end { return Vec::new(); }
    // Repaired by the reviewer: the original seeds differed by the increment of the
    // generator, so the four workers drew the same stream shifted by one step.
    let mut h = seed ^ 0xd6e8feb86659fd93u64.wrapping_mul((worker + 1) as u64);
    for _ in 0..3 {
        h = (h ^ (h >> 32)).wrapping_mul(0xd6e8feb86659fd93);
        h ^= h >> 32;
    }
    let mut rng = Rng::new(h);
    let mut links: Vec<Q> = (0..4*top.n_sites).map(|_| random_q(&mut rng)).collect();
    let mut tangent = vec![Q::zero(); links.len()];
    let omega = 2.0 / (1.0 + (PI / top.l as f64).sin());

    for _ in 0..200 {
        sweep(top, &mut links, &mut tangent, table, &mut rng, beta, omega, None);
    }

    let fit_start = (t_max / 2).max(1);
    let mut result = Vec::new();
    // YM-GLUE16: links on lines of spacing `spacing` in all directions are held during a history.
    let held: Vec<bool> = (0..links.len()).map(|e| {
        let (mut z, mu) = (e / 4, e % 4);
        let mut ok = true;
        for nu in 0..4 { let c = z % top.l; z /= top.l; if nu < directions && nu != mu && c % spacing != 0 { ok = false; } }
        ok
    }).collect();
    for history in begin..end {
        tangent.fill(Q::zero());
        if history > begin {
            for _ in 0..30 { sweep(top, &mut links, &mut tangent, table, &mut rng, beta, omega, None); }
        }
        let mut initial = rng.index(links.len());
        while held[initial] { initial = rng.index(links.len()); }
        tangent[initial] = random_tangent(links[initial], &mut rng);

        let mut samples = vec![0.0; times.len()];
        let mut count = 0usize;
        let mut mx = 0.0;
        let mut my = 0.0;
        let mut sxx = 0.0;
        let mut sxy = 0.0;
        let mut bad_fit = false;
        let mut last_n = 0.0;
        let mut plaq_sum = 0.0;

        for t in 1..=t_max {
            sweep(top, &mut links, &mut tangent, table, &mut rng, beta, omega, Some(&held));
            let n: f64 = tangent.iter().map(|v| v.norm()).sum();
            last_n = n;
            plaq_sum += mean_plaquette(top, &links);

            if let Some(j) = times.iter().position(|&v| v == t) {
                samples[j] = n;
            }
            if t >= fit_start {
                if n > 0.0 && n.is_finite() {
                    let x = t as f64;
                    let y = n.ln();
                    count += 1;
                    let dx = x - mx;
                    mx += dx / count as f64;
                    let dy = y - my;
                    my += dy / count as f64;
                    sxx += dx * (x - mx);
                    sxy += dx * (y - my);
                } else {
                    bad_fit = true;
                }
            }
        }

        if last_n == 0.0 || !last_n.is_finite() || bad_fit { continue; }
        let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
        if !slope.is_finite() { continue; }
        result.push(History {
            slope,
            samples,
            plaquette: plaq_sum / t_max as f64,
        });
    }
    result
}

fn gauss_legendre(n: usize) -> (Vec<f64>, Vec<f64>) {
    let mut xs = Vec::with_capacity(n);
    let mut ws = Vec::with_capacity(n);
    for i in 0..n {
        let mut x = (PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos();
        for _ in 0..100 {
            let mut p0 = 1.0;
            let mut p1 = x;
            for j in 2..=n {
                let p2 = ((2*j - 1) as f64 * x * p1 - (j - 1) as f64 * p0) / j as f64;
                p0 = p1;
                p1 = p2;
            }
            let dp = n as f64 * (x*p1 - p0) / (x*x - 1.0);
            let dx = p1 / dp;
            x -= dx;
            if dx.abs() < 1.0e-15 { break; }
        }
        let mut p0 = 1.0;
        let mut p1 = x;
        for j in 2..=n {
            let p2 = ((2*j - 1) as f64 * x * p1 - (j - 1) as f64 * p0) / j as f64;
            p0 = p1;
            p1 = p2;
        }
        let dp = n as f64 * (x*p1 - p0) / (x*x - 1.0);
        xs.push(x);
        ws.push(2.0 / ((1.0 - x*x) * dp * dp));
    }
    (xs, ws)
}

fn quadrature_tests(table: &OdeTable) {
    // u=(s,sqrt(1-s^2)n): dS_3=sqrt(1-s^2)ds dOmega_2.
    // The azimuthal integral is constant here and cancels in every expectation.
    let (sx, sw) = gauss_legendre(256);
    let (mx, mw) = gauss_legendre(32);

    for &k in &[0.5, 3.0, 8.0, 14.0] {
        let mut z = 0.0;
        let mut ms = 0.0;
        let mut ms2 = 0.0;
        let mut mq = 0.0;
        let mut mq2 = 0.0;
        let mut msq = 0.0;
        let mut msqq = 0.0;
        let mut ia = 0.0;
        let mut ib = 0.0;
        let mut ic = 0.0;

        for i in 0..sx.len() {
            let s = sx[i];
            let r2 = (1.0 - s*s).max(0.0);
            let r = r2.sqrt();
            let base_w = sw[i] * r * (k*s).exp();
            let (bv, gv, gpv) = table.values(k, s);

            for j in 0..mx.len() {
                let mu = mx[j];
                let q = r * mu;
                let q2 = q*q;
                let w = base_w * mw[j];
                z += w;
                ms += w*s;
                ms2 += w*s*s;
                mq += w*q;
                mq2 += w*q2;
                msq += w*s*q;
                msqq += w*s*q2;

                ia += w * (gv*(1.0-q2) - s*q2*gpv);
                ib += w * (gv*s*(1.0-2.0*q2) + gpv*q2*(1.0-2.0*s*s));
                ic += w * bv*r2;
            }
        }

        let cov_a = mq2/z - (mq/z).powi(2);
        let cov_b = msqq/z - (msq/z)*(mq/z);
        let cov_c = ms2/z - (ms/z).powi(2);
        let ea = ia/z;
        let eb = ib/z;
        let ec = ic/z;
        let rel = |a: f64, b: f64| (a-b).abs() / b.abs().max(1.0e-30);
        println!(
            "kappa {:.1}: transverse {:.6e}, mixed {:.6e}, parallel {:.6e}",
            k, rel(ea, cov_a), rel(eb, cov_b), rel(ec, cov_c)
        );
    }
}

fn staple_derivative_test() {
    let top = Topology::new(3);
    let beta = 0.73;
    let mut rng = Rng::new(0x1234_5678_9abc_def0);
    let u: Vec<Q> = (0..4*top.n_sites).map(|_| random_q(&mut rng)).collect();
    let mut d = vec![Q::zero(); u.len()];
    for i in 0..u.len() {
        let v = random_q(&mut rng);
        d[i] = v.sub(u[i].scale(v.dot(u[i])));
    }

    let site = top.n_sites / 3;
    let mu = 2;
    let (_, derivative) = staple(&top, &u, &d, site, mu, beta);
    let h = 1.0e-5;
    let mut up = u.clone();
    let mut um = u.clone();
    for i in 0..u.len() {
        up[i] = u[i].add(d[i].scale(h)).normalized();
        um[i] = u[i].sub(d[i].scale(h)).normalized();
    }
    let kp = staple(&top, &up, &d, site, mu, beta).0;
    let km = staple(&top, &um, &d, site, mu, beta).0;
    let fd = kp.sub(km).scale(1.0 / (2.0*h));
    let error = fd.sub(derivative).norm() / derivative.norm().max(1.0e-30);
    println!("staple derivative relative error {:.6e}", error);
}

fn run_tests() {
    let table = OdeTable::new(14.0);
    quadrature_tests(&table);
    staple_derivative_test();
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() == 2 && args[1] == "test" {
        run_tests();
        return;
    }
    if args.len() != 8 {
        eprintln!("usage: program <beta> <L> <T> <H> <seed> <spacing> <directions>, or program test");
        return;
    }

    let beta: f64 = args[1].parse().expect("invalid beta");
    let l: usize = args[2].parse().expect("invalid L");
    let t_max: usize = args[3].parse().expect("invalid T");
    let histories: usize = args[4].parse().expect("invalid H");
    let seed: u64 = args[5].parse().expect("invalid seed");
    let spacing: usize = args[6].parse().expect("invalid spacing");
    let directions: usize = args[7].parse().expect("invalid number of directions");
    if !beta.is_finite() || beta < 0.0 || l < 2 || t_max == 0 || histories == 0 {
        eprintln!("require beta>=0, L>=2, T>=1, H>=1");
        return;
    }

    let top = Topology::new(l);
    let table = OdeTable::new(6.0 * beta);
    let mut times = Vec::new();
    for t in [1, 2, 4, 8, t_max/2, t_max] {
        if t >= 1 && t <= t_max && !times.contains(&t) { times.push(t); }
    }

    let mut all = Vec::new();
    thread::scope(|scope| {
        let mut handles = Vec::new();
        for worker in 0..4usize {
            let begin = worker * histories / 4;
            let end = (worker + 1) * histories / 4;
            let top_ref = &top;
            let table_ref = &table;
            let times_ref = &times;
            handles.push(scope.spawn(move || {
                run_worker(worker, begin, end, beta, t_max, seed,
                           top_ref, table_ref, times_ref, spacing, directions)
            }));
        }
        for handle in handles {
            all.extend(handle.join().unwrap());
        }
    });

    let h = all.len();
    let slope_mean = if h > 0 {
        all.iter().map(|v| v.slope).sum::<f64>() / h as f64
    } else { f64::NAN };
    let standard_error = if h > 1 {
        let ss = all.iter().map(|v| (v.slope-slope_mean).powi(2)).sum::<f64>();
        (ss / (h * (h-1)) as f64).sqrt()
    } else if h == 1 { 0.0 } else { f64::NAN };

    println!("slope mean {:.12e}", slope_mean);
    println!("slope standard error {:.12e}", standard_error);
    for (j, &t) in times.iter().enumerate() {
        let average = if h > 0 {
            all.iter().map(|v| v.samples[j]).sum::<f64>() / h as f64
        } else { f64::NAN };
        println!("n({}) average {:.12e}", t, average);
    }
    let plaquette = if h > 0 {
        all.iter().map(|v| v.plaquette).sum::<f64>() / h as f64
    } else { f64::NAN };
    println!("mean plaquette {:.12e}", plaquette);
}
