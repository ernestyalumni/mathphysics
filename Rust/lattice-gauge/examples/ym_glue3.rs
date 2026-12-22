//! YM-GLUE3: influence of one exterior link on a box of n sites per side, for exteriors drawn from the equilibrium law of a large torus.
//! Usage:
//!   ym_glue3 transport                         one-link transport fields against exact answers (CPU)
//!   ym_glue3 response                          one GPU sweep against a finite-difference computation on the CPU
//!   ym_glue3 run key=value ...                 stationary coupled chain; keys and defaults in `Run::parse`
//!   ym_glue3 avg key=value ...                 the same with the tangent field averaged over histories that end in the same configuration
//!   ym_glue3 reduce table ...                  the registered reduction of the tables written by `avg`
//! Definitions, estimators, predictions and the decision rule: ledger/evidence/YM-GLUE3/registration.md. Output is computed, not certified.
//! Set CUDA_VISIBLE_DEVICES (with CUDA_DEVICE_ORDER=PCI_BUS_ID) to choose the device.
use lattice_gauge::cuda::GpuLattice;
use lattice_gauge::philox::Stream;
use lattice_gauge::su2::{haar, heat_bath, Quaternion};
use lattice_gauge::wilson::Lattice;
use std::f64::consts::PI;
use std::io::Write;
use std::os::raw::{c_int, c_void};

const D: usize = 4;

extern "C" {
    fn bi_init(nv: c_int, nt: c_int, nclass: c_int, offsets: *const c_int, staple: *const c_int, nsite0: c_int, nsite1: c_int, site_links: *const c_int,
        nsurf: c_int, surf: *const c_int, nplaq: c_int, plaq: *const c_int, nr: c_int, table: *const f32, na: c_int, nth: c_int, amax: f64, out: *mut *mut c_void) -> c_int;
    fn bi_set_links(h: *mut c_void, u: *const f64) -> c_int;
    fn bi_get_links(h: *mut c_void, u: *mut f64) -> c_int;
    fn bi_set_sources(h: *mut c_void, src: *const c_int, dir: *const f32) -> c_int;
    fn bi_tangent(h: *mut c_void, r: c_int, x: *mut f32, set: c_int) -> c_int;
    fn bi_sweep(h: *mut c_void, kind: c_int, tangent: c_int, beta: f64, seed: u64, sweep: u32, replica: u32) -> c_int;
    fn bi_gauge(h: *mut c_void, mode: c_int, sweeps: c_int, delta: f32, omega: f32) -> c_int;
    fn bi_norms(h: *mut c_void, out: *mut f64) -> c_int;
    fn bi_accumulate(h: *mut c_void, half: c_int) -> c_int;
    fn bi_means(h: *mut c_void, half: c_int, r: c_int, out: *mut f32) -> c_int;
    fn bi_free(h: *mut c_void);
    fn bi_blocking() -> c_int;
    fn bi_histories(h: *mut c_void, depth: c_int, src: *const c_int, dir: *const f32, lo: *const c_int, hi: *const c_int, wher: *const i8) -> c_int;
    fn bi_endpoint(h: *mut c_void, count: c_int, beta: f64, seed: u64, sweep: u32, replica: u32, relax: c_int, final_relax: c_int, part: *mut f64) -> c_int;
    fn bi_shells(h: *mut c_void, sums: *mut f64, counts: *mut c_int) -> c_int;
}

const SHELLS: usize = 128;

fn ok(code: c_int) {
    assert_eq!(code, 0, "CUDA error {code}");
}

// ---------------------------------------------------------------- one-link transport fields

/// Functions of the angle at the midpoints (m + 1/2) pi / nth for the density sin^2 t exp(alpha cos t) on S^3.
struct Field {
    w: Vec<f64>,
    h: Vec<f64>,
    q: Vec<f64>,
    /// mean length of the field for a unit change of S parallel and perpendicular to S
    cost_parallel: f64,
    cost_perp: f64,
}

/// Gauss-Legendre on [0,1], eight points.
const GL: [(f64, f64); 8] = [
    (0.019855071751231884, 0.05061426814518813), (0.10166676129318664, 0.11119051722668724), (0.2372337950418355, 0.15685332293894363), (0.4082826787521751, 0.18134189168918100),
    (0.5917173212478249, 0.18134189168918100), (0.7627662049581645, 0.15685332293894363), (0.8983332387068134, 0.11119051722668724), (0.9801449282487681, 0.05061426814518813),
];

/// Mean over the 2-sphere of sqrt(h^2 m^2 + q^2 (1 - m^2)), and the two weights of the reweighted least squares.
fn sphere_mean(h: f64, q: f64, delta: f64) -> (f64, f64, f64) {
    let (mut s, mut p, mut r) = (0.0, 0.0, 0.0);
    for (m, g) in GL {
        let v = (h * h * m * m + q * q * (1.0 - m * m) + delta * delta).sqrt();
        s += g * v;
        p += g * m * m / v;
        r += g * (1.0 - m * m) / v;
    }
    (s, p, r)
}

/// The radial part is the monotone map of the angle. The perpendicular part has the components h cos(psi) along the angle and -q sin(psi)
/// on the 2-sphere, psi the polar angle from the direction of dS, with q = c h + s^2 (1 - alpha h)/2 + (s/2) dh/dt, which is the
/// continuity equation. h minimizes the mean length (iteratively reweighted least squares); rotation is h = 1/alpha.
fn field(alpha: f64, nth: usize, rotation: bool) -> Field {
    let dt = PI / nth as f64;
    let th = |m: usize| (m as f64 + 0.5) * dt;
    let rho = |t: f64| t.sin().powi(2) * (alpha * (t.cos() - 1.0)).exp();
    let z: f64 = (0..nth).map(|m| rho(th(m))).sum::<f64>();
    let mean: f64 = (0..nth).map(|m| rho(th(m)) * th(m).cos()).sum::<f64>() / z;
    // integral of (cos - mean) rho from 0 to t by Simpson's rule on each half cell, from both ends
    let f = |t: f64| (t.cos() - mean) * rho(t);
    let cell = |a: f64, b: f64| {
        let k = 8;
        let d = (b - a) / k as f64;
        (0..k).map(|i| d / 6.0 * (f(a + i as f64 * d) + 4.0 * f(a + (i as f64 + 0.5) * d) + f(a + (i + 1) as f64 * d))).sum::<f64>()
    };
    let (mut left, mut right) = (vec![0.0; nth], vec![0.0; nth]);
    let mut acc = 0.0;
    for m in 0..nth {
        acc += cell(m as f64 * dt, th(m));
        left[m] = acc;
        acc += cell(th(m), (m + 1) as f64 * dt);
    }
    acc = 0.0;
    for m in (0..nth).rev() {
        acc -= cell(th(m), (m + 1) as f64 * dt);
        right[m] = acc;
        acc -= cell(m as f64 * dt, th(m));
    }
    let w: Vec<f64> = (0..nth).map(|m| (if th(m).cos() > mean { left[m] } else { right[m] }) / rho(th(m))).collect();
    let coefficient = |m: usize| {
        let (s, c) = th(m).sin_cos();
        let t = 0.5 * c - 0.25 * alpha * s * s;
        (0.5 * s * s, t - 0.5 * s / dt, t + 0.5 * s / dt)
    };
    let mut x = vec![if rotation { 1.0 / alpha } else { 0.0 }; nth + 1];
    let values = |x: &[f64], m: usize| {
        let (k, a, b) = coefficient(m);
        (0.5 * (x[m] + x[m + 1]), k + a * x[m] + b * x[m + 1])
    };
    if !rotation {
        for it in 0..200 {
            let (mut di, mut up, mut rhs) = (vec![0.0; nth + 1], vec![0.0; nth], vec![0.0; nth + 1]);
            for m in 0..nth {
                let (k, a, b) = coefficient(m);
                let (hm, qm) = values(&x, m);
                let (_, p, r) = if it == 0 { (0.0, 1.0 / 3.0, 2.0 / 3.0) } else { sphere_mean(hm, qm, 1e-5 / (3.0 + alpha)) };
                let g = rho(th(m)) + 1e-290;
                di[m] += g * (0.25 * p + r * a * a);
                di[m + 1] += g * (0.25 * p + r * b * b);
                up[m] += g * (0.25 * p + r * a * b);
                rhs[m] -= g * r * k * a;
                rhs[m + 1] -= g * r * k * b;
            }
            for i in 0..nth {
                let l = up[i] / di[i];
                di[i + 1] -= l * up[i];
                rhs[i + 1] -= l * rhs[i];
            }
            x[nth] = rhs[nth] / di[nth];
            for i in (0..nth).rev() {
                x[i] = (rhs[i] - up[i] * x[i + 1]) / di[i];
            }
        }
    }
    let (h, q): (Vec<f64>, Vec<f64>) = (0..nth).map(|m| values(&x, m)).unzip();
    let average = |g: &dyn Fn(usize) -> f64| (0..nth).map(|m| rho(th(m)) * g(m)).sum::<f64>() / z;
    let (cost_parallel, cost_perp) = (average(&|m| w[m].abs()), average(&|m| sphere_mean(h[m], q[m], 0.0).0));
    Field { w, h, q, cost_parallel, cost_perp }
}

struct Tables {
    data: Vec<f32>,
    na: usize,
    nth: usize,
    amax: f64,
}

fn tables(amax: f64, rotation: bool) -> Tables {
    let (na, nth) = (((amax / 0.1) as usize).clamp(33, 401), 768);
    let mut data = vec![0f32; 3 * na * nth];
    for i in 0..na {
        let alpha = (amax * i as f64 / (na - 1) as f64).max(if rotation { 1e-3 } else { 0.0 });
        let f = field(alpha, nth, rotation);
        for (k, v) in [&f.w, &f.h, &f.q].iter().enumerate() {
            for j in 0..nth {
                data[(k * na + i) * nth + j] = ((3.0 + alpha) * v[j]) as f32;
            }
        }
    }
    Tables { data, na, nth, amax }
}

impl Tables {
    /// Same interpolation as `transport` in cuda/block_influence.cu.
    fn at(&self, alpha: f64, t: f64) -> [f64; 3] {
        let (x, y) = (alpha / self.amax * (self.na - 1) as f64, t / PI * self.nth as f64 - 0.5);
        let i = (x as usize).min(self.na - 2);
        let j = (y.floor() as i64).clamp(0, self.nth as i64 - 2) as usize;
        let (fx, fy) = (x - i as f64, y - j as f64);
        let g = |k: usize, a: usize, b: usize| self.data[(k * self.na + a) * self.nth + b] as f64;
        [0, 1, 2].map(|k| ((g(k, i, j) * (1.0 - fy) + g(k, i, j + 1) * fy) * (1.0 - fx) + (g(k, i + 1, j) * (1.0 - fy) + g(k, i + 1, j + 1) * fy) * fx) / (3.0 + alpha))
    }
}

/// Exactness of the transport: for test functions F(c, y), c = u.V, y = u.e with e a unit vector orthogonal to V, the mean of
/// dF along the field equals the covariance of F with u.dS.
fn check_transport() {
    println!("one-link transport: alpha, cost parallel, cost perpendicular (optimized), cost perpendicular (rotation), lower bounds Var(u.V), Var(u.e); largest defect of the identities");
    let nth = 768;
    for alpha in [0.0, 0.5, 2.0, 5.0, 9.0, 15.0, 40.0] {
        let f = field(alpha, nth, false);
        let g = field(if alpha == 0.0 { 1e-3 } else { alpha }, nth, true);
        let (mut z, mut worst) = (0.0, 0.0f64);
        let mut m = [0.0; 8];
        let mut lhs = [0.0; 6];
        for i in 0..nth {
            let t = (i as f64 + 0.5) * PI / nth as f64;
            let (s, c) = t.sin_cos();
            let r = s * s * (alpha * (c - 1.0)).exp();
            z += r;
            for (x, wt) in GL {
                // y = s x with x uniform on [-1, 1]; even powers of x only, so [0, 1] suffices
                let y2 = s * s * x * x;
                let g = r * wt;
                m[0] += g * c;
                m[1] += g * c * c;
                m[2] += g * c * c * c;
                m[3] += g * y2;
                m[4] += g * y2 * c;
                m[5] += g * y2 * c * c;
                m[6] += g * y2 * y2;
                // parallel field: dc = w s; F = c, c^2
                lhs[0] += g * f.w[i] * s;
                lhs[1] += g * 2.0 * c * f.w[i] * s;
                // perpendicular field: dt = h x, dx = q (1 - x^2)/s; F = y, y c, y^3
                let (dt, dx) = (f.h[i] * x, f.q[i] * (1.0 - x * x) / s);
                let dy = c * dt * x + s * dx;
                lhs[2] += g * dy;
                lhs[3] += g * (dy * c - s * x * s * dt);
                lhs[4] += g * 3.0 * y2 * dy;
            }
        }
        m.iter_mut().for_each(|v| *v /= z);
        lhs.iter_mut().for_each(|v| *v /= z);
        let rhs = [m[1] - m[0] * m[0], m[2] - m[1] * m[0], m[3], m[4], m[6]];
        for k in 0..5 {
            worst = worst.max((lhs[k] - rhs[k]).abs() / rhs[k].abs().max(0.02));
        }
        println!("{alpha:5.1} {:.5} {:.5} {:.5} | {:.5} {:.5} | {worst:.1e}", f.cost_parallel, f.cost_perp, g.cost_perp, rhs[0], rhs[2]);
    }
    println!("alpha = 0: exact optimum 8/(9 pi) = {:.5}", 8.0 / (9.0 * PI));
}

// ---------------------------------------------------------------- geometry of the box

/// The box: V = links with both ends in [1,n]^4, inside the grid [0,n+1]^4. Compact link numbers: V first, sorted by update class
/// (direction, parity), then the exterior links that share a plaquette with V.
struct BlockGeometry {
    links: Vec<([usize; D], usize)>,
    nv: usize,
    offsets: Vec<c_int>,
    staple: Vec<c_int>,
    sites: [Vec<c_int>; 2],
    surface: Vec<c_int>,
    plaquettes: Vec<c_int>,
    /// for each exterior link the number of links of V that share a plaquette with it
    partners: Vec<usize>,
}

impl BlockGeometry {
    fn new(n: usize) -> Self {
        let side = n + 2;
        let index = |x: [usize; D]| x.iter().rev().fold(0, |s, &c| s * side + c);
        let inside = |x: &[usize; D]| x.iter().all(|&c| (1..=n).contains(&c));
        let step = |mut x: [usize; D], mu: usize, up: bool| {
            if up { x[mu] += 1 } else { x[mu] -= 1 }
            x
        };
        let coordinates = |mut s: usize| {
            [0; D].map(|_: usize| {
                let c = s % side;
                s /= side;
                c
            })
        };
        let sites: Vec<[usize; D]> = (0..side.pow(4)).map(coordinates).collect();
        let mut number = vec![-1 as c_int; side.pow(4) * D];
        let (mut links, mut offsets) = (Vec::new(), vec![0]);
        for class in 0..2 * D {
            for x in sites.iter().filter(|x| inside(x) && x.iter().sum::<usize>() % 2 == class % 2 && x[class / 2] < n) {
                number[index(*x) * D + class / 2] = links.len() as c_int;
                links.push((*x, class / 2));
            }
            offsets.push(links.len() as c_int);
        }
        let nv = links.len();
        let mut staple = Vec::with_capacity(nv * 18);
        let mut partners = Vec::new();
        for e in 0..nv {
            let (x, mu) = links[e];
            for nu in (0..D).filter(|&nu| nu != mu) {
                for y in [x, step(x, nu, false)] {
                    // links y,nu ; the parallel link ; y+mu,nu
                    let far = if y == x { step(x, nu, true) } else { y };
                    for (z, d) in [(y, nu), (far, mu), (step(y, mu, true), nu)] {
                        let k = index(z) * D + d;
                        if number[k] < 0 {
                            number[k] = links.len() as c_int;
                            links.push((z, d));
                            partners.push(0);
                        }
                        if number[k] >= nv as c_int {
                            partners[number[k] as usize - nv] += 1;
                        }
                        staple.push(number[k]);
                    }
                }
            }
        }
        let mut interior = [Vec::new(), Vec::new()];
        for x in sites.iter().filter(|x| x.iter().all(|&c| (2..n).contains(&c))) {
            let list = &mut interior[x.iter().sum::<usize>() % 2];
            (0..D).for_each(|mu| list.push(number[index(*x) * D + mu]));
            (0..D).for_each(|mu| list.push(number[index(step(*x, mu, false)) * D + mu]));
        }
        let free_end = |x: &[usize; D]| x.iter().all(|&c| (2..n).contains(&c));
        let surface = (0..nv).filter(|&e| !free_end(&links[e].0) && !free_end(&step(links[e].0, links[e].1, true))).map(|e| e as c_int).collect();
        let mut plaquettes = Vec::new();
        for x in sites.iter().filter(|x| inside(x)) {
            for mu in 0..D {
                for nu in mu + 1..D {
                    if x[mu] < n && x[nu] < n {
                        for (z, d) in [(*x, mu), (step(*x, mu, true), nu), (step(*x, nu, true), mu), (*x, nu)] {
                            plaquettes.push(number[index(z) * D + d]);
                        }
                    }
                }
            }
        }
        BlockGeometry { links, nv, offsets, staple, sites: interior, surface, plaquettes, partners }
    }
}

impl BlockGeometry {
    /// Exterior links with one partner in V (T, parallel to a face) and with several (C, they end on a face).
    fn strata(&self) -> [Vec<usize>; 2] {
        [true, false].map(|one| (self.nv..self.links.len()).filter(|&l| (self.partners[l - self.nv] == 1) == one).collect())
    }
}

impl BlockGeometry {
    /// For an exterior link l: mean of (1/2) tr U_p over the plaquettes that contain l and a link of V, and the least |S_e|/6 over
    /// these links e of V, S_e the sum of the opposite paths.
    fn surroundings(&self, u: &[Quaternion], l: usize) -> [f64; 2] {
        let (mut plaquette, mut count, mut least) = (0.0, 0.0, f64::MAX);
        for k in (0..18 * self.nv).filter(|&k| self.staple[k] as usize == l) {
            let (e, j) = (k / 18, (k % 18) / 3);
            let q: Vec<Quaternion> = (0..3).map(|i| u[self.staple[18 * e + 3 * j + i] as usize]).collect();
            let p = if j % 2 == 0 { q[0].mul(q[1]).mul(q[2].conj()) } else { q[0].conj().mul(q[1]).mul(q[2]) };
            plaquette += dot4(u[e], p);
            count += 1.0;
            least = least.min(opposite_sum(self, u, e).norm_sq().sqrt() / 6.0);
        }
        [plaquette / count, least]
    }
}

struct Gpu {
    h: *mut c_void,
    nr: usize,
    nt: usize,
    nmeans: usize,
}

impl Gpu {
    fn new(b: &BlockGeometry, nr: usize, t: &Tables, means: bool) -> Self {
        let site_links: Vec<c_int> = b.sites.iter().flatten().copied().collect();
        let (surface, plaquettes): (&[c_int], &[c_int]) = if means { (&b.surface, &b.plaquettes) } else { (&[], &[]) };
        assert!(nr <= 512, "one thread per perturbation");
        let mut h = std::ptr::null_mut();
        ok(unsafe {
            bi_init(b.nv as c_int, b.links.len() as c_int, 8, b.offsets.as_ptr(), b.staple.as_ptr(), (b.sites[0].len() / 8) as c_int, (b.sites[1].len() / 8) as c_int,
                site_links.as_ptr(), surface.len() as c_int, surface.as_ptr(), (plaquettes.len() / 4) as c_int, plaquettes.as_ptr(), nr as c_int, t.data.as_ptr(),
                t.na as c_int, t.nth as c_int, t.amax, &mut h)
        });
        Gpu { h, nr, nt: b.links.len(), nmeans: 4 * surface.len() + plaquettes.len() / 4 }
    }
    fn set_links(&self, u: &[Quaternion]) {
        assert_eq!(u.len(), self.nt);
        ok(unsafe { bi_set_links(self.h, u.as_ptr() as *const f64) })
    }
    fn links(&self) -> Vec<Quaternion> {
        let mut u = vec![Quaternion::ZERO; self.nt];
        ok(unsafe { bi_get_links(self.h, u.as_mut_ptr() as *mut f64) });
        u
    }
    fn set_sources(&self, src: &[c_int], dir: &[f32]) {
        assert!(src.len() == self.nr && dir.len() == 3 * self.nr);
        ok(unsafe { bi_set_sources(self.h, src.as_ptr(), dir.as_ptr()) })
    }
    fn tangent(&self, r: usize) -> Vec<f32> {
        let mut x = vec![0f32; 3 * self.nt];
        ok(unsafe { bi_tangent(self.h, r as c_int, x.as_mut_ptr(), 0) });
        x
    }
    fn set_tangent(&self, r: usize, x: &mut [f32]) {
        ok(unsafe { bi_tangent(self.h, r as c_int, x.as_mut_ptr(), 1) })
    }
    fn sweep(&self, kind: i32, tangent: bool, beta: f64, seed: u64, sweep: u32, replica: u32) {
        ok(unsafe { bi_sweep(self.h, kind, tangent as c_int, beta, seed, sweep, replica) })
    }
    fn gauge(&self, mode: i32, sweeps: usize, delta: f64, omega: f64) {
        ok(unsafe { bi_gauge(self.h, mode, sweeps as c_int, delta as f32, omega as f32) })
    }
    fn norms(&self) -> Vec<f64> {
        let mut x = vec![0.0; self.nr];
        ok(unsafe { bi_norms(self.h, x.as_mut_ptr()) });
        x
    }
    fn accumulate(&self, half: usize) {
        ok(unsafe { bi_accumulate(self.h, half as c_int) })
    }
    fn means(&self, half: usize, r: usize) -> Vec<f32> {
        let mut x = vec![0f32; self.nmeans];
        ok(unsafe { bi_means(self.h, half as c_int, r as c_int, x.as_mut_ptr()) });
        x
    }
}

impl Drop for Gpu {
    fn drop(&mut self) {
        unsafe { bi_free(self.h) }
    }
}

// ---------------------------------------------------------------- CPU reference for one sweep

fn exp_su2(a: [f64; 3]) -> Quaternion {
    let r = (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt();
    let s = if r > 1e-12 { r.sin() / r } else { 1.0 };
    Quaternion::new(r.cos(), s * a[0], s * a[1], s * a[2])
}

fn dot4(x: Quaternion, y: Quaternion) -> f64 {
    (0..4).map(|i| x.a[i] * y.a[i]).sum()
}

fn opposite_sum(b: &BlockGeometry, u: &[Quaternion], e: usize) -> Quaternion {
    (0..6).fold(Quaternion::ZERO, |s, j| {
        let l: Vec<Quaternion> = (0..3).map(|k| u[b.staple[18 * e + 3 * j + k] as usize]).collect();
        s.add(if j % 2 == 0 { l[0].mul(l[1]).mul(l[2].conj()) } else { l[0].conj().mul(l[1]).mul(l[2]) })
    })
}

fn check_response() {
    let (n, beta, nr) = (4, 2.3898, 8);
    let b = BlockGeometry::new(n);
    let t = tables(6.0 * beta, false);
    let g = Gpu::new(&b, nr, &t, true);
    let mut rng = Stream::new(77, 0, 0, 0);
    let mut u: Vec<Quaternion> = b.links.iter().map(|_| haar(&mut rng)).collect();
    g.set_links(&u);
    g.set_sources(&vec![b.nv as c_int; nr], &[0.0; 24]);
    let mut a: Vec<f32> = (0..3 * b.links.len()).map(|_| rng.next_gaussian() as f32).collect();
    g.set_tangent(3, &mut a);
    g.sweep(0, true, beta, 5, 9, 2);
    let mut x: Vec<f64> = a.iter().map(|&v| v as f64).collect();
    let eps = 1e-6;
    for e in 0..b.nv {
        let moved = |sign: f64, x: &[f64]| -> Vec<(usize, Quaternion)> {
            (0..18).map(|k| b.staple[18 * e + k] as usize).map(|l| (l, exp_su2([0, 1, 2].map(|i| sign * eps * x[3 * l + i])).mul(u[l]))).collect()
        };
        let s = opposite_sum(&b, &u, e);
        let shifted = |sign: f64| {
            let new = moved(sign, &x);
            let old: Vec<_> = new.iter().map(|&(l, _)| (l, u[l])).collect();
            let mut v = u.clone();
            new.iter().for_each(|&(l, q)| v[l] = q);
            let r = opposite_sum(&b, &v, e);
            let _ = old;
            r
        };
        let ds = shifted(1.0).add(shifted(-1.0).scale(-1.0)).scale(0.5 / eps);
        let new = heat_bath(s.conj(), beta, &mut Stream::new(5, 9, e as u32, 2)).normalized();
        let k = s.norm_sq().sqrt();
        let v = s.scale(1.0 / k);
        let c = dot4(new, v);
        let nn = new.add(v.scale(-c));
        let sn = nn.norm_sq().sqrt();
        let nn = nn.scale(1.0 / sn);
        let [w, h, q] = t.at(beta * k, sn.atan2(c));
        let (dv, dn) = (dot4(ds, v), dot4(ds, nn));
        let tt = v.scale(-sn).add(nn.scale(c));
        let du = tt.scale(h * dn - w * dv).add(ds.add(v.scale(-dv)).add(nn.scale(-dn)).scale(q)).scale(beta);
        let am = du.mul(new.conj());
        (0..3).for_each(|i| x[3 * e + i] = am.a[i + 1]);
        u[e] = new;
    }
    let (gu, ga) = (g.links(), g.tangent(3));
    let du = (0..b.nv).map(|e| gu[e].add(u[e].scale(-1.0)).norm_sq().sqrt()).fold(0.0, f64::max);
    let da = (0..3 * b.nv).map(|i| (ga[i] as f64 - x[i]).abs()).fold(0.0, f64::max);
    let size = (x[..3 * b.nv].iter().map(|v| v * v).sum::<f64>() / b.nv as f64).sqrt();
    println!("response: n={n}, largest link difference {du:.1e}, largest tangent difference {da:.1e} (rms length {size:.3})");
    // gauge test 1: a pure gauge tangent field must be removed; test 2: norms after a random gauge change return to the same optimum
    let pure = |rng: &mut Stream, scale: f64| -> Vec<f32> {
        let mut a = vec![0f32; 3 * b.links.len()];
        let gu = g.links();
        for star in b.sites.iter().flat_map(|s| s.chunks(8)) {
            let l = [0; 3].map(|_| scale * rng.next_gaussian());
            for k in 0..4 {
                (0..3).for_each(|i| a[3 * star[k] as usize + i] += l[i] as f32);
                let q = gu[star[4 + k] as usize];
                let r = q.mul(Quaternion::new(0.0, l[0], l[1], l[2])).mul(q.conj());
                (0..3).for_each(|i| a[3 * star[4 + k] as usize + i] -= r.a[i + 1] as f32);
            }
        }
        a
    };
    let mut p = pure(&mut rng, 1.0);
    g.set_tangent(0, &mut p);
    let mut same = g.tangent(3);
    g.set_tangent(1, &mut same);
    let p2 = pure(&mut rng, 3.0);
    let mut moved: Vec<f32> = same.iter().zip(&p2).map(|(x, y)| x + y).collect();
    g.set_tangent(2, &mut moved);
    let before = g.norms();
    for (mode, sweeps) in [(2, 200), (1, 50), (1, 200), (1, 1000)] {
        g.gauge(mode, sweeps, 1e-4, 1.0);
        let x = g.norms();
        println!("gauge: mode {mode} +{sweeps} sweeps: pure gauge {:.4} -> {:.5}; field {:.4} -> {:.4}; same field after a random gauge change {:.4} -> {:.4}", before[0], x[0], before[1], x[1], before[2], x[2]);
    }
}

// ---------------------------------------------------------------- the measurement

struct Run {
    tag: String,
    beta: f64,
    n: usize,
    /// torus | flat | haar
    pins: String,
    /// sides of the torus that supplies the exterior
    sides: Vec<usize>,
    /// coupling of the torus that supplies the exterior
    beta_ext: f64,
    exteriors: usize,
    first: usize,
    therm: usize,
    between: usize,
    inner: usize,
    tangential: usize,
    crossing: usize,
    sweeps: usize,
    every: usize,
    relax: usize,
    mode: i32,
    finish: usize,
    delta: f64,
    seed: u64,
    rotation: bool,
    means: bool,
    out: String,
    // mode avg
    depth: usize,
    histories: usize,
    endpoints: usize,
    /// the source acts at the lags 1..=window before the end point; several windows are measured at once
    windows: Vec<usize>,
    /// heat-bath sweeps between end points
    apart: usize,
}

impl Run {
    fn parse(args: &[String]) -> Run {
        let get = |k: &str, d: &str| args.iter().find_map(|a| a.strip_prefix(&format!("{k}="))).unwrap_or(d).to_string();
        let int = |k: &str, d: &str| get(k, d).parse::<usize>().expect(k);
        let real = |k: &str, d: &str| get(k, d).parse::<f64>().expect(k);
        let beta = real("beta", "2.3898");
        Run {
            tag: get("tag", "x"),
            beta,
            n: int("n", "4"),
            pins: get("pins", "torus"),
            sides: get("sides", "16,16,16,16").split(',').map(|x| x.parse().expect("sides")).collect(),
            beta_ext: real("beta_ext", &beta.to_string()),
            exteriors: int("exteriors", "4"),
            first: int("first", "0"),
            therm: int("therm", "400"),
            between: int("between", "40"),
            inner: int("inner", "0"),
            tangential: int("tangential", "32"),
            crossing: int("crossing", "32"),
            sweeps: int("sweeps", "400"),
            every: int("every", "10"),
            relax: int("relax", "2"),
            mode: int("mode", "1") as i32,
            finish: int("finish", "20"),
            delta: real("delta", "1e-4"),
            seed: int("seed", "1") as u64,
            rotation: int("rotation", "0") == 1,
            means: int("means", "1") == 1,
            out: get("out", "-"),
            depth: int("depth", "16"),
            histories: int("histories", "16"),
            endpoints: int("endpoints", "8"),
            windows: get("windows", "4,8,16").split(',').map(|x| x.parse().expect("windows")).collect(),
            apart: int("apart", "3"),
        }
    }
}

/// Greedy packing: items are links (capacity 1 on one link) and plaquettes (capacity on four links). Selection and signs come from
/// the means `s`, the value from the means `v`, so the result is an unbiased estimate of a lower bound of the influence.
fn packing(b: &BlockGeometry, s: &[f32], v: &[f32]) -> f64 {
    let ns = b.surface.len();
    let mut items: Vec<(f32, usize)> = Vec::with_capacity(ns + b.plaquettes.len() / 4);
    for i in 0..ns {
        items.push(((0..4).map(|c| s[4 * i + c] * s[4 * i + c]).sum::<f32>().sqrt(), i));
    }
    for i in 0..b.plaquettes.len() / 4 {
        items.push((s[4 * ns + i].abs() / 4.0, ns + i));
    }
    items.sort_by(|a, b| b.0.total_cmp(&a.0));
    let mut free = vec![true; b.nv];
    let mut total = 0.0f64;
    for (size, k) in items {
        if size == 0.0 {
            break;
        }
        if k < ns {
            let e = b.surface[k] as usize;
            if free[e] {
                free[e] = false;
                total += (0..4).map(|c| (s[4 * k + c] * v[4 * k + c]) as f64).sum::<f64>() / size as f64;
            }
        } else {
            let l = &b.plaquettes[4 * (k - ns)..4 * (k - ns) + 4];
            if l.iter().all(|&e| free[e as usize]) {
                l.iter().for_each(|&e| free[e as usize] = false);
                total += (s[4 * ns + k - ns].signum() * v[4 * ns + k - ns]) as f64;
            }
        }
    }
    total
}

/// The part of the lower estimate that YM-GLUE1 computed from covariances: only the links of V that share a plaquette with l.
fn partner_part(b: &BlockGeometry, l: usize, s: &[f32], v: &[f32]) -> f64 {
    let near = |e: usize| b.staple[18 * e..18 * e + 18].iter().any(|&k| k as usize == l);
    (0..b.surface.len())
        .filter(|&i| near(b.surface[i] as usize))
        .map(|i| {
            let size = (0..4).map(|c| s[4 * i + c] * s[4 * i + c]).sum::<f32>().sqrt();
            if size > 0.0 { ((0..4).map(|c| s[4 * i + c] * v[4 * i + c]).sum::<f32>() / size) as f64 } else { 0.0 }
        })
        .sum()
}

fn quantile(sorted: &[f64], p: f64) -> f64 {
    let x = p * (sorted.len() - 1) as f64;
    let i = (x as usize).min(sorted.len().saturating_sub(2));
    if sorted.len() == 1 { sorted[0] } else { sorted[i] + (x - i as f64) * (sorted[i + 1] - sorted[i]) }
}

fn mean_error(x: &[f64]) -> (f64, f64) {
    let n = x.len() as f64;
    let m = x.iter().sum::<f64>() / n;
    (m, (x.iter().map(|v| (v - m).powi(2)).sum::<f64>() / (n * (n - 1.0).max(1.0))).sqrt())
}

/// Seed of the updates inside the box; the torus that supplies the exterior uses `seed` itself.
fn box_seed(seed: u64) -> u64 {
    seed ^ (0x5bd1_e995 << 32)
}

/// Supplies the links of the box and of its exterior.
struct Source(Option<(lattice_gauge::torus::Torus, GpuLattice)>);

impl Source {
    fn new(c: &Run) -> Self {
        Source((c.pins == "torus").then(|| {
            let l = Lattice::hot(&c.sides, c.beta_ext, c.seed, 0).unwrap();
            let mut gl = GpuLattice::from_cpu(&l).unwrap();
            (0..c.therm).for_each(|_| gl.update(3).unwrap());
            (l.torus, gl)
        }))
    }
    fn exterior(&mut self, c: &Run, b: &BlockGeometry, pick: &mut Stream) -> Vec<Quaternion> {
        match &mut self.0 {
            Some((t, gl)) => {
                (0..c.between).for_each(|_| gl.update(3).unwrap());
                let conf = gl.download().unwrap();
                let origin: Vec<usize> = c.sides.iter().map(|&s| pick.next_u32() as usize % s).collect();
                b.links.iter().map(|(y, mu)| conf[t.link_index(t.site_index(&(0..D).map(|i| (y[i] + origin[i]) % c.sides[i]).collect::<Vec<_>>()), *mu)].normalized()).collect()
            }
            None if c.pins == "haar" => b.links.iter().map(|_| haar(pick)).collect(),
            None => vec![Quaternion::IDENTITY; b.links.len()],
        }
    }
}

impl Gpu {
    /// Interior updates at fixed exterior, needed when the interior does not come from the equilibrium law of the torus.
    fn thermalize(&self, c: &Run, x: usize) {
        for s in 0..c.inner as u32 {
            self.sweep(0, false, c.beta, box_seed(c.seed), 0x4000_0000 + s, x as u32);
            self.sweep(1, false, c.beta, box_seed(c.seed), 0, 0);
            self.sweep(1, false, c.beta, box_seed(c.seed), 0, 0);
        }
    }
}

fn choose(strata: &[Vec<usize>; 2], take: [usize; 2], pick: &mut Stream) -> Vec<usize> {
    let mut chosen = Vec::new();
    for k in 0..2 {
        let mut pool = strata[k].clone();
        for i in 0..take[k] {
            let j = i + pick.next_u32() as usize % (pool.len() - i);
            pool.swap(i, j);
            chosen.push(pool[i]);
        }
    }
    chosen
}

/// Shell sums of one stratum and window: mean number of links and mean squared length, per perturbation and end point.
#[derive(Clone)]
struct Shells {
    count: Vec<f64>,
    square: Vec<f64>,
}

impl Shells {
    fn zero() -> Self {
        Shells { count: vec![0.0; SHELLS], square: vec![0.0; SHELLS] }
    }
    fn add(&mut self, o: &Shells, f: f64) {
        (0..SHELLS).for_each(|k| {
            self.count[k] += f * o.count[k];
            self.square[k] += f * o.square[k];
        });
    }
    /// Cauchy-Schwarz bound: sum over shells of (count * square)^(1/2). Shells with a negative estimate count as zero.
    fn bound(&self) -> f64 {
        (0..SHELLS).map(|k| (self.count[k] * self.square[k]).max(0.0).sqrt()).sum()
    }
}

fn averaged(c: &Run) {
    let b = BlockGeometry::new(c.n);
    let strata = b.strata();
    let nw = c.windows.len();
    let take = [c.tangential.min(strata[0].len()), c.crossing.min(strata[1].len())];
    let ns = take[0] + take[1];
    let nr = 3 * ns * nw;
    let t = tables((6.0 * c.beta).clamp(0.5, 90.0), c.rotation);
    let g = Gpu::new(&b, nr, &t, c.means);
    let place: Vec<i8> = b.links.iter().flat_map(|(x, mu)| {
        let m = [0, 1, 2, 3].map(|i| 2 * x[i] as i32 + (i == *mu) as i32);
        let depth = m.iter().map(|&v| (v - 2).min(2 * c.n as i32 - v)).min().unwrap().clamp(0, 3);
        [m[0], m[1], m[2], m[3], *mu as i32, depth, 0, 0].map(|v| v as i8)
    }).collect();
    println!("# avg {} beta={} n={} pins={} sides={:?} beta_ext={} |V|={} T={}x{} C={}x{} depth={} windows={:?} histories={} endpoints={} relax={} finish={} seed={} rotation={}", c.tag, c.beta, c.n,
        c.pins, c.sides, c.beta_ext, b.nv, take[0], strata[0].len(), take[1], strata[1].len(), c.depth, c.windows, c.histories, c.endpoints, c.relax, c.finish, c.seed, c.rotation);
    let mut torus = Source::new(c);
    let clock = std::time::Instant::now();
    let weight = [0, 1].map(|k| strata[k].len() as f64 / b.nv as f64);
    // per window: one entry per exterior
    let mut cells: Vec<[Vec<Shells>; 2]> = (0..nw).map(|_| [Vec::new(), Vec::new()]).collect();
    let (mut direct, mut low) = (vec![Vec::new(); nw], vec![Vec::new(); nw]);
    for x in 0..c.first + c.exteriors {
        let mut pick = Stream::new(c.seed, 0xffff_fff0, x as u32, 7);
        let u = torus.exterior(c, &b, &mut pick);
        if x < c.first {
            continue;
        }
        g.set_links(&u);
        g.thermalize(c, x);
        let chosen = choose(&strata, take, &mut pick);
        let index = |w: usize, i: usize, d: usize| 3 * (w * ns + i) + d;
        let (mut src, mut dir, mut hi) = (vec![0; nr], vec![0f32; 3 * nr], vec![0; nr]);
        for w in 0..nw {
            for i in 0..ns {
                for d in 0..3 {
                    let r = index(w, i, d);
                    src[r] = chosen[i] as c_int;
                    dir[3 * r + d] = 1.0;
                    hi[r] = c.windows[w] as c_int;
                }
            }
        }
        ok(unsafe { bi_histories(g.h, c.depth as c_int, src.as_ptr(), dir.as_ptr(), vec![0; nr].as_ptr(), hi.as_ptr(), place.as_ptr()) });
        let mut around = vec![[0.0; 2]; ns];
        let mut norms = vec![0.0; nr];
        let (mut part, mut parts) = (vec![0.0; 2 * nr], vec![0.0; 2 * nr]);
        let per = (c.histories * c.depth + c.apart) as u32;
        for m in 0..c.endpoints {
            for s in 0..c.apart as u32 {
                g.sweep(0, false, c.beta, box_seed(c.seed), m as u32 * per + s, x as u32);
                g.sweep(1, false, c.beta, box_seed(c.seed), 0, 0);
                g.sweep(1, false, c.beta, box_seed(c.seed), 0, 0);
            }
            ok(unsafe { bi_endpoint(g.h, c.histories as c_int, c.beta, box_seed(c.seed), m as u32 * per + c.apart as u32, x as u32, c.relax as c_int, c.finish as c_int, part.as_mut_ptr()) });
            (0..2 * nr).for_each(|i| parts[i] += part[i] / c.endpoints as f64);
            if c.out != "-" && m % (c.endpoints / 4).max(1) == 0 {
                let u = g.links();
                for (a, &l) in around.iter_mut().zip(&chosen) {
                    let v = b.surroundings(&u, l);
                    (0..2).for_each(|i| a[i] += v[i] / c.endpoints.min(4) as f64);
                }
            }
            if c.means {
                g.accumulate(m % 2);
            }
            g.gauge(1, c.finish, c.delta, 1.0);
            norms.iter_mut().zip(g.norms()).for_each(|(a, v)| *a += v / c.endpoints as f64);
        }
        let (mut sums, mut counts) = (vec![0.0; SHELLS * nr], vec![0 as c_int; SHELLS * nr]);
        ok(unsafe { bi_shells(g.h, sums.as_mut_ptr(), counts.as_mut_ptr()) });
        let (mut lows, mut parts_near) = (vec![0.0; nr], vec![0.0; nr]);
        if c.means && c.endpoints > 1 {
            for r in 0..nr {
                let (p, q, l) = (g.means(0, r), g.means(1, r), src[r] as usize);
                let f = 0.5 / (c.endpoints / 2) as f64;
                lows[r] = f * (packing(&b, &p, &q) + packing(&b, &q, &p));
                parts_near[r] = f * (partner_part(&b, l, &p, &q) + partner_part(&b, l, &q, &p));
            }
        }
        let (mut line, mut record) = (String::new(), String::new());
        for w in 0..nw {
            let (mut up, mut dr, mut lo, mut near, mut dq) = (0.0, 0.0, 0.0, 0.0, [0.0; 2]);
            for k in 0..2 {
                let range = if k == 0 { 0..take[0] } else { take[0]..ns };
                let mut s = Shells::zero();
                for i in range.clone() {
                    let l = chosen[i];
                    let mut own = Shells::zero();
                    let (mut dn, mut ln, mut pn) = (0.0, 0.0, 0.0);
                    for d in 0..3 {
                        let r = index(w, i, d);
                        let one = Shells { count: (0..SHELLS).map(|q| counts[q * nr + r] as f64).collect(), square: (0..SHELLS).map(|q| sums[q * nr + r] / c.endpoints as f64).collect() };
                        own.add(&one, 1.0 / 3.0);
                        dn += norms[r] / 3.0;
                        (0..2).for_each(|q| dq[q] += weight[k] * parts[q * nr + r] / (3 * range.len()) as f64);
                        ln += lows[r] / 3.0;
                        pn += parts_near[r] / 3.0;
                    }
                    if c.out != "-" {
                        let y = b.links[l];
                        record += &format!("L\t{}\t{}\t{}\t{}\t{}\t{}\t{},{},{},{}\t{}\t{}\t{:.4}\t{:.4}\t{:.4}\t{:.4}\t{:.4}\t{:.4}\n", c.tag, c.beta, c.n, x, c.windows[w], ["T", "C"][k], y.0[0], y.0[1], y.0[2], y.0[3], y.1,
                            b.partners[l - b.nv], around[i][0], around[i][1], own.bound(), dn, ln, pn);
                    }
                    s.add(&own, 1.0 / range.len() as f64);
                    dr += weight[k] * dn / range.len() as f64;
                    lo += weight[k] * ln / range.len() as f64;
                    near += weight[k] * pn / range.len() as f64;
                }
                up += weight[k] * s.bound();
                if c.out != "-" {
                    let list: Vec<String> = (0..SHELLS).filter(|&q| s.count[q] > 0.0).map(|q| format!("{q}:{:.4}:{:.3e}", s.count[q], s.square[q])).collect();
                    record += &format!("S\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n", c.tag, c.beta, c.n, x, c.windows[w], ["T", "C"][k], list.join(" "));
                }
                cells[w][k].push(s);
            }
            direct[w].push(dr);
            low[w].push(lo);
            line += &format!(" | t={} U {up:.3} D {:.3} {:.3} {dr:.3} L {lo:.3} (partners {near:.3})", c.windows[w], dq[0], dq[1]);
        }
        if c.out != "-" {
            std::fs::OpenOptions::new().create(true).append(true).open(&c.out).unwrap().write_all(record.as_bytes()).unwrap();
        }
        println!("ext {x}{line}  [{:.0} s]", clock.elapsed().as_secs_f64());
    }
    for w in 0..nw {
        // bound from the shell sums pooled over the exteriors, error from the jackknife
        let pooled = |skip: usize| {
            (0..2).map(|k| {
                let v: Vec<&Shells> = cells[w][k].iter().enumerate().filter(|(i, _)| *i != skip).map(|(_, s)| s).collect();
                let mut s = Shells::zero();
                v.iter().for_each(|o| s.add(o, 1.0 / v.len() as f64));
                weight[k] * s.bound()
            }).sum::<f64>()
        };
        let all = pooled(usize::MAX);
        let ne = c.exteriors;
        let del: Vec<f64> = if ne > 1 { (0..ne).map(pooled).collect() } else { vec![all] };
        let mid = del.iter().sum::<f64>() / del.len() as f64;
        let err = (del.iter().map(|v| (v - mid).powi(2)).sum::<f64>() * (del.len() as f64 - 1.0) / del.len() as f64).sqrt();
        let ((md, ed), (ml, el)) = (mean_error(&direct[w]), mean_error(&low[w]));
        println!("summary {} beta={} n={} window={} exteriors={ne} U {all:.4} +- {err:.4} | D({}) {md:.4} +- {ed:.4} | L {ml:.4} +- {el:.4}", c.tag, c.beta, c.n, c.windows[w], c.histories);
    }
}

/// Log-log interpolation of the side n at which the lower estimate crosses `level`.
fn crossing(points: &[(f64, f64)], level: f64) -> Option<f64> {
    points.windows(2).find(|p| (p[0].1 - level) * (p[1].1 - level) <= 0.0).map(|p| {
        let (x, y) = (p[0], p[1]);
        (x.0.ln() + (level / x.1).ln() / (y.1 / x.1).ln() * (y.0 / x.0).ln()).exp()
    })
}

/// Reduction of the tables written by `averaged`; the rules are those of the registration.
fn reduce(files: &[String]) {
    use std::collections::BTreeMap;
    type Key = (String, String, usize, usize); // tag, beta, n, window
    #[derive(Default)]
    struct Exterior {
        low: [Vec<f64>; 2],
        near: [Vec<f64>; 2],
        direct: [Vec<f64>; 2],
        shells: [Vec<Shells>; 2],
    }
    let mut cells: BTreeMap<Key, BTreeMap<usize, Exterior>> = BTreeMap::new();
    let mut sources: BTreeMap<Key, Vec<(f64, f64, f64, f64, String)>> = BTreeMap::new(); // low, upper, plaquette, least staple, place
    for file in files {
        for row in std::fs::read_to_string(file).expect("table").lines() {
            let f: Vec<&str> = row.split('\t').collect();
            let key = (f[1].to_string(), f[2].to_string(), f[3].parse().unwrap(), f[5].parse().unwrap());
            let k = (f[6] == "C") as usize;
            let e = cells.entry(key.clone()).or_default().entry(f[4].parse().unwrap()).or_default();
            if f[0] == "L" {
                let v: Vec<f64> = f[10..16].iter().map(|x| x.parse().unwrap()).collect();
                e.low[k].push(v[4]);
                e.direct[k].push(v[3]);
                e.near[k].push(v[5]);
                sources.entry(key).or_default().push((v[4], v[2], v[0], v[1], format!("{} ext {} link {} dir {}", f[6], f[4], f[7], f[8])));
            } else {
                let mut s = Shells::zero();
                for item in f[7].split(' ') {
                    let p: Vec<&str> = item.split(':').collect();
                    let q: usize = p[0].parse().unwrap();
                    (s.count[q], s.square[q]) = (p[1].parse().unwrap(), p[2].parse().unwrap());
                }
                e.shells[k].push(s);
            }
        }
    }
    println!("tag beta n window exteriors | L mean +- error, median, min, max, spread between exteriors, part of it from the sampling of links | U +- error | D | partner part of L +- error");
    let mut curves: BTreeMap<(String, String, usize), Vec<(f64, Vec<f64>)>> = BTreeMap::new();
    for ((tag, beta, n, window), exteriors) in &cells {
        let nf = *n as f64;
        let volume = 4.0 * nf.powi(3) * (nf - 1.0);
        let weight = [24.0 * nf * nf * (nf - 1.0) / volume, 8.0 * nf.powi(3) / volume];
        let mean = |v: &[f64]| v.iter().sum::<f64>() / v.len() as f64;
        let low: Vec<f64> = exteriors.values().map(|e| (0..2).map(|k| weight[k] * mean(&e.low[k])).sum()).collect();
        let direct: Vec<f64> = exteriors.values().map(|e| (0..2).map(|k| weight[k] * mean(&e.direct[k])).sum()).collect();
        let near: Vec<f64> = exteriors.values().map(|e| (0..2).map(|k| weight[k] * mean(&e.near[k])).sum()).collect();
        let sampling = (exteriors.values().map(|e| (0..2).map(|k| (weight[k] * mean_error(&e.low[k]).1).powi(2)).sum::<f64>()).sum::<f64>() / low.len() as f64).sqrt();
        let list: Vec<&Exterior> = exteriors.values().collect();
        let upper = |skip: usize| {
            (0..2).map(|k| {
                let mut s = Shells::zero();
                let v: Vec<&Shells> = list.iter().enumerate().filter(|(i, _)| *i != skip).flat_map(|(_, e)| &e.shells[k]).collect();
                v.iter().for_each(|o| s.add(o, 1.0 / v.len() as f64));
                weight[k] * s.bound()
            }).sum::<f64>()
        };
        let ne = list.len();
        let del: Vec<f64> = (0..ne).map(|i| if ne > 1 { upper(i) } else { upper(ne) }).collect();
        let eu = (del.iter().map(|v| (v - mean(&del)).powi(2)).sum::<f64>() * (ne as f64 - 1.0) / ne as f64).sqrt();
        let (m, e) = mean_error(&low);
        let mut sorted = low.clone();
        sorted.sort_by(f64::total_cmp);
        println!("{tag} {beta} {n} {window} {ne} | {m:.3} +- {e:.3} {:.3} {:.3} {:.3} {:.3} {sampling:.3} | {:.3} +- {eu:.3} | {:.3} | {:.3} +- {:.3}", quantile(&sorted, 0.5), sorted[0], sorted[ne - 1], e * (ne as f64).sqrt(), upper(usize::MAX), mean(&direct), mean(&near), mean_error(&near).1);
        curves.entry((tag.clone(), beta.clone(), *window)).or_default().push((nf, low));
    }
    println!("\nper link: tag beta n window stratum count | lower estimate median, 90%, 99%, max | correlation of the lower estimate with the plaquettes at the link and with the least staple norm | three largest");
    for ((tag, beta, n, window), all) in &sources {
        for stratum in ["T", "C"] {
            let mut v: Vec<_> = all.iter().filter(|s| s.4.starts_with(stratum)).collect();
            v.sort_by(|a, b| a.0.total_cmp(&b.0));
            let x: Vec<f64> = v.iter().map(|s| s.0).collect();
            let correlation = |g: &dyn Fn(&(f64, f64, f64, f64, String)) -> f64| {
                let y: Vec<f64> = v.iter().map(|s| g(s)).collect();
                let (mx, my) = (x.iter().sum::<f64>() / x.len() as f64, y.iter().sum::<f64>() / y.len() as f64);
                let c = |a: &[f64], ma: f64, b: &[f64], mb: f64| a.iter().zip(b).map(|(p, q)| (p - ma) * (q - mb)).sum::<f64>();
                c(&x, mx, &y, my) / (c(&x, mx, &x, mx) * c(&y, my, &y, my)).sqrt()
            };
            let top: Vec<String> = v.iter().rev().take(3).map(|s| format!("{:.2} (P {:.2}, S {:.2}; {})", s.0, s.2, s.3, s.4)).collect();
            println!("{tag} {beta} {n} {window} {stratum} {} | {:.3} {:.3} {:.3} {:.3} | {:.2} {:.2} | {}", x.len(), quantile(&x, 0.5), quantile(&x, 0.9), quantile(&x, 0.99), x[x.len() - 1], correlation(&|s| s.2), correlation(&|s| s.3), top.join("; "));
        }
    }
    // critical short side N_c of the torus at each coupling: public critical couplings, 5.3 interpolated in YM-GLUE1
    let short_side = |b: &str| match b { "1.8735" => Some(2.0), "2.177" => Some(3.0), "2.2991" => Some(4.0), "2.3898" => Some(5.3), "2.5115" => Some(8.0), _ => None };
    println!("\nside n at which the lower estimate crosses a level (bootstrap over exteriors), and the exponent p of n ~ N_c^p over the couplings of the tag");
    let tags: std::collections::BTreeSet<(String, usize)> = curves.keys().map(|k| (k.0.clone(), k.2)).collect();
    for (tag, window) in tags {
        for level in [2.5, 2.0, 1.5, 1.0] {
            let set: Vec<(f64, &str, &Vec<(f64, Vec<f64>)>)> = curves.iter().filter(|(k, _)| k.0 == tag && k.2 == window).filter_map(|(k, v)| short_side(&k.1).map(|s| (s, k.1.as_str(), v))).collect();
            let mut rng = Stream::new(2026, 0, window as u32, (level * 10.0) as u32);
            let mut trial = |random: bool| -> Vec<Option<f64>> {
                set.iter().map(|(_, _, v)| {
                    let points: Vec<(f64, f64)> = v.iter().map(|(n, x)| (*n, (0..x.len()).map(|i| x[if random { rng.next_u32() as usize % x.len() } else { i }]).sum::<f64>() / x.len() as f64)).collect();
                    crossing(&points, level)
                }).collect()
            };
            let slope = |c: &[Option<f64>]| -> Option<f64> {
                let p: Vec<(f64, f64)> = c.iter().zip(&set).filter_map(|(x, s)| x.map(|x| (s.0.ln(), x.ln()))).collect();
                if p.len() < 2 { return None; }
                let (mx, my) = (p.iter().map(|q| q.0).sum::<f64>() / p.len() as f64, p.iter().map(|q| q.1).sum::<f64>() / p.len() as f64);
                Some(p.iter().map(|q| (q.0 - mx) * (q.1 - my)).sum::<f64>() / p.iter().map(|q| (q.0 - mx).powi(2)).sum::<f64>())
            };
            let best = trial(false);
            let boot: Vec<Vec<Option<f64>>> = (0..400).map(|_| trial(true)).collect();
            let spread = |v: Vec<f64>| if v.len() < 200 { f64::NAN } else { mean_error(&v).1 * (v.len() as f64).sqrt() };
            let text: Vec<String> = set.iter().enumerate().map(|(i, s)| match best[i] { Some(x) => format!("{}: {x:.2}({:.2})", s.1, spread(boot.iter().filter_map(|b| b[i]).collect())), None => format!("{}: none", s.1) }).collect();
            println!("{tag} window {window} level {level}: {} | p = {}", text.join(", "), match slope(&best) { Some(p) => format!("{p:.2}({:.2}) from {} couplings", spread(boot.iter().filter_map(|b| slope(b)).collect()), best.iter().flatten().count()), None => "none".into() });
        }
    }
}

fn run(c: &Run) {
    let b = BlockGeometry::new(c.n);
    let strata = b.strata();
    let take = [c.tangential.min(strata[0].len()), c.crossing.min(strata[1].len())];
    let nr = 3 * (take[0] + take[1]);
    let t = tables((6.0 * c.beta).clamp(0.5, 90.0), c.rotation);
    let g = Gpu::new(&b, nr, &t, c.means);
    assert!(c.sweeps % (4 * c.every) == 0, "the number of readings must be a multiple of four");
    let mut sink: Box<dyn Write> = if c.out == "-" { Box::new(std::io::stdout()) } else { Box::new(std::fs::OpenOptions::new().create(true).append(true).open(&c.out).unwrap()) };
    println!("# run {} beta={} n={} pins={} sides={:?} beta_ext={} |V|={} T={}x{} C={}x{} sweeps={} every={} relax={}x mode {} finish={} seed={} rotation={}", c.tag, c.beta, c.n, c.pins, c.sides, c.beta_ext,
        b.nv, take[0], strata[0].len(), take[1], strata[1].len(), c.sweeps, c.every, c.relax, c.mode, c.finish, c.seed, c.rotation);
    let mut torus = Source::new(c);
    let clock = std::time::Instant::now();
    let (mut ups, mut los, mut series) = (Vec::new(), Vec::new(), vec![0.0; c.sweeps / c.every]);
    let mut per_link: [Vec<f64>; 2] = [Vec::new(), Vec::new()];
    for x in 0..c.first + c.exteriors {
        let mut pick = Stream::new(c.seed, 0xffff_fff0, x as u32, 7);
        let u = torus.exterior(c, &b, &mut pick);
        if x < c.first {
            continue;
        }
        g.set_links(&u);
        g.thermalize(c, x);
        let chosen = choose(&strata, take, &mut pick);
        let src: Vec<c_int> = chosen.iter().flat_map(|&l| [l as c_int; 3]).collect();
        let dir: Vec<f32> = (0..nr).flat_map(|r| [0, 1, 2].map(|i| if r % 3 == i { 1.0 } else { 0.0 })).collect();
        g.set_sources(&src, &dir);
        let steps = c.sweeps / c.every;
        let mut halves = [vec![0.0; nr], vec![0.0; nr]];
        for m in 0..steps {
            for s in 0..c.every {
                g.sweep(0, true, c.beta, box_seed(c.seed), (m * c.every + s) as u32, x as u32);
                g.gauge(c.mode, c.relax, c.delta, 1.0);
            }
            g.gauge(1, c.finish, c.delta, 1.0);
            let v = g.norms();
            let mean = |a: usize, n: usize| v[3 * a..3 * (a + n)].iter().sum::<f64>() / (3 * n) as f64;
            series[m] += (strata[0].len() as f64 * mean(0, take[0]) + strata[1].len() as f64 * mean(take[0], take[1])) / b.nv as f64 / c.exteriors as f64;
            if 2 * m >= steps {
                let half = (4 * m >= 3 * steps) as usize;
                halves[half].iter_mut().zip(&v).for_each(|(a, b)| *a += b / (steps / 4) as f64);
                if c.means {
                    g.accumulate(half);
                }
            }
        }
        let count = (steps / 4) as f64;
        let low: Vec<f64> = if c.means {
            (0..nr)
                .map(|r| {
                    let (p, q) = (g.means(0, r), g.means(1, r));
                    0.5 * (packing(&b, &p, &q) + packing(&b, &q, &p)) / count
                })
                .collect()
        } else {
            vec![0.0; nr]
        };
        let (mut up, mut lo, mut noise) = (0.0, 0.0, 0.0);
        for k in 0..2 {
            let range = if k == 0 { 0..take[0] } else { take[0]..take[0] + take[1] };
            let mut vals = Vec::new();
            for i in range {
                let l = chosen[i];
                let u3: Vec<f64> = (3 * i..3 * i + 3).map(|r| 0.5 * (halves[0][r] + halves[1][r])).collect();
                let first: f64 = (3 * i..3 * i + 3).map(|r| halves[0][r]).sum::<f64>() / 3.0;
                let y = b.links[l];
                writeln!(sink, "{}\t{}\t{}\t{}\t{}\t{},{},{},{}\t{}\t{}\t{:.5}\t{:.5}\t{:.5}\t{:.5}\t{:.5}\t{:.5}\t{:.5}", c.tag, c.beta, c.n, x, ["T", "C"][k], y.0[0], y.0[1], y.0[2], y.0[3], y.1,
                    b.partners[l - b.nv], u3[0], u3[1], u3[2], first, low[3 * i], low[3 * i + 1], low[3 * i + 2]).unwrap();
                vals.push(u3.iter().sum::<f64>() / 3.0);
                per_link[k].push(u3.iter().sum::<f64>() / 3.0);
                lo += low[3 * i..3 * i + 3].iter().sum::<f64>() / 3.0 * strata[k].len() as f64 / take[k] as f64 / b.nv as f64;
            }
            let (m, e) = mean_error(&vals);
            let weight = strata[k].len() as f64 / b.nv as f64;
            up += weight * m;
            noise += (weight * e).powi(2) * (1.0 - take[k] as f64 / strata[k].len() as f64);
        }
        sink.flush().unwrap();
        println!("ext {x}: R_up {up:.4} (link sampling {:.4}) R_lo {lo:.4}  [{:.0} s]", noise.sqrt(), clock.elapsed().as_secs_f64());
        ups.push(up);
        los.push(lo);
    }
    let every = (series.len() / 16).max(1);
    println!("R_up against sweeps: {}", series.iter().enumerate().filter(|(i, _)| (i + 1) % every == 0).map(|(i, v)| format!("{}:{v:.3}", (i + 1) * c.every)).collect::<Vec<_>>().join(" "));
    let ((mu, eu), (ml, el)) = (mean_error(&ups), mean_error(&los));
    ups.sort_by(f64::total_cmp);
    println!("summary {} beta={} n={} exteriors={} R_up {mu:.4} +- {eu:.4} median {:.4} min {:.4} max {:.4} | R_lo {ml:.4} +- {el:.4}", c.tag, c.beta, c.n, c.exteriors, quantile(&ups, 0.5), ups[0], ups[ups.len() - 1]);
    for k in 0..2 {
        per_link[k].sort_by(f64::total_cmp);
        println!("per link {} ({}): median {:.3} 90% {:.3} 99% {:.3} max {:.3}", ["T", "C"][k], per_link[k].len(), quantile(&per_link[k], 0.5), quantile(&per_link[k], 0.9), quantile(&per_link[k], 0.99), per_link[k].last().unwrap());
    }
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    if a.first().is_some_and(|m| m != "transport" && m != "reduce") {
        ok(unsafe { bi_blocking() });
    }
    match a.first().map(String::as_str) {
        Some("transport") => check_transport(),
        Some("response") => check_response(),
        Some("run") => run(&Run::parse(&a[1..])),
        Some("avg") => averaged(&Run::parse(&a[1..])),
        Some("reduce") => reduce(&a[1..]),
        _ => eprintln!("usage: ym_glue3 transport | response | run key=value ... | avg key=value ... | reduce table ..."),
    }
}
