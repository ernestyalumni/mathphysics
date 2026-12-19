//! YM-AM5r: Monte Carlo test of the one-cell annihilation of YM-AM5a
//! (reviewed commit 374294bc), Section 4: under product Haar, a gauge-invariant
//! function of a fine vertex box of widths <= 1 has constant conditional mean
//! given the projected coarse field. Registration:
//! docs/plans/yang-mills-mass-gap/ledger/evidence/YM-AM5r/registration.md.
//!
//! The projected average (Hexagon v7, Definition 438) is computed from raw,
//! not gauge-fixed, iid Haar links with gauge-covariant paths
//!   P_x = T(2z -> x) U_{x,r} U_{x+e_r,r} T(2z+2e_r -> x+2e_r)^{-1},
//! T the product along the block tree of Definition def:blockgauge
//! (tree link: o_d = 0 and o_e = 0 for all e > d). SU(2) as unit quaternions,
//! Pi_g = vector part, tr U = 2 q0. Standard library only.
//!
//! Usage: ym_am5r_annihilation_mc [samples_per_plane] [seed]

use std::collections::HashMap;
use std::time::Instant;

#[derive(Clone, Copy, Debug)]
struct Q([f64; 4]);

impl Q {
    const ID: Q = Q([1.0, 0.0, 0.0, 0.0]);
    fn mul(self, o: Q) -> Q {
        let (a, b) = (self.0, o.0);
        Q([
            a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3],
            a[0] * b[1] + a[1] * b[0] + a[2] * b[3] - a[3] * b[2],
            a[0] * b[2] - a[1] * b[3] + a[2] * b[0] + a[3] * b[1],
            a[0] * b[3] + a[1] * b[2] - a[2] * b[1] + a[3] * b[0],
        ])
    }
    fn conj(self) -> Q {
        Q([self.0[0], -self.0[1], -self.0[2], -self.0[3]])
    }
    fn tr(self) -> f64 {
        2.0 * self.0[0]
    }
    fn im(self) -> [f64; 3] {
        [self.0[1], self.0[2], self.0[3]]
    }
    fn dist(self, o: Q) -> f64 {
        (0..4).map(|i| (self.0[i] - o.0[i]).powi(2)).sum::<f64>().sqrt()
    }
    fn exp_pure(v: [f64; 3]) -> Q {
        let n = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
        if n < 1e-300 {
            return Q::ID;
        }
        let s = n.sin() / n;
        Q([n.cos(), s * v[0], s * v[1], s * v[2]])
    }
}

/// xoshiro256** seeded by splitmix64.
struct Rng([u64; 4]);
impl Rng {
    fn new(seed: u64) -> Rng {
        let mut z = seed;
        let mut s = [0u64; 4];
        for v in s.iter_mut() {
            z = z.wrapping_add(0x9E3779B97F4A7C15);
            let mut x = z;
            x = (x ^ (x >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
            x = (x ^ (x >> 27)).wrapping_mul(0x94D049BB133111EB);
            *v = x ^ (x >> 31);
        }
        Rng(s)
    }
    fn next_u64(&mut self) -> u64 {
        let s = &mut self.0;
        let result = s[1].wrapping_mul(5).rotate_left(7).wrapping_mul(9);
        let t = s[1] << 17;
        s[2] ^= s[0];
        s[3] ^= s[1];
        s[1] ^= s[2];
        s[0] ^= s[3];
        s[2] ^= t;
        s[3] = s[3].rotate_left(45);
        result
    }
    /// uniform on (-1, 1)
    fn sym(&mut self) -> f64 {
        ((self.next_u64() >> 11) as f64 + 0.5) / ((1u64 << 52) as f64) - 1.0
    }
    /// Haar on SU(2) = uniform on S^3 (Marsaglia 1972).
    fn haar(&mut self) -> Q {
        let (x1, x2, s1) = loop {
            let (a, b) = (self.sym(), self.sym());
            let s = a * a + b * b;
            if s < 1.0 {
                break (a, b, s);
            }
        };
        let (x3, x4, s2) = loop {
            let (a, b) = (self.sym(), self.sym());
            let s = a * a + b * b;
            if s < 1.0 && s > 0.0 {
                break (a, b, s);
            }
        };
        let f = ((1.0 - s1) / s2).sqrt();
        Q([x1, x2, x3 * f, x4 * f])
    }
}

type X = [i32; 4];

#[derive(Clone, Copy)]
struct Plane {
    mu: usize,
    nu: usize,
    rho: usize,
    sig: usize,
}

const NSITES: usize = 8 * 8 * 2 * 2;

fn site_index(p: &Plane, x: X) -> usize {
    let (a, b, r, s) = (x[p.mu] + 2, x[p.nu] + 2, x[p.rho], x[p.sig]);
    assert!((0..8).contains(&a) && (0..8).contains(&b) && (0..2).contains(&r) && (0..2).contains(&s), "site outside region: {:?}", x);
    (((a * 8 + b) * 2 + r) * 2 + s) as usize
}

fn site_of_index(p: &Plane, i: usize) -> X {
    let i = i as i32;
    let s = i % 2;
    let r = (i / 2) % 2;
    let b = (i / 4) % 8 - 2;
    let a = i / 32 - 2;
    let mut x = [0; 4];
    x[p.mu] = a;
    x[p.nu] = b;
    x[p.rho] = r;
    x[p.sig] = s;
    x
}

fn add(x: X, d: usize, k: i32) -> X {
    let mut y = x;
    y[d] += k;
    y
}

fn off(v: i32) -> i32 {
    v.rem_euclid(2)
}

fn is_tree(x: X, d: usize) -> bool {
    off(x[d]) == 0 && (d + 1..4).all(|e| off(x[e]) == 0)
}

struct Field<'a> {
    p: Plane,
    links: &'a [Q],
}

impl<'a> Field<'a> {
    fn u(&self, x: X, d: usize) -> Q {
        self.links[site_index(&self.p, x) * 4 + d]
    }
    /// product along the block tree from the root r (all offsets even) to r + o
    fn tree(&self, r: X, o: [i32; 4]) -> Q {
        let mut cur = r;
        let mut prod = Q::ID;
        for d in 0..4 {
            if o[d] == 1 {
                assert!(is_tree(cur, d), "not a tree link: {:?} {}", cur, d);
                prod = prod.mul(self.u(cur, d));
                cur = add(cur, d, 1);
            }
        }
        prod
    }
    /// projected average of Definition 438 on the coarse link (z, d)
    fn coarse(&self, z: X, d: usize) -> Q {
        let root = [2 * z[0], 2 * z[1], 2 * z[2], 2 * z[3]];
        let root2 = add(root, d, 2);
        let mut paths = [Q::ID; 16];
        for (k, pk) in paths.iter_mut().enumerate() {
            let o = [(k & 1) as i32, ((k >> 1) & 1) as i32, ((k >> 2) & 1) as i32, ((k >> 3) & 1) as i32];
            let x = [root[0] + o[0], root[1] + o[1], root[2] + o[2], root[3] + o[3]];
            let t1 = self.tree(root, o);
            let t2 = self.tree(root2, o);
            *pk = t1.mul(self.u(x, d)).mul(self.u(add(x, d, 1), d)).mul(t2.conj());
        }
        let p0 = paths[0];
        let p0i = p0.conj();
        let mut a = [0.0f64; 3];
        for pk in paths.iter() {
            let v = p0i.mul(*pk).im();
            for t in 0..3 {
                a[t] += v[t] / 16.0;
            }
        }
        p0.mul(Q::exp_pure(a))
    }
    fn cz(&self, zm: i32, zn: i32) -> X {
        let mut z = [0; 4];
        z[self.p.mu] = zm;
        z[self.p.nu] = zn;
        z
    }
    fn fx(&self, xm: i32, xn: i32, xr: i32, xs: i32) -> X {
        let mut x = [0; 4];
        x[self.p.mu] = xm;
        x[self.p.nu] = xn;
        x[self.p.rho] = xr;
        x[self.p.sig] = xs;
        x
    }
    /// ordered product of links along a closed lattice path given as steps (+-1 in mu or nu)
    fn loop_fine(&self, start: X, steps: &[(usize, i32)]) -> Q {
        let mut cur = start;
        let mut prod = Q::ID;
        for &(d, s) in steps {
            if s > 0 {
                prod = prod.mul(self.u(cur, d));
                cur = add(cur, d, 1);
            } else {
                cur = add(cur, d, -1);
                prod = prod.mul(self.u(cur, d).conj());
            }
        }
        assert!(cur == start);
        prod
    }
}

/// coarse links needed, keyed by (z_mu, z_nu, is_nu)
fn coarse_map(f: &Field) -> HashMap<(i32, i32, bool), Q> {
    let mus = [(0, 0), (0, 1), (-1, 0), (-1, 1), (1, 0), (1, 1), (0, -1), (0, 2)];
    let nus = [(1, 0), (0, 0), (-1, 0), (2, 0), (1, -1), (0, -1), (1, 1), (0, 1)];
    let mut m = HashMap::new();
    for &(a, b) in mus.iter() {
        m.insert((a, b, false), f.coarse(f.cz(a, b), f.p.mu));
    }
    for &(a, b) in nus.iter() {
        m.insert((a, b, true), f.coarse(f.cz(a, b), f.p.nu));
    }
    m
}

/// coarse closed loop from a list of (z_mu, z_nu, is_nu, forward)
fn coarse_loop(m: &HashMap<(i32, i32, bool), Q>, l: &[(i32, i32, bool, bool)]) -> Q {
    let mut prod = Q::ID;
    for &(a, b, isnu, fwd) in l {
        let c = m[&(a, b, isnu)];
        prod = prod.mul(if fwd { c } else { c.conj() });
    }
    prod
}

const NG: usize = 7;
const NF: usize = 7;
const GNAMES: [&str; NG] = ["chi1/2(C)", "chi1(C)", "chi3/2(C)", "trR-mu", "trR+mu", "trR-nu", "trR+nu"];
const FNAMES: [&str; NF] = ["corner(0,0)", "corner(1,0)", "corner(0,1)", "corner(1,1)", "C1 1x2", "C3 2x1", "C2 2x2"];

fn coarse_fns(m: &HashMap<(i32, i32, bool), Q>) -> [f64; NG] {
    let cpl = coarse_loop(m, &[(0, 0, false, true), (1, 0, true, true), (0, 1, false, false), (0, 0, true, false)]);
    let rmm = coarse_loop(m, &[(-1, 0, false, true), (0, 0, false, true), (1, 0, true, true), (0, 1, false, false), (-1, 1, false, false), (-1, 0, true, false)]);
    let rpm = coarse_loop(m, &[(0, 0, false, true), (1, 0, false, true), (2, 0, true, true), (1, 1, false, false), (0, 1, false, false), (0, 0, true, false)]);
    let rmn = coarse_loop(m, &[(0, -1, false, true), (1, -1, true, true), (1, 0, true, true), (0, 1, false, false), (0, 0, true, false), (0, -1, true, false)]);
    let rpn = coarse_loop(m, &[(0, 0, false, true), (1, 0, true, true), (1, 1, true, true), (0, 2, false, false), (0, 1, true, false), (0, 0, true, false)]);
    let t = cpl.tr();
    [t, t * t - 1.0, t * t * t - 2.0 * t, rmm.tr(), rpm.tr(), rmn.tr(), rpn.tr()]
}

fn fine_fns(f: &Field) -> [f64; NF] {
    let (m, n) = (f.p.mu, f.p.nu);
    let plaq = [(m, 1), (n, 1), (m, -1), (n, -1)];
    let mut out = [0.0; NF];
    for (k, &(r, s)) in [(0, 0), (1, 0), (0, 1), (1, 1)].iter().enumerate() {
        out[k] = f.loop_fine(f.fx(1, 1, r, s), &plaq).tr();
    }
    out[4] = f.loop_fine(f.fx(1, 0, 0, 0), &[(m, 1), (n, 1), (n, 1), (m, -1), (n, -1), (n, -1)]).tr();
    out[5] = f.loop_fine(f.fx(0, 1, 0, 0), &[(m, 1), (m, 1), (n, 1), (m, -1), (m, -1), (n, -1)]).tr();
    out[6] = f.loop_fine(f.fx(0, 0, 0, 0), &[(m, 1), (m, 1), (n, 1), (n, 1), (m, -1), (m, -1), (n, -1), (n, -1)]).tr();
    out
}

fn sample_links(rng: &mut Rng, links: &mut [Q]) {
    for l in links.iter_mut() {
        *l = rng.haar();
    }
}

/// T0: gauge covariance of the coarse links and invariance of the traces
fn covariance_check(p: Plane, rng: &mut Rng, reps: usize) -> f64 {
    let mut worst = 0.0f64;
    let mut links = vec![Q::ID; NSITES * 4];
    let mut glinks = vec![Q::ID; NSITES * 4];
    for _ in 0..reps {
        sample_links(rng, &mut links);
        let mut g: HashMap<X, Q> = HashMap::new();
        for i in 0..NSITES {
            let x = site_of_index(&p, i);
            for d in 0..4 {
                let y = add(x, d, 1);
                let gx = *g.entry(x).or_insert_with(|| rng.haar());
                let gy = *g.entry(y).or_insert_with(|| rng.haar());
                glinks[i * 4 + d] = gx.mul(links[i * 4 + d]).mul(gy.conj());
            }
        }
        let f0 = Field { p, links: &links };
        let f1 = Field { p, links: &glinks };
        let m0 = coarse_map(&f0);
        let m1 = coarse_map(&f1);
        for (key, c0) in m0.iter() {
            let (a, b, isnu) = *key;
            let d = if isnu { p.nu } else { p.mu };
            let z = f0.cz(a, b);
            let r = [2 * z[0], 2 * z[1], 2 * z[2], 2 * z[3]];
            let r2 = add(r, d, 2);
            let expect = g[&r].mul(*c0).mul(g[&r2].conj());
            worst = worst.max(expect.dist(m1[key]));
        }
        let (a0, a1) = (coarse_fns(&m0), coarse_fns(&m1));
        let (b0, b1) = (fine_fns(&f0), fine_fns(&f1));
        for k in 0..NG {
            worst = worst.max((a0[k] - a1[k]).abs());
        }
        for k in 0..NF {
            worst = worst.max((b0[k] - b1[k]).abs());
        }
    }
    worst
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let n: usize = args.get(1).map(|s| s.parse().unwrap()).unwrap_or(1_500_000);
    let seed: u64 = args.get(2).map(|s| s.parse().unwrap()).unwrap_or(20261219);
    println!("YM-AM5r annihilation Monte Carlo: samples per plane {}, seed {}", n, seed);
    let planes: Vec<(usize, usize)> = vec![(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)];
    let (mut t0_worst, mut t1_max, mut t2_min, mut t4_max) = (0.0f64, 0.0f64, f64::INFINITY, 0.0f64);
    let mut t1_fail = 0usize;
    for (pi, &(mu, nu)) in planes.iter().enumerate() {
        let others: Vec<usize> = (0..4).filter(|&e| e != mu && e != nu).collect();
        let p = Plane { mu, nu, rho: others[0], sig: others[1] };
        let mut rng = Rng::new(seed.wrapping_mul(1000003).wrapping_add(pi as u64));
        let cov = covariance_check(p, &mut rng, 200);
        t0_worst = t0_worst.max(cov);
        let start = Instant::now();
        let mut links = vec![Q::ID; NSITES * 4];
        let mut s = [[0.0f64; NG]; NF];
        let mut s2 = [[0.0f64; NG]; NF];
        let mut gs = [0.0f64; NG];
        let mut gs2 = [0.0f64; NG];
        for _ in 0..n {
            sample_links(&mut rng, &mut links);
            let f = Field { p, links: &links };
            let m = coarse_map(&f);
            let gv = coarse_fns(&m);
            let fv = fine_fns(&f);
            for j in 0..NG {
                gs[j] += gv[j];
                gs2[j] += gv[j] * gv[j];
                for i in 0..NF {
                    let v = fv[i] * gv[j];
                    s[i][j] += v;
                    s2[i][j] += v * v;
                }
            }
        }
        let nf = n as f64;
        let stat = |sum: f64, sq: f64| -> (f64, f64, f64) {
            let mean = sum / nf;
            let var = (sq / nf - mean * mean).max(0.0) * nf / (nf - 1.0);
            let se = (var / nf).sqrt();
            (mean, se, mean / se)
        };
        println!();
        println!("plane (mu,nu)=({},{}), transverse (rho,sigma)=({},{}); T0 covariance max deviation {:.2e}; {:.1} s",
            mu, nu, p.rho, p.sig, cov, start.elapsed().as_secs_f64());
        print!("{:<12}", "f \\ G");
        for name in GNAMES.iter() {
            print!(" {:>22}", name);
        }
        println!();
        for i in 0..NF {
            print!("{:<12}", FNAMES[i]);
            for j in 0..NG {
                let (mean, _se, z) = stat(s[i][j], s2[i][j]);
                print!(" {:>+11.5} (z{:>+8.2})", mean, z);
                if i < 4 {
                    t1_max = t1_max.max(z.abs());
                    if z.abs() >= 4.5 {
                        t1_fail += 1;
                    }
                }
                if i == 6 && j == 0 {
                    t2_min = t2_min.min(z);
                }
            }
            println!();
        }
        print!("{:<12}", "mean G");
        for j in 0..NG {
            let (mean, _se, z) = stat(gs[j], gs2[j]);
            print!(" {:>+11.5} (z{:>+8.2})", mean, z);
            t4_max = t4_max.max(z.abs());
        }
        println!();
    }
    println!();
    println!("T0 covariance: max deviation {:.2e} -> {}", t0_worst, if t0_worst < 1e-12 { "PASS" } else { "FAIL" });
    println!("T1 corner plaquettes x 7 coarse functions (168): max |z| {:.2}, failures {} -> {}", t1_max, t1_fail, if t1_fail == 0 { "PASS" } else { "FAIL" });
    println!("T2 2x2 straight-path square vs chi1/2(C): min z {:.2} -> {}", t2_min, if t2_min > 10.0 { "PASS" } else { "FAIL" });
    println!("T4 means of coarse functions (42): max |z| {:.2} -> {}", t4_max, if t4_max < 4.5 { "PASS" } else { "FAIL" });
}
