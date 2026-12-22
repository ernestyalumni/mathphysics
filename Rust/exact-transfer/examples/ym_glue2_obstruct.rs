//! YM-GLUE2: obstructions to volume-uniform gluing criteria for SU(2) Wilson at beta = 11949/5000.
//!
//! Subcommands (registration: docs/plans/yang-mills-mass-gap/ledger/evidence/YM-GLUE2/registration.md):
//!   exact   rational enclosures of the one-link response constants rho_l and sigma(a,l)
//!   geom    exterior faces, good exterior links and Dobrushin-Shlosman lower bounds of blocks
//!   pin     Monte Carlo test of the conjugation lemma on the corner (fixed exterior; frames integrated)
//!   layer   relative-frame order between two flat slices (numerical)
//!   bulk    8^4 averages of single-link quantities (numerical)
//!   row     row diameter with fixed lateral links and integrated frames (numerical, addendum A)
//!   float   double-precision recomputation of quoted numbers
use num_bigint::BigInt;
use num_rational::BigRational;
use num_traits::{One, ToPrimitive, Zero};
use std::collections::{BTreeMap, BTreeSet};

const BETA: f64 = 11949.0 / 5000.0;
type Q = BigRational;
fn r(a: i64, b: i64) -> Q {
    Q::new(BigInt::from(a), BigInt::from(b))
}

// ---------- exact constants ----------
/// (1/2) B(p, M + 1/2) for integers p >= 1, M >= 1.
fn half_beta(p: usize, m: usize) -> Q {
    let mut v = r(1, 2);
    for j in 1..p {
        v *= r(j as i64, 1);
    }
    for j in 0..p {
        v /= r(2 * (m + j) as i64 + 1, 2);
    }
    v
}
/// Lower bound of int_0^1 g(w) sinh(a beta t) dt, g = sinh(l beta w) for l > 0 and g = w for l = 0.
fn numerator(l: i64, a: i64) -> Q {
    let b = r(11949, 5000);
    let odd = |c: i64| {
        let x = r(c, 1) * &b;
        let mut t = x.clone();
        let mut out = vec![t.clone()];
        for n in (3..=31i64).step_by(2) {
            t = t * &x * &x / r(n * (n - 1), 1);
            out.push(t.clone());
        }
        out
    };
    let sa = odd(a);
    let mut s = Q::zero();
    if l == 0 {
        for (j, c) in sa.iter().enumerate() {
            s += c * half_beta(j + 1, 1);
        }
    } else {
        for (i, d) in odd(l).iter().enumerate() {
            for (j, c) in sa.iter().enumerate() {
                s += d * c * half_beta(j + 1, i + 1);
            }
        }
    }
    s
}
/// Enclosure of I_1(z)/z from z^2.
fn i1_over_z(z2: &Q) -> (Q, Q) {
    let x = z2 / r(4, 1);
    let mut t = r(1, 2);
    let mut s = Q::zero();
    for k in 0..50i64 {
        s += &t;
        t = t * &x / r((k + 1) * (k + 2), 1);
    }
    let ratio = &x / r(51 * 52, 1);
    let up = &s + &t / (Q::one() - ratio);
    (s, up)
}
/// Lower bound of the response constant with weight index l and tilt a.
fn response_lower(l: i64, a: i64) -> Q {
    let b = r(11949, 5000);
    let z2 = &b * &b * r(l * l + a * a, 1);
    let pi_up = r(355, 113);
    let up = i1_over_z(&z2).1;
    let den = if l == 0 { pi_up * up / r(2, 1) } else { pi_up * r(l, 2) * b * up };
    numerator(l, a) / den
}
fn exact() {
    let line = |name: &str, v: Q, bound: Q| {
        println!("{} {} lower end {:.9} > {}", if v > bound { "[pass]" } else { "[FAIL]" }, name, v.to_f64().unwrap(), bound);
    };
    line("rho_0", response_lower(0, 1), r(77, 100));
    let c = response_lower(0, 1);
    line("rho_0^2", &c * &c, r(1, 2));
    line("rho_1", response_lower(1, 1), r(18, 25));
    line("rho_2", response_lower(2, 1), r(16, 25));
    line("rho_3", response_lower(3, 1), r(57, 100));
    line("rho_4", response_lower(4, 1), r(13, 25));
    line("rho_5", response_lower(5, 1), r(12, 25));
    line("sigma(2,2)", response_lower(2, 2), r(23, 25));
}

// ---------- geometry ----------
type Link = ([i32; 4], usize);
type Face = ([i32; 4], usize, usize);
fn shift(s: [i32; 4], m: usize, n: i32) -> [i32; 4] {
    let mut t = s;
    t[m] += n;
    t
}
fn links_of(f: &Face) -> [Link; 4] {
    let (s, m, n) = *f;
    [(s, m), (shift(s, m, 1), n), (shift(s, n, 1), m), (s, n)]
}
fn faces_at(l: &Link, d: usize) -> Vec<Face> {
    let (s, m) = *l;
    let mut v = vec![];
    for n in 0..d {
        if n != m {
            for q in [s, shift(s, n, -1)] {
                v.push((q, m.min(n), m.max(n)));
            }
        }
    }
    v
}
fn corner(sg: [i32; 3]) -> BTreeSet<Link> {
    let mut b = BTreeSet::new();
    let mut add = |s: [i32; 4], m: usize, e: i32| {
        b.insert(if e > 0 { (s, m) } else { (shift(s, m, -1), m) });
    };
    for a in 0..3 {
        add([0; 4], a, sg[a]);
        for c in 0..3 {
            if c != a {
                add(shift([0; 4], a, sg[a]), c, sg[c]);
            }
        }
    }
    b
}
struct Geo {
    size: usize,
    faces: usize,
    single: usize,
    good_single: usize,
    good_any: usize,
    sum_single: Q,
    sum_any: Q,
}
/// `skip`: links outside the block that are not summed (none here); d = 3 adds two temporal mixtures.
fn analyze(b: &BTreeSet<Link>, d: usize, rho: &[Q]) -> Geo {
    let mut touch: BTreeSet<Face> = BTreeSet::new();
    for l in b {
        touch.extend(faces_at(l, d));
    }
    let inside = |f: &Face| links_of(f).iter().filter(|l| b.contains(*l)).count();
    let mut ext: BTreeMap<Link, Vec<Face>> = BTreeMap::new();
    for f in &touch {
        for l in links_of(f) {
            if !b.contains(&l) {
                ext.entry(l).or_default().push(*f);
            }
        }
    }
    let private = |f: &Face, not: &Link| links_of(f).iter().any(|l| l != not && ext.get(l).map_or(false, |v| v.len() == 1));
    let level = |i: &Link, p0: &Face, k: &Link| {
        let (mut u, mut m) = (if d == 3 { 2 } else { 0 }, 0);
        for f in faces_at(i, d) {
            if f == *p0 {
                continue;
            }
            if inside(&f) == 1 && private(&f, k) {
                m += 1
            } else {
                u += 1
            }
        }
        u + if m == 1 { 1 } else { 0 }
    };
    let mut g = Geo { size: b.len(), faces: 0, single: 0, good_single: 0, good_any: 0, sum_single: Q::zero(), sum_any: Q::zero() };
    for f in &touch {
        if inside(f) < 4 {
            g.faces += 1;
        }
        if inside(f) == 1 {
            g.single += 1;
        }
    }
    for (k, fs) in &ext {
        let (mut bs, mut ba): (Option<usize>, Option<usize>) = (None, None);
        for p0 in fs {
            if !fs.iter().all(|f| f == p0 || private(f, k)) {
                continue;
            }
            for i in links_of(p0).iter().filter(|l| b.contains(*l)) {
                let l = level(i, p0, k);
                ba = Some(ba.map_or(l, |x| x.min(l)));
                if inside(p0) == 1 {
                    bs = Some(bs.map_or(l, |x| x.min(l)));
                }
            }
        }
        if let Some(l) = bs {
            g.good_single += 1;
            g.sum_single += &rho[l];
        }
        if let Some(l) = ba {
            g.good_any += 1;
            g.sum_any += &rho[l];
        }
    }
    g
}
fn geom() {
    let rho: Vec<Q> = (0..=5).map(|l| response_lower(l, 1)).collect();
    let mut blocks: Vec<(String, BTreeSet<Link>, Vec<usize>)> = vec![];
    blocks.push(("single link".into(), [([0; 4], 0)].into_iter().collect(), vec![3, 4]));
    blocks.push(("corner".into(), corner([1, 1, 1]), vec![3, 4]));
    let two: BTreeSet<Link> = corner([1, 1, 1]).union(&corner([1, -1, -1])).cloned().collect();
    blocks.push(("two-corner".into(), two, vec![3, 4]));
    let cube = |n: i32, d: usize| {
        let mut b = BTreeSet::new();
        for c in 0..n.pow(d as u32) {
            let (mut s, mut q) = ([0; 4], c);
            for m in 0..d {
                s[m] = q % n;
                q /= n;
            }
            for m in 0..d {
                if s[m] + 1 < n {
                    b.insert((s, m));
                }
            }
        }
        b
    };
    for n in 2..=6 {
        blocks.push((format!("cube {}^3 in a slice", n), cube(n, 3), vec![3, 4]));
    }
    for n in 2..=5 {
        blocks.push((format!("cube {}^4", n), cube(n, 4), vec![4]));
    }
    for n in 2..=6i32 {
        // slice links in an n^3 box and the temporal links of the slab above it
        let mut b = cube(n, 3);
        for x in 0..n {
            for y in 0..n {
                for z in 0..n {
                    b.insert(([x, y, z, 0], 3));
                }
            }
        }
        blocks.push((format!("layer {}^3: slice links and frames", n), b, vec![4]));
    }
    println!("block | d | links | exterior faces | single | good (single faces) | sum/links | good (any face) | sum/links");
    for (name, b, ds) in &blocks {
        for &d in ds {
            let g = analyze(b, d, &rho);
            let n = r(g.size as i64, 1);
            let (a, c) = (&g.sum_single / &n, &g.sum_any / &n);
            println!(
                "{} | {} | {} | {} | {} | {} | {:.4}{} | {} | {:.4}{}",
                name, d, g.size, g.faces, g.single, g.good_single, a.to_f64().unwrap(),
                if a > Q::one() { " excluded" } else { "" }, g.good_any, c.to_f64().unwrap(),
                if c > Q::one() { " excluded" } else { "" }
            );
        }
    }
    println!("whole slice, frames fixed: 2 rho_1 > {:.4}", 2.0 * rho[1].to_f64().unwrap());
    println!("infinite layer (slice links and frames of one slab): 7 rho_5 / 4 > {:.4}", 1.75 * rho[5].to_f64().unwrap());
}

// ---------- quaternions and sampling ----------
type H = [f64; 4];
const ONE: H = [1.0, 0.0, 0.0, 0.0];
fn mul(a: H, b: H) -> H {
    [
        a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3],
        a[0] * b[1] + a[1] * b[0] + a[2] * b[3] - a[3] * b[2],
        a[0] * b[2] - a[1] * b[3] + a[2] * b[0] + a[3] * b[1],
        a[0] * b[3] + a[1] * b[2] - a[2] * b[1] + a[3] * b[0],
    ]
}
fn inv(a: H) -> H {
    [a[0], -a[1], -a[2], -a[3]]
}
fn add(a: H, b: H) -> H {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2], a[3] + b[3]]
}
fn dot(a: H, b: H) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3]
}
fn neg(a: H) -> H {
    [-a[0], -a[1], -a[2], -a[3]]
}
struct Rng(u64);
impl Rng {
    fn u(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9E3779B97F4A7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
        (((z ^ (z >> 31)) >> 11) as f64 + 0.5) / 9007199254740992.0
    }
    /// Law proportional to exp(<c,U>) on the unit quaternions.
    fn vmf(&mut self, c: H) -> H {
        let k = dot(c, c).sqrt();
        let tau = std::f64::consts::TAU;
        let u0 = loop {
            if k < 1.5 {
                let (a, b) = ((-2.0 * self.u().ln()).sqrt(), tau * self.u());
                let (e, f) = ((-2.0 * self.u().ln()).sqrt(), tau * self.u());
                let v = [a * b.cos(), a * b.sin(), e * f.cos(), e * f.sin()];
                let t = v[0] / dot(v, v).sqrt();
                if self.u() < (k * (t - 1.0)).exp() {
                    break t;
                }
            } else {
                let cs = (tau * self.u()).cos();
                let d2 = -(self.u().ln() + cs * cs * self.u().ln()) / k;
                let q = self.u();
                if q * q <= 1.0 - d2 / 2.0 {
                    break 1.0 - d2;
                }
            }
        };
        let s = (1.0 - u0 * u0).max(0.0).sqrt();
        let z = 2.0 * self.u() - 1.0;
        let p = tau * self.u();
        let w = (1.0 - z * z).sqrt();
        let v = [u0, s * w * p.cos(), s * w * p.sin(), s * z];
        if k < 1e-12 {
            return v;
        }
        mul(v, [c[0] / k, c[1] / k, c[2] / k, c[3] / k])
    }
}
/// S with tau(U_f) = <S, U_l>.
fn staple(f: &Face, l: &Link, get: &dyn Fn(&Link) -> H) -> H {
    let e = links_of(f);
    let v: Vec<H> = e.iter().map(|x| get(x)).collect();
    if e[0] == *l {
        mul(v[3], mul(v[2], inv(v[1])))
    } else if e[1] == *l {
        mul(inv(v[0]), mul(v[3], v[2]))
    } else if e[2] == *l {
        mul(inv(v[3]), mul(v[0], v[1]))
    } else {
        mul(v[0], mul(v[1], inv(v[2])))
    }
}

// ---------- test of the conjugation lemma ----------
fn pin() {
    let b = corner([1, 1, 1]);
    let q: H = [0.0, 0.0, 1.0, 0.0];
    for d in [4usize, 3] {
        let mut touch: BTreeSet<Face> = BTreeSet::new();
        for l in &b {
            touch.extend(faces_at(l, d));
        }
        let inside = |f: &Face| links_of(f).iter().filter(|l| b.contains(*l)).count();
        let mut ext: BTreeMap<Link, Vec<Face>> = BTreeMap::new();
        for f in &touch {
            for l in links_of(f) {
                if !b.contains(&l) {
                    ext.entry(l).or_default().push(*f);
                }
            }
        }
        let private = |f: &Face, not: &Link| links_of(f).iter().find(|l| *l != not && ext.get(*l).map_or(false, |v| v.len() == 1)).cloned();
        let mut worst = (9.0f64, 0.0f64);
        let mut count = 0;
        for (n, (k, fs)) in ext.iter().enumerate() {
            if n % 5 != 0 {
                continue;
            }
            let Some(p0) = fs.iter().find(|p| inside(p) == 1 && fs.iter().all(|f| f == *p || private(f, k).is_some())) else { continue };
            let i = *links_of(p0).iter().find(|l| b.contains(*l)).unwrap();
            let mut rng = Rng(1000 + n as u64);
            // even pinned links: random elements of the circle group of q; odd: rotated by i
            let mut val: BTreeMap<Link, H> = ext.keys().map(|l| {
                let a = 6.283185307179586 * rng.u();
                (*l, [a.cos(), 0.0, a.sin(), 0.0])
            }).collect();
            let mut odd = vec![*k];
            for f in fs.iter().filter(|f| *f != p0) {
                odd.push(private(f, k).unwrap());
            }
            for l in &odd {
                let e = val[l];
                val.insert(*l, mul(e, [0.0, 1.0, 0.0, 0.0]));
            }
            let mut est = [0.0; 2];
            let mut err = [0.0; 2];
            for sg in 0..2 {
                let mut pinned = val.clone();
                if sg == 1 {
                    let e = pinned[k];
                    pinned.insert(*k, neg(e));
                }
                let t_staple = {
                    let g = |l: &Link| *pinned.get(l).unwrap_or(&ONE);
                    staple(p0, &i, &g)
                };
                let mut y: BTreeMap<Link, H> = b.iter().map(|l| (*l, rng.vmf([0.0; 4]))).collect();
                let l3 = 4usize;
                let vol = l3 * l3 * l3;
                let id = |s: [i32; 4]| (s[0].rem_euclid(4) + 4 * s[1].rem_euclid(4) + 16 * s[2].rem_euclid(4)) as usize;
                // slice version: ancestor and pin equal, odd links rotated by i; exterior links not touching B are 1
                let mut x = vec![[ONE; 3]; vol];
                let mut yy = vec![[ONE; 3]; vol];
                for l in &odd {
                    x[id(l.0)][l.1.min(2)] = [0.0, 1.0, 0.0, 0.0];
                }
                if d == 3 {
                    for (l, v) in &pinned {
                        yy[id(l.0)][l.1] = *v;
                    }
                }
                let mut fr = vec![[ONE; 2]; vol];
                let (sweeps, bins) = (if d == 4 { 40000 } else { 12000 }, 40);
                let mut acc = vec![0.0; bins];
                for sw in 0..sweeps + sweeps / 10 {
                    if d == 3 {
                        for (l, v) in &y {
                            yy[id(l.0)][l.1] = *v;
                        }
                        for s in 0..vol {
                            let p = [(s % 4) as i32, ((s / 4) % 4) as i32, (s / 16) as i32, 0];
                            for c in 0..2 {
                                let mut f = [0.0; 4];
                                for m in 0..3 {
                                    let up = id(shift(p, m, 1));
                                    let dn = id(shift(p, m, -1));
                                    // tau(x^-1 g_v y g_w^-1)
                                    f = add(f, mul(x[s][m], mul(fr[up][c], inv(yy[s][m]))));
                                    f = add(f, mul(inv(x[dn][m]), mul(fr[dn][c], yy[dn][m])));
                                }
                                fr[s][c] = rng.vmf([f[0] * BETA, f[1] * BETA, f[2] * BETA, f[3] * BETA]);
                            }
                        }
                    }
                    for l in &b {
                        let mut f = [0.0; 4];
                        {
                            let g = |m: &Link| *y.get(m).or_else(|| pinned.get(m)).unwrap_or(&ONE);
                            for p in faces_at(l, d) {
                                f = add(f, staple(&p, l, &g));
                            }
                        }
                        if d == 3 {
                            let (s, w) = (id(l.0), id(shift(l.0, l.1, 1)));
                            for c in 0..2 {
                                f = add(f, mul(inv(fr[s][c]), mul(x[s][l.1], fr[w][c])));
                            }
                        }
                        let v = rng.vmf([f[0] * BETA, f[1] * BETA, f[2] * BETA, f[3] * BETA]);
                        y.insert(*l, v);
                    }
                    if sw >= sweeps / 10 {
                        acc[(sw - sweeps / 10) * bins / sweeps] += dot(t_staple, y[&i]).signum();
                    }
                }
                let m: Vec<f64> = acc.iter().map(|a| a * bins as f64 / sweeps as f64).collect();
                est[sg] = m.iter().sum::<f64>() / bins as f64;
                err[sg] = (m.iter().map(|a| (a - est[sg]).powi(2)).sum::<f64>() / (bins * (bins - 1)) as f64).sqrt();
            }
            // the staple itself flips with k, so both estimates must be at least rho_5
            for sg in 0..2 {
                let z = (est[sg] - rho_f(5.0, 1.0, BETA)) / err[sg];
                if est[sg] < worst.0 {
                    worst = (est[sg], err[sg]);
                }
                println!("d={} k={:?} faces at k {} sign {} E sgn t = {:.4}({:.4}) {}", d, k, fs.len(), sg, est[sg], err[sg], if z > -5.0 { "[pass]" } else { "[FAIL]" });
            }
            count += 1;
        }
        let _ = q;
        println!("d={}: {} links tested, smallest estimate {:.4}({:.4}), bound rho_5 = {:.4}", d, count, worst.0, worst.1, rho_f(5.0, 1.0, BETA));
    }
}

/// Mean of sgn(sum over `star` of the real parts) for the terminal slice with fixed exterior, ancestor `x`, pin `bb`, frames integrated.
fn slice_sign(b: &BTreeSet<Link>, star: &[Link], pinned: &BTreeMap<Link, H>, x: &[[H; 3]], bb: &[[H; 3]], rng: &mut Rng, sweeps: usize) -> (f64, f64) {
    let id = |s: [i32; 4]| (s[0].rem_euclid(4) + 4 * s[1].rem_euclid(4) + 16 * s[2].rem_euclid(4)) as usize;
    let mut y = vec![[ONE; 3]; 64];
    for (l, v) in pinned {
        y[id(l.0)][l.1] = *v;
    }
    let mut fr = vec![[ONE; 2]; 64];
    let anc = [x, bb];
    let bins = 40;
    let mut acc = vec![0.0; bins];
    let scale = |f: H| [f[0] * BETA, f[1] * BETA, f[2] * BETA, f[3] * BETA];
    for sw in 0..sweeps + sweeps / 10 {
        for s in 0..64usize {
            let p = [(s % 4) as i32, ((s / 4) % 4) as i32, (s / 16) as i32, 0];
            for c in 0..2 {
                let mut f = [0.0; 4];
                for m in 0..3 {
                    let (up, dn) = (id(shift(p, m, 1)), id(shift(p, m, -1)));
                    f = add(f, mul(anc[c][s][m], mul(fr[up][c], inv(y[s][m]))));
                    f = add(f, mul(inv(anc[c][dn][m]), mul(fr[dn][c], y[dn][m])));
                }
                fr[s][c] = rng.vmf(scale(f));
            }
        }
        for l in b {
            let mut f = [0.0; 4];
            {
                let g = |m: &Link| y[id(m.0)][m.1];
                for p in faces_at(l, 3) {
                    f = add(f, staple(&p, l, &g));
                }
            }
            let (s, w) = (id(l.0), id(shift(l.0, l.1, 1)));
            for c in 0..2 {
                f = add(f, mul(inv(fr[s][c]), mul(anc[c][s][l.1], fr[w][c])));
            }
            y[s][l.1] = rng.vmf(scale(f));
        }
        if sw >= sweeps / 10 {
            acc[(sw - sweeps / 10) * bins / sweeps] += star.iter().map(|l| y[id(l.0)][l.1][0]).sum::<f64>().signum();
        }
    }
    let m: Vec<f64> = acc.iter().map(|a| a * bins as f64 / sweeps as f64).collect();
    let e = m.iter().sum::<f64>() / bins as f64;
    (e, (m.iter().map(|a| (a - e).powi(2)).sum::<f64>() / (bins * (bins - 1)) as f64).sqrt())
}
fn row(second: bool) {
    let id = |s: [i32; 4]| (s[0].rem_euclid(4) + 4 * s[1].rem_euclid(4) + 16 * s[2].rem_euclid(4)) as usize;
    let one: BTreeSet<Link> = [([0; 4], 0)].into_iter().collect();
    let c1 = corner([1, 1, 1]);
    let c2: BTreeSet<Link> = c1.union(&corner([1, -1, -1])).cloned().collect();
    let at = |b: &BTreeSet<Link>, v: [i32; 4]| b.iter().filter(|l| l.0 == v || shift(l.0, l.1, 1) == v).cloned().collect::<Vec<_>>();
    let cases = [("single link", one.clone(), at(&one, [0; 4])), ("corner", c1.clone(), at(&c1, [1, 0, 0, 0])), ("two-corner", c2.clone(), at(&c2, [0; 4]))];
    let all = |b: &BTreeSet<Link>| b.iter().cloned().collect::<Vec<_>>();
    let extra = vec![
        ("corner, S at e1", c1.clone(), at(&c1, [1, 0, 0, 0])), ("corner, S at e2", c1.clone(), at(&c1, [0, 1, 0, 0])), ("corner, S all", c1.clone(), all(&c1)),
        ("two-corner, S at e1", c2.clone(), at(&c2, [1, 0, 0, 0])), ("two-corner, S at e2", c2.clone(), at(&c2, [0, 1, 0, 0])), ("two-corner, S all", c2.clone(), all(&c2)),
    ];
    for (name, b, star) in if second { &extra[..] } else { &cases[..] } {
        for lateral in if second { &["alt"][..] } else { &["+", "-", "+-"][..] } {
            let lateral = *lateral;
            let mut run = 0usize;
            // lateral single faces at the links of S, sign carried by a private link
            let mut touch: BTreeSet<Face> = BTreeSet::new();
            for l in b {
                touch.extend(faces_at(l, 3));
            }
            let mut ext: BTreeMap<Link, usize> = BTreeMap::new();
            for f in &touch {
                for l in links_of(f) {
                    if !b.contains(&l) {
                        *ext.entry(l).or_default() += 1;
                    }
                }
            }
            let mut pinned: BTreeMap<Link, H> = ext.keys().map(|l| (*l, ONE)).collect();
            for (j, l) in star.iter().enumerate() {
                let singles: Vec<Face> = faces_at(l, 3).into_iter().filter(|f| links_of(f).iter().filter(|e| b.contains(*e)).count() == 1).collect();
                for (n, f) in singles.iter().enumerate() {
                    run += 1;
                    let minus = (lateral == "alt" && run % 2 == 0) || lateral == "-" || (lateral == "+-" && (if singles.len() == 1 { j } else { n }) % 2 == 1);
                    if minus {
                        if let Some(k) = links_of(f).iter().find(|e| ext.get(*e) == Some(&1)) {
                            pinned.insert(*k, neg(ONE));
                        }
                    }
                }
            }
            for pin_i in if second { vec![true] } else { vec![false, true] } {
                let mut base = vec![[ONE; 3]; 64];
                for (l, v) in &pinned {
                    base[id(l.0)][l.1] = *v;
                }
                let (mut x2, mut bb) = (base.clone(), base.clone());
                for l in star {
                    x2[id(l.0)][l.1] = neg(ONE);
                    if pin_i {
                        bb[id(l.0)][l.1] = [0.0, 1.0, 0.0, 0.0];
                    }
                }
                let mut rng = Rng(4242);
                let p = slice_sign(b, star, &pinned, &base, &bb, &mut rng, 8000);
                let m = slice_sign(b, star, &pinned, &x2, &bb, &mut rng, 8000);
                let (v, e) = ((p.0 - m.0) / 2.0, (p.1 * p.1 + m.1 * m.1).sqrt() / 2.0);
                let tag = if v - 5.0 * e > 0.5f64.sqrt() { "above .70711" } else if v - 5.0 * e > 3f64.powf(-0.5) { "above .57735" } else { "" };
                println!("{} |S|={} lateral {} pin {}: E sgn t {:.4}({:.4}), {:.4}({:.4}); diameter >= {:.4}({:.4}) {}", name, star.len(), lateral, if pin_i { "i" } else { "1" }, p.0, p.1, m.0, m.1, v, e, tag);
            }
        }
    }
}

// ---------- numerical runs ----------
fn layer() {
    for l in [4usize, 6, 8, 12] {
        let v = l * l * l;
        let mut rng = Rng(77 + l as u64);
        let sh = |s: usize, m: usize, up: bool| {
            let st = [1, l, l * l][m];
            let c = (s / st) % l;
            if up { if c + 1 == l { s + st - l * st } else { s + st } } else if c == 0 { s + l * st - st } else { s - st }
        };
        for hot in [false, true] {
            let mut y = vec![[ONE; 3]; v];
            let mut f = vec![ONE; v];
            if hot {
                for s in 0..v {
                    f[s] = rng.vmf([0.0; 4]);
                    for m in 0..3 {
                        y[s][m] = rng.vmf([0.0; 4]);
                    }
                }
            }
            let sweeps = 6_000_000 / v.max(500);
            let bins = 20;
            let mut acc = vec![0.0; bins];
            for sw in 0..sweeps + sweeps / 5 {
                for s in 0..v {
                    let mut c = [0.0; 4];
                    for m in 0..3 {
                        let (u, d) = (sh(s, m, true), sh(s, m, false));
                        c = add(c, mul(f[u], inv(y[s][m])));
                        c = add(c, mul(f[d], y[d][m]));
                    }
                    f[s] = rng.vmf([c[0] * BETA, c[1] * BETA, c[2] * BETA, c[3] * BETA]);
                    for m in 0..3 {
                        let mut c = add(ONE, mul(inv(f[s]), f[sh(s, m, true)]));
                        for n in 0..3 {
                            if n != m {
                                let (a, b) = (sh(s, m, true), sh(s, n, true));
                                c = add(c, mul(y[s][n], mul(y[b][m], inv(y[a][n]))));
                                let d = sh(s, n, false);
                                let da = sh(d, m, true);
                                c = add(c, mul(inv(y[d][n]), mul(y[d][m], y[da][n])));
                            }
                        }
                        y[s][m] = rng.vmf([c[0] * BETA, c[1] * BETA, c[2] * BETA, c[3] * BETA]);
                    }
                }
                if sw >= sweeps / 5 {
                    let t = f.iter().fold([0.0; 4], |a, b| add(a, *b));
                    acc[(sw - sweeps / 5) * bins / sweeps] += dot(t, t) / (v * v) as f64;
                }
            }
            let m: Vec<f64> = acc.iter().map(|a| a * bins as f64 / sweeps as f64).collect();
            let e = m.iter().sum::<f64>() / bins as f64;
            let s = (m.iter().map(|a| (a - e).powi(2)).sum::<f64>() / (bins * (bins - 1)) as f64).sqrt();
            println!("L={} start {} sweeps {} m2 = {:.5}({:.5})  L^3 m2 = {:.2}", l, if hot { "random" } else { "flat" }, sweeps, e, s, e * v as f64);
        }
    }
}
/// Total variation of the laws with fields b1, b2 (already multiplied by beta).
fn tv(b1: H, b2: H) -> f64 {
    let d = add(b1, neg(b2));
    let k = dot(d, d).sqrt();
    if k < 1e-12 {
        return 0.0;
    }
    let m = [(b1[0] + b2[0]) / 2.0, (b1[1] + b2[1]) / 2.0, (b1[2] + b2[2]) / 2.0, (b1[3] + b2[3]) / 2.0];
    let mp = dot(m, d) / k;
    let mt = (dot(m, m) - mp * mp).max(0.0).sqrt();
    let n = 160;
    let (mut p, mut q) = (vec![0.0; n], vec![0.0; n]);
    for j in 0..n {
        let a = -std::f64::consts::FRAC_PI_2 + (j as f64 + 0.5) * std::f64::consts::PI / n as f64;
        let (t, w) = (a.sin(), a.cos());
        let g = w * w * if mt * w > 1e-9 { (mt * w).sinh() / (mt * w) } else { 1.0 };
        p[j] = g * ((mp + k / 2.0) * t).exp();
        q[j] = g * ((mp - k / 2.0) * t).exp();
    }
    let (a, b): (f64, f64) = (p.iter().sum(), q.iter().sum());
    0.5 * p.iter().zip(&q).map(|(x, y)| (x / a - y / b).abs()).sum::<f64>()
}
fn bulk() {
    let l = 8usize;
    let v = l.pow(4);
    let st = [1, l, l * l, l * l * l];
    let sh = |s: usize, m: usize, up: bool| {
        let c = (s / st[m]) % l;
        if up { if c + 1 == l { s + st[m] - l * st[m] } else { s + st[m] } } else if c == 0 { s + l * st[m] - st[m] } else { s - st[m] }
    };
    let mut u = vec![[ONE; 4]; v];
    let mut rng = Rng(5);
    // the six staples at (s, m), and the partner links of each
    let st6 = |u: &Vec<[H; 4]>, s: usize, m: usize| {
        let mut out = vec![];
        for n in 0..4 {
            if n != m {
                let (a, b) = (sh(s, m, true), sh(s, n, true));
                out.push((mul(u[s][n], mul(u[b][m], inv(u[a][n]))), [(s, n), (b, m), (a, n)]));
                let d = sh(s, n, false);
                let da = sh(d, m, true);
                out.push((mul(inv(u[d][n]), mul(u[d][m], u[da][n])), [(d, n), (d, m), (da, n)]));
            }
        }
        out
    };
    let scale = |c: H| [c[0] * BETA, c[1] * BETA, c[2] * BETA, c[3] * BETA];
    let sum = |x: &Vec<(H, [(usize, usize); 3])>| x.iter().fold([0.0; 4], |a, b| add(a, b.0));
    let (mut pl, mut a2, mut row, mut n1, mut n2) = (0.0, 0.0, 0.0, 0.0, 0.0);
    let mut rows = vec![];
    for sw in 0..700 {
        for s in 0..v {
            for m in 0..4 {
                let c = sum(&st6(&u, s, m));
                if sw >= 200 {
                    let k = BETA * dot(c, c).sqrt();
                    a2 += (bessel(2, k) / bessel(1, k)).powi(2);
                    pl += dot(c, u[s][m]) / 6.0;
                    n1 += 1.0;
                }
                u[s][m] = rng.vmf(scale(c));
            }
        }
        if sw >= 200 && sw % 10 == 0 {
            let mut here = 0.0;
            for _ in 0..40 {
                let (s, m) = ((rng.u() * v as f64) as usize, (rng.u() * 4.0) as usize);
                let base = st6(&u, s, m);
                let c0 = scale(sum(&base));
                for (_, ks) in &base {
                    for k in ks {
                        let old = u[k.0][k.1];
                        let nf = scale(sum(&st6(&u, k.0, k.1)));
                        u[k.0][k.1] = rng.vmf(nf);
                        row += tv(c0, scale(sum(&st6(&u, s, m))));
                        here += tv(c0, scale(sum(&st6(&u, s, m))));
                        u[k.0][k.1] = old;
                    }
                }
                n2 += 1.0;
            }
            rows.push(here / 40.0);
        }
    }
    let e = row / n2;
    let s = (rows.iter().map(|a| (a - e).powi(2)).sum::<f64>() / (rows.len() * (rows.len() - 1)) as f64).sqrt();
    println!("8^4 periodic, 500 sweeps: mean plaquette {:.4}, mean A(beta|c|)^2 {:.4}, averaged row sum over 18 partners {:.3}({:.3})", pl / n1, a2 / n1, e, s);
}

// ---------- double precision numbers ----------
fn bessel(nu: usize, x: f64) -> f64 {
    let mut t = 1.0;
    for j in 1..=nu {
        t *= x / 2.0 / j as f64;
    }
    let (mut s, mut k) = (0.0, 0.0);
    loop {
        s += t;
        k += 1.0;
        t *= x * x / 4.0 / (k * (k + nu as f64));
        if t < 1e-18 * s {
            return s;
        }
    }
}
fn rho_f(l: f64, a: f64, beta: f64) -> f64 {
    let n = 4000;
    let (mut x, mut y) = (0.0, 0.0);
    for j in 0..n {
        let g = (j as f64 + 0.5) * std::f64::consts::FRAC_PI_2 / n as f64;
        let (t, w) = (g.sin(), g.cos());
        let h = w * if l == 0.0 { w } else { (l * beta * w).sinh() };
        x += h * (a * beta * t).sinh();
        y += h * (a * beta * t).cosh();
    }
    x / y
}
fn root(f: &dyn Fn(f64) -> f64, mut a: f64, mut b: f64) -> f64 {
    for _ in 0..70 {
        let m = (a + b) / 2.0;
        if f(m) < 0.0 { a = m } else { b = m }
    }
    a
}
fn float() {
    println!("rho_0..rho_5: {:?}", (0..=5).map(|l| (rho_f(l as f64, 1.0, BETA) * 1e6).round() / 1e6).collect::<Vec<_>>());
    println!("A(beta) = {:.6}, beta/4 = {:.6}", bessel(2, BETA) / bessel(1, BETA), BETA / 4.0);
    println!("thresholds in beta: 18 rho_0 = 1 at {:.8} (published .1310308); 12 rho_0 = 1 at {:.6}; 12 rho_2 = 1 at {:.6}", root(&|x| 18.0 * rho_f(0.0, 1.0, x) - 1.0, 0.05, 0.5), root(&|x| 12.0 * rho_f(0.0, 1.0, x) - 1.0, 0.05, 0.9), root(&|x| 12.0 * rho_f(2.0, 1.0, x) - 1.0, 0.05, 0.9));
    println!("  rho_1 = 1/2 at {:.4}; rho_5 = 4/7 at {:.4}; rho_0 = 1/sqrt 2 at {:.4}", root(&|x| rho_f(1.0, 1.0, x) - 0.5, 0.05, 9.0), root(&|x| rho_f(5.0, 1.0, x) - 4.0 / 7.0, 0.05, 9.0), root(&|x| rho_f(0.0, 1.0, x) - 0.5f64.sqrt(), 0.05, 9.0));
    println!("  published zero-field threshold of 2.5 k (1 + A(k)) = 1: {:.6}; value at beta: {:.3}", root(&|k| 2.5 * k * (1.0 + bessel(2, k) / bessel(1, k)) - 1.0, 0.1, 1.0), 2.5 * BETA * (1.0 + bessel(2, BETA) / bessel(1, BETA)));
    let z = |b: f64| 2.0 * bessel(1, b) / b;
    let rr = (-1.9110179f64).exp() * 5.397493;
    println!("Minier (6) {:.8} (7) {:.8} (8) {:.6}", (2.25f64).exp() / z(2.25) - 1.0, (z(4.5) / z(2.25).powi(2) - 1.0).sqrt(), rr.powi(11));
    // one face, link fields k_i along 1, product of signs eps
    let face = |b: f64, k: [f64; 4], eps: f64| {
        let zf = |b: f64| {
            let mut s = 0.0;
            for n in 0..30usize {
                let mut p = ((n + 1) * (n + 1)) as f64 * bessel(n + 1, b) * 2.0 / b * eps.powi(n as i32);
                for x in k {
                    p *= bessel(n + 1, x) / bessel(1, x);
                }
                s += p;
            }
            s
        };
        (zf(b + 1e-5) / zf(b - 1e-5)).ln() / 2e-5
    };
    let b = BETA;
    println!("one face, mean of tau: no field {:.4}; fields 5 beta on each link, sign + {:.4}, - {:.4}; 3 beta: {:.4}, {:.4}", bessel(2, b) / bessel(1, b), face(b, [5.0 * b; 4], 1.0), face(b, [5.0 * b; 4], -1.0), face(b, [3.0 * b; 4], 1.0), face(b, [3.0 * b; 4], -1.0));
    println!("  one staple flipped on link 1 (its other four cancel, the other links at 5 beta): {:.4} to {:.4}", face(b, [b, 5.0 * b, 5.0 * b, 5.0 * b], 1.0), face(b, [b, 5.0 * b, 5.0 * b, 5.0 * b], -1.0));
    // Proposition 5
    let l4: f64 = [6.0, 15.0, 20.0, 15.0, 6.0, 1.0].iter().enumerate().map(|(n, c)| c / (2.0 * (n + 1) as f64)).sum::<f64>() / 64.0;
    let m2 = 1.0 - 4.0 / b * l4;
    println!("Prop 5: sum {:.9} (1517/7680 = {:.9}), m2 {:.7}, alpha {:.7}, largest k {:.3}", l4, 1517.0 / 7680.0, m2, 1.0 - 1.0 / (64.0 * m2), (1.0 - 3f64.powf(-0.5)) * 64.0 * m2);
    // Propositions 3 and 4
    for q in [0.5f64, 0.4829910, 0.49] {
        for s in [1.0, 2.0, 4.0] {
            let w = -q.ln() / (4.0 * s);
            let need = 2.0 * w.cosh() - 2.0;
            let n = (2..2000).find(|n| 4.0 * (1.0 - (std::f64::consts::PI / *n as f64).cos()) < need).unwrap();
            println!("q {:.4} stride {}: gap >= {:.5} per lattice unit, curl eigenvalue >= {:.6}, first failing side {}", q, s, -q.ln() / (2.0 * s), need, n);
        }
        let ab = q.sqrt() + 1.0 / q.sqrt() - 2.0;
        let n = (2..200).find(|n| 4.0 * (1.0 - (std::f64::consts::PI / *n as f64).cos()) < ab).unwrap();
        let w = (1.0 + 2.0 * (1.0 - (std::f64::consts::PI / 26.0).cos())).acosh();
        let period = (3..400).find(|&p| {
            (2..p).any(|t| {
                let c = |a: i32, t: i32| (w * a as f64).sinh() * (w * (p - t) as f64).sinh() / ((w * t as f64).sinh() * (w * (p - a) as f64).sinh());
                let (k1, k2) = (c(t - 1, t).powi(2), c(t - 2, t).powi(2));
                (1.0 + q) * k1 - k2 > q
            })
        });
        let mid = (4..400).step_by(2).find(|&p| {
            let t = p / 2;
            let c = |a: i32| (w * a as f64).sinh() * (w * (p - t) as f64).sinh() / ((w * t as f64).sinh() * (w * (p - a) as f64).sinh());
            (1.0 + q) * c(t - 1).powi(2) - c(t - 2).powi(2) > q
        });
        println!("  abelian first side {}; n = 26 Gaussian bridge: first failing period {:?}, with central terminal {:?}", n, period, mid);
    }
    // Proposition 1: rows of n bridged corners
    for t in [0.125, 5.0 / 24.0] {
        println!("bridged corners: (1.025749)^n - 1 > {:.4} first at n = {}", t, (1..99).find(|&n| 1.025749f64.powi(n) - 1.0 > t).unwrap());
    }
    // one-face graph: rows from x = 1 and x = -1, return profile from tau(z) = 0
    let nq = 4000;
    let (mut p, mut m) = (vec![], vec![]);
    for j in 0..nq {
        let g = (j as f64 + 0.5) * std::f64::consts::PI / nq as f64;
        let ch = |n: usize, h: f64| if h.sin().abs() < 1e-12 { 0.0 } else { ((n + 1) as f64 * h).sin() / h.sin() };
        let al: Vec<f64> = (0..20).map(|n| (bessel(n + 1, b) / bessel(1, b)).powi(4)).collect();
        let f: f64 = (0..20).map(|n| al[n] * ch(n, g) * ch(n, std::f64::consts::FRAC_PI_2)).sum();
        let d = |e: f64| (0..20).map(|n| al[n] * ch(n, g) * (n + 1) as f64 * f64::powi(e, n as i32)).sum::<f64>();
        let w = g.sin().powi(2) * (b * g.cos()).exp() * f;
        p.push(w * d(1.0));
        m.push(w * d(-1.0));
    }
    let (sp, sm): (f64, f64) = (p.iter().sum(), m.iter().sum());
    let v1 = 0.5 * p.iter().zip(&m).map(|(x, y)| (x / sp - y / sm).abs()).sum::<f64>();
    let af: f64 = p.iter().zip(&m).map(|(x, y)| (x / sp * y / sm).sqrt()).sum();
    println!("one face: row distance {:.4}, affinity {:.5}; bridged faces with 1 - affinity^n > 3^(-1/2): n = {}, > 2^(-1/2): n = {}", v1, af, (1..9999).find(|&n| 1.0 - af.powi(n) > 3f64.powf(-0.5)).unwrap(), (1..9999).find(|&n| 1.0 - af.powi(n) > 0.5f64.sqrt()).unwrap());
}

fn main() {
    match std::env::args().nth(1).as_deref() {
        Some("exact") => exact(),
        Some("geom") => geom(),
        Some("pin") => pin(),
        Some("layer") => layer(),
        Some("bulk") => bulk(),
        Some("float") => float(),
        Some("row") => row(false),
        Some("row2") => row(true),
        _ => eprintln!("subcommand: exact | geom | pin | layer | bulk | float | row"),
    }
}
