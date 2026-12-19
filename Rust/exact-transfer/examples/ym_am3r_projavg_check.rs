//! YM-AM3r: sampled checks of the source inputs of YM-AM3 (reviewed commit
//! faa5024b): Jacobian bounds and contraction of the projected average
//! (Hexagon v7, Definition 438, Theorem 441), uniqueness of the fiber, and
//! the exact arithmetic of Section 3 of YM-AM3. Registration:
//! docs/plans/yang-mills-mass-gap/ledger/evidence/YM-AM3r/registration.md.
//! SU(2) as unit quaternions; Pi_g(U) = Im U. Standard library only.

#[derive(Clone, Copy, Debug)]
struct Q([f64; 4]);

impl Q {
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
    fn neg(self) -> Q {
        Q([-self.0[0], -self.0[1], -self.0[2], -self.0[3]])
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
            return Q([1.0, 0.0, 0.0, 0.0]);
        }
        let s = n.sin() / n;
        Q([n.cos(), s * v[0], s * v[1], s * v[2]])
    }
    fn normalized(self) -> Q {
        let n = self.0.iter().map(|x| x * x).sum::<f64>().sqrt();
        Q([self.0[0] / n, self.0[1] / n, self.0[2] / n, self.0[3] / n])
    }
}

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> f64 {
        // xorshift64*
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        let v = self.0.wrapping_mul(2685821657736338717);
        ((v >> 11) as f64 + 0.5) / ((1u64 << 53) as f64)
    }
    fn normal(&mut self) -> f64 {
        let (u, v) = (self.next(), self.next());
        (-2.0 * u.ln()).sqrt() * (2.0 * std::f64::consts::PI * v).cos()
    }
    fn haar(&mut self) -> Q {
        Q([self.normal(), self.normal(), self.normal(), self.normal()]).normalized()
    }
    fn small(&mut self, eps: f64) -> Q {
        Q::exp_pure([eps * self.normal(), eps * self.normal(), eps * self.normal()])
    }
}

#[derive(Clone, Copy)]
struct Config {
    g: Q,
    u: [Q; 7],
    l: [Q; 7],
    w: [Q; 7],
}

fn a_of(c: &Config, g: Q) -> [f64; 3] {
    let gi = g.conj();
    let mut s = [0.0f64; 3];
    for a in 0..7 {
        let p1 = gi.mul(c.u[a]).mul(c.l[a]).im();
        let p2 = gi.mul(c.l[a]).mul(c.w[a]).im();
        for t in 0..3 {
            s[t] += (p1[t] + p2[t]) / 16.0;
        }
    }
    s
}

fn vhat(c: &Config, g: Q) -> Q {
    g.mul(Q::exp_pure(a_of(c, g)))
}

fn jacobian(c: &Config) -> f64 {
    let h = 1e-5;
    let v0 = vhat(c, c.g).conj();
    let mut m = [[0.0f64; 3]; 3];
    for i in 0..3 {
        let mut e = [0.0f64; 3];
        e[i] = h;
        let mut em = [0.0f64; 3];
        em[i] = -h;
        let vp = v0.mul(vhat(c, c.g.mul(Q::exp_pure(e)))).im();
        let vm = v0.mul(vhat(c, c.g.mul(Q::exp_pure(em)))).im();
        for t in 0..3 {
            m[t][i] = (vp[t] - vm[t]) / (2.0 * h);
        }
    }
    let det = m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
    det.abs()
}

fn random_config(r: &mut Rng) -> Config {
    let mut c = Config { g: r.haar(), u: [Q([1.0, 0.0, 0.0, 0.0]); 7], l: [Q([1.0, 0.0, 0.0, 0.0]); 7], w: [Q([1.0, 0.0, 0.0, 0.0]); 7] };
    for a in 0..7 {
        c.u[a] = r.haar();
        c.l[a] = r.haar();
        c.w[a] = r.haar();
    }
    c
}

fn perturb(c: &Config, r: &mut Rng, eps: f64) -> Config {
    let mut d = *c;
    let k = (r.next() * 22.0) as usize;
    let s = r.small(eps);
    match k {
        0 => d.g = d.g.mul(s),
        1..=7 => d.u[k - 1] = d.u[k - 1].mul(s),
        8..=14 => d.l[k - 8] = d.l[k - 8].mul(s),
        _ => d.w[(k - 15).min(6)] = d.w[(k - 15).min(6)].mul(s),
    }
    d
}

fn main() {
    let mut fails = 0u32;
    let mut checks = 0u32;
    let mut check = |ok: bool, what: &str| {
        checks += 1;
        if !ok {
            fails += 1;
            println!("  FAIL {}", what);
        }
    };
    let lo = 1.0 / 512.0;
    let hi = 3375.0 / 512.0;
    let mut r = Rng(0x9E3779B97F4A7C15);

    println!("A. Jacobian of g -> Vhat(g) (Theorem 441 (ii)): bounds 1/512 = {:.9}, 3375/512 = {:.9}", lo, hi);
    let mut jmin = f64::INFINITY;
    let mut jmax = 0.0f64;
    for _ in 0..1_000_000 {
        let c = random_config(&mut r);
        let j = jacobian(&c);
        jmin = jmin.min(j);
        jmax = jmax.max(j);
    }
    println!("  1e6 Haar-random configurations: min J = {:.9}, max J = {:.9}", jmin, jmax);
    check(jmin >= lo * (1.0 - 1e-6) && jmax <= hi * (1.0 + 1e-6), "random Jacobians within bounds");
    // extremal configurations
    let mut c = random_config(&mut r);
    for a in 0..7 {
        c.u[a] = c.g.mul(c.l[a].conj());
        c.w[a] = c.l[a].conj().mul(c.g);
    }
    let j_id = jacobian(&c);
    let mut c2 = c;
    for a in 0..7 {
        c2.u[a] = c.g.mul(c.l[a].conj()).neg();
        c2.w[a] = c.l[a].conj().mul(c.g).neg();
    }
    let j_neg = jacobian(&c2);
    println!("  all relative paths I: J = {:.12} (1/512 = {:.12}); all -I: J = {:.12} (3375/512 = {:.12})", j_id, lo, j_neg, hi);
    check((j_id - lo).abs() < 1e-8 && (j_neg - hi).abs() < 1e-7, "extremal configurations");
    // hill climb both ways
    let mut climb_min = f64::INFINITY;
    let mut climb_max = 0.0f64;
    for restart in 0..2000 {
        let up = restart % 2 == 0;
        let mut c = random_config(&mut r);
        let mut j = jacobian(&c);
        for step in 0..400 {
            let eps = if step < 200 { 0.5 } else { 0.1 };
            let d = perturb(&c, &mut r, eps);
            let jd = jacobian(&d);
            if (up && jd > j) || (!up && jd < j) {
                c = d;
                j = jd;
            }
        }
        if up {
            climb_max = climb_max.max(j);
        } else {
            climb_min = climb_min.min(j);
        }
    }
    println!("  hill climb (1000 up, 1000 down, 400 steps): min J = {:.9}, max J = {:.9}", climb_min, climb_max);
    check(climb_min >= lo * (1.0 - 1e-6) && climb_max <= hi * (1.0 + 1e-6), "climbed Jacobians within bounds");

    println!("B. contraction |A(g) - A(g')| <= (7/8) delta(g, g') (Theorem 441 (i))");
    let mut worst = 0.0f64;
    let mut worst_local = 0.0f64;
    for _ in 0..1_000_000 {
        let c = random_config(&mut r);
        let g2 = r.haar();
        let a1 = a_of(&c, c.g);
        let a2 = a_of(&c, g2);
        let num = ((a1[0] - a2[0]).powi(2) + (a1[1] - a2[1]).powi(2) + (a1[2] - a2[2]).powi(2)).sqrt();
        worst = worst.max(num / c.g.dist(g2));
        let g3 = c.g.mul(r.small(1e-3));
        let a3 = a_of(&c, g3);
        let num3 = ((a1[0] - a3[0]).powi(2) + (a1[1] - a3[1]).powi(2) + (a1[2] - a3[2]).powi(2)).sqrt();
        worst_local = worst_local.max(num3 / c.g.dist(g3));
    }
    // at the configuration with all relative paths I the derivative bound 7/8 is attained
    let a1 = a_of(&c, c.g);
    let g3 = c.g.mul(Q::exp_pure([1e-4, 0.0, 0.0]));
    let a3 = a_of(&c, g3);
    let ratio_id = ((a1[0] - a3[0]).powi(2) + (a1[1] - a3[1]).powi(2) + (a1[2] - a3[2]).powi(2)).sqrt() / c.g.dist(g3);
    println!("  1e6 random pairs: max ratio {:.9}; nearby pairs: max ratio {:.9}; at all-I paths: {:.9} (7/8 = 0.875)", worst, worst_local, ratio_id);
    check(worst <= 0.875 + 1e-9 && worst_local <= 0.875 + 1e-6, "contraction 7/8");

    println!("C. uniqueness of the fiber: fixed point of g -> c exp(-A(g))");
    let mut spread = 0.0f64;
    let mut resid = 0.0f64;
    for _ in 0..1000 {
        let mut cf = random_config(&mut r);
        let target = r.haar();
        let mut first: Option<Q> = None;
        for _ in 0..20 {
            let mut g = r.haar();
            for _ in 0..400 {
                let a = a_of(&cf, g);
                g = target.mul(Q::exp_pure([-a[0], -a[1], -a[2]])).normalized();
            }
            cf.g = g;
            resid = resid.max(vhat(&cf, g).dist(target));
            match first {
                None => first = Some(g),
                Some(f) => spread = spread.max(f.dist(g)),
            }
        }
    }
    println!("  1000 targets x 20 starts: max spread of limits {:.2e}, max |Vhat(g*) - c| {:.2e}", spread, resid);
    check(spread < 1e-12 && resid < 1e-12, "unique fiber point");

    println!("D. exact arithmetic of Section 3");
    // theta = a/b with a = 512/3375, b = 512
    let (an, ad) = (512u128, 3375u128);
    let b = 512u128;
    // theta = an/(ad*b) = 1/3375
    check(an * 3375 == ad * b, "theta = 1/3375");
    let cc = 3374u128; // (1 - theta)/theta
    check((3375 - 1) == cc, "C = 3374");
    let ell = 4 * cc + 4;
    check(ell == 13500, "ell = 13500");
    // 2C/ell + 8 (ell+8)^4 * (e^{beta M} - 1) with e^t - 1 <= 2t, t = 1/(64 (ell+8)^4): second term <= 16/64 = 1/4
    // so need 2C/ell < 1/2, i.e. 4C < ell
    check(4 * cc < ell, "2C/ell + 1/4 < 3/4");
    println!("  2C/ell = {}/{} = {:.6}; total bound {:.6} < 0.75", 2 * cc, ell, (2 * cc) as f64 / ell as f64, (2 * cc) as f64 / ell as f64 + 0.25);
    let mut ok = true;
    for u in 1u128..=1_000_000 {
        if (u + 8).pow(4) - u.pow(4) > 6560 * u.pow(3) {
            ok = false;
        }
    }
    check(ok, "(u+8)^4 - u^4 <= 6560 u^3");
    // beta_* M: beta_* = 1/(12288 (ell+8)^8), M = 192 (ell+8)^4 -> 192/12288 = 1/64
    check(12288 == 64 * 192, "beta_* M = 1/(64 (ell+8)^4)");
    println!("checks {} failures {}", checks, fails);
}
