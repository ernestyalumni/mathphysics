use std::{env, ops::{Add, Sub, Mul, Div}, sync::{atomic::{AtomicU64, AtomicBool, Ordering}, Arc, Mutex}, thread, time::Instant};

#[derive(Clone, Copy, Debug)]
struct Iv(f64, f64); // Outward-rounded interval [lo, hi]
fn nd(x: f64) -> f64 { f64::from_bits(if x == 0.0 { (-0.0f64).to_bits() + 1 } else if x > 0.0 { x.to_bits() - 1 } else { x.to_bits() + 1 }) }
fn nu(x: f64) -> f64 { f64::from_bits(if x == 0.0 { 1 } else if x > 0.0 { x.to_bits() + 1 } else { x.to_bits() - 1 }) }
impl Iv {
    fn pt(x: f64) -> Self { Iv(x, x) }
    fn wid(self) -> f64 { self.1 - self.0 }
    fn mid(self) -> f64 { 0.5 * (self.0 + self.1) }
    fn sq(self) -> Self {
        let (a, b) = (self.0 * self.0, self.1 * self.1);
        Iv(if self.0 <= 0.0 && self.1 >= 0.0 { 0.0 } else { nd(a.min(b)) }, nu(a.max(b)))
    }
    fn sqrt(self) -> Self { Iv(nd(self.0.max(0.0).sqrt()), nu(self.1.max(0.0).sqrt())) }
    fn powi(self, n: i32) -> Self {
        if n == 0 { return Iv(1.0, 1.0); }
        let mut r = self; for _ in 1..n { r = r * self; } r
    }
}
impl Add for Iv { type Output = Iv; fn add(self, o: Iv) -> Iv { Iv(nd(self.0 + o.0), nu(self.1 + o.1)) } }
impl Sub for Iv { type Output = Iv; fn sub(self, o: Iv) -> Iv { Iv(nd(self.0 - o.1), nu(self.1 - o.0)) } }
impl Mul for Iv { type Output = Iv; fn mul(self, o: Iv) -> Iv {
    let (p1, p2, p3, p4) = (self.0 * o.0, self.0 * o.1, self.1 * o.0, self.1 * o.1);
    Iv(nd(p1.min(p2).min(p3).min(p4)), nu(p1.max(p2).max(p3).max(p4)))
}}
impl Div for Iv { type Output = Iv; fn div(self, o: Iv) -> Iv {
    if o.0 <= 0.0 && o.1 >= 0.0 { return Iv(f64::NEG_INFINITY, f64::INFINITY); }
    self * Iv(nd(1.0 / o.1), nu(1.0 / o.0))
}}

// Remainder for A_n(w) with w <= 3.8^2 = 14.44: at j=14, ratio <= 14.44/(4*15*16) < 0.016, tail < 1e-18.
fn eval_a(n: usize, w: Iv) -> Iv {
    let mut sum = Iv::pt(1.0);
    let mut term = Iv::pt(1.0);
    for j in 1..=14 {
        term = term * w / Iv::pt((4 * j * (n + 1 + j)) as f64);
        sum = sum + term;
    }
    sum + Iv(0.0, 1e-17)
}
fn f_pt(x: f64) -> Iv {
    if x <= 0.0 { return Iv::pt(0.25); }
    let w = Iv::pt(x).sq();
    eval_a(1, w) / (Iv::pt(4.0) * eval_a(0, w))
}
fn f_iv(x: Iv) -> Iv { Iv(f_pt(x.1).0, f_pt(x.0).1) } // F is decreasing
fn r_pt(n: usize, x: f64) -> Iv {
    if n == 0 { return Iv::pt(1.0); }
    if x <= 0.0 { return Iv::pt(0.0); }
    let xv = Iv::pt(x);
    let mut fac = 1.0; for i in 1..=n+1 { fac *= i as f64; }
    (xv * Iv::pt(0.5)).powi(n as i32) * eval_a(n, xv.sq()) / (Iv::pt(fac) * eval_a(0, xv.sq()))
}
fn r_iv(n: usize, x: Iv) -> Iv { Iv(r_pt(n, x.0).0, r_pt(n, x.1).1) } // R_n is increasing
fn phi_iv(x: Iv) -> Iv { // phi is increasing
    let f = |v: f64| { let iv = Iv::pt(v); (Iv::pt(2.0) * iv) / (Iv::pt(1.0) + (Iv::pt(1.0) - Iv::pt(4.0) * iv).sqrt()) };
    Iv(f(x.0).0, f(x.1).1)
}

#[derive(Clone, Copy)]
struct Coeff { n: usize, j: usize, l: usize, c: Iv }
fn build_coeffs() -> Vec<Coeff> {
    let mut v = Vec::new();
    let fac = |m: usize| -> f64 { (1..=m).map(|x| x as f64).product() };
    for n in 0..=16 {
        for j in 0..=8 {
            if n + 2 * j > 16 { continue; }
            for l in 0..=n / 2 {
                let num = (if l % 2 == 1 { -1.0 } else { 1.0 }) * ((n + 1) as f64) * fac(n - l);
                let den = 4.0f64.powi((j + l) as i32) * fac(l) * fac(n - 2 * l) * fac(j) * fac(n + 1 + j);
                v.push(Coeff { n, j, l, c: Iv::pt(num) / Iv(den * (1.0 - 1e-14), den * (1.0 + 1e-14)) });
            }
        }
    }
    v
}

// Evaluate K and derivatives up to order 3 for Mean Value Form on (s, w) to eliminate s,w dependency.
fn eval_k_mvf(a1: Iv, a2: Iv, rho: Iv, c: Iv, cfs: &[Coeff]) -> [Iv; 6] {
    let mut r_prod = [Iv::pt(1.0); 17];
    for n in 1..=16 { r_prod[n] = r_iv(n, a1) * r_iv(n, a2); }
    let s_iv = rho * c; let w_iv = rho.sq();
    let s0 = Iv::pt(s_iv.mid()); let w0 = Iv::pt(w_iv.mid());
    let ds = s_iv - s0; let dw = w_iv - w0;

    let calc = |s: Iv, w: Iv, max_d: usize| -> [Iv; 10] {
        let mut sp = [Iv::pt(1.0); 17]; let mut wp = [Iv::pt(1.0); 17];
        for i in 1..=16 { sp[i] = sp[i - 1] * s; wp[i] = wp[i - 1] * w; }
        let mut res = [Iv::pt(0.0); 10]; // K, Ks, Kw, Kss, Ksw, Kww, Ksss, Kssw, Ksww, Kwww
        for cf in cfs {
            let p = cf.n - 2 * cf.l; let q = cf.j + cf.l;
            let base = r_prod[cf.n] * cf.c;
            if max_d == 2 {
                res[0] = res[0] + base * sp[p] * wp[q];
                if p >= 1 { res[1] = res[1] + base * Iv::pt(p as f64) * sp[p - 1] * wp[q]; }
                if q >= 1 { res[2] = res[2] + base * Iv::pt(q as f64) * sp[p] * wp[q - 1]; }
                if p >= 2 { res[3] = res[3] + base * Iv::pt((p * (p - 1)) as f64) * sp[p - 2] * wp[q]; }
                if p >= 1 && q >= 1 { res[4] = res[4] + base * Iv::pt((p * q) as f64) * sp[p - 1] * wp[q - 1]; }
                if q >= 2 { res[5] = res[5] + base * Iv::pt((q * (q - 1)) as f64) * sp[p] * wp[q - 2]; }
            } else {
                if p >= 3 { res[6] = res[6] + base * Iv::pt((p * (p - 1) * (p - 2)) as f64) * sp[p - 3] * wp[q]; }
                if p >= 2 && q >= 1 { res[7] = res[7] + base * Iv::pt((p * (p - 1) * q) as f64) * sp[p - 2] * wp[q - 1]; }
                if p >= 1 && q >= 2 { res[8] = res[8] + base * Iv::pt((p * q * (q - 1)) as f64) * sp[p - 1] * wp[q - 2]; }
                if q >= 3 { res[9] = res[9] + base * Iv::pt((q * (q - 1) * (q - 2)) as f64) * sp[p] * wp[q - 3]; }
            }
        }
        res
    };
    let c0 = calc(s0, w0, 2); let cb = calc(s_iv, w_iv, 3);
    let k3s = c0[3] + cb[6] * ds + cb[7] * dw;
    let k3m = c0[4] + cb[7] * ds + cb[8] * dw;
    let k3w = c0[5] + cb[8] * ds + cb[9] * dw;
    let k1s = c0[1] + c0[3] * ds + c0[4] * dw + Iv::pt(0.5) * (cb[6] * ds.sq() + Iv::pt(2.0) * cb[7] * ds * dw + cb[8] * dw.sq());
    let k1w = c0[2] + c0[4] * ds + c0[5] * dw + Iv::pt(0.5) * (cb[7] * ds.sq() + Iv::pt(2.0) * cb[8] * ds * dw + cb[9] * dw.sq());
    let k0  = c0[0] + k1s * ds + k1w * dw; // Encloses Taylor expansion safely via interval bounds
    let rem = Iv(-2e-7, 2e-7);
    [
        (c0[0] + c0[1]*ds + c0[2]*dw + Iv::pt(0.5)*(k3s*ds.sq() + Iv::pt(2.0)*k3m*ds*dw + k3w*dw.sq())) + rem,
        k1s + rem, k1w + rem, k3s + rem, k3m + rem, k3w + rem
    ]
}

// In span(e1, e2), matrix is 2L_w I + M where M = [A c^2 + 4B rho c + 4C rho^2, (A c + 2B rho)sqrt(1-c^2); sym, A(1-c^2)].
// Eigenvalues outside span(e1, e2) are 2L_w. Thus max eig = 2L_w + max(0, (Tr(M) + sqrt(Tr(M)^2 - 4 Det(M)))/2).
fn check_s1(b: [Iv; 4], v0: Iv, cfs: &[Coeff]) -> bool {
    let [k, ks, kw, kss, ksw, kww] = eval_k_mvf(b[0], b[1], b[2], b[3], cfs);
    if k.0 <= 0.0 { return false; }
    let inv_k = Iv::pt(1.0) / k; let inv_k2 = inv_k.sq();
    let lw = kw * inv_k;
    let a = kss * inv_k - ks.sq() * inv_k2;
    let m_b = ksw * inv_k - ks * kw * inv_k2;
    let c_val = kww * inv_k - kw.sq() * inv_k2;
    let (rho, c) = (b[2], b[3]);
    let tr = a + Iv::pt(4.0) * m_b * rho * c + Iv::pt(4.0) * c_val * rho.sq();
    let det4 = Iv::pt(16.0) * rho.sq() * (Iv::pt(1.0) - c.sq()) * (a * c_val - m_b.sq());
    let disc = (tr.sq() - det4).sqrt();
    let lam = Iv::pt(2.0) * lw + Iv(0.0, (Iv::pt(0.5) * (tr + disc)).1.max(0.0));
    let _ = k0_dummy(); lam.1 <= v0.0
}
fn k0_dummy() -> f64 { 0.0 }

// Using permitted upper bounds for f, U, z, r, c makes J_ii lower-bounded and off-diagonals outer-bounded.
fn check_s2(b: [Iv; 3], t: Iv, v0: Iv, k: Iv) -> bool {
    let mut f = [Iv::pt(0.0); 3]; let mut u = [Iv::pt(0.0); 3]; let mut z = [Iv::pt(0.0); 3];
    let t2 = t.sq();
    for i in 0..3 {
        f[i] = Iv::pt(f_iv(b[i] - t).1);
        let ph = phi_iv(t2 * f[i] * v0);
        if (t2 * f[i] * v0).1 >= 0.25 || ph.1 >= 1.0 { return false; }
        u[i] = Iv::pt(ph.1);
        z[i] = Iv::pt((t * (f[i] / (Iv::pt(1.0) - u[i])).sqrt()).1);
    }
    let mut r_val = 0.0f64;
    for i in 0..3 { for j in i+1..3 { r_val = r_val.max(phi_iv(t2 * f[i] * f[j]).sqrt().1); } }
    let r = Iv::pt(r_val);
    let h = Iv::pt(2.0) - k - Iv::pt(2.0) * r;
    if h.0 <= 0.0 || r.1 >= 1.0 { return false; }

    let mut e = [Iv::pt(0.0); 3]; let mut ral = [Iv::pt(0.0); 3];
    for l in 0..3 {
        let fl = f_iv(b[l]);
        let d1 = f_iv(b[l] - t) - fl; let d2 = fl - f_iv(b[l] + t);
        e[l] = Iv::pt((b[l] * Iv(d1.0.max(d2.0), d1.1.max(d2.1))).1);
        if (Iv::pt(1.0) - Iv::pt(2.0) * t * e[l]).0 <= 0.0 { return false; }
        ral[l] = Iv(nd(b[l].0 * f_pt(b[l].0).0).max(0.0), nu(b[l].1 * f_pt(b[l].1).1)); // R(x) is increasing
    }
    let g = |i: usize, j: usize, l: usize| -> f64 {
        let num = f_iv(b[j] - ral[l] * t);
        let den = Iv::pt(1.0) - Iv::pt(2.0) * t * e[l];
        (z[i] * Iv::pt(b[l].1) * f[l] * (num / den).sqrt()).1
    };
    let c01 = Iv::pt(g(0, 1, 2).min(g(1, 0, 2)));
    let c02 = Iv::pt(g(0, 2, 1).min(g(2, 0, 1)));
    let c12 = Iv::pt(g(1, 2, 0).min(g(2, 1, 0)));
    let c_mat = [[Iv::pt(0.0), c01, c02], [c01, Iv::pt(0.0), c12], [c02, c12, Iv::pt(0.0)]];

    let t_avg = (u[0].0 + u[1].0 + u[2].0) / 3.0;
    let q_avg = (2.0 / 3.0) * (c01.0 + c02.0 + c12.0);
    let d = Iv::pt((t_avg + q_avg) / (1.0 + q_avg));

    let c1 = h + Iv::pt(1.0) + Iv::pt(2.0) * r - Iv::pt(2.0) * d;
    let c2 = k * h - Iv::pt(2.0) * d + d.sq();
    if c1.0 <= 0.0 || c2.0 <= 0.0 { return false; }

    let mut j_ii = [Iv::pt(0.0); 3];
    for i in 0..3 {
        let sum_c2 = c_mat[i][(i + 1) % 3].sq() + c_mat[i][(i + 2) % 3].sq();
        j_ii[i] = h * (Iv::pt(1.0) - k) - d.sq() - c1 * u[i] - (Iv::pt(1.0) - r) * sum_c2;
        if j_ii[i].0 <= 0.0 { return false; }
    }
    let j01 = c2 * c01; let j02 = c2 * c02; let j12 = c2 * c12;
    let m2 = j_ii[0] * j_ii[1] - j01.sq();
    if m2.0 <= 0.0 { return false; }
    let det = j_ii[0] * (j_ii[1] * j_ii[2] - j12.sq()) - j01.sq() * j_ii[2] - Iv::pt(2.0) * (j01 * j12 * j02) - j02.sq() * j_ii[1];
    det.0 > 0.0
}

fn run_bisect<const N: usize, F: Fn([Iv; N], u32) -> i32 + Sync>(init: Vec<([Iv; N], u32)>, max_d: u32, f: F) -> (u64, u32, bool) {
    let q = Arc::new(Mutex::new(init));
    let boxes = AtomicU64::new(0); let max_depth = AtomicU64::new(0); let ok = AtomicBool::new(true);
    thread::scope(|s| {
        for _ in 0..4 {
            let q = q.clone(); let (boxes, max_depth, ok, f) = (&boxes, &max_depth, &ok, &f);
            s.spawn(move || {
                let mut loc = Vec::with_capacity(64);
                loop {
                    if !ok.load(Ordering::Relaxed) { break; }
                    let item = loc.pop().or_else(|| q.lock().unwrap().pop());
                    let Some((b, d)) = item else { break; };
                    boxes.fetch_add(1, Ordering::Relaxed);
                    max_depth.fetch_max(d as u64, Ordering::Relaxed);
                    let res = f(b, d);
                    if res == 1 { continue; }
                    if res == -1 || d >= max_d {
                        if ok.swap(false, Ordering::Relaxed) { eprintln!("Failed at depth {d}: {b:?}"); }
                        break;
                    }
                    let mut bi = 0; let mut bw = -1.0;
                    for i in 0..N {
                        let w = b[i].wid() * if N == 4 && i == 2 { 5.0 } else if N == 4 && i == 3 { 1.5 } else { 1.0 };
                        if w > bw { bw = w; bi = i; }
                    }
                    let m = b[bi].mid();
                    let (mut b1, mut b2) = (b, b);
                    b1[bi] = Iv(b[bi].0, m); b2[bi] = Iv(m, b[bi].1);
                    loc.push((b1, d + 1)); loc.push((b2, d + 1));
                    if loc.len() > 32 {
                        let mut g = q.lock().unwrap();
                        if g.len() < 64 { while loc.len() > 16 { g.push(loc.pop().unwrap()); } }
                    }
                }
            });
        }
    });
    (boxes.load(Ordering::Relaxed), max_depth.load(Ordering::Relaxed) as u32, ok.load(Ordering::Relaxed))
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let parse = |s: &str| { let v: f64 = s.parse().unwrap(); Iv(nd(v), nu(v)) };
    let (t, v0, gap) = (parse(&args[1]), parse(&args[2]), parse(&args[3]));
    let k = Iv::pt(1.0) - (Iv::pt(1.0) - gap) / Iv::pt(6.0);
    let cfs = build_coeffs();

    if args.get(4).map(|s| s.as_str()) == Some("float") {
        let mut rng = 123456789u64;
        let mut rand = || { rng ^= rng << 13; rng ^= rng >> 7; rng ^= rng << 17; (rng as f64) / (u64::MAX as f64) };
        let (t_f, v0_f, k_f) = (t.mid(), v0.mid(), k.mid());
        let (mut max_l1, mut min_l2) = (f64::NEG_INFINITY, f64::INFINITY);
        for _ in 0..200_000 {
            let (mut a1, mut a2) = (rand() * 5.0 * t_f, rand() * 5.0 * t_f);
            if a1 > a2 { std::mem::swap(&mut a1, &mut a2); }
            let (rho, c) = (rand() * t_f, rand() * 2.0 - 1.0);
            let [kv, ks, kw, kss, ksw, kww] = eval_k_mvf(Iv::pt(a1), Iv::pt(a2), Iv::pt(rho), Iv::pt(c), &cfs).map(|x| x.mid());
            let (lw, a, b, cv) = (kw/kv, kss/kv - (ks/kv).powi(2), ksw/kv - ks*kw/kv.powi(2), kww/kv - (kw/kv).powi(2));
            let tr = a + 4.0*b*rho*c + 4.0*cv*rho*rho;
            let det4 = 16.0*rho*rho*(1.0 - c*c)*(a*cv - b*b);
            max_l1 = max_l1.max(2.0*lw + 0.5*(tr + (tr*tr - det4).max(0.0).sqrt()).max(0.0));

            let mut al = [rand() * 5.0 * t_f, rand() * 5.0 * t_f, rand() * 5.0 * t_f];
            al.sort_by(|a, b| a.partial_cmp(b).unwrap());
            let f = al.map(|x| f_pt(x - t_f).mid());
            let u = f.map(|fi| phi_iv(Iv::pt(t_f*t_f*fi*v0_f)).mid());
            let z = [0, 1, 2].map(|i| t_f * (f[i] / (1.0 - u[i])).sqrt());
            let r = (phi_iv(Iv::pt(t_f*t_f*f[0]*f[1])).mid().sqrt()).max(phi_iv(Iv::pt(t_f*t_f*f[0]*f[2])).mid().sqrt()).max(phi_iv(Iv::pt(t_f*t_f*f[1]*f[2])).mid().sqrt());
            let h = 2.0 - k_f - 2.0 * r;
            let e = al.map(|x| x * (f_pt(x - t_f).mid() - f_pt(x).mid()).max(f_pt(x).mid() - f_pt(x + t_f).mid()));
            let g = |i: usize, j: usize, l: usize| z[i] * al[l] * f[l] * (f_pt(al[j] - al[l]*f_pt(al[l]).mid()*t_f).mid() / (1.0 - 2.0*t_f*e[l])).sqrt();
            let (c01, c02, c12) = (g(0,1,2).min(g(1,0,2)), g(0,2,1).min(g(2,0,1)), g(1,2,0).min(g(2,1,0)));
            let q = 2.0/3.0*(c01+c02+c12); let d = ((u[0]+u[1]+u[2])/3.0 + q)/(1.0 + q);
            let (c1, c2) = (h + 1.0 + 2.0*r - 2.0*d, k_f*h - 2.0*d + d*d);
            let j00 = h*(1.0-k_f) - d*d - c1*u[0] - (1.0-r)*(c01*c01 + c02*c02);
            let j11 = h*(1.0-k_f) - d*d - c1*u[1] - (1.0-r)*(c01*c01 + c12*c12);
            let j22 = h*(1.0-k_f) - d*d - c1*u[2] - (1.0-r)*(c02*c02 + c12*c12);
            let (j01, j02, j12) = (-c2*c01, -c2*c02, -c2*c12);
            let p1 = j01*j01 + j02*j02 + j12*j12;
            let qv = (j00 + j11 + j22) / 3.0;
            let p2 = (j00 - qv).powi(2) + (j11 - qv).powi(2) + (j22 - qv).powi(2) + 2.0 * p1;
            let p = (p2 / 6.0).sqrt();
            let det_b = ((j00-qv)*((j11-qv)*(j22-qv) - j12*j12) - j01*(j01*(j22-qv) - j12*j02) + j02*(j01*j12 - (j11-qv)*j02)) / p.powi(3);
            let phi_ang = (det_b * 0.5).clamp(-1.0, 1.0).acos() / 3.0;
            min_l2 = min_l2.min(qv + 2.0 * p * (phi_ang + 2.0 * std::f64::consts::PI / 3.0).cos());
        }
        println!("Float sanity check: S1 max eig = {max_l1:.6}, S2 min eig = {min_l2:.6}");
        return;
    }

    let t0 = Instant::now();
    // Safe upper bound for exp(-4T) using alternating Taylor series up to degree 13
    let x = Iv::pt(4.0) * t;
    let mut exp_neg4t = Iv::pt(0.0); let mut term = Iv::pt(1.0);
    for m in 0..=13 {
        if m > 0 { term = term * x / Iv::pt(m as f64); }
        exp_neg4t = if m % 2 == 0 { exp_neg4t + term } else { exp_neg4t - term };
    }
    let phi_spur = phi_iv(t.sq() * Iv::pt(0.25) * Iv(v0.0.max(0.25), v0.1.max(0.25)));
    let aux_ok = (Iv::pt(6.0) * t).1 < 4.0 && phi_spur.1 + 1e-6 < exp_neg4t.0;

    let max_a = Iv::pt(5.0) * t;
    let (b1, d1, ok1) = run_bisect(vec![([Iv(0.0, max_a.1), Iv(0.0, max_a.1), Iv(0.0, t.1), Iv(-1.0, 1.0)], 0)], 45, |mut b, _| {
        if b[0].0 > b[1].1 { return 1; }
        if b[0].1 > b[1].1 { b[0].1 = b[1].1; }
        if b[1].0 < b[0].0 { b[1].0 = b[0].0; }
        if check_s1(b, v0, &cfs) { 1 } else { 0 }
    });
    let (b2, d2, ok2) = run_bisect(vec![([Iv(0.0, max_a.1); 3], 0)], 36, |mut b, _| {
        if b[0].0 > b[1].1 || b[1].0 > b[2].1 || b[0].0 > b[2].1 { return 1; }
        b[0].1 = b[0].1.min(b[1].1).min(b[2].1);
        b[2].0 = b[2].0.max(b[1].0).max(b[0].0);
        b[1].0 = b[1].0.max(b[0].0); b[1].1 = b[1].1.min(b[2].1);
        if check_s2(b, t, v0, k) { 1 } else { 0 }
    });

    println!("S1: boxes = {b1}, max_depth = {d1}, {}", if ok1 && aux_ok { "CERTIFIED" } else { "NOT CERTIFIED" });
    println!("S2: boxes = {b2}, max_depth = {d2}, {}", if ok2 && aux_ok { "CERTIFIED" } else { "NOT CERTIFIED" });
    println!("Time: {:.2?}", t0.elapsed());
}
