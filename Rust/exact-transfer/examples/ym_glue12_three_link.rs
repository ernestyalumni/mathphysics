// Directed interval certificate for the three-link plaquette estimate.
// Usage: cert T V0 gap_numerator   (all decimal; T <= 0.66, k = 1 - (1 - gap)/6)
use std::ops::*;
#[derive(Clone, Copy, Debug)]
struct I { l: f64, h: f64 }
fn dn(x: f64) -> f64 { x.next_down() }
fn up(x: f64) -> f64 { x.next_up() }
const fn c(x: f64) -> I { I { l: x, h: x } }
impl Add for I { type Output = I; fn add(self, o: I) -> I { I { l: dn(self.l + o.l), h: up(self.h + o.h) } } }
impl Sub for I { type Output = I; fn sub(self, o: I) -> I { I { l: dn(self.l - o.h), h: up(self.h - o.l) } } }
impl Neg for I { type Output = I; fn neg(self) -> I { I { l: -self.h, h: -self.l } } }
impl Mul for I { type Output = I; fn mul(self, o: I) -> I { let p = [self.l * o.l, self.l * o.h, self.h * o.l, self.h * o.h];
    I { l: dn(p.iter().cloned().fold(f64::INFINITY, f64::min)), h: up(p.iter().cloned().fold(f64::NEG_INFINITY, f64::max)) } } }
impl Div for I { type Output = I; fn div(self, o: I) -> I { assert!(o.l > 0.0); let p = [self.l / o.l, self.l / o.h, self.h / o.l, self.h / o.h];
    I { l: dn(p.iter().cloned().fold(f64::INFINITY, f64::min)), h: up(p.iter().cloned().fold(f64::NEG_INFINITY, f64::max)) } } }
impl I {
    fn sq(self) -> I { let (a, b) = (self.l.abs(), self.h.abs()); let m = a.max(b); let n = if self.l <= 0.0 && self.h >= 0.0 { 0.0 } else { a.min(b) }; I { l: dn(n * n).max(0.0), h: up(m * m) } }
    fn sqrt(self) -> I { assert!(self.h >= 0.0); I { l: dn(self.l.max(0.0).sqrt()).max(0.0), h: up(self.h.sqrt()) } }
    fn pos(self) -> I { I { l: self.l.max(0.0), h: self.h.max(0.0) } }
    fn mid(self) -> f64 { 0.5 * (self.l + self.h) }
    fn hull(self, o: I) -> I { I { l: self.l.min(o.l), h: self.h.max(o.h) } }
}
fn dec(s: &str) -> I { let x: f64 = s.parse().unwrap(); I { l: dn(x), h: up(x) } }

// A_n(w) = sum_j w^j (n+1)!/(4^j j! (n+1+j)!), 0 <= w <= 16. Increasing in w: endpoints.
fn a_pt(n: usize, w: f64) -> I { let mut y = I { l: 1.0, h: 1.01 }; for j in (1..=26).rev() { y = c(1.0) + c(w) * y / c((4 * j * (n + 1 + j)) as f64); } y }
fn a_n(n: usize, w: I) -> I { assert!(w.l >= 0.0 && w.h <= 16.0); I { l: a_pt(n, w.l).l, h: a_pt(n, w.h).h } }
// F(x) = I_2/(x I_1), decreasing for x >= 0
fn f_pt(x: f64) -> I { let w = c(x).sq(); a_n(1, w) / (c(4.0) * a_n(0, w)) }
fn ff(x: I) -> I { let x = x.pos(); I { l: f_pt(x.h).l, h: f_pt(x.l).h } }
fn r1(x: I) -> I { let g = |p: f64| c(p) * f_pt(p); I { l: g(x.l).l.max(0.0), h: g(x.h).h } } // increasing
// phi(x) = 2x/(1+sqrt(1-4x)), increasing
fn phi(x: I) -> I { let s = (c(1.0) - c(4.0) * x).sqrt(); assert!((c(1.0) - c(4.0) * x).l > 0.0); c(2.0) * x / (c(1.0) + s) }

// R_n(a) = (a/2)^n A_n(a^2)/((n+1)! A_0(a^2)); increasing in a (mean of successive ratios), endpoints
fn rn_pt(n: usize, a: f64) -> I { let w = c(a).sq(); let mut p = c(1.0); for j in 1..=n { p = p * c(a) / c(2.0 * (j + 1) as f64); } p * a_n(n, w) / a_n(0, w) }
fn rn(n: usize, a: I) -> I { I { l: rn_pt(n, a.l).l.max(0.0), h: rn_pt(n, a.h).h } }

const Q: usize = 16;
struct Term { n: usize, ps: usize, pw: usize, k: I }
fn terms() -> Vec<Term> {
    let fact = |m: usize| -> f64 { (1..=m).map(|x| x as f64).product() }; // exact up to 18!
    let binom = |a: usize, b: usize| -> f64 { let mut r = 1.0; for i in 0..b { r = r * (a - i) as f64 / (i + 1) as f64; } r }; // exact here
    let mut v = vec![];
    for n in 0..=Q { let mut j = 0; while n + 2 * j <= Q { for l in 0..=n / 2 {
        let sg = if l % 2 == 0 { 1.0 } else { -1.0 };
        let k = c(sg * (n + 1) as f64 * binom(n - l, l)) / (c(4f64.powi((j + l) as i32)) * c(fact(j)) * c(fact(n + 1 + j)));
        v.push(Term { n, ps: n - 2 * l, pw: j + l, k });
    } j += 1; } }
    v
}
// true if the covariance of the product of two factors with fields a1, a2, tilted by h (|h| in rho, cosine cs) is <= v0
fn cov_ok(tm: &[Term], a1: I, a2: I, rho: I, cs: I, v0: f64) -> bool {
    let s = rho * cs; let w = rho.sq();
    let mut pn = [c(1.0); Q + 1]; for n in 1..=Q { pn[n] = rn(n, a1) * rn(n, a2); }
    let mut sp = [c(1.0); Q + 1]; let mut wp = [c(1.0); Q + 1];
    for i in 1..=Q { sp[i] = if i % 2 == 0 { sp[i / 2].sq() } else { sp[i - 1] * s }; wp[i] = wp[i - 1] * w; }
    let e = I { l: -2e-7, h: 2e-7 };
    let (mut k, mut ks, mut kw, mut kss, mut ksw, mut kww) = (e, e, e, e, e, e);
    for t in tm { let q = pn[t.n] * t.k; let (a, b) = (t.ps, t.pw); let (fa, fb) = (a as f64, b as f64);
        k = k + q * sp[a] * wp[b];
        if a >= 1 { ks = ks + q * c(fa) * sp[a - 1] * wp[b]; }
        if b >= 1 { kw = kw + q * c(fb) * sp[a] * wp[b - 1]; }
        if a >= 2 { kss = kss + q * c(fa * (fa - 1.0)) * sp[a - 2] * wp[b]; }
        if a >= 1 && b >= 1 { ksw = ksw + q * c(fa * fb) * sp[a - 1] * wp[b - 1]; }
        if b >= 2 { kww = kww + q * c(fb * (fb - 1.0)) * sp[a] * wp[b - 2]; }
    }
    if k.l <= 0.1 { return false; }
    let (ls, lw) = (ks / k, kw / k);
    let (lss, lsw, lww) = (kss / k - ls.sq(), ksw / k - ls * lw, kww / k - lw.sq());
    let sg2 = (c(1.0) - cs.sq()).pos(); let sg = sg2.sqrt();
    let v = c(v0); let two = c(2.0); let four = c(4.0);
    let h11 = two * lw + four * lww * w + four * lsw * s + lss * cs.sq();
    let h22 = two * lw + lss * sg2;
    let h12 = (two * lsw * rho + lss * cs) * sg;
    let (d1, d2) = (v - h11, v - h22);
    (v - two * lw).l > 0.0 && d1.l > 0.0 && d2.l > 0.0 && (d1 * d2 - h12.sq()).l > 0.0
}
fn cov_rec(tm: &[Term], b: [I; 4], v0: f64, depth: usize, cnt: &mut u64) -> Result<(), [I; 4]> {
    *cnt += 1;
    if cov_ok(tm, b[0], b[1], b[2], b[3], v0) { return Ok(()); }
    if depth == 0 { return Err(b); }
    let scale = [0.25, 0.25, 1.0, 0.35];
    let i = (0..4).max_by(|&x, &y| ((b[x].h - b[x].l) * scale[x]).partial_cmp(&((b[y].h - b[y].l) * scale[y])).unwrap()).unwrap();
    let m = b[i].mid(); let (mut p, mut q) = (b, b); p[i].h = m; q[i].l = m;
    cov_rec(tm, p, v0, depth - 1, cnt)?; cov_rec(tm, q, v0, depth - 1, cnt)
}

// lower bound of the smallest leading minors of the quadratic form at a box of fields
fn field_ok(t: I, v0: f64, k: I, al: [I; 3]) -> bool {
    let one = c(1.0); let two = c(2.0);
    let f = al.map(|a| ff(a - t)); let u = f.map(|x| phi(t.sq() * x * c(v0)));
    let z = [0, 1, 2].map(|i| t * (f[i] / (one - u[i])).sqrt());
    let mut r2 = c(0.0); for (i, j) in [(0, 1), (0, 2), (1, 2)] { let x = phi(t.sq() * f[i] * f[j]); if x.h > r2.h { r2 = x; } }
    let r = c(r2.sqrt().h);
    let lip = [0, 1, 2].map(|i| al[i] * f[i]);
    let eps = al.map(|a| { let x = a * (ff(a - t) - ff(a)); let y = a * (ff(a) - ff(a + t)); x.hull(y).h.max(0.0) });
    let av = [0, 1, 2].map(|i| one - two * t * c(eps[i]));
    let m = al.map(r1);
    let half = |p: usize, q: usize, o: usize| (z[p] * lip[o] * (ff(al[q] - m[o] * t) / av[o]).sqrt()).h;
    let cc = |p: usize, q: usize| { let o = 3 - p - q; c(half(p, q, o).min(half(q, p, o))) };
    let h = two - k - two * r;
    if h.l <= 0.0 { return false; }
    // choose d near the minimizer (T+q)/(1+q), any value is allowed
    let q0 = 2.0 / 3.0 * (cc(0, 1).h + cc(0, 2).h + cc(1, 2).h); let t0 = (u[0].h + u[1].h + u[2].h) / 3.0;
    let d = c((t0 + q0) / (1.0 + q0));
    let ct = h + one + two * r - two * d; let cq = k * h - two * d + d.sq();
    if ct.l <= 0.0 || cq.l <= 0.0 { return false; }
    let dg = |i: usize, j: usize, l: usize| c((h * (one - k) - d.sq() - ct * c(u[i].h) - (one - r) * (cc(i, j).sq() + cc(i, l).sq())).l);
    let of = |i: usize, j: usize| c((cq * cc(i, j)).h);
    let (a, b, e) = (dg(0, 1, 2), dg(1, 0, 2), dg(2, 0, 1)); let (x, y, w) = (of(0, 1), of(0, 2), of(1, 2));
    // form a X^2 + b Y^2 + e Z^2 - 2x XY - 2y XZ - 2w YZ
    let m2 = a * b - x.sq(); let det = a * b * e - two * x * y * w - a * w.sq() - b * y.sq() - e * x.sq();
    a.l > 0.0 && b.l > 0.0 && e.l > 0.0 && m2.l > 0.0 && det.l > 0.0
}
fn field_rec(t: I, v0: f64, k: I, al: [I; 3], depth: usize, cnt: &mut u64) -> Result<(), [I; 3]> {
    // order alpha_0 <= alpha_1 <= alpha_2 by symmetry of the estimate
    if al[0].l > al[1].h || al[1].l > al[2].h { return Ok(()); }
    *cnt += 1;
    if field_ok(t, v0, k, al) { return Ok(()); }
    if depth == 0 { return Err(al); }
    let i = (0..3).max_by(|&x, &y| (al[x].h - al[x].l).partial_cmp(&(al[y].h - al[y].l)).unwrap()).unwrap();
    let m = al[i].mid(); let (mut p, mut q) = (al, al); p[i].h = m; q[i].l = m;
    field_rec(t, v0, k, p, depth - 1, cnt)?; field_rec(t, v0, k, q, depth - 1, cnt)
}
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let t = dec(&a[1]); let v0: f64 = a[2].parse().unwrap(); let gap = dec(&a[3]);
    assert!(t.h <= 0.66 && t.l >= 0.45);
    let k = c(1.0) - (c(1.0) - gap) / c(6.0);
    let top = up(5.0 * t.h);
    // the sixth of the largest field that enters F or the trace inequality: 6T <= 4
    assert!(6.0 * t.h < 4.0);
    // large root of R^2(1-R^2) <= T^2 F V0 is excluded: 1 - exp(-4T) < 1 - phi
    assert!((-4.0 * t.h).exp() * 0.999 > phi(t.sq() * c(0.25 * v0.max(0.25))).h);
    let n = 16usize; let grid = move |i: usize| top * i as f64 / n as f64;
    let next = std::sync::Arc::new(std::sync::atomic::AtomicUsize::new(0));
    let start = std::time::Instant::now();
    let hs: Vec<_> = (0..8).map(|_| { let nx = next.clone(); std::thread::spawn(move || {
        let tm = terms(); let (mut cc, mut cf) = (0u64, 0u64); let mut bad: Option<String> = None;
        loop { let id = nx.fetch_add(1, std::sync::atomic::Ordering::Relaxed); if id >= n * n || bad.is_some() { break; }
            let (i, j) = (id / n, id % n);
            if i <= j { let b = [I { l: grid(i), h: grid(i + 1) }, I { l: grid(j), h: grid(j + 1) }, I { l: 0.0, h: t.h }, I { l: -1.0, h: 1.0 }];
                if let Err(e) = cov_rec(&tm, b, v0, 44, &mut cc) { bad = Some(format!("covariance fails near {:?}", e.map(|x| x.mid()))); } }
            if i <= j && bad.is_none() { let b = [I { l: grid(i), h: grid(i + 1) }, I { l: grid(j), h: grid(j + 1) }, I { l: grid(j), h: top }];
                if let Err(e) = field_rec(t, v0, k, b, 36, &mut cf) { bad = Some(format!("form fails near {:?}", e.map(|x| x.mid()))); } }
        }
        (cc, cf, bad) }) }).collect();
    let (mut cc, mut cf, mut ok) = (0, 0, true);
    for h in hs { let r = h.join().unwrap(); cc += r.0; cf += r.1; if let Some(m) = r.2 { ok = false; println!("{m}"); } }
    println!("T {} V0 {} gap {}: covariance boxes {}, field boxes {}, {} ({:.1} s)", a[1], a[2], a[3], cc, cf, if ok { "CERTIFIED" } else { "not certified" }, start.elapsed().as_secs_f64());
}
