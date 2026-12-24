// YM-GLUE19: one_step.rs of YM-GLUE16 with the heat bath of a box. Usage:
//   sample <D> <n> <beta> <fields> <units of time> <burn-in> <seed> <out> | slope <D> <n> <beta> <fields> <units> <histories> <seed> | fields <D> <beta> <L> <n> <histories> <seed> <out>
#![allow(dead_code)]
// YM-GLUE16: coupled_runs.rs of YM-GLUE14 with links held on lines of spacing b. Usage:
//   one_step run <beta|bench> <L> <typical|flat|random|frustrated|cold> <sweeps> <histories> <vectors> <seed> <threads> 1 plain <b> [directions coarsened, default 4]
//   Flat and frustrated pins and the coarse half trace are meant for four coarsened directions; pins "cancel" for one:
//   the held layers are +1 and -1 in turn, so the two held staples of every free link cancel.
// YM-GLUE14. Tangent field of two coupled SU(2) heat-bath runs on L^4, modulo gauge. See registration.md.
// Usage: coupled_runs check | run <beta> <L> <start> <sweeps> <histories> <vectors> <seed> [threads] [relaxations per half-step] [rotation]
//        coupled_runs o4 <beta> <L> <sweeps> <histories> <vectors> <seed>      (O(4) model in two dimensions, four threads)
// start: thermal | cold | haar | signs | sheet
use std::thread;
type Q = [f64; 4];
#[inline(always)] fn mul(a: &Q, b: &Q) -> Q { [a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3], a[0]*b[1]+a[1]*b[0]+a[2]*b[3]-a[3]*b[2], a[0]*b[2]-a[1]*b[3]+a[2]*b[0]+a[3]*b[1], a[0]*b[3]+a[1]*b[2]-a[2]*b[1]+a[3]*b[0]] }
#[inline(always)] fn conj(a: &Q) -> Q { [a[0], -a[1], -a[2], -a[3]] }
#[inline(always)] fn dot(a: &Q, b: &Q) -> f64 { a[0]*b[0]+a[1]*b[1]+a[2]*b[2]+a[3]*b[3] }
#[inline(always)] fn axpy(y: &mut Q, a: f64, x: &Q) { for i in 0..4 { y[i] += a * x[i]; } }
struct Rng([u64; 4]);
impl Rng {
    fn new(seed: u64) -> Rng { let mut z = seed; let mut n = || { z = z.wrapping_add(0x9E3779B97F4A7C15); let mut x = z; x = (x ^ (x >> 30)).wrapping_mul(0xBF58476D1CE4E5B9); x = (x ^ (x >> 27)).wrapping_mul(0x94D049BB133111EB); x ^ (x >> 31) }; Rng([n(), n(), n(), n()]) }
    fn next(&mut self) -> u64 { let s = &mut self.0; let r = s[0].wrapping_add(s[3]).rotate_left(23).wrapping_add(s[0]); let t = s[1] << 17; s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3]; s[2] ^= t; s[3] = s[3].rotate_left(45); r }
    fn u(&mut self) -> f64 { ((self.next() >> 11) as f64 + 0.5) / 9007199254740992.0 }
    fn dir(&mut self) -> [f64; 3] { let z = 2.0*self.u()-1.0; let p = 2.0*std::f64::consts::PI*self.u(); let r = (1.0-z*z).sqrt(); [r*p.cos(), r*p.sin(), z] }
    fn haar(&mut self) -> Q { loop { let q = [2.0*self.u()-1.0, 2.0*self.u()-1.0, 2.0*self.u()-1.0, 2.0*self.u()-1.0]; let n = dot(&q, &q); if n < 1.0 && n > 1e-6 { let r = n.sqrt(); return [q[0]/r, q[1]/r, q[2]/r, q[3]/r]; } } }
    /// density (1-s^2)^(1/2) e^(kappa s) on [-1,1]
    fn s(&mut self, kappa: f64) -> f64 {
        if kappa < 2.0 { loop { let r = self.u(); let s = if kappa < 1e-9 { 2.0*r-1.0 } else { let e = (-2.0*kappa).exp(); 1.0 + (e + r*(1.0-e)).ln()/kappa }; if self.u().powi(2) <= 1.0-s*s { return s; } } }
        loop { let c = (2.0*std::f64::consts::PI*self.u()).cos(); let x = -(self.u().ln() + self.u().ln()*c*c)/kappa; if x <= 2.0 && self.u().powi(2) <= 1.0-0.5*x { return 1.0-x; } }
    }
}
/// Functions g, g', B of the transport velocity on a grid in kappa and s.
struct Table { dk: f64, nk: usize, ns: usize, t: Vec<[f64; 3]>, }
fn column(k: f64, ns: usize) -> Vec<[f64; 3]> {
    let n = 24000; let h = std::f64::consts::PI / n as f64; let w4 = |p: f64| p.sin().powi(4); let ph = |i: usize| (i as f64 + 0.5) * h;
    // -(sin^4 e^{k cos} g_phi)_phi + sin^4 e^{k cos} (3 + k cos) g = sin^4 e^{k cos}; each row divided by sin^4 e^{k cos}
    let (mut c, mut d, mut g) = (vec![0.0; n], vec![0.0; n], vec![0.0; n]);
    for i in 0..n { let p = ph(i); let f = |q: f64| w4(q) * (k*(q.cos()-p.cos())).exp() / (w4(p) * h * h); let (lo, hi) = (if i > 0 { f(i as f64*h) } else { 0.0 }, if i+1 < n { f((i+1) as f64*h) } else { 0.0 });
        let diag = lo + hi + 3.0 + k*p.cos(); let m = diag + if i > 0 { lo * c[i-1] } else { 0.0 }; c[i] = -hi/m; d[i] = (1.0 + if i > 0 { lo * d[i-1] } else { 0.0 })/m; }
    g[n-1] = d[n-1]; for i in (0..n-1).rev() { g[i] = d[i] - c[i]*g[i+1]; }
    let (mut z, mut m1) = (0.0, 0.0); for i in 0..n { let p = ph(i); let w = p.sin().powi(2)*(k*(p.cos()-1.0)).exp(); z += w; m1 += w*p.cos(); } let a = m1/z;
    // cumulative integrals of (a - cos) sin^2 e^{k(cos-1)} on faces, from both ends
    let (mut left, mut right) = (vec![0.0; n+1], vec![0.0; n+1]); let q = |i: usize| { let p = ph(i); (a-p.cos())*p.sin().powi(2)*(k*(p.cos()-1.0)).exp()*h };
    for i in 0..n { left[i+1] = left[i]+q(i); } for i in (0..n).rev() { right[i] = right[i+1]+q(i); }
    (0..=ns).map(|j| { let s = 1.0-2.0*j as f64/ns as f64; let p = s.acos(); let x = p/h-0.5; let i = (x.max(1.0) as usize).min(n-3); let f = x-i as f64; // cubic interpolation of g at the four nodes i-1..i+2
        let l = [-f*(f-1.0)*(f-2.0)/6.0, (f+1.0)*(f-1.0)*(f-2.0)/2.0, -(f+1.0)*f*(f-2.0)/2.0, (f+1.0)*f*(f-1.0)/6.0]; let gv: f64 = (0..4).map(|m| l[m]*g[i+m-1]).sum();
        let dl = [-(3.0*f*f-6.0*f+2.0)/6.0, (3.0*f*f-4.0*f-1.0)/2.0, -(3.0*f*f-2.0*f-2.0)/2.0, (3.0*f*f-1.0)/6.0]; let gp: f64 = (0..4).map(|m| dl[m]*g[i+m-1]).sum::<f64>()/h;
        let dg = if j == 0 { (1.0-(3.0+k*s)*gv)/(5.0*s) } else if j == ns { ((3.0+k*s)*gv-1.0)/(-5.0*s) } else { -gp/p.sin() };
        let b = if j == 0 { (1.0-a)/3.0 } else if j == ns { (1.0+a)/3.0 } else { let y = p/h; let m = (y as usize).min(n-1); let fr = y-m as f64; let int = if s > a { -(left[m]+(left[m+1]-left[m])*fr) } else { right[m]+(right[m+1]-right[m])*fr }; int/(p.sin().powi(3)*(k*(s-1.0)).exp()) };
        [gv, dg, b] }).collect()
}
impl Table {
    fn new(kmax: f64) -> Table { let (nk, ns) = (120, 256); let dk = kmax*1.0001/(nk-1) as f64; let hs: Vec<_> = (0..4).map(|t| thread::spawn(move || (0..nk).filter(|j| j%4 == t).map(|j| (j, column(j as f64*dk, ns))).collect::<Vec<_>>())).collect();
        let mut t = vec![[0.0; 3]; nk*(ns+1)]; for h in hs { for (j, c) in h.join().unwrap() { t[j*(ns+1)..(j+1)*(ns+1)].copy_from_slice(&c); } } Table { dk, nk, ns, t } }
    #[inline] fn get(&self, k: f64, s: f64) -> [f64; 3] { if k > (self.nk-1) as f64*self.dk { return [s/k, -1.0/k, 0.5/k]; } // exact rotation, leading order of B; used only by the check at large beta
        // four-point Lagrange interpolation in both variables
        let w = |x: f64, n: usize| { let i = (x as usize).clamp(1, n-3); let f = x-i as f64; (i-1, [-f*(f-1.0)*(f-2.0)/6.0, (f+1.0)*(f-1.0)*(f-2.0)/2.0, -(f+1.0)*f*(f-2.0)/2.0, (f+1.0)*f*(f-1.0)/6.0]) };
        let ((i, a), (j, b)) = (w(k/self.dk, self.nk), w((1.0-s)*0.5*self.ns as f64, self.ns+1)); let m = self.ns+1; let mut r = [0.0; 3];
        for p in 0..4 { for q in 0..4 { let (c, t) = (a[p]*b[q], &self.t[(i+p)*m+j+q]); for z in 0..3 { r[z] += c*t[z]; } } } r }
}
/// Velocity of the drawn value u when the field K = kappa c changes by dk.
#[inline] fn velocity(t: &[f64; 3], u: &Q, c: &Q, s: f64, dk: &Q) -> Q {
    let k1 = dot(dk, c); let mut k2 = *dk; axpy(&mut k2, -k1, c); let uk = dot(u, &k2); let mut b = [0.0; 4]; let pc = k1*t[2]+t[1]*uk; axpy(&mut b, pc, c); axpy(&mut b, t[0], &k2); axpy(&mut b, -(pc*s+t[0]*uk), u); b }
struct Lat { l: usize, v: usize, up: Vec<[usize; 4]>, dn: Vec<[usize; 4]>, par: Vec<u8>, sites: [Vec<usize>; 2] }
impl Lat { fn new(l: usize) -> Lat { let v = l.pow(4); let p = [1, l, l*l, l*l*l]; let co = |x: usize, m: usize| x/p[m]%l; let up = (0..v).map(|x| { let mut r = [0; 4]; for m in 0..4 { r[m] = if co(x, m) == l-1 { x-(l-1)*p[m] } else { x+p[m] }; } r }).collect();
        let dn = (0..v).map(|x| { let mut r = [0; 4]; for m in 0..4 { r[m] = if co(x, m) == 0 { x+(l-1)*p[m] } else { x-p[m] }; } r }).collect(); let par: Vec<u8> = (0..v).map(|x| ((0..4).map(|m| co(x, m)).sum::<usize>()%2) as u8).collect();
        let sites = [(0..v).filter(|&x| par[x] == 0).collect(), (0..v).filter(|&x| par[x] == 1).collect()]; Lat { l, v, up, dn, par, sites } } }
struct Run<'a> { la: &'a Lat, tb: &'a Table, beta: f64, u: Vec<Q>, d: Vec<Vec<Q>>, om: f64, nrel: usize, rot: bool, held: Vec<bool>, hold: bool }
impl<'a> Run<'a> {
    /// One half-step: all links of direction m at sites of one parity. The noise is drawn from rng; gauge: relax after the step.
    fn half(&mut self, m: usize, par: usize, rng: &mut Rng, gauge: bool) {
        let nv = self.d.len(); let mut dk = vec![[0.0; 4]; nv];
        for &x in &self.la.sites[par] { if self.hold && self.held[4*x+m] { continue; } let xm = self.la.up[x][m]; let mut w = [0.0; 4]; for q in dk.iter_mut() { *q = [0.0; 4]; }
            for n in 0..4 { if n == m { continue; } let xn = self.la.up[x][n]; let y = self.la.dn[x][n]; let ym = self.la.up[y][m];
                { let (a, b, c) = (self.u[4*x+n], self.u[4*xn+m], conj(&self.u[4*xm+n])); let ab = mul(&a, &b); let s = mul(&ab, &c); axpy(&mut w, 1.0, &s);
                  if nv > 0 { let bc = mul(&b, &c); for (q, d) in dk.iter_mut().zip(&self.d) { axpy(q, 1.0, &mul(&d[4*x+n], &bc)); axpy(q, 1.0, &mul(&a, &mul(&d[4*xn+m], &c))); axpy(q, 1.0, &mul(&ab, &conj(&d[4*xm+n]))); } } }
                { let (a, b, c) = (conj(&self.u[4*y+n]), self.u[4*y+m], self.u[4*ym+n]); let ab = mul(&a, &b); let s = mul(&ab, &c); axpy(&mut w, 1.0, &s);
                  if nv > 0 { let bc = mul(&b, &c); for (q, d) in dk.iter_mut().zip(&self.d) { axpy(q, 1.0, &mul(&conj(&d[4*y+n]), &bc)); axpy(q, 1.0, &mul(&a, &mul(&d[4*y+m], &c))); axpy(q, 1.0, &mul(&ab, &d[4*ym+n])); } } } }
            let r = dot(&w, &w).sqrt(); let c = if r > 1e-12 { [w[0]/r, w[1]/r, w[2]/r, w[3]/r] } else { [1.0, 0.0, 0.0, 0.0] }; let kappa = self.beta*r; let s = rng.s(kappa); let n = rng.dir(); let t = (1.0-s*s).max(0.0).sqrt();
            let mut nu = mul(&[s, t*n[0], t*n[1], t*n[2]], &c); let z = dot(&nu, &nu).sqrt(); for q in nu.iter_mut() { *q /= z; } let s = dot(&nu, &c); self.u[4*x+m] = nu;
            if nv > 0 { let mut tt = self.tb.get(kappa, s.clamp(-1.0, 1.0)); if self.rot { tt[0] = s/kappa; tt[1] = -1.0/kappa; } for (q, d) in dk.iter_mut().zip(self.d.iter_mut()) { for e in q.iter_mut() { *e *= self.beta; } d[4*x+m] = velocity(&tt, &nu, &c, s, q); } } }
        if gauge { for _ in 0..self.nrel { self.relax(self.om); } } }
    fn sweep(&mut self, rng: &mut Rng, gauge: bool) { for m in 0..4 { for p in 0..2 { self.half(m, p, rng, gauge); } } }
    /// One overrelaxed sweep that lowers the sum of squares along gauge directions phi_x U - U phi_y.
    fn relax(&mut self, om: f64) { let (la, u) = (self.la, &self.u); for d in self.d.iter_mut() { for p in 0..2 { for &x in &la.sites[p] { let mut f = [0.0; 4];
        for m in 0..4 { let o = 4*x+m; let i = 4*la.dn[x][m]+m; axpy(&mut f, -om/8.0, &mul(&d[o], &conj(&u[o]))); axpy(&mut f, om/8.0, &mul(&conj(&u[i]), &d[i])); } f[0] = 0.0;
        for m in 0..4 { let o = 4*x+m; let i = 4*la.dn[x][m]+m; let a = mul(&f, &u[o]); axpy(&mut d[o], 1.0, &a); let b = mul(&u[i], &f); axpy(&mut d[i], -1.0, &b); } } } } }
    fn norms(&self, v: usize) -> (f64, f64) { let (mut a, mut b) = (0.0, 0.0); for q in &self.d[v] { let s = dot(q, q); a += s.sqrt(); b += s; } (a, b.sqrt()) }
    /// Smaller sum of |d| by reweighted relaxation along gauge directions (a copy is changed).
    fn n1min(&self, v: usize) -> f64 { let (la, u) = (self.la, &self.u); let mut d = self.d[v].clone(); let scale = self.norms(v).0/d.len() as f64; let mut best = self.norms(v).0;
        for it in 0..60 { let fl = scale*0.5f64.powi(it/8); for p in 0..2 { for &x in &la.sites[p] { let (mut f, mut sw) = ([0.0; 4], 0.0);
            for m in 0..4 { let o = 4*x+m; let i = 4*la.dn[x][m]+m; let (wo, wi) = (1.0/(dot(&d[o], &d[o]).sqrt()+fl), 1.0/(dot(&d[i], &d[i]).sqrt()+fl)); axpy(&mut f, -wo, &mul(&d[o], &conj(&u[o]))); axpy(&mut f, wi, &mul(&conj(&u[i]), &d[i])); sw += wo+wi; } f[0] = 0.0; for q in f.iter_mut() { *q /= sw; }
            for m in 0..4 { let o = 4*x+m; let i = 4*la.dn[x][m]+m; let a = mul(&f, &u[o]); axpy(&mut d[o], 1.0, &a); let b = mul(&u[i], &f); axpy(&mut d[i], -1.0, &b); } } }
            best = best.min(d.iter().map(|q| dot(q, q).sqrt()).sum()); } best }
    fn plaquette(&self) -> f64 { let la = self.la; let mut s = 0.0; for x in 0..la.v { for m in 0..4 { for n in m+1..4 { let p = mul(&mul(&self.u[4*x+m], &self.u[4*la.up[x][m]+n]), &conj(&mul(&self.u[4*x+n], &self.u[4*la.up[x][n]+m]))); s += p[0]; } } } s/(6*la.v) as f64 }
    fn perturb(&mut self, nv: usize, rng: &mut Rng) { self.d = (0..nv).map(|_| { let mut d = vec![[0.0; 4]; 4*self.la.v]; let l = loop { let l = (rng.next()%(4*self.la.v) as u64) as usize; if !self.held[l] { break l; } }; let n = rng.dir(); d[l] = mul(&[0.0, n[0], n[1], n[2]], &self.u[l]); d }).collect(); }
}
/// Held links: (x, m) with x_n = 0 mod b for every coarsened direction n different from m. b = 0: none. nd: directions 0..nd are coarsened.
fn lines(la: &Lat, b: usize, nd: usize) -> Vec<bool> { let l = la.l; let p = [1, l, l*l, l*l*l]; (0..4*la.v).map(|e| { let (x, m) = (e/4, e%4); b > 0 && (0..nd).all(|n| n == m || (x/p[n]%l)%b == 0) }).collect() }
/// Special pins on the held links: flat, random, or signs with flux -1 through every coarse plaquette.
fn pins(r: &mut Run, b: usize, kind: &str, rng: &mut Rng) { let l = r.la.l; let p = [1, l, l*l, l*l*l]; for e in 0..4*r.la.v { if !r.held[e] { continue; } let (x, m) = (e/4, e%4);
    r.u[e] = match kind { "random" => rng.haar(), "cancel" => if m > 0 && (x%l/2)%2 == 1 { [-1.0, 0.0, 0.0, 0.0] } else { [1.0, 0.0, 0.0, 0.0] }, "frustrated" => { let odd = (0..m).map(|n| x/p[n]%l/b).sum::<usize>()%2 == 1; if x/p[m]%l%b == 0 && odd { [-1.0, 0.0, 0.0, 0.0] } else { [1.0, 0.0, 0.0, 0.0] } }, _ => [1.0, 0.0, 0.0, 0.0] }; } }
/// Mean half trace of the b x b loops made of held links.
fn coarse(r: &Run, b: usize) -> f64 { let la = r.la; let l = la.l; let p = [1, l, l*l, l*l*l]; let (mut s, mut n) = (0.0, 0); for x in 0..la.v { if (0..4).any(|k| x/p[k]%l%b != 0) { continue; } let line = |x0: usize, m: usize| { let mut y = x0; let mut q = [1.0, 0.0, 0.0, 0.0]; for _ in 0..b { q = mul(&q, &r.u[4*y+m]); y = la.up[y][m]; } (q, y) };
    for m in 0..4 { for k in m+1..4 { let (a, y) = line(x, m); let (c, _) = line(y, k); let (d, z) = line(x, k); let (e, _) = line(z, m); s += mul(&mul(&a, &c), &conj(&mul(&d, &e)))[0]; n += 1; } } } s/n as f64 }
fn start<'a>(kind: &str, la: &'a Lat, tb: &'a Table, beta: f64, rng: &mut Rng) -> Run<'a> { let om = 2.0/(1.0+(std::f64::consts::PI/la.l as f64).sin()); let mut r = Run { la, tb, beta, u: vec![[1.0, 0.0, 0.0, 0.0]; 4*la.v], d: vec![], om, nrel: 1, rot: false, held: vec![false; 4*la.v], hold: false };
    match kind { "cold" => {}, "haar" => for q in r.u.iter_mut() { *q = rng.haar(); }, "signs" => for q in r.u.iter_mut() { if rng.u() < 0.5 { q[0] = -1.0; } },
        _ => { if rng.u() < 0.5 { for q in r.u.iter_mut() { *q = rng.haar(); } } for _ in 0..200 { r.sweep(rng, false); } if kind == "sheet" { for x in 0..la.v { if x%la.l == 0 && x/la.l%la.l < la.l/2 { for q in r.u[4*x].iter_mut() { *q = -*q; } } } } } } r }
fn slope(a: &[f64], from: usize) -> f64 { let n = (a.len()-from) as f64; let (mut x, mut y, mut xx, mut xy) = (0.0, 0.0, 0.0, 0.0); for t in from..a.len() { let (p, q) = (t as f64, a[t].ln()); x += p; y += q; xx += p*p; xy += p*q; } -(n*xy-x*y)/(n*xx-x*x) }
fn run(beta: f64, l: usize, kind: String, tmax: usize, hist: usize, nv: usize, seed: u64, nth: usize, nrel: usize, rot: bool, sp: usize, nd: usize) {
    let la = std::sync::Arc::new(Lat::new(l)); let tb = std::sync::Arc::new(Table::new(6.0*beta)); let marks: Vec<usize> = [0, tmax/8, tmax/4, tmax/2, tmax].to_vec();
    let hs: Vec<_> = (0..nth).map(|t| { let (la, tb, kind, marks) = (la.clone(), tb.clone(), kind.clone(), marks.clone()); thread::spawn(move || { let mut out = vec![]; let mut rng = Rng::new(seed*1000+t as u64); let mine = (0..hist).filter(|h| h%nth == t).count(); let special = !["typical", "cold"].contains(&kind.as_str()); let mut r = start(if kind == "cold" { "cold" } else { "thermal" }, &la, &tb, beta, &mut rng); r.nrel = nrel; r.rot = rot; r.held = lines(&la, sp, nd);
        for h in 0..mine { if h > 0 && kind != "cold" { r.d.clear(); r.hold = false; for _ in 0..30 { r.sweep(&mut rng, false); } } if special { r.d.clear(); pins(&mut r, sp, &kind, &mut rng); r.hold = true; for _ in 0..100 { r.sweep(&mut rng, false); } } r.hold = true; let cp = if sp > 0 { coarse(&r, sp) } else { 0.0 }; r.perturb(nv, &mut rng); let mut s = vec![[0.0; 3]; tmax+1]; let mut mn = vec![0.0; marks.len()];
            for t in 0..=tmax { if t > 0 { r.sweep(&mut rng, true); } for v in 0..nv { let (a, b) = r.norms(v); s[t][0] += a/nv as f64; s[t][1] += b/nv as f64; } s[t][2] = r.plaquette(); if let Some(i) = marks.iter().position(|&m| m == t) { for v in 0..nv { mn[i] += r.n1min(v)/nv as f64; } } }
            s[0][1] = cp; out.push((s, mn)); } out }) }).collect();
    let all: Vec<(Vec<[f64; 3]>, Vec<f64>)> = hs.into_iter().flat_map(|h| h.join().unwrap()).collect(); let n = all.len(); let mean = |idx: &[usize], q: usize| -> Vec<f64> { (0..=tmax).map(|t| idx.iter().map(|&i| all[i].0[t][q]).sum::<f64>()/idx.len() as f64).collect() };
    let id: Vec<usize> = (0..n).collect(); let (a, b, p) = (mean(&id, 0), mean(&id, 1), mean(&id, 2)); let mut rng = Rng::new(99); let boots: Vec<Vec<f64>> = (0..400).map(|_| { let s: Vec<usize> = (0..n).map(|_| (rng.next()%n as u64) as usize).collect(); mean(&s, 0) }).collect();
    let sd = |v: Vec<f64>| { let m = v.iter().sum::<f64>()/v.len() as f64; (v.iter().map(|x| (x-m).powi(2)).sum::<f64>()/(v.len()-1) as f64).sqrt() }; let half = tmax/2; let b0 = all.iter().map(|h| h.0[0][1]).sum::<f64>()/n as f64;
    println!("held lines of spacing {sp}, directions coarsened {nd}, pins {kind}, mean coarse half trace {:.5}", b0); println!("beta {beta} L {l} pins {kind} sweeps {tmax} histories {n} vectors {nv} seed {seed} relaxations {nrel}{}", if rot { " coupling: rotation" } else { "" }); println!("   T        A(T)     error    mean l2   plaquette   largest history");
    for t in 0..=tmax { if t <= 4 || t == 8 || t%(tmax/16).max(1) == 0 { println!("{t:4} {:11.5} {:9.5} {:10.6} {:10.6} {:12.5}", a[t], sd(boots.iter().map(|x| x[t]).collect()), b[t], p[t], all.iter().map(|h| h.0[t][0]).fold(0.0, f64::max)); } }
    for (i, m) in marks.iter().enumerate() { println!("T {m}: sum of |d| after reweighted gauge steps {:.5}", all.iter().map(|h| h.1[i]).sum::<f64>()/n as f64); }
    // a difference at a link that is updated before it is read is erased at once; such histories have no slope
    let ql: Vec<f64> = all.iter().filter(|h| h.0[tmax][0] > 0.0).map(|h| slope(&h.0.iter().map(|x| x[0]).collect::<Vec<_>>(), half)).collect(); let nq = ql.len(); let qm = ql.iter().sum::<f64>()/nq as f64;
    println!("slope k (T >= {half}) = {:.5} +- {:.5}   quenched (mean of the slopes of single histories) {qm:.5} +- {:.5}", slope(&a, half), sd(boots.iter().map(|x| slope(x, half)).collect()), sd(ql.clone())/(nq as f64).sqrt());
}
fn check() {
    // 1. velocity against covariances, by quadrature over s and the direction (n1 = cos of the angle to k2)
    let beta = 2.5; let tb = Table::new(6.0*beta); let mut worst = [0.0f64; 5];
    for j in 0..31 { let k = j as f64*0.5; let ns = 2000; let gl = [(0.1488743389816312, 0.2955242247147529), (0.4333953941292472, 0.2692667193099963), (0.6794095682990244, 0.2190863625159820), (0.8650633666889845, 0.1494513491505806), (0.9739065285171717, 0.0666713443086881)]; let mut m = [0.0; 12]; let c = [1.0, 0.0, 0.0, 0.0]; for i in 0..ns { let ph = (i as f64+0.5)*std::f64::consts::PI/ns as f64; let (s, r) = (ph.cos(), ph.sin()); let w = r*r*(k*(s-1.0)).exp(); let t = tb.get(k, s);
            for a in 0..10 { let (z, g) = gl[a/2]; let z = if a%2 == 0 { z } else { -z }; let wd = w*g; let u = [s, r*z, r*(1.0-z*z).sqrt(), 0.0]; let bt = velocity(&t, &u, &c, s, &[0.0, 1.0, 0.0, 0.0]); let bl = velocity(&t, &u, &c, s, &[1.0, 0.0, 0.0, 0.0]);
                for (q, x) in [1.0, s, s*s, s*s*s, u[1]*u[1], s*u[1]*u[1], bt[1], bt[0]*u[1]+s*bt[1], bl[0], 2.0*s*bl[0], u[1]*u[1]*s, 0.0].iter().enumerate() { m[q] += wd*x; } } }
        let z = m[0]; let e = |q: usize| m[q]/z; let rel = |x: f64, y: f64| (x-y).abs()/y.abs().max(0.02); for (q, r) in [rel(e(6), e(4)), rel(e(7), e(5)), rel(e(8), e(2)-e(1)*e(1)), rel(e(9), e(3)-e(1)*e(2))].iter().enumerate() { worst[q] = worst[q].max(*r); } }
    println!("1. velocity: largest relative errors for <u,k2>, s<u,k2>, s, s^2: {:.1e} {:.1e} {:.1e} {:.1e}", worst[0], worst[1], worst[2], worst[3]);
    // 2. Maxwell limit
    let la = Lat::new(6); let mut rng = Rng::new(5); let t2 = Table::new(1.0); let mut tot = [[0.0; 4]; 4]; let mut n1 = 0.0;
    for mu in 0..4 { let mut r = start("cold", &la, &t2, 1e4, &mut rng); r.d = vec![vec![[0.0; 4]; 4*la.v]; 2]; for p in 0..2 { r.d[p][4*la.sites[p][0]+mu] = [0.0, 1.0, 0.0, 0.0]; } for _ in 0..20 { r.sweep(&mut rng, true); }
        for p in 0..2 { n1 += r.norms(p).0/8.0; for nu in 0..4 { for x in 0..la.v { tot[mu][nu] += 0.5*r.d[p][4*x+nu][1]; } } } }
    let dev = (0..16).map(|i| (tot[i/4][i%4]-if i/4 == i%4 { 1.0 } else { 0.0 }).abs()).fold(0.0, f64::max); println!("2. Maxwell: vector sums averaged over the parity of the starting link, largest deviation from the unit matrix {dev:.1e}; mean sum of |d| {n1:.4} (at least 1)");
    // 3. plaquettes
    for (b, l) in [(11949.0/5000.0, 8), (1.0, 6)] { let la = Lat::new(l); let mut r = start("thermal", &la, &tb, b, &mut rng); let mut v = vec![]; for _ in 0..200 { r.sweep(&mut rng, false); v.push(r.plaquette()); } let m = v.iter().sum::<f64>()/200.0; println!("3. beta {b}: mean plaquette {m:.5}"); }
    // 4. pure gauge field
    let la = Lat::new(6); let mut r = start("thermal", &la, &tb, 2.3898, &mut rng); let mut d = vec![[0.0; 4]; 4*la.v]; for x in [7usize, 100, 501] { let n = rng.dir(); let f = [0.0, n[0], n[1], n[2]]; for m in 0..4 { let q = mul(&f, &r.u[4*x+m]); axpy(&mut d[4*x+m], 1.0, &q); let i = 4*la.dn[x][m]+m; let q = mul(&r.u[i], &f); axpy(&mut d[i], -1.0, &q); } }
    r.d = vec![d]; let a = r.norms(0).1; for _ in 0..80 { r.relax(r.om); } println!("4. pure gauge field: norm {a:.4} -> {:.1e} after 80 relaxations", r.norms(0).1);
    // 5. finite difference for one sweep without gauge steps, same noise: second run moved with the velocity at the midpoint field
    let eps = 1e-5; r.perturb(1, &mut rng); let mut u2 = r.u.clone(); for (q, d) in u2.iter_mut().zip(&r.d[0]) { axpy(q, eps, d); let z = dot(q, q).sqrt(); for e in q.iter_mut() { *e /= z; } }
    for m in 0..4 { for p in 0..2 { let before = r.u.clone(); r.half(m, p, &mut rng, false); let field = |u: &Vec<Q>, x: usize| { let mut w = [0.0; 4]; for n in 0..4 { if n != m { let y = la.dn[x][n]; axpy(&mut w, r.beta, &mul(&mul(&u[4*x+n], &u[4*la.up[x][n]+m]), &conj(&u[4*la.up[x][m]+n]))); axpy(&mut w, r.beta, &mul(&mul(&conj(&u[4*y+n]), &u[4*y+m]), &u[4*la.up[y][m]+n])); } } w };
        for &x in &la.sites[p] { let (k, k2) = (field(&before, x), field(&u2, x)); let kap = dot(&k, &k).sqrt(); let c = [k[0]/kap, k[1]/kap, k[2]/kap, k[3]/kap]; let mut dk = k2; axpy(&mut dk, -1.0, &k); let u = r.u[4*x+m]; let s = dot(&u, &c); let b = velocity(&r.tb.get(kap, s), &u, &c, s, &dk); let mut q = u; axpy(&mut q, 1.0, &b); let z = dot(&q, &q).sqrt(); u2[4*x+m] = [q[0]/z, q[1]/z, q[2]/z, q[3]/z]; } } }
    let (mut num, mut den) = (0.0, 0.0); for i in 0..4*la.v { let mut q = u2[i]; axpy(&mut q, -1.0, &r.u[i]); for e in q.iter_mut() { *e /= eps; } axpy(&mut q, -1.0, &r.d[0][i]); num += dot(&q, &q); den += dot(&r.d[0][i], &r.d[0][i]); } println!("5. finite difference after one sweep: relative error {:.1e}", (num/den).sqrt());
    let _ = la.par.len();
}
/// O(4) model on L^2, weight exp(beta sum s.s'): the same single-site law with K = beta times the sum of the four neighbors. No gauge.
fn o4(beta: f64, l: usize, tmax: usize, hist: usize, nv: usize, seed: u64) {
    let tb = std::sync::Arc::new(Table::new(4.0*beta)); let v = l*l; let nb = move |x: usize| { let (a, b) = (x%l, x/l); [(a+1)%l+b*l, (a+l-1)%l+b*l, a+(b+1)%l*l, a+(b+l-1)%l*l] };
    let hs: Vec<_> = (0..4usize).map(|t| { let tb = tb.clone(); thread::spawn(move || { let mut rng = Rng::new(seed*1000+t as u64); let mut s = vec![[1.0, 0.0, 0.0, 0.0]; v]; let mut d: Vec<Vec<Q>> = vec![]; let (mut chi, mut f, mut m) = (0.0, 0.0, 0.0); let mut out: Vec<Vec<f64>> = vec![];
        let order: Vec<usize> = (0..v).filter(|x| (x%l+x/l)%2 == 0).chain((0..v).filter(|x| (x%l+x/l)%2 == 1)).collect();
        let sweep = |s: &mut Vec<Q>, d: &mut Vec<Vec<Q>>, rng: &mut Rng| for &x in &order { let n = nb(x); let mut w = [0.0; 4]; for y in n { axpy(&mut w, 1.0, &s[y]); } let r = dot(&w, &w).sqrt(); let c = if r > 1e-12 { [w[0]/r, w[1]/r, w[2]/r, w[3]/r] } else { [1.0, 0.0, 0.0, 0.0] }; let kappa = beta*r; let a = rng.s(kappa); let e = rng.dir(); let q = (1.0-a*a).max(0.0).sqrt();
            let mut u = mul(&[a, q*e[0], q*e[1], q*e[2]], &c); let z = dot(&u, &u).sqrt(); for i in u.iter_mut() { *i /= z; } let a = dot(&u, &c); s[x] = u; if d.is_empty() { continue; } let tt = tb.get(kappa, a.clamp(-1.0, 1.0)); for dv in d.iter_mut() { let mut k = [0.0; 4]; for y in n { axpy(&mut k, beta, &dv[y]); } dv[x] = velocity(&tt, &u, &c, a, &k); } };
        for _ in 0..(2*tmax).max(1000) { sweep(&mut s, &mut d, &mut rng); }
        for _ in 0..(0..hist).filter(|h| h%4 == t).count() { d = (0..nv).map(|_| { let mut z = vec![[0.0; 4]; v]; let x = (rng.next()%v as u64) as usize; let n = rng.dir(); z[x] = mul(&[0.0, n[0], n[1], n[2]], &s[x]); z }).collect(); let mut n1 = vec![nv as f64];
            for _ in 0..tmax { sweep(&mut s, &mut d, &mut rng); n1.push(d.iter().map(|z| z.iter().map(|q| dot(q, q).sqrt()).sum::<f64>()).sum());
                let (mut g, mut c, mut n) = ([0.0; 4], [[0.0; 4]; 4], 0.0); for x in 0..v { axpy(&mut g, 1.0, &s[x]); for (j, p) in [x%l, x/l].iter().enumerate() { let a = 2.0*std::f64::consts::PI*(*p as f64)/l as f64; axpy(&mut c[2*j], a.cos(), &s[x]); axpy(&mut c[2*j+1], a.sin(), &s[x]); } } for q in &c { n += dot(q, q); } chi += dot(&g, &g); f += n/2.0; m += 1.0; }
            out.push(n1.iter().map(|x| x/nv as f64).collect()); } (out, chi/m/v as f64, f/m/v as f64) }) }).collect();
    let r: Vec<_> = hs.into_iter().map(|h| h.join().unwrap()).collect(); let (chi, f) = (r.iter().map(|x| x.1).sum::<f64>()/4.0, r.iter().map(|x| x.2).sum::<f64>()/4.0); let xf = |c: f64, f: f64| (c/f-1.0).max(0.0).sqrt()/(2.0*(std::f64::consts::PI/l as f64).sin()); let xi = xf(chi, f);
    let jk: Vec<f64> = (0..4).map(|i| xf((4.0*chi-r[i].1)/3.0, (4.0*f-r[i].2)/3.0)).collect(); let jm = jk.iter().sum::<f64>()/4.0; let xe = (0.75*jk.iter().map(|x| (x-jm).powi(2)).sum::<f64>()).sqrt(); // jackknife over the four chains
    let all: Vec<Vec<f64>> = r.into_iter().flat_map(|x| x.0).collect(); let n = all.len() as f64;
    let a: Vec<f64> = (0..=tmax).map(|t| all.iter().map(|h| h[t]).sum::<f64>()/n).collect(); let half = tmax/2; let q: Vec<f64> = all.iter().filter(|h| h[tmax] > 0.0).map(|h| slope(h, half)).collect(); let m = q.iter().sum::<f64>()/q.len() as f64; let e = (q.iter().map(|x| (x-m).powi(2)).sum::<f64>()/(q.len()-1) as f64/q.len() as f64).sqrt();
    println!("O(4) d 2 beta {beta} L {l} sweeps {tmax} histories {} vectors {nv} seed {seed}: xi {xi:.3} +- {xe:.3} | A at T = 1, T/8, T/4, T/2, T: {:.4} {:.4} {:.4} {:.4} {:.4} | slope k {:.5} quenched {m:.5} +- {e:.5} | k xi^2 = {:.3} | histories expanding {}", all.len(), a[1], a[tmax/8], a[tmax/4], a[half], a[tmax], slope(&a, half), m*xi*xi, q.iter().filter(|x| **x < 0.0).count());
}
/// YM-GLUE19. Heat bath of the free links of a box of n^D sites (links with both ends in the box) in external fields v[l] (sum of the staples outside the box).
/// One unit of time is nl updates of links drawn at random with replacement.
struct Box_ { nl: usize, act: Vec<usize>, st: Vec<Vec<([usize; 3], bool)>> }
impl Box_ { fn new(d: usize, n: usize) -> Box_ { let ns = n.pow(d as u32); let co = |x: usize, j: usize| x/n.pow(j as u32)%n; let mut id = vec![usize::MAX; ns*d]; let mut ls = vec![];
        for x in 0..ns { for m in 0..d { if co(x, m) < n-1 { id[x*d+m] = ls.len(); ls.push((x, m)); } } } let p = |j: usize| n.pow(j as u32);
        let st = ls.iter().map(|&(x, m)| { let mut v = vec![]; for k in 0..d { if k == m { continue; } if co(x, k) < n-1 { v.push(([id[x*d+k], id[(x+p(k))*d+m], id[(x+p(m))*d+k]], true)); } if co(x, k) > 0 { let y = x-p(k); v.push(([id[y*d+k], id[y*d+m], id[(y+p(m))*d+k]], false)); } } v }).collect(); Box_ { nl: ls.len(), act: (0..ls.len()).collect(), st } }
    /// geometry from a file of geo.py: links, free links, then for every link its plaquettes inside the box
    fn read(f: &str) -> Box_ { let t = std::fs::read_to_string(f).unwrap(); let mut w = t.split_whitespace().map(|x| x.parse::<usize>().unwrap()); let mut g = || w.next().unwrap(); let (nl, na) = (g(), g()); let act = (0..na).map(|_| g()).collect(); let st = (0..nl).map(|_| { let k = g(); (0..k).map(|_| { let e = [g(), g(), g()]; (e, g() == 1) }).collect() }).collect(); Box_ { nl, act, st } }
    /// one update of link l; with differences d they are transported
    #[inline] fn update(&self, l: usize, u: &mut [Q], v: &[Q], beta: f64, rng: &mut Rng, d: Option<(&mut Vec<Q>, &Table)>) { let mut w = v[l]; let mut dw = [0.0; 4]; let td = d.is_some(); let dd: &[Q] = if let Some((ref q, _)) = d { unsafe { std::slice::from_raw_parts(q.as_ptr(), q.len()) } } else { &[] };
        for (e, up) in &self.st[l] { let (a, b, c) = if *up { (u[e[0]], u[e[1]], conj(&u[e[2]])) } else { (conj(&u[e[0]]), u[e[1]], u[e[2]]) }; let ab = mul(&a, &b); axpy(&mut w, 1.0, &mul(&ab, &c));
            if td { let (x, y, z) = if *up { (dd[e[0]], dd[e[1]], conj(&dd[e[2]])) } else { (conj(&dd[e[0]]), dd[e[1]], dd[e[2]]) }; let bc = mul(&b, &c); axpy(&mut dw, 1.0, &mul(&x, &bc)); axpy(&mut dw, 1.0, &mul(&a, &mul(&y, &c))); axpy(&mut dw, 1.0, &mul(&ab, &z)); } }
        let r = dot(&w, &w).sqrt(); let c = if r > 1e-12 { [w[0]/r, w[1]/r, w[2]/r, w[3]/r] } else { [1.0, 0.0, 0.0, 0.0] }; let kappa = beta*r; let s = rng.s(kappa); let n = rng.dir(); let t = (1.0-s*s).max(0.0).sqrt();
        let mut nu = mul(&[s, t*n[0], t*n[1], t*n[2]], &c); let z = dot(&nu, &nu).sqrt(); for q in nu.iter_mut() { *q /= z; } let s = dot(&nu, &c); u[l] = nu;
        if let Some((q, tb)) = d { let tt = tb.get(kappa, s.clamp(-1.0, 1.0)); for e in dw.iter_mut() { *e *= beta; } q[l] = velocity(&tt, &nu, &c, s, &dw); } } }
impl Box_ { /// field of link l: v plus the staples inside the box
    fn field(&self, l: usize, u: &[Q], v: &[Q]) -> Q { let mut w = v[l]; for (e, up) in &self.st[l] { let s = if *up { mul(&mul(&u[e[0]], &u[e[1]]), &conj(&u[e[2]])) } else { mul(&mul(&conj(&u[e[0]]), &u[e[1]]), &u[e[2]]) }; axpy(&mut w, 1.0, &s); } w } }
fn rdf(f: &str) -> Vec<f64> { std::fs::read(f).unwrap().chunks_exact(8).map(|c| f64::from_le_bytes(c.try_into().unwrap())).collect() }
/// sample: four chains of t units of time each after burn units, all links at every unit of time as f32. Chains start hot or cold in turn.
fn sample(d: usize, n: usize, beta: f64, vf: &str, t: usize, burn: usize, seed: u64, out: &str) { let bx = std::sync::Arc::new(Box_::new(d, n)); let v: std::sync::Arc<Vec<Q>> = std::sync::Arc::new(rdf(vf).chunks_exact(4).map(|c| [c[0], c[1], c[2], c[3]]).collect()); assert_eq!(v.len(), bx.nl);
    let hs: Vec<_> = (0..4).map(|k| { let (bx, v) = (bx.clone(), v.clone()); thread::spawn(move || { let mut rng = Rng::new(seed*1000+k as u64); let mut u: Vec<Q> = (0..bx.nl).map(|_| if k%2 == 0 { [1.0, 0.0, 0.0, 0.0] } else { rng.haar() }).collect(); let mut o = Vec::with_capacity(t*bx.nl*16);
        for s in 0..burn+t { for _ in 0..bx.nl { let l = (rng.next()%bx.nl as u64) as usize; bx.update(l, &mut u, &v, beta, &mut rng, None); } if s >= burn { for q in &u { for x in q { o.extend_from_slice(&(*x as f32).to_le_bytes()); } } } } o }) }).collect();
    use std::io::Write; let mut f = std::io::BufWriter::new(std::fs::File::create(out).unwrap()); for h in hs { f.write_all(&h.join().unwrap()).unwrap(); } }
/// slope: mean over stationary histories of the sum of |d|, started from a unit difference at every link in turn direction random; same noise for both runs.
fn bslope(d: usize, n: usize, beta: f64, vf: &str, t: usize, hist: usize, seed: u64) { let bx = std::sync::Arc::new(Box_::new(d, n)); let tb = std::sync::Arc::new(Table::new(beta*(2*(d-1)+2) as f64)); let v: std::sync::Arc<Vec<Q>> = std::sync::Arc::new(rdf(vf).chunks_exact(4).map(|c| [c[0], c[1], c[2], c[3]]).collect());
    let hs: Vec<_> = (0..4).map(|k| { let (bx, v, tb) = (bx.clone(), v.clone(), tb.clone()); thread::spawn(move || { let mut rng = Rng::new(seed*1000+k as u64); let mut u: Vec<Q> = (0..bx.nl).map(|_| rng.haar()).collect(); let mut out = vec![];
        for h in 0..hist/4 { for _ in 0..(if h == 0 { 200 } else { 10 })*bx.nl { let l = (rng.next()%bx.nl as u64) as usize; bx.update(l, &mut u, &v, beta, &mut rng, None); }
            let mut q: Vec<Q> = u.iter().map(|x| { let n = rng.dir(); mul(&[0.0, n[0], n[1], n[2]], x) }).collect(); let mut a = vec![]; for s in 0..=t { if s > 0 { for _ in 0..bx.nl { let l = (rng.next()%bx.nl as u64) as usize; bx.update(l, &mut u, &v, beta, &mut rng, Some((&mut q, &tb))); } } a.push(q.iter().map(|x| dot(x, x).sqrt()).sum::<f64>()/bx.nl as f64); } out.push(a); } out }) }).collect();
    let all: Vec<Vec<f64>> = hs.into_iter().flat_map(|h| h.join().unwrap()).collect(); let m = all.len(); let mean = |ix: &[usize]| -> Vec<f64> { (0..=t).map(|s| ix.iter().map(|&i| all[i][s]).sum::<f64>()/ix.len() as f64).collect() }; let id: Vec<usize> = (0..m).collect(); let a = mean(&id); let mut rng = Rng::new(7);
    let b: Vec<f64> = (0..200).map(|_| { let ix: Vec<usize> = (0..m).map(|_| (rng.next()%m as u64) as usize).collect(); slope(&mean(&ix), t/2) }).collect(); let bm = b.iter().sum::<f64>()/200.0; let e = (b.iter().map(|x| (x-bm).powi(2)).sum::<f64>()/199.0).sqrt(); let k = slope(&a, t/2); let nl = bx.nl as f64;
    println!("{:.5} {:.5} {:.5} {:.5}", nl*(1.0-(-k/nl).exp()), e, a[t/2], a[t]); }
/// fields: thermal configurations of L^4. dim 4: external field of the box at the origin. dim 3: layer x_0 = 1, for each link the field of the two held staples and then the sum of the lateral staples outside the cube.
fn fields(dim: usize, beta: f64, l: usize, n: usize, hist: usize, seed: u64, out: &str) { let la = Lat::new(l); let tb = Table::new(6.0*beta); let mut rng = Rng::new(seed); let mut r = start("thermal", &la, &tb, beta, &mut rng); let mut o: Vec<u8> = vec![]; let p = [1, l, l*l, l*l*l]; let off = 4-dim;
    for h in 0..hist { if h > 0 { for _ in 0..30 { r.sweep(&mut rng, false); } } for i in 0..n.pow(dim as u32) { let c: Vec<usize> = (0..dim).map(|j| i/n.pow(j as u32)%n).collect(); let x = (0..dim).map(|j| c[j]*p[j+off]).sum::<usize>()+if off == 1 { 1 } else { 0 };
        for m in 0..dim { if c[m] == n-1 { continue; } let mm = m+off; let xm = la.up[x][mm]; let upst = |k: usize| mul(&mul(&r.u[4*x+k], &r.u[4*la.up[x][k]+mm]), &conj(&r.u[4*xm+k])); let dnst = |k: usize| { let z = la.dn[x][k]; mul(&mul(&conj(&r.u[4*z+k]), &r.u[4*z+mm]), &r.u[4*la.up[z][mm]+k]) };
            if off == 1 { let mut w = upst(0); axpy(&mut w, 1.0, &dnst(0)); for q in w { o.extend_from_slice(&q.to_le_bytes()); } } let mut w = [0.0; 4]; for k in 0..dim { if k == m { continue; } if c[k] == n-1 { axpy(&mut w, 1.0, &upst(k+off)); } if c[k] == 0 { axpy(&mut w, 1.0, &dnst(k+off)); } } for q in w { o.extend_from_slice(&q.to_le_bytes()); } } } } std::fs::write(out, o).unwrap(); }
/// sampleg: as sample, for a geometry file; links that are not free stay 1. Only free links are written.
fn sampleg(geo: &str, beta: f64, vf: &str, t: usize, burn: usize, seed: u64, out: &str, withk: bool) { let bx = std::sync::Arc::new(Box_::read(geo)); let v: std::sync::Arc<Vec<Q>> = std::sync::Arc::new(rdf(vf).chunks_exact(4).map(|c| [c[0], c[1], c[2], c[3]]).collect()); assert_eq!(v.len(), bx.nl);
    let hs: Vec<_> = (0..4).map(|k| { let (bx, v) = (bx.clone(), v.clone()); thread::spawn(move || { let mut rng = Rng::new(seed*1000+k as u64); let na = bx.act.len(); let mut u: Vec<Q> = vec![[1.0, 0.0, 0.0, 0.0]; bx.nl]; if k%2 == 1 { for &l in &bx.act { u[l] = rng.haar(); } } let mut o = Vec::with_capacity(t*na*16);
        for s in 0..burn+t { for _ in 0..na { let l = bx.act[(rng.next()%na as u64) as usize]; bx.update(l, &mut u, &v, beta, &mut rng, None); } if s >= burn { for &l in &bx.act { for x in &u[l] { o.extend_from_slice(&(*x as f32).to_le_bytes()); } } if withk { for &l in &bx.act { for x in bx.field(l, &u, &v) { o.extend_from_slice(&(x as f32).to_le_bytes()); } } } } } o }) }).collect();
    use std::io::Write; let mut f = std::io::BufWriter::new(std::fs::File::create(out).unwrap()); for h in hs { f.write_all(&h.join().unwrap()).unwrap(); } }
fn main() { let a: Vec<String> = std::env::args().collect(); let n = |i: usize| a[i].parse::<usize>().unwrap(); let b = |i: usize| if a[i] == "bench" { 11949.0/5000.0 } else { a[i].parse::<f64>().unwrap() };
    match a[1].as_str() { "sample" => sample(n(2), n(3), b(4), &a[5], n(6), n(7), n(8) as u64, &a[9]), "slope" => bslope(n(2), n(3), b(4), &a[5], n(6), n(7), n(8) as u64), "fields" => fields(n(2), b(3), n(4), n(5), n(6), n(7) as u64, &a[8]), "sampleg" => sampleg(&a[2], b(3), &a[4], n(5), n(6), n(7) as u64, &a[8], false), "samplek" => sampleg(&a[2], b(3), &a[4], n(5), n(6), n(7) as u64, &a[8], true), _ => panic!("mode") } }
