// curvature_formula.rs: test of the formula for the curvature of the inserted vortex, YM-R110sd, Section 2.
//
// Fields, lattice and insertion are those of insert_vortex.rs (copied).  Notation: h_e = Omega(x)^-1 X_e Omega(x+e) X_e^-1,
// alpha_e = log h_e (imaginary quaternion), phi = phi(x1), d_i phi = phi(x+i) - phi(x), F''_p = Im X''_p with the sign of the twist removed.
// Claim:  F''_ij = (phi^2 - phi) [alpha_i, alpha_j] + d_i phi alpha_j - d_j phi alpha_i + O(tau + n^-3),   tau = max |X_p - 1|,  if n^2 tau is small.
//
// Predictions written down before the first run (linear profiles):
//  Q1  flat X: n^3 max_p |F''_p - formula| stays bounded when n grows.
//  Q2  X with n^2 tau = delta: n^2 max_p |F''_p - formula| <= C (1/n + delta) with the same C for all n.  In particular it does not grow like n delta,
//      although alpha itself changes from site to site by up to n tau (last column: n^2 max |transported alpha(x+e) - alpha(x)|, which may grow).
//  Q3  flat X: the sum over the sites of |transported F''(x+e) - F''(x)|^2, largest over the directions e, falls like 1/n (jumps at the faces of the core).
//  Q4  1/2 sum |F''|^2 tends to S = 27.41, the value of the formula of YM-R110xq for this map.
use std::f64::consts::PI;

type Q = [f64; 4];
fn mul(a: Q, b: Q) -> Q {
    [a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3],
     a[0]*b[1]+a[1]*b[0]+a[2]*b[3]-a[3]*b[2],
     a[0]*b[2]-a[1]*b[3]+a[2]*b[0]+a[3]*b[1],
     a[0]*b[3]+a[1]*b[2]-a[2]*b[1]+a[3]*b[0]]
}
fn inv(a: Q) -> Q { [a[0], -a[1], -a[2], -a[3]] }
fn add(a: Q, b: Q) -> Q { [a[0]+b[0], a[1]+b[1], a[2]+b[2], a[3]+b[3]] }
fn sub(a: Q, b: Q) -> Q { [a[0]-b[0], a[1]-b[1], a[2]-b[2], a[3]-b[3]] }
fn sc(t: f64, a: Q) -> Q { [t*a[0], t*a[1], t*a[2], t*a[3]] }
fn nrm(a: Q) -> f64 { (a[0]*a[0]+a[1]*a[1]+a[2]*a[2]+a[3]*a[3]).sqrt() }
fn unit(a: Q) -> Q { sc(1.0/nrm(a), a) }
const ONE: Q = [1.0, 0.0, 0.0, 0.0];
fn expq(v: [f64; 3]) -> Q {
    let r = (v[0]*v[0]+v[1]*v[1]+v[2]*v[2]).sqrt();
    if r < 1e-300 { return ONE; }
    let s = r.sin()/r;
    [r.cos(), s*v[0], s*v[1], s*v[2]]
}
struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 { // xorshift64*
        self.0 ^= self.0 >> 12; self.0 ^= self.0 << 25; self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545F4914F6CDD1D)
    }
    fn u(&mut self) -> f64 { (self.next() >> 11) as f64 / (1u64 << 53) as f64 }
    fn g(&mut self) -> f64 { (-2.0*(1.0-self.u()).ln()).sqrt() * (2.0*PI*self.u()).cos() }
    fn su2(&mut self) -> Q { unit([self.g(), self.g(), self.g(), self.g()]) }
}
#[derive(Clone, Copy)]
struct Lat { m: usize, n: usize }
impl Lat {
    fn sites(&self) -> usize { self.m*self.m*self.n*self.n }
    fn id(&self, x: [usize; 4]) -> usize { ((x[0]*self.m + x[1])*self.n + x[2])*self.n + x[3] }
    fn co(&self, i: usize) -> [usize; 4] { [i/(self.m*self.n*self.n), (i/(self.n*self.n))%self.m, (i/self.n)%self.n, i%self.n] }
    // neighbor in direction d; None at the open boundary
    fn up(&self, mut x: [usize; 4], d: usize) -> Option<[usize; 4]> {
        x[d] += 1;
        if d < 2 { if x[d] == self.m { return None; } } else if x[d] == self.n { x[d] = 0; }
        Some(x)
    }
}
type Field = Vec<[Q; 4]>;
// plaquette in the plane (i,j), i<j, with the sign of the twist removed
fn plaq(l: Lat, u: &Field, x: [usize; 4], i: usize, j: usize) -> Option<Q> {
    let xi = l.up(x, i)?; let xj = l.up(x, j)?; l.up(xi, j)?;
    let p = mul(mul(u[l.id(x)][i], u[l.id(xi)][j]), mul(inv(u[l.id(xj)][i]), inv(u[l.id(x)][j])));
    let s = if i == 2 && j == 3 && x[2] == l.n-1 && x[3] == l.n-1 { -1.0 } else { 1.0 };
    Some(sc(s, p))
}
const PL: [(usize, usize); 6] = [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)];
fn stats(l: Lat, u: &Field) -> (f64, f64) { // largest |U_p - 1|, action
    let (mut a, mut s) = (0.0f64, 0.0);
    for k in 0..l.sites() { let x = l.co(k); for (i,j) in PL { if let Some(p) = plaq(l,u,x,i,j) {
        a = a.max(nrm(sub(p, ONE))); s += 1.0 - p[0]; } } }
    (a, s)
}
fn make(l: Lat, kind: u8, delta: f64, seed: u64) -> Field {
    let n = l.n; let mut r = Rng(seed); let nn = (n*n) as f64;
    let mut u: Field = vec![[ONE; 4]; l.sites()];
    for k in 0..l.sites() { let x = l.co(k); for d in 0..4 {
        let mut e = ONE;
        if d == 2 && x[2] == n-1 { e = [0.0,1.0,0.0,0.0]; }
        if d == 3 && x[3] == n-1 { e = [0.0,0.0,1.0,0.0]; }
        let a = match kind {
            1 => { let t = delta/(4.0*3f64.sqrt()*nn); [t*(2.0*r.u()-1.0), t*(2.0*r.u()-1.0), t*(2.0*r.u()-1.0)] } // rough: |plaquette-1| <= about delta/n^2
            2 if d == 1 => [delta/nn * x[0] as f64 * (PI*x[3] as f64/n as f64).cos(), 0.0, 0.0],                    // smooth, one sign over large areas
            2 if d == 0 => [0.0, delta/nn * x[1] as f64 * (PI*x[2] as f64/n as f64).cos(), 0.0],
            _ => [0.0; 3] };
        u[k][d] = mul(expq(a), e);
    } }
    let g: Vec<Q> = (0..l.sites()).map(|_| r.su2()).collect();
    for k in 0..l.sites() { let x = l.co(k); for d in 0..4 { if let Some(y) = l.up(x,d) {
        u[k][d] = mul(mul(g[k], u[k][d]), inv(g[l.id(y)])); } } }
    u
}
// the Wilson line of U from x once around the direction d
fn line(l: Lat, u: &Field, x: [usize; 4], d: usize) -> Q {
    let mut y = x; let mut h = ONE;
    for _ in 0..l.n { h = mul(h, u[l.id(y)][d]); y = l.up(y,d).unwrap(); }
    h
}
fn profile(smooth: bool, t: f64) -> f64 { // from 0 to 1 on [0,1]
    let t = t.clamp(0.0, 1.0);
    if smooth { t*t*(3.0-2.0*t) } else { t }
}
struct Core { a0: usize, a1: usize, b0: usize, b1: usize } // phi rises on [a0,a1], the wall is [b0,b1]
fn insert(l: Lat, u: &Field, c: &Core, smooth: bool) -> (Field, f64) {
    let n = l.n; let nf = n as f64;
    let mut defect = 0.0f64;
    let om: Vec<Q> = (0..l.sites()).map(|k| {
        let x = l.co(k);
        let (h3, h4) = (line(l,u,x,2), line(l,u,x,3));
        let (t3, t4) = (PI*x[2] as f64/nf, PI*x[3] as f64/nf);
        let m = add(add(sc(t4.cos(), h3), sc(t3.cos(), h4)), sc(t3.sin()*t4.sin(), mul(h3,h4)));
        let v = [0.0, m[1], m[2], m[3]];
        defect = defect.max(m[0].abs()).max((nrm(v)*nrm(v) - 1.0 - (t3.cos()*t4.cos()).powi(2)).abs());
        let nv = unit(v);
        let psi = PI*profile(smooth, (x[1] as f64 - c.b0 as f64)/((c.b1 - c.b0) as f64));
        if x[1] >= c.b1 { [-1.0, 0.0, 0.0, 0.0] } else if x[1] <= c.b0 { ONE } else { add(sc(psi.cos(), ONE), sc(psi.sin(), nv)) }
    }).collect();
    let mut w = u.clone();
    for k in 0..l.sites() { let x = l.co(k); for d in 0..4 { if let Some(y) = l.up(x,d) {
        if x[0] > c.a1 { continue; }
        if x[0] == c.a1 && d == 0 { w[k][d] = mul(inv(om[k]), u[k][d]); continue; }
        let phi = if x[0] <= c.a0 { 0.0 } else { profile(smooth, (x[0]-c.a0) as f64/((c.a1-c.a0) as f64)) };
        let phi = if x[0] == c.a1 { 1.0 } else { phi };
        let h = mul(mul(inv(om[k]), u[k][d]), mul(om[l.id(y)], inv(u[k][d])));
        w[k][d] = mul(unit(add(ONE, sc(phi, sub(h, ONE)))), u[k][d]);
        // in the slice x1 = a1 the field is the gauge transform of X; undo it, so that X'' = X for x1 > a1
        // (the links inside the slice x1 = a1 keep the gauge of the left side)
    } } }
    (w, defect)
}
fn logq(a: Q) -> Q { let r = (a[1]*a[1]+a[2]*a[2]+a[3]*a[3]).sqrt(); if r < 1e-300 { return [0.0;4]; } let s = r.atan2(a[0])/r; [0.0, s*a[1], s*a[2], s*a[3]] }
fn im(a: Q) -> Q { [0.0, a[1], a[2], a[3]] }
fn phi(c: &Core, x1: usize) -> f64 { if x1 <= c.a0 { 0.0 } else if x1 >= c.a1 { 1.0 } else { (x1-c.a0) as f64/((c.a1-c.a0) as f64) } }
// Omega as in insert()
fn omega(l: Lat, u: &Field, c: &Core) -> Vec<Q> {
    let nf = l.n as f64;
    (0..l.sites()).map(|k| { let x = l.co(k);
        let (h3, h4) = (line(l,u,x,2), line(l,u,x,3)); let (t3, t4) = (PI*x[2] as f64/nf, PI*x[3] as f64/nf);
        let m = add(add(sc(t4.cos(), h3), sc(t3.cos(), h4)), sc(t3.sin()*t4.sin(), mul(h3,h4)));
        let nv = unit(im(m)); let psi = PI*profile(false, (x[1] as f64 - c.b0 as f64)/((c.b1 - c.b0) as f64));
        if x[1] >= c.b1 { [-1.0,0.0,0.0,0.0] } else if x[1] <= c.b0 { ONE } else { add(sc(psi.cos(), ONE), sc(psi.sin(), nv)) }
    }).collect()
}
fn main() {
    println!("{:>3} {:>4} {:>6} | {:>8} | {:>10} {:>10} | {:>9} {:>11} {:>11} | {:>10}", "n","kind","delta","n2 tau","n2 err","n3 err","S''","sum|DF|^2","n sum|DF|^2","n2 |D alpha|");
    for &n in &[8usize, 12, 16, 24, 32] {
        let l = Lat { m: n/2 + 3, n }; let c = Core { a0: 1, a1: 1 + n/2, b0: 1, b1: 1 + n/2 };
        for &(kind, delta) in &[(0u8, 0.0), (1, 0.03), (1, 0.3), (2, 0.03), (2, 0.3)] {
            let x = make(l, kind, delta, 0xD1B54A32D192ED03 ^ ((n as u64) << 8) ^ kind as u64);
            let (t0, _) = stats(l, &x); let (w, _) = insert(l, &x, &c, false); let om = omega(l, &x, &c);
            // alpha
            let mut al: Vec<[Q;4]> = vec![[[0.0;4];4]; l.sites()];
            for k in 0..l.sites() { let y = l.co(k); for d in 0..4 { if let Some(z) = l.up(y,d) {
                al[k][d] = logq(mul(mul(inv(om[k]), x[k][d]), mul(om[l.id(z)], inv(x[k][d])))); } } }
            let (mut err, mut act, mut da) = (0.0f64, 0.0, 0.0f64); let mut df = [0.0f64; 4];
            for k in 0..l.sites() { let y = l.co(k);
                for (i,j) in PL { if let Some(p) = plaq(l,&w,y,i,j) {
                    let f = im(p); act += 0.5*nrm(f).powi(2);
                    let ph = phi(&c, y[0]); let di = if i == 0 { phi(&c, y[0]+1) - ph } else { 0.0 }; // j is never direction 1
                    let com = sub(mul(al[k][i],al[k][j]), mul(al[k][j],al[k][i]));
                    let g = add(sc(ph*ph-ph, com), sc(di, al[k][j]));
                    // for x1 >= a1 the field is X or its gauge transform, and the formula gives 0
                    let g = if y[0] >= c.a1 { [0.0;4] } else { g };
                    err = err.max(nrm(sub(f, g)));
                    for d in 0..4 { if let Some(z) = l.up(y,d) { if let Some(q) = plaq(l,&w,z,i,j) {
                        let t = mul(mul(w[k][d], im(q)), inv(w[k][d])); df[d] += nrm(sub(t, f)).powi(2); } } }
                } }
                for d in 0..4 { for e in 0..4 { if let Some(z) = l.up(y,d) { if l.up(z,e).is_some() && l.up(y,e).is_some() {
                    let t = mul(mul(x[k][d], al[l.id(z)][e]), inv(x[k][d]));
                    // inside the core only: psi and Omega are kinked at the faces
                    let ins = |s: [usize;4]| s[1] > c.b0 && s[1]+2 < c.b1; if ins(y) { da = da.max(nrm(sub(t, al[k][e]))); } } } } }
            }
            let nn = (n*n) as f64; let dm = df.iter().cloned().fold(0.0, f64::max);
            println!("{:>3} {:>4} {:>6.2} | {:>8.4} | {:>10.4} {:>10.3} | {:>9.4} {:>11.4} {:>11.3} | {:>10.3}", n, kind, delta, nn*t0, nn*err, nn*n as f64*err, act, dm, n as f64*dm, nn*da);
        }
    }
}
