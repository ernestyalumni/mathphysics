// insert_vortex.rs: test of the vortex insertion of YM-R110sd, Section 2, on random SU(2) fields with small plaquettes.
//
// Lattice: 0 <= x1, x2 < m (open), 0 <= x3, x4 < n (periodic, twist -1 in the plane (3,4) at the corner x3 = x4 = n-1).
// The field X is a flat field of class a, times small random or smooth link variables, times a random gauge transformation.
// Nothing in the insertion uses the gauge or the flat field: only X, its Wilson lines H3, H4 and the two profiles.
//
// Predictions written down before the first run:
//  P1  outside the core X'' = X exactly, except for the factor -1 on the links (x1 = c1, direction 1, x2 >= upper end of the wall).
//  P2  n^2 max |X''_p - 1| stays bounded when n grows and n^2 tau is fixed.
//  P3  for the flat field the action sum (1 - Re X''_p) tends to S(v,w) of YM-R110xq, with D and Q of the map used here.
//  P4  action(X'') - action(X) - action(flat case) is small against the action of the flat case when n^2 tau is small.
//  P5  the curvature changes slowly: n^2 max |transported f(x+e) - f(x)| falls like 1/n for smooth profiles.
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
// on the slice x1 = a1 the links in the directions 2,3,4 are Omega^-1 X Omega; the links to the right are X, joined by Omega^-1 X.
fn check_outside(l: Lat, u: &Field, w: &Field, c: &Core) -> f64 {
    let mut worst = 0.0f64;
    for k in 0..l.sites() { let x = l.co(k); for d in 0..4 { if let Some(y) = l.up(x,d) {
        let below = x[1] <= c.b0 && y[1] <= c.b0; let above = x[1] >= c.b1 && y[1] >= c.b1;
        if x[0] > c.a1 || y[0] <= c.a0 || below || above {
            let s = if x[0] == c.a1 && d == 0 && above { -1.0 } else { 1.0 };
            worst = worst.max(nrm(sub(w[k][d], sc(s, u[k][d]))));
        }
    } } }
    worst
}
fn slow(l: Lat, w: &Field) -> f64 { // largest change of the curvature (imaginary part of a plaquette) from site to site, after transport
    let mut a = 0.0f64;
    for k in 0..l.sites() { let x = l.co(k); for (i,j) in PL { if let Some(p) = plaq(l,w,x,i,j) {
        for d in 0..4 { if let Some(y) = l.up(x,d) { if let Some(q) = plaq(l,w,y,i,j) {
            let t = mul(mul(w[k][d], q), inv(w[k][d]));
            let z = sub(t, p); a = a.max(nrm([0.0, z[1], z[2], z[3]])); } } } } } }
    a
}
fn main() {
    // D and Q of the map n(y) used here, on the unit cell
    let g = 800; let h = 1.0/g as f64;
    let map = |a: f64, b: f64| -> [f64; 3] { // frame H3, H4, H3 H4
        let v = [(PI*b).cos(), (PI*a).cos(), (PI*a).sin()*(PI*b).sin()];
        let r = (v[0]*v[0]+v[1]*v[1]+v[2]*v[2]).sqrt(); [v[0]/r, v[1]/r, v[2]/r] };
    let (mut dd, mut qq) = (0.0, 0.0);
    for i in 0..g { for j in 0..g {
        let (a,b) = ((i as f64+0.5)*h, (j as f64+0.5)*h); let e = 1e-4;
        let (p,q,r,s) = (map(a+e,b), map(a-e,b), map(a,b+e), map(a,b-e));
        let u: Vec<f64> = (0..3).map(|k| (p[k]-q[k])/(2.0*e)).collect();
        let v: Vec<f64> = (0..3).map(|k| (r[k]-s[k])/(2.0*e)).collect();
        dd += h*h*(0..3).map(|k| u[k]*u[k]+v[k]*v[k]).sum::<f64>();
        let c = [u[1]*v[2]-u[2]*v[1], u[2]*v[0]-u[0]*v[2], u[0]*v[1]-u[1]*v[0]];
        qq += h*h*c.iter().map(|t| t*t).sum::<f64>();
    } }
    let s = |v: f64, w: f64| 0.5*((PI*PI/w + w*dd/2.0)/v + (2.0*v/15.0)*(PI*PI*dd/(2.0*w) + 3.0*w/8.0*qq));
    println!("map: D = {:.4} (least possible 4 pi = {:.4}), Q = {:.4}; S(1/2,1/2) = {:.4} for linear profiles", dd, 4.0*PI, qq, s(0.5,0.5));
    println!("kind 0 flat, 1 rough, 2 smooth; profile L linear, S smooth; core n/2 x n/2; all lengths in lattice units");
    println!("{:>3} {:>4} {:>6} {:>2} | {:>9} {:>9} | {:>9} {:>9} {:>10} {:>10} | {:>9} {:>9} {:>9}", "n","kind","delta","pr","n2 tau","S(X)","n2 max","S(X'')","S''-S","excess","outside","defect","n2 slow");
    for &smooth in &[false, true] { for &n in &[8usize, 12, 16, 24] {
        let l = Lat { m: n/2 + 3, n };
        let c = Core { a0: 1, a1: 1 + n/2, b0: 1, b1: 1 + n/2 };
        let mut flat = 0.0;
        for &(kind, delta) in &[(0u8, 0.0), (1, 0.1), (1, 1.0), (2, 0.1), (2, 1.0)] {
            let x = make(l, kind, delta, 0x9E3779B97F4A7C15 ^ ((n as u64) << 8) ^ kind as u64);
            let (t0, s0) = stats(l, &x);
            let (w, defect) = insert(l, &x, &c, smooth);
            let (t1, s1) = stats(l, &w);
            if kind == 0 { flat = s1 - s0; }
            let nn = (n*n) as f64;
            println!("{:>3} {:>4} {:>6.2} {:>2} | {:>9.4} {:>9.4} | {:>9.4} {:>9.4} {:>10.4} {:>10.4} | {:>9.1e} {:>9.1e} {:>9.3}",
                n, kind, delta, if smooth {"S"} else {"L"}, nn*t0, s0, nn*t1, s1, s1-s0, s1-s0-flat, check_outside(l,&x,&w,&c), defect, nn*slow(l,&w));
        }
    } }
}
