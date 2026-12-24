// YM-R110xp. An explicit SU(2) link field on the torus (3n,6n;n,n) with the center twist of the
// plane (3,4) and a center vortex through the plane (1,2) ("class b"), and its Wilson action
//   S = sum over plaquettes of (1 - eps_p a0(U_p)).
// The self-dual value is pi^2 = 9.8696 (half an instanton).  Only std is used.
//
// Construction.  z = y3 + i y4 in the small torus (side 1).  f = wp(z)/e1 for the square lattice with
// half periods 1 and i; n(y) in S^2 is its stereographic image.  Translations by the half periods act on n
// as rotations by pi about two orthogonal axes u1, u2, so n obeys the twisted boundary conditions.
// Omega(x2,y) = exp(i theta(x2) n(y).sigma), theta from 0 (x2=0) to pi (x2>=w).
// For 0<=x1<=v the field is s(x1) times the pure gauge field of Omega (in the logarithm of the links);
// after x1=v it is gauge transformed to zero, which puts Omega^{-1} on the links that cross x1=v and a
// stack of plaquettes -1 at (x1=v, x2=6-): the twist of the plane (1,2).
use std::f64::consts::PI;

type Q = [f64; 4];
fn mul(a: Q, b: Q) -> Q {
    [a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3],
     a[0]*b[1]+a[1]*b[0]+a[2]*b[3]-a[3]*b[2],
     a[0]*b[2]-a[1]*b[3]+a[2]*b[0]+a[3]*b[1],
     a[0]*b[3]+a[1]*b[2]-a[2]*b[1]+a[3]*b[0]]
}
fn inv(a: Q) -> Q { [a[0], -a[1], -a[2], -a[3]] }
/// exp(s log a), the short way (a != -1)
fn power(a: Q, s: f64) -> Q {
    let r = (a[1]*a[1]+a[2]*a[2]+a[3]*a[3]).sqrt();
    if r < 1e-300 { return [1.0, 0.0, 0.0, 0.0]; }
    let t = r.atan2(a[0]) * s;
    [t.cos(), t.sin()*a[1]/r, t.sin()*a[2]/r, t.sin()*a[3]/r]
}
#[derive(Clone, Copy)] struct C(f64, f64);
impl C {
    fn add(self, o: C) -> C { C(self.0+o.0, self.1+o.1) }
    fn mul(self, o: C) -> C { C(self.0*o.0-self.1*o.1, self.0*o.1+self.1*o.0) }
    fn inv(self) -> C { let d = self.0*self.0+self.1*self.1; C(self.0/d, -self.1/d) }
}
fn csc2(z: C) -> C { // 1/sin^2 z
    let s = C(z.0.sin()*z.1.cosh(), z.0.cos()*z.1.sinh()); s.mul(s).inv()
}
/// Weierstrass function for the periods 2, 2i
fn wp(z: C) -> C {
    let c = PI*PI/4.0;
    let mut t = C(-1.0/3.0, 0.0);
    for k in -7i32..=7 { t = t.add(csc2(C(PI*z.0/2.0, PI*(z.1-2.0*k as f64)/2.0))); }
    for k in 1..=7 { let s = csc2(C(0.0, PI*k as f64)); t = t.add(C(-2.0*s.0, -2.0*s.1)); }
    C(c*t.0, c*t.1)
}
fn normal(y3: f64, y4: f64, e1: f64) -> [f64; 3] {
    let f = wp(C(y3, y4)); let (a, b) = (f.0/e1, f.1/e1);
    let r = a*a+b*b;
    if !r.is_finite() || r > 1e18 { return [0.0, 0.0, 1.0]; }
    [2.0*a/(r+1.0), 2.0*b/(r+1.0), (r-1.0)/(r+1.0)]
}
struct Shape { v: f64, w: f64, l1: usize, l2: usize }

fn action(n: usize, sh: &Shape, e1: f64) -> (f64, f64) {
    let a = 1.0/n as f64;
    let (n1, n2) = (sh.l1*n, sh.l2*n);
    let mv = (sh.v*n as f64).round() as usize;              // slices 0..=mv carry s = 0..1
    let mw = (sh.w*n as f64).round();
    let h = std::f64::consts::FRAC_1_SQRT_2;
    let g = [[0.0, h, 0.0, h], [0.0, h, 0.0, -h]];           // rotations by pi about u1, u2
    // n(y) on the cell and one site beyond, evaluated half a spacing off the pole of wp
    let m = n+2;
    let mut nn = vec![[0.0; 3]; m*m];
    for i in 0..m { for j in 0..m { nn[i*m+j] = normal((i as f64+0.5)*a, (j as f64+0.5)*a, e1); } }
    let om = |x2: usize, i: usize, j: usize| -> Q {          // Omega at x2 in 0..=n2
        let t = PI*(x2 as f64/mw).min(1.0); let v = nn[i*m+j];
        [t.cos(), t.sin()*v[0], t.sin()*v[1], t.sin()*v[2]]
    };
    let one = [1.0, 0.0, 0.0, 0.0];
    // link in the covering of the small torus (no twist factors), patch and direction
    let link = |x1: usize, x2: usize, i: usize, j: usize, mu: usize| -> Q {
        if mu == 0 { return if x1 == mv { inv(om(x2, i, j)) } else { one }; }
        if x1 > mv { return one; }
        let s = x1 as f64/mv as f64;
        let o = om(x2, i, j);
        let p = match mu { 1 => om(x2+1, i, j), 2 => om(x2, i+1, j), _ => om(x2, i, j+1) };
        power(mul(inv(o), p), s)
    };
    let mut total = 0.0; let mut worst: f64 = 0.0;
    for x1 in 0..n1 { for x2 in 0..n2 { for i in 0..n { for j in 0..n {
        let x = [x1, x2, i, j];
        for mu in 0..4 { for nu in mu+1..4 {
            let step = |d: usize| { let mut y = x; y[d] += 1; if y[0] == n1 { y[0] = 0; } y };
            // the small directions stay in the covering: n(y+1)=R n is built in; x2=n2 is reduced with
            // Omega(6)=-1, Omega(0)=1, i.e. the sign that the stack of the plane (1,2) removes
            let mut sign = 1.0;
            let at = |y: [usize; 4], d: usize, sg: &mut f64| -> Q {
                let mut z = y;
                if z[1] == n2 { z[1] = 0; if d == 0 && z[0] == mv { *sg = -*sg; } }
                link(z[0], z[1], z[2], z[3], d)
            };
            let u = at(x, mu, &mut sign);
            let b = at(step(mu), nu, &mut sign);
            let c = at(step(nu), mu, &mut sign);
            let d = at(x, nu, &mut sign);
            let p = mul(mul(u, b), mul(inv(c), inv(d)));
            let q = 1.0 - sign*p[0];
            total += q; if q > worst { worst = q; }
        }}
    }}}}
    let _ = g;
    (total, worst)
}

fn main() {
    let e1 = wp(C(1.0, 0.0)).0;
    println!("e(1) = {:.10}, e(1+i) = {:.2e}, e(i) = {:.10}", e1, wp(C(1.0, 1.0)).0, wp(C(0.0, 1.0)).0);
    // twisted boundary conditions of n: R1 = pi rotation about (1,0,1)/sqrt2, R2 about (1,0,-1)/sqrt2
    let mut err: f64 = 0.0;
    for k in 0..200 { let (a, b) = (0.013+0.0049*k as f64, 0.37+0.0031*k as f64);
        let v = normal(a, b, e1); let r1 = normal(a+1.0, b, e1); let r2 = normal(a, b+1.0, e1);
        let e = [v[2], -v[1], v[0]]; let f = [-v[2], -v[1], -v[0]];
        for i in 0..3 { err = err.max((r1[i]-e[i]).abs()).max((r2[i]-f[i]).abs()); } }
    println!("largest error of the twisted boundary conditions of n: {:.1e}", err);
    // Dirichlet energy (4 pi for a holomorphic map of degree 2 on the double torus) and int |d3n x d4n|^2
    let m = 1500; let h = 1.0/m as f64; let (mut dir, mut four) = (0.0, 0.0);
    for i in 0..m { for j in 0..m { let (a, b) = ((i as f64+0.5)*h, (j as f64+0.5)*h); let d = 1e-4;
        let p = normal(a+d, b, e1); let q = normal(a-d, b, e1); let r = normal(a, b+d, e1); let s = normal(a, b-d, e1);
        let x: Vec<f64> = (0..3).map(|k| (p[k]-q[k])/(2.0*d)).collect(); let y: Vec<f64> = (0..3).map(|k| (r[k]-s[k])/(2.0*d)).collect();
        let c = [x[1]*y[2]-x[2]*y[1], x[2]*y[0]-x[0]*y[2], x[0]*y[1]-x[1]*y[0]];
        dir += (0..3).map(|k| x[k]*x[k]+y[k]*y[k]).sum::<f64>()*h*h; four += c.iter().map(|t| t*t).sum::<f64>()*h*h; } }
    println!("Dirichlet energy per cell = {:.5} (4 pi = {:.5}), int |d3n x d4n|^2 = {:.4}", dir, 4.0*PI, four);
    // continuum value for linear profiles: S = 1/2 [ (1/v)(pi^2/w + w D/2) + (2v/15)(pi^2 D/(2w) + (3w/8) Q) ]
    let cont = |v: f64, w: f64| 0.5*((PI*PI/w+w*dir/2.0)/v + 2.0*v/15.0*(PI*PI*dir/(2.0*w)+3.0*w/8.0*four));
    let (mut best, mut bv, mut bw) = (f64::MAX, 0.0, 0.0);
    for i in 20..300 { for j in 20..300 { let (v, w) = (i as f64*0.01, j as f64*0.01); let s = cont(v, w); if s < best { best = s; bv = v; bw = w; } } }
    println!("continuum action, linear profiles: minimum {:.4} at v = {:.2}, w = {:.2}; self-dual value pi^2 = {:.4}", best, bv, bw, PI*PI);
    println!("lattice check, box (3n,6n;n,n), v = w = 1.25: value of the formula {:.4}", cont(1.25, 1.25));
    let sh = Shape { v: 1.25, w: 1.25, l1: 3, l2: 6 };
    for n in [4usize, 8, 12, 16] { let (s, q) = action(n, &sh, e1); println!("  n = {:2}: S = {:.5}, largest plaquette 1-eps a0 = {:.4e} (times n^4: {:.2})", n, s, q, q*(n as f64).powi(4)); }
}
