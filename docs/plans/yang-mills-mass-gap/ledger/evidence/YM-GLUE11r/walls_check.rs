//! YM-GLUE11r: second program for the main numbers of YM-GLUE11. Written from `ledger/evidence/YM-GLUE11/registration.md`;
//! no code shared with `ym_glue11_walls.rs`: own lattice, own staples, Creutz heat bath, xoshiro256++.
//!   plaq <L> <iters> <seed>                                   periodic L^4 at beta*, mean half trace of the plaquette
//!   cross <box|per[lateral period, default 8]> <s|h> <source|separator> <tau|theta> <nodes> <iters> <seed>
//!        tau: plaquettes of the changed links get the weight beta (2 tau - 1) (path of the registration)
//!        theta: the changed links themselves are rotated from 1 to -1 through (cos theta, 0, 0, sin theta)
//!   cost <s> <d> <iters> <chains> <seed>                      pinned layer at distance d from the source cell
//!   wall <T|F> <beta> <L> <h> <iters> <seed>                  order parameter Phi^2 of the first layer
use std::f64::consts::PI;
const BS: f64 = 2.3898;
const TH: usize = 4;
type Q = [f64; 4];
fn mul(a: &Q, b: &Q) -> Q { [a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3], a[0]*b[1]+a[1]*b[0]+a[2]*b[3]-a[3]*b[2], a[0]*b[2]-a[1]*b[3]+a[2]*b[0]+a[3]*b[1], a[0]*b[3]+a[1]*b[2]-a[2]*b[1]+a[3]*b[0]] }
fn cj(a: &Q) -> Q { [a[0], -a[1], -a[2], -a[3]] }
fn dot(a: &Q, b: &Q) -> f64 { a[0]*b[0]+a[1]*b[1]+a[2]*b[2]+a[3]*b[3] }
struct Rng([u64; 4]);
impl Rng {
    fn new(seed: u64) -> Rng { let mut z = seed.wrapping_mul(0xA24BAED4963EE407) ^ 0x9FB21C651E98DF25; let mut s = [0u64; 4]; for v in s.iter_mut() { z = z.wrapping_add(0x9E3779B97F4A7C15); let mut x = z; x = (x ^ (x >> 30)).wrapping_mul(0xBF58476D1CE4E5B9); x = (x ^ (x >> 27)).wrapping_mul(0x94D049BB133111EB); *v = x ^ (x >> 31); } Rng(s) }
    fn u(&mut self) -> f64 { let s = &mut self.0; let r = s[0].wrapping_add(s[3]).rotate_left(23).wrapping_add(s[0]); let t = s[1] << 17; s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3]; s[2] ^= t; s[3] = s[3].rotate_left(45); ((r >> 11) as f64 + 0.5)/9007199254740992.0 }
    fn su2(&mut self, x0: f64) -> Q { let r = (1.0-x0*x0).max(0.0).sqrt(); let c = 2.0*self.u()-1.0; let s = (1.0-c*c).sqrt(); let p = 2.0*PI*self.u(); [x0, r*s*p.cos(), r*s*p.sin(), r*c] }
    fn haar(&mut self) -> Q { loop { let x = 2.0*self.u()-1.0; if self.u() < (1.0-x*x).sqrt() { return self.su2(x); } } }
}
struct Sys { d: [usize; 4], per: [bool; 4], up: Vec<[usize; 4]>, dn: Vec<[usize; 4]>, u: Vec<Q>, free: Vec<bool>, c: Vec<f64>, list: Vec<(usize, usize)>, n: usize }
const NO: usize = usize::MAX;
fn plane(m: usize, n: usize) -> usize { let (a, b) = (m.min(n), m.max(n)); [[9, 0, 1, 2], [9, 9, 3, 4], [9, 9, 9, 5], [9, 9, 9, 9]][a][b] }
impl Sys {
    fn new(d: [usize; 4], per: [bool; 4]) -> Sys {
        let n: usize = d.iter().product(); let st = [1, d[0], d[0]*d[1], d[0]*d[1]*d[2]];
        let co = |x: usize, m: usize| x/st[m]%d[m];
        let up = (0..n).map(|x| { let mut r = [NO; 4]; for m in 0..4 { r[m] = if co(x, m)+1 < d[m] { x+st[m] } else if per[m] { x-(d[m]-1)*st[m] } else { NO }; } r }).collect();
        let dn = (0..n).map(|x| { let mut r = [NO; 4]; for m in 0..4 { r[m] = if co(x, m) > 0 { x-st[m] } else if per[m] { x+(d[m]-1)*st[m] } else { NO }; } r }).collect();
        Sys { d, per, up, dn, u: vec![[1.0, 0.0, 0.0, 0.0]; 4*n], free: vec![false; 4*n], c: vec![0.0; 6*n], list: vec![], n }
    }
    fn co(&self, x: usize) -> [usize; 4] { let d = self.d; [x%d[0], x/d[0]%d[1], x/(d[0]*d[1])%d[2], x/(d[0]*d[1]*d[2])] }
    fn exists(&self, x: usize, m: usize) -> bool { self.up[x][m] != NO }
    fn links_of(&self, x: usize, m: usize, n: usize) -> Option<[usize; 4]> { if self.up[x][m] == NO || self.up[x][n] == NO { None } else { Some([4*x+m, 4*self.up[x][m]+n, 4*self.up[x][n]+m, 4*x+n]) } }
    /// Weight 1 for every plaquette with a free link, 0 for the others; list of the free links that exist.
    fn set(&mut self) {
        for x in 0..self.n { for m in 0..4 { for k in m+1..4 { let w = match self.links_of(x, m, k) { Some(l) if l.iter().any(|i| self.free[*i]) => 1.0, _ => 0.0 }; self.c[6*x+plane(m, k)] = w; } } }
        self.list = (0..self.n).flat_map(|x| (0..4).map(move |m| (x, m))).filter(|&(x, m)| self.free[4*x+m] && self.exists(x, m)).collect();
    }
    fn plaq(&self, x: usize, m: usize, n: usize) -> f64 { let l = self.links_of(x, m, n).unwrap(); let a = mul(&self.u[l[0]], &self.u[l[1]]); let b = mul(&self.u[l[3]], &self.u[l[2]]); dot(&a, &b) }
    /// W with sum of c * half trace over the plaquettes of the link = Re(U W).
    fn staple(&self, x: usize, m: usize) -> Q {
        let mut w = [0.0; 4]; let u = &self.u;
        for n in 0..4 { if n == m { continue; }
            if self.up[x][n] != NO { let c = self.c[6*x+plane(m, n)]; if c != 0.0 { let a = mul(&u[4*self.up[x][m]+n], &cj(&u[4*self.up[x][n]+m])); let s = mul(&a, &cj(&u[4*x+n])); for i in 0..4 { w[i] += c*s[i]; } } }
            if self.dn[x][n] != NO { let y = self.dn[x][n]; let c = self.c[6*y+plane(m, n)]; if c != 0.0 { let a = mul(&cj(&u[4*self.up[y][m]+n]), &cj(&u[4*y+m])); let s = mul(&a, &u[4*y+n]); for i in 0..4 { w[i] += c*s[i]; } } }
        } w }
    fn iterate(&mut self, beta: f64, r: &mut Rng) {
        for i in 0..self.list.len() { let (x, m) = self.list[i]; let w = self.staple(x, m); let k = dot(&w, &w).sqrt(); let a = beta*k;
            self.u[4*x+m] = if a < 1e-9 { r.haar() } else { let e = (-2.0*a).exp(); let x0 = loop { let v = r.u(); let y = 1.0+(v+(1.0-v)*e).ln()/a; if r.u() < (1.0-y*y).max(0.0).sqrt() { break y; } }; let v = r.su2(x0); let q = [w[0]/k, -w[1]/k, -w[2]/k, -w[3]/k]; mul(&v, &q) }; }
        for i in 0..self.list.len() { let (x, m) = self.list[i]; let w = self.staple(x, m); let k = dot(&w, &w); if k < 1e-18 { continue; } let wd = cj(&w); let a = mul(&mul(&wd, &cj(&self.u[4*x+m])), &wd); let n = dot(&a, &a).sqrt(); self.u[4*x+m] = [a[0]/n, a[1]/n, a[2]/n, a[3]/n]; }
    }
    fn hot(&mut self, r: &mut Rng) { for i in 0..self.list.len() { let (x, m) = self.list[i]; self.u[4*x+m] = r.haar(); } }
}
fn err(v: &[f64]) -> (f64, f64) { let nb = 20; let s = v.len()/nb; let b: Vec<f64> = (0..nb).map(|i| v[i*s..(i+1)*s].iter().sum::<f64>()/s as f64).collect(); let m = b.iter().sum::<f64>()/nb as f64; (m, (b.iter().map(|x| (x-m).powi(2)).sum::<f64>()/(nb*(nb-1)) as f64).sqrt()) }
fn par<T: Send + 'static>(jobs: Vec<Box<dyn FnOnce() -> T + Send>>) -> Vec<T> {
    let n = jobs.len(); let q = std::sync::Arc::new(std::sync::Mutex::new(jobs.into_iter().enumerate().collect::<Vec<_>>())); let o = std::sync::Arc::new(std::sync::Mutex::new((0..n).map(|_| None).collect::<Vec<Option<T>>>()));
    let h: Vec<_> = (0..TH).map(|_| { let (q, o) = (q.clone(), o.clone()); std::thread::spawn(move || loop { let j = q.lock().unwrap().pop(); let Some((i, f)) = j else { break }; let r = f(); o.lock().unwrap()[i] = Some(r); }) }).collect(); for t in h { t.join().unwrap(); }
    let mut g = o.lock().unwrap(); g.iter_mut().map(|x| x.take().unwrap()).collect() }
fn gl(n: usize) -> Vec<(f64, f64)> { (0..n).map(|i| { let mut x = (PI*(i as f64+0.75)/(n as f64+0.5)).cos(); let mut dp = 1.0; for _ in 0..60 { let (mut a, mut b) = (1.0, x); for k in 2..=n { let c = ((2*k-1) as f64*x*b-(k-1) as f64*a)/k as f64; a = b; b = c; } dp = n as f64*(x*b-a)/(x*x-1.0); x -= b/dp; } (0.5*(1.0-x), 1.0/((1.0-x*x)*dp*dp)) }).collect() }
/// Signs with flux -1 through every plaquette of a layer with coordinates (a, b, c) = (y1, y2, y3).
fn neg(m: usize, y: [usize; 4]) -> bool { match m { 2 => y[1]%2 == 1, 3 => (y[1]+y[2])%2 == 1, _ => false } }
fn cross(form: &str, s: usize, side: &str, path: &str, nodes: usize, iters: usize, seed: u64) {
    let (bx, side_src, theta) = (form == "box", side == "source", path == "theta"); let g = gl(nodes); let lp: usize = if bx { 0 } else { form[3..].parse().unwrap_or(8) }; let mut jobs: Vec<Box<dyn FnOnce() -> Vec<f64> + Send>> = vec![];
    for (i, nd) in g.iter().enumerate() { for other_f in [false, true] { let t = nd.0; jobs.push(Box::new(move || {
        let l = if bx { 3*s } else { lp }; let mut z = Sys::new([s+1, l, l, l], if bx { [false; 4] } else { [false, true, true, true] }); let mut chg = vec![];
        for x in 0..z.n { let y = z.co(x); let lat = (1..4).all(|j| !bx || (y[j] >= 1 && y[j] <= l-2)); let foot = (1..4).all(|j| !bx || (y[j] >= s && y[j] < 2*s));
            for m in 0..4 { z.free[4*x+m] = y[0] >= 1 && y[0] < s && lat; if m == 0 || !z.exists(x, m) || !neg(m, y) { continue; }
                let (src, sep) = (y[0] == 0 && foot, y[0] == s); if (side_src && src) || (!side_src && sep) { chg.push((x, m)); } else if other_f && (src || sep) { z.u[4*x+m] = [-1.0, 0.0, 0.0, 0.0]; } } }
        z.set(); let mut sp = vec![]; for &(x, m) in &chg { for n in 0..4 { if n == m { continue; } if z.up[x][n] != NO && z.c[6*x+plane(m, n)] != 0.0 { sp.push((x, m.min(n), m.max(n))); } if z.dn[x][n] != NO { let y = z.dn[x][n]; if z.c[6*y+plane(m, n)] != 0.0 { sp.push((y, m.min(n), m.max(n))); } } } }
        let dl = [-(PI*t).sin(), 0.0, 0.0, (PI*t).cos()]; if theta { for &(x, m) in &chg { z.u[4*x+m] = [(PI*t).cos(), 0.0, 0.0, (PI*t).sin()]; } } else { for &(x, a, b) in &sp { z.c[6*x+plane(a, b)] = 2.0*t-1.0; } }
        let mut r = Rng::new(seed*1_000_003+(2*i+other_f as usize) as u64+if side_src { 0 } else { 500 }); z.hot(&mut r); let mut v = vec![]; let th = iters/10+200;
        for k in 0..th+iters { z.iterate(BS, &mut r); if k >= th { v.push(if theta { chg.iter().map(|&(x, m)| dot(&cj(&dl), &z.staple(x, m))).sum::<f64>() } else { sp.iter().map(|&(x, a, b)| z.plaq(x, a, b)).sum::<f64>() }); } } v })); } }
    let o = par(jobs); let (mut a, mut e2) = (0.0, 0.0); let mut line = String::new();
    for (i, nd) in g.iter().enumerate() { let ((t, et), (f, ef)) = (err(&o[2*i]), err(&o[2*i+1])); let w = if theta { -PI*nd.1 } else { 2.0*nd.1 }; a += w*(t-f); e2 += w*w*(et*et+ef*ef); line += &format!(" {:.3}:{:.3}", nd.0, t-f); }
    let (d, e) = (BS*a, BS*e2.sqrt()); print!("cross {form} {s} {side} path {path} nodes {nodes} iters {iters}: Delta = {d:.4} +- {e:.4}"); if !bx { print!("  per wall site {:.6} +- {:.6}", d/(lp*lp*lp) as f64, e/(lp*lp*lp) as f64); } println!("\n   difference of the means at the nodes:{line}");
}
fn cost(s: usize, d: usize, iters: usize, chains: usize, seed: u64) {
    let n = s+2*d; let jobs: Vec<Box<dyn FnOnce() -> Vec<f64> + Send>> = (0..2*chains).map(|j| Box::new(move || { let f = j >= chains; let mut z = Sys::new([n; 4], [false; 4]);
        for x in 0..z.n { let y = z.co(x); let inn = y.iter().all(|&c| c >= 1 && c+1 < n); for m in 0..4 { z.free[4*x+m] = inn; if !inn && f && y[..m].iter().sum::<usize>()%2 == 1 { z.u[4*x+m] = [-1.0, 0.0, 0.0, 0.0]; } } }
        z.set(); let ok = |x: usize| x != NO && z.co(x).iter().all(|&c| c >= d && c < d+s); let mut p = vec![]; for x in 0..z.n { for m in 0..4 { for k in m+1..4 { if ok(x) && ok(z.up[x][m]) && ok(z.up[x][k]) { p.push((x, m, k)); } } } }
        let mut r = Rng::new(seed*1_000_003+j as u64); z.hot(&mut r); let th = iters/10+200; let mut v = vec![p.len() as f64]; for k in 0..th+iters { z.iterate(BS, &mut r); if k >= th { v.push(p.iter().map(|&(x, a, b)| z.plaq(x, a, b)).sum::<f64>()); } } v }) as Box<dyn FnOnce() -> Vec<f64> + Send>).collect();
    let o = par(jobs); let q = |sk: usize| { let st = |a: usize| { let v: Vec<f64> = (0..chains).filter(|c| *c != sk).flat_map(|c| o[a*chains+c][1..].to_vec()).collect(); let m = v.iter().sum::<f64>()/v.len() as f64; (m, v.iter().map(|x| (x-m).powi(2)).sum::<f64>()/v.len() as f64) }; let (a, b) = (st(0), st(1)); (a.0-b.0, a.1, b.1, (a.0-b.0).powi(2)/(2.0*(a.1+b.1))) };
    let f = q(usize::MAX); let jk: Vec<f64> = (0..chains).map(|c| q(c).3).collect(); let jm = jk.iter().sum::<f64>()/chains as f64; let e = (jk.iter().map(|x| (x-jm).powi(2)).sum::<f64>()*(chains-1) as f64/chains as f64).sqrt();
    println!("cost s {s} distance {d} iters {iters} chains {chains}: plaquettes {}, m - m' = {:.4}, V = {:.4}, V' = {:.4}, bound {:.5} +- {:.5} (threshold {:.5})", o[0][0], f.0, f.1, f.2, f.3, e, 1.0/79.0);
}
fn wall(f: bool, beta: f64, l: usize, h: usize, iters: usize, seed: u64) {
    let jobs: Vec<Box<dyn FnOnce() -> Vec<f64> + Send>> = (0..4u64).map(|j| Box::new(move || { let mut z = Sys::new([h+1, l, l, l], [false, true, true, true]); let mut ly = vec![];
        for x in 0..z.n { let y = z.co(x); for m in 0..4 { z.free[4*x+m] = y[0] >= 1; if y[0] == 0 && f && m > 0 && neg(m, y) { z.u[4*x+m] = [-1.0, 0.0, 0.0, 0.0]; } if y[0] == 1 && m > 0 { ly.push((4*x+m, 3*(4*(y[1]%2)+2*(y[2]%2)+y[3]%2)+m-1, if f && neg(m, y) { -1.0 } else { 1.0 })); } } }
        z.set(); let mut r = Rng::new(seed*1_000_003+j); z.hot(&mut r); let th = iters/5+300; let mut v = vec![]; for k in 0..th+iters { let b = if k < th/2 { beta*(0.5+k as f64/th as f64) } else { beta }; z.iterate(b, &mut r); if k >= th { let mut m = [[0.0; 3]; 24]; for &(i, c, s) in &ly { for a in 0..3 { m[c][a] += s*z.u[i][a+1]; } } v.push(m.iter().flatten().map(|x| x*x).sum::<f64>()/24.0/((l*l*l/8) as f64).powi(2)); } } v }) as Box<dyn FnOnce() -> Vec<f64> + Send>).collect();
    let o = par(jobs).concat(); let (m, e) = err(&o); println!("wall {} beta {beta} L {l} h {h} iters {iters}: Phi^2 = {m:.6} +- {e:.6}, times L^3/8 = {:.4}", if f { "F" } else { "T" }, m*(l*l*l/8) as f64);
}
fn main() { let a: Vec<String> = std::env::args().skip(1).collect(); let n = |i: usize| a[i].parse::<usize>().unwrap(); let t0 = std::time::Instant::now();
    match a[0].as_str() {
        "plaq" => { let (l, it, sd) = (n(1), n(2), n(3) as u64); let o = par((0..4u64).map(|j| Box::new(move || { let mut z = Sys::new([l; 4], [true; 4]); z.free.iter_mut().for_each(|f| *f = true); z.set(); let mut r = Rng::new(sd*1_000_003+j); z.hot(&mut r); let mut v = vec![]; for k in 0..300+it { z.iterate(BS, &mut r); if k >= 300 { let mut s = 0.0; for x in 0..z.n { for m in 0..4 { for q in m+1..4 { s += z.plaq(x, m, q); } } } v.push(s/(6*z.n) as f64); } } v }) as Box<dyn FnOnce() -> Vec<f64> + Send>).collect()).concat(); let (m, e) = err(&o); println!("plaq L {l} iters {it}: {m:.6} +- {e:.6}"); let _ = Sys::new([2; 4], [true; 4]).per; }
        "cross" => cross(&a[1], n(2), &a[3], &a[4], n(5), n(6), n(7) as u64),
        "cost" => cost(n(1), n(2), n(3), n(4), n(5) as u64),
        "wall" => wall(a[1] == "F", a[2].parse().unwrap(), n(3), n(4), n(5), n(6) as u64),
        _ => panic!("see the head of the file") }
    println!("   {:.0} s", t0.elapsed().as_secs_f64()); }
