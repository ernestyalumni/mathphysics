//! Numbers for the gluing question of the YM-N38ja audit (reviewer claude-opus55-n38ja-rev).
//!
//! 1. the N38g quantity e on one corner: numerical supremum of the truncated ratio, and a direct Monte Carlo
//!    evaluation from the definition of the Wilson kernel, closed and with an open frame on a shared edge;
//! 2. the response of one corner to a second corner that shares a radial edge, and to the 24 exterior faces
//!    that a corner of the cubic lattice carries, modelled as independent attached plaquettes;
//! 3. the infrared bound for the site frames between two flat slices;
//! 4. the Gaussian limit on an open box; 5. the split angles that YM-R552bi would need.
//!
//! Double precision. Nothing here is a directed enclosure. Usage: binary EVIDENCE_DIRECTORY
use std::f64::consts::PI;
use std::fs;

const BETA: f64 = 11949.0 / 5000.0;
type Quat = [f64; 4];
fn qmul(a: &Quat, b: &Quat) -> Quat {
    [a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3], a[0] * b[1] + a[1] * b[0] + a[2] * b[3] - a[3] * b[2],
     a[0] * b[2] - a[1] * b[3] + a[2] * b[0] + a[3] * b[1], a[0] * b[3] + a[1] * b[2] - a[2] * b[1] + a[3] * b[0]]
}
fn conj(a: &Quat) -> Quat { [a[0], -a[1], -a[2], -a[3]] }
struct Rng(u64);
impl Rng {
    fn u(&mut self) -> f64 { self.0 ^= self.0 << 13; self.0 ^= self.0 >> 7; self.0 ^= self.0 << 17; (self.0 >> 11) as f64 / 9007199254740992.0 }
    fn normal(&mut self) -> f64 { (-2.0 * (1.0 - self.u()).ln()).sqrt() * (2.0 * PI * self.u()).cos() }
    fn haar(&mut self) -> Quat { let v = [self.normal(), self.normal(), self.normal(), self.normal()]; let n = v.iter().map(|x| x * x).sum::<f64>().sqrt(); [v[0] / n, v[1] / n, v[2] / n, v[3] / n] }
    /// Density exp(b q0)/Z(b) relative to Haar, by rejection from Haar.
    fn tilted(&mut self, b: f64) -> Quat { loop { let q = self.haar(); if self.u() < (b * (q[0] - 1.0)).exp() { return q; } } }
}
fn zeta(n: usize, b: f64) -> f64 {
    let x = b / 2.0; let mut t = 1.0; for k in 1..=n { t *= x / k as f64; } t /= (n + 1) as f64;
    let mut s = 0.0; for k in 0..70 { s += t; t *= x * x / ((k + 1) as f64 * (k + n + 2) as f64); } s
}
fn diameter(e: f64) -> f64 { if e >= 1.0 { f64::INFINITY } else { ((e * (1.0 + e)).sqrt() + e) / (1.0 - e) } }

struct Corner { labels: Vec<[usize; 6]>, norm: Vec<f64>, terms: Vec<Vec<([u8; 12], f64)>>, gram: Vec<Vec<f64>> }
impl Corner {
    fn load(dir: &str) -> Corner {
        let rat = |s: &str| match s.split_once('/') { Some((a, b)) => a.parse::<f64>().unwrap() / b.parse::<f64>().unwrap(), None => s.parse().unwrap() };
        let mut labels = Vec::new(); let mut norm = Vec::new();
        for l in fs::read_to_string(format!("{dir}/YM-N38e/states.csv")).unwrap().lines().skip(1) {
            let f: Vec<&str> = l.split(',').collect(); let v: Vec<usize> = f[1].chars().map(|c| c.to_digit(10).unwrap() as usize).collect();
            labels.push([v[0], v[1], v[2], v[3], v[4], v[5]]); norm.push(rat(f[2]));
        }
        let mut terms = vec![Vec::new(); 47];
        for l in fs::read_to_string(format!("{dir}/YM-N38e/features.csv")).unwrap().lines().skip(1) {
            let f: Vec<&str> = l.split(',').collect(); let mut e = [0u8; 12]; for (i, c) in f[1].chars().enumerate() { e[i] = c.to_digit(16).unwrap() as u8; }
            terms[f[0].parse::<usize>().unwrap()].push((e, f[2].parse().unwrap()));
        }
        let mut gram = vec![vec![0.0; 47]; 47];
        for l in fs::read_to_string(format!("{dir}/YM-N39d/gram.csv")).unwrap().lines().skip(1) {
            let f: Vec<&str> = l.split(',').collect(); if f[0] != "11949/5000" { continue; }
            let (i, j): (usize, usize) = (f[1].parse().unwrap(), f[2].parse().unwrap()); let v = rat(f[3]); gram[i][j] = v; gram[j][i] = v;
        }
        Corner { labels, norm, terms, gram }
    }
    fn features(&self, x: &[Quat; 3]) -> Vec<f64> {
        let mut p = [[1.0; 3]; 12];
        for i in 0..12 { let v = x[i / 4][i % 4]; p[i][1] = v; p[i][2] = v * v; }
        self.terms.iter().map(|t| t.iter().map(|(e, c)| { let mut v = *c; for i in 0..12 { v *= p[i][e[i] as usize]; } v }).sum()).collect()
    }
    /// Coefficients C_i/N_i for link eigenvalues given per reduced edge (rim entries are for the two-link path).
    fn coefficients(&self, edge: &[[f64; 3]; 6]) -> Vec<f64> { (0..47).map(|i| (0..6).map(|e| edge[e][self.labels[i][e]]).product::<f64>() / self.norm[i]).collect() }
    fn row(&self, c: &[f64], f: &[f64]) -> (f64, f64) {
        let v: Vec<f64> = (0..47).map(|i| c[i] * f[i]).collect();
        let u: f64 = (0..47).map(|i| v[i] * self.gram[0][i]).sum();
        let mut s = 0.0; for i in 0..47 { let mut r = 0.0; for j in 0..47 { r += self.gram[i][j] * v[j]; } s += r * v[i]; }
        (u, s - u * u)
    }
}
fn mask(m: usize) -> [Quat; 3] { let s = |k: usize| [if m >> k & 1 == 1 { -1.0 } else { 1.0 }, 0.0, 0.0, 0.0]; [s(0), s(1), s(2)] }

fn main() {
    let dir = std::env::args().nth(1).expect("evidence directory");
    let corner = Corner::load(&dir);
    let a: Vec<f64> = (0..40).map(|n| zeta(n, BETA) / zeta(0, BETA)).collect();
    let plain: [[f64; 3]; 6] = std::array::from_fn(|e| std::array::from_fn(|n| if e < 3 { a[n] } else { a[n] * a[n] }));
    let base = corner.coefficients(&plain);
    let mut rng = Rng(0x2545F4914F6CDD1D);

    println!("== 1. the row quantity on one corner");
    let ratio = |x: &[Quat; 3]| { let (u, v) = corner.row(&base, &corner.features(x)); v / (u * u) };
    let mut best = (0.0, mask(0));
    for m in 0..8 { let x = mask(m); let r = ratio(&x); println!("   mask {m}: V/u^2 = {r:.6}"); if r > best.0 { best = (r, x); } }
    for start in 0..40 {
        let mut x: [Quat; 3] = if start < 8 { mask(start) } else { [rng.haar(), rng.haar(), rng.haar()] };
        let mut value = ratio(&x); let mut step = 0.5;
        while step > 1e-5 {
            let mut improved = false;
            for _ in 0..60 {
                let mut y = x; for q in y.iter_mut() { for c in q.iter_mut() { *c += step * rng.normal(); } let n = q.iter().map(|t| t * t).sum::<f64>().sqrt(); for c in q.iter_mut() { *c /= n; } }
                let r = ratio(&y); if r > value { value = r; x = y; improved = true; }
            }
            if !improved { step *= 0.6; }
        }
        if value > best.0 { best = (value, x); }
    }
    let e_num = best.0;
    println!("   numerical supremum of V/u^2: {e_num:.6} at {:.4?}", best.1);
    println!("   v(e) there {:.6}; with the tail 0.007116 charged to mean and deviation e <= {:.6}, v = {:.6}", diameter(e_num),
        { let (u, v) = corner.row(&base, &corner.features(&best.1)); ((v.sqrt() + 0.007116) / (u - 0.007116)).powi(2) }, { let (u, v) = corner.row(&base, &corner.features(&best.1)); diameter(((v.sqrt() + 0.007116) / (u - 0.007116)).powi(2)) });
    println!("   corners allowed by (1+e)^n - 1 <= 1/8 at that value: n <= {:.3}", (1.125f64).ln() / (1.0 + e_num).ln());
    println!("   at beta_s = 0 with e >= .044757: n <= {:.3}; (1.044757)^3 - 1 = {:.6}", (1.125f64).ln() / (1.044757f64).ln(), 1.044757f64.powi(3) - 1.0);

    // Direct Monte Carlo from the definition. Frames g1 = 1 (end of the shared edge), g0, g2, g3; radial links equal one.
    let zb = zeta(0, BETA);
    let k2 = |g: f64| zeta(0, BETA * (2.0 + 2.0 * g).max(0.0).sqrt()) / (zb * zb);
    let grid: Vec<f64> = (0..=4000).map(|i| k2(-1.0 + i as f64 / 2000.0)).collect();
    let k2t = |g: f64| { let t = ((g + 1.0) * 2000.0).clamp(0.0, 3999.999); let i = t as usize; grid[i] + (t - i as f64) * (grid[i + 1] - grid[i]) };
    let rows_only = std::env::args().nth(2).as_deref() == Some("rows"); // registered run 2: more rows, fewer samples
    let samples = if rows_only { 1_000_000usize } else { 3_000_000 }; let batches = 30;
    let fixture_d: [Quat; 3] = [[0.0, 1.0, 0.0, 0.0], [0.0, 0.0, 1.0, 0.0], [0.0, 0.0, 0.0, 1.0]];
    let fixture_c: [Quat; 3] = [[0.0, 1.0, 0.0, 0.0], [0.0, 1.0, 0.0, 0.0], [1.0, 0.0, 0.0, 0.0]];
    let mut rows = vec![("mask 0", mask(0)), ("mask 7", mask(7)), ("maximizer", best.1), ("i,j,k", fixture_d), ("i,i,1", fixture_c)];
    if rows_only {
        let angle = |t: f64| -> Quat { [t.cos(), t.sin(), 0.0, 0.0] };
        let (o, i, m, j) = (angle(0.0), angle(PI / 2.0), angle(PI), [0.0, 0.0, 1.0, 0.0]);
        let (c, d, ic) = (angle(PI / 4.0), angle(3.0 * PI / 4.0), angle(-PI / 2.0));
        rows = vec![("1,1,1", [o, o, o]), ("i,1,1", [i, o, o]), ("1,1,i", [o, o, i]), ("i,1,i", [i, o, i]), ("i,1,-i", [i, o, ic]), ("i,i,1", [i, i, o]), ("i,i,i", [i, i, i]), ("i,i,-1", [i, i, m]),
            ("i,-i,1", [i, ic, o]), ("i,j,1", [i, j, o]), ("-1,-1,1", [m, m, o]), ("45,45,0", [c, c, o]), ("67,67,0", [angle(3.0 * PI / 8.0), angle(3.0 * PI / 8.0), o]), ("112,112,0", [angle(5.0 * PI / 8.0), angle(5.0 * PI / 8.0), o]), ("135,135,0", [d, d, o]), ("i,-1,1", [i, m, o])];
    }
    for (name, x) in rows {
        let mut acc = vec![[0.0f64; 3]; batches];
        for s in 0..samples {
            let y = [rng.tilted(BETA), rng.tilted(BETA), rng.tilted(BETA)];
            let h = rng.haar();
            let mut density = |y: &[Quat; 3]| {
                let g0 = rng.tilted(BETA); let (n2, n3) = (rng.tilted(BETA), rng.tilted(BETA));
                let g = [[1.0, 0.0, 0.0, 0.0], qmul(&n2, &g0), qmul(&n3, &g0)]; // vertices 1, 2, 3
                let mut p = 1.0;
                for (c, (i, j)) in [(0usize, 1usize), (0, 2), (1, 2)].iter().enumerate() {
                    // path matrix is the inverse of the chord quaternion
                    let r = qmul(&qmul(&x[c], &g[*i]), &qmul(&conj(&y[c]), &conj(&g[*j])));
                    p *= k2t(r[0]);
                }
                p
            };
            let y2: [Quat; 3] = std::array::from_fn(|c| qmul(&qmul(&h, &y[c]), &conj(&h)));
            let (p, open, closed) = (density(&y), density(&y), density(&y2));
            let b = &mut acc[s % batches]; b[0] += (p + open + closed) / 3.0; b[1] += p * open; b[2] += p * closed;
        }
        let n = (samples / batches) as f64;
        let stat = |f: &dyn Fn(&[f64; 3]) -> f64| { let v: Vec<f64> = acc.iter().map(|b| f(&[b[0] / n, b[1] / n, b[2] / n])).collect(); let m = v.iter().sum::<f64>() / batches as f64; (m, (v.iter().map(|t| (t - m).powi(2)).sum::<f64>() / (batches * (batches - 1)) as f64).sqrt()) };
        let (mu, dmu) = stat(&|b| b[0]); let (eo, deo) = stat(&|b| b[1] / (b[0] * b[0]) - 1.0); let (ec, dec) = stat(&|b| b[2] / (b[0] * b[0]) - 1.0);
        let (u, v) = corner.row(&base, &corner.features(&x));
        println!("   x = {name}: mean {mu:.5}({dmu:.5}) vs 47 states {u:.5}; closed e {ec:.5}({dec:.5}) vs {:.5}; open-frame e {eo:.5}({deo:.5})", v / (u * u));
    }

    if rows_only { return; }
    println!("== 2. response of a corner to its neighbors (reference profile F = 1 unless stated)");
    let nodes = 4000; let theta: Vec<f64> = (0..nodes).map(|i| PI * (i as f64 + 0.5) / nodes as f64).collect();
    let chi = |n: usize, t: f64| ((n + 1) as f64 * t).sin() / t.sin();
    // link eigenvalues for the class function k(r) W(r)
    let link = |w: &dyn Fn(f64) -> f64| -> [f64; 3] {
        let mut m = [0.0; 3];
        for &t in &theta { let d = t.sin().powi(2) * (BETA * t.cos()).exp() * w(t); for n in 0..3 { m[n] += d * chi(n, t); } }
        [1.0, m[1] / (2.0 * m[0]), m[2] / (3.0 * m[0])]
    };
    let k4 = |t: f64| (0..30).map(|n| (n + 1) as f64 * a[n].powi(4) * chi(n, t)).sum::<f64>();
    // corner B seen through its radial link 01, for central ancestors
    let response = |m: usize| -> [f64; 3] {
        let f = corner.features(&mask(m)); let mut w = [0.0; 3];
        for i in 0..47 { let n = corner.labels[i][0]; w[n] += base[i] / a[n] * f[i] * corner.gram[0][i] / (n + 1) as f64; }
        w
    };
    for m in [0usize, 7] { let w = response(m); println!("   response of the second corner, ancestor mask {m}: {:.6} {:.6} {:.6}", w[0], w[1], w[2]); }
    let count = 60_000; let ys: Vec<Vec<f64>> = (0..count).map(|_| corner.features(&[rng.tilted(BETA), rng.tilted(BETA), rng.tilted(BETA)])).collect();
    let mut ancestors: Vec<[Quat; 3]> = (0..8).map(mask).collect(); ancestors.push(best.1); ancestors.push(fixture_d); ancestors.push(fixture_c);
    for _ in 0..9 { ancestors.push([rng.haar(), rng.haar(), rng.haar()]); }
    let profiles: Vec<Vec<f64>> = std::iter::once(vec![1.0; count]).chain([0usize, 7, 1, 3].iter().map(|&m| { let f = corner.features(&mask(m)); ys.iter().map(|y| (0..47).map(|i| base[i] * f[i] * y[i]).sum::<f64>()).collect() })).collect();
    // law of y for ancestor x, edge data, profile: list of probability weights
    let law = |c: &[f64], x: &[Quat; 3], p: &[f64]| -> Vec<f64> { let f = corner.features(x); let v: Vec<f64> = ys.iter().zip(p).map(|(y, q)| q * (0..47).map(|i| c[i] * f[i] * y[i]).sum::<f64>()).collect(); let s: f64 = v.iter().sum(); v.iter().map(|t| t / s).collect() };
    let tv = |a: &[f64], b: &[f64]| 0.5 * a.iter().zip(b).map(|(x, y)| (x - y).abs()).sum::<f64>();
    let mut own = 0.0f64;
    for p in &profiles { let l: Vec<Vec<f64>> = ancestors.iter().map(|x| law(&base, x, p)).collect(); for i in 0..l.len() { for j in 0..i { own = own.max(tv(&l[i], &l[j])); } } }
    println!("   largest row distance found on the isolated corner (20 ancestors, 5 profiles): {own:.5}; certified ceiling .57069");
    let with = |radial: [[f64; 3]; 3], rim: [f64; 3]| -> Vec<f64> { let e: [[f64; 3]; 6] = std::array::from_fn(|i| if i < 3 { radial[i] } else { [1.0, rim[1] * rim[1], rim[2] * rim[2]] }); corner.coefficients(&e) };
    let bare = link(&|_| 1.0); println!("   bare link eigenvalues {:.8} {:.8} (series {:.8} {:.8})", bare[1], bare[2], a[1], a[2]);
    let influence = |c1: &[f64], c2: &[f64]| { let mut top = 0.0f64; for p in &profiles { for x in &ancestors { top = top.max(tv(&law(c1, x, p), &law(c2, x, p))); } } top };
    let mut pair = 0.0f64; let mut total_pair = 0.0f64;
    let couplings: Vec<Vec<f64>> = (0..8).map(|m| { let w = response(m); let l = link(&|t| w[0] + w[1] * chi(1, t) + w[2] * chi(2, t)); if m == 0 || m == 7 { println!("   shared link with ancestor mask {m}: {:.6} {:.6}", l[1], l[2]); } with([l, bare, bare], bare) }).collect();
    for i in 0..8 { for j in 0..i { pair = pair.max(influence(&couplings[i], &couplings[j])); } }
    for p in &profiles { for c1 in [&couplings[0], &couplings[7]] { for c2 in [&couplings[0], &couplings[7]] { for x in &ancestors { let l = law(c1, x, p); for y in &ancestors { total_pair = total_pair.max(tv(&l, &law(c2, y, p))); } } } } }
    println!("   two corners sharing one radial edge: off-diagonal influence >= {pair:.5}; row distance under a change of both >= {total_pair:.5}");
    let feather = |n: i32, s: f64| link(&move |t: f64| { let u = if s > 0.0 { t } else { PI - t }; k4(u).powi(n) });
    let (rp, rm, tp, tm) = (feather(2, 1.0), feather(2, -1.0), feather(3, 1.0), feather(3, -1.0));
    println!("   attached plaquettes: radial link {:.5}/{:.5}, rim link {:.5}/{:.5} for ancestors +/-", rp[1], rm[1], tp[1], tm[1]);
    let all = influence(&with([rp; 3], tp), &with([rm; 3], tm));
    // one plaquette at a time, the others at + or at -
    let mixed = |plus: i32, minus: i32| link(&move |t: f64| k4(t).powi(plus) * k4(PI - t).powi(minus));
    let mut radial_one = 0.0f64; let mut rim_one = 0.0f64;
    for others in [1.0, -1.0] {
        let (r, m) = if others > 0.0 { (rp, tp) } else { (rm, tm) };
        let (r1, r2) = if others > 0.0 { (mixed(2, 0), mixed(1, 1)) } else { (mixed(1, 1), mixed(0, 2)) };
        radial_one = radial_one.max(influence(&with([r1, r, r], m), &with([r2, r, r], m)));
        let (t1, t2) = if others > 0.0 { (mixed(3, 0), mixed(2, 1)) } else { (mixed(1, 2), mixed(0, 3)) };
        let path = |t: [f64; 3]| -> Vec<f64> { let e: [[f64; 3]; 6] = std::array::from_fn(|i| if i < 3 { r } else if i == 3 { [1.0, m[1] * t[1], m[2] * t[2]] } else { [1.0, m[1] * m[1], m[2] * m[2]] }); corner.coefficients(&e) };
        rim_one = rim_one.max(influence(&path(t1), &path(t2)));
    }
    let sum = 6.0 * radial_one + 18.0 * rim_one;
    println!("   lattice corner with 24 exterior plaquettes: all flipped {all:.5}; one radial {radial_one:.5}, one rim {rim_one:.5}, sum {sum:.5}");
    let mut whole = 0.0f64;
    let ends = [with([rp; 3], tp), with([rm; 3], tm)];
    for p in &profiles { let l: Vec<Vec<f64>> = ends.iter().flat_map(|c| ancestors.iter().map(move |x| (c, x))).map(|(c, x)| law(c, x, p)).collect(); for i in 0..l.len() { for j in 0..i { whole = whole.max(tv(&l[i], &l[j])); } } }
    println!("   row distance of that corner under a change of everything >= {whole:.5}");
    println!("   budgets with the certified .57069: q = 1/2 leaves {:.5}, q = .483 leaves {:.7}, q -> 1 leaves {:.5}", (1.0f64 / 3.0).sqrt() - 0.57069, (0.483f64 / 1.483).sqrt() - 0.57069, 0.5f64.sqrt() - 0.57069);

    println!("== 3. site frames between two flat slices at stride one");
    let watson = { // integral of 1/(2 sum(1-cos p)) over the three-torus = (1/2) int_0^inf e^{-3t} I_0(t)^3 dt
        let i0e = |t: f64| { let n = 400; (0..n).map(|i| (t * ((PI * (i as f64 + 0.5) / n as f64).cos() - 1.0)).exp()).sum::<f64>() / n as f64 };
        let mut s = 0.0; let n = 40000; let umax = 60.0f64; // t = u^2
        for i in 0..n { let u = umax * (i as f64 + 0.5) / n as f64; s += 2.0 * u * i0e(u * u).powi(3) * umax / n as f64; }
        0.5 * (s + 2.0 / (umax * (2.0 * PI).powf(1.5))) };
    println!("   lattice Green constant {watson:.6}; order for beta_t > {:.5}; at 2.3898 squared magnetization >= {:.5}", 4.0 * watson, 1.0 - 4.0 * watson / BETA);
    let binom = [1.0, 6.0, 15.0, 20.0, 15.0, 6.0, 1.0]; let s4: f64 = (1..7).map(|k| binom[k] / (2.0 * k as f64)).sum::<f64>() / 64.0;
    println!("   side-four torus: sum {s4:.7} (1517/7680 = {:.7}); squared magnetization >= {:.5}", 1517.0 / 7680.0, 1.0 - 4.0 * s4 / BETA);

    println!("== 4. Gaussian limit");
    for q in [0.5f64, 0.483] {
        let lam = |x: f64| x.sqrt() + 1.0 / x.sqrt() - 2.0;
        let bound = |l: f64| (2..400).find(|&n| 4.0 * (1.0 - (PI / n as f64).cos()) < l).unwrap();
        println!("   q = {q}: gap needed {:.5}; curl eigenvalue needed {:.6} (one mode), {:.6} (color singlet pair); first open box that fails: {} and {} sites per side", 0.5 * (1.0 / q).ln(), lam(q), lam(q.sqrt()), bound(lam(q)), bound(lam(q.sqrt())));
    }
    println!("   corner: least curl eigenvalue 2, cosh w = 2, exp(-2w) = {:.6}, exp(-4w) = {:.6}", (2.0 - 3f64.sqrt()).powi(2), (2.0 - 3f64.sqrt()).powi(4));
    let n = 26usize; // explicit coexact form on the open box of n sites per side, constant in the third direction
    let k = PI / n as f64; let (sn, cs) = (|x: usize| (k * (x + 1) as f64).sin(), |x: usize| (k * (x as f64 + 0.5)).cos());
    let ax = |x: usize, y: usize| if x + 1 < n { sn(x) * cs(y) } else { 0.0 }; let ay = |x: usize, y: usize| if y + 1 < n { -cs(x) * sn(y) } else { 0.0 };
    let (mut num, mut den, mut div) = (0.0, 0.0, 0.0f64);
    for x in 0..n { for y in 0..n {
        den += ax(x, y).powi(2) + ay(x, y).powi(2);
        if x + 1 < n && y + 1 < n { num += (ax(x, y) + ay(x + 1, y) - ax(x, y + 1) - ay(x, y)).powi(2); }
        let d = ax(x, y) - if x > 0 { ax(x - 1, y) } else { 0.0 } + ay(x, y) - if y > 0 { ay(x, y - 1) } else { 0.0 }; div = div.max(d.abs());
    } }
    println!("   box with 26 sites: Rayleigh quotient {:.7} vs 4(1-cos(pi/26)) = {:.7}, largest divergence {div:.1e}", num / den, 4.0 * (1.0 - k.cos()));
    let w = (1.0 + num / den / 2.0).acosh();
    for q in [0.5, 0.483] { for half in 2..400 { // pin at 0 and P = 2 half; terminal at t = half
        let (p, t) = (2.0 * half as f64, half as f64);
        let c2 = |s: f64| (w * s).sinh() * (w * (p - t)).sinh() / ((w * t).sinh() * (w * (p - s)).sinh());
        let left = (1.0 + q) * c2(t - 1.0).powi(2) - c2(t - 2.0).powi(2);
        if left > q { println!("   singlet pair, q = {q}: the comparison first fails at period {p}, terminal {t}: left side {left:.6}"); break; }
    } }

    println!("== 5. YM-R552bi thresholds");
    println!("   common angle < {:.6}; with temporal angle .57069 the spatial angle must be < {:.6}", 1.0 - 0.5f64.sqrt(), 1.0 - (1.0 / (4.0 * (1.0 - 0.57069f64))).cbrt());
    let gate = |r: f64| { let t = PI / (r + 1.0); let c = t.cos(); let kappa = (2.0 / (t / 2.0).tan().powi(2) / (r * (r + 1.0))).powi(4); let s2 = 2.0 * (t / 2.0).sin().powi(2); /* 1-c */
        let b = s2 * (1.0 + c + c * c) + 8.0 * c * s2 * (1.0 + c) + 24.0 * c * c * s2 + 16.0 * c.powi(3) * s2; b / kappa };
    for (name, rs) in [("0", 0.0), (".1", 0.1), (".15", 0.15)] {
        let first = (1..200).find(|&m| (1.0f64 - 0.57069).powi(m) * (1.0f64 - rs).powi(3 * m) > gate(2f64.powi(m)));
        println!("   temporal angle .57069, spatial angle {name}: first dyadic patch side 2^m that passes the gate, m = {first:?}");
    }
    println!("   patch constant needed for side 2..8: {:?}", (2..9).map(|r| (gate(r as f64) * 1000.0).round() / 1000.0).collect::<Vec<_>>());
}
