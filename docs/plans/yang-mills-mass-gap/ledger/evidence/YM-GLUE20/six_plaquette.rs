// YM-GLUE20: the good set "sum of the six plaquette actions at a link <= 1" at beta = 11949/5000. See registration.md.
// Part 1: one-link integral. Part 2: heat bath on the links with both ends in {0..5}^4, pins 1 except one link U.
// Quaternion (q0, q1, q2, q3) stands for q0 + i (q . sigma).
// Build: rustc -O -C target-cpu=native six_plaquette.rs ; run: ./six_plaquette <sweeps per chain> <threads>
use std::f64::consts::PI;
type Q = [f64; 4];
const BETA: f64 = 11949.0 / 5000.0;
const N: usize = 8; // coordinates -1..6 stored as 0..7
const V: usize = N * N * N * N;
const ST: [usize; 4] = [1, N, N * N, N * N * N];

fn mul(a: &Q, b: &Q) -> Q {
    // (a0 + i a.s)(b0 + i b.s) = a0 b0 - a.b + i (a0 b + b0 a - a x b).s
    [a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3],
     a[0] * b[1] + b[0] * a[1] - (a[2] * b[3] - a[3] * b[2]),
     a[0] * b[2] + b[0] * a[2] - (a[3] * b[1] - a[1] * b[3]),
     a[0] * b[3] + b[0] * a[3] - (a[1] * b[2] - a[2] * b[1])]
}
fn inv(a: &Q) -> Q { [a[0], -a[1], -a[2], -a[3]] }

struct Rng([u64; 4]);
impl Rng {
    fn new(seed: u64) -> Rng {
        let mut z = seed;
        let mut s = [0u64; 4];
        for v in s.iter_mut() { z = z.wrapping_add(0x9E3779B97F4A7C15); let mut x = z; x = (x ^ (x >> 30)).wrapping_mul(0xBF58476D1CE4E5B9); x = (x ^ (x >> 27)).wrapping_mul(0x94D049BB133111EB); *v = x ^ (x >> 31); }
        Rng(s)
    }
    fn next(&mut self) -> u64 {
        let s = &mut self.0;
        let r = (s[0].wrapping_add(s[3])).rotate_left(23).wrapping_add(s[0]);
        let t = s[1] << 17;
        s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3]; s[2] ^= t; s[3] = s[3].rotate_left(45);
        r
    }
    fn u(&mut self) -> f64 { ((self.next() >> 11) as f64 + 0.5) / 9007199254740992.0 }
}

fn draw(a: f64, r: &mut Rng) -> Q {
    // density exp(a x0) with respect to Haar measure (Kennedy-Pendleton)
    let x0 = loop {
        let c = (2.0 * PI * r.u()).cos();
        let d = -(r.u().ln() + c * c * r.u().ln()) / a;
        let w = r.u();
        if w * w <= 1.0 - 0.5 * d { break 1.0 - d; }
    };
    let s = (1.0 - x0 * x0).max(0.0).sqrt();
    let c = 2.0 * r.u() - 1.0;
    let p = 2.0 * PI * r.u();
    let t = (1.0 - c * c).sqrt();
    [x0, s * t * p.cos(), s * t * p.sin(), s * c]
}

fn site(c: [usize; 4]) -> usize { c[0] + N * (c[1] + N * (c[2] + N * c[3])) }

struct Chain { u: Vec<Q>, dynamic: Vec<(usize, usize)> }

fn setup(alpha: f64) -> Chain {
    let u = vec![[1.0, 0.0, 0.0, 0.0]; 4 * V];
    let mut dynamic = Vec::new();
    let inside = |x: usize| (1..=6).contains(&x);
    for s in 0..V {
        let c = [s % N, (s / N) % N, (s / (N * N)) % N, s / (N * N * N)];
        if !c.iter().all(|&x| inside(x)) { continue; }
        for i in 0..4 { if inside(c[i] + 1) { dynamic.push((s, i)); } }
    }
    let mut ch = Chain { u, dynamic };
    ch.u[4 * site([7, 3, 3, 3]) + 1] = [alpha.cos(), 0.0, 0.0, alpha.sin()]; // the pin l from (6,2,2,2) in direction 1
    ch
}

fn staple(u: &[Q], s: usize, i: usize) -> Q {
    let mut t = [0.0; 4];
    for j in 0..4 {
        if j == i { continue; }
        let a = mul(&mul(&u[4 * (s + ST[i]) + j], &inv(&u[4 * (s + ST[j]) + i])), &inv(&u[4 * s + j]));
        let d = s - ST[j];
        let b = mul(&mul(&inv(&u[4 * (d + ST[i]) + j]), &inv(&u[4 * d + i])), &u[4 * d + j]);
        for k in 0..4 { t[k] += a[k] + b[k]; }
    }
    t
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.get(1).map_or(false, |x| x == "check") { check(args[2].parse().unwrap(), args[3].parse().unwrap(), args.get(4).map_or(0, |x| x.parse().unwrap())); return; }
    let sweeps: usize = args.get(1).map_or(2000, |x| x.parse().unwrap());
    let threads: usize = args.get(2).map_or(2, |x| x.parse().unwrap());
    // Part 1
    let kappa = 6.0 * BETA;
    let tail = |t: f64| {
        let f = |th: f64| (kappa * (th.cos() - 1.0)).exp() * th.sin() * th.sin();
        let simpson = |a: f64, b: f64| { let n = 200000; let h = (b - a) / n as f64; let mut s = f(a) + f(b); for k in 1..n { s += f(a + h * k as f64) * if k % 2 == 1 { 4.0 } else { 2.0 }; } s * h / 3.0 };
        let c: f64 = 1.0 - t / 6.0;
        simpson(c.acos(), PI) / simpson(0.0, PI)
    };
    println!("part 1: least probability that phi_l > t after an update, all staples aligned (|A| = 6)");
    for t in [0.25, 0.5, 1.0, 1.5, 2.0, 2.236, 3.0, 4.0, 4.5, 5.0] { println!("  t = {:5.3}  p(t) = {:.6e}", t, tail(t)); }
    let (mut a, mut b) = (1.0, 6.0);
    for _ in 0..60 { let m = 0.5 * (a + b); if tail(m) > 1.0 / 8640.0 { a = m } else { b = m } }
    println!("  least t with p(t) <= 1/8640: {:.4}", b);
    // Part 2
    let alpha = (5.0f64 / 6.0).acos();
    println!("part 2: alpha = {:.6} rad, sin = {:.6}, {} sweeps per chain, 8 chains", alpha, alpha.sin(), sweeps);
    let jobs: Vec<u64> = (0..8).collect();
    let mut results: Vec<Vec<[f64; 3]>> = Vec::new(); // per chain, per dynamic link: mean of q0, q3, sgn q3
    for group in jobs.chunks(threads) {
        let hs: Vec<_> = group.iter().map(|&g| std::thread::spawn(move || {
            let mut ch = setup(alpha);
            let mut r = Rng::new(20261225 + 1000 * g);
            let links = ch.dynamic.clone();
            let mut acc = vec![[0.0f64; 3]; links.len()];
            for sw in 0..(400 + sweeps) {
                for (n, &(s, i)) in links.iter().enumerate() {
                    let t = staple(&ch.u, s, i);
                    let k = (t[0] * t[0] + t[1] * t[1] + t[2] * t[2] + t[3] * t[3]).sqrt().max(1e-12);
                    let v = [t[0] / k, t[1] / k, t[2] / k, t[3] / k];
                    let q = mul(&draw(BETA * k, &mut r), &inv(&v));
                    ch.u[4 * s + i] = q;
                    if sw >= 400 { acc[n][0] += q[0]; acc[n][1] += q[3]; acc[n][2] += q[3].signum(); }
                }
            }
            for x in acc.iter_mut() { for y in x.iter_mut() { *y /= sweeps as f64; } }
            acc
        })).collect();
        for h in hs { results.push(h.join().unwrap()); }
    }
    let ch = setup(alpha);
    let stat = |f: &dyn Fn(&Vec<[f64; 3]>) -> f64| { let x: Vec<f64> = results.iter().map(|r| f(r)).collect(); let m = x.iter().sum::<f64>() / 8.0; let v = x.iter().map(|y| (y - m) * (y - m)).sum::<f64>() / 7.0; (m, (v / 8.0).sqrt()) };
    let idx = |c: [usize; 4], i: usize| { let s = site(c); ch.dynamic.iter().position(|&(a, b)| a == s && b == i).unwrap() };
    let f = idx([6, 3, 3, 3], 1);
    let (sa, ca) = (alpha.sin(), alpha.cos());
    let t = stat(&|r| r[f][0]);
    let s = stat(&|r| r[f][1]);
    println!("  T = E(U_f)_0 = {:.5} +- {:.5}   s = E(U_f)_3 = {:.5} +- {:.5}", t.0, t.1, s.0, s.1);
    // the five other links at each end of f, with the sign of the identity
    let e1 = [(idx([6, 3, 3, 3], 2), 1.0), (idx([6, 3, 3, 3], 3), 1.0), (idx([6, 2, 3, 3], 1), -1.0), (idx([6, 3, 2, 3], 2), -1.0), (idx([6, 3, 3, 2], 3), -1.0)];
    let e2 = [(idx([6, 4, 3, 3], 2), 1.0), (idx([6, 4, 3, 3], 3), 1.0), (idx([6, 4, 3, 3], 1), 1.0), (idx([6, 4, 2, 3], 2), -1.0), (idx([6, 4, 3, 2], 3), -1.0)];
    let torque = stat(&|r| r[f][0] * sa - r[f][1] * ca);
    let o1 = stat(&|r| e1.iter().map(|&(n, g)| g * r[n][1]).sum());
    let o2 = stat(&|r| e2.iter().map(|&(n, g)| g * r[n][1]).sum());
    println!("  identity: T sin - s cos = {:.5} +- {:.5};  other links, first end {:.5} +- {:.5}, second end (sign reversed) {:.5} +- {:.5}", torque.0, torque.1, o1.0, o1.1, -o2.0, o2.1);
    let star = stat(&|r| r[f][1].abs() + 2.0 * (r[f][0] * sa - r[f][1] * ca).abs());
    println!("  right side of (*) = {:.5} +- {:.5}", star.0, star.1);
    // all links in the faces
    let mut total = 0.0; let mut count = 0; let mut faces = 0; let mut err2 = 0.0; let mut top: Vec<(f64, usize)> = Vec::new();
    for (n, &(s, i)) in ch.dynamic.iter().enumerate() {
        let c = [s % N, (s / N) % N, (s / (N * N)) % N, s / (N * N * N)];
        let onface = (0..4).any(|k| k != i && (c[k] == 1 || c[k] == 6));
        if !onface { continue; }
        faces += 1;
        let m = stat(&|r| r[n][2]);
        if m.0.abs() > 4.0 * m.1 { total += m.0.abs(); err2 += m.1 * m.1; count += 1; top.push((m.0.abs(), n)); }
    }
    top.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap());
    println!("  links in the faces: {}; above 4 standard errors: {}; S = {:.4} +- {:.4}", faces, count, total, err2.sqrt());
    for (v, n) in top.iter().take(12) { let (s, i) = ch.dynamic[*n]; println!("    |E sgn| = {:.4}  link from ({},{},{},{}) in direction {}", v, s % N - 1, (s / N) % N - 1, (s / (N * N)) % N - 1, s / (N * N * N) - 1, i); }
}

// Diagnostic, added after the registered run (see the note). 16 chains: 8 with the seeds of the registered run, 8 with new ones.
// (a) At each site x of the face {x0 = 5} whose other coordinates lie in {1..4} the vector sum over forward links minus backward links
//     of E U_j(x)_k is exactly 0, except for the third component at the two ends of f, where it is the torque of the plaquette with l.
//     This gives 3 * 62 numbers with mean 0: a test of the program and of the quoted errors.
// (b) S with links and signs chosen on the first 8 chains and evaluated on the other 8 (no selection effect).
fn check(sweeps: usize, threads: usize, offset: u64) { // offset != 0: 16 chains with seeds not used before
    let alpha = (5.0f64 / 6.0).acos();
    let mut res: Vec<Vec<[f64; 5]>> = Vec::new(); // q0 q1 q2 q3 sgn q3
    let jobs: Vec<u64> = (0..16).collect();
    for group in jobs.chunks(threads) {
        let hs: Vec<_> = group.iter().map(|&g| std::thread::spawn(move || {
            let mut ch = setup(alpha);
            let mut r = Rng::new(20261225 + offset + 1000 * g + if g >= 8 { 7_000_003 } else { 0 });
            let links = ch.dynamic.clone();
            let mut acc = vec![[0.0f64; 5]; links.len()];
            for sw in 0..(400 + sweeps) {
                for (n, &(s, i)) in links.iter().enumerate() {
                    let t = staple(&ch.u, s, i);
                    let k = (t[0] * t[0] + t[1] * t[1] + t[2] * t[2] + t[3] * t[3]).sqrt().max(1e-12);
                    let v = [t[0] / k, t[1] / k, t[2] / k, t[3] / k];
                    let q = mul(&draw(BETA * k, &mut r), &inv(&v));
                    ch.u[4 * s + i] = q;
                    if sw >= 400 { for c in 0..4 { acc[n][c] += q[c]; } acc[n][4] += q[3].signum(); }
                }
            }
            for x in acc.iter_mut() { for y in x.iter_mut() { *y /= sweeps as f64; } }
            acc
        })).collect();
        for h in hs { res.push(h.join().unwrap()); }
    }
    let ch = setup(alpha);
    let mut index = vec![usize::MAX; 4 * V];
    for (n, &(s, i)) in ch.dynamic.iter().enumerate() { index[4 * s + i] = n; }
    let ms = |x: &[f64]| { let n = x.len() as f64; let m = x.iter().sum::<f64>() / n; let v = x.iter().map(|y| (y - m) * (y - m)).sum::<f64>() / (n - 1.0); (m, (v / n).sqrt()) };
    let f = index[4 * site([6, 3, 3, 3]) + 1];
    let (sa, ca) = (alpha.sin(), alpha.cos());
    let div = |r: &Vec<[f64; 5]>, x: [usize; 4], k: usize| { let s = site(x); (1..4).map(|j| r[index[4 * s + j]][k] - r[index[4 * (s - ST[j]) + j]][k]).sum::<f64>() };
    let (mut chi2, mut count, mut worst) = (0.0, 0, 0.0f64);
    let mut hist = [0usize; 5];
    for a in 2..6 { for b in 2..6 { for c in 2..6 {
        if (a == 3 || a == 4) && b == 3 && c == 3 { continue; }
        for k in 1..4 {
            let v: Vec<f64> = res.iter().map(|r| div(r, [6, a, b, c], k)).collect();
            let (m, e) = ms(&v);
            let t = m / e; chi2 += t * t; count += 1; if t.abs() > worst.abs() { worst = t; }
            hist[(t.abs() as usize).min(4)] += 1;
        }
    }}}
    println!("check (a): {} zero tests, mean of t^2 = {:.3} (expected 15/13 = 1.154), largest t = {:.2}, counts of |t| in [0,1),[1,2),[2,3),[3,4),[4,..): {:?}", count, chi2 / count as f64, worst, hist);
    // at the ends of f the link f itself enters the sum: forward at the first end, backward at the second
    for (name, range) in [("old seeds", 0..8), ("new seeds", 8..16), ("all", 0..16)] {
        let rr = &res[range.clone()];
        let tq = |r: &Vec<[f64; 5]>| r[f][0] * sa - r[f][3] * ca;
        let d1: Vec<f64> = rr.iter().map(|r| tq(r) - (div(r, [6, 3, 3, 3], 3) - r[f][3])).collect();
        let d2: Vec<f64> = rr.iter().map(|r| tq(r) + (div(r, [6, 4, 3, 3], 3) + r[f][3])).collect();
        let st: Vec<f64> = rr.iter().map(|r| r[f][3].abs() + 2.0 * tq(r).abs()).collect();
        let (a, b, c) = (ms(&d1), ms(&d2), ms(&st));
        println!("  {:9}: identity at the first end {:.5} +- {:.5}, at the second end {:.5} +- {:.5} (both exactly 0); right side of (*) {:.5} +- {:.5}", name, a.0, a.1, b.0, b.1, c.0, c.1);
    }
    let mut chosen = Vec::new();
    for (n, &(s, i)) in ch.dynamic.iter().enumerate() {
        let c = [s % N, (s / N) % N, (s / (N * N)) % N, s / (N * N * N)];
        if !(0..4).any(|k| k != i && (c[k] == 1 || c[k] == 6)) { continue; }
        let v: Vec<f64> = res[0..8].iter().map(|r| r[n][4]).collect();
        let (m, e) = ms(&v);
        if m.abs() > 4.0 * e { chosen.push((n, m.signum())); }
    }
    let v: Vec<f64> = res[8..16].iter().map(|r| chosen.iter().map(|&(n, g)| g * r[n][4]).sum()).collect();
    let (m, e) = ms(&v);
    println!("check (b): {} links chosen on the old seeds; S on the new seeds = {:.4} +- {:.4}", chosen.len(), m, e);
}
