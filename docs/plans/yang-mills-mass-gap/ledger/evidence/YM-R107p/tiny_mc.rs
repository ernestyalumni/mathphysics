//! YM-R107p, check 3. Direct simulation of SU(2) with a center twist in the plane (3, 4) on tiny boxes.
//! Metropolis updates from the definition of the plaquettes; any side may be 1. Independent of first_correction.rs.
//! Prints w(beta) = beta^2 (|P| - 9V/(2 beta) - <sum_p eps_p a_0(U_p)>) = w_1 + 2 w_2/beta + O(beta^-2).
//! usage: tiny_mc L1 L2 l3 l4 beta sweeps seed threads
use std::thread;
type Q = [f64; 4];
fn mul(a: Q, b: Q) -> Q {
    [a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3],
     a[0] * b[1] + a[1] * b[0] + a[2] * b[3] - a[3] * b[2],
     a[0] * b[2] + a[2] * b[0] + a[3] * b[1] - a[1] * b[3],
     a[0] * b[3] + a[3] * b[0] + a[1] * b[2] - a[2] * b[1]]
}
fn inv(a: Q) -> Q { [a[0], -a[1], -a[2], -a[3]] }
struct Rng(u64, u64);
impl Rng {
    fn next(&mut self) -> f64 { // xorshift128+
        let (mut x, y) = (self.0, self.1);
        self.0 = y; x ^= x << 23; self.1 = x ^ y ^ (x >> 17) ^ (y >> 26);
        (self.1.wrapping_add(y) >> 11) as f64 / (1u64 << 53) as f64
    }
}
struct Box4 { l: [usize; 4], up: Vec<[usize; 4]>, dn: Vec<[usize; 4]>, sign: Vec<f64>, u: Vec<[Q; 4]> }
impl Box4 {
    fn new(l: [usize; 4]) -> Box4 {
        let v: usize = l.iter().product();
        let id = |x: [usize; 4]| ((x[0] * l[1] + x[1]) * l[2] + x[2]) * l[3] + x[3];
        let (mut up, mut dn, mut sign, mut u) = (vec![], vec![], vec![], vec![]);
        for s in 0..v {
            let x = [s / (l[1] * l[2] * l[3]), s / (l[2] * l[3]) % l[1], s / l[3] % l[2], s % l[3]];
            up.push([0, 1, 2, 3].map(|d| { let mut y = x; y[d] = (x[d] + 1) % l[d]; id(y) }));
            dn.push([0, 1, 2, 3].map(|d| { let mut y = x; y[d] = (x[d] + l[d] - 1) % l[d]; id(y) }));
            let (e2, e3) = (x[2] == l[2] - 1, x[3] == l[3] - 1);
            sign.push(if e2 && e3 { -1.0 } else { 1.0 });
            let one = [1.0, 0.0, 0.0, 0.0];
            u.push([one, one, if e2 { [0.0, 1.0, 0.0, 0.0] } else { one }, if e3 { [0.0, 0.0, 1.0, 0.0] } else { one }]);
        }
        Box4 { l, up, dn, sign, u }
    }
    fn plaq(&self, s: usize, m: usize, n: usize) -> f64 {
        let (m, n) = (m.min(n), m.max(n));
        let p = mul(mul(self.u[s][m], self.u[self.up[s][m]][n]), mul(inv(self.u[self.up[s][n]][m]), inv(self.u[s][n])));
        if (m, n) == (2, 3) { self.sign[s] * p[0] } else { p[0] }
    }
    fn local(&self, s: usize, m: usize) -> f64 {
        (0..4).filter(|&n| n != m).map(|n| self.plaq(s, m, n) + if self.l[n] > 1 { self.plaq(self.dn[s][n], m, n) } else { 0.0 }).sum()
    }
    fn total(&self) -> f64 {
        (0..self.u.len()).map(|s| (0..4).map(|m| (m + 1..4).map(|n| self.plaq(s, m, n)).sum::<f64>()).sum::<f64>()).sum()
    }
}
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let l = [1, 2, 3, 4].map(|i| a[i].parse::<usize>().unwrap());
    let beta: f64 = a[5].parse().unwrap();
    let sweeps: usize = a[6].parse().unwrap();
    let seed: u64 = a[7].parse().unwrap();
    let threads: u64 = a[8].parse().unwrap();
    let v: usize = l.iter().product();
    let start = Box4::new(l);
    assert!((start.total() - 6.0 * v as f64).abs() < 1e-12, "start is not a vacuum");
    let blocks = 50usize;
    let res: Vec<(Vec<f64>, f64)> = thread::scope(|sc| {
        let h: Vec<_> = (0..threads).map(|id| sc.spawn(move || {
            let mut b = Box4::new(l);
            let mut r = Rng(0x9E3779B97F4A7C15u64.wrapping_mul(seed * 1000 + id + 1), 0xD1B54A32D192ED03u64.wrapping_mul(seed + 77 * id + 3));
            for _ in 0..100 { r.next(); }
            let width = 1.1 / beta.sqrt();
            let (mut out, mut acc, mut tries) = (vec![], 0.0, 0.0);
            let per = sweeps / blocks;
            for bl in 0..blocks + 2 { // two blocks for equilibration
                let mut e = 0.0;
                for _ in 0..per {
                    for s in 0..v { for m in 0..4 {
                        let old = b.u[s][m];
                        let y = [r.next() - 0.5, r.next() - 0.5, r.next() - 0.5].map(|x| x * width);
                        let n2 = y[0] * y[0] + y[1] * y[1] + y[2] * y[2];
                        if n2 >= 1.0 { continue; }
                        let before = b.local(s, m);
                        let new = mul([(1.0 - n2).sqrt(), y[0], y[1], y[2]], old);
                        let nn = (new[0] * new[0] + new[1] * new[1] + new[2] * new[2] + new[3] * new[3]).sqrt();
                        b.u[s][m] = new.map(|x| x / nn);
                        let d = beta * (b.local(s, m) - before);
                        tries += 1.0;
                        if d >= 0.0 || r.next() < d.exp() { acc += 1.0; } else { b.u[s][m] = old; }
                    }}
                    e += b.total();
                }
                if bl >= 2 { out.push(e / per as f64); }
            }
            (out, acc / tries)
        })).collect();
        h.into_iter().map(|x| x.join().unwrap()).collect()
    });
    let all: Vec<f64> = res.iter().flat_map(|x| x.0.clone()).collect();
    let n = all.len() as f64;
    let mean = all.iter().sum::<f64>() / n;
    let err = (all.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / (n * (n - 1.0))).sqrt();
    let w = beta * beta * (6.0 * v as f64 - 4.5 * v as f64 / beta - mean);
    println!("L {:?} beta {} sweeps {} x {} seed {} acceptance {:.2} E {:.7} ({:.7}) w {:.4} ({:.4})", l, beta, sweeps, threads, seed, res[0].1, mean, err, w, beta * beta * err);
}
