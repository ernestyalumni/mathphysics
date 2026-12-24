//! YM-GLUE13, section 4. Massive Gaussian field on Z^d (d = 2, 3), block heat bath, distance |phi - phi'|.
//!
//! Blocks are the cubes of side n-1 between walls of width one. A round has 2^d steps; the walls of a step are
//! shifted by 0 or n/2 in each direction. The conditional mean of a block is linear in its pins with nonnegative
//! coefficients H(f,l) (harmonic measure with killing), and two copies with common noise differ exactly by it.
//!   theta   largest sum of H(f,l) over the outputs f of all blocks of one round that read l  (YM-GLUE4, Theorem 2)
//!   round   largest total difference after one round that starts from a unit difference at one site
//!   mean    average of the same total over the starting site (exactly one for the massless field)
//! Usage: rustc -O round_matrix.rs && ./round_matrix
use std::thread;
fn coords(mut i: usize, side: usize, d: usize) -> Vec<usize> { (0..d).map(|_| { let c = i % side; i /= side; c }).collect() }
fn index(c: &[usize], side: usize) -> usize { c.iter().rev().fold(0, |a, &x| a * side + x) }
/// Coefficients of one block: for every output f, the list (pin position relative to the block corner, H).
fn block(n: usize, d: usize, m2: f64) -> Vec<Vec<(Vec<usize>, f64)>> {
    let s = n - 1; let v = s.pow(d as u32); let mut pins: Vec<Vec<usize>> = vec![]; // block sites have coordinates 1..=s, walls 0 and n
    let mut a = vec![vec![0.0f64; v]; v]; let mut rhs: Vec<Vec<f64>> = vec![vec![]; v];
    for i in 0..v { let c = coords(i, s, d); a[i][i] = 2.0 * d as f64 + m2;
        for k in 0..d { for up in [false, true] { let mut e: Vec<usize> = c.iter().map(|x| x + 1).collect(); if up { e[k] += 1 } else { e[k] -= 1 }
            if e[k] == 0 || e[k] == n { let p = pins.len(); pins.push(e); for r in rhs.iter_mut() { r.push(0.0); } rhs[i][p] = 1.0; }
            else { let q: Vec<usize> = e.iter().map(|x| x - 1).collect(); a[i][index(&q, s)] = -1.0; } } } }
    // Gaussian elimination without pivoting: the matrix is diagonally dominant
    for i in 0..v { let (top, rest) = a.split_at_mut(i + 1); let (rt, rr) = rhs.split_at_mut(i + 1); let (pi, ri) = (&top[i], &rt[i]);
        for (row, r) in rest.iter_mut().zip(rr) { let f = row[i] / pi[i]; if f != 0.0 { for j in i..v { row[j] -= f * pi[j]; } for (x, y) in r.iter_mut().zip(ri) { *x -= f * y; } } } }
    for i in (0..v).rev() { for j in i + 1..v { let f = a[i][j]; if f != 0.0 { let (l, r) = rhs.split_at_mut(j); for (x, y) in l[i].iter_mut().zip(&r[0]) { *x -= f * y; } } }
        for x in rhs[i].iter_mut() { *x /= a[i][i]; } }
    rhs.into_iter().map(|r| pins.iter().cloned().zip(r).collect()).collect()
}
fn run(n: usize, d: usize, xi: f64) -> (f64, f64, f64) {
    let m2 = if xi > 0.0 { 2.0 * (1.0 / xi).cosh() - 2.0 } else { 0.0 }; let h = block(n, d, m2); let (side, s) = (3 * n, n - 1); let vol = side.pow(d as u32);
    let steps: Vec<Vec<usize>> = (0..1usize << d).map(|b| (0..d).map(|k| (b ^ (b >> 1)) >> k & 1).map(|x| x * n / 2).collect()).collect();
    // outputs of step t: site, list of (pin site, coefficient)
    let maps: Vec<Vec<(usize, Vec<(usize, f64)>)>> = steps.iter().map(|sh| (0..vol).filter_map(|i| { let c = coords(i, side, d);
        let rel: Vec<usize> = c.iter().zip(sh).map(|(x, y)| (x + side - y) % n).collect(); if rel.contains(&0) { return None; }
        let corner: Vec<usize> = c.iter().zip(&rel).map(|(x, r)| x + side - r).collect(); let f = index(&rel.iter().map(|x| x - 1).collect::<Vec<_>>(), s);
        Some((i, h[f].iter().map(|(p, w)| (index(&corner.iter().zip(p).map(|(a, b)| (a + b) % side).collect::<Vec<_>>(), side), *w)).collect())) }).collect()).collect();
    let mut theta = vec![0.0; vol]; for m in &maps { for (_, l) in m { for &(p, w) in l { theta[p] += w; } } }
    let (mut worst, mut sum, mut cnt) = (0.0f64, 0.0, 0);
    for i in 0..vol { let c = coords(i, side, d); if c.iter().any(|&x| x >= n) { continue; } // one period cell of starting sites
        let mut phi = vec![0.0; vol]; phi[i] = 1.0;
        for m in &maps { let new: Vec<(usize, f64)> = m.iter().map(|(f, l)| (*f, l.iter().map(|&(p, w)| w * phi[p]).sum())).collect(); for (f, x) in new { phi[f] = x; } }
        let t: f64 = phi.iter().sum(); worst = worst.max(t); sum += t; cnt += 1; }
    (theta.iter().cloned().fold(0.0, f64::max), worst, sum / cnt as f64)
}
fn main() {
    for (d, sizes, xis) in [(2, vec![4, 8, 12, 16], vec![1.0, 2.0, 4.0, 0.0]), (3, vec![4, 6, 8], vec![1.0, 2.0, 0.0])] {
        let hs: Vec<_> = xis.iter().map(|&xi| { let sz = sizes.clone(); thread::spawn(move || (xi, sz.iter().map(|&n| (n, run(n, d, xi))).collect::<Vec<_>>())) }).collect();
        for h in hs { let (xi, r) = h.join().unwrap(); for (n, (t, w, m)) in r {
            println!("d {d}  xi {}  n {n:2}  theta {t:8.4}  round {w:8.4}  mean {m:.4}", if xi > 0.0 { format!("{xi:3}") } else { "inf".into() }); } }
    }
}
