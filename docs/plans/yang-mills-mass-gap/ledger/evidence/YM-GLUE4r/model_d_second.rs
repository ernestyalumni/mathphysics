// Second program for model D of YM-GLUE4, written from the text of its section 5 (D = 1, K = infinity).
// It does not use the first program. State of a slice: spins s (bits 0..L) and colors c (bits L..2L).
fn main() {
    let j = 0.4f64;
    for &p in &[1e-4f64, 0.05] {
        for l in 1..=5usize {
            let n = 1usize << (2 * l);
            let mask = (1usize << l) - 1;
            // lock(c, s): neighboring colored sites of one slice force equal spins of the other slice.
            let lock = |c: usize, s: usize| (0..l).all(|x| {
                let y = (x + 1) % l;
                !(c >> x & 1 == 1 && c >> y & 1 == 1) || (s >> x & 1) == (s >> y & 1)
            });
            let a = |c: usize| (0..l).map(|x| if c >> x & 1 == 1 { p } else { 1.0 - p }).product::<f64>();
            let mut t = vec![0.0f64; n * n];
            for u in 0..n { for v in 0..n {
                let (s, c, s2, c2) = (u & mask, u >> l, v & mask, v >> l);
                if !lock(c, s2) || !lock(c2, s) { continue; }
                let free = !(c | c2) & mask;
                let same = (free & !(s ^ s2)).count_ones() as f64;
                let e = 2.0 * same - free.count_ones() as f64;
                t[u * n + v] = (a(c) * a(c2)).sqrt() * (j * e).exp();
            }}
            let mul = |x: &[f64]| -> Vec<f64> { (0..n).map(|u| (0..n).map(|v| t[u * n + v] * x[v]).sum()).collect() };
            let norm = |x: &[f64]| x.iter().map(|a| a * a).sum::<f64>().sqrt();
            // Perron vector and value.
            let mut h = vec![1.0f64; n];
            let mut l0 = 0.0;
            for _ in 0..300 { let y = mul(&h); l0 = norm(&y) / norm(&h); let m = norm(&y); h = y.iter().map(|a| a / m).collect(); }
            // Second eigenvalue in modulus: iterate T^2 on the complement of h.
            let mut x: Vec<f64> = (0..n).map(|u| ((u * 7919 + 13) % 1009) as f64 / 1009.0 - 0.5).collect();
            let mut l1 = 0.0;
            for _ in 0..600 {
                let d: f64 = x.iter().zip(&h).map(|(a, b)| a * b).sum();
                for u in 0..n { x[u] -= d * h[u]; }
                let m = norm(&x); for a in x.iter_mut() { *a /= m; }
                let y = mul(&x); l1 = norm(&y); x = y;
            }
            // Pinned law at X_0 = b (all spins +, all colors 1), ring length to infinity:
            // P(X_1, X_2) proportional to T(b, X_1) T(X_1, X_2) h(X_2).
            let b = n - 1;
            let mut q = vec![0.0f64; n * n];
            let mut z = 0.0;
            for u in 0..n { for v in 0..n { q[u * n + v] = t[b * n + u] * t[u * n + v] * h[v]; z += q[u * n + v]; }}
            for a in q.iter_mut() { *a /= z; }
            let m1: Vec<f64> = (0..n).map(|u| (0..n).map(|v| q[u * n + v]).sum()).collect();
            let m2: Vec<f64> = (0..n).map(|v| (0..n).map(|u| q[u * n + v]).sum()).collect();
            for u in 0..n { for v in 0..n { let w = (m1[u] * m2[v]).sqrt(); if w > 0.0 { q[u * n + v] /= w; } else { q[u * n + v] = 0.0; } }}
            // Largest squared singular value orthogonal to the constants.
            let r2: Vec<f64> = m2.iter().map(|a| a.sqrt()).collect();
            let mut x: Vec<f64> = (0..n).map(|u| ((u * 104729 + 7) % 997) as f64 / 997.0 - 0.5).collect();
            let mut k1 = 0.0;
            for _ in 0..400 {
                let d: f64 = x.iter().zip(&r2).map(|(a, b)| a * b).sum();
                for u in 0..n { x[u] -= d * r2[u]; }
                let m = norm(&x); for a in x.iter_mut() { *a /= m; }
                let y: Vec<f64> = (0..n).map(|u| (0..n).map(|v| q[u * n + v] * x[v]).sum()).collect();
                k1 = y.iter().map(|a| a * a).sum::<f64>();
                x = (0..n).map(|v| (0..n).map(|u| q[u * n + v] * y[u]).sum()).collect();
            }
            println!("p {p:<7} L {l}  second/first {:.5}  pinned K_1 {:.4}", l1 / l0, k1);
        }
    }
}
