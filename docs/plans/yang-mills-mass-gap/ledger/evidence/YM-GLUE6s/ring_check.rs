// Exact control of YM-GLUE6, sections 2 and 3, on an Ising ring of p sites (no gauge group). Standard library only.
//   rustc -O -o ring_check ring_check.rs && ./ring_check
// Q = one round: heat bath on all even sites, then on all odd sites. r = 2, so R = 2 with T = 1.
// Hamming cost. One differing start site gives at most tanh(2J) differing sites after the first stage that
// reads it and tanh(2J)^2 after the round, so rho <= tanh(2J)^2.
// Predictions, fixed before the first run:
//  P1  Cov(f0,gt) = Cov(Q^j f0, Q^j gt) up to rounding for t > 2jR and p - t > 2jR.
//  P2  The identity fails visibly at t = 1, j = 1 (seeds shared).
//  P3  Lip(Q f) <= tanh(2J)^2 Lip(f) for f = s_0 and f = s_0 s_1.
//  P4  Stationarity: E(Q f) = E(f) up to rounding.
//  P5  The rate of the theorem, log(1/rho)/R >= log(1/tanh 2J), does not exceed the true gap log(1/tanh J).
fn spin(s: usize, x: usize) -> f64 { if s >> x & 1 == 1 { 1.0 } else { -1.0 } }
fn half(f: &[f64], p: usize, j: f64, par: usize) -> Vec<f64> {
    // conditional expectation of f under the heat bath of all sites of one parity (they are independent)
    let mut g = f.to_vec();
    for x in (par..p).step_by(2) {
        let mut h = vec![0.0; g.len()];
        for s in 0..g.len() {
            let a = spin(s, (x + 1) % p) + spin(s, (x + p - 1) % p);
            let up = 1.0 / (1.0 + (-2.0 * j * a).exp());
            h[s] = up * g[s | 1 << x] + (1.0 - up) * g[s & !(1 << x)];
        }
        g = h;
    }
    g
}
fn q(f: &[f64], p: usize, j: f64) -> Vec<f64> { half(&half(f, p, j, 1), p, j, 0) } // the last stage acts on f first
fn main() {
    for &(p, j) in &[(10usize, 0.3f64), (10, 0.6), (18, 0.4)] {
        let n = 1usize << p;
        let w: Vec<f64> = (0..n).map(|s| (0..p).map(|x| j * spin(s, x) * spin(s, (x + 1) % p)).sum::<f64>().exp()).collect();
        let z: f64 = w.iter().sum();
        let e = |f: &[f64]| f.iter().zip(&w).map(|(a, b)| a * b).sum::<f64>() / z;
        let cov = |f: &[f64], g: &[f64]| { let h: Vec<f64> = f.iter().zip(g).map(|(a, b)| a * b).collect(); e(&h) - e(f) * e(g) };
        let lip = |f: &[f64]| (0..n).map(|s| (0..p).map(|x| (f[s] - f[s ^ 1 << x]).abs()).fold(0.0, f64::max)).fold(0.0, f64::max);
        // tests with an odd part and an even part, so that no symmetry hides an error
        let f0: Vec<f64> = (0..n).map(|s| spin(s, 0) + 0.7 * spin(s, 0) * spin(s, 1)).collect();
        let th = (2.0 * j).tanh();
        println!("p={} J={} rho_bound={:.6} rate={:.5} gap={:.5}", p, j, th * th, (1.0 / th).ln(), (1.0 / j.tanh()).ln());
        for rounds in 1..=2usize {
            let mut a = f0.clone();
            for _ in 0..rounds { a = q(&a, p, j); }
            println!("  j={} E f={:.12} E Q^j f={:.12} Lip ratio={:.6} bound={:.6}", rounds, e(&f0), e(&a), lip(&a) / lip(&f0), th.powi(2 * rounds as i32));
            for t in 1..=p / 2 {
                let g: Vec<f64> = (0..n).map(|s| spin(s, t) - 0.4 * spin(s, t) * spin(s, (t + p - 1) % p)).collect();
                let mut b = g.clone();
                for _ in 0..rounds { b = q(&b, p, j); }
                let (c, d) = (cov(&f0, &g), cov(&a, &b));
                println!("    t={} cov={:+.12e} evolved={:+.12e} diff={:+.2e} {}", t, c, d, d - c, if t > 2 * 2 * rounds + 1 { "separated" } else { "" });
            }
        }
    }
}
