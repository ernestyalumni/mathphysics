// YM-R110s: test of Lemmas 1 and 2 on small matrices.   rustc -O lemmas_toy.rs && ./lemmas_toy
// T(i,j) = d_i exp(-(q_i-q_j)^2/2w^2) d_j on 2m points symmetric under q -> -q (positive entries, positive type).
// O(i,j) in [0,1], O(Ci,Cj) = O(i,j).  S(i,j) = T(i,j) O(i,j) stands for the insertion in a slab of thickness 1.
type M = Vec<Vec<f64>>;
struct R(u64);
impl R { fn u(&mut self) -> f64 { self.0 ^= self.0 << 13; self.0 ^= self.0 >> 7; self.0 ^= self.0 << 17; (self.0 >> 11) as f64 / (1u64 << 53) as f64 }
         fn r(&mut self, a: f64, b: f64) -> f64 { a + (b - a) * self.u() } fn n(&mut self, a: usize, b: usize) -> usize { a + (self.u() * (b - a) as f64) as usize } }
fn mul(a: &M, b: &M) -> M { let n = a.len(); let mut c = vec![vec![0.; n]; n];
    for i in 0..n { for k in 0..n { let x = a[i][k]; for j in 0..n { c[i][j] += x * b[k][j]; } } } c }
fn tr(a: &M) -> f64 { (0..a.len()).map(|i| a[i][i]).sum() }
fn t(a: &M) -> M { let n = a.len(); (0..n).map(|i| (0..n).map(|j| a[j][i]).collect()).collect() }
fn pw(a: &M, k: usize) -> M { let n = a.len(); let mut c: M = (0..n).map(|i| (0..n).map(|j| if i == j { 1. } else { 0. }).collect()).collect(); for _ in 0..k { c = mul(&c, a); } c }
// largest eigenvalue and eigenvector of a symmetric positive semidefinite matrix (Jacobi)
fn top(a0: &M) -> (f64, Vec<f64>) { let n = a0.len(); let mut a = a0.clone(); let mut v = pw(&a, 0);
    for _ in 0..60 { let mut off = 0.; for p in 0..n { for q in p + 1..n { off += a[p][q] * a[p][q]; if a[p][q].abs() < 1e-300 { continue; }
        let th = (a[q][q] - a[p][p]) / (2. * a[p][q]); let s = if th >= 0. { 1. } else { -1. }; let tt = s / (th.abs() + (th * th + 1.).sqrt());
        let c = 1. / (tt * tt + 1.).sqrt(); let s = tt * c;
        for k in 0..n { let (x, y) = (a[k][p], a[k][q]); a[k][p] = c * x - s * y; a[k][q] = s * x + c * y; }
        for k in 0..n { let (x, y) = (a[p][k], a[q][k]); a[p][k] = c * x - s * y; a[q][k] = s * x + c * y; }
        for k in 0..n { let (x, y) = (v[k][p], v[k][q]); v[k][p] = c * x - s * y; v[k][q] = s * x + c * y; } } } if off < 1e-28 { break; } }
    let j = (0..n).max_by(|&i, &j| a[i][i].partial_cmp(&a[j][j]).unwrap()).unwrap(); (a[j][j], (0..n).map(|k| v[k][j]).collect()) }
fn main() {
    let mut g = R(20261224); let (mut w1, mut w2, mut w3, mut n1, mut n2, mut tight) = (f64::MAX, 0f64, f64::MIN, 0, 0, f64::MAX);
    for trial in 0..4000 {
        let m = g.n(3, 12); let n = 2 * m; let (depth, width, rough) = (g.r(0., 25.), g.r(0.12, 1.), g.r(0., 3.));
        let q: Vec<f64> = (0..n).map(|i| -1.6 + 3.2 * i as f64 / (n - 1) as f64).collect();
        let half: Vec<f64> = (0..m).map(|_| g.u()).collect();
        let d: Vec<f64> = (0..n).map(|i| (-(depth * (q[i] * q[i] - 1.).powi(2) + rough * half[i.min(n - 1 - i)]) / 2.).exp()).collect();
        let tm: M = (0..n).map(|i| (0..n).map(|j| d[i] * (-(q[i] - q[j]).powi(2) / (2. * width * width)).exp() * d[j]).collect()).collect();
        let odd: M = (0..n).map(|i| (0..n).map(|j| (tm[i][j] - tm[i][n - 1 - j]) / 2.).collect()).collect();
        let (l0, _) = top(&tm); let (l1, psi) = top(&odd); if l1 < 1e-9 * l0 { continue; }
        let pow = g.n(1, 8) as i32;
        let mut o: M = (0..n).map(|i| (0..n).map(|j| if trial % 2 == 1 && q[i] * q[j] >= 0. { 0. } else { g.u().powi(pow) }).collect()).collect();
        // the sharp detector of the text: 1 where psi changes its sign
        if trial % 10 == 9 { o = (0..n).map(|i| (0..n).map(|j| if psi[i] * psi[j] < 0. { 1. } else { 0. }).collect()).collect(); }
        let s: M = (0..n).map(|i| (0..n).map(|j| tm[i][j] * (o[i][j] + o[n - 1 - i][n - 1 - j]) / 2.).collect()).collect();
        let om: f64 = (0..n).map(|i| (0..n).map(|j| psi[i] * s[i][j] * psi[j]).sum::<f64>()).sum::<f64>() / l1;
        if om < 0. { n1 += 1; let gap = l0 / l1 - (1. + 2. * om.abs()); w1 = w1.min(gap); if trial % 10 == 9 { tight = tight.min(gap); } }
        // Lemma 2 with w = 1, x even, second insertion at distance x/2; everything in the odd sector, T normalized by l1
        let h: M = odd.iter().map(|r| r.iter().map(|v| v / l1).collect()).collect();
        let sn: M = s.iter().map(|r| r.iter().map(|v| v / l1).collect()).collect();
        let x = 2 * g.n(2, 5); let k = tr(&pw(&h, x)) - 1.; let p: M = (0..n).map(|i| (0..n).map(|j| (if i == j { 0.5 } else { 0. }) - (if i + j == n - 1 { 0.5 } else { 0. })).collect()).collect();
        let a = tr(&mul(&mul(&p, &sn), &pw(&h, x - 1))); let hh = mul(&pw(&h, x / 2 - 1), &p);
        let b = tr(&mul(&mul(&t(&sn), &hh), &mul(&sn, &hh)));
        if k > 1e-13 && b > 0. { let (l, r) = ((a - om).abs(), (k * b).sqrt()); w3 = w3.max(l - r);
            if r > 1e-13 { n2 += 1; w2 = w2.max(l / r); } }   // below 1e-13 the quotient only shows rounding errors
    }
    println!("Lemma 1: {} cases with om < 0, smallest lam0/lam1 - (1 + 2|om|) = {:.3e}; with the sharp detector {:.3e}", n1, w1, tight);
    println!("Lemma 2: {} cases with a right side above 1e-13, largest quotient left side / right side = {:.6}; largest left side - right side in all cases = {:.1e}", n2, w2, w3);
    println!("{}", if w1 > -1e-12 && w2 <= 1. + 1e-6 && w3 < 1e-14 { "PASS" } else { "FAIL" });
}
