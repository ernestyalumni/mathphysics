// Dual clock-spin sum for 3D Z4 Wilson gauge theory. The center twist
// is the element 2 of Z4. Fix one dual spin and sum over all 4^3 periods.
struct Histogram(Vec<[u64; 2]>);
impl Histogram {
    fn new(s: [usize; 3]) -> Self {
        let sites: usize = s.iter().product();
        assert!(sites <= 8);
        let mut bonds = Vec::new();
        for v in 0..sites {
            let mut stride = 1;
            for axis in 0..3 {
                let seam = (v / stride + 1) % s[axis] == 0;
                let other = if seam {
                    v - (s[axis] - 1) * stride
                } else {
                    v + stride
                };
                bonds.push((v, other, axis, seam));
                stride *= s[axis];
            }
        }
        let mut counts = vec![[0; 2]; 6 * sites + 1];
        for config in 0u64..1 << (2 * (sites - 1)) {
            let spins = config << 2;
            let mut interior = 0usize;
            let mut seams = [[0; 4]; 3];
            for &(v, w, i, seam) in &bonds {
                let diff =
                    ((spins >> (2 * w)) as usize).wrapping_sub((spins >> (2 * v)) as usize) & 3;
                if seam {
                    for h in 0..4 {
                        seams[i][h] += [0, 1, 2, 1][(diff + h) & 3];
                    }
                } else {
                    interior += [0, 1, 2, 1][diff];
                }
            }
            for &x in &seams[0] {
                for &y in &seams[1] {
                    for (h, &z) in seams[2].iter().enumerate() {
                        counts[interior + x + y + z][h % 2] += 1;
                    }
                }
            }
        }
        assert_eq!(counts[0], [1, 0]);
        Self(counts)
    }

    fn values(&self, beta: f64) -> (f64, f64, f64) {
        let t = (beta / 2.0).tanh();
        let mut excess = [0.0; 2];
        for (n, h) in self.0.iter().enumerate().skip(1) {
            for j in 0..2 {
                excess[j] += h[j] as f64 * t.powi(n as i32);
            }
        }
        let rho = excess[1] / (1.0 + excess[0]);
        ((excess[0] + excess[1]).ln_1p(), rho, 2.0 * rho.atanh())
    }
}
// Enumerate the six link angles on 1 x 2 x 1. Commuting loops make the
// xz faces trivial; xy and yz faces are differences at the two y-sites.
fn direct(beta: f64) -> f64 {
    let cosine = [1.0, 0.0, -1.0, 0.0];
    let mut z = [0.0; 2];
    for config in 0..4096usize {
        let angle = |e: usize| (config >> (2 * e)) & 3;
        let xy = cosine[angle(0).wrapping_sub(angle(3)) & 3];
        let yz = cosine[angle(2).wrapping_sub(angle(5)) & 3];
        z[0] += (beta * (2.0 + 2.0 * yz + 2.0 * xy)).exp();
        z[1] += (beta * (2.0 + 2.0 * yz)).exp();
    }
    (z[0] / z[1]).ln()
}
fn main() {
    let table = |s| Histogram::new(s);
    let a = table([1, 2, 1]);
    let b = table([1, 2, 2]);
    let c = table([1, 2, 4]);
    let square = table([2, 2, 1]);
    let plane = table([2, 4, 1]);
    for beta in [0.005, 0.01, 0.02] {
        let (f, r, d) = a.values(beta);
        let brute = direct(beta);
        assert!((d - brute).abs() < 1e-12);
        println!("4096 link assignments: beta {beta:.3} delta {brute:.12e} dual {d:.12e}");
        let (f2, _, d2) = b.values(beta);
        let q = 2.0 * f - f2 + d2;
        let growth = c.values(beta).2 / (2.0 * (d2 + 0.3 * q * q));
        let kappa = 2.0 * f - square.values(beta).0;
        let y = kappa.exp_m1();
        let base = r / (0.5 * y * (1.0 + y * y));
        let rho_new = plane.values(beta).1;
        let jump = rho_new / (r.powi(4) * (2.72 * kappa).exp());
        assert!((0.0..=1.0 / 9.0).contains(&q) && growth <= 1.0);
        if kappa <= 1.0 / 19.0 {
            assert!(kappa >= 0.0 && base <= 1.0 && jump <= 1.0);
        }
        println!("beta {beta:.3} Q {q:.9e} growth {growth:.9} kappa {kappa:.9e} rho_new {rho_new:.9e} B {base:.9} F {jump:.9} plane_eligible {}",kappa<=1.0/19.0);
    }
}
