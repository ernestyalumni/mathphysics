// transverse_z2.rs — exact test of the two steps of YM-R118 on the three-dimensional Z2 lattice
// gauge theory (an exactly computable gauge theory with a nontrivial transverse direction).
//
// Build and run:  rustc -O transverse_z2.rs -o transverse_z2 && ./transverse_z2
//
// Model. Spins +-1 on the links of the periodic lattice L1 x L2 x l, weight exp(beta * sum of the
// plaquette products). Z^v has the sign of beta reversed on the plaquette of the plane (1,2) at
// the origin of every slice x3 = const (a center vortex through the plane (1,2)). With the transfer
// operator of direction 3, Z = c^l * sum_i mu_i^l, where mu_i are the eigenvalues of the matrix
//     T[S,S'] = t^((|S|+|S'|)/2) * mhat(S xor S'),   t = tanh(beta),
// indexed by the cycles S (sets of links of the slice without boundary), and
//     mhat(U) = sum over sets A of plaquettes of the slice with boundary U of prod_{p in A} t_p,
// t_p = t, or -t on the vortex plaquette. The constant c is the same for Z and Z^v and is the
// (L1*L2)-th power of a number that does not depend on the slice, so it cancels in every quantity
// printed here. (K is diagonal in the characters of the link spins, with eigenvalue proportional
// to t^|S| on cycles and zero otherwise; T is K^(1/2) M K^(1/2) on the cycles.)
//
// Part A tests the transverse growth lemma: with delta = log Z - log Z^v, p and q the costs of
// doubling l for Z and Z^v, and Q = p(l) + delta(2l) <= 1/9,
//     delta(2^(i+1) l) <= 2^i * (delta(2l) + (3/10) Q^2)        for all i >= 1,
// together with the identity delta(2l) = 2 delta(l) + q(l) - p(l) and the sharp estimate for q.
//
// Part B tests the plane step taken from YM-R107b at n = 1: if kappa = 2 log Z(1,2,l) -
// log Z(2,2,l) <= 1/19, then rho(1,2,l) <= (y/2)(1+y^2) with y = e^kappa - 1, and
// rho(2,4,l) <= rho(1,2,l)^4 * exp((68/25) kappa), where rho = (Z - Z^v)/(Z + Z^v).

fn link_h(i: usize, j: usize, l1: usize) -> usize {
    2 * (i + l1 * j)
}
fn link_v(i: usize, j: usize, l1: usize) -> usize {
    2 * (i + l1 * j) + 1
}

/// Eigenvalues of a symmetric matrix by cyclic Jacobi rotations (row-major storage).
fn jacobi_eigenvalues(a: &mut [f64], n: usize) -> Vec<f64> {
    for _sweep in 0..200 {
        let mut off = 0.0f64;
        let mut diag = 0.0f64;
        for p in 0..n {
            diag += a[p * n + p] * a[p * n + p];
            for q in (p + 1)..n {
                off += a[p * n + q] * a[p * n + q];
            }
        }
        if off <= 1e-30 * diag {
            break;
        }
        for p in 0..n {
            for q in (p + 1)..n {
                let apq = a[p * n + q];
                if apq == 0.0 {
                    continue;
                }
                let app = a[p * n + p];
                let aqq = a[q * n + q];
                let theta = (aqq - app) / (2.0 * apq);
                let t = if theta >= 0.0 {
                    1.0 / (theta + (theta * theta + 1.0).sqrt())
                } else {
                    -1.0 / (-theta + (theta * theta + 1.0).sqrt())
                };
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for k in 0..n {
                    let akp = a[k * n + p];
                    let akq = a[k * n + q];
                    a[k * n + p] = c * akp - s * akq;
                    a[k * n + q] = s * akp + c * akq;
                }
                for k in 0..n {
                    let apk = a[p * n + k];
                    let aqk = a[q * n + k];
                    a[p * n + k] = c * apk - s * aqk;
                    a[q * n + k] = s * apk + c * aqk;
                }
            }
        }
    }
    let mut ev: Vec<f64> = (0..n).map(|p| a[p * n + p].max(0.0)).collect();
    ev.sort_by(|x, y| y.partial_cmp(x).unwrap());
    ev
}

/// Eigenvalues of the transfer matrix of direction 3 on the slice L1 x L2.
fn spectrum(l1: usize, l2: usize, beta: f64, vortex: bool) -> Vec<f64> {
    let nl = 2 * l1 * l2;
    let np = l1 * l2;
    let t = beta.tanh();
    // boundary (in sites) of each link, as a bit mask over the sites
    let mut link_boundary = vec![0u32; nl];
    for j in 0..l2 {
        for i in 0..l1 {
            let s0 = (i + l1 * j) as u32;
            let s1 = (((i + 1) % l1) + l1 * j) as u32;
            let s2 = (i + l1 * ((j + 1) % l2)) as u32;
            link_boundary[link_h(i, j, l1)] = (1u32 << s0) ^ (1u32 << s1);
            link_boundary[link_v(i, j, l1)] = (1u32 << s0) ^ (1u32 << s2);
        }
    }
    // boundary (in links) of each plaquette, as a bit mask over the links
    let mut plaq_boundary = vec![0u32; np];
    for j in 0..l2 {
        for i in 0..l1 {
            let mut m = 0u32;
            m ^= 1u32 << link_h(i, j, l1);
            m ^= 1u32 << link_v((i + 1) % l1, j, l1);
            m ^= 1u32 << link_h(i, (j + 1) % l2, l1);
            m ^= 1u32 << link_v(i, j, l1);
            plaq_boundary[i + l1 * j] = m;
        }
    }
    // mhat(U)
    let mut mhat = vec![0.0f64; 1usize << nl];
    for a in 0..(1usize << np) {
        let mut u = 0u32;
        let mut w = 1.0f64;
        for p in 0..np {
            if (a >> p) & 1 == 1 {
                u ^= plaq_boundary[p];
                w *= if vortex && p == 0 { -t } else { t };
            }
        }
        mhat[u as usize] += w;
    }
    // the cycles
    let mut cycles: Vec<u32> = Vec::new();
    for s in 0..(1u32 << nl) {
        let mut b = 0u32;
        for l in 0..nl {
            if (s >> l) & 1 == 1 {
                b ^= link_boundary[l];
            }
        }
        if b == 0 {
            cycles.push(s);
        }
    }
    let n = cycles.len();
    assert_eq!(n, 1usize << (l1 * l2 + 1));
    let half: Vec<f64> = cycles.iter().map(|s| t.powf(0.5 * s.count_ones() as f64)).collect();
    let mut a = vec![0.0f64; n * n];
    for p in 0..n {
        for q in 0..n {
            a[p * n + q] = half[p] * half[q] * mhat[(cycles[p] ^ cycles[q]) as usize];
        }
    }
    jacobi_eigenvalues(&mut a, n)
}

/// log of sum_i mu_i^l (the constant c^l is omitted).
fn logz(ev: &[f64], l: f64) -> f64 {
    let m = ev[0];
    let s: f64 = ev.iter().map(|x| (x / m).powf(l)).sum();
    l * m.ln() + s.ln()
}

fn main() {
    let mut checks = 0usize;
    let mut failures = 0usize;

    println!("# Part A: transverse growth on L1 x L2 x l, three-dimensional Z2 gauge theory");
    println!("# columns: slice beta l  p(l)  q(l)  delta(2l)  Q  identity_residual  max_i lhs/rhs  min_i delta(2^(i+1) l)/(2^i delta(2l))  max_i of the same");
    let slices: [(usize, usize); 4] = [(2, 2), (2, 3), (2, 4), (3, 3)];
    let betas = [0.10f64, 0.20, 0.30, 0.40, 0.50, 0.60];
    for &(l1, l2) in slices.iter() {
        for &beta in betas.iter() {
            let ev = spectrum(l1, l2, beta, false);
            let evv = spectrum(l1, l2, beta, true);
            let f = |l: f64| logz(&ev, l);
            let g = |l: f64| logz(&evv, l);
            for &l in [1.0f64, 2.0, 4.0, 8.0, 16.0].iter() {
                let p = 2.0 * f(l) - f(2.0 * l);
                let q = 2.0 * g(l) - g(2.0 * l);
                let d1 = f(l) - g(l);
                let d2 = f(2.0 * l) - g(2.0 * l);
                let big_q = p + d2;
                // nonnegativity
                checks += 3;
                if p < -1e-12 || q < -1e-12 || d1 < -1e-12 {
                    failures += 1;
                    println!("FAIL sign: {}x{} beta {} l {}: p {:e} q {:e} delta {:e}", l1, l2, beta, l, p, q, d1);
                }
                // the identity
                let resid = (d2 - (2.0 * d1 + q - p)).abs();
                checks += 1;
                if resid > 1e-10 {
                    failures += 1;
                    println!("FAIL identity: {}x{} beta {} l {}: {:e}", l1, l2, beta, l, resid);
                }
                // the sharp estimate for the cost of Z^v
                if q <= 1.0 / 9.0 {
                    let q2 = 2.0 * g(2.0 * l) - g(4.0 * l);
                    checks += 1;
                    if q2 > 0.58 * q * q + 1e-12 {
                        failures += 1;
                        println!("FAIL sharp: {}x{} beta {} l {}: q(2l) {:e} > 0.58 q(l)^2 {:e}", l1, l2, beta, l, q2, 0.58 * q * q);
                    }
                }
                if big_q <= 1.0 / 9.0 {
                    let mut worst = 0.0f64;
                    let mut rmin = f64::INFINITY;
                    let mut rmax = 0.0f64;
                    for i in 1..=12 {
                        let li = l * 2f64.powi(i + 1);
                        let lhs = f(li) - g(li);
                        let rhs = 2f64.powi(i) * (d2 + 0.3 * big_q * big_q);
                        checks += 1;
                        if lhs > rhs * (1.0 + 1e-9) + 1e-12 {
                            failures += 1;
                            println!("FAIL growth: {}x{} beta {} l {} i {}: {:e} > {:e}", l1, l2, beta, l, i, lhs, rhs);
                        }
                        worst = worst.max(lhs / rhs);
                        let r = lhs / (2f64.powi(i) * d2);
                        rmin = rmin.min(r);
                        rmax = rmax.max(r);
                    }
                    println!(
                        "A {}x{} {:.2} {:>2}  {:.6e}  {:.6e}  {:.6e}  {:.6e}  {:.1e}  {:.9}  {:.9}  {:.9}",
                        l1, l2, beta, l as u32, p, q, d2, big_q, resid, worst, rmin, rmax
                    );
                }
            }
        }
    }

    println!();
    println!("# Part B: the plane step at n = 1 (slices 1x2, 2x2, 2x4)");
    println!("# columns: beta l  kappa  rho(1,2)  bound (y/2)(1+y^2)  rho(2,4)  rho(1,2)^4 exp((68/25) kappa)  ratio");
    for &beta in [0.06f64, 0.08, 0.10, 0.12, 0.14].iter() {
        let e12 = spectrum(1, 2, beta, false);
        let e12v = spectrum(1, 2, beta, true);
        let e22 = spectrum(2, 2, beta, false);
        let e24 = spectrum(2, 4, beta, false);
        let e24v = spectrum(2, 4, beta, true);
        for &l in [1.0f64, 2.0, 3.0, 4.0].iter() {
            let kappa = 2.0 * logz(&e12, l) - logz(&e22, l);
            if kappa > 1.0 / 19.0 {
                continue;
            }
            let rho = |a: &[f64], b: &[f64]| -> f64 {
                let d = logz(a, l) - logz(b, l);
                (0.5 * d).tanh()
            };
            let r12 = rho(&e12, &e12v);
            let r24 = rho(&e24, &e24v);
            let y = kappa.exp() - 1.0;
            let base = 0.5 * y * (1.0 + y * y);
            let step = r12.powi(4) * (68.0 / 25.0 * kappa).exp();
            checks += 3;
            if kappa < -1e-12 {
                failures += 1;
                println!("FAIL kappa sign: beta {} l {}: {:e}", beta, l, kappa);
            }
            if r12 > base * (1.0 + 1e-9) {
                failures += 1;
                println!("FAIL base: beta {} l {}: {:e} > {:e}", beta, l, r12, base);
            }
            if r24 > step * (1.0 + 1e-3) {
                failures += 1;
                println!("FAIL plane step: beta {} l {}: {:e} > {:e}", beta, l, r24, step);
            }
            println!(
                "B {:.2} {}  {:.6e}  {:.6e}  {:.6e}  {:.6e}  {:.6e}  {:.6}",
                beta, l as u32, kappa, r12, base, r24, step, r24 / step
            );
        }
    }
    println!();
    println!("checks: {}   failures: {}", checks, failures);
    if failures == 0 {
        println!("ALL CHECKS PASSED");
    }
}
