//! YM-R701 (Claude): the two-boundary mutual information against the vacuum-normalized excitation
//! weight, for positive transfer kernels.
//!
//! For a positive transfer matrix T with Perron eigenvalue lambda_0, time extent n (even) and
//! A = T^{n/2}, the opposite-slice law is p(x,y) = A(x,y)^2 / Tr T^n. With
//! s = Tr T^n / lambda_0^n - 1 and q = Tr T^{2n} / lambda_0^{2n} - 1 the seed cost is
//! kappa = 2 log(1+s) - log(1+q). The program checks the exact inequality I(X;Y) >= log(1+s),
//! measures I/(2s) as s -> 0, and compares the YM-R124 sufficient condition with a product
//! (pure) coarse anchor, I(X;Y) <= -(1/2) log((1+e^{-d})/2), with the actual kappa <= d.
//! Kernels: a lattice Schroedinger operator with a random potential, and the free ring.

type Mat = Vec<Vec<f64>>;

fn matmul(a: &Mat, b: &Mat) -> Mat {
    let n = a.len();
    let mut c = vec![vec![0.0; n]; n];
    for i in 0..n { for k in 0..n { let x = a[i][k]; for j in 0..n { c[i][j] += x * b[k][j]; } } }
    c
}

fn trace(a: &Mat) -> f64 { (0..a.len()).map(|i| a[i][i]).sum() }

/// Perron eigenvalue of a symmetric positive semidefinite matrix with a positive Perron vector.
fn perron(a: &Mat) -> f64 {
    let n = a.len();
    let mut v = vec![1.0; n];
    let mut lambda = 0.0;
    for _ in 0..20000 {
        let w: Vec<f64> = (0..n).map(|i| (0..n).map(|j| a[i][j] * v[j]).sum()).collect();
        let norm = w.iter().map(|x| x * x).sum::<f64>().sqrt();
        let next = w.iter().zip(&v).map(|(x, y)| x * y).sum::<f64>() / v.iter().map(|x| x * x).sum::<f64>();
        v = w.iter().map(|x| x / norm).collect();
        if (next - lambda).abs() <= 1e-15 * next { lambda = next; break; }
        lambda = next;
    }
    lambda
}

fn kernel(sites: usize, potential: &[f64]) -> Mat {
    // T = (I - H/8)^2 with H = -Laplacian(ring) + V; spectrum of H in [0, 4 + max V] stays below 8.
    let mut b = vec![vec![0.0; sites]; sites];
    for i in 0..sites {
        b[i][i] = 1.0 - (2.0 + potential[i]) / 8.0;
        b[i][(i + 1) % sites] += 1.0 / 8.0;
        b[i][(i + sites - 1) % sites] += 1.0 / 8.0;
    }
    matmul(&b, &b)
}

fn analyse(name: &str, t: &Mat, max_n: usize, every: usize) {
    let lambda0 = perron(t);
    let n_sites = t.len();
    let scaled: Mat = t.iter().map(|r| r.iter().map(|x| x / lambda0).collect()).collect();
    println!("== {name}: {n_sites} states");
    println!("   n      s            q            kappa        I(X;Y)       I/(2s)   I>=log(1+s)  kappa<=1/45  R13: 2I<=1/45  R124(2) pure: I<=budget");
    let budget = -0.5 * ((1.0 + (-1.0f64 / 45.0).exp()) / 2.0).ln();
    let mut half = scaled.clone(); // scaled^(n/2)
    let mut half_power = 1usize;
    for n in (2..=max_n).step_by(2) {
        while half_power < n / 2 { half = matmul(&half, &scaled); half_power += 1; }
        let full = matmul(&half, &half); // scaled^n
        let s = trace(&full) - 1.0;
        let q = trace(&matmul(&full, &full)) - 1.0;
        let kappa = 2.0 * (1.0 + s).ln() - (1.0 + q).ln();
        let z: f64 = half.iter().flatten().map(|a| a * a).sum();
        let px: Vec<f64> = (0..n_sites).map(|x| (0..n_sites).map(|y| half[x][y] * half[x][y]).sum::<f64>() / z).collect();
        let mut info = 0.0;
        for x in 0..n_sites { for y in 0..n_sites {
            let p = half[x][y] * half[x][y] / z;
            if p > 0.0 { info += p * (p / (px[x] * px[y])).ln(); }
        } }
        let print = n <= 4 || n % every == 0 || (kappa <= 1.0 / 45.0 && kappa > 0.0205) || (2.0 * info <= 1.0 / 45.0 && 2.0 * info > 0.0217) || (info <= budget && info > 0.0054);
        if print && s > 1e-9 {
            println!("{n:5} {s:12.6e} {q:12.6e} {kappa:12.6e} {info:12.6e} {:8.4} {:>12} {:>12} {:>14} {:>12}",
                info / (2.0 * s), info >= (1.0 + s).ln() * (1.0 - 1e-12), kappa <= 1.0 / 45.0, 2.0 * info <= 1.0 / 45.0, info <= budget);
        }
        if s < 1e-9 { break; }
    }
}

fn main() {
    println!("YM-R701 two-boundary information check (Claude)");
    let d45: f64 = 1.0 / 45.0;
    let d80: f64 = 1.0 / 80.0;
    for (label, d) in [("1/45", d45), ("1/80", d80)] {
        let budget = -0.5 * ((1.0 + (-d).exp()) / 2.0).ln();
        let s_pure = budget.exp() - 1.0;
        let s_direct = (d / 2.0).exp() - 1.0;
        let y = d.exp() - 1.0;
        let s_necessary = y / (1.0 + (1.0 - y * y).sqrt());
        println!("d = {label}: R124 pure-anchor budget {budget:.10}; it requires s <= {s_pure:.10}; direct sufficient s <= {s_direct:.10}; necessary s <= {s_necessary:.10}; ratio {:.4}",
            s_direct / s_pure);
    }
    println!("Maxwell first shell on the torus of side 2L at time L: 12 e^-pi = {:.6}; one-oscillator cost log((1+e^-pi)/(1-e^-pi)) = {:.6}",
        12.0 * (-std::f64::consts::PI).exp(), ((1.0 + (-std::f64::consts::PI).exp()) / (1.0 - (-std::f64::consts::PI).exp())).ln());
    let sites = 48;
    let mut state: u64 = 0x2545F4914F6CDD1D;
    let potential: Vec<f64> = (0..sites).map(|_| { state ^= state << 13; state ^= state >> 7; state ^= state << 17; 2.0 * (state >> 11) as f64 / (1u64 << 53) as f64 }).collect();
    analyse("ring with random potential in [0,2]", &kernel(sites, &potential), 400, 40);
    analyse("free ring (degenerate excited pairs)", &kernel(sites, &vec![0.0; sites]), 2400, 200);
    // HEURISTIC, not evidence: the vacuum-normalized weight on the spatial torus of side 2L at time L,
    // from three single electric-flux sectors with E = sigma*(2L) - pi/(3*(2L)) (string with the
    // universal Luescher term) and a nonrelativistic 0++ glueball gas with m = 3.7 sqrt(sigma).
    println!("HEURISTIC s(L) on the torus of side 2L, x = L sqrt(sigma), m(0++) = 3.7 sqrt(sigma):");
    println!("   x     flux        glueball     s            2 log(1+s)");
    for i in 0..=18 {
        let x = 1.5 + 0.05 * i as f64;
        let flux = 3.0 * (-(2.0 * x * x) + std::f64::consts::PI / 6.0).exp();
        let ml = 3.7 * x;
        let glue = 8.0 / (2.0 * std::f64::consts::PI).powf(1.5) * ml.powf(1.5) * (-ml).exp();
        let s = flux + glue;
        println!("{x:6.2} {flux:11.4e} {glue:11.4e} {s:11.4e} {:11.4e}", 2.0 * (1.0 + s).ln());
    }
}
