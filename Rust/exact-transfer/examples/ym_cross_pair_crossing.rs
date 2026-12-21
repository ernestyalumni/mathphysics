//! YM-CROSS: the pair gate of two overlapping blocks in two dimensions, with and without a
//! crossing of the block boundaries (registration `ledger/evidence/YM-CROSS/registration.md`).
//!
//! Blocks V_0 = [0, n+h)^2 and V_e = e n + [0, n+h)^2, h = n/2, on the pinned union U. The field has
//! precision (4 + m^2) on the diagonal and -1 on neighbors in U. The pair deviation sigma = 1 - gate is
//! the maximal canonical correlation between the fields on V_e \ V_0 and V_0 \ V_e, which equals that of
//! their boundary layers LA (sites of V_e \ V_0 adjacent to V_0) and LB (sites of V_0 \ V_e adjacent to V_e).
//!
//! Usage: `ym_cross_pair_crossing` runs V1, V2 and the main cases of the registration, in that order.

use std::time::Instant;

struct Region {
    size: i64,
    index: Vec<usize>, // size*size, usize::MAX outside the union
    sites: Vec<(i64, i64)>,
    v0: Vec<bool>,
    ve: Vec<bool>,
}

fn region(n: i64, h: i64, e: (i64, i64)) -> Region {
    let b = n + h;
    let size = b + n * e.0.max(e.1);
    let mut index = vec![usize::MAX; (size * size) as usize];
    let (mut sites, mut v0, mut ve) = (Vec::new(), Vec::new(), Vec::new());
    for y in 0..size {
        for x in 0..size {
            let a = x < b && y < b;
            let c = x >= e.0 * n && x < e.0 * n + b && y >= e.1 * n && y < e.1 * n + b;
            if a || c {
                index[(y * size + x) as usize] = sites.len();
                sites.push((x, y));
                v0.push(a);
                ve.push(c);
            }
        }
    }
    Region { size, index, sites, v0, ve }
}

impl Region {
    fn at(&self, x: i64, y: i64) -> Option<usize> {
        if x < 0 || y < 0 || x >= self.size || y >= self.size {
            return None;
        }
        let i = self.index[(y * self.size + x) as usize];
        if i == usize::MAX { None } else { Some(i) }
    }
    fn neighbors(&self, i: usize) -> impl Iterator<Item = usize> + '_ {
        let (x, y) = self.sites[i];
        [(x - 1, y), (x + 1, y), (x, y - 1), (x, y + 1)].into_iter().filter_map(move |(a, b)| self.at(a, b))
    }
}

/// Lower banded Cholesky factor of the precision on the union.
struct Band {
    n: usize,
    bw: usize,
    l: Vec<f64>,
}

impl Band {
    fn factor(r: &Region, m2: f64) -> Band {
        let n = r.sites.len();
        let mut bw = 0;
        for i in 0..n {
            for j in r.neighbors(i) {
                if j < i {
                    bw = bw.max(i - j);
                }
            }
        }
        let w = bw + 1;
        let mut l = vec![0.0; n * w];
        for i in 0..n {
            l[i * w + bw] = 4.0 + m2;
            for j in r.neighbors(i) {
                if j < i {
                    l[i * w + bw - (i - j)] = -1.0;
                }
            }
        }
        for i in 0..n {
            let lo = i.saturating_sub(bw);
            for j in lo..=i {
                let from = lo.max(j.saturating_sub(bw));
                let (ri, rj) = (i * w + bw - i, j * w + bw - j); // row offsets: entry k at r + k
                let mut s = l[ri + j];
                for k in from..j {
                    s -= l[ri + k] * l[rj + k];
                }
                if i == j {
                    assert!(s > 0.0, "not positive definite at {i}");
                    l[ri + i] = s.sqrt();
                } else {
                    l[ri + j] = s / l[rj + j];
                }
            }
        }
        Band { n, bw, l }
    }
    fn solve(&self, b: &mut [f64]) {
        let w = self.bw + 1;
        for i in 0..self.n {
            let r = i * w + self.bw - i;
            let mut s = b[i];
            for k in i.saturating_sub(self.bw)..i {
                s -= self.l[r + k] * b[k];
            }
            b[i] = s / self.l[r + i];
        }
        for i in (0..self.n).rev() {
            let r = i * w + self.bw - i;
            b[i] /= self.l[r + i];
            let x = b[i];
            for k in i.saturating_sub(self.bw)..i {
                b[k] -= self.l[r + k] * x;
            }
        }
    }
}

/// Dense lower Cholesky factor of a symmetric positive definite matrix.
fn chol(a: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let n = a.len();
    let mut l = vec![vec![0.0; n]; n];
    for i in 0..n {
        for j in 0..=i {
            let mut s = a[i][j];
            for k in 0..j {
                s -= l[i][k] * l[j][k];
            }
            if i == j {
                assert!(s > 0.0, "layer covariance not positive definite");
                l[i][i] = s.sqrt();
            } else {
                l[i][j] = s / l[j][j];
            }
        }
    }
    l
}

/// Largest eigenvalue of a symmetric matrix by cyclic Jacobi rotations.
fn top_eigenvalue(mut a: Vec<Vec<f64>>) -> f64 {
    let n = a.len();
    for _ in 0..100 {
        let off: f64 = (0..n).flat_map(|i| (0..i).map(move |j| (i, j))).map(|(i, j)| a[i][j] * a[i][j]).sum();
        if off < 1e-30 {
            break;
        }
        for p in 0..n {
            for q in p + 1..n {
                if a[p][q].abs() < 1e-300 {
                    continue;
                }
                let theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
                let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for k in 0..n {
                    let (x, y) = (a[k][p], a[k][q]);
                    a[k][p] = c * x - s * y;
                    a[k][q] = s * x + c * y;
                }
                for k in 0..n {
                    let (x, y) = (a[p][k], a[q][k]);
                    a[p][k] = c * x - s * y;
                    a[q][k] = s * x + c * y;
                }
            }
        }
    }
    (0..n).map(|i| a[i][i]).fold(f64::NEG_INFINITY, f64::max)
}

/// Maximal canonical correlation between the fields on two disjoint site sets.
fn canonical(band: &Band, sa: &[usize], sb: &[usize]) -> f64 {
    let all: Vec<usize> = sa.iter().chain(sb).copied().collect();
    let mut cov = vec![vec![0.0; all.len()]; all.len()];
    let mut rhs = vec![0.0; band.n];
    for (c, &s) in all.iter().enumerate() {
        rhs.iter_mut().for_each(|v| *v = 0.0);
        rhs[s] = 1.0;
        band.solve(&mut rhs);
        for (r, &t) in all.iter().enumerate() {
            cov[r][c] = rhs[t];
        }
    }
    let (na, nb) = (sa.len(), sb.len());
    let caa: Vec<Vec<f64>> = (0..na).map(|i| cov[i][..na].to_vec()).collect();
    let cbb: Vec<Vec<f64>> = (0..nb).map(|i| cov[na + i][na..].to_vec()).collect();
    let la = chol(&caa);
    let lb = chol(&cbb);
    // X = L_A^{-1} C_AB, then N = L_B^{-1} X^T, so N^T = L_A^{-1} C_AB L_B^{-T}.
    let mut x: Vec<Vec<f64>> = (0..na).map(|i| cov[i][na..].to_vec()).collect();
    for j in 0..nb {
        for i in 0..na {
            let s: f64 = (0..i).map(|k| la[i][k] * x[k][j]).sum();
            x[i][j] = (x[i][j] - s) / la[i][i];
        }
    }
    let mut y: Vec<Vec<f64>> = (0..nb).map(|j| (0..na).map(|i| x[i][j]).collect()).collect();
    for c in 0..na {
        for i in 0..nb {
            let s: f64 = (0..i).map(|k| lb[i][k] * y[k][c]).sum();
            y[i][c] = (y[i][c] - s) / lb[i][i];
        }
    }
    let gram: Vec<Vec<f64>> = (0..nb).map(|i| (0..nb).map(|j| (0..na).map(|k| y[i][k] * y[j][k]).sum()).collect()).collect();
    top_eigenvalue(gram).max(0.0).sqrt()
}

/// Boundary layers LA and LB of the registration.
fn layers(r: &Region) -> (Vec<usize>, Vec<usize>) {
    let la = (0..r.sites.len()).filter(|&i| r.ve[i] && !r.v0[i] && r.neighbors(i).any(|j| r.v0[j])).collect();
    let lb = (0..r.sites.len()).filter(|&i| r.v0[i] && !r.ve[i] && r.neighbors(i).any(|j| r.ve[j])).collect();
    (la, lb)
}

fn sigma(n: i64, e: (i64, i64), ml: f64) -> f64 {
    let r = region(n, n / 2, e);
    let band = Band::factor(&r, (ml / n as f64).powi(2));
    let (la, lb) = layers(&r);
    canonical(&band, &la, &lb)
}

fn strip_exact(n: i64) -> f64 {
    let w = (n + n / 2 + 1) as f64;
    let mut best: f64 = 0.0;
    for k in 1..(w as i64) {
        let ch = 2.0 - (std::f64::consts::PI * k as f64 / w).cos();
        let th = ch.acosh();
        best = best.max((th * n as f64).sinh() / (th * w).sinh());
    }
    best
}

fn main() {
    // V1: the layer reduction against the full complements, n = 4.
    let r = region(4, 2, (1, 1));
    let band = Band::factor(&r, 0.0);
    let (la, lb) = layers(&r);
    let full_a: Vec<usize> = (0..r.sites.len()).filter(|&i| r.ve[i] && !r.v0[i]).collect();
    let full_b: Vec<usize> = (0..r.sites.len()).filter(|&i| r.v0[i] && !r.ve[i]).collect();
    let (s_layers, s_full) = (canonical(&band, &la, &lb), canonical(&band, &full_a, &full_b));
    let v1 = (s_layers - s_full).abs() <= 1e-9;
    println!("V1 n=4 layers={s_layers:.12} full={s_full:.12} |A|={} |B|={} {}", full_a.len(), full_b.len(), if v1 { "PASS" } else { "FAIL" });

    // V2: parallel interfaces against the exact discrete strip formula.
    let limit = (2.0 * std::f64::consts::PI / 3.0).sinh() / std::f64::consts::PI.sinh();
    let mut v2 = true;
    for n in [4, 8, 16, 32, 64] {
        let (s, x) = (sigma(n, (1, 0), 0.0), strip_exact(n));
        let ok = (s - x).abs() <= 1e-9;
        v2 &= ok;
        println!("V2 e=(1,0) n={n} sigma={s:.12} exact={x:.12} limit={limit:.12} {}", if ok { "PASS" } else { "FAIL" });
    }
    if !(v1 && v2) {
        println!("STOP: validation failed; main run not started");
        std::process::exit(1);
    }

    // Main: crossing interfaces.
    let c = std::f64::consts::PI.powi(4) / 16.0;
    for ml in [0.0, 4.0] {
        for n in [4, 8, 16, 32, 64, 128] {
            let t = Instant::now();
            let s = sigma(n, (1, 1), ml);
            let b = (c / (0.5 - s)).sqrt() - (n as f64).ln();
            println!("MAIN e=(1,1) ml={ml} n={n} sigma={s:.12} half_minus_sigma={:.12} b={b:.6} seconds={:.1}", 0.5 - s, t.elapsed().as_secs_f64());
        }
    }
}
