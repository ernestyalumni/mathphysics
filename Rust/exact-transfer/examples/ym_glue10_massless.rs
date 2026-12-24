//! YM-GLUE10: maximal correlation of a core with the exterior of a block for lattice Gaussian fields.
//! Design and predictions: ledger/evidence/YM-GLUE10/registration.md. Double precision, no input.
use std::thread;

/// Box of half-width `half` in `dim` dimensions, zero boundary values outside.
struct Grid {
    dim: usize,
    half: i64,
    side: usize,
    mass_squared: f64,
}

impl Grid {
    fn new(dim: usize, half: i64, mass: f64) -> Self {
        Self { dim, half, side: (2 * half + 1) as usize, mass_squared: mass * mass }
    }
    fn len(&self) -> usize {
        self.side.pow(self.dim as u32)
    }
    fn index(&self, site: &[i64]) -> usize {
        site.iter().fold(0, |acc, &x| acc * self.side + (x + self.half) as usize)
    }
    /// out = (-Delta + M^2) v
    fn apply(&self, v: &[f64], out: &mut [f64]) {
        let diagonal = 2.0 * self.dim as f64 + self.mass_squared;
        for (o, x) in out.iter_mut().zip(v) {
            *o = diagonal * x;
        }
        let mut stride = 1;
        for _ in 0..self.dim {
            let period = stride * self.side;
            for start in (0..v.len()).step_by(period) {
                for i in start..start + period - stride {
                    out[i] -= v[i + stride];
                    out[i + stride] -= v[i];
                }
            }
            stride = period;
        }
    }
    fn solve(&self, source: usize) -> Vec<f64> {
        let n = self.len();
        let (mut x, mut r) = (vec![0.0; n], vec![0.0; n]);
        r[source] = 1.0;
        let (mut p, mut ap) = (r.clone(), vec![0.0; n]);
        let mut rr = 1.0_f64;
        for _ in 0..20 * self.side * self.dim {
            self.apply(&p, &mut ap);
            let alpha = rr / dot(&p, &ap);
            for i in 0..n {
                x[i] += alpha * p[i];
                r[i] -= alpha * ap[i];
            }
            let next = dot(&r, &r);
            if next.sqrt() < 1e-12 {
                return x;
            }
            let ratio = next / rr;
            for i in 0..n {
                p[i] = r[i] + ratio * p[i];
            }
            rr = next;
        }
        panic!("conjugate gradients did not converge");
    }
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

fn core_sites(dim: usize, a: i64) -> Vec<Vec<i64>> {
    let mut sites = vec![vec![]];
    for _ in 0..dim {
        sites = sites
            .into_iter()
            .flat_map(|s: Vec<i64>| {
                (-a..=a).map(move |x| {
                    let mut t = s.clone();
                    t.push(x);
                    t
                })
            })
            .collect();
    }
    sites
}

/// Covariance on the core, restricted to neutral functions e_i - e_last.
fn neutral_covariance(dim: usize, half: i64, mass: f64, a: i64) -> Vec<Vec<f64>> {
    let sites = core_sites(dim, a);
    let n = sites.len();
    let threads = 4;
    let mut full = vec![vec![0.0; n]; n];
    let columns: Vec<(usize, Vec<f64>)> = thread::scope(|scope| {
        let handles: Vec<_> = (0..threads)
            .map(|t| {
                let sites = &sites;
                scope.spawn(move || {
                    let grid = Grid::new(dim, half, mass);
                    (t..n)
                        .step_by(threads)
                        .map(|j| {
                            let x = grid.solve(grid.index(&sites[j]));
                            (j, sites.iter().map(|s| x[grid.index(s)]).collect())
                        })
                        .collect::<Vec<(usize, Vec<f64>)>>()
                })
            })
            .collect();
        handles.into_iter().flat_map(|h| h.join().unwrap()).collect()
    });
    for (j, column) in columns {
        for i in 0..n {
            full[i][j] = column[i];
        }
    }
    let l = n - 1;
    (0..l)
        .map(|i| (0..l).map(|j| full[i][j] - full[i][l] - full[l][j] + full[l][l]).collect())
        .collect()
}

/// Smallest eigenvalue of L^{-1} A L^{-T}, B = L L^T, by Cholesky and cyclic Jacobi.
fn smallest_generalized(a: &[Vec<f64>], b: &[Vec<f64>]) -> f64 {
    let n = a.len();
    let mut l = vec![vec![0.0; n]; n];
    for i in 0..n {
        for j in 0..=i {
            let s: f64 = (0..j).map(|k| l[i][k] * l[j][k]).sum();
            l[i][j] = if i == j { (b[i][i] - s).sqrt() } else { (b[i][j] - s) / l[j][j] };
        }
    }
    let forward = |m: &Vec<Vec<f64>>| -> Vec<Vec<f64>> {
        let mut x = m.clone();
        for c in 0..n {
            for i in 0..n {
                let s: f64 = (0..i).map(|k| l[i][k] * x[k][c]).sum();
                x[i][c] = (x[i][c] - s) / l[i][i];
            }
        }
        x
    };
    let transpose = |m: Vec<Vec<f64>>| -> Vec<Vec<f64>> { (0..n).map(|i| (0..n).map(|j| m[j][i]).collect()).collect() };
    let mut m = forward(&transpose(forward(&a.to_vec())));
    for _ in 0..60 {
        let off: f64 = (0..n).flat_map(|i| (0..i).map(move |j| (i, j))).map(|(i, j)| m[i][j] * m[i][j]).sum();
        if off < 1e-28 {
            break;
        }
        for p in 0..n {
            for q in p + 1..n {
                if m[p][q].abs() < 1e-300 {
                    continue;
                }
                let theta = (m[q][q] - m[p][p]) / (2.0 * m[p][q]);
                let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for k in 0..n {
                    let (x, y) = (m[k][p], m[k][q]);
                    m[k][p] = c * x - s * y;
                    m[k][q] = s * x + c * y;
                }
                for k in 0..n {
                    let (x, y) = (m[p][k], m[q][k]);
                    m[p][k] = c * x - s * y;
                    m[q][k] = s * x + c * y;
                }
            }
        }
    }
    (0..n).map(|i| m[i][i]).fold(f64::INFINITY, f64::min)
}

fn series(dim: usize, a: i64, blocks: &[i64], half: i64, mass: f64) {
    println!("D = {dim}, core half-width {a}, outer half-width {half}, mass {mass}");
    let whole = neutral_covariance(dim, half, mass, a);
    let mut previous: Option<(f64, f64)> = None;
    for &b in blocks {
        let lambda = smallest_generalized(&neutral_covariance(dim, b, mass, a), &whole);
        let rho_squared = 1.0 - lambda;
        let position = (b + 1) as f64;
        let corrected = (rho_squared / (1.0 - (position / (half + 1) as f64).powi(dim as i32))).sqrt();
        let scaled = corrected * position.powf(dim as f64 / 2.0);
        let slope = previous.map(|(r, x): (f64, f64)| (r / corrected).ln() / (position / x).ln());
        println!(
            "  b = {b:3}  rho = {:.8}  corrected r = {corrected:.8}  r (b+1)^(D/2) = {scaled:.5}  s = {}",
            rho_squared.sqrt(),
            slope.map_or("-".into(), |s| format!("{s:.4}"))
        );
        previous = Some((corrected, position));
    }
}

fn main() {
    series(2, 2, &[6, 12, 24, 48], 192, 0.0);
    series(3, 1, &[4, 8, 16], 40, 0.0);
    series(2, 2, &[6, 12, 24, 48], 192, 0.25);
}
