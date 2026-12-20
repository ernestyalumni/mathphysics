//! Numerical check (floating point, not a proof) of the nuisance bounds of N28 and N28b on random finite
//! transfer spectra and random bounded real symmetric observables. Standard library only.
//!   rustc -O --edition 2021 -o nuisance_check nuisance_check.rs && ./nuisance_check
//! For a spectrum with vacuum eigenvalue 1 and excited weights x_i = lambda_i^n, sum x_i < g*, T = 4n, and a
//! symmetric O with operator norm 1, it forms Z C(t) = sum_ij O_ij^2 lambda_i^(T-t) lambda_j^t exactly (up to
//! rounding) and compares the nuisance part N_t = Z C(t) - B_t with the registered allowances.

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
}

fn jacobi_norm(a: &Vec<Vec<f64>>) -> f64 {
    let n = a.len();
    let mut a = a.clone();
    for _ in 0..100 {
        let mut off = 0.0;
        for i in 0..n {
            for j in 0..n {
                if i != j {
                    off += a[i][j] * a[i][j];
                }
            }
        }
        if off < 1e-26 {
            break;
        }
        for p in 0..n - 1 {
            for q in p + 1..n {
                if a[p][q].abs() < 1e-18 {
                    continue;
                }
                let theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
                let t = if theta == 0.0 { 1.0 } else { theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt()) };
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
    (0..n).map(|i| a[i][i].abs()).fold(0.0, f64::max)
}

fn main() {
    let n_exc = 6usize;
    let dim = n_exc + 1;
    let n = 6usize;
    let tt = 4 * n;
    let gstar = 0.0113f64;
    let mut rng = Rng(0x9E3779B97F4A7C15);
    let trials = 200_000;
    let mut worst = [0.0f64; 6]; // plain/N28, rest/N28, plain/N28b, rest/N28b, E-like (norm 2), q margin
    let mut violations = 0usize;
    for trial in 0..trials {
        // excited weights
        let mut raw: Vec<f64> = (0..n_exc).map(|_| rng.next().powi(3) + 1e-12).collect();
        if trial % 7 == 0 {
            raw[0] *= 1e4; // one dominant state
        }
        let tot: f64 = raw.iter().sum();
        let u = if trial % 5 == 0 { 0.9999 } else { rng.next() };
        let x: Vec<f64> = raw.iter().map(|r| r / tot * u * gstar).collect();
        let mut lam = vec![1.0f64];
        for xi in x.iter() {
            lam.push(xi.powf(1.0 / n as f64));
        }
        let z: f64 = lam.iter().map(|l| l.powi(tt as i32)).sum();
        // observable
        let rest = trial % 2 == 1;
        let mut o = vec![vec![0.0f64; dim]; dim];
        for i in 0..dim {
            for j in i..dim {
                let v = 2.0 * rng.next() - 1.0;
                o[i][j] = v;
                o[j][i] = v;
            }
        }
        if !rest {
            o[0][0] = 0.0;
        }
        if trial % 3 == 0 {
            // sparse excited-excited and vacuum-excited emphasis
            for i in 1..dim {
                for j in 1..dim {
                    if i != j && rng.next() < 0.5 {
                        o[i][j] = 0.0;
                        o[j][i] = 0.0;
                    }
                }
            }
        }
        let nrm = jacobi_norm(&o);
        if nrm == 0.0 {
            continue;
        }
        for i in 0..dim {
            for j in 0..dim {
                o[i][j] /= nrm;
            }
        }
        // thermal mean subtraction for the rest class
        let mut oo = o.clone();
        if rest {
            let mt: f64 = (0..dim).map(|i| lam[i].powi(tt as i32) * o[i][i]).sum::<f64>() / z;
            for i in 0..dim {
                oo[i][i] -= mt;
            }
        }
        // allowances: N28 and N28b with random certified lower weights
        let counted: Vec<bool> = (0..n_exc).map(|_| rng.next() < 0.7).collect();
        let y: Vec<f64> = (0..n_exc).map(|i| if counted[i] { x[i] * rng.next() } else { 0.0 }).collect();
        let s: f64 = y.iter().sum();
        let m = y.iter().cloned().fold(0.0, f64::max);
        let q = gstar - s + m;
        // every excitation weight must be below q
        for i in 0..n_exc {
            if x[i] >= q {
                violations += 1;
                println!("q violated: trial {trial}");
            }
        }
        let h28 = gstar.powi(4);
        let h28b = q.powi(3) * gstar;
        for t in 0..=tt / 2 {
            let mut zc = 0.0;
            let mut b = 0.0;
            for i in 0..dim {
                for j in 0..dim {
                    zc += oo[i][j] * oo[i][j] * lam[i].powi((tt - t) as i32) * lam[j].powi(t as i32);
                }
            }
            for i in 1..dim {
                b += oo[0][i] * oo[0][i] * (lam[i].powi(t as i32) + lam[i].powi((tt - t) as i32));
            }
            let nuis = zc - b; // |O'_00|^2 + R_t
            if nuis < -1e-15 {
                violations += 1;
                println!("negative nuisance {nuis} at trial {trial} t {t}");
            }
            if !rest {
                worst[0] = worst[0].max(nuis / h28);
                worst[2] = worst[2].max(nuis / h28b);
                if nuis > h28 * (1.0 + 1e-9) || nuis > h28b * (1.0 + 1e-9) {
                    violations += 1;
                    println!("plain bound violated: trial {trial} t {t} nuis {nuis:e} N28 {h28:e} N28b {h28b:e}");
                }
            } else {
                let d28 = 4.0 * (h28 + h28 * h28);
                let d28b = 4.0 * (h28b + h28b * h28b);
                worst[1] = worst[1].max(nuis / d28);
                worst[3] = worst[3].max(nuis / d28b);
                if nuis > d28 * (1.0 + 1e-9) || nuis > d28b * (1.0 + 1e-9) {
                    violations += 1;
                    println!("rest bound violated: trial {trial} t {t} nuis {nuis:e} N28 {d28:e} N28b {d28b:e}");
                }
            }
        }
        worst[5] = worst[5].max(h28b / h28);
    }
    println!("trials {trials}; violations {violations}");
    println!("max nuisance / allowance: plain N28 {:.4}, rest N28 {:.4}, plain N28b {:.4}, rest N28b {:.4}; max H/g*^4 {:.4}", worst[0], worst[1], worst[2], worst[3], worst[5]);
}
