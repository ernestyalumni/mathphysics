//! YM-N41F11y: controls of the row-diameter lemma of YM-N38k and of its use.
//!
//! 1. Random search over finite probability spaces for the largest ratio of
//!    the left and right sides of N38k (2) and (4).
//! 2. One-plaquette SU(2) ring on class angles: the conditional operators
//!    K_1 and K_2 from the joint law, for P = 3..6, every pin node and every
//!    2 <= t <= P-1, against v(e)^2 and against (1+q)K_1 - K_2 <= q.
#[path = "support/ym_n41f11y_common.rs"]
mod common;
use common::{jacobi_eigen, Rng};
use std::f64::consts::PI;

fn normalize(l: &[f64], v: &mut [f64], e: f64) {
    // Positive density of mean one with variance at most e.
    v.iter_mut().for_each(|x| *x = x.max(0.0));
    let m: f64 = l.iter().zip(v.iter()).map(|(p, x)| p * x).sum();
    if m <= 0.0 {
        v.iter_mut().for_each(|x| *x = 1.0);
        return;
    }
    v.iter_mut().for_each(|x| *x /= m);
    let s: f64 = l.iter().zip(v.iter()).map(|(p, x)| p * (x - 1.0) * (x - 1.0)).sum();
    if s > e {
        v.iter_mut().for_each(|x| *x = 1.0 + (*x - 1.0) * (e / s).sqrt());
    }
}
fn diameter(l: &[f64], f: &[f64], p: &[f64], r: &[f64]) -> f64 {
    let c = |g: &[f64]| (0..l.len()).map(|i| l[i] * f[i] * g[i]).sum::<f64>();
    let (a, b) = (c(p), c(r));
    0.5 * (0..l.len()).map(|i| l[i] * f[i] * (p[i] / a - r[i] / b).abs()).sum::<f64>()
}

fn search() {
    let mut rng = Rng(4242);
    for e in [0.02, 0.1, 5.0 / 24.0, 0.35] {
        let (mut best, mut best_h): (f64, f64) = (0.0, 0.0);
        for start in 0..400 {
            let n = 2 + start % 5;
            let mut z: Vec<f64> = (0..4 * n).map(|_| rng.normal()).collect();
            let eval = |z: &[f64]| {
                let t: f64 = z[..n].iter().map(|x| x.exp()).sum();
                let l: Vec<f64> = z[..n].iter().map(|x| x.exp() / t).collect();
                let part = |k: usize| {
                    let mut v: Vec<f64> = z[k * n..(k + 1) * n].iter().map(|x| 1.0 + x).collect();
                    normalize(&l, &mut v, e);
                    v
                };
                let (f, p, r) = (part(1), part(2), part(3));
                let mut h: f64 = 0.0;
                for set in 1..(1usize << n) - 1 {
                    let a: f64 = (0..n).filter(|i| set >> i & 1 == 1).map(|i| l[i] * f[i]).sum();
                    h = h.max((0..n).map(|i| l[i] * (f[i] * ((set >> i & 1) as f64 - a)).powi(2)).sum());
                }
                (diameter(&l, &f, &p, &r) * (1.0 - e) / e.sqrt(), h * 4.0 / (1.0 + e).powi(2))
            };
            for target in 0..2 {
                let pick = |v: (f64, f64)| if target == 0 { v.0 } else { v.1 };
                let (mut cur, mut step) = (pick(eval(&z)), 0.5);
                for _ in 0..3000 {
                    let y: Vec<f64> = z.iter().map(|x| x + step * rng.normal()).collect();
                    let v = pick(eval(&y));
                    if v > cur {
                        cur = v;
                        z = y;
                        step *= 1.3;
                    } else {
                        step = (step * 0.95f64).max(1e-7);
                    }
                }
                if target == 0 { best = best.max(cur) } else { best_h = best_h.max(cur) }
            }
        }
        println!("e = {e:.4}: largest diameter / (4) = {best:.6}; largest residual norm / (2) = {best_h:.6}");
    }
}

fn ratios(beta: f64, count: usize) -> Vec<f64> {
    let x = beta / 2.0;
    let s = |n: usize| {
        let mut t = x.powi(n as i32) / (1..=n + 1).map(|k| k as f64).product::<f64>();
        let mut sum = t;
        for k in 1..60 {
            t *= x * x / (k * (k + n + 1)) as f64;
            sum += t;
        }
        sum
    };
    (0..count).map(|n| s(n) / s(0)).collect()
}

fn ring() {
    let n = 26;
    let theta: Vec<f64> = (1..=n).map(|k| PI * k as f64 / (n + 1) as f64).collect();
    for (len, bt, bs) in [(4, 2.3898, 2.3898), (2, 2.3898, 2.3898), (1, 1.2, 2.3898), (2, 2.3898, -1.0), (1, 1.0, 0.0)] {
        let al = ratios(bt, 24);
        let chi = |j: usize, t: f64| ((j + 1) as f64 * t).sin() / t.sin();
        let w: Vec<f64> = theta.iter().map(|t| 2.0 / (n + 1) as f64 * t.sin().powi(2)).collect();
        let h: Vec<f64> = theta.iter().map(|t| (0.5 * bs * t.cos()).exp()).collect();
        let d: Vec<Vec<f64>> = theta
            .iter()
            .map(|&a| theta.iter().map(|&b| (0..24).map(|j| al[j].powi(len) * chi(j, a) * chi(j, b)).sum()).collect())
            .collect();
        let z: f64 = (0..n).map(|i| w[i] * h[i] * h[i]).sum();
        let l: Vec<f64> = (0..n).map(|i| w[i] * h[i] * h[i] / z).collect();
        let e = d
            .iter()
            .map(|r| {
                let m: f64 = (0..n).map(|i| l[i] * r[i]).sum();
                (0..n).map(|i| l[i] * (r[i] / m - 1.0).powi(2)).sum::<f64>()
            })
            .fold(0.0, f64::max);
        let v2 = e / (1.0 - e).powi(2);
        let q = e / (1.0 - 3.0 * e + e * e);
        // Transfer with half weights and its powers, integrated with w.
        let t1: Vec<Vec<f64>> = (0..n).map(|i| (0..n).map(|j| h[i] * d[i][j] * h[j]).collect()).collect();
        let mut pw = vec![vec![], t1.clone()];
        for k in 2..6 {
            let p: Vec<Vec<f64>> = (0..n)
                .map(|i| (0..n).map(|j| (0..n).map(|m| pw[k - 1][i][m] * w[m] * t1[m][j]).sum()).collect())
                .collect();
            pw.push(p);
        }
        let (mut top1, mut top2, mut tv, mut cases) = (0.0f64, f64::NEG_INFINITY, 0.0f64, 0);
        let mut tightest = 0.0f64;
        for p in 3..=6usize {
            for t in 2..p {
                for b in 0..n {
                    // Joint law of (X_{t-j}, X_t) given X_0 = b.
                    let op = |j: usize| -> Vec<Vec<f64>> {
                        if t == j {
                            // The ancestor is the pin: projection on constants.
                            let nu: Vec<f64> = (0..n).map(|y| w[y] * pw[t][b][y] * pw[p - t][y][b]).collect();
                            let s: f64 = nu.iter().sum();
                            return (0..n).map(|y| (0..n).map(|y2| (nu[y] * nu[y2]).sqrt() / s).collect()).collect();
                        }
                        let mut joint: Vec<Vec<f64>> = (0..n)
                            .map(|x| (0..n).map(|y| w[x] * pw[t - j][b][x] * pw[j][x][y] * w[y] * pw[p - t][y][b]).collect())
                            .collect();
                        let s: f64 = joint.iter().flatten().sum();
                        joint.iter_mut().flatten().for_each(|c| *c /= s);
                        let mu: Vec<f64> = joint.iter().map(|r| r.iter().sum()).collect();
                        let nu: Vec<f64> = (0..n).map(|y| joint.iter().map(|r| r[y]).sum()).collect();
                        (0..n)
                            .map(|y| {
                                (0..n)
                                    .map(|y2| (0..n).map(|x| joint[x][y] * joint[x][y2] / mu[x]).sum::<f64>() / (nu[y] * nu[y2]).sqrt())
                                    .collect()
                            })
                            .collect()
                    };
                    let nu: Vec<f64> = (0..n).map(|y| w[y] * pw[t][b][y] * pw[p - t][y][b]).collect();
                    let s: f64 = nu.iter().sum();
                    let c: Vec<f64> = nu.iter().map(|x| (x / s).sqrt()).collect();
                    let (k1, k2) = (op(1), op(2));
                    let centered = |m: &dyn Fn(usize, usize) -> f64, shift: f64| {
                        let a: Vec<Vec<f64>> = (0..n).map(|i| (0..n).map(|j| m(i, j) - shift * c[i] * c[j]).collect()).collect();
                        jacobi_eigen(a).0.into_iter().fold(f64::NEG_INFINITY, f64::max)
                    };
                    let a = centered(&|i, j| k1[i][j], 1.0);
                    let g = centered(&|i, j| (1.0 + q) * k1[i][j] - k2[i][j], q);
                    top1 = top1.max(a);
                    top2 = top2.max(g);
                    tightest = tightest.max(a - g / (1.0 + q));
                    // Row diameters in both directions from the joint law.
                    let rows = |fwd: bool| {
                        let r: Vec<Vec<f64>> = (0..n)
                            .map(|x| {
                                let v: Vec<f64> = (0..n)
                                    .map(|y| t1[x][y] * w[y] * if fwd { pw[p - t][y][b] } else { pw[t - 1][b][y] })
                                    .collect();
                                let s: f64 = v.iter().sum();
                                v.iter().map(|c| c / s).collect()
                            })
                            .collect();
                        let mut best = 0.0f64;
                        for x in 0..n {
                            for y in 0..x {
                                best = best.max(0.5 * (0..n).map(|i| (r[x][i] - r[y][i]).abs()).sum::<f64>());
                            }
                        }
                        best
                    };
                    tv = tv.max(rows(true)).max(rows(false));
                    cases += 1;
                }
            }
        }
        println!(
            "rim length {len}, bt {bt}, bs {bs}: e {e:.5}, v(e)^2 {v2:.5}, q {q:.5}; {cases} cases: largest row diameter^2 {:.5}, centered K_1 {top1:.5} (q/(1+q) = {:.5}), centered (1+q)K_1-K_2 {top2:.5}",
            tv * tv,
            q / (1.0 + q)
        );
    }
}

fn main() {
    search();
    ring();
}
