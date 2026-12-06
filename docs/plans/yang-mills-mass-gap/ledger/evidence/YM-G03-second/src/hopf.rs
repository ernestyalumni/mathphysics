//! Product quadrature on S^3 in Hopf coordinates, exact for polynomials of bounded degree.
//!
//! u = (sqrt(1-s) cos x1, sqrt(1-s) sin x1, sqrt(s) cos x2, sqrt(s) sin x2): the uniform
//! probability measure on S^3 is ds dx1 dx2 / (4 pi^2) with s uniform on [0,1]. For a
//! polynomial of degree <= d, averaging x1 and x2 over m >= d+1 equally spaced points is
//! exact (trigonometric polynomials of degree < m), and what remains is a polynomial in s
//! of degree <= d/2, integrated exactly by g Gauss-Legendre nodes when 2g-1 >= d/2.
//! So the rule is exact up to floating-point rounding. Weights are positive and sum to 1.
use crate::alg::Quat;

pub struct S3Rule {
    pub pts: Vec<Quat<f64>>,
    pub wts: Vec<f64>,
    pub degree: usize,
}

pub fn gauss_legendre01(n: usize) -> (Vec<f64>, Vec<f64>) {
    let mut xs = Vec::with_capacity(n);
    let mut ws = Vec::with_capacity(n);
    let eval = |z: f64| -> (f64, f64) {
        let (mut p1, mut p2) = (1.0f64, 0.0f64);
        for j in 0..n {
            let p3 = p2;
            p2 = p1;
            p1 = ((2 * j + 1) as f64 * z * p2 - j as f64 * p3) / (j + 1) as f64;
        }
        let pp = n as f64 * (z * p1 - p2) / (z * z - 1.0);
        (p1, pp)
    };
    for i in 0..n {
        let mut z = (std::f64::consts::PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos();
        for _ in 0..200 {
            let (p1, pp) = eval(z);
            let dz = p1 / pp;
            z -= dz;
            if dz.abs() < 1e-16 {
                break;
            }
        }
        let (_, pp) = eval(z);
        let w = 2.0 / ((1.0 - z * z) * pp * pp);
        xs.push((1.0 - z) / 2.0);
        ws.push(w / 2.0);
    }
    (xs, ws)
}

pub fn s3_rule(d: usize) -> S3Rule {
    let m = d + 1;
    let g = (d / 2) / 2 + 1;
    let (s, ws) = gauss_legendre01(g);
    let mut pts = Vec::new();
    let mut wts = Vec::new();
    let tp = 2.0 * std::f64::consts::PI;
    for (si, wi) in s.iter().zip(ws.iter()) {
        let r0 = (1.0 - si).sqrt();
        let r1 = si.sqrt();
        for j in 0..m {
            let a = tp * j as f64 / m as f64;
            for k in 0..m {
                let bb = tp * k as f64 / m as f64;
                pts.push(Quat([r0 * a.cos(), r0 * a.sin(), r1 * bb.cos(), r1 * bb.sin()]));
                wts.push(wi / (m * m) as f64);
            }
        }
    }
    S3Rule { pts, wts, degree: d }
}

/// Integral over S^3 x S^3 of a vector-valued integrand; parallel over the first factor,
/// compensated summation inside each thread.
pub fn integrate2<F>(ru: &S3Rule, rv: &S3Rule, nout: usize, f: F) -> Vec<f64>
where
    F: Fn(&Quat<f64>, &Quat<f64>, &mut [f64]) + Sync,
{
    let nthreads = std::thread::available_parallelism().map(|n| n.get()).unwrap_or(4);
    let chunk = ru.pts.len().div_ceil(nthreads);
    let mut partials: Vec<Vec<f64>> = Vec::new();
    std::thread::scope(|scope| {
        let mut handles = Vec::new();
        for t in 0..nthreads {
            let lo = t * chunk;
            let hi = ((t + 1) * chunk).min(ru.pts.len());
            if lo >= hi {
                continue;
            }
            let f = &f;
            handles.push(scope.spawn(move || {
                let mut sum = vec![0.0f64; nout];
                let mut comp = vec![0.0f64; nout];
                let mut buf = vec![0.0f64; nout];
                for i in lo..hi {
                    let wu = ru.wts[i];
                    for (vj, wv) in rv.pts.iter().zip(rv.wts.iter()) {
                        for b in buf.iter_mut() {
                            *b = 0.0;
                        }
                        f(&ru.pts[i], vj, &mut buf);
                        let w = wu * wv;
                        for k in 0..nout {
                            let y = w * buf[k] - comp[k];
                            let t2 = sum[k] + y;
                            comp[k] = (t2 - sum[k]) - y;
                            sum[k] = t2;
                        }
                    }
                }
                sum
            }));
        }
        for h in handles {
            partials.push(h.join().expect("thread"));
        }
    });
    let mut out = vec![0.0f64; nout];
    for p in partials {
        for k in 0..nout {
            out[k] += p[k];
        }
    }
    out
}

/// Bound on the truncation of exp(b tau) at order n for |tau| <= 1:
/// sup |exp(b tau) - sum_{j<=n} (b tau)^j/j!| <= b^(n+1) e^b / (n+1)!.
pub fn taylor_tail(b: f64, n: usize) -> f64 {
    let mut t = b.exp();
    for j in 1..=(n + 1) {
        t *= b / j as f64;
    }
    t
}
