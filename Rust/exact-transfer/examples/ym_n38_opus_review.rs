//! Registered controls for the cross-family review of YM-N38f, YM-N38g and the YM-N38b
//! electric envelope. Standard library only.
//! See ledger/evidence/YM-N40-opus-review/registration.md.
//!
//! I.   Directed fixed-point electric envelope e_d of the reduced K4 corner, caps 5 and 7.
//! II.  Central values D(+,+), D(+,-) from squared 6j symbols, with the omitted tail.
//! III. The same two numbers from a six-dimensional position-space quadrature.
//! IV.  The constant chain of YM-N38g, equation (2).
//! V.   The one-stride criterion on the exact Z2 corner ring, all pins and periods.
//! VI.  Growth of -log(D(+,-)/D(+,+)) with the temporal coupling.

const ONE: u128 = 1 << 60;

fn mul_up(a: u128, b: u128) -> u128 {
    (a * b).div_ceil(ONE)
}
fn mul_down(a: u128, b: u128) -> u128 {
    a * b / ONE
}
fn to_f64(a: u128) -> f64 {
    a as f64 / ONE as f64
}

const X_NUM: u128 = 11949; // beta/2 = 11949/10000
const X_DEN: u128 = 10000;

/// Directed (lower, upper) for sum_k x^(n+2k)/(k!(n+k+1)!), x = 11949/10000.
fn series(n: u128) -> (u128, u128) {
    let x_up = (ONE * X_NUM).div_ceil(X_DEN);
    let x_down = ONE * X_NUM / X_DEN;
    let (mut lo, mut hi) = (ONE, ONE);
    for k in 1..=n {
        lo = mul_down(lo, x_down) / (k + 1);
        hi = mul_up(hi, x_up).div_ceil(k + 1);
    }
    let (mut sum_lo, mut sum_hi) = (lo, hi);
    for k in 1..=24u128 {
        lo = mul_down(mul_down(lo, x_down), x_down) / (k * (k + n + 1));
        hi = mul_up(mul_up(hi, x_up), x_up).div_ceil(k * (k + n + 1));
        sum_lo += lo;
        sum_hi += hi;
    }
    // later ratios are below 1.43/(25*26) < 1/2
    (sum_lo, sum_hi + 2 * hi)
}

const PATHS: [(usize, usize); 6] = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)];
const LENGTH: [usize; 6] = [1, 1, 1, 2, 2, 2];

fn spanning_trees() -> Vec<[usize; 3]> {
    let mut out = Vec::new();
    for a in 0..6 {
        for b in a + 1..6 {
            for c in b + 1..6 {
                let mut seen = [false; 4];
                for i in [a, b, c] {
                    seen[PATHS[i].0] = true;
                    seen[PATHS[i].1] = true;
                }
                if seen.iter().all(|&s| s) {
                    out.push([a, b, c]);
                }
            }
        }
    }
    out
}

fn admissible(n: &[usize; 6]) -> bool {
    (0..4).all(|v| {
        let t: Vec<usize> = (0..6).filter(|&i| PATHS[i].0 == v || PATHS[i].1 == v).map(|i| n[i]).collect();
        let s = t[0] + t[1] + t[2];
        s % 2 == 0 && 2 * t.iter().max().unwrap() <= s
    })
}

fn labelings(cap: usize) -> Vec<[usize; 6]> {
    let base = cap + 1;
    let mut out = Vec::new();
    for code in 1..base.pow(6) {
        let mut c = code;
        let mut n = [0; 6];
        for slot in n.iter_mut() {
            *slot = c % base;
            c /= base;
        }
        if admissible(&n) {
            out.push(n);
        }
    }
    out
}

fn feature_bound(n: &[usize; 6], trees: &[[usize; 3]]) -> u128 {
    let dims: Vec<u128> = n.iter().map(|&k| k as u128 + 1).collect();
    let all: u128 = dims.iter().product();
    trees
        .iter()
        .map(|t| (0..6).filter(|i| !t.contains(i)).map(|i| dims[i]).product::<u128>().pow(2))
        .fold(all, u128::min)
}

/// Upper bounds a_n for n <= cap, then powers.
fn ratios(cap: usize) -> Vec<u128> {
    let z_lo = series(0).0;
    (0..=cap)
        .map(|n| if n == 0 { ONE } else { (series(n as u128).1 * ONE).div_ceil(z_lo) })
        .collect()
}

fn power_up(a: u128, p: usize) -> u128 {
    (0..p).fold(ONE, |s, _| mul_up(s, a))
}

/// Upper bound of sum_{n>cap} (n+1) a_n^p by a direct sum through n=30 and a doubled last term.
fn marked_tail(cap: usize, p: usize) -> u128 {
    let a = ratios(30);
    let terms: Vec<u128> = (cap + 1..=30).map(|n| (n as u128 + 1) * power_up(a[n], p) + 1).collect();
    terms.iter().sum::<u128>() + 2 * terms.last().unwrap()
}

fn envelope(cap: usize, d: usize) -> (u128, u128, usize) {
    let trees = spanning_trees();
    let a = ratios(cap);
    let short: Vec<u128> = a.iter().map(|&v| power_up(v, d)).collect();
    let long: Vec<u128> = a.iter().map(|&v| power_up(v, 2 * d)).collect();
    let list = labelings(cap);
    let mut sum = 0u128;
    for n in &list {
        let mut w = ONE;
        for i in 0..6 {
            w = mul_up(w, if LENGTH[i] == 1 { short[n[i]] } else { long[n[i]] });
        }
        sum += w * feature_bound(n, &trees);
    }
    let tails = [marked_tail(cap, d), marked_tail(cap, 2 * d)];
    let full = |table: &[u128], tail: u128| {
        table.iter().enumerate().map(|(n, &v)| (n as u128 + 1) * v).sum::<u128>() + tail
    };
    let (fs, fl) = (full(&short, tails[0]), full(&long, tails[1]));
    let product = |list: &[u128]| list.iter().fold(ONE, |s, &v| mul_up(s, v));
    let omitted = 3 * product(&[tails[0], fs, fs, fl, fl, fl]) + 3 * product(&[tails[1], fs, fs, fs, fl, fl]);
    (sum + omitted, omitted, list.len())
}

// ------------------------------------------------------------------ 6j symbols

fn ln_factorials() -> Vec<f64> {
    let mut f = vec![0.0f64; 200];
    for n in 1..200 {
        f[n] = f[n - 1] + (n as f64).ln();
    }
    f
}

/// 6j symbol {a b c; d e f} from twice-spins.
fn six_j(f: &[f64], a: usize, b: usize, c: usize, d: usize, e: usize, g: usize) -> f64 {
    let ok = |x: usize, y: usize, z: usize| {
        (x + y + z) % 2 == 0 && x + y >= z && y + z >= x && x + z >= y
    };
    if !(ok(a, b, c) && ok(a, e, g) && ok(d, b, g) && ok(d, e, c)) {
        return 0.0;
    }
    let delta = |x: usize, y: usize, z: usize| {
        0.5 * (f[(x + y - z) / 2] + f[(x + z - y) / 2] + f[(y + z - x) / 2] - f[(x + y + z) / 2 + 1])
    };
    let pre = delta(a, b, c) + delta(a, e, g) + delta(d, b, g) + delta(d, e, c);
    let lows = [(a + b + c) / 2, (a + e + g) / 2, (d + b + g) / 2, (d + e + c) / 2];
    let highs = [(a + b + d + e) / 2, (b + c + e + g) / 2, (a + c + d + g) / 2];
    let mut sum = 0.0;
    for t in *lows.iter().max().unwrap()..=*highs.iter().min().unwrap() {
        let mut l = f[t + 1];
        for x in lows {
            l -= f[t - x];
        }
        for x in highs {
            l -= f[x - t];
        }
        sum += if t % 2 == 0 { 1.0 } else { -1.0 } * (pre + l).exp();
    }
    sum
}

fn bessel_table(x: f64, cap: usize) -> Vec<f64> {
    let value = |n: usize| {
        let mut term = 1.0;
        for k in 1..=n {
            term *= x / (k as f64 + 1.0);
        }
        let mut sum = term;
        for k in 1..200 {
            term *= x * x / (k as f64 * (k + n + 1) as f64);
            sum += term;
        }
        sum
    };
    let z = value(0);
    (0..=cap).map(|n| value(n) / z).collect()
}

/// (sum over even rim parity, sum over odd rim parity) of prod a^(d l) |f_s(+)|^2, constant included.
/// `rim` optionally weights each outer label by rim[n] (used for spatial means).
fn central(x: f64, cap: usize, d: i32, rim: Option<&[f64]>) -> (f64, f64) {
    let f = ln_factorials();
    let a = bessel_table(x, cap);
    let (mut even, mut odd) = (1.0, 0.0);
    for n in labelings(cap) {
        let mut w = 1.0;
        for i in 0..6 {
            w *= a[n[i]].powi(d * LENGTH[i] as i32) * (n[i] as f64 + 1.0);
            if let (Some(r), true) = (rim, i >= 3) {
                w *= r[n[i]];
            }
        }
        // vertices: center (0,1,2); 1:(0,3,4); 2:(1,3,5); 3:(2,4,5)
        let s = six_j(&f, n[0], n[1], n[2], n[5], n[4], n[3]);
        w *= s * s;
        if (n[3] + n[4] + n[5]) % 2 == 0 {
            even += w;
        } else {
            odd += w;
        }
    }
    (even, odd)
}

fn six_j_control() {
    let f = ln_factorials();
    // sum_x (x+1)(y+1) {a b x; c d y}{a b x; c d y'} = delta
    let mut worst = 0.0f64;
    for a in 0..6 {
        for b in 0..6 {
            for c in 0..6 {
                for d in 0..6 {
                    for y in 0..=10usize {
                        for z in 0..=10usize {
                            let mut s = 0.0;
                            for x in 0..=10usize {
                                s += ((x + 1) * (y + 1)) as f64
                                    * six_j(&f, a, b, x, c, d, y)
                                    * six_j(&f, a, b, x, c, d, z);
                            }
                            let allowed = |v: usize| {
                                (a + d + v) % 2 == 0
                                    && a + d >= v
                                    && a + v >= d
                                    && d + v >= a
                                    && (b + c + v) % 2 == 0
                                    && b + c >= v
                                    && b + v >= c
                                    && c + v >= b
                            };
                            let target = if y == z && allowed(y) { 1.0 } else { 0.0 };
                            // skip labels for which the intermediate sum is empty by parity
                            if allowed(y) && allowed(z) && (a + b + c + d) % 2 == 0 {
                                worst = worst.max((s - target).abs());
                            }
                        }
                    }
                }
            }
        }
    }
    println!("six_j_orthogonality_defect {:.2e}", worst);
}

// ---------------------------------------------------------- III. quadrature

fn legendre(n: usize) -> Vec<(f64, f64)> {
    (0..n)
        .map(|i| {
            let mut x = (std::f64::consts::PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos();
            let mut dp = 0.0;
            for _ in 0..100 {
                let (mut p0, mut p1) = (1.0, x);
                for k in 2..=n {
                    let p2 = ((2 * k - 1) as f64 * x * p1 - (k - 1) as f64 * p0) / k as f64;
                    p0 = p1;
                    p1 = p2;
                }
                dp = n as f64 * (x * p1 - p0) / (x * x - 1.0);
                x -= p1 / dp;
            }
            (x, 1.0 / ((1.0 - x * x) * dp * dp)) // half of the usual weight: mean over [-1,1]
        })
        .collect()
}

/// integral exp(u tau) dHaar as a function of u^2/4.
fn z_of_quarter_square(s: f64) -> f64 {
    let mut term = 1.0;
    let mut sum = 1.0;
    for k in 1..40 {
        term *= s / (k as f64 * (k as f64 + 1.0));
        sum += term;
        if term < 1e-18 * sum {
            break;
        }
    }
    sum
}

/// D(+,+) and D(+,-) by integration over the three radial noises.
fn position_space(beta: f64, n: usize) -> (f64, f64) {
    let z = z_of_quarter_square(beta * beta / 4.0);
    let polar: Vec<(f64, f64, f64)> = (1..=n)
        .map(|k| {
            let t = std::f64::consts::PI * k as f64 / (n as f64 + 1.0);
            let w = 2.0 / (n as f64 + 1.0) * t.sin().powi(2);
            (t.cos(), t.sin(), w * (beta * t.cos()).exp())
        })
        .collect();
    let angle = legendre(n);
    let azimuth: Vec<f64> = (0..n).map(|k| (std::f64::consts::PI * (k as f64 + 0.5) / n as f64).cos()).collect();
    let quarter = beta * beta / 4.0;
    let w = |r: f64| z_of_quarter_square(quarter * (2.0 + 2.0 * r).max(0.0));
    let (mut same, mut opposite) = (0.0, 0.0);
    for &(c1, s1, w1) in &polar {
        for &(c2, s2, w2) in &polar {
            for &(u, wu) in &angle {
                let r12 = c1 * c2 + s1 * s2 * u;
                let (p12, m12) = (w(r12), w(-r12));
                for &(c3, s3, w3) in &polar {
                    for &(v, wv) in &angle {
                        let r13 = c1 * c3 + s1 * s3 * v;
                        let (p13, m13) = (w(r13), w(-r13));
                        let base = w1 * w2 * w3 * wu * wv / n as f64;
                        let cross = ((1.0 - u * u) * (1.0 - v * v)).sqrt();
                        for &c in &azimuth {
                            let r23 = c2 * c3 + s2 * s3 * (u * v + cross * c);
                            same += base * p12 * p13 * w(r23);
                            opposite += base * m12 * m13 * w(-r23);
                        }
                    }
                }
            }
        }
    }
    (same / z.powi(9), opposite / z.powi(9))
}

// ------------------------------------------------------ IV. constants of N38g

fn chain(e2: f64, s: f64) -> (f64, f64, f64) {
    let z = |u: f64| z_of_quarter_square(u * u / 4.0);
    let sup = (3.0 * s).exp() / z(s).powi(3);
    let square = (z(2.0 * s) / z(s).powi(2)).powi(3);
    let mean = 1.0 - (e2 * (square - 1.0)).sqrt();
    let e = sup * e2 / (mean * mean);
    let v = ((e * (1.0 + e)).sqrt() + e) / (1.0 - e);
    (mean, e, v)
}

// ---------------------------------------------------------- V. Z2 corner ring

fn sign(state: usize, mask: usize) -> f64 {
    if (state & mask).count_ones() % 2 == 0 { 1.0 } else { -1.0 }
}

fn matmul(a: &[[f64; 8]; 8], b: &[[f64; 8]; 8]) -> [[f64; 8]; 8] {
    let mut c = [[0.0; 8]; 8];
    for i in 0..8 {
        for j in 0..8 {
            for k in 0..8 {
                c[i][j] += a[i][k] * b[k][j] / 8.0;
            }
        }
    }
    c
}

/// Largest centered eigenvalue of L*L for a joint 8 x 8 law, and both row diameters.
fn joint_statistics(joint: &[[f64; 8]; 8]) -> (f64, f64) {
    let total: f64 = joint.iter().flatten().sum();
    let mut pu = [0.0; 8];
    let mut py = [0.0; 8];
    for u in 0..8 {
        for y in 0..8 {
            pu[u] += joint[u][y] / total;
            py[y] += joint[u][y] / total;
        }
    }
    let mut diameter = 0.0f64;
    for a in 0..8 {
        for b in 0..a {
            let forward: f64 =
                (0..8).map(|y| (joint[a][y] / pu[a] - joint[b][y] / pu[b]).abs()).sum::<f64>() / (2.0 * total);
            let reverse: f64 =
                (0..8).map(|u| (joint[u][a] / py[a] - joint[u][b] / py[b]).abs()).sum::<f64>() / (2.0 * total);
            diameter = diameter.max(forward).max(reverse);
        }
    }
    let mut f = [0.3, -1.1, 0.7, 2.0, -0.4, 0.9, -1.7, 0.2];
    let mut value = 0.0;
    for _ in 0..500 {
        let mean: f64 = (0..8).map(|y| f[y] * py[y]).sum();
        f.iter_mut().for_each(|v| *v -= mean);
        let norm = (0..8).map(|y| f[y] * f[y] * py[y]).sum::<f64>().sqrt();
        if norm < 1e-200 {
            return (0.0, diameter);
        }
        f.iter_mut().for_each(|v| *v /= norm);
        let mut lf = [0.0; 8];
        for u in 0..8 {
            lf[u] = (0..8).map(|y| joint[u][y] * f[y]).sum::<f64>() / (total * pu[u]);
        }
        value = (0..8).map(|u| lf[u] * lf[u] * pu[u]).sum();
        for y in 0..8 {
            f[y] = (0..8).map(|u| joint[u][y] * lf[u]).sum::<f64>() / (total * py[y]);
        }
    }
    (value, diameter)
}

fn z2_corner() {
    let (mut tested, mut informative, mut violations, mut misweighted) = (0, 0, 0, 0);
    let mut closest = 0.0f64;
    let mut tilt_beats = 0;
    for r in 1..=19 {
        let rho = r as f64 / 20.0;
        for m in -19..=19 {
            let a = m as f64 / 20.0;
            let mut d = [[0.0; 8]; 8];
            for x in 0..8 {
                for y in 0..8 {
                    let c = x ^ y;
                    for mask in 0..8usize {
                        let p = [0, 4, 6, 6][mask.count_ones() as usize];
                        d[x][y] += rho.powi(p) * sign(c, mask);
                    }
                }
            }
            let square: Vec<f64> = (0..8).map(|y| (0..3).map(|i| 1.0 + a * sign(y, 1 << i)).product()).collect();
            let criterion = |w: &[f64]| -> f64 {
                let total: f64 = w.iter().sum();
                (0..8)
                    .map(|x| {
                        let mu: f64 = (0..8).map(|y| d[x][y] * w[y]).sum::<f64>() / total;
                        let second: f64 = (0..8).map(|y| d[x][y] * d[x][y] * w[y]).sum::<f64>() / total;
                        second / (mu * mu) - 1.0
                    })
                    .fold(0.0, f64::max)
            };
            let e = criterion(&square);
            let half: Vec<f64> = square.iter().map(|v| v.sqrt()).collect();
            let e_half = criterion(&half);
            let bound = |e: f64| if e < 1.0 { ((e * (1.0 + e)).sqrt() + e) / (1.0 - e) } else { f64::INFINITY };
            let (v, v_half) = (bound(e), bound(e_half));
            let mut t = [[0.0; 8]; 8];
            for x in 0..8 {
                for y in 0..8 {
                    t[x][y] = half[x] * d[x][y] * half[y];
                }
            }
            let mut powers = vec![t];
            for k in 1..8 {
                let next = matmul(&powers[k - 1], &t);
                powers.push(next);
            }
            for early in 1..=3usize {
                for back in 1..=4usize {
                    for b in 0..8 {
                        let mut joint = [[0.0; 8]; 8];
                        for u in 0..8 {
                            for y in 0..8 {
                                joint[u][y] = powers[early - 1][b][u] * t[u][y] * powers[back - 1][y][b];
                            }
                        }
                        let (top, diameter) = joint_statistics(&joint);
                        tested += 1;
                        if v < 1.0 {
                            informative += 1;
                            if top > v * v + 1e-12 || diameter > v + 1e-12 {
                                violations += 1;
                            }
                            closest = closest.max(diameter / v);
                        }
                        if diameter > v_half + 1e-12 {
                            misweighted += 1;
                        }
                    }
                }
            }
            // arbitrary tilts at two opposite central states exceed v although the ring obeys it
            let four = (d[0][0] - d[0][7]) / (d[0][0] + d[0][7]);
            if v < 1.0 && four > v {
                tilt_beats += 1;
            }
        }
    }
    println!(
        "z2_corner tested {} informative {} violations {} largest_diameter_over_v {:.6} single_half_weight_violations {} couplings_where_two_point_tilt_exceeds_v {}",
        tested, informative, violations, closest, misweighted, tilt_beats
    );
}

/// Added after run 1. The conditional row of the pinned ring equals D(u,.) F lambda / norm with
/// F = integral D(.,z) pi(dz) and lambda proportional to h^2; the same with lambda replaced by h.
fn row_identity() {
    let (mut rows, mut right, mut wrong) = (0, 0.0f64, 0.0f64);
    let mut profile_excess = f64::NEG_INFINITY;
    for r in [3, 7, 12, 16, 19] {
        let rho = r as f64 / 20.0;
        for a in [-0.9f64, -0.4, 0.3, 0.8] {
            let mut d = [[0.0; 8]; 8];
            let mut t = [[0.0; 8]; 8];
            let h: Vec<f64> =
                (0..8).map(|y| (0..3).map(|i| 1.0 + a * sign(y, 1 << i)).product::<f64>().sqrt()).collect();
            for x in 0..8 {
                for y in 0..8 {
                    d[x][y] = (0..8usize)
                        .map(|m| rho.powi([0, 4, 6, 6][m.count_ones() as usize]) * sign(x ^ y, m))
                        .sum();
                    t[x][y] = h[x] * d[x][y] * h[y];
                }
            }
            let mass: f64 = h.iter().map(|v| v * v).sum();
            let lambda: Vec<f64> = h.iter().map(|v| v * v / mass).collect();
            let mu: Vec<f64> = (0..8).map(|x| (0..8).map(|y| d[x][y] * lambda[y]).sum()).collect();
            let e = (0..8)
                .map(|x| (0..8).map(|y| d[x][y] * d[x][y] * lambda[y]).sum::<f64>() / (mu[x] * mu[x]) - 1.0)
                .fold(0.0, f64::max);
            let mut arc = t; // return arc of `back` steps, by direct multiplication
            for back in 1..=4 {
                if back > 1 {
                    arc = matmul(&arc, &t);
                }
                for b in 0..8 {
                    // F(y) = return / h(y), a positive mixture of D(.,z)
                    let f: Vec<f64> = (0..8).map(|y| arc[y][b] / h[y]).collect();
                    let norm: f64 = (0..8).map(|y| f[y] * lambda[y]).sum();
                    let distance: f64 =
                        (0..8).map(|y| (f[y] / norm - 1.0).powi(2) * lambda[y]).sum::<f64>();
                    profile_excess = profile_excess.max(distance - e);
                    for u in 0..8 {
                        let actual: Vec<f64> = (0..8).map(|y| t[u][y] * arc[y][b]).collect();
                        let two: Vec<f64> = (0..8).map(|y| d[u][y] * f[y] * h[y] * h[y]).collect();
                        let one: Vec<f64> = (0..8).map(|y| d[u][y] * f[y] * h[y]).collect();
                        let distance = |p: &[f64], q: &[f64]| {
                            let (sp, sq): (f64, f64) = (p.iter().sum(), q.iter().sum());
                            p.iter().zip(q).map(|(x, y)| (x / sp - y / sq).abs()).sum::<f64>() / 2.0
                        };
                        right = right.max(distance(&actual, &two));
                        wrong = wrong.max(distance(&actual, &one));
                        rows += 1;
                    }
                }
            }
        }
    }
    println!(
        "row_identity rows {} two_half_weights_defect {:.2e} one_half_weight_defect {:.6} max_profile_distance2_minus_e {:.3e}",
        rows, right, wrong, profile_excess
    );
}

fn main() {
    println!("spanning_trees {}", spanning_trees().len());
    let (z_lo, z_hi) = series(0);
    println!("Z in [{:.12},{:.12}]", to_f64(z_lo), to_f64(z_hi));
    let a = ratios(3);
    println!("a1_up {:.12} a2_up {:.12} a3_up {:.12}", to_f64(a[1]), to_f64(a[2]), to_f64(a[3]));
    let mut e2 = 1.0;
    for cap in [5, 7] {
        for d in [1, 2] {
            let (e, tail, count) = envelope(cap, d);
            println!("envelope cap {} stride {} labels {} e_up {:.12} tail_up {:.12}", cap, d, count, to_f64(e), to_f64(tail));
            if d == 2 {
                e2 = to_f64(e).min(e2);
            }
        }
    }
    six_j_control();
    let beta = 11949.0 / 5000.0;
    let x = beta / 2.0;
    for cap in [6, 8, 9] {
        let (even, odd) = central(x, cap, 1, None);
        println!(
            "central cap {} D(+,+) {:.12} D(+,-) {:.12} odd {:.12} ratio {:.12} threshold {:.12}",
            cap,
            even + odd,
            even - odd,
            odd,
            (even - odd) / (even + odd),
            2.0 - 3f64.sqrt()
        );
    }
    let (_, tail9, _) = envelope(9, 1);
    println!("omitted_tail_up cap 9 {:.3e}", to_f64(tail9));
    let (even, odd) = central(x, 8, 2, None);
    println!("central two-step D2(+,+)-1 {:.12}", even + odd - 1.0);
    for n in [10, 14, 18] {
        let (same, opposite) = position_space(beta, n);
        println!("quadrature n {} D(+,+) {:.12} D(+,-) {:.12} ratio {:.12}", n, same, opposite, opposite / same);
    }
    for s in [0.0, 0.1, 0.2, 0.3, 0.32, 0.35, 0.4] {
        let (mean, e, v) = chain(e2, s);
        println!("chain s {:.2} mu_low {:.9} e_up {:.9} v {:.9} three_v2 {:.9}", s, mean, e, v, 3.0 * v * v);
    }
    let largest = (0..2000).map(|k| k as f64 / 1000.0).take_while(|&s| {
        let (mean, _, v) = chain(e2, s);
        mean > 0.0 && 3.0 * v * v <= 1.0
    }).last().unwrap();
    println!("largest_grid_s_passing {:.3}", largest);
    for s in [0.3f64, 1.0, beta] {
        let rim = bessel_table(s / 2.0, 8);
        let (even, odd) = central(x, 8, 1, Some(&rim));
        println!("central_row_means s {:.4} mu(+) {:.9} mu(-) {:.9}", s, even + odd, even - odd);
    }
    z2_corner();
    row_identity();
    let mut previous: Option<(f64, f64)> = None;
    for b in [1.0f64, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0] {
        let (same, opposite) = position_space(b, 20);
        let cost = -(opposite / same).ln();
        let slope = previous.map_or(f64::NAN, |(pb, pc)| (cost - pc) / (b - pb));
        println!("growth beta {} ratio {:.6e} cost {:.6} local_slope {:.6}", b, opposite / same, cost, slope);
        previous = Some((b, cost));
    }
}
