//! YM-PAIR1k: certified upper bounds for the maximal correlation of the pair on S^3 x S^3 with density
//! exp(b.X + d.Y + beta X.Y), beta = 11949/5000. Statement, error budget and pass rules: registration.md.
//! Usage: ym-pair1k <pilot|stage1|stage2> <output.csv>
mod interval;
use interval::*;
use std::collections::{BTreeMap, BTreeSet};
use std::io::Write;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;
use std::time::Instant;

const N: usize = 14; // harmonic degree kept
const NR: usize = 60; // Fejer nodes in u = |X|^2, exact to degree 59
const NA: usize = 120; // equal angles, exact to degree 119
const DEG: i32 = 45; // degree of each of the two approximating polynomials; 2N + 2 DEG = 118
const THREADS: usize = 4;
const LIMIT_SECONDS: u64 = 40 * 60;

/// One basis function: angular number k, radial index s, cosine or sine.
struct Fun {
    k: usize,
    s: usize,
    sine: bool,
}
struct Sector {
    m: usize,
    fun: Vec<Fun>,
    lam: Vec<I>,
    /// normalized radial factor at the radial nodes
    rad: Vec<Vec<I>>,
    /// the same times the quadrature weight and (1-u)^m
    radw: Vec<Vec<I>>,
}
struct Tables {
    beta: I,
    cos: Vec<I>,
    sin: Vec<I>,
    r: Vec<I>,
    sectors: Vec<Sector>,
    eps_n: f64,
    cheb: I, // bound of the Chebyshev remainder of 1/F
    a: I,
}

fn tables(beta: I) -> Tables {
    let cos: Vec<I> = (0..NA as i64).map(|a| cos_pi(2 * a, NA as i64)).collect();
    let sin: Vec<I> = (0..NA as i64).map(|a| sin_pi(2 * a, NA as i64)).collect();
    let n = NR as i64;
    // node theta_k = (2k+1) pi/(2n), x = cos theta, u = (1+x)/2, r = cos(theta/2), 1-u = sin^2(theta/2)
    let x: Vec<I> = (0..n).map(|k| cos_pi(2 * k + 1, 2 * n)).collect();
    let r: Vec<I> = (0..n).map(|k| cos_pi(2 * k + 1, 4 * n)).collect();
    let c2: Vec<I> = (0..n).map(|k| sin_pi(2 * k + 1, 4 * n).sqr()).collect();
    let w: Vec<I> = (0..n)
        .map(|k| {
            let mut s = ZERO;
            for j in 1..=n / 2 {
                s = s + cos_pi(2 * j * (2 * k + 1), 2 * n).div_int((4 * j * j - 1) as u64);
            }
            let v = (ONE - s.scale(2.0)).div_int(NR as u64);
            assert!(v.lo > 0.0);
            v
        })
        .collect();
    let mut sectors = vec![];
    for m in 0..=1usize {
        let mut fun = vec![];
        for j in m..=N {
            let deg = j - m;
            for s in 0..=deg / 2 {
                let k = deg - 2 * s;
                fun.push(Fun { k, s, sine: false });
                if k > 0 {
                    fun.push(Fun { k, s, sine: true });
                }
            }
        }
        let lam = fun.iter().map(|f| lambda((f.k + 2 * f.s + m) as u64, beta)).collect();
        let rad: Vec<Vec<I>> = fun
            .iter()
            .map(|f| {
                let (s, k) = (f.s as i64, f.k as i64);
                // inverse of the squared norm of the Jacobi polynomial for u^k (1-u)^m du
                let inv = if m == 0 {
                    I::ratio(2 * s + k + 1, 1)
                } else {
                    I::ratio((2 * s + k + 2) * (s + k + 1), s + 1)
                };
                let norm = if k > 0 { inv.scale(2.0).sqrt() } else { inv.sqrt() };
                (0..NR)
                    .map(|q| {
                        let mut p = norm;
                        for _ in 0..k {
                            p = p * r[q];
                        }
                        p * jacobi(f.s, m as i64, k, x[q])
                    })
                    .collect()
            })
            .collect();
        let radw = rad
            .iter()
            .map(|v| (0..NR).map(|q| if m == 0 { v[q] * w[q] } else { v[q] * w[q] * c2[q] }).collect())
            .collect();
        sectors.push(Sector { m, fun, lam, rad, radw });
    }
    // eps_N = e^beta sum_{j>N} (j+1)^2 lambda_j; successive terms decrease by far more than 1/2
    let mut s = ZERO;
    let mut last = ZERO;
    for j in N + 1..N + 12 {
        last = lambda(j as u64, beta) * I::pt(((j + 1) * (j + 1)) as f64);
        s = s + last;
    }
    let eps = beta.exp() * (s + last);
    // |1/F| on the ellipse of parameter 3 is at most 1/F(-(16/9) beta^2)
    let zc = beta.sqr() * I::ratio(16, 9);
    assert!(zc.hi < 14.0); // below the first zero, 14.68
    let mut cheb = moment_negative(zc).recip();
    for _ in 0..DEG {
        cheb = cheb.div_int(3);
    }
    let a = lambda(1, beta) * lambda(0, beta).recip();
    Tables { beta, cos, sin, r, sectors, eps_n: eps.hi, cheb, a }
}

/// Jacobi polynomial P_n^{(a,b)}(x) by the standard recurrence.
fn jacobi(n: usize, a: i64, b: i64, x: I) -> I {
    if n == 0 {
        return ONE;
    }
    let mut p0 = ONE;
    let mut p1 = I::pt((a + 1) as f64) + (x - ONE) * I::ratio(a + b + 2, 2);
    for i in 2..=n as i64 {
        let c = 2 * i + a + b;
        let den = 2 * i * (i + a + b) * (c - 2);
        let f1 = x * I::ratio((c - 1) * c * (c - 2), den) + I::ratio((c - 1) * (a * a - b * b), den);
        let f2 = I::ratio(2 * (i + a - 1) * (i + b - 1) * c, den);
        let p2 = f1 * p1 - f2 * p0;
        p0 = p1;
        p1 = p2;
    }
    p1
}

type V2 = [I; 2];
fn norm2(v: &V2) -> I {
    let s = v[0].sqr() + v[1].sqr();
    I { lo: s.lo.max(0.0), hi: s.hi } // a sum of squares
}

/// Angular moments of w(X) = e^{b.X} / F(|d|^2 + beta^2 + 2 beta d.X) at every radial node.
fn moments(t: &Tables, b: &V2, d: &V2) -> (Vec<Vec<I>>, Vec<Vec<I>>) {
    let kmax = 2 * N;
    let mut fc = vec![vec![ZERO; NR]; kmax + 1];
    let mut fs = vec![vec![ZERO; NR]; kmax + 1];
    let base = norm2(d) + t.beta.sqr();
    let two_beta = t.beta.scale(2.0);
    let dirs: Vec<(I, I)> = (0..NA)
        .map(|a| (b[0] * t.cos[a] + b[1] * t.sin[a], (d[0] * t.cos[a] + d[1] * t.sin[a]) * two_beta))
        .collect();
    for q in 0..NR {
        let vals: Vec<I> = dirs
            .iter()
            .map(|(bx, dx)| {
                let z = base + *dx * t.r[q];
                let z = I { lo: z.lo.max(0.0), hi: z.hi }; // the exact value is a square
                (*bx * t.r[q]).exp() * moment(z).recip()
            })
            .collect();
        for k in 0..=kmax {
            let (mut c, mut s) = (ZERO, ZERO);
            for (a, v) in vals.iter().enumerate() {
                let i = (a * k) % NA;
                c = c + *v * t.cos[i];
                s = s + *v * t.sin[i];
            }
            fc[k][q] = c.div_int(NA as u64);
            fs[k][q] = s.div_int(NA as u64);
        }
    }
    (fc, fs)
}

/// Quadrature Gram matrix (full, symmetric) of one sector.
fn gram(sec: &Sector, mo: &(Vec<Vec<I>>, Vec<Vec<I>>)) -> Vec<Vec<I>> {
    let (fc, fs) = mo;
    let n = sec.fun.len();
    let mut cache: BTreeMap<(usize, bool, usize, bool), Vec<I>> = BTreeMap::new();
    let mut g = vec![vec![ZERO; n]; n];
    for i in 0..n {
        for j in 0..=i {
            let (f, h) = (&sec.fun[i], &sec.fun[j]);
            let ang = cache.entry((f.k, f.sine, h.k, h.sine)).or_insert_with(|| {
                let (sum, dif) = (f.k + h.k, f.k.abs_diff(h.k));
                (0..NR)
                    .map(|q| {
                        let v = match (f.sine, h.sine) {
                            (false, false) => fc[dif][q] + fc[sum][q],
                            (true, true) => fc[dif][q] - fc[sum][q],
                            // sin(k phi) cos(l phi): sum of sin((k+l) phi) and sin((k-l) phi)
                            (true, false) if f.k >= h.k => fs[sum][q] + fs[dif][q],
                            (true, false) => fs[sum][q] - fs[dif][q],
                            (false, true) if h.k >= f.k => fs[sum][q] + fs[dif][q],
                            (false, true) => fs[sum][q] - fs[dif][q],
                        };
                        v.scale(0.5)
                    })
                    .collect()
            });
            let mut s = ZERO;
            for q in 0..NR {
                s = s + sec.radw[i][q] * sec.rad[j][q] * ang[q];
            }
            g[i][j] = s;
            g[j][i] = s;
        }
    }
    g
}

fn cholesky(a: &[Vec<f64>]) -> Option<Vec<Vec<f64>>> {
    let n = a.len();
    let mut l = vec![vec![0.0; n]; n];
    for i in 0..n {
        for j in 0..=i {
            let mut s = a[i][j];
            for k in 0..j {
                s -= l[i][k] * l[j][k];
            }
            if i == j {
                if !(s > 0.0) {
                    return None;
                }
                l[i][i] = s.sqrt();
            } else {
                l[i][j] = s / l[j][j];
            }
        }
    }
    Some(l)
}

/// Upper bound of the norm of the symmetric matrix m - l l^T - shift I (largest absolute row sum).
fn residual(m: &[Vec<I>], l: &[Vec<f64>], shift: f64) -> f64 {
    let n = m.len();
    let mut e = vec![vec![0.0f64; n]; n];
    for i in 0..n {
        for j in 0..=i {
            let mut s = m[i][j];
            for k in 0..=j {
                s = s - I::pt(l[i][k]).scale(l[j][k]);
            }
            if i == j {
                s = s - I::pt(shift);
            }
            e[i][j] = s.mag();
            e[j][i] = s.mag();
        }
    }
    row_sum(&e)
}
fn row_sum(e: &[Vec<f64>]) -> f64 {
    e.iter().map(|r| r.iter().fold(0.0f64, |s, x| (s + x).next_up())).fold(0.0, f64::max)
}
fn up(x: f64) -> f64 {
    x.next_up()
}

struct Out {
    /// bound of the singular value in the sector
    sigma: f64,
    /// numerical top eigenvalue of B (one in sector 0)
    top: f64,
    /// the negative control failed to verify, as it must
    control: bool,
}

/// Bound of the second (sector 0) or first (sector 1) singular value of the truncated operator.
fn sector_bound(t: &Tables, sec: &Sector, g1: &[Vec<I>], g2: &[Vec<I>], e1: f64, e2: f64, wmin: f64, ctl: bool) -> Option<Out> {
    let n = sec.fun.len();
    // G1 + 2 e1 <= (1 + eta) C C^T
    let mut g1p = g1.to_vec();
    for i in 0..n {
        g1p[i][i] = g1p[i][i] + I::pt(up(2.0 * e1));
    }
    let mid: Vec<Vec<f64>> = g1p.iter().map(|r| r.iter().map(|x| x.mid()).collect()).collect();
    let c = cholesky(&mid)?;
    let del = residual(&g1p, &c, 0.0);
    if !(2.0 * del < wmin) {
        return None;
    }
    let eta = up(del / (wmin - del).next_down());
    // B = C^T L (G2 + 2 e2) L C
    let mut y = vec![vec![ZERO; n]; n];
    for i in 0..n {
        let mut h: Vec<I> = (0..n).map(|j| sec.lam[i] * g2[i][j] * sec.lam[j]).collect();
        h[i] = h[i] + I::pt(up(2.0 * e2)) * sec.lam[i].sqr();
        for k in 0..n {
            for j in 0..=k {
                y[i][j] = y[i][j] + h[k].scale(c[k][j]);
            }
        }
    }
    let mut bm = vec![vec![ZERO; n]; n];
    for k in 0..n {
        for i in 0..=k {
            for j in 0..=i {
                bm[i][j] = bm[i][j] + y[k][j].scale(c[k][i]);
            }
        }
    }
    for i in 0..n {
        for j in 0..i {
            bm[j][i] = bm[i][j];
        }
    }
    let bmid: Vec<Vec<f64>> = bm.iter().map(|r| r.iter().map(|x| x.mid()).collect()).collect();
    let wid: Vec<Vec<f64>> = bm.iter().map(|r| r.iter().map(|x| x.hi - x.lo).collect()).collect();
    let width = row_sum(&wid);
    // numerical top vector
    let mut v = vec![0.0; n];
    v[0] = 1.0;
    let mut top = 0.0;
    for _ in 0..80 {
        let z: Vec<f64> = bmid.iter().map(|r| r.iter().zip(&v).map(|(a, b)| a * b).sum()).collect();
        top = z.iter().map(|x| x * x).sum::<f64>().sqrt();
        v = z.iter().map(|x| x / top).collect();
    }
    if sec.m == 1 {
        v = vec![0.0; n];
    }
    let shifted = |th: f64| -> Vec<Vec<f64>> {
        let mut a = vec![vec![0.0; n]; n];
        for i in 0..n {
            for j in 0..n {
                a[i][j] = v[i] * v[j] - bmid[i][j];
            }
            a[i][i] += th;
        }
        a
    };
    let (mut lo, mut hi) = (0.0f64, 2.0f64);
    for _ in 0..44 {
        let th = 0.5 * (lo + hi);
        if cholesky(&shifted(th)).is_some() {
            hi = th
        } else {
            lo = th
        }
    }
    let verify = |th: f64, shift: f64| -> bool {
        let mut a = shifted(th);
        for i in 0..n {
            a[i][i] -= shift;
        }
        let Some(f) = cholesky(&a) else { return false };
        let mut m = vec![vec![ZERO; n]; n];
        for i in 0..n {
            for j in 0..=i {
                m[i][j] = I::pt(v[i]).scale(v[j]) - bm[i][j];
            }
            m[i][i] = m[i][i] + I::pt(th);
        }
        residual(&m, &f, shift) <= shift
    };
    let control = !ctl || !verify(hi - 1e-6, 1e-9);
    let mut margin = 2e-10 + 8.0 * width;
    while margin < 1e-3 {
        let th = hi + margin;
        if verify(th, 0.5 * margin) {
            let s = (I::pt(th) * (ONE + I::pt(eta))).sqrt().hi;
            return Some(Out { sigma: up(s + t.eps_n), top, control });
        }
        margin *= 10.0;
    }
    None
}

/// Error of the best polynomial of degree 2 DEG for e^{b.X}/F: arguments |b|.
fn poly_error(t: &Tables, len: I) -> f64 {
    let e = len.exp();
    let mut tay = e;
    for k in 1..=(DEG + 1) as u64 {
        tay = (tay * len).div_int(k);
    }
    (e * t.cheb + (ONE + t.cheb) * tay).hi
}

struct Bound {
    u: f64,
    sector: usize,
    top: f64,
    control: bool,
}
fn bound(t: &Tables, b: &V2, d: &V2, ctl: bool) -> Option<Bound> {
    let (nb, nd) = (norm2(b).sqrt(), norm2(d).sqrt());
    let m1 = moments(t, b, d);
    let m2 = moments(t, d, b);
    let (e1, e2) = (poly_error(t, nb), poly_error(t, nd));
    let wmin = ((-nb).exp() * moment((nd + t.beta).sqr()).recip()).lo;
    let mut best = Bound { u: 0.0, sector: 9, top: 0.0, control: true };
    for sec in &t.sectors {
        let o = sector_bound(t, sec, &gram(sec, &m1), &gram(sec, &m2), e1, e2, wmin, ctl)?;
        if sec.m == 0 {
            best.top = o.top;
        }
        best.control &= o.control;
        if o.sigma > best.u {
            best.u = o.sigma;
            best.sector = sec.m;
        }
    }
    Some(best)
}

fn run_all<K: Sync + Copy, F: Fn(K) -> Option<Bound> + Sync>(keys: &[K], f: F) -> Vec<Option<Bound>> {
    let next = AtomicUsize::new(0);
    let out: Mutex<Vec<Option<Option<Bound>>>> = Mutex::new((0..keys.len()).map(|_| None).collect());
    std::thread::scope(|s| {
        for _ in 0..THREADS {
            s.spawn(|| loop {
                let i = next.fetch_add(1, Ordering::Relaxed);
                if i >= keys.len() {
                    break;
                }
                let r = f(keys[i]);
                out.lock().unwrap()[i] = Some(r);
            });
        }
    });
    out.into_inner().unwrap().into_iter().map(|x| x.unwrap()).collect()
}

/// Unit weight: the Gram matrix must be the identity.
fn unit_test(t: &Tables) -> f64 {
    let mut fc = vec![vec![ZERO; NR]; 2 * N + 1];
    fc[0] = vec![ONE; NR];
    let fs = vec![vec![ZERO; NR]; 2 * N + 1];
    let mo = (fc, fs);
    let mut worst = 0.0f64;
    for sec in &t.sectors {
        for (i, r) in gram(sec, &mo).iter().enumerate() {
            for (j, x) in r.iter().enumerate() {
                worst = worst.max((*x - if i == j { ONE } else { ZERO }).mag());
            }
        }
    }
    worst
}

fn field(p: i64, den: i64, num: i64) -> I {
    I::ratio(p * num, den)
}

fn pilot(t: &Tables, out: &mut dyn Write) -> bool {
    let pts: [(i64, i64, i64); 8] =
        [(0, 0, 0), (2, 0, 0), (2, 2, 0), (2, -2, 0), (2, 0, 2), (1, 1, 1), (1, -1, 1), (20, 12, 10)];
    let ex = [0.4920864601564139, 0.4892031320555051, 0.482563643384659, 0.49021778617606027,
        0.48633989156567503, 0.4889318394012968, 0.490893675610466, 0.2686672986791892];
    let start = Instant::now();
    let res = run_all(&pts, |(p, q, w)| bound(t, &[field(p, 100, 31), ZERO], &[field(q, 100, 31), field(w, 100, 31)], true));
    writeln!(out, "p,q,w,U,sector,top,control,exploratory,difference").unwrap();
    let mut ok = true;
    for ((p, r), e) in pts.iter().zip(res).zip(ex) {
        match r {
            None => {
                ok = false;
                writeln!(out, "{},{},{},FAILED,,,,{e},", p.0, p.1, p.2).unwrap();
            }
            Some(b) => {
                let good = b.u <= 0.4924 && b.u >= e && b.u <= e + 1e-6 && b.control && (b.top - 1.0).abs() < 1e-6;
                ok &= good;
                writeln!(out, "{},{},{},{:.12},{},{:.12},{},{e:.12},{:.3e}", p.0, p.1, p.2, b.u, b.sector, b.top, b.control, b.u - e).unwrap();
            }
        }
    }
    println!("pilot pass={ok} seconds={:.2}", start.elapsed().as_secs_f64());
    ok
}

fn stage1(t: &Tables, out: &mut dyn Write) -> bool {
    let mut pts = vec![];
    let mut raw = 0;
    for (par, last) in [(0i64, 10i64), (1, 9)] {
        for i in 0..=last {
            let p = 2 * i + par;
            let lim = if i < 8 { 2 * i + 2 + par } else { 14 + par };
            let mut q = -lim;
            while q <= lim {
                let mut w = par;
                while w <= lim {
                    raw += 1;
                    let (x, y) = (p * p, q * q + w * w);
                    // large fields: (31/100)^2 427 > 6.4^2 and (31/100)^2 250 > 4.9^2
                    if x.max(y) < 427 && x.min(y) < 250 {
                        pts.push((p, q, w));
                    }
                    w += 2;
                }
                q += 2;
            }
        }
    }
    assert!(raw == 1708 && pts.len() == 1576 && 961 * 427 > 409600 && 961 * 250 > 240100);
    let start = Instant::now();
    let res = run_all(&pts, |(p, q, w)| {
        if start.elapsed().as_secs() > LIMIT_SECONDS {
            return None;
        }
        bound(t, &[field(p, 100, 31), ZERO], &[field(q, 100, 31), field(w, 100, 31)], false)
    });
    writeln!(out, "p,q,w,U,sector").unwrap();
    let (mut bad, mut worst, mut dev) = (0, 0.0f64, 0.0f64);
    for (p, r) in pts.iter().zip(res) {
        match r {
            None => {
                bad += 1;
                writeln!(out, "{},{},{},FAILED,", p.0, p.1, p.2).unwrap();
            }
            Some(b) => {
                if !(b.u <= 0.4924) || (b.top - 1.0).abs() > 1e-6 {
                    bad += 1;
                }
                worst = worst.max(b.u);
                dev = dev.max((b.top - 1.0).abs());
                writeln!(out, "{},{},{},{:.12},{}", p.0, p.1, p.2, b.u, b.sector).unwrap();
            }
        }
    }
    println!("stage1 points={} failures={bad} largest_U={worst:.12} top_deviation={dev:.2e} seconds={:.1}", pts.len(), start.elapsed().as_secs_f64());
    bad == 0
}

fn stage2(t: &Tables, out: &mut dyn Write) -> bool {
    const DEPTH: u32 = 14;
    const L: i64 = 1 << DEPTH; // unit 6.4/2^14; 4.9 = 12544 units, 1/80 = 32 units
    let start = Instant::now();
    let mut vals: BTreeMap<(i64, i64, i64), f64> = BTreeMap::new();
    let mut cubes = vec![(0i64, -L, 0i64), (0, 0, 0)];
    let mut s = L;
    let (mut accepted, mut dropped, mut largest) = (0usize, 0usize, 0.0f64);
    writeln!(out, "r,u,v,U,sector").unwrap();
    while !cubes.is_empty() {
        cubes.retain(|&(i, j, k)| {
            let mu = if j <= 0 && 0 <= j + s { 0 } else { j.abs().min((j + s).abs()) };
            let near = mu * mu + k * k;
            let cap = (i + s).min(12544);
            let far = (i + s).pow(2) + j.abs().max((j + s).abs()).pow(2) + (k + s).pow(2);
            let keep = near <= cap * cap && far > 32 * 32;
            dropped += !keep as usize;
            keep
        });
        let mut rest = vec![];
        if s > L / 4 {
            rest = cubes; // side above 1.6: bisect without a test
        } else {
            let corners = |c: &(i64, i64, i64)| (0..8).map(|z| (c.0 + s * (z & 1), c.1 + s * (z >> 1 & 1), c.2 + s * (z >> 2))).collect::<Vec<_>>();
            let need: BTreeSet<_> = cubes.iter().flat_map(|c| corners(c)).filter(|c| !vals.contains_key(c)).collect();
            let need: Vec<_> = need.into_iter().collect();
            let res = run_all(&need, |(i, j, k)| {
                if start.elapsed().as_secs() > LIMIT_SECONDS {
                    return None;
                }
                let f = |c: i64| I::ratio(32 * c, 5 * L);
                bound(t, &[f(i), ZERO], &[f(j), f(k)], false)
            });
            for (c, r) in need.iter().zip(res) {
                let Some(b) = r else {
                    println!("stage2 FAILED at corner {c:?} (unit 6.4/2^14)");
                    return false;
                };
                if (b.top - 1.0).abs() > 1e-6 {
                    println!("stage2 VOID: top eigenvalue {} at {c:?}", b.top);
                    return false;
                }
                writeln!(out, "{},{},{},{:.12},{}", c.0, c.1, c.2, b.u, b.sector).unwrap();
                vals.insert(*c, b.u);
            }
            // e^{3h^2/32}, h = 32 s/(5 L)
            let grow = (I::ratio(32 * s, 5 * L).sqr() * I::ratio(3, 32)).exp();
            for c in &cubes {
                let u = corners(c).iter().map(|x| vals[x]).fold(0.0, f64::max);
                let b = (I::pt(u) * grow).hi;
                if b < t.a.lo {
                    accepted += 1;
                    largest = largest.max(b);
                } else {
                    rest.push(*c);
                }
            }
        }
        println!("side {:.6}: left {} accepted {accepted} dropped {dropped} corners {} seconds {:.0}", 6.4 * s as f64 / L as f64, rest.len(), vals.len(), start.elapsed().as_secs_f64());
        if s == 1 && !rest.is_empty() {
            println!("stage2 FAILED: {} cubes left at the smallest side", rest.len());
            return false;
        }
        let h = s / 2;
        cubes = rest.iter().flat_map(|c| (0..8).map(move |z| (c.0 + h * (z & 1), c.1 + h * (z >> 1 & 1), c.2 + h * (z >> 2)))).collect();
        s = h;
    }
    println!("stage2 accepted={accepted} dropped={dropped} corners={} largest_cube_bound={largest:.12} a_lower={:.15}", vals.len(), t.a.lo);
    true
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let t = tables(I::ratio(11949, 5000));
    let unit = unit_test(&t);
    println!("a in [{:.15}, {:.15}]  eps_N={:.3e}  unit_weight_deviation={unit:.2e}", t.a.lo, t.a.hi, t.eps_n);
    assert!(unit < 1e-10, "basis check failed: run void");
    let mut buf: Vec<u8> = vec![];
    let ok = match args[1].as_str() {
        "pilot" => pilot(&t, &mut buf),
        "stage1" => stage1(&t, &mut buf),
        "stage2" => stage2(&t, &mut buf),
        _ => panic!("unknown stage"),
    };
    std::fs::write(&args[2], &buf).unwrap();
    println!("RESULT {} {}", args[1], if ok { "PASS" } else { "FAIL" });
    std::process::exit(if ok { 0 } else { 1 });
}
