//! YM-N35Cr-opus review: stress test of Lemmas A, B, C on random positive
//! finite rings (registration addendum in
//! docs/plans/yang-mills-mass-gap/ledger/evidence/YM-N35Cr-opus/registration.md).
//! Standard library, f64, deterministic seeds.

type Mf = Vec<Vec<f64>>;

struct Lcg(u64);
impl Lcg {
    fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
}

fn zeros(n: usize, m: usize) -> Mf {
    vec![vec![0.0; m]; n]
}
fn mm(a: &Mf, b: &Mf) -> Mf {
    let (n, k, m) = (a.len(), b.len(), b[0].len());
    let mut c = zeros(n, m);
    for i in 0..n {
        for l in 0..k {
            let x = a[i][l];
            for j in 0..m {
                c[i][j] += x * b[l][j];
            }
        }
    }
    c
}
fn tr(a: &Mf) -> Mf {
    let mut c = zeros(a[0].len(), a.len());
    for i in 0..a.len() {
        for j in 0..a[0].len() {
            c[j][i] = a[i][j];
        }
    }
    c
}
fn lin(a: f64, x: &Mf, b: f64, y: &Mf) -> Mf {
    x.iter()
        .zip(y)
        .map(|(r, s)| r.iter().zip(s).map(|(p, q)| a * p + b * q).collect())
        .collect()
}
fn chol(a: &Mf) -> Option<Mf> {
    let n = a.len();
    let mut l = zeros(n, n);
    for i in 0..n {
        for j in 0..=i {
            let mut s = a[i][j];
            for k in 0..j {
                s -= l[i][k] * l[j][k];
            }
            if i == j {
                if s <= 0.0 {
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
fn lower_inv(l: &Mf) -> Mf {
    let n = l.len();
    let mut x = zeros(n, n);
    for c in 0..n {
        for i in 0..n {
            let mut s = if i == c { 1.0 } else { 0.0 };
            for k in 0..i {
                s -= l[i][k] * x[k][c];
            }
            x[i][c] = s / l[i][i];
        }
    }
    x
}
fn jacobi_max(a0: &Mf) -> f64 {
    let n = a0.len();
    let mut a = a0.clone();
    for _ in 0..200 {
        let mut off = 0.0;
        let mut dia = 0.0;
        for i in 0..n {
            for j in 0..n {
                if i != j {
                    off += a[i][j] * a[i][j];
                } else {
                    dia += a[i][i] * a[i][i];
                }
            }
        }
        if off <= 1e-30 * (dia + 1e-300) {
            break;
        }
        for p in 0..n {
            for q in (p + 1)..n {
                if a[p][q] == 0.0 {
                    continue;
                }
                let th = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
                let t = if th == 0.0 { 1.0 } else { th.signum() / (th.abs() + (th * th + 1.0).sqrt()) };
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for k in 0..n {
                    let (akp, akq) = (a[k][p], a[k][q]);
                    a[k][p] = c * akp - s * akq;
                    a[k][q] = s * akp + c * akq;
                }
                for k in 0..n {
                    let (apk, aqk) = (a[p][k], a[q][k]);
                    a[p][k] = c * apk - s * aqk;
                    a[q][k] = s * apk + c * aqk;
                }
            }
        }
    }
    (0..n).map(|i| a[i][i]).fold(f64::NEG_INFINITY, f64::max)
}
fn gen_top(n: &Mf, d: &Mf) -> f64 {
    let l = chol(d).expect("denominator not PD");
    let li = lower_inv(&l);
    let c = mm(&mm(&li, n), &tr(&li));
    let c = lin(0.5, &c, 0.5, &tr(&c));
    jacobi_max(&c)
}
fn complement(w: &[f64]) -> Mf {
    let n = w.len();
    let nw = w.iter().map(|x| x * x).sum::<f64>().sqrt();
    let wh: Vec<f64> = w.iter().map(|x| x / nw).collect();
    let mut k = 0;
    for i in 0..n {
        if wh[i].abs() > wh[k].abs() {
            k = i;
        }
    }
    let s = if wh[k] >= 0.0 { 1.0 } else { -1.0 };
    let mut u = wh.clone();
    u[k] += s;
    let uu: f64 = u.iter().map(|x| x * x).sum();
    let mut cols: Vec<Vec<f64>> = Vec::new();
    for c in 0..n {
        if c == k {
            continue;
        }
        cols.push((0..n).map(|r| (if r == c { 1.0 } else { 0.0 }) - 2.0 * u[r] * u[c] / uu).collect());
    }
    tr(&cols)
}
fn congr(w: &Mf, a: &Mf) -> Mf {
    let c = mm(&mm(&tr(w), a), w);
    lin(0.5, &c, 0.5, &tr(&c))
}

struct PinData {
    qstar: f64,
    k1top: f64,
    lam: [f64; 2],
}

/// Conditional quantities at pin b for ring (pe, t), stride 1.
fn pin_data(n: usize, m: &[f64], tl: &[Mf], pe: usize, t: usize, b: usize) -> PinData {
    // joint of (U2=x2, U1=x1, V=y) given B=b
    let mut w = vec![vec![vec![0.0; n]; n]; n];
    let mut tot = 0.0;
    for x2 in 0..n {
        for x1 in 0..n {
            for y in 0..n {
                let v = m[x2] * m[x1] * m[y] * tl[t - 2][b][x2] * tl[1][x2][x1] * tl[1][x1][y] * tl[pe - t][y][b];
                w[x2][x1][y] = v;
                tot += v;
            }
        }
    }
    let mut nu = vec![0.0; n];
    let mut p1 = zeros(n, n);
    let mut p2 = zeros(n, n);
    for x2 in 0..n {
        for x1 in 0..n {
            for y in 0..n {
                let p = w[x2][x1][y] / tot;
                nu[y] += p;
                p1[x1][y] += p;
                p2[x2][y] += p;
            }
        }
    }
    let nform = |pj: &Mf| -> Mf {
        let mut nm = zeros(n, n);
        for y in 0..n {
            nm[y][y] = nu[y];
        }
        for x in 0..n {
            let mux: f64 = pj[x].iter().sum();
            for y in 0..n {
                for y2 in 0..n {
                    nm[y][y2] -= pj[x][y] * pj[x][y2] / mux;
                }
            }
        }
        nm
    };
    let n1 = nform(&p1);
    let n2 = nform(&p2);
    let mut dnu = zeros(n, n);
    for y in 0..n {
        dnu[y][y] = nu[y];
    }
    let wb = complement(&nu); // f with sum nu f = 0
    let den1 = congr(&wb, &n1);
    let qstar = (gen_top(&congr(&wb, &n2), &den1) - 1.0).max(0.0);
    let dd = congr(&wb, &dnu);
    let k1 = lin(1.0, &dnu, -1.0, &n1);
    let k2 = lin(1.0, &dnu, -1.0, &n2);
    let k1top = gen_top(&congr(&wb, &k1), &dd);
    let mut lam = [0.0; 2];
    for (i, q0) in [0.5f64, 1.0 / 15.0].iter().enumerate() {
        lam[i] = gen_top(&congr(&wb, &lin(1.0 + q0, &k1, -1.0, &k2)), &dd);
    }
    PinData { qstar, k1top, lam }
}

fn powers(n: usize, m: &[f64], t1: &Mf, pe: usize) -> Vec<Mf> {
    let mut tl = vec![zeros(n, n), t1.clone()];
    for l in 2..=pe {
        let mut nx = zeros(n, n);
        for x in 0..n {
            for y in 0..n {
                let mut s = 0.0;
                for z in 0..n {
                    s += tl[l - 1][x][z] * m[z] * t1[z][y];
                }
                nx[x][y] = s;
            }
        }
        tl.push(nx);
    }
    tl
}

fn main() {
    let rings = [(6usize, 3usize), (9, 3), (9, 4)];
    let mut viol_b = 0usize;
    let mut viol_c = 0usize;
    let mut viol_a = 0usize;
    let mut tight_b: f64 = 0.0;
    let mut tight_c: f64 = 0.0;
    let mut tight_a: f64 = 0.0;
    let mut fixtures = 0usize;
    for n in 3..=6usize {
        for &s in &[0.5f64, 1.0, 2.0, 4.0] {
            let mut tb: f64 = 0.0;
            let mut tc: f64 = 0.0;
            let mut ta: f64 = 0.0;
            let mut qspan: f64 = 0.0;
            for seed in 0..50u64 {
                let mut rng = Lcg(0x9E3779B97F4A7C15 ^ (seed * 1000003 + (n as u64) * 7919 + (s * 16.0) as u64));
                let mut m: Vec<f64> = (0..n).map(|_| 0.2 + rng.next()).collect();
                let ms: f64 = m.iter().sum();
                for v in m.iter_mut() {
                    *v /= ms;
                }
                let mut t1 = zeros(n, n);
                for x in 0..n {
                    for y in x..n {
                        let g = 2.0 * rng.next() - 1.0;
                        t1[x][y] = (s * g).exp();
                        t1[y][x] = t1[x][y];
                    }
                }
                let lt: Mf = t1.iter().map(|r| r.iter().map(|v| v.ln()).collect()).collect();
                let mut delta: f64 = 0.0;
                for x in 0..n {
                    for x2 in 0..n {
                        for y in 0..n {
                            for y2 in 0..n {
                                delta = delta.max(lt[x][y] + lt[x2][y2] - lt[x][y2] - lt[x2][y]);
                            }
                        }
                    }
                }
                let cbound = (delta.exp() - 1.0).powi(2);
                // perturbed kernel for Lemma A
                let c0s = [0.5f64, 0.9, 0.99];
                let c0 = c0s[(seed % 3) as usize];
                let mut wpert = zeros(n, n);
                for x in 0..n {
                    for y in x..n {
                        let v = c0 + (1.0 - c0) * rng.next();
                        wpert[x][y] = v;
                        wpert[y][x] = v;
                    }
                }
                let (mut wmin, mut wmax) = (f64::INFINITY, 0.0f64);
                for x in 0..n {
                    for y in 0..n {
                        wmin = wmin.min(wpert[x][y]);
                        wmax = wmax.max(wpert[x][y]);
                    }
                }
                let t1q: Mf = (0..n).map(|x| (0..n).map(|y| t1[x][y] * wpert[x][y]).collect()).collect();
                for &(pe, t) in &rings {
                    fixtures += 1;
                    let tl = powers(n, &m, &t1, pe);
                    let tlq = powers(n, &m, &t1q, pe);
                    let pd: Vec<PinData> = (0..n).map(|b| pin_data(n, &m, &tl, pe, t, b)).collect();
                    let pq: Vec<PinData> = (0..n).map(|b| pin_data(n, &m, &tlq, pe, t, b)).collect();
                    // Lemma B, sharp form
                    for b in 0..n {
                        for b2 in 0..n {
                            if b == b2 {
                                continue;
                            }
                            let (mut mx, mut mn) = (f64::NEG_INFINITY, f64::INFINITY);
                            for z in 0..n {
                                let d = lt[b][z] - lt[b2][z];
                                mx = mx.max(d);
                                mn = mn.min(d);
                            }
                            let kappa = 2.0 * (mx - mn);
                            let lhs = (1.0 + pd[b2].qstar).ln() - (1.0 + pd[b].qstar).ln();
                            if lhs > kappa * (1.0 + 1e-9) + 1e-12 {
                                viol_b += 1;
                            }
                            if kappa > 1e-12 {
                                tb = tb.max(lhs / kappa);
                            }
                        }
                    }
                    // Lemma C
                    for b in 0..n {
                        let worst = pd[b].k1top.max(pd[b].lam[0] / 1.5).max(pd[b].lam[1] * 15.0 / 16.0);
                        if worst > cbound * (1.0 + 1e-9) + 1e-12 {
                            viol_c += 1;
                        }
                        if cbound > 0.0 {
                            tc = tc.max(worst / cbound);
                        }
                    }
                    // Lemma A (integrated sup = max over pins)
                    let qp = pd.iter().map(|p| p.qstar).fold(0.0, f64::max);
                    let qq = pq.iter().map(|p| p.qstar).fold(0.0, f64::max);
                    let lw = (pe as f64) * (wmax / wmin).ln();
                    for (a, bq) in [(qp, qq), (qq, qp)] {
                        let lhs = (1.0 + a).ln() - (1.0 + bq).ln();
                        if lhs > lw * (1.0 + 1e-9) + 1e-12 {
                            viol_a += 1;
                        }
                        if lw > 1e-12 {
                            ta = ta.max(lhs / lw);
                        }
                    }
                    let qmax = pd.iter().map(|p| p.qstar).fold(0.0, f64::max);
                    let qmin = pd.iter().map(|p| p.qstar).fold(f64::INFINITY, f64::min);
                    qspan = qspan.max(((1.0 + qmax) / (1.0 + qmin)).ln());
                }
            }
            println!(
                "n {} s {:>3}: max ratio B {:.4}, C {:.4}, A {:.4}; max log((1+q*max)/(1+q*min)) over pins {:.4}",
                n, s, tb, tc, ta, qspan
            );
            tight_b = tight_b.max(tb);
            tight_c = tight_c.max(tc);
            tight_a = tight_a.max(ta);
        }
    }
    println!(
        "fixtures {}; violations B {}, C {}, A {}; largest ratios B {:.4}, C {:.4}, A {:.4}",
        fixtures, viol_b, viol_c, viol_a, tight_b, tight_c, tight_a
    );
}
