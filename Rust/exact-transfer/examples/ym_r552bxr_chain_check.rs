//! BX-X1: checks of the R552bx length rules, the R552bu/bx likelihood identity, the R552bu
//! orthogonal decomposition and the R552bw residual inequality (4).
//!
//! Registered in docs/plans/yang-mills-mass-gap/notes/YM-R552bx-opus-review.md before running.
//! Standard library only.

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x >> 12;
        x ^= x << 25;
        x ^= x >> 27;
        self.0 = x;
        x.wrapping_mul(0x2545F4914F6CDD1D)
    }
    fn below(&mut self, n: u64) -> u64 {
        self.next() % n
    }
    fn unif(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64
    }
    fn sym(&mut self) -> f64 {
        2.0 * self.unif() - 1.0
    }
}

// ---------- Part 1: BX tree length rules ----------
fn visit(n: i64, m: i64, k: i64, fails: &mut u64, separate: &mut Vec<i64>, nodes: &mut u64) {
    *nodes += 1;
    if n == 2 {
        return;
    }
    assert!(n >= 3);
    let s = if n >= 3 * k { k } else { 1 };
    if n >= k + 2 {
        let durs = [n - 2 * s, m - n + 2 * s, n - s, m - n + s, n - s, m - n + s];
        if durs.iter().any(|&d| d < k) {
            *fails += 1;
        }
    } else if !separate.contains(&n) {
        separate.push(n);
    }
    let child = n - s;
    assert!(child >= 2 && child < n);
    visit(child, m, k, fails, separate, nodes);
}

fn part1() -> bool {
    let mut ok = true;
    for k in 2..=6i64 {
        let mut fails = 0u64;
        let mut sep_all: Vec<i64> = Vec::new();
        let mut nodes = 0u64;
        for m in (4 * k)..=80 {
            let mut sep = Vec::new();
            visit(m, m, k, &mut fails, &mut sep, &mut nodes);
            for x in sep {
                if !sep_all.contains(&x) {
                    sep_all.push(x);
                }
            }
        }
        sep_all.sort();
        println!("part1 k={} node-lengths-visited={} fails={} separately-supplied-lengths={:?}", k, nodes, fails, sep_all);
        if fails > 0 {
            ok = false;
        }
        if k == 2 && sep_all != vec![3] {
            ok = false;
        }
    }
    ok
}

// ---------- Part 2/3: finite Markov cycle ----------
const M: usize = 8;
const S: usize = 2;

fn matmul(a: &[[i128; S]; S], b: &[[i128; S]; S]) -> [[i128; S]; S] {
    let mut c = [[0i128; S]; S];
    for i in 0..S {
        for j in 0..S {
            for l in 0..S {
                c[i][j] += a[i][l] * b[l][j];
            }
        }
    }
    c
}

fn powers(k: &[[i128; S]; S]) -> Vec<[[i128; S]; S]> {
    let mut v = vec![[[0i128; S]; S]; M + 1];
    for i in 0..S {
        v[0][i][i] = 1;
    }
    for t in 1..=M {
        v[t] = matmul(&v[t - 1], k);
    }
    v
}

fn config(idx: usize) -> [usize; M] {
    let mut c = [0usize; M];
    for i in 0..M {
        c[i] = (idx >> i) & 1;
    }
    c
}

fn weight(c: &[usize; M], k: &[[i128; S]; S]) -> i128 {
    let mut w = 1i128;
    for i in 0..M {
        w *= k[c[i]][c[(i + 1) % M]];
    }
    w
}

/// Node starting at slice i0 with n steps and wing s. Returns number of mismatches of the
/// likelihood identity and number of tested (W,U,V) cells.
fn likelihood_check(k: &[[i128; S]; S], i0: usize, n: usize, s: usize) -> (u64, u64) {
    let kp = powers(k);
    let interior: Vec<usize> = (1..n).map(|j| (i0 + j) % M).collect();
    let u_idx = (i0 + s) % M;
    let v_idx = (i0 + n - s) % M;
    let x_idx = i0 % M;
    let y_idx = (i0 + n) % M;
    let wkey = |c: &[usize; M]| -> usize {
        let mut key = 0usize;
        for i in 0..M {
            if !interior.contains(&i) {
                key = key * 2 + c[i];
            }
        }
        key
    };
    let nw = 1usize << M;
    let mut puvw = vec![0i128; nw * 4];
    let mut puw = vec![0i128; nw * 2];
    let mut pvw = vec![0i128; nw * 2];
    let mut pw = vec![0i128; nw];
    let mut xy = vec![(0usize, 0usize); nw];
    for idx in 0..(1usize << M) {
        let c = config(idx);
        let w = weight(&c, k);
        let kw = wkey(&c);
        let (u, v) = (c[u_idx], c[v_idx]);
        puvw[kw * 4 + u * 2 + v] += w;
        puw[kw * 2 + u] += w;
        pvw[kw * 2 + v] += w;
        pw[kw] += w;
        xy[kw] = (c[x_idx], c[y_idx]);
    }
    let (a, b, cc) = (s, n - 2 * s, s);
    let d = n;
    let mut mism = 0u64;
    let mut tested = 0u64;
    for kw in 0..nw {
        if pw[kw] == 0 {
            continue;
        }
        let (x, y) = xy[kw];
        for u in 0..S {
            for v in 0..S {
                let lhs = puvw[kw * 4 + u * 2 + v] * pw[kw] * kp[b + cc][u][y] * kp[a + b][x][v];
                let rhs = puw[kw * 2 + u] * pvw[kw * 2 + v] * kp[b][u][v] * kp[d][x][y];
                tested += 1;
                if lhs != rhs {
                    mism += 1;
                }
            }
        }
    }
    (mism, tested)
}

fn cond_mean(probs: &[f64], vals: &[f64], key: &dyn Fn(&[usize; M]) -> usize, nk: usize) -> Vec<f64> {
    let mut num = vec![0.0; nk];
    let mut den = vec![0.0; nk];
    for idx in 0..probs.len() {
        let c = config(idx);
        let kk = key(&c);
        num[kk] += probs[idx] * vals[idx];
        den[kk] += probs[idx];
    }
    (0..probs.len())
        .map(|idx| {
            let kk = key(&config(idx));
            if den[kk] > 0.0 { num[kk] / den[kk] } else { 0.0 }
        })
        .collect()
}

fn decomposition_check(r: &mut Rng, k: &[[i128; S]; S]) -> f64 {
    // node [1,7], s = 2: W = {7,0,1}, left wing {2,3}, U = 3, right wing {5,6}, V = 5
    let nconf = 1usize << M;
    let ws: Vec<f64> = (0..nconf).map(|i| weight(&config(i), k) as f64).collect();
    let z: f64 = ws.iter().sum();
    let probs: Vec<f64> = ws.iter().map(|w| w / z).collect();
    let fvals: Vec<f64> = (0..nconf).map(|_| r.unif()).collect();
    let key_wa = |c: &[usize; M]| c[7] | c[0] << 1 | c[1] << 2 | c[2] << 3 | c[3] << 4;
    let key_wb = |c: &[usize; M]| c[7] | c[0] << 1 | c[1] << 2 | c[5] << 3 | c[6] << 4;
    let key_wu = |c: &[usize; M]| c[7] | c[0] << 1 | c[1] << 2 | c[3] << 3;
    let key_wv = |c: &[usize; M]| c[7] | c[0] << 1 | c[1] << 2 | c[5] << 3;
    let a = cond_mean(&probs, &fvals, &key_wa, 32);
    let b = cond_mean(&probs, &fvals, &key_wb, 32);
    let p = cond_mean(&probs, &a, &key_wu, 16);
    let q = cond_mean(&probs, &b, &key_wv, 16);
    let e = |x: &Vec<f64>, y: &Vec<f64>| -> f64 {
        (0..nconf).map(|i| probs[i] * (x[i] - y[i]) * (x[i] - y[i])).sum()
    };
    let lhs = e(&a, &b);
    let rhs = e(&a, &p) + e(&b, &q) + e(&p, &q);
    (lhs - rhs).abs() / lhs.max(1e-300)
}

fn part23(r: &mut Rng) -> bool {
    let mut ok = true;
    let mut mism_total = 0u64;
    let mut tested_total = 0u64;
    let mut worst_rel = 0.0f64;
    for _trial in 0..300 {
        let k01 = 1 + r.below(4) as i128;
        let kk = [[1 + r.below(4) as i128, k01], [k01, 1 + r.below(4) as i128]];
        for &(i0, n, s) in &[(1usize, 4usize, 1usize), (1, 6, 2), (0, 8, 2), (3, 5, 1)] {
            let (mm, tt) = likelihood_check(&kk, i0, n, s);
            mism_total += mm;
            tested_total += tt;
        }
        let rel = decomposition_check(r, &kk);
        if rel > worst_rel {
            worst_rel = rel;
        }
    }
    println!("part2 likelihood cells tested={} mismatches={}", tested_total, mism_total);
    println!("part3 decomposition worst relative error={:.3e}", worst_rel);
    if mism_total > 0 || worst_rel > 1e-12 {
        ok = false;
    }
    ok
}

// ---------- Part 4: BW (4) ----------
fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

fn project_out(v: &mut Vec<f64>, basis: &[Vec<f64>]) {
    // Gram-Schmidt orthonormalize basis then remove components (twice for stability)
    let mut ortho: Vec<Vec<f64>> = Vec::new();
    for bvec in basis {
        let mut u = bvec.clone();
        for o in &ortho {
            let c = dot(&u, o);
            for i in 0..u.len() {
                u[i] -= c * o[i];
            }
        }
        let nrm = dot(&u, &u).sqrt();
        if nrm > 1e-12 {
            for x in u.iter_mut() {
                *x /= nrm;
            }
            ortho.push(u);
        }
    }
    for _ in 0..2 {
        for o in &ortho {
            let c = dot(v, o);
            for i in 0..v.len() {
                v[i] -= c * o[i];
            }
        }
    }
}

fn part4(r: &mut Rng) -> bool {
    let dim = 14usize;
    let groups = 7usize; // indices 0..6
    let mut worst = 0.0f64; // max of upper ratio
    let mut worst_lower = f64::INFINITY; // min of (Dw/F) - (F/(f-g))
    let mut trials = 0u64;
    for t in 0..200_000u64 {
        let l = 1 + r.below(2) as usize; // 1 or 2
        let rr = 4 + r.below(2) as usize; // 4 or 5
        let mut dvec: Vec<Vec<f64>> = (0..groups).map(|_| (0..dim).map(|_| r.sym()).collect()).collect();
        if t % 3 == 1 {
            // adversarial: neighbors nearly opposite
            for i in 1..groups {
                let prev = dvec[i - 1].clone();
                for j in 0..dim {
                    dvec[i][j] = -prev[j] + 0.3 * r.sym();
                }
            }
        }
        let mut f: Vec<f64> = (0..dim).map(|_| r.sym()).collect();
        let others_l: Vec<Vec<f64>> = (0..groups).filter(|&i| i != l).map(|i| dvec[i].clone()).collect();
        project_out(&mut f, &others_l);
        let mut g: Vec<f64> = (0..dim).map(|_| r.sym()).collect();
        let others_r: Vec<Vec<f64>> = (0..groups).filter(|&i| i != rr).map(|i| dvec[i].clone()).collect();
        project_out(&mut g, &others_r);
        let ff: Vec<f64> = (0..dim).map(|j| f[j] + g[j]).collect();
        let fnorm2 = dot(&ff, &ff);
        let dsum: Vec<f64> = (0..dim).map(|j| (0..groups).map(|i| dvec[i][j]).sum()).collect();
        let fd = dot(&ff, &dsum);
        if fnorm2 < 1e-6 || fd.abs() < 1e-3 {
            continue;
        }
        let scale = fnorm2 / fd;
        for i in 0..groups {
            for j in 0..dim {
                dvec[i][j] *= scale;
            }
        }
        let dsum: Vec<f64> = (0..dim).map(|j| (0..groups).map(|i| dvec[i][j]).sum()).collect();
        let mut w = vec![0.0; groups];
        for i in 0..groups {
            w[i] = if i <= l { 1.0 } else if i >= rr { -1.0 } else { r.sym() };
        }
        let dw: Vec<f64> = (0..dim).map(|j| (0..groups).map(|i| w[i] * dvec[i][j]).sum()).collect();
        let dmf: Vec<f64> = (0..dim).map(|j| dsum[j] - ff[j]).collect();
        let eps = dot(&dmf, &dmf).sqrt() / fnorm2.sqrt();
        let mut c = 0.0;
        for i in 0..groups {
            for j in (i + 1)..groups {
                let bij = (-dot(&dvec[i], &dvec[j])).max(0.0);
                c += (w[i] - w[j]).powi(2) * bij;
            }
        }
        c /= fnorm2;
        let rbound = (eps + (eps * eps + 4.0 * c).sqrt()) / 2.0;
        let ratio = dot(&dw, &dw) / fnorm2;
        let upper = 1.0 + c + 2.0 * eps * rbound;
        let fmg: Vec<f64> = (0..dim).map(|j| f[j] - g[j]).collect();
        let lower = fnorm2 / dot(&fmg, &fmg);
        // identity <f-g, D_w> = ||F||^2
        let ident = (dot(&fmg, &dw) - fnorm2).abs() / fnorm2;
        assert!(ident < 1e-8, "identity (1) failed: {}", ident);
        trials += 1;
        worst = worst.max(ratio / upper);
        worst_lower = worst_lower.min((ratio - lower) / ratio.max(1e-300));
    }
    println!("part4 trials={} max(||D_w||^2/||F||^2 / upper)={:.12} min relative lower slack={:.3e}", trials, worst, worst_lower);
    worst <= 1.0 + 1e-9 && worst_lower >= -1e-9
}

fn main() {
    let mut r = Rng(0xD1B54A32D192ED03);
    let p1 = part1();
    let p23 = part23(&mut r);
    let p4 = part4(&mut r);
    println!("verdict: part1={} part2-3={} part4={}", p1, p23, p4);
}
