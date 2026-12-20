//! YM-N35Cr-opus review checks C1, S2, S3, S4 (registration in
//! docs/plans/yang-mills-mass-gap/ledger/evidence/YM-N35Cr-opus/registration.md).
//!
//! Finite-group realization of N35C Section 3: reference space (2T)^2 with
//! uniform probability, temporal degree-one polynomial on two self-links with
//! exact conjugation average over 2T, spatial degree-one half weight on the
//! commutator face. Exact identities are checked modulo p = 2^61 - 1; the
//! small-pencil decisions use f64. Standard library only.

use std::collections::HashMap;

const PM: u64 = (1u64 << 61) - 1;
const NG: usize = 24;
const NX: usize = NG * NG;
const R: usize = 5;

fn red(x: u128) -> u64 {
    let lo = (x as u64) & PM;
    let hi = (x >> 61) as u64;
    let s = lo + hi;
    let s = (s & PM) + (s >> 61);
    if s >= PM {
        s - PM
    } else {
        s
    }
}
fn mulm(a: u64, b: u64) -> u64 {
    red(a as u128 * b as u128)
}
fn addm(a: u64, b: u64) -> u64 {
    let s = a + b;
    if s >= PM {
        s - PM
    } else {
        s
    }
}
fn subm(a: u64, b: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        a + PM - b
    }
}
fn powm(mut a: u64, mut e: u64) -> u64 {
    let mut r = 1u64;
    while e > 0 {
        if e & 1 == 1 {
            r = mulm(r, a);
        }
        a = mulm(a, a);
        e >>= 1;
    }
    r
}
fn invm(a: u64) -> u64 {
    assert!(a != 0, "division by zero mod p");
    powm(a, PM - 2)
}
fn im(n: i64) -> u64 {
    let r = n.rem_euclid(PM as i64);
    r as u64
}
fn fr(n: i64, d: i64) -> u64 {
    mulm(im(n), invm(im(d)))
}

type Q = [i64; 4]; // doubled quaternion coordinates

fn qmul(a: &Q, b: &Q) -> Q {
    let w = a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3];
    let x = a[0] * b[1] + a[1] * b[0] + a[2] * b[3] - a[3] * b[2];
    let y = a[0] * b[2] - a[1] * b[3] + a[2] * b[0] + a[3] * b[1];
    let z = a[0] * b[3] + a[1] * b[2] - a[2] * b[1] + a[3] * b[0];
    for c in [w, x, y, z] {
        assert!(c % 2 == 0, "2T not closed");
    }
    [w / 2, x / 2, y / 2, z / 2]
}
fn qconj(a: &Q) -> Q {
    [a[0], -a[1], -a[2], -a[3]]
}

struct Group {
    el: Vec<Q>,
    idx: HashMap<Q, usize>,
    mul: Vec<Vec<usize>>,
    inv: Vec<usize>,
}

fn build_group() -> Group {
    let mut el: Vec<Q> = Vec::new();
    for i in 0..4 {
        for s in [2i64, -2] {
            let mut q = [0i64; 4];
            q[i] = s;
            el.push(q);
        }
    }
    for m in 0..16 {
        let mut q = [0i64; 4];
        for (i, qi) in q.iter_mut().enumerate() {
            *qi = if (m >> i) & 1 == 1 { -1 } else { 1 };
        }
        el.push(q);
    }
    assert_eq!(el.len(), NG);
    let mut idx = HashMap::new();
    for (i, q) in el.iter().enumerate() {
        idx.insert(*q, i);
    }
    let mut mul = vec![vec![0usize; NG]; NG];
    for a in 0..NG {
        for b in 0..NG {
            mul[a][b] = *idx.get(&qmul(&el[a], &el[b])).expect("closure");
        }
    }
    let inv = (0..NG).map(|a| *idx.get(&qconj(&el[a])).unwrap()).collect();
    Group { el, idx, mul, inv }
}

// ---------- small f64 linear algebra ----------
type Mf = Vec<Vec<f64>>;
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
fn mv(a: &Mf, x: &[f64]) -> Vec<f64> {
    a.iter().map(|r| r.iter().zip(x).map(|(p, q)| p * q).sum()).collect()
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
    for _ in 0..100 {
        let mut off = 0.0;
        for i in 0..n {
            for j in 0..n {
                if i != j {
                    off += a[i][j] * a[i][j];
                }
            }
        }
        if off < 1e-30 {
            break;
        }
        for p in 0..n {
            for q in (p + 1)..n {
                if a[p][q].abs() < 1e-300 {
                    continue;
                }
                let th = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
                let t = th.signum() / (th.abs() + (th * th + 1.0).sqrt());
                let t = if th == 0.0 { 1.0 } else { t };
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for k in 0..n {
                    let akp = a[k][p];
                    let akq = a[k][q];
                    a[k][p] = c * akp - s * akq;
                    a[k][q] = s * akp + c * akq;
                }
                for k in 0..n {
                    let apk = a[p][k];
                    let aqk = a[q][k];
                    a[p][k] = c * apk - s * aqk;
                    a[q][k] = s * apk + c * aqk;
                }
            }
        }
    }
    (0..n).map(|i| a[i][i]).fold(f64::NEG_INFINITY, f64::max)
}
/// Largest lambda with N x = lambda D x, D positive definite.
fn gen_top(n: &Mf, d: &Mf) -> f64 {
    let l = chol(d).expect("denominator not PD");
    let li = lower_inv(&l);
    let c = mm(&mm(&li, n), &tr(&li));
    let c = lin(0.5, &c, 0.5, &tr(&c));
    jacobi_max(&c)
}
/// Orthonormal basis (columns) of the orthogonal complement of w, by one
/// Householder reflection H = I - 2 u u^T / u^T u with u = w/|w| + s e_k,
/// k = argmax |w_k|, s = sign(w_k). H w/|w| = -s e_k, so the columns of H
/// other than k are orthonormal and orthogonal to w. (Run 1 used classical
/// Gram-Schmidt, which lost orthogonality when w was nearly a coordinate
/// axis; see the evidence README.)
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
        let col: Vec<f64> = (0..n)
            .map(|r| (if r == c { 1.0 } else { 0.0 }) - 2.0 * u[r] * u[c] / uu)
            .collect();
        cols.push(col);
    }
    tr(&cols)
}
fn congr(w: &Mf, a: &Mf) -> Mf {
    let c = mm(&mm(&tr(w), a), w);
    lin(0.5, &c, 0.5, &tr(&c))
}

// ---------- mod p small matrices ----------
type Mm = Vec<Vec<u64>>;
fn mzeros(n: usize, m: usize) -> Mm {
    vec![vec![0u64; m]; n]
}
fn mmm(a: &Mm, b: &Mm) -> Mm {
    let (n, k, m) = (a.len(), b.len(), b[0].len());
    let mut c = mzeros(n, m);
    for i in 0..n {
        for j in 0..m {
            let mut s: u128 = 0;
            for l in 0..k {
                s += mulm(a[i][l], b[l][j]) as u128;
            }
            c[i][j] = red(s);
        }
    }
    c
}
fn mmv(a: &Mm, x: &[u64]) -> Vec<u64> {
    a.iter()
        .map(|r| {
            let mut s: u128 = 0;
            for (p, q) in r.iter().zip(x) {
                s += mulm(*p, *q) as u128;
            }
            red(s)
        })
        .collect()
}
fn mscale(a: &Mm, c: u64) -> Mm {
    a.iter().map(|r| r.iter().map(|x| mulm(*x, c)).collect()).collect()
}
fn mlin(a: u64, x: &Mm, b: u64, y: &Mm) -> Mm {
    x.iter()
        .zip(y)
        .map(|(r, s)| r.iter().zip(s).map(|(p, q)| addm(mulm(a, *p), mulm(b, *q))).collect())
        .collect()
}
fn dotm(x: &[u64], y: &[u64]) -> u64 {
    let mut s: u128 = 0;
    for (p, q) in x.iter().zip(y) {
        s += mulm(*p, *q) as u128;
    }
    red(s)
}
/// c = a^T b for NX x NX row-major matrices, computing the upper triangle (symmetric result).
fn gram_sym(at: &[Vec<u64>], bt: &[Vec<u64>]) -> Vec<Vec<u64>> {
    let n = at.len();
    let mut c = vec![vec![0u64; n]; n];
    for i in 0..n {
        for j in i..n {
            let mut s: u128 = 0;
            let (ri, rj) = (&at[i], &bt[j]);
            for k in 0..ri.len() {
                s += mulm(ri[k], rj[k]) as u128;
            }
            let v = red(s);
            c[i][j] = v;
            c[j][i] = v;
        }
    }
    c
}

struct Coupling {
    label: &'static str,
    gn: i64,
    gd: i64,
}

fn get_row<'a>(rows: &'a HashMap<(usize, usize), Vec<u64>>, b: usize, l: usize) -> &'a Vec<u64> {
    rows.get(&(b, l)).expect("row")
}
fn pick<'a>(l: usize, t1: &'a Mm, t2: &'a Mm, t4: &'a Mm) -> &'a Mm {
    match l {
        1 => t1,
        2 => t2,
        4 => t4,
        _ => panic!("no full matrix"),
    }
}

fn main() {
    let grp = build_group();
    let el = &grp.el;
    let inv2 = invm(2);
    let inv4 = invm(4);
    let inv24 = invm(24);
    let invnx = invm(NX as u64);
    // pair dot products x.z (mod p and f64)
    let mut dotq = vec![vec![0u64; NG]; NG];
    let mut dotf = vec![vec![0f64; NG]; NG];
    for a in 0..NG {
        for b in 0..NG {
            let s: i64 = (0..4).map(|i| el[a][i] * el[b][i]).sum();
            dotq[a][b] = mulm(im(s), inv4);
            dotf[a][b] = s as f64 / 4.0;
        }
    }
    // conjugation table g y g^{-1}
    let mut cj = vec![vec![0usize; NG]; NG];
    for g in 0..NG {
        for y in 0..NG {
            cj[g][y] = grp.mul[grp.mul[g][y]][grp.inv[g]];
        }
    }
    // commutator real part (doubled coordinate w), and v' features
    let comm_re2 = |x: usize| -> i64 {
        let (a, b) = (x / NG, x % NG);
        let c = grp.mul[grp.mul[grp.mul[a][b]][grp.inv[a]]][grp.inv[b]];
        el[c][0]
    };
    let vprime_q = |x: usize| -> [u64; R] {
        let (a, b) = (x / NG, x % NG);
        let a0 = mulm(im(el[a][0]), inv2);
        let b0 = mulm(im(el[b][0]), inv2);
        let vv: i64 = (1..4).map(|i| el[a][i] * el[b][i]).sum();
        [1, a0, b0, mulm(a0, b0), mulm(im(vv), inv4)]
    };
    let vprime_f = |x: usize| -> [f64; R] {
        let (a, b) = (x / NG, x % NG);
        let a0 = el[a][0] as f64 / 2.0;
        let b0 = el[b][0] as f64 / 2.0;
        let vv: i64 = (1..4).map(|i| el[a][i] * el[b][i]).sum();
        [1.0, a0, b0, a0 * b0, vv as f64 / 4.0]
    };
    let w = *grp.idx.get(&[1i64, 1, 1, 1]).unwrap();
    let wp = *grp.idx.get(&[1i64, -1, 1, -1]).unwrap();
    let one = *grp.idx.get(&[2i64, 0, 0, 0]).unwrap();
    let ii = *grp.idx.get(&[0i64, 2, 0, 0]).unwrap();
    let jj = *grp.idx.get(&[0i64, 0, 2, 0]).unwrap();
    let pins: Vec<(usize, &str)> = vec![
        (one * NG + one, "(1,1)"),
        (ii * NG + jj, "(i,j)"),
        (w * NG + ii, "(w,i)"),
        (w * NG + wp, "(w,w')"),
    ];
    let couplings = [
        Coupling { label: "1/10", gn: 1, gd: 10 },
        Coupling { label: "1/2", gn: 1, gd: 2 },
        Coupling { label: "2", gn: 2, gd: 1 },
    ];
    let rings: [(usize, usize, usize); 3] = [(9, 1, 3), (12, 1, 4), (13, 2, 3)];
    let q0s: [(i64, i64); 2] = [(1, 2), (1, 15)];
    let mut gate_fail = 0usize;
    let mut neg_detect = [0usize; 3];
    let mut neg_tried = [0usize; 3];

    for cp in &couplings {
        println!("=== coupling gamma = beta_s = {} ===", cp.label);
        let gq = fr(cp.gn, cp.gd);
        let gf = cp.gn as f64 / cp.gd as f64;
        let opg = addm(1, gq);
        // direct K (mod p and f64)
        let mut kq = vec![vec![0u64; NX]; NX];
        let mut kf = vec![vec![0f64; NX]; NX];
        for x in 0..NX {
            let (x1, x2) = (x / NG, x % NG);
            for y in 0..NX {
                let (y1, y2) = (y / NG, y % NG);
                let mut sq: u128 = 0;
                let mut sf = 0.0;
                for g in 0..NG {
                    let z1 = cj[g][y1];
                    let z2 = cj[g][y2];
                    let f1 = addm(opg, mulm(gq, dotq[x1][z1]));
                    let f2 = addm(opg, mulm(gq, dotq[x2][z2]));
                    sq += mulm(f1, f2) as u128;
                    sf += (1.0 + gf + gf * dotf[x1][z1]) * (1.0 + gf + gf * dotf[x2][z2]);
                }
                kq[x][y] = mulm(red(sq), inv24);
                kf[x][y] = sf / 24.0;
            }
        }
        // E0: predicted coefficient form, symmetry, invariance
        let ad = [mulm(opg, opg), mulm(gq, opg), mulm(gq, opg), mulm(gq, gq), mulm(mulm(gq, gq), invm(3))];
        let vpq: Vec<[u64; R]> = (0..NX).map(|x| vprime_q(x)).collect();
        let mut e0 = 0usize;
        for x in 0..NX {
            for y in 0..NX {
                let mut s = 0u64;
                for k in 0..R {
                    s = addm(s, mulm(ad[k], mulm(vpq[x][k], vpq[y][k])));
                }
                if s != kq[x][y] || kq[x][y] != kq[y][x] {
                    e0 += 1;
                }
            }
        }
        for g in 0..NG {
            for x in 0..NX {
                let gx = cj[g][x / NG] * NG + cj[g][x % NG];
                for y in (0..NX).step_by(7) {
                    if kq[gx][y] != kq[x][y] {
                        e0 += 1;
                    }
                }
            }
        }
        println!("E0 coefficient form / symmetry / invariance mismatches: {}", e0);
        gate_fail += e0;
        // spatial factor and basis
        let bsq = fr(cp.gn, cp.gd); // beta_s = gamma
        let hq: Vec<u64> = (0..NX)
            .map(|x| addm(1, mulm(mulm(bsq, inv2), addm(1, mulm(im(comm_re2(x)), inv2)))))
            .collect();
        let hf: Vec<f64> = (0..NX).map(|x| 1.0 + 0.5 * gf * (1.0 + comm_re2(x) as f64 / 2.0)).collect();
        let vq: Vec<Vec<u64>> = (0..NX).map(|x| vpq[x].iter().map(|c| mulm(*c, hq[x])).collect()).collect();
        let vf: Vec<Vec<f64>> = (0..NX).map(|x| vprime_f(x).iter().map(|c| c * hf[x]).collect()).collect();
        // T1 direct (mod p, f64)
        let mut t1q = vec![vec![0u64; NX]; NX];
        let mut t1f = vec![vec![0f64; NX]; NX];
        for x in 0..NX {
            for y in 0..NX {
                t1q[x][y] = mulm(mulm(hq[x], kq[x][y]), hq[y]);
                t1f[x][y] = hf[x] * kf[x][y] * hf[y];
            }
        }
        drop(kq);
        drop(kf);
        // S, A, A_l (mod p and f64)
        let mut sq = mzeros(R, R);
        let mut sf = zeros(R, R);
        for x in 0..NX {
            for i in 0..R {
                for j in 0..R {
                    sq[i][j] = addm(sq[i][j], mulm(vq[x][i], vq[x][j]));
                    sf[i][j] += vf[x][i] * vf[x][j];
                }
            }
        }
        sq = mscale(&sq, invnx);
        for r in sf.iter_mut() {
            for c in r.iter_mut() {
                *c /= NX as f64;
            }
        }
        let mut aq = mzeros(R, R);
        let mut af = zeros(R, R);
        let adf = [(1.0 + gf) * (1.0 + gf), gf * (1.0 + gf), gf * (1.0 + gf), gf * gf, gf * gf / 3.0];
        for k in 0..R {
            aq[k][k] = ad[k];
            af[k][k] = adf[k];
        }
        let lmax = 13usize;
        let mut alq: Vec<Mm> = vec![mzeros(R, R), aq.clone()];
        let mut alf: Vec<Mf> = vec![zeros(R, R), af.clone()];
        for l in 2..=lmax {
            alq.push(mmm(&mmm(&alq[l - 1], &sq), &aq));
            alf.push(mm(&mm(&alf[l - 1], &sf), &af));
        }
        let kern_q = |l: usize, x: usize, y: usize| -> u64 { dotm(&vq[x], &mmv(&alq[l], &vq[y])) };
        // full T2, T4 by direct composition (mod p), check E1
        let t1t: Vec<Vec<u64>> = (0..NX).map(|y| (0..NX).map(|x| t1q[x][y]).collect()).collect();
        let t2q = mscale(&gram_sym(&t1q, &t1t), invnx); // T1 symmetric: rows of T1 = columns
        let t4q = mscale(&gram_sym(&t2q, &t2q), invnx);
        let mut e1 = 0usize;
        for (l, mat) in [(1usize, &t1q), (2, &t2q), (4, &t4q)] {
            for x in 0..NX {
                let ax = mmv(&alq[l], &vq[x]);
                for y in 0..NX {
                    if dotm(&ax, &vq[y]) != mat[x][y] {
                        e1 += 1;
                    }
                }
            }
        }
        // rows T_l(b, .) for pins by iteration, compared to coefficient form
        let mut rows: HashMap<(usize, usize), Vec<u64>> = HashMap::new();
        for &(b, _) in &pins {
            let mut row = t1q[b].clone();
            rows.insert((b, 1), row.clone());
            for l in 2..=lmax {
                let mut nr = vec![0u64; NX];
                for y in 0..NX {
                    let mut s: u128 = 0;
                    for z in 0..NX {
                        s += mulm(row[z], t1q[z][y]) as u128;
                    }
                    nr[y] = mulm(red(s), invnx);
                }
                row = nr;
                rows.insert((b, l), row.clone());
            }
            for l in 1..=lmax {
                let r = &rows[&(b, l)];
                for y in (0..NX).step_by(5) {
                    if kern_q(l, b, y) != r[y] {
                        e1 += 1;
                    }
                }
            }
        }
        println!("E1 transfer-power coefficient mismatches: {}", e1);
        gate_fail += e1;

        // ---------------- exact gates per ring and pin ----------------
        for &(pe, hs, t) in &rings {
            for &(b, bname) in &pins {
                let fv = get_row(&rows, b, t * hs).clone();
                let rv = get_row(&rows, b, pe - t * hs).clone();
                let zb = get_row(&rows, b, pe)[b];
                let izb = invm(zb);
                let cf = mmv(&alq[t * hs], &vq[b]);
                let psi: Vec<Vec<u64>> = (0..NX).map(|y| {
                    let iy = invm(fv[y]);
                    vq[y].iter().map(|c| mulm(*c, iy)).collect()
                }).collect();
                // G from (6)
                let mut gm = mzeros(R, R);
                for y in 0..NX {
                    let wgt = mulm(rv[y], invm(fv[y]));
                    for i in 0..R {
                        for j in 0..R {
                            gm[i][j] = addm(gm[i][j], mulm(wgt, mulm(vq[y][i], vq[y][j])));
                        }
                    }
                }
                gm = mscale(&gm, mulm(izb, invnx));
                let mut bjs: Vec<Mm> = Vec::new();
                for j in 1..=2usize {
                    let aj = get_row(&rows, b, (t - j) * hs).clone();
                    let hj = get_row(&rows, b, pe - (t - j) * hs).clone();
                    let tj = pick(j * hs, &t1q, &t2q, &t4q);
                    // direct joint law Pr(x,y) proportional to a_j(x) T_{jh}(x,y) R(y)
                    let mut wxy = vec![vec![0u64; NX]; NX];
                    let mut tot: u128 = 0;
                    for x in 0..NX {
                        for y in 0..NX {
                            let v = mulm(mulm(aj[x], tj[x][y]), rv[y]);
                            wxy[x][y] = v;
                            tot += v as u128;
                        }
                    }
                    let itot = invm(red(tot));
                    let mut mu = vec![0u64; NX];
                    let mut nu = vec![0u64; NX];
                    for x in 0..NX {
                        for y in 0..NX {
                            let p = mulm(wxy[x][y], itot);
                            wxy[x][y] = p;
                            mu[x] = addm(mu[x], p);
                            nu[y] = addm(nu[y], p);
                        }
                    }
                    // marginal identities
                    let mut emarg = 0usize;
                    for y in 0..NX {
                        if nu[y] != mulm(mulm(fv[y], rv[y]), mulm(izb, invnx)) {
                            emarg += 1;
                        }
                        if mu[y] != mulm(mulm(aj[y], hj[y]), mulm(izb, invnx)) {
                            emarg += 1;
                        }
                    }
                    // direct kernel k(y,y') = sum_x Q(x,y) Q(x,y') / mu(x), Q = Pr/nu(y)
                    let inu: Vec<u64> = nu.iter().map(|v| invm(*v)).collect();
                    let imu: Vec<u64> = mu.iter().map(|v| invm(*v)).collect();
                    let qt: Vec<Vec<u64>> = (0..NX).map(|y| (0..NX).map(|x| mulm(wxy[x][y], inu[y])).collect()).collect();
                    let q2t: Vec<Vec<u64>> = (0..NX).map(|y| (0..NX).map(|x| mulm(qt[y][x], imu[x])).collect()).collect();
                    let kd = gram_sym(&qt, &q2t);
                    // formula (6)
                    let mut jm = mzeros(R, R);
                    let mut jn1 = mzeros(R, R);
                    for x in 0..NX {
                        let wgt = mulm(aj[x], invm(hj[x]));
                        let wn = mulm(mulm(aj[x], hj[x]), mulm(izb, izb));
                        for i in 0..R {
                            for k in 0..R {
                                let vv = mulm(vq[x][i], vq[x][k]);
                                jm[i][k] = addm(jm[i][k], mulm(wgt, vv));
                                jn1[i][k] = addm(jn1[i][k], mulm(wn, vv));
                            }
                        }
                    }
                    jm = mscale(&jm, invnx);
                    jn1 = mscale(&jn1, invnx);
                    let ajh = &alq[j * hs];
                    let bj = mscale(&mmm(&mmm(ajh, &jm), ajh), zb);
                    let neg1 = mscale(&mmm(&mmm(ajh, &jn1), ajh), zb);
                    let neg2 = mscale(&mmm(&mmm(ajh, &jm), ajh), mulm(zb, zb));
                    let neg3 = mscale(&mmm(&mmm(&alq[j], &jm), &alq[j]), zb);
                    let kern_ok = |bm: &Mm| -> usize {
                        let mut bad = 0usize;
                        for y in 0..NX {
                            let by = mmv(bm, &psi[y]);
                            for y2 in 0..NX {
                                if dotm(&by, &psi[y2]) != kd[y][y2] {
                                    bad += 1;
                                }
                            }
                        }
                        bad
                    };
                    let e2 = kern_ok(&bj) + emarg;
                    for (ni, nb) in [(0usize, &neg1), (1, &neg2)] {
                        neg_tried[ni] += 1;
                        if kern_ok(nb) > 0 {
                            neg_detect[ni] += 1;
                        }
                    }
                    if hs == 2 {
                        neg_tried[2] += 1;
                        if kern_ok(&neg3) > 0 {
                            neg_detect[2] += 1;
                        }
                    }
                    // E4 traces
                    let bg = mmm(&bj, &gm);
                    let tr1: u64 = (0..R).fold(0, |s, i| addm(s, bg[i][i]));
                    let bg2 = mmm(&bg, &bg);
                    let tr2: u64 = (0..R).fold(0, |s, i| addm(s, bg2[i][i]));
                    let mut d1: u128 = 0;
                    let mut d2: u128 = 0;
                    for y in 0..NX {
                        d1 += mulm(kd[y][y], nu[y]) as u128;
                        for y2 in 0..NX {
                            d2 += mulm(mulm(kd[y][y2], kd[y][y2]), mulm(nu[y], nu[y2])) as u128;
                        }
                    }
                    let e4 = (red(d1) != tr1) as usize + (red(d2) != tr2) as usize;
                    gate_fail += e2 + e4;
                    if e2 + e4 > 0 {
                        println!("FAIL E2/E4 ring {:?} pin {} j {}: {} {}", (pe, hs, t), bname, j, e2, e4);
                    }
                    bjs.push(bj);
                }
                // G equals sum nu psi psi^T (nu from formula, already checked against direct)
                let mut gd = mzeros(R, R);
                for y in 0..NX {
                    let nuy = mulm(mulm(fv[y], rv[y]), mulm(izb, invnx));
                    for i in 0..R {
                        for k in 0..R {
                            gd[i][k] = addm(gd[i][k], mulm(nuy, mulm(psi[y][i], psi[y][k])));
                        }
                    }
                }
                let mut e3 = (gd != gm) as usize;
                for y in 0..NX {
                    if dotm(&psi[y], &cf) != 1 {
                        e3 += 1;
                    }
                }
                let gcf = mmv(&gm, &cf);
                let pred = mmv(&mscale(&mmm(&sq, &alq[pe - t * hs]), izb), &vq[b]);
                if gcf != pred {
                    e3 += 1;
                }
                for bj in &bjs {
                    if mmv(bj, &gcf) != cf {
                        e3 += 1;
                    }
                }
                for &(qn, qd) in &q0s {
                    let q0 = fr(qn, qd);
                    let bb = mlin(addm(1, q0), &bjs[0], PM - 1, &bjs[1]);
                    let form = mlin(q0, &gm, PM - 1, &mmm(&mmm(&gm, &bb), &gm));
                    if mmv(&form, &cf).iter().any(|v| *v != 0) {
                        e3 += 1;
                    }
                }
                gate_fail += e3;
                println!("ring {:?} pin {}: E2/E3/E4 checked, E3 mismatches {}", (pe, hs, t), bname, e3);
            }
        }
        drop(t2q);
        drop(t4q);
        drop(t1q);

        // ---------------- f64 decisions (all pins) ----------------
        let kern_f = |l: usize, x: usize, y: usize| -> f64 {
            let ay = mv(&alf[l], &vf[y]);
            vf[x].iter().zip(&ay).map(|(p, q)| p * q).sum()
        };
        // log T1 table
        let lt1: Vec<Vec<f64>> = (0..NX).map(|x| (0..NX).map(|y| t1f[x][y].ln()).collect()).collect();
        // Birkhoff diameters sigma_1, sigma_2
        let t2f: Vec<Vec<f64>> = (0..NX).map(|x| (0..NX).map(|y| kern_f(2, x, y).ln()).collect()).collect();
        let diam = |lt: &Vec<Vec<f64>>| -> f64 {
            let mut best: f64 = 0.0;
            for x in 0..NX {
                for x2 in (x + 1)..NX {
                    let (mut mx, mut mn) = (f64::NEG_INFINITY, f64::INFINITY);
                    for y in 0..NX {
                        let d = lt[x][y] - lt[x2][y];
                        mx = mx.max(d);
                        mn = mn.min(d);
                    }
                    best = best.max(mx - mn);
                }
            }
            best
        };
        let sig1 = diam(&lt1);
        let sig2 = diam(&t2f);
        println!("S4 Birkhoff log cross-ratio diameter sigma_1 = {:.6e}, sigma_2 = {:.6e}", sig1, sig2);
        // pair oscillation for kappa
        let mut osc = vec![vec![0f64; NX]; NX];
        for b in 0..NX {
            for b2 in (b + 1)..NX {
                let (mut mx, mut mn) = (f64::NEG_INFINITY, f64::INFINITY);
                for z in 0..NX {
                    let d = lt1[b][z] - lt1[b2][z];
                    mx = mx.max(d);
                    mn = mn.min(d);
                }
                osc[b][b2] = mx - mn;
                osc[b2][b] = mx - mn;
            }
        }
        for &(pe, hs, t) in &rings {
            let sigh = if hs == 1 { sig1 } else { sig2 };
            let mut qstar = vec![0f64; NX];
            let mut worst_s4 = f64::NEG_INFINITY;
            let mut s4_viol = 0usize;
            let mut lam_max = [0f64; 2];
            let mut pinmats: Vec<(Mf, Mf, Mf, Vec<f64>)> = Vec::with_capacity(NX);
            for b in 0..NX {
                let fv: Vec<f64> = (0..NX).map(|y| kern_f(t * hs, b, y)).collect();
                let rv: Vec<f64> = (0..NX).map(|y| kern_f(pe - t * hs, b, y)).collect();
                let zb = kern_f(pe, b, b);
                let mut g = zeros(R, R);
                for y in 0..NX {
                    let wgt = rv[y] / fv[y] / zb / NX as f64;
                    for i in 0..R {
                        for k in 0..R {
                            g[i][k] += wgt * vf[y][i] * vf[y][k];
                        }
                    }
                }
                let mut bm: Vec<Mf> = Vec::new();
                for j in 1..=2usize {
                    let mut jm = zeros(R, R);
                    for x in 0..NX {
                        let wgt = kern_f((t - j) * hs, b, x) / kern_f(pe - (t - j) * hs, x, b) / NX as f64;
                        for i in 0..R {
                            for k in 0..R {
                                jm[i][k] += wgt * vf[x][i] * vf[x][k];
                            }
                        }
                    }
                    let a = &alf[j * hs];
                    let bj = mm(&mm(a, &jm), a);
                    bm.push(bj.iter().map(|r| r.iter().map(|v| v * zb).collect()).collect());
                }
                let cf = mv(&alf[t * hs], &vf[b]);
                let gcf = mv(&g, &cf);
                let wb = complement(&gcf);
                let dden = congr(&wb, &g);
                let gb1g = mm(&mm(&g, &bm[0]), &g);
                let gb2g = mm(&mm(&g, &bm[1]), &g);
                for (qi, &(qn, qd)) in q0s.iter().enumerate() {
                    let q0 = qn as f64 / qd as f64;
                    let num = congr(&wb, &lin(1.0 + q0, &gb1g, -1.0, &gb2g));
                    let lc = gen_top(&num, &dden);
                    lam_max[qi] = lam_max[qi].max(lc);
                    let bound = (1.0 + q0) * (sigh.exp() - 1.0).powi(2);
                    worst_s4 = worst_s4.max(lc - bound);
                    if lc > bound + 1e-12 {
                        s4_viol += 1;
                    }
                }
                let qn = congr(&wb, &lin(1.0, &gb1g, -1.0, &gb2g));
                let qd = congr(&wb, &lin(1.0, &g, -1.0, &gb1g));
                qstar[b] = gen_top(&qn, &qd).max(0.0);
                if std::env::var("N35CR_DIAG").is_ok() && (qstar[b] > 0.1 || b == pins[0].0) {
                    let cgc: f64 = cf.iter().zip(&gcf).map(|(p, q)| p * q).sum();
                    let wtw = mm(&tr(&wb), &wb);
                    let wgcf: Vec<f64> = mv(&tr(&wb), &gcf);
                    println!(
                        "DIAG ring {:?} pin {} ({},{}) cFGcF {:.6e} gcf {:?} cf {:?} WtW diag {:?} Wt gcf {:?} q* {:.4e} min dden eig proxy {:.4e}",
                        (pe, hs, t), b, b / NG, b % NG, cgc, gcf, cf,
                        (0..R - 1).map(|i| wtw[i][i]).collect::<Vec<_>>(), wgcf, qstar[b],
                        -jacobi_max(&dden.iter().map(|r| r.iter().map(|v| -v).collect()).collect())
                    );
                }
                pinmats.push((g, bm[0].clone(), bm[1].clone(), cf));
            }
            // S2 pin transfer
            let mut s2_viol = 0usize;
            let mut s2_tight: f64 = 0.0;
            for b in 0..NX {
                for b2 in 0..NX {
                    if b == b2 {
                        continue;
                    }
                    let kappa = 2.0 * osc[b][b2];
                    let lhs = (1.0 + qstar[b2]).ln() - (1.0 + qstar[b]).ln();
                    if lhs > 2.0 * kappa + 1e-9 {
                        s2_viol += 1;
                    }
                    if kappa > 0.0 {
                        s2_tight = s2_tight.max(lhs / (2.0 * kappa));
                    }
                }
            }
            let qmax = qstar.iter().cloned().fold(0.0, f64::max);
            let qmin = qstar.iter().cloned().fold(f64::INFINITY, f64::min);
            println!(
                "ring {:?}: max lambda_c(q0=1/2) {:.6e}, (q0=1/15) {:.6e}; S4 violations {} (max lambda_c - bound {:.3e}); q* in [{:.6e}, {:.6e}]; S2 violations {}, max tightness {:.4}",
                (pe, hs, t), lam_max[0], lam_max[1], s4_viol, worst_s4, qmin, qmax, s2_viol, s2_tight
            );
            gate_fail += s2_viol + s4_viol;
            // S3 at the fixed pins
            for &(b, bname) in &pins {
                let (g, b1, b2, cf) = &pinmats[b];
                for &(qn, qd) in &q0s {
                    let q0 = qn as f64 / qd as f64;
                    let gb = mm(&mm(g, &lin(1.0 + q0, b1, -1.0, b2)), g);
                    let wb = complement(&mv(g, cf));
                    let lc = gen_top(&congr(&wb, &gb), &congr(&wb, g));
                    for &delta in &[1e-3f64, 1e-2] {
                        let bbar = lin((1.0 + q0) / (1.0 - delta), b1, -1.0 / (1.0 + delta), b2);
                        let gbg = mm(&mm(g, &bbar), g);
                        let lfull = gen_top(&gbg, g);
                        let lcent = gen_top(&congr(&wb, &gbg), &congr(&wb, g));
                        let eta_full = (lfull / (1.0 - delta) - q0).max(0.0);
                        let eta_cent = (lcent / (1.0 - delta) - q0).max(0.0);
                        let floor = ((1.0 + q0) / (1.0 - delta) - 1.0 / (1.0 + delta)) / (1.0 - delta) - q0;
                        let theta = 2.0 * (q0 * delta / (1.0 + delta) + (1.0 + q0) * delta / (1.0 - delta) + delta / (1.0 + delta));
                        let pred_zero = theta < q0 - lc;
                        let ok = eta_full >= floor - 1e-9 && (!pred_zero || eta_cent == 0.0);
                        if !ok {
                            gate_fail += 1;
                        }
                        println!(
                            "S3 ring {:?} pin {} q0 {}/{} delta {:.0e}: lambda_c {:.6e}, eta_full {:.6e} (floor {:.6e}), eta_cent {:.6e}, predicted zero {} -> {}",
                            (pe, hs, t), bname, qn, qd, delta, lc, eta_full, floor, eta_cent, pred_zero, if ok { "ok" } else { "FAIL" }
                        );
                    }
                }
            }
        }
    }
    println!(
        "negative controls detected: N1 {}/{}, N2 {}/{}, N3 {}/{}",
        neg_detect[0], neg_tried[0], neg_detect[1], neg_tried[1], neg_detect[2], neg_tried[2]
    );
    println!("TOTAL gate failures: {}", gate_fail);
}
