//! YM-N39c CPU oracle (standard library only).
//!
//!   ym_n39c_oracle selftest                big-integer layer against i128
//!   ym_n39c_oracle exact                   exact Z[phi] check: 120 nodes, norms, all 1365 monomials
//!   ym_n39c_oracle nodal FEATURES JOBS GPU the same Gram jobs by an independent f64 nodal sum
//!                                          (own features, own nodes, compensated sums)
#[path = "support/ym_n36b_common.rs"]
#[allow(dead_code)]
mod n36;
#[path = "support/ym_n39c_common.rs"]
#[allow(dead_code)]
mod common;
use common::*;
use std::collections::HashSet;

// ------------------------------------------------------------ exact arithmetic in Z[phi]
// (a, b) = a + b*phi with phi^2 = phi + 1.
type Zp = (i128, i128);
fn zadd(x: Zp, y: Zp) -> Zp {
    (x.0 + y.0, x.1 + y.1)
}
fn zmul(x: Zp, y: Zp) -> Zp {
    // (a + b phi)(c + d phi) = ac + (ad + bc) phi + bd (phi + 1)
    (x.0 * y.0 + x.1 * y.1, x.0 * y.1 + x.1 * y.0 + x.1 * y.1)
}

/// The 120 vertices of the 600-cell, each coordinate doubled (so it lies in Z[phi]).
fn nodes_doubled() -> Vec<[Zp; 4]> {
    let mut out: Vec<[Zp; 4]> = vec![];
    for i in 0..4 {
        for s in [-1i128, 1] {
            let mut p = [(0, 0); 4];
            p[i] = (2 * s, 0);
            out.push(p);
        }
    }
    for m in 0..16 {
        let mut p = [(0, 0); 4];
        for a in 0..4 {
            p[a] = (if (m >> a) & 1 == 1 { -1 } else { 1 }, 0);
        }
        out.push(p);
    }
    // base (0, 1, phi, phi - 1) doubled equals (0, 1, phi, phi-1)  (the node is base/2, doubling gives base)
    let base: [Zp; 4] = [(0, 0), (1, 0), (0, 1), (-1, 1)];
    let mut perm = [0usize; 4];
    fn rec(k: usize, used: &mut [bool; 4], perm: &mut [usize; 4], all: &mut Vec<[usize; 4]>) {
        if k == 4 {
            all.push(*perm);
            return;
        }
        for v in 0..4 {
            if !used[v] {
                used[v] = true;
                perm[k] = v;
                rec(k + 1, used, perm, all);
                used[v] = false;
            }
        }
    }
    let mut all = vec![];
    rec(0, &mut [false; 4], &mut perm, &mut all);
    for pm in all {
        let mut inv = 0;
        for i in 0..4 {
            for j in (i + 1)..4 {
                if pm[i] > pm[j] {
                    inv += 1;
                }
            }
        }
        if inv % 2 == 1 {
            continue;
        }
        for sg in 0..8 {
            let mut p = [(0, 0); 4];
            for k in 0..4 {
                let sign: i128 = if k >= 1 && (sg >> (k - 1)) & 1 == 1 { -1 } else { 1 };
                p[pm[k]] = (sign * base[k].0, sign * base[k].1);
            }
            out.push(p);
        }
    }
    out
}

fn gcd(a: i128, b: i128) -> i128 {
    if b == 0 { a.abs() } else { gcd(b, a % b) }
}

fn exact() {
    let nodes = nodes_doubled();
    assert_eq!(nodes.len(), 120, "node count");
    let set: HashSet<[Zp; 4]> = nodes.iter().cloned().collect();
    assert_eq!(set.len(), 120, "nodes distinct");
    for p in &nodes {
        let mut n = (0, 0);
        for c in p {
            n = zadd(n, zmul(*c, *c));
        }
        assert_eq!(n, (4, 0), "doubled node norm is exactly 4");
    }
    // closure under all coordinate sign changes (a symmetry the proof of the design uses)
    for p in &nodes {
        for a in 0..4 {
            let mut q = *p;
            q[a] = (-q[a].0, -q[a].1);
            assert!(set.contains(&q), "sign closure");
        }
    }
    // powers table of the doubled coordinates, up to degree 11
    let mut count = 0usize;
    let mut worst_bits = 0u32;
    let mut pw: Vec<Vec<[Zp; 13]>> = vec![]; // node, coordinate, power
    for p in &nodes {
        let mut row = vec![];
        for c in p {
            let mut t = [(1i128, 0i128); 13];
            for k in 1..13 {
                t[k] = zmul(t[k - 1], *c);
            }
            row.push(t);
        }
        pw.push(row);
    }
    for e0 in 0..=11usize {
        for e1 in 0..=(11 - e0) {
            for e2 in 0..=(11 - e0 - e1) {
                for e3 in 0..=(11 - e0 - e1 - e2) {
                    let e = [e0, e1, e2, e3];
                    let deg: u32 = e.iter().sum::<usize>() as u32;
                    let mut sum: Zp = (0, 0);
                    for n in 0..120 {
                        let mut t: Zp = (1, 0);
                        for c in 0..4 {
                            t = zmul(t, pw[n][c][e[c]]);
                        }
                        sum = zadd(sum, t);
                    }
                    worst_bits = worst_bits.max(128 - (sum.0.unsigned_abs().max(sum.1.unsigned_abs())).leading_zeros());
                    // Haar value: prod (2k-1)!! / (2^K (K+1)!) if all exponents even, else 0.
                    // The sum of the doubled monomials equals 2^deg * 120 * Haar.
                    let (num, den): (i128, i128) = if e.iter().any(|x| x % 2 == 1) {
                        (0, 1)
                    } else {
                        let kk: usize = e.iter().map(|x| x / 2).sum();
                        let mut nm: i128 = 1;
                        for x in e {
                            let k = x / 2;
                            for j in 0..k {
                                nm *= (2 * j + 1) as i128;
                            }
                        }
                        let mut dn: i128 = 1i128 << kk;
                        for j in 2..=(kk + 1) {
                            dn *= j as i128;
                        }
                        let g = gcd(nm, dn);
                        (nm / g, dn / g)
                    };
                    // sum = 120 * 2^deg * num / den, and the phi-part must vanish
                    assert_eq!(sum.1, 0, "irrational part vanishes for {:?}", e);
                    assert_eq!(sum.0 * den, 120 * (1i128 << deg) * num, "moment {:?}", e);
                    count += 1;
                }
            }
        }
    }
    assert_eq!(count, 1365);
    // Negative control: the rule is not a 12-design, so some degree-12 monomials must fail
    // (the first nonconstant H4 invariant has degree 12). The check above is therefore not vacuous.
    let mut fail12 = 0usize;
    let mut total12 = 0usize;
    for e0 in 0..=12usize {
        for e1 in 0..=(12 - e0) {
            for e2 in 0..=(12 - e0 - e1) {
                let e = [e0, e1, e2, 12 - e0 - e1 - e2];
                if e.iter().any(|x| x % 2 == 1) {
                    continue;
                }
                total12 += 1;
                let mut sum: Zp = (0, 0);
                for n in 0..120 {
                    let mut t: Zp = (1, 0);
                    for c in 0..4 {
                        t = zmul(t, pw[n][c][e[c]]);
                    }
                    sum = zadd(sum, t);
                }
                let kk: usize = e.iter().map(|x| x / 2).sum();
                let mut nm: i128 = 1;
                for x in e {
                    for j in 0..(x / 2) {
                        nm *= (2 * j + 1) as i128;
                    }
                }
                let mut dn: i128 = 1i128 << kk;
                for j in 2..=(kk + 1) {
                    dn *= j as i128;
                }
                if sum.1 != 0 || sum.0 * dn != 120 * (1i128 << 12) * nm {
                    fail12 += 1;
                }
            }
        }
    }
    assert!(fail12 > 0);
    println!("negative control: {} of {} even degree-12 monomials are not integrated exactly", fail12, total12);
    println!(
        "N39c exact check: 120 distinct nodes, doubled norm exactly 4 (norm 1), sign closure, \
         {} monomials of total degree <= 11 all equal their Haar values exactly (max |coef| < 2^{})",
        count, worst_bits
    );
}

// ------------------------------------------------------------ independent nodal re-evaluation (f64)

struct OJob {
    p: usize,
    kappa: [f64; 3],
    vecs: Vec<Vec<f64>>, // six midpoint vectors
}

fn parse_jobs(path: &str) -> ((i128, i128), Vec<OJob>) {
    let text = std::fs::read_to_string(path).unwrap();
    let mut it = text.split_whitespace();
    assert_eq!(it.next(), Some("beta"));
    let bn: i128 = it.next().unwrap().parse().unwrap();
    let bd: i128 = it.next().unwrap().parse().unwrap();
    assert_eq!(it.next(), Some("njobs"));
    let nj: usize = it.next().unwrap().parse().unwrap();
    let mut jobs = vec![];
    for _ in 0..nj {
        assert_eq!(it.next(), Some("job"));
        let _id: usize = it.next().unwrap().parse().unwrap();
        let p: usize = it.next().unwrap().parse().unwrap();
        let _name = it.next().unwrap();
        assert_eq!(it.next(), Some("kappa"));
        let mut kappa = [0.0; 3];
        for k in 0..3 {
            kappa[k] = h2f(it.next().unwrap());
        }
        let mut vecs = vec![];
        for v in 0..6 {
            assert_eq!(it.next(), Some("vec"));
            let vi: usize = it.next().unwrap().parse().unwrap();
            assert_eq!(vi, v);
            let lo: Vec<f64> = (0..NS).map(|_| h2f(it.next().unwrap())).collect();
            let hi: Vec<f64> = (0..NS).map(|_| h2f(it.next().unwrap())).collect();
            vecs.push((0..NS).map(|i| 0.5 * lo[i] + 0.5 * hi[i]).collect());
        }
        jobs.push(OJob { p, kappa, vecs });
    }
    ((bn, bd), jobs)
}

fn nodes_f64() -> Vec<[f64; 4]> {
    let s = 5.0f64.sqrt();
    let phi = 0.5 * (1.0 + s);
    let iphi = phi - 1.0;
    let mut out = vec![];
    for i in 0..4 {
        for sg in [-1.0, 1.0] {
            let mut p = [0.0; 4];
            p[i] = sg;
            out.push(p);
        }
    }
    for m in 0..16 {
        let mut p = [0.0; 4];
        for a in 0..4 {
            p[a] = if (m >> a) & 1 == 1 { -0.5 } else { 0.5 };
        }
        out.push(p);
    }
    let base = [0.0, 0.5, 0.5 * phi, 0.5 * iphi];
    let mut perms = vec![];
    for a in 0..4 {
        for b in 0..4 {
            for c in 0..4 {
                for d in 0..4 {
                    if a != b && a != c && a != d && b != c && b != d && c != d {
                        perms.push([a, b, c, d]);
                    }
                }
            }
        }
    }
    for pm in perms {
        let inv = (0..4).map(|i| ((i + 1)..4).filter(|&j| pm[i] > pm[j]).count()).sum::<usize>();
        if inv % 2 == 1 {
            continue;
        }
        for sg in 0..8 {
            let mut p = [0.0; 4];
            for k in 0..4 {
                let sign = if k >= 1 && (sg >> (k - 1)) & 1 == 1 { -1.0 } else { 1.0 };
                p[pm[k]] = sign * base[k];
            }
            out.push(p);
        }
    }
    assert_eq!(out.len(), 120);
    out
}

fn nodal(args: &[String]) {
    // FEATURES JOBS GPU id id ...
    let text = std::fs::read_to_string(&args[0]).unwrap();
    let mut terms: Vec<(usize, f64, [usize; 12])> = vec![];
    for (k, line) in text.lines().enumerate() {
        if k == 0 {
            continue;
        }
        let f: Vec<&str> = line.split(',').collect();
        let mut e = [0usize; 12];
        for (i, ch) in f[1].bytes().enumerate() {
            e[i] = (ch - b'0') as usize;
        }
        terms.push((f[0].parse().unwrap(), f[2].parse::<f64>().unwrap(), e));
    }
    let ((bn, bd), jobs) = parse_jobs(&args[1]);
    let bhalf = bn as f64 / (2.0 * bd as f64);
    let gtext = std::fs::read_to_string(&args[2]).unwrap();
    let mut gpu: std::collections::HashMap<(usize, usize, usize, usize), (f64, f64)> = std::collections::HashMap::new();
    for line in gtext.lines() {
        let f: Vec<&str> = line.split_whitespace().collect();
        if f.len() == 7 && f[0] == "G" {
            gpu.insert(
                (f[1].parse().unwrap(), f[2].parse().unwrap(), f[3].parse().unwrap(), f[4].parse().unwrap()),
                (h2f(f[5]), h2f(f[6])),
            );
        }
    }
    let ids: Vec<usize> = args[3..].iter().map(|s| s.parse().unwrap()).collect();
    let nodes = nodes_f64();
    // monomial values per node: pw[node][coord][power 0..2]
    let pw: Vec<[[f64; 3]; 4]> = nodes
        .iter()
        .map(|p| {
            let mut t = [[1.0; 3]; 4];
            for c in 0..4 {
                t[c][1] = p[c];
                t[c][2] = p[c] * p[c];
            }
            t
        })
        .collect();
    let mut entries = vec![];
    for i in 0..NS {
        for j in i..NS {
            entries.push((i, j));
        }
    }
    let ne = entries.len();
    let mut all_ok = true;
    for &id in &ids {
        let job = &jobs[id];
        let _ = job.p;
        let mut tot = vec![0.0f64; 4 * ne];
        let mut comp = vec![0.0f64; 4 * ne];
        let mut absum = vec![0.0f64; 4 * ne];
        let mut blk = vec![0.0f64; 4 * ne];
        let mut blkabs = vec![0.0f64; 4 * ne];
        let mut nblk = 0usize;
        let t0 = std::time::Instant::now();
        for a in 0..120 {
            for b in 0..120 {
                for c in 0..120 {
                    let idx = [a, b, c];
                    let mut f = [0.0f64; NS];
                    for (s, coef, e) in &terms {
                        let mut v = *coef;
                        for ch in 0..3 {
                            let n = idx[ch];
                            for k in 0..4 {
                                let ex = e[4 * ch + k];
                                if ex > 0 {
                                    v *= pw[n][k][ex];
                                }
                            }
                        }
                        f[*s] += v;
                    }
                    let mut h = 1.0;
                    for ch in 0..3 {
                        h *= 1.0 + bhalf * (1.0 + nodes[idx[ch]][0]);
                    }
                    let h2 = h * h;
                    let mut wts = [h2, 0.0, 0.0, 0.0];
                    for m in 0..3 {
                        let mut num = 0.0;
                        let mut den = 0.0;
                        for i in 0..NS {
                            num += job.vecs[2 * m][i] * f[i];
                            den += job.vecs[2 * m + 1][i] * f[i];
                        }
                        let k = job.kappa[m];
                        wts[m + 1] = h2 * num * (k * (2.0 - k * den));
                    }
                    for w in 0..4 {
                        let mut u = [0.0f64; NS];
                        for i in 0..NS {
                            u[i] = wts[w] * f[i];
                        }
                        for (e, &(i, j)) in entries.iter().enumerate() {
                            let v = u[i] * f[j];
                            blk[w * ne + e] += v;
                            blkabs[w * ne + e] += v.abs();
                        }
                    }
                    nblk += 1;
                    if nblk == 1200 {
                        for k in 0..4 * ne {
                            // Neumaier fold of the block into the running total
                            let x = blk[k];
                            let t = tot[k] + x;
                            if tot[k].abs() >= x.abs() {
                                comp[k] += (tot[k] - t) + x;
                            } else {
                                comp[k] += (x - t) + tot[k];
                            }
                            tot[k] = t;
                            absum[k] += blkabs[k];
                            blk[k] = 0.0;
                            blkabs[k] = 0.0;
                        }
                        nblk = 0;
                    }
                }
            }
        }
        assert_eq!(nblk, 0, "120^3 is a multiple of the block length");
        let mut inside = 0usize;
        let mut inside_tol = 0usize;
        let mut worst: f64 = 0.0;
        for w in 0..4 {
            for (e, &(i, j)) in entries.iter().enumerate() {
                let k = w * ne + e;
                let v = tot[k] + comp[k];
                let g = gpu[&(id, w, i, j)];
                let tol = 1e-10 * absum[k];
                if g.0 <= v && v <= g.1 {
                    inside += 1;
                }
                if g.0 - tol <= v && v <= g.1 + tol {
                    inside_tol += 1;
                } else {
                    println!("OUTSIDE job {} w {} ({},{}) oracle {:e} gpu [{:e},{:e}] abs {:e}", id, w, i, j, v, g.0, g.1, absum[k]);
                }
                let mid = 0.5 * g.0 + 0.5 * g.1;
                if absum[k] > 0.0 {
                    worst = worst.max((v - mid).abs() / absum[k]);
                }
            }
        }
        let total = 4 * ne;
        println!(
            "oracle job {}: {} of {} entries inside the GPU interval, {} inside widened by 1e-10 x abs sum, worst |oracle-mid|/abs {:.3e} ({:.0} s)",
            id, inside, total, inside_tol, worst, t0.elapsed().as_secs_f64()
        );
        if inside_tol != total {
            all_ok = false;
        }
    }
    println!("{}", if all_ok { "NODAL ORACLE AGREEMENT PASSED" } else { "NODAL ORACLE AGREEMENT FAILED" });
    if !all_ok {
        std::process::exit(1);
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    match args.get(1).map(|s| s.as_str()) {
        Some("nodal") => nodal(&args[2..]),
        Some("selftest") => {
            big_selftest();
            println!("big integer selftest passed");
        }
        Some("exact") => exact(),
        _ => {
            eprintln!("usage: ym_n39c_oracle selftest | exact | nodal FEATURES STATES GRAM JOBS GPU");
            std::process::exit(2);
        }
    }
}
