// volume_compare_z2.rs — exact test of the volume comparison (Lemma 1 of YM-R119) on the
// three-dimensional Z2 lattice gauge theory.
//
// Build and run:  rustc -O volume_compare_z2.rs -o volume_compare_z2 && ./volume_compare_z2
//
// Model and transfer matrix as in ledger/evidence/YM-R118/transverse_z2.rs (no vortex here):
// on the slice L1 x L2, with t = tanh(beta), the matrix
//     T[S,S'] = t^((|S|+|S'|)/2) * mhat(S xor S')
// on the cycles S has eigenvalues mu_a with Z(l) = c^l sum_a mu_a^l.
//
// Observables, all of sup norm one:
//   P   the product of the spins around one plaquette of a slice (thickness s = 0 in direction 3):
//         Z <P> = c^l Tr(T^(l-1) F),  F[S,S'] = t^((|S|+|S'|)/2) mhat(S xor S' xor bd(p));
//   PP  the product of two plaquettes of a slice that share a link (s = 0), the same with the
//         boundary of the pair;
//   Q   the plaquette spanned by one link of a slice and the direction 3 (s = 1):
//         Z <Q> = c^l Tr(T^l D),  D diagonal on cycles, D[S] = 1/t if the link is in S, t if not.
//
// Statement tested. Let l be even, h = l/2, p = 2 log Z(h) - log Z(l) the cost of doubling the
// third side at h, and fbar the expectation in the eigenvector of the largest eigenvalue. If
// p <= 1/4 and s <= h, then
//     |<f>_l - fbar| <= 2 p/(1-p),   |<f>_{2l} - fbar| <= 2 p/(1-p),   |<f>_{2l} - <f>_l| <= 4 p/(1-p).

fn link_h(i: usize, j: usize, l1: usize) -> usize {
    2 * (i + l1 * j)
}
fn link_v(i: usize, j: usize, l1: usize) -> usize {
    2 * (i + l1 * j) + 1
}

/// Cyclic Jacobi with accumulation: returns (eigenvalues, eigenvectors as columns of v), sorted
/// by decreasing eigenvalue.
fn jacobi(a: &mut [f64], n: usize) -> (Vec<f64>, Vec<f64>) {
    let mut v = vec![0.0f64; n * n];
    for p in 0..n {
        v[p * n + p] = 1.0;
    }
    for _sweep in 0..200 {
        let mut off = 0.0f64;
        let mut diag = 0.0f64;
        for p in 0..n {
            diag += a[p * n + p] * a[p * n + p];
            for q in (p + 1)..n {
                off += a[p * n + q] * a[p * n + q];
            }
        }
        if off <= 1e-30 * diag {
            break;
        }
        for p in 0..n {
            for q in (p + 1)..n {
                let apq = a[p * n + q];
                if apq == 0.0 {
                    continue;
                }
                let theta = (a[q * n + q] - a[p * n + p]) / (2.0 * apq);
                let t = if theta >= 0.0 {
                    1.0 / (theta + (theta * theta + 1.0).sqrt())
                } else {
                    -1.0 / (-theta + (theta * theta + 1.0).sqrt())
                };
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for k in 0..n {
                    let akp = a[k * n + p];
                    let akq = a[k * n + q];
                    a[k * n + p] = c * akp - s * akq;
                    a[k * n + q] = s * akp + c * akq;
                }
                for k in 0..n {
                    let apk = a[p * n + k];
                    let aqk = a[q * n + k];
                    a[p * n + k] = c * apk - s * aqk;
                    a[q * n + k] = s * apk + c * aqk;
                }
                for k in 0..n {
                    let vkp = v[k * n + p];
                    let vkq = v[k * n + q];
                    v[k * n + p] = c * vkp - s * vkq;
                    v[k * n + q] = s * vkp + c * vkq;
                }
            }
        }
    }
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&x, &y| a[y * n + y].partial_cmp(&a[x * n + x]).unwrap());
    let ev: Vec<f64> = order.iter().map(|&p| a[p * n + p].max(0.0)).collect();
    let mut vs = vec![0.0f64; n * n];
    for (newcol, &p) in order.iter().enumerate() {
        for k in 0..n {
            vs[k * n + newcol] = v[k * n + p];
        }
    }
    (ev, vs)
}

struct Slice {
    n: usize,
    ev: Vec<f64>,
    /// diagonal elements, in the eigenbasis, of the three insertions (see the header)
    g_p: Vec<f64>,
    g_pp: Vec<f64>,
    d_q: Vec<f64>,
}

fn build(l1: usize, l2: usize, beta: f64) -> Slice {
    let nl = 2 * l1 * l2;
    let np = l1 * l2;
    let t = beta.tanh();
    let mut link_boundary = vec![0u32; nl];
    for j in 0..l2 {
        for i in 0..l1 {
            let s0 = (i + l1 * j) as u32;
            let s1 = (((i + 1) % l1) + l1 * j) as u32;
            let s2 = (i + l1 * ((j + 1) % l2)) as u32;
            link_boundary[link_h(i, j, l1)] = (1u32 << s0) ^ (1u32 << s1);
            link_boundary[link_v(i, j, l1)] = (1u32 << s0) ^ (1u32 << s2);
        }
    }
    let mut plaq_boundary = vec![0u32; np];
    for j in 0..l2 {
        for i in 0..l1 {
            let mut m = 0u32;
            m ^= 1u32 << link_h(i, j, l1);
            m ^= 1u32 << link_v((i + 1) % l1, j, l1);
            m ^= 1u32 << link_h(i, (j + 1) % l2, l1);
            m ^= 1u32 << link_v(i, j, l1);
            plaq_boundary[i + l1 * j] = m;
        }
    }
    let mut mhat = vec![0.0f64; 1usize << nl];
    for a in 0..(1usize << np) {
        let mut u = 0u32;
        let mut w = 1.0f64;
        for p in 0..np {
            if (a >> p) & 1 == 1 {
                u ^= plaq_boundary[p];
                w *= t;
            }
        }
        mhat[u as usize] += w;
    }
    let mut cycles: Vec<u32> = Vec::new();
    for s in 0..(1u32 << nl) {
        let mut b = 0u32;
        for l in 0..nl {
            if (s >> l) & 1 == 1 {
                b ^= link_boundary[l];
            }
        }
        if b == 0 {
            cycles.push(s);
        }
    }
    let n = cycles.len();
    let half: Vec<f64> = cycles.iter().map(|s| t.powf(0.5 * s.count_ones() as f64)).collect();
    let mut a = vec![0.0f64; n * n];
    for p in 0..n {
        for q in 0..n {
            a[p * n + q] = half[p] * half[q] * mhat[(cycles[p] ^ cycles[q]) as usize];
        }
    }
    let (ev, v) = jacobi(&mut a, n);
    // insertions: one plaquette (the one at the origin), and the pair with its right neighbor
    let b1 = plaq_boundary[0];
    let b2 = plaq_boundary[0] ^ plaq_boundary[1 % np];
    let link0 = link_h(0, 0, l1);
    let mut g_p = vec![0.0f64; n];
    let mut g_pp = vec![0.0f64; n];
    let mut d_q = vec![0.0f64; n];
    // w1 = F1 v, w2 = F2 v, column by column
    for col in 0..n {
        let mut s1 = 0.0f64;
        let mut s2 = 0.0f64;
        let mut s3 = 0.0f64;
        for p in 0..n {
            let vp = v[p * n + col];
            if vp == 0.0 {
                continue;
            }
            let mut r1 = 0.0f64;
            let mut r2 = 0.0f64;
            for q in 0..n {
                let vq = v[q * n + col];
                if vq == 0.0 {
                    continue;
                }
                let x = cycles[p] ^ cycles[q];
                r1 += half[q] * mhat[(x ^ b1) as usize] * vq;
                r2 += half[q] * mhat[(x ^ b2) as usize] * vq;
            }
            s1 += vp * half[p] * r1;
            s2 += vp * half[p] * r2;
            let d = if (cycles[p] >> link0) & 1 == 1 { 1.0 / t } else { t };
            s3 += vp * vp * d;
        }
        g_p[col] = s1;
        g_pp[col] = s2;
        d_q[col] = s3;
    }
    Slice { n, ev, g_p, g_pp, d_q }
}

fn logz(ev: &[f64], l: f64) -> f64 {
    let m = ev[0];
    let s: f64 = ev.iter().map(|x| (x / m).powf(l)).sum();
    l * m.ln() + s.ln()
}

/// <f>_l for an insertion with diagonal elements g (thickness 0: weights mu^(l-1) g;
/// thickness 1: weights mu^l d).
fn expect(sl: &Slice, g: &[f64], l: f64, thick: bool) -> f64 {
    let m = sl.ev[0];
    let mut num = 0.0f64;
    let mut den = 0.0f64;
    for a in 0..sl.n {
        let r = sl.ev[a] / m;
        if r <= 0.0 {
            continue;
        }
        den += r.powf(l);
        if thick {
            num += r.powf(l) * g[a];
        } else {
            num += r.powf(l - 1.0) * g[a] / m;
        }
    }
    num / den
}

fn main() {
    let mut checks = 0usize;
    let mut failures = 0usize;
    println!("# volume comparison on L1 x L2 x l, three-dimensional Z2 gauge theory");
    println!("# columns: slice beta h  p(h)  2p/(1-p)   then for each observable P, PP, Q: |<f>_l - fbar|, |<f>_2l - <f>_l|   (l = 2h)");
    let slices: [(usize, usize); 3] = [(2, 2), (2, 3), (2, 4)];
    let betas = [0.20f64, 0.35, 0.50, 0.65, 0.80];
    for &(l1, l2) in slices.iter() {
        for &beta in betas.iter() {
            let sl = build(l1, l2, beta);
            for &h in [1.0f64, 2.0, 4.0, 8.0, 16.0, 32.0].iter() {
                let l = 2.0 * h;
                let p = 2.0 * logz(&sl.ev, h) - logz(&sl.ev, l);
                if p > 0.25 {
                    continue;
                }
                let bound = 2.0 * p / (1.0 - p);
                let mut line = format!("{}x{} {:.2} {:>2}  {:.6e}  {:.6e} ", l1, l2, beta, h as u32, p, bound);
                let obs: [(&[f64], bool, &str); 3] = [(&sl.g_p, false, "P"), (&sl.g_pp, false, "PP"), (&sl.d_q, true, "Q")];
                for &(g, thick, name) in obs.iter() {
                    let fbar = if thick { g[0] } else { g[0] / sl.ev[0] };
                    let e1 = expect(&sl, g, l, thick);
                    let e2 = expect(&sl, g, 2.0 * l, thick);
                    let d1 = (e1 - fbar).abs();
                    let d2 = (e2 - fbar).abs();
                    let d12 = (e2 - e1).abs();
                    checks += 4;
                    if fbar.abs() > 1.0 + 1e-9 {
                        failures += 1;
                        println!("FAIL norm {}: {}x{} beta {} : fbar {}", name, l1, l2, beta, fbar);
                    }
                    if d1 > bound * (1.0 + 1e-9) + 1e-12 {
                        failures += 1;
                        println!("FAIL first {}: {}x{} beta {} h {}: {:e} > {:e}", name, l1, l2, beta, h, d1, bound);
                    }
                    if d2 > bound * (1.0 + 1e-9) + 1e-12 {
                        failures += 1;
                        println!("FAIL second {}: {}x{} beta {} h {}: {:e} > {:e}", name, l1, l2, beta, h, d2, bound);
                    }
                    if d12 > 2.0 * bound * (1.0 + 1e-9) + 1e-12 {
                        failures += 1;
                        println!("FAIL doubling {}: {}x{} beta {} h {}: {:e} > {:e}", name, l1, l2, beta, h, d12, 2.0 * bound);
                    }
                    line.push_str(&format!("  {} {:.3e} {:.3e}", name, d1, d12));
                }
                println!("{}", line);
            }
        }
    }
    println!();
    println!("checks: {}   failures: {}", checks, failures);
    if failures == 0 {
        println!("ALL CHECKS PASSED");
    }
}
