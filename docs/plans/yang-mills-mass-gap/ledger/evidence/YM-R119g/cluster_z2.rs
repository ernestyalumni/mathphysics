// cluster_z2.rs — exact test of Lemma 1 and of the clustering bound on the
// three-dimensional Z2 gauge theory, built from the plaquette weights.
//
// Build and run:
//   rustc -O ledger/evidence/YM-R119g/cluster_z2.rs -o build/cluster_z2
//   nice -n 19 build/cluster_z2
// Binaries are built in a scratch folder outside the repository.
//
// The lattice is the periodic torus 2x2xl. A configuration of one spatial
// slice is an assignment of Z2 values to its eight links. The transfer matrix
// of the third direction sums the four time-link values between two slices.
// Each plaquette contributes the factor (1 + t * sigma), t = tanh(beta) in
// [0, 1). This is the Wilson weight up to the constant cosh(beta) per
// plaquette, which cancels in every ratio tested here.
//
// The run is not the cycle-basis diagonalization of volume_compare_z2.rs.
// Observables, each of sup norm one:
//   P0, P1   two adjacent spatial plaquettes (thickness 0);
//   Q        the temporal plaquette on one spatial link (thickness 1).
//            Q depends on the links of the transfer direction.
//
// Checks, in order:
//   the matrix traces and the expectations of P0, Q, and P0(slice 0)*P0(slice 1)
//   against a direct sum over links, at time extents 1 and 2;
//   Lemma 1 at even periods, when the doubling cost is at most 1/5;
//   the vacuum bound |fg_bar - f_bar g_bar| <= (lambda_1/lambda_0)^d;
//   the finite-volume bound |<fg> - <f><g>| <= (lambda_1/lambda_0)^d + 3 eta
//   on a long torus, with eta = 2p/(1-p), when the support fits in half the period.

const N: usize = 256;
const SWEEPS: usize = 80;

// Corners (0,0), (1,0), (0,1), (1,1). Each entry is the four links of that face.
const PLAQ: [[usize; 4]; 4] = [
    [0, 5, 2, 4],
    [1, 4, 3, 5],
    [2, 7, 0, 6],
    [3, 6, 1, 7],
];

// Tail and head of each spatial link.
const ENDS: [[usize; 2]; 8] = [
    [0, 1],
    [1, 0],
    [2, 3],
    [3, 2],
    [0, 2],
    [1, 3],
    [2, 0],
    [3, 1],
];

struct Report {
    checks: u64,
    failures: u64,
    max_lemma_ratio: f64,
    max_vac_ratio: f64,
    max_fin_ratio: f64,
    max_p_clear: f64,
    strict_fin_pass: u64,
    strict_fin_over: u64,
}

fn spin(config: usize, bit: usize) -> f64 {
    if (config >> bit) & 1 == 0 { 1.0 } else { -1.0 }
}

fn tau_spin(tau: usize, site: usize) -> f64 {
    if (tau >> site) & 1 == 0 { 1.0 } else { -1.0 }
}

fn plaq_sign(config: usize, face: usize) -> f64 {
    let mut s = 1.0;
    for &bit in &PLAQ[face] {
        s *= spin(config, bit);
    }
    s
}

fn spatial_weight(config: usize, t: f64) -> f64 {
    let mut w = 1.0;
    for face in 0..4 {
        w *= 1.0 + t * plaq_sign(config, face);
    }
    w
}

fn step_factors(s: usize, sp: usize, tau: usize, t: f64) -> (f64, f64) {
    let mut w = 1.0;
    let mut q = 1.0;
    for link in 0..8 {
        let pl = tau_spin(tau, ENDS[link][0])
            * spin(s, link)
            * tau_spin(tau, ENDS[link][1])
            * spin(sp, link);
        w *= 1.0 + t * pl;
        if link == 0 {
            q = pl;
        }
    }
    (w, q)
}

fn time_sum(s: usize, sp: usize, t: f64, with_q: bool) -> f64 {
    let mut sum = 0.0;
    for tau in 0..16 {
        let (w, q) = step_factors(s, sp, tau, t);
        sum += if with_q { w * q } else { w };
    }
    sum
}

fn build(t: f64) -> (Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>) {
    let mut root = vec![0.0; N];
    let mut p0 = vec![0.0; N];
    let mut p1 = vec![0.0; N];
    for s in 0..N {
        root[s] = spatial_weight(s, t).sqrt();
        p0[s] = plaq_sign(s, 0);
        p1[s] = plaq_sign(s, 1);
    }
    let mut trans = vec![0.0; N * N];
    let mut kq = vec![0.0; N * N];
    for s in 0..N {
        for sp in 0..N {
            let scale = root[s] * root[sp];
            trans[s * N + sp] = scale * time_sum(s, sp, t, false);
            kq[s * N + sp] = scale * time_sum(s, sp, t, true);
        }
    }
    (trans, kq, p0, p1)
}

fn geometry(rep: &mut Report) {
    let mut bad = 0u32;
    for s in 0..N {
        let mut prod = 1.0;
        for face in 0..4 {
            prod *= plaq_sign(s, face);
        }
        if prod != 1.0 {
            bad += 1;
        }
    }
    rep.checks += 1;
    if bad != 0 {
        rep.failures += 1;
        println!("GEOMETRY product_of_faces failures={bad}");
    } else {
        println!("GEOMETRY product_of_four_faces=1 on all 256 slices");
    }
}

fn rel_eq(a: f64, b: f64, tol: f64) -> bool {
    let scale = a.abs().max(b.abs()).max(1.0);
    (a - b).abs() <= tol * scale
}

fn check_rel(rep: &mut Report, name: &str, a: f64, b: f64) {
    rep.checks += 1;
    if !rel_eq(a, b, 1e-8) {
        rep.failures += 1;
        println!("FAIL {name} left={a:.16e} right={b:.16e}");
    }
}

fn frobenius(a: &[f64]) -> f64 {
    a.iter().map(|x| x * x).sum::<f64>().sqrt()
}

fn mat_vec(a: &[f64], v: &[f64], out: &mut [f64]) {
    for i in 0..N {
        let mut s = 0.0;
        let row = i * N;
        for j in 0..N {
            s += a[row + j] * v[j];
        }
        out[i] = s;
    }
}

/// Cyclic Jacobi. Eigenvalues are returned in decreasing order, and column p of
/// `vectors` (layout vectors[row + column * N]) is the corresponding vector.
fn jacobi(mut a: Vec<f64>) -> (Vec<f64>, Vec<f64>, f64) {
    let mut v = vec![0.0; N * N];
    for i in 0..N {
        v[i + i * N] = 1.0;
    }
    let mut final_off = 0.0;
    for _ in 0..SWEEPS {
        let mut off = 0.0;
        for p in 0..N {
            for q in (p + 1)..N {
                let apq = a[p * N + q];
                off += apq * apq;
            }
        }
        final_off = off;
        if off <= 1e-28 {
            break;
        }
        for p in 0..N {
            for q in (p + 1)..N {
                let apq = a[p * N + q];
                if apq.abs() <= 1e-18 {
                    continue;
                }
                let app = a[p * N + p];
                let aqq = a[q * N + q];
                let tau = (aqq - app) / (2.0 * apq);
                let t = if tau >= 0.0 {
                    1.0 / (tau + (1.0 + tau * tau).sqrt())
                } else {
                    -1.0 / (-tau + (1.0 + tau * tau).sqrt())
                };
                let c = 1.0 / (1.0 + t * t).sqrt();
                let s = t * c;
                a[p * N + p] = app - t * apq;
                a[q * N + q] = aqq + t * apq;
                a[p * N + q] = 0.0;
                a[q * N + p] = 0.0;
                for k in 0..N {
                    if k == p || k == q {
                        continue;
                    }
                    let aik = a[p * N + k];
                    let aqk = a[q * N + k];
                    let np = c * aik - s * aqk;
                    let nq = s * aik + c * aqk;
                    a[p * N + k] = np;
                    a[k * N + p] = np;
                    a[q * N + k] = nq;
                    a[k * N + q] = nq;
                }
                for k in 0..N {
                    let vip = v[k + p * N];
                    let viq = v[k + q * N];
                    v[k + p * N] = c * vip - s * viq;
                    v[k + q * N] = s * vip + c * viq;
                }
            }
        }
    }
    let mut order: Vec<usize> = (0..N).collect();
    order.sort_by(|&i, &j| a[j * N + j].partial_cmp(&a[i * N + i]).unwrap());
    let evals: Vec<f64> = order.iter().map(|&i| a[i * N + i]).collect();
    let mut sorted = vec![0.0; N * N];
    for (new_col, &old_col) in order.iter().enumerate() {
        for row in 0..N {
            sorted[row + new_col * N] = v[row + old_col * N];
        }
    }
    (evals, sorted, final_off)
}

fn column_dot(v: &[f64], p: usize, q: usize) -> f64 {
    let mut s = 0.0;
    for row in 0..N {
        s += v[row + p * N] * v[row + q * N];
    }
    s
}

fn quad_diag(v: &[f64], values: &[f64], col: usize) -> f64 {
    let mut s = 0.0;
    for row in 0..N {
        let c = v[row + col * N];
        s += c * c * values[row];
    }
    s
}

fn quad_form(op: &[f64], v: &[f64], col: usize) -> f64 {
    let mut image = vec![0.0; N];
    let mut colv = vec![0.0; N];
    for row in 0..N {
        colv[row] = v[row + col * N];
    }
    mat_vec(op, &colv, &mut image);
    let mut s = 0.0;
    for row in 0..N {
        s += colv[row] * image[row];
    }
    s
}

fn overlaps_diag(v: &[f64], values: &[f64]) -> Vec<f64> {
    let mut out = vec![0.0; N];
    let mut weighted = vec![0.0; N];
    for row in 0..N {
        weighted[row] = v[row] * values[row];
    }
    for col in 0..N {
        let mut s = 0.0;
        for row in 0..N {
            s += weighted[row] * v[row + col * N];
        }
        out[col] = s;
    }
    out
}

fn overlaps_op(op: &[f64], v: &[f64], scale: f64) -> Vec<f64> {
    let mut psi0 = vec![0.0; N];
    for row in 0..N {
        psi0[row] = v[row];
    }
    let mut image = vec![0.0; N];
    mat_vec(op, &psi0, &mut image);
    let mut out = vec![0.0; N];
    for col in 0..N {
        let mut s = 0.0;
        for row in 0..N {
            s += image[row] * v[row + col * N];
        }
        out[col] = s / scale;
    }
    out
}

fn pow_sum(mu: &[f64], k: i32) -> f64 {
    let mut s = 0.0;
    for &m in mu {
        s += m.powi(k);
    }
    s
}

fn expect_diag(mu: &[f64], diag: &[f64], k: i32) -> f64 {
    let mut num = 0.0;
    let mut den = 0.0;
    for a in 0..N {
        let w = mu[a].powi(k);
        den += w;
        num += w * diag[a];
    }
    num / den
}

fn expect_thick(mu: &[f64], q: &[f64], k: i32) -> f64 {
    // q[a] = <a|K_Q|a> / lambda_0, thickness 1.
    let mut num = 0.0;
    let mut den = 0.0;
    for a in 0..N {
        den += mu[a].powi(k);
        num += mu[a].powi(k - 1) * q[a];
    }
    num / den
}

fn within(got: f64, bound: f64) -> bool {
    got <= bound + 1e-8 * (1.0 + bound.abs())
}

fn record_ratio(slot: &mut f64, num: f64, den: f64) {
    if den > 1e-15 {
        let r = num / den;
        if r > *slot {
            *slot = r;
        }
    } else if num > 1e-8 {
        *slot = f64::MAX;
    }
}

fn brute_extent(t: f64, extent: u32) -> (f64, f64, f64, f64) {
    if extent == 1 {
        let mut z = 0.0;
        let mut zp = 0.0;
        let mut zq = 0.0;
        for c in 0..(1u32 << 12) {
            let s = (c & 255) as usize;
            let tau = ((c >> 8) & 15) as usize;
            let (step, q) = step_factors(s, s, tau, t);
            let w = spatial_weight(s, t) * step;
            z += w;
            zp += w * plaq_sign(s, 0);
            zq += w * q;
        }
        return (z, zp / z, zq / z, 0.0);
    }
    let mut z = 0.0;
    let mut zp = 0.0;
    let mut zq = 0.0;
    let mut zpp = 0.0;
    for c in 0..(1u32 << 24) {
        let s0 = (c & 255) as usize;
        let s1 = ((c >> 8) & 255) as usize;
        let tau0 = ((c >> 16) & 15) as usize;
        let tau1 = ((c >> 20) & 15) as usize;
        let (w0, q0) = step_factors(s0, s1, tau0, t);
        let (w1, _) = step_factors(s1, s0, tau1, t);
        let w = spatial_weight(s0, t) * spatial_weight(s1, t) * w0 * w1;
        let p_s0 = plaq_sign(s0, 0);
        z += w;
        zp += w * p_s0;
        zq += w * q0;
        zpp += w * p_s0 * plaq_sign(s1, 0);
    }
    (z, zp / z, zq / z, zpp / z)
}

fn matrix_extent2(trans: &[f64], kq: &[f64], p0: &[f64]) -> (f64, f64, f64, f64) {
    let mut z = 0.0;
    let mut zp = 0.0;
    let mut zq = 0.0;
    let mut zpp = 0.0;
    for i in 0..N {
        for j in 0..N {
            let tij = trans[i * N + j];
            let tij2 = tij * tij;
            z += tij2;
            zp += tij2 * p0[i];
            zq += tij * kq[i * N + j];
            zpp += tij2 * p0[i] * p0[j];
        }
    }
    (z, zp / z, zq / z, zpp / z)
}

fn anchor(rep: &mut Report, t: f64, trans: &[f64], kq: &[f64], p0: &[f64]) -> bool {
    let mut sym: f64 = 0.0;
    for i in 0..N {
        for j in (i + 1)..N {
            sym = sym.max((trans[i * N + j] - trans[j * N + i]).abs());
            sym = sym.max((kq[i * N + j] - kq[j * N + i]).abs());
        }
    }
    rep.checks += 1;
    if sym > 1e-9 {
        rep.failures += 1;
        println!("FAIL symmetry t={t} max={sym:.3e}");
    }

    let (bz1, bp1, bq1, _) = brute_extent(t, 1);
    let mut mz1 = 0.0;
    let mut mp1 = 0.0;
    let mut mq1 = 0.0;
    for s in 0..N {
        mz1 += trans[s * N + s];
        mp1 += trans[s * N + s] * p0[s];
        mq1 += kq[s * N + s];
    }
    check_rel(rep, &format!("Z1 t={t}"), mz1, bz1);
    check_rel(rep, &format!("P1 t={t}"), mp1 / mz1, bp1);
    check_rel(rep, &format!("Q1 t={t}"), mq1 / mz1, bq1);

    let (bz2, bp2, bq2, bpp) = brute_extent(t, 2);
    let (mz2, mp2, mq2, mpp) = matrix_extent2(trans, kq, p0);
    check_rel(rep, &format!("Z2 t={t}"), mz2, bz2);
    check_rel(rep, &format!("P2 t={t}"), mp2, bp2);
    check_rel(rep, &format!("Q2 t={t}"), mq2, bq2);
    check_rel(rep, &format!("PP2 t={t}"), mpp, bpp);
    println!(
        "ANCHOR t={t} Z1={bz1:.12e} P1={bp1:.12e} Q1={bq1:.12e} Z2={bz2:.12e} P2={bp2:.12e} Q2={bq2:.12e} PP2={bpp:.12e}"
    );
    true
}

fn spectral_gate(
    rep: &mut Report,
    t: f64,
    trans: &[f64],
    evals: &[f64],
    vecs: &[f64],
    off: f64,
    kq: &[f64],
    p0: &[f64],
) -> bool {
    let lam0 = evals[0];
    let mut min_eig = evals[0];
    let mut sum_sq = 0.0;
    for &lam in evals {
        min_eig = min_eig.min(lam);
        sum_sq += lam * lam;
    }
    let frob = frobenius(trans);
    check_rel(rep, &format!("frobenius t={t}"), sum_sq.sqrt(), frob);

    let mut psi = vec![0.0; N];
    let mut image = vec![0.0; N];
    for col in 0..4 {
        for row in 0..N {
            psi[row] = vecs[row + col * N];
        }
        mat_vec(trans, &psi, &mut image);
        let mut res = 0.0;
        let mut norm = 0.0;
        for row in 0..N {
            let d = image[row] - evals[col] * psi[row];
            res += d * d;
            norm += psi[row] * psi[row];
        }
        let scale = evals[col].abs().max(1.0);
        rep.checks += 1;
        if (res.sqrt() / scale) > 1e-8 || (norm - 1.0).abs() > 1e-8 {
            rep.failures += 1;
            println!(
                "FAIL residual t={t} col={col} res={:.3e} norm={norm:.16}",
                res.sqrt()
            );
        }
    }
    let orth = column_dot(vecs, 0, 1).abs();
    rep.checks += 1;
    if orth > 1e-8 {
        rep.failures += 1;
        println!("FAIL orth t={t} dot={orth:.3e}");
    }
    rep.checks += 1;
    if min_eig < -1e-8 * lam0.abs().max(1.0) {
        rep.failures += 1;
        println!("FAIL psd t={t} min_eig={min_eig:.6e} lam0={lam0:.6e}");
    }
    // Eigenvalue formula against the anchored extent-2 expectations.
    let mut z = 0.0;
    let mut zp = 0.0;
    let mut zq = 0.0;
    for a in 0..N {
        let w = evals[a] * evals[a];
        z += w;
        zp += w * quad_diag(vecs, p0, a);
        zq += evals[a] * quad_form(kq, vecs, a);
    }
    let (mz2, mp2, mq2, _) = matrix_extent2(trans, kq, p0);
    check_rel(rep, &format!("specZ2 t={t}"), z, mz2);
    check_rel(rep, &format!("specP2 t={t}"), zp / z, mp2);
    check_rel(rep, &format!("specQ2 t={t}"), zq / z, mq2);
    println!(
        "SPECTRUM t={t} lam0={lam0:.12e} lam1={:.12e} rho={:.12e} min={min_eig:.3e} off={off:.3e}",
        evals[1],
        evals[1] / lam0
    );
    lam0 > 0.0 && rep.failures == 0 || lam0 > 0.0
}

fn lemma_one(
    rep: &mut Report,
    t: f64,
    mu: &[f64],
    name: &str,
    expect_at: &dyn Fn(i32) -> f64,
    fbar: f64,
    s: i32,
    heights: &[i32],
) {
    rep.checks += 1;
    if fbar.abs() > 1.0 + 1e-8 {
        rep.failures += 1;
        println!("FAIL norm t={t} obs={name} fbar={fbar:.12e}");
    }
    for &h in heights {
        let ell = 2 * h;
        let s1 = pow_sum(mu, h);
        let s2 = pow_sum(mu, ell);
        let e_minus = s2 / (s1 * s1);
        let p = -e_minus.ln();
        if !(p <= 0.2 + 1e-12) || s > h {
            println!("LEMMA_SKIP t={t} h={h} p={p:.12e} obs={name}");
            continue;
        }
        let e_l = expect_at(ell);
        let e_2 = expect_at(2 * ell);
        let d_l = (e_l - fbar).abs();
        let d_2 = (e_2 - fbar).abs();
        let d_d = (e_2 - e_l).abs();
        let one = 2.0 * p / (1.0 - p);
        let five = 5.0 * p;
        let eps = |k: i32| {
            let mut sum = 0.0;
            for a in 1..N {
                sum += mu[a].powi(k);
            }
            sum
        };
        let mid = |k: i32| (eps(k - s) + eps(k)) / (1.0 + eps(k));
        let mut ok = true;
        for (label, got, bound) in [
            ("to_bar_l", d_l, one),
            ("to_bar_2l", d_2, one),
            ("doubling", d_d, five),
            ("mid_l", d_l, mid(ell)),
            ("mid_2l", d_2, mid(2 * ell)),
        ] {
            rep.checks += 1;
            if !within(got, bound) {
                rep.failures += 1;
                ok = false;
                println!("FAIL lemma t={t} h={h} obs={name} {label} got={got:.6e} bound={bound:.6e}");
            }
        }
        record_ratio(&mut rep.max_lemma_ratio, d_d, five);
        if ok && p > rep.max_p_clear {
            rep.max_p_clear = p;
        }
        println!(
            "LEMMA t={t} h={h} p={p:.12e} obs={name} d_l={d_l:.6e} one={one:.6e} d_diff={d_d:.6e} five={five:.6e}"
        );
    }
}

fn main() {
    let mut rep = Report {
        checks: 0,
        failures: 0,
        max_lemma_ratio: 0.0,
        max_vac_ratio: 0.0,
        max_fin_ratio: 0.0,
        max_p_clear: 0.0,
        strict_fin_pass: 0,
        strict_fin_over: 0,
    };
    geometry(&mut rep);

    // t = 0 is the uniform measure: Z(1) = 2^12 and Z(2) = 2^24.
    {
        let (trans, kq, p0, _) = build(0.0);
        let (bz1, _, _, _) = brute_extent(0.0, 1);
        let (bz2, _, _, _) = brute_extent(0.0, 2);
        check_rel(&mut rep, "Z1 t=0", bz1, 4096.0);
        check_rel(&mut rep, "Z2 t=0", bz2, 16777216.0);
        let mut tr = 0.0;
        for i in 0..N {
            tr += trans[i * N + i];
        }
        check_rel(&mut rep, "Tr t=0", tr, 4096.0);
        let _ = (kq, p0);
        println!("UNIFORM Z1=4096 Z2=16777216");
    }

    let couplings = [0.25, 0.50, 0.75, 0.90];
    let heights = [1, 2, 3, 4, 6, 8];
    let lengths = [8, 12, 16];
    let gaps = [1, 2, 3, 4];

    for &t in &couplings {
        eprintln!("build t={t}");
        let (trans, kq, p0, p1) = build(t);
        anchor(&mut rep, t, &trans, &kq, &p0);
        eprintln!("jacobi t={t}");
        let t_copy = trans.clone();
        let (evals, vecs, off) = jacobi(trans);
        if !spectral_gate(&mut rep, t, &t_copy, &evals, &vecs, off, &kq, &p0) {
            println!("SKIP spectral consequences t={t}");
            continue;
        }
        let lam0 = evals[0];
        let mu: Vec<f64> = evals.iter().map(|lam| lam / lam0).collect();
        let diag0: Vec<f64> = (0..N).map(|a| quad_diag(&vecs, &p0, a)).collect();
        let diag1: Vec<f64> = (0..N).map(|a| quad_diag(&vecs, &p1, a)).collect();
        let qdiag: Vec<f64> = (0..N).map(|a| quad_form(&kq, &vecs, a) / lam0).collect();
        let over0 = overlaps_diag(&vecs, &p0);
        let over1 = overlaps_diag(&vecs, &p1);
        let overq = overlaps_op(&kq, &vecs, lam0);

        check_rel(&mut rep, &format!("overlapP t={t}"), over0[0], diag0[0]);
        check_rel(&mut rep, &format!("overlapQ t={t}"), overq[0], qdiag[0]);

        let exp0 = |k: i32| expect_diag(&mu, &diag0, k);
        let exp1 = |k: i32| expect_diag(&mu, &diag1, k);
        let expq = |k: i32| expect_thick(&mu, &qdiag, k);
        lemma_one(&mut rep, t, &mu, "P0", &exp0, diag0[0], 0, &heights);
        lemma_one(&mut rep, t, &mu, "P1", &exp1, diag1[0], 0, &heights);
        lemma_one(&mut rep, t, &mu, "Q", &expq, qdiag[0], 1, &heights);

        // Finite-volume expectations need the matrices of elements. Build them
        // after the vacuum overlaps, which the clustering routine also uses.
        let elements_p0 = operator_elements_diag(&vecs, &p0);
        let elements_p1 = operator_elements_diag(&vecs, &p1);
        let elements_q = operator_elements_op(&kq, &vecs, lam0);
        cluster_full(
            &mut rep,
            t,
            &mu,
            "P0P1",
            &elements_p0,
            &elements_p1,
            &diag0,
            &diag1,
            0,
            &lengths,
            &gaps,
        );
        cluster_full(
            &mut rep,
            t,
            &mu,
            "QP0",
            &elements_q,
            &elements_p0,
            &qdiag,
            &diag0,
            1,
            &lengths,
            &gaps,
        );
        let _ = (over0, over1);
    }

    println!(
        "SUMMARY checks={} failures={} max_lemma_ratio={:.6e} max_vac_ratio={:.6e} max_fin_ratio={:.6e} max_p_clear={:.6e} strict_fin_pass={} strict_fin_over={}",
        rep.checks,
        rep.failures,
        rep.max_lemma_ratio,
        rep.max_vac_ratio,
        rep.max_fin_ratio,
        rep.max_p_clear,
        rep.strict_fin_pass,
        rep.strict_fin_over
    );
    if rep.failures == 0 {
        println!("ALL CHECKS PASSED");
    } else {
        println!("A CHECK FAILED");
    }
}

fn operator_elements_diag(v: &[f64], values: &[f64]) -> Vec<f64> {
    // M_ab = sum_i psi_a(i) values(i) psi_b(i).
    let mut weighted = vec![0.0; N * N];
    for col in 0..N {
        for row in 0..N {
            weighted[row + col * N] = v[row + col * N] * values[row];
        }
    }
    let mut out = vec![0.0; N * N];
    for a in 0..N {
        for b in 0..N {
            let mut s = 0.0;
            for row in 0..N {
                s += v[row + a * N] * weighted[row + b * N];
            }
            out[a * N + b] = s;
        }
    }
    out
}

fn operator_elements_op(op: &[f64], v: &[f64], scale: f64) -> Vec<f64> {
    // Columns of images: K psi_b, then <psi_a, K psi_b> / scale.
    let mut images = vec![0.0; N * N];
    let mut colv = vec![0.0; N];
    let mut image = vec![0.0; N];
    for b in 0..N {
        for row in 0..N {
            colv[row] = v[row + b * N];
        }
        mat_vec(op, &colv, &mut image);
        for row in 0..N {
            images[row + b * N] = image[row];
        }
    }
    let mut out = vec![0.0; N * N];
    for a in 0..N {
        for b in 0..N {
            let mut s = 0.0;
            for row in 0..N {
                s += v[row + a * N] * images[row + b * N];
            }
            out[a * N + b] = s / scale;
        }
    }
    out
}

fn cluster_full(
    rep: &mut Report,
    t: f64,
    mu: &[f64],
    pair: &str,
    left_el: &[f64],
    right_el: &[f64],
    left_diag: &[f64],
    right_diag: &[f64],
    s_left: i32,
    lengths: &[i32],
    gaps: &[i32],
) {
    let rho = mu[1].abs();
    let fbar = left_diag[0];
    let gbar = right_diag[0];
    for &d in gaps {
        let mut signed = 0.0;
        for b in 0..N {
            signed += mu[b].powi(d) * left_el[b] * right_el[b * N];
        }
        // left_el[0, b] * right_el[b, 0]. right_el is stored row-major [b, 0] = b*N.
        let cross = signed - fbar * gbar;
        let vac = cross.abs();
        let vac_bound = rho.powi(d);
        rep.checks += 1;
        if !within(vac, vac_bound) {
            rep.failures += 1;
            println!("FAIL vac t={t} d={d} pair={pair} vac={vac:.6e} bound={vac_bound:.6e}");
        }
        record_ratio(&mut rep.max_vac_ratio, vac, vac_bound);
        println!(
            "VAC t={t} d={d} pair={pair} vac={vac:.6e} rho_d={vac_bound:.6e} rho={rho:.6e}"
        );
        let s_tot = s_left + d;
        for &ell in lengths {
            let h = ell / 2;
            let s1 = pow_sum(mu, h);
            let s2 = pow_sum(mu, ell);
            let p = -(s2 / (s1 * s1)).ln();
            let z = pow_sum(mu, ell);
            let ef = if s_left == 0 {
                expect_diag(mu, left_diag, ell)
            } else {
                expect_thick(mu, left_diag, ell)
            };
            let eg = expect_diag(mu, right_diag, ell);
            let mut num = 0.0;
            let power_left = ell - s_tot;
            for a in 0..N {
                let wa = mu[a].powi(power_left);
                if wa == 0.0 {
                    continue;
                }
                for b in 0..N {
                    num += wa
                        * left_el[a * N + b]
                        * mu[b].powi(d)
                        * right_el[b * N + a];
                }
            }
            let efg = num / z;
            let trunc = (efg - ef * eg).abs();
            let fgbar = signed;
            if p <= 0.2 + 1e-12 && s_tot <= h && power_left >= 0 {
                let eta = 2.0 * p / (1.0 - p);
                let fin_bound = vac_bound + 3.0 * eta;
                rep.checks += 1;
                if !within(trunc, fin_bound) {
                    rep.failures += 1;
                    println!(
                        "FAIL fin t={t} ell={ell} d={d} pair={pair} trunc={trunc:.6e} bound={fin_bound:.6e} p={p:.6e}"
                    );
                }
                record_ratio(&mut rep.max_fin_ratio, trunc, fin_bound);
                let piece = (efg - fgbar).abs();
                rep.checks += 1;
                if !within(piece, eta) {
                    rep.failures += 1;
                    println!(
                        "FAIL product_bar t={t} ell={ell} d={d} pair={pair} piece={piece:.6e} eta={eta:.6e}"
                    );
                }
                if within(trunc, vac_bound) {
                    rep.strict_fin_pass += 1;
                } else {
                    rep.strict_fin_over += 1;
                }
                println!(
                    "CLUST t={t} ell={ell} d={d} pair={pair} p={p:.6e} vac={vac:.6e} rho_d={vac_bound:.6e} trunc={trunc:.6e} fin_bound={fin_bound:.6e}"
                );
            } else {
                println!(
                    "CLUST_SKIP t={t} ell={ell} d={d} pair={pair} p={p:.6e} S={s_tot} h={h}"
                );
            }
        }
    }
}
