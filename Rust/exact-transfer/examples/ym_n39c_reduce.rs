//! YM-N39c host side (standard library only): job tables for the GPU, guard columns, directed
//! Loewner enclosure and exact integer PSD floor, comparison with N39b.
//!
//!   ym_n39c_reduce jobs BETA FEATURES STATES GRAM OUT_JOBS
//!   ym_n39c_reduce moments GPU_MOMENTS
//!   ym_n39c_reduce reduce BETA FEATURES STATES GRAM JOBS GPU N39B_PENCILS OUT_ROWS
//!
//! BETA is one of 0, 1/10, 1/2.
#[path = "support/ym_n36b_common.rs"]
#[allow(dead_code)]
mod n36;
#[path = "support/ym_n39c_common.rs"]
#[allow(dead_code)]
mod common;
use common::*;
use n36::Iv;
use std::collections::HashMap;
use std::fmt::Write as FmtWrite;
use std::fs;

const ETAS: [(i128, i128, &str); 5] = [(1, 50, "1/50"), (1, 1000, "1/1000"), (1, 100000, "1/10^5"), (1, 10000000, "1/10^7"), (0, 1, "0")];
const Q0S: [(i128, i128, &str); 2] = [(1, 2, "1/2"), (1, 15, "1/15")];
const NENT: usize = NS * (NS + 1) / 2;

fn parse_beta(s: &str) -> (i128, i128) {
    parse_rat(s)
}

fn build_jobs(bs: &Basis, ch: &Chain) -> Vec<Job> {
    let mut jobs = vec![];
    for (name, pin) in pins() {
        for p in [9usize, 18] {
            let id = jobs.len();
            jobs.push(make_job(id, bs, ch, p, p / 3, &name, &pin));
        }
    }
    jobs
}

fn jobs_text(beta: (i128, i128), jobs: &[Job]) -> String {
    let mut s = String::new();
    writeln!(s, "beta {} {}", beta.0, beta.1).unwrap();
    writeln!(s, "njobs {}", jobs.len()).unwrap();
    for j in jobs {
        writeln!(s, "job {} {} {}", j.id, j.p, j.pin_name).unwrap();
        writeln!(s, "kappa {} {} {}", f2h(j.kappa[0]), f2h(j.kappa[1]), f2h(j.kappa[2])).unwrap();
        for (k, v) in j.vecs.iter().enumerate() {
            let lo: Vec<String> = v.iter().map(|x| f2h(x.lo)).collect();
            let hi: Vec<String> = v.iter().map(|x| f2h(x.hi)).collect();
            writeln!(s, "vec {} {} {}", k, lo.join(" "), hi.join(" ")).unwrap();
        }
    }
    s
}

fn haar_moment(e: [usize; 4]) -> Rat {
    if e.iter().any(|x| x % 2 == 1) {
        return (0, 1);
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
    (nm, dn)
}

fn check_moments(path: &str) {
    let text = fs::read_to_string(path).unwrap();
    let mut count = 0;
    let mut maxw: f64 = 0.0;
    let mut bad = 0;
    for line in text.lines() {
        let f: Vec<&str> = line.split_whitespace().collect();
        assert_eq!(f[0], "mom");
        let e = [f[1].parse().unwrap(), f[2].parse().unwrap(), f[3].parse().unwrap(), f[4].parse().unwrap()];
        let g = Iv { lo: h2f(f[5]), hi: h2f(f[6]) };
        let x = iv_rat(haar_moment(e));
        let ok = g.lo <= x.hi && x.lo <= g.hi && g.hi - g.lo <= 1e-13;
        if !ok {
            bad += 1;
            println!("MOMENT MISMATCH {:?} gpu [{:e},{:e}] exact [{:e},{:e}]", e, g.lo, g.hi, x.lo, x.hi);
        }
        maxw = maxw.max(g.hi - g.lo);
        count += 1;
    }
    println!("GPU moment table: {} exponent vectors, {} failures, max interval width {:e}", count, bad, maxw);
    if count != 1365 || bad > 0 {
        println!("MOMENT CHECK FAILED");
        std::process::exit(1);
    }
    println!("MOMENT CHECK PASSED");
}

// ------------------------------------------------------------------ interval helpers

fn up(x: f64) -> f64 {
    Iv::pt(x).hi
}

fn sqrt_up(x: f64) -> f64 {
    if x <= 0.0 {
        return 0.0;
    }
    x.sqrt().next_up().next_up()
}

fn scaled(a: &[Iv], s: Iv) -> Vec<Iv> {
    a.iter().map(|x| x.mul(s)).collect()
}

fn add_m(a: &[Iv], b: &[Iv]) -> Vec<Iv> {
    a.iter().zip(b).map(|(x, y)| x.add(*y)).collect()
}

fn point_mat(m: &[f64]) -> Vec<Iv> {
    m.iter().map(|&x| Iv::pt(x)).collect()
}

/// midpoint matrix and the upward row-sum bound e of the radii; symmetric input (upper triangle used).
fn mid_rad_sym(m: &[Iv]) -> (Vec<f64>, f64) {
    let mut mid = vec![0.0; NS * NS];
    let mut rad = vec![0.0; NS * NS];
    for i in 0..NS {
        for j in i..NS {
            let x = m[i * NS + j];
            let c = x.mid();
            let r = up(Iv::pt(x.hi).sub(Iv::pt(c)).hi.max(Iv::pt(c).sub(Iv::pt(x.lo)).hi));
            for (a, b) in [(i, j), (j, i)] {
                mid[a * NS + b] = c;
                rad[a * NS + b] = r;
            }
        }
    }
    let mut e = 0.0f64;
    for i in 0..NS {
        let mut s = Iv::zero();
        for j in 0..NS {
            s = s.add(Iv::pt(rad[i * NS + j]));
        }
        e = e.max(s.hi);
    }
    (mid, e)
}

/// Loewner outer enclosures of a symmetric interval matrix: (X_c + e I) >= X and (X_c - e I) <= X.
fn shifted(m: &[Iv], sign_up: bool) -> Vec<f64> {
    let (mid, e) = mid_rad_sym(m);
    let mut out = mid;
    for i in 0..NS {
        let d = Iv::pt(out[i * NS + i]);
        out[i * NS + i] = if sign_up { d.add(Iv::pt(e)).hi } else { d.sub(Iv::pt(e)).lo };
    }
    out
}

/// Exact integer test: the symmetric interval matrix (hull of ij and ji) minus shift_up*I is positive
/// definite for every exact matrix it contains.
fn pd_certify(q: &[Iv], shift_up: f64) -> bool {
    let mut sym = vec![Iv::zero(); NS * NS];
    for i in 0..NS {
        for j in i..NS {
            let h = q[i * NS + j].hull(q[j * NS + i]);
            sym[i * NS + j] = h;
            sym[j * NS + i] = h;
        }
    }
    let (mid, e) = mid_rad_sym(&sym);
    let r = Iv::pt(e).add(Iv::pt(shift_up)).hi;
    let scale = 2f64.powi(80);
    let rr = (r * scale).ceil();
    assert!(rr < 1e36, "radius too large for the integer floor");
    let rbig = rr as i128 + NS as i128;
    let mut a = vec![vec![0i128; NS]; NS];
    for i in 0..NS {
        for j in 0..NS {
            let v = (mid[i * NS + j] * scale).floor();
            assert!(v.abs() < 1e36, "matrix entry too large for the integer floor");
            a[i][j] = v as i128;
        }
        a[i][i] -= rbig;
    }
    bareiss_positive_definite(&a)
}

fn ceil12(x: f64) -> String {
    // upward decimal rendering with 12 digits (x is itself an upward bound)
    let k = (x * 1e12).ceil();
    let k = k as i128;
    format!("{}.{:012}", k / 1_000_000_000_000, k % 1_000_000_000_000)
}

// ------------------------------------------------------------------ N39b table

struct N39bRow {
    dg: String,
    d1: String,
    d2: String,
    h: String,
}

fn read_n39b(path: &str) -> HashMap<String, N39bRow> {
    let text = fs::read_to_string(path).unwrap();
    let mut m = HashMap::new();
    for (k, line) in text.lines().enumerate() {
        if k == 0 {
            continue;
        }
        let f: Vec<&str> = line.split(',').collect();
        let key = format!("{}|{}|{}|{}", f[0], f[1], f[2], f[3]);
        m.insert(key, N39bRow { dg: f[4].to_string(), d1: f[5].to_string(), d2: f[6].to_string(), h: f[9].to_string() });
    }
    m
}

fn h_budget(beta: (i128, i128), p: usize) -> &'static str {
    let b = beta.0 as f64 / beta.1 as f64;
    let p2 = 1.0 + 2.0 * b + 2.0 * b * b;
    let x = p as f64 * (24.0 * b - 9.0 * p2.ln() - 6.0 * (1.0 + b).ln());
    let thr = 2.0 * 1.05f64.ln();
    if x <= thr - 1e-9 {
        "PASS"
    } else if x >= thr + 1e-9 {
        "FAIL"
    } else {
        "UNRESOLVED"
    }
}

// ------------------------------------------------------------------ the reduction

fn read_gpu(path: &str, njobs: usize) -> Vec<Vec<Vec<Iv>>> {
    // out[job][w] = NS*NS symmetric interval matrix
    let mut out = vec![vec![vec![Iv::zero(); NS * NS]; 4]; njobs];
    let mut seen = vec![vec![0usize; 4]; njobs];
    let text = fs::read_to_string(path).unwrap();
    for line in text.lines() {
        let f: Vec<&str> = line.split_whitespace().collect();
        if f.len() != 7 || f[0] != "G" {
            continue;
        }
        let j: usize = f[1].parse().unwrap();
        let w: usize = f[2].parse().unwrap();
        let a: usize = f[3].parse().unwrap();
        let b: usize = f[4].parse().unwrap();
        let v = Iv { lo: h2f(f[5]), hi: h2f(f[6]) };
        assert!(v.lo <= v.hi && v.lo.is_finite() && v.hi.is_finite(), "non-finite GPU interval");
        out[j][w][a * NS + b] = v;
        out[j][w][b * NS + a] = v;
        seen[j][w] += 1;
    }
    for j in 0..njobs {
        for w in 0..4 {
            assert_eq!(seen[j][w], NENT, "job {} weight {} entries", j, w);
        }
    }
    out
}

fn max_mag(v: &[Iv]) -> f64 {
    v.iter().map(|x| x.mag()).fold(0.0, f64::max)
}

fn reduce(args: &[String]) {
    let beta = parse_beta(&args[0]);
    let bs = read_basis(&args[1], &args[2]);
    let gram = read_gram(&args[3]);
    let ch = build_chain(&bs, &gram, beta);
    let jobs = build_jobs(&bs, &ch);
    let text = jobs_text(beta, &jobs);
    let given = fs::read_to_string(&args[4]).unwrap();
    assert!(text == given, "regenerated job table differs from the one given to the GPU");
    let gpu = read_gpu(&args[5], jobs.len());
    let n39b = read_n39b(&args[6]);
    let norm = Iv::pt(1_728_000.0);
    let blabel = beta_label(beta);
    let mut rows = String::new();
    writeln!(rows, "beta,P,pin,q0,epsG_sq,eps1_sq,eps2_sq,N39b_deltaG,N39b_delta1,N39b_delta2,full_eta,centered_eta,eta_floor_formula,S_guard_width,G2_violation,G2_max_abs,G3,G4_defect,G4_tol,H_budget,N39b_H,positivity").unwrap();
    let mut all_guards_ok = true;
    let exact_s: Vec<Iv> = ch.s.clone();
    for jb in &jobs {
        let g = &gpu[jb.id];
        // normalization: sums over the 120^3 triples, divided by 120^3 (and by Z for G)
        let sm: Vec<Iv> = g[0].iter().map(|x| x.div(norm)).collect();
        let gh: Vec<Iv> = g[1].iter().map(|x| x.div(norm).div(jb.z)).collect();
        let j1: Vec<Iv> = g[2].iter().map(|x| x.div(norm)).collect();
        let j2: Vec<Iv> = g[3].iter().map(|x| x.div(norm)).collect();
        // G1: S from the nodal sum against the exact N39 S
        let mut s_bad = 0;
        let mut s_width: f64 = 0.0;
        for k in 0..NS * NS {
            let a = sm[k];
            let b = exact_s[k];
            if a.lo > b.hi || b.lo > a.hi {
                s_bad += 1;
            }
            s_width = s_width.max(a.hi - a.lo);
        }
        let g1_ok = s_bad == 0 && s_width <= 1e-11;
        let eps_sq: Vec<f64> = (0..3).map(|m| up(Iv::pt(jb.eps[m]).mul(Iv::pt(jb.eps[m])).hi)).collect();
        let pos_ok = (0..3).all(|m| jb.eps[m] < 1.0 && jb.num_ok[m]);
        // c vectors
        let (cgn, cgd) = (&jb.vecs[0], &jb.vecs[1]);
        let ct = cgd; // c_t
        let m_vec: Vec<Iv> = mv(&ch.s, cgn, NS).iter().map(|x| x.div(jb.z)).collect();
        // G2 for G
        let mut g2_viol: f64 = 0.0;
        let mut g2_abs: f64 = 0.0;
        {
            let ghc = mv(&gh, ct, NS);
            let norm_sq = dot(&m_vec, ct); // m.c_t, should contain 1
            let nrm = sqrt_up(norm_sq.hi);
            for i in 0..NS {
                let d = ghc[i].sub(m_vec[i]);
                let dist = (d.lo).max(-d.hi).max(0.0);
                let denom = Iv::pt(1.0).sub(Iv::pt(eps_sq[0])).lo;
                let bound = if denom > 0.0 { up(eps_sq[0] * sqrt_up(up(gh[i * NS + i].hi / denom)) * nrm) } else { f64::INFINITY };
                g2_viol = g2_viol.max((dist - bound).max(0.0));
                g2_abs = g2_abs.max(d.mag());
            }
        }
        for (jj, jm) in [(1usize, &j1), (2usize, &j2)] {
            let den = &jb.vecs[2 * jj + 1]; // c_{P-t+j}
            let num = &jb.vecs[2 * jj]; // c_{t-j}
            let sn = mv(&ch.s, num, NS);
            let jc = mv(jm, den, NS);
            let quad = dot(den, &sn);
            let nrm = sqrt_up(quad.hi);
            let denom = Iv::pt(1.0).sub(Iv::pt(eps_sq[jj])).lo;
            for i in 0..NS {
                let d = jc[i].sub(sn[i]);
                let dist = (d.lo).max(-d.hi).max(0.0);
                let bound = if denom > 0.0 { up(eps_sq[jj] * sqrt_up(up(jm[i * NS + i].hi / denom)) * nrm) } else { f64::INFINITY };
                g2_viol = g2_viol.max((dist - bound).max(0.0));
                g2_abs = g2_abs.max(d.mag());
            }
        }
        // G3: constant identities in intervals
        let mut g3_ok = true;
        {
            let one = dot(&m_vec, ct);
            g3_ok &= one.lo <= 1.0 && 1.0 <= one.hi;
            for jj in 1..=2usize {
                let lhs = mv(&ch.a[jj], &m_vec, NS);
                let rhs: Vec<Iv> = jb.c[jb.p - jb.t + jj].iter().map(|x| x.div(jb.z)).collect();
                for i in 0..NS {
                    g3_ok &= lhs[i].lo <= rhs[i].hi && rhs[i].lo <= lhs[i].hi;
                }
                let sc = mv(&ch.s, &jb.c[jb.t - jj], NS);
                let lhs2 = mv(&ch.a[jj], &sc, NS);
                for i in 0..NS {
                    g3_ok &= lhs2[i].lo <= jb.c[jb.t][i].hi && jb.c[jb.t][i].lo <= lhs2[i].hi;
                }
            }
        }
        // G4: null-vector defect of N36b
        let mut g4: f64 = 0.0;
        let mut g4_tol: f64 = 0.0;
        {
            let ghc = mv(&gh, ct, NS);
            for (jj, jm) in [(1usize, &j1), (2usize, &j2)] {
                let v2 = mv(&ch.a[jj], &ghc, NS);
                let v3 = mv(jm, &v2, NS);
                let v4 = mv(&ch.a[jj], &v3, NS);
                let mut d: f64 = 0.0;
                for i in 0..NS {
                    d = d.max(v4[i].mul(jb.z).sub(ct[i]).mag());
                }
                g4 = g4.max(d / max_mag(ct));
                g4_tol = g4_tol.max(20.0 * (eps_sq[0] + eps_sq[jj]) + 1e-10);
            }
        }
        let g_ok = g1_ok && g2_viol == 0.0 && g3_ok && g4 <= g4_tol;
        if !g_ok {
            all_guards_ok = false;
        }
        eprintln!(
            "job {:2} P={:2} pin={:7} G1 {} (bad {} width {:.2e})  G2 viol {:.2e} (max {:.2e})  G3 {}  G4 {:.2e} (tol {:.2e})  eps^2 {:.3e} {:.3e} {:.3e}",
            jb.id, jb.p, jb.pin_name, if g1_ok { "ok" } else { "FAIL" }, s_bad, s_width, g2_viol, g2_abs, if g3_ok { "ok" } else { "FAIL" }, g4, g4_tol, eps_sq[0], eps_sq[1], eps_sq[2]
        );
        // ---- tests (only when the guards allow; otherwise rows are still written for the record)
        let dg = Iv::pt(eps_sq[0]);
        let d1 = Iv::pt(eps_sq[1]);
        let d2 = Iv::pt(eps_sq[2]);
        let gu = shifted(&gh, true);
        let j1u = shifted(&j1, true);
        let j2l = shifted(&j2, false);
        let guv = point_mat(&gu);
        // hyperplane normal nu = G_U c_t
        let nu = mv(&guv, ct, NS);
        let nu_c: Vec<f64> = nu.iter().map(|x| x.mid()).collect();
        let mut rho2 = Iv::zero();
        for i in 0..NS {
            let r = Iv::pt(nu[i].hi).sub(Iv::pt(nu_c[i])).hi.max(Iv::pt(nu_c[i]).sub(Iv::pt(nu[i].lo)).hi);
            rho2 = rho2.add(Iv::pt(r).mul(Iv::pt(r)));
        }
        let rho2 = rho2.hi;
        let nn: f64 = nu_c.iter().map(|x| x * x).sum();
        let mu = if nn > 0.0 { 2f64.powi(30) / nn } else { 0.0 };
        let mut nnt = vec![Iv::zero(); NS * NS];
        for i in 0..NS {
            for j in 0..NS {
                nnt[i * NS + j] = Iv::pt(mu).mul(Iv::pt(nu_c[i])).mul(Iv::pt(nu_c[j]));
            }
        }
        let shift_pen = Iv::pt(mu).mul(Iv::pt(rho2)).hi;
        // every test below is a positive-definiteness question, invariant under a positive scalar:
        // divide by the (0,0) entry of G_U (positive) to keep the integer floor well scaled.
        assert!(gu[0] > 0.0);
        let inv = Iv::pt(1.0).div(Iv::pt(gu[0]));
        // matrices C J C and A2 J2L A2 with the exact S and C as intervals
        let cd = &ch.c_diag;
        let mut cj1c = zeros(NS);
        for i in 0..NS {
            for j in 0..NS {
                cj1c[i * NS + j] = cd[i].mul(Iv::pt(j1u[i * NS + j])).mul(cd[j]);
            }
        }
        let a2 = &ch.a[2];
        let a2j2a2 = mm(&mm(a2, &point_mat(&j2l), NS), a2, NS);
        let mut rowtxt = vec![];
        for (qn, qd, qlab) in Q0S {
            let q0 = Iv::ratio(qn, qd);
            let coef_a = Iv::pt(1.0).add(q0).div(Iv::pt(1.0).sub(d1));
            let coef_b = Iv::pt(1.0).div(Iv::pt(1.0).add(d2));
            let bu = scaled(&add_m(&scaled(&cj1c, coef_a), &scaled(&a2j2a2, coef_b.neg())), jb.z);
            let gbg = mm(&mm(&guv, &bu, NS), &guv, NS);
            let neg_gbg: Vec<Iv> = gbg.iter().map(|x| x.neg()).collect();
            let mut full_eta = "UNRES";
            let mut cen_eta = "UNRES";
            if pos_ok {
                for (en, ed, elab) in ETAS {
                    let qcoef = q0.add(Iv::ratio(en, ed)).mul(Iv::pt(1.0).sub(dg));
                    let q = add_m(&neg_gbg, &scaled(&guv, qcoef));
                    if pd_certify(&scaled(&q, inv), 0.0) {
                        full_eta = elab;
                    } else {
                        break;
                    }
                }
                for (en, ed, elab) in ETAS {
                    let qcoef = q0.add(Iv::ratio(en, ed)).mul(Iv::pt(1.0).sub(dg));
                    let q = add_m(&add_m(&neg_gbg, &scaled(&guv, qcoef)), &nnt);
                    if pd_certify(&scaled(&q, inv), Iv::pt(shift_pen).mul(inv).hi) {
                        cen_eta = elab;
                    } else {
                        break;
                    }
                }
            }
            // formula floor of N35Cr C2 for information
            let floor = (Iv::pt(1.0).add(q0).div(Iv::pt(1.0).sub(d1)).sub(Iv::pt(1.0).div(Iv::pt(1.0).add(d2)))).div(Iv::pt(1.0).sub(dg)).sub(q0);
            let key = format!("{}|{}|{}|{}", blabel, jb.p, jb.pin_name, qlab);
            let nb = n39b.get(&key).unwrap_or_else(|| panic!("N39b row missing: {}", key));
            let hb = h_budget(beta, jb.p);
            let hmatch = hb == nb.h;
            rowtxt.push(format!(
                "{},{},{},{},{},{},{},{},{},{},{},{},{:.3e},{:.2e},{:.2e},{:.2e},{},{:.2e},{:.2e},{},{},{}{}",
                blabel, jb.p, jb.pin_name, qlab, ceil12(eps_sq[0]), ceil12(eps_sq[1]), ceil12(eps_sq[2]), nb.dg, nb.d1, nb.d2,
                full_eta, cen_eta, floor.hi, s_width, g2_viol, g2_abs, if g3_ok { "ok" } else { "FAIL" }, g4, g4_tol, hb, nb.h,
                if pos_ok { "ok" } else { "UNRESOLVED" }, if hmatch { "" } else { " H-MISMATCH" }
            ));
        }
        for r in rowtxt {
            writeln!(rows, "{}", r).unwrap();
        }
    }
    fs::write(&args[7], rows).unwrap();
    println!("stage beta={}: guards {}", blabel, if all_guards_ok { "ALL PASSED" } else { "VIOLATION (packet stops)" });
    if !all_guards_ok {
        std::process::exit(3);
    }
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    match a.get(1).map(|s| s.as_str()) {
        Some("jobs") => {
            let beta = parse_beta(&a[2]);
            let bs = read_basis(&a[3], &a[4]);
            let gram = read_gram(&a[5]);
            let ch = build_chain(&bs, &gram, beta);
            let jobs = build_jobs(&bs, &ch);
            for j in &jobs {
                eprintln!(
                    "job {:2} beta {} P {:2} pin {:7} Z [{:.12},{:.12}] eps_G {:.3e} eps_1 {:.3e} eps_2 {:.3e} kappa {:.6} pos {:?}",
                    j.id, beta_label(beta), j.p, j.pin_name, j.z.lo, j.z.hi, j.eps[0], j.eps[1], j.eps[2], j.kappa[0], j.num_ok
                );
            }
            fs::write(&a[6], jobs_text(beta, &jobs)).unwrap();
        }
        Some("moments") => check_moments(&a[2]),
        Some("reduce") => reduce(&a[2..]),
        _ => {
            eprintln!("usage: ym_n39c_reduce jobs|moments|reduce ...");
            std::process::exit(2);
        }
    }
}
