//! Quadrature in the original link variables (U, V), independent of the (W, V) symbolic
//! computation: second method for the exact numbers, the fourth-order averages, and
//! finite-b values with a rigorous truncation bound.
use crate::alg::{mask, Quat, ALL, TR};
use crate::chars;
use crate::engine::powers;
use crate::field::{qf, qi, Ring, Q};
use crate::gauge::{exp_b_t1, exp_c_t1, kappas, pattern_t1, pattern_values, plaq, second_order_wv, sum4, wv, TQ};
use crate::hopf::{integrate2, s3_rule, taylor_tail, S3Rule};
use crate::poly::Moments;

fn up_f(u: &Quat<f64>, v: &Quat<f64>) -> Quat<f64> {
    u.mul(v).mul(&u.conj()).mul(&v.conj())
}

fn sym(a: &Quat<f64>, b: &Quat<f64>) -> Quat<f64> {
    a.mul(b).add(&b.mul(a)).scale(&crate::field::q(1, 2))
}

pub fn rule_check() -> bool {
    println!("== Quadrature rule check (exactness on monomials) ==");
    let mut m = Moments::new(&[(0, 4)]);
    let mut ok = true;
    for d in [10usize, 18] {
        let r = s3_rule(d);
        let mut maxerr: f64 = 0.0;
        for a0 in 0..=d {
            for a1 in 0..=(d - a0) {
                for a2 in 0..=(d - a0 - a1) {
                    for a3 in 0..=(d - a0 - a1 - a2) {
                        let key = (a0 as u64) | ((a1 as u64) << 8) | ((a2 as u64) << 16) | ((a3 as u64) << 24);
                        let exact = qf(&m.get(key));
                        let mut s = 0.0;
                        for (p, w) in r.pts.iter().zip(r.wts.iter()) {
                            s += w * p.0[0].powi(a0 as i32) * p.0[1].powi(a1 as i32) * p.0[2].powi(a2 as i32) * p.0[3].powi(a3 as i32);
                        }
                        maxerr = maxerr.max((s - exact).abs());
                    }
                }
            }
        }
        println!("degree <= {}: {} nodes, max |rule - exact| over all monomials = {:.2e}", d, r.pts.len(), maxerr);
        ok &= maxerr < 1e-13;
    }
    ok
}

fn fourth_integrand(u: &Quat<f64>, v: &Quat<f64>, a: &TQ<f64>, c: &TQ<f64>, out: &mut [f64]) {
    let up = up_f(u, v);
    let re = |x: &Quat<f64>| up.mul(x).0[0];
    let b = exp_b_t1(u, v, a, c).log_unip(false);
    let ec = exp_c_t1(u, v, a, c);
    let cc = ec.log_unip(false);
    let l = sum4(&kappas(&TR::constant(u.clone()), &TR::constant(v.clone()), a, c));
    let el = l.exp_nil();
    let ecc = cc.exp_nil();
    let m13 = mask(&[1, 3]);
    let m24 = mask(&[2, 4]);
    let m12 = mask(&[1, 2]);
    let m34 = mask(&[3, 4]);
    let m14 = mask(&[1, 4]);
    let m23 = mask(&[2, 3]);
    out[0] = re(&b.0[ALL]);
    out[1] = re(&cc.0[ALL]);
    out[2] = re(&sym(&cc.0[m13], &cc.0[m24]));
    out[3] = re(&sym(&cc.0[m12], &cc.0[m34]));
    out[4] = re(&sym(&cc.0[m14], &cc.0[m23]));
    out[5] = re(&el.0[ALL]);
    out[6] = re(&ecc.0[ALL]);
    out[7] = re(&sym(&b.0[m13], &b.0[m24]));
    // order-b identity for every subset: tau(U_p (e^L)_S) - tau(U_p (e^C)_S)
    for s in 0..16 {
        out[8 + s] = re(&el.0[s]) - re(&ecc.0[s]);
    }
    // pointwise squares, to show the integrands are not identically zero
    out[24] = re(&b.0[ALL]).powi(2);
    out[25] = re(&cc.0[ALL]).powi(2);
}

pub fn fourth_order_haar() -> bool {
    println!("== Gauge T1, fourth order (a,b,a,b), Haar level (order b), quadrature ==");
    let (fu, fv) = pattern_values();
    let (a, c) = pattern_t1(fu, fv, qf);
    let names = [
        "E[tau(U_p B_1234)]          (B = change-of-variables twist)",
        "E[tau(U_p C_1234)]          (mixed fourth-order coefficient, analogue of D_1234 B in (2.12))",
        "E[tau(U_p sym(C_13 C_24))]  (pairing 13|24, zero in N1)",
        "E[tau(U_p sym(C_12 C_34))]  (pairing 12|34)",
        "E[tau(U_p sym(C_14 C_23))]  (pairing 14|23)",
        "E[tau(U_p (e^L)_1234)]      (order-b part of D^4 W[L])",
        "E[tau(U_p (e^C)_1234)]      (order-b part of D^4 W[C])",
        "E[tau(U_p sym(B_13 B_24))]",
    ];
    let mut results: Vec<Vec<f64>> = Vec::new();
    for (du, dv) in [(10usize, 18usize), (14, 22)] {
        let ru = s3_rule(du);
        let rv = s3_rule(dv);
        let t = std::time::Instant::now();
        let out = integrate2(&ru, &rv, 26, |u, v, o| fourth_integrand(u, v, &a, &c, o));
        println!("rule degrees (U {}, V {}): {} x {} nodes, {:.1}s", du, dv, ru.pts.len(), rv.pts.len(), t.elapsed().as_secs_f64());
        results.push(out);
    }
    let mut ok = true;
    for (i, nm) in names.iter().enumerate() {
        let (x, y) = (results[0][i], results[1][i]);
        println!("  {:<95} = {:+.15}  (second rule {:+.15}, diff {:.1e})", nm, x, y, (x - y).abs());
        ok &= (x - y).abs() < 1e-11;
    }
    let mut idmax: f64 = 0.0;
    for s in 0..16 {
        idmax = idmax.max(results[0][8 + s].abs());
    }
    println!("  order-b identity E[tau(U_p (e^L)_S)] = E[tau(U_p (e^C)_S)], max over all 16 S: {:.1e}", idmax);
    let pair_sum = results[0][1] + results[0][2] + results[0][3] + results[0][4];
    println!("  check: C_1234 term + three pairings = {:+.15} vs (e^C)_1234 term {:+.15}", pair_sum, results[0][6]);
    println!("  mean squares (non-vanishing of the integrands): E[tau(U_p B_1234)^2] = {:.6}, E[tau(U_p C_1234)^2] = {:.6}",
        results[0][24], results[0][25]);
    ok &= idmax < 1e-11 && (pair_sum - results[0][6]).abs() < 1e-11;
    println!("fourth-order quadrature checks: {}", if ok { "PASS" } else { "FAIL" });
    ok
}

/// Diagonal pattern with one real link function f = (f_U, f_V):
/// A_1 = A_3 = f e1, A_2 = A_4 = f e2. In N1 the corresponding fourth derivative vanishes
/// identically (S(f,f) = 0 and (2.12)); here every term is a quartic form in f.
pub fn fourth_order_real_family() -> bool {
    println!("== Gauge T1, diagonal fourth variation for one real link function, order b ==");
    let ru = s3_rule(10);
    let rv = s3_rule(18);
    let mut signs = (false, false);
    for (fu, fv) in [(1i64, 0i64), (0, 1), (1, 1), (1, -1), (2, 1), (1, -3)] {
        let (a, c) = pattern_t1([qi(fu), qi(fu), qi(fu), qi(fu)], [qi(fv), qi(fv), qi(fv), qi(fv)], qf);
        let out = integrate2(&ru, &rv, 26, |u, v, o| fourth_integrand(u, v, &a, &c, o));
        println!(
            "f = ({:2},{:2}): C_1234 term {:+.12}, 13|24 {:+.12}, 12|34 {:+.12}, 14|23 {:+.12}, total (e^L)_1234 {:+.12}",
            fu, fv, out[1], out[2], out[3], out[4], out[5]
        );
        let extra = out[1] + out[2];
        if extra > 1e-9 {
            signs.0 = true;
        }
        if extra < -1e-9 {
            signs.1 = true;
        }
    }
    println!("  (N1 analogue: every column vanishes, since S(f,f) = 0 and (2.12) holds.)");
    println!("RESULT extra terms (C_1234 + 13|24) take both signs over this family: {}", signs.0 && signs.1);
    true
}

fn second_integrand(u: &Quat<f64>, v: &Quat<f64>, a: &Quat<f64>, c: &Quat<f64>) -> (f64, f64, f64, f64) {
    // L, H2, XX, XG for the single direction A = (a, c), computed from the (U,V) formulas.
    // Plain quaternion arithmetic (no parameter ring): k1 = Ad(V U V^-1) a,
    // k2 = Ad(V U) c, k3 = -Ad(V U) a, k4 = -Ad(V) c.
    let up = up_f(u, v);
    let adq = |g: &Quat<f64>, x: &Quat<f64>| g.mul(x).mul(&g.conj());
    let vu = v.mul(u);
    let vuv = vu.mul(&v.conj());
    let k = [adq(&vuv, a), adq(&vu, c), adq(&vu, a).neg(), adq(v, c).neg()];
    let l = k[0].add(&k[1]).add(&k[2]).add(&k[3]);
    let h2 = up.mul(&l.mul(&l)).0[0];
    let x = up.mul(&l).0[0];
    let mut g = Quat::<f64>::zero();
    for i in 0..4 {
        for j in (i + 1)..4 {
            g = g.add(&k[i].comm(&k[j]));
        }
    }
    let xg = up.mul(&g).0[0];
    (up.0[0], h2, x * x, xg)
}

pub fn second_order_check() -> bool {
    println!("== Gauge T1, second order: quadrature in (U,V) against the exact (W,V) moments ==");
    let s = wv();
    let mut m = Moments::new(&[(0, 4), (4, 4)]);
    let e1 = Quat([qi(0), qi(1), qi(0), qi(0)]);
    let zero = Quat::<Q>::zero();
    let (so, _) = second_order_wv(&s, &e1, &zero);
    let taupow = powers(&s.tau, 2);
    let mut exact = Vec::new();
    for n in 0..=2 {
        exact.push(qf(&m.expect_product(&so.h2, &taupow[n])));
        exact.push(qf(&m.expect_product(&so.xx, &taupow[n])));
        exact.push(qf(&m.expect_product(&so.xg, &taupow[n])));
    }
    let ru = s3_rule(14);
    let rv = s3_rule(18);
    let a = Quat([0.0, 1.0, 0.0, 0.0]);
    let c = Quat([0.0, 0.0, 0.0, 0.0]);
    let out = integrate2(&ru, &rv, 9, |u, v, o| {
        let (tau, h2, xx, xg) = second_integrand(u, v, &a, &c);
        let mut tp = 1.0;
        for n in 0..=2 {
            o[3 * n] = h2 * tp;
            o[3 * n + 1] = xx * tp;
            o[3 * n + 2] = xg * tp;
            tp *= tau;
        }
    });
    let mut maxd: f64 = 0.0;
    let labels = ["H2", "XX", "XG"];
    for n in 0..=2 {
        for j in 0..3 {
            let i = 3 * n + j;
            println!("  E[{} tau^{}]: exact {:+.15}, quadrature {:+.15}", labels[j], n, exact[i], out[i]);
            maxd = maxd.max((exact[i] - out[i]).abs());
        }
    }
    println!("  max difference {:.1e}", maxd);
    let ok = maxd < 1e-12;
    println!("second-order cross-check (two independent derivations of the integrand): {}", if ok { "PASS" } else { "FAIL" });
    ok
}

/// Finite-b values of the three terms of the second-order identity, with error bound.
pub fn second_order_finite_b() -> bool {
    println!("== Gauge T1, second order at finite b (A = e1 on U) ==");
    let a = Quat([0.0, 1.0, 0.0, 0.0]);
    let c = Quat([0.0, 0.0, 0.0, 0.0]);
    let g_sup = 4.0; // |H2|, |XX|, |XG| <= 4 for this A (see note)
    let mut ok = true;
    for (b, n) in [(0.5f64, 10usize), (1.0, 12), (2.0, 14)] {
        let mut vals = Vec::new();
        for extra in [0usize, 4] {
            let du = 8 + 2 * n + extra;
            let dv = 12 + 2 * n + extra;
            let ru: S3Rule = s3_rule(du);
            let rv: S3Rule = s3_rule(dv);
            let out = integrate2(&ru, &rv, 4, |u, v, o| {
                let (tau, h2, xx, xg) = second_integrand(u, v, &a, &c);
                let w = (b * tau).exp();
                o[0] = w;
                o[1] = h2 * w;
                o[2] = xx * w;
                o[3] = xg * w;
            });
            vals.push(out);
        }
        let tail = taylor_tail(b, n);
        let (z, zz) = (vals[0][0], vals[1][0]);
        let ez = 2.0 * tail;
        let en = 2.0 * g_sup * tail;
        let bound = |num: f64| (en + (num / z).abs() * ez) / (z - ez);
        let h2 = b * vals[0][1] / z;
        let xx = b * b * vals[0][2] / z;
        let xg = b * vals[0][3] / z;
        let assumed = h2 + xx;
        let honest = assumed + xg;
        let eb = b * bound(vals[0][1]) + b * b * bound(vals[0][2]) + b * bound(vals[0][3]);
        println!("b = {}: <H_2> = {:+.10}, <X^2> = {:+.10}, <X(sum[k,k])> = {:+.10}", b, h2, xx, xg);
        println!("   assumed <H_2 + X^2> = {:+.10} (error <= {:.1e}); honest sum = {:+.2e}", assumed, eb, honest);
        let second = b * vals[1][1] / zz + b * b * vals[1][2] / zz;
        println!("   second rule (degrees +4): assumed = {:+.10}, diff {:.1e}", second, (second - assumed).abs());
        ok &= honest.abs() < eb + 1e-12 && assumed.abs() > eb && (second - assumed).abs() <= 2.0 * eb + 1e-12;
    }
    println!("RESULT the assumed identity fails at b = 0.5, 1, 2 beyond the error bound: {}", ok);
    ok
}

/// Character-expansion formulas against direct quadrature (class functions).
pub fn character_check() -> bool {
    println!("== Character expansion against quadrature ==");
    let mut ok = true;
    let ru = s3_rule(8);
    let out = integrate2(&ru, &ru, 4, |u, v, o| {
        let t = up_f(u, v).0[0];
        let mut p = 1.0;
        for x in o.iter_mut() {
            p *= t;
            *x = p;
        }
    });
    for n in 1..=4 {
        let ex = qf(&chars::mom1(n));
        println!("  T1 E[tau^{}]: characters {:.15}, quadrature {:.15}", n, ex, out[n - 1]);
        ok &= (ex - out[n - 1]).abs() < 1e-13;
    }
    // T2 gauge fixed (X = 1): p1 = V1 V0^-1, p2 = Y V0 Y^-1 V1^-1; three S^3 factors.
    let r = s3_rule(6);
    let pairs = [(1usize, 0usize), (1, 1), (2, 0), (2, 1), (2, 2), (3, 1)];
    let out2 = integrate2(&r, &r, pairs.len(), |y, v0, o| {
        for (v1, w1) in r.pts.iter().zip(r.wts.iter()) {
            let p1 = v1.mul(&v0.conj());
            let p2 = y.mul(v0).mul(&y.conj()).mul(&v1.conj());
            let (t1, t2) = (p1.0[0], p2.0[0]);
            for (i, (n, l)) in pairs.iter().enumerate() {
                o[i] += w1 * t1.powi(*n as i32) * t2.powi(*l as i32);
            }
        }
    });
    for (i, (n, l)) in pairs.iter().enumerate() {
        let ex = qf(&chars::mom2(*n, *l));
        println!("  T2 E[tau1^{} tau2^{}]: characters {:+.15}, quadrature {:+.15}", n, l, ex, out2[i]);
        ok &= (ex - out2[i]).abs() < 1e-13;
    }
    println!("character formulas: {}", if ok { "PASS" } else { "FAIL" });
    let _ = qi(0);
    ok
}
