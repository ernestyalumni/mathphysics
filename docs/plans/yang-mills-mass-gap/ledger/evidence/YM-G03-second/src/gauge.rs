//! SU(2) lattice gauge theory on the one-cell torus T1 (one vertex, links U and V,
//! plaquette U V U^-1 V^-1) and on the 2x1 torus T2.
//!
//! Conventions (PLAN/notes/conventions.md): SU(2) = unit quaternions, e_j = i, j, k,
//! [e_1,e_2] = 2 e_3, tau = (1/2) Re tr = real part. Twist on the right of the plaquette
//! in the frame of its base point. Weight exp(b sum_p tau(U_p)).
//!
//! The change of variables U_l -> U_l exp(A_l) (right multiplication, Haar invariant)
//! turns the untwisted weight into the weight twisted by the configuration-dependent
//! plaquette field
//!     B^U(A)_p = log( U_p(U)^-1 U_p(U e^A) ) = log( e^{k1} e^{k2} e^{k3} e^{k4} ),
//! with (on T1) k1 = Ad(V U V^-1) a, k2 = Ad(V U) c, k3 = -Ad(V U) a, k4 = -Ad(V) c,
//! a = A_U, c = A_V. Its linear part L = d_U A = k1+k2+k3+k4 is the covariant coboundary.
use crate::alg::{ad, conj_tr, const_tr, mask, subset_name, Quat, ALL, TR};
use crate::engine::{gibbs_series_shifted, powers};
use crate::field::{q, qi, ser_add, ser_fmt, ser_is_zero, Ring, Q};
use crate::poly::{Moments, Poly};

pub type TQ<R> = TR<Quat<R>>;

pub fn plaq<R: Ring>(u: &TQ<R>, v: &TQ<R>) -> TQ<R> {
    u.mul(v).mul(&conj_tr(u)).mul(&conj_tr(v))
}

pub fn adt<R: Ring>(g: &TQ<R>, x: &TQ<R>) -> TQ<R> {
    g.mul(x).mul(&conj_tr(g))
}

/// The four transported link variations of the T1 plaquette at configuration (u, v);
/// u, v may themselves depend on the parameters.
pub fn kappas<R: Ring>(u: &TQ<R>, v: &TQ<R>, a: &TQ<R>, c: &TQ<R>) -> [TQ<R>; 4] {
    let w1 = v.mul(u).mul(&conj_tr(v));
    let w2 = v.mul(u);
    [adt(&w1, a), adt(&w2, c), adt(&w2, a).neg(), adt(v, c).neg()]
}

pub fn sum4<R: Ring>(k: &[TQ<R>; 4]) -> TQ<R> {
    k[0].add(&k[1]).add(&k[2]).add(&k[3])
}

/// e^{B^U(A)} = U_p^-1 U_p(U e^A), computed directly from the definition.
pub fn exp_b_t1<R: Ring>(u: &Quat<R>, v: &Quat<R>, a: &TQ<R>, c: &TQ<R>) -> TQ<R> {
    let up = plaq(&const_tr(u), &const_tr(v));
    let ut = const_tr(u).mul(&a.exp_nil());
    let vt = const_tr(v).mul(&c.exp_nil());
    conj_tr(&up).mul(&plaq(&ut, &vt))
}

/// C^U(F): e^C = e^{B^U(-F)} e^{L^{U e^{-F}}(F)}, the twist that the change of variables
/// U_old = U_new e^{-F} produces from the linear covariant twist L(F) = d_U F.
pub fn exp_c_t1<R: Ring>(u: &Quat<R>, v: &Quat<R>, a: &TQ<R>, c: &TQ<R>) -> TQ<R> {
    let up = plaq(&const_tr(u), &const_tr(v));
    let us = const_tr(u).mul(&a.neg().exp_nil());
    let vs = const_tr(v).mul(&c.neg().exp_nil());
    let eb = conj_tr(&up).mul(&plaq(&us, &vs));
    let l = sum4(&kappas(&us, &vs, a, c));
    eb.mul(&l.exp_nil())
}

pub fn lin<R: Ring>(pairs: &[(usize, Quat<R>)]) -> TQ<R> {
    TR::linear(pairs)
}

fn qs(x: &Quat<Q>) -> String {
    format!("({}, {}, {}, {})", x.0[0], x.0[1], x.0[2], x.0[3])
}

/// Link values of the four test fields in the pattern (e1, e2, e1, e2) on T1:
/// A_r = f_r e_{g_r}, f_r = (value on U, value on V).
pub fn pattern_t1<R: Ring>(fu: [Q; 4], fv: [Q; 4], to: impl Fn(&Q) -> R) -> (TQ<R>, TQ<R>) {
    let g = [1usize, 2, 1, 2];
    let unit = |j: usize, s: &Q| -> Quat<R> {
        let mut c = [R::zero(), R::zero(), R::zero(), R::zero()];
        c[j] = to(s);
        Quat(c)
    };
    let a = lin(&[
        (1, unit(g[0], &fu[0])),
        (2, unit(g[1], &fu[1])),
        (3, unit(g[2], &fu[2])),
        (4, unit(g[3], &fu[3])),
    ]);
    let c = lin(&[
        (1, unit(g[0], &fv[0])),
        (2, unit(g[1], &fv[1])),
        (3, unit(g[2], &fv[2])),
        (4, unit(g[3], &fv[3])),
    ]);
    (a, c)
}

pub fn pattern_values() -> ([Q; 4], [Q; 4]) {
    (
        [qi(1), qi(-1), qi(2), qi(1)],
        [qi(2), qi(3), qi(-1), qi(1)],
    )
}

fn report_components(name: &str, x: &TQ<Q>) {
    for s in 1..16usize {
        let sz = (s as u32).count_ones();
        if sz >= 2 {
            println!("  {}_{} = {}", name, subset_name(s), qs(&x.0[s]));
        }
    }
}

/// Pointwise exact statements on T1 and T2 at rational configurations.
pub fn pointwise() -> bool {
    println!("== Gauge, pointwise exact (rational unit quaternions) ==");
    let mut ok = true;
    let u = Quat([q(1, 5), q(2, 5), q(2, 5), q(4, 5)]);
    let v = Quat([q(2, 9), q(4, 9), q(5, 9), q(6, 9)]);
    let one = Quat::<Q>::one();
    let norm = |x: &Quat<Q>| x.mul(&x.conj()).0[0].clone();
    println!("U = {}, |U|^2 = {}; V = {}, |V|^2 = {}", qs(&u), norm(&u), qs(&v), norm(&v));
    let (fu, fv) = pattern_values();
    println!("test fields A_r = f_r e_(1,2,1,2): f on U = {:?}, f on V = {:?}",
        fu.iter().map(|x| x.to_string()).collect::<Vec<_>>(),
        fv.iter().map(|x| x.to_string()).collect::<Vec<_>>());
    let (a, c) = pattern_t1(fu.clone(), fv.clone(), |x: &Q| x.clone());

    // B^U from the definition, and check of the kappa formulas against its linear part.
    let b = exp_b_t1(&u, &v, &a, &c).log_unip(true);
    let k = kappas(&const_tr(&u), &const_tr(&v), &a, &c);
    let l = sum4(&k);
    let mut lin_ok = true;
    for r in 1..=4 {
        lin_ok &= b.0[mask(&[r])].sub(&l.0[mask(&[r])]).is_zero();
    }
    // e^{k1}...e^{k4} equals the directly computed e^B (all orders).
    let prod = k[0].exp_nil().mul(&k[1].exp_nil()).mul(&k[2].exp_nil()).mul(&k[3].exp_nil());
    let prod_ok = prod.sub(&exp_b_t1(&u, &v, &a, &c)).is_zero();
    println!("kappa factorization e^B = e^k1 e^k2 e^k3 e^k4 (all 16 coefficients): {}",
        if prod_ok { "PASS" } else { "FAIL" });
    println!("linear part of B^U equals d_U A = k1+k2+k3+k4: {}", if lin_ok { "PASS" } else { "FAIL" });
    ok &= lin_ok && prod_ok;
    println!("B^U(A), change-of-variables twist at (U,V):");
    report_components("B", &b);
    let b1234_nonzero = !b.0[ALL].is_zero();
    let b13_nonzero = !b.0[mask(&[1, 3])].is_zero();

    // At the trivial configuration the N1 cancellations hold.
    let b_triv = exp_b_t1(&one, &one, &a, &c).log_unip(true);
    let triv_ok = b_triv.0[ALL].is_zero()
        && b_triv.0[mask(&[1, 3])].is_zero()
        && b_triv.0[mask(&[2, 4])].is_zero();
    println!("at U = V = 1: B_13 = B_24 = B_1234 = 0: {}", if triv_ok { "PASS" } else { "FAIL" });
    println!("  B_12 at U=V=1 = {}  (expected 2 (fU1 fV2 - fU2 fV1) e3 = {})",
        qs(&b_triv.0[mask(&[1, 2])]),
        (&fu[0] * &fv[1] - &fu[1] * &fv[0]) * qi(2));
    ok &= triv_ok;

    // Joint equivariance: B^{tUt^-1}(Ad t A) = Ad t B^U(A), t = e1 (half-turn about axis 1).
    let th = Quat([qi(0), qi(1), qi(0), qi(0)]);
    let ut = ad(&th, &u);
    let vt = ad(&th, &v);
    let at = a.map(|x| ad(&th, x));
    let ct = c.map(|x| ad(&th, x));
    let b_rot = exp_b_t1(&ut, &vt, &at, &ct).log_unip(true);
    let eq_ok = b_rot.0[ALL].sub(&ad(&th, &b.0[ALL])).is_zero();
    let b_conj_cfg = exp_b_t1(&ut, &vt, &a, &c).log_unip(true);
    let eq2_ok = b_conj_cfg.0[ALL].sub(&ad(&th, &b.0[ALL])).is_zero();
    println!("joint equivariance B^(tUt^-1)(Ad t A)_1234 = Ad t B^U(A)_1234, t = e1: {}",
        if eq_ok { "PASS" } else { "FAIL" });
    println!("  hence B^(tUt^-1)(A)_1234 = Ad t B^U(A)_1234 for the pattern (sign (+)(-)(+)(-) = +): {}",
        if eq2_ok { "PASS" } else { "FAIL" });
    ok &= eq_ok && eq2_ok;
    println!("RESULT mixed fourth-order coefficient B^U_1234 nonzero at (U,V): {}; B^U_13 nonzero: {}",
        b1234_nonzero, b13_nonzero);

    // C^U(F): the analogue of N1's B in (2.10).
    let cc = exp_c_t1(&u, &v, &a, &c).log_unip(true);
    let mut c_lin_zero = true;
    for r in 1..=4 {
        c_lin_zero &= cc.0[mask(&[r])].is_zero();
    }
    println!("C^U(F): linear part vanishes: {}", if c_lin_zero { "PASS" } else { "FAIL" });
    ok &= c_lin_zero;
    report_components("C", &cc);
    let c_triv = exp_c_t1(&one, &one, &a, &c).log_unip(true);
    let ctriv_ok = c_triv.0[ALL].is_zero()
        && c_triv.0[mask(&[1, 3])].is_zero()
        && c_triv.0[mask(&[2, 4])].is_zero();
    println!("at U = V = 1: C_13 = C_24 = C_1234 = 0: {}", if ctriv_ok { "PASS" } else { "FAIL" });
    ok &= ctriv_ok;
    // C = -Gamma at second order, Gamma = (1/2) sum_{i<j}[k_i,k_j]: check on the 12 pair.
    let g12 = {
        let mut s = Quat::<Q>::zero();
        for i in 0..4 {
            for j in (i + 1)..4 {
                s = s.add(&k[i].0[1].comm(&k[j].0[2]));
                s = s.add(&k[i].0[2].comm(&k[j].0[1]));
            }
        }
        s.scale(&q(1, 2))
    };
    let cg_ok = cc.0[mask(&[1, 2])].add(&g12).is_zero();
    let bg_ok = b.0[mask(&[1, 2])].sub(&g12).is_zero();
    println!("second order: B_12 = Gamma_12 and C_12 = -Gamma_12: {} / {}",
        if bg_ok { "PASS" } else { "FAIL" }, if cg_ok { "PASS" } else { "FAIL" });
    ok &= cg_ok && bg_ok;
    println!("RESULT C_1234 nonzero at (U,V): {}; C_13 nonzero: {}; C_24 nonzero: {}",
        !cc.0[ALL].is_zero(), !cc.0[mask(&[1, 3])].is_zero(), !cc.0[mask(&[2, 4])].is_zero());

    // T2: links X (o->o'), Y (o'->o), V0 (loop at o), V1 (loop at o').
    // p1 = X V1 X^-1 V0^-1 (base o), p2 = Y V0 Y^-1 V1^-1 (base o').
    println!("-- T2 (2x1 torus) --");
    let x = Quat([q(1, 3), q(2, 3), q(0, 1), q(2, 3)]);
    let y = Quat([q(3, 7), q(2, 7), q(6, 7), q(0, 1)]);
    let v0 = u.clone();
    let v1 = v.clone();
    // pattern: A_1 = e1 on X, A_2 = e2 on V1, A_3 = 2 e1 on Y, A_4 = e2 on V0 and V1
    let e = |j: usize, s: i64| -> Quat<Q> {
        let mut cq = [qi(0), qi(0), qi(0), qi(0)];
        cq[j] = qi(s);
        Quat(cq)
    };
    let ax = lin(&[(1, e(1, 1)), (3, e(1, -1))]);
    let ay = lin(&[(3, e(1, 2)), (1, e(1, 1))]);
    let av0 = lin(&[(4, e(2, 1)), (2, e(2, -2))]);
    let av1 = lin(&[(2, e(2, 1)), (4, e(2, 1))]);
    let xt = const_tr(&x).mul(&ax.exp_nil());
    let yt = const_tr(&y).mul(&ay.exp_nil());
    let v0t = const_tr(&v0).mul(&av0.exp_nil());
    let v1t = const_tr(&v1).mul(&av1.exp_nil());
    let p1 = |xx: &TQ<Q>, yy: &TQ<Q>, a0: &TQ<Q>, a1: &TQ<Q>| {
        let _ = yy;
        xx.mul(a1).mul(&conj_tr(xx)).mul(&conj_tr(a0))
    };
    let p2 = |xx: &TQ<Q>, yy: &TQ<Q>, a0: &TQ<Q>, a1: &TQ<Q>| {
        let _ = xx;
        yy.mul(a0).mul(&conj_tr(yy)).mul(&conj_tr(a1))
    };
    let (cx, cy, c0, c1) = (const_tr(&x), const_tr(&y), const_tr(&v0), const_tr(&v1));
    let b_p1 = conj_tr(&p1(&cx, &cy, &c0, &c1)).mul(&p1(&xt, &yt, &v0t, &v1t)).log_unip(true);
    let b_p2 = conj_tr(&p2(&cx, &cy, &c0, &c1)).mul(&p2(&xt, &yt, &v0t, &v1t)).log_unip(true);
    let one_t = const_tr(&one);
    let b_p1_triv = conj_tr(&p1(&one_t, &one_t, &one_t, &one_t))
        .mul(&p1(&const_tr(&one).mul(&ax.exp_nil()), &const_tr(&one).mul(&ay.exp_nil()),
            &const_tr(&one).mul(&av0.exp_nil()), &const_tr(&one).mul(&av1.exp_nil())))
        .log_unip(true);
    println!("  B_p1,1234 = {}", qs(&b_p1.0[ALL]));
    println!("  B_p2,1234 = {}", qs(&b_p2.0[ALL]));
    println!("  B_p1,13 = {}", qs(&b_p1.0[mask(&[1, 3])]));
    println!("  at the trivial configuration B_p1,1234 = {}", qs(&b_p1_triv.0[ALL]));
    let t2_ok = b_p1_triv.0[ALL].is_zero();
    println!("RESULT T2: B_1234 nonzero at a generic configuration: {}; zero at U=1: {}",
        !b_p1.0[ALL].is_zero() || !b_p2.0[ALL].is_zero(), t2_ok);
    ok &= t2_ok;
    println!("gauge pointwise checks: {}", if ok { "PASS" } else { "FAIL" });
    ok
}

// ------------------------------------------------------------------ exact symbolic (T1)

/// Variables: W = V U V^-1 (vars 0..3) and V (vars 4..7); (U,V) -> (W,V) preserves Haar
/// measure. In these variables U_p = V^-1 W V W^-1, k1 = Ad(W) a, k2 = Ad(W V) c,
/// k3 = -Ad(W V) a, k4 = -Ad(V) c, each of degree at most two in each of W and V.
pub struct WV {
    pub w: Quat<Poly>,
    pub v: Quat<Poly>,
    pub up: Quat<Poly>,
    pub tau: Poly,
}

pub fn wv() -> WV {
    let qv = |s: usize| Quat([Poly::var(s), Poly::var(s + 1), Poly::var(s + 2), Poly::var(s + 3)]);
    let w = qv(0);
    let v = qv(4);
    let up = v.conj().mul(&w).mul(&v).mul(&w.conj());
    let tau = up.re();
    WV { w, v, up, tau }
}

pub fn lift(x: &TQ<Q>) -> TQ<Poly> {
    x.map(|qq| qq.map(|c| Poly::constant(c.clone())))
}

pub fn kappas_wv(s: &WV, a: &TQ<Poly>, c: &TQ<Poly>) -> [TQ<Poly>; 4] {
    let ad_p = |g: &Quat<Poly>, x: &TQ<Poly>| x.map(|y| if y.is_zero() { Quat::zero() } else { ad(g, y) });
    let wvp = s.w.mul(&s.v);
    [ad_p(&s.w, a), ad_p(&wvp, c), ad_p(&wvp, a).neg(), ad_p(&s.v, c).neg()]
}

pub struct SecondOrder {
    pub h2: Poly,
    pub xx: Poly,
    pub xg: Poly,
}

/// Second-order insertions for the single direction A = (a on U, c on V):
/// H2 = tau(U_p L^2) [times b], XX = tau(U_p L)^2 [times b^2],
/// XG = tau(U_p sum_{i<j}[k_i,k_j]) [times b]; the honest Ward identity is
/// <H2> + <XX> + <XG> = 0 and the identity assumed by the packet is <H2> + <XX> = 0.
pub fn second_order_wv(s: &WV, a: &Quat<Q>, c: &Quat<Q>) -> (SecondOrder, bool) {
    let at = lift(&lin(&[(1, a.clone()), (2, a.clone())]));
    let ct = lift(&lin(&[(1, c.clone()), (2, c.clone())]));
    let k = kappas_wv(s, &at, &ct);
    let l = sum4(&k);
    let (l1, l2) = (&l.0[1], &l.0[2]);
    let sym = l1.mul(l2).add(&l2.mul(l1)).scale(&q(1, 2));
    let h2 = s.up.mul(&sym).re();
    let x1 = s.up.mul(l1).re();
    let x2 = s.up.mul(l2).re();
    let xx = x1.mul(&x2);
    let mut g3 = Quat::<Poly>::zero();
    for i in 0..4 {
        for j in (i + 1)..4 {
            g3 = g3.add(&k[i].0[1].comm(&k[j].0[2]));
            g3 = g3.add(&k[i].0[2].comm(&k[j].0[1]));
        }
    }
    g3 = g3.scale(&q(1, 2));
    let xg = s.up.mul(&g3).re();
    // Algebraic check: the t1 t2 coefficient of tau(U_p e^k1 e^k2 e^k3 e^k4) is H2 + XG.
    let p = k[0].exp_nil().mul(&k[1].exp_nil()).mul(&k[2].exp_nil()).mul(&k[3].exp_nil());
    let d2s = s.up.mul(&p.0[3]).re();
    let alg_ok = d2s.sub(&h2.add(&xg)).is_zero();
    (SecondOrder { h2, xx, xg }, alg_ok)
}

pub fn second_order_exact(kmax: usize) -> bool {
    println!("== Gauge T1, second variation, exact (series in b) ==");
    let s = wv();
    let mut m = Moments::new(&[(0, 4), (4, 4)]);
    let taupow = powers(&s.tau, kmax);
    let mut ok = true;
    let tau_ser = gibbs_series_shifted(&s.tau, 0, &taupow, kmax, &mut m);
    println!("<tau(U_p)> = {}", ser_fmt(&tau_ser));
    let e = |j: usize| -> Quat<Q> {
        let mut c = [qi(0), qi(0), qi(0), qi(0)];
        if j > 0 {
            c[j] = qi(1);
        }
        Quat(c)
    };
    let cases: [(&str, Quat<Q>, Quat<Q>); 4] = [
        ("a=e1 on U, c=0", e(1), e(0)),
        ("a=0, c=e1 on V", e(0), e(1)),
        ("a=e1, c=e1", e(1), e(1)),
        ("a=e1, c=e2", e(1), e(2)),
    ];
    let mut defects = Vec::new();
    for (name, a, c) in cases.iter() {
        let (so, alg_ok) = second_order_wv(&s, a, c);
        let h2 = gibbs_series_shifted(&so.h2, 1, &taupow, kmax, &mut m);
        let xx = gibbs_series_shifted(&so.xx, 2, &taupow, kmax, &mut m);
        let xg = gibbs_series_shifted(&so.xg, 1, &taupow, kmax, &mut m);
        let assumed = ser_add(&h2, &xx);
        let honest = ser_add(&assumed, &xg);
        println!("case {}:", name);
        println!("  algebra D^2S = H2 + X(Gamma): {}", if alg_ok { "PASS" } else { "FAIL" });
        println!("  <H_2(L,L)>          = {}", ser_fmt(&h2));
        println!("  <X(L)^2>            = {}", ser_fmt(&xx));
        println!("  <X(sum[k_i,k_j])>   = {}", ser_fmt(&xg));
        println!("  assumed identity <H_2 + X^2> = {}", ser_fmt(&assumed));
        println!("  honest identity <H_2 + X^2 + X(sum[k_i,k_j])> = 0: {}",
            if ser_is_zero(&honest) { "PASS" } else { "FAIL" });
        ok &= alg_ok && ser_is_zero(&honest);
        defects.push(assumed);
    }
    // Invariant quadratic form: assumed(a,c) = lUU |a|^2 + lVV |c|^2 + lUV a.c
    let cross: Vec<Q> = defects[2]
        .iter()
        .zip(defects[0].iter().zip(defects[1].iter()))
        .map(|(x, (y, z))| x - y - z)
        .collect();
    let orth: Vec<Q> = defects[3]
        .iter()
        .zip(defects[0].iter().zip(defects[1].iter()))
        .map(|(x, (y, z))| x - y - z)
        .collect();
    println!("quadratic form of the assumed-identity defect: lUU = {}", ser_fmt(&defects[0]));
    println!("                                               lVV = {}", ser_fmt(&defects[1]));
    println!("                                               lUV = {}", ser_fmt(&cross));
    println!("  a.c = 0 case gives no cross term (gauge invariance of the form): {}",
        if ser_is_zero(&orth) { "PASS" } else { "FAIL" });
    ok &= ser_is_zero(&orth);
    println!("RESULT assumed second-variation identity fails on T1: {}", !ser_is_zero(&defects[0]));
    println!("gauge second-order exact checks: {}", if ok { "PASS" } else { "FAIL" });
    ok
}
