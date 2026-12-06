//! Corner twists on T1: the source family on which changes of link variables act
//! configuration-independently.
//!
//! Twisted plaquette tau(U M1 V M2 U^-1 M3 V^-1 M0), one insertion M_c = exp(A_c) at each
//! corner. Link ends: 0 = U-, 1 = U+, 2 = V-, 3 = V+ (source end -, target end +).
//! Corner c sits between the link end where the path arrives ("in") and the link end
//! where it leaves ("out"):
//!   c0 (after V^-1): in V-, out U-;  c1 (after U): in U+, out V-;
//!   c2 (after V):    in V+, out U+;  c3 (after U^-1): in U-, out V+.
//! The substitution U_old = e^{-p_U-} U_new e^{p_U+}, V_old = e^{-p_V-} V_new e^{p_V+}
//! (Haar invariant) maps M_c to e^{p_in} M_c e^{-p_out}: exactly N1's edge rule with
//! "vertices" = link ends and "edges" = corners. Hence W(dp) = W(B) with
//! (dp)_c = p_out - p_in and B_c = log(e^{p_in} e^{p_out - p_in} e^{-p_out}).
use crate::alg::{mask, Quat, ALL, TR};
use crate::chars;
use crate::engine::twisted_ratio;
use crate::field::{q, qi, ser_fmt, ser_is_zero, Ring, Q};
use crate::gauge::{lift, TQ};
use crate::poly::{Moments, Poly};

pub const CORNERS: [(usize, usize); 4] = [(2, 0), (1, 2), (3, 1), (0, 3)];

fn energy(m: &[TQ<Q>; 4]) -> TR<Poly> {
    let qv = |s: usize| Quat([Poly::var(s), Poly::var(s + 1), Poly::var(s + 2), Poly::var(s + 3)]);
    let u = TR::constant(qv(0));
    let v = TR::constant(qv(4));
    let ub = TR::constant(qv(0).conj());
    let vb = TR::constant(qv(4).conj());
    let p = u
        .mul(&lift(&m[1]))
        .mul(&v)
        .mul(&lift(&m[2]))
        .mul(&ub)
        .mul(&lift(&m[3]))
        .mul(&vb)
        .mul(&lift(&m[0]));
    p.map(|x| x.re())
}

fn w_of(twist: &[TQ<Q>; 4], k: usize, m: &mut Moments) -> Vec<Vec<Q>> {
    let mats: [TQ<Q>; 4] = std::array::from_fn(|c| twist[c].exp_nil());
    twisted_ratio(&energy(&mats), k, m)
}

fn d2w(y: &[Quat<Q>; 4], yp: &[Quat<Q>; 4], k: usize, m: &mut Moments) -> Vec<Q> {
    let tw: [TQ<Q>; 4] = std::array::from_fn(|c| TR::linear(&[(1, y[c].clone()), (2, yp[c].clone())]));
    w_of(&tw, k, m)[mask(&[1, 2])].clone()
}

fn unit(j: usize, s: &Q) -> Quat<Q> {
    let mut c = [qi(0), qi(0), qi(0), qi(0)];
    c[j] = s.clone();
    Quat(c)
}

pub fn run() -> bool {
    println!("== Corner twists on T1 (valid source family): N1 structure ==");
    let k = 4;
    let mut m = Moments::new(&[(0, 4), (4, 4)]);
    let mut ok = true;
    // link-end functions (values on U-, U+, V-, V+), generator pattern (e1, e2, e1, e2)
    let phi: [[Q; 4]; 4] = [
        [qi(1), qi(2), qi(-1), qi(3)],
        [qi(2), qi(-1), qi(1), qi(0)],
        [qi(-1), qi(1), qi(2), q(1, 2)],
        [qi(1), qi(0), qi(-2), qi(1)],
    ];
    let g = [1usize, 2, 1, 2];
    let pot = |end: usize| -> TQ<Q> {
        TR::linear(&[
            (1, unit(g[0], &phi[0][end])),
            (2, unit(g[1], &phi[1][end])),
            (3, unit(g[2], &phi[2][end])),
            (4, unit(g[3], &phi[3][end])),
        ])
    };
    let mut lin: Vec<TQ<Q>> = Vec::new();
    let mut bf: Vec<TQ<Q>> = Vec::new();
    for (inn, out) in CORNERS.iter() {
        let (pi, po) = (pot(*inn), pot(*out));
        let d = po.sub(&pi);
        let prod = pi.exp_nil().mul(&d.exp_nil()).mul(&po.neg().exp_nil());
        lin.push(d);
        bf.push(prod.log_unip(true));
    }
    let lin: [TQ<Q>; 4] = std::array::from_fn(|c| lin[c].clone());
    let bf: [TQ<Q>; 4] = std::array::from_fn(|c| bf[c].clone());
    // (2.11), (2.12) analogues
    let mut ok11 = true;
    let mut ok12 = true;
    for (ci, (inn, out)) in CORNERS.iter().enumerate() {
        for r in 1..=4 {
            ok11 &= bf[ci].0[mask(&[r])].is_zero();
        }
        for r in 1..=4 {
            for s in (r + 1)..=4 {
                let er = unit(g[r - 1], &qi(1));
                let es = unit(g[s - 1], &qi(1));
                let sv = (&phi[r - 1][*inn] * &phi[s - 1][*out] - &phi[s - 1][*inn] * &phi[r - 1][*out]) * q(1, 2);
                let expect = er.comm(&es).scale(&sv);
                ok11 &= bf[ci].0[mask(&[r, s])].sub(&expect).is_zero();
            }
        }
        ok12 &= bf[ci].0[ALL].is_zero();
    }
    println!("corner (2.11): DB = 0, D_rs B_c = S(p_r,p_s)_c [g_r,g_s]: {}", if ok11 { "PASS" } else { "FAIL" });
    println!("corner (2.12): D_1234 B_c = 0 at every corner: {}", if ok12 { "PASS" } else { "FAIL" });
    ok &= ok11 && ok12;
    let t = std::time::Instant::now();
    let w_lin = w_of(&lin, k, &mut m);
    let w_b = w_of(&bf, k, &mut m);
    let ok10 = (0..16).all(|s| w_lin[s] == w_b[s]);
    println!("corner (2.10): W(dp) = W(B), all 16 coefficients through b^{}: {}  [{:.1}s]", k, if ok10 { "PASS" } else { "FAIL" }, t.elapsed().as_secs_f64());
    println!("  D^4 W(dp) = {}", ser_fmt(&w_lin[ALL]));
    ok &= ok10;
    let field = |s: usize| -> [Quat<Q>; 4] { std::array::from_fn(|c| bf[c].0[s].clone()) };
    let p1 = d2w(&field(mask(&[1, 2])), &field(mask(&[3, 4])), k, &mut m);
    let p2 = d2w(&field(mask(&[1, 4])), &field(mask(&[2, 3])), k, &mut m);
    let rhs: Vec<Q> = p1.iter().zip(p2.iter()).map(|(x, y)| x + y).collect();
    let ok14 = rhs == w_lin[ALL];
    println!("corner (2.14): D^4 W = D^2W(B_12,B_34) + D^2W(B_14,B_23): {}", if ok14 { "PASS" } else { "FAIL" });
    println!("  pairing 12|34 = {}", ser_fmt(&p1));
    println!("  pairing 14|23 = {}", ser_fmt(&p2));
    ok &= ok14;
    // abelian identity and gradient invariance
    let dp1: [Quat<Q>; 4] = std::array::from_fn(|ci| {
        let (inn, out) = CORNERS[ci];
        unit(1, &(&phi[0][out] - &phi[0][inn]))
    });
    let ab = d2w(&dp1, &dp1, k, &mut m);
    println!("corner Lemma 2.1 display: D^2W((dp)e1,(dp)e1) = 0: {}", if ser_is_zero(&ab) { "PASS" } else { "FAIL" });
    let dp3: [Quat<Q>; 4] = std::array::from_fn(|ci| {
        let (inn, out) = CORNERS[ci];
        unit(3, &(&phi[1][out] - &phi[1][inn]))
    });
    let base: [Quat<Q>; 4] = std::array::from_fn(|ci| if ci == 0 { unit(3, &qi(1)) } else { Quat::zero() });
    let gi = d2w(&base, &dp3, k, &mut m);
    println!("corner gradient invariance R(h, dp) = 0: {}", if ser_is_zero(&gi) { "PASS" } else { "FAIL" });
    ok &= ser_is_zero(&ab) && ser_is_zero(&gi);
    // base-corner twist = plaquette twist: D^2W(e3, e3) = -r1(b) (character expansion)
    let resp = d2w(&base, &base, k, &mut m);
    let r1 = chars::response_series(&chars::t1_series(1, k), &chars::t1_series(2, k));
    let agree = resp.iter().zip(r1.iter()).all(|(x, y)| (x + y).is_zero());
    println!("base-corner response D^2W(e3,e3) = {}", ser_fmt(&resp));
    println!("  equals -r1(b) from the character expansion: {}", if agree { "PASS" } else { "FAIL" });
    // moving the twist to another corner of the same 4-cycle changes nothing (one class):
    let other: [Quat<Q>; 4] = std::array::from_fn(|ci| if ci == 2 { unit(3, &qi(1)) } else { Quat::zero() });
    let resp2 = d2w(&other, &other, k, &mut m);
    let cross = d2w(&base, &other, k, &mut m);
    println!("corner-2 twist response D^2W = {}; cross D^2W(c0,c2) = {}", ser_fmt(&resp2), ser_fmt(&cross));
    ok &= agree;
    println!("corner model checks: {}", if ok { "PASS" } else { "FAIL" });
    ok
}
