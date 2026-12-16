//! YM-R551r: exact rational controls for the audit of the finite-period correction (YM-R551-period)
//! and for the five-reading identities of the audit note. Standard library only.
//!
//! Build and run:  rustc -O -o controls controls.rs && ./controls
//!
//! Model. A positive transfer with top eigenvalue one and a band operator give, for integer delays
//! 0 <= s <= U (mesh a = t = 1),
//!     C(s) = K + sum_a f_a x_a^s + sum_a r_a x_a^(U-s),      0 < x_a < 1,  f_a, r_a >= 0,
//! where x_a = exp(-omega_a) runs over the positive energy differences, f_a is the forward weight and
//! r_a the reverse weight (equation (3) of the audited note). Every check below is an identity or an
//! inequality between rational numbers and is evaluated exactly; an overflow aborts the program.

use std::cmp::Ordering;

fn gcd(a: i128, b: i128) -> i128 {
    if b == 0 { a.abs() } else { gcd(b, a % b) }
}

#[derive(Clone, Copy, Debug)]
struct Q {
    n: i128,
    d: i128,
}

impl Q {
    fn new(n: i128, d: i128) -> Q {
        assert!(d != 0, "zero denominator");
        let g = gcd(n, d).max(1);
        let s = if d < 0 { -1 } else { 1 };
        Q { n: s * n / g, d: s * d / g }
    }
    fn int(n: i128) -> Q {
        Q { n, d: 1 }
    }
    fn add(self, o: Q) -> Q {
        let g = gcd(self.d, o.d).max(1);
        let l = self.d / g;
        Q::new(
            self.n.checked_mul(o.d / g).unwrap().checked_add(o.n.checked_mul(l).unwrap()).unwrap(),
            l.checked_mul(o.d).unwrap(),
        )
    }
    fn neg(self) -> Q {
        Q { n: -self.n, d: self.d }
    }
    fn sub(self, o: Q) -> Q {
        self.add(o.neg())
    }
    fn mul(self, o: Q) -> Q {
        let g1 = gcd(self.n, o.d).max(1);
        let g2 = gcd(o.n, self.d).max(1);
        Q::new(
            (self.n / g1).checked_mul(o.n / g2).unwrap(),
            (self.d / g2).checked_mul(o.d / g1).unwrap(),
        )
    }
    fn div(self, o: Q) -> Q {
        assert!(o.n != 0, "division by zero");
        self.mul(Q::new(o.d, o.n))
    }
    fn pow(self, e: u32) -> Q {
        let mut r = Q::int(1);
        for _ in 0..e {
            r = r.mul(self);
        }
        r
    }
    fn cmp(self, o: Q) -> Ordering {
        self.sub(o).n.cmp(&0)
    }
    fn eq(self, o: Q) -> bool {
        self.cmp(o) == Ordering::Equal
    }
    fn lt(self, o: Q) -> bool {
        self.cmp(o) == Ordering::Less
    }
    fn le(self, o: Q) -> bool {
        self.cmp(o) != Ordering::Greater
    }
    fn show(self) -> String {
        if self.d == 1 { format!("{}", self.n) } else { format!("{}/{}", self.n, self.d) }
    }
}

fn q(n: i128, d: i128) -> Q {
    Q::new(n, d)
}

/// r_n(x) = (x - x^n) / (1 - x^(n+1)) for integer n >= 1.
fn r(n: u32, x: Q) -> Q {
    x.sub(x.pow(n)).div(Q::int(1).sub(x.pow(n + 1)))
}

/// One atom: (x, forward weight, reverse weight).
#[derive(Clone)]
struct Model {
    k: Q,
    atoms: Vec<(Q, Q, Q)>,
    u_len: u32,
}

impl Model {
    fn c(&self, s: u32) -> Q {
        assert!(s <= self.u_len);
        let mut v = self.k;
        for &(x, f, rev) in &self.atoms {
            v = v.add(f.mul(x.pow(s))).add(rev.mul(x.pow(self.u_len - s)));
        }
        v
    }
    /// Fold D_V(s) = C(s) + C(V - s).
    fn fold(&self, v_len: u32, s: u32) -> Q {
        self.c(s).add(self.c(v_len - s))
    }
    /// g_n = C(d + n) - C(d + n + 1).
    fn g(&self, d: u32, n: u32) -> Q {
        self.c(d + n).sub(self.c(d + n + 1))
    }
    /// gamma_n = D_V(d + n) - D_V(d + n + 1).
    fn gamma(&self, v_len: u32, d: u32, n: u32) -> Q {
        self.fold(v_len, d + n).sub(self.fold(v_len, d + n + 1))
    }
}

/// Three-delay stencil -u y0 + (1 + u) y1 - y2.
fn stencil(u: Q, y: [Q; 3]) -> Q {
    u.neg().mul(y[0]).add(Q::int(1).add(u).mul(y[1])).sub(y[2])
}

/// Quadratic form sum_ij p_i p_j (h(i + j + 1) - u h(i + j)) of a polynomial p in the differences h.
fn form(p: &[Q], u: Q, h: &dyn Fn(u32) -> Q) -> Q {
    let mut v = Q::int(0);
    for (i, &pi) in p.iter().enumerate() {
        for (j, &pj) in p.iter().enumerate() {
            let n = (i + j) as u32;
            v = v.add(pi.mul(pj).mul(h(n + 1).sub(u.mul(h(n)))));
        }
    }
    v
}

fn poly(p: &[Q], x: Q) -> Q {
    p.iter().enumerate().fold(Q::int(0), |s, (i, &c)| s.add(c.mul(x.pow(i as u32))))
}

fn main() {
    let mut failed = 0usize;
    let mut check = |ok: bool, what: String| {
        println!("  [{}] {what}", if ok { "pass" } else { "FAIL" });
        if !ok {
            failed += 1;
        }
    };
    let half = q(1, 2);
    let x34 = q(3, 4);
    let x14 = q(1, 4);
    let one = Q::int(1);
    let zero = Q::int(0);

    println!("# YM-R551r exact controls");
    println!("\n## A. Controls of the audited note, reproduced (swap of two levels, x = 3/4, q = 1/2, d = 0)");
    // Z C(s) = x^(2+s) + x^(M-2-s) = x^2 [x^s + x^(U-s)], U = M - 4.
    for (m, want, zb) in [(6u32, [225i128, 216, 225], q(-27, 512)), (8, [3033, 2700, 2592], q(-117, 8192))] {
        let model = Model { k: zero, atoms: vec![(x34, x34.pow(2), x34.pow(2))], u_len: m - 4 };
        let unit = if m == 6 { 256 } else { 4096 };
        let got: Vec<Q> = (0..3).map(|s| model.c(s).mul(Q::int(unit))).collect();
        check((0..3).all(|i| got[i].eq(Q::int(want[i]))), format!("M = {m}: numerators {:?} in units 1/{unit}", want));
        let b = stencil(half, [model.c(0), model.c(1), model.c(2)]);
        check(b.eq(zb), format!("M = {m}: Z B_q = {} (raw sign negative)", b.show()));
    }
    let vac = x34.pow(2).mul(one.sub(x34)).mul(x34.sub(half));
    check(vac.eq(q(9, 256)), format!("vacuum defect x^2 (1-x)(x-q) = {}", vac.show()));
    {
        // M = 8: U = 4, n = 2, u = r_2(1/2) = 2/7; calibrated defect positive.
        let model = Model { k: zero, atoms: vec![(x34, x34.pow(2), x34.pow(2))], u_len: 4 };
        let u = r(2, half);
        let b = stencil(u, [model.c(0), model.c(1), model.c(2)]);
        check(u.eq(q(2, 7)) && b.eq(q(45, 14336)), format!("M = 8: u = {}, Z B_u = {} > 0", u.show(), b.show()));
    }
    {
        // Excited transitions with a gapped vacuum: Z C(s) = 4^-12 (x^(2+s) + x^(10-s)).
        let model = Model { k: zero, atoms: vec![(x34, x34.pow(2), x34.pow(2))], u_len: 8 };
        let b = stencil(half, [model.c(0), model.c(1), model.c(2)]);
        let bracket = b.div(q(9, 64));
        check(bracket.eq(q(4547, 32768)) && zero.lt(b), format!("excited-only: Z B_q 4^12 = (9/64) * {} > 0", bracket.show()));
    }
    {
        // Saturated late ratio: multiplicities 21 (x = 3/4) and 5 (x = 1/4), V = U = 6.
        let model = Model { k: zero, atoms: vec![(x34, Q::int(21), Q::int(21)), (x14, Q::int(5), Q::int(5))], u_len: 6 };
        let num: Vec<Q> = (0..4).map(|s| model.c(s).mul(Q::int(4096))).collect();
        let want = [121810i128, 90064, 76960, 73216];
        check((0..4).all(|i| num[i].eq(Q::int(want[i]))), format!("21:5 mixture numerators {:?}", want));
        let l: Vec<Q> = (0..3).map(|j| model.g(0, j)).collect();
        check(l[2].div(l[1]).eq(r(2, half)), format!("late ratio L2/L1 = {} = r_2(1/2)", l[2].div(l[1]).show()));
        check(l[1].div(l[0]).lt(r(4, half)), format!("early ratio L1/L0 = {} < r_4(1/2) = {}", l[1].div(l[0]).show(), r(4, half).show()));
    }

    println!("\n## B. New discriminators for (9): each allowance in E- and E+ is needed");
    {
        // Pure forward atom x = 4/5; d = 0, t = 1, V = 6 (n = 4), q = 1/2; any U >= V (take 12).
        let x = q(4, 5);
        let u = r(4, half);
        let model = Model { k: zero, atoms: vec![(x, one, zero)], u_len: 12 };
        let bu = stencil(u, [model.fold(6, 0), model.fold(6, 1), model.fold(6, 2)]);
        let bq = stencil(half, [model.c(0), model.c(1), model.c(2)]);
        let diff = bu.sub(bq);
        let coefficient_only = half.sub(u).mul(model.c(1)).neg();
        check(u.eq(q(14, 31)) && diff.eq(q(-41313, 968750)), format!("forward atom 4/5: B_u[D_V] - B_q[C] = {}", diff.show()));
        check(diff.lt(coefficient_only), format!("  below -(q-u) C(d+t) = {}: the C(0) term of E- cannot be dropped", coefficient_only.show()));
        // Exact pieces: coefficient change (q-u)(C(0)-C(1)) and the reversed forward kernel.
        let piece = half.sub(u).mul(model.c(0).sub(model.c(1))).sub(x.pow(4).mul(one.sub(x)).mul(one.sub(u.mul(x))));
        check(piece.eq(diff), "  equals (q-u)[C(d)-C(d+t)] - x^(V-d-2t)(1-x)(1-ux)".to_string());
    }
    {
        // Pure reverse atom x = 4/5; U = 12, V = 6.
        let x = q(4, 5);
        let u = r(4, half);
        let model = Model { k: zero, atoms: vec![(x, zero, one)], u_len: 12 };
        let bu = stencil(u, [model.fold(6, 0), model.fold(6, 1), model.fold(6, 2)]);
        let bq = stencil(half, [model.c(0), model.c(1), model.c(2)]);
        let diff = bu.sub(bq);
        let coefficient_only = half.sub(u).mul(model.c(0));
        check(diff.eq(q(131948544, 7568359375)), format!("reverse atom 4/5: B_u[D_V] - B_q[C] = {}", diff.show()));
        check(coefficient_only.lt(diff), format!("  above (q-u) C(d) = {}: the C(U) term of E+ cannot be dropped", coefficient_only.show()));
    }

    println!("\n## C. New discriminator for (12): an early calibrated pass does not give the late premise");
    {
        let model = Model { k: zero, atoms: vec![(x34, Q::int(5), Q::int(5)), (x14, one, one)], u_len: 6 };
        let l: Vec<Q> = (0..3).map(|j| model.g(0, j)).collect();
        let (early, late) = (l[1].div(l[0]), l[2].div(l[1]));
        check(early.eq(q(1488, 3487)) && early.le(r(4, half)), format!("5:1 mixture: early L1/L0 = {} <= r_4(1/2) = 14/31 (passes)", early.show()));
        check(late.eq(q(9, 31)) && r(2, half).lt(late), format!("5:1 mixture: late L2/L1 = {} > r_2(1/2) = 2/7 (fails)", late.show()));
    }

    println!("\n## D. Five readings: thermal decomposition of the translated form, and palindromic calibration");
    for (m, raw_want, cal_plus, cal_minus) in [
        (12u32, [q(4547, 2), Q::int(642), Q::int(-936)], q(138670, 31), q(2830, 31)),
        (10, [q(107, 2), Q::int(-78), Q::int(-216)], Q::int(70), q(10, 7)),
    ] {
        // Swap of two levels, x = 3/4: C(s) = x^s + x^(U-s), U = M - 4, in units 4^-U.
        let u_len = m - 4;
        let model = Model { k: zero, atoms: vec![(x34, one, one)], u_len };
        let unit = Q::int(4).pow(u_len);
        let g = |n: u32| model.g(0, n).mul(unit);
        let raw = [g(1).sub(half.mul(g(0))), g(2).sub(half.mul(g(1))), g(3).sub(half.mul(g(2)))];
        check((0..3).all(|i| raw[i].eq(raw_want[i])), format!("M = {m}: raw entries (m00, m01, m11) = ({}, {}, {})", raw[0].show(), raw[1].show(), raw[2].show()));
        // Decomposition: forward (x-q)(1-x) v v^T, reverse x^L4 (1-x)(1-qx) w w^T, v = (1,x), w = (x,1), L4 = U - 4.
        let fw = x34.sub(half).mul(one.sub(x34)).mul(unit);
        let rv = x34.pow(u_len - 4).mul(one.sub(x34)).mul(one.sub(half.mul(x34))).mul(unit);
        let dec = [fw.sub(rv.mul(x34.pow(2))), fw.mul(x34).sub(rv.mul(x34)), fw.mul(x34.pow(2)).sub(rv)];
        check((0..3).all(|i| dec[i].eq(raw[i])), format!("M = {m}: equals forward minus reverse rank-one parts"));
        let dir = |a: Q, b: Q| a.mul(a).mul(raw[0]).add(Q::int(2).mul(a).mul(b).mul(raw[1])).add(b.mul(b).mul(raw[2]));
        println!("      raw form in directions (1,1), (1,-1), (0,1): {}, {}, {}", dir(one, one).show(), dir(one, one.neg()).show(), dir(zero, one).show());
        // Palindromic calibration on the symmetric word (V = U, D = 2 C): n_1 = U - 4, u_1 = r_{n_1}(q).
        let n1 = u_len - 4;
        let u1 = r(n1, half);
        let plus = form(&[one, one], u1, &g);
        let minus = form(&[one, one.neg()], u1, &g);
        check(plus.eq(cal_plus) && minus.eq(cal_minus), format!("M = {m}: n_1 = {n1}, u_1 = {}; calibrated forms for 1+x and 1-x = {}, {} (both positive)", u1.show(), plus.show(), minus.show()));
        // Kernel prediction (1-x)(1-x^(n1+1)) p(x)^2 [r_n1(x) - r_n1(q)] with forward weight one.
        let kern = |p: &[Q]| one.sub(x34).mul(one.sub(x34.pow(n1 + 1))).mul(poly(p, x34).pow(2)).mul(r(n1, x34).sub(u1)).mul(unit);
        check(kern(&[one, one]).eq(plus) && kern(&[one, one.neg()]).eq(minus), format!("M = {m}: both equal the calibrated kernel"));
    }

    println!("\n## E. General exact test of the five-reading decomposition and of palindromic calibration");
    {
        // Five frequencies on both sides of q = 1/2, unequal forward and reverse weights, a constant K.
        let atoms = vec![
            (q(1, 5), q(3, 1), q(1, 2)),
            (q(1, 2), q(2, 1), q(5, 3)),
            (q(2, 3), q(1, 7), q(4, 1)),
            (q(4, 5), q(5, 2), q(1, 3)),
            (q(9, 10), q(1, 4), q(2, 5)),
        ];
        let u_len = 14u32;
        let model = Model { k: q(7, 3), atoms: atoms.clone(), u_len };
        let mut all = true;
        for d in 0..2u32 {
            // Raw translated form at threshold q against forward and reverse rank-one integrals.
            let l4 = u_len - d - 4;
            for z in [[one, zero], [zero, one], [one, one], [one, one.neg()], [q(3, 1), q(-4, 1)], [q(2, 1), q(5, 3)]] {
                let lhs = form(&z, half, &|n| model.g(d, n));
                let mut rhs = zero;
                for &(x, f, rev) in &atoms {
                    let fwd = x.pow(d).mul(one.sub(x)).mul(x.sub(half)).mul(z[0].add(z[1].mul(x)).pow(2)).mul(f);
                    let bwd = x.pow(l4).mul(one.sub(x)).mul(one.sub(half.mul(x))).mul(z[0].mul(x).add(z[1]).pow(2)).mul(rev);
                    rhs = rhs.add(fwd).sub(bwd);
                }
                all &= lhs.eq(rhs);
            }
        }
        check(all, "raw form = int (x-q)(z0+z1 x)^2 dnu+ - int (1-qx)(z0 x+z1)^2 dnu-, six directions, d = 0, 1".to_string());

        // Palindromic calibration on folds: p of degree k with x^k p(1/x) = +-p; n_k = V - 2d - 2 - 2k.
        let mut all = true;
        let mut signs = true;
        let polys: Vec<(Vec<Q>, u32)> = vec![
            (vec![one], 0),
            (vec![one, one], 1),
            (vec![one, one.neg()], 1),
            (vec![one, q(3, 1), one], 2),
            (vec![one, zero, one.neg()], 2),
        ];
        for v_len in [10u32, 12, 14] {
            for d in 0..2u32 {
                for (p, k) in &polys {
                    let nk = v_len - 2 * d - 2 - 2 * k;
                    if nk < 2 {
                        continue;
                    }
                    let u = r(nk, half);
                    let lhs = form(p, u, &|n| model.gamma(v_len, d, n));
                    let mut rhs = zero;
                    for &(x, f, rev) in &atoms {
                        let rho = f.add(x.pow(u_len - v_len).mul(rev));
                        let kern = x.pow(d).mul(one.sub(x)).mul(one.sub(x.pow(nk + 1))).mul(poly(p, x).pow(2)).mul(r(nk, x).sub(u));
                        rhs = rhs.add(kern.mul(rho));
                        // Threshold sign of each frequency (zero at x = q or at a root of p).
                        let s = kern.cmp(zero);
                        let expected = if poly(p, x).eq(zero) { Ordering::Equal } else { x.cmp(half) };
                        signs &= s == expected;
                    }
                    all &= lhs.eq(rhs);
                }
            }
        }
        check(all, "calibrated fold form = int e^(-d w)(1-x)(1-x^(n_k+1)) p^2 [r_(n_k)(x) - r_(n_k)(q)] d rho_V, five polynomials".to_string());
        check(signs, "every frequency contributes with the sign of x - q".to_string());

        // A non-palindromic direction with a root in (q, 1): the reversed arc gives a negative value for
        // every threshold u although the only frequency present, x = 3/4, is below the gap.
        let single = Model { k: zero, atoms: vec![(x34, one, one)], u_len: 8 };
        let mut negative = true;
        for un in 1..20i128 {
            let u = q(un, 20);
            negative &= form(&[q(3, 1), q(-4, 1)], u, &|n| single.gamma(8, 0, n)).lt(zero);
        }
        check(negative, "direction 3 - 4x on a single atom x = 3/4: fold form negative for u = 1/20, ..., 19/20".to_string());
    }

    println!("\n## F. Thermal form against the vacuum form of the same box (inequality (T) of the note)");
    {
        // Swap of two levels, x = 3/4, W = 2, d = 0, t = 1, five readings, M = 20, block length l = 8.
        // h_0 = x^2 (1-x)(x-q)(z0+z1 x)^2, h_1 = -x^-6 (1-x)(1-qx)(z0 x+z1)^2, weights 1/Z and x^20/Z.
        let m = 20u32;
        let zp = one.add(x34.pow(m));
        let zhalf = one.add(x34.pow(m / 2));
        let u = zp.sub(one);
        let exp_kappa = zhalf.mul(zhalf).div(zp);
        check(u.le(exp_kappa.sub(one)), format!("u = Z - 1 = x^20 <= e^kappa - 1 = {}", exp_kappa.sub(one).show()));
        let model = Model { k: zero, atoms: vec![(x34, x34.pow(2).div(zp), x34.pow(2).div(zp))], u_len: m - 4 };
        let mut all = true;
        for z in [[one, zero], [one, one], [one, one.neg()]] {
            let h0 = x34.pow(2).mul(one.sub(x34)).mul(x34.sub(half)).mul(z[0].add(z[1].mul(x34)).pow(2));
            let h1 = one.div(x34.pow(6)).mul(one.sub(x34)).mul(one.sub(half.mul(x34))).mul(z[0].mul(x34).add(z[1]).pow(2)).neg();
            let p = one.div(zp);
            let b = p.mul(h0).add(one.sub(p).mul(h1));
            let qq = p.mul(h0).mul(h0).add(one.sub(p).mul(h1).mul(h1));
            let direct = form(&z, half, &|n| model.g(0, n));
            all &= b.eq(direct);
            // Equality case of |B - B_vac|^2 <= u (Q - B^2) for two labels.
            all &= b.sub(h0).mul(b.sub(h0)).eq(u.mul(qq.sub(b.mul(b))));
        }
        check(all, "B = thermal five-reading form; (B - B_vac)^2 = u (Q - B^2) on two levels, three directions".to_string());
    }

    println!();
    if failed == 0 {
        println!("ALL CHECKS PASSED");
    } else {
        println!("A CHECK FAILED ({failed})");
    }
}
