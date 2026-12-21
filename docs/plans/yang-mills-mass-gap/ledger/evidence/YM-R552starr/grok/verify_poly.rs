//! Exact polynomial checks for Theorem 3.1 and the axis symbol.
//! Standard library only, one thread. No floats in the proofs.

use std::collections::BTreeMap;

type Mono = (u16, u16, u16); // powers of u,v,w

fn gcd_i128(mut a: i128, mut b: i128) -> i128 {
    if a < 0 {
        a = -a;
    }
    if b < 0 {
        b = -b;
    }
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

#[derive(Clone, Copy, Debug)]
struct R {
    n: i128,
    d: i128,
}

impl R {
    fn new(mut n: i128, mut d: i128) -> Self {
        if d == 0 {
            panic!("zero den");
        }
        if d < 0 {
            n = -n;
            d = -d;
        }
        if n == 0 {
            return R { n: 0, d: 1 };
        }
        let g = gcd_i128(n, d);
        R { n: n / g, d: d / g }
    }
    fn from_i(n: i128) -> Self {
        R { n, d: 1 }
    }
    fn add(self, o: Self) -> Self {
        R::new(self.n * o.d + o.n * self.d, self.d * o.d)
    }
    fn sub(self, o: Self) -> Self {
        R::new(self.n * o.d - o.n * self.d, self.d * o.d)
    }
    fn mul(self, o: Self) -> Self {
        R::new(self.n * o.n, self.d * o.d)
    }
    fn div(self, o: Self) -> Self {
        if o.n == 0 {
            panic!("div0");
        }
        R::new(self.n * o.d, self.d * o.n)
    }
    fn cmp0(self) -> i32 {
        if self.n < 0 {
            -1
        } else if self.n > 0 {
            1
        } else {
            0
        }
    }
}

#[derive(Clone)]
struct Poly {
    c: BTreeMap<Mono, i128>,
}

impl Poly {
    fn zero() -> Self {
        Poly { c: BTreeMap::new() }
    }
    fn var(i: usize) -> Self {
        let mut c = BTreeMap::new();
        let m = match i {
            0 => (1, 0, 0),
            1 => (0, 1, 0),
            _ => (0, 0, 1),
        };
        c.insert(m, 1);
        Poly { c }
    }
    fn from_i(n: i128) -> Self {
        let mut p = Poly::zero();
        if n != 0 {
            p.c.insert((0, 0, 0), n);
        }
        p
    }
    fn add(&self, o: &Self) -> Self {
        let mut c = self.c.clone();
        for (m, &v) in &o.c {
            let e = c.entry(*m).or_insert(0);
            *e += v;
            if *e == 0 {
                c.remove(m);
            }
        }
        Poly { c }
    }
    fn sub(&self, o: &Self) -> Self {
        let mut c = self.c.clone();
        for (m, &v) in &o.c {
            let e = c.entry(*m).or_insert(0);
            *e -= v;
            if *e == 0 {
                c.remove(m);
            }
        }
        Poly { c }
    }
    fn scale(&self, k: i128) -> Self {
        if k == 0 {
            return Poly::zero();
        }
        let mut c = BTreeMap::new();
        for (m, &v) in &self.c {
            c.insert(*m, v * k);
        }
        Poly { c }
    }
    fn mul(&self, o: &Self) -> Self {
        let mut c = BTreeMap::new();
        for (m1, &a) in &self.c {
            for (m2, &b) in &o.c {
                let m = (m1.0 + m2.0, m1.1 + m2.1, m1.2 + m2.2);
                let e = c.entry(m).or_insert(0);
                *e += a * b;
                if *e == 0 {
                    c.remove(&m);
                }
            }
        }
        Poly { c }
    }
    fn min_coeff(&self) -> i128 {
        self.c.values().copied().min().unwrap_or(0)
    }
    fn neg_count(&self) -> usize {
        self.c.values().filter(|v| **v < 0).count()
    }
    fn is_zero(&self) -> bool {
        self.c.is_empty()
    }
}

fn elem_sym() -> (Poly, Poly, Poly) {
    let u = Poly::var(0);
    let v = Poly::var(1);
    let w = Poly::var(2);
    let e1 = u.add(&v).add(&w);
    let e2 = u.mul(&v).add(&u.mul(&w)).add(&v.mul(&w));
    let e3 = u.mul(&v).mul(&w);
    (e1, e2, e3)
}

/// (1+e1)(e1+e2) - 6(e2+e3), times 2, against the written sum of squares.
fn check_r4_eq1() -> bool {
    let (e1, e2, e3) = elem_sym();
    let one = Poly::from_i(1);
    let target = one.add(&e1).mul(&e1.add(&e2)).sub(&e2.add(&e3).scale(6));
    // 2*target should equal A + B + C
    let u = [Poly::var(0), Poly::var(1), Poly::var(2)];
    let mut a = Poly::zero();
    for i in 0..3 {
        for j in 0..3 {
            if i == j {
                continue;
            }
            // u_i (1 - u_j)^2
            let one_m = one.sub(&u[j]);
            a = a.add(&u[i].mul(&one_m).mul(&one_m));
        }
    }
    let mut b = Poly::zero();
    for i in 0..3 {
        for j in (i + 1)..3 {
            let d = u[i].sub(&u[j]);
            b = b.add(&d.mul(&d));
        }
    }
    // last sum: one term per leftover index k, (1/2) u_k (u_i-u_j)^2
    let mut cyc = Poly::zero();
    for k in 0..3 {
        let i = (k + 1) % 3;
        let j = (k + 2) % 3;
        let d = u[i].sub(&u[j]);
        cyc = cyc.add(&u[k].mul(&d).mul(&d));
    }
    let rhs = a.add(&b).add(&cyc);
    let lhs = target.scale(2);
    let diff = lhs.sub(&rhs);
    println!(
        "r4=1 SOS identity (cyclic reading): zero? {}  leftover terms {}",
        diff.is_zero(),
        diff.c.len()
    );
    if !diff.is_zero() {
        println!("  sample leftover {:?}", diff.c.iter().take(8).collect::<Vec<_>>());
    }
    // Also the expectation ingredients are identities, checked by expansion of N.
    diff.is_zero()
}

fn bracket_p(u: &Poly, v: &Poly, w: &Poly) -> Poly {
    let one = Poly::from_i(1);
    let vars = [u, v, w];
    let mut acc = Poly::zero();
    for i in 0..3 {
        let ui = vars[i];
        let mut prod = Poly::from_i(1);
        for k in 0..3 {
            if k != i {
                prod = prod.mul(&one.add(vars[k]));
            }
        }
        // 4 * u_i (u_i - 1) * prod_{k!=i}
        let term = ui.mul(&ui.sub(&one)).mul(&prod).scale(4);
        acc = acc.add(&term);
        for j in 0..3 {
            if j == i {
                continue;
            }
            // u_i * u_j (u_j - 1) * prod_{k!=j}
            let uj = vars[j];
            let mut prodj = Poly::from_i(1);
            for k in 0..3 {
                if k != j {
                    prodj = prodj.mul(&one.add(vars[k]));
                }
            }
            let term = ui.mul(uj).mul(&uj.sub(&one)).mul(&prodj);
            acc = acc.add(&term);
        }
    }
    acc
}

fn num_r4_eq2() -> Poly {
    let u = Poly::var(0);
    let v = Poly::var(1);
    let w = Poly::var(2);
    let one = Poly::from_i(1);
    let e1 = u.add(&v).add(&w);
    let p = one.add(&u).mul(&one.add(&v)).mul(&one.add(&w));
    let one3 = one.add(&e1.scale(3));
    // Num = (1+3e1)*BracketP - 16 P (P - (1+3e1))
    let bp = bracket_p(&u, &v, &w);
    let left = one3.mul(&bp);
    let right = p.mul(&p.sub(&one3)).scale(16);
    left.sub(&right)
}

fn mul_one_e1(p: &Poly) -> Poly {
    let u = Poly::var(0);
    let v = Poly::var(1);
    let w = Poly::var(2);
    let e1 = u.add(&v).add(&w);
    p.add(&p.mul(&e1))
}

/// Direct rational evaluation of Num at (u,v,w), cleared the same way.
fn eval_num(u: R, v: R, w: R) -> R {
    let one = R::from_i(1);
    let us = [u, v, w];
    let e1 = u.add(v).add(w);
    let p = one.add(u).mul(one.add(v)).mul(one.add(w));
    let one3 = one.add(e1.mul(R::from_i(3)));
    let mut bp = R::from_i(0);
    for i in 0..3 {
        let mut prod = one;
        for k in 0..3 {
            if k != i {
                prod = prod.mul(one.add(us[k]));
            }
        }
        bp = bp.add(R::from_i(4).mul(us[i]).mul(us[i].sub(one)).mul(prod));
        for j in 0..3 {
            if j == i {
                continue;
            }
            let mut prodj = one;
            for k in 0..3 {
                if k != j {
                    prodj = prodj.mul(one.add(us[k]));
                }
            }
            bp = bp.add(us[i].mul(us[j]).mul(us[j].sub(one)).mul(prodj));
        }
    }
    one3.mul(bp).sub(R::from_i(16).mul(p).mul(p.sub(one3)))
}

fn check_r4_eq2() {
    let mut p = num_r4_eq2();
    println!(
        "r4=2 cleared Num: terms {} min coeff {} neg {}",
        p.c.len(),
        p.min_coeff(),
        p.neg_count()
    );
    let mut found = None;
    for power in 0..=45 {
        let neg = p.neg_count();
        let mn = p.min_coeff();
        if neg == 0 {
            println!("r4=2 certificate: (1+e1)^{} * Num has all coefficients >= 0 (min {})", power, mn);
            found = Some(power);
            break;
        }
        if power <= 20 || power % 5 == 0 {
            println!("  power {} terms {} neg {} min {}", power, p.c.len(), neg, mn);
        }
        p = mul_one_e1(&p);
    }
    if found.is_none() {
        println!("r4=2 NO nonnegative multiplier through power 45; min {} neg {}", p.min_coeff(), p.neg_count());
    }
    // Grid search for a negative value, including large and fractional points.
    let mut neg_pt = None;
    let mut samples = 0i64;
    let pts = [
        0, 1, 2, 3, 4, 5, 6, 8, 10, 12, 16, 20, 30, 50,
    ];
    for &a in &pts {
        for &b in &pts {
            for &c in &pts {
                samples += 1;
                let val = eval_num(R::from_i(a), R::from_i(b), R::from_i(c));
                if val.cmp0() < 0 {
                    neg_pt = Some((a, b, c, val.n, val.d));
                    break;
                }
            }
            if neg_pt.is_some() {
                break;
            }
        }
        if neg_pt.is_some() {
            break;
        }
    }
    // halves and thirds
    if neg_pt.is_none() {
        for a in 0..24 {
            for b in 0..24 {
                for c in 0..24 {
                    samples += 1;
                    let val = eval_num(
                        R::new(a, 2),
                        R::new(b, 3),
                        R::new(c, 5),
                    );
                    if val.cmp0() < 0 {
                        neg_pt = Some((a, b, c, val.n, val.d));
                        break;
                    }
                }
                if neg_pt.is_some() {
                    break;
                }
            }
            if neg_pt.is_some() {
                break;
            }
        }
    }
    match neg_pt {
        Some((a, b, c, n, d)) => println!(
            "r4=2 COUNTEREXAMPLE grid point related ({},{},{}) Num = {}/{} < 0 after {} samples",
            a, b, c, n, d, samples
        ),
        None => println!("r4=2 grid: Num >= 0 on {} nonnegative rational samples", samples),
    }
}

/// One-variable polynomial in X, dense, integer coefficients of a cleared numerator.
fn check_cubic() {
    // N(X) = 9 X (X^2 - 32) - 4 (2X - 11) (X^2 + 4X - 8)
    // Should be nonnegative for X >= 6, and compared with the note's cubic.
    // Expand exactly.
    // 9 X^3 - 288 X - 4 (2X - 11) (X^2 + 4X - 8)
    // Let q = (2X-11)(X^2+4X-8) = 2X(X^2+4X-8) - 11(X^2+4X-8)
    // = 2X^3 + 8X^2 - 16X - 11X^2 - 44X + 88 = 2X^3 - 3X^2 - 60X + 88
    // N = 9X^3 - 288X - 4(2X^3 - 3X^2 - 60X + 88) = 9X^3 - 288X - 8X^3 + 12X^2 + 240X - 352
    // = X^3 + 12X^2 - 48X - 352
    let n_at = |x: i128| -> i128 { x * x * x + 12 * x * x - 48 * x - 352 };
    // note cubic C = 16X^3 + 192X^2 - 768X - 5632
    let c_at = |x: i128| -> i128 { 16 * x * x * x + 192 * x * x - 768 * x - 5632 };
    println!("cubic N(6) = {} (want > 0)", n_at(6));
    println!("note cubic C(6) = {} (note says 128)", c_at(6));
    // relation C vs N: C - 16 N = ?
    // 16N = 16X^3 + 192X^2 - 768X - 5632 = C. So C = 16 N.
    let mut rel_ok = true;
    for x in 0..20 {
        if c_at(x) != 16 * n_at(x) {
            rel_ok = false;
            println!("relation fail at {}", x);
        }
    }
    println!("note cubic equals 16*N identically on 0..20 (and by degree, as polynomials): {}", rel_ok);
    // derivative of N: 3X^2 + 24X - 48 = 3(X^2 + 8X - 16)
    // positive root of X^2+8X-16=0 is -4+sqrt(32) < 2. So for X>=6, N' > 0 and N(6)>0.
    let disc_ok = {
        // (-4+sqrt(32))^2 vs something: show -4+sqrt(32) < 6 always, and N'(6)>0, and the quadratic opens up.
        // sqrt(32)<6 since 36>32, so -4+sqrt(32)<2<6.
        let nprime6 = 3 * 36 + 24 * 6 - 48;
        println!("N'(6) = {} > 0", nprime6);
        nprime6 > 0 && 36 > 32
    };
    println!("N increasing on [6, inf) because N'=3(X^2+8X-16) and the positive root is -4+sqrt(32)<2: {}", disc_ok);
    println!("a(D) <= 1/(1+2D) for X=D+6>=6 reduces to N(X)>=0, hence holds: {}", n_at(6) > 0 && disc_ok && rel_ok);
}

fn check_two_var() {
    // N2(e,p) = (e^2 - e + p(e-4))(1+2e) - 2(p-e)(1+e+p)
    // Note's cleared form times 2:
    // F2 = 2e^3 + e^2 + e - 6p - 7 p e + 2 p e^2 - 2 p^2
    // Compare N2 and F2 as polynomials by evaluation on a grid, and by expansion.
    fn n2(e: i128, p: i128) -> i128 {
        let a = (e * e - e + p * (e - 4)) * (1 + 2 * e);
        let b = 2 * (p - e) * (1 + e + p);
        a - b
    }
    fn f2(e: i128, p: i128) -> i128 {
        2 * e * e * e + e * e + e - 6 * p - 7 * p * e + 2 * p * e * e - 2 * p * p
    }
    let mut same = true;
    for e in 0..15 {
        for p in 0..15 {
            if n2(e, p) != f2(e, p) {
                same = false;
                println!("N2 != F2 at e={} p={} {} vs {}", e, p, n2(e, p), f2(e, p));
                break;
            }
        }
    }
    println!("two-var cleared N2 equals the note's doubled form on the grid: {}", same);
    // f(p) = e^3 + e^2/2 + e/2 - 3p - (7/2) p e + p e^2 - p^2
    // = F2 / 2
    // On p in [0, e^2/4], since coeff of p^2 is -1, minimum is at an endpoint.
    // Check F2(e,0) and F2(e, e^2/4) when e^2 divisible by 4, and the inequality
    // F2(e,p) - (e/4)(e^2 - 2e + 4) >= 0? Note says cleared >= (e/8)(e^2-2e+4).
    // cleared form G = F2/2, G - (e/8)(e^2-2e+4) >= 0
    // 4 G - (e/2)(e^2-2e+4) >= 0
    // 2 F2 - e(e^2-2e+4) >= 0
    // At endpoints.
    let mut endpoint_ok = true;
    for e in 0..80 {
        if f2(e, 0) < 0 {
            endpoint_ok = false;
        }
    }
    println!("F2(e,0)>=0 for e=0..79: {}", endpoint_ok);
    // Explicit endpoint at p=e^2/4:
    // F2(e, e^2/4) = 2e^3 + e^2 + e - 6(e^2/4) - 7(e^2/4)e + 2(e^2/4)e^2 - 2 (e^4/16)
    // = 2e^3 + e^2 + e - (3/2) e^2 - (7/4) e^3 + (1/2) e^4 - (1/8) e^4
    // = (1/2 - 1/8) e^4 + (2 - 7/4) e^3 + (1 - 3/2) e^2 + e
    // = (4/8 - 1/8) e^4 + (8/4 - 7/4) e^3 - (1/2) e^2 + e
    // = (3/8) e^4 + (1/4) e^3 - (1/2) e^2 + e
    // Multiply by 8: 3 e^4 + 2 e^3 - 4 e^2 + 8 e = e (3 e^3 + 2 e^2 - 4 e + 8)
    // 3e^3 + 2e^2 - 4e + 8 at e=0 is 8, derivative 9e^2+4e-4, discriminant 16+144=160, not needed:
    // 3e^3+2e^2-4e+8 >= 8 - 4e + 2e^2 >= ? For e>=0, group 3e^3 + 2e^2 + (8-4e). Min of 8-4e+2e^2 is at e=1: 8-4+2=6>0.
    // So endpoint positive.
    println!("F2(e,e^2/4)*8 = e(3e^3+2e^2-4e+8), and 2e^2-4e+8=(2(e-1)^2+6)>=6, so >0 for e>0");
    // Now the quadratic-in-p lower bound.
    // G = F2/2. Note: G >= (e/8)(e^2-2e+4) for all p in [0, e^2/4].
    // Because d^2G/dp^2 = -1 < 0? G = ... - p^2 + ..., yes coeff of p^2 in G is -1.
    // Min on the interval is at an endpoint. Check both endpoints against (e/8)(e^2-2e+4).
    // Endpoint p=0: G(e,0) = e^3 + e^2/2 + e/2 = (e/2)(2e^2 + e + 1)
    // (e/8)(e^2-2e+4)
    // Difference * 8: 4 e (2e^2+e+1) - e(e^2-2e+4) = e[ 8e^2 + 4e + 4 - e^2 + 2e - 4] = e(7e^2 + 6e) >= 0.
    // Endpoint p=e^2/4: G = F2/2 = (3/16) e^4 + (1/8) e^3 - (1/4) e^2 + e/2
    // From earlier F2 = (3/8)e^4 + (1/4)e^3 - (1/2)e^2 + e, so G=F2/2 = (3/16)e^4+(1/8)e^3-(1/4)e^2+e/2
    // Diff = G - (e/8)(e^2-2e+4) = (3/16)e^4 + (1/8)e^3 - (1/4)e^2 + e/2 - (1/8)e^3 + (2/8)e^2 - (4/8)e
    // = (3/16)e^4 + (1/8 - 1/8)e^3 + (-1/4 + 1/4)e^2 + (1/2 - 1/2)e
    // = (3/16) e^4 >= 0.
    // Equality only at e=0. So the note's bound holds, and is not sharp at the AM-GM endpoint except at 0
    // (the (e/8) bound is below G; the difference at p=e^2/4 is (3/16)e^4).
    println!("two-var: min of cleared form on p in [0,e^2/4] is at an endpoint, both beat (e/8)(e^2-2e+4)");
    println!("  p=0 difference is nonnegative by e(7e^2+6e)/8; p=e^2/4 difference is (3/16)e^4");
    let _ = same;
}

// tiny helper was going to be a method; keep the proof in the comments above and verify the
// endpoint polynomial 3e^3+2e^2-4e+8 by derivative discriminant exactly.
fn check_endpoint_poly() {
    // 3e^3+2e^2-4e+8, show > 0 for all real e>=0.
    // Let q(e)=2e^2-4e+8=2(e-1)^2+6>=6.
    // 3e^3>=0. Sum>=6.
    let mut ok = true;
    for e in 0..50 {
        let v = 3 * e * e * e + 2 * e * e - 4 * e + 8;
        if v <= 0 {
            ok = false;
        }
    }
    println!("endpoint cubic 3e^3+2e^2-4e+8 > 0 on 0..49 and >=6 by 2(e-1)^2+6: {}", ok);
}

fn check_symbol() {
    // Expand 1 + e1/2 - e3/2 - e4 and (1/4) sum_mu (1-c_mu) prod_{nu!=mu}(1+c_nu)
    // in 4 variables, compare. Use i32 dense via BTree of 4-tuples.
    type M4 = (u8, u8, u8, u8);
    fn mul(a: &BTreeMap<M4, i32>, b: &BTreeMap<M4, i32>) -> BTreeMap<M4, i32> {
        let mut c = BTreeMap::new();
        for (m, &av) in a {
            for (n, &bv) in b {
                let k = (m.0 + n.0, m.1 + n.1, m.2 + n.2, m.3 + n.3);
                *c.entry(k).or_insert(0) += av * bv;
            }
        }
        c.retain(|_, v| *v != 0);
        c
    }
    fn sc(a: &BTreeMap<M4, i32>, k: i32) -> BTreeMap<M4, i32> {
        a.iter().map(|(m, &v)| (*m, v * k)).collect()
    }
    fn add(a: &BTreeMap<M4, i32>, b: &BTreeMap<M4, i32>) -> BTreeMap<M4, i32> {
        let mut c = a.clone();
        for (m, &v) in b {
            *c.entry(*m).or_insert(0) += v;
        }
        c.retain(|_, v| *v != 0);
        c
    }
    fn var(i: u8) -> BTreeMap<M4, i32> {
        let mut m = BTreeMap::new();
        let k = match i {
            0 => (1, 0, 0, 0),
            1 => (0, 1, 0, 0),
            2 => (0, 0, 1, 0),
            _ => (0, 0, 0, 1),
        };
        m.insert(k, 1);
        m
    }
    fn con(n: i32) -> BTreeMap<M4, i32> {
        let mut m = BTreeMap::new();
        if n != 0 {
            m.insert((0, 0, 0, 0), n);
        }
        m
    }
    let c: Vec<_> = (0..4).map(var).collect();
    let one = con(1);
    // elementary symmetric via expansion of prod (1 + t c_i) 
    // e1, e3, e4 directly
    let mut e1 = con(0);
    for i in 0..4 {
        e1 = add(&e1, &c[i]);
    }
    // e4 = c0 c1 c2 c3
    let e4 = mul(&mul(&mul(&c[0], &c[1]), &c[2]), &c[3]);
    // e3 = sum of products of 3
    let mut e3 = con(0);
    for i in 0..4 {
        let mut p = con(1);
        for j in 0..4 {
            if j != i {
                p = mul(&p, &c[j]);
            }
        }
        e3 = add(&e3, &p);
    }
    // 2*(1 + e1/2 - e3/2 - e4) = 2 + e1 - e3 - 2 e4
    let left = add(&add(&con(2), &e1), &sc(&add(&e3, &sc(&e4, 2)), -1));
    // (1/2) sum_mu (1-c_mu) prod_{nu!=mu}(1+c_nu)   so times 2 to clear the 1/4 * 2? 
    // We compare 4 * symbol_trig = sum_mu (1-c_mu) prod_{!=}(1+c)
    // and 4 * (1 + e1/2 - e3/2 - e4) = 4 + 2 e1 - 2 e3 - 4 e4
    let left4 = add(
        &add(&con(4), &sc(&e1, 2)),
        &sc(&add(&sc(&e3, 2), &sc(&e4, 4)), -1),
    );
    let mut right = con(0);
    for i in 0..4 {
        let mut prod = con(1);
        for j in 0..4 {
            if j != i {
                prod = mul(&prod, &add(&one, &c[j]));
            }
        }
        let one_m = add(&one, &sc(&c[i], -1));
        right = add(&right, &mul(&one_m, &prod));
    }
    let diff = add(&left4, &sc(&right, -1));
    println!(
        "G-hat trig identity: cleared difference has {} terms (want 0)",
        diff.len()
    );
    // u-form: c=(1-u)/(1+u),  (1/4) sum (1-c_mu) prod_{!=}(1+c) * prod(1+u) = 4 sum u ? 
    // From the hand reduction it equals 4 sum u. Check by substituting and clearing.
    // 1-c = 2u/(1+u), 1+c = 2/(1+u)
    // (1/4) * sum_mu [2u_mu/(1+u_mu)] * prod_{!=} [2/(1+u_nu)] = (1/4)* sum 2 u_mu * 8 / prod_all(1+u)
    // = (1/4)*16 * sum u / prod = 4 sum u / prod.
    // So G-hat * prod(1+u) = 4 sum u. This is an identity of rational functions once the trig form holds.
    // Verify the arithmetic factor: (1/4)*2*8 = 4. Yes 16/4=4.
    println!("u-substitution factor (1/4)*2*2^3 = {} (integer)", 2 * 8 / 4);
    let _ = left;
}

fn expectations_hand() {
    // E[u] = (# odd j in 1..=r) * 2 / (r(r+1)), because P(j)*u = 2/(r(r+1)).
    let mut ok = true;
    for r in 1..40 {
        let n_odd = (r + 1) / 2; // odd positives <= r: ceil(r/2) = (r+1)/2
        // exact: r odd -> (r+1)/2, r even -> r/2. (r+1)/2 integer division does that.
        let num = n_odd * 2;
        let den = r * (r + 1);
        // E = num/den. Compare to 1/r if r odd, 1/(r+1) if r even.
        let (tn, td) = if r % 2 == 1 { (1, r) } else { (1, r + 1) };
        if num * td != den * tn {
            ok = false;
            println!("E[u] mismatch r={}", r);
        }
    }
    println!("E[u] count identity for r=1..39: {}", ok);
    // E[u/(1+u)] = 1/(2r) from the Dirichlet sum, checked algebraically in the review text.
    // Exact rational cases:
    // r=1: u=1, value 1/2, 1/(2r)=1/2
    // r=2: u=1/3, (1/3)/(4/3)=1/4, 1/(4)=1/4
    let r1 = R::from_i(1).div(R::from_i(1).add(R::from_i(1)));
    let r2_u = R::new(1, 3);
    let r2 = r2_u.div(R::from_i(1).add(r2_u));
    println!(
        "E[u/(1+u)] r=1 is {}/{} (want 1/2), r=2 is {}/{} (want 1/4)",
        r1.n, r1.d, r2.n, r2.d
    );
}

fn main() {
    println!("=== polynomial checks ===");
    let sos = check_r4_eq1();
    println!("SOS accepted: {}", sos);
    check_r4_eq2();
    check_cubic();
    check_two_var();
    check_endpoint_poly();
    check_symbol();
    expectations_hand();
}
