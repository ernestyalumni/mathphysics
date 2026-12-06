// Independent checks for the review of YM-R70.
//
// Exact parts (BigRational, no floating point):
//   1. Two-time insertion (1) with k = 0, resolved into its four P/Q pieces, on an
//      8-state Walsh model whose field A = chi_1 + chi_2 has non-constant square.
//      Three independent routes: derivative recursion of the product, transfer
//      dynamic program over the total field, and the Walsh spectral formula.
//   2. The bounds 0 <= R_{n,k} <= |A|^2 E_n and the remainder bound (2).
//   3. The author's four-state control recomputed by the field dynamic program.
//   4. Two further positive transfers: a two-state model (curvature always
//      negative) and the four-state Potts transfer a I + (1-a) J/4 (curvature
//      changes sign in t at fixed a).
//   5. Signs of kappa''(lambda) at finite couplings (exact at rational e^lambda).
//   6. The power-series identity behind u_n in (3).
// Floating-point parts (labeled as such in the output):
//   7. Identity (4) at a finite endpoint by Simpson quadrature.
//   8. The Bessel-ratio bound I_{k+1}/I_k < exp(-asinh((k+1/2)/beta)).
//   9. The sign-averaging bound (5) by complete enumeration on the side-2 three-torus.
//  10. Non-asymptotic size of the window implied by (2), (3), (5) and the delta bound.

use num_bigint::BigInt;
use num_rational::BigRational;
use num_traits::{One, Signed, ToPrimitive, Zero};
use std::collections::BTreeMap;

type Q = BigRational;
type Mat = Vec<Vec<Q>>;

fn qi(n: i64) -> Q {
    Q::from_integer(BigInt::from(n))
}
fn qf(n: i64, d: i64) -> Q {
    Q::new(BigInt::from(n), BigInt::from(d))
}
fn zeros(d: usize) -> Mat {
    vec![vec![Q::zero(); d]; d]
}
fn ident(d: usize) -> Mat {
    let mut m = zeros(d);
    for (i, row) in m.iter_mut().enumerate() {
        row[i] = Q::one();
    }
    m
}
fn mul(a: &Mat, b: &Mat) -> Mat {
    let d = a.len();
    let mut c = zeros(d);
    for i in 0..d {
        for k in 0..d {
            if a[i][k].is_zero() {
                continue;
            }
            for j in 0..d {
                c[i][j] += &a[i][k] * &b[k][j];
            }
        }
    }
    c
}
fn add(a: &Mat, b: &Mat) -> Mat {
    a.iter().zip(b).map(|(r, s)| r.iter().zip(s).map(|(x, y)| x + y).collect()).collect()
}
fn sub(a: &Mat, b: &Mat) -> Mat {
    a.iter().zip(b).map(|(r, s)| r.iter().zip(s).map(|(x, y)| x - y).collect()).collect()
}
fn scal(c: &Q, a: &Mat) -> Mat {
    a.iter().map(|r| r.iter().map(|x| c * x).collect()).collect()
}
fn tr(a: &Mat) -> Q {
    (0..a.len()).fold(Q::zero(), |s, i| s + &a[i][i])
}
fn mpow(a: &Mat, n: usize) -> Mat {
    let mut r = ident(a.len());
    for _ in 0..n {
        r = mul(&r, a);
    }
    r
}
fn diag(v: &[i64]) -> Mat {
    let mut m = zeros(v.len());
    for (i, x) in v.iter().enumerate() {
        m[i][i] = qi(*x);
    }
    m
}
fn qpow(x: &Q, n: usize) -> Q {
    (0..n).fold(Q::one(), |p, _| p * x)
}
fn chi(m: usize, x: usize) -> i64 {
    if (m & x).count_ones() % 2 == 0 {
        1
    } else {
        -1
    }
}
fn sign(x: &Q) -> &'static str {
    if x.is_positive() {
        "+"
    } else if x.is_negative() {
        "-"
    } else {
        "0"
    }
}
fn f(x: &Q) -> f64 {
    x.to_f64().expect("finite rational")
}

/// Walsh model on (Z/2)^d: K_{xy} = 2^{-d} sum_m lam_m chi_m(x xor y), field A = diag(a).
struct Model {
    name: String,
    lam: Vec<Q>,
    a: Vec<i64>,
    k: Mat,
}

impl Model {
    fn new(name: &str, lam: Vec<Q>, a: Vec<i64>) -> Model {
        let dim = lam.len();
        assert!(dim.is_power_of_two() && a.len() == dim && lam[0] == Q::one());
        let k: Mat = (0..dim)
            .map(|x| {
                (0..dim)
                    .map(|y| {
                        (0..dim).fold(Q::zero(), |s, m| s + &lam[m] * qi(chi(m, x ^ y)))
                            / qi(dim as i64)
                    })
                    .collect()
            })
            .collect();
        Model { name: name.to_string(), lam, a, k }
    }
    fn dim(&self) -> usize {
        self.lam.len()
    }
    /// Walsh coefficients of the field: a(x) = sum_m ahat_m chi_m(x).
    fn ahat(&self) -> Vec<Q> {
        let d = self.dim();
        (0..d)
            .map(|m| (0..d).fold(Q::zero(), |s, x| s + qi(self.a[x] * chi(m, x))) / qi(d as i64))
            .collect()
    }
    fn norm_a_sq(&self) -> Q {
        let m = self.a.iter().map(|x| x.abs()).max().unwrap();
        qi(m * m)
    }
    fn excited_trace(&self, n: usize) -> Q {
        self.lam[1..].iter().fold(Q::zero(), |s, l| s + qpow(l, n))
    }
    fn min_entry(&self) -> Q {
        self.k.iter().flatten().min().unwrap().clone()
    }
}

/// (Z, Z', Z'') at lambda = 0 for Z(lambda) = Tr[(e^{lambda A} K)^n], by differentiating the product.
fn derivs(m: &Model, n: usize) -> (Q, Q, Q) {
    let d = m.dim();
    let a = diag(&m.a);
    let a2 = diag(&m.a.iter().map(|x| x * x).collect::<Vec<_>>());
    let w = m.k.clone();
    let w1 = mul(&a, &m.k);
    let w2 = mul(&a2, &m.k);
    let (mut v, mut v1, mut v2) = (ident(d), zeros(d), zeros(d));
    for _ in 0..n {
        let nv2 = add(&add(&mul(&v2, &w), &scal(&qi(2), &mul(&v1, &w1))), &mul(&v, &w2));
        let nv1 = add(&mul(&v1, &w), &mul(&v, &w1));
        v = mul(&v, &w);
        v1 = nv1;
        v2 = nv2;
    }
    (tr(&v), tr(&v1), tr(&v2))
}

/// Periodic path weights of Tr[(D K)^n] collected by total field f = sum_s a(x_s).
fn field_poly(m: &Model, n: usize) -> BTreeMap<i64, Q> {
    let d = m.dim();
    let mut out: BTreeMap<i64, Q> = BTreeMap::new();
    for i in 0..d {
        let mut cur: Vec<BTreeMap<i64, Q>> = vec![BTreeMap::new(); d];
        cur[i].insert(0, Q::one());
        for _ in 0..n {
            let mut nxt: Vec<BTreeMap<i64, Q>> = vec![BTreeMap::new(); d];
            for j in 0..d {
                for (fv, w) in &cur[j] {
                    for l in 0..d {
                        *nxt[l].entry(fv + m.a[j]).or_insert_with(Q::zero) += w * &m.k[j][l];
                    }
                }
            }
            cur = nxt;
        }
        for (fv, w) in &cur[i] {
            *out.entry(*fv).or_insert_with(Q::zero) += w;
        }
    }
    out
}

/// (log Z)'' with respect to lambda at e^lambda = x: the variance of the total field.
fn log_second(p: &BTreeMap<i64, Q>, x: &Q) -> Q {
    let (mut m0, mut m1, mut m2) = (Q::zero(), Q::zero(), Q::zero());
    for (fv, w) in p {
        let wx = w * x.pow(*fv as i32);
        m1 += &wx * qi(*fv);
        m2 += &wx * qi(fv * fv);
        m0 += wx;
    }
    &m2 / &m0 - (&m1 / &m0) * (&m1 / &m0)
}

fn log_z_f64(p: &BTreeMap<i64, Q>, lambda: f64) -> f64 {
    p.iter().map(|(fv, w)| f(w) * (lambda * *fv as f64).exp()).sum::<f64>().ln()
}
fn log_second_f64(p: &BTreeMap<i64, Q>, lambda: f64) -> f64 {
    let (mut m0, mut m1, mut m2) = (0.0, 0.0, 0.0);
    for (fv, w) in p {
        let wx = f(w) * (lambda * *fv as f64).exp();
        let fv = *fv as f64;
        m0 += wx;
        m1 += wx * fv;
        m2 += wx * fv * fv;
    }
    m2 / m0 - (m1 / m0).powi(2)
}

/// D_n from (1): n [C H_n + sum_k R_{n,k}] / (1 + E_n), with R from the Walsh spectral formula.
/// Also checks every P/Q piece of every two-time insertion against the matrix traces.
fn check_formula_one(m: &Model, n: usize, verbose: bool) -> Q {
    let d = m.dim();
    let ah = m.ahat();
    assert!(ah[0].is_zero(), "<Omega, A Omega> must vanish");
    let c = ah[1..].iter().fold(Q::zero(), |s, x| s + x * x);
    let hs: Vec<&Q> = (1..d).filter(|&j| !ah[j].is_zero()).map(|j| &m.lam[j]).collect();
    let h = hs[0].clone();
    assert!(hs.iter().all(|x| **x == h), "A Omega must be a K-eigenvector");
    let a = diag(&m.a);
    let p = scal(&qf(1, d as i64), &vec![vec![Q::one(); d]; d]);
    let qm = sub(&ident(d), &p);
    let mut kpow: Vec<Mat> = vec![ident(d)];
    for j in 1..=n {
        let next = mul(&kpow[j - 1], &m.k);
        kpow.push(next);
    }
    let kq = |j: usize| if j == 0 { qm.clone() } else { sub(&kpow[j], &p) };
    let r_spec = |nn: usize, k: usize| {
        let mut s = Q::zero();
        for i in 1..d {
            for j in 1..d {
                let x = &ah[i ^ j];
                if !x.is_zero() {
                    s += qpow(&m.lam[i], nn - k) * qpow(&m.lam[j], k) * x * x;
                }
            }
        }
        s
    };
    let e_n = m.excited_trace(n);
    let mut sum_r = Q::zero();
    let mut h_n = Q::zero();
    let mut direct = Q::zero();
    for k in 0..n {
        let apap = tr(&mul(&mul(&a, &p), &mul(&a, &p)));
        let apaq = tr(&mul(&mul(&a, &p), &mul(&a, &kq(n - k))));
        let aqap = tr(&mul(&mul(&a, &kq(k)), &mul(&a, &p)));
        let aqaq = tr(&mul(&mul(&a, &kq(k)), &mul(&a, &kq(n - k))));
        let full = tr(&mul(&mul(&a, &mpow(&m.k, k)), &mul(&a, &kpow[n - k])));
        let r = r_spec(n, k);
        assert!(apap.is_zero());
        assert_eq!(apaq, &c * qpow(&h, n - k), "vacuum-to-excited piece, n={n} k={k}");
        assert_eq!(aqap, &c * qpow(&h, k), "excited-to-vacuum piece, n={n} k={k}");
        assert_eq!(aqaq, r, "excited-excited piece, n={n} k={k}");
        assert_eq!(&apap + &apaq + &aqap + &aqaq, full);
        assert!(!r.is_negative() && r <= m.norm_a_sq() * &e_n, "0 <= R <= |A|^2 E_n");
        if verbose && n == 4 {
            println!(
                "  n=4 k={k}: Tr[APAP]=0  Tr[APA K_Q^{}]={}  Tr[A K_Q^{k} APA]={}  R_4,{k}={}",
                n - k,
                apaq,
                aqap,
                r
            );
        }
        direct += full;
        sum_r += r;
        h_n += qpow(&h, k) + qpow(&h, n - k);
    }
    // k = 0 bookkeeping: (A^2)_Q differs from (A_Q)^2 by the rank-one term C h^n.
    let a2q = mul(&mul(&qm, &mul(&a, &a)), &qm);
    assert_eq!(tr(&mul(&a2q, &kq(n))) - r_spec(n, 0), &c * qpow(&h, n));
    let closed = (Q::one() + &h) * (Q::one() - qpow(&h, n)) / (Q::one() - &h);
    assert_eq!(h_n, closed);
    let (z, z1, z2) = derivs(m, n);
    assert!(z1.is_zero());
    assert_eq!(z, Q::one() + &e_n);
    assert_eq!(z2, qi(n as i64) * &direct);
    assert_eq!(z2, qi(n as i64) * (&c * &h_n + &sum_r));
    let poly = field_poly(m, n);
    let s2 = poly.iter().fold(Q::zero(), |s, (fv, w)| s + w * qi(fv * fv));
    let s0 = poly.values().fold(Q::zero(), |s, w| s + w);
    assert_eq!(s0, z);
    assert_eq!(s2, z2);
    &z2 / &z
}

/// kappa''(0) = 2 D_t - D_{2t}, and the check of the remainder bound (2).
fn kappa2_and_bound(m: &Model, t: usize) -> (Q, Q, Q) {
    let ah = m.ahat();
    let c = ah[1..].iter().fold(Q::zero(), |s, x| s + x * x);
    let h = (1..m.dim()).find(|&j| !ah[j].is_zero()).map(|j| m.lam[j].clone()).unwrap();
    let dt = check_formula_one(m, t, false);
    let d2t = check_formula_one(m, 2 * t, false);
    let k2 = qi(2) * dt - d2t;
    let hinf = (Q::one() + &h) / (Q::one() - &h);
    let tt = qi(t as i64);
    let explicit = -qi(2) * &tt * &c * &hinf * qpow(&h, t) * (Q::one() - qpow(&h, t));
    let et = m.excited_trace(t);
    let e2t = m.excited_trace(2 * t);
    let a2 = m.norm_a_sq();
    let bound = qi(2) * &tt * &et / (Q::one() + &et) * (&c * &hinf + &tt * &a2)
        + qi(2) * &tt * &e2t / (Q::one() + &e2t) * (&c * &hinf + qi(2) * &tt * &a2);
    let err = &k2 - &explicit;
    assert!(err.abs() <= bound, "remainder bound (2) fails for {} t={t}", m.name);
    (k2, explicit, bound)
}

fn kappa2_at(m: &Model, t: usize, x: &Q) -> Q {
    qi(2) * log_second(&field_poly(m, t), x) - log_second(&field_poly(m, 2 * t), x)
}

fn walsh_chi1(dim: usize) -> Vec<i64> {
    (0..dim).map(|x| chi(1, x)).collect()
}

fn section_identity() {
    println!("== 1. Identity (1) with k=0, piecewise, general field (8 states, A = chi_1 + chi_2)");
    let lam = vec![qi(1), qf(1, 4), qf(1, 4), qf(1, 10), qf(1, 8), qf(1, 12), qf(1, 9), qf(1, 20)];
    let a: Vec<i64> = (0..8).map(|x| chi(1, x) + chi(2, x)).collect();
    let m = Model::new("walsh8", lam, a.clone());
    println!("  A = {:?}; A^2 non-constant; min kernel entry = {}", a, m.min_entry());
    for n in 1..=8 {
        let dn = check_formula_one(&m, n, n == 4);
        println!("  n={n}: D_n = {} (all pieces, derivative recursion, field DP agree)", dn);
    }
    for t in 1..=5 {
        let (k2, ex, b) = kappa2_and_bound(&m, t);
        println!(
            "  t={t}: kappa''(0) = {:.12e}  explicit = {:.12e}  |remainder| <= {:.6e}  [exact check passed]",
            f(&k2),
            f(&ex),
            f(&b)
        );
    }
}

fn section_author() {
    println!("== 3. Author's four-state control, recomputed by the field dynamic program");
    for (bn, bd) in [(1, 16), (1, 2)] {
        let b = qf(bn, bd);
        let m = Model::new("author", vec![qi(1), qf(1, 4), b.clone(), b.clone()], walsh_chi1(4));
        print!("  b={bn}/{bd} (min entry {}):", m.min_entry());
        for t in 1..=12 {
            let k2 = kappa2_at(&m, t, &qi(1));
            if t == 4 {
                println!();
                println!("    t=4 exact: {}", k2);
                print!("   ");
            }
            print!(" t{t}:{}", sign(&k2));
            let (k2b, _, _) = kappa2_and_bound(&m, t);
            assert_eq!(k2, k2b);
        }
        println!();
    }
}

fn section_two_state() {
    println!("== 4a. Two-state transfer [[(1+h)/2,(1-h)/2],[(1-h)/2,(1+h)/2]], A = diag(1,-1)");
    for (hn, hd) in [(1, 10), (1, 2), (9, 10), (99, 100)] {
        let h = qf(hn, hd);
        let m = Model::new("two", vec![qi(1), h.clone()], walsh_chi1(2));
        let hinf = (Q::one() + &h) / (Q::one() - &h);
        let mut signs = String::new();
        for t in 1..=16 {
            let (k2, _, _) = kappa2_and_bound(&m, t);
            let th = |n: usize| (Q::one() - qpow(&h, n)) / (Q::one() + qpow(&h, n));
            let closed = qi(2 * t as i64) * &hinf * (th(t) - th(2 * t));
            assert_eq!(k2, closed);
            assert!(k2.is_negative());
            signs.push_str(sign(&k2));
        }
        println!("  h={hn}/{hd}: signs t=1..16: {signs}  (= 2t H_inf [tanh(t g) - tanh(2t g)], h = e^(-2g))");
    }
}

fn section_potts() {
    println!("== 4b. Four-state Potts transfer K = a I + (1-a) J/4, A = chi_1 (eigenvalues 1,a,a,a)");
    for (an, ad) in [(1, 4), (1, 2), (3, 4)] {
        let a = qf(an, ad);
        let m = Model::new("potts", vec![qi(1), a.clone(), a.clone(), a.clone()], walsh_chi1(4));
        let hinf = (Q::one() + &a) / (Q::one() - &a);
        let mut signs = String::new();
        let mut first_pos = 0;
        for t in 1..=20 {
            let (k2, _, _) = kappa2_and_bound(&m, t);
            let dn = |n: usize| {
                let nn = qi(n as i64);
                &nn * (&hinf * (Q::one() - qpow(&a, n)) + qi(2) * &nn * qpow(&a, n))
                    / (Q::one() + qi(3) * qpow(&a, n))
            };
            assert_eq!(k2, qi(2) * dn(t) - dn(2 * t));
            if k2.is_positive() && first_pos == 0 {
                first_pos = t;
            }
            signs.push_str(sign(&k2));
            if t == 2 || t == 8 {
                println!("    a={an}/{ad} t={t}: kappa''(0) = {}", k2);
            }
        }
        println!("  a={an}/{ad}: min entry {}; signs t=1..20: {signs}; first positive t = {first_pos}", m.min_entry());
    }
}

fn section_finite_coupling() {
    println!("== 5. Sign of kappa''(lambda) at finite coupling, exact at rational x = e^lambda");
    let xs = [qi(1), qf(17, 16), qf(9, 8), qf(5, 4), qf(3, 2), qi(2), qi(3), qi(5), qi(10), qi(100)];
    let cases: Vec<(String, Model, usize)> = vec![
        ("Potts a=1/2".to_string(), Model::new("p", vec![qi(1), qf(1, 2), qf(1, 2), qf(1, 2)], walsh_chi1(4)), 2),
        ("Potts a=1/2".to_string(), Model::new("p", vec![qi(1), qf(1, 2), qf(1, 2), qf(1, 2)], walsh_chi1(4)), 8),
        ("author b=1/16".to_string(), Model::new("a", vec![qi(1), qf(1, 4), qf(1, 16), qf(1, 16)], walsh_chi1(4)), 4),
        ("author b=1/2".to_string(), Model::new("a", vec![qi(1), qf(1, 4), qf(1, 2), qf(1, 2)], walsh_chi1(4)), 4),
        ("two-state h=1/2".to_string(), Model::new("t", vec![qi(1), qf(1, 2)], walsh_chi1(2)), 4),
    ];
    let mut cases = cases;
    cases.push((
        "Potts a=1/2".to_string(),
        Model::new("p", vec![qi(1), qf(1, 2), qf(1, 2), qf(1, 2)], walsh_chi1(4)),
        6,
    ));
    let z_at = |p: &BTreeMap<i64, Q>, x: &Q| p.iter().fold(Q::zero(), |s, (fv, w)| s + w * x.pow(*fv as i32));
    for (name, m, t) in cases {
        let pt = field_poly(&m, t);
        let p2t = field_poly(&m, 2 * t);
        let mut line = format!("  {name} t={t}: kappa''(lambda):");
        let mut cost = String::from("    sign of kappa(lambda)-kappa(0), exact (Z_t(x)^2 Z_2t(1) vs Z_t(1)^2 Z_2t(x)):");
        let (zt1, z2t1) = (z_at(&pt, &qi(1)), z_at(&p2t, &qi(1)));
        for x in &xs {
            let k2 = qi(2) * log_second(&pt, x) - log_second(&p2t, x);
            line.push_str(&format!(" [x={x}: {} {:.3e}]", sign(&k2), f(&k2)));
            let ztx = z_at(&pt, x);
            let d = &ztx * &ztx * &z2t1 - &zt1 * &zt1 * z_at(&p2t, x);
            cost.push_str(&format!(" x={x}:{}", sign(&d)));
        }
        println!("{line}");
        println!("{cost}");
    }
}

fn section_endpoint_identity() {
    println!("== 7. Identity (4) at finite endpoints, Simpson quadrature (floating point)");
    let models = vec![
        ("Potts a=1/2", Model::new("p", vec![qi(1), qf(1, 2), qf(1, 2), qf(1, 2)], walsh_chi1(4))),
        ("author b=1/2", Model::new("a", vec![qi(1), qf(1, 4), qf(1, 2), qf(1, 2)], walsh_chi1(4))),
    ];
    for (name, m) in models {
        for t in [2usize, 4, 8] {
            let pt = field_poly(&m, t);
            let p2t = field_poly(&m, 2 * t);
            let kappa = |l: f64| 2.0 * log_z_f64(&pt, l) - log_z_f64(&p2t, l);
            let k2 = |l: f64| 2.0 * log_second_f64(&pt, l) - log_second_f64(&p2t, l);
            for big in [0.5f64, 1.0, 2.0, 4.0] {
                let nsteps = 20000;
                let hstep = big / nsteps as f64;
                let mut s = 0.0;
                for i in 0..=nsteps {
                    let l = i as f64 * hstep;
                    let wgt = if i == 0 || i == nsteps { 1.0 } else if i % 2 == 1 { 4.0 } else { 2.0 };
                    s += wgt * (big - l) * k2(l);
                }
                let integral = s * hstep / 3.0;
                let lhs = kappa(big) - kappa(0.0);
                let odd = kappa(big) - kappa(-big);
                println!(
                    "  {name} t={t} Lambda={big}: kappa(L)-kappa(0) = {:+.15e}  integral = {:+.15e}  diff = {:.1e}  kappa(L)-kappa(-L) = {:.1e}",
                    lhs,
                    integral,
                    (lhs - integral).abs(),
                    odd.abs()
                );
            }
        }
    }
}

fn section_series() {
    println!("== 6. Exact power-series identity (1-x)^3 sum_(m>=0) (m+1)^2 x^m = 1 + x (coefficients 0..200)");
    for mm in 0..=200i64 {
        let coef = |j: i64| if j < 0 { 0 } else { (j + 1) * (j + 1) };
        let c = coef(mm) - 3 * coef(mm - 1) + 3 * coef(mm - 2) - coef(mm - 3);
        assert_eq!(c, if mm <= 1 { 1 } else { 0 });
    }
    println!("  passed");
}

fn bessel_ratio(k: usize, beta: f64) -> f64 {
    // r_k = I_{k+1}/I_k by the backward recurrence r_j = 1 / (2(j+1)/beta + r_{j+1}).
    let top = k + 400 + (4.0 * beta) as usize;
    let mut r = 0.0f64;
    for j in (k..=top).rev() {
        r = 1.0 / (2.0 * (j as f64 + 1.0) / beta + r);
    }
    r
}

fn section_bessel() {
    println!("== 8. Bessel-ratio bound I_(k+1)/I_k < exp(-asinh((k+1/2)/beta)) (floating point)");
    let mut worst: f64 = 0.0;
    let mut worst_at = (0usize, 0.0f64);
    for &beta in &[0.01, 0.1, 0.5, 1.0, 1.5, 2.0, 3.0, 5.0, 10.0, 20.0, 50.0, 100.0, 300.0, 1000.0] {
        for k in 1..=80usize {
            let r = bessel_ratio(k, beta);
            let bound = (-((k as f64 + 0.5) / beta).asinh()).exp();
            assert!(r < bound, "ratio bound fails at k={k} beta={beta}");
            let q = r / bound;
            if q > worst {
                worst = q;
                worst_at = (k, beta);
            }
        }
    }
    println!(
        "  passed on the grid; largest ratio r_k/bound = {:.9} at k={}, beta={}",
        worst, worst_at.0, worst_at.1
    );
    for &beta in &[1.0, 10.0, 100.0] {
        let r1 = bessel_ratio(1, beta);
        let b1 = (-(1.5 / beta).asinh()).exp();
        println!("  beta={beta}: r_1 = {:.12}  exp(-asinh(3/(2 beta))) = {:.12}", r1, b1);
    }
}

fn section_finner() {
    println!("== 9. Sign-averaging bound (5) on the side-2 three-torus, all 2^24 sign fields (floating point)");
    let site_shift = |s: usize, j: usize| s ^ (1 << j);
    let link = |s: usize, j: usize| 3 * s + j;
    let mut masks: Vec<u32> = Vec::new();
    for s in 0..8 {
        for j in 0..3 {
            for k in (j + 1)..3 {
                let ls = [link(s, j), link(site_shift(s, j), k), link(site_shift(s, k), j), link(s, k)];
                let mut mask = 0u32;
                for l in ls {
                    mask |= 1 << l;
                }
                assert_eq!(mask.count_ones(), 4);
                masks.push(mask);
            }
        }
    }
    for l in 0..24 {
        assert_eq!(masks.iter().filter(|m| *m & (1 << l) != 0).count(), 4, "each link in four squares");
    }
    let fsq = masks.len() as f64;
    let n = 3.0f64;
    let mut state: u64 = 0x9E3779B97F4A7C15;
    let mut rnd = || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state >> 11) as f64 / (1u64 << 53) as f64
    };
    let random_c: Vec<f64> = (0..24).map(|_| n * (2.0 * rnd() - 1.0)).collect();
    let extreme_c: Vec<f64> = vec![n; 24];
    let lambdas = [0.02f64, 0.05, 0.1, 0.2];
    for (label, c) in [("random |c_p|<=3", &random_c), ("all c_p = n = 3", &extreme_c)] {
        let mut acc = vec![0.0f64; lambdas.len()];
        for s in 0u32..(1 << 24) {
            let mut x = 0.0;
            for (p, mask) in masks.iter().enumerate() {
                if (s & mask).count_ones() % 2 == 0 {
                    x += c[p];
                } else {
                    x -= c[p];
                }
            }
            for (i, l) in lambdas.iter().enumerate() {
                acc[i] += (l * x).exp();
            }
        }
        for (i, l) in lambdas.iter().enumerate() {
            let mean = acc[i] / (1u64 << 24) as f64;
            let mid: f64 = c.iter().map(|cp| (4.0 * l * cp).cosh().powf(0.25)).product();
            let top = (2.0 * l * l * fsq * n * n).exp();
            assert!(mean >= 1.0 - 1e-12 && mean <= mid * (1.0 + 1e-12) && mid <= top * (1.0 + 1e-12));
            println!(
                "  {label}, lambda={l}: E_s = {:.10}  prod cosh^(1/4) = {:.10}  exp(2 l^2 F n^2) = {:.6}  log ratio = {:.3}",
                mean,
                mid,
                top,
                mean.ln() / mid.ln()
            );
        }
    }
}

fn section_window() {
    println!("== 10. Non-asymptotic consequences of (2), (3), (5) at beta = c_b log t (floating point)");
    println!("  columns: c_b t beta |kappa''(0)| bound, kappa(0) bound, delta bound, s_max(plain (5)), s_max(improved), lambda_max = s_max/(t sqrt F), lambda_max/beta");
    let seed = 1.0f64 / 45.0;
    for &cb in &[0.5f64, 1.0, 2.0] {
        for &t in &[10.0f64, 30.0, 100.0, 1000.0, 1.0e4, 1.0e6] {
            let beta = cb * t.ln();
            let alpha = (1.5 / beta).asinh();
            let ff = 3.0 * (2.0 * t).powi(3);
            let u = |nn: f64| -> f64 {
                let x = (-nn * alpha).exp();
                (1..400).map(|m| ((m + 1) * (m + 1)) as f64 * x.powi(m)).sum()
            };
            let e = |nn: f64| -> f64 { (ff * u(nn).ln_1p()).exp_m1() };
            let (et, e2t) = (e(t), e(2.0 * t));
            // E/(1+E) without inf/inf when the trace bound overflows (then the bound is vacuous).
            let frac = |x: f64| if x.is_finite() { x / (1.0 + x) } else { 1.0 };
            let h = (-4.0 * alpha).exp();
            let hinf = (1.0 + h) / (1.0 - h);
            let c = ff / 4.0;
            let k2b = 2.0 * t * c * hinf * h.powf(t)
                + 2.0 * t * frac(et) * (c * hinf + t * ff * ff)
                + 2.0 * t * frac(e2t) * (c * hinf + 2.0 * t * ff * ff);
            let k0 = 2.0 * et.ln_1p();
            let delta = hinf / (4.0 * t) + ff * et;
            let room = seed - k0;
            let (s_plain, s_impr) = if room <= 0.0 {
                (0.0, 0.0)
            } else {
                let sp = (room / 4.0).sqrt();
                // largest s with 2 log(1 + sqrt2 s sqrt(delta) e^{4 s^2}) <= room, by bisection
                let g = |s: f64| 2.0 * (2f64.sqrt() * s * delta.sqrt() * (4.0 * s * s).exp()).ln_1p() - room;
                let (mut lo, mut hi) = (0.0f64, 10.0f64);
                for _ in 0..200 {
                    let mid = 0.5 * (lo + hi);
                    if g(mid) <= 0.0 {
                        lo = mid;
                    } else {
                        hi = mid;
                    }
                }
                (sp, lo)
            };
            let smax = s_plain.max(s_impr);
            let lmax = smax / (t * ff.sqrt());
            println!(
                "  {cb} {t:.0e} {beta:.3} {k2b:.3e} {k0:.3e} {delta:.3e} {s_plain:.4} {s_impr:.4} {lmax:.3e} {:.3e}",
                lmax / beta
            );
        }
    }
}

fn main() {
    section_identity();
    println!("== 2. Remainder bound (2) and 0 <= R <= |A|^2 E_n: asserted in every case of sections 1, 3, 4");
    section_author();
    section_two_state();
    section_potts();
    section_finite_coupling();
    section_series();
    section_endpoint_identity();
    section_bessel();
    section_finner();
    section_window();
    println!("ALL ASSERTIONS PASSED");
}
