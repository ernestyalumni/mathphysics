//! YM-R84cr: independent check of the constants of YM-R84c (positive-period comparison).
//!
//! Written from the definitions in the YM-R84c note, not from its Python checker.
//! Sections 1 to 8 use exact rational arithmetic (num-rational) and directed series
//! bounds; pi is enclosed by Machin's formula. Section 9 is a floating-point scan of
//! inequality (3) and is labeled as numerical evidence only.

use num_bigint::BigInt;
use num_integer::Integer;
use num_rational::BigRational;
use num_traits::{One, Signed, Zero};

type Q = BigRational;

fn q(n: i64, d: i64) -> Q {
    Q::new(BigInt::from(n), BigInt::from(d))
}

fn qi(n: i64) -> Q {
    Q::from_integer(BigInt::from(n))
}

fn pw(x: &Q, e: i64) -> Q {
    if e < 0 {
        return pw(&x.recip(), -e);
    }
    let mut base = x.clone();
    let mut acc = Q::one();
    let mut k = e as u64;
    while k > 0 {
        if k & 1 == 1 {
            acc = &acc * &base;
        }
        base = &base * &base;
        k >>= 1;
    }
    acc
}

fn fact(n: u64) -> Q {
    let mut f = BigInt::one();
    for i in 2..=n {
        f *= BigInt::from(i);
    }
    Q::from_integer(f)
}

fn pow10(k: u32) -> BigInt {
    num_traits::pow(BigInt::from(10), k as usize)
}

/// Largest multiple of 1/den that is <= x.
fn down(x: &Q, den: &BigInt) -> Q {
    Q::new((x * Q::from_integer(den.clone())).floor().to_integer(), den.clone())
}

/// Smallest multiple of 1/den that is >= x.
fn up(x: &Q, den: &BigInt) -> Q {
    Q::new((x * Q::from_integer(den.clone())).ceil().to_integer(), den.clone())
}

/// Decimal display, truncated toward zero (display only; every decision is a rational comparison).
fn dec(x: &Q, digits: u32) -> String {
    let scale = pow10(digits);
    let n = (x.abs() * Q::from_integer(scale.clone())).floor().to_integer();
    let (ip, fp) = n.div_rem(&scale);
    let sign = if x.is_negative() { "-" } else { "" };
    format!("{}{}.{:0>w$}", sign, ip, fp, w = digits as usize)
}

/// Scientific display, truncated toward zero, for positive x.
fn sci(x: &Q, digits: u32) -> String {
    assert!(x.is_positive());
    let ten = qi(10);
    let mut e: i64 = 0;
    while *x >= pw(&ten, e + 1) {
        e += 1;
    }
    while *x < pw(&ten, e) {
        e -= 1;
    }
    let m = x / pw(&ten, e);
    format!("{}e{}", dec(&m, digits), e)
}

fn to_f64(x: &Q) -> f64 {
    if x.is_zero() {
        0.0
    } else if x.is_negative() {
        -to_f64(&(-x.clone()))
    } else {
        sci(x, 17).parse().unwrap()
    }
}

/// Closed interval with rational endpoints.
#[derive(Clone, Debug)]
struct Iv {
    lo: Q,
    hi: Q,
}

impl Iv {
    fn new(lo: Q, hi: Q) -> Iv {
        assert!(lo <= hi);
        Iv { lo, hi }
    }
    fn pt(x: Q) -> Iv {
        Iv { lo: x.clone(), hi: x }
    }
    fn add(&self, o: &Iv) -> Iv {
        Iv::new(&self.lo + &o.lo, &self.hi + &o.hi)
    }
    fn sub(&self, o: &Iv) -> Iv {
        Iv::new(&self.lo - &o.hi, &self.hi - &o.lo)
    }
    fn mul(&self, o: &Iv) -> Iv {
        let c = [&self.lo * &o.lo, &self.lo * &o.hi, &self.hi * &o.lo, &self.hi * &o.hi];
        let lo = c.iter().min().unwrap().clone();
        let hi = c.iter().max().unwrap().clone();
        Iv::new(lo, hi)
    }
    fn recip(&self) -> Iv {
        assert!(self.lo.is_positive() || self.hi.is_negative());
        Iv::new(self.hi.recip(), self.lo.recip())
    }
    fn div(&self, o: &Iv) -> Iv {
        self.mul(&o.recip())
    }
    fn sc(&self, c: &Q) -> Iv {
        self.mul(&Iv::pt(c.clone()))
    }
    fn outward(&self, den: &BigInt) -> Iv {
        Iv::new(down(&self.lo, den), up(&self.hi, den))
    }
}

/// arctan(x) for 0 < x < 1 by the alternating series; partial sums bracket the value.
fn atan_iv(x: &Q, terms: usize) -> Iv {
    let mut s = Q::zero();
    let mut prev = Q::zero();
    for k in 0..=terms {
        prev = s.clone();
        let term = pw(x, 2 * k as i64 + 1) / qi(2 * k as i64 + 1);
        if k % 2 == 0 {
            s += term;
        } else {
            s -= term;
        }
    }
    // s has terms+1 terms, prev has terms terms; they bracket arctan(x).
    if s < prev {
        Iv::new(s, prev)
    } else {
        Iv::new(prev, s)
    }
}

/// pi by Machin's formula pi = 16 arctan(1/5) - 4 arctan(1/239).
fn pi_iv() -> Iv {
    let a = atan_iv(&q(1, 5), 40);
    let b = atan_iv(&q(1, 239), 16);
    let p = a.sc(&qi(16)).sub(&b.sc(&qi(4)));
    p.outward(&pow10(40))
}

/// exp(x) for 0 <= x <= 2: Taylor sum to order n, Lagrange remainder <= 9 x^(n+1)/(n+1)!.
fn exp_iv(x: &Q, n: u64) -> Iv {
    assert!(!x.is_negative() && *x <= qi(2));
    let mut s = Q::zero();
    for j in 0..=n {
        s += pw(x, j as i64) / fact(j);
    }
    let rem = qi(9) * pw(x, n as i64 + 1) / fact(n + 1);
    Iv::new(s.clone(), s + rem)
}

fn cosh_iv(x: &Q) -> Iv {
    let e = exp_iv(x, 40);
    e.add(&e.recip()).sc(&q(1, 2))
}

fn sinh_iv(x: &Q) -> Iv {
    let e = exp_iv(x, 40);
    e.sub(&e.recip()).sc(&q(1, 2))
}

/// Haar moments of Y = e.q on S^3, Y with density (2/pi) sqrt(1-y^2).
/// E Y^(2j) = Catalan(j)/4^j (rational); E|Y|^(2j+1) = (2/pi) j! / prod_{i=1}^{j+1} (i+1/2).
fn even_moment(j: u64) -> Q {
    fact(2 * j) / (fact(j) * fact(j + 1)) / pw(&qi(4), j as i64)
}

/// E|Y|^(2j+1) divided by mu0 = 4/(3 pi): a rational number.
fn odd_moment_over_mu0(j: u64) -> Q {
    // (2/pi) j! / prod_{i=1}^{j+1}(i+1/2)  divided by 4/(3 pi)
    let mut prod = Q::one();
    for i in 1..=(j + 1) {
        prod *= qi(i as i64) + q(1, 2);
    }
    q(2, 1) * fact(j) / prod * q(3, 4)
}

fn hr(title: &str) {
    println!();
    println!("== {} ==", title);
}

// ---------------------------------------------------------------------------
// Section 2: lattice incidences on a periodic four-dimensional lattice.

struct Lattice {
    ext: [usize; 4],
}

impl Lattice {
    fn sites(&self) -> usize {
        self.ext.iter().product()
    }
    fn coord(&self, s: usize) -> [usize; 4] {
        let mut c = [0; 4];
        let mut r = s;
        for d in (0..4).rev() {
            c[d] = r % self.ext[d];
            r /= self.ext[d];
        }
        c
    }
    fn index(&self, c: [usize; 4]) -> usize {
        let mut s = 0;
        for d in 0..4 {
            s = s * self.ext[d] + c[d];
        }
        s
    }
    fn shift(&self, s: usize, mu: usize) -> usize {
        let mut c = self.coord(s);
        c[mu] = (c[mu] + 1) % self.ext[mu];
        self.index(c)
    }
    fn link(&self, s: usize, mu: usize) -> usize {
        4 * s + mu
    }
    /// Temporal midpoint of a link in half units (direction 3 is time).
    fn tau(&self, l: usize) -> i64 {
        let s = l / 4;
        let mu = l % 4;
        2 * self.coord(s)[3] as i64 + if mu == 3 { 1 } else { 0 }
    }
    fn plaquettes(&self) -> Vec<[usize; 4]> {
        let mut v = Vec::new();
        for s in 0..self.sites() {
            for mu in 0..4 {
                for nu in (mu + 1)..4 {
                    v.push([
                        self.link(s, mu),
                        self.link(self.shift(s, mu), nu),
                        self.link(self.shift(s, nu), mu),
                        self.link(s, nu),
                    ]);
                }
            }
        }
        v
    }
}

/// Returns (all extents >= 3 gave exactly 18 distinct neighbors) and checks the
/// displacement histograms against the note's neighbor sums.
fn lattice_check(ext: [usize; 4], verbose: bool) -> bool {
    let lat = Lattice { ext };
    let nlinks = 4 * lat.sites();
    let plaqs = lat.plaquettes();
    let mut inc: Vec<Vec<usize>> = vec![Vec::new(); nlinks];
    for (pi, p) in plaqs.iter().enumerate() {
        for &l in p.iter() {
            inc[l].push(pi);
        }
    }
    let period2 = 2 * ext[3] as i64;
    let mut all_distinct = true;
    let mut hist_t: std::collections::BTreeMap<i64, usize> = Default::default();
    let mut hist_s: std::collections::BTreeMap<i64, usize> = Default::default();
    let mut first_t = true;
    let mut first_s = true;
    for l in 0..nlinks {
        assert_eq!(inc[l].len(), 6, "each link lies in six plaquettes");
        let mut nb: Vec<usize> = Vec::new();
        for &pi in inc[l].iter() {
            let p = plaqs[pi];
            let mut cnt = 0;
            for &f in p.iter() {
                if f == l {
                    cnt += 1;
                } else {
                    nb.push(f);
                }
            }
            if cnt != 1 {
                all_distinct = false;
            }
        }
        let mut d = nb.clone();
        d.sort();
        d.dedup();
        if nb.len() != 18 || d.len() != 18 {
            all_distinct = false;
        }
        // displacement histogram in half units, representative in (-T, T]
        let mut h: std::collections::BTreeMap<i64, usize> = Default::default();
        for &f in nb.iter() {
            let mut dt = (lat.tau(f) - lat.tau(l)).rem_euclid(period2);
            if dt > period2 / 2 {
                dt -= period2;
            }
            *h.entry(dt).or_insert(0) += 1;
        }
        let temporal = l % 4 == 3;
        if temporal {
            if first_t {
                hist_t = h.clone();
                first_t = false;
            } else {
                assert_eq!(h, hist_t, "temporal histogram is translation invariant");
            }
        } else if first_s {
            hist_s = h.clone();
            first_s = false;
        } else {
            assert_eq!(h, hist_s, "spatial histogram is the same for all spatial links");
        }
    }
    if verbose {
        println!(
            "extents {:?}: {} links, {} plaquettes, 18 distinct neighbors each: {}",
            ext,
            nlinks,
            plaqs.len(),
            all_distinct
        );
        println!("  temporal link: displacement (half units) -> count {:?}", hist_t);
        println!("  spatial link:  displacement (half units) -> count {:?}", hist_s);
    }
    if all_distinct {
        let want_t: std::collections::BTreeMap<i64, usize> =
            [(-1, 6), (0, 6), (1, 6)].into_iter().collect();
        let want_s: std::collections::BTreeMap<i64, usize> =
            [(-2, 1), (-1, 2), (0, 12), (1, 2), (2, 1)].into_iter().collect();
        assert_eq!(hist_t, want_t);
        assert_eq!(hist_s, want_s);
        // neighbor sums of eta^(2 dt) = eta^(dt in half units) at a few rational eta
        for eta in [q(2, 1), q(8, 7), q(3, 2), q(115, 100)] {
            let w = &eta + eta.recip();
            let sum_t: Q = hist_t.iter().map(|(&d, &c)| qi(c as i64) * pw(&eta, d)).sum();
            let sum_s: Q = hist_s.iter().map(|(&d, &c)| qi(c as i64) * pw(&eta, d)).sum();
            assert_eq!(sum_t, qi(6) + qi(6) * &w);
            assert_eq!(
                sum_s,
                qi(12) + pw(&eta, 2) + pw(&eta, -2) + qi(2) * &w
            );
            assert_eq!(&sum_s - &sum_t, pw(&(&w - qi(2)), 2));
            assert_eq!(sum_s, pw(&(&w + qi(1)), 2) + qi(9));
        }
    }
    all_distinct
}

// ---------------------------------------------------------------------------
// Section 6: exact solution of the Dobrushin disagreement system on the time chain.

fn solve(mut a: Vec<Vec<Q>>, mut b: Vec<Q>) -> Vec<Q> {
    let n = b.len();
    for col in 0..n {
        let piv = (col..n).find(|&r| !a[r][col].is_zero()).expect("singular");
        a.swap(col, piv);
        b.swap(col, piv);
        let inv = a[col][col].recip();
        for r in (col + 1)..n {
            if a[r][col].is_zero() {
                continue;
            }
            let f = &a[r][col] * &inv;
            for c in col..n {
                let t = &f * &a[col][c];
                a[r][c] -= t;
            }
            let t = &f * &b[col];
            b[r] -= t;
        }
    }
    let mut x = vec![Q::zero(); n];
    for r in (0..n).rev() {
        let mut s = b[r].clone();
        for c in (r + 1)..n {
            s -= &a[r][c] * &x[c];
        }
        x[r] = s / &a[r][r];
    }
    x
}

/// Maximal solution p* of p <= k A p inside |tau| < a-2 (half units), p = 1 outside,
/// reduced to the time chain by spatial translation invariance.
/// spatial_center: true for a plaquette centered at integer time (spatial links at even tau).
/// Returns (p as map tau -> value, plaquette disagreement sum).
fn chain(k: &Q, a: i64, spatial_center: bool) -> (std::collections::BTreeMap<i64, Q>, Q) {
    let lim = a - 3; // inside iff |tau| <= a-3
    let taus: Vec<i64> = (-lim..=lim).collect();
    let n = taus.len();
    let idx = |t: i64| -> Option<usize> {
        if t.abs() <= lim {
            Some((t + lim) as usize)
        } else {
            None
        }
    };
    let is_spatial = |t: i64| -> bool {
        if spatial_center {
            t.rem_euclid(2) == 0
        } else {
            t.rem_euclid(2) == 1
        }
    };
    let mut m = vec![vec![Q::zero(); n]; n];
    let mut rhs = vec![Q::zero(); n];
    for (r, &t) in taus.iter().enumerate() {
        let nbrs: Vec<(i64, i64)> = if is_spatial(t) {
            // 12 at same tau, 1 at tau+-2, 2 at tau+-1
            vec![(t, 12), (t + 2, 1), (t - 2, 1), (t + 1, 2), (t - 1, 2)]
        } else {
            vec![(t, 6), (t + 1, 6), (t - 1, 6)]
        };
        m[r][r] += qi(1);
        for (tf, c) in nbrs {
            let coef = k * qi(c);
            match idx(tf) {
                Some(j) => m[r][j] -= coef,
                None => rhs[r] += coef,
            }
        }
    }
    let x = solve(m, rhs);
    let mut map = std::collections::BTreeMap::new();
    for (i, &t) in taus.iter().enumerate() {
        map.insert(t, x[i].clone());
    }
    let plaq = if spatial_center {
        qi(4) * &map[&0]
    } else {
        qi(2) * &map[&0] + &map[&1] + &map[&-1]
    };
    (map, plaq)
}

// ---------------------------------------------------------------------------
// Section 9: floating-point scan of inequality (3). Numerical only.

fn vfun(x: f64) -> f64 {
    if x.abs() < 1e-6 {
        1.0 + x * x / 6.0
    } else {
        x.sinh() / x
    }
}

fn simpson<F: Fn(f64) -> f64>(f: F, a: f64, b: f64, n: usize) -> f64 {
    let n = if n % 2 == 1 { n + 1 } else { n };
    let h = (b - a) / n as f64;
    let mut s = f(a) + f(b);
    for i in 1..n {
        let x = a + h * i as f64;
        s += if i % 2 == 1 { 4.0 } else { 2.0 } * f(x);
    }
    s * h / 3.0
}

/// Returns (E_h Y, E_h|Y - E_h Y|, Var_h Y, E_h|Y|) for h = t e + s n, n orthogonal to e.
fn law(t: f64, s: f64) -> (f64, f64, f64, f64) {
    let w = |th: f64| th.sin().powi(2) * (t * th.cos()).exp() * vfun(s * th.sin());
    let n = 4000;
    let pi = std::f64::consts::PI;
    let z = simpson(&w, 0.0, pi, n);
    let mu = simpson(|th| th.cos() * w(th), 0.0, pi, n) / z;
    let m2 = simpson(|th| th.cos().powi(2) * w(th), 0.0, pi, n) / z;
    let th0 = mu.clamp(-1.0, 1.0).acos();
    let mad = (simpson(|th| (th.cos() - mu).abs() * w(th), 0.0, th0, n)
        + simpson(|th| (th.cos() - mu).abs() * w(th), th0, pi, n))
        / z;
    let half = pi / 2.0;
    let eabs = (simpson(|th| th.cos().abs() * w(th), 0.0, half, n)
        + simpson(|th| th.cos().abs() * w(th), half, pi, n))
        / z;
    (mu, mad, m2 - mu * mu, eabs)
}

fn main() {
    println!("YM-R84cr independent check of YM-R84c (exact rationals unless stated)");

    // ------------------------------------------------------------------
    hr("1. pi and mu0 = 4/(3 pi)");
    let pi = pi_iv();
    assert!(pi.lo > q(157, 50) && pi.hi < q(22, 7));
    assert!(pi.lo > Q::new(BigInt::from(314159265358979u64), pow10(14)));
    assert!(pi.hi < Q::new(BigInt::from(314159265358980u64), pow10(14)));
    println!("pi in [{}, {}] (Machin, outward to 1e-40)", dec(&pi.lo, 30), dec(&pi.hi, 30));
    let mu0 = Iv::pt(q(4, 3)).div(&pi);
    println!("mu0 = 4/(3 pi) in [{}, {}]", dec(&mu0.lo, 20), dec(&mu0.hi, 20));
    // pi/24 = 1/(18 mu0)
    let pi24 = pi.sc(&q(1, 24));
    println!("pi/24 in [{}, {}]", dec(&pi24.lo, 15), dec(&pi24.hi, 15));

    // ------------------------------------------------------------------
    hr("2. incidences and neighbor sums on periodic lattices");
    assert!(lattice_check([4, 4, 4, 6], true));
    assert!(lattice_check([3, 3, 3, 4], true));
    assert!(lattice_check([3, 4, 5, 5], true));
    let two = lattice_check([2, 4, 4, 4], true);
    assert!(!two);
    println!("extent 2 in one direction breaks the single-incidence count (as the note's extent condition requires)");
    println!("neighbor sums: temporal 6+6w, spatial 12+eta^2+eta^-2+2w = (w+1)^2+9, difference (w-2)^2: verified at eta in {{2, 8/7, 3/2, 1.15}}");

    // ------------------------------------------------------------------
    hr("3. condition (1), worked cases and the largest admissible eta");
    let s_row = |eta: &Q| qi(12) + pw(eta, 2) + pw(eta, -2) + qi(2) * (eta + eta.recip());
    let cond = |beta: &Q, eta: &Q| mu0.sc(&(beta * s_row(eta)));
    for (beta, eta, author_upper) in [(q(1, 10), q(2, 1), "0.90234"), (q(13, 100), q(8, 7), "0.99957")] {
        let c = cond(&beta, &eta);
        assert!(c.hi < qi(1));
        println!(
            "beta {} eta {}: (4 beta/(3 pi)) S(eta) in [{}, {}]  (author's upper bound {} uses pi >= 3.14)",
            beta,
            eta,
            dec(&c.lo, 7),
            dec(&c.hi, 7),
            author_upper
        );
    }
    // 18 beta mu0 < 1 at both couplings, and at 13/100 the margin to pi/24
    assert!(q(13, 100) < pi24.lo);
    println!(
        "pi/24 - 13/100 >= {} ; 18 * (13/100) * mu0 <= {}",
        dec(&(&pi24.lo - q(13, 100)), 7),
        dec(&mu0.sc(&q(18 * 13, 100)).hi, 7)
    );
    let eta_max = |beta: &Q, hi0: Q| -> Iv {
        // condition holds for sure: beta*mu0.hi*S <= 1; fails for sure: beta*mu0.lo*S > 1
        let mut lo = qi(1);
        let mut hi = hi0;
        assert!(&mu0.hi * beta * s_row(&lo) <= qi(1));
        assert!(&mu0.lo * beta * s_row(&hi) > qi(1));
        for _ in 0..60 {
            let mid = (&lo + &hi) / qi(2);
            if &mu0.hi * beta * s_row(&mid) <= qi(1) {
                lo = mid;
            } else if &mu0.lo * beta * s_row(&mid) > qi(1) {
                hi = mid;
            } else {
                break;
            }
        }
        Iv::new(lo, hi)
    };
    let em10 = eta_max(&q(1, 10), qi(4));
    let em13 = eta_max(&q(13, 100), qi(2));
    println!(
        "largest admissible eta at beta=1/10:   [{}, {}]",
        dec(&em10.lo, 12),
        dec(&em10.hi, 12)
    );
    println!(
        "largest admissible eta at beta=13/100: [{}, {}]",
        dec(&em13.lo, 12),
        dec(&em13.hi, 12)
    );
    // the earlier draft value 1.15455 and its neighbors
    for (num, den) in [(115455i64, 100000i64), (115456, 100000), (115457, 100000)] {
        let e = q(num, den);
        let holds = &mu0.hi * q(13, 100) * s_row(&e) <= qi(1);
        let fails = &mu0.lo * q(13, 100) * s_row(&e) > qi(1);
        println!(
            "  eta = {}: condition (1) at beta=13/100 {}",
            dec(&e, 5),
            if holds { "holds" } else if fails { "fails" } else { "undecided" }
        );
    }
    // direct formula check: (w+1)^2 = 1/(beta mu0) - 9 at eta_max, beta mu0 = 0.52/(3 pi)
    let bm = mu0.sc(&q(13, 100));
    println!("beta mu0 at 13/100 in [{}, {}]", dec(&bm.lo, 10), dec(&bm.hi, 10));

    // ------------------------------------------------------------------
    hr("4. bound (2): constant, worked thresholds, monotonicity, optimal thresholds");
    // H_m = 2 m P int_0^beta [e_2m - e_m], P = 6 L^3, L = 2m, |e_2m - e_m| <= 16 eta^(3-m)
    // => H_m <= 2 m * 6 (2m)^3 * 16 beta eta^(3-m) = 1536 beta m^4 eta^(3-m)
    assert_eq!(2 * 6 * 8 * 16, 1536);
    println!("2 * 6 * 2^3 * 16 = 1536 (2m from the derivative, P = 6(2m)^3, 16 from four links x 2 x range 2)");
    let g = |beta: &Q, eta: &Q, m: i64| qi(1536) * beta * pw(&qi(m), 4) * pw(eta, 3 - m);
    for (beta, eta, m, ubound) in [
        (q(1, 10), q(2, 1), 40i64, q(287, 100000)),
        (q(13, 100), q(8, 7), 256, q(183, 100000)),
    ] {
        let h = g(&beta, &eta, m);
        assert!(h < qi(1));
        let u = &h / (qi(1) - &h); // exp(h)-1 <= h/(1-h)
        assert!(u < ubound);
        assert!(pw(&q(m + 1, m), 4) < eta);
        println!(
            "beta {} eta {} m >= {}: H <= {} (exact {}), u <= h/(1-h) = {} < {}; (1+1/m)^4 = {} < eta",
            beta,
            eta,
            m,
            dec(&h, 9),
            if h.denom().bits() < 64 { format!("{}", h) } else { "large fraction".to_string() },
            dec(&u, 9),
            dec(&ubound, 5),
            dec(&pw(&q(m + 1, m), 4), 6)
        );
    }
    // the first m from which the majorant stays <= 1/45, and <= the stated u-bound targets
    let first_from = |beta: &Q, eta: &Q, target: &Q, mmax: i64| -> i64 {
        let mut last_bad = 3;
        for m in 4..=mmax {
            if g(beta, eta, m) > *target {
                last_bad = m;
            }
        }
        assert!(pw(&q(mmax + 1, mmax), 4) < *eta && g(beta, eta, mmax) <= *target);
        last_bad + 1
    };
    let t45 = q(1, 45);
    let em10_adm = down(&em10.lo, &pow10(6));
    let em13_adm = down(&em13.lo, &pow10(6));
    for (beta, eta, label) in [
        (q(1, 10), q(2, 1), "eta=2"),
        (q(1, 10), em10_adm.clone(), "eta=eta_max(1/10) rounded down to 1e-6"),
        (q(13, 100), q(8, 7), "eta=8/7"),
        (q(13, 100), em13_adm.clone(), "eta=eta_max(13/100) rounded down to 1e-6"),
    ] {
        let m0 = first_from(&beta, &eta, &t45, 1500);
        println!("beta {} {} ({}): majorant of H_m <= 1/45 for all m >= {}", beta, label, dec(&eta, 6), m0);
    }

    // ------------------------------------------------------------------
    hr("5. shorter-period test of YM-R84 (b = floor(m/8), n = 4b, c = 0, kappa = 49/50)");
    let kap = q(49, 50);
    let u84 = pw(&(pw(&kap, -4) - qi(1)), 2);
    assert!(u84 < q(71, 10000));
    println!("((50/49)^4 - 1)^2 = {} < 0.0071; then H_m <= 2 log(1+u) <= 2u < 1/45: {}", dec(&u84, 8), qi(2) * &u84 < t45);
    // log(50/49) >= 1/50 + 1/5000 (two series terms)
    let log5049_lo = q(1, 50) + q(1, 5000);
    // exact bound for given m: log s1 <= 16 beta (3b) P eta^(3-3b), P = 6 (2m)^3
    let bexact = |beta: &Q, eta: &Q, m: i64| {
        let b = m / 8;
        qi(16) * beta * qi(3 * b) * qi(6) * pw(&qi(2 * m), 3) * pw(eta, 3 - 3 * b)
    };
    let bnote = |beta: &Q, eta: &Q, b: i64| qi(2304) * beta * qi(b) * pw(&qi(8 * (b + 1)), 3) * pw(eta, 3 - 3 * b);
    for (beta, eta, mth) in [(q(1, 10), q(2, 1), 128i64), (q(13, 100), q(8, 7), 768)] {
        let b = mth / 8;
        let v = bnote(&beta, &eta, b);
        assert!(v < q(1, 50));
        assert!(q(b + 1, b) * pw(&q(b + 2, b + 1), 3) < pw(&eta, 3));
        // exact per-m check over the block and a long range
        let mut worst = Q::zero();
        for m in mth..(mth + 8 * 200) {
            let x = bexact(&beta, &eta, m);
            assert!(x <= bnote(&beta, &eta, m / 8));
            if x > worst {
                worst = x;
            }
        }
        assert!(worst < q(1, 50));
        // first m from which the exact bound stays below 1/50 and below log(50/49)
        let mut last50 = 15;
        let mut lastlog = 15;
        for m in 16..(mth + 8 * 200) {
            let x = bexact(&beta, &eta, m);
            if x >= q(1, 50) {
                last50 = m;
            }
            if x >= log5049_lo {
                lastlog = m;
            }
        }
        println!(
            "beta {} eta {}: note's majorant at b = {} is {} (< 1/50); max of exact bound over m in [{}, {}) is {}",
            beta,
            eta,
            b,
            sci(&v, 6),
            mth,
            mth + 1600,
            sci(&worst, 6)
        );
        println!(
            "   exact per-m bound < 1/50 for all m >= {}; < 1/50 + 1/5000 <= log(50/49) for all m >= {} (scanned to {}, decreasing tail)",
            last50 + 1,
            lastlog + 1,
            mth + 1599
        );
    }

    // ------------------------------------------------------------------
    hr("6. exact maximal solution of the disagreement inequalities on the time chain");
    // p* = (I - kA_II)^(-1) kA_IO 1 is the largest p with p <= kAp inside, p <= 1 outside.
    for (beta, eta) in [(q(1, 10), q(2, 1)), (q(13, 100), q(8, 7))] {
        let k = up(&mu0.hi, &pow10(15)) * &beta; // k(beta) = beta mu0, rounded up
        assert!(qi(18) * &k < qi(1));
        println!("beta {} (k <= {}), eta {}:", beta, dec(&k, 15), eta);
        let mut prev: Option<(i64, Q)> = None;
        for a in [4i64, 5, 6, 8, 10, 12, 16, 20, 24, 32, 40] {
            let mut worst_plaq = Q::zero();
            for sc in [true, false] {
                let (p, plaq) = chain(&k, a, sc);
                for (&t, v) in p.iter() {
                    assert!(!v.is_negative() && *v <= qi(1));
                    // W(t) = eta^(-2T)(eta^(2t)+eta^(-2t)), 2T = a-2, 2t = tau
                    let w = pw(&eta, -(a - 2)) * (pw(&eta, t) + pw(&eta, -t));
                    assert!(*v <= w, "maximum principle p* <= W fails at a={} tau={}", a, t);
                }
                if plaq > worst_plaq {
                    worst_plaq = plaq;
                }
            }
            let diff = qi(2) * &worst_plaq; // |E(1-tau_p) - E'(1-tau_p)| <= 2 * sum of link disagreements
            let note = qi(16) * pw(&eta, 3 - a);
            assert!(diff <= note);
            let rate = match &prev {
                Some((pa, pv)) if a % 2 == 0 => {
                    format!("{:.6}", (to_f64(pv) / to_f64(&diff)).powf(1.0 / (a - pa) as f64))
                }
                _ => "-".to_string(),
            };
            println!(
                "   a = {:2}: sharpest bound 2*sum p* = {:>14}   note 16 eta^(3-a) = {:>14}   ratio {:.4}   decay per unit period {}",
                a,
                sci(&diff, 5),
                sci(&note, 5),
                to_f64(&diff) / to_f64(&note),
                rate
            );
            if a % 2 == 0 {
                prev = Some((a, diff.clone()));
            }
        }
        // Asymptotic decay of p* per unit period: homogeneous solutions p ~ x^tau (tau in half
        // units) of the two chain rows give (x + 1/x)^2 = (1-10k)(1-6k)/(k(1+6k)). The note's
        // weight W uses only the spatial row: (eta + 1/eta + 1)^2 + 9 <= 1/k.
        let y2 = (qi(1) - qi(10) * &k) * (qi(1) - qi(6) * &k) / (&k * (qi(1) + qi(6) * &k));
        let y2w = pw(&((k.recip() - qi(9)).clone()), 1);
        let yf = to_f64(&y2).sqrt();
        let ywf = to_f64(&y2w).sqrt() - 1.0;
        let xs = (yf + (yf * yf - 4.0).sqrt()) / 2.0;
        let xw = (ywf + (ywf * ywf - 4.0).sqrt()) / 2.0;
        println!(
            "   closed form: asymptotic decay of p* per unit period x* = {:.6}; note's eta_max = {:.6}; note's eta = {}",
            xs, xw, eta
        );
    }

    // ------------------------------------------------------------------
    hr("7. constants in the proof of (3), r = 4/5");
    // Haar moments
    assert_eq!(even_moment(1), q(1, 4));
    assert_eq!(even_moment(2), q(1, 8));
    assert_eq!(odd_moment_over_mu0(0), qi(1));
    assert_eq!(odd_moment_over_mu0(1), q(2, 5));
    assert_eq!(odd_moment_over_mu0(2), q(8, 35));
    for j in 2..40u64 {
        assert!(odd_moment_over_mu0(j) <= q(8, 35));
        // Z series term domination: 1/(j!(j+1)!) * x^j <= (x/2)^j / j!  <=>  2^j <= (j+1)!
        assert!(pw(&qi(2), j as i64) <= fact(j + 1));
    }
    println!("E Y^2 = 1/4, E Y^4 = 1/8, E|Y| = mu0, E|Y|^3 = (2/5) mu0, E|Y|^5 = (8/35) mu0; E|Y|^(2j+1) <= (8/35) mu0 for j >= 2");
    // j = 1 coefficient of t^2: (E|Y|^3 - mu0 E Y^2)/2 = mu0 (2/5 - 1/4)/2 = (3/40) mu0
    assert_eq!((q(2, 5) - q(1, 4)) / qi(2), q(3, 40));
    let r = q(4, 5);
    let ch = cosh_iv(&r);
    let sh = sinh_iv(&r);
    let e4 = exp_iv(&(&r * &r / qi(4)), 40);
    let quad = ch.sub(&Iv::pt(qi(1) + &r * &r / qi(2))).sc(&(r.clone() * &r).recip());
    let a_coef = mu0.mul(&Iv::pt(q(3, 40)).add(&quad.sc(&q(8, 35))));
    let d_coef = mu0.sc(&(qi(4) * &r)).div(&sh);
    let p_coef = Iv::pt(qi(2)).div(&pi).mul(&e4);
    let corr = d_coef.sub(&p_coef).div(&e4).sc(&q(1, 16));
    println!("a in [{}, {}]   (note: a < 0.035)", dec(&a_coef.lo, 8), dec(&a_coef.hi, 8));
    println!("d = 4 mu0 r / sinh r in [{}, {}]", dec(&d_coef.lo, 8), dec(&d_coef.hi, 8));
    println!("p = (2/pi) exp(r^2/4) in [{}, {}]", dec(&p_coef.lo, 8), dec(&p_coef.hi, 8));
    println!("(d - p) exp(-r^2/4)/16 in [{}, {}]   (note: > 0.041)", dec(&corr.lo, 8), dec(&corr.hi, 8));
    assert!(a_coef.hi < q(35, 1000));
    assert!(corr.lo > q(41, 1000));
    assert!(a_coef.hi < corr.lo);
    println!("net coefficient of t^2 in E_h|Y - E_h Y| - mu0 is <= {} < 0", dec(&(&a_coef.hi - &corr.lo), 8));
    // radius check used by the note: 6 beta < 4/5 for beta < pi/24
    assert!(qi(6) * &pi24.hi < q(4, 5));
    println!("6 pi/24 = pi/4 <= {} < 4/5", dec(&(qi(6) * &pi24.hi), 8));

    // ------------------------------------------------------------------
    hr("8. the worst-case obstruction: g(beta) = E_0 sinh(beta|Y|)/Z(beta)");
    // N(beta)/mu0 = sum_j beta^(2j+1) c_j/(2j+1)!, c_j = E|Y|^(2j+1)/mu0
    let g_iv = |beta: &Q| -> Iv {
        let jmax = 14u64;
        let mut n = Q::zero();
        for j in 0..=jmax {
            n += pw(beta, 2 * j as i64 + 1) * odd_moment_over_mu0(j) / fact(2 * j + 1);
        }
        let ntail = pw(beta, 2 * jmax as i64 + 3) / fact(2 * jmax + 3) / (qi(1) - beta * beta);
        let mut z = Q::zero();
        for j in 0..=jmax {
            z += pw(&(beta * beta / qi(4)), j as i64) / (fact(j) * fact(j + 1));
        }
        let zt = pw(&(beta * beta / qi(4)), jmax as i64 + 1) / (fact(jmax + 1) * fact(jmax + 2))
            / (qi(1) - beta * beta / qi(4));
        let num = Iv::new(n.clone(), n + ntail);
        let den = Iv::new(z.clone(), z + zt);
        mu0.mul(&num).div(&den)
    };
    let g215 = g_iv(&q(2, 15)).sc(&qi(18));
    println!(
        "18 g(2/15) in [{}, {}]  (note: > 1.0159 from the cruder beta mu0 exp(-beta^2/8))",
        dec(&g215.lo, 7),
        dec(&g215.hi, 7)
    );
    assert!(g215.lo > q(10159, 10000));
    let mut lo = q(13, 100);
    let mut hi = q(2, 15);
    assert!(g_iv(&lo).sc(&qi(18)).hi < qi(1));
    for _ in 0..40 {
        let mid = (&lo + &hi) / qi(2);
        let v = g_iv(&mid).sc(&qi(18));
        if v.hi < qi(1) {
            lo = mid;
        } else if v.lo > qi(1) {
            hi = mid;
        } else {
            break;
        }
    }
    let lo_r = down(&lo, &pow10(12));
    let hi_r = up(&hi, &pow10(12));
    assert!(g_iv(&lo_r).sc(&qi(18)).hi < qi(1));
    assert!(g_iv(&hi_r).sc(&qi(18)).lo > qi(1));
    println!(
        "18 g(beta) = 1 at beta_c in [{}, {}]; 18 g > 1 for all beta >= {} (g increasing)",
        dec(&lo_r, 12),
        dec(&hi_r, 12),
        dec(&hi_r, 12)
    );
    println!(
        "beta_c - pi/24 in [{}, {}]: the single-link worst-case method is confined to beta < {}",
        dec(&(&lo_r - &pi24.hi), 9),
        dec(&(&hi_r - &pi24.lo), 9),
        dec(&hi_r, 6)
    );
    assert!(pi24.hi < lo_r);

    // ------------------------------------------------------------------
    hr("9. NUMERICAL ONLY (f64 Simpson): sup of E_h|Y - E_h Y| over |h| <= R");
    let mu0f = 4.0 / (3.0 * std::f64::consts::PI);
    let a_f = to_f64(&a_coef.lo); // the proof's coefficient a (lower end, so the slack test is not loosened)
    let (_, mad0, var0, _) = law(0.0, 0.0);
    println!("h = 0: E|Y| = {:.12} vs mu0 = {:.12}; Var = {:.12} vs 1/4", mad0, mu0f, var0);
    for (rmax, steps) in [(0.8f64, 40usize), (2.0, 40), (6.0, 30)] {
        let mut best = (0.0f64, 0.0f64, 0.0f64);
        let mut maxvar = 0.0f64;
        let mut worst_slack = f64::INFINITY; // (mu0 + a t^2) - E_h|Y| on the disk of radius 4/5
        for i in 0..=steps {
            for j in 0..=steps {
                let t = rmax * i as f64 / steps as f64;
                let s = rmax * j as f64 / steps as f64;
                if t * t + s * s > rmax * rmax + 1e-12 {
                    continue;
                }
                let (_, mad, var, eabs) = law(t, s);
                if mad > best.0 {
                    best = (mad, t, s);
                }
                if var > maxvar {
                    maxvar = var;
                }
                if rmax <= 0.8 + 1e-12 {
                    worst_slack = worst_slack.min(mu0f + a_f * t * t - eabs);
                }
            }
        }
        println!(
            "R = {:.1}: max E|Y - EY| = {:.12} at (t, s) = ({:.3}, {:.3}); max Var = {:.12}{}",
            rmax,
            best.0,
            best.1,
            best.2,
            maxvar,
            if rmax <= 0.8 + 1e-12 {
                format!("; min of mu0 + a t^2 - E|Y| = {:.3e}", worst_slack)
            } else {
                String::new()
            }
        );
    }

    println!();
    println!("PASS");
}
