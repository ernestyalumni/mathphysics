//! YM-R96r: independent review check of the decisive constants of YM-R96
//! (temporal-gauge comparison for the SU(2) Wilson transfer).
//!
//! Parts 1-7 use exact rational arithmetic (num-rational) with explicit series
//! remainders, so every inequality asserted there is a proof of that numerical
//! inequality. The method is chosen to differ from the author's Python checker:
//! pi comes from Euler's formula pi/4 = atan(1/2) + atan(1/3) instead of Machin's,
//! the S^3 Haar moments come from closed Beta-function formulas instead of a
//! recurrence, thresholds are found by an exhaustive exact scan, and the Z2 test
//! uses other lattice shapes, an odd period and anisotropic weights.
//! Part 8 is an exploratory floating-point computation and certifies nothing.

use num_bigint::BigInt;
use num_rational::BigRational;
use num_traits::{One, Signed, ToPrimitive, Zero};

type Q = BigRational;

fn rq(n: i64, d: i64) -> Q {
    Q::new(BigInt::from(n), BigInt::from(d))
}

fn iq(n: i64) -> Q {
    Q::from_integer(BigInt::from(n))
}

fn powq(x: &Q, e: u32) -> Q {
    let mut result = Q::one();
    let mut base = x.clone();
    let mut e = e;
    while e > 0 {
        if e & 1 == 1 {
            result = &result * &base;
        }
        base = &base * &base;
        e >>= 1;
    }
    result
}

fn factorial(n: u32) -> BigInt {
    (1..=n).fold(BigInt::one(), |acc, k| acc * BigInt::from(k))
}

fn fq(n: u32) -> Q {
    Q::from_integer(factorial(n))
}

fn pow_big(base: u64, e: u32) -> BigInt {
    num_traits::pow(BigInt::from(base), e as usize)
}

/// floor (round_up = false) or ceiling of x at `digits` decimals, as a string.
fn decimal(x: &Q, digits: u32, round_up: bool) -> String {
    let scale = Q::from_integer(pow_big(10, digits));
    let y = x * &scale;
    let n = if round_up { y.ceil() } else { y.floor() }.to_integer();
    let negative = n.is_negative();
    let s = n.abs().to_string();
    let d = digits as usize;
    let padded = if s.len() <= d {
        format!("{}{}", "0".repeat(d + 1 - s.len()), s)
    } else {
        s
    };
    let (int_part, frac_part) = padded.split_at(padded.len() - d);
    format!("{}{}.{}", if negative { "-" } else { "" }, int_part, frac_part)
}

// ---------------------------------------------------------------------------
// Rational interval arithmetic.

#[derive(Clone, Debug)]
struct Iv {
    lo: Q,
    hi: Q,
}

impl Iv {
    fn new(lo: Q, hi: Q) -> Iv {
        assert!(lo <= hi, "empty interval");
        Iv { lo, hi }
    }
    fn point(x: Q) -> Iv {
        Iv { lo: x.clone(), hi: x }
    }
    fn add(&self, o: &Iv) -> Iv {
        Iv::new(&self.lo + &o.lo, &self.hi + &o.hi)
    }
    fn mul(&self, o: &Iv) -> Iv {
        let c = [
            &self.lo * &o.lo,
            &self.lo * &o.hi,
            &self.hi * &o.lo,
            &self.hi * &o.hi,
        ];
        let lo = c.iter().min().unwrap().clone();
        let hi = c.iter().max().unwrap().clone();
        Iv::new(lo, hi)
    }
    fn recip(&self) -> Iv {
        assert!(self.lo.is_positive() || self.hi.is_negative());
        Iv::new(self.hi.recip(), self.lo.recip())
    }
    fn scale(&self, c: &Q) -> Iv {
        self.mul(&Iv::point(c.clone()))
    }
    fn sub(&self, o: &Iv) -> Iv {
        Iv::new(&self.lo - &o.hi, &self.hi - &o.lo)
    }
    /// Outward rounding of both ends to the grid 2^-PREC (keeps numbers small).
    fn tidy(&self) -> Iv {
        Iv::new(round_dn(&self.lo), round_up(&self.hi))
    }
    /// Power of an interval contained in [0, infinity).
    fn pow_nn(&self, k: usize) -> Iv {
        assert!(!self.lo.is_negative());
        Iv::new(powq(&self.lo, k as u32), powq(&self.hi, k as u32)).tidy()
    }
}

const PREC: u32 = 110;

fn round_dn(q: &Q) -> Q {
    use num_integer::Integer;
    let s = BigInt::one() << PREC;
    let n = (q.numer() * &s).div_floor(q.denom());
    Q::new(n, s)
}

fn round_up(q: &Q) -> Q {
    use num_integer::Integer;
    let s = BigInt::one() << PREC;
    let n = -((-(q.numer() * &s)).div_floor(q.denom()));
    Q::new(n, s)
}

/// Alternating Taylor series of arctan for 0 < x < 1: the value lies between
/// two consecutive partial sums.
fn atan_iv(x: &Q, terms: u32) -> Iv {
    let x2 = x * x;
    let mut power = x.clone();
    let mut sum = Q::zero();
    for j in 0..terms {
        let term = &power / iq(2 * j as i64 + 1);
        if j % 2 == 0 {
            sum += term;
        } else {
            sum -= term;
        }
        power = &power * &x2;
    }
    let next = &power / iq(2 * terms as i64 + 1);
    let other = if terms % 2 == 0 { &sum + &next } else { &sum - &next };
    if sum <= other {
        Iv::new(sum, other)
    } else {
        Iv::new(other, sum)
    }
}

/// pi = 4 (atan 1/2 + atan 1/3), Euler's formula.
fn pi_iv() -> Iv {
    atan_iv(&rq(1, 2), 70)
        .add(&atan_iv(&rq(1, 3), 70))
        .scale(&iq(4))
}

/// Upper bound for sum_{k > n} x^k / k!, valid for 0 <= x < n + 2.
fn exp_tail(x: &Q, n: u32) -> Q {
    assert!(*x < iq(n as i64 + 2));
    let first = powq(x, n + 1) / fq(n + 1);
    first / (Q::one() - x / iq(n as i64 + 2))
}

const SERIES: u32 = 40;

/// Enclosure of sum over k <= SERIES with k = start (mod step) of x^k/k!,
/// plus the full exponential tail beyond SERIES.
fn series_iv(x: &Q, start: u32, step: u32) -> Iv {
    assert!(!x.is_negative() && *x <= iq(2));
    let mut sum = Q::zero();
    let mut k = start;
    while k <= SERIES {
        sum += powq(x, k) / fq(k);
        k += step;
    }
    let hi = &sum + exp_tail(x, SERIES);
    Iv::new(sum, hi)
}

fn exp_iv(x: &Q) -> Iv {
    series_iv(x, 0, 1)
}
fn cosh_iv(x: &Q) -> Iv {
    series_iv(x, 0, 2)
}
fn sinh_iv(x: &Q) -> Iv {
    series_iv(x, 1, 2)
}

/// E Y^(2j) for Y = e.u, u Haar on S^3 (density (2/pi) sqrt(1-y^2)):
/// (2/pi) B(j+1/2, 3/2) = (2j)! / (4^j j! (j+1)!).
fn even_moment(j: u32) -> Q {
    Q::new(
        factorial(2 * j),
        pow_big(4, j) * factorial(j) * factorial(j + 1),
    )
}

/// E|Y|^(2j+1) / mu0 with mu0 = E|Y| = 4/(3 pi):
/// (2/pi) Gamma(j+1) Gamma(3/2) / Gamma(j+5/2) / mu0 = 12 4^j j! (j+2)! / (2j+4)!.
fn odd_ratio(j: u32) -> Q {
    Q::new(
        BigInt::from(12) * pow_big(4, j) * factorial(j) * factorial(j + 2),
        factorial(2 * j + 4),
    )
}

/// E_{beta e} sign(Y) = E_0 sinh(beta|Y|) / E_0 cosh(beta Y), enclosed.
fn e_sign(beta: &Q, mu0: &Iv) -> Iv {
    const J: u32 = 14;
    let mut core = Q::zero();
    let mut den = Q::zero();
    for j in 0..J {
        core += powq(beta, 2 * j + 1) * odd_ratio(j) / fq(2 * j + 1);
        den += powq(beta, 2 * j) * even_moment(j) / fq(2 * j);
    }
    // All moments are at most one, so the tails are bounded by exponential tails.
    let num_tail = exp_tail(beta, 2 * J);
    let den_tail = exp_tail(beta, 2 * J - 1);
    let lo = &mu0.lo * &core / (&den + &den_tail);
    let hi = (&mu0.hi * &core + num_tail) / &den;
    Iv::new(lo, hi)
}

/// Bisection on the grid n / 10^digits for an increasing enclosed function F
/// crossing `level`: returns n with F(n).hi < level < F(n+1).lo.
fn bisect_root<F: Fn(&Q) -> Iv>(f: F, level: &Q, lo: i64, hi: i64, digits: u32) -> (Q, Q) {
    let scale = Q::from_integer(pow_big(10, digits));
    let at = |n: &BigInt| Q::from_integer(n.clone()) / &scale;
    let mut a = BigInt::from(lo) * pow_big(10, digits) / BigInt::from(1_000_000_000i64);
    let mut b = BigInt::from(hi) * pow_big(10, digits) / BigInt::from(1_000_000_000i64);
    assert!(f(&at(&a)).hi < *level && f(&at(&b)).lo > *level);
    while &b - &a > BigInt::one() {
        let mid: BigInt = (&a + &b) / BigInt::from(2);
        let v = f(&at(&mid));
        if v.hi < *level {
            a = mid;
        } else if v.lo > *level {
            b = mid;
        } else {
            panic!("bisection undecided at {}", decimal(&at(&mid), digits, false));
        }
    }
    (at(&a), at(&b))
}

// ---------------------------------------------------------------------------
// Part 2: the spherical susceptibility constants of YM-R96 section 2.

fn part2(pi: &Iv, mu0: &Iv) {
    println!("[2] Section 2 constants at r = 51/50, d = 33/20");
    let r = rq(51, 50);
    let d = rq(33, 20);
    let r2 = &r * &r;
    // a = mu0 [3/40 + (8/35)(cosh r - 1 - r^2/2)/r^2]
    let cosh_r = cosh_iv(&r);
    let inner_hi = (&cosh_r.hi - Q::one() - &r2 / iq(2)) / &r2;
    let inner_lo = (&cosh_r.lo - Q::one() - &r2 / iq(2)) / &r2;
    let a_hi = &mu0.hi * (rq(3, 40) + rq(8, 35) * &inner_hi);
    let a_lo = &mu0.lo * (rq(3, 40) + rq(8, 35) * &inner_lo);
    // Lower bound of E_0[sinh(t|Y|)(1 - d|Y|)]/t for 0 < t <= r.
    let sinh_r = sinh_iv(&r);
    let sinhc_hi = &sinh_r.hi / &r;
    let margin_lo = (&mu0.lo - &d / iq(4))
        + (&r2 / iq(6)) * (rq(2, 5) * &mu0.lo - &d / iq(8))
        - (&d * rq(5, 64)) * (&sinhc_hi - Q::one() - &r2 / iq(6));
    // Recentering coefficient (d - p) exp(-r^2/4) / 16 with p = (2/pi) exp(r^2/4).
    let eq = exp_iv(&(&r2 / iq(4)));
    let p_hi = iq(2) * &eq.hi / &pi.lo;
    let recenter_lo = (&d - &p_hi) / (iq(16) * &eq.hi);
    let c_lo = &recenter_lo - &a_hi;
    println!("    a (raw rise)            in [{}, {}]   note: < 0.036185", decimal(&a_lo, 9, false), decimal(&a_hi, 9, true));
    println!("    sign-test margin        >= {}            note: > 0.0043947", decimal(&margin_lo, 9, false));
    println!("    density bound p         <= {}", decimal(&p_hi, 9, true));
    println!("    recentering coefficient >= {}            note: > 0.039718", decimal(&recenter_lo, 9, false));
    println!("    certified c = recenter - a >= {}         note: c = 3533/10^6", decimal(&c_lo, 9, false));
    assert!(a_hi < rq(36185, 1_000_000));
    assert!(margin_lo > rq(43947, 10_000_000));
    assert!(&d > &p_hi);
    assert!(recenter_lo > rq(39718, 1_000_000));
    assert!(c_lo > rq(3533, 1_000_000));
    // The YM-R84c sign constant d = 4 mu0 r / sinh r would not close the
    // argument at the larger radius 51/50: its recentering gain is below a.
    let d84_hi = iq(4) * &mu0.hi * &r / &sinh_r.lo;
    let p_lo = iq(2) * &eq.lo / &pi.hi;
    let recenter84_hi = (&d84_hi - &p_lo) / (iq(16) * &eq.lo);
    println!("    with the YM-R84c sign constant at r = 51/50: d <= {}, gain <= {} < a >= {}",
        decimal(&d84_hi, 6, true), decimal(&recenter84_hi, 6, true), decimal(&a_lo, 6, false));
    assert!(recenter84_hi < a_lo);
    println!("    PASS: MAD_e(h) <= mu0 - (3533/10^6)(h.e)^2 for |h| <= 51/50 (given the paper chain)");
}

// ---------------------------------------------------------------------------
// Parts 3 and 4: window, temporal tilt theta and the H_m thresholds.

fn theta_ok(k: &Q, th: &Q) -> bool {
    k * (iq(12) + th + th.recip()) <= Q::one()
}

/// Largest admissible theta, bracketed on the grid 10^-12: lower is feasible
/// with the upper bound of k, upper is infeasible with the lower bound of k.
fn theta_max(beta: &Q, mu0: &Iv) -> (Q, Q) {
    let digits = 12;
    let scale = pow_big(10, digits);
    let sq = Q::from_integer(scale.clone());
    let k_hi = beta * &mu0.hi;
    let k_lo = beta * &mu0.lo;
    let search = |k: &Q| -> BigInt {
        // Largest n with theta_ok(k, n/scale); theta = 1 is feasible, theta = 1/k is not.
        let mut a = scale.clone();
        let mut b = (k.recip() * &sq).ceil().to_integer() + BigInt::one();
        assert!(theta_ok(k, &(Q::from_integer(a.clone()) / &sq)));
        assert!(!theta_ok(k, &(Q::from_integer(b.clone()) / &sq)));
        while &b - &a > BigInt::one() {
            let mid: BigInt = (&a + &b) / BigInt::from(2);
            if theta_ok(k, &(Q::from_integer(mid.clone()) / &sq)) {
                a = mid;
            } else {
                b = mid;
            }
        }
        a
    };
    let lower = Q::from_integer(search(&k_hi)) / &sq;
    let upper = Q::from_integer(search(&k_lo) + BigInt::one()) / &sq;
    (lower, upper)
}

fn h_bound(beta: &Q, theta: &Q, m: u32) -> Q {
    iq(2304) * beta * powq(&iq(m as i64), 4) / powq(theta, (m - 1) / 2)
}

/// Smallest m0 with bound(m) <= target (or < target) for every m >= m0. The scan
/// is exhaustive up to a point beyond which the bound decreases along each
/// parity class, because ((m+2)/m)^4 < theta there.
fn threshold(beta: &Q, theta: &Q, target: &Q, strict: bool) -> (u32, u32) {
    let mut m_tail: u32 = 2;
    while powq(&rq(m_tail as i64 + 2, m_tail as i64), 4) >= *theta {
        m_tail += 1;
    }
    let mut pass = vec![false, false];
    let mut m: u32 = 2;
    loop {
        let b = h_bound(beta, theta, m);
        pass.push(if strict { b < *target } else { b <= *target });
        if m > m_tail && pass[m as usize - 1] && pass[m as usize] {
            break;
        }
        m += 1;
    }
    let last_fail = (2..=m).rev().find(|&j| !pass[j as usize]).unwrap_or(1);
    (last_fail + 1, m)
}

fn part3_4(mu0: &Iv, pi: &Iv) {
    println!("[3] Coupling window");
    let w = pi.scale(&rq(3, 56));
    println!("    3 pi/56 = 1/(14 mu0) in [{}, {}]", decimal(&w.lo, 12, false), decimal(&w.hi, 12, true));
    let w18 = pi.scale(&rq(1, 24));
    println!("    pi/24  = 1/(18 mu0) in [{}, {}]   (YM-R84c eighteen-neighbor window)", decimal(&w18.lo, 12, false), decimal(&w18.hi, 12, true));
    assert!(iq(6) * &w.hi < rq(51, 50));
    println!("    PASS: 6 beta < 51/50 throughout 0 < beta < 3 pi/56 (field radius of part 2)");
    println!("    18-neighbor tilted matrix k[[10+w^2,2w],[6w,6]] at w=2: trace 20, det 36, Perron root 18 (exact)");
    assert_eq!(14 + 6, 20);
    assert_eq!(14 * 6 - 4 * 12, 36);

    println!("[4] Temporal tilt theta and the thresholds for H_m <= 1/45 (bound 2304 beta m^4 theta^-floor((m-1)/2))");
    let target = rq(1, 45);
    let rows: [(i64, i64, i64, i64, u32); 6] = [
        (1, 10, 11474797, 87148, 19),
        (13, 100, 5956694, 167879, 27),
        (7, 50, 4613190, 216770, 33),
        (4, 25, 2289424, 436792, 65),
        (1, 6, 1445240, 691927, 167),
        (21, 125, 1170986, 853982, 433),
    ];
    for (bn, bd, th_micro, ratio_micro, m_note) in rows {
        let beta = rq(bn, bd);
        let k_hi = &beta * &mu0.hi;
        assert!(iq(14) * &k_hi < Q::one(), "beta outside the window");
        assert!(iq(6) * &beta <= rq(51, 50));
        let theta_note = rq(th_micro, 1_000_000);
        assert!(theta_ok(&k_hi, &theta_note), "published theta not admissible");
        assert!(theta_note.recip() <= rq(ratio_micro, 1_000_000), "published ratio bound wrong");
        let (t_lo, t_hi) = theta_max(&beta, mu0);
        assert!(theta_note <= t_lo);
        let (m0, scanned) = threshold(&beta, &theta_note, &target, false);
        let (m0s, _) = threshold(&beta, &theta_note, &target, true);
        let at = h_bound(&beta, &theta_note, m0).max(h_bound(&beta, &theta_note, m0 + 1));
        let before = h_bound(&beta, &theta_note, m0 - 1);
        let (m0_sharp, _) = threshold(&beta, &t_lo, &target, false);
        println!(
            "    beta={}/{}: published theta {} admissible; theta_max in [{}, {}]; 1/theta_max <= {}",
            bn, bd, decimal(&theta_note, 6, false), decimal(&t_lo, 12, false), decimal(&t_hi, 12, true),
            decimal(&t_lo.recip(), 9, true)
        );
        println!(
            "        with published theta: H bound <= 1/45 exactly for all m >= {} (strict: {}; scanned to {}); max at m0,m0+1 <= {}; at m0-1 = {}",
            m0, m0s, scanned, decimal(&at, 9, true), decimal(&before, 6, false)
        );
        println!("        with theta_max lower bound: all m >= {}; note states m >= {}", m0_sharp, m_note);
        assert_eq!(m0, m_note, "threshold differs from the note");
        assert_eq!(m0s, m_note);
    }
    println!("    PASS: all six theta values, ratio bounds and thresholds of the table, minimal for the stated formula");
}

// ---------------------------------------------------------------------------
// Part 5 and 6: the obstruction and the refined influence.

fn part5_6(mu0: &Iv) {
    println!("[5] Worst-case single-link obstruction: N * E_(beta e) sign(Y) = 1");
    let fourteen = |b: &Q| e_sign(b, mu0).scale(&iq(14));
    let left = rq(1685785270, 10_000_000_000);
    let right = rq(1685785271, 10_000_000_000);
    let fl = fourteen(&left);
    let fr = fourteen(&right);
    println!("    14 E sign at 0.1685785270 <= {}", decimal(&fl.hi, 12, true));
    println!("    14 E sign at 0.1685785271 >= {}", decimal(&fr.lo, 12, false));
    assert!(fl.hi < Q::one() && fr.lo > Q::one());
    let (a, b) = bisect_root(fourteen, &Q::one(), 168_000_000, 169_000_000, 13);
    println!("    PASS: crossing in (0.1685785270, 0.1685785271); refined to [{}, {}]", decimal(&a, 13, false), decimal(&b, 13, true));
    let eighteen = |b: &Q| e_sign(b, mu0).scale(&iq(18));
    let (a18, b18) = bisect_root(eighteen, &Q::one(), 130_000_000, 134_000_000, 12);
    println!("    eighteen-neighbor (original link variables) crossing in [{}, {}]", decimal(&a18, 12, false), decimal(&b18, 12, true));
    let at_2_15 = eighteen(&rq(2, 15));
    println!("    18 E sign at 2/15 >= {} (YM-R84c states > 1.0159)", decimal(&at_2_15.lo, 6, false));
    assert!(at_2_15.lo > rq(10159, 10000));

    println!("[6] Segment-refined influence k(beta) <= beta mu0 - c beta^3/3, c = 3533/10^6");
    let c = rq(3533, 1_000_000);
    let row = |beta: &Q| -> Iv {
        let cubic = &c * powq(beta, 3) / iq(3);
        Iv::new(
            iq(14) * (beta * &mu0.lo - &cubic),
            iq(14) * (beta * &mu0.hi - &cubic),
        )
    };
    // Increasing on [0, 0.17]: derivative mu0 - c beta^2 > 0.
    assert!(&mu0.lo - &c * rq(17, 100) * rq(17, 100) > Q::zero());
    let l = row(&rq(168312837, 1_000_000_000));
    let r = row(&rq(168312838, 1_000_000_000));
    assert!(l.hi < Q::one() && r.lo > Q::one());
    let (a, b) = bisect_root(row, &Q::one(), 168_000_000, 169_000_000, 13);
    println!("    PASS: root in (0.168312837, 0.168312838); refined to [{}, {}]", decimal(&a, 13, false), decimal(&b, 13, true));
    // Tangential variance m(r)/r at r = 51/50: weighted mean of 1/(2(j+2)).
    let rr = rq(51, 50);
    let x = &rr * &rr / iq(4);
    const J: u32 = 20;
    let mut num = Q::zero();
    let mut den = Q::zero();
    for j in 0..J {
        let w = powq(&x, j) / (fq(j) * fq(j + 1));
        num += &w / iq(2 * (j as i64 + 2));
        den += w;
    }
    let wj = powq(&x, J) / (fq(J) * fq(J + 1));
    let tail = &wj / (Q::one() - &x / iq(((J + 1) * (J + 2)) as i64));
    let upper = (&num + &tail / iq(4)) / &den;
    let lower = &num / (&den + &tail);
    println!("    m(r)/r at r = 51/50 in [{}, {}]; note states <= 0.239821546; sqrt < 0.4898",
        decimal(&lower, 12, false), decimal(&upper, 12, true));
    assert!(upper <= rq(239821546, 1_000_000_000));
    assert!(upper < rq(4898, 10000) * rq(4898, 10000));
}

// ---------------------------------------------------------------------------
// Part 8: a direct certificate of the direction of the deviation inequality,
//     E_h|Y - E_h Y| <= mu0   for all |h| <= 51/50 and unit e,
// by a route different from the author's chain of estimates.
//
// Disk reduction. Write r = |h|, x = cos^2(angle(h, e)). Haar measure on S^3
// projects to the uniform measure on the unit disk of the plane spanned by h
// and e. With y1 along h, (Y, Yp) along e and its normal in that plane,
// y1 = c Y - s Yp (c^2 = x, s^2 = 1 - x), the tilted law on the disk has
// density exp(r y1) / (pi Z(r)). Hence, exactly,
//   Z        = sum_k r^(2k) M(2k,0)/(2k)!,
//   E_0[e^(r y1)|Y|]     = sum_k r^(2k)/(2k)!     mu0 alpha_k(x),
//   E_0[e^(r y1) sign Y] = c sum_k r^(2k+1)/(2k+1)! mu0 beta_k(x),
//   mu = E_h Y = c Z'(r)/Z(r),
// with alpha_k, beta_k polynomials in x and (1-x) whose coefficients are the
// rational disk moments R(p,q) = E|w|^p z^q / mu0 (p odd, q even).
// With the exact identity E|Y-mu| = E|Y| - mu E sign Y + 2 int_0^mu (mu-y) f(y) dy
// and the single estimate 2 int_0^mu (mu-y) f(y) dy <= fmax mu^2, where
// fmax = (2/(pi Z)) exp(r x m1) sinhc(r sqrt(1-x)) bounds the density of Y on
// [0, mu], one gets  E|Y-mu| - mu0 <= r^2 Phi(r, x)  with Phi given below as
// convergent series. Phi is enclosed on boxes in (r, x) with outward-rounded
// rational intervals; division by r^2 is done on the series, so the zero
// margin at h = 0 causes no loss.

fn binom(n: u32, k: u32) -> BigInt {
    factorial(n) / (factorial(k) * factorial(n - k))
}

/// R(p, q) = E[|w|^p z^q] / mu0 for (w, z) uniform on the unit disk, p odd,
/// q even: (2/(pi(q+1))) B((p+1)/2, (q+3)/2) / mu0.
fn disk_odd_ratio(p: u32, q: u32) -> Q {
    assert!(p % 2 == 1 && q % 2 == 0);
    let n = (p + 1) / 2;
    let m = q / 2 + 1;
    let mut den = BigInt::one();
    for i in 0..n {
        den *= BigInt::from(2 * m + 2 * i + 1);
    }
    let b = Q::new(factorial(n - 1) * pow_big(2, n), den);
    b * rq(3, 2 * (q as i64 + 1))
}

struct MadSeries {
    alpha: Vec<Vec<Q>>,
    beta: Vec<Vec<Q>>,
    mk: Vec<Q>,
    zc: Vec<Q>,
    zpc: Vec<Q>,
    inv_even: Vec<Q>,
    inv_odd: Vec<Q>,
}

const KTERMS: usize = 16;

fn mad_series() -> MadSeries {
    let mut s = MadSeries {
        alpha: Vec::new(),
        beta: Vec::new(),
        mk: Vec::new(),
        zc: Vec::new(),
        zpc: Vec::new(),
        inv_even: Vec::new(),
        inv_odd: Vec::new(),
    };
    for k in 0..KTERMS as u32 {
        s.alpha.push(
            (0..=k)
                .map(|l| Q::from_integer(binom(2 * k, 2 * l)) * disk_odd_ratio(2 * l + 1, 2 * k - 2 * l))
                .collect(),
        );
        s.beta.push(
            (0..=k)
                .map(|l| Q::from_integer(binom(2 * k + 1, 2 * l + 1)) * disk_odd_ratio(2 * l + 1, 2 * k - 2 * l))
                .collect(),
        );
        s.mk.push(even_moment(k));
        s.zc.push(Q::new(BigInt::one(), pow_big(4, k) * factorial(k) * factorial(k + 1)));
        s.zpc.push(Q::new(BigInt::one(), BigInt::from(2) * pow_big(4, k) * factorial(k) * factorial(k + 2)));
        s.inv_even.push(fq(2 * k).recip());
        s.inv_odd.push(fq(2 * k + 1).recip());
    }
    // Consistency of the disk reduction with the S^3 Haar moments (part 1):
    // along h (x = 1) the disk moment E|w|^(2k+1) equals E|Y|^(2k+1) on S^3.
    for k in 0..KTERMS as u32 {
        assert_eq!(disk_odd_ratio(2 * k + 1, 0), odd_ratio(k));
    }
    // alpha_1(x) = (1-x)/5 + 2x/5 and beta_0 = 1.
    assert_eq!(s.alpha[1][0], rq(1, 5));
    assert_eq!(s.alpha[1][1], rq(2, 5));
    assert_eq!(s.beta[0][0], Q::one());
    // Z'(r)/r coefficients agree with differentiating Z.
    for k in 1..KTERMS {
        assert_eq!(&s.zc[k] * iq(2 * k as i64), s.zpc[k - 1].clone());
    }
    s
}

/// Sum over k >= kk of y^(k + shift) / (2k + odd)!, bounded geometrically; y = upper end.
fn series_tail(y: &Q, kk: usize, shift: i64, odd: u32) -> Q {
    let n = 2 * kk as u32 + odd;
    let e = (kk as i64 + shift) as u32;
    let ratio = y / iq(((n + 1) * (n + 2)) as i64);
    assert!(ratio < Q::one());
    round_up(&(powq(y, e) / fq(n) / (Q::one() - ratio)))
}

/// Upper bound of Phi(r, x) on the box r in [r], x in [x].
fn phi_upper(r: &Iv, x: &Iv, s: &MadSeries, mu0: &Iv) -> Q {
    let kk = KTERMS;
    let zero = || Iv::point(Q::zero());
    let y = r.pow_nn(2);
    let omx = Iv::new(Q::one() - &x.hi, Q::one() - &x.lo);
    let yp: Vec<Iv> = (0..=kk).map(|k| y.pow_nn(k)).collect();
    let xp: Vec<Iv> = (0..=kk).map(|l| x.pow_nn(l)).collect();
    let op: Vec<Iv> = (0..=kk).map(|l| omx.pow_nn(l)).collect();
    let bern = |coef: &Vec<Q>, k: usize| -> Iv {
        let mut acc = zero();
        for l in 0..=k {
            acc = acc.add(&xp[l].mul(&op[k - l]).scale(&coef[l]));
        }
        acc.tidy()
    };
    let yh = y.hi.clone();
    // P = sum_{k>=1} r^(2k-2) mu0 (alpha_k(x) - M(2k,0)) / (2k)!, the series of
    // (E_0[e^(r y1)|Y|] - mu0 Z)/r^2; each |mu0 alpha_k - mu0 M(2k,0)| <= 1.
    let mut p = zero();
    for k in 1..kk {
        let a = bern(&s.alpha[k], k).sub(&Iv::point(s.mk[k].clone())).mul(mu0);
        p = p.add(&a.mul(&yp[k - 1]).scale(&s.inv_even[k])).tidy();
    }
    let tp = series_tail(&yh, kk, -1, 0);
    p = p.add(&Iv::new(-tp.clone(), tp));
    // X = x mu0 sum_k r^(2k) beta_k(x)/(2k+1)!;  x mu0 beta_k <= 1.
    let mut sb = zero();
    for k in 0..kk {
        sb = sb.add(&bern(&s.beta[k], k).mul(&yp[k]).scale(&s.inv_odd[k])).tidy();
    }
    let xt = x.mul(mu0).mul(&sb).add(&Iv::new(Q::zero(), series_tail(&yh, kk, 0, 1))).tidy();
    // Z and Z'/r (coefficients at most 1/(2k)!).
    let mut z = zero();
    let mut zp = zero();
    for k in 0..kk {
        z = z.add(&yp[k].scale(&s.zc[k])).tidy();
        zp = zp.add(&yp[k].scale(&s.zpc[k])).tidy();
    }
    let tz = series_tail(&yh, kk, 0, 0);
    z = z.add(&Iv::new(Q::zero(), tz.clone()));
    zp = zp.add(&Iv::new(Q::zero(), tz));
    let zinv = z.recip().tidy();
    let m = zp.mul(&zinv).tidy(); // m1(r)/r
    let main = p.sub(&m.mul(&xt)).mul(&zinv).tidy();
    // fmax = (3/2) mu0 / Z * exp(r^2 x m) * sinhc(r sqrt(1-x)).
    let arg = y.mul(x).mul(&m).tidy();
    let mut e = zero();
    for n in 0..20u32 {
        e = e.add(&arg.pow_nn(n as usize).scale(&fq(n).recip())).tidy();
    }
    let eh = &arg.hi;
    let etail = powq(eh, 20) / fq(20) / (Q::one() - eh / iq(21));
    e = e.add(&Iv::new(Q::zero(), round_up(&etail)));
    let w = y.mul(&omx).tidy();
    let mut sh = zero();
    for k in 0..kk {
        sh = sh.add(&w.pow_nn(k).scale(&s.inv_odd[k])).tidy();
    }
    sh = sh.add(&Iv::new(Q::zero(), series_tail(&w.hi, kk, 0, 1)));
    let fmax = mu0.scale(&rq(3, 2)).mul(&zinv).mul(&e).mul(&sh).tidy();
    let total = main.add(&fmax.mul(x).mul(&m.mul(&m))).tidy();
    total.hi
}

fn certify_box(r: Iv, x: Iv, depth: u32, s: &MadSeries, mu0: &Iv, worst: &mut Q, leaves: &mut usize) -> bool {
    let u = phi_upper(&r, &x, s, mu0);
    if u.is_negative() {
        *leaves += 1;
        if u > *worst {
            *worst = u;
        }
        return true;
    }
    if depth == 0 {
        println!("    FAILED box r in [{}, {}], x in [{}, {}]: upper {}",
            decimal(&r.lo, 6, false), decimal(&r.hi, 6, true), decimal(&x.lo, 6, false), decimal(&x.hi, 6, true), decimal(&u, 6, true));
        return false;
    }
    let rm = (&r.lo + &r.hi) / iq(2);
    let xm = (&x.lo + &x.hi) / iq(2);
    let halves_r = [Iv::new(r.lo.clone(), rm.clone()), Iv::new(rm, r.hi.clone())];
    let halves_x = [Iv::new(x.lo.clone(), xm.clone()), Iv::new(xm, x.hi.clone())];
    let mut ok = true;
    for hr in &halves_r {
        for hx in &halves_x {
            ok &= certify_box(hr.clone(), hx.clone(), depth - 1, s, mu0, worst, leaves);
        }
    }
    ok
}

fn part8(mu0: &Iv) {
    println!("[8] Direct certificate of the direction: E_h|Y - E_h Y| - mu0 <= Phi |h|^2 with Phi < 0, all |h| <= 51/50, all e");
    let s = mad_series();
    println!("    PASS: disk moments R(2k+1,0) = S^3 moments E|Y|^(2k+1)/mu0 for k < {}; Z' coefficients consistent", KTERMS);
    // Second-order coefficients at h -> 0 (tiny boxes), against the exact values
    // -1/(30 pi) (e orthogonal to h) and -13/(120 pi) (e along h).
    let tiny = rq(1, 1_000_000);
    let at0 = phi_upper(&Iv::new(Q::zero(), tiny.clone()), &Iv::new(Q::zero(), tiny.clone()), &s, mu0);
    let at1 = phi_upper(&Iv::new(Q::zero(), tiny.clone()), &Iv::new(Q::one() - &tiny, Q::one()), &s, mu0);
    println!("    Phi upper near h = 0: e orthogonal {} (exact -1/(30 pi) = -0.010610330), e along h {} (exact -13/(120 pi) = -0.034483571)",
        decimal(&at0, 9, true), decimal(&at1, 9, true));
    let rmax = rq(51, 50);
    let (nr, nx) = (34i64, 32i64);
    let mut worst = iq(-1);
    let mut leaves = 0usize;
    let mut ok = true;
    for i in 0..nr {
        let r = Iv::new(&rmax * rq(i, nr), &rmax * rq(i + 1, nr));
        for j in 0..nx {
            let x = Iv::new(rq(j, nx), rq(j + 1, nx));
            ok &= certify_box(r.clone(), x, 4, &s, mu0, &mut worst, &mut leaves);
        }
    }
    assert!(ok, "certificate failed");
    println!("    PASS: {} boxes cover [0, 51/50] x [0, 1]; certified sup Phi <= {}", leaves, decimal(&worst, 9, true));
    assert!(worst < -rq(3533, 1_000_000));
    println!("    hence MAD_e(h) <= mu0 - {} |h|^2 <= mu0 - (3533/10^6)(h.e)^2: the direction of the inequality and Section 5's c, certified",
        decimal(&(-&worst), 9, false));
}

// ---------------------------------------------------------------------------
// Part 7: exact Z2 test of the gauge-projection identity Z_T = Tr (A P)^T.

fn z2_case(spatial: [usize; 3], period: usize, sqrt_ws: u64, wt: u64) {
    let ws = sqrt_ws * sqrt_ws;
    // Direct enumeration of the periodic four-dimensional Z2 Wilson lattice.
    let ext = [spatial[0], spatial[1], spatial[2], period];
    let nsite: usize = ext.iter().product();
    let coords = |s: usize| -> [usize; 4] {
        let mut r = s;
        let mut c = [0; 4];
        for k in 0..4 {
            c[k] = r % ext[k];
            r /= ext[k];
        }
        c
    };
    let index = |c: [usize; 4]| -> usize {
        let mut s = 0;
        for k in (0..4).rev() {
            s = s * ext[k] + c[k];
        }
        s
    };
    let step = |s: usize, mu: usize| -> usize {
        let mut c = coords(s);
        c[mu] = (c[mu] + 1) % ext[mu];
        index(c)
    };
    let nlinks = 4 * nsite;
    assert!(nlinks <= 26);
    let mut masks: Vec<(u32, bool)> = Vec::new();
    for s in 0..nsite {
        for mu in 0..4 {
            for nu in mu + 1..4 {
                let mut m = 0u32;
                for (site, dir) in [(s, mu), (step(s, mu), nu), (step(s, nu), mu), (s, nu)] {
                    m ^= 1 << (4 * site + dir);
                }
                masks.push((m, nu < 3));
            }
        }
    }
    let n_sp = masks.iter().filter(|m| m.1).count();
    let n_vt = masks.len() - n_sp;
    let mut hist = vec![vec![0u64; n_vt + 1]; n_sp + 1];
    for bits in 0u32..(1u32 << nlinks) {
        let mut ns = 0;
        let mut nv = 0;
        for &(m, spatial_plaquette) in &masks {
            if (bits & m).count_ones() % 2 == 0 {
                if spatial_plaquette {
                    ns += 1;
                } else {
                    nv += 1;
                }
            }
        }
        hist[ns][nv] += 1;
    }
    let mut direct = BigInt::zero();
    for (i, row) in hist.iter().enumerate() {
        for (j, &count) in row.iter().enumerate() {
            if count > 0 {
                direct += BigInt::from(count) * pow_big(ws, i as u32) * pow_big(wt, j as u32);
            }
        }
    }
    // Transfer matrices on one spatial slice.
    let v: usize = spatial.iter().product();
    let nl = 3 * v;
    let nstates = 1usize << nl;
    let scoords = |s: usize| -> [usize; 3] {
        let mut r = s;
        let mut c = [0; 3];
        for k in 0..3 {
            c[k] = r % spatial[k];
            r /= spatial[k];
        }
        c
    };
    let sindex = |c: [usize; 3]| -> usize {
        let mut s = 0;
        for k in (0..3).rev() {
            s = s * spatial[k] + c[k];
        }
        s
    };
    let sstep = |s: usize, i: usize| -> usize {
        let mut c = scoords(s);
        c[i] = (c[i] + 1) % spatial[i];
        sindex(c)
    };
    let mut smasks = Vec::new();
    for x in 0..v {
        for i in 0..3 {
            for j in i + 1..3 {
                let mut m = 0usize;
                for (site, dir) in [(x, i), (sstep(x, i), j), (sstep(x, j), i), (x, j)] {
                    m ^= 1 << (3 * site + dir);
                }
                smasks.push(m);
            }
        }
    }
    let pos: Vec<u32> = (0..nstates)
        .map(|s| smasks.iter().filter(|&&m| (s & m).count_ones() % 2 == 0).count() as u32)
        .collect();
    let gauge: Vec<usize> = (0..(1usize << v))
        .map(|g| {
            let mut gm = 0usize;
            for x in 0..v {
                for i in 0..3 {
                    if ((g >> x) & 1) ^ ((g >> sstep(x, i)) & 1) == 1 {
                        gm |= 1 << (3 * x + i);
                    }
                }
            }
            gm
        })
        .collect();
    let a = |s: usize, t: usize| -> u128 {
        (sqrt_ws as u128).pow(pos[s] + pos[t]) * (wt as u128).pow(nl as u32 - (s ^ t).count_ones())
    };
    let mut kmat = vec![vec![BigInt::zero(); nstates]; nstates];
    let mut amat = vec![vec![BigInt::zero(); nstates]; nstates];
    for s in 0..nstates {
        for t in 0..nstates {
            let k: u128 = gauge.iter().map(|&gm| a(s, t ^ gm)).sum();
            kmat[s][t] = BigInt::from(k);
            amat[s][t] = BigInt::from(a(s, t));
        }
    }
    let trace_power = |m: &Vec<Vec<BigInt>>, p: usize| -> BigInt {
        let n = m.len();
        let mut acc = m.clone();
        for _ in 1..p - 1 {
            let mut next = vec![vec![BigInt::zero(); n]; n];
            for i in 0..n {
                for k in 0..n {
                    if acc[i][k].is_zero() {
                        continue;
                    }
                    for j in 0..n {
                        next[i][j] += &acc[i][k] * &m[k][j];
                    }
                }
            }
            acc = next;
        }
        let mut tr = BigInt::zero();
        for i in 0..n {
            for j in 0..n {
                tr += &acc[i][j] * &m[j][i];
            }
        }
        tr
    };
    assert!(period >= 2);
    let projected = trace_power(&kmat, period);
    let unprojected = trace_power(&amat, period) * pow_big(2, (v * period) as u32);
    let norm = pow_big(2, nlinks as u32);
    let z = Q::new(direct.clone(), norm.clone());
    let zu = Q::new(unprojected.clone(), norm);
    println!(
        "    spatial {}x{}x{}, period {}, weights spatial {}:1, temporal {}:1: direct ({} fields) Z = {}",
        spatial[0], spatial[1], spatial[2], period, ws, wt, 1u64 << nlinks, z
    );
    println!("        Tr (A P)^T equal: {}; unprojected Tr A^T = {} (differs: {})", projected == direct, zu, unprojected != direct);
    assert!(projected == direct);
    assert!(unprojected != direct);
}

fn part7() {
    println!("[7] Exact Z2 test of Z_T = Tr (A P)^T (probability Haar normalization)");
    // The author's case, as a control of this implementation.
    z2_case([2, 1, 1], 2, 2, 4);
    // New cases: odd period, a spatial direction of extent three, anisotropic weights.
    z2_case([2, 1, 1], 3, 3, 5);
    z2_case([3, 1, 1], 2, 3, 5);
    println!("    PASS: projected trace equals the direct partition in all three cases; the unprojected trace never does");
}

// ---------------------------------------------------------------------------
// Part 8 (exploratory, floating point): the exact worst-case single-link
// influence sup TV over all legal exteriors, compared with E_(beta e) sign(Y).

fn gauss_legendre(n: usize) -> (Vec<f64>, Vec<f64>) {
    let mut x = vec![0.0; n];
    let mut w = vec![0.0; n];
    for i in 0..n {
        let mut z = (std::f64::consts::PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos();
        let mut pp = 1.0;
        for _ in 0..100 {
            let mut p1 = 1.0;
            let mut p2 = 0.0;
            for j in 0..n {
                let p3 = p2;
                p2 = p1;
                p1 = ((2 * j + 1) as f64 * z * p2 - j as f64 * p3) / (j + 1) as f64;
            }
            pp = n as f64 * (z * p1 - p2) / (z * z - 1.0);
            let z1 = z;
            z = z1 - p1 / pp;
            if (z - z1).abs() < 1e-15 {
                break;
            }
        }
        x[i] = z;
        w[i] = 2.0 / ((1.0 - z * z) * pp * pp);
    }
    (x, w)
}

/// Haar partition E exp(r y) on S^3, sum (r^2/4)^j / (j! (j+1)!).
fn z_s3(r: f64) -> f64 {
    let x = r * r / 4.0;
    let mut term = 1.0;
    let mut sum = 1.0;
    for j in 0..60 {
        term *= x / (((j + 1) * (j + 2)) as f64);
        sum += term;
    }
    sum
}

/// (1/pi) times the integral of exp(h1 y1 + h2 y2) over {|y| <= 1, y1 > c1}.
/// The projection of Haar measure on S^3 to a two-plane is uniform on the disk.
fn cap(h1: f64, h2: f64, c1: f64, gl: &(Vec<f64>, Vec<f64>)) -> f64 {
    let phimax = c1.clamp(-1.0, 1.0).acos();
    if phimax == 0.0 {
        return 0.0;
    }
    let mut s = 0.0;
    for (xk, wk) in gl.0.iter().zip(gl.1.iter()) {
        let phi = phimax * (xk + 1.0) / 2.0;
        let (sn, cs) = phi.sin_cos();
        let z = h2 * sn;
        let sinhc = if z.abs() < 1e-8 { 1.0 + z * z / 6.0 } else { z.sinh() / z };
        s += wk * (h1 * cs).exp() * 2.0 * sn * sn * sinhc;
    }
    s * phimax / 2.0 / std::f64::consts::PI
}

/// Total variation between the S^3 laws exp(h.u)/Z and exp(h'.u)/Z in a common plane.
fn tv(h: (f64, f64), hp: (f64, f64), gl: &(Vec<f64>, Vec<f64>)) -> f64 {
    let v = (h.0 - hp.0, h.1 - hp.1);
    let l = (v.0 * v.0 + v.1 * v.1).sqrt();
    if l == 0.0 {
        return 0.0;
    }
    let u = (v.0 / l, v.1 / l);
    let w = (-u.1, u.0);
    let (h1, h2) = (h.0 * u.0 + h.1 * u.1, h.0 * w.0 + h.1 * w.1);
    let (p1, p2) = (hp.0 * u.0 + hp.1 * u.1, hp.0 * w.0 + hp.1 * w.1);
    let zh = z_s3((h.0 * h.0 + h.1 * h.1).sqrt());
    let zp = z_s3((hp.0 * hp.0 + hp.1 * hp.1).sqrt());
    let c1 = (zh / zp).ln() / l;
    cap(h1, h2, c1, gl) / zh - cap(p1, p2, c1, gl) / zp
}

fn part9() {
    println!("[9] EXPLORATORY (f64, not a certificate): worst-case single-link influence over legal exteriors");
    let gl = gauss_legendre(64);
    for r in [0.0, 0.5, 1.02] {
        let rel = (cap(r, 0.0, -1.0, &gl) / z_s3(r) - 1.0).abs();
        assert!(rel < 1e-13);
    }
    let mu0 = 4.0 / (3.0 * std::f64::consts::PI);
    for beta in [0.1683f64, 0.16845, 0.168578527] {
        let esign = tv((beta, 0.0), (-beta, 0.0), &gl);
        let mut best = (0.0f64, 0.0, 0.0, 0.0);
        let mut count = 0usize;
        for lam in [1.0f64, 0.99, 0.95, 0.9, 0.8, 0.6, 0.4] {
            let q = (1.0 - lam * lam).sqrt();
            for ia in -50..=50 {
                let aa = ia as f64 / 10.0;
                for ib in 0..=((50.0 + 10.0 * q).floor() as i64) {
                    let bb = ib as f64 / 10.0;
                    if aa * aa + (bb - q) * (bb - q) > 25.0 + 1e-12 {
                        continue;
                    }
                    let h = (beta * (aa + lam), beta * bb);
                    let hp = (beta * (aa - lam), beta * bb);
                    let t = tv(h, hp, &gl);
                    count += 1;
                    if t > best.0 {
                        best = (t, aa, bb, lam);
                    }
                }
            }
        }
        // Local perturbations of the canceling configuration.
        let mut local_max = 0.0f64;
        for (da, db) in [(0.01, 0.0), (-0.01, 0.0), (0.0, 0.01), (0.005, 0.005)] {
            local_max = local_max.max(tv((beta * (da + 1.0), beta * db), (beta * (da - 1.0), beta * db), &gl));
        }
        let k_refined = beta * mu0 - 0.003533 * beta.powi(3) / 3.0;
        println!(
            "    beta={:.9}: E sign = {:.12}; max TV over {} exteriors = {:.12} at a/beta={:.1}, b/beta={:.1}, |w-w'|/2={:.2}; 14*max = {:.9}; perturbed max {:.12}; proof bound k = {:.12}",
            beta, esign, count, best.0, best.1, best.2, best.3, 14.0 * best.0, local_max, k_refined
        );
    }
}

fn main() {
    println!("YM-R96r independent check of YM-R96 (pin ddee775)");
    let pi = pi_iv();
    let mu0 = Iv::new(iq(4) / (iq(3) * &pi.hi), iq(4) / (iq(3) * &pi.lo));
    println!("[1] pi (Euler, atan 1/2 + atan 1/3) in [{}, {}]", decimal(&pi.lo, 20, false), decimal(&pi.hi, 20, true));
    println!("    mu0 = 4/(3 pi) in [{}, {}]; width {}", decimal(&mu0.lo, 20, false), decimal(&mu0.hi, 20, true),
        (&mu0.hi - &mu0.lo).to_f64().unwrap());
    // Closed-form Haar moments against the values quoted in YM-R96 section 2.
    assert_eq!(even_moment(1), rq(1, 4));
    assert_eq!(even_moment(2), rq(1, 8));
    assert_eq!(even_moment(3), rq(5, 64));
    assert_eq!(odd_ratio(0), Q::one());
    assert_eq!(odd_ratio(1), rq(2, 5));
    assert_eq!(odd_ratio(2), rq(8, 35));
    println!("    PASS: Beta-function moments EY^2=1/4, EY^4=1/8, EY^6=5/64, E|Y|^3=2mu0/5, E|Y|^5=8mu0/35");
    part2(&pi, &mu0);
    part3_4(&mu0, &pi);
    part5_6(&mu0);
    part7();
    part8(&mu0);
    part9();
    println!("ALL EXACT ASSERTIONS PASSED");
}
