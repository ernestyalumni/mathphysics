//! YM-R104r: independent exact checks for the review of YM-R104 (pin b5dbbad).
//!
//! Every inequality below is decided in exact rational arithmetic (num-rational
//! over num-bigint) and enforced by `assert!`. Transcendental numbers enter only
//! through certified rational enclosures: exp by Taylor sums with a Lagrange
//! remainder, log by alternating or artanh series with explicit tails. No
//! floating-point number is used anywhere; decimal output is truncated, not
//! rounded, and is for reading only.
//!
//! Sections:
//!   A. the constants D = 2048, S, the cluster-expansion condition (d+1)S < 1;
//!   B. the validity window 0 < Dh < 1 of bound (1), as an interval in beta;
//!   C. the seed example beta = 1e-4 at L = 2m, with the note's own majorants;
//!   D. the largest beta for which bound (1) gives H_m <= 1/45 for all m >= 3
//!      at L = 2m, and the same for the sharpened bound 12 S L^3 (Dh)^(4m);
//!   E. how far the same method can move the window (remarks, not claims of the note);
//!   F. combinatorics: girth and four-cycle count of the cubic torus, the
//!      plaquette adjacency degree 20 and the link incidences on L^3 x m;
//!   G. an SU(2) single-square transfer computed as exact power series in beta
//!      (Bessel coefficients from Clebsch-Gordan path counts): the leading term
//!      of H_m and of the vacuum correlation C(1);
//!   H. the explicit gap lower bound 4 log(1/(Dh)) against the leading value 4 log(4/beta).

use num_bigint::BigInt;
use num_rational::BigRational;
use num_traits::{One, Signed, Zero};
use std::collections::HashMap;

type Q = BigRational;

fn qi(n: i64) -> Q {
    Q::from_integer(BigInt::from(n))
}

fn qf(n: i64, d: i64) -> Q {
    Q::new(BigInt::from(n), BigInt::from(d))
}

fn pw(x: &Q, k: u32) -> Q {
    let mut r = Q::one();
    for _ in 0..k {
        r = &r * x;
    }
    r
}

fn p10(k: i64) -> Q {
    if k >= 0 {
        pw(&qi(10), k as u32)
    } else {
        Q::one() / pw(&qi(10), (-k) as u32)
    }
}

/// Decimal scientific notation, truncated toward zero to `sig` significant digits.
fn sci(r: &Q, sig: usize) -> String {
    if r.is_zero() {
        return "0".to_string();
    }
    let neg = r.is_negative();
    let a = r.abs();
    let mut e = a.numer().to_string().len() as i64 - a.denom().to_string().len() as i64;
    while a < p10(e) {
        e -= 1;
    }
    while a >= p10(e + 1) {
        e += 1;
    }
    let mant = &a / p10(e) * p10(sig as i64 - 1);
    let digits = mant.to_integer().to_string();
    format!(
        "{}{}.{}e{}",
        if neg { "-" } else { "" },
        &digits[..1],
        &digits[1..],
        e
    )
}

/// Certified enclosure [lo, hi] of exp(x) for rational 0 <= x <= 1:
/// Taylor sum through `order`, remainder at most 3 x^(order+1)/(order+1)!.
fn exp_encl(x: &Q, order: u32) -> (Q, Q) {
    assert!(!x.is_negative() && *x <= Q::one());
    let mut sum = Q::zero();
    let mut term = Q::one();
    for k in 0..=order {
        if k > 0 {
            term = &term * x / qi(k as i64);
        }
        sum = &sum + &term;
    }
    let rem = &term * x / qi(order as i64 + 1) * qi(3);
    (sum.clone(), sum + rem)
}

/// Certified enclosure of log(1 + y) for rational 0 < y < 1: the alternating
/// series has decreasing terms, so S_{2K} <= log(1+y) <= S_{2K+1}.
fn log1p_encl(y: &Q, pairs: u32) -> (Q, Q) {
    assert!(y.is_positive() && *y < Q::one());
    let mut s = Q::zero();
    let mut p = Q::one();
    for k in 1..=(2 * pairs) {
        p = &p * y;
        let t = &p / qi(k as i64);
        if k % 2 == 1 {
            s = s + t;
        } else {
            s = s - t;
        }
    }
    let next = &p * y / qi(2 * pairs as i64 + 1);
    (s.clone(), s + next)
}

/// Certified enclosure of log(x) for rational x > 1, log x = 2 artanh(z),
/// z = (x-1)/(x+1); the tail after `terms` terms is at most z^(2T+1)/((2T+1)(1-z^2)).
fn log_encl(x: &Q, terms: u32) -> (Q, Q) {
    assert!(*x > Q::one());
    let z = (x - Q::one()) / (x + Q::one());
    let z2 = &z * &z;
    let mut s = Q::zero();
    let mut p = z.clone();
    for k in 0..terms {
        s = s + &p / qi(2 * k as i64 + 1);
        p = &p * &z2;
    }
    let tail = &p / (qi(2 * terms as i64 + 1) * (Q::one() - &z2));
    (qi(2) * &s, qi(2) * (s + tail))
}

/// Enclosure of h(beta) = exp(2 beta) - 1 for rational 0 <= beta <= 1/2.
fn h_encl(beta: &Q) -> (Q, Q) {
    let (lo, hi) = exp_encl(&(qi(2) * beta), 8);
    (lo - Q::one(), hi - Q::one())
}

/// Seed condition at L = 2m, m = 3, for a bound of the form pref * S * x^12,
/// x = 2048 h, plus x^4 <= mono, which makes the bound decrease for all m >= 3.
/// `inside` uses upper enclosures; `outside` certifies that the m = 3 bound exceeds 1/45.
fn seed_inside(beta: &Q, pref: &Q, mono: &Q, s_hi: &Q) -> bool {
    let (_, h_hi) = h_encl(beta);
    let x = qi(2048) * h_hi;
    pw(&x, 4) <= *mono && pref * s_hi * pw(&x, 12) <= qf(1, 45)
}

fn seed_outside(beta: &Q, pref: &Q, s_lo: &Q) -> bool {
    let (h_lo, _) = h_encl(beta);
    let x = qi(2048) * h_lo;
    pref * s_lo * pw(&x, 12) > qf(1, 45)
}

fn round_down_14(r: &Q) -> Q {
    let scale = p10(14);
    Q::new((r * &scale).to_integer(), scale.to_integer())
}

fn seed_window(pref: &Q, mono: &Q, s_lo: &Q, s_hi: &Q, steps: u32) -> (Q, Q) {
    let mut lo = qf(1, 10000);
    let mut hi = qf(244, 1_000_000);
    assert!(seed_inside(&lo, pref, mono, s_hi));
    assert!(seed_outside(&hi, pref, s_lo));
    for _ in 0..steps {
        let mid = round_down_14(&((&lo + &hi) / qi(2)));
        if mid <= lo || mid >= hi {
            break;
        }
        if seed_inside(&mid, pref, mono, s_hi) {
            lo = mid;
        } else if seed_outside(&mid, pref, s_lo) {
            hi = mid;
        } else {
            break;
        }
    }
    (lo, hi)
}

// ---------------------------------------------------------------- F. graphs

fn torus3_neighbors(l: usize) -> Vec<Vec<usize>> {
    let idx = |x: [usize; 3]| (x[0] * l + x[1]) * l + x[2];
    let mut nb = vec![Vec::new(); l * l * l];
    for a in 0..l {
        for b in 0..l {
            for c in 0..l {
                let x = [a, b, c];
                for i in 0..3 {
                    for s in [1, l - 1] {
                        let mut y = x;
                        y[i] = (y[i] + s) % l;
                        nb[idx(x)].push(idx(y));
                    }
                }
            }
        }
    }
    nb
}

fn girth(nb: &[Vec<usize>]) -> usize {
    let n = nb.len();
    let mut best = usize::MAX;
    for s in 0..n {
        let mut dist = vec![usize::MAX; n];
        let mut parent = vec![usize::MAX; n];
        let mut queue = std::collections::VecDeque::new();
        dist[s] = 0;
        queue.push_back(s);
        while let Some(u) = queue.pop_front() {
            for &w in &nb[u] {
                if dist[w] == usize::MAX {
                    dist[w] = dist[u] + 1;
                    parent[w] = u;
                    queue.push_back(w);
                } else if parent[u] != w {
                    best = best.min(dist[u] + dist[w] + 1);
                }
            }
        }
    }
    best
}

/// Number of 4-cycles of a simple graph: (1/4) sum over ordered pairs u != w of
/// C(c(u,w), 2), c = number of common neighbors (each 4-cycle has two diagonals).
fn four_cycles(nb: &[Vec<usize>]) -> u64 {
    let mut total: u64 = 0;
    for u in 0..nb.len() {
        let mut c: HashMap<usize, u64> = HashMap::new();
        for &v in &nb[u] {
            for &w in &nb[v] {
                if w != u {
                    *c.entry(w).or_insert(0) += 1;
                }
            }
        }
        for (_, k) in c {
            total += k * (k - 1) / 2;
        }
    }
    assert_eq!(total % 4, 0);
    total / 4
}

fn triangles(nb: &[Vec<usize>]) -> u64 {
    let mut t = 0u64;
    for u in 0..nb.len() {
        for &v in &nb[u] {
            for &w in &nb[v] {
                if w != u && nb[w].contains(&u) {
                    t += 1;
                }
            }
        }
    }
    t / 6
}

/// Plaquettes of the periodic lattice L^3 x m. Returns (number of plaquettes,
/// min and max adjacency degree, link-incidence pattern verified).
fn plaquette_check(l: usize, m: usize) -> (usize, usize, usize, bool) {
    let dims = [l, l, l, m];
    let nsites = l * l * l * m;
    let site = |x: [usize; 4]| ((x[0] * l + x[1]) * l + x[2]) * m + x[3];
    let shift = |x: [usize; 4], mu: usize| {
        let mut y = x;
        y[mu] = (y[mu] + 1) % dims[mu];
        y
    };
    let mut plaqs: Vec<([usize; 4], usize, usize, usize)> = Vec::new();
    for a in 0..l {
        for b in 0..l {
            for c in 0..l {
                for t in 0..m {
                    let x = [a, b, c, t];
                    for mu in 0..4 {
                        for nu in (mu + 1)..4 {
                            let links = [
                                site(x) * 4 + mu,
                                site(shift(x, mu)) * 4 + nu,
                                site(shift(x, nu)) * 4 + mu,
                                site(x) * 4 + nu,
                            ];
                            plaqs.push((links, mu, nu, t));
                        }
                    }
                }
            }
        }
    }
    let mut by_link = vec![Vec::new(); nsites * 4];
    let mut ok = true;
    for (p, (links, _, _, _)) in plaqs.iter().enumerate() {
        let mut s = links.to_vec();
        s.sort();
        s.dedup();
        ok &= s.len() == 4;
        for &k in links {
            by_link[k].push(p);
        }
    }
    // Link incidences: a temporal link lies in exactly 6 plaquettes, all vertical
    // and at its own cut; a spatial link lies in 4 horizontal and 2 vertical ones.
    for (k, ps) in by_link.iter().enumerate() {
        let dir = k % 4;
        let t = (k / 4) % m;
        if dir == 3 {
            ok &= ps.len() == 6;
            for &p in ps {
                let (_, _, nu, tp) = plaqs[p];
                ok &= nu == 3 && tp == t;
            }
        } else {
            let vert = ps.iter().filter(|&&p| plaqs[p].2 == 3).count();
            let hor = ps.len() - vert;
            ok &= vert == 2 && hor == 4;
        }
    }
    let mut dmin = usize::MAX;
    let mut dmax = 0;
    for (p, (links, _, _, _)) in plaqs.iter().enumerate() {
        let mut adj: Vec<usize> = Vec::new();
        for &k in links {
            for &q in &by_link[k] {
                if q != p {
                    adj.push(q);
                }
            }
        }
        adj.sort();
        adj.dedup();
        dmin = dmin.min(adj.len());
        dmax = dmax.max(adj.len());
    }
    (plaqs.len(), dmin, dmax, ok)
}

// ---------------------------------------------------------------- G. series

type Ser = Vec<Q>;
type Mat = Vec<Vec<Ser>>;

fn s_zero(n: usize) -> Ser {
    vec![Q::zero(); n + 1]
}

fn s_one(n: usize) -> Ser {
    let mut s = s_zero(n);
    s[0] = Q::one();
    s
}

fn s_add(a: &Ser, b: &Ser) -> Ser {
    a.iter().zip(b).map(|(x, y)| x + y).collect()
}

fn s_sub(a: &Ser, b: &Ser) -> Ser {
    a.iter().zip(b).map(|(x, y)| x - y).collect()
}

fn s_scale(a: &Ser, c: &Q) -> Ser {
    a.iter().map(|x| x * c).collect()
}

fn s_mul(a: &Ser, b: &Ser) -> Ser {
    let n = a.len() - 1;
    let mut c = s_zero(n);
    for i in 0..=n {
        if a[i].is_zero() {
            continue;
        }
        for j in 0..=(n - i) {
            if b[j].is_zero() {
                continue;
            }
            c[i + j] = &c[i + j] + &a[i] * &b[j];
        }
    }
    c
}

fn s_div(f: &Ser, g: &Ser) -> Ser {
    let n = f.len() - 1;
    assert!(!g[0].is_zero());
    let mut q = s_zero(n);
    for k in 0..=n {
        let mut acc = f[k].clone();
        for j in 0..k {
            acc = acc - &q[j] * &g[k - j];
        }
        q[k] = acc / &g[0];
    }
    q
}

/// log f for a series with f(0) = 1, from f g' = f'.
fn s_log(f: &Ser) -> Ser {
    let n = f.len() - 1;
    assert!(f[0] == Q::one());
    let mut g = s_zero(n);
    for k in 1..=n {
        let mut acc = f[k].clone();
        for j in 1..k {
            acc = acc - qi(j as i64) * &g[j] * &f[k - j] / qi(k as i64);
        }
        g[k] = acc;
    }
    g
}

fn m_mul(a: &Mat, b: &Mat) -> Mat {
    let d = a.len();
    let n = a[0][0].len() - 1;
    let mut c = vec![vec![s_zero(n); d]; d];
    for i in 0..d {
        for k in 0..d {
            if a[i][k].iter().all(|x| x.is_zero()) {
                continue;
            }
            for j in 0..d {
                c[i][j] = s_add(&c[i][j], &s_mul(&a[i][k], &b[k][j]));
            }
        }
    }
    c
}

fn m_trace(a: &Mat) -> Ser {
    let n = a[0][0].len() - 1;
    let mut t = s_zero(n);
    for (i, row) in a.iter().enumerate() {
        t = s_add(&t, &row[i]);
    }
    t
}

fn m_pow(a: &Mat, k: usize) -> Mat {
    let mut r = a.clone();
    for _ in 1..k {
        r = m_mul(&r, a);
    }
    r
}

/// a_p(beta) = Integral exp(beta tau(U)) chi_p(U) dU over SU(2) (probability Haar),
/// tau = Tr/2, chi_p the character of spin p/2. Since tau = chi_1/2,
/// Integral tau^k chi_p = 2^-k (multiplicity of spin p/2 in (spin 1/2)^k), the
/// number of +-1 paths from 0 to p of length k that stay >= 0.
fn su2_coeffs(pmax: usize, n: usize) -> Vec<Ser> {
    let width = pmax.max(n) + 2;
    let mut paths = vec![vec![BigInt::zero(); width]; n + 1];
    paths[0][0] = BigInt::one();
    for k in 0..n {
        for p in 0..width - 1 {
            if paths[k][p].is_zero() {
                continue;
            }
            let v = paths[k][p].clone();
            paths[k + 1][p + 1] += &v;
            if p > 0 {
                paths[k + 1][p - 1] += &v;
            }
        }
    }
    let mut out = Vec::new();
    for p in 0..=pmax {
        let mut s = s_zero(n);
        let mut fact = BigInt::one();
        for k in 0..=n {
            if k > 0 {
                fact *= BigInt::from(2 * k as i64);
            }
            if p < width {
                s[k] = Q::new(paths[k][p].clone(), fact.clone());
            }
        }
        out.push(s);
    }
    out
}

/// Single SU(2) square (4 links, 1 face) times a periodic time circle, Wilson weight
/// exp(beta tau) on all 4 vertical plaquettes per cut and on the face at every slice.
/// Physical states are class functions of the holonomy, basis chi_0..chi_nb.
/// Returns T = E M, T_O = E M O and T_OO = E M O O, with E = diag((a_k/(k+1))^4)
/// (electric transfer, temporal links integrated) and M, O multiplication by
/// exp(beta tau(W)) and by tau(W) = chi_1(W)/2.
fn square_model(n: usize, nb: usize) -> (Mat, Mat, Mat) {
    let a = su2_coeffs(2 * nb + 2, n);
    let d = nb + 1;
    let mut e = Vec::new();
    for k in 0..d {
        let c = s_scale(&a[k], &qf(1, k as i64 + 1));
        let c2 = s_mul(&c, &c);
        e.push(s_mul(&c2, &c2));
    }
    let mut mm: Mat = vec![vec![s_zero(n); d]; d];
    for k in 0..d {
        for j in 0..d {
            let lo = if k > j { k - j } else { j - k };
            let mut p = lo;
            while p <= k + j {
                mm[k][j] = s_add(&mm[k][j], &a[p]);
                p += 2;
            }
        }
    }
    let mut o: Mat = vec![vec![s_zero(n); d]; d];
    for k in 0..d {
        for j in 0..d {
            if k + 1 == j || j + 1 == k {
                o[k][j] = s_scale(&s_one(n), &qf(1, 2));
            }
        }
    }
    let diag_e = |x: &Mat| -> Mat {
        let mut y = x.clone();
        for k in 0..d {
            for j in 0..d {
                y[k][j] = s_mul(&e[k], &x[k][j]);
            }
        }
        y
    };
    let mo = m_mul(&mm, &o);
    let moo = m_mul(&mo, &o);
    (diag_e(&mm), diag_e(&mo), diag_e(&moo))
}

fn h_series(m: usize, n: usize, nb: usize) -> Ser {
    let (t, _, _) = square_model(n, nb);
    let tm = m_pow(&t, m);
    let t2m = m_mul(&tm, &tm);
    let zm = m_trace(&tm);
    let z2m = m_trace(&t2m);
    s_sub(&s_scale(&s_log(&zm), &qi(2)), &s_log(&z2m))
}

fn corr_series(m: usize, n: usize, nb: usize) -> (Ser, Ser) {
    let (t, to, too) = square_model(n, nb);
    let tm1 = m_pow(&t, m - 1);
    let tm2 = m_pow(&t, m - 2);
    let z = m_trace(&m_mul(&t, &tm1));
    let o1 = s_div(&m_trace(&m_mul(&to, &tm1)), &z);
    let oo = s_div(&m_trace(&m_mul(&too, &tm1)), &z);
    let o0o1 = s_div(&m_trace(&m_mul(&m_mul(&to, &to), &tm2)), &z);
    let mean2 = s_mul(&o1, &o1);
    (s_sub(&oo, &mean2), s_sub(&o0o1, &mean2))
}

fn show_ser(name: &str, s: &Ser, from: usize) {
    for (k, c) in s.iter().enumerate().skip(from) {
        println!("  {name}[beta^{k}] = {c}  (= {})", sci(c, 10));
    }
}

fn main() {
    println!("YM-R104r exact checks (review of YM-R104 at b5dbbad)");
    println!();

    // ------------------------------------------------------------ A
    println!("A. Constants of bound (1)");
    let (e_lo, e_hi) = exp_encl(&qi(1), 22);
    assert!(e_hi < qf(11, 4));
    println!("  e in [{}, {}], e < 11/4: true", sci(&e_lo, 16), sci(&e_hi, 16));
    let dd = qi(2048);
    assert!(qi(400) * &e_hi < dd);
    let s_of = |e: &Q, d: &Q| e / (d - qi(400) * e);
    let s_lo = s_of(&e_lo, &dd);
    let s_hi = s_of(&e_hi, &dd);
    println!("  400e/D < 1: true (400e/D <= {})", sci(&(qi(400) * &e_hi / &dd), 8));
    println!("  S = (e/D)/(1-400e/D) in [{}, {}]", sci(&s_lo, 10), sci(&s_hi, 10));
    assert!(s_hi <= qf(11, 3792));
    println!("  S <= 11/3792 = {}: true", sci(&qf(11, 3792), 10));
    let kp = qi(21) * &s_hi;
    assert!(kp < Q::one());
    println!("  (d+1) S with d = 20: <= {} < 1: true", sci(&kp, 8));
    println!();

    // ------------------------------------------------------------ B
    println!("B. Validity window of (1): 0 < Dh < 1  <=>  0 < beta < beta_* = (1/2) log(1 + 1/2048)");
    let (l_lo, l_hi) = log1p_encl(&qf(1, 2048), 4);
    let bstar_lo = &l_lo / qi(2);
    let bstar_hi = &l_hi / qi(2);
    println!("  beta_* in [{}, {}]", sci(&bstar_lo, 14), sci(&bstar_hi, 14));
    assert!(bstar_lo > qf(24408, 100_000_000) && bstar_hi < qf(24409, 100_000_000));
    println!("  hence 2.4408e-4 < beta_* < 2.4409e-4");
    println!();

    // ------------------------------------------------------------ C
    println!("C. Seed example beta = 1e-4 at L = 2m: bound (1) = 24 S L^3 m x^(4m) = 192 S m^4 x^(4m), x = Dh");
    let b0 = qf(1, 10000);
    let (h_lo, h_hi) = h_encl(&b0);
    assert!(h_hi <= qf(1, 4999));
    println!("  h(1e-4) in [{}, {}] <= 1/4999 = {}: true", sci(&h_lo, 14), sci(&h_hi, 14), sci(&qf(1, 4999), 14));
    let x_hi = &dd * &h_hi;
    println!("  x = Dh <= {}", sci(&x_hi, 12));
    for m in 3u32..=8 {
        let l3 = pw(&qi(2 * m as i64), 3);
        let b = qi(24) * &s_hi * l3 * qi(m as i64) * pw(&x_hi, 4 * m);
        println!("  m = {m}: H_m <= {}", sci(&b, 6));
        if m == 3 {
            assert!(b < qf(1, 45));
        }
    }
    let note_b3 = qi(192) * qf(11, 3792) * qi(81) * pw(&qf(2048, 4999), 12);
    assert!(note_b3 < qf(1, 45));
    println!("  note's majorant at m = 3: 192 (11/3792) 3^4 (2048/4999)^12 = {} < 1/45: true", sci(&note_b3, 10));
    let ratio = pw(&qf(4, 3), 4) * pw(&qf(2048, 4999), 4);
    assert!(ratio < Q::one());
    println!("  one-step ratio bound (4/3)^4 (2048/4999)^4 = {} < 1: true", sci(&ratio, 10));
    println!();

    // ------------------------------------------------------------ D
    println!("D. Largest beta for which the bound gives H_m <= 1/45 for every m >= 3 at L = 2m");
    // (1): 192 S m^4 x^(4m); m = 3 prefactor 192*81; decreasing in m >= 3 if (4/3)^4 x^4 <= 1.
    let (w1_lo, w1_hi) = seed_window(&qi(192 * 81), &qf(81, 256), &s_lo, &s_hi, 60);
    println!("  from (1) as stated:       beta_seed in [{}, {}]", sci(&w1_lo, 10), sci(&w1_hi, 10));
    // sharpened: 12 S L^3 x^(4m) = 96 S m^3 x^(4m); m = 3 prefactor 96*27; decreasing if (4/3)^3 x^4 <= 1.
    let (w2_lo, w2_hi) = seed_window(&qi(96 * 27), &qf(27, 64), &s_lo, &s_hi, 60);
    println!("  from 12 S L^3 (Dh)^(4m):  beta_seed in [{}, {}]", sci(&w2_lo, 10), sci(&w2_hi, 10));
    println!("  (at the lower end the condition is certified with upper enclosures, including the");
    println!("   monotonicity in m; at the upper end the m = 3 bound is certified to exceed 1/45)");
    println!();

    // ------------------------------------------------------------ E
    println!("E. Remarks on the window obtainable by the same method (not claims of the note)");
    // With KP weight |A| the condition is (d+1) e/(D - 400 e) <= 1, i.e. D >= 421 e.
    assert!(qi(421) * &e_hi <= qi(1145));
    assert!(qi(421) * &e_lo > qi(1144));
    let s1145 = s_of(&e_hi, &qi(1145));
    assert!(qi(21) * &s1145 <= Q::one());
    let (l2_lo, _) = log1p_encl(&qf(1, 1145), 4);
    println!("  smallest integer D with (d+1)S <= 1: D = 1145 ((d+1)S <= {}); window beta < (1/2)log(1+1/1145), > {}",
        sci(&(qi(21) * &s1145), 8), sci(&(&l2_lo / qi(2)), 8));
    // KP weight a|A|: y e^a (21 + 400 a) <= a, so y = a e^-a / (21 + 400 a) is admissible; a = 41/200.
    let a = qf(41, 200);
    let (_, ea_hi) = exp_encl(&a, 20);
    let y_lo = &a / (&ea_hi * (qi(21) + qi(400) * &a));
    let (l3_lo, _) = log1p_encl(&y_lo, 4);
    println!("  KP weight a|A| with a = 41/200: admissible tilt y >= {} (1/y <= {}); window beta > {}",
        sci(&y_lo, 8), sci(&(Q::one() / &y_lo), 8), sci(&(&l3_lo / qi(2)), 8));
    println!();

    // ------------------------------------------------------------ F
    println!("F. Combinatorics");
    for l in 3usize..=8 {
        let nb = torus3_neighbors(l);
        let simple = nb.iter().enumerate().all(|(u, v)| {
            let mut s = v.clone();
            s.sort();
            s.dedup();
            s.len() == 6 && !s.contains(&u)
        });
        let g = girth(&nb);
        let c4 = four_cycles(&nb);
        let l3 = (l * l * l) as u64;
        let expected = 3 * l3 + if l == 4 { 3 * (l * l) as u64 } else { 0 };
        if l == 3 {
            let t = triangles(&nb);
            println!("  L = 3: simple {simple}, girth {g}, triangles {t} (= 3 L^2 = 27 straight windings)");
            assert!(simple && g == 3 && t == 27);
        } else {
            println!("  L = {l}: simple {simple}, girth {g}, four-cycles {c4}, 3L^3 + [L=4] 3L^2 = {expected}");
            assert!(simple && g == 4 && c4 == expected);
        }
    }
    for (l, m) in [(4usize, 2usize), (4, 3), (4, 6), (5, 3), (6, 3)] {
        let (np, dmin, dmax, ok) = plaquette_check(l, m);
        println!("  L^3 x m = {l}^3 x {m}: plaquettes {np} (6 L^3 m = {}), adjacency degree in [{dmin}, {dmax}], link incidences ok: {ok}",
            6 * l * l * l * m);
        // At m = 2 the two vertical plaquettes over one spatial edge share both
        // spatial links, so the degree drops; the note assumes m >= 3.
        assert!(np == 6 * l * l * l * m && dmax <= 20 && ok && (m < 3 || dmin == 20));
    }
    println!();

    // ------------------------------------------------------------ G
    println!("G. SU(2) square x periodic time, exact series in beta");
    let a_test = su2_coeffs(2, 6);
    println!("  a_0 = 1 + beta^2/8 + ...: {} {}", a_test[0][2], a_test[0][4]);
    println!("  a_1/2 = beta/4 + ...: {}", &a_test[1][1] / qi(2));
    for m in [3usize, 4, 5] {
        let n = 4 * m + 2;
        let h = h_series(m, n, n / 4 + 2);
        for k in 0..4 * m {
            assert!(h[k].is_zero(), "nonzero H_m coefficient below 4m");
        }
        assert!(h[4 * m] == qi(2) / pw(&qi(4), 4 * m as u32));
        println!("  m = {m}: coefficients of H_m vanish below beta^{}; leading 2 (1/4)^{} verified", 4 * m, 4 * m);
        show_ser("H", &h, 4 * m);
        if m == 3 {
            let h2 = h_series(m, n, n / 2 + 2);
            assert!(h == h2);
            println!("  m = 3: identical series with the larger truncation n_b = {}", n / 2 + 2);
        }
    }
    let (c0a, c1a) = corr_series(5, 8, 6);
    let (c0b, c1b) = corr_series(6, 8, 6);
    assert!(c0a == c0b && c1a == c1b);
    for k in 0..4 {
        assert!(c1a[k].is_zero());
    }
    assert!(c1a[4] == qf(1, 1024));
    assert!(c0a[0] == qf(1, 4));
    println!("  vacuum C(0), C(1) through beta^8 (periods 5 and 6 agree):");
    show_ser("C0", &c0a, 0);
    show_ser("C1", &c1a, 0);
    println!("  C(0) = 1/4 + O(beta), C(1) = (1/4)(beta/4)^4 + O(beta^5): verified");
    println!();

    // ------------------------------------------------------------ H
    println!("H. Explicit gap lower bound Delta >= 4 log(1/(Dh)) at beta = 1e-4");
    let (lg_lo, _) = log_encl(&qf(4999, 2048), 40);
    let gap_lo = qi(4) * &lg_lo;
    println!("  Delta >= 4 log(4999/2048) >= {}", sci(&gap_lo, 8));
    let (l2a_lo, l2a_hi) = log_encl(&qi(2), 40);
    let (lr_lo, lr_hi) = log_encl(&qf(40000, 32768), 40);
    let lead_lo = qi(4) * (qi(15) * &l2a_lo + &lr_lo);
    let lead_hi = qi(4) * (qi(15) * &l2a_hi + &lr_hi);
    println!("  leading-order value 4 log(4/beta) = 4 log 40000 in [{}, {}]", sci(&lead_lo, 8), sci(&lead_hi, 8));
    let (l10_lo, l10_hi) = log_encl(&qi(10), 60);
    let logb_lo = qi(4) * &l10_lo;
    let logb_hi = qi(4) * &l10_hi;
    println!("  |log beta| = 4 log 10 in [{}, {}]; explicit ratio Delta/|log beta| >= {}",
        sci(&logb_lo, 8), sci(&logb_hi, 8), sci(&(&gap_lo / &logb_hi), 6));
    println!();
    println!("ALL ASSERTIONS PASSED");
}
