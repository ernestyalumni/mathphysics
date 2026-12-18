//! YM-FFFO dense check.
//!
//! A second, independent implementation of the free-field overlap computation
//! on the periodic lattice of side 8 in dimension 4, written from the
//! specification alone. Standard library only, single thread.
//!
//! Model. A real variable A[x][mu] on every link. Plaquette flux for mu < nu:
//!   f[x][mu,nu] = A[x][mu] + A[x+e_mu][nu] - A[x+e_nu][mu] - A[x][nu].
//! Q(A) = sum over plaquettes of f^2 = A^T Q A. The regularized Gaussian prior
//! has covariance Sigma = (Q + eps I)^(-1).
//!
//! Method.
//! 1. Momentum space. For the plane wave A[x][mu] = a_mu exp(i k.x) the flux is
//!      exp(i k.x) (c_mu a_nu - c_nu a_mu),   c_mu = exp(i k_mu) - 1,
//!    and collecting the plaquettes that contain a given link gives the symbol
//!      K(k)_{mu nu} = (s + eps) delta_{mu nu} - c_mu conj(c_nu),
//!      s = sum_mu |c_mu|^2 = sum_mu 4 sin^2(k_mu / 2),
//!    a 4 x 4 Hermitian matrix of the form (scalar) - (rank one), whose
//!    inverse is
//!      K(k)^(-1) = (I + c c^dagger / eps) / (s + eps).
//!    The inverse is transformed back by direct summation over the 4096
//!    momenta:
//!      S[mu][nu][r] = Cov(A[x][mu], A[x+r][nu])
//!                   = N^(-4) sum_k Re( K(k)^(-1)_{mu nu} exp(-i k.r) ).
//!    The closed form is checked for every momentum in two ways: the product
//!    K K^(-1) - I, and a numerical inversion of K as a real symmetric 8 x 8
//!    matrix.
//! 2. Position space. The conditional variances are the standard Gaussian
//!    formulas, evaluated with dense matrices and a hand-written Cholesky
//!    factorization:
//!      V_F(P) = a_V^T [ (Q + eps I)_VV ]^(-1) a_V,
//!      V_G(P) = a^T Sigma a - u^T G^(-1) u,  G = B Sigma B^T,  u = B Sigma a.
//!
//! Arithmetic. The covariance has entries of order 1 / eps (pure-gauge and
//! constant modes) while the wanted quantities are of order 1, so plain
//! double precision would lose about -log10(eps) digits. All linear algebra
//! is therefore done in double-double arithmetic (about 31 digits), which is
//! exact enough that the only remaining error is the extrapolation in eps.
//! For N = 8 every phase is an eighth root of unity, so the trigonometric
//! table needs only sqrt(1/2).

use std::ops::{Add, Div, Mul, Neg, Sub};
use std::time::Instant;

/// Lattice side. The site index packs the four coordinates in 3 bits each.
const N: usize = 8;
/// Number of sites, N^4.
const NS: usize = 4096;
/// Number of links.
const NL: usize = 4 * NS;
/// Number of coarse sites, (N / 2)^4.
const NCS: usize = 256;
/// Number of coarse links.
const NCL: usize = 4 * NCS;
/// Marker for "not in the cube".
const NONE: usize = usize::MAX;

// ---------------------------------------------------------------------------
// Double-double arithmetic
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug)]
struct Dd {
    hi: f64,
    lo: f64,
}

#[inline(always)]
fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let s = a + b;
    let bb = s - a;
    let e = (a - (s - bb)) + (b - bb);
    (s, e)
}

#[inline(always)]
fn quick_two_sum(a: f64, b: f64) -> (f64, f64) {
    let s = a + b;
    let e = b - (s - a);
    (s, e)
}

#[inline(always)]
fn split(a: f64) -> (f64, f64) {
    let t = 134217729.0 * a;
    let hi = t - (t - a);
    let lo = a - hi;
    (hi, lo)
}

#[inline(always)]
fn two_prod(a: f64, b: f64) -> (f64, f64) {
    let p = a * b;
    let (ah, al) = split(a);
    let (bh, bl) = split(b);
    let e = ((ah * bh - p) + ah * bl + al * bh) + al * bl;
    (p, e)
}

impl Dd {
    const ZERO: Dd = Dd { hi: 0.0, lo: 0.0 };
    const ONE: Dd = Dd { hi: 1.0, lo: 0.0 };

    #[inline(always)]
    fn from_f64(x: f64) -> Dd {
        Dd { hi: x, lo: 0.0 }
    }

    #[inline(always)]
    fn to_f64(self) -> f64 {
        self.hi + self.lo
    }

    /// Square root by one Newton correction of the double-precision value.
    /// The caller checks positivity.
    fn sqrt(self) -> Dd {
        if self.hi <= 0.0 {
            return Dd::ZERO;
        }
        let x = 1.0 / self.hi.sqrt();
        let ax = self.hi * x;
        let axd = Dd::from_f64(ax);
        let corr = (self - axd * axd).hi * (x * 0.5);
        let (hi, lo) = two_sum(ax, corr);
        Dd { hi, lo }
    }
}

impl Add for Dd {
    type Output = Dd;
    #[inline(always)]
    fn add(self, o: Dd) -> Dd {
        let (s1, s2) = two_sum(self.hi, o.hi);
        let (t1, t2) = two_sum(self.lo, o.lo);
        let s2 = s2 + t1;
        let (s1, s2) = quick_two_sum(s1, s2);
        let s2 = s2 + t2;
        let (hi, lo) = quick_two_sum(s1, s2);
        Dd { hi, lo }
    }
}

impl Neg for Dd {
    type Output = Dd;
    #[inline(always)]
    fn neg(self) -> Dd {
        Dd {
            hi: -self.hi,
            lo: -self.lo,
        }
    }
}

impl Sub for Dd {
    type Output = Dd;
    #[inline(always)]
    fn sub(self, o: Dd) -> Dd {
        self + (-o)
    }
}

impl Mul for Dd {
    type Output = Dd;
    #[inline(always)]
    fn mul(self, o: Dd) -> Dd {
        let (p1, p2) = two_prod(self.hi, o.hi);
        let p2 = p2 + (self.hi * o.lo + self.lo * o.hi);
        let (hi, lo) = quick_two_sum(p1, p2);
        Dd { hi, lo }
    }
}

impl Div for Dd {
    type Output = Dd;
    fn div(self, o: Dd) -> Dd {
        let q1 = self.hi / o.hi;
        let r = self - o * Dd::from_f64(q1);
        let q2 = r.hi / o.hi;
        let r = r - o * Dd::from_f64(q2);
        let q3 = r.hi / o.hi;
        let (q1, q2) = quick_two_sum(q1, q2);
        Dd { hi: q1, lo: q2 } + Dd::from_f64(q3)
    }
}

fn dot(a: &[Dd], b: &[Dd]) -> Dd {
    let mut acc = Dd::ZERO;
    for i in 0..a.len() {
        acc = acc + a[i] * b[i];
    }
    acc
}

/// Twelve significant digits.
fn fmt(x: Dd) -> String {
    format!("{:.11e}", x.to_f64())
}

fn fmt64(x: f64) -> String {
    format!("{:.3e}", x)
}

fn tag(ok: bool) -> &'static str {
    if ok {
        "[pass]"
    } else {
        "[FAIL]"
    }
}

// ---------------------------------------------------------------------------
// Dense Cholesky (lower triangle, row-major full storage)
// ---------------------------------------------------------------------------

/// In-place factorization A = L L^T. Only the lower triangle is read and
/// written. Returns the index of the first non-positive pivot on failure.
fn cholesky(a: &mut [Dd], n: usize) -> Result<(), usize> {
    let mut col = vec![Dd::ZERO; n];
    for k in 0..n {
        let d = a[k * n + k];
        if !(d.hi > 0.0) {
            return Err(k);
        }
        let lkk = d.sqrt();
        a[k * n + k] = lkk;
        let inv = Dd::ONE / lkk;
        for i in (k + 1)..n {
            let v = a[i * n + k] * inv;
            a[i * n + k] = v;
            col[i] = v;
        }
        for i in (k + 1)..n {
            let lik = col[i];
            let row = &mut a[i * n + k + 1..i * n + i + 1];
            for (j, e) in row.iter_mut().enumerate() {
                *e = *e - lik * col[k + 1 + j];
            }
        }
    }
    Ok(())
}

/// Solves L w = b.
fn forward_solve(l: &[Dd], n: usize, b: &[Dd]) -> Vec<Dd> {
    let mut w = vec![Dd::ZERO; n];
    for i in 0..n {
        let mut acc = b[i];
        let row = &l[i * n..i * n + i];
        for j in 0..i {
            acc = acc - row[j] * w[j];
        }
        w[i] = acc / l[i * n + i];
    }
    w
}

/// Solves L^T x = w.
fn backward_solve(l: &[Dd], n: usize, w: &[Dd]) -> Vec<Dd> {
    let mut x = w.to_vec();
    for i in (0..n).rev() {
        let xi = x[i] / l[i * n + i];
        x[i] = xi;
        let row = &l[i * n..i * n + i];
        for j in 0..i {
            x[j] = x[j] - row[j] * xi;
        }
    }
    x
}

// ---------------------------------------------------------------------------
// Fine lattice geometry
// ---------------------------------------------------------------------------

fn site_of(x: [usize; 4]) -> usize {
    (x[0] % N) | ((x[1] % N) << 3) | ((x[2] % N) << 6) | ((x[3] % N) << 9)
}

fn coords_of(s: usize) -> [usize; 4] {
    [s & 7, (s >> 3) & 7, (s >> 6) & 7, (s >> 9) & 7]
}

/// Site x + e_mu.
fn shift(s: usize, mu: usize) -> usize {
    let sh = 3 * mu;
    let c = (s >> sh) & 7;
    (s & !(7 << sh)) | (((c + 1) & 7) << sh)
}

/// Index of the displacement x2 - x1 (componentwise modulo N).
#[inline(always)]
fn displacement(s1: usize, s2: usize) -> usize {
    let mut r = 0;
    for i in 0..4 {
        let sh = 3 * i;
        let a = (s1 >> sh) & 7;
        let b = (s2 >> sh) & 7;
        r |= ((b + 8 - a) & 7) << sh;
    }
    r
}

/// Covariance of two link variables from the displacement table.
/// Link index = 4 * site + direction.
#[inline(always)]
fn cov(tab: &[Dd], l1: usize, l2: usize) -> Dd {
    let r = displacement(l1 >> 2, l2 >> 2);
    tab[r * 16 + (l1 & 3) * 4 + (l2 & 3)]
}

/// The four links of the fine plaquette (x; mu < nu) with their signs.
fn fine_plaquette(s: usize, mu: usize, nu: usize) -> [(usize, i32); 4] {
    [
        (4 * s + mu, 1),
        (4 * shift(s, mu) + nu, 1),
        (4 * shift(s, nu) + mu, -1),
        (4 * s + nu, -1),
    ]
}

// ---------------------------------------------------------------------------
// Coarse lattice geometry (block side 2)
// ---------------------------------------------------------------------------

fn coarse_site_of(y: [usize; 4]) -> usize {
    (y[0] & 3) | ((y[1] & 3) << 2) | ((y[2] & 3) << 4) | ((y[3] & 3) << 6)
}

fn coarse_coords_of(cy: usize) -> [usize; 4] {
    [cy & 3, (cy >> 2) & 3, (cy >> 4) & 3, (cy >> 6) & 3]
}

/// Coarse site y + E_mu.
fn coarse_shift(cy: usize, mu: usize) -> usize {
    let sh = 2 * mu;
    let c = (cy >> sh) & 3;
    (cy & !(3 << sh)) | (((c + 1) & 3) << sh)
}

/// The two fine links of the coarse link (y, nu): (2y, nu) and (2y + e_nu, nu).
fn coarse_link_path(cl: usize) -> [usize; 2] {
    let cy = cl >> 2;
    let nu = cl & 3;
    let y = coarse_coords_of(cy);
    let s0 = site_of([2 * y[0], 2 * y[1], 2 * y[2], 2 * y[3]]);
    [4 * s0 + nu, 4 * shift(s0, nu) + nu]
}

/// The four coarse links of the coarse plaquette (y; mu < nu) with signs.
fn coarse_plaquette_links(cy: usize, mu: usize, nu: usize) -> [(usize, i32); 4] {
    [
        (4 * cy + mu, 1),
        (4 * coarse_shift(cy, mu) + nu, 1),
        (4 * coarse_shift(cy, nu) + mu, -1),
        (4 * cy + nu, -1),
    ]
}

/// The coefficient vector of F_P: eight fine links with signs.
fn coarse_plaquette_vector(cy: usize, mu: usize, nu: usize) -> [(usize, i32); 8] {
    let cls = coarse_plaquette_links(cy, mu, nu);
    let mut out = [(0usize, 0i32); 8];
    for (i, &(cl, sgn)) in cls.iter().enumerate() {
        let p = coarse_link_path(cl);
        out[2 * i] = (p[0], sgn);
        out[2 * i + 1] = (p[1], sgn);
    }
    out
}

/// Checks that every coarse plaquette vector equals the sum of the four fine
/// plaquette vectors (2y + i e_mu + j e_nu; mu, nu), i, j in {0, 1}.
fn geometry_check() -> bool {
    let mut ok = true;
    for cy in 0..NCS {
        let y = coarse_coords_of(cy);
        let s0 = site_of([2 * y[0], 2 * y[1], 2 * y[2], 2 * y[3]]);
        for mu in 0..4 {
            for nu in (mu + 1)..4 {
                let mut dense = vec![0i32; NL];
                for &(l, sgn) in coarse_plaquette_vector(cy, mu, nu).iter() {
                    dense[l] += sgn;
                }
                for i in 0..2 {
                    for j in 0..2 {
                        let mut s = s0;
                        if i == 1 {
                            s = shift(s, mu);
                        }
                        if j == 1 {
                            s = shift(s, nu);
                        }
                        for &(l, sgn) in fine_plaquette(s, mu, nu).iter() {
                            dense[l] -= sgn;
                        }
                    }
                }
                if dense.iter().any(|&v| v != 0) {
                    ok = false;
                }
            }
        }
    }
    ok
}

// ---------------------------------------------------------------------------
// Covariance table from momentum space
// ---------------------------------------------------------------------------

/// Returns the table S[r * 16 + mu * 4 + nu] = Cov(A[x][mu], A[x+r][nu]), the
/// largest deviation of the numerical 4 x 4 inverse from the closed form
/// (relative to the scale 1 / eps), and the largest entry of K Sigma - I for
/// the closed form.
fn build_cov_table(eps: Dd, cos8: &[Dd; 8], sin8: &[Dd; 8]) -> (Vec<Dd>, f64, f64) {
    let mut acc = vec![Dd::ZERO; NS * 16];
    let mut max_dev = 0.0f64;
    let mut max_resid = 0.0f64;
    for kidx in 0..NS {
        let n = coords_of(kidx);
        // c_mu = exp(i k_mu) - 1, k_mu = 2 pi n_mu / N.
        let mut cr = [Dd::ZERO; 4];
        let mut ci = [Dd::ZERO; 4];
        let mut s = Dd::ZERO;
        for mu in 0..4 {
            cr[mu] = cos8[n[mu]] - Dd::ONE;
            ci[mu] = sin8[n[mu]];
            s = s + cr[mu] * cr[mu] + ci[mu] * ci[mu];
        }
        // K_{mu nu} = (s + eps) delta_{mu nu} - c_mu conj(c_nu).
        let mut ccr = [[Dd::ZERO; 4]; 4];
        let mut cci = [[Dd::ZERO; 4]; 4];
        let mut kre = [[Dd::ZERO; 4]; 4];
        let mut kim = [[Dd::ZERO; 4]; 4];
        for mu in 0..4 {
            for nu in 0..4 {
                ccr[mu][nu] = cr[mu] * cr[nu] + ci[mu] * ci[nu];
                cci[mu][nu] = ci[mu] * cr[nu] - cr[mu] * ci[nu];
                kre[mu][nu] = -ccr[mu][nu];
                kim[mu][nu] = -cci[mu][nu];
            }
            kre[mu][mu] = kre[mu][mu] + s + eps;
        }
        // Real symmetric 8 x 8 embedding [[Re, -Im], [Im, Re]].
        let mut m = vec![Dd::ZERO; 64];
        for a in 0..4 {
            for b in 0..4 {
                m[a * 8 + b] = kre[a][b];
                m[a * 8 + 4 + b] = -kim[a][b];
                m[(4 + a) * 8 + b] = kim[a][b];
                m[(4 + a) * 8 + 4 + b] = kre[a][b];
            }
        }
        if cholesky(&mut m, 8).is_err() {
            println!("momentum-space matrix not positive definite at momentum index {} [FAIL]", kidx);
            std::process::exit(1);
        }
        // Numerical inverse, column by column (cross-check only).
        let mut nre = [[Dd::ZERO; 4]; 4];
        let mut nim = [[Dd::ZERO; 4]; 4];
        for b in 0..4 {
            let mut e = vec![Dd::ZERO; 8];
            e[b] = Dd::ONE;
            let w = forward_solve(&m, 8, &e);
            let x = backward_solve(&m, 8, &w);
            for a in 0..4 {
                nre[a][b] = x[a];
                nim[a][b] = x[4 + a];
            }
        }
        // Closed-form inverse (I + c c^dagger / eps) / (s + eps), used for the
        // table. It is Hermitian exactly and accurate to machine precision
        // relative to each entry. The numerical inverse of a matrix with
        // condition number (s + eps) / eps is accurate only to
        // (machine precision) / eps relative to its entries, and not exactly
        // Hermitian, which is why it serves as a cross-check and not as the
        // source of the table.
        let mut sre = [[Dd::ZERO; 4]; 4];
        let mut sim = [[Dd::ZERO; 4]; 4];
        for mu in 0..4 {
            for nu in 0..4 {
                let mut re = ccr[mu][nu] / eps;
                if mu == nu {
                    re = re + Dd::ONE;
                }
                sre[mu][nu] = re / (s + eps);
                sim[mu][nu] = (cci[mu][nu] / eps) / (s + eps);
                let d1 = ((nre[mu][nu] - sre[mu][nu]) * eps).to_f64().abs();
                let d2 = ((nim[mu][nu] - sim[mu][nu]) * eps).to_f64().abs();
                max_dev = max_dev.max(d1).max(d2);
            }
        }
        // Residual of the closed form: K Sigma - I as a complex 4 x 4 product.
        for mu in 0..4 {
            for nu in 0..4 {
                let mut pr = Dd::ZERO;
                let mut pi = Dd::ZERO;
                for la in 0..4 {
                    pr = pr + kre[mu][la] * sre[la][nu] - kim[mu][la] * sim[la][nu];
                    pi = pi + kre[mu][la] * sim[la][nu] + kim[mu][la] * sre[la][nu];
                }
                if mu == nu {
                    pr = pr - Dd::ONE;
                }
                max_resid = max_resid.max(pr.to_f64().abs()).max(pi.to_f64().abs());
            }
        }
        // Re( Sigma(k)_{mu nu} exp(-i k.r) ) = Re Sigma cos(k.r) + Im Sigma sin(k.r);
        // k.r takes eight values, tabulated once per momentum.
        let mut term = [[Dd::ZERO; 16]; 8];
        for ph in 0..8 {
            for mu in 0..4 {
                for nu in 0..4 {
                    term[ph][mu * 4 + nu] = sre[mu][nu] * cos8[ph] + sim[mu][nu] * sin8[ph];
                }
            }
        }
        for r in 0..NS {
            let x = coords_of(r);
            let ph = (n[0] * x[0] + n[1] * x[1] + n[2] * x[2] + n[3] * x[3]) & 7;
            let t = &term[ph];
            let dst = &mut acc[r * 16..r * 16 + 16];
            for c in 0..16 {
                dst[c] = dst[c] + t[c];
            }
        }
    }
    // Division by N^4 = 4096 is exact.
    let scale = 1.0 / (NS as f64);
    for v in acc.iter_mut() {
        v.hi *= scale;
        v.lo *= scale;
    }
    (acc, max_dev, max_resid)
}

/// Applies Q + eps I in position space, from the definition of the flux.
fn apply_operator(v: &[Dd], eps: Dd) -> Vec<Dd> {
    let mut out: Vec<Dd> = v.iter().map(|&x| eps * x).collect();
    for s in 0..NS {
        for mu in 0..4 {
            for nu in (mu + 1)..4 {
                let p = fine_plaquette(s, mu, nu);
                let f = v[p[0].0] + v[p[1].0] - v[p[2].0] - v[p[3].0];
                out[p[0].0] = out[p[0].0] + f;
                out[p[1].0] = out[p[1].0] + f;
                out[p[2].0] = out[p[2].0] - f;
                out[p[3].0] = out[p[3].0] - f;
            }
        }
    }
    out
}

/// Self-check 1 for one link l: max norm of (Q + eps I) Sigma e_l - e_l.
fn self_check_1(tab: &[Dd], eps: Dd, l: usize) -> f64 {
    let mut v = vec![Dd::ZERO; NL];
    for m in 0..NL {
        // (Sigma e_l)[m] = Cov(A[m], A[l]).
        v[m] = cov(tab, m, l);
    }
    let out = apply_operator(&v, eps);
    let mut err = 0.0f64;
    for m in 0..NL {
        let target = if m == l { Dd::ONE } else { Dd::ZERO };
        err = err.max((out[m] - target).to_f64().abs());
    }
    err
}

/// a^T Sigma a for a sparse signed vector.
fn quad_form(tab: &[Dd], a: &[(usize, i32)]) -> Dd {
    let mut acc = Dd::ZERO;
    for &(l1, s1) in a.iter() {
        for &(l2, s2) in a.iter() {
            let c = cov(tab, l1, l2);
            acc = if s1 * s2 > 0 { acc + c } else { acc - c };
        }
    }
    acc
}

// ---------------------------------------------------------------------------
// One cube base point at one eps
// ---------------------------------------------------------------------------

struct PlaqVal {
    cy: usize,
    mu: usize,
    nu: usize,
    vf: Dd,
    vg: Dd,
}

struct ClassOut {
    t_count: usize,
    r_count: usize,
    plaq: Vec<PlaqVal>,
    check2_ok: bool,
}

fn class_compute(
    tab: &[Dd],
    eps: Dd,
    label: &str,
    xp: [usize; 4],
    do_reverse: bool,
) -> ClassOut {
    // The cube V'(x', 2): links whose base point x has (x_i - x'_i mod N) < 2.
    let mut in_v = vec![NONE; NL];
    let mut nv = 0usize;
    for s in 0..NS {
        let x = coords_of(s);
        if (0..4).all(|i| ((x[i] + N - xp[i]) % N) < 2) {
            for mu in 0..4 {
                in_v[4 * s + mu] = nv;
                nv += 1;
            }
        }
    }
    if nv != 64 {
        println!("{} cube has {} links, expected 64 [FAIL]", label, nv);
        std::process::exit(1);
    }

    // T: coarse links whose path meets V'. Rows of B: the other coarse links.
    let mut in_t = vec![false; NCL];
    let mut rows: Vec<[usize; 2]> = Vec::new();
    let mut t_count = 0usize;
    for cl in 0..NCL {
        let p = coarse_link_path(cl);
        if in_v[p[0]] != NONE || in_v[p[1]] != NONE {
            in_t[cl] = true;
            t_count += 1;
        } else {
            rows.push(p);
        }
    }
    let n = rows.len();

    // R: coarse plaquettes with at least one coarse link in T.
    let mut r_list: Vec<(usize, usize, usize)> = Vec::new();
    for cy in 0..NCS {
        for mu in 0..4 {
            for nu in (mu + 1)..4 {
                let cls = coarse_plaquette_links(cy, mu, nu);
                if cls.iter().any(|&(cl, _)| in_t[cl]) {
                    r_list.push((cy, mu, nu));
                }
            }
        }
    }

    // G = B Sigma B^T, every entry computed independently.
    let mut g = vec![Dd::ZERO; n * n];
    for i in 0..n {
        for j in 0..n {
            let mut acc = Dd::ZERO;
            for &p in rows[i].iter() {
                for &q in rows[j].iter() {
                    acc = acc + cov(tab, p, q);
                }
            }
            g[i * n + j] = acc;
        }
    }
    let mut max_abs = 0.0f64;
    let mut max_asym = 0.0f64;
    for i in 0..n {
        for j in 0..n {
            max_abs = max_abs.max(g[i * n + j].to_f64().abs());
            if j < i {
                max_asym = max_asym.max((g[i * n + j] - g[j * n + i]).to_f64().abs());
            }
        }
    }
    let sym_rel = max_asym / max_abs;
    let g0 = g.clone();
    let chol_ok = cholesky(&mut g, n).is_ok();
    if !chol_ok {
        println!("{} self-check 2: Cholesky of G (dimension {}) failed [FAIL]", label, n);
        std::process::exit(1);
    }

    // (Q + eps I)_VV from the plaquettes.
    let mut kvv = vec![Dd::ZERO; 64 * 64];
    for s in 0..NS {
        for mu in 0..4 {
            for nu in (mu + 1)..4 {
                let p = fine_plaquette(s, mu, nu);
                for &(la, sa) in p.iter() {
                    let ia = in_v[la];
                    if ia == NONE {
                        continue;
                    }
                    for &(lb, sb) in p.iter() {
                        let ib = in_v[lb];
                        if ib == NONE {
                            continue;
                        }
                        kvv[ia * 64 + ib] = kvv[ia * 64 + ib] + Dd::from_f64((sa * sb) as f64);
                    }
                }
            }
        }
    }
    for i in 0..64 {
        kvv[i * 64 + i] = kvv[i * 64 + i] + eps;
    }
    if cholesky(&mut kvv, 64).is_err() {
        println!("{} Cholesky of the 64 x 64 cube block failed [FAIL]", label);
        std::process::exit(1);
    }

    let mut plaq: Vec<PlaqVal> = Vec::with_capacity(r_list.len());
    let mut check2_ok = sym_rel <= 1e-9;
    let mut resid_max = 0.0f64;
    let mut alt_diff = 0.0f64;
    let mut rev_diff = 0.0f64;
    let mut min_gap = f64::INFINITY;

    for (idx, &(cy, mu, nu)) in r_list.iter().enumerate() {
        let a = coarse_plaquette_vector(cy, mu, nu);
        let asa = quad_form(tab, &a);
        // u = B Sigma a.
        let mut u = vec![Dd::ZERO; n];
        for i in 0..n {
            let mut acc = Dd::ZERO;
            for &p in rows[i].iter() {
                for &(l, sgn) in a.iter() {
                    let c = cov(tab, p, l);
                    acc = if sgn > 0 { acc + c } else { acc - c };
                }
            }
            u[i] = acc;
        }
        let w = forward_solve(&g, n, &u);
        let vg = asa - dot(&w, &w);

        // V_F from the cube block.
        let mut av = vec![Dd::ZERO; 64];
        for &(l, sgn) in a.iter() {
            let i = in_v[l];
            if i != NONE {
                av[i] = av[i] + Dd::from_f64(sgn as f64);
            }
        }
        let wv = forward_solve(&kvv, 64, &av);
        let vf = dot(&wv, &wv);
        min_gap = min_gap.min((vg - vf).to_f64());

        if idx == 0 {
            // Residual of G x = u against the unfactored matrix, and V_G from u.x.
            let x = backward_solve(&g, n, &w);
            for i in 0..n {
                let mut acc = Dd::ZERO;
                let row = &g0[i * n..(i + 1) * n];
                for j in 0..n {
                    acc = acc + row[j] * x[j];
                }
                resid_max = resid_max.max((acc - u[i]).to_f64().abs());
            }
            let vg_alt = asa - dot(&u, &x);
            alt_diff = (vg - vg_alt).to_f64().abs();
            check2_ok = check2_ok && resid_max <= 1e-8 && alt_diff <= 1e-9;

            if do_reverse {
                // Second ordering: reverse the rows of B and factor again.
                let mut gr = vec![Dd::ZERO; n * n];
                for i in 0..n {
                    for j in 0..n {
                        gr[i * n + j] = g0[(n - 1 - i) * n + (n - 1 - j)];
                    }
                }
                let ur: Vec<Dd> = (0..n).map(|i| u[n - 1 - i]).collect();
                if cholesky(&mut gr, n).is_err() {
                    println!("{} self-check 2: Cholesky of reordered G failed [FAIL]", label);
                    std::process::exit(1);
                }
                let wr = forward_solve(&gr, n, &ur);
                let vg_rev = asa - dot(&wr, &wr);
                rev_diff = (vg - vg_rev).to_f64().abs();
                check2_ok = check2_ok && rev_diff <= 1e-9;
            }
        }
        plaq.push(PlaqVal { cy, mu, nu, vf, vg });
    }

    println!(
        "{} self-check 2: dim G = {}, symmetry (relative) = {}, Cholesky ok, residual max|G x - u| = {}, |V_G(w.w) - V_G(u.x)| = {}{} {}",
        label,
        n,
        fmt64(sym_rel),
        fmt64(resid_max),
        fmt64(alt_diff),
        if do_reverse {
            format!(", |V_G - V_G(reversed ordering)| = {}", fmt64(rev_diff))
        } else {
            String::new()
        },
        tag(check2_ok)
    );
    println!(
        "{} monotonicity: min over P in R of (V_G - V_F) = {} {}",
        label,
        fmt64(min_gap),
        tag(min_gap >= -1e-12)
    );

    ClassOut {
        t_count,
        r_count: r_list.len(),
        plaq,
        check2_ok,
    }
}

// ---------------------------------------------------------------------------
// Reporting
// ---------------------------------------------------------------------------

/// Linear extrapolation to eps = 0 from two values whose eps differ by 10.
fn extrapolate(v_larger_eps: Dd, v_smaller_eps: Dd) -> Dd {
    v_smaller_eps - (v_larger_eps - v_smaller_eps) / Dd::from_f64(9.0)
}

/// Prints the three values, the extrapolation from (1e-5, 1e-6) and the error
/// indicator (extrapolation from (1e-4, 1e-5) minus that from (1e-5, 1e-6)).
/// Returns the extrapolated value.
fn report(label: &str, v: &[Dd]) -> Dd {
    println!("{} eps=1e-4 = {}", label, fmt(v[0]));
    println!("{} eps=1e-5 = {}", label, fmt(v[1]));
    println!("{} eps=1e-6 = {}", label, fmt(v[2]));
    let fine = extrapolate(v[1], v[2]);
    let coarse = extrapolate(v[0], v[1]);
    println!("{} extrapolated = {}", label, fmt(fine));
    println!("{} indicator = {}", label, fmt(coarse - fine));
    fine
}

fn find_plaquette(out: &ClassOut, y: [usize; 4], mu: usize, nu: usize) -> Option<(Dd, Dd)> {
    let cy = coarse_site_of(y);
    out.plaq
        .iter()
        .find(|p| p.cy == cy && p.mu == mu && p.nu == nu)
        .map(|p| (p.vf, p.vg))
}

fn main() {
    let start = Instant::now();

    println!("YM-FFFO dense check: independent implementation (momentum-space covariance, dense Cholesky, double-double arithmetic)");
    println!("lattice: d = 4, periodic, N = 8; block side 2; cube side n' = 2");
    println!("momentum-space matrix: K(k)_{{mu nu}} = (s + eps) delta_{{mu nu}} - c_mu conj(c_nu), c_mu = exp(i k_mu) - 1, s = sum_mu |c_mu|^2 = sum_mu 4 sin^2(k_mu / 2)");
    println!("inverse: K(k)^(-1)_{{mu nu}} = (delta_{{mu nu}} + c_mu conj(c_nu) / eps) / (s + eps), checked against K K^(-1) = I and a numerical 4 x 4 inversion");
    println!("covariance table: S[mu][nu][r] = Cov(A[x][mu], A[x+r][nu]) = N^(-4) sum_k Re( K(k)^(-1)_{{mu nu}} exp(-i k.r) )");
    println!();

    // Arithmetic and geometry checks.
    let half = Dd::ONE / Dd::from_f64(2.0);
    let h = half.sqrt();
    let third = Dd::ONE / Dd::from_f64(3.0);
    let arith_err = (h * h - half)
        .to_f64()
        .abs()
        .max((third * Dd::from_f64(3.0) - Dd::ONE).to_f64().abs());
    println!(
        "arithmetic check: max(|sqrt(1/2)^2 - 1/2|, |3 (1/3) - 1|) = {} {}",
        fmt64(arith_err),
        tag(arith_err <= 1e-30)
    );
    let geo_ok = geometry_check();
    println!(
        "geometry check: every coarse plaquette vector equals the sum of its four fine plaquette vectors {}",
        tag(geo_ok)
    );

    let z = Dd::ZERO;
    let o = Dd::ONE;
    let cos8 = [o, h, z, -h, -o, -h, z, h];
    let sin8 = [z, h, o, h, z, -h, -o, -h];

    // The fourth value of eps is an extra direct evaluation close to the limit.
    let eps_inv = [1.0e4, 1.0e5, 1.0e6, 1.0e14];
    let eps_lbl = ["1e-4", "1e-5", "1e-6", "1e-14"];
    let bases: [[usize; 4]; 5] = [
        [0, 0, 0, 0],
        [1, 0, 0, 0],
        [1, 1, 0, 0],
        [1, 1, 1, 0],
        [1, 1, 1, 1],
    ];
    let base_lbl = [
        "x'=(0,0,0,0)",
        "x'=(1,0,0,0)",
        "x'=(1,1,0,0)",
        "x'=(1,1,1,0)",
        "x'=(1,1,1,1)",
    ];
    let mult = [1.0, 4.0, 6.0, 4.0, 1.0];

    // Links used in self-check 1: three positions and three directions.
    let check_links = [
        (4 * site_of([0, 0, 0, 0]), "((0,0,0,0),0)"),
        (4 * site_of([3, 5, 1, 7]) + 2, "((3,5,1,7),2)"),
        (4 * site_of([7, 7, 7, 7]) + 3, "((7,7,7,7),3)"),
    ];

    // Unconditional variance of one coarse plaquette flux, at two places.
    let uncond_a = coarse_plaquette_vector(coarse_site_of([0, 0, 0, 0]), 0, 1);
    let uncond_b = coarse_plaquette_vector(coarse_site_of([1, 2, 3, 0]), 2, 3);

    let mut results: Vec<Vec<ClassOut>> = Vec::new();
    let mut uncond: Vec<[Dd; 2]> = Vec::new();
    let mut check0_all = true;
    let mut check1_all = true;
    let mut check2_all = true;

    for e in 0..4 {
        let eps = Dd::ONE / Dd::from_f64(eps_inv[e]);
        println!();
        println!(
            "-- eps = {}{} --",
            eps_lbl[e],
            if e == 3 { " (extra, not part of the extrapolation)" } else { "" }
        );
        let (tab, dev, resid) = build_cov_table(eps, &cos8, &sin8);
        let ok0 = dev <= 1e-12 && resid <= 1e-12;
        check0_all = check0_all && ok0;
        println!(
            "eps={} self-check 0: closed-form 4 x 4 inverse, max|K Sigma - I| = {}; numerical inverse vs closed form, max deviation times eps = {} {}",
            eps_lbl[e],
            fmt64(resid),
            fmt64(dev),
            tag(ok0)
        );
        for &(l, name) in check_links.iter() {
            let err = self_check_1(&tab, eps, l);
            let ok = err <= 1e-9;
            check1_all = check1_all && ok;
            println!(
                "eps={} self-check 1 link {}: max|(Q + eps I) Sigma e_l - e_l| = {} {}",
                eps_lbl[e],
                name,
                fmt64(err),
                tag(ok)
            );
        }
        uncond.push([quad_form(&tab, &uncond_a), quad_form(&tab, &uncond_b)]);

        let mut per_class: Vec<ClassOut> = Vec::new();
        for c in 0..5 {
            let label = format!("eps={} class {} {}", eps_lbl[e], c + 1, base_lbl[c]);
            let out = class_compute(&tab, eps, &label, bases[c], c == 0);
            check2_all = check2_all && out.check2_ok;
            per_class.push(out);
        }
        results.push(per_class);
    }

    println!();
    println!(
        "self-check 0 (closed-form 4 x 4 inverse: K Sigma = I, and numerical inversion), all eps: {}",
        tag(check0_all)
    );
    println!(
        "self-check 1 ((Q + eps I) Sigma e_l = e_l to 1e-9, three links), all eps: {}",
        tag(check1_all)
    );
    println!(
        "self-check 2 (G symmetric to 1e-9, Cholesky, residual to 1e-8, second ordering), all eps and classes: {}",
        tag(check2_all)
    );

    // Collected (label, values at the four eps) for the extra section.
    let mut extra: Vec<(String, Dd, Dd)> = Vec::new();

    println!();
    println!("== class results (sums over P in R) ==");
    let mut tot_num = [Dd::ZERO; 4];
    let mut tot_den = [Dd::ZERO; 4];
    for c in 0..5 {
        let lbl = format!("class {} {}", c + 1, base_lbl[c]);
        println!("{} |T| = {}", lbl, results[0][c].t_count);
        println!("{} |R| = {}", lbl, results[0][c].r_count);
        for e in 1..4 {
            if results[e][c].t_count != results[0][c].t_count
                || results[e][c].r_count != results[0][c].r_count
            {
                println!("{} set sizes differ between eps values [FAIL]", lbl);
            }
        }
        let mut sum_vg = [Dd::ZERO; 4];
        let mut sum_vf = [Dd::ZERO; 4];
        let mut sum_diff = [Dd::ZERO; 4];
        let mut ratio = [Dd::ZERO; 4];
        for e in 0..4 {
            for p in results[e][c].plaq.iter() {
                sum_vg[e] = sum_vg[e] + p.vg;
                sum_vf[e] = sum_vf[e] + p.vf;
                sum_diff[e] = sum_diff[e] + (p.vg - p.vf);
            }
            ratio[e] = sum_diff[e] / sum_vg[e];
            let m = Dd::from_f64(mult[c]);
            tot_num[e] = tot_num[e] + m * sum_diff[e];
            tot_den[e] = tot_den[e] + m * sum_vg[e];
        }
        let items: [(&str, &[Dd; 4]); 4] = [
            ("sum_VG", &sum_vg),
            ("sum_VF", &sum_vf),
            ("sum_(VG-VF)", &sum_diff),
            ("ratio sum_(VG-VF)/sum_VG", &ratio),
        ];
        for &(name, vals) in items.iter() {
            let full = format!("{} {}", lbl, name);
            let ex = report(&full, &vals[..]);
            extra.push((full, vals[3], ex));
        }
    }

    println!();
    println!("== weighted total (multiplicities 1, 4, 6, 4, 1) ==");
    let mut tot_ratio = [Dd::ZERO; 4];
    for e in 0..4 {
        tot_ratio[e] = tot_num[e] / tot_den[e];
    }
    let ex_num = report("total numerator sum_k m_k sum_P (VG-VF)", &tot_num[..]);
    extra.push((
        "total numerator sum_k m_k sum_P (VG-VF)".to_string(),
        tot_num[3],
        ex_num,
    ));
    let ex_den = report("total denominator sum_k m_k sum_P VG", &tot_den[..]);
    extra.push((
        "total denominator sum_k m_k sum_P VG".to_string(),
        tot_den[3],
        ex_den,
    ));
    let ex_ratio = report("ratio_total", &tot_ratio[..]);
    extra.push(("ratio_total".to_string(), tot_ratio[3], ex_ratio));
    println!(
        "ratio_total from the extrapolated numerator and denominator = {}",
        fmt(ex_num / ex_den)
    );

    println!();
    println!("== individual plaquettes ==");
    let specs: [(&str, usize, [usize; 4]); 3] = [
        ("plaquette (i) x'=(0,0,0,0) plane (0,1) y=(3,0,0,0)", 0, [3, 0, 0, 0]),
        ("plaquette (ii) x'=(0,0,0,0) plane (0,1) y=(0,0,0,0)", 0, [0, 0, 0, 0]),
        ("plaquette (iii) x'=(1,1,1,1) plane (0,1) y=(1,1,1,1)", 4, [1, 1, 1, 1]),
    ];
    for &(name, c, y) in specs.iter() {
        let mut vf = [Dd::ZERO; 4];
        let mut vg = [Dd::ZERO; 4];
        let mut one_minus = [Dd::ZERO; 4];
        let mut found = true;
        for e in 0..4 {
            match find_plaquette(&results[e][c], y, 0, 1) {
                Some((f, g)) => {
                    vf[e] = f;
                    vg[e] = g;
                    one_minus[e] = Dd::ONE - f / g;
                }
                None => found = false,
            }
        }
        if !found {
            println!("{} is not in R [FAIL]", name);
            continue;
        }
        let l1 = format!("{} V_F", name);
        let ex_f = report(&l1, &vf[..]);
        extra.push((l1, vf[3], ex_f));
        let l2 = format!("{} V_G", name);
        let ex_g = report(&l2, &vg[..]);
        extra.push((l2, vg[3], ex_g));
        let l3 = format!("{} 1-V_F/V_G", name);
        let ex_r = report(&l3, &one_minus[..]);
        extra.push((l3, one_minus[3], ex_r));
        println!(
            "{} 1-V_F/V_G from the extrapolated V_F and V_G = {}",
            name,
            fmt(Dd::ONE - ex_f / ex_g)
        );
    }

    println!();
    println!("== unconditional variance a^T Sigma a of one coarse plaquette flux ==");
    let ua: Vec<Dd> = uncond.iter().map(|v| v[0]).collect();
    let ub: Vec<Dd> = uncond.iter().map(|v| v[1]).collect();
    let la = "unconditional variance plane (0,1) y=(0,0,0,0)".to_string();
    let ex_a = report(&la, &ua[..]);
    extra.push((la, ua[3], ex_a));
    let lb = "unconditional variance plane (2,3) y=(1,2,3,0)".to_string();
    let ex_b = report(&lb, &ub[..]);
    extra.push((lb, ub[3], ex_b));

    println!();
    println!(
        "== extra (not requested): direct evaluation at eps = {} in double-double arithmetic, and extrapolated minus direct ==",
        eps_lbl[3]
    );
    for (label, direct, extrapolated) in extra.iter() {
        println!("{} eps={} = {}", label, eps_lbl[3], fmt(*direct));
        println!(
            "{} extrapolated minus eps={} = {}",
            label,
            eps_lbl[3],
            fmt(*extrapolated - *direct)
        );
    }

    println!();
    println!("run time (seconds) = {:.1}", start.elapsed().as_secs_f64());
}
