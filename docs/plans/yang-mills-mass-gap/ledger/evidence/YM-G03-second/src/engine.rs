//! The one integration engine used for the O(3) model, the corner-twisted gauge model and
//! every expectation of an explicit polynomial insertion.
use crate::alg::TR;
use crate::field::{qi, ser_div, Ring, Q};
use crate::poly::{Moments, Poly};


/// For an energy `E(t)` (a polynomial in the configuration with coefficients in the
/// parameter ring) and Boltzmann weight `exp(b E(t))`, return for every subset `S` the
/// power series in `b`, through order `k`, of the `t^S` coefficient of
/// `W(t) = Z(t) / Z(0)`, `Z(t) = E_uniform[exp(b E(t))]`.
/// The `t^S` coefficient of `W` is the mixed derivative `D_S W` at zero.
pub fn twisted_ratio(e: &TR<Poly>, k: usize, m: &mut Moments) -> Vec<Vec<Q>> {
    let mut z = vec![vec![Q::zero(); k + 1]; 16];
    let mut pw = TR::<Poly>::one();
    let mut fact = Q::one();
    for n in 0..k {
        if n > 0 {
            fact *= qi(n as i64);
        }
        for (s, zs) in z.iter_mut().enumerate() {
            zs[n] = m.expect(&pw.0[s]) / &fact;
        }
        if n + 1 < k {
            pw = pw.mul(e);
        }
    }
    if k > 0 {
        fact *= qi(k as i64);
        for (s, zs) in z.iter_mut().enumerate() {
            let mut acc = Q::zero();
            let mut a = s;
            loop {
                let bm = s ^ a;
                if !pw.0[a].is_zero() && !e.0[bm].is_zero() {
                    acc += m.expect_product(&pw.0[a], &e.0[bm]);
                }
                if a == 0 {
                    break;
                }
                a = (a - 1) & s;
            }
            zs[k] = acc / &fact;
        }
    } else {
        for (s, zs) in z.iter_mut().enumerate() {
            zs[0] = m.expect(&pw.0[s]);
        }
    }
    (0..16).map(|s| ser_div(&z[s], &z[0])).collect()
}

/// Powers `tau^0, ..., tau^k` of a weight polynomial.
pub fn powers(tau: &Poly, k: usize) -> Vec<Poly> {
    let mut v = vec![Poly::one()];
    for n in 1..=k {
        let next = v[n - 1].mul(tau);
        v.push(next);
    }
    v
}

/// Normalized Gibbs expectation `<g>_b = E[g e^{b tau}] / E[e^{b tau}]` as a power series
/// in `b` through order `k` (exact).
pub fn gibbs_series(g: &Poly, taupow: &[Poly], k: usize, m: &mut Moments) -> Vec<Q> {
    let mut num = vec![Q::zero(); k + 1];
    let mut den = vec![Q::zero(); k + 1];
    let mut fact = Q::one();
    for n in 0..=k {
        if n > 0 {
            fact *= qi(n as i64);
        }
        num[n] = m.expect_product(g, &taupow[n]) / &fact;
        den[n] = m.expect(&taupow[n]) / &fact;
    }
    ser_div(&num, &den)
}

/// Same as `gibbs_series` but for an insertion carrying an explicit factor `b^shift`.
pub fn gibbs_series_shifted(
    g: &Poly,
    shift: usize,
    taupow: &[Poly],
    k: usize,
    m: &mut Moments,
) -> Vec<Q> {
    let mut out = vec![Q::zero(); k + 1];
    if shift > k {
        return out;
    }
    let inner = gibbs_series(g, taupow, k - shift, m);
    for (i, c) in inner.into_iter().enumerate() {
        out[i + shift] = c;
    }
    out
}
