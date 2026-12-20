//! CMV7-X1: exact rational check of the single-update energy split, CMV7 (1).
//!
//! Registered in docs/plans/yang-mills-mass-gap/notes/YM-CMV7-opus-review.md before running.
//! Standard library only. Exact i128 rationals with overflow checks.
//!
//! Joint law of (A, B, C, X) on {0,1} x {0,1} x {0,1} x {0,1,2} with integer weights.
//! Test f = f(B, X) with values in {0,1,2}, so its oscillation is at most O = 2.
//! h = E[f | A,B,C], g = E[f | A,C], Q = P_C P_{A|C} P_{B|C}, delta = TV(P_ABC, Q).
//! Reports: failures of the exact identity
//!     E Var(h | B,C) = E Var(f | B,C) - E Var(f | A,B,C),
//! and the largest observed
//!     kappa_1 = [E Var(g|C) - E Var(h|B,C)] / (delta O^2),
//!     kappa_2 = [E Var(g|C) - (E Var(f|B) - E Var(f|A,B,C))] / (delta O^2).

use std::cmp::Ordering;

fn gcd(mut a: i128, mut b: i128) -> i128 {
    a = a.abs();
    b = b.abs();
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

#[derive(Clone, Copy, Debug)]
struct Q {
    n: i128,
    d: i128,
}

impl Q {
    fn new(n: i128, d: i128) -> Q {
        assert!(d != 0, "zero denominator");
        let s = if d < 0 { -1 } else { 1 };
        let g = gcd(n, d).max(1);
        Q { n: s * n / g, d: s * d / g }
    }
    fn int(n: i128) -> Q {
        Q { n, d: 1 }
    }
    fn zero() -> Q {
        Q::int(0)
    }
    fn add(self, o: Q) -> Q {
        let g = gcd(self.d, o.d).max(1);
        let l = (self.d / g).checked_mul(o.d).expect("overflow");
        let a = self.n.checked_mul(l / self.d).expect("overflow");
        let b = o.n.checked_mul(l / o.d).expect("overflow");
        Q::new(a.checked_add(b).expect("overflow"), l)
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
            (self.n / g1).checked_mul(o.n / g2).expect("overflow"),
            (self.d / g2).checked_mul(o.d / g1).expect("overflow"),
        )
    }
    fn div(self, o: Q) -> Q {
        assert!(o.n != 0, "division by zero");
        self.mul(Q::new(o.d, o.n))
    }
    fn abs(self) -> Q {
        Q { n: self.n.abs(), d: self.d }
    }
    fn cmp(self, o: Q) -> Ordering {
        let l = self.n.checked_mul(o.d).expect("overflow");
        let r = o.n.checked_mul(self.d).expect("overflow");
        l.cmp(&r)
    }
    fn to_f64(self) -> f64 {
        self.n as f64 / self.d as f64
    }
}

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x >> 12;
        x ^= x << 25;
        x ^= x >> 27;
        self.0 = x;
        x.wrapping_mul(0x2545F4914F6CDD1D)
    }
    fn below(&mut self, n: u64) -> u64 {
        self.next() % n
    }
}

const NA: usize = 2;
const NB: usize = 2;
const NC: usize = 2;
const NX: usize = 3;

type Weights = [[[[i128; NX]; NC]; NB]; NA];
type Test = [[i128; NX]; NB];

/// Integrated conditional variance of f given the grouping key, times nothing: exact value.
fn evar_f<K: Fn(usize, usize, usize, usize) -> usize>(w: &Weights, f: &Test, key: K, nk: usize) -> Q {
    let mut n = vec![0i128; nk];
    let mut s1 = vec![0i128; nk];
    let mut s2 = vec![0i128; nk];
    let mut total = 0i128;
    for a in 0..NA {
        for b in 0..NB {
            for c in 0..NC {
                for x in 0..NX {
                    let k = key(a, b, c, x);
                    let wt = w[a][b][c][x];
                    let v = f[b][x];
                    n[k] += wt;
                    s1[k] += wt * v;
                    s2[k] += wt * v * v;
                    total += wt;
                }
            }
        }
    }
    let mut acc = Q::zero();
    for k in 0..nk {
        if n[k] > 0 {
            acc = acc.add(Q::int(s2[k]).sub(Q::new(s1[k] * s1[k], n[k])));
        }
    }
    acc.div(Q::int(total))
}

/// E Var( E[f | fine key] | coarse key ), computed directly from conditional means.
fn evar_mean<F1, F2>(w: &Weights, f: &Test, fine: F1, nf: usize, coarse: F2, nc: usize) -> Q
where
    F1: Fn(usize, usize, usize, usize) -> usize,
    F2: Fn(usize) -> usize,
{
    let mut n = vec![0i128; nf];
    let mut s1 = vec![0i128; nf];
    let mut total = 0i128;
    for a in 0..NA {
        for b in 0..NB {
            for c in 0..NC {
                for x in 0..NX {
                    let k = fine(a, b, c, x);
                    let wt = w[a][b][c][x];
                    n[k] += wt;
                    s1[k] += wt * f[b][x];
                    total += wt;
                }
            }
        }
    }
    // For each coarse group: sum_k s1_k^2/n_k - (sum s1_k)^2/(sum n_k)
    let mut cn = vec![0i128; nc];
    let mut cs = vec![0i128; nc];
    let mut first = vec![Q::zero(); nc];
    for k in 0..nf {
        if n[k] > 0 {
            let g = coarse(k);
            cn[g] += n[k];
            cs[g] += s1[k];
            first[g] = first[g].add(Q::new(s1[k] * s1[k], n[k]));
        }
    }
    let mut acc = Q::zero();
    for g in 0..nc {
        if cn[g] > 0 {
            acc = acc.add(first[g].sub(Q::new(cs[g] * cs[g], cn[g])));
        }
    }
    acc.div(Q::int(total))
}

fn delta_tv(w: &Weights) -> Q {
    let mut nabc = [[[0i128; NC]; NB]; NA];
    let mut nac = [[0i128; NC]; NA];
    let mut nbc = [[0i128; NC]; NB];
    let mut ncc = [0i128; NC];
    let mut total = 0i128;
    for a in 0..NA {
        for b in 0..NB {
            for c in 0..NC {
                for x in 0..NX {
                    let wt = w[a][b][c][x];
                    nabc[a][b][c] += wt;
                    nac[a][c] += wt;
                    nbc[b][c] += wt;
                    ncc[c] += wt;
                    total += wt;
                }
            }
        }
    }
    let mut acc = Q::zero();
    for c in 0..NC {
        if ncc[c] == 0 {
            continue;
        }
        for a in 0..NA {
            for b in 0..NB {
                let p = Q::new(nabc[a][b][c], total);
                let q = Q::new(nac[a][c] * nbc[b][c], ncc[c] * total);
                acc = acc.add(p.sub(q).abs());
            }
        }
    }
    acc.mul(Q::new(1, 2))
}

struct Eval {
    identity_ok: bool,
    delta: Q,
    k1: Option<Q>,
    k2: Option<Q>,
}

fn eval(w: &Weights, f: &Test) -> Option<Eval> {
    let total: i128 = w.iter().flatten().flatten().flatten().sum();
    if total == 0 {
        return None;
    }
    let o = {
        let mut mx = i128::MIN;
        let mut mn = i128::MAX;
        for b in 0..NB {
            for x in 0..NX {
                mx = mx.max(f[b][x]);
                mn = mn.min(f[b][x]);
            }
        }
        (mx - mn).max(1)
    };
    let abc = |a: usize, b: usize, c: usize, _x: usize| (a * NB + b) * NC + c;
    let bc = |_a: usize, b: usize, c: usize, _x: usize| b * NC + c;
    let bonly = |_a: usize, b: usize, _c: usize, _x: usize| b;
    let ac = |a: usize, _b: usize, c: usize, _x: usize| a * NC + c;
    // E Var(h | B,C): fine key abc, coarse key bc (abc index -> bc index)
    let ev_h_bc = evar_mean(w, f, abc, NA * NB * NC, |k| k % (NB * NC), NB * NC);
    // E Var(g | C): fine key ac, coarse key c
    let ev_g_c = evar_mean(w, f, ac, NA * NC, |k| k % NC, NC);
    let ev_f_bc = evar_f(w, f, bc, NB * NC);
    let ev_f_abc = evar_f(w, f, abc, NA * NB * NC);
    let ev_f_b = evar_f(w, f, bonly, NB);
    let identity_ok = ev_h_bc.cmp(ev_f_bc.sub(ev_f_abc)) == Ordering::Equal;
    let delta = delta_tv(w);
    let o2 = Q::int(o * o);
    let (k1, k2) = if delta.n > 0 {
        let k1 = ev_g_c.sub(ev_h_bc).div(delta.mul(o2));
        let k2 = ev_g_c.sub(ev_f_b.sub(ev_f_abc)).div(delta.mul(o2));
        (Some(k1), Some(k2))
    } else {
        // delta = 0: the split must hold with no defect
        assert!(ev_g_c.cmp(ev_h_bc) != Ordering::Greater, "exact independence violated");
        (None, None)
    };
    Some(Eval { identity_ok, delta, k1, k2 })
}

fn random_law(r: &mut Rng, maxw: u64, sparse: bool) -> (Weights, Test) {
    let mut w = [[[[0i128; NX]; NC]; NB]; NA];
    for a in 0..NA {
        for b in 0..NB {
            for c in 0..NC {
                for x in 0..NX {
                    let z = if sparse && r.below(2) == 0 { 0 } else { r.below(maxw + 1) };
                    w[a][b][c][x] = z as i128;
                }
            }
        }
    }
    let mut f = [[0i128; NX]; NB];
    for b in 0..NB {
        for x in 0..NX {
            f[b][x] = r.below(3) as i128;
        }
    }
    (w, f)
}

fn main() {
    let mut r = Rng(0x9E3779B97F4A7C15);
    let mut identity_fail = 0u64;
    let mut cases = 0u64;
    let mut best1 = Q::int(-1000);
    let mut best2 = Q::int(-1000);
    let mut over3 = 0u64;
    let mut over2 = 0u64;
    let mut best_law: Option<(Weights, Test)> = None;
    // Phase 1: random laws, dense and sparse.
    for trial in 0..200_000u64 {
        let (w, f) = random_law(&mut r, 4, trial % 2 == 1);
        if let Some(e) = eval(&w, &f) {
            cases += 1;
            if !e.identity_ok {
                identity_fail += 1;
            }
            if let (Some(k1), Some(k2)) = (e.k1, e.k2) {
                if k1.cmp(best1) == Ordering::Greater {
                    best1 = k1;
                    best_law = Some((w, f));
                }
                if k2.cmp(best2) == Ordering::Greater {
                    best2 = k2;
                }
                for k in [k1, k2] {
                    if k.cmp(Q::int(3)) == Ordering::Greater {
                        over3 += 1;
                    }
                    if k.cmp(Q::int(2)) == Ordering::Greater {
                        over2 += 1;
                    }
                }
            }
            let _ = e.delta;
        }
    }
    println!("phase1 cases={} identity_fail={} max_kappa1={:.6} max_kappa2={:.6} over2={} over3={}",
        cases, identity_fail, best1.to_f64(), best2.to_f64(), over2, over3);
    // Phase 2: hill climbing on kappa_1 from 200 random starts, weights in 0..=12.
    let mut hc_best = Q::int(-1000);
    for start in 0..200u64 {
        let (mut w, mut f) = random_law(&mut r, 6, start % 2 == 1);
        let mut cur = match eval(&w, &f).and_then(|e| e.k1) {
            Some(k) => k,
            None => Q::int(-1000),
        };
        for _step in 0..3000u64 {
            let mut w2 = w;
            let mut f2 = f;
            if r.below(5) == 0 {
                let b = r.below(NB as u64) as usize;
                let x = r.below(NX as u64) as usize;
                f2[b][x] = r.below(3) as i128;
            } else {
                let a = r.below(NA as u64) as usize;
                let b = r.below(NB as u64) as usize;
                let c = r.below(NC as u64) as usize;
                let x = r.below(NX as u64) as usize;
                let v = w2[a][b][c][x] + if r.below(2) == 0 { 1 } else { -1 };
                w2[a][b][c][x] = v.clamp(0, 12);
            }
            if let Some(e) = eval(&w2, &f2) {
                cases += 1;
                if !e.identity_ok {
                    identity_fail += 1;
                }
                if let Some(k) = e.k1 {
                    if k.cmp(cur) != Ordering::Less {
                        cur = k;
                        w = w2;
                        f = f2;
                    }
                    if k.cmp(Q::int(3)) == Ordering::Greater {
                        over3 += 1;
                    }
                    if k.cmp(Q::int(2)) == Ordering::Greater {
                        over2 += 1;
                    }
                }
                if let Some(k) = e.k2 {
                    if k.cmp(best2) == Ordering::Greater {
                        best2 = k;
                    }
                    if k.cmp(Q::int(3)) == Ordering::Greater {
                        over3 += 1;
                    }
                    if k.cmp(Q::int(2)) == Ordering::Greater {
                        over2 += 1;
                    }
                }
            }
        }
        if cur.cmp(hc_best) == Ordering::Greater {
            hc_best = cur;
            best_law = Some((w, f));
        }
    }
    if hc_best.cmp(best1) == Ordering::Greater {
        best1 = hc_best;
    }
    println!("total cases={} identity_fail={} max_kappa1={} ({:.6}) max_kappa2={:.6} over2={} over3={}",
        cases, identity_fail, format!("{}/{}", best1.n, best1.d), best1.to_f64(), best2.to_f64(), over2, over3);
    if let Some((w, f)) = best_law {
        println!("maximizing law weights[a][b][c][x]={:?}", w);
        println!("maximizing test f[b][x]={:?}", f);
    }
    let verdict = if identity_fail == 0 && over3 == 0 { "PASS (no violation of CMV7 (1))" } else { "FINDING" };
    println!("verdict: {}", verdict);
}
