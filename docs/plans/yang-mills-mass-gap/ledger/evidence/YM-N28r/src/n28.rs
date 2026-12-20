//! The N28 conditional test (scalar candidates), the N28b iteration and the N28c matrix-inertia extension,
//! all in exact rational arithmetic on interval inputs.
use crate::data::*;
use crate::num::*;
use std::cmp::Ordering;

pub const GRID: u64 = 100_000_000;

#[derive(Clone, Copy, PartialEq, Debug)]
pub enum Kind {
    Rest,
    E,
    Plain,
}

#[derive(Clone, Debug)]
pub struct Cand {
    pub v: [i64; 4],
    pub d: i64,
    pub label: String,
}

#[derive(Clone)]
pub struct ClassIn {
    pub name: String,
    pub grp: char, // 'G', 'P' or 'E'
    pub kind: Kind,
    pub mult: u64,
    pub f: usize,
    pub a: Vec<Vec<Iv>>, // [pair][t], t = 0..4
    pub gb: Vec<Iv>,     // four entries; used only for Kind::Rest
    pub cands: Vec<Cand>,
}

pub struct SeedHyp {
    pub label: &'static str,
    pub gstar: Q,
    pub ud: Q,
}

pub fn qdiv(a: &Q, b: &Q) -> Q {
    assert!(b.sign() > 0);
    Q { n: a.n.mul(&b.d), d: a.d.mul(&b.n) }
}

pub fn seed_hyps() -> Vec<SeedHyp> {
    let mk = |label: &'static str, dd: i128, a: i128| {
        let d = Q::frac(1, dd);
        let one = Q::int(1);
        let d2 = d.mul(&d);
        let denom = Q::int(2).mul(&one.sub(&d.mul(&Q::frac(1, 3))));
        let ud = one.add(&d).add(&qdiv(&d2, &denom));
        SeedHyp { label, gstar: Q::frac(a, 10000), ud }
    };
    vec![mk("d=1/45", 45, 113), mk("d=1/80", 80, 63)]
}

pub fn allowance(kind: Kind, h: &Q) -> Q {
    match kind {
        Kind::Plain => h.clone(),
        Kind::E => Q::int(4).mul(h),
        Kind::Rest => Q::int(4).mul(&h.add(&h.mul(h))),
    }
}

pub fn form_iv(c: &ClassIn, cand: &Cand, t: usize) -> Iv {
    let d2 = cand.d as i128 * cand.d as i128;
    let mut acc = Iv::zero();
    for i in 0..4 {
        for j in i..4 {
            let vv = cand.v[i] as i128 * cand.v[j] as i128;
            if vv == 0 {
                continue;
            }
            let coef = if i == j { vv } else { 2 * vv };
            acc = acc.add(&c.a[pair_index(i, j)][t].scale(&Q::frac(coef, d2)));
        }
    }
    if c.kind == Kind::Rest {
        let mut w = Iv::zero();
        for i in 0..4 {
            if cand.v[i] != 0 {
                w = w.add(&c.gb[i].scale(&Q::frac(cand.v[i] as i128, cand.d as i128)));
            }
        }
        acc = acc.sub(&w.square());
    }
    acc
}

pub fn all_forms(c: &ClassIn) -> Vec<Vec<Iv>> {
    c.cands.iter().map(|cd| (0..NT).map(|t| form_iv(c, cd, t)).collect()).collect()
}

/// Largest grid numerator m in 0..=GRID with r_t(m/GRID) <= lb/ub (both positive, lb <= ub assumed by the caller).
pub fn max_grid(lb: &Q, ub: &Q, tt: usize, t: usize) -> u64 {
    let e = (tt - 2 * t) as u32;
    let nb = Big::from_u64(GRID);
    let ne = nb.pow(e);
    let ne2 = nb.pow(e - 2);
    let pred = |m: u64| -> bool {
        let mb = Big::from_u64(m);
        let p = nb.mul(&mb.mul(&ne2).add(&mb.pow(e - 1)));
        let qd = ne.add(&mb.pow(e));
        // p/qd <= (lb.n/lb.d)/(ub.n/ub.d) = lb.n ub.d / (lb.d ub.n)
        p.mul(&lb.d).mul(&ub.n).cmp(&lb.n.mul(&ub.d).mul(&qd)) != Ordering::Greater
    };
    if pred(GRID) {
        return GRID;
    }
    let (mut lo, mut hi) = (0u64, GRID);
    while hi - lo > 1 {
        let mid = lo + (hi - lo) / 2;
        if pred(mid) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    lo
}

#[derive(Clone, Debug)]
pub struct ScalarRes {
    pub m: u64,
    pub sel: Option<(usize, usize)>, // (candidate, t) of the retained value
    pub incompat: Vec<(usize, usize, f64)>,
    pub zero_tests: usize,
}

pub fn scalar_search(c: &ClassIn, forms: &[Vec<Iv>], h: &Q, tt: usize, prev: Option<&ScalarRes>) -> ScalarRes {
    let delta = allowance(c.kind, h);
    let mut best = match prev {
        Some(p) => ScalarRes { m: p.m, sel: p.sel, incompat: Vec::new(), zero_tests: 0 },
        None => ScalarRes { m: 0, sel: None, incompat: Vec::new(), zero_tests: 0 },
    };
    for ci in 0..c.cands.len() {
        for t in 0..4 {
            let lb = forms[ci][t + 1].lo.sub(&delta);
            let ub = forms[ci][t].hi.clone();
            if lb.sign() <= 0 || ub.sign() <= 0 {
                best.zero_tests += 1;
                continue;
            }
            if lb.gt(&ub) {
                best.incompat.push((ci, t, qdiv(&lb, &ub).to_f64()));
                continue;
            }
            let m = max_grid(&lb, &ub, tt, t);
            if m > best.m {
                best.m = m;
                best.sel = Some((ci, t));
            }
        }
    }
    best
}

/// (S, Q2) with S = sum mult * (m/GRID)^n and Q2 = sum mult * (m/GRID)^(2n).
pub fn sums(entries: &[(u64, u64)], n: u32) -> (Q, Q) {
    let nb = Big::from_u64(GRID);
    let mut s = Big::zero();
    let mut q = Big::zero();
    for &(mult, m) in entries {
        let mb = Big::from_u64(m);
        let p = mb.pow(n);
        s = s.add(&p.mul_i128(mult as i128));
        q = q.add(&p.mul(&p).mul_i128(mult as i128));
    }
    (Q::new(s, nb.pow(n)), Q::new(q, nb.pow(2 * n)))
}

#[derive(Clone, Debug)]
pub struct Cmp {
    pub s_gt: bool,
    pub s_ge: bool,
    pub pur_gt: bool,
}

pub fn compare(s: &Q, q2: &Q, gs: &Q, ud: &Q) -> Cmp {
    let one = Q::int(1);
    let a = one.add(s);
    let lhs = a.mul(&a);
    let rhs = ud.mul(&one.add(q2));
    Cmp { s_gt: s.gt(gs), s_ge: s.ge(gs), pur_gt: lhs.gt(&rhs) }
}

pub struct N28Res {
    pub per_class: Vec<ScalarRes>,
    pub s: Q,
    pub q2: Q,
    pub cmp: Cmp,
    pub incompat_total: usize,
}

pub fn run_n28(classes: &[ClassIn], forms: &[Vec<Vec<Iv>>], sh: &SeedHyp, tt: usize) -> N28Res {
    let h = sh.gstar.pow(4);
    let n = (tt / 4) as u32;
    let mut per = Vec::new();
    let mut ent = Vec::new();
    let mut inc = 0;
    for (i, c) in classes.iter().enumerate() {
        let r = scalar_search(c, &forms[i], &h, tt, None);
        inc += r.incompat.len();
        ent.push((c.mult, r.m));
        per.push(r);
    }
    let (s, q2) = sums(&ent, n);
    let cmp = compare(&s, &q2, &sh.gstar, &sh.ud);
    N28Res { per_class: per, s, q2, cmp, incompat_total: inc }
}

// ---------------------------------------------------------------------------------------------------------------
// N28b

pub struct StageRec {
    pub stage: usize,
    pub q: Q,
    pub h: Q,
    pub s: Q,
    pub q2: Q,
    pub mmax: Q,
    pub cmp: Cmp,
    pub ms: Vec<u64>,
    pub incompat: Vec<(usize, usize, usize, f64)>,
    pub q_next: Option<Q>,
}

pub struct N28bRes {
    pub stages: Vec<StageRec>,
    pub reason: String,
    pub final_sel: Vec<Option<(usize, usize)>>,
    pub any_incompat: bool,
    pub excluded: bool, // by either comparison at the last stage
}

pub fn run_n28b(classes: &[ClassIn], forms: &[Vec<Vec<Iv>>], sh: &SeedHyp, tt: usize, max_stages: usize) -> N28bRes {
    let n = (tt / 4) as u32;
    let mut q = sh.gstar.clone();
    let mut cur: Vec<ScalarRes> = classes.iter().map(|_| ScalarRes { m: 0, sel: None, incompat: Vec::new(), zero_tests: 0 }).collect();
    let mut stages: Vec<StageRec> = Vec::new();
    let mut reason = String::from("ten-stage cap");
    let mut any_incompat = false;
    let mut excluded = false;
    for stage in 1..=max_stages {
        let h = q.pow(3).mul(&sh.gstar);
        let mut incs = Vec::new();
        for (i, c) in classes.iter().enumerate() {
            let r = scalar_search(c, &forms[i], &h, tt, Some(&cur[i]));
            for &(ci, t, ra) in r.incompat.iter() {
                incs.push((i, ci, t, ra));
            }
            cur[i] = ScalarRes { m: r.m, sel: r.sel, incompat: Vec::new(), zero_tests: r.zero_tests };
        }
        if !incs.is_empty() {
            any_incompat = true;
        }
        let ent: Vec<(u64, u64)> = classes.iter().zip(cur.iter()).map(|(c, r)| (c.mult, r.m)).collect();
        let (s, q2) = sums(&ent, n);
        let mmax_m = classes.iter().zip(cur.iter()).filter(|(c, _)| c.mult > 0).map(|(_, r)| r.m).max().unwrap_or(0);
        let mmax = Q::new(Big::from_u64(mmax_m).pow(n), Big::from_u64(GRID).pow(n));
        let cmp = compare(&s, &q2, &sh.gstar, &sh.ud);
        let ms: Vec<u64> = cur.iter().map(|r| r.m).collect();
        let mut rec = StageRec { stage, q: q.clone(), h, s: s.clone(), q2, mmax: mmax.clone(), cmp: cmp.clone(), ms, incompat: incs, q_next: None };
        let excl = cmp.s_ge || cmp.pur_gt;
        if excl {
            reason = "conditional exclusion".into();
            excluded = true;
            stages.push(rec);
            break;
        }
        let qn = sh.gstar.sub(&s).add(&mmax);
        rec.q_next = Some(qn.clone());
        let stable = qn.eq(&q);
        stages.push(rec);
        if stable {
            reason = "stable q".into();
            break;
        }
        q = qn;
    }
    N28bRes { stages, reason, final_sel: cur.iter().map(|r| r.sel).collect(), any_incompat, excluded }
}

// ---------------------------------------------------------------------------------------------------------------
// Exact inertia of a symmetric integer matrix by congruence

fn minor(a: &[Vec<Big>], skip: &[usize]) -> Vec<usize> {
    (0..a.len()).filter(|i| !skip.contains(i)).collect()
}

/// (number of positive, number of negative eigenvalues) of a symmetric integer matrix.
pub fn inertia(a: &Vec<Vec<Big>>) -> (usize, usize) {
    let mut a = a.clone();
    let (mut pos, mut neg) = (0usize, 0usize);
    loop {
        let n = a.len();
        if n == 0 {
            break;
        }
        // nonzero diagonal pivot
        if let Some(i) = (0..n).find(|&i| !a[i][i].is_zero()) {
            let p = a[i][i].clone();
            if p.sign() > 0 {
                pos += 1;
            } else {
                neg += 1;
            }
            let ap = p.abs();
            let rest = minor(&a, &[i]);
            let mut b = vec![vec![Big::zero(); rest.len()]; rest.len()];
            for (x, &r) in rest.iter().enumerate() {
                for (y, &c) in rest.iter().enumerate() {
                    let prod = a[r][i].mul(&a[i][c]);
                    let t = a[r][c].mul(&ap);
                    b[x][y] = if p.sign() > 0 { t.sub(&prod) } else { t.add(&prod) };
                }
            }
            a = b;
            continue;
        }
        // all diagonal zero: a nonzero off-diagonal entry gives a hyperbolic 2x2 pivot
        let mut found = None;
        'o: for i in 0..n {
            for j in i + 1..n {
                if !a[i][j].is_zero() {
                    found = Some((i, j));
                    break 'o;
                }
            }
        }
        match found {
            None => break, // remaining matrix is zero
            Some((i, j)) => {
                pos += 1;
                neg += 1;
                let bv = a[i][j].clone();
                let ab = bv.abs();
                let rest = minor(&a, &[i, j]);
                let mut b = vec![vec![Big::zero(); rest.len()]; rest.len()];
                for (x, &r) in rest.iter().enumerate() {
                    for (y, &c) in rest.iter().enumerate() {
                        let cj = a[r][j].mul(&a[i][c]).add(&a[r][i].mul(&a[j][c]));
                        let t = a[r][c].mul(&ab);
                        b[x][y] = if bv.sign() > 0 { t.sub(&cj) } else { t.add(&cj) };
                    }
                }
                a = b;
            }
        }
    }
    (pos, neg)
}

// ---------------------------------------------------------------------------------------------------------------
// N28c

pub fn cmat_iv(c: &ClassIn, t: usize) -> Vec<Vec<Iv>> {
    let mut m = vec![vec![Iv::zero(); 4]; 4];
    for i in 0..4 {
        for j in 0..4 {
            let a = c.a[pair_index(i, j)][t].clone();
            m[i][j] = if c.kind == Kind::Rest {
                let prod = if i == j { c.gb[i].square() } else { c.gb[i].mul(&c.gb[j]) };
                a.sub(&prod)
            } else {
                a
            };
        }
    }
    m
}

/// Common-denominator integer images of rationals: (numerators over the common denominator, denominator).
pub fn to_common(qs: &[&Q]) -> (Vec<Big>, Big) {
    let mut dens: Vec<Big> = Vec::new();
    for q in qs {
        if !dens.iter().any(|d| *d == q.d) {
            dens.push(q.d.clone());
        }
    }
    let mut total = Big::from_i128(1);
    for d in dens.iter() {
        total = total.mul(d);
    }
    let mut out = Vec::new();
    for q in qs {
        let mut mult = Big::from_i128(1);
        let mut skipped = false;
        for d in dens.iter() {
            if !skipped && *d == q.d {
                skipped = true;
                continue;
            }
            mult = mult.mul(d);
        }
        out.push(q.n.mul(&mult));
    }
    (out, total)
}

/// Row-radius Loewner bounds of entrywise intervals [lo, hi] (integers over a common denominator D):
/// returns the doubled integer matrices (L, U) over the denominator 2D, L = M - diag(R 1), U = M + diag(R 1).
pub fn row_radius(lo: &Vec<Vec<Big>>, hi: &Vec<Vec<Big>>) -> (Vec<Vec<Big>>, Vec<Vec<Big>>) {
    let n = lo.len();
    let mut l = vec![vec![Big::zero(); n]; n];
    let mut u = vec![vec![Big::zero(); n]; n];
    for i in 0..n {
        let mut width_sum = Big::zero();
        for j in 0..n {
            let sum = lo[i][j].add(&hi[i][j]);
            width_sum = width_sum.add(&hi[i][j].sub(&lo[i][j]));
            l[i][j] = sum.clone();
            u[i][j] = sum;
        }
        l[i][i] = l[i][i].sub(&width_sum);
        u[i][i] = u[i][i].add(&width_sum);
    }
    (l, u)
}

pub struct LU {
    pub l: Vec<Vec<Big>>,
    pub u: Vec<Vec<Big>>,
}

pub struct N28cClass {
    pub f: usize,
    pub ranks: Vec<u64>,
    pub rank_src: Vec<String>,
    pub scalar_m: u64,
    pub incompat: Vec<(usize, String)>,
    pub nonincreasing: bool,
}

pub struct N28cRes {
    pub classes: Vec<N28cClass>,
    pub s: Q,
    pub q2: Q,
    pub cmp: Cmp,
    pub s_scalar: Q,
    pub incompat_any: bool,
}

pub fn run_n28c(classes: &[ClassIn], n28: &N28Res, sh: &SeedHyp, tt: usize) -> N28cRes {
    let n = (tt / 4) as u32;
    let h = sh.gstar.pow(4);
    let nb = Big::from_u64(GRID);
    let mut out = Vec::new();
    let mut ent = Vec::new();
    let mut ent_scalar = Vec::new();
    let mut incompat_any = false;
    for (ci, c) in classes.iter().enumerate() {
        let scalar_m = n28.per_class[ci].m;
        ent_scalar.push((c.mult, scalar_m));
        if !n28.per_class[ci].incompat.is_empty() {
            incompat_any = true;
        }
        let jmax = 1 + 3 / c.f;
        // interval matrices for t = 0..4 and a common denominator
        let mats: Vec<Vec<Vec<Iv>>> = (0..NT).map(|t| cmat_iv(c, t)).collect();
        let mut qs: Vec<&Q> = Vec::new();
        for t in 0..NT {
            for i in 0..4 {
                for j in 0..4 {
                    qs.push(&mats[t][i][j].lo);
                    qs.push(&mats[t][i][j].hi);
                }
            }
        }
        let (ints, den) = to_common(&qs);
        let den2 = den.mul_i128(2);
        let at = |t: usize, i: usize, j: usize, hi: bool| -> &Big { &ints[t * 32 + (i * 4 + j) * 2 + if hi { 1 } else { 0 }] };
        let mut lu: Vec<LU> = Vec::new();
        for t in 0..NT {
            let lo: Vec<Vec<Big>> = (0..4).map(|i| (0..4).map(|j| at(t, i, j, false).clone()).collect()).collect();
            let hi: Vec<Vec<Big>> = (0..4).map(|i| (0..4).map(|j| at(t, i, j, true).clone()).collect()).collect();
            let (l, u) = row_radius(&lo, &hi);
            lu.push(LU { l, u });
        }
        let delta = allowance(c.kind, &h);
        let mut cls = N28cClass { f: c.f, ranks: vec![0; jmax], rank_src: vec!["none".to_string(); jmax], scalar_m, incompat: Vec::new(), nonincreasing: true };
        let mut skip = [false; 4];
        for t in 0..4 {
            let e = (tt - 2 * t) as u32;
            let ne = nb.pow(e);
            let ne2 = nb.pow(e - 2);
            // U must be positive semidefinite
            let (_, un) = inertia(&lu[t].u);
            if un > 0 {
                cls.incompat.push((t, "U not positive semidefinite".to_string()));
                skip[t] = true;
                continue;
            }
            let hint = |m: u64| -> Vec<Vec<Big>> {
                let mb = Big::from_u64(m);
                let p = nb.mul(&mb.mul(&ne2).add(&mb.pow(e - 1)));
                let qd = ne.add(&mb.pow(e));
                let qdd = qd.mul(&delta.d);
                let pdd = p.mul(&delta.d);
                let diag = delta.n.mul_i128(4).mul(&den2).mul(&qd);
                let mut hm = vec![vec![Big::zero(); 4]; 4];
                for i in 0..4 {
                    for j in 0..4 {
                        let mut v = lu[t + 1].l[i][j].mul(&qdd).sub(&lu[t].u[i][j].mul(&pdd));
                        if i == j {
                            v = v.sub(&diag);
                        }
                        hm[i][j] = v;
                    }
                }
                hm
            };
            let pos_at = |m: u64| -> usize { inertia(&hint(m)).0 };
            if pos_at(GRID) > 0 {
                cls.incompat.push((t, "H(1) has positive inertia".to_string()));
                skip[t] = true;
                continue;
            }
            for j in 1..=jmax {
                let thr = 1 + c.f * (j - 1);
                let m = if pos_at(0) < thr {
                    0
                } else {
                    let (mut lo, mut hi) = (0u64, GRID);
                    while hi - lo > 1 {
                        let mid = lo + (hi - lo) / 2;
                        if pos_at(mid) >= thr {
                            lo = mid;
                        } else {
                            hi = mid;
                        }
                    }
                    lo
                };
                if m > cls.ranks[j - 1] {
                    cls.ranks[j - 1] = m;
                    cls.rank_src[j - 1] = format!("matrix t={t}");
                }
            }
        }
        // the original scalar candidate competes for the first rank (it keeps the tie)
        if scalar_m >= cls.ranks[0] && scalar_m > 0 {
            cls.ranks[0] = scalar_m;
            cls.rank_src[0] = "scalar".to_string();
        }
        for j in 1..jmax {
            if cls.ranks[j] > cls.ranks[j - 1] {
                cls.nonincreasing = false;
            }
        }
        if !cls.incompat.is_empty() {
            incompat_any = true;
        }
        for &m in cls.ranks.iter() {
            ent.push((c.mult, m));
        }
        out.push(cls);
    }
    let (s, q2) = sums(&ent, n);
    let (s_scalar, _) = sums(&ent_scalar, n);
    let cmp = compare(&s, &q2, &sh.gstar, &sh.ud);
    N28cRes { classes: out, s, q2, cmp, s_scalar, incompat_any }
}
