//! YM-N23 independent reducer. Frozen from design.md (amendments 1–3 override
//! the original text) and the task's operational definitions. Rust standard
//! library only. Decisions use the formulas in the comment on `decide`.
//!
//! Record grammar (whitespace-separated, one record per line):
//!   # YM-N23 hotrg model=<m> beta=<b> cutoff=<c> chi=<chi> ...
//!   step <s> k <k> dir <time|space> ... discarded <frac> ...
//!   rec  ... k <k> p <p_k> ... logZ_2px2p <v> ... eig <values>
//!   col  ... k <k> p <p_k> logZ_2px4p <v> ... eig <values>
//! The rec `kappa` field is the retired estimator and is ignored.

use std::collections::BTreeMap;
use std::env;
use std::fs;
use std::io::{self, Write};
use std::process::ExitCode;

const E1_BETAS: &[f64] = &[
    0.1, 0.2, 0.3, 0.5, 0.8, 1.0, 1.2, 1.3, 1.4, 1.5, 1.6, 1.7, 1.8,
];
const E1A_BETAS: &[f64] = &[0.1, 0.2, 0.3];
const E1C_BETAS: &[f64] = &[1.2, 1.3, 1.4, 1.5, 1.6];
const E1D_BETAS: &[f64] = &[1.4, 1.5, 1.6, 1.7, 1.8];
const E1_W: &[i64] = &[16, 32, 64, 128];
/// O(3) ladder in registration order. Last two are the convergence pair.
const O3_LADDER: &[(i64, i64)] = &[(3, 32), (3, 48), (4, 48), (4, 64), (5, 64)];
const O3_PREV: (i64, i64) = (4, 64);
const O3_TOP: (i64, i64) = (5, 64);
/// O(2) amendment-3 ladder. Last two are the convergence pair.
const O2_LADDER: &[(i64, i64)] = &[(4, 32), (4, 48), (6, 48), (6, 64), (8, 64)];
const O2_PREV: (i64, i64) = (6, 64);
const O2_TOP: (i64, i64) = (8, 64);

const E1_REL: f64 = 0.01;
const E2_REL: f64 = 0.02;
const E2_ABS: f64 = 2e-4;
const E1A_REL: f64 = 0.02;
const E1B_REL: f64 = 1e-6;
const E2A_REL: f64 = 0.10;
const E2D_VAR: f64 = 0.20;
const E2D_FLOOR: f64 = 0.1;
const E2A_ZLO: f64 = 3.0;
const E2A_ZHI: f64 = 8.0;
const E2C_ZMIN: f64 = 5.0;
const ZETA_SNAP: f64 = 1e-6;
const BETA_TOL: f64 = 1e-6;

#[derive(Clone, Copy, PartialEq, Eq)]
enum Status {
    Pass,
    Fail,
    Unresolved,
}

impl Status {
    fn as_str(self) -> &'static str {
        match self {
            Status::Pass => "PASS",
            Status::Fail => "FAIL",
            Status::Unresolved => "UNRESOLVED",
        }
    }
}

struct Verdict {
    name: &'static str,
    status: Status,
    detail: String,
}

#[derive(Clone, Default)]
struct Level {
    p: Option<i64>,
    logz_2px2p: Option<f64>,
    logz_2px4p: Option<f64>,
    eig_m: Vec<f64>,
    eig_c: Vec<f64>,
    p_mismatch: bool,
}

struct Run {
    model: String,
    beta: f64,
    cutoff: i64,
    chi: i64,
    levels: BTreeMap<i64, Level>,
}

#[derive(Clone, PartialEq, Eq, PartialOrd, Ord)]
struct Key {
    model: String,
    beta_key: i64,
    cutoff: i64,
    chi: i64,
}

struct FileData {
    name: String,
    error: Option<String>,
    max_discarded: Option<f64>,
    max_discarded_step: Option<i64>,
    n_steps: usize,
    runs: BTreeMap<Key, Run>,
    notes: Vec<String>,
}

fn beta_key(beta: f64) -> i64 {
    (beta * 1e6).round() as i64
}

fn norm_model(s: &str) -> String {
    s.chars()
        .filter(|c| c.is_ascii_alphanumeric())
        .collect::<String>()
        .to_lowercase()
}

fn as_int(x: f64) -> Option<i64> {
    if !x.is_finite() {
        return None;
    }
    let r = x.round();
    if (x - r).abs() > 1e-6 || r < i64::MIN as f64 || r > i64::MAX as f64 {
        return None;
    }
    Some(r as i64)
}

fn pow2(k: i64) -> Option<i64> {
    if (0..62).contains(&k) {
        Some(1_i64 << k)
    } else {
        None
    }
}

/// P = W = 2 p_k = 2^{k+1}.
fn block_p(k: i64) -> Option<i64> {
    pow2(k + 1)
}

fn fmt_f(x: f64) -> String {
    format!("{x:.16e}")
}

fn fmt_opt(x: Option<f64>) -> String {
    match x {
        Some(v) => fmt_f(v),
        None => "NA".to_string(),
    }
}

fn near_beta(a: f64, b: f64) -> bool {
    (a - b).abs() <= BETA_TOL
}

/// Symmetric relative difference |a-b|/max(|a|,|b|).
/// Both zero → 0. Otherwise a zero denominator → None (not finite).
fn srel(a: f64, b: f64) -> Option<f64> {
    let m = a.abs().max(b.abs());
    if m == 0.0 {
        Some(0.0)
    } else if m.is_finite() {
        Some((a - b).abs() / m)
    } else {
        None
    }
}

fn series_mass(beta: f64) -> Option<f64> {
    if !(beta > 0.0) {
        return None;
    }
    Some(-(beta / 3.0).ln() - 2.0 * beta / 3.0 + beta * beta / 15.0)
}

fn xi_3loop(beta: f64) -> Option<f64> {
    if !(beta > 0.0) {
        return None;
    }
    let c = 0.0125;
    let a1 = 0.091;
    let two_pi_beta = 2.0 * std::f64::consts::PI * beta;
    Some(c * two_pi_beta.exp() / two_pi_beta * (1.0 - a1 / beta))
}

fn sort_desc(v: &[f64]) -> Option<Vec<f64>> {
    if v.iter().any(|x| !x.is_finite()) {
        return None;
    }
    let mut w = v.to_vec();
    w.sort_by(|a, b| b.partial_cmp(a).unwrap());
    Some(w)
}

/// m = -ln(λ1/λ0) / p_k. Undefined if the ratio is not in (0, 1).
fn gap_of(eigs: &[f64], p_k: i64) -> Option<f64> {
    if p_k <= 0 || eigs.len() < 2 {
        return None;
    }
    let w = sort_desc(eigs)?;
    let lam0 = w[0];
    let lam1 = w[1];
    if !(lam0 > 0.0) || !(lam1 > 0.0) {
        return None;
    }
    let ratio = lam1 / lam0;
    if !(ratio > 0.0) || !(ratio < 1.0) {
        return None;
    }
    Some(-ratio.ln() / p_k as f64)
}

/// Excited triplet λ1, λ2, λ3 (the three eigenvalues below the largest).
fn triplet_spread(eigs: &[f64]) -> Option<f64> {
    if eigs.len() < 4 {
        return None;
    }
    let w = sort_desc(eigs)?;
    let a = w[1];
    let b = w[2];
    let c = w[3];
    let hi = a.max(b).max(c);
    let lo = a.min(b).min(c);
    let denom = a.abs().max(b.abs()).max(c.abs());
    if denom == 0.0 {
        Some(0.0)
    } else {
        Some((hi - lo) / denom)
    }
}

fn parse_f64(s: &str) -> Option<f64> {
    let v: f64 = s.parse().ok()?;
    if v.is_finite() {
        Some(v)
    } else {
        None
    }
}

struct Header {
    model: Option<String>,
    beta: Option<f64>,
    cutoff: Option<i64>,
    chi: Option<i64>,
}

fn parse_header_line(line: &str) -> Header {
    let mut h = Header {
        model: None,
        beta: None,
        cutoff: None,
        chi: None,
    };
    for tok in line.split_whitespace() {
        let tok = tok.trim_start_matches('#');
        if let Some((k, v)) = tok.split_once('=') {
            match k {
                "model" => h.model = Some(norm_model(v)),
                "beta" => h.beta = parse_f64(v),
                "cutoff" => h.cutoff = parse_f64(v).and_then(as_int),
                "chi" => h.chi = parse_f64(v).and_then(as_int),
                _ => {}
            }
        }
    }
    h
}

struct Kv {
    model: Option<String>,
    beta: Option<f64>,
    cutoff: Option<i64>,
    chi: Option<i64>,
    k: Option<i64>,
    p: Option<i64>,
    logz_2px2p: Option<f64>,
    logz_2px4p: Option<f64>,
    discarded: Option<f64>,
    step: Option<i64>,
    eig: Vec<f64>,
}

fn parse_kv(kind: &str, tokens: &[&str]) -> Kv {
    let mut kv = Kv {
        model: None,
        beta: None,
        cutoff: None,
        chi: None,
        k: None,
        p: None,
        logz_2px2p: None,
        logz_2px4p: None,
        discarded: None,
        step: None,
        eig: Vec::new(),
    };
    // `step <s> k <k> ...` — the step index is positional.
    let mut i = 0;
    if kind == "step" && !tokens.is_empty() {
        kv.step = parse_f64(tokens[0]).and_then(as_int);
        i = 1;
    }
    while i < tokens.len() {
        let key = tokens[i];
        if key == "eig" {
            i += 1;
            while i < tokens.len() {
                if let Some(v) = parse_f64(tokens[i]) {
                    kv.eig.push(v);
                    i += 1;
                } else {
                    break;
                }
            }
            continue;
        }
        if i + 1 >= tokens.len() {
            break;
        }
        let val = tokens[i + 1];
        match key {
            "model" => kv.model = Some(norm_model(val)),
            "beta" => kv.beta = parse_f64(val),
            "cutoff" => kv.cutoff = parse_f64(val).and_then(as_int),
            "chi" => kv.chi = parse_f64(val).and_then(as_int),
            "k" => kv.k = parse_f64(val).and_then(as_int),
            "p" => kv.p = parse_f64(val).and_then(as_int),
            "logZ_2px2p" => kv.logz_2px2p = parse_f64(val),
            "logZ_2px4p" => kv.logz_2px4p = parse_f64(val),
            "discarded" => kv.discarded = parse_f64(val),
            _ => {}
        }
        i += 2;
    }
    kv
}

fn upsert_run<'a>(
    runs: &'a mut BTreeMap<Key, Run>,
    model: &str,
    beta: f64,
    cutoff: i64,
    chi: i64,
) -> &'a mut Run {
    let key = Key {
        model: model.to_string(),
        beta_key: beta_key(beta),
        cutoff,
        chi,
    };
    runs.entry(key).or_insert_with(|| Run {
        model: model.to_string(),
        beta,
        cutoff,
        chi,
        levels: BTreeMap::new(),
    })
}

fn load_file(path: &str) -> FileData {
    let text = match fs::read_to_string(path) {
        Ok(t) => t,
        Err(e) => {
            return FileData {
                name: path.to_string(),
                error: Some(e.to_string()),
                max_discarded: None,
                max_discarded_step: None,
                n_steps: 0,
                runs: BTreeMap::new(),
                notes: Vec::new(),
            };
        }
    };
    let mut header = Header {
        model: None,
        beta: None,
        cutoff: None,
        chi: None,
    };
    let mut data = FileData {
        name: path.to_string(),
        error: None,
        max_discarded: None,
        max_discarded_step: None,
        n_steps: 0,
        runs: BTreeMap::new(),
        notes: Vec::new(),
    };
    for raw in text.lines() {
        let line = raw.trim();
        if line.is_empty() {
            continue;
        }
        if line.starts_with('#') {
            let h = parse_header_line(line);
            if h.model.is_some() {
                header = h;
            }
            continue;
        }
        let tokens: Vec<&str> = line.split_whitespace().collect();
        if tokens.is_empty() {
            continue;
        }
        let kind = tokens[0];
        if kind != "step" && kind != "rec" && kind != "col" {
            continue;
        }
        let kv = parse_kv(kind, &tokens[1..]);
        if kind == "step" {
            data.n_steps += 1;
            if let Some(d) = kv.discarded {
                let replace = match data.max_discarded {
                    None => true,
                    Some(m) => d > m,
                };
                if replace {
                    data.max_discarded = Some(d);
                    data.max_discarded_step = kv.step;
                }
            }
            continue;
        }
        let model = match kv.model.clone().or_else(|| header.model.clone()) {
            Some(m) if !m.is_empty() => m,
            _ => {
                data.notes.push("record missing model".to_string());
                continue;
            }
        };
        let beta = match kv.beta.or(header.beta) {
            Some(b) => b,
            None => {
                data.notes.push("record missing beta".to_string());
                continue;
            }
        };
        let cutoff = match kv.cutoff.or(header.cutoff) {
            Some(c) => c,
            None => {
                data.notes.push("record missing cutoff".to_string());
                continue;
            }
        };
        let chi = match kv.chi.or(header.chi) {
            Some(c) => c,
            None => {
                data.notes.push("record missing chi".to_string());
                continue;
            }
        };
        let k = match kv.k {
            Some(k) => k,
            None => {
                data.notes.push("record missing k".to_string());
                continue;
            }
        };
        let run = upsert_run(&mut data.runs, &model, beta, cutoff, chi);
        let level = run.levels.entry(k).or_default();
        let expect = pow2(k);
        if let Some(p) = kv.p {
            if level.p.is_some() && level.p != Some(p) {
                data.notes
                    .push(format!("duplicate p at k={k}; kept the later record"));
            }
            level.p = Some(p);
            if expect != Some(p) {
                level.p_mismatch = true;
            }
        } else if expect.is_none() {
            level.p_mismatch = true;
        }
        if kind == "rec" {
            if level.logz_2px2p.is_some() || !level.eig_m.is_empty() {
                data.notes
                    .push(format!("duplicate rec at k={k}; kept the later record"));
            }
            level.logz_2px2p = kv.logz_2px2p;
            level.eig_m = kv.eig;
        } else {
            if level.logz_2px4p.is_some() || !level.eig_c.is_empty() {
                data.notes
                    .push(format!("duplicate col at k={k}; kept the later record"));
            }
            level.logz_2px4p = kv.logz_2px4p;
            level.eig_c = kv.eig;
        }
    }
    data
}

fn merge_runs(files: &[FileData]) -> BTreeMap<Key, Run> {
    let mut all: BTreeMap<Key, Run> = BTreeMap::new();
    for f in files {
        for (k, run) in &f.runs {
            let dest = all.entry(k.clone()).or_insert_with(|| Run {
                model: run.model.clone(),
                beta: run.beta,
                cutoff: run.cutoff,
                chi: run.chi,
                levels: BTreeMap::new(),
            });
            for (lk, level) in &run.levels {
                // Later file on the command line replaces the same level.
                dest.levels.insert(*lk, level.clone());
            }
        }
    }
    all
}

fn level_divisor(level: &Level, k: i64) -> Option<i64> {
    let expect = pow2(k)?;
    match level.p {
        Some(p) if p == expect && !level.p_mismatch => Some(p),
        None if !level.p_mismatch => Some(expect),
        _ => None,
    }
}

fn kappa_at(run: &Run, k: i64) -> Option<f64> {
    let col = run.levels.get(&k)?;
    let rec = run.levels.get(&(k + 1))?;
    if level_divisor(col, k).is_none() || level_divisor(rec, k + 1).is_none() {
        return None;
    }
    let a = col.logz_2px4p?;
    let b = rec.logz_2px2p?;
    let kappa = 2.0 * a - b;
    if kappa.is_finite() {
        Some(kappa)
    } else {
        None
    }
}

fn m_m_at(run: &Run, k: i64) -> Option<f64> {
    let level = run.levels.get(&k)?;
    let p = level_divisor(level, k)?;
    gap_of(&level.eig_m, p)
}

fn m_c_at(run: &Run, k: i64) -> Option<f64> {
    let level = run.levels.get(&k)?;
    let p = level_divisor(level, k)?;
    gap_of(&level.eig_c, p)
}

fn find_run<'a>(
    cat: &'a BTreeMap<Key, Run>,
    model: &str,
    beta: f64,
    cutoff: i64,
    chi: i64,
) -> Option<&'a Run> {
    cat.values().find(|r| {
        r.model == model && r.cutoff == cutoff && r.chi == chi && near_beta(r.beta, beta)
    })
}

fn ladder_present(cat: &BTreeMap<Key, Run>, model: &str, beta: f64, ladder: &[(i64, i64)]) -> bool {
    ladder
        .iter()
        .all(|&(c, chi)| find_run(cat, model, beta, c, chi).is_some())
}

fn betas_of(cat: &BTreeMap<Key, Run>, model: &str) -> Vec<f64> {
    let mut v = Vec::new();
    for r in cat.values() {
        if r.model == model && !v.iter().any(|b| near_beta(*b, r.beta)) {
            v.push(r.beta);
        }
    }
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    v
}

struct AcceptedGap {
    m: f64,
    rel: f64,
    mc_top: f64,
}

/// Accepted m_M at this k, or None if M-C or the ladder test fails
/// or either gap is undefined.
fn accepted_gap(top: &Run, prev: &Run, k: i64) -> Option<AcceptedGap> {
    let mm = m_m_at(top, k)?;
    let mc = m_c_at(top, k)?;
    let mm_p = m_m_at(prev, k)?;
    let mc_p = m_c_at(prev, k)?;
    if !(mm > 0.0) || !(mm_p > 0.0) {
        return None;
    }
    let mc_top = (mm - mc).abs() / mm;
    let mc_prev = (mm_p - mc_p).abs() / mm_p;
    let rel = srel(mm, mm_p)?;
    if mc_top <= E1_REL && mc_prev <= E1_REL && rel <= E1_REL {
        Some(AcceptedGap {
            m: mm,
            rel,
            mc_top,
        })
    } else {
        None
    }
}

fn k_for_w(w: i64) -> Option<i64> {
    // W = 2^{k+1} ⇒ k+1 = log2(W).
    if w <= 0 || w.count_ones() != 1 {
        return None;
    }
    Some(w.trailing_zeros() as i64 - 1)
}

struct Minf {
    m: f64,
    w: i64,
}

fn m_inf(cat: &BTreeMap<Key, Run>, beta: f64) -> Option<Minf> {
    let top = find_run(cat, "o3", beta, O3_TOP.0, O3_TOP.1)?;
    let prev = find_run(cat, "o3", beta, O3_PREV.0, O3_PREV.1)?;
    let mut best: Option<Minf> = None;
    let ks: Vec<i64> = top
        .levels
        .keys()
        .copied()
        .filter(|k| prev.levels.contains_key(k))
        .collect();
    for k in ks {
        let w = block_p(k)?;
        let g = accepted_gap(top, prev, k)?;
        if w as f64 * g.m >= 8.0 {
            let take = match best {
                None => true,
                Some(ref b) => w > b.w,
            };
            if take {
                best = Some(Minf { m: g.m, w });
            }
        }
    }
    best
}

fn kappa_converged(top: &Run, prev: &Run, k: i64) -> Option<f64> {
    let kt = kappa_at(top, k)?;
    let kp = kappa_at(prev, k)?;
    let abs = (kt - kp).abs();
    let rel_ok = match srel(kt, kp) {
        Some(r) => r <= E2_REL,
        None => false,
    };
    if rel_ok || abs <= E2_ABS {
        Some(kt)
    } else {
        None
    }
}

#[derive(Clone)]
struct KappaPoint {
    beta: f64,
    p: i64,
    zeta: f64,
    kappa: f64,
    ladder_ok: bool,
}

fn o3_kappa_points(cat: &BTreeMap<Key, Run>) -> Vec<KappaPoint> {
    let mut out = Vec::new();
    for beta in betas_of(cat, "o3") {
        let Some(minf) = m_inf(cat, beta) else {
            continue;
        };
        let Some(top) = find_run(cat, "o3", beta, O3_TOP.0, O3_TOP.1) else {
            continue;
        };
        let Some(prev) = find_run(cat, "o3", beta, O3_PREV.0, O3_PREV.1) else {
            continue;
        };
        let ladder_ok = ladder_present(cat, "o3", beta, O3_LADDER);
        let mut ks: Vec<i64> = top.levels.keys().copied().collect();
        ks.sort();
        for k in ks {
            let Some(p) = block_p(k) else { continue };
            let Some(kappa) = kappa_converged(top, prev, k) else {
                continue;
            };
            out.push(KappaPoint {
                beta,
                p,
                zeta: minf.m * p as f64,
                kappa,
                ladder_ok,
            });
        }
    }
    out.sort_by(|a, b| {
        a.p.cmp(&b.p)
            .then(a.zeta.partial_cmp(&b.zeta).unwrap())
            .then(a.beta.partial_cmp(&b.beta).unwrap())
    });
    out
}

struct CurvePoint {
    zeta: f64,
    kappa: f64,
}

/// Log-linear interpolation in ζ. No extrapolation.
/// Exact hit (within ZETA_SNAP) wins over a bracket.
/// A nonpositive κ is returned on an exact hit and is never used as a bracket.
/// Tie inside a snap cluster of positive κ: geometric mean. If any κ in the
/// cluster is <= 0, the cluster value is that nonpositive κ (the most negative).
fn interp_log(points: &[CurvePoint], zeta: f64) -> Option<f64> {
    if points.is_empty() {
        return None;
    }
    let mut cluster: Vec<&CurvePoint> = Vec::new();
    for pt in points {
        if (pt.zeta - zeta).abs() <= ZETA_SNAP {
            cluster.push(pt);
        }
    }
    if !cluster.is_empty() {
        if cluster.iter().any(|p| !(p.kappa > 0.0)) {
            return Some(
                cluster
                    .iter()
                    .map(|p| p.kappa)
                    .fold(f64::INFINITY, f64::min),
            );
        }
        let mean_ln = cluster.iter().map(|p| p.kappa.ln()).sum::<f64>() / cluster.len() as f64;
        return Some(mean_ln.exp());
    }
    let mut lo: Option<&CurvePoint> = None;
    let mut hi: Option<&CurvePoint> = None;
    for pt in points {
        if pt.zeta < zeta - ZETA_SNAP && pt.kappa > 0.0 {
            lo = Some(pt);
        }
        if pt.zeta > zeta + ZETA_SNAP && pt.kappa > 0.0 && hi.is_none() {
            // Only the nearest positive neighbor if the open interval contains
            // no nonpositive sample. Checked below.
            hi = Some(pt);
            break;
        }
    }
    let lo = lo?;
    let hi = hi?;
    // Do not interpolate across a nonpositive sample.
    if points.iter().any(|p| {
        p.zeta > lo.zeta + ZETA_SNAP && p.zeta < hi.zeta - ZETA_SNAP && !(p.kappa > 0.0)
    }) {
        return None;
    }
    // The bracket must be adjacent in the positive subsequence: no positive
    // point strictly between them (already true if lo is the greatest lower
    // and hi is the least upper).
    if !(hi.zeta > lo.zeta) {
        return None;
    }
    let t = (zeta - lo.zeta) / (hi.zeta - lo.zeta);
    if !(t >= 0.0 && t <= 1.0) {
        return None;
    }
    let ln_k = (1.0 - t) * lo.kappa.ln() + t * hi.kappa.ln();
    Some(ln_k.exp())
}

fn curve_covers(points: &[CurvePoint], zlo: f64, zhi: f64) -> bool {
    if points.iter().any(|p| {
        !(p.kappa > 0.0) && p.zeta >= zlo - ZETA_SNAP && p.zeta <= zhi + ZETA_SNAP
    }) {
        return false;
    }
    match (interp_log(points, zlo), interp_log(points, zhi)) {
        (Some(a), Some(b)) => a > 0.0 && b > 0.0,
        _ => false,
    }
}

/// First downward crossing of `thr` as ζ increases.
/// Exact equality wins at the smallest such ζ.
/// Otherwise log-linear interpolation on the first adjacent pair with
/// κ_left > thr > κ_right, both positive. Upward crossings are ignored.
/// Several crossings → the one at the smallest ζ (scan order).
fn zeta_star(points: &[CurvePoint], thr: f64) -> Option<f64> {
    if !(thr > 0.0) {
        return None;
    }
    for p in points {
        if p.kappa > 0.0 && p.kappa == thr {
            return Some(p.zeta);
        }
    }
    for w in points.windows(2) {
        let a = &w[0];
        let b = &w[1];
        if a.kappa > thr && b.kappa < thr && a.kappa > 0.0 && b.kappa > 0.0 && b.zeta > a.zeta {
            let t = (thr.ln() - a.kappa.ln()) / (b.kappa.ln() - a.kappa.ln());
            if t.is_finite() && t >= -1e-9 && t <= 1.0 + 1e-9 {
                let t = t.clamp(0.0, 1.0);
                return Some(a.zeta + t * (b.zeta - a.zeta));
            }
        }
    }
    None
}

fn spread_over_max(vals: &[f64]) -> Option<f64> {
    if vals.is_empty() {
        return None;
    }
    let hi = vals.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    let lo = vals.iter().cloned().fold(f64::INFINITY, f64::min);
    let denom = hi.abs().max(lo.abs());
    if denom == 0.0 {
        Some(0.0)
    } else if denom.is_finite() {
        Some((hi - lo) / denom)
    } else {
        None
    }
}

fn join_f(xs: &[f64]) -> String {
    xs.iter().map(|x| fmt_f(*x)).collect::<Vec<_>>().join(",")
}

fn join_i(xs: &[i64]) -> String {
    xs.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(",")
}

fn decide(cat: &BTreeMap<Key, Run>, any_missing: bool) -> Vec<Verdict> {
    let mut v = Vec::new();
    v.push(decide_e1a(cat));
    v.push(decide_e1b(cat));
    v.push(decide_e1c(cat));
    v.push(decide_e1d(cat));
    let points = o3_kappa_points(cat);
    v.push(decide_e2a(cat, &points));
    v.push(decide_e2b(&points));
    v.push(decide_e2c(&points));
    v.push(decide_e2d(cat));
    if any_missing {
        for verdict in &mut v {
            if verdict.status == Status::Pass {
                verdict.status = Status::Unresolved;
                verdict.detail = format!("missing_file; {}", verdict.detail);
            } else if !verdict.detail.contains("missing_file") {
                verdict.detail = format!("missing_file; {}", verdict.detail);
            }
        }
    }
    v
}

fn o3_pair<'a>(
    cat: &'a BTreeMap<Key, Run>,
    beta: f64,
) -> Option<(&'a Run, &'a Run)> {
    let top = find_run(cat, "o3", beta, O3_TOP.0, O3_TOP.1)?;
    let prev = find_run(cat, "o3", beta, O3_PREV.0, O3_PREV.1)?;
    Some((top, prev))
}

fn decide_e1a(cat: &BTreeMap<Key, Run>) -> Verdict {
    // FAIL if any accepted gap at W in {16,32,64,128}, for a β <= 0.3 that has
    // the convergence pair, misses the series by more than 2%.
    // PASS only if every registered β in {0.1, 0.2, 0.3}, and every extra
    // β <= 0.3 that has the convergence pair, has the full ladder and an
    // accepted gap within 2% at each of those W. An extra β with no pair is
    // ignored. A registered β with no pair is unresolved.
    let mut betas = betas_of(cat, "o3");
    betas.retain(|b| *b <= 0.3 + BETA_TOL);
    for b in E1A_BETAS {
        if !betas.iter().any(|x| near_beta(*x, *b)) {
            betas.push(*b);
        }
    }
    betas.sort_by(|a, b| a.partial_cmp(b).unwrap());
    betas.dedup_by(|a, b| near_beta(*a, *b));

    let mut fails = Vec::new();
    let mut blocks = Vec::new();
    let mut oks = Vec::new();
    let mut expect_ok = 0usize;
    for beta in &betas {
        let required = E1A_BETAS.iter().any(|b| near_beta(*b, *beta));
        let in_data = betas_of(cat, "o3").iter().any(|b| near_beta(*b, *beta));
        if !in_data {
            if required {
                blocks.push(format!("beta={} absent", fmt_f(*beta)));
            }
            continue;
        }
        let pair = o3_pair(cat, *beta);
        if pair.is_none() {
            if required {
                blocks.push(format!(
                    "beta={} no_convergence_pair_(4,64)_and_(5,64)",
                    fmt_f(*beta)
                ));
            }
            continue;
        }
        let ladder_ok = ladder_present(cat, "o3", *beta, O3_LADDER);
        let Some(series) = series_mass(*beta) else {
            blocks.push(format!("beta={} series_undefined", fmt_f(*beta)));
            continue;
        };
        if !(series.abs() > 0.0) {
            blocks.push(format!("beta={} series_zero", fmt_f(*beta)));
            continue;
        }
        expect_ok += E1_W.len();
        for &w in E1_W {
            let Some(k) = k_for_w(w) else { continue };
            match pair {
                None => {
                    blocks.push(format!("beta={} W={w} no_convergence_pair", fmt_f(*beta)));
                }
                Some((top, prev)) => match accepted_gap(top, prev, k) {
                    None => {
                        blocks.push(format!(
                            "beta={} W={w} not_accepted mM_top={} mC_top={} mM_prev={}",
                            fmt_f(*beta),
                            fmt_opt(m_m_at(top, k)),
                            fmt_opt(m_c_at(top, k)),
                            fmt_opt(m_m_at(prev, k))
                        ));
                    }
                    Some(g) => {
                        let rel = (g.m - series).abs() / series.abs();
                        if rel > E1A_REL {
                            fails.push(format!(
                                "beta={} W={w} m={} series={} rel={} mc={} conv={}",
                                fmt_f(*beta),
                                fmt_f(g.m),
                                fmt_f(series),
                                fmt_f(rel),
                                fmt_f(g.mc_top),
                                fmt_f(g.rel)
                            ));
                        } else if !ladder_ok {
                            blocks.push(format!(
                                "beta={} W={w} within_2pct_but_ladder_incomplete m={} series={} rel={}",
                                fmt_f(*beta),
                                fmt_f(g.m),
                                fmt_f(series),
                                fmt_f(rel)
                            ));
                        } else {
                            oks.push(format!(
                                "beta={} W={w} m={} series={} rel={}",
                                fmt_f(*beta),
                                fmt_f(g.m),
                                fmt_f(series),
                                fmt_f(rel)
                            ));
                        }
                    }
                },
            }
        }
    }
    if !fails.is_empty() {
        return Verdict {
            name: "E1a",
            status: Status::Fail,
            detail: fails.join(" | "),
        };
    }
    if !blocks.is_empty() || oks.len() != expect_ok {
        let mut parts = blocks;
        if oks.is_empty() {
            parts.push("no_accepted_comparison".to_string());
        }
        return Verdict {
            name: "E1a",
            status: Status::Unresolved,
            detail: parts.join(" | "),
        };
    }
    Verdict {
        name: "E1a",
        status: Status::Pass,
        detail: oks.join(" | "),
    }
}

fn decide_e1b(cat: &BTreeMap<Key, Run>) -> Verdict {
    // Top rung only. λ1, λ2, λ3 are the three eigenvalues below the largest.
    // FAIL on a decisive spread > 1e-6. PASS only when every registered E1 β
    // has the top rung and all four grid widths.
    // Registered grid is mandatory. An extra β is judged only where the top
    // rung actually has that width; a missing extra width does not block, but
    // a measured spread above 1e-6 does fail.
    let mut need: Vec<f64> = E1_BETAS.to_vec();
    for b in betas_of(cat, "o3") {
        if !need.iter().any(|x| near_beta(*x, b)) {
            need.push(b);
        }
    }
    need.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let mut fails = Vec::new();
    let mut blocks = Vec::new();
    let mut oks = Vec::new();
    let mut required_ok = 0;
    let mut required_n = 0;
    for beta in &need {
        let required = E1_BETAS.iter().any(|b| near_beta(*b, *beta));
        let Some(top) = find_run(cat, "o3", *beta, O3_TOP.0, O3_TOP.1) else {
            if required {
                blocks.push(format!(
                    "beta={} top_rung_(cutoff=5,chi=64)_absent",
                    fmt_f(*beta)
                ));
            }
            continue;
        };
        for &w in E1_W {
            if required {
                required_n += 1;
            }
            let Some(k) = k_for_w(w) else { continue };
            let Some(level) = top.levels.get(&k) else {
                if required {
                    blocks.push(format!("beta={} W={w} level_absent", fmt_f(*beta)));
                }
                continue;
            };
            if level_divisor(level, k).is_none() {
                if required {
                    blocks.push(format!("beta={} W={w} p_mismatch", fmt_f(*beta)));
                }
                continue;
            }
            match triplet_spread(&level.eig_m) {
                None => {
                    if required {
                        blocks.push(format!(
                            "beta={} W={w} triplet_undefined n_eig={}",
                            fmt_f(*beta),
                            level.eig_m.len()
                        ));
                    }
                }
                Some(spread) => {
                    if spread > E1B_REL {
                        fails.push(format!(
                            "beta={} W={w} spread={} limit={}",
                            fmt_f(*beta),
                            fmt_f(spread),
                            fmt_f(E1B_REL)
                        ));
                    } else if required {
                        required_ok += 1;
                        oks.push(format!(
                            "beta={} W={w} spread={}",
                            fmt_f(*beta),
                            fmt_f(spread)
                        ));
                    }
                }
            }
        }
    }
    if !fails.is_empty() {
        return Verdict {
            name: "E1b",
            status: Status::Fail,
            detail: fails.join(" | "),
        };
    }
    if required_ok != required_n || !blocks.is_empty() {
        return Verdict {
            name: "E1b",
            status: Status::Unresolved,
            detail: if blocks.is_empty() {
                "incomplete".to_string()
            } else {
                blocks.join(" | ")
            },
        };
    }
    Verdict {
        name: "E1b",
        status: Status::Pass,
        detail: oks.join(" | "),
    }
}

fn decide_e1c(cat: &BTreeMap<Key, Run>) -> Verdict {
    // Product m*ξ on accepted gaps with W*m >= 8 must lie in [1, 2].
    // At fixed W, products must strictly decrease as β increases.
    // PASS needs every registered β in [1.2, 1.6], the full ladder, every grid
    // W accepted, a nonempty qualifying set, and at least one W where two or
    // more β qualify (so the decrease is actually tested).
    let mut betas = betas_of(cat, "o3");
    betas.retain(|b| *b >= 1.2 - BETA_TOL && *b <= 1.6 + BETA_TOL);
    for b in E1C_BETAS {
        if !betas.iter().any(|x| near_beta(*x, *b)) {
            betas.push(*b);
        }
    }
    betas.sort_by(|a, b| a.partial_cmp(b).unwrap());
    betas.dedup_by(|a, b| near_beta(*a, *b));

    let mut fails = Vec::new();
    let mut blocks = Vec::new();
    // (W, beta, product)
    let mut qual: Vec<(i64, f64, f64)> = Vec::new();
    let mut n_required_accepted = 0;
    let required_slots = E1C_BETAS.len() * E1_W.len();
    let mut required_with_qual = 0;

    for beta in &betas {
        let in_data = betas_of(cat, "o3").iter().any(|b| near_beta(*b, *beta));
        let required = E1C_BETAS.iter().any(|b| near_beta(*b, *beta));
        if !in_data {
            blocks.push(format!("beta={} absent", fmt_f(*beta)));
            continue;
        }
        let ladder_ok = ladder_present(cat, "o3", *beta, O3_LADDER);
        let Some(xi) = xi_3loop(*beta) else {
            blocks.push(format!("beta={} xi_undefined", fmt_f(*beta)));
            continue;
        };
        let pair = o3_pair(cat, *beta);
        let mut this_qual = false;
        for &w in E1_W {
            let Some(k) = k_for_w(w) else { continue };
            match pair {
                None => blocks.push(format!("beta={} W={w} no_convergence_pair", fmt_f(*beta))),
                Some((top, prev)) => match accepted_gap(top, prev, k) {
                    None => blocks.push(format!("beta={} W={w} not_accepted", fmt_f(*beta))),
                    Some(g) => {
                        if required && ladder_ok {
                            n_required_accepted += 1;
                        } else if required && !ladder_ok {
                            blocks.push(format!("beta={} W={w} ladder_incomplete", fmt_f(*beta)));
                        }
                        if w as f64 * g.m >= 8.0 {
                            let prod = g.m * xi;
                            this_qual = true;
                            if !(prod >= 1.0 && prod <= 2.0) {
                                fails.push(format!(
                                    "beta={} W={w} m={} xi={} product={}",
                                    fmt_f(*beta),
                                    fmt_f(g.m),
                                    fmt_f(xi),
                                    fmt_f(prod)
                                ));
                            } else {
                                qual.push((w, *beta, prod));
                            }
                        }
                    }
                },
            }
        }
        if required && this_qual {
            required_with_qual += 1;
        }
        if required && in_data && !this_qual && blocks.iter().all(|b| !b.contains(&format!("beta={}", fmt_f(*beta))))
        {
            // All present and accepted, but the W*m >= 8 regime was not reached.
            blocks.push(format!("beta={} no_W_with_Wm_ge_8", fmt_f(*beta)));
        }
    }

    // Decrease at fixed W. Only pairs that both qualified and were inside [1, 2]
    // are in `qual`. A product outside the interval already FAILed.
    let mut ws: Vec<i64> = qual.iter().map(|q| q.0).collect();
    ws.sort();
    ws.dedup();
    let mut decrease_tested = false;
    for w in ws {
        let mut rows: Vec<(f64, f64)> = qual
            .iter()
            .filter(|q| q.0 == w)
            .map(|q| (q.1, q.2))
            .collect();
        rows.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
        if rows.len() >= 2 {
            decrease_tested = true;
        }
        for pair in rows.windows(2) {
            if !(pair[1].1 < pair[0].1) {
                fails.push(format!(
                    "W={w} not_decreasing beta1={} p1={} beta2={} p2={}",
                    fmt_f(pair[0].0),
                    fmt_f(pair[0].1),
                    fmt_f(pair[1].0),
                    fmt_f(pair[1].1)
                ));
            }
        }
    }

    if !fails.is_empty() {
        return Verdict {
            name: "E1c",
            status: Status::Fail,
            detail: fails.join(" | "),
        };
    }
    if n_required_accepted != required_slots
        || required_with_qual != E1C_BETAS.len()
        || !blocks.is_empty()
        || qual.is_empty()
        || !decrease_tested
    {
        let mut parts = blocks;
        parts.push(format!(
            "qualifying_points={} decrease_tested={} required_accepted={n_required_accepted}/{required_slots} required_with_qual={required_with_qual}/{}",
            qual.len(),
            decrease_tested,
            E1C_BETAS.len()
        ));
        return Verdict {
            name: "E1c",
            status: Status::Unresolved,
            detail: parts.join(" | "),
        };
    }
    let desc = qual
        .iter()
        .map(|q| format!("W={} beta={} product={}", q.0, fmt_f(q.1), fmt_f(q.2)))
        .collect::<Vec<_>>()
        .join(" | ");
    Verdict {
        name: "E1c",
        status: Status::Pass,
        detail: desc,
    }
}

fn decide_e1d(cat: &BTreeMap<Key, Run>) -> Verdict {
    // At each β >= 1.4, accepted m(W) must strictly decrease in W along the
    // accepted points with W >= the smallest W that has W*m > 1.
    // A decisive increase FAILs even if the grid is incomplete.
    // PASS needs every registered β >= 1.4, full ladder, all four grid W
    // accepted, and a strictly decreasing tail of at least two points.
    let mut betas = betas_of(cat, "o3");
    betas.retain(|b| *b >= 1.4 - BETA_TOL);
    for b in E1D_BETAS {
        if !betas.iter().any(|x| near_beta(*x, *b)) {
            betas.push(*b);
        }
    }
    betas.sort_by(|a, b| a.partial_cmp(b).unwrap());
    betas.dedup_by(|a, b| near_beta(*a, *b));

    let mut fails = Vec::new();
    let mut blocks = Vec::new();
    let mut oks = Vec::new();
    let mut n_pass_betas = 0;
    let mut n_required = 0;

    for beta in &betas {
        let required = E1D_BETAS.iter().any(|b| near_beta(*b, *beta));
        if required {
            n_required += 1;
        }
        let in_data = betas_of(cat, "o3").iter().any(|b| near_beta(*b, *beta));
        if !in_data {
            blocks.push(format!("beta={} absent", fmt_f(*beta)));
            continue;
        }
        let ladder_ok = ladder_present(cat, "o3", *beta, O3_LADDER);
        let Some((top, prev)) = o3_pair(cat, *beta) else {
            blocks.push(format!("beta={} no_convergence_pair", fmt_f(*beta)));
            continue;
        };
        let mut pts: Vec<(i64, f64)> = Vec::new();
        let mut grid_accepted = 0;
        for (k, _) in &top.levels {
            let Some(w) = block_p(*k) else { continue };
            if let Some(g) = accepted_gap(top, prev, *k) {
                pts.push((w, g.m));
                if E1_W.contains(&w) {
                    grid_accepted += 1;
                }
            }
        }
        pts.sort_by_key(|p| p.0);
        if pts.is_empty() {
            blocks.push(format!("beta={} no_accepted_gap", fmt_f(*beta)));
            continue;
        }
        let start = pts.iter().position(|p| (p.0 as f64) * p.1 > 1.0);
        let Some(start) = start else {
            blocks.push(format!(
                "beta={} no_W_past_1/m {}",
                fmt_f(*beta),
                pts.iter()
                    .map(|p| format!("W={} m={}", p.0, fmt_f(p.1)))
                    .collect::<Vec<_>>()
                    .join(",")
            ));
            continue;
        };
        let tail = &pts[start..];
        let mut decreased = true;
        for w in tail.windows(2) {
            if !(w[1].1 < w[0].1) {
                decreased = false;
                fails.push(format!(
                    "beta={} W1={} m1={} W2={} m2={}",
                    fmt_f(*beta),
                    w[0].0,
                    fmt_f(w[0].1),
                    w[1].0,
                    fmt_f(w[1].1)
                ));
            }
        }
        if tail.len() < 2 {
            blocks.push(format!(
                "beta={} fewer_than_two_W_past_1/m tail={}",
                fmt_f(*beta),
                tail.iter()
                    .map(|p| format!("W={} m={}", p.0, fmt_f(p.1)))
                    .collect::<Vec<_>>()
                    .join(",")
            ));
            continue;
        }
        if !decreased {
            continue;
        }
        if required && (!ladder_ok || grid_accepted < E1_W.len()) {
            blocks.push(format!(
                "beta={} decreasing_but_incomplete ladder_ok={ladder_ok} grid_accepted={grid_accepted}/{}",
                fmt_f(*beta),
                E1_W.len()
            ));
            continue;
        }
        if !required && !ladder_ok {
            blocks.push(format!(
                "beta={} extra_decreasing_but_ladder_incomplete",
                fmt_f(*beta)
            ));
            continue;
        }
        if required {
            n_pass_betas += 1;
        }
        oks.push(format!(
            "beta={} {}",
            fmt_f(*beta),
            tail.iter()
                .map(|p| format!("W={} m={}", p.0, fmt_f(p.1)))
                .collect::<Vec<_>>()
                .join(",")
        ));
    }

    if !fails.is_empty() {
        return Verdict {
            name: "E1d",
            status: Status::Fail,
            detail: fails.join(" | "),
        };
    }
    if n_pass_betas != n_required || !blocks.is_empty() {
        return Verdict {
            name: "E1d",
            status: Status::Unresolved,
            detail: if blocks.is_empty() {
                "incomplete".to_string()
            } else {
                blocks.join(" | ")
            },
        };
    }
    Verdict {
        name: "E1d",
        status: Status::Pass,
        detail: oks.join(" | "),
    }
}

fn group_curves(points: &[KappaPoint]) -> BTreeMap<i64, Vec<CurvePoint>> {
    let mut raw: BTreeMap<i64, Vec<KappaPoint>> = BTreeMap::new();
    for p in points {
        if p.p >= 32 {
            raw.entry(p.p).or_default().push(p.clone());
        }
    }
    let mut curves: BTreeMap<i64, Vec<CurvePoint>> = BTreeMap::new();
    for (p, pts) in raw {
        let mut pts = pts;
        pts.sort_by(|a, b| a.zeta.partial_cmp(&b.zeta).unwrap());
        let mut merged: Vec<CurvePoint> = Vec::new();
        for pt in pts {
            if let Some(last) = merged.last_mut() {
                if (last.zeta - pt.zeta).abs() <= ZETA_SNAP {
                    // Duplicate ζ at the same P: geometric mean if both positive,
                    // otherwise keep a nonpositive value so the comparison fails.
                    if last.kappa > 0.0 && pt.kappa > 0.0 {
                        last.kappa = ((last.kappa.ln() + pt.kappa.ln()) / 2.0).exp();
                        last.zeta = 0.5 * (last.zeta + pt.zeta);
                    } else {
                        last.kappa = last.kappa.min(pt.kappa);
                    }
                    continue;
                }
            }
            merged.push(CurvePoint {
                zeta: pt.zeta,
                kappa: pt.kappa,
            });
        }
        curves.insert(p, merged);
    }
    curves
}

fn decide_e2a(cat: &BTreeMap<Key, Run>, points: &[KappaPoint]) -> Verdict {
    // Window [3, 8] from the registration. Compare P >= 32.
    // PASS only if at least two such P cover the whole window with positive κ
    // and every matched sample in the window agrees within 10%
    // ((max-min)/max <= 0.10). A disagreement FAILs even without full coverage.
    // Betas with no m_inf contribute no points; they are listed and do not by
    // themselves veto a PASS (E2a–c are unresolved *for that beta*).
    let no_minf: Vec<f64> = betas_of(cat, "o3")
        .into_iter()
        .filter(|b| m_inf(cat, *b).is_none())
        .collect();
    let curves = group_curves(points);
    if curves.is_empty() {
        return Verdict {
            name: "E2a",
            status: Status::Unresolved,
            detail: format!(
                "no_converged_kappa_Pge32 no_minf=[{}]",
                join_f(&no_minf)
            ),
        };
    }

    let mut test_z = vec![E2A_ZLO, E2A_ZHI];
    for c in curves.values() {
        for p in c {
            if p.zeta >= E2A_ZLO - ZETA_SNAP && p.zeta <= E2A_ZHI + ZETA_SNAP {
                test_z.push(p.zeta.clamp(E2A_ZLO, E2A_ZHI));
            }
        }
    }
    test_z.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let mut uniq = Vec::new();
    for z in test_z {
        if uniq
            .last()
            .map(|u: &f64| (z - *u).abs() > ZETA_SNAP)
            .unwrap_or(true)
        {
            uniq.push(z);
        }
    }

    let mut fails = Vec::new();
    let mut n_compared = 0;
    for z in &uniq {
        let mut vals: Vec<(i64, f64)> = Vec::new();
        for (p, curve) in &curves {
            if let Some(k) = interp_log(curve, *z) {
                vals.push((*p, k));
            }
        }
        if vals.len() < 2 {
            continue;
        }
        n_compared += 1;
        let ks: Vec<f64> = vals.iter().map(|v| v.1).collect();
        let positive = ks.iter().all(|k| *k > 0.0);
        let spr = spread_over_max(&ks);
        let ok = positive && spr.map(|s| s <= E2A_REL).unwrap_or(false);
        if !ok {
            fails.push(format!(
                "zeta={} spread={} {}",
                fmt_f(*z),
                fmt_opt(spr),
                vals.iter()
                    .map(|v| format!("P={} kappa={}", v.0, fmt_f(v.1)))
                    .collect::<Vec<_>>()
                    .join(",")
            ));
        }
    }

    // Duplicate-ζ disagreement inside one P: if two source points snapped and
    // their pre-merge spread exceeded 10%, group_curves already averaged them.
    // Detect that on the raw points.
    let mut by_p: BTreeMap<i64, Vec<&KappaPoint>> = BTreeMap::new();
    for p in points.iter().filter(|p| p.p >= 32) {
        by_p.entry(p.p).or_default().push(p);
    }
    for (p, pts) in &by_p {
        for i in 0..pts.len() {
            for j in (i + 1)..pts.len() {
                if (pts[i].zeta - pts[j].zeta).abs() <= ZETA_SNAP
                    && pts[i].zeta >= E2A_ZLO - ZETA_SNAP
                    && pts[i].zeta <= E2A_ZHI + ZETA_SNAP
                {
                    let spr = spread_over_max(&[pts[i].kappa, pts[j].kappa]);
                    if pts[i].kappa <= 0.0
                        || pts[j].kappa <= 0.0
                        || spr.map(|s| s > E2A_REL).unwrap_or(true)
                    {
                        fails.push(format!(
                            "P={p} duplicate_zeta={} kappa={} kappa={}",
                            fmt_f(pts[i].zeta),
                            fmt_f(pts[i].kappa),
                            fmt_f(pts[j].kappa)
                        ));
                    }
                }
            }
        }
    }

    if !fails.is_empty() {
        return Verdict {
            name: "E2a",
            status: Status::Fail,
            detail: fails.join(" | "),
        };
    }

    let covering: Vec<i64> = curves
        .iter()
        .filter(|(_, c)| curve_covers(c, E2A_ZLO, E2A_ZHI))
        .map(|(p, _)| *p)
        .collect();
    // Every beta that supplies a P>=32 point inside the window must have the
    // full ladder, or a numeric agreement is not enough to PASS.
    let mut ladder_block = Vec::new();
    for p in points {
        if p.p >= 32
            && p.zeta >= E2A_ZLO - ZETA_SNAP
            && p.zeta <= E2A_ZHI + ZETA_SNAP
            && !p.ladder_ok
        {
            ladder_block.push(format!("beta={} P={} ladder_incomplete", fmt_f(p.beta), p.p));
        }
    }
    if covering.len() >= 2 && n_compared > 0 && ladder_block.is_empty() {
        return Verdict {
            name: "E2a",
            status: Status::Pass,
            detail: format!(
                "covering_P={} n_matched_zeta={n_compared} no_minf=[{}]",
                join_i(&covering),
                join_f(&no_minf)
            ),
        };
    }
    Verdict {
        name: "E2a",
        status: Status::Unresolved,
        detail: format!(
            "covering_P={} n_matched_zeta={n_compared} ladder_blocks={} no_minf=[{}]",
            join_i(&covering),
            ladder_block.len(),
            join_f(&no_minf)
        ),
    }
}

fn decide_e2b(points: &[KappaPoint]) -> Verdict {
    // ζ*_d from each P >= 32 that has a downward bracket (or an exact hit).
    // PASS iff both d=45 and d=80 have at least one ζ* and every computed ζ*
    // lies in the registered interval, and every beta used has the full ladder.
    let curves = group_curves(points);
    let targets = [(45_i64, 5.0, 8.0), (80, 5.5, 9.0)];
    let mut fails = Vec::new();
    let mut blocks = Vec::new();
    let mut parts = Vec::new();
    let mut all_ok = true;
    for (d, lo, hi) in targets {
        let thr = 1.0 / d as f64;
        let mut found = Vec::new();
        for (p, curve) in &curves {
            match zeta_star(curve, thr) {
                Some(z) => {
                    let inside = z >= lo && z <= hi;
                    found.push((*p, z, inside));
                    if !inside {
                        fails.push(format!(
                            "d={d} P={p} zeta_star={} interval=[{},{}]",
                            fmt_f(z),
                            fmt_f(lo),
                            fmt_f(hi)
                        ));
                    }
                }
                None => {
                    blocks.push(format!("d={d} P={p} no_downward_bracket"));
                }
            }
        }
        if found.is_empty() {
            all_ok = false;
            parts.push(format!("d={d} no_zeta_star thr={}", fmt_f(thr)));
        } else {
            parts.push(format!(
                "d={d} thr={} {}",
                fmt_f(thr),
                found
                    .iter()
                    .map(|(p, z, _)| format!("P={p} zeta_star={}", fmt_f(*z)))
                    .collect::<Vec<_>>()
                    .join(",")
            ));
            if found.iter().any(|f| !f.2) {
                all_ok = false;
            }
        }
    }
    let ladder_bad = points.iter().any(|p| p.p >= 32 && !p.ladder_ok);
    if !fails.is_empty() {
        return Verdict {
            name: "E2b",
            status: Status::Fail,
            detail: fails.join(" | "),
        };
    }
    if !all_ok || curves.is_empty() || ladder_bad {
        let mut detail = parts;
        if ladder_bad {
            detail.push("ladder_incomplete".to_string());
        }
        if !blocks.is_empty() && detail.len() < 8 {
            detail.extend(blocks.into_iter().take(6));
        }
        return Verdict {
            name: "E2b",
            status: Status::Unresolved,
            detail: if detail.is_empty() {
                "no_curve".to_string()
            } else {
                detail.join(" | ")
            },
        };
    }
    Verdict {
        name: "E2b",
        status: Status::Pass,
        detail: parts.join(" | "),
    }
}

fn decide_e2c(points: &[KappaPoint]) -> Verdict {
    // Discrete converged samples with ζ >= 5. All P, not only P >= 32.
    let mut rows: Vec<&KappaPoint> = points.iter().filter(|p| p.zeta >= E2C_ZMIN).collect();
    rows.sort_by(|a, b| {
        a.zeta
            .partial_cmp(&b.zeta)
            .unwrap()
            .then(a.p.cmp(&b.p))
            .then(a.beta.partial_cmp(&b.beta).unwrap())
    });
    if rows.is_empty() {
        return Verdict {
            name: "E2c",
            status: Status::Unresolved,
            detail: "no_converged_point_with_zeta_ge_5".to_string(),
        };
    }
    let mut fails = Vec::new();
    let mut oks = Vec::new();
    let mut ladder_block = false;
    for r in &rows {
        let lhs = 6.0 * (-r.zeta).exp();
        let rhs = 0.5 * r.kappa;
        if !(lhs >= rhs) {
            fails.push(format!(
                "beta={} P={} zeta={} kappa={} six_exp={} half_kappa={}",
                fmt_f(r.beta),
                r.p,
                fmt_f(r.zeta),
                fmt_f(r.kappa),
                fmt_f(lhs),
                fmt_f(rhs)
            ));
        } else if !r.ladder_ok {
            ladder_block = true;
        } else {
            oks.push(format!(
                "beta={} P={} zeta={} kappa={} six_exp={} half_kappa={}",
                fmt_f(r.beta),
                r.p,
                fmt_f(r.zeta),
                fmt_f(r.kappa),
                fmt_f(lhs),
                fmt_f(rhs)
            ));
        }
    }
    if !fails.is_empty() {
        return Verdict {
            name: "E2c",
            status: Status::Fail,
            detail: fails.join(" | "),
        };
    }
    if ladder_block || oks.len() != rows.len() {
        return Verdict {
            name: "E2c",
            status: Status::Unresolved,
            detail: "holds_where_converged_but_ladder_incomplete".to_string(),
        };
    }
    Verdict {
        name: "E2c",
        status: Status::Pass,
        detail: oks.join(" | "),
    }
}

fn decide_e2d(cat: &BTreeMap<Key, Run>) -> Verdict {
    let beta = 1.5;
    let in_data = betas_of(cat, "o2").iter().any(|b| near_beta(*b, beta));
    if !in_data {
        return Verdict {
            name: "E2d",
            status: Status::Unresolved,
            detail: "o2 beta=1.5 absent".to_string(),
        };
    }
    let ladder_ok = ladder_present(cat, "o2", beta, O2_LADDER);
    let Some(top) = find_run(cat, "o2", beta, O2_TOP.0, O2_TOP.1) else {
        return Verdict {
            name: "E2d",
            status: Status::Unresolved,
            detail: "top rung (n_max=8, chi=64) absent".to_string(),
        };
    };
    let Some(prev) = find_run(cat, "o2", beta, O2_PREV.0, O2_PREV.1) else {
        return Verdict {
            name: "E2d",
            status: Status::Unresolved,
            detail: "previous rung (n_max=6, chi=64) absent".to_string(),
        };
    };
    let mut ks: Vec<i64> = top.levels.keys().copied().collect();
    ks.sort();
    let mut fails = Vec::new();
    let mut blocks = Vec::new();
    let mut converged: Vec<(i64, f64)> = Vec::new();
    let mut n_in_range = 0;
    for k in ks {
        let Some(p) = block_p(k) else { continue };
        if !(p >= 8 && p <= 256) {
            continue;
        }
        // Available if the top rung can form kappa.
        if kappa_at(top, k).is_none() {
            continue;
        }
        n_in_range += 1;
        match kappa_converged(top, prev, k) {
            None => {
                let kt = kappa_at(top, k);
                let kp = kappa_at(prev, k);
                blocks.push(format!(
                    "P={p} not_converged kappa_top={} kappa_prev={}",
                    fmt_opt(kt),
                    fmt_opt(kp)
                ));
            }
            Some(kappa) => {
                let thr45 = 1.0 / 45.0;
                if kappa < E2D_FLOOR {
                    fails.push(format!(
                        "P={p} kappa={} below_0.1",
                        fmt_f(kappa)
                    ));
                }
                if kappa < thr45 {
                    fails.push(format!(
                        "P={p} kappa={} below_1/45={}",
                        fmt_f(kappa),
                        fmt_f(thr45)
                    ));
                }
                converged.push((p, kappa));
            }
        }
    }
    let ge32: Vec<f64> = converged
        .iter()
        .filter(|c| c.0 >= 32)
        .map(|c| c.1)
        .collect();
    if ge32.len() >= 2 {
        if let Some(spr) = spread_over_max(&ge32) {
            if spr > E2D_VAR {
                fails.push(format!(
                    "variation={} limit={} kappas={}",
                    fmt_f(spr),
                    fmt_f(E2D_VAR),
                    ge32.iter().map(|k| fmt_f(*k)).collect::<Vec<_>>().join(",")
                ));
            }
        }
    }
    if !fails.is_empty() {
        return Verdict {
            name: "E2d",
            status: Status::Fail,
            detail: fails.join(" | "),
        };
    }
    if n_in_range == 0 || ge32.is_empty() || !blocks.is_empty() || !ladder_ok {
        let mut parts = blocks;
        if !ladder_ok {
            let missing: Vec<String> = O2_LADDER
                .iter()
                .filter(|&&(c, chi)| find_run(cat, "o2", beta, c, chi).is_none())
                .map(|(c, chi)| format!("({c},{chi})"))
                .collect();
            parts.push(format!("ladder_missing={}", missing.join(",")));
        }
        if ge32.is_empty() {
            parts.push("no_converged_P_ge_32".to_string());
        }
        if n_in_range == 0 {
            parts.push("no_available_P_in_[8,256]".to_string());
        }
        return Verdict {
            name: "E2d",
            status: Status::Unresolved,
            detail: parts.join(" | "),
        };
    }
    let desc = converged
        .iter()
        .map(|(p, k)| format!("P={p} kappa={}", fmt_f(*k)))
        .collect::<Vec<_>>()
        .join(" | ");
    let spr = if ge32.len() == 1 {
        0.0
    } else {
        spread_over_max(&ge32).unwrap_or(f64::NAN)
    };
    Verdict {
        name: "E2d",
        status: Status::Pass,
        detail: format!("variation={} {desc}", fmt_f(spr)),
    }
}

fn print_file(f: &FileData) {
    let mut out = io::stdout().lock();
    let _ = writeln!(out, "FILE {}", f.name);
    if let Some(err) = &f.error {
        let _ = writeln!(out, "ERROR {err}");
        return;
    }
    match (f.max_discarded, f.max_discarded_step) {
        (Some(d), Some(s)) => {
            let _ = writeln!(
                out,
                "max_discarded {} at_step {s} n_steps {}",
                fmt_f(d),
                f.n_steps
            );
        }
        (Some(d), None) => {
            let _ = writeln!(
                out,
                "max_discarded {} n_steps {}",
                fmt_f(d),
                f.n_steps
            );
        }
        _ => {
            let _ = writeln!(out, "max_discarded NA n_steps {}", f.n_steps);
        }
    }
    for note in &f.notes {
        let _ = writeln!(out, "note {note}");
    }
    if f.runs.is_empty() {
        let _ = writeln!(out, "RUN none");
        return;
    }
    for run in f.runs.values() {
        let _ = writeln!(
            out,
            "RUN model={} beta={} cutoff={} chi={}",
            run.model,
            fmt_f(run.beta),
            run.cutoff,
            run.chi
        );
        let _ = writeln!(out, "k p_k W kappa m_M m_C");
        for (k, level) in &run.levels {
            let expect = pow2(*k);
            let p_use = level_divisor(level, *k).or(level.p).or(expect);
            let (kappa, mm, mc, flag) = if level.p_mismatch || level_divisor(level, *k).is_none() {
                (
                    None,
                    None,
                    None,
                    format!(
                        " p_mismatch file_p={} expected_p={}",
                        level.p.map(|p| p.to_string()).unwrap_or_else(|| "NA".into()),
                        expect.map(|p| p.to_string()).unwrap_or_else(|| "NA".into())
                    ),
                )
            } else {
                let mm = p_use.and_then(|p| gap_of(&level.eig_m, p));
                let mc = p_use.and_then(|p| gap_of(&level.eig_c, p));
                (kappa_at(run, *k), mm, mc, String::new())
            };
            let p_print = p_use.map(|p| p.to_string()).unwrap_or_else(|| "NA".into());
            let w_print = p_use
                .map(|p| (2 * p).to_string())
                .unwrap_or_else(|| "NA".into());
            // W = 2 p_k, which is block_p(k) when p_k = 2^k. If we used the
            // divisor, p_use is p_k and W = 2 p_use. kappa's P equals that W.
            let _ = writeln!(
                out,
                "{k} {p_print} {w_print} {} {} {}{flag}",
                fmt_opt(kappa),
                fmt_opt(mm),
                fmt_opt(mc)
            );
        }
    }
}

fn main() -> ExitCode {
    let args: Vec<String> = env::args().skip(1).collect();
    let mut files = Vec::new();
    let mut any_missing = false;
    if args.is_empty() {
        any_missing = true;
        files.push(FileData {
            name: "(none)".to_string(),
            error: Some("no input files".to_string()),
            max_discarded: None,
            max_discarded_step: None,
            n_steps: 0,
            runs: BTreeMap::new(),
            notes: Vec::new(),
        });
    }
    for a in &args {
        let f = load_file(a);
        if f.error.is_some() {
            any_missing = true;
        }
        files.push(f);
    }
    for f in &files {
        print_file(f);
    }
    let cat = merge_runs(&files);
    let verdicts = decide(&cat, any_missing);
    let mut out = io::stdout().lock();
    for v in verdicts {
        let _ = writeln!(out, "VERDICT {} {} {}", v.name, v.status.as_str(), v.detail);
    }
    ExitCode::SUCCESS
}
