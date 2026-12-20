//! YM-N28r: independent (Claude family) reader and reducer for the conditional vacuum-weight tests N28, N28b, N28c.
//! Standard library only. Commands:
//!   n28r controls                       run the registered exact synthetic controls and parser gates
//!   n28r reduce <manifest.json> <out>   reduce one sealed point (all four multipliers, both seed hypotheses)
//! Written from the papers and registrations and from the source of dispersion_scan at 57903b51 only.
mod controls;
mod data;
mod n28;
mod num;

use data::*;
use n28::*;
use num::*;
use std::fs;

macro_rules! wl {
    ($o:expr, $($a:tt)*) => {{
        $o.push_str(&format!($($a)*));
        $o.push('\n');
    }};
}

struct Desc {
    name: String,
    grp: char,
    kind: Kind,
    mult: u64,
    f: usize,
    chan: usize,
    key: Vec<usize>,
}

fn base(p: &str) -> String {
    p.rsplit('/').next().unwrap_or(p).to_string()
}

fn status_n28(r: &N28Res, k: usize) -> String {
    let ex = if r.cmp.s_gt && r.cmp.pur_gt {
        "EXCLUDE(sum and purity)"
    } else if r.cmp.s_gt {
        "EXCLUDE(sum)"
    } else if r.cmp.pur_gt {
        "EXCLUDE(purity)"
    } else {
        "NO_EXCLUSION"
    };
    if k == 6 && r.incompat_total > 0 {
        format!("UNRESOLVED(incompatibility at k=6; ungated comparison {ex})")
    } else {
        ex.to_string()
    }
}

fn status_n28b(r: &N28bRes, k: usize) -> String {
    let ex = if r.excluded { "EXCLUDE" } else { "NO_EXCLUSION" };
    if k == 6 && r.any_incompat {
        format!("UNRESOLVED(incompatibility at k=6; ungated {ex}; stop: {})", r.reason)
    } else {
        format!("{ex} (stop: {})", r.reason)
    }
}

fn status_n28c(r: &N28cRes, k: usize) -> String {
    let ex = if r.cmp.s_gt && r.cmp.pur_gt {
        "EXCLUDE(sum and purity)"
    } else if r.cmp.s_gt {
        "EXCLUDE(sum)"
    } else if r.cmp.pur_gt {
        "EXCLUDE(purity)"
    } else {
        "NO_EXCLUSION"
    };
    if k == 6 && r.incompat_any {
        format!("UNRESOLVED(incompatibility at k=6; ungated {ex})")
    } else {
        ex.to_string()
    }
}

fn qs(q: &Q) -> String {
    format!("{:.9e}", q.to_f64())
}

fn reduce(manifest: &str, out_path: &str) -> Result<(), String> {
    let txt = fs::read_to_string(manifest).map_err(|e| format!("manifest: {e}"))?;
    let j = parse_json(&txt)?;
    let point = j.get("point").and_then(|x| x.str()).ok_or("no point")?.to_string();
    let l = j.get("L").and_then(|x| x.num()).ok_or("no L")? as usize;
    let tt = j.get("T").and_then(|x| x.num()).ok_or("no T")? as usize;
    let beta_s = j.get("beta").and_then(|x| x.str()).ok_or("no beta")?.to_string();
    let beta: f64 = beta_s.parse().map_err(|_| "bad beta")?;
    let arr = match j.get("streams") {
        Some(J::Arr(a)) => a.clone(),
        _ => return Err("no streams".into()),
    };
    let n = (tt / 4) as u32;
    let mut out = String::new();
    wl!(out, "# YM-N28r reduction, point {point}: L={l} T={tt} beta={beta_s} n=T/4={n}");
    // 1. streams
    let mut streams: Vec<Stream> = Vec::new();
    let mut failed = false;
    for sj in arr.iter() {
        let path = sj.get("path").and_then(|x| x.str()).ok_or("no path")?.to_string();
        let seed = sj.get("seed").and_then(|x| x.num()).ok_or("no seed")? as u64;
        let sha = sj.get("sha256").and_then(|x| x.str()).ok_or("no sha")?.to_string();
        let ex = Expect { l, t: tt, beta, seed, sha: Some(sha) };
        match load_stream(&path, &ex) {
            Ok(s) => {
                wl!(out, "stream {} seed {}: INTEGRITY OK (SHA-256 verified, header and classes verified, {} complete bins of {} measurements, requested measurements {})", base(&path), seed, s.nb, s.bin, s.meas_requested);
                streams.push(s);
            }
            Err(e) => {
                wl!(out, "stream {} seed {}: INTEGRITY FAIL: {e}", base(&path), seed);
                failed = true;
            }
        }
    }
    if failed {
        wl!(out, "POINT {point}: UNRESOLVED (integrity gate failed for at least one stream; no inference attempted)");
        fs::write(out_path, &out).map_err(|e| e.to_string())?;
        return Ok(());
    }
    // consistency across streams
    for s in streams.iter().skip(1) {
        if s.g_keys != streams[0].g_keys || s.g_mult != streams[0].g_mult || s.p_keys != streams[0].p_keys || s.p_mult != streams[0].p_mult || s.has_e != streams[0].has_e {
            wl!(out, "POINT {point}: UNRESOLVED (channel schema differs between streams)");
            fs::write(out_path, &out).map_err(|e| e.to_string())?;
            return Ok(());
        }
    }
    if streams.len() < 2 {
        wl!(out, "POINT {point}: UNRESOLVED (fewer than two streams)");
        fs::write(out_path, &out).map_err(|e| e.to_string())?;
        return Ok(());
    }
    // 2. statistics
    let mut ss: Vec<StreamStat> = Vec::new();
    for s in streams.iter() {
        match stream_stat(s) {
            Ok(x) => ss.push(x),
            Err(e) => {
                wl!(out, "seed {}: {e}", s.seed);
                wl!(out, "POINT {point}: UNRESOLVED (a stream has fewer than eight complete bins)");
                fs::write(out_path, &out).map_err(|e| e.to_string())?;
                return Ok(());
            }
        }
    }
    let tot: f64 = ss.iter().map(|s| (s.nr * s.count) as f64).sum();
    for s in ss.iter() {
        let mut sizes = Vec::new();
        let mut b = 1;
        while b <= s.bj {
            sizes.push(b);
            b *= 2;
        }
        let mut hist = vec![0usize; sizes.len()];
        for c in 0..s.argb.len() {
            for &a in s.argb[c].iter() {
                let idx = sizes.iter().position(|&x| x == a).unwrap_or(0);
                hist[idx] += 1;
            }
        }
        wl!(out, "seed {}: complete bins {}, group size B_j={}, retained bins {} (trimmed {}), measurements per bin {}, weight {:.6}, group sizes {:?}, count of statistics whose maximum variance is at each size {:?}", s.seed, s.nb, s.bj, s.nr, s.nb - s.nr, s.count, (s.nr * s.count) as f64 / tot, sizes, hist);
    }
    let (pm, se) = pool(&ss);
    let s0 = &streams[0];
    let ng = s0.g_keys.len();
    let np = s0.p_keys.len();
    let gbchan = s0.nchan() - 1;
    // 3. class descriptors
    let mut descs: Vec<Desc> = Vec::new();
    let mut mult_ok = true;
    let mut factors = String::new();
    for c in 0..ng {
        let key = s0.g_keys[c].clone();
        let (osz, nrep, a, f) = g_factor(l, &key);
        if osz as u64 != s0.g_mult[c] {
            mult_ok = false;
        }
        factors.push_str(&format!("G({},{},{}):orbit {} reps {} a {} f {}; ", key[0], key[1], key[2], osz, nrep, a, if key == vec![0, 0, 0] { 1 } else { f }));
        let rest = key == vec![0, 0, 0];
        descs.push(Desc { name: format!("G({},{},{})", key[0], key[1], key[2]), grp: 'G', kind: if rest { Kind::Rest } else { Kind::Plain }, mult: s0.g_mult[c], f: if rest { 1 } else { f }, chan: c, key: key.clone() });
        let _ = (nrep, a);
    }
    for c in 0..np {
        let key = s0.p_keys[c].clone();
        descs.push(Desc { name: format!("P({},{})", key[0], key[1]), grp: 'P', kind: Kind::Plain, mult: 3 * s0.p_mult[c], f: p_factor(l, &key), chan: ng + c, key });
    }
    if s0.has_e {
        descs.push(Desc { name: "E0".to_string(), grp: 'E', kind: Kind::E, mult: 2, f: 1, chan: ng + np, key: vec![0] });
    }
    wl!(out, "orbit rank factors (N28c): {}", factors);
    wl!(out, "P rank factors: {}", descs.iter().filter(|d| d.grp == 'P').map(|d| format!("{}:mult {} f {}", d.name, d.mult, d.f)).collect::<Vec<_>>().join("; "));
    wl!(out, "classes: G {} P {} E {}; G orbit enumeration agrees with stored multiplicities: {}; G multiplicities sum {} (L^3 = {}); P stored sum {} (L^2 = {})", ng, np, if s0.has_e { 1 } else { 0 }, mult_ok, s0.g_mult.iter().sum::<u64>(), l * l * l, s0.p_mult.iter().sum::<u64>(), l * l);
    // 4. GEVP candidates (pooled means; independent of k)
    let mut cand_sets: Vec<Vec<Cand>> = Vec::new();
    let mut gevp_missing = 0;
    for d in descs.iter() {
        let mut cs: Vec<Cand> = Vec::new();
        for i in 0..4 {
            let mut v = [0i64; 4];
            v[i] = 1;
            cs.push(Cand { v, d: 1, label: format!("e{i}") });
        }
        let mut cm: Vec<M4> = Vec::new();
        for t in 0..2 {
            let mut m = [[0.0f64; 4]; 4];
            for i in 0..4 {
                for jx in 0..4 {
                    let mut x = pm[d.chan][pair_index(i, jx) * NT + t];
                    if d.kind == Kind::Rest {
                        x -= pm[gbchan][i] * pm[gbchan][jx];
                    }
                    m[i][jx] = x;
                }
            }
            cm.push(m);
        }
        match gevp_direction(&cm[0], &cm[1]).and_then(|v| round_direction(&v)) {
            Some((r, dd)) => cs.push(Cand { v: r, d: dd, label: format!("gevp[{},{},{},{}]/{}", r[0], r[1], r[2], r[3], dd) }),
            None => gevp_missing += 1,
        }
        cand_sets.push(cs);
    }
    wl!(out, "GEVP direction omitted (C(0) not positive definite or solve failure) for {} of {} classes", gevp_missing, descs.len());
    // 5. inference
    let seeds = seed_hyps();
    for &k in [0usize, 3, 6, 10].iter() {
        let kf = k as f64;
        let mut classes: Vec<ClassIn> = Vec::new();
        for (di, d) in descs.iter().enumerate() {
            let a: Vec<Vec<Iv>> = (0..NPAIR).map(|p| (0..NT).map(|t| outward(pm[d.chan][p * NT + t], se[d.chan][p * NT + t], kf)).collect()).collect();
            let gb: Vec<Iv> = (0..4).map(|i| outward(pm[gbchan][i], se[gbchan][i], kf)).collect();
            classes.push(ClassIn { name: d.name.clone(), grp: d.grp, kind: d.kind, mult: d.mult, f: d.f, a, gb, cands: cand_sets[di].clone() });
        }
        let forms: Vec<Vec<Vec<Iv>>> = classes.iter().map(|c| all_forms(c)).collect();
        for sh in seeds.iter() {
            wl!(out, "");
            wl!(out, "=== point {point} {} k={k} (g*={}/10000 exact; U_d {}) ===", sh.label, sh.gstar.n.to_dec(), qs(&sh.ud));
            let r = run_n28(&classes, &forms, sh, tt);
            wl!(out, "N28: S={} Q={} g*={}; S>g*: {}; S>=g*: {}; (1+S)^2/(1+Q)>U_d: {}; incompatible tests {}", qs(&r.s), qs(&r.q2), qs(&sh.gstar), r.cmp.s_gt, r.cmp.s_ge, r.cmp.pur_gt, r.incompat_total);
            wl!(out, "N28 exact: S = {} / {} ; Q = {} / {}", r.s.n.to_dec(), r.s.d.to_dec(), r.q2.n.to_dec(), r.q2.d.to_dec());
            wl!(out, "N28 DECISION {point} {} k={k}: {}", sh.label, status_n28(&r, k));
            let mut grp_sum = [0.0f64; 3];
            for (i, c) in classes.iter().enumerate() {
                let y = (r.per_class[i].m as f64 / GRID as f64).powi(n as i32) * c.mult as f64;
                grp_sum[match c.grp {
                    'G' => 0,
                    'P' => 1,
                    _ => 2,
                }] += y;
            }
            wl!(out, "N28 contributions: G {:.6e} P {:.6e} E {:.6e}", grp_sum[0], grp_sum[1], grp_sum[2]);
            let mut order: Vec<usize> = (0..classes.len()).filter(|&i| r.per_class[i].m > 0).collect();
            order.sort_by(|&a, &b| {
                let ya = (r.per_class[a].m as f64 / GRID as f64).powi(n as i32) * classes[a].mult as f64;
                let yb = (r.per_class[b].m as f64 / GRID as f64).powi(n as i32) * classes[b].mult as f64;
                yb.partial_cmp(&ya).unwrap()
            });
            for &i in order.iter() {
                let c = &classes[i];
                let pc = &r.per_class[i];
                let (ci, t) = pc.sel.unwrap();
                wl!(out, "  N28 class {} mult {} f {} m={} x={:.6} y={:.4e} contribution {:.4e} cand {} t {}", c.name, c.mult, c.f, pc.m, pc.m as f64 / GRID as f64, (pc.m as f64 / GRID as f64).powi(n as i32), (pc.m as f64 / GRID as f64).powi(n as i32) * c.mult as f64, c.cands[ci].label, t);
            }
            for (i, c) in classes.iter().enumerate() {
                for &(ci, t, ra) in r.per_class[i].incompat.iter() {
                    wl!(out, "  N28 INCOMPATIBLE class {} cand {} t {} ratio lower bound {:.6}", c.name, c.cands[ci].label, t, ra);
                }
            }
            // N28b
            let rb = run_n28b(&classes, &forms, sh, tt, 10);
            wl!(out, "N28b DECISION {point} {} k={k}: {} after {} stages", sh.label, status_n28b(&rb, k), rb.stages.len());
            let mut prev: Vec<u64> = vec![0; classes.len()];
            for st in rb.stages.iter() {
                let changed = st.ms.iter().zip(prev.iter()).filter(|(a, b)| a != b).count();
                let dec = st.ms.iter().zip(prev.iter()).any(|(a, b)| a < b);
                wl!(out, "  N28b stage {}: q={} H={} S={} (exact numerator {} over {}) Q={} mmax={} S>=g*: {} purity>U_d: {} classes changed {} decreased {} incompatible {} next q {}", st.stage, qs(&st.q), qs(&st.h), qs(&st.s), st.s.n.to_dec(), st.s.d.to_dec(), qs(&st.q2), qs(&st.mmax), st.cmp.s_ge, st.cmp.pur_gt, changed, dec, st.incompat.len(), match &st.q_next {
                    Some(q) => qs(q),
                    None => "-".to_string(),
                });
                for &(i, ci, t, ra) in st.incompat.iter() {
                    wl!(out, "    N28b INCOMPATIBLE class {} cand {} t {} ratio {:.6}", classes[i].name, classes[i].cands[ci].label, t, ra);
                }
                prev = st.ms.clone();
            }
            if let Some(last) = rb.stages.last() {
                let mut grp_sum = [0.0f64; 3];
                for (i, c) in classes.iter().enumerate() {
                    let y = (last.ms[i] as f64 / GRID as f64).powi(n as i32) * c.mult as f64;
                    grp_sum[match c.grp {
                        'G' => 0,
                        'P' => 1,
                        _ => 2,
                    }] += y;
                }
                wl!(out, "  N28b final contributions: G {:.6e} P {:.6e} E {:.6e}", grp_sum[0], grp_sum[1], grp_sum[2]);
                for (i, c) in classes.iter().enumerate() {
                    if last.ms[i] > 0 && last.ms[i] != r.per_class[i].m {
                        let (ci, t) = rb.final_sel[i].unwrap();
                        wl!(out, "  N28b class {} m {} (N28 {}) cand {} t {}", c.name, last.ms[i], r.per_class[i].m, c.cands[ci].label, t);
                    }
                }
            }
            // N28c
            let rc = run_n28c(&classes, &r, sh, tt);
            wl!(out, "N28c: S={} (scalar-only {}) Q={} S>g*: {}; purity>U_d: {}", qs(&rc.s), qs(&rc.s_scalar), qs(&rc.q2), rc.cmp.s_gt, rc.cmp.pur_gt);
            wl!(out, "N28c exact: S = {} / {} ; Q = {} / {}", rc.s.n.to_dec(), rc.s.d.to_dec(), rc.q2.n.to_dec(), rc.q2.d.to_dec());
            wl!(out, "N28c DECISION {point} {} k={k}: {}", sh.label, status_n28c(&rc, k));
            let mut added = 0usize;
            for (i, c) in classes.iter().enumerate() {
                let cc = &rc.classes[i];
                if cc.ranks.iter().skip(1).any(|&m| m > 0) {
                    added += 1;
                }
                if !cc.nonincreasing {
                    wl!(out, "  N28c WARNING class {} ranks not nonincreasing {:?}", c.name, cc.ranks);
                }
                for (t, why) in cc.incompat.iter() {
                    wl!(out, "  N28c INCOMPATIBLE class {} t {} ({})", c.name, t, why);
                }
            }
            wl!(out, "  N28c classes with a certified second or higher rank: {}", added);
            for (i, c) in classes.iter().enumerate() {
                let cc = &rc.classes[i];
                if cc.ranks.iter().any(|&m| m > 0) {
                    wl!(out, "  N28c class {} mult {} f {} scalar m {} ranks {:?} sources {:?}", c.name, c.mult, c.f, cc.scalar_m, cc.ranks, cc.rank_src);
                }
            }
        }
    }
    fs::write(out_path, &out).map_err(|e| e.to_string())?;
    Ok(())
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    match a.get(1).map(|s| s.as_str()) {
        Some("controls") => {
            let ok = controls::run_all();
            std::process::exit(if ok { 0 } else { 1 });
        }
        Some("selftest-reduce") if a.len() >= 5 => {
            let ok = controls::selftest_reduce(a[2].parse().unwrap(), a[3].parse().unwrap(), &a[4]);
            std::process::exit(if ok { 0 } else { 1 });
        }
        Some("reduce") if a.len() >= 4 => {
            if let Err(e) = reduce(&a[2], &a[3]) {
                eprintln!("error: {e}");
                std::process::exit(2);
            }
        }
        _ => {
            eprintln!("usage: n28r controls | n28r reduce <manifest.json> <out.txt>");
            std::process::exit(2);
        }
    }
}
