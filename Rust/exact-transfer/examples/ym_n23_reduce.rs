//! YM-N23 producer reducer for E1, E2 (O(3)) and E2d (O(2)), written from the registration before the
//! sealed production outputs were opened (Claude Opus 5.5). Usage: ym_n23_reduce <files...>
//! Estimators (amendment 2): kappa(P), P = 2 p_k, = 2 col[k].logZ_2px4p - rec[k+1].logZ_2px2p;
//! m_M(W = 2 p_k) = -ln(l1/l0)/p_k from the rec eigenvalues; m_C(W) = -ln(u1/u0)/p_k from the col eigenvalues.

use std::collections::BTreeMap;

#[derive(Default, Clone)]
struct Run { model: String, beta: f64, cutoff: u32, chi: u32, rec: BTreeMap<u64, (f64, Vec<f64>)>, col: BTreeMap<u64, (f64, Vec<f64>)>, maxdisc: f64 }

fn field(t: &[&str], key: &str) -> Option<String> { t.iter().position(|w| *w == key).and_then(|i| t.get(i + 1)).map(|s| s.to_string()) }
fn eigs(t: &[&str]) -> Vec<f64> { let i = t.iter().position(|w| *w == "eig").unwrap(); t[i + 1..].iter().map(|s| s.parse().unwrap()).collect() }

fn parse(path: &str) -> Run {
    let s = std::fs::read_to_string(path).expect("file");
    let mut r = Run::default();
    for line in s.lines() {
        let t: Vec<&str> = line.split_whitespace().collect();
        if t.is_empty() { continue; }
        match t[0] {
            "rec" => {
                r.model = field(&t, "model").unwrap(); r.beta = field(&t, "beta").unwrap().parse().unwrap();
                r.cutoff = field(&t, "cutoff").unwrap().parse().unwrap(); r.chi = field(&t, "chi").unwrap().parse().unwrap();
                r.rec.insert(field(&t, "p").unwrap().parse().unwrap(), (field(&t, "logZ_2px2p").unwrap().parse().unwrap(), eigs(&t)));
            }
            "col" => { r.col.insert(field(&t, "p").unwrap().parse().unwrap(), (field(&t, "logZ_2px4p").unwrap().parse().unwrap(), eigs(&t))); }
            "step" => { let d: f64 = field(&t, "discarded").unwrap().parse().unwrap(); r.maxdisc = r.maxdisc.max(d); }
            _ => {}
        }
    }
    r
}

fn gap(e: &[f64], pk: u64) -> Option<f64> { if e.len() < 2 || e[0] <= 0.0 { return None; } let r = e[1] / e[0]; if r <= 0.0 || r >= 1.0 { None } else { Some(-r.ln() / pk as f64) } }
fn kappa(r: &Run, pk: u64) -> Option<f64> { Some(2.0 * r.col.get(&pk)?.0 - r.rec.get(&(2 * pk))?.0) }
fn m_m(r: &Run, w: u64) -> Option<f64> { gap(&r.rec.get(&(w / 2))?.1, w / 2) }
fn m_c(r: &Run, w: u64) -> Option<f64> { gap(&r.col.get(&(w / 2))?.1, w / 2) }
fn sc(b: f64) -> f64 { -(b / 3.0).ln() - 2.0 * b / 3.0 + b * b / 15.0 }
fn xi3(b: f64) -> f64 { 0.0125 * (2.0 * std::f64::consts::PI * b).exp() / (2.0 * std::f64::consts::PI * b) * (1.0 - 0.091 / b) }

fn main() {
    let runs: Vec<Run> = std::env::args().skip(1).map(|p| parse(&p)).collect();
    let rungs_o3 = [(3, 32), (3, 48), (4, 48), (4, 64), (5, 64)];
    let rungs_o2 = [(4, 32), (4, 48), (6, 48), (6, 64), (8, 64)];
    let find = |model: &str, b: f64, c: u32, x: u32| runs.iter().find(|r| r.model == model && (r.beta - b).abs() < 1e-9 && r.cutoff == c && r.chi == x);
    let mut betas: Vec<f64> = runs.iter().filter(|r| r.model == "o3").map(|r| r.beta).collect();
    betas.sort_by(|a, b| a.partial_cmp(b).unwrap()); betas.dedup();
    println!("# YM-N23 producer reducer");
    // ---------------- E1
    let ws = [16u64, 32, 64, 128];
    let mut gap_ok: BTreeMap<(i64, u64), f64> = BTreeMap::new(); // (beta*1e4, W) -> converged accepted gap
    let (mut e1a_ok, mut e1a_n) = (true, 0); let (mut e1b_ok, mut e1b_n, mut e1b_fail) = (true, 0, Vec::new());
    for &b in &betas {
        let top = find("o3", b, 5, 64); let prev = find("o3", b, 4, 64);
        let md = top.map(|r| r.maxdisc).unwrap_or(f64::NAN);
        for &w in &ws {
            let (mt, mp, mc) = (top.and_then(|r| m_m(r, w)), prev.and_then(|r| m_m(r, w)), top.and_then(|r| m_c(r, w)));
            let conv = matches!((mt, mp), (Some(a), Some(c)) if (a - c).abs() / a <= 0.01);
            let acc = matches!((mt, mc), (Some(a), Some(c)) if (a - c).abs() / a <= 0.01);
            let ladder: Vec<String> = rungs_o3.iter().map(|&(c, x)| find("o3", b, c, x).and_then(|r| m_m(r, w)).map(|v| format!("{v:.5}")).unwrap_or("-".into())).collect();
            println!("E1 beta {b:<6} W {w:3} m_M ladder [{}] m_C(top) {} converged {conv} M~C {acc} maxdisc(top) {md:.2e}", ladder.join(" "), mc.map(|v| format!("{v:.5}")).unwrap_or("-".into()));
            if conv && acc { gap_ok.insert(((b * 1e4).round() as i64, w), mt.unwrap()); }
            if b <= 0.3 + 1e-9 {
                e1a_n += 1;
                let good = conv && acc && (mt.unwrap() - sc(b)).abs() / sc(b) <= 0.02;
                if !good { e1a_ok = false; }
                println!("   E1a check beta {b} W {w}: m {} SC {:.5} {}", mt.map(|v| format!("{v:.5}")).unwrap_or("-".into()), sc(b), if good { "ok" } else { "not ok" });
            }
            if conv && acc {
                let e = &top.unwrap().rec.get(&(w / 2)).unwrap().1;
                e1b_n += 1;
                let trip = e.len() >= 4 && ((e[1] - e[3]).abs() / e[1] <= 1e-6);
                if !trip { e1b_ok = false; e1b_fail.push(format!("{b}/{w}")); }
            }
        }
    }
    println!("VERDICT E1a {} ({} checks)", if e1a_n == 0 { "UNRESOLVED".into() } else if e1a_ok { "PASS".to_string() } else { "FAIL".into() }, e1a_n);
    println!("VERDICT E1b {} ({} converged points; failures {:?})", if e1b_n == 0 { "UNRESOLVED" } else if e1b_ok { "PASS" } else { "FAIL" }, e1b_n, e1b_fail);
    // E1c
    let mut e1c: Vec<(f64, f64)> = Vec::new();
    for &b in betas.iter().filter(|&&b| (1.2 - 1e-9..=1.6 + 1e-9).contains(&b)) {
        let cand: Vec<(u64, f64)> = ws.iter().filter_map(|&w| gap_ok.get(&((b * 1e4).round() as i64, w)).map(|&m| (w, m))).filter(|&(w, m)| w as f64 * m >= 8.0).collect();
        if let Some(&(_, m)) = cand.last() { e1c.push((b, m * xi3(b))); }
    }
    let e1c_v = if e1c.is_empty() { "UNRESOLVED (no converged gap with W m >= 8 in 1.2 <= beta <= 1.6)".to_string() } else {
        let inband = e1c.iter().all(|&(_, v)| (1.0..=2.0).contains(&v)); let dec = e1c.windows(2).all(|w| w[1].1 <= w[0].1);
        format!("{} values {:?}", if inband && dec && e1c.len() >= 2 { "PASS" } else if e1c.len() < 2 { "UNRESOLVED (fewer than two betas)" } else { "FAIL" }, e1c)
    };
    println!("VERDICT E1c {e1c_v}");
    // E1d
    let mut e1d_parts = Vec::new();
    for &b in betas.iter().filter(|&&b| b >= 1.4 - 1e-9) {
        let ms: Vec<(u64, f64)> = ws.iter().filter_map(|&w| gap_ok.get(&((b * 1e4).round() as i64, w)).map(|&m| (w, m))).collect();
        if ms.len() >= 2 { e1d_parts.push((b, ms)); }
    }
    println!("VERDICT E1d {}", if e1d_parts.is_empty() { "UNRESOLVED (no beta >= 1.4 with two converged widths)".to_string() } else { format!("data {:?}", e1d_parts) });
    // ---------------- E2 (O(3))
    let conv_kappa = |a: f64, c: f64| (a - c).abs() <= 2e-4 || (a - c).abs() / a.abs() <= 0.02;
    let mut pts: Vec<(f64, u64, f64, f64)> = Vec::new(); // (beta, P, zeta, kappa)
    for &b in &betas {
        let m_inf = ws.iter().rev().filter_map(|&w| gap_ok.get(&((b * 1e4).round() as i64, w)).map(|&m| (w, m))).find(|&(w, m)| w as f64 * m >= 8.0).map(|(_, m)| m);
        let (top, prev) = (find("o3", b, 5, 64), find("o3", b, 4, 64));
        for k in 0..7u32 {
            let pk = 1u64 << k; let big_p = 2 * pk;
            let (kt, kp) = (top.and_then(|r| kappa(r, pk)), prev.and_then(|r| kappa(r, pk)));
            let conv = matches!((kt, kp), (Some(a), Some(c)) if conv_kappa(a, c));
            println!("E2 beta {b:<6} P {big_p:3} kappa top {} prev {} converged {conv} m_inf {}", kt.map(|v| format!("{v:.6e}")).unwrap_or("-".into()), kp.map(|v| format!("{v:.6e}")).unwrap_or("-".into()), m_inf.map(|v| format!("{v:.5}")).unwrap_or("-".into()));
            if let (true, Some(m), Some(kv)) = (conv, m_inf, kt) { pts.push((b, big_p, m * big_p as f64, kv)); }
        }
    }
    // E2a: P >= 32 with zeta in [3, 8]
    let big: Vec<&(f64, u64, f64, f64)> = pts.iter().filter(|p| p.1 >= 32 && (3.0..=8.0).contains(&p.2)).collect();
    let ps: std::collections::BTreeSet<u64> = big.iter().map(|p| p.1).collect();
    println!("VERDICT E2a {}", if ps.len() < 2 { format!("UNRESOLVED (converged points with P >= 32 and 3 <= zeta <= 8: {})", big.len()) } else { format!("data {:?}", big) });
    // E2b: thresholds from all converged points sorted by zeta
    let mut sp = pts.clone(); sp.sort_by(|a, b| a.2.partial_cmp(&b.2).unwrap());
    for d in [45.0, 80.0] {
        let t = 1.0 / d;
        let cross = sp.windows(2).find(|w| w[0].3 > t && w[1].3 <= t && w[1].3 > 0.0).map(|w| { let (z0, z1, l0, l1) = (w[0].2, w[1].2, w[0].3.ln(), w[1].3.ln()); z0 + (t.ln() - l0) / (l1 - l0) * (z1 - z0) });
        println!("VERDICT E2b zeta*_{d} {} (registered range {})", cross.map(|z| format!("{z:.3}")).unwrap_or("UNRESOLVED (no bracketing converged pair)".into()), if d == 45.0 { "[5,8]" } else { "[5.5,9]" });
    }
    let e2c: Vec<_> = pts.iter().filter(|p| p.2 >= 5.0).collect();
    println!("VERDICT E2c {}", if e2c.is_empty() { "UNRESOLVED (no converged point with zeta >= 5)".to_string() } else { format!("{} on {} points", if e2c.iter().all(|p| 6.0 * (-p.2).exp() >= p.3 / 2.0) { "PASS" } else { "FAIL" }, e2c.len()) });
    // ---------------- E2d (O(2), beta 1.5)
    let (top, prev) = (find("o2", 1.5, 8, 64), find("o2", 1.5, 6, 64));
    let mut d_ok = true; let mut d_any = false; let mut big_vals = Vec::new();
    for k in 2..7u32 {
        let pk = 1u64 << k; let big_p = 2 * pk;
        let ladder: Vec<String> = rungs_o2.iter().map(|&(c, x)| find("o2", 1.5, c, x).and_then(|r| kappa(r, pk)).map(|v| format!("{v:.5}")).unwrap_or("-".into())).collect();
        let (kt, kp) = (top.and_then(|r| kappa(r, pk)), prev.and_then(|r| kappa(r, pk)));
        let conv = matches!((kt, kp), (Some(a), Some(c)) if conv_kappa(a, c));
        println!("E2d P {big_p:3} kappa ladder [{}] converged {conv} maxdisc(top) {:.2e}", ladder.join(" "), top.map(|r| r.maxdisc).unwrap_or(f64::NAN));
        if !conv { d_ok = false; continue; }
        d_any = true; let v = kt.unwrap();
        if v < 0.1 || v < 1.0 / 45.0 { d_ok = false; }
        if big_p >= 32 { big_vals.push(v); }
    }
    let var_ok = big_vals.len() < 2 || { let mx = big_vals.iter().cloned().fold(f64::MIN, f64::max); let mn = big_vals.iter().cloned().fold(f64::MAX, f64::min); (mx - mn) / mx <= 0.2 };
    println!("VERDICT E2d {}", if !d_any { "UNRESOLVED (no converged kappa)" } else if d_ok && var_ok { "PASS" } else if !d_ok { "FAIL or UNRESOLVED (some P unconverged or below threshold; see table)" } else { "FAIL (variation > 20% for P >= 32)" });
}
