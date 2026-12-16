//! YM-N23 C1 producer reducer (Claude Opus 5.5). Compares GPU HOTRG records with an exact Kaufman table.
//! Usage: ym_n23_reduce_c1 <kaufman table> <hotrg output files...>
//! Pairing (amendment 2): for P = 2 p_k, log Z(P x 2P) = col record at level k (Tr C^4),
//! log Z(2P x 2P) = rec record at level k+1 (Tr M^2), log Z(P x P) = rec record at level k (Tr M^2).
//! Gate (registration): off-critical K, chi >= 32: per-site |d log Z| <= 1e-8 for every torus and
//! |d kappa| <= 1e-6 for every P.

use std::collections::HashMap;

fn field(t: &[&str], key: &str) -> Option<String> { t.iter().position(|w| *w == key).and_then(|i| t.get(i + 1)).map(|s| s.to_string()) }

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let table = std::fs::read_to_string(&args[1]).expect("table");
    // exact: (K string, P) -> (logZ(P x 2P), logZ(2P x 2P)); (K, L) -> logZ(L x L)
    let mut ex_k: HashMap<(String, u64), (f64, f64)> = HashMap::new();
    let mut ex_sq: HashMap<(String, u64), f64> = HashMap::new();
    for line in table.lines() {
        let t: Vec<&str> = line.split_whitespace().collect();
        if t.len() >= 6 && t[0] == "kappa" { ex_k.insert((t[1].to_string(), t[2].parse().unwrap()), (t[3].parse().unwrap(), t[4].parse().unwrap())); }
        if t.len() >= 4 && t[0] == "fsq" { ex_sq.insert((t[1].to_string(), t[2].parse().unwrap()), t[3].parse().unwrap()); }
    }
    let kc = 0.44068679350977147f64;
    let mut gate_ok = true;
    for f in &args[2..] {
        let s = std::fs::read_to_string(f).expect("hotrg file");
        let mut rec: HashMap<u64, f64> = HashMap::new(); // p_k -> log Z(2p x 2p)
        let mut col: HashMap<u64, f64> = HashMap::new(); // p_k -> log Z(2p x 4p)
        let (mut kstr, mut chi) = (String::new(), 0u32);
        for line in s.lines() {
            let t: Vec<&str> = line.split_whitespace().collect();
            if t.is_empty() { continue; }
            if t[0] == "rec" { kstr = field(&t, "beta").unwrap(); chi = field(&t, "chi").unwrap().parse().unwrap(); rec.insert(field(&t, "p").unwrap().parse().unwrap(), field(&t, "logZ_2px2p").unwrap().parse().unwrap()); }
            if t[0] == "col" { col.insert(field(&t, "p").unwrap().parse().unwrap(), field(&t, "logZ_2px4p").unwrap().parse().unwrap()); }
        }
        // match the table's K string by value
        let kv: f64 = kstr.parse().unwrap();
        let key = ex_k.keys().map(|k| k.0.clone()).find(|k| (k.parse::<f64>().unwrap() - kv).abs() < 1e-9).expect("K in table");
        let off = (kv - kc).abs() > 1e-6;
        let (mut wf, mut wk) = (0.0f64, 0.0f64);
        let mut pk = 1u64;
        while let Some(&lc) = col.get(&pk) {
            let big_p = 2 * pk;
            if let (Some(&lm_next), Some(&(e1, e2))) = (rec.get(&(2 * pk)), ex_k.get(&(key.clone(), big_p))) {
                let d1 = (lc - e1).abs() / (2 * big_p * big_p) as f64;
                let d2 = (lm_next - e2).abs() / (4 * big_p * big_p) as f64;
                let kap = 2.0 * lc - lm_next; let kex = 2.0 * e1 - e2;
                let dk = (kap - kex).abs();
                wf = wf.max(d1).max(d2); wk = wk.max(dk);
                println!("K {kstr} chi {chi} P {big_p:4} per-site dlogZ(Px2P) {d1:.2e} dlogZ(2Px2P) {d2:.2e} kappa_hotrg {kap:.12e} kappa_exact {kex:.12e} dkappa {dk:.2e}");
            }
            if let (Some(&lm), Some(&esq)) = (rec.get(&pk), ex_sq.get(&(key.clone(), big_p))) {
                let d = (lm - esq).abs() / (big_p * big_p) as f64; wf = wf.max(d);
            }
            pk *= 2;
        }
        let pass = wf <= 1e-8 && wk <= 1e-6;
        if off && chi >= 32 && !pass { gate_ok = false; }
        println!("SUMMARY K {kstr} chi {chi} {} max per-site dlogZ {wf:.2e} max dkappa {wk:.2e} {}", if off { "off-critical" } else { "critical" }, if !off { "(reported, not gating)" } else if chi < 32 { "(chi < 32, not gating)" } else if pass { "PASS" } else { "FAIL" });
    }
    println!("C1 GATE {}", if gate_ok { "PASS" } else { "FAIL" });
}
