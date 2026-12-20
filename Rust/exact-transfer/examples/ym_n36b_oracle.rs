//! YM-N36b CPU oracle for the exact modular moment table of the CUDA kernel.
//!
//! The oracle uses no quadrature. It expands the product of the registered features as an
//! integer polynomial in the 12 chord coordinates and contracts it with the exact Haar
//! moments of N35C (5) (scaled to integers), in exact 128-bit integer arithmetic.
//!
//!   ym_n36b_oracle moments OUT.csv        write exact integers J for every beta and multiset
//!   ym_n36b_oracle selftest N36_CSV       Haar fixture and exact agreement with N36 data
//!   ym_n36b_oracle compare ORACLE GPU     compare CUDA residues, check CRT range
#[path = "support/ym_n36b_common.rs"]
mod common;
use common::*;
use std::collections::HashMap;
use std::fs;
use std::io::Write;

fn dfs(
    feats: &[Poly],
    tabs: &[Vec<i64>],
    cur: &mut Vec<u8>,
    poly: &Poly,
    start: u8,
    out: &mut Vec<(Vec<u8>, [i128; 27])>,
) {
    out.push((cur.clone(), haar_j27(poly, tabs)));
    if cur.len() == MAX_R {
        return;
    }
    for s in start..8 {
        let child = pmul(poly, &feats[s as usize]);
        cur.push(s);
        dfs(feats, tabs, cur, &child, s, out);
        cur.pop();
    }
}

fn all_j27() -> Vec<(Vec<u8>, [i128; 27])> {
    let feats = feature_polys();
    let tabs = chord_tables();
    let mut out = vec![];
    dfs(&feats, &tabs, &mut vec![], &vec![(0u64, 1i64)], 1, &mut out);
    out.sort_by(|a, b| (a.0.len(), &a.0).cmp(&(b.0.len(), &b.0)));
    out
}

fn moments(path: &str) {
    let t0 = std::time::Instant::now();
    let rows = all_j27();
    eprintln!("{} multisets in {:.1}s", rows.len(), t0.elapsed().as_secs_f64());
    let ms = multisets();
    assert_eq!(ms.len(), rows.len());
    let mut f = fs::File::create(path).unwrap();
    writeln!(f, "beta,tuple,J").unwrap();
    for (n, d) in BETAS {
        for (i, (t, j27)) in rows.iter().enumerate() {
            assert_eq!(&ms[i], t);
            writeln!(f, "{},{},{}", beta_label((n, d)), tuple_label(t), j_total(j27, n, d)).unwrap();
        }
    }
}

fn read_oracle(path: &str) -> HashMap<(String, String), i128> {
    let mut m = HashMap::new();
    for line in fs::read_to_string(path).unwrap().lines().skip(1) {
        let c: Vec<&str> = line.split(',').collect();
        m.insert((c[0].to_string(), c[1].to_string()), c[2].parse::<i128>().unwrap());
    }
    m
}

fn selftest(n36: &str) {
    let rows = all_j27();
    let lookup: HashMap<Vec<u8>, [i128; 27]> = rows.iter().cloned().collect();
    let mut failures = 0;
    // Haar fixture: beta = 0 gives h = 1; features are orthonormal and sign-symmetric.
    let den = j_denominator(1);
    for i in 1..8u8 {
        for j in i..8u8 {
            let want = if i == j { den } else { 0 };
            let got = j_total(&lookup[&vec![i, j]], 0, 1);
            if got != want {
                eprintln!("Haar orthonormality failed at ({i},{j}): {got} vs {want}");
                failures += 1;
            }
        }
        // Mean of one feature is zero.
        if j_total(&lookup[&vec![i]], 0, 1) != 0 {
            failures += 1;
        }
    }
    if j_total(&lookup[&vec![]], 0, 1) != den {
        failures += 1;
    }
    // Exact agreement with every residue of the frozen N36 table (320 entries x 4 primes).
    let mut checked = 0;
    for line in fs::read_to_string(n36).unwrap().lines().skip(1) {
        let c: Vec<&str> = line.split(',').collect();
        let (bl, i, j, p, r): (&str, usize, usize, u64, u64) =
            (c[0], c[1].parse().unwrap(), c[2].parse().unwrap(), c[3].parse().unwrap(), c[4].parse().unwrap());
        let (n, d) = match bl {
            "0" => (0, 1),
            "1/10" => (1, 10),
            "1/2" => (1, 2),
            _ => continue,
        };
        let mut t: Vec<u8> = [i, j].iter().filter(|x| **x != 0).map(|x| *x as u8).collect();
        t.sort();
        let jv = j_total(&lookup[&t], n, d);
        // N_ij = D * S_ij, D = 16*24^3*(4d)^6, S_ij = J / (Lambda_c^3 (2d)^6).
        let big_d = 16i128 * 24 * 24 * 24 * (4 * d).pow(6);
        let lhs = mulmod(mulmod(i128_mod(big_d, p), i128_mod(jv, p), p), invmod(i128_mod(j_denominator(d), p), p), p);
        if lhs != r {
            failures += 1;
        }
        checked += 1;
    }
    println!("N36 residues checked: {checked}; failures: {failures}");
    println!("{}", if failures == 0 { "SELFTEST PASS" } else { "SELFTEST FAIL" });
    if failures > 0 {
        std::process::exit(1);
    }
}

fn garner(res: &[u64], ps: &[u64]) -> i128 {
    // Mixed-radix reconstruction of the symmetric representative.
    let mut x: i128 = res[0] as i128;
    let mut m: i128 = ps[0] as i128;
    for k in 1..ps.len() {
        let pk = ps[k];
        let xm = (x.rem_euclid(pk as i128)) as u64;
        let diff = (res[k] + pk - xm) % pk;
        let t = mulmod(diff, invmod((m.rem_euclid(pk as i128)) as u64, pk), pk);
        x += m * t as i128;
        m *= pk as i128;
    }
    if x > m / 2 {
        x -= m;
    }
    x
}

fn compare(oracle: &str, gpu: &str) {
    for p in PRIMES {
        assert!(is_prime(p) && p % 5 == 4 && p < (1 << 31), "bad prime {p}");
    }
    let oracle_map = read_oracle(oracle);
    let big_m: i128 = PRIMES.iter().map(|p| *p as i128).product();
    let mut residues: HashMap<(String, String), Vec<(u64, u64)>> = HashMap::new();
    let mut rows = 0usize;
    for line in fs::read_to_string(gpu).unwrap().lines().skip(1) {
        let c: Vec<&str> = line.split(',').collect();
        residues
            .entry((c[0].to_string(), c[1].to_string()))
            .or_default()
            .push((c[2].parse().unwrap(), c[3].parse().unwrap()));
        rows += 1;
    }
    let mut mismatches = 0usize;
    let mut crt_bad = 0usize;
    let mut max_ratio = 0.0f64;
    for (key, jv) in &oracle_map {
        let Some(rs) = residues.get(key) else {
            mismatches += 1;
            continue;
        };
        if rs.len() != PRIMES.len() {
            mismatches += 1;
            continue;
        }
        for (p, r) in rs {
            if i128_mod(*jv, *p) != *r {
                mismatches += 1;
            }
        }
        let mut sorted = rs.clone();
        sorted.sort_by_key(|x| PRIMES.iter().position(|p| *p == x.0).unwrap());
        let rr: Vec<u64> = sorted.iter().map(|x| x.1).collect();
        let rec = garner(&rr, &PRIMES);
        if rec != *jv {
            crt_bad += 1;
        }
        max_ratio = max_ratio.max((*jv as f64).abs() / (big_m as f64 / 2.0));
    }
    println!("oracle entries {}, gpu rows {}, residue mismatches {}, CRT reconstruction failures {}", oracle_map.len(), rows, mismatches, crt_bad);
    println!("max |J| / (M/2) = {:.3e}", max_ratio);
    println!("{}", if mismatches == 0 && crt_bad == 0 && rows == oracle_map.len() * PRIMES.len() { "COMPARE PASS" } else { "COMPARE FAIL" });
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    match a.get(1).map(|s| s.as_str()) {
        Some("moments") => moments(&a[2]),
        Some("selftest") => selftest(&a[2]),
        Some("compare") => compare(&a[2], &a[3]),
        _ => eprintln!("usage: ym_n36b_oracle moments OUT | selftest N36_CSV | compare ORACLE GPU"),
    }
}
