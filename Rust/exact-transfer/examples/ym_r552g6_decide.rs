// YM-R552g6 reducer: applies the registered decision rule (registration Section 5) to the output files of
// ym_r552g6_cubes (--grid, --ext). Standard library only.
// Build: rustc -O --edition 2021 ym_r552g6_decide.rs -o ym_g6_decide
// Use:   ym_g6_decide grid-output.txt [ext-output.txt ...]
use std::collections::BTreeMap;

#[derive(Clone, Debug)]
struct Rec {
    tag: String,
    r: usize,
    n: usize,
    ml: f64,
    lb: f64,
    ub: f64,
    ritz: f64,
    width: f64,
}

#[derive(Clone, Debug)]
struct Split {
    side: usize,
    n: usize,
    ml: f64,
    path_prod: f64,
    tree: f64,
}

fn kv(line: &str) -> BTreeMap<String, String> {
    let mut m = BTreeMap::new();
    for f in line.split('\t') {
        if let Some(i) = f.find('=') {
            m.insert(f[..i].to_string(), f[i + 1..].to_string());
        }
    }
    m
}

fn threshold(r: usize) -> f64 {
    match r {
        6 => 37388479795.0 / 43172762984.0,
        7 => 39917366858579.0 / 55481353566432.0,
        8 => 255567258048.0 / 422323349053.0,
        _ => f64::NAN,
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let mut recs: Vec<Rec> = Vec::new();
    let mut splits: Vec<Split> = Vec::new();
    let mut memlim: Vec<String> = Vec::new();
    for p in &args[1..] {
        let text = std::fs::read_to_string(p).expect("read");
        for line in text.lines() {
            let tag = line.split('\t').next().unwrap_or("");
            if tag == "MAIN" || tag == "ZERO" || tag == "EXT1" || tag == "EXT2" || tag == "EXT3" || tag == "ZERO3" || tag == "EXT4" || tag == "EXT5" || tag == "EXT6" {
                if line.contains("MEMORY-LIMIT") {
                    memlim.push(line.to_string());
                    continue;
                }
                let m = kv(line);
                recs.push(Rec {
                    tag: tag.to_string(),
                    r: m["r"].parse().unwrap(),
                    n: m["n"].parse().unwrap(),
                    ml: m["ml"].parse().unwrap(),
                    lb: m["g_lb"].parse().unwrap(),
                    ub: m["g_ub_cw"].parse::<f64>().unwrap().min(m["g_ub_ray"].parse().unwrap()),
                    ritz: m["ritz"].parse().unwrap(),
                    width: m["width"].parse().unwrap(),
                });
            } else if tag == "SPLIT" {
                let m = kv(line);
                splits.push(Split {
                    side: m["side"].parse().unwrap(),
                    n: m["n"].parse().unwrap(),
                    ml: m["ml"].parse().unwrap(),
                    path_prod: m["prod_longest_path"].parse().unwrap(),
                    tree: m["g_split_lb"].parse().unwrap(),
                });
            }
        }
    }
    for l in &memlim {
        println!("NOT RUN\t{}", l);
    }
    // table of verdicts
    println!("TABLE (certified brackets of g_r; verdict against the threshold of Theorem 4.1)");
    for &r in &[6usize, 7, 8] {
        let thr = threshold(r);
        println!("r = {} threshold {:.6}", r, thr);
        let mut ns: Vec<usize> = recs.iter().filter(|x| x.r == r && (x.tag == "MAIN" || x.tag == "EXT1" || x.tag == "EXT3" || x.tag == "EXT5" || x.tag == "EXT6")).map(|x| x.n).collect();
        ns.sort();
        ns.dedup();
        for &n in &ns {
            let mut row: Vec<&Rec> = recs.iter().filter(|x| x.r == r && x.n == n && (x.tag == "MAIN" || x.tag == "EXT1" || x.tag == "EXT3" || x.tag == "EXT5" || x.tag == "EXT6")).collect();
            row.sort_by(|a, b| a.ml.partial_cmp(&b.ml).unwrap());
            let mut s = format!("  n={}:", n);
            for x in &row {
                let v = if x.lb > thr { "P" } else if x.ub < thr { "F" } else { "?" };
                s.push_str(&format!(" ml={}: {:.6} [{:.6},{:.6}] {}{} |", x.ml, 0.5 * (x.lb + x.ub), x.lb, x.ub, v, if x.width > 1e-6 { " WIDE" } else { "" }));
            }
            println!("{}", s);
        }
    }
    // massless
    println!("MASSLESS controls (must fail)");
    for x in recs.iter().filter(|x| x.ml == 0.0 && x.r >= 6) {
        let thr = threshold(x.r);
        let bound = match x.r {
            6 => 0.74,
            7 => 0.616,
            8 => 0.519,
            _ => 1.0,
        };
        println!("  r={} n={} g in [{:.6},{:.6}] threshold {:.6} bound {} fail_certified={} within_bound={}", x.r, x.n, x.lb, x.ub, thr, bound, x.ub < thr, x.ub <= bound);
    }
    // ml_min
    println!("ML_MIN (smallest table ml with PASS, all larger table values also PASS)");
    for &r in &[6usize, 7, 8] {
        let thr = threshold(r);
        let table: Vec<f64> = if r == 6 { vec![3.0, 4.0, 5.0, 6.0, 8.0, 9.0] } else { vec![2.0, 3.0, 4.0, 5.0, 6.0] };
        let mut overall = 0.0f64;
        let mut all_defined = true;
        let main_ns: Vec<usize> = if r == 6 { vec![2, 4, 8] } else { vec![2, 4] };
        let mut all_ns: Vec<usize> = recs.iter().filter(|x| x.r == r && (x.tag == "MAIN" || x.tag == "EXT1" || x.tag == "EXT3" || x.tag == "EXT5" || x.tag == "EXT6")).map(|x| x.n).collect();
        all_ns.sort();
        all_ns.dedup();
        let mut overall_all = 0.0f64;
        let mut all_defined_all = true;
        for &n in all_ns.iter() {
            let mut best: Option<f64> = None;
            let mut ok_from = vec![];
            for &ml in &table {
                if let Some(x) = recs.iter().find(|x| x.r == r && x.n == n && x.ml == ml && (x.tag == "MAIN" || x.tag == "EXT1" || x.tag == "EXT3" || x.tag == "EXT5" || x.tag == "EXT6")) {
                    ok_from.push((ml, x.lb > thr));
                }
            }
            if ok_from.is_empty() {
                continue;
            }
            for i in 0..ok_from.len() {
                if ok_from[i..].iter().all(|p| p.1) {
                    best = Some(ok_from[i].0);
                    break;
                }
            }
            let tag = if main_ns.contains(&n) { "" } else { " (extension)" };
            match best {
                Some(b) => {
                    println!("  r={} n={}: ml_min = {}{}", r, n, b, tag);
                    if main_ns.contains(&n) {
                        overall = overall.max(b);
                    }
                    overall_all = overall_all.max(b);
                }
                None => {
                    println!("  r={} n={}: no table value passes for all larger values{}", r, n, tag);
                    if main_ns.contains(&n) {
                        all_defined = false;
                    }
                    all_defined_all = false;
                }
            }
        }
        if all_defined_all {
            println!("  r={}: ml_min(r) over all computed n = {}", r, overall_all);
        } else {
            println!("  r={}: ml_min(r) over all computed n undefined", r);
        }
        if all_defined {
            println!("  r={}: ml_min(r) over the registered n = {}", r, overall);
        } else {
            println!("  r={}: ml_min(r) undefined (a registered n has no passing value)", r);
        }
    }
    // convergence in n at r = 6
    println!("CONVERGENCE in n at r = 6: d1 = g(2) - g(4), d2 = g(4) - g(8), midpoints");
    for &ml in &[3.0, 4.0, 5.0, 6.0, 8.0, 9.0] {
        let get = |n: usize| recs.iter().find(|x| x.r == 6 && x.n == n && x.ml == ml && x.tag == "MAIN").map(|x| 0.5 * (x.lb + x.ub));
        if let (Some(g2), Some(g4), Some(g8)) = (get(2), get(4), get(8)) {
            let d1 = g2 - g4;
            let d2 = g4 - g8;
            let verdict = if d2 <= 0.6 * d1 { "converging" } else if d2 >= d1 { "not converging" } else { "inconclusive" };
            println!("  ml={}: g = {:.6}, {:.6}, {:.6}  d1 = {:.6}  d2 = {:.6}  ratio {:.3}  {}", ml, g2, g4, g8, d1, d2, d2 / d1, verdict);
        }
    }
    // mesh sequences for all r at each ml (n = 2, 4, 6, 8)
    println!("MESH SEQUENCES (midpoints) for the main and extension cases");
    for &r in &[6usize, 7, 8] {
        let mut mls: Vec<f64> = recs.iter().filter(|x| x.r == r && x.ml > 0.0).map(|x| x.ml).collect();
        mls.sort_by(|a, b| a.partial_cmp(b).unwrap());
        mls.dedup();
        for &ml in &mls {
            let mut s = format!("  r={} ml={}:", r, ml);
            for &n in &[2usize, 4, 6, 8, 12, 16] {
                if let Some(x) = recs.iter().find(|x| x.r == r && x.n == n && x.ml == ml && (x.tag == "MAIN" || x.tag == "EXT1" || x.tag == "EXT3" || x.tag == "EXT5" || x.tag == "EXT6")) {
                    s.push_str(&format!(" n={}: {:.6}", n, 0.5 * (x.lb + x.ub)));
                }
            }
            println!("{}", s);
        }
    }
    // extrapolation (estimate): g_inf + a/n + b/n^2 through n = 4, 6, 8 where all three exist
    println!("EXTRAPOLATION (estimate, g_inf + a/n + b/n^2 through n = 4, 6, 8; r = 6 only)");
    for &ml in &[3.0, 4.0, 5.0, 6.0, 8.0, 9.0] {
        let get = |n: usize| recs.iter().find(|x| x.r == 6 && x.n == n && x.ml == ml).map(|x| 0.5 * (x.lb + x.ub));
        if let (Some(g4), Some(g6), Some(g8)) = (get(4), get(6), get(8)) {
            // solve for a, b, c in g = c + a x + b x^2, x = 1/n
            let x = [0.25f64, 1.0 / 6.0, 0.125];
            let y = [g4, g6, g8];
            let d1 = (y[1] - y[0]) / (x[1] - x[0]);
            let d2 = (y[2] - y[1]) / (x[2] - x[1]);
            let b = (d2 - d1) / (x[2] - x[0]);
            let a = d1 - b * (x[0] + x[1]);
            let c = y[0] - a * x[0] - b * x[0] * x[0];
            println!("  ml={}: g_inf = {:.5} (threshold {:.5}), a = {:.4}, b = {:.4}", ml, c, threshold(6), a, b);
        }
    }
    println!("MESH STABILITY (estimate: fit g_inf + a/n + b/n^2 through the three largest computed n; pass at every n and fit above threshold)");
    for &r in &[6usize, 7, 8] {
        let thr = threshold(r);
        let mut mls: Vec<f64> = recs.iter().filter(|x| x.r == r && x.ml > 0.0 && (x.tag == "MAIN" || x.tag == "EXT1" || x.tag == "EXT3" || x.tag == "EXT5" || x.tag == "EXT6")).map(|x| x.ml).collect();
        mls.sort_by(|a, b| a.partial_cmp(b).unwrap());
        mls.dedup();
        for &ml in &mls {
            let mut pts: Vec<(usize, f64, f64)> = recs
                .iter()
                .filter(|x| x.r == r && x.ml == ml && (x.tag == "MAIN" || x.tag == "EXT1" || x.tag == "EXT3" || x.tag == "EXT5" || x.tag == "EXT6"))
                .map(|x| (x.n, x.lb, x.ub))
                .collect();
            pts.sort_by_key(|p| p.0);
            if pts.len() < 3 {
                continue;
            }
            let all_pass = pts.iter().all(|p| p.1 > thr);
            let mono = pts.windows(2).skip(1).all(|w| 0.5 * (w[1].1 + w[1].2) <= 0.5 * (w[0].1 + w[0].2) + 1e-12);
            let l = pts.len();
            let (a3, a2, a1) = (pts[l - 3], pts[l - 2], pts[l - 1]);
            let x = [1.0 / a3.0 as f64, 1.0 / a2.0 as f64, 1.0 / a1.0 as f64];
            let y = [0.5 * (a3.1 + a3.2), 0.5 * (a2.1 + a2.2), 0.5 * (a1.1 + a1.2)];
            let d1 = (y[1] - y[0]) / (x[1] - x[0]);
            let d2 = (y[2] - y[1]) / (x[2] - x[1]);
            let b = (d2 - d1) / (x[2] - x[0]);
            let a = d1 - b * (x[0] + x[1]);
            let c = y[0] - a * x[0] - b * x[0] * x[0];
            // linear-in-1/n fit through the two largest n
            let c1 = y[2] - (y[2] - y[1]) / (x[2] - x[1]) * x[2];
            println!(
                "  r={} ml={}: n={},{},{}: g={:.5},{:.5},{:.5}; all PASS={}; decreasing={}; g_inf(quadratic)={:.5}; g_inf(linear, two largest n)={:.5}; threshold {:.5}; mesh-stable (quadratic)={}",
                r, ml, a3.0, a2.0, a1.0, y[0], y[1], y[2], all_pass, mono, c, c1, thr, all_pass && c > thr
            );
        }
    }
    println!("MESH STUDY at small r (midpoints; engine 1 for n <= 8, engine 2 beyond) and per-ln n slopes");
    for &r in &[2usize, 3, 4] {
        for &ml in &[0.0f64, 4.0] {
            let mut pts: Vec<(usize, f64)> = recs
                .iter()
                .filter(|x| x.r == r && x.ml == ml && (x.tag == "EXT2" || x.tag == "EXT4" || x.tag == "EXT6"))
                .map(|x| (x.n, 0.5 * (x.lb + x.ub)))
                .collect();
            pts.sort_by_key(|p| p.0);
            pts.dedup_by_key(|p| p.0);
            if pts.is_empty() {
                continue;
            }
            let mut s = format!("  r={} ml={}:", r, ml);
            for p in &pts {
                s.push_str(&format!(" n={}: {:.6}", p.0, p.1));
            }
            s.push_str("  | slope per ln n between consecutive n:");
            for w in pts.windows(2) {
                s.push_str(&format!(" {:.4}", (w[0].1 - w[1].1) / ((w[1].0 as f64).ln() - (w[0].0 as f64).ln())));
            }
            println!("{}", s);
        }
    }
    println!("SLOPES per ln n of the cube gates at r = 6, 7, 8 (g(n_a) - g(n_b)) / ln(n_b / n_a)");
    for &r in &[6usize, 7, 8] {
        let mut mls: Vec<f64> = recs.iter().filter(|x| x.r == r && x.ml > 0.0 && (x.tag == "MAIN" || x.tag == "EXT1" || x.tag == "EXT3" || x.tag == "EXT5" || x.tag == "EXT6")).map(|x| x.ml).collect();
        mls.sort_by(|a, b| a.partial_cmp(b).unwrap());
        mls.dedup();
        for &ml in &mls {
            let mut pts: Vec<(usize, f64)> = recs
                .iter()
                .filter(|x| x.r == r && x.ml == ml && (x.tag == "MAIN" || x.tag == "EXT1" || x.tag == "EXT3" || x.tag == "EXT5" || x.tag == "EXT6"))
                .map(|x| (x.n, 0.5 * (x.lb + x.ub)))
                .collect();
            pts.sort_by_key(|p| p.0);
            let mut s = format!("  r={} ml={}:", r, ml);
            for w in pts.windows(2) {
                s.push_str(&format!(" {}-{}: {:.4}", w[0].0, w[1].0, (w[0].1 - w[1].1) / ((w[1].0 as f64).ln() - (w[0].0 as f64).ln())));
            }
            println!("{}", s);
        }
    }
    // split-tree consistency
    println!("CHECK (i): g_lb >= split-tree value for the same r, n, ml");
    let mut viol = 0;
    let mut tot = 0;
    for x in recs.iter().filter(|x| (x.tag == "MAIN" || x.tag == "ZERO" || x.tag == "EXT1") && x.r >= 6) {
        for sp in splits.iter().filter(|s| s.side == x.r && s.n == x.n && s.ml == x.ml) {
            tot += 1;
            if x.lb + 1e-12 < sp.tree {
                viol += 1;
                println!("  VIOLATION r={} n={} ml={}: g_lb {:.9} < tree {:.9}", x.r, x.n, x.ml, x.lb, sp.tree);
            }
        }
    }
    println!("  compared {} cases, {} violations", tot, viol);
    println!("SPLIT products (side, n, ml: tree value, longest-path product; pass if tree > threshold)");
    for &side in &[6usize, 7, 8] {
        let thr = threshold(side);
        for &n in &[2usize, 4, 8] {
            let mut s = format!("  side={} n={}:", side, n);
            let mut row: Vec<&Split> = splits.iter().filter(|x| x.side == side && x.n == n).collect();
            row.sort_by(|a, b| a.ml.partial_cmp(&b.ml).unwrap());
            for sp in row {
                s.push_str(&format!(" ml={}: {:.5}{}", sp.ml, sp.tree, if sp.tree > thr { "*" } else { "" }));
            }
            println!("{}", s);
        }
    }
}
