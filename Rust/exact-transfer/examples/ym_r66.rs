//! YM-R66 checker: staged seam replacement on the interacting ladder.
//!
//!     cargo run --release --offline --example ym_r66 -- stage1
//!     cargo run --release --offline --example ym_r66 -- stage2
//!     cargo run --release --offline --example ym_r66 -- stage3 [c2 c3 c4 c5]
//!     cargo run --release --offline --example ym_r66 -- supplement [s1 s2 s3]
//!     cargo run --release --offline --example ym_r66 -- compare FILE_A FILE_B
//!
//! Cases, definitions and predictions: docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R66/design.md.
//! Identities are asserted; outcomes of registered predictions are printed.
use std::collections::BTreeMap;
use std::io::Write;

use exact_transfer::column::{column_stage_sums, Ring};
use exact_transfer::exact::{
    common_denominator, fmt_e, fmt_g, from_big, fsum, integer, ln, power_q, q, ratio, reduced, to_f64, Q,
};
use exact_transfer::ladder::{
    endpoint_ratio, enumerate_stages, p3a, p3u, p58, pb, pref, pw, stage_stats, transfer_stages,
    window_stage_blocks, Block, Ladder, RatioLaw, Site, StageStats,
};
use num_bigint::BigInt;
use num_traits::{One, Zero};

const SEED: f64 = 1.0 / 90.0;

/// Copied from ledger/evidence/YM-R58/controls.tsv at revision 377091b of the PI branch.
const R58_TABLE: &str = "0 1 85/156 1033/2496 89/156
0 2 5881/10124 211199/485952 6349/10124
0 4 1536541/2480828 380738525/833558208 11940295/17365796
1 1 5881/9945 2083/4080 5921/9945
1 2 142999/215135 1133053/2065296 144559/215135
1 4 274188709/369023165 10437890291/17713111920 39733867/52717595
3 1 10755787/16730883 4239817/6863952 10422179/16730883
3 2 274188709/361930469 4633009/6863952 261177997/361930469
3 4 546360046735/620822865551 21936813547577/29799497546448 513429934663/620822865551";

const R58_PRODUCT: &str = "1 0.999999372 -3.13854988e-07 0.3199999 0.34000005 0.400000031 -0.013733277 0.0137320216
4 0.999997489 -1.25541995e-06 0.735932662 0.132033669 0.204800064 -0.054933108 0.0549280864
16 0.999989957 -5.02167981e-06 0.988538437 0.00573078156 0.0140737665 -0.219732432 0.219712346
64 0.999959827 -2.00867192e-05 0.999999859 7.02589746e-08 3.13856663e-07 -0.878929728 0.878849382
256 0.999839319 -8.03468768e-05 0.999999994 8.94789348e-27 7.76274636e-26 -3.51571891 3.51539753";

fn row(cells: &[String]) {
    println!("{}", cells.join("\t"));
}

fn py(value: bool) -> String {
    if value { "True" } else { "False" }.to_string()
}

fn g(value: f64, digits: usize) -> String {
    fmt_g(value, digits)
}

fn tuple(order: &[usize]) -> String {
    format!("({})", order.iter().map(|v| v.to_string()).collect::<Vec<_>>().join(", "))
}

fn total(values: impl IntoIterator<Item = f64>) -> f64 {
    values.into_iter().fold(0.0, |acc, v| acc + v)
}

fn largest(values: impl IntoIterator<Item = f64>) -> f64 {
    values.into_iter().fold(f64::NEG_INFINITY, f64::max)
}

fn smallest(values: impl IntoIterator<Item = f64>) -> f64 {
    values.into_iter().fold(f64::INFINITY, f64::min)
}

fn flush() {
    std::io::stdout().flush().unwrap();
}

// ------------------------------------------------------------------------------------------ stage 1
fn single_site(site: &Site, s: usize, t: usize) -> (StageStats, RatioLaw) {
    let lad = Ladder::new(vec![site.clone()], &["1"], &["1"]);
    let transfer = transfer_stages(&lad, s, t, &[0]);
    (stage_stats(&transfer.laws[0]), transfer.laws[0].clone())
}

/// Exact law of the whole-seam ratio for independent identical sites, then its statistics.
fn whole_seam(law: &RatioLaw, sites: usize) -> StageStats {
    let common = common_denominator(law.values());
    let single: Vec<(Q, BigInt)> =
        law.iter().map(|(rho, mass)| (rho.clone(), (mass * from_big(&common)).to_integer())).collect();
    let mut dist: BTreeMap<Q, BigInt> = BTreeMap::new();
    dist.insert(Q::one(), BigInt::one());
    for _ in 0..sites {
        let mut next: BTreeMap<Q, BigInt> = BTreeMap::new();
        for (rho, mass) in &dist {
            for (rho1, mass1) in &single {
                let product = reduced(rho.numer() * rho1.numer(), rho.denom() * rho1.denom());
                *next.entry(product).or_insert_with(BigInt::zero) += mass * mass1;
            }
        }
        dist = next;
    }
    let law: RatioLaw = dist.into_iter().map(|(rho, mass)| (rho, Q::from_integer(mass))).collect();
    stage_stats(&law)
}

/// Endpoint-slope brackets on log q along the geometric path, as R58 computed them.
fn geometric_brackets(law: &RatioLaw, sites: usize, intervals: usize) -> (f64, f64) {
    let all: Q = law.values().cloned().sum();
    let items: Vec<(f64, f64)> = law.iter().map(|(rho, mass)| (to_f64(&(mass / &all)), ln(rho))).collect();
    let slope = |lambda: f64| {
        let weights: Vec<f64> = items.iter().map(|(p, lr)| p * (lambda * lr).exp()).collect();
        sites as f64 * fsum(weights.iter().zip(&items).map(|(w, (_, lr))| w * lr)) / fsum(weights.iter().cloned())
    };
    let slopes: Vec<f64> = (0..=intervals).map(|j| slope(j as f64 / intervals as f64)).collect();
    (
        fsum(slopes[..intervals].iter().cloned()) / intervals as f64,
        fsum(slopes[1..].iter().cloned()) / intervals as f64,
    )
}

fn stage1() {
    println!("# A1. R58 nonuniform single-site table recomputed (N = 1, P58)");
    println!("s\tt\tq exact\told seam omitted\tendpoint half weights omitted\tequals R58 record");
    let lad = Ladder::new(vec![p58()], &["1"], &["1"]);
    let mut recorded = R58_TABLE.lines();
    for s in [0usize, 1, 3] {
        for t in [1usize, 2, 4] {
            let e = enumerate_stages(&lad, s, t, &[0]);
            let q_value = ratio(&e.sums[1], &e.sums[0]);
            assert!(q_value == endpoint_ratio(&lad, s, t));
            let mine = vec![q_value.to_string(), e.whole_drop.to_string(), e.no_half[0].to_string()];
            let expected: Vec<&str> = recorded.next().unwrap().split_whitespace().collect();
            let same = expected[0] == s.to_string() && expected[1] == t.to_string() && mine == expected[2..];
            assert!(same, "R58 table row s={s} t={t}");
            row(&[s.to_string(), t.to_string(), mine[0].clone(), mine[1].clone(), mine[2].clone(), py(same)]);
        }
    }

    println!("\n# A2. Product reference (Pref sites, excited ratio 4/5, t = 64): whole seam against one-site stages");
    let (one, one_law) = single_site(&pref(), 0, 64);
    assert!(one.q == Q::one() / (Q::one() + power_q(&q("4/5"), 64)));
    assert!(one_law.keys().cloned().collect::<Vec<Q>>() == vec![q("1/9"), q("1"), q("9")]);
    println!("sites\tq\tmean signed label\tvariance\twhole-seam switch\tswitch upper\tlog q lower 64\tlog q upper 64\tR58 digits reproduced\tone-site stage switch");
    let mut wholes: Vec<(usize, StageStats)> = Vec::new();
    for line in R58_PRODUCT.lines() {
        let cells: Vec<&str> = line.split_whitespace().collect();
        let sites: usize = cells[0].parse().unwrap();
        let whole = whole_seam(&one_law, sites);
        assert!(whole.q == power_q(&one.q, sites));
        let q_float = to_f64(&whole.q);
        let upper = whole.overlap * q_float.sqrt() / (1.0 + q_float);
        let (low, high) = geometric_brackets(&one_law, sites, 64);
        let mine: Vec<String> = [q_float, to_f64(&whole.mean), to_f64(&whole.variance), to_f64(&whole.switch), upper]
            .iter()
            .map(|v| g(*v, 9))
            .collect();
        let recorded_low: f64 = cells[6].parse().unwrap();
        let recorded_high: f64 = cells[7].parse().unwrap();
        let slopes = (low - recorded_low).abs() < 2e-9 * low.abs() && (high - recorded_high).abs() < 2e-9 * high.abs();
        let same = mine.iter().map(String::as_str).collect::<Vec<_>>() == cells[1..6] && slopes;
        assert!(same && to_f64(&whole.switch) <= upper, "R58 product row {sites}");
        let mut cells_out = vec![sites.to_string()];
        cells_out.extend(mine);
        cells_out.extend([g(low, 9), g(high, 9), py(same), g(to_f64(&one.switch), 12)]);
        row(&cells_out);
        wholes.push((sites, whole));
    }
    println!("one-site switch minus 17/50 = {}", fmt_e(to_f64(&(&one.switch - q("17/50"))), 6));
    println!(
        "one-site: P(rho = 1) = {}, lower bound P(rho = 1)/(1+q) = {}",
        to_f64(&one.p_same),
        g(to_f64(&(&one.p_same / (Q::one() + &one.q))), 12)
    );

    println!("\n# A3. Spectator cancellation: three independent nonuniform sites, s = 1, t = 2, full enumeration");
    println!("order\tstage\tsite\tq_j staged\tq one-site\tsw_j staged\tsw one-site\trho law equal\tall equal");
    let sites = vec![p58(), pref(), pb()];
    let lad = Ladder::new(sites.clone(), &["1"], &["1"]);
    let isolated: Vec<(StageStats, RatioLaw)> = sites.iter().map(|site| single_site(site, 1, 2)).collect();
    let normalized = |law: &RatioLaw, all: &Q| -> BTreeMap<Q, Q> { law.iter().map(|(rho, mass)| (rho.clone(), mass / all)).collect() };
    for order in [[0usize, 1, 2], [2, 0, 1]] {
        let e = enumerate_stages(&lad, 1, 2, &order);
        assert!(ratio(&e.sums[3], &e.sums[0]) == endpoint_ratio(&lad, 1, 2));
        for j in 1..=3 {
            let i = order[j - 1];
            let st = stage_stats(&e.laws[j - 1]);
            let (iso, iso_law) = &isolated[i];
            let law = normalized(&e.laws[j - 1], &st.total) == normalized(iso_law, &iso.total);
            let same = st.q == iso.q && st.switch == iso.switch && law;
            assert!(same, "spectator cancellation");
            row(&[tuple(&order), j.to_string(), i.to_string(), st.q.to_string(), iso.q.to_string(), st.switch.to_string(), iso.switch.to_string(), py(law), py(same)]);
        }
    }

    println!("\n# C1. Precision of the product reference: one stage, and the total over m one-site stages");
    let (d1, v1, mean1) = (one.cost, to_f64(&one.variance), to_f64(&one.mean));
    let sigma2 = 4.0 * v1 / (1.0 - mean1 * mean1).powi(2);
    println!(
        "D_j = {}\tJensen upper U_j = {}\tJensen lower L_j = {}\tobserver variance v_j = {}\tvariance of log q_j per sample = {}",
        fmt_e(d1, 9), g(one.upper, 9), g(one.lower, 9), g(v1, 9), g(sigma2, 9)
    );
    let second: Q = one_law.iter().map(|(rho, mass)| mass * rho * rho).sum::<Q>() / &one.total;
    println!(
        "direct average of rho under W_(j-1): relative variance = {}",
        g(to_f64(&(second / (&one.q * &one.q) - Q::one())), 9)
    );
    let eps: f64 = 1.0 / 900.0;
    println!("sites m\tD = -log q\tsum of U_j\tstage samples for s.e. 1/900 (equal allocation)\twhole-seam samples if the mixture could be drawn independently\twhole-seam label refreshes per switch");
    for (sites, whole) in &wholes {
        let m = *sites as f64;
        let staged = m * m * sigma2 / (eps * eps);
        let (wv, wm) = (to_f64(&whole.variance), to_f64(&whole.mean));
        let direct = 4.0 * wv / (1.0 - wm * wm).powi(2) / (eps * eps);
        row(&[sites.to_string(), fmt_e(m * d1, 9), g(m * one.upper, 9), fmt_e(staged, 4), fmt_e(direct, 4), fmt_e(1.0 / to_f64(&whole.switch), 4)]);
    }
}

// ------------------------------------------------------------------------------------------ stage 2
struct Case {
    name: &'static str,
    text: &'static str,
    sites: Vec<Site>,
    c: Vec<&'static str>,
    d: Vec<&'static str>,
    lengths: Vec<(usize, usize)>,
    orders: Vec<Vec<usize>>,
}

fn stage2_cases() -> Vec<Case> {
    vec![
        Case { name: "B0", text: "N=2 (Pref,Pref) c=1 d=1 s=2 t=3: independent limit", sites: vec![pref(), pref()], c: vec!["1"], d: vec!["1"], lengths: vec![(2, 3)], orders: vec![vec![0, 1]] },
        Case { name: "B1", text: "N=2 (Pref,Pref) c=3/2 d=1 s=2 t=3", sites: vec![pref(), pref()], c: vec!["3/2"], d: vec!["1"], lengths: vec![(2, 3)], orders: vec![vec![0, 1]] },
        Case { name: "B2", text: "N=3 (P58,Pref,Pb) c=(3/2,5/4,2) d=1 s=1 t=2", sites: vec![p58(), pref(), pb()], c: vec!["3/2", "5/4", "2"], d: vec!["1"], lengths: vec![(1, 2)], orders: vec![vec![0, 1, 2]] },
        Case { name: "B3", text: "N=3 Pref c=1 d=2 s=1 t=3", sites: vec![pref(); 3], c: vec!["1"], d: vec!["2"], lengths: vec![(1, 3)], orders: vec![vec![0, 1, 2]] },
        Case { name: "B4", text: "N=4 (P58,Pb,Pref,P58) c=3/2 d=4/3 s=1 t=2", sites: vec![p58(), pb(), pref(), p58()], c: vec!["3/2"], d: vec!["4/3"], lengths: vec![(1, 2)], orders: vec![vec![0, 1, 2, 3], vec![0, 2, 1, 3]] },
        Case { name: "B5", text: "N=3 Pref c=4 d=1 s=2 t=3", sites: vec![pref(); 3], c: vec!["4"], d: vec!["1"], lengths: vec![(2, 3)], orders: vec![vec![0, 1, 2]] },
        Case { name: "B6", text: "N=2 (P58,Pb) c=3/2 d=5/4, edge lengths", sites: vec![p58(), pb()], c: vec!["3/2"], d: vec!["5/4"], lengths: vec![(0, 1), (0, 2), (1, 1)], orders: vec![vec![0, 1]] },
        Case { name: "B7", text: "N=2 three-state (P3a,P3u) c=3/2 d=1 s=1 t=2", sites: vec![p3a(), p3u()], c: vec!["3/2"], d: vec!["1"], lengths: vec![(1, 2)], orders: vec![vec![0, 1]] },
    ]
}

fn stage2() {
    let mut min_switch = f64::INFINITY;
    let mut min_case = String::new();
    let mut variance_range = (f64::INFINITY, f64::NEG_INFINITY);
    let mut control_outcomes: Vec<(&str, bool, bool, bool)> = Vec::new();
    for case in stage2_cases() {
        let lad = Ladder::new(case.sites.clone(), &case.c, &case.d);
        let site_count = lad.site_count();
        for &(s, t) in &case.lengths {
            let q_value = endpoint_ratio(&lad, s, t);
            println!("# {}  {}  [s={} t={}]", case.name, case.text, s, t);
            println!("q = {} = {}\tD = -log q = {}", q_value, g(to_f64(&q_value), 15), g(-ln(&q_value), 12));
            for order in &case.orders {
                let e = enumerate_stages(&lad, s, t, order);
                let tr = transfer_stages(&lad, s, t, order);
                let columns = column_stage_sums(&lad, s, t, order);
                let q_e: Vec<Q> = (1..=site_count).map(|j| ratio(&e.sums[j], &e.sums[j - 1])).collect();
                let q_t: Vec<Q> = (1..=site_count).map(|j| &tr.sums[j] / &tr.sums[j - 1]).collect();
                let q_s: Vec<Q> = (1..=site_count).map(|j| &columns[j] / &columns[j - 1]).collect();
                let stats_e: Vec<StageStats> = e.laws.iter().map(stage_stats).collect();
                let stats_t: Vec<StageStats> = tr.laws.iter().map(stage_stats).collect();
                assert!(q_e == q_t && q_t == q_s && q_e.iter().cloned().product::<Q>() == q_value, "methods disagree");
                assert!(tr.sums == columns, "absolute normalization of T and S");
                for ((a, b), exact) in stats_e.iter().zip(&stats_t).zip(&q_e) {
                    assert!(a.q == b.q && a.q == *exact && a.switch == b.switch);
                }
                let drop: Q = e.drop.iter().cloned().product();
                let no_half: Q = e.no_half.iter().cloned().product();
                println!("order {}: E = T = S as rationals, product of stage ratios = q: True", tuple(order));
                println!(
                    "controls: whole old seam omitted {} (differs from q: {}); staged old factor dropped {} (differs: {}); half weight omitted {} (differs: {})",
                    g(to_f64(&e.whole_drop), 12), py(e.whole_drop != q_value), g(to_f64(&drop), 12), py(drop != q_value), g(to_f64(&no_half), 12), py(no_half != q_value)
                );
                control_outcomes.push((case.name, e.whole_drop != q_value, drop != q_value, no_half != q_value));
                println!("stage\tsite\tq_j\tD_j\taccumulated -log\tsw_j\tfloor 1/(2cosh^2(Delta/2))\tfloor P(rho=1)/(1+q_j)\tv_j\tBC_j\tU_j\tL_j\tmax|log rho|");
                let mut accumulated = 0.0;
                for (index, st) in stats_e.iter().enumerate() {
                    let j = index + 1;
                    accumulated += st.cost;
                    let switch = to_f64(&st.switch);
                    let same_floor = &st.p_same / (Q::one() + &st.q);
                    assert!(switch >= st.switch_floor * (1.0 - 1e-12) && st.switch >= same_floor);
                    assert!(st.lower <= st.cost + 1e-15 && st.cost + 1e-15 <= st.upper + 2e-15);
                    if switch < min_switch {
                        min_switch = switch;
                        min_case = format!("{} s={} t={} order {} stage {}", case.name, s, t, tuple(order), j);
                    }
                    let variance = to_f64(&st.variance);
                    if !lad.is_independent() {
                        variance_range = (variance_range.0.min(variance), variance_range.1.max(variance));
                    }
                    row(&[
                        j.to_string(), order[index].to_string(), g(to_f64(&st.q), 12), g(st.cost, 12), g(accumulated, 12), g(switch, 12),
                        g(st.switch_floor, 6), g(to_f64(&same_floor), 6), g(variance, 9), g(st.overlap, 9), g(st.upper, 9), g(st.lower, 9), g(st.delta, 6),
                    ]);
                }
                assert!((accumulated + ln(&q_value)).abs() < 1e-12);
            }
            println!();
        }
    }
    println!("# Outcome of the registered predictions for stage 2");
    println!("1. E = T = S and exact telescoping in every case and order: True (asserted)");
    let (one, _) = single_site(&pref(), 2, 3);
    let pair = Ladder::new(vec![pref(), pref()], &["1"], &["1"]);
    let two: Vec<StageStats> = enumerate_stages(&pair, 2, 3, &[0, 1]).laws.iter().map(stage_stats).collect();
    println!(
        "2. B0 stages equal the isolated one-site ratio and switch probability: {}",
        py(two.iter().all(|st| st.q == one.q && st.switch == one.switch))
    );
    let must_equal_cases = ["B0", "B3"];
    let expected = control_outcomes.iter().filter(|o| !must_equal_cases.contains(&o.0)).all(|o| o.1 && o.2 && o.3);
    let must_equal = control_outcomes.iter().filter(|o| must_equal_cases.contains(&o.0)).all(|o| !o.3);
    println!(
        "3. both wrong estimators differ from q in B1, B2, B4-B7: {}; half-weight control equals q where no half weight changes (B0, B3): {}",
        py(expected), py(must_equal)
    );
    println!("4. smallest stage switch probability over all B cases: {} at {}; all >= 0.1: {}", g(min_switch, 9), min_case, py(min_switch >= 0.1));
    println!(
        "6. observer variance over interacting stages: [{}, {}]; inside [0.15, 0.6]: {}",
        g(variance_range.0, 6), g(variance_range.1, 6), py(0.15 <= variance_range.0 && variance_range.1 <= 0.6)
    );
}

// ------------------------------------------------------------------------------------------ stage 3
fn reference(block: &Block) -> &exact_transfer::ladder::Reference {
    block.reference.as_ref().unwrap()
}

fn c2() {
    println!("# C2. Product reference (Pref, s = 32, t = 64), slice windows of half-width w; totals are for 256 sites");
    let lad = Ladder::new(vec![pref()], &["1"], &["1"]);
    let (s, t) = (32, 64);
    let d1 = -ln(&endpoint_ratio(&lad, s, t));
    println!("D_j = {}; 256 D_j = {}; seed threshold 1/90 = {}", fmt_e(d1, 9), fmt_e(256.0 * d1, 9), g(SEED, 9));
    for long in [128, 256] {
        println!("reference loop T = {}: D_j(T) = {}", long, fmt_e(-ln(&endpoint_ratio(&lad, s, long)), 6));
    }
    println!("w\tsup(-log r)\tsup ratio to (4/5)^(2w+1)\tKL\tKL ratio to (4/5)^(4w+2)\tchi2\ttau (T=128)\ttwo-factor registered / D_j\ttwo-factor sharper / D_j\t256 sup\t256 (D_j+KL)\t256 sharper\tuniform passes\tJensen passes\ttwo-factor passes\ttwo-factor pushforward / D_j");
    let (mut first_uniform, mut first_jensen): (Option<usize>, Option<usize>) = (None, None);
    let mut worst_sharper = 0.0f64;
    for w in 0..31usize {
        let b = &window_stage_blocks(&lad, s, t, &[0], w, Some(128))[0];
        let b256 = &window_stage_blocks(&lad, s, t, &[0], w, Some(256))[0];
        assert!((b.cost - d1).abs() < 1e-18);
        let rho: f64 = 0.8;
        let r = reference(b);
        let uniform = 256.0 * b.sup <= SEED;
        let jensen = 256.0 * (b.cost + b.kl) <= SEED;
        let two = 256.0 * (r.two_sharper + r.cost) <= SEED;
        if uniform && first_uniform.is_none() {
            first_uniform = Some(w);
        }
        if jensen && first_jensen.is_none() {
            first_jensen = Some(w);
        }
        worst_sharper = worst_sharper.max(r.two_sharper / d1).max(reference(b256).two_sharper / d1);
        row(&[
            w.to_string(), g(b.sup, 6), g(b.sup / rho.powi(2 * w as i32 + 1), 6), g(b.kl, 6), g(b.kl / rho.powi(4 * w as i32 + 2), 6),
            g(b.chi2, 6), g(to_f64(&r.tau), 6), g(r.two_registered / d1, 6), g(r.two_sharper / d1, 6), g(256.0 * b.sup, 6),
            g(256.0 * (b.cost + b.kl), 6), g(256.0 * (r.two_sharper + r.cost), 6), py(uniform), py(jensen), py(two), g(r.two_push / d1, 6),
        ]);
    }
    println!(
        "prediction 7: first w with uniform budget below 1/90: {} (predicted >= 20); first w with Jensen window budget below 1/90: {} (predicted 9..14); largest sharper two-factor bound / D_j over w and both T: {} (predicted <= 2)",
        first_uniform.map_or("None".to_string(), |w| w.to_string()), first_jensen.map_or("None".to_string(), |w| w.to_string()), g(worst_sharper, 6)
    );
}

const C3_HEADER: &str = "case\tc\tw\tD(t)\tD(T)\tD(t)-D(T)\tmin D_j\tmax D_j\tsum sup(-log r)\tJensen D+sum KL\tsum good-set bound\tmax chi2\tsum tau\ttwo-factor registered\ttwo-factor sharper\tsharper / (D(t)-D(T))\tseed holds\tuniform passes\tJensen passes\tD(T)+two-factor passes\ttwo-factor pushforward\tpushforward / (D(t)-D(T))\tD(T)+pushforward passes\tmin_j D_j(t)-D_j(T)\tmax_j D_j(t)-D_j(T)";

/// One row per window width; returns (w, sharper / thermal, registered / thermal).
fn c3_case(name: &str, sites: Vec<Site>, c: &[&str], s: usize, t: usize, long: usize, widths: &[usize]) -> Vec<(usize, f64, f64)> {
    let lad = Ladder::new(sites, c, &["1"]);
    let order: Vec<usize> = (0..lad.site_count()).collect();
    let cost_t = -ln(&endpoint_ratio(&lad, s, t));
    let cost_long = -ln(&endpoint_ratio(&lad, s, long));
    let mut rows = Vec::new();
    for &w in widths {
        let blocks = window_stage_blocks(&lad, s, t, &order, w, Some(long));
        assert!((total(blocks.iter().map(|b| b.cost)) - cost_t).abs() < 1e-12);
        assert!((total(blocks.iter().map(|b| reference(b).cost)) - cost_long).abs() < 1e-12);
        let sup = total(blocks.iter().map(|b| b.sup));
        let kl = total(blocks.iter().map(|b| b.kl));
        let good = total(blocks.iter().map(|b| b.good));
        let registered = total(blocks.iter().map(|b| reference(b).two_registered));
        let sharper = total(blocks.iter().map(|b| reference(b).two_sharper));
        let push = total(blocks.iter().map(|b| reference(b).two_push));
        let stage_thermal: Vec<f64> = blocks.iter().map(|b| b.cost - reference(b).cost).collect();
        let thermal = cost_t - cost_long;
        let tau: Q = blocks.iter().map(|b| reference(b).tau.clone()).sum();
        let relative = |value: f64| if thermal > 0.0 { g(value / thermal, 6) } else { "n/a".to_string() };
        rows.push((w, if thermal > 0.0 { sharper / thermal } else { f64::NAN }, if thermal > 0.0 { registered / thermal } else { f64::NAN }));
        row(&[
            name.to_string(), if c.len() > 1 { "mixed".to_string() } else { c[0].to_string() }, w.to_string(), g(cost_t, 9), g(cost_long, 9), g(thermal, 9),
            g(smallest(blocks.iter().map(|b| b.cost)), 6), g(largest(blocks.iter().map(|b| b.cost)), 6), g(sup, 6), g(cost_t + kl, 9), g(good, 9),
            g(largest(blocks.iter().map(|b| b.chi2)), 6), g(to_f64(&tau), 6), g(registered, 6), g(sharper, 6), relative(sharper),
            py(cost_t <= SEED), py(sup <= SEED), py(cost_t + kl <= SEED), py(cost_long + sharper <= SEED), g(push, 6), relative(push),
            py(cost_long + push <= SEED), g(smallest(stage_thermal.iter().cloned()), 6), g(largest(stage_thermal.iter().cloned()), 6),
        ]);
    }
    rows
}

fn c3() {
    println!("\n# C3. Interacting ladder, slice windows by time transfer; all columns are sums over the N stages");
    println!("{C3_HEADER}");
    let mut outcome: Vec<(&str, Vec<(usize, f64, f64)>)> = Vec::new();
    for c in ["1", "5/4", "3/2", "2", "4"] {
        outcome.push((c, c3_case("C3a N=2", vec![pref(); 2], &[c], 16, 32, 64, &[0, 1, 2, 4, 8, 15])));
    }
    for c in ["1", "3/2", "4"] {
        outcome.push((c, c3_case("C3b N=3", vec![pref(); 3], &[c], 16, 32, 64, &[0, 1, 2, 4, 8, 15])));
    }
    c3_case("C3c N=3 nonuniform", vec![p58(), pref(), pb()], &["3/2", "5/4", "2"], 8, 16, 32, &[0, 1, 2, 4, 7]);
    let limit = q("3/2");
    let pick = |strong: bool, registered: bool| {
        largest(outcome.iter().filter(|(c, _)| if strong { q(c) == integer(4) } else { q(c) <= limit }).flat_map(|(_, rows)| {
            rows.iter().filter(|(w, _, _)| *w >= 1).map(move |(_, sharper, weak)| if registered { *weak } else { *sharper })
        }))
    };
    println!(
        "prediction 8: sharper two-factor bound / (D(t)-D(T)) for c <= 3/2, w >= 1: max {} (registered weaker form: max {}; predicted <= 10); at c = 4, w >= 1: max {}",
        g(pick(false, false), 6), g(pick(false, true), 6), g(pick(true, false), 6)
    );
}

const RING_GRID: [(&str, &str); 5] = [("1", "1"), ("5/4", "1"), ("3/2", "1"), ("2", "1"), ("1", "2")];

fn ring_costs(ring: &mut Ring, site_count: usize) -> (Vec<BigInt>, Vec<f64>, Vec<f64>) {
    let weights = ring.weights(site_count);
    let costs: Vec<f64> = (1..=site_count).map(|j| -ln(&ratio(&weights[j], &weights[j - 1]))).collect();
    let mut accumulated = Vec::new();
    let mut run = 0.0;
    for value in &costs {
        run += value;
        accumulated.push(run);
    }
    (weights, costs, accumulated)
}

fn c4() {
    println!("\n# C4. Homogeneous ring of Pw sites (excited ratio 1/20), s = 1, t = 3, contiguous stages, column transfer");
    println!("c\td\tN\tD = -log q\tseed holds\tD/N\tD_1\tD_2\tD_mid\tD_(N-1)\tD_N\tmax accumulated\tmin accumulated\tbulk spread (max |D_j/D_mid - 1|, N/4 < j <= 3N/4)\tsw first\tsw mid\tsw last\tv first\tv mid\tv last");
    let mut spread64: Vec<f64> = Vec::new();
    for (c, d) in RING_GRID {
        let mut ring = Ring::new(&pw(), c, d, 1, 3);
        for site_count in [4usize, 8, 16, 32, 64] {
            let (weights, costs, accumulated) = ring_costs(&mut ring, site_count);
            let mid = site_count / 2;
            let bulk = largest((site_count / 4 + 1..=3 * site_count / 4).map(|j| (costs[j - 1] / costs[mid - 1] - 1.0).abs()));
            let stats: Vec<StageStats> = [1, mid, site_count].iter().map(|&j| stage_stats(&ring.stage_law(site_count, j))).collect();
            for (st, &j) in stats.iter().zip(&[1, mid, site_count]) {
                assert!(st.q == ratio(&weights[j], &weights[j - 1]));
            }
            if site_count == 64 && (c, d) != ("1", "1") {
                spread64.push(bulk);
            }
            let last = accumulated[site_count - 1];
            let n = site_count;
            let mut cells = vec![
                c.to_string(), d.to_string(), n.to_string(), g(last, 9), py(last <= SEED), g(last / n as f64, 9), g(costs[0], 9), g(costs[1], 9),
                g(costs[mid - 1], 9), g(costs[n - 2], 9), g(costs[n - 1], 9), g(largest(accumulated.iter().cloned()), 9),
                g(smallest(accumulated.iter().cloned()), 9), g(bulk, 6),
            ];
            cells.extend(stats.iter().map(|st| g(to_f64(&st.switch), 6)));
            cells.extend(stats.iter().map(|st| g(to_f64(&st.variance), 6)));
            row(&cells);
        }
        flush();
    }
    println!("prediction 5 (bulk stages equal to relative 1e-6 at N = 64, interacting rows): largest spread {}", g(largest(spread64), 3));

    println!("\n# C4 blocks. Middle stage of N = 16, spatial blocks of radius ell (all times), boundary = two columns");
    println!("c\td\tell\tD_j\tinf(-log r)\tsup(-log r)\tKL\tchi2\tgood-set bound\tsup / D_j");
    for (c, d) in RING_GRID {
        let ring = Ring::new(&pw(), c, d, 1, 3);
        for radius in 0..4usize {
            let b = ring.block(16, 8, radius);
            row(&[
                c.to_string(), d.to_string(), radius.to_string(), g(b.cost, 9), g(b.inf, 9), g(b.sup, 9), g(b.kl, 6), g(b.chi2, 6), g(b.good, 9),
                if b.cost > 0.0 { g(b.sup / b.cost, 6) } else { "n/a".to_string() },
            ]);
        }
        flush();
    }
}

fn c5() {
    println!("\n# C5. Uniform hypothesis U(ell) on the ring, N = 16: sums over all 16 stages");
    println!("c\td\tD = -log q\tseed holds\tell\tsum sup(-log r)\tU(ell) holds\tsum inf(-log r)\tJensen D + sum KL\tJensen passes\tsum good-set bound\tgood-set passes");
    let mut falsified: Vec<String> = Vec::new();
    for (c, d) in RING_GRID {
        let mut ring = Ring::new(&pw(), c, d, 1, 3);
        let weights = ring.weights(16);
        let cost = -ln(&ratio(&weights[16], &weights[0]));
        for radius in 0..4usize {
            let blocks: Vec<Block> = (1..=16).map(|j| ring.block(16, j, radius)).collect();
            assert!((total(blocks.iter().map(|b| b.cost)) - cost).abs() < 1e-12);
            let sup = total(blocks.iter().map(|b| b.sup));
            let inf = total(blocks.iter().map(|b| b.inf));
            let kl = total(blocks.iter().map(|b| b.kl));
            let good = total(blocks.iter().map(|b| b.good));
            assert!(inf <= cost + 1e-15 && cost + 1e-15 <= sup + 2e-15 && cost <= good + 1e-15 && kl >= -1e-15);
            if cost <= SEED && sup > SEED {
                falsified.push(format!("('{c}', '{d}', {radius})"));
            }
            row(&[
                c.to_string(), d.to_string(), g(cost, 9), py(cost <= SEED), radius.to_string(), g(sup, 9), py(sup <= SEED), g(inf, 9),
                g(cost + kl, 9), py(cost + kl <= SEED), g(good, 9), py(good <= SEED),
            ]);
        }
        flush();
    }
    println!("prediction 9: (c, d, ell) with the seed holding and U(ell) failing: [{}]", falsified.join(", "));
}

// ------------------------------------------------------------------------------------------ supplement
fn s1() {
    println!("# S1. Interacting temporal windows in cases where the seed holds (columns as in C3)");
    println!("{C3_HEADER}");
    c3_case("S1 N=2 Pref t=64 T=128", vec![pref(); 2], &["5/4"], 32, 64, 128, &[0, 1, 2, 4, 8]);
    c3_case("S1 N=2 Pref t=96 T=192", vec![pref(); 2], &["3/2"], 32, 96, 192, &[0, 1, 2, 4, 8]);
    for c in ["5/4", "3/2", "2"] {
        c3_case("S1 N=3 Pw t=6 T=12", vec![pw(); 3], &[c], 4, 6, 12, &[0, 1, 2]);
    }
    c3_case("S1 N=4 Pw t=6 T=12", vec![pw(); 4], &["3/2"], 4, 6, 12, &[0, 1]);
}

fn s2() {
    println!("\n# S2. Ring of 16 Pw sites, s = 1: stage costs at loop length t = 3 against T = 5");
    println!("c\tD(3)\tD(5)\tstage\tD_j(3)\tD_j(5)\tD_j(3)-D_j(5)");
    for c in ["5/4", "3/2"] {
        let (_, short, _) = ring_costs(&mut Ring::new(&pw(), c, "1", 1, 3), 16);
        let (_, long, _) = ring_costs(&mut Ring::new(&pw(), c, "1", 1, 5), 16);
        let difference: Vec<f64> = short.iter().zip(&long).map(|(a, b)| a - b).collect();
        for j in [1usize, 2, 3, 8, 14, 15, 16] {
            row(&[
                c.to_string(), g(total(short.iter().cloned()), 9), g(total(long.iter().cloned()), 9), j.to_string(), g(short[j - 1], 9),
                g(long[j - 1], 9), g(difference[j - 1], 9),
            ]);
        }
        println!(
            "c = {}: sum_j |D_j(3)| = {}; sum_j |D_j(3)-D_j(5)| = {}; D(3)-D(5) = {}; min_j difference = {}; largest accumulated difference = {}",
            c, g(total(short.iter().map(|v| v.abs())), 9), g(total(difference.iter().map(|v| v.abs())), 9), g(total(difference.iter().cloned()), 9),
            g(smallest(difference.iter().cloned()), 6), g(largest((1..=16).map(|j| total(difference[..j].iter().cloned()))), 9)
        );
        flush();
    }
}

fn s3() {
    println!("\n# S3. Ring of Pw sites, c = 3/2, s = 1, t = 3: budget excess and sample count against the number of sites");
    println!("N\tD\tell\tuniform excess sum(sup - D_j)\tJensen excess sum KL\tsum chi2\tsum_j sigma_j\tindependent stage samples for s.e. 1/900 (optimal allocation)");
    let mut ring = Ring::new(&pw(), "3/2", "1", 1, 3);
    for site_count in [8usize, 12, 16, 24] {
        let weights = ring.weights(site_count);
        let cost = -ln(&ratio(&weights[site_count], &weights[0]));
        let mut sigma = 0.0;
        for j in 1..=site_count {
            let st = stage_stats(&ring.stage_law(site_count, j));
            sigma += 2.0 * to_f64(&st.variance).sqrt() / (1.0 - to_f64(&st.mean).powi(2));
        }
        for radius in 0..3usize {
            let blocks: Vec<Block> = (1..=site_count).map(|j| ring.block(site_count, j, radius)).collect();
            row(&[
                site_count.to_string(), g(cost, 9), radius.to_string(), g(total(blocks.iter().map(|b| b.sup - b.cost)), 9),
                g(total(blocks.iter().map(|b| b.kl)), 9), g(total(blocks.iter().map(|b| b.chi2)), 9), g(sigma, 9), fmt_e((sigma * 900.0).powi(2), 4),
            ]);
        }
        flush();
    }
}

// ------------------------------------------------------------------------------------------ compare
/// A printed number with the count of significant digits it shows.
fn printed_number(token: &str) -> Option<(f64, i32)> {
    let text = token.trim_matches(|c: char| "()[];,:'".contains(c));
    let value: f64 = text.parse().ok()?;
    if !text.chars().any(|c| c.is_ascii_digit()) {
        return None;
    }
    let mantissa = text.split(['e', 'E']).next().unwrap();
    let digits: String = mantissa.chars().filter(|c| c.is_ascii_digit()).collect();
    let significant = digits.trim_start_matches('0').len().max(1) as i32;
    Some((value, significant))
}

/// Two tables agree when every token is identical or is the same number up to two units of the
/// last digit printed by the coarser of the two.
fn compare(path_a: &str, path_b: &str) -> bool {
    let a = std::fs::read_to_string(path_a).expect("first file");
    let b = std::fs::read_to_string(path_b).expect("second file");
    let (lines_a, lines_b): (Vec<&str>, Vec<&str>) = (a.lines().collect(), b.lines().collect());
    let (mut identical, mut tolerated, mut mismatches) = (0usize, 0usize, 0usize);
    if lines_a.len() != lines_b.len() {
        println!("line counts differ: {} against {}", lines_a.len(), lines_b.len());
        mismatches += 1;
    }
    for (number, (line_a, line_b)) in lines_a.iter().zip(&lines_b).enumerate() {
        let tokens_a: Vec<&str> = line_a.split([' ', '\t']).collect();
        let tokens_b: Vec<&str> = line_b.split([' ', '\t']).collect();
        if tokens_a.len() != tokens_b.len() {
            println!("line {}: token counts differ", number + 1);
            mismatches += 1;
            continue;
        }
        for (token_a, token_b) in tokens_a.iter().zip(&tokens_b) {
            if token_a == token_b {
                identical += 1;
                continue;
            }
            let close = match (printed_number(token_a), printed_number(token_b)) {
                (Some((x, digits_x)), Some((y, digits_y))) if x.is_finite() && y.is_finite() => {
                    let scale = x.abs().max(y.abs());
                    let unit = if scale > 0.0 { 10f64.powi(scale.log10().floor() as i32 - digits_x.min(digits_y) + 1) } else { 0.0 };
                    (x - y).abs() <= 2.0 * unit
                }
                _ => false,
            };
            if close {
                tolerated += 1;
            } else {
                mismatches += 1;
                if mismatches <= 20 {
                    println!("line {}: {} against {}", number + 1, token_a, token_b);
                }
            }
        }
    }
    println!("{path_a} against {path_b}: {identical} identical tokens, {tolerated} equal within two units of the last printed digit, {mismatches} mismatches");
    mismatches == 0
}

fn main() {
    let arguments: Vec<String> = std::env::args().skip(1).collect();
    let parts: Vec<&str> = arguments.iter().skip(1).map(String::as_str).collect();
    match arguments.first().map(String::as_str) {
        Some("stage1") => stage1(),
        Some("stage2") => stage2(),
        Some("stage3") => {
            for part in if parts.is_empty() { vec!["c2", "c3", "c4", "c5"] } else { parts } {
                match part {
                    "c2" => c2(),
                    "c3" => c3(),
                    "c4" => c4(),
                    "c5" => c5(),
                    other => panic!("unknown part {other}"),
                }
                flush();
            }
        }
        Some("supplement") => {
            for part in if parts.is_empty() { vec!["s1", "s2", "s3"] } else { parts } {
                match part {
                    "s1" => s1(),
                    "s2" => s2(),
                    "s3" => s3(),
                    other => panic!("unknown part {other}"),
                }
                flush();
            }
        }
        Some("compare") if parts.len() == 2 => {
            if !compare(parts[0], parts[1]) {
                std::process::exit(1);
            }
        }
        _ => {
            eprintln!("usage: ym_r66 stage1 | stage2 | stage3 [c2 c3 c4 c5] | supplement [s1 s2 s3] | compare FILE_A FILE_B");
            std::process::exit(2);
        }
    }
}
