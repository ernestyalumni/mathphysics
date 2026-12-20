//! YM-N28audit check A: end-to-end counterexample search for the N28 and N28b conditional witnesses.
//! Registration: docs/plans/yang-mills-mass-gap/ledger/evidence/YM-N28audit/registration.md (check A).
//! Standard library only; floating point. A reported candidate counterexample must be rechecked exactly.
//! Usage: ym_n28audit_witness_search <trials> <seed>

const N: i32 = 6;
const T: i32 = 24;
const GRID: i64 = 100_000_000;
const STAGES: usize = 10;

struct Rng(u64);
impl Rng {
    fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    fn uniform(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 / (1u64 << 53) as f64
    }
    fn normal(&mut self) -> f64 {
        let u1 = self.uniform().max(1e-300);
        let u2 = self.uniform();
        (-2.0 * u1.ln()).sqrt() * (2.0 * std::f64::consts::PI * u2).cos()
    }
    fn below(&mut self, n: usize) -> usize {
        (self.next_u64() % n as u64) as usize
    }
}

/// Exact periodic ratio r_t(x) = (x + x^(T-2t-1)) / (1 + x^(T-2t)).
fn ratio_fn(t: i32, x: f64) -> f64 {
    (x + x.powi(T - 2 * t - 1)) / (1.0 + x.powi(T - 2 * t))
}

/// Largest grid numerator m with r_t(m/GRID) <= rho, for 0 < rho <= 1.
fn grid_invert(t: i32, rho: f64) -> i64 {
    if ratio_fn(t, 1.0) <= rho {
        return GRID;
    }
    let (mut lo, mut hi) = (0i64, GRID); // r(lo) <= rho < r(hi)
    while hi - lo > 1 {
        let mid = (lo + hi) / 2;
        if ratio_fn(t, mid as f64 / GRID as f64) <= rho {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    lo
}

struct Model {
    sector: Vec<usize>, // sector of each state; state 0 is the vacuum (sector 0)
    lam: Vec<f64>,      // single-step transfer eigenvalue, vacuum 1
    x: Vec<f64>,        // n-step weight lam^n
}

impl Model {
    fn z(&self) -> f64 {
        self.lam.iter().map(|l| l.powi(T)).sum()
    }
    /// (Z*C(t), vacuum part B_t, nuisance N_t) for t = 0..=4, for a real symmetric matrix o.
    fn parts(&self, o: &[Vec<f64>]) -> Vec<(f64, f64, f64)> {
        let d = self.lam.len();
        (0..=4)
            .map(|t| {
                let mut b = 0.0;
                let mut nu = o[0][0] * o[0][0];
                for j in 1..d {
                    b += o[0][j] * o[0][j] * (self.lam[j].powi(t) + self.lam[j].powi(T - t));
                }
                for i in 1..d {
                    for j in 1..d {
                        nu += self.lam[i].powi(T - t) * self.lam[j].powi(t) * o[i][j] * o[i][j];
                    }
                }
                (b + nu, b, nu)
            })
            .collect()
    }
}

struct Candidate {
    lo: Vec<f64>, // lower interval endpoint of C(t)
    hi: Vec<f64>, // upper interval endpoint of C(t)
    nuisance: Vec<f64>,
}

struct Class {
    rest: bool,
    sector: usize,
    cands: Vec<Candidate>,
}

#[derive(Default)]
struct Tally {
    trials: u64,
    rejected: u64,
    max_weight_ratio: f64,
    max_s_over_gstar: f64,
    min_q_margin: f64,
    max_nuisance_ratio: f64,
    incompat: u64,
    violations: u64,
    exclusions_true_above: u64,
}

fn draw_model(rng: &mut Rng, gstar: f64, d: f64) -> Option<Model> {
    let mut sector = vec![0usize];
    let mut x = vec![1.0f64];
    let mut sizes = [0usize; 4];
    for s in sizes.iter_mut() {
        *s = rng.below(5);
    }
    let total: usize = sizes.iter().sum();
    if total == 0 {
        return None;
    }
    let u = if rng.uniform() < 0.7 { 1.0 - 10f64.powf(-2.5 * rng.uniform()) } else { rng.uniform() };
    let g = gstar * u;
    let sigma = [0.0, 1.0, 3.0][rng.below(3)];
    let mut shares = Vec::new();
    for (s, &k) in sizes.iter().enumerate() {
        for _ in 0..k {
            sector.push(s);
            shares.push((sigma * rng.normal()).exp());
        }
    }
    // optional degenerate pair across two different nonzero sectors
    if rng.uniform() < 0.3 {
        let idx: Vec<usize> = (0..shares.len()).filter(|&i| sector[i + 1] != 0).collect();
        if idx.len() >= 2 {
            let a = idx[rng.below(idx.len())];
            let b = idx[rng.below(idx.len())];
            if sector[a + 1] != sector[b + 1] {
                shares[b] = shares[a];
            }
        }
    }
    let ssum: f64 = shares.iter().sum();
    for p in shares {
        x.push(g * p / ssum);
    }
    let gsum: f64 = x[1..].iter().sum();
    let g2: f64 = x[1..].iter().map(|v| v * v).sum();
    let kappa = 2.0 * (1.0 + gsum).ln() - (1.0 + g2).ln();
    if kappa > d || gsum >= gstar {
        return None;
    }
    let lam = x.iter().map(|v| v.powf(1.0 / N as f64)).collect();
    Some(Model { sector, lam, x })
}

fn draw_observable(rng: &mut Rng, m: &Model, charge: usize) -> Vec<Vec<f64>> {
    let d = m.lam.len();
    let mut o = vec![vec![0.0; d]; d];
    let scale_v = 10f64.powf(-7.0 * rng.uniform());
    let scale_e = 10f64.powf(-1.0 * rng.uniform());
    let scale_diag = 10f64.powf(-1.0 * rng.uniform());
    for i in 0..d {
        for j in i..d {
            if m.sector[j] != m.sector[i] ^ charge {
                continue;
            }
            let v = if i == 0 && j == 0 {
                rng.normal()
            } else if i == 0 {
                scale_v * rng.normal()
            } else if i == j {
                scale_diag * rng.normal()
            } else if rng.uniform() < 0.3 {
                0.0
            } else {
                scale_e * rng.normal()
            };
            o[i][j] = v;
            o[j][i] = v;
        }
    }
    if charge == 0 {
        // operator norm <= largest absolute row sum <= 1
        let norm = (0..d).map(|i| o[i].iter().map(|v| v.abs()).sum::<f64>()).fold(0.0, f64::max);
        if norm > 0.0 {
            o.iter_mut().for_each(|r| r.iter_mut().for_each(|v| *v /= norm));
        }
    } else {
        // largest row Euclidean norm 1 (weaker than operator norm 1; all that the proof uses)
        let norm = (0..d).map(|i| o[i].iter().map(|v| v * v).sum::<f64>().sqrt()).fold(0.0, f64::max);
        if norm > 0.0 {
            o.iter_mut().for_each(|r| r.iter_mut().for_each(|v| *v /= norm));
        }
    }
    o
}

fn subtract_thermal_mean(m: &Model, o: &mut [Vec<f64>]) {
    let z = m.z();
    let mt: f64 = (0..m.lam.len()).map(|i| m.lam[i].powi(T) * o[i][i]).sum::<f64>() / z;
    for (i, row) in o.iter_mut().enumerate() {
        row[i] -= mt;
    }
}

/// Registered scalar witness of one class at allowance delta: (grid numerator, incompatibility count).
fn witness(class: &Class, delta: f64) -> (i64, u64) {
    let mut best = 0i64;
    let mut incompat = 0;
    for c in &class.cands {
        for t in 0..4usize {
            if c.lo[t + 1] <= delta || c.hi[t] <= 0.0 {
                continue;
            }
            let rho = (c.lo[t + 1] - delta) / c.hi[t];
            if rho > 1.0 {
                incompat += 1;
                continue;
            }
            best = best.max(grid_invert(t as i32, rho));
        }
    }
    (best, incompat)
}

fn run_trial(rng: &mut Rng, tally: &mut Tally, d: f64, gstar: f64, ud: f64, report: &mut u32) {
    let m = match draw_model(rng, gstar, d) {
        Some(m) => m,
        None => {
            tally.rejected += 1;
            return;
        }
    };
    tally.trials += 1;
    let z = m.z();
    let widen = rng.uniform() < 0.5;
    let mut classes = Vec::new();
    for charge in 0..4usize {
        let mut cands = Vec::new();
        for _ in 0..2 {
            let mut o = draw_observable(rng, &m, charge);
            if charge == 0 {
                subtract_thermal_mean(&m, &mut o);
            }
            let p = m.parts(&o);
            let (w1, w2) = if widen { (0.3 * rng.uniform(), 0.3 * rng.uniform()) } else { (0.0, 0.0) };
            cands.push(Candidate {
                lo: p.iter().map(|q| q.0 / z * (1.0 - w1)).collect(),
                hi: p.iter().map(|q| q.0 / z * (1.0 + w2)).collect(),
                nuisance: p.iter().map(|q| q.2).collect(),
            });
        }
        classes.push(Class { rest: charge == 0, sector: charge, cands });
    }
    let xmax_all = m.x[1..].iter().cloned().fold(0.0, f64::max);
    let sector_max: Vec<f64> = (0..4)
        .map(|s| (1..m.x.len()).filter(|&i| m.sector[i] == s).map(|i| m.x[i]).fold(0.0, f64::max))
        .collect();
    let mut num = vec![0i64; 4];
    let mut q = gstar;
    let mut bad = false;
    let mut why = String::new();
    for stage in 0..STAGES {
        let h = q * q * q * gstar;
        if q <= xmax_all {
            bad = true;
            why += &format!(" stage {stage}: q={q:e} <= max x={xmax_all:e};");
        }
        tally.min_q_margin = tally.min_q_margin.min((q - xmax_all) / gstar);
        for (k, cl) in classes.iter().enumerate() {
            let delta = if cl.rest { 4.0 * (h + h * h) } else { h };
            for c in &cl.cands {
                for &nu in &c.nuisance {
                    let r = nu / delta;
                    tally.max_nuisance_ratio = tally.max_nuisance_ratio.max(r);
                    if r > 1.0 + 1e-9 {
                        bad = true;
                        why += &format!(" stage {stage}: class {k} nuisance/allowance={r:e};");
                    }
                }
            }
            let (mnum, inc) = witness(cl, delta);
            tally.incompat += inc;
            if inc > 0 {
                bad = true;
                why += &format!(" stage {stage}: class {k} incompatibilities {inc};");
            }
            num[k] = num[k].max(mnum);
        }
        let y: Vec<f64> = num.iter().map(|&v| (v as f64 / GRID as f64).powi(N)).collect();
        for k in 0..4 {
            let truth = sector_max[classes[k].sector];
            if y[k] > 0.0 {
                let r = if truth > 0.0 { y[k] / truth } else { f64::INFINITY };
                tally.max_weight_ratio = tally.max_weight_ratio.max(r);
                if r > 1.0 + 1e-6 {
                    bad = true;
                    why += &format!(" stage {stage}: class {k} certified y={:e} above sector max {truth:e};", y[k]);
                }
            }
        }
        let s: f64 = y.iter().sum();
        let q2: f64 = y.iter().map(|v| v * v).sum();
        let mm = y.iter().cloned().fold(0.0, f64::max);
        tally.max_s_over_gstar = tally.max_s_over_gstar.max(s / gstar);
        if s >= gstar || (1.0 + s) * (1.0 + s) / (1.0 + q2) > ud {
            bad = true;
            tally.exclusions_true_above += 1;
            why += &format!(" stage {stage}: false exclusion S={s:e};");
        }
        let qn = gstar - s + mm;
        if qn >= q {
            break;
        }
        q = qn;
    }
    if bad {
        tally.violations += 1;
        if *report < 5 {
            *report += 1;
            println!("CANDIDATE d={d} sectors={:?} x={:?}:{why}", m.sector, m.x);
        }
    }
}

fn n25r_control(gstar: f64) {
    // energies 0 (vacuum), 2 (even), 2.5 (odd); odd observable couples the two excited states, plus eps to vacuum
    for &eps in &[0.0, 1e-6, 1e-3] {
        let lam = vec![1.0, (-2.0f64).exp(), (-2.5f64).exp()];
        let x: Vec<f64> = lam.iter().map(|l: &f64| l.powi(N)).collect();
        let m = Model { sector: vec![0, 0, 1], lam, x };
        let mut o = vec![vec![0.0; 3]; 3];
        o[1][2] = 1.0;
        o[2][1] = 1.0;
        o[0][2] = eps;
        o[2][0] = eps;
        let z = m.z();
        let p = m.parts(&o);
        let c: Vec<f64> = p.iter().map(|q| q.0 / z).collect();
        let cand = Candidate { lo: c.clone(), hi: c.clone(), nuisance: p.iter().map(|q| q.2).collect() };
        let class = Class { rest: false, sector: 1, cands: vec![cand] };
        let kappa = 2.0 * (1.0 + m.x[1] + m.x[2]).ln() - (1.0 + m.x[1] * m.x[1] + m.x[2] * m.x[2]).ln();
        for &(label, delta) in &[("zero allowance", 0.0), ("registered allowance g*^4", gstar.powi(4))] {
            let (mnum, inc) = witness(&class, delta);
            let y = (mnum as f64 / GRID as f64).powi(N);
            println!(
                "N25r control eps={eps:e}: true kappa={kappa:e} true odd weight={:e} C(1)={:e} C(2)={:e}; {label}: grid x={:.8} y={y:e} incompat={inc} exclusion(S>=g*)={}",
                m.x[2],
                c[1],
                c[2],
                mnum as f64 / GRID as f64,
                y >= gstar
            );
        }
    }
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let trials: u64 = a.get(1).and_then(|s| s.parse().ok()).unwrap_or(100_000);
    let seed: u64 = a.get(2).and_then(|s| s.parse().ok()).unwrap_or(20261220);
    let mut rng = Rng(seed);
    println!("YM-N28audit check A: n={N} T={T} grid={GRID} stages<={STAGES} trials per seed value={trials} seed={seed}");
    for &(dnum, dden, gnum) in &[(1.0, 45.0, 113.0), (1.0, 80.0, 63.0)] {
        let d = dnum / dden;
        let gstar = gnum / 10000.0;
        let ud = 1.0 + d + d * d / (2.0 * (1.0 - d / 3.0));
        println!("--- d=1/{dden} g*={gstar} U_d={ud:.12}");
        n25r_control(gstar);
        let mut tally = Tally { min_q_margin: f64::INFINITY, ..Default::default() };
        let mut report = 0u32;
        let mut attempts = 0u64;
        while tally.trials < trials {
            attempts += 1;
            run_trial(&mut rng, &mut tally, d, gstar, ud, &mut report);
            if attempts > 50 * trials {
                break;
            }
        }
        println!(
            "legal trials {} (rejected draws {}); max certified/true sector weight {:.9}; max S/g* {:.9}; min (q - max x)/g* {:.9}; max nuisance/allowance {:.9}; incompatibilities {}; false exclusions {}; candidate counterexamples {}",
            tally.trials,
            tally.rejected,
            tally.max_weight_ratio,
            tally.max_s_over_gstar,
            tally.min_q_margin,
            tally.max_nuisance_ratio,
            tally.incompat,
            tally.exclusions_true_above,
            tally.violations
        );
    }
}
