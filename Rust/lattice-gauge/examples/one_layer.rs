//! YM-N16: SU(2) Wilson lattice gauge theory with one time layer, L^3 x 1, by Metropolis with the exact
//! local action, and the one-layer Polyakov loop. Registered design:
//! docs/plans/yang-mills-mass-gap/ledger/evidence/YM-N16/design.md
//!
//! With one time layer each spatial link appears twice in its temporal plaquette
//! U(x,0) U(x,i) U(x+i,0)^dagger U(x,i)^dagger, so the local action is not linear in it and the
//! heat bath of `wilson.rs` does not apply. Here every plaquette that contains the updated link is
//! evaluated with every occurrence of the link replaced.
//!
//! Usage:
//!   one_layer --test                 checks of the geometry and of the local action
//!   one_layer --run OUT [THREADS]    the registered grid; time series in OUT/raw
//!   one_layer --reduce OUT           the registered reduction and the decision

use lattice_gauge::philox::Stream;
use lattice_gauge::su2::{self, Quaternion};
use std::fs;
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::sync::atomic::{AtomicUsize, Ordering};

const LS: [usize; 3] = [8, 12, 16];
const THERM: u32 = 2000;
const MEAS: u32 = 20000;
const HITS: usize = 3;
const BLOCK: usize = 1000;
const WINDOW_LO: f64 = 12.0 / 17.0; // 2 (3 - 1/6)^{-1}, Borgs-Seiler (II.55), beta = 2 J
const WINDOW_HI: f64 = 2.0 * 0.5054620197; // 2 I(3), Borgs-Seiler Corollary III.5

fn betas() -> Vec<f64> {
    (0..25).map(|k| 0.600 + 0.025 * k as f64).collect()
}

struct Lat {
    l: usize,
    n: usize,
    links: Vec<Quaternion>,
    plaq: Vec<[(usize, bool); 4]>,
    temporal: Vec<bool>,
    inc: Vec<Vec<usize>>,
    a0: Vec<f64>,
}

impl Lat {
    fn site(&self, c: [usize; 3]) -> usize {
        c[0] + self.l * (c[1] + self.l * c[2])
    }
    fn coords(&self, s: usize) -> [usize; 3] {
        [s % self.l, (s / self.l) % self.l, s / (self.l * self.l)]
    }
    /// One step forward along mu (0 = time, of length one; 1, 2, 3 = space).
    fn fwd(&self, s: usize, mu: usize) -> usize {
        if mu == 0 {
            return s;
        }
        let mut c = self.coords(s);
        c[mu - 1] = (c[mu - 1] + 1) % self.l;
        self.site(c)
    }
    fn new(l: usize) -> Lat {
        let n = l * l * l;
        let mut lat = Lat { l, n, links: vec![Quaternion::IDENTITY; 4 * n], plaq: Vec::new(), temporal: Vec::new(), inc: vec![Vec::new(); 4 * n], a0: Vec::new() };
        for s in 0..n {
            for mu in 0..4 {
                for nu in mu + 1..4 {
                    let p = [(4 * s + mu, false), (4 * lat.fwd(s, mu) + nu, false), (4 * lat.fwd(s, nu) + mu, true), (4 * s + nu, true)];
                    let idx = lat.plaq.len();
                    lat.plaq.push(p);
                    lat.temporal.push(mu == 0);
                    for &(link, _) in p.iter() {
                        if !lat.inc[link].contains(&idx) {
                            lat.inc[link].push(idx);
                        }
                    }
                }
            }
        }
        lat.a0 = vec![0.0; lat.plaq.len()];
        lat.recompute();
        lat
    }
    fn value(&self, p: usize, link: usize, u: Quaternion) -> f64 {
        let mut q = Quaternion::IDENTITY;
        for &(j, dag) in self.plaq[p].iter() {
            let v = if j == link { u } else { self.links[j] };
            q = q.mul(if dag { v.conj() } else { v });
        }
        q.half_trace()
    }
    fn plaquette_value(&self, p: usize) -> f64 {
        let mut q = Quaternion::IDENTITY;
        for &(j, dag) in self.plaq[p].iter() {
            let v = self.links[j];
            q = q.mul(if dag { v.conj() } else { v });
        }
        q.half_trace()
    }
    fn recompute(&mut self) {
        for p in 0..self.plaq.len() {
            self.a0[p] = self.plaquette_value(p);
        }
    }
    /// The action S = beta sum_p (1 - a0(U_p)), from scratch.
    fn action(&self, beta: f64) -> f64 {
        (0..self.plaq.len()).map(|p| beta * (1.0 - self.plaquette_value(p))).sum()
    }
    /// Change of the action if `link` is replaced by u (exact local action).
    fn delta(&self, beta: f64, link: usize, u: Quaternion) -> f64 {
        self.inc[link].iter().map(|&p| -beta * (self.value(p, link, u) - self.a0[p])).sum()
    }
    fn hot(&mut self, seed: u64) {
        for i in 0..self.links.len() {
            self.links[i] = su2::haar(&mut Stream::new(seed, u32::MAX, i as u32, 0));
        }
        self.recompute();
    }
    /// One Metropolis sweep; returns the number of accepted proposals.
    fn sweep(&mut self, beta: f64, eps: f64, seed: u64, sweep: u32) -> usize {
        let mut accepted = 0;
        for link in 0..self.links.len() {
            let mut st = Stream::new(seed, sweep, link as u32, 0);
            for _ in 0..HITS {
                let theta = eps * (2.0 * st.next_f64_open01() - 1.0);
                let z = 2.0 * st.next_f64_open01() - 1.0;
                let phi = 2.0 * std::f64::consts::PI * st.next_f64_open01();
                let r = (1.0 - z * z).max(0.0).sqrt();
                let s = theta.sin();
                let rot = Quaternion::new(theta.cos(), s * r * phi.cos(), s * r * phi.sin(), s * z);
                let u = rot.mul(self.links[link]).normalized();
                let ds = self.delta(beta, link, u);
                let x = st.next_f64_open01();
                if ds <= 0.0 || x < (-ds).exp() {
                    self.links[link] = u;
                    for k in 0..self.inc[link].len() {
                        let p = self.inc[link][k];
                        self.a0[p] = self.plaquette_value(p);
                    }
                    accepted += 1;
                }
            }
        }
        accepted
    }
    fn measure(&self) -> (f64, f64, f64) {
        let m = (0..self.n).map(|s| self.links[4 * s].half_trace()).sum::<f64>() / self.n as f64;
        let (mut st, mut tt, mut ns, mut nt) = (0.0, 0.0, 0usize, 0usize);
        for p in 0..self.plaq.len() {
            if self.temporal[p] {
                tt += self.a0[p];
                nt += 1;
            } else {
                st += self.a0[p];
                ns += 1;
            }
        }
        (m, st / ns as f64, tt / nt as f64)
    }
}

fn seed_for(l: usize, k: usize) -> u64 {
    0x4E16_0000_0000u64 + 1000 * l as u64 + k as u64
}

fn run_chain(l: usize, k: usize, beta: f64, out: &str) -> String {
    let seed = seed_for(l, k);
    let mut lat = Lat::new(l);
    lat.hot(seed);
    let mut eps = 1.0f64;
    let mut sweep = 0u32;
    let per_sweep = (HITS * lat.links.len()) as f64;
    // Thermalization, with eps adapted every 100 sweeps toward acceptance 1/2.
    let mut acc_window = 0usize;
    for t in 0..THERM {
        acc_window += lat.sweep(beta, eps, seed, sweep);
        sweep += 1;
        if (t + 1) % 100 == 0 {
            let acc = acc_window as f64 / (100.0 * per_sweep);
            eps = (eps * (acc / 0.5).clamp(0.5, 2.0)).min(std::f64::consts::PI);
            acc_window = 0;
            lat.recompute();
        }
    }
    let path = format!("{}/raw/L{:02}_b{:04}.txt", out, l, (beta * 1000.0).round() as i64);
    let mut w = BufWriter::new(fs::File::create(&path).expect("create raw file"));
    writeln!(w, "# L {} beta {:.3} seed {} eps {:.6} hits {} therm {} meas {}", l, beta, seed, eps, HITS, THERM, MEAS).unwrap();
    let mut acc_total = 0usize;
    for t in 0..MEAS {
        acc_total += lat.sweep(beta, eps, seed, sweep);
        sweep += 1;
        if (t + 1) % 1000 == 0 {
            lat.recompute();
        }
        let (m, s, tp) = lat.measure();
        writeln!(w, "{:.12e} {:.12e} {:.12e}", m, s, tp).unwrap();
    }
    let acc = acc_total as f64 / (MEAS as f64 * per_sweep);
    writeln!(w, "# acceptance {:.6}", acc).unwrap();
    format!("L {:2} beta {:.3} eps {:.4} acceptance {:.4}", l, beta, eps, acc)
}

fn bessel_i(n: u32, x: f64) -> f64 {
    let mut term = (x / 2.0).powi(n as i32);
    for j in 1..=n {
        term /= j as f64;
    }
    let mut sum = term;
    for k in 1..60u32 {
        term *= (x / 2.0) * (x / 2.0) / (k as f64 * (k + n) as f64);
        sum += term;
    }
    sum
}

struct Chain {
    blocks: Vec<[f64; 5]>, // per block: <|M|>, <M^2>, <M^4>, <a_s>, <a_t>
    acceptance: f64,
}

fn read_chain(path: &str) -> Chain {
    let f = BufReader::new(fs::File::open(path).expect("open raw file"));
    let mut rows: Vec<[f64; 3]> = Vec::new();
    let mut acceptance = f64::NAN;
    for line in f.lines() {
        let line = line.unwrap();
        if let Some(rest) = line.strip_prefix("# acceptance ") {
            acceptance = rest.trim().parse().unwrap();
            continue;
        }
        if line.starts_with('#') {
            continue;
        }
        let v: Vec<f64> = line.split_whitespace().map(|x| x.parse().unwrap()).collect();
        rows.push([v[0], v[1], v[2]]);
    }
    assert_eq!(rows.len(), MEAS as usize, "{}: wrong number of rows", path);
    let blocks = rows
        .chunks(BLOCK)
        .map(|c| {
            let n = c.len() as f64;
            let mut b = [0.0; 5];
            for r in c {
                b[0] += r[0].abs();
                b[1] += r[0] * r[0];
                b[2] += r[0].powi(4);
                b[3] += r[1];
                b[4] += r[2];
            }
            for x in b.iter_mut() {
                *x /= n;
            }
            b
        })
        .collect();
    Chain { blocks, acceptance }
}

/// Means over blocks, leaving out block `skip` (None: all blocks).
fn means(c: &Chain, skip: Option<usize>) -> [f64; 5] {
    let mut s = [0.0; 5];
    let mut n = 0.0;
    for (i, b) in c.blocks.iter().enumerate() {
        if Some(i) == skip {
            continue;
        }
        for j in 0..5 {
            s[j] += b[j];
        }
        n += 1.0;
    }
    for x in s.iter_mut() {
        *x /= n;
    }
    s
}

fn binder(m: &[f64; 5]) -> f64 {
    1.0 - m[2] / (3.0 * m[1] * m[1])
}

fn chi(m: &[f64; 5], l: usize) -> f64 {
    (l * l * l) as f64 * (m[1] - m[0] * m[0])
}

/// Jackknife: value on all blocks and error from the leave-one-out values.
fn jack(full: f64, loo: &[f64]) -> (f64, f64) {
    let n = loo.len() as f64;
    let mean = loo.iter().sum::<f64>() / n;
    let var = loo.iter().map(|x| (x - mean) * (x - mean)).sum::<f64>() * (n - 1.0) / n;
    (full, var.sqrt())
}

/// Registered crossing: zero of the linear interpolation of D = U4(L2) - U4(L1) between consecutive
/// grid points where D goes from negative to positive; all candidates returned.
fn crossings(bs: &[f64], d: &[f64]) -> Vec<f64> {
    let mut out = Vec::new();
    for k in 0..bs.len() - 1 {
        if d[k] < 0.0 && d[k + 1] >= 0.0 {
            out.push(bs[k] + (bs[k + 1] - bs[k]) * (-d[k]) / (d[k + 1] - d[k]));
        }
    }
    out
}

fn reduce(out: &str) {
    let bs = betas();
    let nb = (MEAS as usize) / BLOCK;
    let mut chains: Vec<Vec<Chain>> = Vec::new();
    for &l in LS.iter() {
        chains.push(bs.iter().map(|&b| read_chain(&format!("{}/raw/L{:02}_b{:04}.txt", out, l, (b * 1000.0).round() as i64))).collect());
    }
    println!("# YM-N16 reduction: {} blocks of {} sweeps per chain; jackknife errors", nb, BLOCK);
    println!("# L  beta   acc     <|M|>              U4                 chi                a_spatial   a_temporal");
    let mut u4 = vec![vec![0.0; bs.len()]; LS.len()];
    let mut u4_loo = vec![vec![vec![0.0; nb]; bs.len()]; LS.len()];
    let mut chis = vec![vec![0.0; bs.len()]; LS.len()];
    for (li, &l) in LS.iter().enumerate() {
        for (k, &b) in bs.iter().enumerate() {
            let c = &chains[li][k];
            let full = means(c, None);
            let loo: Vec<[f64; 5]> = (0..nb).map(|i| means(c, Some(i))).collect();
            let (am, em) = jack(full[0], &loo.iter().map(|m| m[0]).collect::<Vec<_>>());
            let (bu, eu) = jack(binder(&full), &loo.iter().map(binder).collect::<Vec<_>>());
            let (cx, ec) = jack(chi(&full, l), &loo.iter().map(|m| chi(m, l)).collect::<Vec<_>>());
            u4[li][k] = bu;
            chis[li][k] = cx;
            for i in 0..nb {
                u4_loo[li][k][i] = binder(&loo[i]);
            }
            println!(
                "{:2}  {:.3}  {:.4}  {:.5} ± {:.5}  {:+.5} ± {:.5}  {:9.4} ± {:7.4}  {:.6}  {:.6}",
                l, b, c.acceptance, am, em, bu, eu, cx, ec, full[3], full[4]
            );
        }
    }
    // Sanity checks.
    let r = bessel_i(2, 0.6) / bessel_i(1, 0.6);
    let mut s1 = true;
    for li in 0..LS.len() {
        let m = means(&chains[li][0], None);
        let ok = (m[3] - r).abs() < 0.01 && (m[4] - r).abs() < 0.01;
        s1 &= ok;
        println!("S1 L {:2}: a_spatial {:.6} a_temporal {:.6} against I2/I1(0.6) = {:.6}: {}", LS[li], m[3], m[4], r, if ok { "ok" } else { "FAIL" });
    }
    let last = bs.len() - 1;
    let s2 = u4[2][0] < 0.2;
    let s3 = u4[2][last] > 0.6;
    println!("S2 U4(16, 0.600) = {:.5} < 0.2: {}", u4[2][0], if s2 { "ok" } else { "FAIL" });
    println!("S3 U4(16, 1.200) = {:.5} > 0.6: {}", u4[2][last], if s3 { "ok" } else { "FAIL" });
    // Crossings.
    let mut c_ok = true;
    for &(a, b) in [(0usize, 1usize), (1, 2)].iter() {
        let d: Vec<f64> = (0..bs.len()).map(|k| u4[b][k] - u4[a][k]).collect();
        let cands = crossings(&bs, &d);
        let kmax = (0..bs.len()).max_by(|&i, &j| chis[b][i].partial_cmp(&chis[b][j]).unwrap()).unwrap();
        let chosen = cands.iter().cloned().min_by(|x, y| (x - bs[kmax]).abs().partial_cmp(&(y - bs[kmax]).abs()).unwrap());
        match chosen {
            None => {
                c_ok = false;
                println!("crossing ({}, {}): none found: FAIL", LS[a], LS[b]);
            }
            Some(x) => {
                let loo: Vec<f64> = (0..nb)
                    .map(|i| {
                        let di: Vec<f64> = (0..bs.len()).map(|k| u4_loo[b][k][i] - u4_loo[a][k][i]).collect();
                        let ci = crossings(&bs, &di);
                        ci.iter().cloned().min_by(|p, q| (p - x).abs().partial_cmp(&(q - x).abs()).unwrap()).unwrap_or(f64::NAN)
                    })
                    .collect();
                let (v, e) = jack(x, &loo);
                let inside = v >= WINDOW_LO && v <= WINDOW_HI;
                c_ok &= inside;
                println!(
                    "crossing ({}, {}): beta_x = {:.4} ± {:.4} (candidates {:?}; chi({}) largest at beta {:.3}); window [{:.5}, {:.5}]: {}",
                    LS[a], LS[b], v, e, cands.iter().map(|c| (c * 10000.0).round() / 10000.0).collect::<Vec<_>>(), LS[b], bs[kmax], WINDOW_LO, WINDOW_HI,
                    if inside { "inside" } else { "OUTSIDE" }
                );
            }
        }
    }
    for li in 0..LS.len() {
        let kmax = (0..bs.len()).max_by(|&i, &j| chis[li][i].partial_cmp(&chis[li][j]).unwrap()).unwrap();
        println!("chi max L {:2}: {:.3} at beta {:.3}", LS[li], chis[li][kmax], bs[kmax]);
    }
    let pass = c_ok && s1 && s2 && s3;
    println!("DECISION: {}", if pass { "PASS" } else { "FAIL" });
}

fn self_test() {
    let mut fails = 0;
    for &l in [2usize, 3].iter() {
        let mut lat = Lat::new(l);
        let np = lat.plaq.len();
        let (mut five, mut six) = (0, 0);
        for link in 0..lat.links.len() {
            match lat.inc[link].len() {
                5 => five += 1,
                6 => six += 1,
                _ => {}
            }
        }
        println!("L {}: plaquettes {} (6 L^3 = {}); links in 5 distinct plaquettes {} (spatial, expected {}); in 6: {} (temporal, expected {})", l, np, 6 * lat.n, five, 3 * lat.n, six, lat.n);
        if np != 6 * lat.n || five != 3 * lat.n || six != lat.n {
            fails += 1;
        }
        lat.hot(12345 + l as u64);
        let beta = 0.9;
        let mut worst = 0.0f64;
        for t in 0..200u32 {
            let link = (t as usize * 7919) % lat.links.len();
            let mut st = Stream::new(999, t, link as u32, 0);
            let u = su2::haar(&mut st);
            let before = lat.action(beta);
            let ds = lat.delta(beta, link, u);
            let old = lat.links[link];
            lat.links[link] = u;
            let after = lat.action(beta);
            lat.links[link] = old;
            worst = worst.max((after - before - ds).abs());
        }
        println!("L {}: largest |local dS - global dS| over 200 proposals: {:.3e}", l, worst);
        if worst > 1e-9 {
            fails += 1;
        }
    }
    println!("self-test: {}", if fails == 0 { "PASS" } else { "FAIL" });
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    match args.get(1).map(|s| s.as_str()) {
        Some("--test") => self_test(),
        Some("--run") => {
            let out = args.get(2).expect("output folder").clone();
            let threads: usize = args.get(3).map(|s| s.parse().unwrap()).unwrap_or(8);
            fs::create_dir_all(format!("{}/raw", out)).unwrap();
            let bs = betas();
            let mut jobs: Vec<(usize, usize, f64)> = Vec::new();
            for &l in LS.iter().rev() {
                for (k, &b) in bs.iter().enumerate() {
                    jobs.push((l, k, b));
                }
            }
            let next = AtomicUsize::new(0);
            std::thread::scope(|s| {
                for _ in 0..threads {
                    s.spawn(|| loop {
                        let i = next.fetch_add(1, Ordering::SeqCst);
                        if i >= jobs.len() {
                            break;
                        }
                        let (l, k, b) = jobs[i];
                        let line = run_chain(l, k, b, &out);
                        println!("{}", line);
                    });
                }
            });
            println!("ALL CHAINS DONE");
        }
        Some("--reduce") => reduce(args.get(2).expect("output folder")),
        _ => eprintln!("usage: one_layer --test | --run OUT [THREADS] | --reduce OUT"),
    }
}
