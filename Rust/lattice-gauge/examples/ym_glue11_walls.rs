//! YM-GLUE11: SU(2) Wilson links in a box with pinned links (walls, separators), for the three
//! simulations registered in `ledger/evidence/YM-GLUE11/registration.md` of the Yang-Mills plan.
//!
//!   validate [iters]               V1 (mean plaquette against the `wilson` module) and V2 (beta = 0)
//!   pilot <mode args>              timing only: seconds per iteration, no observable printed
//!   cross box <s> <side> <iters>   simulation 1, box form; side = source | separator
//!   cross per <h> <side> <iters>   simulation 1, periodic form with lateral period 8
//!   cost <s> <iters> <chains> [d]  simulation 2 (d = s, the default) and 2b (d = s + 1)
//!   wall <T|F> <beta> <L> <h> <iters> <chains>   simulation 3
//!
//! Action: beta * sum over plaquettes with at least one free link of c_p * (half trace), c_p = 1
//! except on the plaquettes whose coupling is integrated over in simulation 1. One iteration is a
//! heat-bath sweep followed by an over-relaxation sweep over the free links in a fixed order.
//! Run with `nice -n 19`; at most four threads are started.

use lattice_gauge::philox::Stream;
use lattice_gauge::stats;
use lattice_gauge::su2::{self, Quaternion};
use lattice_gauge::wilson;
use std::collections::VecDeque;
use std::sync::Mutex;
use std::time::Instant;

const PLANES: [(usize, usize); 6] = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)];
const BETA_STAR: f64 = 2.3898;
const SEED: u64 = 2026_1224;
const MAX_THREADS: usize = 4;
// Six-point Gauss-Legendre rule on [-1, 1].
const GL_X: [f64; 6] = [-0.932_469_514_203_152_1, -0.661_209_386_466_264_5, -0.238_619_186_083_196_9, 0.238_619_186_083_196_9, 0.661_209_386_466_264_5, 0.932_469_514_203_152_1];
const GL_W: [f64; 6] = [0.171_324_492_379_170_4, 0.360_761_573_048_138_6, 0.467_913_934_572_691_0, 0.467_913_934_572_691_0, 0.360_761_573_048_138_6, 0.171_324_492_379_170_4];

#[derive(Clone, Copy)]
struct Entry {
    pl: u32,
    l: [u32; 3],
    inv: [bool; 3],
    dagger: bool,
}

struct Box4 {
    dims: [usize; 4],
    periodic: [bool; 4],
    links: Vec<Quaternion>,
    free: Vec<bool>,
    /// Coupling multiplier of each plaquette (6 per site); 0 when the plaquette is not in the action.
    pc: Vec<f64>,
    /// Link indices of each existing plaquette in the order U1 U2 U3^-1 U4^-1.
    plaq_links: Vec<Option<[u32; 4]>>,
    table: Vec<Vec<Entry>>,
    free_list: Vec<u32>,
    beta: f64,
    seed: u64,
    replica: u32,
    sweep: u32,
}

impl Box4 {
    fn new(dims: [usize; 4], periodic: [bool; 4], beta: f64, seed: u64, replica: u32) -> Box4 {
        let nsites: usize = dims.iter().product();
        let mut b = Box4 {
            dims,
            periodic,
            links: vec![Quaternion::IDENTITY; 4 * nsites],
            free: vec![false; 4 * nsites],
            pc: vec![0.0; 6 * nsites],
            plaq_links: vec![None; 6 * nsites],
            table: vec![Vec::new(); 4 * nsites],
            free_list: Vec::new(),
            beta,
            seed,
            replica,
            sweep: 0,
        };
        for site in 0..nsites {
            let x = b.coords(site);
            for (plane, &(mu, nu)) in PLANES.iter().enumerate() {
                let (Some(xm), Some(xn)) = (b.step(x, mu), b.step(x, nu)) else { continue };
                // U_mu(x) U_nu(x+mu) U_mu(x+nu)^-1 U_nu(x)^-1
                let e: [(u32, bool); 4] = [
                    ((4 * site + mu) as u32, false),
                    ((4 * b.site(xm) + nu) as u32, false),
                    ((4 * b.site(xn) + mu) as u32, true),
                    ((4 * site + nu) as u32, true),
                ];
                let pl = (6 * site + plane) as u32;
                b.plaq_links[pl as usize] = Some([e[0].0, e[1].0, e[2].0, e[3].0]);
                for i in 0..4 {
                    let r = [e[(i + 1) % 4], e[(i + 2) % 4], e[(i + 3) % 4]];
                    b.table[e[i].0 as usize].push(Entry { pl, l: [r[0].0, r[1].0, r[2].0], inv: [r[0].1, r[1].1, r[2].1], dagger: e[i].1 });
                }
            }
        }
        b
    }

    fn site(&self, x: [usize; 4]) -> usize {
        ((x[0] * self.dims[1] + x[1]) * self.dims[2] + x[2]) * self.dims[3] + x[3]
    }

    fn coords(&self, site: usize) -> [usize; 4] {
        let d = self.dims;
        [site / (d[1] * d[2] * d[3]), (site / (d[2] * d[3])) % d[1], (site / d[3]) % d[2], site % d[3]]
    }

    fn step(&self, mut x: [usize; 4], mu: usize) -> Option<[usize; 4]> {
        if x[mu] + 1 < self.dims[mu] {
            x[mu] += 1;
            Some(x)
        } else if self.periodic[mu] {
            x[mu] = 0;
            Some(x)
        } else {
            None
        }
    }

    fn link_id(&self, x: [usize; 4], mu: usize) -> usize {
        4 * self.site(x) + mu
    }

    /// Fix the action (plaquettes with a free link) and the update list after `free` is set.
    fn finalize(&mut self) {
        for pl in 0..self.pc.len() {
            self.pc[pl] = match self.plaq_links[pl] {
                Some(ls) if ls.iter().any(|l| self.free[*l as usize]) => 1.0,
                _ => 0.0,
            };
        }
        self.free_list = (0..self.links.len()).filter(|l| self.free[*l] && !self.table[*l].is_empty()).map(|l| l as u32).collect();
    }

    fn element(&self, l: u32, inv: bool) -> Quaternion {
        let u = self.links[l as usize];
        if inv {
            u.conj()
        } else {
            u
        }
    }

    /// W with (local action) = beta * half trace(U W).
    fn staple(&self, link: usize) -> Quaternion {
        let mut w = Quaternion::ZERO;
        for e in &self.table[link] {
            let c = self.pc[e.pl as usize];
            if c == 0.0 {
                continue;
            }
            let r = self.element(e.l[0], e.inv[0]).mul(self.element(e.l[1], e.inv[1])).mul(self.element(e.l[2], e.inv[2]));
            w = w.add(if e.dagger { r.conj() } else { r }.scale(c));
        }
        w
    }

    fn plaq(&self, pl: usize) -> f64 {
        let ls = self.plaq_links[pl].expect("plaquette exists");
        self.links[ls[0] as usize].mul(self.links[ls[1] as usize]).mul(self.links[ls[2] as usize].conj()).mul(self.links[ls[3] as usize].conj()).half_trace()
    }

    fn iterate_at(&mut self, beta: f64) {
        for i in 0..self.free_list.len() {
            let l = self.free_list[i] as usize;
            let w = self.staple(l);
            self.links[l] = su2::heat_bath(w, beta, &mut Stream::new(self.seed, self.sweep, l as u32, self.replica));
        }
        self.sweep = self.sweep.wrapping_add(1);
        for i in 0..self.free_list.len() {
            let l = self.free_list[i] as usize;
            let w = self.staple(l);
            self.links[l] = su2::overrelax(self.links[l], w);
        }
        if self.sweep % 64 == 0 {
            for i in 0..self.free_list.len() {
                let l = self.free_list[i] as usize;
                self.links[l] = self.links[l].normalized();
            }
        }
    }

    fn iterate(&mut self) {
        self.iterate_at(self.beta);
    }

    fn hot_start(&mut self) {
        for i in 0..self.free_list.len() {
            let l = self.free_list[i] as usize;
            self.links[l] = su2::haar(&mut Stream::new(self.seed, u32::MAX, l as u32, self.replica));
        }
    }

    /// Mean of the plaquettes of the action, and mean of their squares.
    fn action_plaquette_moments(&self) -> (f64, f64) {
        let (mut s1, mut s2, mut n) = (0.0, 0.0, 0usize);
        for pl in 0..self.pc.len() {
            if self.pc[pl] != 0.0 {
                let p = self.plaq(pl);
                s1 += p;
                s2 += p * p;
                n += 1;
            }
        }
        (s1 / n as f64, s2 / n as f64)
    }
}

fn run_parallel<T: Send>(jobs: Vec<Box<dyn FnOnce() -> T + Send>>) -> Vec<T> {
    let n = jobs.len();
    let queue: Mutex<VecDeque<(usize, Box<dyn FnOnce() -> T + Send>)>> = Mutex::new(jobs.into_iter().enumerate().collect());
    let results: Mutex<Vec<Option<T>>> = Mutex::new((0..n).map(|_| None).collect());
    std::thread::scope(|scope| {
        for _ in 0..MAX_THREADS.min(n) {
            scope.spawn(|| loop {
                let job = queue.lock().unwrap().pop_front();
                let Some((i, f)) = job else { break };
                let r = f();
                results.lock().unwrap()[i] = Some(r);
            });
        }
    });
    results.into_inner().unwrap().into_iter().map(|r| r.unwrap()).collect()
}

fn mean_err(x: &[f64]) -> (f64, f64) {
    let blocks = 20usize;
    let size = (x.len() / blocks).max(1);
    stats::mean_and_standard_error(&stats::block_means(x, size))
}

// Signs with flux -1 through every plaquette of a three-dimensional layer: direction 1, 2, 3 at (a, b, c).
fn eta(dir: usize, a: usize, b: usize) -> f64 {
    match dir {
        1 => 1.0,
        2 => if a % 2 == 0 { 1.0 } else { -1.0 },
        _ => if (a + b) % 2 == 0 { 1.0 } else { -1.0 },
    }
}

// The same in four dimensions: zeta_mu = (-1)^(x_0 + ... + x_(mu-1)).
fn zeta(mu: usize, x: [usize; 4]) -> f64 {
    if x[..mu].iter().sum::<usize>() % 2 == 0 {
        1.0
    } else {
        -1.0
    }
}

fn sign_link(s: f64) -> Quaternion {
    Quaternion::new(s, 0.0, 0.0, 0.0)
}

// ------------------------------------------------------------------ validation

fn validate(iters: usize) {
    println!("V1. Periodic 6^4, beta = {BETA_STAR}, no pins: mean plaquette, new program against the wilson module ({iters} iterations per chain, 4 chains)");
    let therm = 300usize;
    let jobs: Vec<Box<dyn FnOnce() -> (Vec<f64>, Vec<f64>) + Send>> = (0..4u32)
        .map(|replica| {
            Box::new(move || {
                let mut b = Box4::new([6, 6, 6, 6], [true; 4], BETA_STAR, SEED + 1, replica);
                b.free.iter_mut().for_each(|f| *f = true);
                b.finalize();
                b.hot_start();
                let mut mine = Vec::new();
                for i in 0..therm + iters {
                    b.iterate();
                    if i >= therm {
                        mine.push(b.action_plaquette_moments().0);
                    }
                }
                let mut reference = wilson::Lattice::hot(&[6, 6, 6, 6], BETA_STAR, SEED + 2, replica).unwrap();
                reference.threads = 1;
                let mut theirs = Vec::new();
                for i in 0..therm + iters {
                    reference.update(1);
                    if i >= therm {
                        theirs.push(reference.plaquette());
                    }
                }
                (mine, theirs)
            }) as Box<dyn FnOnce() -> (Vec<f64>, Vec<f64>) + Send>
        })
        .collect();
    let out = run_parallel(jobs);
    let mine: Vec<f64> = out.iter().flat_map(|o| o.0.clone()).collect();
    let theirs: Vec<f64> = out.iter().flat_map(|o| o.1.clone()).collect();
    let (m1, e1) = mean_err(&mine);
    let (m2, e2) = mean_err(&theirs);
    let z = (m1 - m2) / (e1 * e1 + e2 * e2).sqrt();
    println!("    new program  {:.6} +- {:.6}", m1, e1);
    println!("    wilson module {:.6} +- {:.6}", m2, e2);
    println!("    difference {:+.2} standard errors: {}", z, if z.abs() <= 3.0 { "PASS" } else { "FAIL" });

    println!("V2. beta = 0, box of 4 x 6^3 with a pinned wall: plaquettes of the action");
    let mut b = Box4::new([4, 6, 6, 6], [false, true, true, true], 0.0, SEED + 3, 0);
    for site in 0..b.links.len() / 4 {
        let x = b.coords(site);
        for mu in 0..4 {
            b.free[4 * site + mu] = x[0] >= 1;
        }
    }
    b.finalize();
    b.hot_start();
    let (mut s1, mut s2) = (Vec::new(), Vec::new());
    for _ in 0..400 {
        b.iterate();
        let (a, c) = b.action_plaquette_moments();
        s1.push(a);
        s2.push(c);
    }
    let (m1, e1) = mean_err(&s1);
    let (m2, e2) = mean_err(&s2);
    let ok = (m1 / e1).abs() <= 3.0 && ((m2 - 0.25) / e2).abs() <= 3.0;
    println!("    mean {:+.6} +- {:.6} (expected 0); mean square {:.6} +- {:.6} (expected .25): {}", m1, e1, m2, e2, if ok { "PASS" } else { "FAIL" });
}

// ------------------------------------------------------------------ simulation 1

#[derive(Clone, Copy, PartialEq)]
enum Side {
    Source,
    Separator,
}

#[derive(Clone, Copy)]
enum Form {
    BoxForm { s: usize },
    Periodic { h: usize, l: usize },
}

/// Builds the pinned box of simulation 1. Returns the lattice and the plaquettes whose coupling is
/// (2 tau - 1); the designated links keep the value 1.
fn build_cross(form: Form, side: Side, tau: f64, other_frustrated: bool, replica: u32) -> (Box4, Vec<u32>) {
    let (dims, periodic, ktop, lo, hi, fp_lo, fp_hi) = match form {
        Form::BoxForm { s } => ([s + 1, 3 * s, 3 * s, 3 * s], [false; 4], s, 1usize, 3 * s - 2, s, 2 * s - 1),
        Form::Periodic { h, l } => ([h + 1, l, l, l], [false, true, true, true], h, 0usize, l - 1, 0usize, l - 1),
    };
    let mut b = Box4::new(dims, periodic, BETA_STAR, SEED + 10, replica);
    let nsites = b.links.len() / 4;
    let mut designated = vec![false; 4 * nsites];
    for site in 0..nsites {
        let x = b.coords(site);
        let interior = x[0] >= 1 && x[0] < ktop && (1..4).all(|j| x[j] >= lo && x[j] <= hi);
        let footprint = (1..4).all(|j| x[j] >= fp_lo && x[j] <= fp_hi);
        for mu in 0..4 {
            let id = 4 * site + mu;
            b.free[id] = interior;
            if mu == 0 {
                continue;
            }
            let frustrated_sign = eta(mu, x[1], x[2]) < 0.0;
            let on_source = x[0] == 0 && footprint && frustrated_sign;
            let on_separator = x[0] == ktop && frustrated_sign;
            match side {
                Side::Source => {
                    designated[id] = on_source;
                    if on_separator && other_frustrated {
                        b.links[id] = sign_link(-1.0);
                    }
                }
                Side::Separator => {
                    designated[id] = on_separator;
                    if on_source && other_frustrated {
                        b.links[id] = sign_link(-1.0);
                    }
                }
            }
        }
    }
    b.finalize();
    let mut special = Vec::new();
    for id in 0..4 * nsites {
        if !designated[id] {
            continue;
        }
        for e in &b.table[id] {
            if b.pc[e.pl as usize] == 0.0 {
                continue;
            }
            assert!(e.l.iter().all(|l| !designated[*l as usize]), "a plaquette of the action contains two designated links");
            special.push(e.pl);
        }
    }
    let before = special.len();
    special.sort_unstable();
    special.dedup();
    assert!(before == special.len());
    for pl in &special {
        b.pc[*pl as usize] = 2.0 * tau - 1.0;
    }
    b.hot_start();
    (b, special)
}

fn cross(form: Form, side: Side, iters: usize) {
    let therm = iters / 10 + 200;
    let label = match form {
        Form::BoxForm { s } => format!("box form, s = {s}"),
        Form::Periodic { h, l } => format!("periodic form, h = {h}, lateral period {l}"),
    };
    let side_name = if side == Side::Source { "coupling of the source plaquettes integrated; separator T against F" } else { "coupling of the separator plaquettes integrated; source T against F" };
    println!("Simulation 1, {label}; {side_name}");
    println!("  beta = {BETA_STAR}, {therm} + {iters} iterations per run, 12 runs");
    let start = Instant::now();
    let mut jobs: Vec<Box<dyn FnOnce() -> (usize, Vec<f64>) + Send>> = Vec::new();
    for node in 0..6 {
        for frustrated in [false, true] {
            let tau = 0.5 * (1.0 + GL_X[node]);
            let replica = (2 * node + frustrated as usize) as u32 + if side == Side::Source { 0 } else { 100 };
            jobs.push(Box::new(move || {
                let (mut b, special) = build_cross(form, side, tau, frustrated, replica);
                let mut series = Vec::with_capacity(iters);
                for i in 0..therm + iters {
                    b.iterate();
                    if i >= therm {
                        series.push(special.iter().map(|pl| b.plaq(*pl as usize)).sum::<f64>());
                    }
                }
                (special.len(), series)
            }));
        }
    }
    let out = run_parallel(jobs);
    let (mut delta, mut var) = (0.0, 0.0);
    println!("  number of integrated plaquettes: {}", out[0].0);
    println!("  tau        <A> other side T      <A> other side F      difference      tau_int (T, F)");
    for node in 0..6 {
        let tau = 0.5 * (1.0 + GL_X[node]);
        let (mt, et) = mean_err(&out[2 * node].1);
        let (mf, ef) = mean_err(&out[2 * node + 1].1);
        let w = 0.5 * GL_W[node];
        delta += w * (mt - mf);
        var += w * w * (et * et + ef * ef);
        println!("  {:.5}  {:>10.5} +- {:.5}  {:>10.5} +- {:.5}  {:>+9.5} +- {:.5}   {:.1}, {:.1}", tau, mt, et, mf, ef, mt - mf, (et * et + ef * ef).sqrt(), stats::tau_int(&out[2 * node].1, 6.0), stats::tau_int(&out[2 * node + 1].1, 6.0));
    }
    let d = 2.0 * BETA_STAR * delta;
    let e = 2.0 * BETA_STAR * var.sqrt();
    println!("  Delta_TF = {:+.5} +- {:.5}   (|Delta| - 3 sigma = {:+.5}; threshold .0738)", d, e, d.abs() - 3.0 * e);
    if let Form::Periodic { l, .. } = form {
        println!("  per wall site: phi = {:+.6} +- {:.6}", d / (l * l * l) as f64, e / (l * l * l) as f64);
    }
    println!("  wall time {:.0} s", start.elapsed().as_secs_f64());
}

// ------------------------------------------------------------------ simulation 2

/// Open box of (s + 2 d)^4 sites with the outermost site layer pinned; the source cell of side s
/// is at distance d from the pinned layer. d = s is simulation 2, d = s + 1 simulation 2b.
fn build_cost(s: usize, d: usize, frustrated: bool, replica: u32) -> (Box4, Vec<u32>, Vec<u32>) {
    let n = s + 2 * d;
    let mut b = Box4::new([n; 4], [false; 4], BETA_STAR, SEED + 20, replica);
    let nsites = n * n * n * n;
    for site in 0..nsites {
        let x = b.coords(site);
        let interior = x.iter().all(|c| *c >= 1 && *c <= n - 2);
        for mu in 0..4 {
            b.free[4 * site + mu] = interior;
            if !interior && frustrated {
                b.links[4 * site + mu] = sign_link(zeta(mu, x));
            }
        }
    }
    b.finalize();
    // Plaquettes whose four links are anchored in the source cell; second list: an anchor on its outer layer.
    let in_cell = |x: [usize; 4]| x.iter().all(|c| *c >= d && *c <= d + s - 1);
    let on_layer = |x: [usize; 4]| x.iter().any(|c| *c == d || *c == d + s - 1);
    let (mut all, mut surface) = (Vec::new(), Vec::new());
    for site in 0..nsites {
        let x = b.coords(site);
        for (plane, &(mu, nu)) in PLANES.iter().enumerate() {
            let (Some(xm), Some(xn)) = (b.step(x, mu), b.step(x, nu)) else { continue };
            if in_cell(x) && in_cell(xm) && in_cell(xn) {
                all.push((6 * site + plane) as u32);
                if on_layer(x) || on_layer(xm) || on_layer(xn) {
                    surface.push((6 * site + plane) as u32);
                }
            }
        }
    }
    b.hot_start();
    (b, all, surface)
}

fn cost(s: usize, iters: usize, chains: usize, d: usize) {
    let therm = iters / 10 + 200;
    println!("Simulation {}, empty mask, s = {s}: box of {}^4 sites, pinned layer at distance {d} from the source cell, beta = {BETA_STAR}", if d == s { "2" } else { "2b" }, s + 2 * d);
    println!("  {chains} chains per separator input, {therm} + {iters} iterations each");
    let start = Instant::now();
    let mut jobs: Vec<Box<dyn FnOnce() -> (usize, usize, Vec<f64>, Vec<f64>) + Send>> = Vec::new();
    for frustrated in [false, true] {
        for chain in 0..chains {
            let replica = (chain + if frustrated { 1000 } else { 0 }) as u32;
            jobs.push(Box::new(move || {
                let (mut b, all, surface) = build_cost(s, d, frustrated, replica);
                let (mut s1, mut s2) = (Vec::with_capacity(iters), Vec::with_capacity(iters));
                for i in 0..therm + iters {
                    b.iterate();
                    if i >= therm {
                        s1.push(all.iter().map(|pl| b.plaq(*pl as usize)).sum::<f64>());
                        s2.push(surface.iter().map(|pl| b.plaq(*pl as usize)).sum::<f64>());
                    }
                }
                (all.len(), surface.len(), s1, s2)
            }));
        }
    }
    let out = run_parallel(jobs);
    println!("  plaquettes inside the source cell: {}; with an anchor on its outer layer: {}", out[0].0, out[0].1);
    let mut best = (0.0f64, 0.0f64);
    for (name, pick) in [("phi_1 (all plaquettes of the cell)", 0usize), ("phi_2 (outer layer of the cell)", 1usize)] {
        let series = |frustrated: bool| -> Vec<f64> {
            let range = if frustrated { chains..2 * chains } else { 0..chains };
            out[range].iter().flat_map(|o| if pick == 0 { o.2.clone() } else { o.3.clone() }).collect()
        };
        let (t, f) = (series(false), series(true));
        let t2: Vec<f64> = t.iter().map(|v| v * v).collect();
        let f2: Vec<f64> = f.iter().map(|v| v * v).collect();
        let q = |m: &[f64]| (m[0] - m[2]).powi(2) / (2.0 * ((m[1] - m[0] * m[0]) + (m[3] - m[2] * m[2])));
        let (value, error) = stats::jackknife(&[t.as_slice(), t2.as_slice(), f.as_slice(), f2.as_slice()], 20, q);
        let (mt, et) = mean_err(&t);
        let (mf, ef) = mean_err(&f);
        let vt = stats::mean(&t2) - mt * mt;
        let vf = stats::mean(&f2) - mf * mf;
        println!("  {name}: mean T {:.4} +- {:.4}, mean F {:.4} +- {:.4}, variances {:.4}, {:.4}, tau_int {:.1}, {:.1}", mt, et, mf, ef, vt, vf, stats::tau_int(&t, 6.0), stats::tau_int(&f, 6.0));
        println!("      q_lb = {:.6} +- {:.6}   (q_lb - 3 sigma = {:+.6}; threshold 1/79 = {:.6})", value, error, value - 3.0 * error, 1.0 / 79.0);
        if value > best.0 {
            best = (value, error);
        }
    }
    println!("  larger of the two: q_lb = {:.6} +- {:.6}", best.0, best.1);
    println!("  wall time {:.0} s", start.elapsed().as_secs_f64());
}

// ------------------------------------------------------------------ simulation 3

struct WallSeries {
    phi0: Vec<f64>,
    phik: Vec<f64>,
    sing_k: Vec<f64>,
    class_e: Vec<[f64; 24]>,
    layer: Vec<Vec<f64>>, // per measurement: lateral plaquette of layers 1..h, then gaps 0..h-1
}

fn build_wall(frustrated: bool, beta: f64, l: usize, h: usize, replica: u32) -> Box4 {
    let mut b = Box4::new([h + 1, l, l, l], [false, true, true, true], beta, SEED + 30, replica);
    for site in 0..b.links.len() / 4 {
        let x = b.coords(site);
        for mu in 0..4 {
            b.free[4 * site + mu] = x[0] >= 1;
            if x[0] == 0 && mu >= 1 && frustrated {
                b.links[4 * site + mu] = sign_link(eta(mu, x[1], x[2]));
            }
        }
    }
    b.finalize();
    b.hot_start();
    b
}

fn measure_wall(b: &Box4, frustrated: bool, l: usize, h: usize, out: &mut WallSeries) {
    // Layer 1, lateral links: v = eta * vector part, e = eta * scalar part, in 24 classes.
    let mut m0 = [[0.0f64; 3]; 24];
    let mut mk = [[[[0.0f64; 2]; 3]; 24]; 3]; // axis, class, component, (re, im)
    let mut e0 = [0.0f64; 24];
    let mut ek = [[[0.0f64; 2]; 24]; 3];
    let per_class = (l * l * l / 8) as f64;
    for a in 0..l {
        for bb in 0..l {
            for c in 0..l {
                let x = [1, a, bb, c];
                for mu in 1..4 {
                    let sign = if frustrated { eta(mu, a, bb) } else { 1.0 };
                    let u = b.links[b.link_id(x, mu)];
                    let class = ((a % 2) * 4 + (bb % 2) * 2 + (c % 2)) * 3 + (mu - 1);
                    let pos = [a, bb, c];
                    for comp in 0..3 {
                        m0[class][comp] += sign * u.a[comp + 1];
                    }
                    e0[class] += sign * u.a[0];
                    for axis in 0..3 {
                        let angle = 2.0 * std::f64::consts::PI * pos[axis] as f64 / l as f64;
                        let (sn, cs) = angle.sin_cos();
                        for comp in 0..3 {
                            mk[axis][class][comp][0] += sign * u.a[comp + 1] * cs;
                            mk[axis][class][comp][1] += sign * u.a[comp + 1] * sn;
                        }
                        ek[axis][class][0] += sign * u.a[0] * cs;
                        ek[axis][class][1] += sign * u.a[0] * sn;
                    }
                }
            }
        }
    }
    let mut phi0 = 0.0;
    let mut class_e = [0.0f64; 24];
    for class in 0..24 {
        phi0 += m0[class].iter().map(|v| (v / per_class).powi(2)).sum::<f64>();
        class_e[class] = e0[class] / per_class;
    }
    let (mut phik, mut sing_k) = (0.0, 0.0);
    for axis in 0..3 {
        for class in 0..24 {
            for comp in 0..3 {
                phik += (mk[axis][class][comp][0] / per_class).powi(2) + (mk[axis][class][comp][1] / per_class).powi(2);
            }
            sing_k += (ek[axis][class][0] / per_class).powi(2) + (ek[axis][class][1] / per_class).powi(2);
        }
    }
    out.phi0.push(phi0 / 24.0);
    out.phik.push(phik / (3.0 * 24.0));
    out.sing_k.push(sing_k / (3.0 * 24.0));
    out.class_e.push(class_e);
    // Mean lateral plaquette of each layer and mean plaquette of each gap.
    let mut layer = vec![0.0; 2 * h];
    let volume = (l * l * l) as f64;
    for site in 0..b.links.len() / 4 {
        let x = b.coords(site);
        for (plane, &(mu, _)) in PLANES.iter().enumerate() {
            let pl = 6 * site + plane;
            if b.pc[pl] == 0.0 {
                continue;
            }
            if mu == 0 {
                layer[h + x[0]] += b.plaq(pl) / (3.0 * volume);
            } else {
                layer[x[0] - 1] += b.plaq(pl) / (3.0 * volume);
            }
        }
    }
    out.layer.push(layer);
}

fn wall(frustrated: bool, beta: f64, l: usize, h: usize, iters: usize, chains: usize) {
    assert!(l % 4 == 0, "the lateral period must be a multiple of four");
    let therm = iters / 5 + 300;
    println!("Simulation 3, {} wall, beta = {beta}, lateral period {l}, {h} free layers", if frustrated { "F" } else { "T" });
    println!("  {chains} chains, {therm} + {iters} iterations each (beta raised linearly from half its value during the first part)");
    let start = Instant::now();
    let jobs: Vec<Box<dyn FnOnce() -> WallSeries + Send>> = (0..chains)
        .map(|chain| {
            Box::new(move || {
                let mut b = build_wall(frustrated, beta, l, h, chain as u32);
                let mut out = WallSeries { phi0: Vec::new(), phik: Vec::new(), sing_k: Vec::new(), class_e: Vec::new(), layer: Vec::new() };
                for i in 0..therm + iters {
                    let ramp = if i < therm / 2 { 0.5 + i as f64 / therm as f64 } else { 1.0 };
                    b.iterate_at(beta * ramp);
                    if i >= therm {
                        measure_wall(&b, frustrated, l, h, &mut out);
                    }
                }
                out
            }) as Box<dyn FnOnce() -> WallSeries + Send>
        })
        .collect();
    let out = run_parallel(jobs);
    let cat = |f: &dyn Fn(&WallSeries) -> Vec<f64>| -> Vec<f64> { out.iter().flat_map(|o| f(o)).collect() };
    let phi0 = cat(&|o: &WallSeries| o.phi0.clone());
    let phik = cat(&|o: &WallSeries| o.phik.clone());
    let scale = 1.0 / (2.0 * std::f64::consts::PI / l as f64).sin();
    let (p0, e0) = mean_err(&phi0);
    let (pk, ek) = mean_err(&phik);
    let (xi, xi_err) = stats::jackknife(&[phi0.as_slice(), phik.as_slice()], 20, |m: &[f64]| scale * (m[0] / m[1] - 1.0).max(0.0).sqrt());
    println!("  triplet: Phi^2(0) = {:.6} +- {:.6}; Phi^2(k) = {:.6} +- {:.6}; xi = {:.3} +- {:.3}; xi/L = {:.4} +- {:.4}", p0, e0, pk, ek, xi, xi_err, xi / l as f64, xi_err / l as f64);
    println!("  triplet, Phi^2(0) by chain: {}", out.iter().map(|o| format!("{:.5}", stats::mean(&o.phi0))).collect::<Vec<_>>().join(" "));
    println!("  triplet, Phi^2(0) first and second half of each chain: {}", out.iter().map(|o| format!("{:.5}/{:.5}", stats::mean(&o.phi0[..o.phi0.len() / 2]), stats::mean(&o.phi0[o.phi0.len() / 2..]))).collect::<Vec<_>>().join(" "));
    println!("  triplet, tau_int of Phi^2(0): {:.1}", stats::tau_int(&out[0].phi0, 6.0));
    // Singlet: connected part at zero momentum from the fluctuations of the class means.
    let mut chi0 = 0.0;
    let mut mean_e = 0.0;
    for class in 0..24 {
        let series = cat(&|o: &WallSeries| o.class_e.iter().map(|c| c[class]).collect());
        let m = stats::mean(&series);
        chi0 += series.iter().map(|v| (v - m) * (v - m)).sum::<f64>() / series.len() as f64 / 24.0;
        mean_e += m / 24.0;
    }
    let sk = stats::mean(&cat(&|o: &WallSeries| o.sing_k.clone()));
    println!("  singlet: mean of eta * scalar part = {:.5}; connected at zero momentum {:.3e}; at k {:.3e}; xi = {:.3}", mean_e, chi0, sk, scale * (chi0 / sk - 1.0).max(0.0).sqrt());
    for k in 0..h {
        let (m, e) = mean_err(&cat(&|o: &WallSeries| o.layer.iter().map(|v| v[k]).collect()));
        println!("  lateral plaquette, layer {}: {:.6} +- {:.6}", k + 1, m, e);
    }
    for k in 0..h {
        let (m, e) = mean_err(&cat(&|o: &WallSeries| o.layer.iter().map(|v| v[h + k]).collect()));
        println!("  plaquette of the gap {} to {}: {:.6} +- {:.6}", k, k + 1, m, e);
    }
    println!("  wall time {:.0} s", start.elapsed().as_secs_f64());
}

// ------------------------------------------------------------------ timing pilot

fn pilot(args: &[String]) {
    let (mut b, what) = match args[0].as_str() {
        "cross" if args[1] == "box" => (build_cross(Form::BoxForm { s: args[2].parse().unwrap() }, Side::Source, 0.3, false, 9000).0, format!("cross box s = {}", args[2])),
        "cross" => (build_cross(Form::Periodic { h: args[2].parse().unwrap(), l: 8 }, Side::Source, 0.3, false, 9000).0, format!("cross per h = {}", args[2])),
        "cost" => (build_cost(args[1].parse().unwrap(), args[1].parse().unwrap(), false, 9000).0, format!("cost s = {}", args[1])),
        "wall" => (build_wall(true, BETA_STAR, args[1].parse().unwrap(), args[2].parse().unwrap(), 9000), format!("wall L = {}, h = {}", args[1], args[2])),
        _ => panic!("unknown pilot"),
    };
    let n = 20;
    let start = Instant::now();
    for _ in 0..n {
        b.iterate();
    }
    println!("pilot {what}: {} free links, {:.4} s per iteration on one thread", b.free_list.len(), start.elapsed().as_secs_f64() / n as f64);
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let usage = "usage: validate [iters] | pilot <mode args> | cross box <s> <source|separator> <iters> | cross per <h> <source|separator> <iters> | cost <s> <iters> <chains> [d] | wall <T|F> <beta> <L> <h> <iters> <chains>";
    match args.first().map(|s| s.as_str()) {
        Some("validate") => validate(args.get(1).map(|v| v.parse().unwrap()).unwrap_or(3000)),
        Some("pilot") => pilot(&args[1..]),
        Some("cross") => {
            let side = if args[3] == "source" { Side::Source } else { Side::Separator };
            let n: usize = args[2].parse().unwrap();
            let form = if args[1] == "box" { Form::BoxForm { s: n } } else { Form::Periodic { h: n, l: 8 } };
            cross(form, side, args[4].parse().unwrap());
        }
        Some("cost") => {
            let s: usize = args[1].parse().unwrap();
            cost(s, args[2].parse().unwrap(), args[3].parse().unwrap(), args.get(4).map(|v| v.parse().unwrap()).unwrap_or(s));
        }
        Some("wall") => wall(args[1] == "F", args[2].parse().unwrap(), args[3].parse().unwrap(), args[4].parse().unwrap(), args[5].parse().unwrap(), args[6].parse().unwrap()),
        _ => println!("{usage}"),
    }
}
