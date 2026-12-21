//! YM-NA1: block energies of flowed window tests in the Wilson law, a one-sided test of statement (N) of YM-CMV7root.
//!
//! Host program for cuda/na1_window.cu. Build (from Rust/lattice-gauge):
//!   CPU:  cargo build --release --features na1 --example ym_na1_window
//!   GPU:  cargo build --release --features na1,cuda --example ym_na1_window
//!
//! For each equilibrium configuration of the periodic lattice of side L a window of side W = J n is placed at a random
//! translate. The observables X are weighted sums of the plaquette energy after a smoothing flow that uses only links of
//! the open window, so each X is a gauge-invariant function supported in the window. For cubes V_z of side n (links are
//! assigned to their base site) drawn from a known proposal q(z), the links based in V_z are resampled from their
//! conditional law given all other links, and X is computed again with the same flow. Because the Wilson law is a
//! nearest-neighbor Markov field, conditioning on all other links equals conditioning on the links of any larger window
//! that contains the cube and its neighbors. Hence for every function u = chi(X)
//!     E_J(u) = n^-4 sum_z E Var(u | outside V_z) = n^-4 E [ (u - u_z)^2 / (2 q(z)) ].
//! All reductions are done from the recorded X, by ledger/evidence/YM-NA1/reduce.rs.
//!
//! Subcommands: run, bench, validate; research prototype: forks, validate-forks.
use lattice_gauge::philox::Stream;
use lattice_gauge::su2::{self, Quaternion};
use lattice_gauge::u1::{U1Lattice, U1Update};
use lattice_gauge::wilson::{Lattice, Update};
use std::collections::HashMap;
use std::ffi::c_void;
use std::f64::consts::PI;
use std::io::Write;
use std::time::Instant;

mod na1_forks;

#[repr(C)]
struct Setup {
    real_bytes: i32,
    group: i32,
    cubes: i32,
    torus_side: i32,
    torus_sites: i32,
    box_side: i32,
    box_sites: i32,
    window_sites: i32,
    half: i32,
    tests: i32,
    torus_count: [i32; 2],
    torus_nb: *const i32,
    box_nb: *const i32,
    window_nb: *const i32,
    window_box: *const i32,
    torus_list: [*const i32; 2],
    rel: *const i32,
    weight: *const f64,
}

extern "C" {
    fn na1_create(s: *const Setup, device: i32) -> *mut c_void;
    fn na1_is_gpu() -> i32;
    fn na1_status() -> i32;
    fn na1_free(h: *mut c_void);
    fn na1_cold(h: *mut c_void);
    fn na1_set_torus(h: *mut c_void, u: *const f64);
    fn na1_get_torus(h: *mut c_void, u: *mut f64);
    fn na1_sweep_torus(h: *mut c_void, kind: i32, beta: f64, seed: u64, sweep: u32);
    fn na1_plaquette(h: *mut c_void) -> f64;
    fn na1_extract(h: *mut c_void, shift: *const i32);
    fn na1_set_box(h: *mut c_void, u: *const f64);
    fn na1_get_box(h: *mut c_void, u: *mut f64);
    fn na1_set_cubes(h: *mut c_void, corner: *const i32, parity: *const i32);
    fn na1_sweep_cubes(h: *mut c_void, kind: i32, beta: f64, seed: u64, sweep: u32, replica0: u32);
    fn na1_measure(h: *mut c_void, eps: f64, steps: *const i32, levels: i32, out: *mut f64);
}

/// Number of weight functions: center, broad zero mode, four half-wave modes.
const TESTS: usize = 6;
/// Weight of the uniform part of the proposal for the resampled cubes.
const UNIFORM: f64 = 0.05;

// ------------------------------------------------------------------------------------------------------------------
// index tables

/// Neighbors in a cube of the given side: [site * 8 + 2 * dir + forward], -1 outside unless periodic.
fn neighbors(side: usize, periodic: bool) -> Vec<i32> {
    let mut nb = vec![-1; 8 * side.pow(4)];
    for i in 0..side.pow(4) {
        for m in 0..4 {
            let st = side.pow(m as u32);
            let c = i / st % side;
            if c > 0 {
                nb[8 * i + 2 * m] = (i - st) as i32;
            } else if periodic {
                nb[8 * i + 2 * m] = (i + (side - 1) * st) as i32;
            }
            if c + 1 < side {
                nb[8 * i + 2 * m + 1] = (i + st) as i32;
            } else if periodic {
                nb[8 * i + 2 * m + 1] = (i - (side - 1) * st) as i32;
            }
        }
    }
    nb
}
fn coordinates(i: usize, side: usize) -> [usize; 4] {
    [i % side, i / side % side, i / side.pow(2) % side, i / side.pow(3)]
}
fn index(x: [usize; 4], side: usize) -> usize {
    x[0] + side * (x[1] + side * (x[2] + side * x[3]))
}

struct Geometry {
    n: usize,
    w: usize,
    side: usize,
    box_side: usize,
    torus_nb: Vec<i32>,
    box_nb: Vec<i32>,
    window_nb: Vec<i32>,
    window_box: Vec<i32>,
    torus_list: [Vec<i32>; 2],
    rel: Vec<i32>,
    weight: Vec<f64>,
}

impl Geometry {
    fn new(n: usize, w: usize, side: usize) -> Geometry {
        assert!(n % 2 == 0 && w % 2 == 0 && side % 2 == 0, "n, W and L must be even");
        let box_side = w + 2 * n;
        assert!(side >= box_side, "the periodic side must be at least W + 2 n");
        let mut torus_list = [vec![], vec![]];
        for i in 0..side.pow(4) {
            torus_list[coordinates(i, side).iter().sum::<usize>() % 2].push(i as i32);
        }
        let window_box = (0..w.pow(4)).map(|i| index(coordinates(i, w).map(|c| c + n), box_side) as i32).collect();
        let mut rel: Vec<i32> = Vec::new();
        for parity in 0..2 {
            for i in 0..n.pow(4) {
                let x = coordinates(i, n);
                if x.iter().sum::<usize>() % 2 == parity {
                    rel.push(index(x, box_side) as i32);
                }
            }
        }
        let mut weight = vec![0.0; TESTS * w.pow(4)];
        for i in 0..w.pow(4) {
            let x = coordinates(i, w);
            if x.iter().all(|&c| c == w / 2 - 1 || c == w / 2) {
                weight[i] = 1.0;
            }
            let phase = |c: usize| PI * (c as f64 + 0.5) / w as f64;
            let broad: f64 = x.iter().map(|&c| phase(c).sin().powi(2)).product();
            weight[w.pow(4) + i] = broad;
            for m in 0..4 {
                weight[(2 + m) * w.pow(4) + i] = broad * phase(x[m]).cos();
            }
        }
        Geometry {
            n, w, side, box_side, torus_nb: neighbors(side, true), box_nb: neighbors(box_side, false),
            window_nb: neighbors(w, false), window_box, torus_list, rel, weight,
        }
    }
    /// Cubes that meet the window have corners z with coordinates 1 - n .. W - 1 relative to the window.
    fn range(&self) -> usize {
        self.w + self.n - 1
    }
    /// One-coordinate proposal: Gaussian of width W/5 around the centered cube, normalized over the range.
    fn proposal(&self) -> Vec<f64> {
        let c = (self.w as f64 - self.n as f64) / 2.0;
        let s = self.w as f64 / 5.0;
        let g: Vec<f64> = (0..self.range()).map(|k| (-((k as f64 - (self.n as f64 - 1.0)) - c).powi(2) / (2.0 * s * s)).exp()).collect();
        let t: f64 = g.iter().sum();
        g.iter().map(|x| x / t).collect()
    }
    /// q(z) = UNIFORM * uniform + (1 - UNIFORM) * product of the Gaussian proposal.
    fn density(&self, g: &[f64], z: [i64; 4]) -> f64 {
        let k = z.map(|c| (c + self.n as i64 - 1) as usize);
        UNIFORM / (self.range() as f64).powi(4) + (1.0 - UNIFORM) * k.iter().map(|&i| g[i]).product::<f64>()
    }
    fn draw(&self, g: &[f64], s: &mut Stream) -> [i64; 4] {
        let uniform = s.next_f64_open01() < UNIFORM;
        [0; 4].map(|_: i64| {
            let u = s.next_f64_open01();
            let k = if uniform {
                (u * self.range() as f64) as usize
            } else {
                let mut acc = 0.0;
                g.iter().position(|p| { acc += p; u < acc }).unwrap_or(g.len() - 1)
            };
            k as i64 - (self.n as i64 - 1)
        })
    }
}

struct Engine {
    h: *mut c_void,
    cubes: usize,
    torus_links: usize,
    box_links: usize,
}
impl Engine {
    fn new(g: &Geometry, cubes: usize, real_bytes: i32, group: i32, device: i32) -> Engine {
        let s = Setup {
            real_bytes, group, cubes: cubes as i32, torus_side: g.side as i32, torus_sites: g.side.pow(4) as i32,
            box_side: g.box_side as i32, box_sites: g.box_side.pow(4) as i32, window_sites: g.w.pow(4) as i32,
            half: (g.rel.len() / 2) as i32, tests: TESTS as i32,
            torus_count: [g.torus_list[0].len() as i32, g.torus_list[1].len() as i32],
            torus_nb: g.torus_nb.as_ptr(), box_nb: g.box_nb.as_ptr(), window_nb: g.window_nb.as_ptr(), window_box: g.window_box.as_ptr(),
            torus_list: [g.torus_list[0].as_ptr(), g.torus_list[1].as_ptr()], rel: g.rel.as_ptr(), weight: g.weight.as_ptr(),
        };
        let h = unsafe { na1_create(&s, device) };
        let e = Engine { h, cubes, torus_links: 4 * g.side.pow(4), box_links: 4 * g.box_side.pow(4) };
        e.check("create");
        unsafe { na1_cold(h) };
        e
    }
    fn check(&self, what: &str) {
        let s = unsafe { na1_status() };
        assert!(s == 0, "device error {s} in {what}");
    }
    fn torus(&self) -> Vec<f64> {
        let mut u = vec![0.0; 4 * self.torus_links];
        unsafe { na1_get_torus(self.h, u.as_mut_ptr()) };
        self.check("get_torus");
        u
    }
    fn copies(&self) -> Vec<f64> {
        let mut u = vec![0.0; 4 * self.box_links * (self.cubes + 1)];
        unsafe { na1_get_box(self.h, u.as_mut_ptr()) };
        self.check("get_box");
        u
    }
    fn set_cubes(&self, g: &Geometry, z: &[[i64; 4]]) {
        let corner: Vec<i32> = z.iter().map(|z| index(z.map(|c| (c + g.n as i64) as usize), g.box_side) as i32).collect();
        let parity: Vec<i32> = z.iter().map(|z| (z.iter().sum::<i64>().rem_euclid(2)) as i32).collect(); // 4 n is even
        unsafe { na1_set_cubes(self.h, corner.as_ptr(), parity.as_ptr()) };
    }
    fn composites(&self, count: usize, inner_or: usize, group_beta: f64, seed: u64, sweep: &mut u32, replica0: u32) {
        for _ in 0..count {
            for k in 0..=inner_or {
                unsafe { na1_sweep_cubes(self.h, (k > 0) as i32, group_beta, seed, *sweep, replica0) };
                *sweep += 1;
            }
        }
    }
    /// [level][copy][test]
    fn measure(&self, eps: f64, steps: &[i32]) -> Vec<f64> {
        let mut out = vec![0.0; steps.len() * (self.cubes + 1) * TESTS];
        unsafe { na1_measure(self.h, eps, steps.as_ptr(), steps.len() as i32, out.as_mut_ptr()) };
        self.check("measure");
        out
    }
}
impl Drop for Engine {
    fn drop(&mut self) {
        unsafe { na1_free(self.h) }
    }
}

// ------------------------------------------------------------------------------------------------------------------
// options and the run

struct Args(HashMap<String, String>);
impl Args {
    fn parse(v: &[String]) -> Args {
        let mut m = HashMap::new();
        let mut i = 0;
        while i < v.len() {
            let k = v[i].strip_prefix("--").unwrap_or_else(|| panic!("unexpected argument {}", v[i]));
            m.insert(k.to_string(), v.get(i + 1).unwrap_or_else(|| panic!("--{k} needs a value")).clone());
            i += 2;
        }
        Args(m)
    }
    fn get<T: std::str::FromStr>(&self, k: &str, default: T) -> T {
        self.0.get(k).map_or(default, |s| s.parse().unwrap_or_else(|_| panic!("bad value for --{k}")))
    }
    fn need<T: std::str::FromStr>(&self, k: &str) -> T {
        self.0.get(k).unwrap_or_else(|| panic!("--{k} is required")).parse().unwrap_or_else(|_| panic!("bad value for --{k}"))
    }
}

#[derive(Clone)]
struct Run {
    group: i32,
    beta: f64,
    configs: usize,
    cubes: usize,
    therm: usize,
    separation: usize,
    outer_or: usize,
    inner_or: usize,
    /// inner composites; with `half_check` the cubes are also measured after half of them
    inner: usize,
    half_check: bool,
    eps: f64,
    steps: Vec<i32>,
    seed: u64,
    real_bytes: i32,
    device: i32,
}

/// Flow steps for radii W/6, W/4, W/3 and 5W/12: R^2 = 8 t, with t = steps * eps / (1 + 6 eps) (linearized step).
fn default_steps(w: usize, eps: f64) -> Vec<i32> {
    [1.0 / 6.0, 1.0 / 4.0, 1.0 / 3.0, 5.0 / 12.0].iter().map(|f| ((f * w as f64).powi(2) / 8.0 * (1.0 + 6.0 * eps) / eps).round() as i32).collect()
}

fn options(a: &Args, w: usize) -> Run {
    let eps = a.get("eps", 0.25);
    let steps = match a.0.get("steps") {
        Some(s) => s.split(',').map(|x| x.parse().expect("bad --steps")).collect(),
        None => default_steps(w, eps),
    };
    let name: String = a.get("group", "su2".to_string());
    Run {
        group: match name.as_str() { "su2" => 2, "u1" => 1, _ => panic!("--group must be su2 or u1") },
        beta: a.need("beta"), configs: a.need("configs"), cubes: a.get("cubes", 8), therm: a.get("therm", 500),
        separation: a.get("separation", 10), outer_or: a.get("outer-or", 4), inner_or: a.get("inner-or", 2),
        inner: a.get("inner", 40), half_check: a.get("half-check", 1) != 0, eps, steps, seed: a.need("seed"),
        real_bytes: a.get("real", 4), device: a.get("device", 0),
    }
}

struct Record {
    config: usize,
    plaquette: f64,
    x0: Vec<f64>,                                 // [level][test]
    cubes: Vec<([i64; 4], f64, Vec<f64>, Vec<f64>)>, // z, q(z), X after half (empty without the check), X after all
}

fn pipeline(g: &Geometry, r: &Run, mut sink: impl FnMut(Record)) {
    let e = Engine::new(g, r.cubes, r.real_bytes, r.group, r.device);
    let mut sw = 0u32;
    let mut outer = |updates: usize| {
        for _ in 0..updates {
            for k in 0..=r.outer_or {
                unsafe { na1_sweep_torus(e.h, (k > 0) as i32, r.beta, r.seed, sw) };
                sw += 1;
            }
        }
        e.check("outer sweeps");
    };
    outer(r.therm);
    let proposal = g.proposal();
    for config in 0..r.configs {
        outer(r.separation);
        let plaquette = unsafe { na1_plaquette(e.h) };
        let mut s = Stream::new(r.seed, u32::MAX, config as u32, 1);
        let shift = [0; 4].map(|_: i32| (s.next_u32() as u64 * g.side as u64 >> 32) as i32);
        let z: Vec<[i64; 4]> = (0..r.cubes).map(|_| g.draw(&proposal, &mut s)).collect();
        unsafe { na1_extract(e.h, shift.as_ptr()) };
        e.set_cubes(g, &z);
        let (mut inner, replica0) = (0u32, (config * r.cubes) as u32);
        let first = if r.half_check { r.inner / 2 } else { 0 };
        let mut half = Vec::new();
        if r.half_check {
            e.composites(first, r.inner_or, r.beta, r.seed + 1, &mut inner, replica0);
            half = e.measure(r.eps, &r.steps);
        }
        e.composites(r.inner - first, r.inner_or, r.beta, r.seed + 1, &mut inner, replica0);
        let full = e.measure(r.eps, &r.steps);
        let pick = |out: &[f64], copy: usize| -> Vec<f64> {
            if out.is_empty() { return vec![]; }
            (0..r.steps.len()).flat_map(|v| out[(v * (r.cubes + 1) + copy) * TESTS..][..TESTS].to_vec()).collect()
        };
        let cubes = z.iter().enumerate().map(|(c, &z)| (z, g.density(&proposal, z), pick(&half, c + 1), pick(&full, c + 1))).collect();
        sink(Record { config, plaquette, x0: pick(&full, 0), cubes });
    }
}

fn cmd_run(a: &Args) {
    let g = Geometry::new(a.need("n"), a.need("window"), a.need("side"));
    let r = options(a, g.w);
    let path: String = a.need("out");
    assert!(!std::path::Path::new(&path).exists(), "{path} exists; refusing to overwrite");
    let part = format!("{path}.part");
    let mut f = std::io::BufWriter::new(std::fs::File::create(&part).unwrap());
    let steps: Vec<String> = r.steps.iter().map(|x| x.to_string()).collect();
    let head = format!(
        "# YM-NA1 window v1\n# group {} beta {} n {} window {} side {}\n# configs {} cubes {} therm {} separation {} outer_or {}\n# inner {} inner_or {} half_check {} eps {} steps {} tests {}\n# seed {} real_bytes {} gpu {}\n# columns: O config plaquette X[level][test]...  |  Z config z0 z1 z2 z3 q half X...  |  Z config z0 z1 z2 z3 q full X...\n",
        if r.group == 2 { "su2" } else { "u1" }, r.beta, g.n, g.w, g.side, r.configs, r.cubes, r.therm, r.separation, r.outer_or, r.inner,
        r.inner_or, r.half_check as i32, r.eps, steps.join(","), TESTS, r.seed, r.real_bytes, unsafe { na1_is_gpu() }
    );
    eprint!("{head}");
    f.write_all(head.as_bytes()).unwrap();
    let start = Instant::now();
    let text = |x: &[f64]| x.iter().map(|v| format!(" {v:.10e}")).collect::<String>();
    pipeline(&g, &r, |rec| {
        writeln!(f, "O {} {:.10e}{}", rec.config, rec.plaquette, text(&rec.x0)).unwrap();
        for (z, q, half, full) in &rec.cubes {
            for (tag, x) in [("half", half), ("full", full)] {
                if !x.is_empty() {
                    writeln!(f, "Z {} {} {} {} {} {:.10e} {tag}{}", rec.config, z[0], z[1], z[2], z[3], q, text(x)).unwrap();
                }
            }
        }
        if (rec.config + 1) % 50 == 0 || rec.config + 1 == r.configs {
            eprintln!("config {} of {}, {:.1} s", rec.config + 1, r.configs, start.elapsed().as_secs_f64());
        }
    });
    writeln!(f, "# END").unwrap();
    f.flush().unwrap();
    drop(f);
    std::fs::rename(&part, &path).unwrap();
    println!("wrote {path} in {:.1} s", start.elapsed().as_secs_f64());
}

fn cmd_bench(a: &Args) {
    let g = Geometry::new(a.need("n"), a.need("window"), a.need("side"));
    let r = options(a, g.w);
    let e = Engine::new(&g, r.cubes, r.real_bytes, r.group, r.device);
    let reps: u32 = a.get("reps", 20);
    let time = |name: &str, units: f64, f: &mut dyn FnMut(u32)| -> f64 {
        f(0);
        unsafe { na1_plaquette(e.h) }; // waits for the device
        let s = Instant::now();
        (0..reps).for_each(|k| f(k + 1));
        unsafe { na1_plaquette(e.h) };
        e.check(name);
        let dt = s.elapsed().as_secs_f64() / reps as f64;
        println!("BENCH {name}: {:.3} ms, {:.3e} links per second", 1e3 * dt, units / dt);
        dt
    };
    let hb = time("torus heat bath", e.torus_links as f64, &mut |k| unsafe { na1_sweep_torus(e.h, 0, r.beta, r.seed, k) });
    let or = time("torus over-relaxation", e.torus_links as f64, &mut |k| unsafe { na1_sweep_torus(e.h, 1, r.beta, r.seed, k) });
    let ex = time("extraction", (e.box_links * (r.cubes + 1)) as f64, &mut |_| unsafe { na1_extract(e.h, [1, 2, 3, 4].as_ptr()) });
    e.set_cubes(&g, &vec![[0; 4]; r.cubes]);
    let cube_links = (4 * g.n.pow(4) * r.cubes) as f64;
    let mut sw = 0;
    let c = time("one inner composite", cube_links * (1 + r.inner_or) as f64, &mut |_| e.composites(1, r.inner_or, r.beta, r.seed, &mut sw, 0));
    let last = *r.steps.last().unwrap();
    let flow_links = (4 * g.w.pow(4) * (r.cubes + 1)) as f64 * last as f64;
    let m = time("one measurement with all flow levels", flow_links, &mut |_| { e.measure(r.eps, &r.steps); });
    let per = r.separation as f64 * (hb + r.outer_or as f64 * or) + ex + r.inner as f64 * c + m * (1 + r.half_check as i32) as f64;
    println!("BENCH estimate: {:.3} s per configuration, {:.0} s for {} configurations with {} thermalization updates", per,
        per * r.configs as f64 + r.therm as f64 * (hb + r.outer_or as f64 * or), r.configs, r.therm);
}

// ------------------------------------------------------------------------------------------------------------------
// validation

fn random_links(count: usize, group: i32, seed: u64) -> Vec<f64> {
    (0..count).flat_map(|i| {
        let mut s = Stream::new(seed, u32::MAX, i as u32, 0);
        if group == 2 { su2::haar(&mut s).a } else {
            let x = 2.0 * PI * s.next_f64_open01();
            [x.cos(), x.sin(), 0.0, 0.0]
        }
    }).collect()
}
fn q_at(u: &[f64], l: usize) -> Quaternion {
    Quaternion::new(u[4 * l], u[4 * l + 1], u[4 * l + 2], u[4 * l + 3])
}
fn max_diff(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| (x - y).abs()).fold(0.0, f64::max)
}

fn cmd_validate(_a: &Args) {
    let gpu = unsafe { na1_is_gpu() } != 0;
    println!("build: {}", if gpu { "GPU" } else { "CPU" });
    let mut fails = 0;
    let mut verdict = |ok: bool, name: &str, detail: String| {
        println!("{} {name}: {detail}", if ok { "PASS" } else { "FAIL" });
        fails += !ok as usize;
    };
    // V1, V2: the torus update against the crate's own lattices
    let g = Geometry::new(2, 4, 8);
    {
        let e = Engine::new(&g, 1, 8, 2, 0);
        let mut l = Lattice::hot(&[8; 4], 2.3, 77, 0).unwrap();
        let flat = |l: &Lattice| -> Vec<f64> { l.links.iter().flat_map(|q| q.a).collect() };
        unsafe { na1_set_torus(e.h, flat(&l).as_ptr()) };
        for (k, up) in [Update::HeatBath, Update::OverRelax, Update::OverRelax, Update::HeatBath, Update::OverRelax].into_iter().enumerate() {
            l.sweep_with(up);
            unsafe { na1_sweep_torus(e.h, (k != 0 && k != 3) as i32, 2.3, 77, k as u32) };
        }
        let u = e.torus();
        let d = max_diff(&flat(&l), &u);
        let dp = (l.plaquette() - unsafe { na1_plaquette(e.h) }).abs();
        // On a GPU log and cos may differ from the host in the last bit, which can flip a rare accept decision: count
        // the links that differ instead (addendum 1).
        let far = flat(&l).chunks(4).zip(u.chunks(4)).filter(|(a, b)| max_diff(a, b) > 1e-6).count() as f64 / e.torus_links as f64;
        let ok = if gpu { far < 0.01 && dp < 1e-3 } else { d < 1e-12 && dp < 1e-12 };
        verdict(ok, "V1 SU(2) torus update equals crate Lattice", format!("five sweeps, max link difference {d:.1e}, fraction above 1e-6 {far:.1e}, plaquette difference {dp:.1e}"));
    }
    {
        // the two codes form the staple differently (angles or quaternions), so one sweep of each kind is compared
        let (mut worst, mut far) = (0.0f64, 0.0f64);
        for or in [false, true] {
            let e = Engine::new(&g, 1, 8, 1, 0);
            let mut l = U1Lattice::hot(&[8; 4], 1.1, 78, 0).unwrap();
            let flat = |l: &U1Lattice| -> Vec<f64> { l.theta.iter().flat_map(|x| [x.cos(), x.sin(), 0.0, 0.0]).collect() };
            unsafe { na1_set_torus(e.h, flat(&l).as_ptr()) };
            l.sweep_with(if or { U1Update::OverRelax } else { U1Update::HeatBath });
            unsafe { na1_sweep_torus(e.h, or as i32, 1.1, 78, 0) };
            let u = e.torus();
            worst = worst.max(max_diff(&flat(&l), &u));
            far = far.max(flat(&l).chunks(4).zip(u.chunks(4)).filter(|(a, b)| max_diff(a, b) > 1e-6).count() as f64 / e.torus_links as f64);
        }
        verdict(if gpu { far < 0.01 } else { worst < 1e-9 }, "V2 U(1) torus update equals crate U1Lattice", format!("one sweep of each kind, max link difference {worst:.1e}, fraction above 1e-6 {far:.1e}"));
    }
    // V3: which links move, what the observables read, and gauge invariance
    for group in [2, 1] {
        let g = Geometry::new(2, 6, 10);
        let e = Engine::new(&g, 3, 8, group, 0);
        let u = random_links(e.torus_links, group, 5);
        unsafe { na1_set_torus(e.h, u.as_ptr()) };
        unsafe { na1_extract(e.h, [3, 1, 4, 2].as_ptr()) };
        let before = e.copies();
        let z = [[-1, -1, -1, -1], [5, 5, 5, 5], [1, 2, -1, 4]];
        e.set_cubes(&g, &z);
        let mut sw = 0;
        e.composites(2, 1, 2.0, 9, &mut sw, 0);
        let after = e.copies();
        let mut bad = 0;
        for c in 0..4 {
            for l in 0..e.box_links {
                let x = coordinates(l / 4, g.box_side).map(|t| t as i64 - g.n as i64);
                let inside = c > 0 && (0..4).all(|m| x[m] >= z[c - 1][m] && x[m] < z[c - 1][m] + g.n as i64);
                let k = 4 * (c * e.box_links + l);
                bad += ((before[k..k + 4] != after[k..k + 4]) != inside) as usize;
            }
        }
        verdict(bad == 0, "V3a exactly the links based in the cube move", format!("group {group}: {bad} violations in 4 copies"));
        let steps = [0, 2, 5];
        unsafe { na1_set_box(e.h, before.as_ptr()) };
        let base = e.measure(0.25, &steps);
        // copy 1: gauge transformation; copy 2: every link that is not inside the window replaced; copy 3: one window link
        let t = random_links(g.box_side.pow(4), group, 7);
        let other = random_links(e.box_links, group, 8);
        let mut v = before.clone();
        let in_window = |x: [usize; 4]| x.iter().all(|&c| c >= g.n && c < g.n + g.w);
        for l in 0..e.box_links {
            let (x, m) = (coordinates(l / 4, g.box_side), l % 4);
            if x[m] + 1 < g.box_side {
                let q = q_at(&t, l / 4).mul(q_at(&before, l)).mul(q_at(&t, l / 4 + g.box_side.pow(m as u32)).conj());
                v[4 * (e.box_links + l)..][..4].copy_from_slice(&q.a);
            }
            let mut y = x;
            y[m] += 1;
            if !(in_window(x) && in_window(y)) {
                v[4 * (2 * e.box_links + l)..][..4].copy_from_slice(&other[4 * l..4 * l + 4]);
            }
        }
        let l = 4 * index([4, 4, 4, 4], g.box_side);
        v[4 * (3 * e.box_links + l)..][..4].copy_from_slice(&other[4 * l..4 * l + 4]);
        unsafe { na1_set_box(e.h, v.as_ptr()) };
        let out = e.measure(0.25, &steps);
        let mut d = [0.0f64; 4];
        for v in 0..steps.len() {
            for c in 0..4 {
                for k in 0..TESTS {
                    d[c] = d[c].max((out[(v * 4 + c) * TESTS + k] - base[v * 4 * TESTS + k]).abs());
                }
            }
        }
        verdict(d[0] == 0.0 && d[1] < 1e-9, "V3b gauge invariance", format!("group {group}: change {:.1e}", d[1]));
        verdict(d[2] == 0.0 && d[3] > 1e-3, "V3c support inside the window", format!("group {group}: change {:.1e} (one window link: {:.1e})", d[2], d[3]));
    }
    // V4: repetition, and single against double precision of the flow
    {
        let g = Geometry::new(2, 4, 8);
        let go = |seed: u64| -> Vec<f64> {
            let r = Run { group: 2, beta: 2.2, configs: 4, cubes: 3, therm: 5, separation: 2, outer_or: 1, inner_or: 1, inner: 4, half_check: true, eps: 0.25, steps: vec![1, 2, 3], seed, real_bytes: 4, device: 0 };
            let mut all = Vec::new();
            pipeline(&g, &r, |x| { all.push(x.plaquette); all.extend(x.x0); for c in x.cubes { all.push(c.1); all.extend(c.2); all.extend(c.3); } });
            all
        };
        let (x, y, z) = (go(100), go(100), go(102));
        verdict(x == y && x != z, "V4a reproducibility", "two runs with one seed are identical, another seed differs".into());
        let g = Geometry::new(2, 8, 12);
        let mut out = Vec::new();
        for bytes in [8, 4] {
            let e = Engine::new(&g, 1, bytes, 2, 0);
            let mut l = Lattice::cold(&[12; 4], 2.4, 3, 0).unwrap();
            (0..10).for_each(|_| l.update(2));
            let flat: Vec<f64> = l.links.iter().flat_map(|q| q.a).collect();
            unsafe { na1_set_torus(e.h, flat.as_ptr()) };
            unsafe { na1_extract(e.h, [0, 0, 0, 0].as_ptr()) };
            out.push(e.measure(0.25, &default_steps(8, 0.25)));
        }
        let rel = out[0].iter().zip(&out[1]).enumerate().filter(|(i, _)| i % TESTS < 2).map(|(_, (a, b))| ((a - b) / a).abs()).fold(0.0, f64::max);
        verdict(rel < 1e-4, "V4b single precision of the flow", format!("largest relative change of the center and broad energies {rel:.1e}"));
    }
    // V5: the proposal is normalized and the sampler follows it
    {
        let g = Geometry::new(4, 8, 16);
        let p = g.proposal();
        let k = g.range();
        let mut total = 0.0;
        for i in 0..k.pow(4) {
            total += g.density(&p, coordinates(i, k).map(|c| c as i64 - 3));
        }
        let mut s = Stream::new(11, 0, 0, 0);
        let draws = 4_000_000;
        // E_q[f / q] = sum of f, for f = the number of cubes whose corner has all coordinates in the central half
        let central = |z: &[i64; 4]| z.iter().all(|&c| c >= 0 && c <= 4) as usize as f64;
        let v: Vec<f64> = (0..draws).map(|_| { let z = g.draw(&p, &mut s); central(&z) / g.density(&p, z) }).collect();
        let m = v.iter().sum::<f64>() / draws as f64;
        let se = (v.iter().map(|x| (x - m).powi(2)).sum::<f64>() / draws as f64 / draws as f64).sqrt();
        verdict((total - 1.0).abs() < 1e-12 && (m - 625.0).abs() < 4.0 * se, "V5 proposal", format!("sum of q = 1 {:+.1e}; count of central corners {m:.2} +- {se:.2}, exact 625", total - 1.0));
    }
    println!("{fails} failures");
    std::process::exit((fails > 0) as i32);
}

fn main() {
    let v: Vec<String> = std::env::args().skip(1).collect();
    let a = Args::parse(v.get(1..).unwrap_or(&[]));
    match v.first().map(|s| s.as_str()) {
        Some("run") => cmd_run(&a),
        Some("bench") => cmd_bench(&a),
        Some("validate") => cmd_validate(&a),
        Some("forks") => na1_forks::cmd_forks(&a),
        Some("validate-forks") => na1_forks::cmd_validate_forks(&a),
        _ => eprintln!("usage: ym_na1_window run|bench|validate|forks|validate-forks --key value ..."),
    }
}
