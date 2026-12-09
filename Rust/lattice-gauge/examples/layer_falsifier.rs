//! Layer model of Durhuus and Froehlich with SU(2) spins on a periodic lattice lx x ly in an external
//! field (b, t): weight = product over bonds of exp(beta a0(g_i^{-1} b_ij g_j t_ij^{-1})).
//!
//! usage: layer_falsifier <lx> <ly> <beta> <flat|diag|left|ring> <seed> <therm> <sweeps> <hot|cold> [theta/pi]
//!
//! fields: flat (b = t = 1); diag (b = t = U, Haar on every bond, field seed 7109); left (b = U, t = 1);
//! ring (ly = 1; the bond from site lx-1 to site 0 carries b = exp(i theta sigma_3), t = 1).
//! Output: C(x) = <a0(g_0 g_x^{-1})> and E(x) = <a0(g_0) a0(g_x)> with errors from 20 blocks, for x along the
//! first axis and along the diagonal. For ring the base site is 0 and x = 1 .. lx-1 along the arc that avoids
//! the special bond. Registration: docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R109v/design.md.
use lattice_gauge::philox::Stream;
use lattice_gauge::su2::{haar, heat_bath, Quaternion};

const FIELD_SEED: u64 = 7109;
const BLOCKS: usize = 20;

fn one() -> Quaternion {
    Quaternion::new(1.0, 0.0, 0.0, 0.0)
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    if a.len() < 9 {
        eprintln!("usage: layer_falsifier <lx> <ly> <beta> <flat|diag|left|ring> <seed> <therm> <sweeps> <hot|cold> [theta/pi]");
        std::process::exit(2);
    }
    let lx: usize = a[1].parse().unwrap();
    let ly: usize = a[2].parse().unwrap();
    let beta: f64 = a[3].parse().unwrap();
    let kind = a[4].as_str();
    let seed: u64 = a[5].parse().unwrap();
    let therm: u32 = a[6].parse().unwrap();
    let sweeps: u32 = a[7].parse().unwrap();
    let hot = a[8] == "hot";
    let theta = if a.len() > 9 { a[9].parse::<f64>().unwrap() * std::f64::consts::PI } else { 0.0 };
    assert!(sweeps as usize % BLOCKS == 0);
    let n = lx * ly;
    let dims = [lx, ly];
    let site = |x: usize, y: usize| (x % lx) + lx * (y % ly);
    let fwd = |s: usize, d: usize| if d == 0 { site(s % lx + 1, s / lx) } else { site(s % lx, s / lx + 1) };
    let bwd = |s: usize, d: usize| if d == 0 { site(s % lx + lx - 1, s / lx) } else { site(s % lx, s / lx + ly - 1) };

    // external field on the bond leaving site s in direction d
    let mut b = vec![[one(); 2]; n];
    let mut t = vec![[one(); 2]; n];
    match kind {
        "flat" => {}
        "diag" | "left" => {
            for s in 0..n {
                for d in 0..2 {
                    let u = haar(&mut Stream::new(FIELD_SEED, u32::MAX, (2 * s + d) as u32, 0));
                    b[s][d] = u;
                    if kind == "diag" {
                        t[s][d] = u;
                    }
                }
            }
        }
        "ring" => {
            assert!(ly == 1);
            b[lx - 1][0] = Quaternion::new(theta.cos(), 0.0, 0.0, theta.sin());
        }
        _ => panic!("unknown field"),
    }

    let mut g: Vec<Quaternion> =
        (0..n).map(|s| if hot { haar(&mut Stream::new(seed, u32::MAX - 1, s as u32, 0)) } else { one() }).collect();

    // separations: axis (r, 0) and diagonal (r, r); for the ring: m = 1 .. lx-1 from base 0
    let ring = kind == "ring";
    let rmax = if ring { lx - 1 } else { lx / 2 };
    let diag = !ring && ly > 1;
    let nobs = if diag { 4 * rmax } else { 2 * rmax };
    let mut sums = vec![vec![0.0f64; nobs]; BLOCKS];
    let per_block = (sweeps as usize) / BLOCKS;

    for sweep in 0..(therm + sweeps) {
        for s in 0..n {
            let mut w = Quaternion::new(0.0, 0.0, 0.0, 0.0);
            for d in 0..2 {
                if dims[d] == 1 {
                    continue;
                }
                let j = fwd(s, d);
                // bond s -> j: a0(g_s^{-1} b g_j t^{-1}) = a0(g_s . t g_j^{-1} b^{-1})
                w = w.add(t[s][d].mul(g[j].conj()).mul(b[s][d].conj()));
                let k = bwd(s, d);
                // bond k -> s: a0(g_k^{-1} b g_s t^{-1}) = a0(g_s . t^{-1} g_k^{-1} b)
                w = w.add(t[k][d].conj().mul(g[k].conj()).mul(b[k][d]));
            }
            g[s] = heat_bath(w, beta, &mut Stream::new(seed, sweep, s as u32, 0));
        }
        if sweep < therm {
            continue;
        }
        let blk = ((sweep - therm) as usize) / per_block;
        let acc = &mut sums[blk];
        if ring {
            for m in 1..=rmax {
                acc[m - 1] += g[0].mul(g[m].conj()).half_trace();
                acc[rmax + m - 1] += g[0].half_trace() * g[m].half_trace();
            }
        } else {
            let norm = 1.0 / n as f64;
            for s in 0..n {
                let (x, y) = (s % lx, s / lx);
                let g0 = g[s];
                for r in 1..=rmax {
                    let ga = g[site(x + r, y)];
                    acc[r - 1] += norm * g0.mul(ga.conj()).half_trace();
                    acc[rmax + r - 1] += norm * g0.half_trace() * ga.half_trace();
                    if diag {
                        let gd = g[site(x + r, y + r)];
                        acc[2 * rmax + r - 1] += norm * g0.mul(gd.conj()).half_trace();
                        acc[3 * rmax + r - 1] += norm * g0.half_trace() * gd.half_trace();
                    }
                }
            }
        }
    }

    println!(
        "# layer_falsifier lx={} ly={} beta={} field={} seed={} therm={} sweeps={} start={} theta={:.6}",
        lx, ly, beta, kind, seed, therm, sweeps, a[8], theta
    );
    let labels: Vec<&str> = if diag { vec!["C_axis", "E_axis", "C_diag", "E_diag"] } else { vec!["C_axis", "E_axis"] };
    for (li, label) in labels.iter().enumerate() {
        for r in 1..=rmax {
            let idx = li * rmax + r - 1;
            let vals: Vec<f64> = sums.iter().map(|blk| blk[idx] / per_block as f64).collect();
            let mean = vals.iter().sum::<f64>() / BLOCKS as f64;
            let var = vals.iter().map(|v| (v - mean) * (v - mean)).sum::<f64>() / (BLOCKS as f64 - 1.0);
            println!("{} {} {:.6} {:.6}", label, r, mean, (var / BLOCKS as f64).sqrt());
        }
    }
    println!("# done");
}
