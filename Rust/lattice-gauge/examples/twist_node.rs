//! One quadrature node of the center-twist ratio on the short Wilson box (YM-N09).
//!
//! Usage: twist_node <sides> <beta> <axes> <z> <seed> <replica> <burn> <meas> <overrelax> <block> <out.tsv>
//! With the `cuda` feature, append `gpu` to run the updates on the GPU and measure X on the CPU.
//!
//! `sides` is either one even integer n, for the lattice (2n)^3 x n, or a comma-separated list of even
//! side lengths (for tests). The last direction is called time. SU(2) Wilson action with a coupling
//! sign, S = beta sum_p (1 - z_p a0(U_p)). `axes` is a string of distinct directions other than time,
//! for example `0` or `012`. For each listed axis i the stack is the set of plaquettes of the plane
//! (i, time) at the sites with x_i = 0 and x_time = 0; z_p = z on the stacks and 1 elsewhere. With
//! Z(z) the partition function and X = sum over the stacks of a0(U_p),
//!     d log Z / dz = beta <X>_z,   so   log( Z(-1)/Z(1) ) = -beta int_{-1}^{1} <X>_z dz.
//! Z(-1) is the partition function with a center twist in every listed plane. This program samples
//! at one value of z and records X.
//!
//! Two estimators of X are written for every block of `block` updates: the plain sum, and the sum
//! in which each stack plaquette is replaced by its conditional expectation over one of its links,
//! the link (site, i). With W the staple sum of that link (signs included), k = |W| and R the staple
//! of the stack plaquette alone, the link is distributed as exp(beta a0(U W)), and
//!     E[ a0(U R) ] = (I_2(beta k) / I_1(beta k)) a0(W^dagger R) / k.
//! The links (site, i) of different stack plaquettes are different links, so the second sum has the
//! same expectation as the first.
//!
//! Replica parity selects the start (even: hot, odd: cold). One update is a heat-bath sweep followed
//! by `overrelax` over-relaxation sweeps. X is recorded after every update that follows the first
//! `burn` updates.
use lattice_gauge::character::bessel_i_scaled;
#[cfg(feature = "cuda")]
use lattice_gauge::cuda::GpuLattice;
use lattice_gauge::su2::Quaternion;
use lattice_gauge::wilson::Lattice;
use std::io::Write;
use std::time::Instant;

fn link(l: &Lattice, site: usize, mu: usize) -> Quaternion {
    l.links[l.torus.link_index(site, mu)]
}

/// (plain, link-integrated) values of X for the stack plaquettes listed as (site, axis).
fn stack_sums(l: &Lattice, stack: &[(usize, usize)], time: usize) -> (f64, f64) {
    let t = &l.torus;
    let (mut plain, mut integrated) = (0.0, 0.0);
    for &(site, axis) in stack {
        let x_axis = t.neighbor(site, axis, true);
        let x_time = t.neighbor(site, time, true);
        // R = U(x+i, time) U(x+time, i)^dagger U(x, time)^dagger, so that the plaquette is U(x, i) R.
        let r = link(l, x_axis, time).mul(link(l, x_time, axis).conj()).mul(link(l, site, time).conj());
        plain += link(l, site, axis).mul(r).half_trace();
        let w = l.staple(site, axis);
        let k = w.norm_sq().sqrt();
        let x = l.beta * k;
        let factor = if x < 1e-6 { l.beta / 4.0 } else { bessel_i_scaled(2, x) / bessel_i_scaled(1, x) / k };
        integrated += factor * w.conj().mul(r).half_trace();
    }
    (plain, integrated)
}

enum Updates {
    Cpu,
    #[cfg(feature = "cuda")]
    Gpu(GpuLattice),
}

impl Updates {
    fn run(&mut self, lattice: &mut Lattice, count: usize, overrelax: usize) {
        match self {
            Self::Cpu => {
                for _ in 0..count {
                    lattice.update(overrelax);
                }
            }
            #[cfg(feature = "cuda")]
            Self::Gpu(gpu) => {
                for _ in 0..count {
                    gpu.update(overrelax).unwrap();
                }
                gpu.download_into(&mut lattice.links).unwrap();
                lattice.sweep = gpu.sweep;
            }
        }
    }

    fn reunitarize(&self, lattice: &mut Lattice) {
        lattice.reunitarize();
        #[cfg(feature = "cuda")]
        if let Self::Gpu(gpu) = self {
            gpu.upload(&lattice.links).unwrap();
        }
    }
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    #[cfg(feature = "cuda")]
    let use_gpu = a.len() == 13 && a[12] == "gpu";
    #[cfg(not(feature = "cuda"))]
    let use_gpu = false;
    if a.len() != 12 && !use_gpu {
        let usage = "usage: twist_node <sides> <beta> <axes> <z> <seed> <replica> <burn> <meas> <overrelax> <block> <out.tsv>";
        #[cfg(feature = "cuda")]
        eprintln!("{usage} [gpu]");
        #[cfg(not(feature = "cuda"))]
        eprintln!("{usage}");
        std::process::exit(2);
    }
    let sides: Vec<usize> = if a[1].contains(',') {
        a[1].split(',').map(|s| s.parse().unwrap()).collect()
    } else {
        let n: usize = a[1].parse().unwrap();
        vec![2 * n, 2 * n, 2 * n, n]
    };
    let time = sides.len() - 1;
    let beta: f64 = a[2].parse().unwrap();
    let axes: Vec<usize> = a[3].chars().map(|c| c.to_digit(10).unwrap() as usize).collect();
    let z: f64 = a[4].parse().unwrap();
    let seed: u64 = a[5].parse().unwrap();
    let replica: u32 = a[6].parse().unwrap();
    let (burn, meas, overrelax, block): (usize, usize, usize, usize) =
        (a[7].parse().unwrap(), a[8].parse().unwrap(), a[9].parse().unwrap(), a[10].parse().unwrap());
    assert!(axes.iter().all(|&i| i < time), "axes must be directions other than time");
    assert!((1..axes.len()).all(|j| !axes[..j].contains(&axes[j])), "axes must be distinct");
    assert!(block >= 1 && meas % block == 0, "meas must be a multiple of block");

    let mut l = if replica % 2 == 0 { Lattice::hot(&sides, beta, seed, replica) } else { Lattice::cold(&sides, beta, seed, replica) }.unwrap();
    l.threads = 1;
    let mut sign = vec![1.0; l.torus.plaquette_count()];
    let mut stack = Vec::new();
    for &axis in &axes {
        for site in 0..l.torus.site_count() {
            if l.torus.site_coordinate(site, axis) == 0 && l.torus.site_coordinate(site, time) == 0 {
                sign[l.torus.plaquette_index(site, axis, time)] = z;
                stack.push((site, axis));
            }
        }
    }
    l.plaquette_sign = Some(sign);

    let mut updates = Updates::Cpu;
    #[cfg(feature = "cuda")]
    if use_gpu {
        updates = Updates::Gpu(GpuLattice::from_cpu(&l).unwrap());
    }

    let started = Instant::now();
    let mut out = std::io::BufWriter::new(std::fs::File::create(&a[11]).unwrap());
    writeln!(out, "# twist_node sides={sides:?} beta={beta} axes={} z={z} seed={seed} replica={replica} burn={burn} meas={meas} overrelax={overrelax} block={block} stack={}", a[3], stack.len()).unwrap();
    writeln!(out, "block\tplain\tintegrated").unwrap();
    updates.run(&mut l, burn, overrelax);
    updates.reunitarize(&mut l);
    let (mut plain, mut integrated) = (0.0, 0.0);
    for step in 0..meas {
        updates.run(&mut l, 1, overrelax);
        if step % 500 == 499 {
            updates.reunitarize(&mut l);
        }
        let (p, i) = stack_sums(&l, &stack, time);
        plain += p;
        integrated += i;
        if step % block == block - 1 {
            writeln!(out, "{}\t{:.12e}\t{:.12e}", step / block, plain / block as f64, integrated / block as f64).unwrap();
            plain = 0.0;
            integrated = 0.0;
        }
    }
    writeln!(out, "# done seconds={:.1} plaquette={:.6}", started.elapsed().as_secs_f64(), l.plaquette()).unwrap();
}
