//! Center-winding signs on opposite time slices of the short Wilson box, at several smearing levels.
//!
//! Usage: winding_scale <n> <beta> <seed> <replica> <burn> <meas> <every> <overrelax> <levels> <out.tsv> [gpu]
//!
//! Lattice (2n)^3 x n, time = direction 3, SU(2) Wilson action. Replica parity selects the start
//! (even: hot, odd: cold). One update is a heat-bath sweep followed by `overrelax` over-relaxation
//! sweeps; a measurement is taken every `every` updates after `burn` updates. `levels` is a
//! comma-separated increasing list of APE step counts (alpha 0.5, spatial links of one time slice
//! only), for example `0,8,16`.
//!
//! At each level, time t and spatial axis a, X_a(t) is the sum over the (2n)^2 transverse positions
//! of the half trace of the line that winds once around axis a. The recorded bit is the sign of
//! X_a(t). For every pair of opposite slices (t, t + n/2) the three-bit labels are compared: column
//! m<k> counts the pairs whose labels differ by the bit pattern k. The mean over pairs of the sign
//! product of axis a is (sum of m<k> with bit a clear - sum with bit a set) / pairs. Columns xy<a>
//! and xx<a> are sum_t X_a(t) X_a(t + n/2) and sum_t X_a(t)^2 in units of (2n)^4, for the linear
//! correlation of the unbinned variable. A slice with an exactly zero X_a is counted in `ties` and
//! left out of the m<k> counts.
//!
//! Smearing uses the spatial links of the same time slice only, so each bit is a function of that
//! slice's spatial field. Flipping the sign of every link of axis a on the plane x_a = 0 preserves
//! the Wilson action, commutes with the smearing step and flips exactly bit a at every level; the
//! program verifies this on the first measured configuration.
use lattice_gauge::glueball::ape_step;
use lattice_gauge::su2::Quaternion;
use lattice_gauge::torus::Torus;
use lattice_gauge::wilson::{Lattice, Update};
use std::io::Write;
use std::time::Instant;

const ALPHA: f64 = 0.5;
const TIME: usize = 3;

/// X_a(t) for a = 0, 1, 2 and every time slice t, from the given links.
fn winding_sums(torus: &Torus, links: &[Quaternion]) -> Vec<[f64; 3]> {
    let size = torus.side_lengths()[0];
    let periods = torus.side_lengths()[TIME];
    let mut out = vec![[0.0; 3]; periods];
    for (time, row) in out.iter_mut().enumerate() {
        for axis in 0..3 {
            let mut total = 0.0;
            let mut coordinates = [0, 0, 0, time];
            for u in 0..size {
                coordinates[(axis + 1) % 3] = u;
                for v in 0..size {
                    coordinates[(axis + 2) % 3] = v;
                    let mut site = torus.site_index(&coordinates);
                    let mut line = Quaternion::IDENTITY;
                    for _ in 0..size {
                        line = line.mul(links[torus.link_index(site, axis)]);
                        site = torus.neighbor(site, axis, true);
                    }
                    total += line.a[0];
                }
            }
            assert!(total.is_finite());
            row[axis] = total;
        }
    }
    out
}

/// Winding sums at every requested smearing level (cumulative APE steps).
fn all_levels(torus: &Torus, links: &[Quaternion], levels: &[usize]) -> Vec<Vec<[f64; 3]>> {
    let mut current = links.to_vec();
    let mut done = 0;
    let mut out = Vec::with_capacity(levels.len());
    for &level in levels {
        while done < level {
            current = ape_step(torus, &current, TIME, ALPHA);
            done += 1;
        }
        out.push(winding_sums(torus, &current));
    }
    out
}

fn bits(row: &[f64; 3]) -> Option<u8> {
    let mut label = 0;
    for axis in 0..3 {
        if row[axis] == 0.0 {
            return None;
        }
        if row[axis] < 0.0 {
            label |= 1 << axis;
        }
    }
    Some(label)
}

fn flip(torus: &Torus, links: &mut [Quaternion], axis: usize) {
    for site in 0..torus.site_count() {
        if torus.site_coordinate(site, axis) == 0 {
            let link = torus.link_index(site, axis);
            links[link] = links[link].scale(-1.0);
        }
    }
}

/// Each center flip must preserve the plaquette and flip exactly its own bit at every level and time.
fn check_flips(field: &mut Lattice, levels: &[usize]) {
    let original = all_levels(&field.torus, &field.links, levels);
    let plaquette = field.plaquette();
    for axis in 0..3 {
        flip(&field.torus, &mut field.links, axis);
        assert_eq!(field.plaquette(), plaquette, "flip {axis} changed the plaquette");
        let flipped = all_levels(&field.torus, &field.links, levels);
        for (level, (old, new)) in original.iter().zip(&flipped).enumerate() {
            for (time, (a, b)) in old.iter().zip(new).enumerate() {
                for other in 0..3 {
                    let expected = if other == axis { -a[other] } else { a[other] };
                    let scale = a[other].abs().max(1e-300);
                    assert!(
                        ((b[other] - expected) / scale).abs() < 1e-9,
                        "flip {axis}: level {level} time {time} axis {other}: {} vs {}",
                        b[other],
                        expected
                    );
                }
            }
        }
        flip(&field.torus, &mut field.links, axis);
    }
    assert_eq!(field.plaquette(), plaquette);
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    assert!(
        args.len() == 11 || (args.len() == 12 && args[11] == "gpu"),
        "usage: winding_scale <n> <beta> <seed> <replica> <burn> <meas> <every> <overrelax> <levels> <out.tsv> [gpu]"
    );
    let n: usize = args[1].parse().unwrap();
    let beta: f64 = args[2].parse().unwrap();
    let seed: u64 = args[3].parse().unwrap();
    let replica: u32 = args[4].parse().unwrap();
    let burn: usize = args[5].parse().unwrap();
    let meas: usize = args[6].parse().unwrap();
    let every: usize = args[7].parse().unwrap();
    let overrelax: usize = args[8].parse().unwrap();
    let levels: Vec<usize> = args[9].split(',').map(|s| s.parse().unwrap()).collect();
    assert!(n >= 2 && n % 2 == 0, "n must be even");
    assert!(levels.windows(2).all(|w| w[0] < w[1]), "levels must increase");
    let use_gpu = args.len() == 12;
    let shape = [2 * n, 2 * n, 2 * n, n];
    let mut field = if replica % 2 == 0 {
        Lattice::hot(&shape, beta, seed, replica)
    } else {
        Lattice::cold(&shape, beta, seed, replica)
    }
    .unwrap();
    field.threads = 1;

    #[cfg(feature = "cuda")]
    let mut gpu = if use_gpu { Some(lattice_gauge::cuda::GpuLattice::from_cpu(&field).unwrap()) } else { None };
    #[cfg(not(feature = "cuda"))]
    assert!(!use_gpu, "built without the cuda feature");

    #[allow(unused_mut)]
    let mut advance = |field: &mut Lattice, count: usize, measured: usize| {
        #[cfg(feature = "cuda")]
        if let Some(device) = gpu.as_mut() {
            for _ in 0..count {
                device.update(overrelax).unwrap();
            }
            field.links = device.download().unwrap();
            if measured % 50 == 49 {
                field.reunitarize();
                device.upload(&field.links).unwrap();
            }
            return;
        }
        let _ = measured;
        for _ in 0..count {
            field.sweep_with(Update::HeatBath);
            for _ in 0..overrelax {
                field.sweep_with(Update::OverRelax);
            }
        }
    };

    let start = Instant::now();
    advance(&mut field, burn, 0);
    check_flips(&mut field, &levels);

    let mut out = std::io::BufWriter::new(std::fs::File::create(&args[10]).unwrap());
    writeln!(
        out,
        "# winding_scale n={n} beta={beta} seed={seed} replica={replica} start={} burn={burn} meas={meas} every={every} overrelax={overrelax} levels={} alpha={ALPHA} gpu={use_gpu}",
        if replica % 2 == 0 { "hot" } else { "cold" },
        args[9]
    )
    .unwrap();
    writeln!(out, "meas\tlevel\tm0\tm1\tm2\tm3\tm4\tm5\tm6\tm7\tties\txy0\txy1\txy2\txx0\txx1\txx2\tplaq").unwrap();
    let norm = ((2 * n) as f64).powi(4);
    for measurement in 1..=meas {
        advance(&mut field, every, measurement);
        let plaquette = field.plaquette();
        let sums = all_levels(&field.torus, &field.links, &levels);
        for (&level, rows) in levels.iter().zip(&sums) {
            let labels: Vec<Option<u8>> = rows.iter().map(bits).collect();
            let mut counts = [0u32; 8];
            let mut ties = 0u32;
            let mut xy = [0.0; 3];
            let mut xx = [0.0; 3];
            for t in 0..n {
                let partner = (t + n / 2) % n;
                match (labels[t], labels[partner]) {
                    (Some(x), Some(y)) => counts[(x ^ y) as usize] += 1,
                    _ => ties += 1,
                }
                for axis in 0..3 {
                    xy[axis] += rows[t][axis] * rows[partner][axis] / norm;
                    xx[axis] += rows[t][axis] * rows[t][axis] / norm;
                }
            }
            writeln!(
                out,
                "{measurement}\t{level}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{ties}\t{:.9e}\t{:.9e}\t{:.9e}\t{:.9e}\t{:.9e}\t{:.9e}\t{plaquette:.12}",
                counts[0], counts[1], counts[2], counts[3], counts[4], counts[5], counts[6], counts[7],
                xy[0], xy[1], xy[2], xx[0], xx[1], xx[2]
            )
            .unwrap();
        }
        if measurement % 64 == 0 {
            out.flush().unwrap();
        }
    }
    writeln!(out, "# done meas={meas} minutes={:.2}", start.elapsed().as_secs_f64() / 60.0).unwrap();
    out.flush().unwrap();
}
