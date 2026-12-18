//! YM-N20 observation of two opposite spatial boundaries of the native Wilson box.
use lattice_gauge::glueball::ape_step;
use lattice_gauge::philox::Stream;
use lattice_gauge::su2::{haar, Quaternion};
use lattice_gauge::torus::Torus;
use lattice_gauge::wilson::Lattice;
use std::time::Instant;

struct Slice {
    blocks: Vec<f64>,
    sums: [f64; 3],
}

struct Observation {
    slices: [Slice; 2],
    diagnostics: [f64; 3],
}

fn line(torus: &Torus, links: &[Quaternion], mut x: usize, axis: usize) -> f64 {
    let mut value = Quaternion::IDENTITY;
    for _ in 0..torus.side_lengths()[axis] {
        value = value.mul(links[torus.link_index(x, axis)]);
        x = torus.neighbor(x, axis, true);
    }
    value.half_trace()
}

// Same transverse ordering and same unnormalized sums as winding_scale.
fn sums(torus: &Torus, links: &[Quaternion], t: usize) -> [f64; 3] {
    let side = torus.side_lengths()[0];
    std::array::from_fn(|axis| {
        let mut total = 0.;
        let mut x = [0, 0, 0, t];
        for i in 0..side {
            x[(axis + 1) % 3] = i;
            for j in 0..side {
                x[(axis + 2) % 3] = j;
                total += line(torus, links, torus.site_index(&x), axis);
            }
        }
        total
    })
}

fn blocks(torus: &Torus, links: &[Quaternion], t: usize, n: usize) -> Vec<f64> {
    let mut out = vec![0.; n.pow(3)];
    let start = torus.site_index(&[0, 0, 0, t]);
    for x in start..start + (2 * n).pow(3) {
        let b = torus.site_coordinate(x, 0) / 2
            + n * (torus.site_coordinate(x, 1) / 2 + n * (torus.site_coordinate(x, 2) / 2));
        for mu in 0..3 {
            for nu in mu + 1..3 {
                let [a, b1, c, d] = torus.plaquette_links(x, mu, nu);
                out[b] += links[a]
                    .mul(links[b1])
                    .mul(links[c].conj())
                    .mul(links[d].conj())
                    .half_trace();
            }
        }
    }
    for v in &mut out {
        *v /= 24.;
    }
    out
}

fn boundaries(torus: &Torus, links: &[Quaternion], n: usize, times: [usize; 2]) -> [Slice; 2] {
    let mut smooth = ape_step(torus, links, 3, 0.5);
    let mut slices = times.map(|t| Slice {
        blocks: blocks(torus, &smooth, t, n),
        sums: [0.; 3],
    });
    for _ in 1..n * n / 2 {
        smooth = ape_step(torus, &smooth, 3, 0.5);
    }
    for (s, t) in slices.iter_mut().zip(times) {
        s.sums = sums(torus, &smooth, t);
    }
    slices
}

fn observe(torus: &Torus, links: &[Quaternion], pair: &Torus) -> Observation {
    let n = torus.side_lengths()[3];
    let sites = (2 * n).pow(3);
    let chunk = sites * 4;
    let mut selected = Vec::with_capacity(2 * chunk);
    for t in [0, n / 2] {
        selected.extend_from_slice(&links[t * chunk..(t + 1) * chunk]);
    }
    let slices = boundaries(pair, &selected, n, [0, 1]);
    let temporal = (0..sites)
        .map(|x| line(torus, links, x, 3))
        .sum::<f64>()
        .abs()
        / sites as f64;
    let neutral = slices.iter().flat_map(|s| &s.blocks).sum::<f64>() / (2 * n.pow(3)) as f64;
    let spatial = slices
        .iter()
        .flat_map(|s| s.sums)
        .map(f64::abs)
        .sum::<f64>()
        / 6.;
    Observation {
        slices,
        diagnostics: [temporal, neutral, spatial],
    }
}

fn close(a: f64, b: f64) {
    assert!(
        (a - b).abs() <= 1e-9 * 1f64.max(a.abs()).max(b.abs()),
        "{a} != {b}"
    );
}

fn compare(actual: &[Slice; 2], reference: &[Slice; 2], cut: Option<usize>) {
    for (s, t) in actual.iter().zip(reference) {
        for (x, y) in s.blocks.iter().zip(&t.blocks) {
            close(*x, *y);
        }
        for dir in 0..3 {
            let expected = if cut == Some(dir) {
                -t.sums[dir]
            } else {
                t.sums[dir]
            };
            close(s.sums[dir], expected);
            assert_eq!(s.sums[dir].signum(), expected.signum());
        }
    }
}

fn fixture(n: usize) {
    let side = 2 * n;
    let shape = [side, side, side, n];
    let pair = Torus::new(&[side, side, side, 2]).unwrap();
    let cold = Lattice::cold(&shape, 2.3, 0, 0).unwrap();
    let flat = observe(&cold.torus, &cold.links, &pair);
    for s in &flat.slices {
        assert!(s.blocks.iter().all(|v| *v == 1.));
        assert_eq!(s.sums, [(side * side) as f64; 3]);
    }
    assert_eq!(flat.diagnostics, [1., 1., (side * side) as f64]);
    let field = Lattice::hot(&shape, 2.3, 986831 + n as u64, 0).unwrap();
    let t = &field.torus;
    let now = Instant::now();
    let base = observe(t, &field.links, &pair);
    let seconds = now.elapsed().as_secs_f64();
    compare(
        &base.slices,
        &boundaries(t, &field.links, n, [0, n / 2]),
        None,
    );
    let gauge: Vec<_> = (0..t.site_count())
        .map(|x| haar(&mut Stream::new(791831, 0, x as u32, 0)))
        .collect();
    let mut test = field.links.clone();
    for x in 0..t.site_count() {
        for mu in 0..4 {
            let i = t.link_index(x, mu);
            test[i] = gauge[x]
                .mul(field.links[i])
                .mul(gauge[t.neighbor(x, mu, true)].conj());
        }
    }
    let gauged = observe(t, &test, &pair);
    compare(&gauged.slices, &base.slices, None);
    for (a, b) in gauged.diagnostics.iter().zip(base.diagnostics) {
        close(*a, b);
    }
    for axis in 0..3 {
        test.clone_from_slice(&field.links);
        for x in 0..t.site_count() {
            if t.site_coordinate(x, axis) == 0 {
                let link = t.link_index(x, axis);
                test[link] = test[link].scale(-1.);
            }
        }
        let flipped = observe(t, &test, &pair);
        compare(&flipped.slices, &base.slices, Some(axis));
        for (a, b) in flipped.diagnostics.iter().zip(base.diagnostics) {
            close(*a, b);
        }
    }
    test.clone_from_slice(&field.links);
    for x in 0..t.site_count() {
        for dir in 0..4 {
            let time = t.site_coordinate(x, 3);
            if dir == 3 || (time != 0 && time != n / 2) {
                test[t.link_index(x, dir)] = Quaternion::IDENTITY;
            }
        }
    }
    compare(&observe(t, &test, &pair).slices, &base.slices, None);
    println!("n={n} flat=pass full-vs-pair=pass locality=pass gauge=pass center-cuts=3/3");
    eprintln!("n={n} two-slice CPU observation seconds={seconds:.6}");
}

fn swap_fixture() {
    let p = |x, y| if x == y { 3.0f64 / 8. } else { 1. / 8. };
    let f = |x, y| if x == y { 3.0f64.ln() } else { 0. };
    let (mut w, mut affinity) = (0.0, 0.0);
    for x in 0..2 {
        for y in 0..2 {
            for i in 0..2 {
                for j in 0..2 {
                    let law = p(x, y) * p(i, j);
                    let swapped = p(x, j) * p(i, y);
                    let d = 0.5 * (f(x, y) + f(i, j) - f(x, j) - f(i, y));
                    w += law * (-d).exp();
                    affinity += (law * swapped).sqrt();
                }
            }
        }
    }
    close(w, 7. / 8.);
    close(w, affinity);
    println!("nonconstant two-replica law: affinity and mean reciprocal score = 7/8");
}

#[cfg(feature = "cuda")]
fn run(args: &[String]) {
    use lattice_gauge::cuda::GpuLattice;
    use std::io::{BufWriter, Write};
    assert_eq!(args.len(), 7, "n beta seed hot|cold warm draws stride");
    let n: usize = args[0].parse().unwrap();
    let beta: f64 = args[1].parse().unwrap();
    let seed: u64 = args[2].parse().unwrap();
    let warm: u32 = args[4].parse().unwrap();
    let draws: u32 = args[5].parse().unwrap();
    let stride: u32 = args[6].parse().unwrap();
    // N20/N20b/N21: n=6 at 2.3898; N22 G6: n=6 at 2.3235; n=8 at 2.4734; N22c G8: n=8 at 2.4108; Haar uses 0.
    assert!(
        (n == 6 && [0., 2.3898, 2.3235].contains(&beta))
            || (n == 8 && [0., 2.4734, 2.4108].contains(&beta))
    );
    assert!(draws > 0 && stride > 0);
    let shape = [2 * n, 2 * n, 2 * n, n];
    let pair = Torus::new(&[2 * n, 2 * n, 2 * n, 2]).unwrap();
    let mut host = match args[3].as_str() {
        "hot" => Lattice::hot(&shape, beta, seed, 0).unwrap(),
        "cold" => Lattice::cold(&shape, beta, seed, 0).unwrap(),
        _ => panic!("invalid start"),
    };
    let mut device = GpuLattice::from_cpu(&host).unwrap();
    let mut output = BufWriter::new(std::io::stdout().lock());
    writeln!(
        output,
        "N20v1 n={n} beta={beta} seed={seed} start={} warm={warm} draws={draws} stride={stride}",
        args[3]
    )
    .unwrap();
    let mut row = Vec::with_capacity(76 + 8 * n.pow(3));
    let started = Instant::now();
    for unit in 1..=warm + draws * stride {
        device.update(usize::from(beta > 0.)).unwrap();
        let keep = unit > warm && (unit - warm) % stride == 0;
        if unit % 256 == 0 || keep {
            device.download_into(&mut host.links).unwrap();
            if unit % 256 == 0 {
                host.reunitarize();
                device.upload(&host.links).unwrap();
            }
        }
        if !keep {
            continue;
        }
        let obs = observe(&host.torus, &host.links, &pair);
        row.clear();
        row.extend(unit.to_le_bytes());
        for diag in obs.diagnostics {
            assert!(diag.is_finite());
            row.extend(diag.to_le_bytes());
        }
        for slice in &obs.slices {
            for x in slice.sums {
                assert!(x.is_finite());
                row.extend(x.to_le_bytes());
            }
            for &x in &slice.blocks {
                assert!(x.is_finite() && x.abs() <= 1.000001);
                row.extend((x as f32).to_le_bytes());
            }
        }
        assert_eq!(row.len(), 76 + 8 * n.pow(3));
        output.write_all(&row).unwrap();
    }
    output.flush().unwrap();
    eprintln!(
        "complete={draws} units={} seconds={:.3}",
        warm + draws * stride,
        started.elapsed().as_secs_f64()
    );
}

fn main() {
    let args: Vec<_> = std::env::args().collect();
    match args.get(1).map(String::as_str) {
        Some("audit") => {
            swap_fixture();
            fixture(6);
            fixture(8);
        }
        #[cfg(feature = "cuda")]
        Some("run") => run(&args[2..]),
        _ => panic!("use audit or run"),
    }
}
