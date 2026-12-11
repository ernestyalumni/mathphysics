//! Stream the boundary observations shared by YM-N18 and YM-N19.
//! 'audit' uses CPU link coordinates. 'run' additionally requires the cuda feature.
use lattice_gauge::glueball::ape_step;
use lattice_gauge::philox::Stream;
use lattice_gauge::su2::{haar, Quaternion};
use lattice_gauge::torus::Torus;
use lattice_gauge::wilson::Lattice;

fn square(t: &Torus, links: &[Quaternion], x: usize, mu: usize, nu: usize) -> f64 {
    let link = |s, m| links[t.link_index(s, m)];
    link(x, mu)
        .mul(link(t.neighbor(x, mu, true), nu))
        .mul(link(t.neighbor(x, nu, true), mu).conj())
        .mul(link(x, nu).conj())
        .half_trace()
}

fn winding(t: &Torus, links: &[Quaternion], start: usize, dir: usize) -> f64 {
    let mut x = start;
    let mut u = Quaternion::IDENTITY;
    for _ in 0..t.side_lengths()[dir] {
        u = u.mul(links[t.link_index(x, dir)]);
        x = t.neighbor(x, dir, true);
    }
    u.half_trace()
}

struct Observation {
    blocks: Vec<f64>,
    signs: Vec<u8>,
    abs_time_line: f64,
}

fn observe(t: &Torus, links: &[Quaternion], single: bool) -> Observation {
    let n = t.side_lengths()[3];
    let times = if single { 1 } else { n };
    let volume = n * n * n;
    let smooth = ape_step(t, links, 3, 0.5);
    let mut blocks = vec![0.0; times * volume];
    let mut line_sum = 0.0;
    for x in 0..t.site_count() {
        let time = t.site_coordinate(x, 3);
        if time >= times {
            continue;
        }
        let block = t.site_coordinate(x, 0) / 2
            + n * (t.site_coordinate(x, 1) / 2 + n * (t.site_coordinate(x, 2) / 2));
        for mu in 0..3 {
            for nu in mu + 1..3 {
                blocks[time * volume + block] += square(t, &smooth, x, mu, nu);
            }
        }
        if !single && time == 0 {
            line_sum += winding(t, links, x, 3);
        }
    }
    for value in &mut blocks {
        *value /= 24.0;
    }
    let mut signs = vec![0u8; times];
    for (time, sign) in signs.iter_mut().enumerate() {
        let start = t.site_index(&[0, 0, 0, time]);
        for dir in 0..3 {
            if winding(t, links, start, dir) >= 0.0 {
                *sign |= 1 << dir;
            }
        }
    }
    let abs_time_line = if single {
        -1.0
    } else {
        (line_sum / (8 * volume) as f64).abs()
    };
    Observation {
        blocks,
        signs,
        abs_time_line,
    }
}

fn check_equal(a: &Observation, b: &Observation, sign_mask: u8) {
    assert_eq!(a.signs.len(), b.signs.len());
    for (u, v) in a.signs.iter().zip(&b.signs) {
        assert_eq!(u ^ v, sign_mask);
    }
    for (x, y) in a.blocks.iter().zip(&b.blocks) {
        assert!((x - y).abs() < 1e-10 && ((*x as f32) - (*y as f32)).abs() < 2e-6);
    }
}

fn audit(n: usize) {
    let sides = [2 * n, 2 * n, 2 * n, n];
    let cold = Lattice::cold(&sides, 2.3, 73, 0).unwrap();
    assert!(observe(&cold.torus, &cold.links, false)
        .blocks
        .iter()
        .all(|x| *x == 1.0));
    let hot = Lattice::hot(&sides, 2.3, 200001 + n as u64, 0).unwrap();
    let t = &hot.torus;
    let base = observe(t, &hot.links, false);
    for x in 0..t.site_count() {
        for mu in 0..3 {
            for nu in mu + 1..3 {
                assert!(
                    (square(t, &hot.links, x, mu, nu) - square(t, &hot.links, x, nu, mu)).abs()
                        < 1e-10
                );
            }
        }
    }
    let mut links = hot.links.clone();
    let gauge: Vec<_> = (0..t.site_count())
        .map(|x| haar(&mut Stream::new(507331, 0, x as u32, 0)))
        .collect();
    for x in 0..t.site_count() {
        for dir in 0..4 {
            let k = t.link_index(x, dir);
            links[k] = gauge[x]
                .mul(hot.links[k])
                .mul(gauge[t.neighbor(x, dir, true)].conj());
        }
    }
    check_equal(&base, &observe(t, &links, false), 0);
    for dir in 0..3 {
        links.clone_from(&hot.links);
        for x in 0..t.site_count() {
            if t.site_coordinate(x, dir) == 0 {
                let k = t.link_index(x, dir);
                links[k] = links[k].scale(-1.0);
            }
        }
        check_equal(&base, &observe(t, &links, false), 1 << dir);
    }
    println!("n={n} flat=pass inverse=pass gauge=pass cuts=3/3");
}

#[cfg(feature = "cuda")]
fn run(args: &[String]) {
    use lattice_gauge::cuda::GpuLattice;
    use std::io::{BufWriter, Write};
    use std::time::Instant;
    assert_eq!(
        args.len(),
        8,
        "n beta seed hot|cold warm draws stride single|full"
    );
    let n: usize = args[0].parse().unwrap();
    let beta: f64 = args[1].parse().unwrap();
    let seed: u64 = args[2].parse().unwrap();
    let warm: u32 = args[4].parse().unwrap();
    let draws: u32 = args[5].parse().unwrap();
    let stride: u32 = args[6].parse().unwrap();
    let single = match args[7].as_str() {
        "single" => true,
        "full" => false,
        _ => panic!("unknown boundary mode"),
    };
    let registered = match n {
        4 => beta == 0.0 || beta == 2.3,
        6 => beta == 0.0 || beta == 2.3 || beta == 2.3898,
        8 => beta == 0.0 || beta == 2.4734,
        _ => false,
    };
    assert!(registered && draws > 0 && stride > 0);
    let sides = [2 * n, 2 * n, 2 * n, n];
    let mut host = match args[3].as_str() {
        "hot" => Lattice::hot(&sides, beta, seed, 0).unwrap(),
        "cold" => Lattice::cold(&sides, beta, seed, 0).unwrap(),
        _ => panic!("unknown start"),
    };
    let mut gpu = GpuLattice::from_cpu(&host).unwrap();
    let mut stdout = BufWriter::new(std::io::stdout().lock());
    writeln!(stdout,"N18v1 n={n} beta={beta} seed={seed} start={} warm={warm} draws={draws} stride={stride} mode={}",args[3],args[7]).unwrap();
    let started = Instant::now();
    let mut row = Vec::with_capacity(32 + 4 * n.pow(4));
    for unit in 1..=warm + draws * stride {
        gpu.update(usize::from(beta > 0.0)).unwrap();
        let measure = unit > warm && (unit - warm) % stride == 0;
        if unit % 256 == 0 || measure {
            gpu.download_into(&mut host.links).unwrap();
            if unit % 256 == 0 {
                host.reunitarize();
                gpu.upload(&host.links).unwrap();
            }
        }
        if !measure {
            continue;
        }
        let obs = observe(&host.torus, &host.links, single);
        row.clear();
        row.extend(unit.to_le_bytes());
        row.extend(obs.abs_time_line.to_le_bytes());
        for (sign, values) in obs.signs.iter().zip(obs.blocks.chunks_exact(n.pow(3))) {
            row.push(*sign);
            for x in values {
                assert!(x.is_finite() && x.abs() <= 1.000001);
                row.extend((*x as f32).to_le_bytes());
            }
        }
        stdout.write_all(&row).unwrap();
    }
    stdout.flush().unwrap();
    eprintln!(
        "n={n} beta={beta} seed={seed} complete={draws} seconds={:.3}",
        started.elapsed().as_secs_f64()
    );
}

fn main() {
    let args: Vec<_> = std::env::args().collect();
    match args.get(1).map(String::as_str) {
        Some("audit") => { audit(4); audit(6); }
        Some("audit-n19") => { audit(4); audit(6); audit(8); }
        #[cfg(feature="cuda")]
        Some("run") => run(&args[2..]),
        _ => panic!("use audit, or with --features cuda: run n beta seed hot|cold warm draws stride single|full"),
    }
}
