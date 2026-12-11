//! Measure the spatial average of the temporal Wilson line on a periodic two-layer lattice.
#[cfg(feature = "cuda")]
fn main() -> Result<(), Box<dyn std::error::Error>> {
    use lattice_gauge::cuda::GpuLattice;
    use lattice_gauge::wilson::Lattice;
    use std::io::{self, BufWriter, Write};

    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.len() != 5 {
        return Err("expected spatial side, seed, hot/cold, thermalization updates, readings".into());
    }
    let side: usize = args[0].parse()?;
    let seed: u64 = args[1].parse()?;
    let thermal: usize = args[3].parse()?;
    let readings: usize = args[4].parse()?;
    let sides = [side, side, side, 2];
    let mut cpu = match args[2].as_str() {
        "hot" => Lattice::hot(&sides, 1.87331, seed, 0)?,
        "cold" => Lattice::cold(&sides, 1.87331, seed, 0)?,
        _ => return Err("start must be hot or cold".into()),
    };
    let temporal_links: Vec<_> = (0..cpu.torus.site_count())
        .filter(|&site| cpu.torus.site_coordinate(site, 3) == 0)
        .map(|site| {
            let next = cpu.torus.neighbor(site, 3, true);
            (cpu.torus.link_index(site, 3), cpu.torus.link_index(next, 3))
        })
        .collect();
    assert_eq!(temporal_links.len(), side.pow(3));
    let mut gpu = GpuLattice::from_cpu(&cpu)?;
    for _ in 0..thermal {
        gpu.update(2)?;
    }
    let mut output = BufWriter::new(io::stdout().lock());
    writeln!(output, "# L={side} Nt=2 beta=1.87331 seed={seed} start={} thermal={thermal} stride=4 readings={readings}", args[2])?;
    for reading in 1..=readings {
        for _ in 0..4 {
            gpu.update(2)?;
        }
        gpu.download_into(&mut cpu.links)?;
        let p = temporal_links.iter()
            .map(|&(a, b)| cpu.links[a].mul(cpu.links[b]).half_trace())
            .sum::<f64>() / temporal_links.len() as f64;
        if !p.is_finite() || p.abs() > 1.000001 {
            return Err("invalid Polyakov loop".into());
        }
        writeln!(output, "{reading} {p:.15e}")?;
        if reading % 128 == 0 {
            output.flush()?;
        }
    }
    output.flush()?;
    Ok(())
}

#[cfg(not(feature = "cuda"))]
fn main() {
    eprintln!("two_layer_binder requires the cuda feature");
    std::process::exit(2);
}
