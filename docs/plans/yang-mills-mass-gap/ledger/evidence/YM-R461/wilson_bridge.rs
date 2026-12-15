//! Native fixed-stage Wilson bridge acquisition for the registered YM-R461 pilot.
//! CLI: r461-wilson-bridge CELL REPLICA gpu|cpu
#[cfg(feature = "cuda")]
use lattice_gauge::cuda::GpuLattice;
use lattice_gauge::torus::Torus;
use lattice_gauge::wilson::Lattice;
use std::collections::BTreeSet;
use std::error::Error;
use std::io::{self, BufWriter, Write};
use std::time::Instant;

const SMALL: [usize; 4] = [4, 4, 4, 4];
const LARGE: [usize; 4] = [6, 12, 12, 12];
const SEED_BASE: u64 = 9_461_000_000;
const OVERRELAX: usize = 2;
const NORM_TOLERANCE: f64 = 1e-8;

struct Cell {
    sides: [usize; 4],
    beta: f64,
    first: usize,
    offsets: &'static [usize],
    burn: usize,
    frames: usize,
    stride: usize,
    frame_links: usize,
}

const CELLS: [Cell; 6] = [
    Cell {
        sides: SMALL,
        beta: 0.0,
        first: 0,
        offsets: &[0],
        burn: 64,
        frames: 32,
        stride: 4,
        frame_links: 19,
    },
    Cell {
        sides: SMALL,
        beta: 0.5,
        first: 8,
        offsets: &[0],
        burn: 1024,
        frames: 128,
        stride: 8,
        frame_links: 19,
    },
    Cell {
        sides: SMALL,
        beta: 2.3898,
        first: 8,
        offsets: &[0],
        burn: 4096,
        frames: 128,
        stride: 16,
        frame_links: 19,
    },
    Cell {
        sides: SMALL,
        beta: 2.3898,
        first: 8,
        offsets: &[0, 2],
        burn: 4096,
        frames: 128,
        stride: 16,
        frame_links: 36,
    },
    Cell {
        sides: LARGE,
        beta: 2.3235,
        first: 72,
        offsets: &[0],
        burn: 4096,
        frames: 128,
        stride: 16,
        frame_links: 19,
    },
    Cell {
        sides: LARGE,
        beta: 2.3235,
        first: 72,
        offsets: &[0, 2],
        burn: 4096,
        frames: 128,
        stride: 16,
        frame_links: 37,
    },
];

// This update and download adapter is the R453 sampler at ba1d72b7.
enum Updates {
    Cpu,
    #[cfg(feature = "cuda")]
    Gpu(GpuLattice),
}

impl Updates {
    fn new(backend: &str, lattice: &Lattice) -> Result<Self, String> {
        match backend {
            "cpu" => Ok(Self::Cpu),
            "gpu" => {
                #[cfg(feature = "cuda")]
                {
                    Ok(Self::Gpu(GpuLattice::from_cpu(lattice)?))
                }
                #[cfg(not(feature = "cuda"))]
                {
                    let _ = lattice;
                    Err("gpu requires a build with the cuda feature".into())
                }
            }
            _ => Err("backend must be gpu or cpu".into()),
        }
    }

    fn advance(&mut self, lattice: &mut Lattice, count: usize) -> Result<(), String> {
        match self {
            Self::Cpu => {
                for _ in 0..count {
                    lattice.update(OVERRELAX);
                }
            }
            #[cfg(feature = "cuda")]
            Self::Gpu(gpu) => {
                for _ in 0..count {
                    gpu.update(OVERRELAX)?;
                }
            }
        }
        Ok(())
    }

    fn copy_for_frame(&self, lattice: &mut Lattice) -> Result<(), String> {
        match self {
            Self::Cpu => {
                let _ = lattice;
            }
            #[cfg(feature = "cuda")]
            Self::Gpu(gpu) => {
                gpu.download_into(&mut lattice.links)?;
                lattice.sweep = gpu.sweep;
            }
        }
        Ok(())
    }
}

fn stack_coordinates(sides: [usize; 4], j: usize) -> [usize; 4] {
    let [l0, l1, _, l3] = sides;
    [l0 - 1, l1 - 1, j / l3, j % l3]
}

fn stack_face(torus: &Torus, coordinates: &[usize; 4]) -> usize {
    torus.plaquette_index(torus.site_index(coordinates), 0, 1)
}

struct OutputLink {
    key: [usize; 5],
    native: usize,
}

fn local_links(torus: &Torus, targets: &[[usize; 4]]) -> Result<Vec<OutputLink>, String> {
    let mut incident_faces = BTreeSet::new();
    let mut link_union = BTreeSet::new();
    let dimension = torus.dimension();

    for coordinates in targets {
        let site = torus.site_index(coordinates);
        let marked = torus.link_index(site, 0);
        let faces = torus.link_coboundary(marked);
        if faces.len() != 6 || !faces.contains(&stack_face(torus, coordinates)) {
            return Err("marked link does not have the registered six-face neighborhood".into());
        }
        for face in faces {
            if !incident_faces.insert(face) {
                return Err("marked links share a Wilson plaquette".into());
            }
            let (a, b) = torus.plane_directions(face % torus.plane_count());
            let boundary = torus.plaquette_links(face / torus.plane_count(), a, b);
            if boundary.iter().filter(|&&link| link == marked).count() != 1 {
                return Err("marked link has invalid incidence in its plaquette".into());
            }
            link_union.extend(boundary);
        }
    }

    let mut output: Vec<_> = link_union
        .into_iter()
        .map(|native| {
            let site = native / dimension;
            OutputLink {
                key: [
                    torus.site_coordinate(site, 0),
                    torus.site_coordinate(site, 1),
                    torus.site_coordinate(site, 2),
                    torus.site_coordinate(site, 3),
                    native % dimension,
                ],
                native,
            }
        })
        .collect();
    // Native Torus site indices vary axis zero fastest. Sort by external coordinates.
    output.sort_unstable_by_key(|row| row.key);
    Ok(output)
}

fn install_stage(lattice: &mut Lattice, cell: &Cell) -> Result<Vec<OutputLink>, String> {
    let torus = &lattice.torus;
    if torus.side_lengths() != cell.sides.as_slice() {
        return Err("lattice shape disagrees with registration".into());
    }
    let stack_size = cell.sides[2] * cell.sides[3];
    let indices: Vec<_> = cell
        .offsets
        .iter()
        .map(|offset| cell.first + offset)
        .collect();
    if indices.is_empty()
        || indices.iter().any(|&j| j >= stack_size)
        || indices.windows(2).any(|pair| pair[0] >= pair[1])
    {
        return Err("invalid registered target stack indices".into());
    }
    let targets: Vec<_> = indices
        .iter()
        .map(|&j| stack_coordinates(cell.sides, j))
        .collect();
    if let [left, right] = targets.as_slice() {
        if left[..3] != right[..3] || left[3] + 2 != right[3] {
            return Err("pair lacks the registered two-site transverse separation".into());
        }
    }

    let mut weights = vec![1.0; torus.plaquette_count()];
    for j in 0..cell.first {
        weights[stack_face(torus, &stack_coordinates(cell.sides, j))] = -1.0;
    }
    let target_faces: BTreeSet<_> = targets.iter().map(|x| stack_face(torus, x)).collect();
    for &face in &target_faces {
        weights[face] = 0.0;
    }
    let zeros: BTreeSet<_> = weights
        .iter()
        .enumerate()
        .filter_map(|(id, &weight)| (weight == 0.0).then_some(id))
        .collect();
    if target_faces.len() != targets.len()
        || zeros != target_faces
        || weights.iter().filter(|&&weight| weight == -1.0).count() != cell.first
    {
        return Err("plaquette weights disagree with the registered partial stack".into());
    }
    let output = local_links(torus, &targets)?;
    if output.len() != cell.frame_links || output.windows(2).any(|pair| pair[0].key >= pair[1].key)
    {
        return Err("local link union disagrees with the registered shape".into());
    }
    lattice.plaquette_sign = Some(weights);
    Ok(output)
}

fn write_frame(
    output: &mut impl Write,
    lattice: &Lattice,
    links: &[OutputLink],
    id: usize,
    update: usize,
) -> Result<(), Box<dyn Error>> {
    for link in links {
        let q = lattice.links[link.native];
        let norm = q.norm_sq().sqrt();
        if !q.a.iter().all(|x| x.is_finite())
            || !norm.is_finite()
            || (norm - 1.0).abs() > NORM_TOLERANCE
        {
            return Err(format!("invalid quaternion at frame {id}, link {:?}", link.key).into());
        }
    }
    writeln!(output, "FRAME {id} {update}")?;
    for link in links {
        let [x0, x1, x2, x3, mu] = link.key;
        let [q0, q1, q2, q3] = lattice.links[link.native].a;
        writeln!(
            output,
            "LINK {x0} {x1} {x2} {x3} {mu} {q0:.17e} {q1:.17e} {q2:.17e} {q3:.17e}"
        )?;
    }
    writeln!(output, "END {id} {}", links.len())?;
    Ok(())
}

fn run() -> Result<(), Box<dyn Error>> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    let [cell_arg, replica_arg, backend] = args.as_slice() else {
        return Err("usage: r461-wilson-bridge CELL REPLICA gpu|cpu".into());
    };
    let cell_id: usize = cell_arg.parse()?;
    let cell = CELLS.get(cell_id).ok_or("CELL must be 0 through 5")?;
    let replica: u32 = replica_arg.parse()?;
    if replica > 3 {
        return Err("REPLICA must be 0 through 3".into());
    }
    let seed = SEED_BASE + 10_000 * cell_id as u64 + 100 * u64::from(replica);
    let mut lattice = if replica % 2 == 0 {
        Lattice::hot(&cell.sides, cell.beta, seed, replica)?
    } else {
        Lattice::cold(&cell.sides, cell.beta, seed, replica)?
    };
    lattice.threads = 1;
    let links = install_stage(&mut lattice, cell)?;
    let mut updates = Updates::new(backend, &lattice)?;
    let offsets = cell
        .offsets
        .iter()
        .map(usize::to_string)
        .collect::<Vec<_>>()
        .join(",");
    let started = Instant::now();
    let mut output = BufWriter::new(io::stdout().lock());
    let [l0, l1, l2, l3] = cell.sides;
    let Cell {
        beta,
        first,
        burn,
        frames,
        stride,
        ..
    } = *cell;
    writeln!(
        output,
        "R461 {cell_id} {replica} {seed} {l0} {l1} {l2} {l3} {beta:.17e} {first} {offsets} {burn} {frames} {stride}"
    )?;
    output.flush()?;

    updates.advance(&mut lattice, burn)?;
    for id in 0..frames {
        updates.advance(&mut lattice, stride)?;
        updates.copy_for_frame(&mut lattice)?;
        let update = burn + (id + 1) * stride;
        if lattice.sweep != u32::try_from(update * (1 + OVERRELAX))? {
            return Err(format!("inconsistent sweep counter at frame {id}").into());
        }
        write_frame(&mut output, &lattice, &links, id, update)?;
        output.flush()?;
    }
    writeln!(output, "DONE {frames}")?;
    output.flush()?;
    eprintln!(
        "R461 cell={cell_id} replica={replica} backend={backend} seconds={:.3}",
        started.elapsed().as_secs_f64()
    );
    Ok(())
}

fn main() {
    if let Err(error) = run() {
        eprintln!("r461-wilson-bridge: {error}");
        std::process::exit(1);
    }
}
