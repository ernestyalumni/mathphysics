//! Native fixed-cell Wilson active-mask acquisition for the registered YM-R453 pilot.
//! CLI: r453-wilson-masks CELL C REPLICA gpu|cpu
#[cfg(feature = "cuda")]
use lattice_gauge::cuda::GpuLattice;
use lattice_gauge::philox::Stream;
use lattice_gauge::su2::Quaternion;
use lattice_gauge::wilson::Lattice;
use std::error::Error;
use std::io::{self, BufWriter, Write};
use std::time::Instant;

const PLANES: [(usize, usize); 6] = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)];
const OVERRELAX: usize = 2;
const ACTIVATION_XOR: u64 = 0x52c7_f2e9_1a6b_d1d0;
const SEED_BASE: u64 = 9_453_000_000;
const HEX_DIGITS: &[u8; 16] = b"0123456789abcdef";

struct Cell {
    sides: [usize; 4],
    beta: f64,
    burn: usize,
    frames: usize,
    stride: usize,
}

const CELLS: [Cell; 4] = [
    Cell {
        sides: [4, 4, 4, 4],
        beta: 0.0,
        burn: 64,
        frames: 32,
        stride: 4,
    },
    Cell {
        sides: [2, 2, 2, 2],
        beta: 0.5,
        burn: 512,
        frames: 128,
        stride: 8,
    },
    Cell {
        sides: [4, 4, 4, 4],
        beta: 2.3898,
        burn: 4096,
        frames: 128,
        stride: 16,
    },
    Cell {
        sides: [6, 12, 12, 12],
        beta: 2.3235,
        burn: 4096,
        frames: 128,
        stride: 16,
    },
];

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

fn set_center_signs(lattice: &mut Lattice, sides: &[usize; 4], twist: u32) {
    let torus = &lattice.torus;
    let mut signs = vec![1.0; torus.plaquette_count()];
    if twist == 1 {
        // The library's set_twist selects coordinate zero. The registered
        // representative for this run is the high-coordinate 01 stack.
        for x2 in 0..sides[2] {
            for x3 in 0..sides[3] {
                let site = torus.site_index(&[sides[0] - 1, sides[1] - 1, x2, x3]);
                signs[torus.plaquette_index(site, 0, 1)] = -1.0;
            }
        }
    }
    lattice.plaquette_sign = Some(signs);
}

struct Face {
    links: [usize; 4],
    sign: f64,
}

fn external_faces(lattice: &Lattice, sides: &[usize; 4]) -> Vec<Face> {
    let torus = &lattice.torus;
    let signs = lattice
        .plaquette_sign
        .as_ref()
        .expect("center signs initialized");
    let mut faces = Vec::with_capacity(torus.plaquette_count());
    // The stored Torus has axis zero fastest. Coordinates here instead vary
    // axis three fastest, and each face is converted to native link indices.
    for x0 in 0..sides[0] {
        for x1 in 0..sides[1] {
            for x2 in 0..sides[2] {
                for x3 in 0..sides[3] {
                    let site = torus.site_index(&[x0, x1, x2, x3]);
                    for (a, b) in PLANES {
                        faces.push(Face {
                            links: torus.plaquette_links(site, a, b),
                            sign: signs[torus.plaquette_index(site, a, b)],
                        });
                    }
                }
            }
        }
    }
    faces
}

fn fill_mask(
    faces: &[Face],
    links: &[Quaternion],
    beta: f64,
    activation_seed: u64,
    frame: u32,
    replica: u32,
    mask: &mut [u8],
) -> Result<usize, String> {
    mask.fill(0);
    let mut count = 0;
    for (face_id, face) in faces.iter().enumerate() {
        let [a, b, c, d] = face.links;
        let trace = face.sign
            * links[a]
                .mul(links[b])
                .mul(links[c].conj())
                .mul(links[d].conj())
                .half_trace();
        if !trace.is_finite() {
            return Err(format!(
                "nonfinite signed trace at frame {frame}, face {face_id}"
            ));
        }
        let probability = if trace > 0.0 && beta != 0.0 {
            -(-2.0 * beta * trace).exp_m1()
        } else {
            0.0
        };
        if !(0.0..=1.0).contains(&probability) {
            return Err(format!(
                "invalid activation probability at frame {frame}, face {face_id}"
            ));
        }
        if probability > 0.0 {
            // Each keyed draw is independent of how many other faces are eligible.
            let mut rng = Stream::new(activation_seed, frame, face_id as u32, replica);
            if rng.next_f64_open01() < probability {
                mask[face_id / 8] |= 1 << (face_id % 8);
                count += 1;
            }
        }
    }
    Ok(count)
}

fn plane_witness(mask: &[u8], sides: &[usize; 4]) -> bool {
    let [l0, l1, l2, l3] = *sides;
    (0..l2).any(|x2| {
        (0..l3).any(|x3| {
            (0..l0).all(|x0| {
                (0..l1).all(|x1| {
                    let site = ((x0 * l1 + x1) * l2 + x2) * l3 + x3;
                    let face_01 = site * PLANES.len();
                    (mask[face_01 / 8] & (1 << (face_01 % 8))) != 0
                })
            })
        })
    })
}

fn hex_encode(mask: &[u8], output: &mut [u8]) {
    for (&byte, digits) in mask.iter().zip(output.chunks_exact_mut(2)) {
        digits[0] = HEX_DIGITS[(byte >> 4) as usize];
        digits[1] = HEX_DIGITS[(byte & 15) as usize];
    }
}

fn run() -> Result<(), Box<dyn Error>> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    let [cell_arg, twist_arg, replica_arg, backend] = args.as_slice() else {
        return Err("usage: r453-wilson-masks CELL C REPLICA gpu|cpu".into());
    };
    let cell_id: usize = cell_arg.parse()?;
    let cell = CELLS.get(cell_id).ok_or("CELL must be 0, 1, 2, or 3")?;
    let twist: u32 = twist_arg.parse()?;
    let replica: u32 = replica_arg.parse()?;
    if twist > 1 || replica > 3 {
        return Err("C must be 0 or 1 and REPLICA must be 0 through 3".into());
    }
    let seed =
        SEED_BASE + 10_000 * cell_id as u64 + 1_000 * u64::from(twist) + 100 * u64::from(replica);
    let mut lattice = if replica % 2 == 0 {
        Lattice::hot(&cell.sides, cell.beta, seed, replica)?
    } else {
        Lattice::cold(&cell.sides, cell.beta, seed, replica)?
    };
    lattice.threads = 1;
    set_center_signs(&mut lattice, &cell.sides, twist);
    let faces = external_faces(&lattice, &cell.sides);
    if faces.len() != lattice.torus.plaquette_count() || u32::try_from(faces.len()).is_err() {
        return Err("invalid external face count or Philox counter range".into());
    }
    let mut updates = Updates::new(backend, &lattice)?;
    let mut mask = vec![0; (faces.len() + 7) / 8];
    let mut hex = vec![0; 2 * mask.len()];
    let started = Instant::now();
    let mut output = BufWriter::new(io::stdout().lock());
    let [l0, l1, l2, l3] = cell.sides;
    writeln!(
        output,
        "R453 {cell_id} {twist} {replica} {seed} {l0} {l1} {l2} {l3} {} {}",
        cell.frames, cell.stride
    )?;
    output.flush()?;

    updates.advance(&mut lattice, cell.burn)?;
    for id in 0..cell.frames {
        updates.advance(&mut lattice, cell.stride)?;
        updates.copy_for_frame(&mut lattice)?;
        let update = cell.burn + (id + 1) * cell.stride;
        if lattice.sweep != u32::try_from(update * (1 + OVERRELAX))? {
            return Err(format!("inconsistent sweep counter at frame {id}").into());
        }
        let count = fill_mask(
            &faces,
            &lattice.links,
            cell.beta,
            seed ^ ACTIVATION_XOR,
            u32::try_from(id)?,
            replica,
            &mut mask,
        )?;
        let witness = u8::from(plane_witness(&mask, &cell.sides));
        hex_encode(&mask, &mut hex);
        write!(output, "{id} {update} {count} {witness} ")?;
        output.write_all(&hex)?;
        output.write_all(b"\n")?;
        output.flush()?;
    }
    writeln!(output, "DONE {}", cell.frames)?;
    output.flush()?;
    eprintln!(
        "R453 cell={cell_id} c={twist} replica={replica} backend={backend} seconds={:.3}",
        started.elapsed().as_secs_f64()
    );
    Ok(())
}

fn main() {
    if let Err(error) = run() {
        eprintln!("r453-wilson-masks: {error}");
        std::process::exit(1);
    }
}
